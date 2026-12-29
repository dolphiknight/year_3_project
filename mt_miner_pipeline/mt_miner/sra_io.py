from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import gzip
import os
from pathlib import Path
import random
import shutil
import subprocess
import threading
import time

from mt_miner.config import (
    DEFAULT_DOWNLOAD_CONNECTIONS,
    DEFAULT_DOWNLOAD_TIMEOUT,
    DEFAULT_FASTQ_DUMP_TIMEOUT,
    DEFAULT_MAX_RETRIES,
    DEFAULT_RETRY_DELAY,
    REQUIRED_TOOLS,
    ROWS_PER_READ_FASTQ,
    SRR_PATTERN,
)

CHUNK_SIZE_BYTES = 32 * 1024 * 1024


def log_step(step_name: str, start_time: datetime | None = None) -> datetime:
    now = datetime.now()
    ts = now.strftime("%H:%M:%S")
    if start_time is not None:
        elapsed = (now - start_time).total_seconds()
        print(f"[{ts}] Done: {step_name} ({elapsed:.1f}s)")
    else:
        print(f"[{ts}] Start: {step_name}")
    return now


def assert_accession(srr: str) -> str:
    cleaned = srr.strip().upper()
    if not SRR_PATTERN.fullmatch(cleaned):
        raise ValueError(f"Invalid run accession: {srr}")
    return cleaned


def ensure_tools() -> None:
    for tool in REQUIRED_TOOLS:
        if shutil.which(tool) is None:
            raise RuntimeError(f"Required tool not found in PATH: {tool}")


def get_fasta_length(fasta_path: Path) -> int:
    total = 0
    with fasta_path.open("r", encoding="utf-8") as f:
        for line in f:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def get_fasta_contigs(fasta_path: Path) -> set[str]:
    contigs: set[str] = set()
    with fasta_path.open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
                if name:
                    contigs.add(name)
    return contigs


def clear_dir(dir_path: Path) -> None:
    if not dir_path.is_dir():
        return
    for item in dir_path.iterdir():
        if item.is_dir() and not item.is_symlink():
            shutil.rmtree(item)
        else:
            item.unlink(missing_ok=True)


def create_srr_tree(
    srr_id: str,
    gse: str | None,
    processed_root: Path,
    ref_fasta: Path,
    keep_fastq: bool,
    keep_bam: bool,
    temp_dir: Path | None = None,
) -> dict[str, Path]:
    work_dir = processed_root / gse / srr_id if gse else processed_root / srr_id
    all_slices_dir = work_dir / "cumulative_slices"
    prev_slice_dir = work_dir / "prev_slice"
    scratch_root = (temp_dir / srr_id) if temp_dir is not None else work_dir
    curr_slice_dir = scratch_root / "last_slice"
    blocks_dir = (work_dir / "blocks") if keep_bam else (curr_slice_dir / "blocks")
    fastq_root = (work_dir / "fastq") if keep_fastq else (curr_slice_dir / "fastq")
    sra_cache_dir = (
        (temp_dir / "sra_cache" / srr_id)
        if temp_dir is not None
        else (curr_slice_dir / "sra_cache")
    )

    for folder in (
        all_slices_dir,
        curr_slice_dir,
        prev_slice_dir,
        blocks_dir,
        fastq_root,
        sra_cache_dir,
    ):
        folder.mkdir(parents=True, exist_ok=True)

    return {
        "work_dir": work_dir,
        "all_slices_dir": all_slices_dir,
        "curr_slice_dir": curr_slice_dir,
        "prev_slice_dir": prev_slice_dir,
        "blocks_dir": blocks_dir,
        "fastq_root": fastq_root,
        "sra_cache_dir": sra_cache_dir,
        "ref_fa": ref_fasta,
    }


def create_cumulative_tree(srr_tree: dict[str, Path], srr_id: str) -> dict[str, Path]:
    all_slices_dir = srr_tree["all_slices_dir"]
    return {
        "ref_fa": srr_tree["ref_fa"],
        "cum_align_path": all_slices_dir / "cum_align.bam",
        "new_cum_align_path": all_slices_dir / "cum_align_new.bam",
        "cum_coverage_path": all_slices_dir / "cum_coverage.txt",
        "new_cum_coverage_path": all_slices_dir / "cum_coverage_new.txt",
        "cum_pileup_path": all_slices_dir / "cum_pileup.txt",
        "cum_plot_path": all_slices_dir / f"cum_coverage_srr_{srr_id}.png",
        "checkpoint_path": srr_tree["work_dir"] / "checkpoint.json",
    }


def open_fastq(fq_path: Path):
    if fq_path.suffix == ".gz":
        return gzip.open(fq_path, mode="rt", encoding="utf-8")
    return fq_path.open(mode="r", encoding="utf-8")


def count_fastq_reads(fq_path: Path) -> int:
    line_count = 0
    with open_fastq(fq_path) as f:
        for _ in f:
            line_count += 1
    if line_count % ROWS_PER_READ_FASTQ != 0:
        raise ValueError(f"Truncated FASTQ file {fq_path}: {line_count} lines")
    return line_count // ROWS_PER_READ_FASTQ


def compute_backoff_delay(attempt: int, base_delay: float) -> float:
    multipliers = (1.0, 3.0, 6.0, 12.0)
    idx = min(max(attempt - 1, 0), len(multipliers) - 1)
    jitter = random.uniform(0.0, min(5.0, max(1.0, base_delay * 0.2)))
    return base_delay * multipliers[idx] + jitter


def _any_event_set(events: tuple[threading.Event, ...]) -> bool:
    return any(ev.is_set() for ev in events)


def sleep_with_stop(
    seconds: float,
    stop_events: tuple[threading.Event, ...] = (),
) -> bool:
    deadline = time.monotonic() + max(0.0, seconds)
    while time.monotonic() < deadline:
        if _any_event_set(stop_events):
            return True
        time.sleep(min(0.5, max(0.0, deadline - time.monotonic())))
    return _any_event_set(stop_events)


def run_subprocess_interruptible(
    args: list[str],
    timeout: int,
    stop_events: tuple[threading.Event, ...] = (),
    env: dict[str, str] | None = None,
) -> tuple[int, str, str, bool, bool]:
    proc = subprocess.Popen(
        args,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
    )
    deadline = time.monotonic() + timeout
    while True:
        if _any_event_set(stop_events):
            proc.terminate()
            try:
                out, err = proc.communicate(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                out, err = proc.communicate()
            return -15, out or "", err or "", True, False

        remaining = deadline - time.monotonic()
        if remaining <= 0:
            proc.terminate()
            try:
                out, err = proc.communicate(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                out, err = proc.communicate()
            return -1, out or "", err or "", False, True

        try:
            out, err = proc.communicate(timeout=min(0.5, remaining))
            return proc.returncode, out or "", err or "", False, False
        except subprocess.TimeoutExpired:
            continue


def get_sra_info(
    srr_id: str,
    max_retries: int = DEFAULT_MAX_RETRIES,
    retry_delay: float = DEFAULT_RETRY_DELAY,
    timeout: int = 120,
    stop_event: threading.Event | None = None,
) -> dict[str, object]:
    stop_events = (stop_event,) if stop_event is not None else ()
    last_error = ""
    for attempt in range(1, max_retries + 1):
        rc, out, err, interrupted, timed_out = run_subprocess_interruptible(
            ["vdb-dump", "--info", srr_id],
            timeout=timeout,
            stop_events=stop_events,
        )
        if interrupted:
            raise InterruptedError(f"vdb-dump --info interrupted for {srr_id}")
        if rc == 0 and out.strip():
            fields: dict[str, str] = {}
            for line in out.splitlines():
                if ":" not in line:
                    continue
                k, v = line.split(":", 1)
                fields[k.strip().lower()] = v.strip()

            remote = fields.get("remote", "")
            path_val = fields.get("path", "")
            url = (
                remote
                if remote.startswith(("http://", "https://"))
                else (path_val if path_val.startswith(("http://", "https://")) else None)
            )
            size_raw = fields.get("size", "").replace(",", "")
            seq_raw = fields.get("seq", "").replace(",", "")
            size = int(size_raw) if size_raw.isdigit() else None
            spots = int(seq_raw) if seq_raw.isdigit() else None
            is_s3 = bool(url and "amazonaws.com" in url)
            return {
                "url": url,
                "is_s3": is_s3,
                "size": size,
                "spots": spots,
            }

        last_error = "timeout" if timed_out else (err or out).strip()
        if attempt < max_retries:
            wait_s = compute_backoff_delay(attempt, retry_delay)
            print(
                f"[WARN] vdb-dump --info failed for {srr_id} ({last_error}). "
                f"Retrying in {wait_s:.1f}s..."
            )
            if sleep_with_stop(wait_s, stop_events):
                raise InterruptedError(f"vdb-dump --info interrupted for {srr_id}")

    raise RuntimeError(
        f"vdb-dump --info failed for {srr_id} after {max_retries} attempts: {last_error}"
    )


def check_disk_space(
    target_dir: Path,
    required_bytes: int,
    safety_factor: float = 1.3,
) -> None:
    target_dir.mkdir(parents=True, exist_ok=True)
    free_bytes = shutil.disk_usage(target_dir).free
    needed_bytes = int(required_bytes * safety_factor)
    if free_bytes < needed_bytes:
        free_gib = free_bytes / (1024**3)
        needed_gib = needed_bytes / (1024**3)
        file_gib = required_bytes / (1024**3)
        raise RuntimeError(
            f"Insufficient free space in {target_dir}: {free_gib:.2f} GiB free, "
            f"need >= {needed_gib:.2f} GiB ({safety_factor:.1f}x of {file_gib:.2f} GiB .sra)"
        )


def _download_chunk(
    url: str,
    dest_dir: Path,
    srr_id: str,
    chunk_idx: int,
    range_start: int,
    range_end: int,
    expected_total_size: int,
    fd: int,
    max_retries: int,
    retry_delay: float,
    chunk_timeout: int,
    stop_events: tuple[threading.Event, ...],
) -> int:
    chunk_len = range_end - range_start + 1
    chunk_tmp = dest_dir / f"{srr_id}.chunk{chunk_idx}.tmp"
    done = 0
    no_progress_failures = 0
    total_attempts = 0
    max_no_progress = max(max_retries + 2, 5)
    max_total_attempts = 25
    last_error = ""

    while done < chunk_len:
        if _any_event_set(stop_events):
            chunk_tmp.unlink(missing_ok=True)
            raise InterruptedError(f"Download interrupted on chunk {chunk_idx}")

        cur_start = range_start + done
        total_attempts += 1
        chunk_tmp.unlink(missing_ok=True)

        cmd = [
            "curl",
            "-sS",
            "-L",
            "--http1.1",
            "--connect-timeout",
            "30",
            "--speed-limit",
            "10240",
            "--speed-time",
            "45",
            "-r",
            f"{cur_start}-{range_end}",
            "-o",
            str(chunk_tmp),
            "-w",
            "%{http_code}",
            url,
        ]
        rc, out, err, interrupted, timed_out = run_subprocess_interruptible(
            cmd,
            timeout=chunk_timeout,
            stop_events=stop_events,
        )
        if interrupted:
            chunk_tmp.unlink(missing_ok=True)
            raise InterruptedError(f"Download interrupted on chunk {chunk_idx}")

        http_code = out.strip()
        valid_status = http_code == "206" or (
            http_code == "200" and cur_start == 0 and range_end == expected_total_size - 1
        )
        got = chunk_tmp.stat().st_size if chunk_tmp.exists() else 0
        made_progress = False

        if valid_status and got > 0 and done + got <= chunk_len:
            try:
                offset = cur_start
                with chunk_tmp.open("rb") as src_f:
                    while True:
                        buf = src_f.read(4 * 1024 * 1024)
                        if not buf:
                            break
                        written = 0
                        while written < len(buf):
                            n = os.pwrite(fd, buf[written:], offset + written)
                            if n <= 0:
                                raise OSError(f"Short pwrite on chunk {chunk_idx}")
                            written += n
                        offset += len(buf)
            finally:
                chunk_tmp.unlink(missing_ok=True)
            done += got
            if done == chunk_len:
                return chunk_len
            if got >= 256 * 1024:
                made_progress = True
        else:
            chunk_tmp.unlink(missing_ok=True)

        if made_progress:
            no_progress_failures = 0
        else:
            no_progress_failures += 1

        last_error = (
            f"timeout after {chunk_timeout}s"
            if timed_out
            else f"rc={rc}, http={http_code}, done={done}/{chunk_len}, err={err.strip()}"
        )
        if no_progress_failures >= max_no_progress or total_attempts >= max_total_attempts:
            raise RuntimeError(
                f"Chunk {chunk_idx} failed for {srr_id} after {total_attempts} attempts ({last_error})"
            )

        wait_s = (
            random.uniform(3.0, 8.0)
            if made_progress
            else compute_backoff_delay(no_progress_failures, retry_delay)
        )
        print(
            f"[WARN] {srr_id} chunk {chunk_idx} incomplete ({last_error}); "
            f"resuming in {wait_s:.1f}s..."
        )
        if sleep_with_stop(wait_s, stop_events):
            raise InterruptedError(f"Download interrupted on chunk {chunk_idx}")

    return chunk_len


def download_sra_from_s3(
    srr_id: str,
    url: str,
    expected_size: int,
    dest_dir: Path,
    connections: int = DEFAULT_DOWNLOAD_CONNECTIONS,
    max_retries: int = DEFAULT_MAX_RETRIES,
    retry_delay: float = DEFAULT_RETRY_DELAY,
    download_timeout: int = DEFAULT_DOWNLOAD_TIMEOUT,
    stop_event: threading.Event | None = None,
) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    final_sra = dest_dir / f"{srr_id}.sra"
    if final_sra.is_file() and final_sra.stat().st_size == expected_size:
        print(f"[{srr_id}] Reusing verified local SRA file: {final_sra}")
        return final_sra
    final_sra.unlink(missing_ok=True)

    check_disk_space(dest_dir, expected_size, safety_factor=1.3)

    ranges: list[tuple[int, int, int]] = []
    idx = 0
    for start in range(0, expected_size, CHUNK_SIZE_BYTES):
        end = min(start + CHUNK_SIZE_BYTES - 1, expected_size - 1)
        ranges.append((idx, start, end))
        idx += 1

    n_chunks = len(ranges)
    workers = min(connections, max(1, n_chunks))
    chunk_timeout = max(300, min(download_timeout, 600))
    abort_event = threading.Event()
    stop_events = (stop_event, abort_event) if stop_event is not None else (abort_event,)

    assembled_tmp = dest_dir / f"{srr_id}.sra.tmp"
    assembled_tmp.unlink(missing_ok=True)
    fd = os.open(assembled_tmp, os.O_RDWR | os.O_CREAT | os.O_TRUNC, 0o644)

    t0 = log_step(
        f"S3 download {srr_id} ({expected_size / 1e9:.2f} GB, {n_chunks} chunks, {workers} connections)"
    )
    done_chunks = 0
    done_bytes = 0
    try:
        os.ftruncate(fd, expected_size)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [
                pool.submit(
                    _download_chunk,
                    url,
                    dest_dir,
                    srr_id,
                    chunk_idx,
                    start,
                    end,
                    expected_size,
                    fd,
                    max_retries,
                    retry_delay,
                    chunk_timeout,
                    stop_events,
                )
                for chunk_idx, start, end in ranges
            ]
            try:
                for fut in as_completed(futures):
                    done_bytes += fut.result()
                    done_chunks += 1
                    if done_chunks == 1 or done_chunks == n_chunks or done_chunks % 10 == 0:
                        elapsed = max((datetime.now() - t0).total_seconds(), 0.001)
                        mb_s = (done_bytes / 1e6) / elapsed
                        print(
                            f"[{srr_id}] S3 progress: {done_chunks}/{n_chunks} chunks "
                            f"({done_bytes / 1e9:.2f}/{expected_size / 1e9:.2f} GB, {mb_s:.2f} MB/s)"
                        )
            except BaseException:
                abort_event.set()
                for pending in futures:
                    pending.cancel()
                raise
    except BaseException:
        os.close(fd)
        assembled_tmp.unlink(missing_ok=True)
        raise

    os.close(fd)
    actual_size = assembled_tmp.stat().st_size
    if actual_size != expected_size:
        assembled_tmp.unlink(missing_ok=True)
        raise RuntimeError(
            f"Size mismatch for {srr_id}.sra: got {actual_size}, expected {expected_size}"
        )

    assembled_tmp.replace(final_sra)
    elapsed = max((datetime.now() - t0).total_seconds(), 0.001)
    mb_s = (expected_size / 1e6) / elapsed
    log_step(f"S3 download {srr_id} ({mb_s:.2f} MB/s)", t0)
    return final_sra


def download_sra_via_prefetch(
    srr_id: str,
    expected_size: int | None,
    dest_dir: Path,
    max_retries: int = DEFAULT_MAX_RETRIES,
    retry_delay: float = DEFAULT_RETRY_DELAY,
    download_timeout: int = DEFAULT_DOWNLOAD_TIMEOUT,
    stop_event: threading.Event | None = None,
) -> Path:
    if shutil.which("prefetch") is None:
        raise RuntimeError("prefetch not found in PATH for fallback download")

    dest_dir.mkdir(parents=True, exist_ok=True)
    final_sra = dest_dir / f"{srr_id}.sra"
    if final_sra.is_file() and (
        expected_size is None or final_sra.stat().st_size == expected_size
    ):
        return final_sra
    final_sra.unlink(missing_ok=True)

    if expected_size is not None:
        check_disk_space(dest_dir, expected_size, safety_factor=1.8)

    stop_events = (stop_event,) if stop_event is not None else ()
    prefetch_dir = dest_dir / "prefetch_out"
    last_error = ""

    for attempt in range(1, max_retries + 1):
        prefetch_dir.mkdir(parents=True, exist_ok=True)
        t0 = log_step(f"prefetch fallback {srr_id} (attempt {attempt}/{max_retries})")
        rc, out, err, interrupted, timed_out = run_subprocess_interruptible(
            ["prefetch", "--max-size", "200G", "-O", str(prefetch_dir), srr_id],
            timeout=download_timeout,
            stop_events=stop_events,
        )
        if interrupted:
            raise InterruptedError(f"prefetch interrupted for {srr_id}")

        if rc == 0:
            candidates = [
                prefetch_dir / srr_id / f"{srr_id}.sra",
                prefetch_dir / f"{srr_id}.sra",
                *sorted(prefetch_dir.rglob("*.sra")),
            ]
            found = next((p for p in candidates if p.is_file()), None)
            if found is not None:
                if expected_size is not None and found.stat().st_size != expected_size:
                    last_error = (
                        f"size mismatch: got {found.stat().st_size}, expected {expected_size}"
                    )
                else:
                    found.replace(final_sra)
                    shutil.rmtree(prefetch_dir, ignore_errors=True)
                    log_step(f"prefetch fallback {srr_id}", t0)
                    return final_sra
            else:
                last_error = f"no .sra file found under {prefetch_dir}"
        else:
            last_error = (
                f"timeout after {download_timeout}s"
                if timed_out
                else (err or out).strip()
            )

        if attempt < max_retries:
            wait_s = compute_backoff_delay(attempt, retry_delay)
            print(
                f"[WARN] prefetch failed for {srr_id} ({last_error}). "
                f"Retrying in {wait_s:.1f}s..."
            )
            if sleep_with_stop(wait_s, stop_events):
                raise InterruptedError(f"prefetch interrupted for {srr_id}")

    raise RuntimeError(
        f"prefetch failed for {srr_id} after {max_retries} attempts: {last_error}"
    )


def prepare_local_sra(
    srr_id: str,
    dest_dir: Path,
    connections: int = DEFAULT_DOWNLOAD_CONNECTIONS,
    max_retries: int = DEFAULT_MAX_RETRIES,
    retry_delay: float = DEFAULT_RETRY_DELAY,
    download_timeout: int = DEFAULT_DOWNLOAD_TIMEOUT,
    stop_event: threading.Event | None = None,
) -> tuple[Path, dict[str, object]]:
    info = get_sra_info(
        srr_id=srr_id,
        max_retries=max_retries,
        retry_delay=retry_delay,
        stop_event=stop_event,
    )
    url = info.get("url")
    expected_size = info.get("size")
    if info.get("is_s3") and isinstance(url, str) and isinstance(expected_size, int):
        sra_path = download_sra_from_s3(
            srr_id=srr_id,
            url=url,
            expected_size=expected_size,
            dest_dir=dest_dir,
            connections=connections,
            max_retries=max_retries,
            retry_delay=retry_delay,
            download_timeout=download_timeout,
            stop_event=stop_event,
        )
        return sra_path, info

    print(f"[{srr_id}] No direct S3 URL from vdb-dump --info; falling back to prefetch.")
    sra_path = download_sra_via_prefetch(
        srr_id=srr_id,
        expected_size=expected_size if isinstance(expected_size, int) else None,
        dest_dir=dest_dir,
        max_retries=max_retries,
        retry_delay=retry_delay,
        download_timeout=download_timeout,
        stop_event=stop_event,
    )
    return sra_path, info


def download_spot_block(
    srr_id: str,
    start_spot: int,
    n_spots: int,
    output_root: Path,
    include_technical: bool = False,
    use_gzip: bool = False,
    max_retries: int = DEFAULT_MAX_RETRIES,
    retry_delay: float = DEFAULT_RETRY_DELAY,
    temp_dir: Path | None = None,
    local_sra_path: Path | None = None,
    timeout: int = DEFAULT_FASTQ_DUMP_TIMEOUT,
    stop_event: threading.Event | None = None,
) -> tuple[Path, str]:
    end_spot = start_spot + n_spots - 1
    block_name = f"block_{start_spot:09d}_{end_spot:09d}"
    block_dir = output_root / block_name
    target = str(local_sra_path.resolve()) if local_sra_path is not None else srr_id

    args = [
        "fastq-dump",
        target,
        "--split-files",
        "-N",
        str(start_spot),
        "-X",
        str(end_spot),
        "-O",
        str(block_dir),
    ]
    if include_technical:
        args.append("--include-technical")
    if use_gzip:
        args.append("--gzip")

    env = None
    if temp_dir is not None:
        temp_dir.mkdir(parents=True, exist_ok=True)
        env = os.environ.copy()
        env["TMPDIR"] = str(temp_dir)

    stop_events = (stop_event,) if stop_event is not None else ()
    last_error = ""
    for attempt in range(1, max_retries + 1):
        if block_dir.exists():
            shutil.rmtree(block_dir)
        block_dir.mkdir(parents=True, exist_ok=True)

        source_label = "local .sra" if local_sra_path is not None else srr_id
        t0 = log_step(
            f"fastq-dump ({source_label}) spots {start_spot:,}-{end_spot:,} "
            f"(attempt {attempt}/{max_retries})"
        )
        rc, out, err, interrupted, timed_out = run_subprocess_interruptible(
            args,
            timeout=timeout,
            stop_events=stop_events,
            env=env,
        )
        if interrupted:
            shutil.rmtree(block_dir, ignore_errors=True)
            raise InterruptedError(f"fastq-dump interrupted for {srr_id} ({block_name})")
        if rc == 0:
            log_step(f"fastq-dump {block_name}", t0)
            return block_dir, block_name

        last_error = f"timeout after {timeout}s" if timed_out else (err or out).strip()
        if attempt < max_retries:
            wait_s = compute_backoff_delay(attempt, retry_delay)
            print(
                f"[WARN] fastq-dump failed ({rc}): {last_error}. "
                f"Retrying in {wait_s:.1f}s..."
            )
            if sleep_with_stop(wait_s, stop_events):
                shutil.rmtree(block_dir, ignore_errors=True)
                raise InterruptedError(f"fastq-dump interrupted for {srr_id} ({block_name})")

    raise RuntimeError(
        f"fastq-dump failed for {srr_id} ({block_name}) after {max_retries} attempts:\n{last_error}"
    )


def select_block_fastqs(
    block_dir: Path,
    srr_id: str,
    use_gzip: bool,
    read_mode: str,
) -> list[Path]:
    suffix = ".fastq.gz" if use_gzip else ".fastq"
    existing = sorted(p for p in block_dir.glob(f"{srr_id}*{suffix}") if p.is_file())
    if not existing or all(p.stat().st_size == 0 for p in existing):
        return []

    r1 = block_dir / f"{srr_id}_1{suffix}"
    r2 = block_dir / f"{srr_id}_2{suffix}"
    single = block_dir / f"{srr_id}{suffix}"

    if read_mode == "both":
        if r1.is_file() and r2.is_file():
            return [r1, r2]
        if r1.is_file():
            print(f"[{srr_id}] Only R1 found in {block_dir.name}; aligning as single-end.")
            return [r1]
        if r2.is_file():
            print(f"[{srr_id}] Only R2 found in {block_dir.name}; aligning as single-end.")
            return [r2]
        if single.is_file():
            print(f"[{srr_id}] Single FASTQ found in {block_dir.name}; aligning as single-end.")
            return [single]
        raise FileNotFoundError(f"No matching FASTQ files found in {block_dir}")

    if read_mode == "r1":
        if r1.is_file():
            return [r1]
        raise FileNotFoundError(f"Expected R1 file not found: {r1}")

    if read_mode == "r2":
        if r2.is_file():
            return [r2]
        raise FileNotFoundError(f"Expected R2 file not found: {r2}")

    if read_mode == "single":
        if single.is_file():
            return [single]
        if r1.is_file() and not r2.is_file():
            return [r1]
        raise FileNotFoundError(f"Expected single-end FASTQ not found in {block_dir}")

    raise ValueError(f"Invalid read_mode: {read_mode}")


