import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import os
from pathlib import Path
import shutil
import tempfile
import threading
import time
import uuid

from mt_miner.alignment import align_block, filter_sam_against_nuclear, sam2bam
from mt_miner.config import (
    DEFAULT_BLOCK_SIZE,
    DEFAULT_DOWNLOAD_TIMEOUT,
    DEFAULT_MAX_RETRIES,
    DEFAULT_NUCLEAR_REF_FASTA,
    DEFAULT_REF_FASTA,
    DEFAULT_RETRY_DELAY,
    DEFAULT_THREADS,
    MAX_DOWNLOAD_CONNECTIONS,
    VALID_READ_MODES,
)
from mt_miner.coverage import coverage_bam
from mt_miner.sra_io import (
    CHUNK_SIZE_BYTES,
    _download_chunk,
    assert_accession,
    check_disk_space,
    count_fastq_reads,
    download_spot_block,
    ensure_tools,
    get_fasta_contigs,
    get_sra_info,
    prepare_local_sra,
    select_block_fastqs,
)


def _make_isolated_vdb_settings(trial_dir: Path) -> Path:
    src = Path.home() / ".ncbi" / "user-settings.mkfg"
    lines: list[str] = []
    if src.is_file():
        with src.open("r", encoding="utf-8", errors="replace") as f:
            for line in f:
                stripped = line.strip()
                if stripped.startswith("/repository/user/cache-disabled"):
                    continue
                if stripped.startswith("/repository/user/main/public/root"):
                    continue
                lines.append(line.rstrip("\n"))
    if not any(line.strip().startswith("/LIBS/GUID") for line in lines):
        lines.append(f'/LIBS/GUID = "{uuid.uuid4()}"')
    vdb_cache = trial_dir / "vdb_cache"
    vdb_cache.mkdir(parents=True, exist_ok=True)
    lines.append('/repository/user/cache-disabled = "true"')
    lines.append(f'/repository/user/main/public/root = "{vdb_cache}"')
    cfg_path = trial_dir / "user-settings.mkfg"
    cfg_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return cfg_path


def benchmark_raw_s3_partial(
    srr_id: str,
    url: str,
    expected_size: int,
    pct: float,
    connections: int,
    trial_dir: Path,
    max_retries: int,
    retry_delay: float,
    download_timeout: int,
) -> tuple[int, float]:
    target_bytes = max(1, min(expected_size, round(expected_size * pct / 100.0)))
    trial_dir.mkdir(parents=True, exist_ok=True)
    check_disk_space(trial_dir, target_bytes, safety_factor=1.2)

    ranges: list[tuple[int, int, int]] = []
    idx = 0
    for start in range(0, target_bytes, CHUNK_SIZE_BYTES):
        end = min(start + CHUNK_SIZE_BYTES - 1, target_bytes - 1)
        ranges.append((idx, start, end))
        idx += 1

    workers = min(connections, max(1, len(ranges)))
    chunk_timeout = max(300, min(download_timeout, 600))
    abort_event = threading.Event()
    stop_events = (abort_event,)

    tmp_file = trial_dir / f"{srr_id}_pct{pct:g}_c{connections}.sra.part"
    tmp_file.unlink(missing_ok=True)
    fd = os.open(tmp_file, os.O_RDWR | os.O_CREAT | os.O_TRUNC, 0o644)

    t0 = time.perf_counter()
    try:
        os.ftruncate(fd, target_bytes)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [
                pool.submit(
                    _download_chunk,
                    url,
                    trial_dir,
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
                    fut.result()
            except BaseException:
                abort_event.set()
                for pending in futures:
                    pending.cancel()
                raise
        os.close(fd)
        fd = -1
        actual_size = tmp_file.stat().st_size
        if actual_size != target_bytes:
            raise RuntimeError(f"Expected {target_bytes} bytes, got {actual_size}")
        elapsed = time.perf_counter() - t0
        return target_bytes, elapsed
    finally:
        if fd >= 0:
            os.close(fd)
        tmp_file.unlink(missing_ok=True)


def benchmark_spot_extraction(
    srr_id: str,
    target_spots: int,
    block_size: int,
    trial_dir: Path,
    local_sra_path: Path | None,
    read_mode: str,
    with_align: bool,
    ref_fasta: Path,
    nuclear_ref_fasta: Path | None,
    mt_contigs: set[str],
    threads: int,
    max_retries: int,
    retry_delay: float,
) -> tuple[float, float, int]:
    fastq_root = trial_dir / "fastq"
    work_dir = trial_dir / "work"
    fastq_root.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    prev_ncbi_settings = os.environ.get("NCBI_SETTINGS")
    if local_sra_path is None:
        cfg_path = _make_isolated_vdb_settings(trial_dir)
        os.environ["NCBI_SETTINGS"] = str(cfg_path)

    extract_s = 0.0
    align_s = 0.0
    reads_processed = 0
    start_spot = 1

    try:
        while start_spot <= target_spots:
            n_spots = min(block_size, target_spots - start_spot + 1)
            t_ext = time.perf_counter()
            block_dir, block_name = download_spot_block(
                srr_id=srr_id,
                start_spot=start_spot,
                n_spots=n_spots,
                output_root=fastq_root,
                include_technical=False,
                use_gzip=False,
                max_retries=max_retries,
                retry_delay=retry_delay,
                temp_dir=trial_dir,
                local_sra_path=local_sra_path,
            )
            extract_s += time.perf_counter() - t_ext

            selected_fastqs = select_block_fastqs(block_dir, srr_id, False, read_mode)
            if not selected_fastqs:
                shutil.rmtree(block_dir, ignore_errors=True)
                break

            reads_in_block = count_fastq_reads(selected_fastqs[0])
            reads_processed += reads_in_block

            if with_align and reads_in_block > 0:
                t_aln = time.perf_counter()
                sam_path = align_block(
                    fastq_paths=selected_fastqs,
                    ref_fasta=ref_fasta,
                    sam_file_path=work_dir / "temp_align.sam",
                    block_name=block_name,
                    srr_id=srr_id,
                    threads=threads,
                    quiet=True,
                )
                if nuclear_ref_fasta is not None:
                    sam_path, _, _ = filter_sam_against_nuclear(
                        mt_sam_path=sam_path,
                        nuclear_ref_fasta=nuclear_ref_fasta,
                        mt_contigs=mt_contigs,
                        work_dir=work_dir,
                        block_name=block_name,
                        srr_id=srr_id,
                        threads=threads,
                        quiet=True,
                    )
                bam_path = sam2bam(
                    sam_file_path=sam_path,
                    temp_unsorted_bam=work_dir / "temp_unsorted.bam",
                    out_bam_path=work_dir / f"{block_name}.bam",
                    block_name=block_name,
                    srr_id=srr_id,
                    gse=None,
                    threads=threads,
                )
                sam_path.unlink(missing_ok=True)
                cov_path = coverage_bam(
                    bam_file_path=bam_path,
                    depth_file_path=work_dir / "coverage.txt",
                    block_name=block_name,
                )
                align_s += time.perf_counter() - t_aln
                bam_path.unlink(missing_ok=True)
                cov_path.unlink(missing_ok=True)

            shutil.rmtree(block_dir, ignore_errors=True)
            if reads_in_block < n_spots:
                break
            start_spot += n_spots

        return extract_s, align_s, reads_processed
    finally:
        if local_sra_path is None:
            if prev_ncbi_settings is None:
                os.environ.pop("NCBI_SETTINGS", None)
            else:
                os.environ["NCBI_SETTINGS"] = prev_ncbi_settings


def write_results_tsv(out_path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")
    fieldnames = list(rows[0].keys())
    with tmp_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    tmp_path.replace(out_path)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--srr", required=True)
    parser.add_argument(
        "--percentages",
        type=float,
        nargs="+",
        default=[5.0, 10.0, 25.0, 50.0, 100.0],
    )
    parser.add_argument(
        "--connections",
        type=int,
        nargs="+",
        default=[1, 2, 4, 6],
    )
    parser.add_argument(
        "--mode",
        choices=["all", "raw-s3", "stream", "local"],
        default="all",
    )
    parser.add_argument("--block-size", type=int, default=DEFAULT_BLOCK_SIZE)
    parser.add_argument("--threads", type=int, default=DEFAULT_THREADS)
    parser.add_argument("--read-mode", default="both", choices=list(VALID_READ_MODES))
    parser.add_argument("--with-align", action="store_true")
    parser.add_argument("--ref-fasta", default=DEFAULT_REF_FASTA)
    parser.add_argument("--nuclear-ref-fasta", default=DEFAULT_NUCLEAR_REF_FASTA)
    parser.add_argument("--skip-nuclear-filter", action="store_true")
    parser.add_argument("--max-retries", type=int, default=DEFAULT_MAX_RETRIES)
    parser.add_argument("--retry-delay", type=float, default=DEFAULT_RETRY_DELAY)
    parser.add_argument("--download-timeout", type=int, default=DEFAULT_DOWNLOAD_TIMEOUT)
    parser.add_argument("--temp-dir", default=None)
    parser.add_argument("--out-tsv", default=None)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    srr_id = assert_accession(args.srr)

    for pct in args.percentages:
        if not (0.0 < pct <= 100.0):
            raise ValueError(f"Percentage must be in (0, 100], got: {pct}")
    for conn in args.connections:
        if not (1 <= conn <= MAX_DOWNLOAD_CONNECTIONS):
            raise ValueError(f"Connections must be in 1..{MAX_DOWNLOAD_CONNECTIONS}, got: {conn}")

    ensure_tools()
    ref_path = Path(args.ref_fasta)
    nuclear_ref_path = (
        Path(args.nuclear_ref_fasta)
        if (args.with_align and not args.skip_nuclear_filter and args.nuclear_ref_fasta)
        else None
    )
    mt_contigs = get_fasta_contigs(ref_path) if args.with_align else set()

    info = get_sra_info(
        srr_id=srr_id,
        max_retries=args.max_retries,
        retry_delay=args.retry_delay,
    )
    url = info.get("url")
    is_s3 = bool(info.get("is_s3"))
    total_size = info.get("size") if isinstance(info.get("size"), int) else None
    total_spots = info.get("spots") if isinstance(info.get("spots"), int) else None

    print(
        f"[INFO] srr={srr_id} is_s3={is_s3} "
        f"size_gb={f'{total_size / 1e9:.3f}' if total_size else 'N/A'} "
        f"spots={f'{total_spots:,}' if total_spots else 'N/A'}"
    )

    out_tsv = Path(args.out_tsv) if args.out_tsv else Path(f"benchmark_{srr_id}.tsv")
    owned_temp: Path | None = None
    if args.temp_dir is not None:
        base_temp = Path(args.temp_dir)
        base_temp.mkdir(parents=True, exist_ok=True)
    else:
        owned_temp = Path(tempfile.mkdtemp(prefix=f"mt_bench_{srr_id}_"))
        base_temp = owned_temp

    rows: list[dict[str, object]] = []
    best_conn = args.connections[0]
    best_mb_s = -1.0

    try:
        if args.mode in ("all", "raw-s3"):
            if not (is_s3 and isinstance(url, str) and total_size is not None):
                print(f"[WARN] {srr_id} has no direct S3 URL/size; skipping raw-s3 trials.")
            else:
                for conn in args.connections:
                    for pct in args.percentages:
                        trial_dir = base_temp / f"raw_c{conn}_p{pct:g}"
                        try:
                            n_bytes, dl_s = benchmark_raw_s3_partial(
                                srr_id=srr_id,
                                url=url,
                                expected_size=total_size,
                                pct=pct,
                                connections=conn,
                                trial_dir=trial_dir,
                                max_retries=args.max_retries,
                                retry_delay=args.retry_delay,
                                download_timeout=args.download_timeout,
                            )
                            mb_s = (n_bytes / 1e6) / max(dl_s, 1e-6)
                            if pct == max(args.percentages) and mb_s > best_mb_s:
                                best_mb_s = mb_s
                                best_conn = conn
                            row = {
                                "srr": srr_id,
                                "mode": "raw_s3",
                                "connections": conn,
                                "pct": pct,
                                "bytes_downloaded": n_bytes,
                                "target_spots": "",
                                "reads_processed": "",
                                "download_s": f"{dl_s:.3f}",
                                "extract_s": "0.000",
                                "align_s": "0.000",
                                "total_s": f"{dl_s:.3f}",
                                "download_mb_s": f"{mb_s:.2f}",
                            }
                            rows.append(row)
                            write_results_tsv(out_tsv, rows)
                            print(
                                f"[raw_s3] conn={conn} pct={pct:g}% "
                                f"bytes={n_bytes / 1e6:.1f}MB time={dl_s:.2f}s ({mb_s:.2f} MB/s)"
                            )
                        finally:
                            shutil.rmtree(trial_dir, ignore_errors=True)

        if args.mode in ("all", "stream"):
            if total_spots is None:
                raise RuntimeError(f"Could not determine total spots for {srr_id}")
            for pct in args.percentages:
                target_spots = max(1, round(total_spots * pct / 100.0))
                trial_dir = base_temp / f"stream_p{pct:g}"
                try:
                    extract_s, align_s, reads = benchmark_spot_extraction(
                        srr_id=srr_id,
                        target_spots=target_spots,
                        block_size=args.block_size,
                        trial_dir=trial_dir,
                        local_sra_path=None,
                        read_mode=args.read_mode,
                        with_align=args.with_align,
                        ref_fasta=ref_path,
                        nuclear_ref_fasta=nuclear_ref_path,
                        mt_contigs=mt_contigs,
                        threads=args.threads,
                        max_retries=args.max_retries,
                        retry_delay=args.retry_delay,
                    )
                    total_s = extract_s + align_s
                    row = {
                        "srr": srr_id,
                        "mode": "stream",
                        "connections": "",
                        "pct": pct,
                        "bytes_downloaded": "",
                        "target_spots": target_spots,
                        "reads_processed": reads,
                        "download_s": "0.000",
                        "extract_s": f"{extract_s:.3f}",
                        "align_s": f"{align_s:.3f}",
                        "total_s": f"{total_s:.3f}",
                        "download_mb_s": "",
                    }
                    rows.append(row)
                    write_results_tsv(out_tsv, rows)
                    print(
                        f"[stream] pct={pct:g}% spots={target_spots:,} "
                        f"extract={extract_s:.2f}s align={align_s:.2f}s total={total_s:.2f}s"
                    )
                finally:
                    shutil.rmtree(trial_dir, ignore_errors=True)

        if args.mode in ("all", "local"):
            if total_spots is None:
                raise RuntimeError(f"Could not determine total spots for {srr_id}")
            local_cache_dir = base_temp / "local_sra"
            try:
                t_dl = time.perf_counter()
                local_sra_path, _ = prepare_local_sra(
                    srr_id=srr_id,
                    dest_dir=local_cache_dir,
                    connections=best_conn,
                    max_retries=args.max_retries,
                    retry_delay=args.retry_delay,
                    download_timeout=args.download_timeout,
                )
                full_dl_s = time.perf_counter() - t_dl
                full_bytes = local_sra_path.stat().st_size
                full_mb_s = (full_bytes / 1e6) / max(full_dl_s, 1e-6)
                print(
                    f"[local_sra_download] conn={best_conn} bytes={full_bytes / 1e6:.1f}MB "
                    f"time={full_dl_s:.2f}s ({full_mb_s:.2f} MB/s)"
                )

                for pct in args.percentages:
                    target_spots = max(1, round(total_spots * pct / 100.0))
                    trial_dir = base_temp / f"local_p{pct:g}"
                    try:
                        extract_s, align_s, reads = benchmark_spot_extraction(
                            srr_id=srr_id,
                            target_spots=target_spots,
                            block_size=args.block_size,
                            trial_dir=trial_dir,
                            local_sra_path=local_sra_path,
                            read_mode=args.read_mode,
                            with_align=args.with_align,
                            ref_fasta=ref_path,
                            nuclear_ref_fasta=nuclear_ref_path,
                            mt_contigs=mt_contigs,
                            threads=args.threads,
                            max_retries=args.max_retries,
                            retry_delay=args.retry_delay,
                        )
                        total_s = full_dl_s + extract_s + align_s
                        row = {
                            "srr": srr_id,
                            "mode": "local_sra",
                            "connections": best_conn,
                            "pct": pct,
                            "bytes_downloaded": full_bytes,
                            "target_spots": target_spots,
                            "reads_processed": reads,
                            "download_s": f"{full_dl_s:.3f}",
                            "extract_s": f"{extract_s:.3f}",
                            "align_s": f"{align_s:.3f}",
                            "total_s": f"{total_s:.3f}",
                            "download_mb_s": f"{full_mb_s:.2f}",
                        }
                        rows.append(row)
                        write_results_tsv(out_tsv, rows)
                        print(
                            f"[local_sra] conn={best_conn} pct={pct:g}% spots={target_spots:,} "
                            f"dl={full_dl_s:.2f}s extract={extract_s:.2f}s "
                            f"align={align_s:.2f}s total={total_s:.2f}s"
                        )
                    finally:
                        shutil.rmtree(trial_dir, ignore_errors=True)
            finally:
                shutil.rmtree(local_cache_dir, ignore_errors=True)

        print(f"Saved benchmark results to: {out_tsv}")
    finally:
        if owned_temp is not None:
            shutil.rmtree(owned_temp, ignore_errors=True)


if __name__ == "__main__":
    main()


    