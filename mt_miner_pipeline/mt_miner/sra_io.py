from datetime import datetime
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import time

from mt_miner.config import REQUIRED_TOOLS, ROWS_PER_READ_FASTQ, SRR_PATTERN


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
) -> dict[str, Path]:
    work_dir = processed_root / gse / srr_id if gse else processed_root / srr_id
    all_slices_dir = work_dir / "cumulative_slices"
    curr_slice_dir = work_dir / "last_slice"
    prev_slice_dir = work_dir / "prev_slice"
    blocks_dir = work_dir / "blocks" if keep_bam else curr_slice_dir
    fastq_root = work_dir / "fastq" if keep_fastq else curr_slice_dir

    for folder in (all_slices_dir, curr_slice_dir, prev_slice_dir, blocks_dir, fastq_root):
        folder.mkdir(parents=True, exist_ok=True)

    return {
        "work_dir": work_dir,
        "all_slices_dir": all_slices_dir,
        "curr_slice_dir": curr_slice_dir,
        "prev_slice_dir": prev_slice_dir,
        "blocks_dir": blocks_dir,
        "fastq_root": fastq_root,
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


def download_spot_block(
    srr_id: str,
    start_spot: int,
    n_spots: int,
    output_root: Path,
    include_technical: bool = False,
    use_gzip: bool = False,
    max_retries: int = 3,
    retry_delay: float = 5.0,
    temp_dir: Path | None = None,
) -> tuple[Path, str]:
    end_spot = start_spot + n_spots - 1
    block_name = f"block_{start_spot:09d}_{end_spot:09d}"
    block_dir = output_root / block_name

    args = [
        "fastq-dump",
        srr_id,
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

    last_error = ""
    for attempt in range(1, max_retries + 1):
        if block_dir.exists():
            shutil.rmtree(block_dir)
        block_dir.mkdir(parents=True, exist_ok=True)

        t0 = log_step(
            f"fastq-dump {srr_id} spots {start_spot:,}-{end_spot:,} (attempt {attempt}/{max_retries})"
        )
        res = subprocess.run(args, capture_output=True, text=True, check=False, env=env)
        if res.returncode == 0:
            log_step(f"fastq-dump {block_name}", t0)
            return block_dir, block_name

        last_error = (res.stderr or res.stdout).strip()
        if attempt < max_retries:
            print(f"[WARN] fastq-dump failed ({res.returncode}): {last_error}. Retrying in {retry_delay}s...")
            time.sleep(retry_delay)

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



