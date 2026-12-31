#!/usr/bin/env python3
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys

from mt_miner.config import (
    DEFAULT_BLOCK_SIZE,
    DEFAULT_CHECKPOINT_INTERVAL,
    DEFAULT_CONDA_ENV,
    DEFAULT_CONDA_SH,
    DEFAULT_DOWNLOAD_CONNECTIONS,
    DEFAULT_DOWNLOAD_TIMEOUT,
    DEFAULT_EXCLUDE_EDGES,
    DEFAULT_MAX_PARALLEL,
    DEFAULT_MAX_RETRIES,
    DEFAULT_MEM,
    DEFAULT_MIN_DEPTH,
    DEFAULT_NUCLEAR_REF_FASTA,
    DEFAULT_PARTITION,
    DEFAULT_PLATEAU_A,
    DEFAULT_PROCESSED_ROOT,
    DEFAULT_REF_FASTA,
    DEFAULT_RESULTS_ROOT,
    DEFAULT_RETRY_DELAY,
    DEFAULT_SLURM_SIGNAL,
    DEFAULT_THREADS,
    DEFAULT_TIME,
    VALID_READ_MODES,
)
from mt_miner.metadata import fetch_and_save_study_metadata


def _has_sbatch_flag(extra_args: list[str], prefixes: tuple[str, ...]) -> bool:
    for arg in extra_args:
        for prefix in prefixes:
            if arg == prefix or arg.startswith(prefix + "="):
                return True
    return False


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Fetch SRA runinfo and GEO clinical metadata for a GSE accession, "
            "save metadata tables, and submit a SLURM array job running slurm_worker.sbatch. "
            "Any unrecognized flags are forwarded directly to sbatch."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    study_group = parser.add_argument_group("Study & Output Arguments")
    study_group.add_argument(
        "gse",
        metavar="GSE",
        help="GEO Series accession to process (e.g., GSE294300). Required.",
    )
    study_group.add_argument(
        "--out-gse",
        default=None,
        metavar="NAME",
        help="Output directory name under --processed-root.",
    )
    study_group.add_argument(
        "--max-parallel",
        type=int,
        default=DEFAULT_MAX_PARALLEL,
        metavar="INT",
        help="Maximum number of concurrent SLURM array tasks.",
    )
    study_group.add_argument(
        "--processed-root",
        default=DEFAULT_PROCESSED_ROOT,
        metavar="DIR",
        help="Root directory for processed outputs and metadata files.",
    )
    study_group.add_argument(
        "--results-root",
        default=DEFAULT_RESULTS_ROOT,
        metavar="DIR",
        help="Root directory for SLURM log files and SRR lists.",
    )

    pipe_group = parser.add_argument_group("Forwarded Pipeline Options")
    pipe_group.add_argument(
        "--keep-fastq",
        action="store_true",
        help="Keep extracted FASTQ blocks under <out-gse>/<srr>/fastq.",
    )
    pipe_group.add_argument(
        "--keep-bam",
        action="store_true",
        help="Keep per-block and cumulative BAM files after completion.",
    )
    pipe_group.add_argument(
        "--block-size",
        type=int,
        default=DEFAULT_BLOCK_SIZE,
        metavar="INT",
        help="Number of SRA spots extracted per iteration.",
    )
    pipe_group.add_argument(
        "--min-depth",
        type=int,
        default=DEFAULT_MIN_DEPTH,
        metavar="INT",
        help="Minimum coverage depth for a position to count as covered.",
    )
    pipe_group.add_argument(
        "--a",
        type=int,
        default=DEFAULT_PLATEAU_A,
        metavar="INT",
        help="Minimum newly covered positions (>= --min-depth) per iteration to continue.",
    )
    pipe_group.add_argument(
        "--max-blocks",
        type=int,
        default=None,
        metavar="INT",
        help="Optional hard cap on number of blocks processed per SRR.",
    )
    pipe_group.add_argument(
        "--target-median-depth",
        type=float,
        default=None,
        metavar="FLOAT",
        help="Optional early-stop target median depth.",
    )
    pipe_group.add_argument(
        "--target-covered-pct",
        type=float,
        default=None,
        metavar="PCT",
        help="Optional early-stop percentage (0-100) of bases >= --min-depth.",
    )
    pipe_group.add_argument(
        "--exclude-edges",
        type=int,
        default=DEFAULT_EXCLUDE_EDGES,
        metavar="BP",
        help="Bases excluded from each linear end of chrM during plateau and target checks.",
    )
    pipe_group.add_argument(
        "--download-connections",
        type=int,
        default=DEFAULT_DOWNLOAD_CONNECTIONS,
        metavar="INT",
        help="Parallel HTTP range connections per task for S3 .sra download (1-6).",
    )
    pipe_group.add_argument(
        "--download-timeout",
        type=int,
        default=DEFAULT_DOWNLOAD_TIMEOUT,
        metavar="SEC",
        help="Per-attempt timeout in seconds for download calls.",
    )
    pipe_group.add_argument(
        "--max-retries",
        type=int,
        default=DEFAULT_MAX_RETRIES,
        metavar="INT",
        help="Maximum consecutive retry attempts on failure.",
    )
    pipe_group.add_argument(
        "--retry-delay",
        type=float,
        default=DEFAULT_RETRY_DELAY,
        metavar="SEC",
        help="Base backoff delay in seconds.",
    )
    pipe_group.add_argument(
        "--checkpoint-interval",
        type=int,
        default=DEFAULT_CHECKPOINT_INTERVAL,
        metavar="INT",
        help="Refresh cum_pileup.txt and nucleotide_counts.tsv every N blocks.",
    )
    pipe_group.add_argument(
        "--no-resume",
        action="store_true",
        help="Ignore existing checkpoint.json and start from block 1.",
    )
    pipe_group.add_argument(
        "--read-mode",
        default="both",
        choices=list(VALID_READ_MODES),
        help="FASTQ read selection mode: 'both', 'r1', 'r2', or 'single'.",
    )
    pipe_group.add_argument(
        "--ref-fasta",
        default=DEFAULT_REF_FASTA,
        metavar="FASTA",
        help="Path to the BWA-indexed mitochondrial reference FASTA.",
    )
    pipe_group.add_argument(
        "--nuclear-ref-fasta",
        default=DEFAULT_NUCLEAR_REF_FASTA,
        metavar="FASTA",
        help="Path to the BWA-indexed nuclear reference FASTA.",
    )
    pipe_group.add_argument(
        "--skip-nuclear-filter",
        action="store_true",
        help="Disable alignment score comparison against the nuclear genome.",
    )
    pipe_group.add_argument(
        "--include-technical",
        action="store_true",
        help="Pass --include-technical to fastq-dump.",
    )
    pipe_group.add_argument(
        "--verbose",
        action="store_true",
        help="Show stderr output from bwa and bcftools in SLURM logs.",
    )

    slurm_group = parser.add_argument_group("SLURM / Environment Options")
    slurm_group.add_argument(
        "-p",
        "--partition",
        default=DEFAULT_PARTITION,
        metavar="PARTITION",
        help="SLURM partition name.",
    )
    slurm_group.add_argument(
        "-c",
        "--cpus-per-task",
        type=int,
        default=DEFAULT_THREADS,
        metavar="INT",
        help="Number of CPUs per SLURM array task.",
    )
    slurm_group.add_argument(
        "--mem",
        default=DEFAULT_MEM,
        metavar="SIZE",
        help="Memory allocation per SLURM array task.",
    )
    slurm_group.add_argument(
        "-t",
        "--time",
        default=DEFAULT_TIME,
        metavar="HH:MM:SS",
        help="Wall-clock time limit per SLURM array task.",
    )
    slurm_group.add_argument(
        "-J",
        "--job-name",
        default=None,
        metavar="NAME",
        help="SLURM job name.",
    )
    slurm_group.add_argument(
        "-o",
        "--output",
        default=None,
        metavar="PATH",
        help="SLURM stdout log pattern.",
    )
    slurm_group.add_argument(
        "-e",
        "--error",
        default=None,
        metavar="PATH",
        help="SLURM stderr log pattern.",
    )
    slurm_group.add_argument(
        "--conda-sh",
        default=DEFAULT_CONDA_SH,
        metavar="PATH",
        help="Path to conda.sh sourced by the SLURM worker.",
    )
    slurm_group.add_argument(
        "--conda-env",
        default=DEFAULT_CONDA_ENV,
        metavar="ENV",
        help="Conda environment name activated by the SLURM worker.",
    )
    slurm_group.add_argument(
        "--dry-run",
        action="store_true",
        help="Fetch metadata and print the sbatch command without submitting.",
    )
    pipe_group.add_argument(
        "--skip-metadata",
        action="store_true",
        help="Skip writing per-SRR metadata files inside each SRR directory.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    if len(sys.argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)

    args, sbatch_extra_args = parser.parse_known_args()
    if sbatch_extra_args and sbatch_extra_args[0] == "--":
        sbatch_extra_args = sbatch_extra_args[1:]

    if args.max_parallel <= 0:
        parser.error(f"--max-parallel must be a positive integer, got: {args.max_parallel}")
    if args.cpus_per_task <= 0:
        parser.error(f"--cpus-per-task must be a positive integer, got: {args.cpus_per_task}")

    gse = args.gse.strip().upper()
    out_gse = args.out_gse if args.out_gse else gse
    processed_root = Path(args.processed_root)
    results_root = Path(args.results_root)

    script_dir = Path(__file__).resolve().parent
    worker_script = script_dir / "slurm_worker.sbatch"
    run_srr_script = script_dir / "run_srr.py"
    if not worker_script.is_file():
        raise FileNotFoundError(f"SLURM worker script not found: {worker_script}")
    if not run_srr_script.is_file():
        raise FileNotFoundError(f"SRR runner script not found: {run_srr_script}")

    log_dir = results_root / f"run_{out_gse.lower()}"
    geo_dir = processed_root / out_gse
    log_dir.mkdir(parents=True, exist_ok=True)
    geo_dir.mkdir(parents=True, exist_ok=True)

    srr_file = log_dir / f"{out_gse}_srrs.txt"
    sra_meta_file = geo_dir / "metadata_sra.tsv"
    geo_meta_file = geo_dir / "metadata_geo.tsv"

    srrs, saved_sra, saved_geo = fetch_and_save_study_metadata(
        gse_acc=gse,
        sra_meta_path=sra_meta_file,
        geo_meta_path=geo_meta_file,
        srr_list_path=srr_file,
    )
    n_srrs = len(srrs)
    if n_srrs == 0:
        raise RuntimeError(f"No SRRs written to {srr_file}")

    throttle = min(n_srrs, args.max_parallel)
    job_name = args.job_name or f"mt_miner_{gse}"
    out_log = args.output or str(log_dir / "%x_%A_%a.out")
    err_log = args.error or str(log_dir / "%x_%A_%a.err")

    py_args = [
        "--gse",
        out_gse,
        "--processed-root",
        str(processed_root),
        "--ref-fasta",
        str(args.ref_fasta),
        "--nuclear-ref-fasta",
        str(args.nuclear_ref_fasta),
        "--block-size",
        str(args.block_size),
        "--min-depth",
        str(args.min_depth),
        "--a",
        str(args.a),
        "--exclude-edges",
        str(args.exclude_edges),
        "--download-connections",
        str(args.download_connections),
        "--download-timeout",
        str(args.download_timeout),
        "--max-retries",
        str(args.max_retries),
        "--retry-delay",
        str(args.retry_delay),
        "--checkpoint-interval",
        str(args.checkpoint_interval),
        "--read-mode",
        args.read_mode,
    ]
    if args.max_blocks is not None:
        py_args.extend(["--max-blocks", str(args.max_blocks)])
    if args.target_median_depth is not None:
        py_args.extend(["--target-median-depth", str(args.target_median_depth)])
    if args.target_covered_pct is not None:
        py_args.extend(["--target-covered-pct", str(args.target_covered_pct)])
    if args.keep_fastq:
        py_args.append("--keep-fastq")
    if args.keep_bam:
        py_args.append("--keep-bam")
    if args.skip_nuclear_filter:
        py_args.append("--skip-nuclear-filter")
    if args.include_technical:
        py_args.append("--include-technical")
    if args.no_resume:
        py_args.append("--no-resume")
    if args.verbose:
        py_args.append("--verbose")
    py_args.extend(["--sra-metadata", str(saved_sra)])
    if saved_geo is not None:
        py_args.extend(["--geo-metadata", str(saved_geo)])
    if args.skip_metadata:
        py_args.append("--skip-metadata")

    sbatch_cmd = [
        "sbatch",
        f"--job-name={job_name}",
        f"--array=1-{n_srrs}%{throttle}",
        f"--cpus-per-task={args.cpus_per_task}",
        f"--mem={args.mem}",
        f"--time={args.time}",
        f"--output={out_log}",
        f"--error={err_log}",
    ]
    if args.partition and not _has_sbatch_flag(sbatch_extra_args, ("-p", "--partition")):
        sbatch_cmd.append(f"--partition={args.partition}")
    if not _has_sbatch_flag(sbatch_extra_args, ("--signal",)):
        sbatch_cmd.append(f"--signal={DEFAULT_SLURM_SIGNAL}")

    sbatch_cmd.extend(
        [
            *sbatch_extra_args,
            str(worker_script),
            str(run_srr_script),
            str(srr_file),
            str(processed_root),
            *py_args,
        ]
    )

    env = os.environ.copy()
    if args.conda_sh:
        env["MT_MINER_CONDA_SH"] = args.conda_sh
    if args.conda_env:
        env["MT_MINER_CONDA_ENV"] = args.conda_env

    print(f"Found {n_srrs} SRRs for {gse} (saved to {srr_file})")
    print(f"Saved SRA runinfo metadata to {saved_sra}")
    if saved_geo is not None:
        print(f"Saved GEO metadata to {saved_geo}")
    print(
        f"[PARAMS] gse={gse} out_gse={out_gse} partition={args.partition} "
        f"max_parallel={throttle} mem={args.mem} time={args.time} "
        f"nuclear_filter={'OFF' if args.skip_nuclear_filter else 'ON'} "
        f"block_size={args.block_size} min_depth={args.min_depth} a={args.a} "
        f"max_blocks={args.max_blocks} target_median_depth={args.target_median_depth} "
        f"target_covered_pct={args.target_covered_pct} exclude_edges={args.exclude_edges} "
        f"download_connections={args.download_connections}"
    )

    if args.dry_run:
        print("Dry-run sbatch command:")
        print(shlex.join(sbatch_cmd))
        return

    subprocess.run(sbatch_cmd, env=env, check=True)


if __name__ == "__main__":
    main()


