#!/usr/bin/env python3
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys

from mt_miner.config import (
    DEFAULT_BLOCK_SIZE,
    DEFAULT_CONDA_ENV,
    DEFAULT_CONDA_SH,
    DEFAULT_MAX_PARALLEL,
    DEFAULT_MEM,
    DEFAULT_MIN_DEPTH,
    DEFAULT_NUCLEAR_REF_FASTA,
    DEFAULT_PLATEAU_A,
    DEFAULT_PROCESSED_ROOT,
    DEFAULT_REF_FASTA,
    DEFAULT_RESULTS_ROOT,
    DEFAULT_THREADS,
    DEFAULT_TIME,
    VALID_READ_MODES,
)
from mt_miner.metadata import fetch_and_save_study_metadata


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Fetch SRA runinfo and GEO clinical metadata for a GSE accession, "
            "save metadata tables, and submit a SLURM array job running slurm_worker.sbatch. "
            "Any unrecognized flags (e.g., --partition, --account, --nodelist) are forwarded directly to sbatch."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    study_group = parser.add_argument_group("Study & Output Arguments")
    study_group.add_argument(
        "gse",
        metavar="GSE",
        help="GEO Series accession to process (e.g., GSE333596). Required.",
    )
    study_group.add_argument(
        "--out-gse",
        default=None,
        metavar="NAME",
        help="Output directory name under --processed-root (defaults to the uppercase GSE accession).",
    )
    study_group.add_argument(
        "--max-parallel",
        type=int,
        default=DEFAULT_MAX_PARALLEL,
        metavar="INT",
        help="Maximum number of concurrent SLURM array tasks (positive integer).",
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
        help="Keep downloaded FASTQ blocks under <out-gse>/<srr>/fastq instead of deleting them.",
    )
    pipe_group.add_argument(
        "--keep-bam",
        action="store_true",
        help="Keep per-block and cumulative BAM files instead of deleting them.",
    )
    pipe_group.add_argument(
        "--block-size",
        type=int,
        default=DEFAULT_BLOCK_SIZE,
        metavar="INT",
        help="Number of SRA spots downloaded per iteration.",
    )
    pipe_group.add_argument(
        "--min-depth",
        type=int,
        default=DEFAULT_MIN_DEPTH,
        metavar="INT",
        help="Minimum coverage depth for a position to count as covered in plateau detection.",
    )
    pipe_group.add_argument(
        "--a",
        type=int,
        default=DEFAULT_PLATEAU_A,
        metavar="INT",
        help="Minimum newly covered positions (>= --min-depth) gained per iteration to continue.",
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
        help="Path to the BWA-indexed nuclear reference FASTA for score filtering.",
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
        "-c",
        "--cpus-per-task",
        type=int,
        default=DEFAULT_THREADS,
        metavar="INT",
        help="Number of CPUs per SLURM array task (also passed as --threads to run_srr.py).",
    )
    slurm_group.add_argument(
        "--mem",
        default=DEFAULT_MEM,
        metavar="SIZE",
        help="Memory allocation per SLURM array task (e.g., 16G, 32G).",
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
        help="SLURM job name (defaults to mt_miner_<GSE>).",
    )
    slurm_group.add_argument(
        "-o",
        "--output",
        default=None,
        metavar="PATH",
        help="SLURM stdout log pattern (defaults to <results-root>/run_<gse>/%%x_%%A_%%a.out).",
    )
    slurm_group.add_argument(
        "-e",
        "--error",
        default=None,
        metavar="PATH",
        help="SLURM stderr log pattern (defaults to <results-root>/run_<gse>/%%x_%%A_%%a.err).",
    )
    slurm_group.add_argument(
        "--conda-sh",
        default=DEFAULT_CONDA_SH,
        metavar="PATH",
        help="Path to conda.sh sourced by the SLURM worker (defaults to MT_MINER_CONDA_SH env var).",
    )
    slurm_group.add_argument(
        "--conda-env",
        default=DEFAULT_CONDA_ENV,
        metavar="ENV",
        help="Conda environment name or path activated by the SLURM worker.",
    )
    slurm_group.add_argument(
        "--dry-run",
        action="store_true",
        help="Fetch metadata and print the sbatch command without submitting the job.",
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
        "--read-mode",
        args.read_mode,
    ]
    if args.keep_fastq:
        py_args.append("--keep-fastq")
    if args.keep_bam:
        py_args.append("--keep-bam")
    if args.skip_nuclear_filter:
        py_args.append("--skip-nuclear-filter")
    if args.include_technical:
        py_args.append("--include-technical")
    if args.verbose:
        py_args.append("--verbose")

    sbatch_cmd = [
        "sbatch",
        f"--job-name={job_name}",
        f"--array=1-{n_srrs}%{throttle}",
        f"--cpus-per-task={args.cpus_per_task}",
        f"--mem={args.mem}",
        f"--time={args.time}",
        f"--output={out_log}",
        f"--error={err_log}",
        *sbatch_extra_args,
        str(worker_script),
        str(run_srr_script),
        str(srr_file),
        str(processed_root),
        *py_args,
    ]

    env = os.environ.copy()
    if args.conda_sh:
        env["MT_MINER_CONDA_SH"] = args.conda_sh
    if args.conda_env:
        env["MT_MINER_CONDA_ENV"] = args.conda_env

    print(f"Found {n_srrs} SRRs for {gse} (saved to {srr_file})")
    print(f"Saved SRA runinfo metadata to {saved_sra}")
    if saved_geo is not None:
        print(f"Saved GEO metadata to {saved_geo}")
    print(f"Submitting SLURM array 1-{n_srrs}%{throttle} -> output GSE dir: {out_gse}")

    if args.dry_run:
        print("Dry-run sbatch command:")
        print(shlex.join(sbatch_cmd))
        return

    subprocess.run(sbatch_cmd, env=env, check=True)


if __name__ == "__main__":
    main()


