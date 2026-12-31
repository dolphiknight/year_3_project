#!/usr/bin/env python3
import argparse

from mt_miner.config import (
    DEFAULT_BLOCK_SIZE,
    DEFAULT_CHECKPOINT_INTERVAL,
    DEFAULT_DOWNLOAD_CONNECTIONS,
    DEFAULT_DOWNLOAD_TIMEOUT,
    DEFAULT_EXCLUDE_EDGES,
    DEFAULT_MAX_RETRIES,
    DEFAULT_MIN_DEPTH,
    DEFAULT_NUCLEAR_REF_FASTA,
    DEFAULT_PLATEAU_A,
    DEFAULT_PROCESSED_ROOT,
    DEFAULT_REF_FASTA,
    DEFAULT_RETRY_DELAY,
    DEFAULT_THREADS,
    VALID_READ_MODES,
)
from mt_miner.pipeline import process_single_srr


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Download SRA run once to local temp storage, iteratively extract read blocks, "
            "align to the mitochondrial reference genome, optionally filter nuclear reads, "
            "merge cumulative coverage, checkpoint progress, and stop upon plateau or targets."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    req_group = parser.add_argument_group("Required Arguments")
    req_group.add_argument(
        "--srr",
        required=True,
        default=argparse.SUPPRESS,
        metavar="SRR_ID",
        help="SRA run accession matching [SED]RR<digits> (e.g., SRR12345678). Required.",
    )

    io_group = parser.add_argument_group("Output Paths & File Retention")
    io_group.add_argument(
        "--gse",
        default=None,
        metavar="NAME",
        help="Output GSE/study subdirectory name under --processed-root.",
    )
    io_group.add_argument(
        "--processed-root",
        default=DEFAULT_PROCESSED_ROOT,
        metavar="DIR",
        help="Root directory where per-study and per-SRR output folders are written.",
    )
    io_group.add_argument(
        "--temp-dir",
        default=None,
        metavar="DIR",
        help="Local temporary directory for .sra cache, FASTQ blocks, and scratch files.",
    )
    io_group.add_argument(
        "--keep-fastq",
        action="store_true",
        help="Keep extracted FASTQ block files under <work_dir>/fastq.",
    )
    io_group.add_argument(
        "--keep-bam",
        action="store_true",
        help="Keep per-block BAMs and cumulative BAM after completion.",
    )
    io_group.add_argument(
        "--gzip-fastq",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Compress extracted FASTQ files with gzip.",
    )
    io_group.add_argument(
        "--sra-metadata",
        default=None,
        metavar="TSV",
        help="Optional study-level metadata_sra.tsv path for local per-SRR lookup.",
    )
    io_group.add_argument(
        "--geo-metadata",
        default=None,
        metavar="TSV",
        help="Optional study-level metadata_geo.tsv path for local per-SRR lookup.",
    )
    io_group.add_argument(
        "--skip-metadata",
        action="store_true",
        help="Skip saving per-SRR metadata files.",
    )

    iter_group = parser.add_argument_group("Iterative Extraction & Stop Criteria")
    iter_group.add_argument(
        "--read-mode",
        default="both",
        choices=list(VALID_READ_MODES),
        help="FASTQ read selection mode: 'both', 'r1', 'r2', or 'single'.",
    )
    iter_group.add_argument(
        "--block-size",
        type=int,
        default=DEFAULT_BLOCK_SIZE,
        metavar="INT",
        help="Number of SRA spots extracted per iteration.",
    )
    iter_group.add_argument(
        "--min-depth",
        type=int,
        default=DEFAULT_MIN_DEPTH,
        metavar="INT",
        help="Minimum read depth for a position to count as covered.",
    )
    iter_group.add_argument(
        "--a",
        type=int,
        default=DEFAULT_PLATEAU_A,
        metavar="INT",
        help="Minimum newly covered positions (>= --min-depth) per iteration to continue.",
    )
    iter_group.add_argument(
        "--max-blocks",
        type=int,
        default=None,
        metavar="INT",
        help="Optional hard cap on number of blocks processed.",
    )
    iter_group.add_argument(
        "--target-median-depth",
        type=float,
        default=None,
        metavar="FLOAT",
        help="Optional early-stop target median depth.",
    )
    iter_group.add_argument(
        "--target-covered-pct",
        type=float,
        default=None,
        metavar="PCT",
        help="Optional early-stop percentage (0-100) of bases with depth >= --min-depth.",
    )
    iter_group.add_argument(
        "--exclude-edges",
        type=int,
        default=DEFAULT_EXCLUDE_EDGES,
        metavar="BP",
        help="Bases excluded from each linear end of chrM during plateau and target checks.",
    )
    iter_group.add_argument(
        "--include-technical",
        action="store_true",
        help="Pass --include-technical to fastq-dump.",
    )

    align_group = parser.add_argument_group("Alignment & Nuclear Filtering")
    align_group.add_argument(
        "--ref-fasta",
        default=DEFAULT_REF_FASTA,
        metavar="FASTA",
        help="Path to the BWA-indexed mitochondrial reference FASTA file.",
    )
    align_group.add_argument(
        "--nuclear-ref-fasta",
        default=DEFAULT_NUCLEAR_REF_FASTA,
        metavar="FASTA",
        help="Path to the BWA-indexed nuclear reference FASTA.",
    )
    align_group.add_argument(
        "--skip-nuclear-filter",
        action="store_true",
        help="Skip aligning chrM-mapped reads against the nuclear genome.",
    )

    exec_group = parser.add_argument_group("Execution, Download, Checkpointing & Debugging")
    exec_group.add_argument(
        "--threads",
        type=int,
        default=DEFAULT_THREADS,
        metavar="INT",
        help="Number of CPU threads allocated to bwa and samtools.",
    )
    exec_group.add_argument(
        "--download-connections",
        type=int,
        default=DEFAULT_DOWNLOAD_CONNECTIONS,
        metavar="INT",
        help="Parallel HTTP range connections for S3 .sra download (1-6).",
    )
    exec_group.add_argument(
        "--download-timeout",
        type=int,
        default=DEFAULT_DOWNLOAD_TIMEOUT,
        metavar="SEC",
        help="Per-attempt timeout in seconds for download calls.",
    )
    exec_group.add_argument(
        "--max-retries",
        type=int,
        default=DEFAULT_MAX_RETRIES,
        metavar="INT",
        help="Maximum consecutive retry attempts on download or fastq-dump failure.",
    )
    exec_group.add_argument(
        "--retry-delay",
        type=float,
        default=DEFAULT_RETRY_DELAY,
        metavar="SEC",
        help="Base backoff delay in seconds (scales 1x/3x/6x with jitter).",
    )
    exec_group.add_argument(
        "--checkpoint-interval",
        type=int,
        default=DEFAULT_CHECKPOINT_INTERVAL,
        metavar="INT",
        help="Refresh cum_pileup.txt and nucleotide_counts.tsv every N blocks.",
    )
    exec_group.add_argument(
        "--no-resume",
        action="store_true",
        help="Ignore any existing checkpoint.json and start from block 1.",
    )
    exec_group.add_argument(
        "--interactive",
        action="store_true",
        help="Pause after key steps to preview outputs.",
    )
    exec_group.add_argument(
        "--verbose",
        action="store_true",
        help="Show stderr output from bwa and bcftools.",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    process_single_srr(
        srr=args.srr,
        gse=args.gse,
        read_mode=args.read_mode,
        block_size=args.block_size,
        min_depth=args.min_depth,
        a=args.a,
        threads=args.threads,
        ref_fasta=args.ref_fasta,
        nuclear_ref_fasta=args.nuclear_ref_fasta,
        skip_nuclear_filter=args.skip_nuclear_filter,
        processed_root=args.processed_root,
        include_technical=args.include_technical,
        keep_fastq=args.keep_fastq,
        keep_bam=args.keep_bam,
        gzip_fastq=args.gzip_fastq,
        interactive=args.interactive,
        max_retries=args.max_retries,
        retry_delay=args.retry_delay,
        temp_dir=args.temp_dir,
        quiet=not args.verbose,
        download_connections=args.download_connections,
        download_timeout=args.download_timeout,
        max_blocks=args.max_blocks,
        target_median_depth=args.target_median_depth,
        target_covered_pct=args.target_covered_pct,
        exclude_edges=args.exclude_edges,
        checkpoint_interval=args.checkpoint_interval,
        resume=not args.no_resume,
        sra_meta_path=args.sra_metadata,
        geo_meta_path=args.geo_metadata,
        skip_metadata=args.skip_metadata,
    )


if __name__ == "__main__":
    main()


