#!/usr/bin/env python3
import argparse

from mt_miner.config import (
    DEFAULT_BLOCK_SIZE,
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
            "Iteratively download SRA read blocks, align to the mitochondrial reference genome, "
            "filter out reads with a higher nuclear alignment score (AS), merge cumulative coverage, "
            "and stop once coverage reaches a plateau."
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
        help="Output GSE/study subdirectory name under --processed-root (None saves directly under <processed-root>/<srr>).",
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
        help="Temporary directory passed as TMPDIR to fastq-dump (None uses system default TMPDIR).",
    )
    io_group.add_argument(
        "--keep-fastq",
        action="store_true",
        help="Keep downloaded FASTQ block files under <work_dir>/fastq instead of deleting them after alignment.",
    )
    io_group.add_argument(
        "--keep-bam",
        action="store_true",
        help="Keep per-block BAMs (<work_dir>/blocks) and cumulative BAM (<work_dir>/cumulative_slices/cum_align.bam); deleted when omitted.",
    )
    io_group.add_argument(
        "--gzip-fastq",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Compress downloaded FASTQ files with gzip (default: %(default)s; auto-enabled when --keep-fastq is set, disabled otherwise).",
    )

    iter_group = parser.add_argument_group("Iterative Download & Plateau Criteria")
    iter_group.add_argument(
        "--read-mode",
        default="both",
        choices=list(VALID_READ_MODES),
        help="FASTQ read selection mode: 'both' (paired-end with single-end fallback), 'r1', 'r2', or 'single'.",
    )
    iter_group.add_argument(
        "--block-size",
        type=int,
        default=DEFAULT_BLOCK_SIZE,
        metavar="INT",
        help="Number of SRA spots to download per iteration (positive integer).",
    )
    iter_group.add_argument(
        "--min-depth",
        type=int,
        default=DEFAULT_MIN_DEPTH,
        metavar="INT",
        help="Minimum read depth required for a genomic position to count as covered in plateau checks.",
    )
    iter_group.add_argument(
        "--a",
        type=int,
        default=DEFAULT_PLATEAU_A,
        metavar="INT",
        help="Minimum number of newly covered positions (>= --min-depth) gained per iteration to continue; stops if gain < a.",
    )
    iter_group.add_argument(
        "--include-technical",
        action="store_true",
        help="Pass --include-technical to fastq-dump when downloading spots.",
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
        help="Path to the BWA-indexed nuclear reference FASTA; reads with nuclear alignment score (AS) > mitochondrial AS are discarded.",
    )
    align_group.add_argument(
        "--skip-nuclear-filter",
        action="store_true",
        help="Skip aligning chrM-mapped reads against the nuclear genome and keep all chrM-mapped reads.",
    )

    exec_group = parser.add_argument_group("Execution, Retries & Debugging")
    exec_group.add_argument(
        "--threads",
        type=int,
        default=DEFAULT_THREADS,
        metavar="INT",
        help="Number of CPU threads allocated to bwa and samtools.",
    )
    exec_group.add_argument(
        "--max-retries",
        type=int,
        default=DEFAULT_MAX_RETRIES,
        metavar="INT",
        help="Maximum download retry attempts per block when fastq-dump fails.",
    )
    exec_group.add_argument(
        "--retry-delay",
        type=float,
        default=DEFAULT_RETRY_DELAY,
        metavar="SEC",
        help="Wait time in seconds between failed fastq-dump retry attempts.",
    )
    exec_group.add_argument(
        "--interactive",
        action="store_true",
        help="Pause after key steps to preview SAM/BAM/depth/pileup outputs and ask confirmation.",
    )
    exec_group.add_argument(
        "--verbose",
        action="store_true",
        help="Show stderr output from bwa and bcftools instead of suppressing it.",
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
    )


if __name__ == "__main__":
    main()


