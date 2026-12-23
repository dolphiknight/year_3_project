from pathlib import Path
import shutil

from mt_miner.alignment import align_block, filter_sam_against_nuclear, pileup_bam, sam2bam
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
from mt_miner.coverage import (
    compute_depth_stats,
    coverage_bam,
    sample_reach_depth_plateau,
    update_cumulative,
)
from mt_miner.reporting import approve_res, pileup_vcf_to_table, plot_depth, write_srr_summary
from mt_miner.sra_io import (
    assert_accession,
    clear_dir,
    count_fastq_reads,
    create_cumulative_tree,
    create_srr_tree,
    download_spot_block,
    ensure_tools,
    get_fasta_contigs,
    get_fasta_length,
    select_block_fastqs,
)


def process_single_srr(
    srr: str,
    gse: str | None = None,
    read_mode: str = "both",
    block_size: int = DEFAULT_BLOCK_SIZE,
    min_depth: int = DEFAULT_MIN_DEPTH,
    a: int = DEFAULT_PLATEAU_A,
    threads: int = DEFAULT_THREADS,
    ref_fasta: Path | str = DEFAULT_REF_FASTA,
    nuclear_ref_fasta: Path | str | None = DEFAULT_NUCLEAR_REF_FASTA,
    skip_nuclear_filter: bool = False,
    processed_root: Path | str = DEFAULT_PROCESSED_ROOT,
    include_technical: bool = False,
    keep_fastq: bool = False,
    keep_bam: bool = False,
    gzip_fastq: bool | None = None,
    interactive: bool = False,
    max_retries: int = DEFAULT_MAX_RETRIES,
    retry_delay: float = DEFAULT_RETRY_DELAY,
    temp_dir: Path | str | None = None,
    quiet: bool = True,
) -> Path | None:
    if read_mode not in VALID_READ_MODES:
        raise ValueError(f"read_mode must be one of {list(VALID_READ_MODES)}, got: {read_mode}")
    if block_size <= 0:
        raise ValueError(f"block_size must be positive, got: {block_size}")

    srr_id = assert_accession(srr)
    ref_path = Path(ref_fasta)
    if not ref_path.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {ref_path}")

    nuclear_ref_path = (
        Path(nuclear_ref_fasta) if (not skip_nuclear_filter and nuclear_ref_fasta) else None
    )
    if nuclear_ref_path is not None and not nuclear_ref_path.is_file():
        raise FileNotFoundError(f"Nuclear reference FASTA not found: {nuclear_ref_path}")

    ensure_tools()
    ref_len = get_fasta_length(ref_path)
    mt_contigs = get_fasta_contigs(ref_path)
    use_gzip = keep_fastq if gzip_fastq is None else gzip_fastq
    temp_path = Path(temp_dir) if temp_dir is not None else None

    srr_tree = create_srr_tree(
        srr_id=srr_id,
        gse=gse,
        processed_root=Path(processed_root),
        ref_fasta=ref_path,
        keep_fastq=keep_fastq,
        keep_bam=keep_bam,
    )
    cum_tree = create_cumulative_tree(srr_tree, srr_id)
    prev_coverage_path = srr_tree["prev_slice_dir"] / "cum_coverage.txt"
    prev_coverage_path.unlink(missing_ok=True)
    clear_dir(srr_tree["curr_slice_dir"])
    clear_dir(srr_tree["all_slices_dir"])
    if keep_bam:
        clear_dir(srr_tree["blocks_dir"])

    blocks_downloaded = 0
    total_reads_processed = 0
    total_mt_mapped = 0
    total_nuclear_filtered = 0
    stop_reason = "unknown"
    prev_stats = compute_depth_stats(prev_coverage_path, ref_len, min_depth)
    curr_stats = prev_stats.copy()

    try:
        curr_iter = 0
        while True:
            start_spot = curr_iter * block_size + 1
            block_dir, block_name = download_spot_block(
                srr_id=srr_id,
                start_spot=start_spot,
                n_spots=block_size,
                output_root=srr_tree["fastq_root"],
                include_technical=include_technical,
                use_gzip=use_gzip,
                max_retries=max_retries,
                retry_delay=retry_delay,
                temp_dir=temp_path,
            )

            selected_fastqs = select_block_fastqs(block_dir, srr_id, use_gzip, read_mode)
            if not selected_fastqs:
                shutil.rmtree(block_dir, ignore_errors=True)
                stop_reason = "no_reads_returned"
                print(f"[{srr_id}] No reads returned for {block_name}; reached end of SRR.")
                break

            reads_in_block = count_fastq_reads(selected_fastqs[0])
            if reads_in_block == 0:
                shutil.rmtree(block_dir, ignore_errors=True)
                stop_reason = "empty_block"
                print(f"[{srr_id}] Empty block returned for {block_name}; reached end of SRR.")
                break

            sam_file_path = align_block(
                fastq_paths=selected_fastqs,
                ref_fasta=ref_path,
                sam_file_path=srr_tree["curr_slice_dir"] / "temp_align.sam",
                block_name=block_name,
                srr_id=srr_id,
                threads=threads,
                quiet=quiet,
            )
            if nuclear_ref_path is not None:
                sam_file_path, block_mt_mapped, block_nuc_filtered = filter_sam_against_nuclear(
                    mt_sam_path=sam_file_path,
                    nuclear_ref_fasta=nuclear_ref_path,
                    mt_contigs=mt_contigs,
                    work_dir=srr_tree["curr_slice_dir"],
                    block_name=block_name,
                    srr_id=srr_id,
                    threads=threads,
                    quiet=quiet,
                )
                total_mt_mapped += block_mt_mapped
                total_nuclear_filtered += block_nuc_filtered

            if interactive:
                approve_res("sam", sam_file_path, block_name, srr_id, gse)

            block_bam_path = sam2bam(
                sam_file_path=sam_file_path,
                temp_unsorted_bam=srr_tree["curr_slice_dir"] / "temp_unsorted.bam",
                out_bam_path=srr_tree["blocks_dir"] / f"{block_name}_align.bam",
                block_name=block_name,
                srr_id=srr_id,
                gse=gse,
                threads=threads,
            )
            sam_file_path.unlink(missing_ok=True)
            if not keep_fastq:
                shutil.rmtree(block_dir, ignore_errors=True)

            if interactive:
                approve_res("bam", block_bam_path, block_name, srr_id, gse)

            block_coverage_path = coverage_bam(
                bam_file_path=block_bam_path,
                depth_file_path=srr_tree["curr_slice_dir"] / "coverage.txt",
                block_name=block_name,
            )
            if interactive:
                approve_res("depth", block_coverage_path, block_name, srr_id, gse)

            update_cumulative(cum_tree, block_bam_path, block_coverage_path, threads=threads)
            clear_dir(srr_tree["curr_slice_dir"])

            blocks_downloaded += 1
            total_reads_processed += reads_in_block
            curr_coverage_path = cum_tree["cum_coverage_path"]
            prev_stats = curr_stats
            curr_stats = compute_depth_stats(curr_coverage_path, ref_len, min_depth)

            if curr_iter == 0:
                shutil.copy2(curr_coverage_path, prev_coverage_path)
            else:
                is_plateau = sample_reach_depth_plateau(
                    curr_depth_file_path=curr_coverage_path,
                    prev_depth_file_path=prev_coverage_path,
                    a=a,
                    min_depth=min_depth,
                )
                if is_plateau:
                    stop_reason = "coverage_plateau"
                    print(
                        f"[{srr_id}] Coverage plateau reached at block {curr_iter + 1} "
                        f"({block_name}); stopping."
                    )
                    break
                shutil.copy2(curr_coverage_path, prev_coverage_path)

            if reads_in_block < block_size:
                stop_reason = "partial_block_end_of_srr"
                print(
                    f"[{srr_id}] Partial block ({reads_in_block} < {block_size}) at {block_name}; "
                    "reached end of SRR."
                )
                break

            curr_iter += 1

        summary_path = write_srr_summary(
            summary_path=srr_tree["work_dir"] / "srr_summary.tsv",
            gse=gse,
            srr_id=srr_id,
            read_mode=read_mode,
            block_size=block_size,
            min_depth=min_depth,
            a=a,
            blocks_downloaded=blocks_downloaded,
            total_reads_processed=total_reads_processed,
            nuclear_filter_enabled=nuclear_ref_path is not None,
            mt_mapped_reads_before_nuclear_filter=total_mt_mapped,
            nuclear_filtered_reads=total_nuclear_filtered,
            stop_reason=stop_reason,
            ref_len=ref_len,
            curr_stats=curr_stats,
            prev_stats=prev_stats,
        )
        print(f"Saved SRR summary to: {summary_path}")

        cum_align_path = cum_tree["cum_align_path"]
        cum_coverage_path = cum_tree["cum_coverage_path"]

        if not cum_align_path.exists() or not cum_coverage_path.exists():
            print(f"[{srr_id}] No reads downloaded; skipping pileup and plot.")
            return None

        if cum_coverage_path.stat().st_size == 0:
            print(f"[{srr_id}] Zero bases mapped to reference; skipping pileup and plot.")
            return None

        final_label = f"final_iter_{blocks_downloaded}"
        final_pileup_path = pileup_bam(
            ref_fasta=ref_path,
            bam_path=cum_align_path,
            pileup_file_path=cum_tree["cum_pileup_path"],
            srr_id=srr_id,
            gse=gse,
            label=final_label,
            quiet=quiet,
        )
        base_table_path = cum_tree["cum_pileup_path"].with_name("nucleotide_counts.tsv")
        pileup_vcf_to_table(final_pileup_path, base_table_path)
        if interactive:
            approve_res("pileup", final_pileup_path, final_label, srr_id, gse)

        plot_path = plot_depth(cum_coverage_path, f"srr_{srr_id}_cumulative", cum_tree["cum_plot_path"])
        print(f"Saved final cumulative coverage plot to: {plot_path}")
        return final_pileup_path
    finally:
        if not keep_bam:
            cum_tree["cum_align_path"].unlink(missing_ok=True)
            cum_tree["new_cum_align_path"].unlink(missing_ok=True)




