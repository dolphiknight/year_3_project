from datetime import datetime
import json
from pathlib import Path
import shutil
import signal
import tempfile
import threading

from mt_miner.metadata import resolve_and_save_srr_metadata
from mt_miner.alignment import align_block, filter_sam_against_nuclear, pileup_bam, sam2bam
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
    MAX_DOWNLOAD_CONNECTIONS,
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
    prepare_local_sra,
    select_block_fastqs,
)


def _write_checkpoint(checkpoint_path: Path, payload: dict[str, object]) -> None:
    checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = checkpoint_path.with_suffix(checkpoint_path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
    tmp_path.replace(checkpoint_path)


def _load_checkpoint(checkpoint_path: Path) -> dict[str, object] | None:
    if not checkpoint_path.is_file():
        return None
    try:
        with checkpoint_path.open("r", encoding="utf-8") as f:
            data = json.load(f)
        return data if isinstance(data, dict) else None
    except Exception:
        return None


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
    download_connections: int = DEFAULT_DOWNLOAD_CONNECTIONS,
    download_timeout: int = DEFAULT_DOWNLOAD_TIMEOUT,
    max_blocks: int | None = None,
    target_median_depth: float | None = None,
    target_covered_pct: float | None = None,
    exclude_edges: int = DEFAULT_EXCLUDE_EDGES,
    checkpoint_interval: int = DEFAULT_CHECKPOINT_INTERVAL,
    resume: bool = True,
    sra_meta_path: Path | str | None = None,
    geo_meta_path: Path | str | None = None,
    skip_metadata: bool = False,
) -> Path | None:
    if read_mode not in VALID_READ_MODES:
        raise ValueError(f"read_mode must be one of {list(VALID_READ_MODES)}, got: {read_mode}")
    if block_size <= 0:
        raise ValueError(f"block_size must be positive, got: {block_size}")
    if not (1 <= download_connections <= MAX_DOWNLOAD_CONNECTIONS):
        raise ValueError(
            f"download_connections must be between 1 and {MAX_DOWNLOAD_CONNECTIONS}, got: {download_connections}"
        )
    if max_blocks is not None and max_blocks <= 0:
        raise ValueError(f"max_blocks must be positive, got: {max_blocks}")
    if target_median_depth is not None and target_median_depth <= 0:
        raise ValueError(f"target_median_depth must be positive, got: {target_median_depth}")
    if target_covered_pct is not None and not (0.0 < target_covered_pct <= 100.0):
        raise ValueError(f"target_covered_pct must be in (0, 100], got: {target_covered_pct}")
    if exclude_edges < 0:
        raise ValueError(f"exclude_edges must be non-negative, got: {exclude_edges}")
    if checkpoint_interval <= 0:
        raise ValueError(f"checkpoint_interval must be positive, got: {checkpoint_interval}")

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
    if exclude_edges * 2 >= ref_len:
        raise ValueError(f"exclude_edges={exclude_edges} exceeds half of ref_len={ref_len}")
    mt_contigs = get_fasta_contigs(ref_path)
    use_gzip = keep_fastq if gzip_fastq is None else gzip_fastq

    owned_temp_dir: Path | None = None
    if temp_dir is not None:
        temp_path = Path(temp_dir)
        temp_path.mkdir(parents=True, exist_ok=True)
    else:
        owned_temp_dir = Path(tempfile.mkdtemp(prefix=f"mt_miner_{srr_id}_"))
        temp_path = owned_temp_dir

    print(
        f"[PARAMS] srr={srr_id} gse={gse or 'N/A'} "
        f"nuclear_filter={'ON' if nuclear_ref_path is not None else 'OFF'} "
        f"block_size={block_size} min_depth={min_depth} a={a} "
        f"max_blocks={max_blocks} target_median_depth={target_median_depth} "
        f"target_covered_pct={target_covered_pct} exclude_edges={exclude_edges} "
        f"download_connections={download_connections} threads={threads} "
        f"checkpoint_interval={checkpoint_interval} resume={resume}"
    )

    srr_tree = create_srr_tree(
        srr_id=srr_id,
        gse=gse,
        processed_root=Path(processed_root),
        ref_fasta=ref_path,
        keep_fastq=keep_fastq,
        keep_bam=keep_bam,
        temp_dir=temp_path,
    )
    cum_tree = create_cumulative_tree(srr_tree, srr_id)
    prev_coverage_path = srr_tree["prev_slice_dir"] / "cum_coverage.txt"
    checkpoint_path = cum_tree["checkpoint_path"]
    summary_path = srr_tree["work_dir"] / "srr_summary.tsv"
    base_table_path = cum_tree["cum_pileup_path"].with_name("nucleotide_counts.tsv")

    if not skip_metadata:
        meta_json_path = srr_tree["work_dir"] / "srr_metadata.json"
        meta_tsv_path = srr_tree["work_dir"] / "srr_metadata.tsv"
        if not (meta_json_path.is_file() and meta_tsv_path.is_file()):
            resolved_sra_meta = (
                Path(sra_meta_path)
                if sra_meta_path is not None
                else (Path(processed_root) / gse / "metadata_sra.tsv" if gse else None)
            )
            resolved_geo_meta = (
                Path(geo_meta_path)
                if geo_meta_path is not None
                else (Path(processed_root) / gse / "metadata_geo.tsv" if gse else None)
            )
            saved_meta = resolve_and_save_srr_metadata(
                srr_id=srr_id,
                work_dir=srr_tree["work_dir"],
                gse=gse,
                sra_meta_path=resolved_sra_meta,
                geo_meta_path=resolved_geo_meta,
                fetch_remote=True,
            )
            if saved_meta is not None:
                print(
                    f"[{srr_id}] Saved per-SRR metadata to: {saved_meta[0]} and {saved_meta[1]}")

    stop_event = threading.Event()
    prev_sigterm = None
    prev_sigint = None
    in_main_thread = threading.current_thread() is threading.main_thread()

    if in_main_thread:
        def _handle_signal(signum: int, _frame: object) -> None:
            if not stop_event.is_set():
                print(f"[{srr_id}] Received signal {signum}; initiating graceful shutdown...")
                stop_event.set()

        prev_sigterm = signal.signal(signal.SIGTERM, _handle_signal)
        prev_sigint = signal.signal(signal.SIGINT, _handle_signal)

    blocks_downloaded = 0
    total_reads_processed = 0
    total_mt_mapped = 0
    total_nuclear_filtered = 0
    curr_iter = 0
    stop_reason = "unknown"
    run_status = "in_progress"
    resumed = False

    prev_stats = compute_depth_stats(prev_coverage_path, ref_len, min_depth)
    curr_stats = prev_stats.copy()

    if resume:
        ckpt = _load_checkpoint(checkpoint_path)
        if ckpt is not None:
            ckpt_status = ckpt.get("status")
            if (
                ckpt_status == "completed"
                and base_table_path.is_file()
                and summary_path.is_file()
            ):
                print(f"[{srr_id}] Already completed according to {checkpoint_path}; skipping.")
                if in_main_thread:
                    signal.signal(signal.SIGTERM, prev_sigterm)
                    signal.signal(signal.SIGINT, prev_sigint)
                if owned_temp_dir is not None:
                    shutil.rmtree(owned_temp_dir, ignore_errors=True)
                return cum_tree["cum_pileup_path"] if cum_tree["cum_pileup_path"].is_file() else None

            compatible = (
                ckpt.get("srr_id") == srr_id
                and ckpt.get("block_size") == block_size
                and ckpt.get("read_mode") == read_mode
                and ckpt.get("nuclear_filter_enabled") == (nuclear_ref_path is not None)
                and cum_tree["cum_align_path"].is_file()
                and cum_tree["cum_coverage_path"].is_file()
            )
            if ckpt_status == "in_progress" and compatible:
                blocks_downloaded = int(ckpt.get("blocks_downloaded", 0))
                curr_iter = int(ckpt.get("next_iter", blocks_downloaded))
                total_reads_processed = int(ckpt.get("total_reads_processed", 0))
                total_mt_mapped = int(ckpt.get("total_mt_mapped", 0))
                total_nuclear_filtered = int(ckpt.get("total_nuclear_filtered", 0))
                curr_stats = compute_depth_stats(cum_tree["cum_coverage_path"], ref_len, min_depth)
                if not prev_coverage_path.is_file():
                    shutil.copy2(cum_tree["cum_coverage_path"], prev_coverage_path)
                prev_stats = (
                    ckpt["prev_stats"]
                    if isinstance(ckpt.get("prev_stats"), dict)
                    else curr_stats.copy()
                )
                resumed = True
                print(
                    f"[{srr_id}] Resuming from checkpoint at block {curr_iter + 1} "
                    f"({blocks_downloaded} blocks already merged)."
                )
            elif ckpt_status == "in_progress":
                print(
                    f"[{srr_id}] Existing checkpoint cannot be resumed (missing BAM or changed settings); starting fresh."
                )

    if not resumed:
        prev_coverage_path.unlink(missing_ok=True)
        checkpoint_path.unlink(missing_ok=True)
        clear_dir(srr_tree["all_slices_dir"])
        if keep_bam:
            clear_dir(srr_tree["blocks_dir"])
    clear_dir(srr_tree["curr_slice_dir"])

    def _flush_outputs(
        status_value: str,
        reason_value: str,
        write_pileup: bool,
        write_plot: bool,
    ) -> Path | None:
        write_srr_summary(
            summary_path=summary_path,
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
            stop_reason=reason_value,
            ref_len=ref_len,
            curr_stats=curr_stats,
            prev_stats=prev_stats,
            status=status_value,
            exclude_edges=exclude_edges,
            max_blocks=max_blocks,
            target_median_depth=target_median_depth,
            target_covered_pct=target_covered_pct,
            download_connections=download_connections,
        )
        _write_checkpoint(
            checkpoint_path,
            {
                "srr_id": srr_id,
                "gse": gse,
                "status": status_value,
                "stop_reason": reason_value,
                "block_size": block_size,
                "read_mode": read_mode,
                "nuclear_filter_enabled": nuclear_ref_path is not None,
                "blocks_downloaded": blocks_downloaded,
                "next_iter": curr_iter,
                "total_reads_processed": total_reads_processed,
                "total_mt_mapped": total_mt_mapped,
                "total_nuclear_filtered": total_nuclear_filtered,
                "prev_stats": prev_stats,
                "curr_stats": curr_stats,
                "updated_at": datetime.now().isoformat(timespec="seconds"),
            },
        )

        cum_align_path = cum_tree["cum_align_path"]
        cum_coverage_path = cum_tree["cum_coverage_path"]
        if not (cum_align_path.is_file() and cum_coverage_path.is_file()):
            return None
        if cum_coverage_path.stat().st_size == 0:
            return None

        pileup_result: Path | None = None
        if write_pileup:
            label = (
                f"final_iter_{blocks_downloaded}"
                if status_value == "completed"
                else f"ckpt_iter_{blocks_downloaded}"
            )
            pileup_result = pileup_bam(
                ref_fasta=ref_path,
                bam_path=cum_align_path,
                pileup_file_path=cum_tree["cum_pileup_path"],
                srr_id=srr_id,
                gse=gse,
                label=label,
                quiet=quiet,
            )
            pileup_vcf_to_table(pileup_result, base_table_path)

        if write_plot:
            plot_path = plot_depth(
                cum_coverage_path,
                f"srr_{srr_id}_cumulative",
                cum_tree["cum_plot_path"],
            )
            print(f"Saved final cumulative coverage plot to: {plot_path}")

        return pileup_result

    try:
        if max_blocks is not None and blocks_downloaded >= max_blocks:
            stop_reason = "max_blocks_reached"
            run_status = "completed"
        else:
            local_sra_path: Path | None = None
            sra_info: dict[str, object] = {}
            try:
                local_sra_path, sra_info = prepare_local_sra(
                    srr_id=srr_id,
                    dest_dir=srr_tree["sra_cache_dir"],
                    connections=download_connections,
                    max_retries=max_retries,
                    retry_delay=retry_delay,
                    download_timeout=download_timeout,
                    stop_event=stop_event,
                )
            except InterruptedError:
                stop_reason = "sigterm_during_download"
                run_status = "in_progress"

            total_spots = sra_info.get("spots") if isinstance(sra_info.get("spots"), int) else None

            while local_sra_path is not None and not stop_event.is_set():
                if max_blocks is not None and blocks_downloaded >= max_blocks:
                    stop_reason = "max_blocks_reached"
                    run_status = "completed"
                    break

                start_spot = curr_iter * block_size + 1
                if total_spots is not None and start_spot > total_spots:
                    stop_reason = "end_of_srr_spots"
                    run_status = "completed"
                    print(f"[{srr_id}] Reached end of SRA spots ({total_spots:,}); stopping.")
                    break

                try:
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
                        local_sra_path=local_sra_path,
                        stop_event=stop_event,
                    )
                except InterruptedError:
                    stop_reason = "sigterm_checkpoint"
                    run_status = "in_progress"
                    break

                selected_fastqs = select_block_fastqs(block_dir, srr_id, use_gzip, read_mode)
                if not selected_fastqs:
                    shutil.rmtree(block_dir, ignore_errors=True)
                    stop_reason = "no_reads_returned"
                    run_status = "completed"
                    print(f"[{srr_id}] No reads returned for {block_name}; reached end of SRR.")
                    break

                reads_in_block = count_fastq_reads(selected_fastqs[0])
                if reads_in_block == 0:
                    shutil.rmtree(block_dir, ignore_errors=True)
                    stop_reason = "empty_block"
                    run_status = "completed"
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
                if not keep_bam:
                    block_bam_path.unlink(missing_ok=True)
                clear_dir(srr_tree["curr_slice_dir"])

                blocks_downloaded += 1
                total_reads_processed += reads_in_block
                curr_iter += 1

                curr_coverage_path = cum_tree["cum_coverage_path"]
                prev_stats = curr_stats
                curr_stats = compute_depth_stats(curr_coverage_path, ref_len, min_depth)
                eval_stats = (
                    compute_depth_stats(
                        curr_coverage_path,
                        ref_len,
                        min_depth,
                        exclude_edges=exclude_edges,
                    )
                    if exclude_edges > 0
                    else curr_stats
                )

                reached_stop = False
                if blocks_downloaded > 1:
                    is_plateau = sample_reach_depth_plateau(
                        curr_depth_file_path=curr_coverage_path,
                        prev_depth_file_path=prev_coverage_path,
                        a=a,
                        min_depth=min_depth,
                        ref_len=ref_len,
                        exclude_edges=exclude_edges,
                    )
                    if is_plateau:
                        stop_reason = "coverage_plateau"
                        run_status = "completed"
                        reached_stop = True
                        print(
                            f"[{srr_id}] Coverage plateau reached at block {blocks_downloaded} "
                            f"({block_name}); stopping."
                        )

                if (
                    not reached_stop
                    and target_covered_pct is not None
                    and float(eval_stats["covered_pct_ge_min_depth"]) >= target_covered_pct
                ):
                    stop_reason = "target_covered_pct_reached"
                    run_status = "completed"
                    reached_stop = True
                    print(
                        f"[{srr_id}] Target covered pct ({target_covered_pct:.2f}%) reached "
                        f"at block {blocks_downloaded} ({eval_stats['covered_pct_ge_min_depth']:.2f}%); stopping."
                    )

                if (
                    not reached_stop
                    and target_median_depth is not None
                    and float(eval_stats["median_depth"]) >= target_median_depth
                ):
                    stop_reason = "target_median_depth_reached"
                    run_status = "completed"
                    reached_stop = True
                    print(
                        f"[{srr_id}] Target median depth ({target_median_depth:.1f}) reached "
                        f"at block {blocks_downloaded} ({eval_stats['median_depth']:.1f}); stopping."
                    )

                if not reached_stop and reads_in_block < block_size:
                    stop_reason = "partial_block_end_of_srr"
                    run_status = "completed"
                    reached_stop = True
                    print(
                        f"[{srr_id}] Partial block ({reads_in_block} < {block_size}) at {block_name}; "
                        "reached end of SRR."
                    )

                if (
                    not reached_stop
                    and max_blocks is not None
                    and blocks_downloaded >= max_blocks
                ):
                    stop_reason = "max_blocks_reached"
                    run_status = "completed"
                    reached_stop = True
                    print(
                        f"[{srr_id}] Max blocks ({max_blocks}) reached at {block_name}; stopping."
                    )

                shutil.copy2(curr_coverage_path, prev_coverage_path)

                if reached_stop:
                    break

                if stop_event.is_set():
                    stop_reason = "sigterm_checkpoint"
                    run_status = "in_progress"
                    break

                _flush_outputs(
                    status_value="in_progress",
                    reason_value="in_progress",
                    write_pileup=(blocks_downloaded % checkpoint_interval == 0),
                    write_plot=False,
                )

            if run_status != "completed" and stop_event.is_set():
                stop_reason = "sigterm_checkpoint"
                run_status = "in_progress"

        final_pileup_path = _flush_outputs(
            status_value=run_status,
            reason_value=stop_reason,
            write_pileup=True,
            write_plot=(run_status == "completed"),
        )
        print(f"Saved SRR summary to: {summary_path} (status={run_status}, stop_reason={stop_reason})")
        if interactive and final_pileup_path is not None:
            approve_res("pileup", final_pileup_path, f"final_iter_{blocks_downloaded}", srr_id, gse)
        return final_pileup_path
    finally:
        if in_main_thread:
            signal.signal(signal.SIGTERM, prev_sigterm)
            signal.signal(signal.SIGINT, prev_sigint)
        shutil.rmtree(srr_tree["sra_cache_dir"], ignore_errors=True)
        clear_dir(srr_tree["curr_slice_dir"])
        if owned_temp_dir is not None:
            shutil.rmtree(owned_temp_dir, ignore_errors=True)
        cum_tree["new_cum_align_path"].unlink(missing_ok=True)
        cum_tree["new_cum_coverage_path"].unlink(missing_ok=True)
        if not keep_bam and run_status == "completed":
            cum_tree["cum_align_path"].unlink(missing_ok=True)



