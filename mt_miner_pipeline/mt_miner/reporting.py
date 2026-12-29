import csv
from pathlib import Path
import subprocess
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def pileup_vcf_to_table(vcf_path: Path, out_tsv: Path) -> Path:
    rows_written = 0
    tmp_tsv = out_tsv.with_suffix(out_tsv.suffix + ".tmp")
    try:
        with vcf_path.open("r", encoding="utf-8") as in_f, tmp_tsv.open("w", encoding="utf-8") as out_f:
            out_f.write("chrom\tpos\tref\tA\tC\tG\tT\tother\ttotal_coverage\traw_dp\n")
            for line in in_f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                chrom, pos, _, ref, alt, _, _, info_str, fmt_str, sample_str = parts[:10]
                ref = ref.upper()
                alleles = [ref] + [a.upper() for a in alt.split(",") if a != "."]
                fmt_map = dict(zip(fmt_str.split(":"), sample_str.split(":")))
                info_map = {}
                for item in info_str.split(";"):
                    if "=" in item:
                        k, v = item.split("=", 1)
                        info_map[k] = v
                ad_raw = fmt_map.get("AD", "")
                ad_vals = [int(x) if x.isdigit() else 0 for x in ad_raw.split(",")] if ad_raw else []
                counts = {"A": 0, "C": 0, "G": 0, "T": 0, "other": 0}
                for allele, depth in zip(alleles, ad_vals):
                    if allele in {"A", "C", "G", "T"}:
                        counts[allele] += depth
                    else:
                        counts["other"] += depth
                total_cov = int(fmt_map["DP"]) if fmt_map.get("DP", "").isdigit() else sum(counts.values())
                raw_dp = int(info_map["DP"]) if info_map.get("DP", "").isdigit() else total_cov
                out_f.write(
                    f"{chrom}\t{pos}\t{ref}\t{counts['A']}\t{counts['C']}\t{counts['G']}\t{counts['T']}\t{counts['other']}\t{total_cov}\t{raw_dp}\n"
                )
                rows_written += 1
        if rows_written == 0:
            raise RuntimeError(f"No data rows found in {vcf_path}")
        tmp_tsv.replace(out_tsv)
    finally:
        tmp_tsv.unlink(missing_ok=True)
    return out_tsv


def write_srr_summary(
    summary_path: Path,
    gse: str | None,
    srr_id: str,
    read_mode: str,
    block_size: int,
    min_depth: int,
    a: int,
    blocks_downloaded: int,
    total_reads_processed: int,
    nuclear_filter_enabled: bool,
    mt_mapped_reads_before_nuclear_filter: int,
    nuclear_filtered_reads: int,
    stop_reason: str,
    ref_len: int,
    curr_stats: dict[str, int | float],
    prev_stats: dict[str, int | float],
    status: str = "completed",
    exclude_edges: int = 0,
    max_blocks: int | None = None,
    target_median_depth: float | None = None,
    target_covered_pct: float | None = None,
    download_connections: int = 2,
) -> Path:
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    added_loci = int(curr_stats["covered_loci_ge_min_depth"]) - int(prev_stats["covered_loci_ge_min_depth"])
    added_mean_depth = float(curr_stats["mean_depth"]) - float(prev_stats["mean_depth"])
    added_median_depth = float(curr_stats["median_depth"]) - float(prev_stats["median_depth"])

    row = {
        "gse": gse or "",
        "srr": srr_id,
        "status": status,
        "read_mode": read_mode,
        "block_size": block_size,
        "min_depth": min_depth,
        "plateau_a": a,
        "exclude_edges": exclude_edges,
        "max_blocks": "" if max_blocks is None else max_blocks,
        "target_median_depth": "" if target_median_depth is None else target_median_depth,
        "target_covered_pct": "" if target_covered_pct is None else target_covered_pct,
        "download_connections": download_connections,
        "blocks_downloaded": blocks_downloaded,
        "total_reads_processed": total_reads_processed,
        "nuclear_filter_enabled": nuclear_filter_enabled,
        "mt_mapped_reads_before_nuclear_filter": mt_mapped_reads_before_nuclear_filter,
        "nuclear_filtered_reads": nuclear_filtered_reads,
        "mt_mapped_reads_kept": mt_mapped_reads_before_nuclear_filter - nuclear_filtered_reads,
        "stop_reason": stop_reason,
        "ref_length": ref_len,
        "final_covered_bases": int(curr_stats["covered_bases"]),
        "final_covered_loci_ge_min_depth": int(curr_stats["covered_loci_ge_min_depth"]),
        "final_covered_pct_ge_min_depth": f"{float(curr_stats.get('covered_pct_ge_min_depth', 0.0)):.4f}",
        "final_mean_depth": f"{float(curr_stats['mean_depth']):.4f}",
        "final_median_depth": f"{float(curr_stats['median_depth']):.4f}",
        "final_max_depth": int(curr_stats["max_depth"]),
        "last_iter_added_covered_loci_ge_min_depth": added_loci,
        "last_iter_added_mean_depth": f"{added_mean_depth:.4f}",
        "last_iter_added_median_depth": f"{added_median_depth:.4f}",
    }
    tmp_path = summary_path.with_suffix(summary_path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(row)
    tmp_path.replace(summary_path)
    return summary_path


def plot_depth(depth_file_path: Path, title_label: str, out_png_path: Path) -> Path:
    positions: list[int] = []
    depths: list[int] = []
    with depth_file_path.open("r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                positions.append(int(parts[1]))
                depths.append(int(parts[2]))

    log_depths = [max(d, 1) for d in depths]
    max_x = max(16569, max(positions)) if positions else 16569

    fig, (ax_lin, ax_log) = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
    ax_lin.plot(positions, depths, linewidth=0.8)
    ax_lin.set_title(f"chrM Coverage Depth (Linear vs. Log) - {title_label}")
    ax_lin.set_ylabel("Depth (linear)")
    ax_lin.set_xlim(1, max_x)

    ax_log.plot(positions, log_depths, linewidth=0.8)
    ax_log.set_yscale("log")
    ax_log.set_xlabel("Position on chrM (bp)")
    ax_log.set_ylabel("Depth (log10, 0 -> 1)")
    ax_log.set_xlim(1, max_x)

    out_png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png_path, dpi=150)
    plt.close(fig)
    return out_png_path


def ask2continue(context_msg: str) -> None:
    while True:
        ans = input(f"\n[{context_msg}] Continue pipeline? [y/n] (or 'q' to quit): ").strip().lower()
        if ans in {"y", "yes"}:
            return
        if ans in {"n", "no", "q", "quit", "exit"}:
            print("Stopping pipeline by user request.")
            sys.exit(0)
        print("Please enter 'y' to continue or 'n' to stop.")


def preview_first_lines(cmd: list[str], n_lines: int = 10) -> list[str]:
    lines: list[str] = []
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) as proc:
        assert proc.stdout is not None
        for _ in range(n_lines):
            line = proc.stdout.readline()
            if not line:
                break
            lines.append(line.rstrip("\n"))
        proc.stdout.close()
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
    return lines


def approve_res(file_type: str, filepath: Path, label: str, srr_id: str, gse: str | None) -> None:
    gse_label = gse if gse else "N/A"
    print(f"Preview ({file_type}) of {label} in SRR: {srr_id}, GSE: {gse_label}")
    if file_type in {"sam", "pileup", "depth"}:
        cmd = ["head", "-n", "10", str(filepath)]
    elif file_type == "bam":
        cmd = ["samtools", "view", str(filepath)]
    else:
        raise ValueError(f"Unsupported file_type: {file_type}")
    print("\n".join(preview_first_lines(cmd, n_lines=10)))
    ask2continue(f"GSE={gse_label}, SRR={srr_id}, block={label}")



