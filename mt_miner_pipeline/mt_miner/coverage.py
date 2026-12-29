from pathlib import Path
import shutil
import subprocess

from mt_miner.alignment import merge_bams
from mt_miner.sra_io import log_step


def coverage_bam(
    bam_file_path: Path,
    depth_file_path: Path,
    block_name: str,
) -> Path:
    depth_cmd = ["samtools", "depth", "-d", "0", str(bam_file_path)]
    t0 = log_step(f"samtools depth ({block_name})")
    with depth_file_path.open("w", encoding="utf-8") as out_f:
        subprocess.run(depth_cmd, stdout=out_f, check=True)
    log_step(f"samtools depth ({block_name})", t0)
    return depth_file_path


def _pos_in_eval_window(pos: int, ref_len: int | None, exclude_edges: int) -> bool:
    if exclude_edges <= 0 or ref_len is None:
        return True
    return exclude_edges < pos <= (ref_len - exclude_edges)


def count_covered_loci(
    depth_file_path: Path,
    min_depth: int = 500,
    ref_len: int | None = None,
    exclude_edges: int = 0,
) -> int:
    if not depth_file_path.exists():
        return 0
    covered = 0
    with depth_file_path.open(mode="r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                pos = int(parts[1])
                if not _pos_in_eval_window(pos, ref_len, exclude_edges):
                    continue
                if int(parts[2]) >= min_depth:
                    covered += 1
    return covered


def sample_reach_depth_plateau(
    curr_depth_file_path: Path,
    prev_depth_file_path: Path,
    a: int = 10,
    min_depth: int = 500,
    ref_len: int | None = None,
    exclude_edges: int = 0,
) -> bool:
    curr_covered = count_covered_loci(
        curr_depth_file_path,
        min_depth=min_depth,
        ref_len=ref_len,
        exclude_edges=exclude_edges,
    )
    prev_covered = count_covered_loci(
        prev_depth_file_path,
        min_depth=min_depth,
        ref_len=ref_len,
        exclude_edges=exclude_edges,
    )
    return (curr_covered - prev_covered) < a


def merge_depths(coverage_a: Path, coverage_b: Path, coverage_out: Path) -> Path:
    depths: dict[tuple[str, int], int] = {}
    chroms_seen: set[str] = set()

    for path in (coverage_a, coverage_b):
        if not path.exists():
            continue
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                chrom, pos, depth = parts[0], int(parts[1]), int(parts[2])
                key = (chrom, pos)
                depths[key] = depths.get(key, 0) + depth
                chroms_seen.add(chrom)

    if len(chroms_seen) > 1:
        raise ValueError(f"Mixed chromosome names across inputs: {chroms_seen}")

    coverage_out.parent.mkdir(parents=True, exist_ok=True)
    with coverage_out.open("w", encoding="utf-8") as out_f:
        for (chrom, pos), depth in sorted(depths.items()):
            out_f.write(f"{chrom}\t{pos}\t{depth}\n")
    return coverage_out


def update_cumulative(
    cum_tree: dict[str, Path],
    block_bam_path: Path,
    block_coverage_path: Path,
    threads: int,
) -> None:
    if not cum_tree["cum_align_path"].exists():
        tmp_bam = cum_tree["new_cum_align_path"]
        tmp_cov = cum_tree["new_cum_coverage_path"]
        shutil.copy2(block_bam_path, tmp_bam)
        tmp_bam.replace(cum_tree["cum_align_path"])
        shutil.copy2(block_coverage_path, tmp_cov)
        tmp_cov.replace(cum_tree["cum_coverage_path"])
        return

    merge_bams(
        cum_tree["cum_align_path"],
        block_bam_path,
        cum_tree["new_cum_align_path"],
        threads=threads,
    )
    cum_tree["new_cum_align_path"].replace(cum_tree["cum_align_path"])

    merge_depths(
        cum_tree["cum_coverage_path"],
        block_coverage_path,
        cum_tree["new_cum_coverage_path"],
    )
    cum_tree["new_cum_coverage_path"].replace(cum_tree["cum_coverage_path"])


def compute_depth_stats(
    depth_file_path: Path,
    ref_len: int,
    min_depth: int = 500,
    exclude_edges: int = 0,
) -> dict[str, int | float]:
    eval_ref_len = max(0, ref_len - 2 * exclude_edges) if exclude_edges > 0 else ref_len
    if not depth_file_path.exists():
        return {
            "covered_bases": 0,
            "covered_loci_ge_min_depth": 0,
            "covered_pct_ge_min_depth": 0.0,
            "mean_depth": 0.0,
            "median_depth": 0.0,
            "max_depth": 0,
        }
    depths: list[int] = []
    covered_ge_min = 0
    total_depth = 0
    max_depth = 0
    with depth_file_path.open("r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                pos = int(parts[1])
                if not _pos_in_eval_window(pos, ref_len, exclude_edges):
                    continue
                d = int(parts[2])
                depths.append(d)
                total_depth += d
                if d > max_depth:
                    max_depth = d
                if d >= min_depth:
                    covered_ge_min += 1
    covered_bases = len(depths)
    denom = max(eval_ref_len, covered_bases)
    if denom == 0:
        return {
            "covered_bases": 0,
            "covered_loci_ge_min_depth": 0,
            "covered_pct_ge_min_depth": 0.0,
            "mean_depth": 0.0,
            "median_depth": 0.0,
            "max_depth": 0,
        }
    mean_depth = total_depth / denom
    covered_pct = (100.0 * covered_ge_min) / denom
    zero_count = denom - covered_bases
    depths.sort()

    def get_val(idx: int) -> int:
        if idx < zero_count:
            return 0
        return depths[idx - zero_count]

    mid = denom // 2
    if denom % 2 == 1:
        median_depth = float(get_val(mid))
    else:
        median_depth = (get_val(mid - 1) + get_val(mid)) / 2.0

    return {
        "covered_bases": covered_bases,
        "covered_loci_ge_min_depth": covered_ge_min,
        "covered_pct_ge_min_depth": covered_pct,
        "mean_depth": mean_depth,
        "median_depth": median_depth,
        "max_depth": max_depth,
    }



