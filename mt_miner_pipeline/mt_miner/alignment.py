from pathlib import Path
import subprocess

from mt_miner.sra_io import log_step

RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(seq: str) -> str:
    return seq.translate(RC_TABLE)[::-1]


def get_sam_as_score(parts: list[str]) -> int | None:
    for tag in parts[11:]:
        if tag.startswith("AS:i:"):
            return int(tag[5:])
    return None


def get_read_end(flag: int) -> int:
    if flag & 64:
        return 1
    if flag & 128:
        return 2
    return 0


def align_block(
    fastq_paths: list[Path],
    ref_fasta: Path,
    sam_file_path: Path,
    block_name: str,
    srr_id: str,
    threads: int,
    quiet: bool = True,
) -> Path:
    bwa_cmd = [
        "bwa",
        "mem",
        "-t",
        str(threads),
        str(ref_fasta),
        *[str(p) for p in fastq_paths],
    ]
    t0 = log_step(f"bwa alignment ({block_name}) in {srr_id}")
    bwa_stderr = subprocess.DEVNULL if quiet else None
    with sam_file_path.open("w", encoding="utf-8") as out_f:
        subprocess.run(bwa_cmd, stdout=out_f, stderr=bwa_stderr, check=True)
    log_step(f"bwa alignment ({block_name})", t0)

    if not (sam_file_path.exists() and sam_file_path.stat().st_size > 0):
        raise RuntimeError(f"Failed creating SAM file for {block_name} in {srr_id}.")
    return sam_file_path


def collect_nuclear_scores(
    bwa_cmd: list[str],
    mt_contigs: set[str],
    nuc_best_as: dict[tuple[str, int], int],
    is_paired: bool,
    quiet: bool,
) -> None:
    bwa_stderr = subprocess.DEVNULL if quiet else None
    with subprocess.Popen(
        bwa_cmd,
        stdout=subprocess.PIPE,
        stderr=bwa_stderr,
        text=True,
    ) as proc:
        assert proc.stdout is not None
        for line in proc.stdout:
            if not line or line.startswith("@"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            flag = int(parts[1])
            if flag & 4:
                continue
            if parts[2] in mt_contigs:
                continue
            as_score = get_sam_as_score(parts)
            if as_score is None:
                continue
            raw_qname = parts[0]
            if is_paired:
                key = (raw_qname, get_read_end(flag))
            else:
                qname, end_str = raw_qname.rsplit("__MTEND", 1)
                key = (qname, int(end_str))
            prev = nuc_best_as.get(key)
            if prev is None or as_score > prev:
                nuc_best_as[key] = as_score
        ret = proc.wait()
    if ret != 0:
        raise RuntimeError(f"Nuclear bwa mem failed with exit code {ret}")


def filter_sam_against_nuclear(
    mt_sam_path: Path,
    nuclear_ref_fasta: Path,
    mt_contigs: set[str],
    work_dir: Path,
    block_name: str,
    srr_id: str,
    threads: int,
    quiet: bool = True,
) -> tuple[Path, int, int]:
    t0 = log_step(f"nuclear genome comparison ({block_name}) in {srr_id}")
    mt_best_as: dict[tuple[str, int], int] = {}
    read_seqs: dict[tuple[str, int], tuple[str, str]] = {}

    with mt_sam_path.open("r", encoding="utf-8") as f:
        for line in f:
            if not line or line.startswith("@"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            flag = int(parts[1])
            if flag & 4:
                continue
            key = (parts[0], get_read_end(flag))
            as_score = get_sam_as_score(parts)
            if as_score is not None:
                prev = mt_best_as.get(key)
                if prev is None or as_score > prev:
                    mt_best_as[key] = as_score
            seq = parts[9]
            qual = parts[10]
            if seq != "*" and (key not in read_seqs or (not (flag & 256) and not (flag & 2048))):
                if flag & 16:
                    read_seqs[key] = (reverse_complement(seq), qual[::-1])
                else:
                    read_seqs[key] = (seq, qual)

    if not mt_best_as:
        log_step(f"nuclear genome comparison ({block_name}, 0 mapped reads)", t0)
        return mt_sam_path, 0, 0

    nuc_r1_path = work_dir / "temp_nuc_r1.fastq"
    nuc_r2_path = work_dir / "temp_nuc_r2.fastq"
    nuc_single_path = work_dir / "temp_nuc_single.fastq"

    paired_qnames: set[str] = set()
    by_qname: dict[str, set[int]] = {}
    for qname, end in read_seqs:
        by_qname.setdefault(qname, set()).add(end)
    for qname, ends in by_qname.items():
        if 1 in ends and 2 in ends:
            paired_qnames.add(qname)

    has_paired = False
    has_single = False
    with (
        nuc_r1_path.open("w", encoding="utf-8") as r1_f,
        nuc_r2_path.open("w", encoding="utf-8") as r2_f,
        nuc_single_path.open("w", encoding="utf-8") as s_f,
    ):
        for qname in sorted(paired_qnames):
            seq1, qual1 = read_seqs[(qname, 1)]
            seq2, qual2 = read_seqs[(qname, 2)]
            r1_f.write(f"@{qname}\n{seq1}\n+\n{qual1}\n")
            r2_f.write(f"@{qname}\n{seq2}\n+\n{qual2}\n")
            has_paired = True
        for (qname, end), (seq, qual) in read_seqs.items():
            if qname in paired_qnames and end in (1, 2):
                continue
            s_f.write(f"@{qname}__MTEND{end}\n{seq}\n+\n{qual}\n")
            has_single = True

    nuc_best_as: dict[tuple[str, int], int] = {}
    try:
        if has_paired:
            collect_nuclear_scores(
                [
                    "bwa",
                    "mem",
                    "-t",
                    str(threads),
                    str(nuclear_ref_fasta),
                    str(nuc_r1_path),
                    str(nuc_r2_path),
                ],
                mt_contigs=mt_contigs,
                nuc_best_as=nuc_best_as,
                is_paired=True,
                quiet=quiet,
            )
        if has_single:
            collect_nuclear_scores(
                [
                    "bwa",
                    "mem",
                    "-t",
                    str(threads),
                    str(nuclear_ref_fasta),
                    str(nuc_single_path),
                ],
                mt_contigs=mt_contigs,
                nuc_best_as=nuc_best_as,
                is_paired=False,
                quiet=quiet,
            )
    finally:
        nuc_r1_path.unlink(missing_ok=True)
        nuc_r2_path.unlink(missing_ok=True)
        nuc_single_path.unlink(missing_ok=True)

    discard_keys = {
        key
        for key, mt_score in mt_best_as.items()
        if key in nuc_best_as and nuc_best_as[key] > mt_score
    }

    filtered_sam_path = work_dir / "temp_align_filtered.sam"
    with (
        mt_sam_path.open("r", encoding="utf-8") as in_f,
        filtered_sam_path.open("w", encoding="utf-8") as out_f,
    ):
        for line in in_f:
            if line.startswith("@"):
                out_f.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            flag = int(parts[1])
            if flag & 4:
                continue
            if (parts[0], get_read_end(flag)) in discard_keys:
                continue
            out_f.write(line)

    mt_sam_path.unlink(missing_ok=True)
    log_step(
        f"nuclear genome comparison ({block_name}: filtered {len(discard_keys):,}/{len(mt_best_as):,} reads)",
        t0,
    )
    return filtered_sam_path, len(mt_best_as), len(discard_keys)


def sam2bam(
    sam_file_path: Path,
    temp_unsorted_bam: Path,
    out_bam_path: Path,
    block_name: str,
    srr_id: str,
    gse: str | None,
    threads: int,
) -> Path:
    view_cmd = ["samtools", "view", "-b", "-F", "4", "-"]
    sort_cmd = [
        "samtools",
        "sort",
        "-@",
        str(threads),
        "-o",
        str(out_bam_path),
        str(temp_unsorted_bam),
    ]

    t0 = log_step(f"SAM->BAM filter & sort ({block_name})")
    with sam_file_path.open("rb") as sam_in, temp_unsorted_bam.open("wb") as bam_out:
        subprocess.run(view_cmd, stdin=sam_in, stdout=bam_out, check=True)
    subprocess.run(sort_cmd, check=True)
    temp_unsorted_bam.unlink(missing_ok=True)
    log_step(f"SAM->BAM filter & sort ({block_name})", t0)

    if not (out_bam_path.exists() and out_bam_path.stat().st_size > 0):
        raise RuntimeError(f"Failed creating BAM file for {block_name} in SRR: {srr_id}, GSE: {gse}.")
    return out_bam_path


def merge_bams(bam_a: Path, bam_b: Path, out_bam: Path, threads: int) -> Path:
    out_bam.parent.mkdir(parents=True, exist_ok=True)
    merge_cmd = [
        "samtools",
        "merge",
        "-@",
        str(threads),
        "-f",
        str(out_bam),
        str(bam_a),
        str(bam_b),
    ]
    subprocess.run(merge_cmd, check=True)
    if not (out_bam.exists() and out_bam.stat().st_size > 0):
        raise RuntimeError(f"Failed merging BAM files into {out_bam}")
    return out_bam


def pileup_bam(
    ref_fasta: Path,
    bam_path: Path,
    pileup_file_path: Path,
    srr_id: str,
    gse: str | None,
    label: str,
    quiet: bool = True,
) -> Path:
    pileup_file_path.parent.mkdir(parents=True, exist_ok=True)
    pileup_cmd = [
        "bcftools",
        "mpileup",
        "-f",
        str(ref_fasta),
        "-d",
        "10000000",
        "-I",
        "-a",
        "DP,AD,ADF,ADR,SP,INFO/AD,INFO/ADF,INFO/ADR",
        str(bam_path),
    ]
    mpileup_stderr = subprocess.DEVNULL if quiet else None
    t0 = log_step(f"bcftools mpileup ({label})")
    with pileup_file_path.open("w", encoding="utf-8") as out_f:
        subprocess.run(pileup_cmd, stdout=out_f, stderr=mpileup_stderr, check=True)
    log_step(f"bcftools mpileup ({label})", t0)

    if not (pileup_file_path.exists() and pileup_file_path.stat().st_size > 0):
        raise RuntimeError(f"Failed creating pileup for {label} in SRR: {srr_id}, GSE: {gse}.")
    return pileup_file_path




