import csv
import gzip
import io
import json
from pathlib import Path
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

from mt_miner.config import (
    BIOSAMPLE_PATTERN,
    EUTILS_URL,
    SRP_PATTERN,
    SRR_PATTERN,
    SRX_PATTERN,
)


def fetch_bytes(url: str, retries: int = 3) -> bytes:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return r.read()
        except Exception as exc:
            last_err = exc
            if attempt < retries - 1:
                time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed fetching {url}: {last_err}")


def fetch_text(url: str, retries: int = 3) -> str:
    return fetch_bytes(url, retries=retries).decode("utf-8", errors="replace")


def clean_val(val: object) -> str:
    if val is None:
        return ""
    return " ".join(str(val).replace("\t", " ").replace("\r", " ").replace("\n", " ").split())


def parse_runinfo_csv(
    txt: str,
    runs_map: dict[str, dict[str, str]],
    fieldnames: list[str],
) -> None:
    reader = csv.DictReader(io.StringIO(txt.lstrip()))
    if reader.fieldnames:
        for fn in reader.fieldnames:
            if fn and fn not in fieldnames:
                fieldnames.append(fn)
    for row in reader:
        run = (row.get("Run") or "").strip().upper()
        if SRR_PATTERN.fullmatch(run):
            runs_map[run] = {k: clean_val(v) for k, v in row.items() if k}


def runinfo_by_term(
    term: str,
    runs_map: dict[str, dict[str, str]],
    fieldnames: list[str],
) -> None:
    q = urllib.parse.quote(term, safe="")
    sr = json.loads(
        fetch_text(f"{EUTILS_URL}/esearch.fcgi?db=sra&term={q}&usehistory=y&retmax=0&retmode=json")
    )["esearchresult"]
    time.sleep(0.4)
    count = int(sr.get("count", 0))
    for start in range(0, count, 500):
        we = urllib.parse.quote(sr["webenv"], safe="")
        qk = urllib.parse.quote(sr["querykey"], safe="")
        txt = fetch_text(
            f"{EUTILS_URL}/efetch.fcgi?db=sra&query_key={qk}&WebEnv={we}&rettype=runinfo&retmode=text&retstart={start}&retmax=500"
        )
        time.sleep(0.4)
        parse_runinfo_csv(txt, runs_map, fieldnames)


def resolve_sra_runinfo(gse_acc: str) -> tuple[dict[str, dict[str, str]], list[str]]:
    term = urllib.parse.quote(f"{gse_acc}[ACCN] AND gse[ETYP]", safe="")
    ids = json.loads(
        fetch_text(f"{EUTILS_URL}/esearch.fcgi?db=gds&term={term}&retmax=20&retmode=json")
    )["esearchresult"]["idlist"]
    time.sleep(0.4)
    if not ids:
        raise RuntimeError(f"No GDS record found for {gse_acc}")

    res = json.loads(
        fetch_text(f"{EUTILS_URL}/esummary.fcgi?db=gds&id={','.join(ids)}&retmode=json")
    )["result"]
    time.sleep(0.4)

    srps: set[str] = set()
    bps: set[str] = set()
    for uid in ids:
        rec = res.get(uid, {})
        bp = (rec.get("bioproject") or "").strip().upper()
        if bp.startswith("PRJ"):
            bps.add(bp)
        for rel in rec.get("extrelations") or []:
            target = (rel.get("targetobject") or "").strip().upper()
            if SRP_PATTERN.fullmatch(target):
                srps.add(target)

    runs_map: dict[str, dict[str, str]] = {}
    fieldnames: list[str] = []

    for srp in sorted(srps):
        runinfo_by_term(f"{srp}[Study]", runs_map, fieldnames)

    if not runs_map:
        link = json.loads(
            fetch_text(f"{EUTILS_URL}/elink.fcgi?dbfrom=gds&db=sra&id={','.join(ids)}&retmode=json")
        )
        time.sleep(0.4)
        sra_ids = sorted(
            {
                str(item)
                for ls in link.get("linksets", [])
                for d in ls.get("linksetdbs", [])
                if d.get("dbto") == "sra"
                for item in d.get("links", [])
            }
        )
        for i in range(0, len(sra_ids), 200):
            txt = fetch_text(
                f"{EUTILS_URL}/efetch.fcgi?db=sra&id={','.join(sra_ids[i:i+200])}&rettype=runinfo&retmode=text"
            )
            time.sleep(0.4)
            parse_runinfo_csv(txt, runs_map, fieldnames)

    if not runs_map:
        for bp in sorted(bps):
            runinfo_by_term(f"{bp}[BioProject]", runs_map, fieldnames)

    if not runs_map:
        raise RuntimeError(f"No SRR runs found for {gse_acc}")

    return runs_map, fieldnames


def append_field(rec: dict[str, str], key: str, val: str) -> None:
    cleaned = clean_val(val)
    if not cleaned:
        return
    if key in rec and rec[key]:
        existing = rec[key].split(" | ")
        if cleaned not in existing:
            rec[key] = f"{rec[key]} | {cleaned}"
    else:
        rec[key] = cleaned


def add_characteristic(rec: dict[str, str], raw_val: str) -> None:
    cleaned = clean_val(raw_val)
    if not cleaned:
        return
    if ":" in cleaned:
        raw_k, raw_v = cleaned.split(":", 1)
        norm_k = re.sub(r"[^a-z0-9]+", "_", raw_k.strip().lower()).strip("_")
        if norm_k:
            append_field(rec, f"char_{norm_k}", raw_v)
            return
    append_field(rec, "characteristics_other", cleaned)


def add_relation(rec: dict[str, str], raw_val: str) -> None:
    cleaned = clean_val(raw_val)
    if not cleaned:
        return
    for match in BIOSAMPLE_PATTERN.findall(cleaned.upper()):
        append_field(rec, "BioSample", match)
    for match in SRX_PATTERN.findall(cleaned.upper()):
        append_field(rec, "SRX", match)
    append_field(rec, "relation", cleaned)


def parse_geo_soft(soft_text: str) -> list[dict[str, str]]:
    samples: list[dict[str, str]] = []
    curr: dict[str, str] | None = None
    for line in soft_text.splitlines():
        if line.startswith("^SAMPLE ="):
            if curr is not None:
                samples.append(curr)
            gsm_id = line.split("=", 1)[1].strip().upper()
            curr = {"GSM": gsm_id}
        elif curr is not None and line.startswith("!Sample_") and "=" in line:
            k_part, v_part = line[len("!Sample_") :].split("=", 1)
            key = k_part.strip()
            val = v_part.strip()
            if key == "geo_accession":
                curr["GSM"] = clean_val(val).upper()
            elif key.startswith("characteristics"):
                add_characteristic(curr, val)
            elif key == "relation":
                add_relation(curr, val)
            else:
                append_field(curr, key, val)
    if curr is not None:
        samples.append(curr)
    return samples


def parse_series_matrix(matrix_text: str) -> list[dict[str, str]]:
    rows: list[tuple[str, list[str]]] = []
    for line in matrix_text.splitlines():
        if line.startswith("!Sample_"):
            parts = next(csv.reader([line], delimiter="\t"))
            rows.append((parts[0][len("!Sample_") :], parts[1:]))
    if not rows:
        return []
    n_samples = max(len(vals) for _, vals in rows)
    samples: list[dict[str, str]] = [{} for _ in range(n_samples)]
    for key, vals in rows:
        for idx, val in enumerate(vals):
            rec = samples[idx]
            if key == "geo_accession":
                rec["GSM"] = clean_val(val).upper()
            elif key.startswith("characteristics"):
                add_characteristic(rec, val)
            elif key == "relation":
                add_relation(rec, val)
            else:
                append_field(rec, key, val)
    return [s for s in samples if s.get("GSM")]


def fetch_geo_samples(gse_acc: str) -> list[dict[str, str]]:
    soft_url = (
        f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?"
        f"acc={urllib.parse.quote(gse_acc)}&targ=gsm&form=text&view=quick"
    )
    try:
        samples = parse_geo_soft(fetch_text(soft_url))
        if samples:
            return samples
    except Exception:
        pass

    num = gse_acc[3:]
    prefix = "GSE" + (num[:-3] if len(num) > 3 else "") + "nnn"
    matrix_dir = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse_acc}/matrix/"
    all_samples: list[dict[str, str]] = []
    try:
        listing = fetch_text(matrix_dir)
        files = sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', listing)))
        if not files:
            files = [f"{gse_acc}_series_matrix.txt.gz"]
        for fname in files:
            raw = fetch_bytes(matrix_dir + fname)
            txt = gzip.decompress(raw).decode("utf-8", errors="replace")
            all_samples.extend(parse_series_matrix(txt))
    except Exception as exc:
        print(f"[WARN] Could not fetch GEO clinical metadata for {gse_acc}: {exc}", file=sys.stderr)
    return all_samples


def write_sra_metadata(
    out_path: Path,
    runs_map: dict[str, dict[str, str]],
    fieldnames: list[str],
) -> Path:
    cols = list(fieldnames) if fieldnames else sorted({k for r in runs_map.values() for k in r.keys()})
    if "Run" in cols:
        cols.remove("Run")
    cols = ["Run"] + cols
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for run in sorted(runs_map.keys()):
            writer.writerow(runs_map[run])
    tmp_path.replace(out_path)
    return out_path


def write_geo_metadata(
    out_path: Path,
    gse_acc: str,
    samples: list[dict[str, str]],
    runs_map: dict[str, dict[str, str]],
) -> Path | None:
    if not samples:
        return None
    gsm_to_srrs: dict[str, set[str]] = {}
    srx_to_srrs: dict[str, set[str]] = {}
    bs_to_srrs: dict[str, set[str]] = {}
    for run, row in runs_map.items():
        sn = (row.get("SampleName") or "").strip().upper()
        exp = (row.get("Experiment") or "").strip().upper()
        bs = (row.get("BioSample") or "").strip().upper()
        if sn:
            gsm_to_srrs.setdefault(sn, set()).add(run)
        if exp:
            srx_to_srrs.setdefault(exp, set()).add(run)
        if bs:
            bs_to_srrs.setdefault(bs, set()).add(run)

    for rec in samples:
        rec["GSE"] = gse_acc
        matched: set[str] = set()
        gsm = rec.get("GSM", "").upper()
        if gsm in gsm_to_srrs:
            matched.update(gsm_to_srrs[gsm])
        for srx in [x.strip().upper() for x in rec.get("SRX", "").split("|") if x.strip()]:
            matched.update(srx_to_srrs.get(srx, set()))
        for bs in [x.strip().upper() for x in rec.get("BioSample", "").split("|") if x.strip()]:
            matched.update(bs_to_srrs.get(bs, set()))
        rec["SRR"] = ";".join(sorted(matched))

    priority = [
        "GSE",
        "GSM",
        "SRR",
        "SRX",
        "BioSample",
        "title",
        "source_name_ch1",
        "organism_ch1",
        "molecule_ch1",
        "library_strategy",
        "library_source",
        "library_selection",
        "platform_id",
        "description",
    ]
    all_keys = {k for rec in samples for k in rec.keys()}
    char_keys = sorted(k for k in all_keys if k.startswith("char_"))
    other_keys = sorted(k for k in all_keys if k not in priority and not k.startswith("char_"))
    cols = [k for k in priority if k in all_keys] + char_keys + other_keys

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for rec in sorted(samples, key=lambda r: r.get("GSM", "")):
            writer.writerow(rec)
    tmp_path.replace(out_path)
    return out_path


def fetch_and_save_study_metadata(
    gse_acc: str,
    sra_meta_path: Path,
    geo_meta_path: Path,
    srr_list_path: Path,
) -> tuple[list[str], Path, Path | None]:
    runs_map, fieldnames = resolve_sra_runinfo(gse_acc)
    saved_sra = write_sra_metadata(sra_meta_path, runs_map, fieldnames)
    geo_samples = fetch_geo_samples(gse_acc)
    saved_geo = write_geo_metadata(geo_meta_path, gse_acc, geo_samples, runs_map)

    srrs = sorted(runs_map.keys())
    srr_list_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_srr = srr_list_path.with_suffix(srr_list_path.suffix + ".tmp")
    with tmp_srr.open("w", encoding="utf-8") as f:
        for srr in srrs:
            f.write(f"{srr}\n")
    tmp_srr.replace(srr_list_path)
    return srrs, saved_sra, saved_geo


def fetch_geo_sample_by_gsm(gsm_acc: str) -> dict[str, str] | None:
    gsm = gsm_acc.strip().upper()
    if not re.fullmatch(r"GSM[0-9]+", gsm):
        return None
    soft_url = (
        f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?"
        f"acc={urllib.parse.quote(gsm)}&targ=self&form=text&view=quick"
    )
    try:
        samples = parse_geo_soft(fetch_text(soft_url))
        return samples[0] if samples else None
    except Exception as exc:
        print(f"[WARN] Could not fetch GEO metadata for {gsm}: {exc}", file=sys.stderr)
        return None


def fetch_biosample_attributes(biosample_acc: str) -> dict[str, str]:
    acc = biosample_acc.strip().upper()
    if not BIOSAMPLE_PATTERN.fullmatch(acc):
        return {}
    attrs: dict[str, str] = {}
    try:
        q = urllib.parse.quote(f"{acc}[ACCN]", safe="")
        sr = json.loads(
            fetch_text(f"{EUTILS_URL}/esearch.fcgi?db=biosample&term={q}&retmax=5&retmode=json")
        )["esearchresult"]
        time.sleep(0.4)
        ids = sr.get("idlist") or []
        if not ids:
            return {}
        xml_text = fetch_text(
            f"{EUTILS_URL}/efetch.fcgi?db=biosample&id={ids[0]}&retmode=xml"
        )
        time.sleep(0.4)
        root = ET.fromstring(xml_text)
        title_el = root.find(".//Description/Title")
        if title_el is not None and title_el.text:
            append_field(attrs, "biosample_title", title_el.text)
        for attr_el in root.findall(".//Attributes/Attribute"):
            val = clean_val(attr_el.text or "")
            if not val:
                continue
            raw_key = (
                attr_el.attrib.get("harmonized_name")
                or attr_el.attrib.get("attribute_name")
                or attr_el.attrib.get("display_name")
                or ""
            )
            norm_k = re.sub(r"[^a-z0-9]+", "_", raw_key.strip().lower()).strip("_")
            if norm_k:
                append_field(attrs, f"char_{norm_k}", val)
    except Exception as exc:
        print(f"[WARN] Could not fetch BioSample metadata for {acc}: {exc}", file=sys.stderr)
    return attrs


def _read_tsv_rows(path: Path | None) -> list[dict[str, str]]:
    if path is None or not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _build_srr_metadata_record(
    srr_id: str,
    gse: str | None,
    sra_row: dict[str, str],
    geo_rows: list[dict[str, str]],
    biosample_attrs: dict[str, str] | None = None,
) -> tuple[dict[str, str], dict[str, object]]:
    geo_merged: dict[str, str] = {}
    for row in geo_rows:
        for k, v in row.items():
            if k:
                append_field(geo_merged, k, v)

    characteristics: dict[str, str] = {}
    for k, v in sorted(geo_merged.items()):
        if k.startswith("char_") and v:
            append_field(characteristics, k[len("char_") :], v)
    if biosample_attrs:
        for k, v in sorted(biosample_attrs.items()):
            if k.startswith("char_") and v:
                append_field(characteristics, k[len("char_") :], v)

    sra_sample_name = sra_row.get("SampleName", "")
    gsm_val = geo_merged.get("GSM", "")
    if not gsm_val and re.fullmatch(r"GSM[0-9]+", sra_sample_name.upper()):
        gsm_val = sra_sample_name.upper()

    gse_val = (gse or geo_merged.get("GSE") or geo_merged.get("series_id") or "").strip()
    srx_val = sra_row.get("Experiment") or geo_merged.get("SRX", "")
    biosample_val = sra_row.get("BioSample") or geo_merged.get("BioSample", "")
    bioproject_val = sra_row.get("BioProject", "")
    sra_study_val = sra_row.get("SRAStudy", "")

    geo_title = geo_merged.get("title") or (
        biosample_attrs.get("biosample_title", "") if biosample_attrs else ""
    )
    geo_source = geo_merged.get("source_name_ch1", "")
    geo_organism = geo_merged.get("organism_ch1") or sra_row.get("ScientificName", "")
    geo_description = geo_merged.get("description", "")

    flat: dict[str, str] = {
        "srr": srr_id,
        "gse": gse_val,
        "gsm": gsm_val,
        "srx": srx_val,
        "biosample": biosample_val,
        "bioproject": bioproject_val,
        "sra_study": sra_study_val,
        "geo_title": geo_title,
        "geo_source_name": geo_source,
        "geo_organism": geo_organism,
        "geo_description": geo_description,
    }

    for k, v in sorted(characteristics.items()):
        flat[f"char_{k}"] = v

    if geo_merged.get("characteristics_other"):
        flat["characteristics_other"] = geo_merged["characteristics_other"]

    skip_geo_keys = {
        "GSE",
        "GSM",
        "SRR",
        "SRX",
        "BioSample",
        "title",
        "source_name_ch1",
        "organism_ch1",
        "description",
        "characteristics_other",
    }
    for k, v in sorted(geo_merged.items()):
        if k in skip_geo_keys or k.startswith("char_") or not v:
            continue
        flat[f"geo_{k}"] = v

    for k, v in sorted(sra_row.items()):
        if not k or not v or k == "Run":
            continue
        flat[f"sra_{k}"] = v

    structured: dict[str, object] = {
        "srr": srr_id,
        "gse": gse_val,
        "gsm": gsm_val,
        "srx": srx_val,
        "biosample": biosample_val,
        "bioproject": bioproject_val,
        "sra_study": sra_study_val,
        "clinical_summary": {
            "title": geo_title,
            "source_name": geo_source,
            "organism": geo_organism,
            "description": geo_description,
            "characteristics": characteristics,
            "characteristics_other": geo_merged.get("characteristics_other", ""),
        },
        "geo": geo_merged,
        "biosample_attributes": biosample_attrs or {},
        "sra": sra_row,
    }

    return flat, structured


def load_srr_metadata_from_study_files(
    srr_id: str,
    gse: str | None,
    sra_meta_path: Path | None,
    geo_meta_path: Path | None,
) -> tuple[dict[str, str], dict[str, object]] | None:
    srr_upper = srr_id.strip().upper()
    sra_row: dict[str, str] = {}
    for row in _read_tsv_rows(sra_meta_path):
        if (row.get("Run") or "").strip().upper() == srr_upper:
            sra_row = {k: clean_val(v) for k, v in row.items() if k}
            break

    sra_gsm = (sra_row.get("SampleName") or "").strip().upper()
    sra_srx = (sra_row.get("Experiment") or "").strip().upper()
    sra_bs = (sra_row.get("BioSample") or "").strip().upper()

    geo_rows: list[dict[str, str]] = []
    for row in _read_tsv_rows(geo_meta_path):
        srr_list = [x.strip().upper() for x in (row.get("SRR") or "").split(";") if x.strip()]
        row_gsm = (row.get("GSM") or "").strip().upper()
        row_srx = [x.strip().upper() for x in (row.get("SRX") or "").split("|") if x.strip()]
        row_bs = [x.strip().upper() for x in (row.get("BioSample") or "").split("|") if x.strip()]
        if (
            srr_upper in srr_list
            or (sra_gsm and row_gsm == sra_gsm)
            or (sra_srx and sra_srx in row_srx)
            or (sra_bs and sra_bs in row_bs)
        ):
            geo_rows.append({k: clean_val(v) for k, v in row.items() if k})

    if not sra_row and not geo_rows:
        return None

    return _build_srr_metadata_record(
        srr_id=srr_upper,
        gse=gse,
        sra_row=sra_row,
        geo_rows=geo_rows,
    )


def fetch_single_srr_metadata(
    srr_id: str,
    gse: str | None = None,
) -> tuple[dict[str, str], dict[str, object]] | None:
    srr_upper = srr_id.strip().upper()
    runs_map: dict[str, dict[str, str]] = {}
    fieldnames: list[str] = []
    try:
        runinfo_by_term(f"{srr_upper}[ACCN]", runs_map, fieldnames)
    except Exception as exc:
        print(f"[WARN] Could not fetch SRA runinfo for {srr_upper}: {exc}", file=sys.stderr)
        return None

    sra_row = runs_map.get(srr_upper, {})
    if not sra_row:
        return None

    geo_rows: list[dict[str, str]] = []
    sample_name = (sra_row.get("SampleName") or "").strip().upper()
    if re.fullmatch(r"GSM[0-9]+", sample_name):
        geo_rec = fetch_geo_sample_by_gsm(sample_name)
        if geo_rec is not None:
            geo_rows.append(geo_rec)

    biosample_acc = (sra_row.get("BioSample") or "").strip().upper()
    biosample_attrs = fetch_biosample_attributes(biosample_acc) if biosample_acc else {}

    return _build_srr_metadata_record(
        srr_id=srr_upper,
        gse=gse,
        sra_row=sra_row,
        geo_rows=geo_rows,
        biosample_attrs=biosample_attrs,
    )


def save_srr_metadata(
    work_dir: Path,
    flat: dict[str, str],
    structured: dict[str, object],
) -> tuple[Path, Path]:
    work_dir.mkdir(parents=True, exist_ok=True)
    json_path = work_dir / "srr_metadata.json"
    tsv_path = work_dir / "srr_metadata.tsv"

    tmp_json = json_path.with_suffix(json_path.suffix + ".tmp")
    with tmp_json.open("w", encoding="utf-8") as f:
        json.dump(structured, f, indent=2, ensure_ascii=False)
    tmp_json.replace(json_path)

    tmp_tsv = tsv_path.with_suffix(tsv_path.suffix + ".tmp")
    cols = list(flat.keys())
    with tmp_tsv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerow(flat)
    tmp_tsv.replace(tsv_path)

    return json_path, tsv_path


def resolve_and_save_srr_metadata(
    srr_id: str,
    work_dir: Path,
    gse: str | None = None,
    sra_meta_path: Path | None = None,
    geo_meta_path: Path | None = None,
    fetch_remote: bool = True,
) -> tuple[Path, Path] | None:
    record = load_srr_metadata_from_study_files(
        srr_id=srr_id,
        gse=gse,
        sra_meta_path=sra_meta_path,
        geo_meta_path=geo_meta_path,
    )
    if record is None and fetch_remote:
        record = fetch_single_srr_metadata(srr_id=srr_id, gse=gse)
    if record is None:
        print(f"[WARN] No metadata resolved for {srr_id}", file=sys.stderr)
        return None
    flat, structured = record
    return save_srr_metadata(work_dir=work_dir, flat=flat, structured=structured)




