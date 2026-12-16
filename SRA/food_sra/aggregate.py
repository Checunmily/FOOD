"""Stage 3: Batch BioSample metadata retrieval (cached), hash-dedup, and BioSample-level aggregation."""

from __future__ import annotations

import logging
import os
from pathlib import Path
import re
import ssl
import time
import xml.etree.ElementTree as ET
import pandas as pd
import requests
from requests.adapters import HTTPAdapter

from .config import PipelineConfig, config_fingerprint
from .io_utils import (
    FunnelTracker,
    JsonlCache,
    atomic_write_tsv,
    is_missing,
    is_stage_fresh,
    write_stage_manifest,
)

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


class _NcbiSSLAdapter(HTTPAdapter):
    def init_poolmanager(self, *args, **kwargs):
        ctx = ssl.create_default_context()
        if hasattr(ssl, "OP_IGNORE_UNEXPECTED_EOF"):
            ctx.options |= ssl.OP_IGNORE_UNEXPECTED_EOF
        kwargs["ssl_context"] = ctx
        return super().init_poolmanager(*args, **kwargs)


STRAIN_ATTRS = (
    "strain",
    "breed",
    "ecotype",
    "genotype",
    "genetic_background",
    "cultivar",
)

STRAIN_PLACEHOLDERS = {
    "",
    "missing",
    "not applicable",
    "not_applicable",
    "not collected",
    "not provided",
    "not determined",
    "unknown",
    "na",
    "n/a",
    "none",
    "-",
}

EXTRA_NOTE_ATTRS = (
    "cell_line",
    "cell_type",
    "sample_type",
    "biomaterial_provider",
    "disease",
    "host_disease",
    "tumor",
    "source_name",
    "isolate",
)

STAGE3_COLS = [
    "DB",
    "BioSample",
    "Sex",
    "Tissue",
    "Strain_Genotype",
    "Sample_Attributes_Note",
    "ScientificName",
    "TaxID",
    "Lineage",
    "Superkingdom",
    "Phylum",
    "Class",
    "Order",
    "Family",
    "Genus",
    "Species",
    "If_chor",
    "If_vert",
    "If_mamm",
    "RunCount",
    "Raw_RunCount",
    "Dup_Runs_Excluded",
    "Cross_Sample_Dup_Flag",
    "Spots",
    "Total_Bases",
    "Avg_Read_Len",
    "Size_MB",
    "DataSize_GB",
    "BaseCount_GB",
    "BioProject",
    "SRAStudy",
    "Sequencer_Model",
    "Consent",
    "Latest_ReleaseDate",
    "Sample_Names",
    "Library_Names",
    "Runs",
    "All_Runs",
]


def _norm_attr_key(raw: str) -> str:
    return re.sub(r"[\s_-]+", "_", str(raw or "").strip().lower())


def parse_biosample_xml_records(xml_text: str) -> dict[str, dict[str, str]]:
    """Parse NCBI BioSample XML (<BioSampleSet> or single <BioSample> or esummary XML) into dicts."""
    parsed: dict[str, dict[str, str]] = {}
    if not xml_text or not xml_text.strip():
        return parsed
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        logging.warning("XML parse error in BioSample response: %s", exc)
        return parsed

    bs_nodes = [root] if root.tag == "BioSample" else root.findall(".//BioSample")
    for bs_el in bs_nodes:
        acc = (bs_el.get("accession") or "").strip()
        if not acc:
            for id_el in bs_el.findall("./Ids/Id"):
                if id_el.get("db") == "BioSample" and id_el.text:
                    acc = id_el.text.strip()
                    break
        if not acc:
            continue

        sex = ""
        tissues: list[str] = []
        notes: list[str] = []
        strain_parts: list[str] = []
        attrs_el = bs_el.find("Attributes")
        if attrs_el is not None:
            for attr in attrs_el.findall("Attribute"):
                names = {
                    _norm_attr_key(attr.get("attribute_name") or ""),
                    _norm_attr_key(attr.get("harmonized_name") or ""),
                    _norm_attr_key(attr.get("display_name") or ""),
                }
                names.discard("")
                val = (attr.text or "").strip()
                if not val:
                    continue
                val_lower = val.lower()

                if "sex" in names and not sex and val_lower not in STRAIN_PLACEHOLDERS:
                    sex = val
                if "tissue" in names and val_lower not in STRAIN_PLACEHOLDERS:
                    if not any(t.lower() == val_lower for t in tissues):
                        tissues.append(val)

                matched_extra = [k for k in EXTRA_NOTE_ATTRS if k in names]
                if matched_extra:
                    entry = f"{matched_extra[0]}={val}"
                    if entry not in notes:
                        notes.append(entry)

                matched_strain = [k for k in STRAIN_ATTRS if k in names]
                if matched_strain and val_lower not in STRAIN_PLACEHOLDERS:
                    s_entry = f"{matched_strain[0]}={val}"
                    if s_entry not in strain_parts:
                        strain_parts.append(s_entry)

        parsed[acc] = {
            "BioSample": acc,
            "Sex": sex,
            "Tissue": "; ".join(tissues),
            "Strain_Genotype": "; ".join(strain_parts),
            "Sample_Attributes_Note": "; ".join(notes),
        }

    # Handle esummary <DocumentSummary><accession> + nested XML in <sampledata>
    for doc_el in root.findall(".//DocumentSummary"):
        acc = (doc_el.findtext("accession") or "").strip()
        if acc and acc not in parsed:
            sampledata = doc_el.findtext("sampledata") or ""
            if "<BioSample" in sampledata:
                sub = parse_biosample_xml_records(sampledata)
                if acc in sub:
                    parsed[acc] = sub[acc]

    return parsed


def _post_with_retry(
    session: requests.Session,
    url: str,
    data: dict[str, str],
    max_retries: int,
    timeout_sec: int,
) -> requests.Response:
    last_exc: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            resp = session.post(url, data=data, timeout=timeout_sec)
            if resp.status_code == 429 or resp.status_code >= 500:
                raise RuntimeError(f"HTTP {resp.status_code}")
            resp.raise_for_status()
            return resp
        except Exception as exc:
            last_exc = exc
            if attempt < max_retries:
                time.sleep(min(30.0, 1.5 * (2 ** (attempt - 1))))
    raise RuntimeError(f"NCBI E-utilities POST failed for {url}: {last_exc}")


def fetch_biosample_batch(
    accessions: list[str],
    session: requests.Session,
    cfg: PipelineConfig,
    api_key: str | None = None,
) -> dict[str, dict[str, str]]:
    """Fetch metadata for a batch of BioSample accessions using esearch+efetch WebEnv."""
    if not accessions:
        return {}
    term = " OR ".join(f"{acc}[accn]" for acc in accessions)
    search_data: dict[str, str] = {
        "db": "biosample",
        "term": term,
        "usehistory": "y",
        "retmax": str(len(accessions) + 20),
        "retmode": "json",
    }
    if api_key:
        search_data["api_key"] = api_key

    s_resp = _post_with_retry(
        session,
        f"{EUTILS_BASE}/esearch.fcgi",
        search_data,
        cfg.aggregate.max_retries,
        cfg.aggregate.timeout_sec,
    )
    esr = s_resp.json().get("esearchresult", {})
    webenv = esr.get("webenv")
    query_key = esr.get("querykey")
    time.sleep(cfg.aggregate.rate_limit_sec)

    if not webenv or not query_key:
        return {}

    fetch_data: dict[str, str] = {
        "db": "biosample",
        "query_key": str(query_key),
        "WebEnv": str(webenv),
        "retstart": "0",
        "retmax": str(max(200, len(accessions) + 20)),
        "retmode": "xml",
    }
    if api_key:
        fetch_data["api_key"] = api_key

    f_resp = _post_with_retry(
        session,
        f"{EUTILS_BASE}/efetch.fcgi",
        fetch_data,
        cfg.aggregate.max_retries,
        cfg.aggregate.timeout_sec,
    )
    time.sleep(cfg.aggregate.rate_limit_sec)
    return parse_biosample_xml_records(f_resp.text)


def _fetch_all_biosamples(accessions: list[str], cache: JsonlCache, cfg: PipelineConfig) -> tuple[int, int]:
    """Fetch uncached or previously failed BioSample metadata. Returns (fetched, current_missing)."""
    unique_accs = sorted(set(accessions))
    if cfg.aggregate.use_cache:
        to_fetch = []
        for acc in unique_accs:
            rec = cache.get(acc)
            if rec is None or rec.get("status") != "ok" or "Strain_Genotype" not in rec:
                to_fetch.append(acc)
    else:
        to_fetch = unique_accs

    if not to_fetch:
        logging.info("[Stage 3: aggregate] All %d BioSamples hit local ok cache.", len(unique_accs))
        return 0, 0

    api_key = os.environ.get("NCBI_API_KEY")
    session = requests.Session()
    session.mount("https://", _NcbiSSLAdapter())
    session.headers.update({"User-Agent": "FOOD-SRA-Pipeline/2.0"})

    bs_batch = max(1, int(cfg.aggregate.batch_size))
    fetched_count = 0
    total_batches = (len(to_fetch) + bs_batch - 1) // bs_batch

    for i in range(0, len(to_fetch), bs_batch):
        batch = to_fetch[i : i + bs_batch]
        b_idx = i // bs_batch + 1
        logging.info(
            "Fetching BioSample batch %d/%d (%d accessions)...",
            b_idx,
            total_batches,
            len(batch),
        )
        try:
            records = fetch_biosample_batch(batch, session, cfg, api_key=api_key)
        except Exception as exc:
            logging.warning("Batch %d failed (%s); falling back to single requests.", b_idx, exc)
            records = {}

        missed = [acc for acc in batch if acc not in records]
        if missed:
            for sub_acc in missed:
                try:
                    sub_rec = fetch_biosample_batch([sub_acc], session, cfg, api_key=api_key)
                    records.update(sub_rec)
                except Exception:
                    pass

        to_cache = []
        for acc in batch:
            if acc in records:
                rec = dict(records[acc])
                rec["status"] = "ok"
                fetched_count += 1
                to_cache.append(rec)
            else:
                prev = cache.get(acc)
                # Never overwrite a previously good ok entry on transient refresh failure
                if prev is not None and prev.get("status") == "ok":
                    continue
                rec = {
                    "BioSample": acc,
                    "Sex": "",
                    "Tissue": "",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "",
                    "status": "missing",
                }
                to_cache.append(rec)
        cache.put_many(to_cache)

    missing_ids = [acc for acc in unique_accs if (cache.get(acc) or {}).get("status") != "ok"]
    if missing_ids:
        logging.warning("BioSample metadata missing for %d IDs: %s", len(missing_ids), missing_ids[:20])
    return fetched_count, len(missing_ids)


def _join_unique(series: pd.Series, sep: str = "/") -> str:
    vals = []
    seen = set()
    for v in series:
        if is_missing(v):
            continue
        s = str(v).strip()
        if s not in seen:
            seen.add(s)
            vals.append(s)
    return sep.join(sorted(vals))


def _norm_tissue(val: str) -> str:
    if is_missing(val):
        return ""
    s = str(val).strip()
    return s[0].upper() + s[1:] if s else ""


def _run_hash_sig(row: pd.Series) -> tuple[str, str, int, int] | None:
    rh = str(row.get("RunHash", "") or "").strip()
    rdh = str(row.get("ReadHash", "") or "").strip()
    bases = int(row.get("bases", 0) or 0)
    spots = int(row.get("spots", 0) or 0)
    if not rh or not rdh or is_missing(rh) or is_missing(rdh) or bases <= 0 or spots <= 0:
        return None
    return (rh, rdh, bases, spots)


def run_aggregate(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Enrich BioSample metadata via batched E-utilities, deduplicate identical runs, and aggregate."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "02_sra_runs_filtered.tsv"
    out_tsv = out_dir / "03_biosample_integrated.tsv"
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 2 output: {in_tsv}")

    fp = config_fingerprint(cfg, ("paths", "aggregate"))
    if not overwrite and is_stage_fresh(out_dir, "aggregate", fp, [in_tsv], [out_tsv]):
        logging.info("[Stage 3: aggregate] Reusing existing verified %s", out_tsv)
        return out_tsv

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("aggregate")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    required_cols = {"Run", "BioSample", "TaxID", "ScientificName", "Lineage", "bases", "spots"}
    missing_req = sorted(required_cols - set(df.columns))
    if missing_req:
        raise ValueError(f"Missing required columns in {in_tsv}: {missing_req}")

    if df.empty:
        out_df = pd.DataFrame(columns=STAGE3_COLS)
        tracker.add("aggregate", "aggregate_by_biosample", "biosamples", 0, 0, note="empty input")
        atomic_write_tsv(out_df, out_tsv)
        tracker.save()
        write_stage_manifest(out_dir, "aggregate", fp, [in_tsv], [out_tsv])
        return out_tsv

    for num_col in ("bases", "spots", "size_MB", "avgLength", "TaxID"):
        if num_col in df.columns:
            df[num_col] = pd.to_numeric(df[num_col], errors="coerce").fillna(0).astype("int64")
        else:
            df[num_col] = 0

    cache = JsonlCache(out_dir / "cache" / "biosample_cache.jsonl", key_field="BioSample")
    unique_bs = sorted(df["BioSample"].astype(str).str.strip().unique().tolist())
    fetched_n, missing_n = _fetch_all_biosamples(unique_bs, cache, cfg)

    # Pre-scan cross-sample identical hash signatures on counted runs
    dup_removed_total = 0
    per_bs_counted: list[tuple[str, pd.DataFrame, pd.DataFrame, int]] = []
    hash_to_samples: dict[tuple[str, str, int, int], set[str]] = {}

    for bs, raw_grp in df.groupby("BioSample", sort=True):
        grp_sorted = raw_grp.sort_values("Run", ascending=True).reset_index(drop=True)
        if cfg.aggregate.dedup_identical_runs:
            seen_sigs: set[tuple[str, str, int, int]] = set()
            keep_idx: list[int] = []
            for idx, r in grp_sorted.iterrows():
                sig = _run_hash_sig(r)
                if sig is not None:
                    if sig in seen_sigs:
                        continue
                    seen_sigs.add(sig)
                keep_idx.append(idx)
            counted_grp = grp_sorted.loc[keep_idx].reset_index(drop=True)
        else:
            counted_grp = grp_sorted
        n_dup = len(grp_sorted) - len(counted_grp)
        dup_removed_total += n_dup

        for _, r in counted_grp.iterrows():
            sig = _run_hash_sig(r)
            if sig is not None:
                hash_to_samples.setdefault(sig, set()).add(bs)

        per_bs_counted.append((bs, grp_sorted, counted_grp, n_dup))

    rows = []
    total_counted_bases = 0
    for bs, raw_grp, grp, n_dup in per_bs_counted:
        tx_vals = grp["TaxID"].dropna().unique().tolist()
        if len(tx_vals) > 1:
            raise ValueError(f"BioSample {bs} has conflicting TaxIDs across Runs: {tx_vals}")
        taxid = int(tx_vals[0])

        meta = cache.get(bs) or {}
        total_bases = int(grp["bases"].sum())
        total_counted_bases += total_bases
        size_mb = int(grp["size_MB"].sum())
        spots = int(grp["spots"].sum())

        # Paired numerator/denominator for Avg_Read_Len (exclude spots<=0 rows from numerator)
        valid_rl = grp[grp["spots"] > 0]
        if not valid_rl.empty:
            rl_bases = int(valid_rl["bases"].sum())
            rl_spots = int(valid_rl["spots"].sum())
            avg_rl = round(rl_bases / rl_spots, 1) if rl_spots > 0 else 0.0
        else:
            pos_avg = grp[grp["avgLength"] > 0]["avgLength"]
            avg_rl = round(float(pos_avg.mean()), 1) if not pos_avg.empty else 0.0

        cross_dup = False
        for _, r in grp.iterrows():
            sig = _run_hash_sig(r)
            if sig is not None and len(hash_to_samples.get(sig, set())) > 1:
                cross_dup = True
                break

        rel_dates = [str(x).strip() for x in raw_grp.get("ReleaseDate", pd.Series(dtype=str)) if not is_missing(x)]
        latest_rel = max(rel_dates) if rel_dates else ""

        rows.append(
            {
                "DB": "SRA",
                "BioSample": bs,
                "Sex": "" if is_missing(meta.get("Sex")) else str(meta.get("Sex")).strip(),
                "Tissue": _norm_tissue(meta.get("Tissue", "")),
                "Strain_Genotype": "" if is_missing(meta.get("Strain_Genotype")) else str(meta.get("Strain_Genotype")).strip(),
                "Sample_Attributes_Note": meta.get("Sample_Attributes_Note", ""),
                "ScientificName": _join_unique(grp["ScientificName"]),
                "TaxID": taxid,
                "Lineage": _join_unique(grp["Lineage"]),
                "Superkingdom": _join_unique(grp.get("Superkingdom", pd.Series(dtype=str))),
                "Phylum": _join_unique(grp.get("Phylum", pd.Series(dtype=str))),
                "Class": _join_unique(grp.get("Class", pd.Series(dtype=str))),
                "Order": _join_unique(grp.get("Order", pd.Series(dtype=str))),
                "Family": _join_unique(grp.get("Family", pd.Series(dtype=str))),
                "Genus": _join_unique(grp.get("Genus", pd.Series(dtype=str))),
                "Species": _join_unique(grp.get("Species", pd.Series(dtype=str))),
                "If_chor": _join_unique(grp["If_chor"]),
                "If_vert": _join_unique(grp["If_vert"]),
                "If_mamm": _join_unique(grp["If_mamm"]),
                "RunCount": int(len(grp)),
                "Raw_RunCount": int(len(raw_grp)),
                "Dup_Runs_Excluded": int(n_dup),
                "Cross_Sample_Dup_Flag": "Y" if cross_dup else "N",
                "Spots": spots,
                "Total_Bases": total_bases,
                "Avg_Read_Len": avg_rl,
                "Size_MB": size_mb,
                "DataSize_GB": round(size_mb / 1024.0, 4),
                "BaseCount_GB": round(total_bases / 1e9, 4),
                "BioProject": _join_unique(raw_grp.get("BioProject", pd.Series(dtype=str))),
                "SRAStudy": _join_unique(raw_grp.get("SRAStudy", pd.Series(dtype=str))),
                "Sequencer_Model": _join_unique(grp.get("Model", pd.Series(dtype=str)), sep=";"),
                "Consent": _join_unique(raw_grp.get("Consent", pd.Series(dtype=str))),
                "Latest_ReleaseDate": latest_rel,
                "Sample_Names": _join_unique(raw_grp.get("SampleName", pd.Series(dtype=str)), sep=" | "),
                "Library_Names": _join_unique(raw_grp.get("LibraryName", pd.Series(dtype=str)), sep=" | "),
                "Runs": _join_unique(grp["Run"], sep=","),
                "All_Runs": _join_unique(raw_grp["Run"], sep=","),
            }
        )

    out_df = pd.DataFrame(rows, columns=STAGE3_COLS)
    if not out_df["BioSample"].is_unique:
        raise ValueError("BioSample primary key must be unique in Stage 3 output")
    agg_bases = int(out_df["Total_Bases"].sum())
    if total_counted_bases != agg_bases:
        raise ValueError(f"Base sum mismatch: {total_counted_bases} vs {agg_bases}")

    gb_diff = abs(float(out_df["BaseCount_GB"].sum()) - total_counted_bases / 1e9)
    logging.info(
        "[Stage 3: aggregate] BioSamples=%d, counted_runs=%d (dup_runs_excluded=%d), fetched=%d, missing_meta=%d, BaseCount_GB_diff=%.6g",
        len(out_df),
        int(out_df["RunCount"].sum()),
        dup_removed_total,
        fetched_n,
        missing_n,
        gb_diff,
    )

    tracker.add(
        "aggregate",
        "aggregate_by_biosample",
        "biosamples",
        len(unique_bs),
        len(out_df),
        note=(
            f"raw_runs={len(df)}, counted_runs={int(out_df['RunCount'].sum())}, "
            f"dup_runs_excluded={dup_removed_total}, fetched_meta={fetched_n}, missing_meta={missing_n}"
        ),
    )

    atomic_write_tsv(out_df, out_tsv)
    tracker.save()
    write_stage_manifest(out_dir, "aggregate", fp, [in_tsv], [out_tsv])
    return out_tsv
