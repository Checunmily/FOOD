"""Stage 3: Batch BioSample metadata retrieval (cached) and BioSample-level aggregation."""

from __future__ import annotations

import logging
import os
from pathlib import Path
import ssl
import time
import xml.etree.ElementTree as ET
import pandas as pd
import requests
from requests.adapters import HTTPAdapter

from .config import PipelineConfig
from .io_utils import FunnelTracker, JsonlCache, atomic_write_tsv, is_missing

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
    "not collected",
    "not provided",
    "na",
    "n/a",
    "none",
}

EXTRA_NOTE_ATTRS = (
    "cell_line",
    "cell type",
    "cell_type",
    "sample_type",
    "biomaterial_provider",
    "disease",
    "host_disease",
    "tumor",
    "source_name",
    "isolate",
)


def parse_biosample_xml_records(xml_text: str) -> dict[str, dict[str, str]]:
    """Parse NCBI BioSample XML (<BioSampleSet>) or esummary XML into attribute dicts."""
    parsed: dict[str, dict[str, str]] = {}
    if not xml_text or not xml_text.strip():
        return parsed
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        logging.warning("XML parse error in BioSample response: %s", exc)
        return parsed

    # Handle standard efetch <BioSampleSet><BioSample accession="...">
    for bs_el in root.findall(".//BioSample"):
        acc = (bs_el.get("accession") or "").strip()
        if not acc:
            for id_el in bs_el.findall("./Ids/Id"):
                if id_el.get("db") == "BioSample" and id_el.text:
                    acc = id_el.text.strip()
                    break
        if not acc:
            continue

        sex = ""
        tissue = ""
        notes: list[str] = []
        strain_parts: list[str] = []
        attrs_el = bs_el.find("Attributes")
        if attrs_el is not None:
            for attr in attrs_el.findall("Attribute"):
                names = {
                    (attr.get("attribute_name") or "").strip().lower(),
                    (attr.get("harmonized_name") or "").strip().lower(),
                    (attr.get("display_name") or "").strip().lower(),
                }
                val = (attr.text or "").strip()
                if not val:
                    continue
                if "sex" in names and not sex:
                    sex = val
                elif "tissue" in names and not tissue:
                    tissue = val
                matched_extra = [k for k in EXTRA_NOTE_ATTRS if k in names]
                if matched_extra:
                    entry = f"{matched_extra[0]}={val}"
                    if entry not in notes:
                        notes.append(entry)
                matched_strain = [k for k in STRAIN_ATTRS if k in names]
                if matched_strain and val.strip().lower() not in STRAIN_PLACEHOLDERS:
                    s_entry = f"{matched_strain[0]}={val}"
                    if s_entry not in strain_parts:
                        strain_parts.append(s_entry)

        parsed[acc] = {
            "BioSample": acc,
            "Sex": sex,
            "Tissue": tissue,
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
                elif sub:
                    rec = next(iter(sub.values()))
                    rec["BioSample"] = acc
                    parsed[acc] = rec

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
    """Fetch uncached BioSample metadata with batch + single fallback. Returns (fetched, missing)."""
    unique_accs = sorted(set(accessions))
    if cfg.aggregate.use_cache:
        to_fetch = [
            acc
            for acc in unique_accs
            if cache.get(acc) is None or "Strain_Genotype" not in (cache.get(acc) or {})
        ]
    else:
        to_fetch = unique_accs
    if not to_fetch:
        logging.info("[Stage 3: aggregate] All %d BioSamples hit local cache.", len(accessions))
        return 0, 0

    api_key = os.environ.get("NCBI_API_KEY")
    session = requests.Session()
    session.mount("https://", _NcbiSSLAdapter())
    session.headers.update({"User-Agent": "FOOD-SRA-Pipeline/2.0"})

    bs_batch = max(1, int(cfg.aggregate.batch_size))
    fetched_count = 0
    missing_ids: list[str] = []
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
            logging.warning("Batch %d failed (%s); falling back to smaller chunks.", b_idx, exc)
            records = {}

        # Retry missed IDs in smaller batches / singly once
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
            else:
                rec = {
                    "BioSample": acc,
                    "Sex": "",
                    "Tissue": "",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "",
                    "status": "missing",
                }
                missing_ids.append(acc)
            to_cache.append(rec)
        cache.put_many(to_cache)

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


def run_aggregate(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Enrich BioSample metadata via batched E-utilities and aggregate RunInfo by BioSample."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "02_sra_runs_filtered.tsv"
    out_tsv = out_dir / "03_biosample_integrated.tsv"

    if out_tsv.exists() and not overwrite:
        logging.info("[Stage 3: aggregate] Reusing existing %s", out_tsv)
        return out_tsv
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 2 output: {in_tsv}")

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("aggregate")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    for num_col in ("bases", "spots", "size_MB", "TaxID"):
        df[num_col] = pd.to_numeric(df[num_col], errors="coerce").fillna(0).astype("int64")

    cache = JsonlCache(out_dir / "cache" / "biosample_cache.jsonl", key_field="BioSample")
    unique_bs = sorted(df["BioSample"].astype(str).str.strip().unique().tolist())
    fetched_n, missing_n = _fetch_all_biosamples(unique_bs, cache, cfg)

    rows = []
    for bs, grp in df.groupby("BioSample", sort=True):
        meta = cache.get(bs) or {}
        total_bases = int(grp["bases"].sum())
        size_mb = int(grp["size_MB"].sum())
        spots = int(grp["spots"].sum())
        tx_vals = grp["TaxID"].dropna().unique().tolist()
        if len(tx_vals) > 1:
            logging.warning("Multiple TaxIDs in BioSample %s: %s (using first)", bs, tx_vals)
        taxid = int(tx_vals[0]) if tx_vals else 0

        rel_dates = [str(x).strip() for x in grp.get("ReleaseDate", pd.Series(dtype=str)) if not is_missing(x)]
        latest_rel = max(rel_dates) if rel_dates else ""

        sample_names_str = _join_unique(grp.get("SampleName", pd.Series(dtype=str)), sep=";")
        sample_names_short = ";".join([s for s in sample_names_str.split(";") if s][:5])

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
                "Spots": spots,
                "Total_Bases": total_bases,
                "Avg_Read_Len": round(total_bases / spots, 1) if spots > 0 else 0.0,
                "Size_MB": size_mb,
                "DataSize_GB": round(size_mb / 1024.0, 4),
                "BaseCount_GB": round(total_bases / 1e9, 4),
                "BioProject": _join_unique(grp.get("BioProject", pd.Series(dtype=str))),
                "SRAStudy": _join_unique(grp.get("SRAStudy", pd.Series(dtype=str))),
                "Sequencer_Model": _join_unique(grp.get("Model", pd.Series(dtype=str)), sep=";"),
                "Consent": _join_unique(grp.get("Consent", pd.Series(dtype=str))),
                "Latest_ReleaseDate": latest_rel,
                "Sample_Names": sample_names_short,
                "Runs": _join_unique(grp["Run"], sep=","),
            }
        )

    out_df = pd.DataFrame(rows)
    assert out_df["BioSample"].is_unique, "BioSample primary key must be unique"
    input_bases = int(df["bases"].sum())
    agg_bases = int(out_df["Total_Bases"].sum())
    assert input_bases == agg_bases, f"Base sum mismatch: {input_bases} vs {agg_bases}"
    gb_diff = abs(float(out_df["BaseCount_GB"].sum()) - input_bases / 1e9)
    logging.info(
        "[Stage 3: aggregate] BioSamples=%d, fetched=%d, missing_meta=%d, BaseCount_GB_diff=%.6g",
        len(out_df),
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
        note=f"runs={len(df)}, fetched_meta={fetched_n}, missing_meta={missing_n}",
    )

    atomic_write_tsv(out_df, out_tsv)
    tracker.save()
    return out_tsv
