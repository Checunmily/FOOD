"""Stage 1: Lossless SRA RunInfo fetching (adaptive PDAT bisection + epost fallback), merging, and dedup."""

from __future__ import annotations

from datetime import date, datetime, timedelta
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
from .io_utils import FunnelTracker, atomic_write_tsv, is_missing, load_exclude_biosamples

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EPOST_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/epost.fcgi"
SRA_DB_BE_URL = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/sra-db-be.cgi"

EMPTY_RUNINFO_HEADER = (
    "Run,ReleaseDate,LoadDate,spots,bases,avgLength,size_MB,"
    "LibraryStrategy,LibrarySelection,LibrarySource,Platform,Model,"
    "SRAStudy,BioProject,BioSample,TaxID,ScientificName\n"
)


def _parse_date(date_str: str) -> date:
    s = date_str.strip().replace("-", "/")
    return datetime.strptime(s, "%Y/%m/%d").date()


def build_pdat_chunks(start_date: str, end_date: str, chunk_days: int) -> list[tuple[str, str]]:
    """Split a PDAT range into bounded chunks, capping upper chunk generation near today."""
    s_dt = _parse_date(start_date)
    raw_e_dt = _parse_date(end_date)
    today_plus = date.today() + timedelta(days=1)
    effective_end = min(raw_e_dt, today_plus)
    if effective_end < s_dt:
        return [(s_dt.strftime("%Y/%m/%d"), end_date)]

    chunks: list[tuple[str, str]] = []
    cur = s_dt
    step = timedelta(days=max(1, int(chunk_days)) - 1)
    while cur <= effective_end:
        nxt = cur + step
        if nxt >= effective_end:
            chunks.append((cur.strftime("%Y/%m/%d"), end_date))
            break
        chunks.append((cur.strftime("%Y/%m/%d"), nxt.strftime("%Y/%m/%d")))
        cur = nxt + timedelta(days=1)
    return chunks


def read_runinfo_file(path: str | Path) -> pd.DataFrame:
    """Read an SRA RunInfo CSV/TSV robustly, stripping duplicate headers and blank lines."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"RunInfo file not found: {p}")
    with open(p, "r", encoding="utf-8", errors="replace") as fh:
        first_line = fh.readline()
    sep = "\t" if first_line.count("\t") > first_line.count(",") else ","
    df = pd.read_csv(p, sep=sep, dtype=str, low_memory=False)
    if "Run" not in df.columns:
        raise ValueError(f"Expected 'Run' column in {p}, got {list(df.columns)[:10]}")
    df = df[df["Run"].notna() & (df["Run"].astype(str).str.strip() != "Run")].copy()
    for col in ("Run", "BioSample", "Platform", "LoadDate", "ReleaseDate", "BioProject", "Model"):
        if col in df.columns:
            df[col] = df[col].fillna("").astype(str).str.strip()
    return df


class _NcbiSSLAdapter(HTTPAdapter):
    def init_poolmanager(self, *args, **kwargs):
        ctx = ssl.create_default_context()
        if hasattr(ssl, "OP_IGNORE_UNEXPECTED_EOF"):
            ctx.options |= ssl.OP_IGNORE_UNEXPECTED_EOF
        kwargs["ssl_context"] = ctx
        return super().init_poolmanager(*args, **kwargs)


def _new_session() -> requests.Session:
    sess = requests.Session()
    sess.mount("https://", _NcbiSSLAdapter())
    sess.headers.update({"User-Agent": "FOOD-SRA-Pipeline/2.0", "Connection": "close"})
    return sess


def _esearch_sra(
    query: str,
    start_str: str,
    end_str: str,
    cfg: PipelineConfig,
    api_key: str | None = None,
    retmax: int = 0,
    retstart: int = 0,
) -> dict:
    full_query = f"({query}) AND {start_str}:{end_str}[PDAT]"
    params = {
        "db": "sra",
        "term": full_query,
        "usehistory": "y",
        "retmax": str(retmax),
        "retstart": str(retstart),
        "retmode": "json",
    }
    if api_key:
        params["api_key"] = api_key

    last_err = ""
    retries = max(6, int(cfg.fetch.retries))
    for attempt in range(1, retries + 1):
        try:
            time.sleep(0.5)
            with _new_session() as sess:
                resp = sess.get(ESEARCH_URL, params=params, timeout=60)
                if resp.status_code == 429 or resp.status_code >= 500:
                    raise RuntimeError(f"HTTP {resp.status_code}")
                resp.raise_for_status()
                return resp.json().get("esearchresult", {})
        except Exception as exc:
            last_err = str(exc)
            logging.warning("esearch failed for %s..%s (attempt %d/%d): %s", start_str, end_str, attempt, retries, last_err)
            if attempt < retries:
                time.sleep(cfg.fetch.retry_backoff_sec * min(4, 2 ** (attempt - 1)))
    raise RuntimeError(f"Failed esearch for {start_str}..{end_str}: {last_err}")


def _download_runinfo_webenv(webenv: str, query_key: str, cfg: PipelineConfig) -> str:
    last_err = ""
    retries = max(6, int(cfg.fetch.retries))
    for attempt in range(1, retries + 1):
        try:
            time.sleep(0.5)
            with _new_session() as sess:
                resp = sess.get(
                    SRA_DB_BE_URL,
                    params={"rettype": "runinfo", "query_key": str(query_key), "WebEnv": str(webenv)},
                    timeout=cfg.fetch.timeout_sec,
                )
                if resp.status_code == 429 or resp.status_code >= 500:
                    raise RuntimeError(f"HTTP {resp.status_code}")
                resp.raise_for_status()
                text = resp.text.strip()
                if not text or not text.startswith("Run,"):
                    raise RuntimeError(f"Unexpected runinfo payload: {text[:120]!r}")
                return text
        except Exception as exc:
            last_err = str(exc)
            logging.warning("sra-db-be download failed (attempt %d/%d): %s", attempt, retries, last_err)
            if attempt < retries:
                time.sleep(cfg.fetch.retry_backoff_sec * min(4, 2 ** (attempt - 1)))
    raise RuntimeError(f"Failed downloading RunInfo from sra-db-be: {last_err}")


def _epost_uids(uids: list[str], cfg: PipelineConfig, api_key: str | None = None) -> tuple[str, str]:
    data = {"db": "sra", "id": ",".join(uids)}
    if api_key:
        data["api_key"] = api_key
    last_err = ""
    for attempt in range(1, cfg.fetch.retries + 1):
        try:
            with _new_session() as sess:
                resp = sess.post(EPOST_URL, data=data, timeout=60)
                if resp.status_code == 429 or resp.status_code >= 500:
                    raise RuntimeError(f"HTTP {resp.status_code}")
                resp.raise_for_status()
                root = ET.fromstring(resp.text)
                webenv = (root.findtext("WebEnv") or "").strip()
                query_key = (root.findtext("QueryKey") or "").strip()
                if not webenv or not query_key:
                    raise RuntimeError(f"Missing WebEnv/QueryKey in epost XML: {resp.text[:200]}")
                return webenv, query_key
        except Exception as exc:
            last_err = str(exc)
            logging.warning("epost failed (attempt %d/%d): %s", attempt, cfg.fetch.retries, last_err)
            if attempt < cfg.fetch.retries:
                time.sleep(cfg.fetch.retry_backoff_sec * (2 ** (attempt - 1)))
    raise RuntimeError(f"Failed epost for {len(uids)} UIDs: {last_err}")


def _fetch_leaf_epost_uids(
    query: str,
    start_str: str,
    end_str: str,
    total_count: int,
    out_csv: Path,
    cfg: PipelineConfig,
    api_key: str | None = None,
) -> Path:
    """Fallback when even a 1-day window exceeds max_records_per_chunk: page UIDs and epost in safe batches."""
    uids: list[str] = []
    page_size = 5000
    for retstart in range(0, total_count, page_size):
        esr = _esearch_sra(query, start_str, end_str, cfg, api_key=api_key, retmax=page_size, retstart=retstart)
        uids.extend(str(u) for u in esr.get("idlist", []))
        time.sleep(0.35)

    logging.info("Single-day/leaf epost fallback for %s..%s: %d UIDs", start_str, end_str, len(uids))
    batch_sz = max(100, min(int(cfg.fetch.epost_batch_size), 4000))
    header_line: str | None = None
    body_lines: list[str] = []
    for i in range(0, len(uids), batch_sz):
        batch = uids[i : i + batch_sz]
        webenv, qkey = _epost_uids(batch, cfg, api_key=api_key)
        text = _download_runinfo_webenv(webenv, qkey, cfg)
        lines = [ln for ln in text.splitlines() if ln.strip()]
        if lines:
            if header_line is None:
                header_line = lines[0]
            body_lines.extend(ln for ln in lines[1:] if not ln.startswith("Run,"))
        time.sleep(0.35)

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_csv.with_suffix(".csv.tmp")
    if header_line is None:
        tmp.write_text(EMPTY_RUNINFO_HEADER, encoding="utf-8")
    else:
        tmp.write_text("\n".join([header_line, *body_lines]) + "\n", encoding="utf-8")
    tmp.replace(out_csv)
    return out_csv


def _write_csv_atomically(text: str, out_csv: Path) -> None:
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_csv.with_suffix(".csv.tmp")
    tmp.write_text(text.rstrip("\n") + "\n", encoding="utf-8")
    tmp.replace(out_csv)


def _fetch_pdat_range_recursive(
    query: str,
    start_str: str,
    end_str: str,
    chunk_dir: Path,
    cfg: PipelineConfig,
    overwrite: bool,
    api_key: str | None = None,
) -> list[Path]:
    """Recursively bisect PDAT ranges until count <= max_records_per_chunk to avoid sra-db-be 5k cap."""
    fname = f"chunk_{start_str.replace('/', '')}_{end_str.replace('/', '')}.csv"
    out_csv = chunk_dir / fname
    if not overwrite and out_csv.exists() and out_csv.stat().st_size > 0:
        logging.info("Reusing cached lossless SRA leaf chunk: %s", out_csv)
        return [out_csv]

    esr = _esearch_sra(query, start_str, end_str, cfg, api_key=api_key, retmax=0, retstart=0)
    count = int(esr.get("count") or 0)

    if count == 0:
        logging.info("PDAT %s..%s: 0 records", start_str, end_str)
        _write_csv_atomically(EMPTY_RUNINFO_HEADER, out_csv)
        return [out_csv]

    max_rec = int(cfg.fetch.max_records_per_chunk)
    s_dt = _parse_date(start_str)
    raw_e_dt = _parse_date(end_str)
    effective_e_dt = min(raw_e_dt, date.today() + timedelta(days=1))

    if count > max_rec and s_dt < effective_e_dt:
        mid_dt = s_dt + timedelta(days=(effective_e_dt - s_dt).days // 2)
        left_end = mid_dt.strftime("%Y/%m/%d")
        right_start = (mid_dt + timedelta(days=1)).strftime("%Y/%m/%d")
        logging.info(
            "PDAT %s..%s has %d records (> %d); bisecting into [%s..%s] + [%s..%s]",
            start_str,
            end_str,
            count,
            max_rec,
            start_str,
            left_end,
            right_start,
            end_str,
        )
        left_files = _fetch_pdat_range_recursive(query, start_str, left_end, chunk_dir, cfg, overwrite, api_key)
        right_files = _fetch_pdat_range_recursive(query, right_start, end_str, chunk_dir, cfg, overwrite, api_key)
        return left_files + right_files

    if count > max_rec:
        logging.info("PDAT %s..%s single-day count=%d (> %d); using epost UID batching", start_str, end_str, count, max_rec)
        return [_fetch_leaf_epost_uids(query, start_str, end_str, count, out_csv, cfg, api_key)]

    webenv = esr.get("webenv")
    query_key = esr.get("querykey")
    if not webenv or not query_key:
        raise RuntimeError(f"Missing WebEnv/QueryKey for {start_str}..{end_str}: {esr}")
    logging.info("PDAT %s..%s matched %d records (<= %d); downloading via sra-db-be...", start_str, end_str, count, max_rec)
    text = _download_runinfo_webenv(str(webenv), str(query_key), cfg)
    _write_csv_atomically(text, out_csv)
    n_lines = max(0, text.count("\n"))
    logging.info("  saved %s (%d data lines)", fname, n_lines)
    return [out_csv]


def _unique_bs_count(df: pd.DataFrame) -> int:
    if "BioSample" not in df.columns or df.empty:
        return 0
    s = df["BioSample"].astype(str).str.strip()
    return int(s[~s.isin({"", "nan", "None", "NA", "-"})].nunique())


def run_fetch(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Fetch, merge, deduplicate, and subtract excluded BioSamples."""
    out_dir = Path(cfg.paths.output_dir)
    out_tsv = out_dir / "01_sra_runinfo_merged.tsv"
    if out_tsv.exists() and not overwrite:
        logging.info("[Stage 1: fetch] Reusing existing %s", out_tsv)
        return out_tsv

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("fetch")

    frames: list[pd.DataFrame] = []
    notes: list[str] = []

    if cfg.fetch.mode in {"incremental_merge", "local_only"}:
        for hist_path in cfg.fetch.historical_runinfo_files:
            df_h = read_runinfo_file(hist_path)
            logging.info("Loaded historical RunInfo %s: %d runs", hist_path, len(df_h))
            frames.append(df_h)
            notes.append(f"hist:{Path(hist_path).name}={len(df_h)}")

    if cfg.fetch.mode in {"incremental_merge", "full_chunked"}:
        chunk_dir = out_dir / "cache" / "sra_chunks"
        api_key = os.environ.get("NCBI_API_KEY")
        chunks = build_pdat_chunks(cfg.fetch.start_date, cfg.fetch.end_date, cfg.fetch.chunk_days)
        leaf_files: list[Path] = []
        for s_str, e_str in chunks:
            leaf_files.extend(
                _fetch_pdat_range_recursive(cfg.fetch.query, s_str, e_str, chunk_dir, cfg, overwrite, api_key)
            )
        fetched_total = 0
        for lf in leaf_files:
            df_c = read_runinfo_file(lf)
            frames.append(df_c)
            fetched_total += len(df_c)
        notes.append(f"fetched_leaf_chunks={len(leaf_files)}; fetched_runs={fetched_total}")

    if not frames:
        raise RuntimeError("No RunInfo inputs produced in Stage 1 fetch.")

    raw_df = pd.concat(frames, ignore_index=True, sort=False)
    n_raw_runs = len(raw_df)
    n_raw_bs = _unique_bs_count(raw_df)
    logging.info("[Stage 1: fetch] Concatenated raw rows: %d (%d BioSamples)", n_raw_runs, n_raw_bs)

    # 1. Enforce OXFORD_NANOPORE & valid Run/BioSample
    df_ont = raw_df[
        (raw_df["Platform"] == "OXFORD_NANOPORE")
        & (~raw_df["Run"].map(is_missing))
        & (~raw_df["BioSample"].map(is_missing))
    ].copy()
    tracker.add(
        "fetch",
        "platform_ont_and_valid_ids",
        "runs",
        n_raw_runs,
        len(df_ont),
        note="; ".join(notes),
    )

    # 2. Deduplicate by Run keeping latest LoadDate / ReleaseDate
    in_runs = len(df_ont)
    in_bs = _unique_bs_count(df_ont)
    df_ont["_sort_load"] = df_ont.get("LoadDate", pd.Series("", index=df_ont.index)).fillna("")
    df_ont["_sort_rel"] = df_ont.get("ReleaseDate", pd.Series("", index=df_ont.index)).fillna("")
    df_dedup = (
        df_ont.sort_values(["Run", "_sort_load", "_sort_rel"], ascending=[True, True, True])
        .drop_duplicates(subset=["Run"], keep="last")
        .drop(columns=["_sort_load", "_sort_rel"])
        .reset_index(drop=True)
    )
    tracker.add("fetch", "dedup_by_run", "runs", in_runs, len(df_dedup))
    tracker.add("fetch", "dedup_by_run", "biosamples", in_bs, _unique_bs_count(df_dedup))

    # 3. Subtract excluded in-house BioSamples
    excluded_bs = load_exclude_biosamples(cfg.paths.exclude_biosamples_file)
    in_runs = len(df_dedup)
    in_bs = _unique_bs_count(df_dedup)
    if excluded_bs:
        df_out = df_dedup[~df_dedup["BioSample"].isin(excluded_bs)].reset_index(drop=True)
    else:
        df_out = df_dedup
    tracker.add(
        "fetch",
        "exclude_existing_biosamples",
        "runs",
        in_runs,
        len(df_out),
        note=f"exclude_set={len(excluded_bs)}",
    )
    tracker.add(
        "fetch",
        "exclude_existing_biosamples",
        "biosamples",
        in_bs,
        _unique_bs_count(df_out),
        note=f"exclude_set={len(excluded_bs)}",
    )

    atomic_write_tsv(df_out, out_tsv)
    tracker.save()
    logging.info(
        "[Stage 1: fetch] Saved %s (%d runs, %d BioSamples)",
        out_tsv,
        len(df_out),
        _unique_bs_count(df_out),
    )
    return out_tsv
