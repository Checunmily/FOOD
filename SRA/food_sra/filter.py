"""Stage 2: Deterministic Run-level WGS/GENOMIC filtering and TaxonKit taxonomy annotation."""

from __future__ import annotations

import logging
from pathlib import Path
import re
import subprocess
import tempfile
import pandas as pd

from .config import PipelineConfig, config_fingerprint
from .io_utils import (
    FunnelTracker,
    atomic_write_tsv,
    is_missing,
    is_stage_fresh,
    write_stage_manifest,
)

TAX_COLS = (
    "Lineage",
    "Superkingdom",
    "Phylum",
    "Class",
    "Order",
    "Family",
    "Genus",
    "Species",
)

RUN_BENIGN_DISEASE_VALS = {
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
    "normal",
    "healthy",
    "control",
    "no",
    "no evidence",
    "wt",
    "wild type",
    "wild-type",
    "-",
}

RUN_NON_TUMOR_VALS = {
    "",
    "no",
    "n",
    "false",
    "0",
    "none",
    "not applicable",
    "not_applicable",
    "na",
    "n/a",
    "missing",
    "unknown",
    "not collected",
    "not determined",
    "-",
}

_INT_STR_RE = re.compile(r"^\s*(\d+)(?:\.0+)?\s*$")


def _unique_bs(df: pd.DataFrame) -> int:
    if df.empty or "BioSample" not in df.columns:
        return 0
    return int(df["BioSample"].astype(str).str.strip().nunique())


def _parse_strict_positive_int(val: object) -> int | None:
    if is_missing(val):
        return None
    s = str(val).strip()
    m = _INT_STR_RE.match(s)
    if not m:
        return None
    iv = int(m.group(1))
    return iv if iv > 0 else None


def annotate_taxonomy_with_taxonkit(taxids: list[int], taxonkit_db: str) -> pd.DataFrame:
    """Run taxonkit lineage + reformat on unique positive integer TaxIDs."""
    cols = ["TaxID", *TAX_COLS]
    if not taxids:
        return pd.DataFrame(columns=cols)

    unique_ids = sorted({int(t) for t in taxids if int(t) > 0})
    if not unique_ids:
        return pd.DataFrame(columns=cols)
    with tempfile.TemporaryDirectory() as tmpdir:
        in_file = Path(tmpdir) / "taxids.txt"
        in_file.write_text("\n".join(map(str, unique_ids)) + "\n", encoding="utf-8")

        p_lin = subprocess.run(
            ["taxonkit", "lineage", "--data-dir", str(taxonkit_db), str(in_file)],
            capture_output=True,
            text=True,
            check=True,
        )
        p_ref = subprocess.run(
            [
                "taxonkit",
                "reformat",
                "--data-dir",
                str(taxonkit_db),
                "-i",
                "2",
                "-f",
                "{k}\t{p}\t{c}\t{o}\t{f}\t{g}\t{s}",
            ],
            input=p_lin.stdout,
            capture_output=True,
            text=True,
            check=True,
        )

    rows = []
    for line in p_ref.stdout.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        while len(parts) < 9:
            parts.append("")
        rows.append(
            {
                "TaxID": int(parts[0]),
                "Lineage": parts[1].strip(),
                "Superkingdom": parts[2].strip(),
                "Phylum": parts[3].strip(),
                "Class": parts[4].strip(),
                "Order": parts[5].strip(),
                "Family": parts[6].strip(),
                "Genus": parts[7].strip(),
                "Species": parts[8].strip(),
            }
        )
    return pd.DataFrame(rows, columns=cols)


def _lineage_has_taxon(lineage: str, taxon: str) -> bool:
    """Strictly match exact semicolon-delimited taxonomy node (never substring)."""
    if not lineage or not taxon:
        return False
    target = taxon.strip().lower()
    tokens = [tok.strip().lower() for tok in str(lineage).split(";") if tok.strip()]
    return target in tokens


def _record_step(tracker: FunnelTracker, name: str, before: pd.DataFrame, after: pd.DataFrame, note: str = "") -> None:
    tracker.add("filter", name, "runs", len(before), len(after), note=note)
    tracker.add("filter", name, "biosamples", _unique_bs(before), _unique_bs(after), note=note)


def run_filter(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Apply deterministic Run filters, TaxonKit lineage parsing, and target taxon selection."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "01_sra_runinfo_merged.tsv"
    out_tsv = out_dir / "02_sra_runs_filtered.tsv"
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 1 output: {in_tsv}")

    fp = config_fingerprint(cfg, ("paths", "filter"))
    if not overwrite and is_stage_fresh(out_dir, "filter", fp, [in_tsv], [out_tsv]):
        logging.info("[Stage 2: filter] Reusing existing verified %s", out_tsv)
        return out_tsv

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("filter")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    required_cols = {"Run", "BioSample", "bases", "LibraryStrategy", "LibrarySelection", "LibrarySource", "TaxID"}
    missing_req = sorted(required_cols - set(df.columns))
    if missing_req:
        raise ValueError(f"Missing required columns in {in_tsv}: {missing_req}")
    if cfg.filter.public_only and "Consent" not in df.columns:
        raise ValueError("filter.public_only=True requires 'Consent' column in 01_sra_runinfo_merged.tsv")

    raw_taxid_col = df["TaxID"].copy()
    for num_col in ("bases", "spots", "avgLength", "size_MB"):
        if num_col in df.columns:
            df[num_col] = pd.to_numeric(df[num_col], errors="coerce")
        else:
            df[num_col] = pd.NA

    # 1. bases >= min_bases
    after = df[df["bases"].fillna(0) >= cfg.filter.min_bases].copy()
    _record_step(tracker, "min_bases", df, after, f"bases>={cfg.filter.min_bases}")
    df = after

    # 1b. Consent == public (exclude dbGaP controlled-access runs)
    if cfg.filter.public_only:
        consent = df["Consent"].fillna("").str.strip().str.lower()
        after = df[consent == "public"].copy()
        _record_step(tracker, "public_only", df, after, "Consent==public")
        df = after
    else:
        _record_step(tracker, "public_only", df, df, "disabled")

    # 1c. Exact unrounded minimum mean read length check (bases >= threshold * spots, fallback avgLength)
    if cfg.filter.min_avg_read_len > 0:
        min_rl = float(cfg.filter.min_avg_read_len)
        spots = df["spots"].fillna(0)
        bases = df["bases"].fillna(0)
        avg_len = df["avgLength"].fillna(0)
        has_spots = spots > 0
        ok_rl = ((bases >= min_rl * spots) & has_spots) | ((avg_len >= min_rl) & (~has_spots))
        after = df[ok_rl].copy()
        _record_step(tracker, "min_avg_read_len", df, after, f"rl>={min_rl}")
        df = after
    else:
        _record_step(tracker, "min_avg_read_len", df, df, "disabled")

    # 2. LibraryStrategy
    strats = {s.upper() for s in cfg.filter.library_strategies}
    after = df[df["LibraryStrategy"].fillna("").str.strip().str.upper().isin(strats)].copy()
    _record_step(tracker, "library_strategy", df, after, f"in={sorted(strats)}")
    df = after

    # 3. LibrarySelection
    sels = {s.lower() for s in cfg.filter.library_selections}
    after = df[df["LibrarySelection"].fillna("").str.strip().str.lower().isin(sels)].copy()
    _record_step(tracker, "library_selection", df, after, f"in={sorted(sels)}")
    df = after

    # 4. LibrarySource
    srcs = {s.upper() for s in cfg.filter.library_sources}
    after = df[df["LibrarySource"].fillna("").str.strip().str.upper().isin(srcs)].copy()
    _record_step(tracker, "library_source", df, after, f"in={sorted(srcs)}")
    df = after

    # 5. Deterministic Run-level disease / tumor / taxid / bioproject filters
    if cfg.filter.exclude_disease:
        if "Disease" in df.columns:
            dis_norm = df["Disease"].fillna("").str.strip().str.lower()
            is_non_dis = df["Disease"].map(is_missing) | dis_norm.isin(RUN_BENIGN_DISEASE_VALS)
            after = df[is_non_dis].copy()
            _record_step(tracker, "exclude_disease", df, after, "enabled=true")
            df = after
        else:
            _record_step(tracker, "exclude_disease", df, df, "column_missing")
    else:
        _record_step(tracker, "exclude_disease", df, df, "disabled")

    if cfg.filter.exclude_tumor:
        if "Tumor" in df.columns:
            tum = df["Tumor"].fillna("").str.strip().str.lower()
            is_non_tum = df["Tumor"].map(is_missing) | tum.isin(RUN_NON_TUMOR_VALS)
            after = df[is_non_tum].copy()
            _record_step(tracker, "exclude_tumor", df, after, "enabled=true")
            df = after
        else:
            _record_step(tracker, "exclude_tumor", df, df, "column_missing")
    else:
        _record_step(tracker, "exclude_tumor", df, df, "disabled")

    # Parse strict positive integer TaxIDs prior to taxid exclusion
    parsed_taxid = raw_taxid_col.loc[df.index].map(_parse_strict_positive_int)
    df["TaxID"] = parsed_taxid

    if cfg.filter.exclude_taxids:
        ex_tx = {int(t) for t in cfg.filter.exclude_taxids}
        after = df[~df["TaxID"].isin(ex_tx)].copy()
        _record_step(tracker, "exclude_taxids", df, after, f"n={len(ex_tx)}")
        df = after
    else:
        _record_step(tracker, "exclude_taxids", df, df, "disabled")

    if cfg.filter.exclude_bioprojects:
        if "BioProject" in df.columns:
            ex_bp = {b.strip().upper() for b in cfg.filter.exclude_bioprojects if str(b).strip()}
            has_excl_bp = df["BioProject"].fillna("").apply(
                lambda val: any(p.strip().upper() in ex_bp for p in re.split(r"[/;,|\s]+", str(val)) if p.strip())
            )
            after = df[~has_excl_bp].copy()
            _record_step(tracker, "exclude_bioprojects", df, after, f"n={len(ex_bp)}")
            df = after
        else:
            _record_step(tracker, "exclude_bioprojects", df, df, "column_missing")
    else:
        _record_step(tracker, "exclude_bioprojects", df, df, "disabled")

    # 6. Strict positive integer TaxID & TaxonKit annotation
    after = df[df["TaxID"].notna()].copy()
    after["TaxID"] = after["TaxID"].astype("int64")
    _record_step(tracker, "valid_taxid", df, after)
    df = after

    if not df.empty:
        tax_df = annotate_taxonomy_with_taxonkit(df["TaxID"].unique().tolist(), cfg.paths.taxonkit_db)
        drop_existing = [c for c in TAX_COLS if c in df.columns]
        if drop_existing:
            df = df.drop(columns=drop_existing)
        df = df.merge(tax_df, on="TaxID", how="left")
        for col in TAX_COLS:
            df[col] = df[col].fillna("")
        df["If_chor"] = df["Lineage"].apply(lambda x: "Y" if _lineage_has_taxon(x, "Chordata") else "N")
        df["If_vert"] = df["Lineage"].apply(lambda x: "Y" if _lineage_has_taxon(x, "Vertebrata") else "N")
        df["If_mamm"] = df["Lineage"].apply(lambda x: "Y" if _lineage_has_taxon(x, "Mammalia") else "N")
    else:
        for col in (*TAX_COLS, "If_chor", "If_vert", "If_mamm"):
            df[col] = pd.Series(dtype=str)

    # 7. Target taxon filter (default: Vertebrata)
    target = (cfg.filter.target_taxon or "").strip()
    if target:
        after = df[df["Lineage"].apply(lambda x: _lineage_has_taxon(x, target))].copy()
        _record_step(tracker, "target_taxon", df, after, f"taxon={target}")
        df = after
    else:
        _record_step(tracker, "target_taxon", df, df, "disabled")

    df = df.reset_index(drop=True)
    atomic_write_tsv(df, out_tsv)
    tracker.save()
    write_stage_manifest(out_dir, "filter", fp, [in_tsv], [out_tsv])
    logging.info(
        "[Stage 2: filter] Saved %s (%d runs, %d BioSamples)",
        out_tsv,
        len(df),
        _unique_bs(df),
    )
    return out_tsv
