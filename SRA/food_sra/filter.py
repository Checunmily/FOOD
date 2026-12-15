"""Stage 2: Deterministic Run-level WGS/GENOMIC filtering and TaxonKit taxonomy annotation."""

from __future__ import annotations

import logging
from pathlib import Path
import re
import subprocess
import tempfile
import pandas as pd

from .config import PipelineConfig
from .io_utils import FunnelTracker, atomic_write_tsv, is_missing


def _unique_bs(df: pd.DataFrame) -> int:
    if df.empty or "BioSample" not in df.columns:
        return 0
    return int(df["BioSample"].astype(str).str.strip().nunique())


def annotate_taxonomy_with_taxonkit(taxids: list[int], taxonkit_db: str) -> pd.DataFrame:
    """Run taxonkit lineage + reformat on unique positive integer TaxIDs."""
    cols = [
        "TaxID",
        "Lineage",
        "Superkingdom",
        "Phylum",
        "Class",
        "Order",
        "Family",
        "Genus",
        "Species",
    ]
    if not taxids:
        return pd.DataFrame(columns=cols)

    unique_ids = sorted({int(t) for t in taxids if int(t) > 0})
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
    if not lineage or not taxon:
        return False
    tokens = [tok.strip().lower() for tok in str(lineage).split(";")]
    if taxon.lower() in tokens:
        return True
    return bool(re.search(rf"\b{re.escape(taxon)}\b", str(lineage), flags=re.IGNORECASE))


def _record_step(tracker: FunnelTracker, name: str, before: pd.DataFrame, after: pd.DataFrame, note: str = "") -> None:
    tracker.add("filter", name, "runs", len(before), len(after), note=note)
    tracker.add("filter", name, "biosamples", _unique_bs(before), _unique_bs(after), note=note)


def run_filter(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Apply deterministic Run filters, TaxonKit lineage parsing, and target taxon selection."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "01_sra_runinfo_merged.tsv"
    out_tsv = out_dir / "02_sra_runs_filtered.tsv"

    if out_tsv.exists() and not overwrite:
        logging.info("[Stage 2: filter] Reusing existing %s", out_tsv)
        return out_tsv
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 1 output: {in_tsv}")

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("filter")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    for num_col in ("bases", "spots", "avgLength", "size_MB", "TaxID"):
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
        if "Consent" in df.columns:
            consent = df["Consent"].fillna("").str.strip().str.lower()
            after = df[consent == "public"].copy()
            _record_step(tracker, "public_only", df, after, "Consent==public")
            df = after
        else:
            _record_step(tracker, "public_only", df, df, "column_missing")
    else:
        _record_step(tracker, "public_only", df, df, "disabled")

    # 1c. Minimum mean read length (bases / spots, fallback avgLength)
    if cfg.filter.min_avg_read_len > 0:
        spots = df["spots"].fillna(0)
        bases = df["bases"].fillna(0)
        avg_len = df["avgLength"].fillna(0)
        calc_rl = avg_len.where(spots <= 0, bases / spots.where(spots > 0, 1))
        after = df[calc_rl >= float(cfg.filter.min_avg_read_len)].copy()
        _record_step(tracker, "min_avg_read_len", df, after, f"rl>={cfg.filter.min_avg_read_len}")
        df = after
    else:
        _record_step(tracker, "min_avg_read_len", df, df, "disabled")

    # 2. LibraryStrategy
    strats = {s.upper() for s in cfg.filter.library_strategies}
    after = df[df.get("LibraryStrategy", "").fillna("").str.strip().str.upper().isin(strats)].copy()
    _record_step(tracker, "library_strategy", df, after, f"in={sorted(strats)}")
    df = after

    # 3. LibrarySelection
    sels = {s.lower() for s in cfg.filter.library_selections}
    after = df[df.get("LibrarySelection", "").fillna("").str.strip().str.lower().isin(sels)].copy()
    _record_step(tracker, "library_selection", df, after, f"in={sorted(sels)}")
    df = after

    # 4. LibrarySource
    srcs = {s.upper() for s in cfg.filter.library_sources}
    after = df[df.get("LibrarySource", "").fillna("").str.strip().str.upper().isin(srcs)].copy()
    _record_step(tracker, "library_source", df, after, f"in={sorted(srcs)}")
    df = after

    # 5. Optional YAML-controlled filters
    if cfg.filter.exclude_disease and "Disease" in df.columns:
        after = df[df["Disease"].map(is_missing)].copy()
        _record_step(tracker, "exclude_disease", df, after, "enabled=true")
        df = after
    else:
        _record_step(tracker, "exclude_disease", df, df, "disabled")

    if cfg.filter.exclude_tumor and "Tumor" in df.columns:
        tum = df["Tumor"].fillna("").str.strip().str.lower()
        is_non_tum = df["Tumor"].map(is_missing) | tum.isin({"", "no", "false", "0", "none"})
        after = df[is_non_tum].copy()
        _record_step(tracker, "exclude_tumor", df, after, "enabled=true")
        df = after
    else:
        _record_step(tracker, "exclude_tumor", df, df, "disabled")

    if cfg.filter.exclude_taxids:
        ex_tx = {int(t) for t in cfg.filter.exclude_taxids}
        after = df[~df["TaxID"].isin(ex_tx)].copy()
        _record_step(tracker, "exclude_taxids", df, after, f"n={len(ex_tx)}")
        df = after
    else:
        _record_step(tracker, "exclude_taxids", df, df, "disabled")

    if cfg.filter.exclude_bioprojects and "BioProject" in df.columns:
        ex_bp = {b.strip() for b in cfg.filter.exclude_bioprojects if str(b).strip()}
        has_excl_bp = df["BioProject"].fillna("").apply(
            lambda val: any(p.strip() in ex_bp for p in str(val).split("/") if p.strip())
        )
        after = df[~has_excl_bp].copy()
        _record_step(tracker, "exclude_bioprojects", df, after, f"n={len(ex_bp)}")
        df = after
    else:
        _record_step(tracker, "exclude_bioprojects", df, df, "disabled")

    # 6. Valid TaxID & TaxonKit annotation
    after = df[df["TaxID"].notna() & (df["TaxID"] > 0)].copy()
    after["TaxID"] = after["TaxID"].astype(int)
    _record_step(tracker, "valid_taxid", df, after)
    df = after

    tax_df = annotate_taxonomy_with_taxonkit(df["TaxID"].unique().tolist(), cfg.paths.taxonkit_db)
    # Strip any pre-existing taxonomy columns before merging
    drop_existing = [c for c in tax_df.columns if c != "TaxID" and c in df.columns]
    if drop_existing:
        df = df.drop(columns=drop_existing)
    df = df.merge(tax_df, on="TaxID", how="left")
    for col in ("Lineage", "Superkingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"):
        df[col] = df[col].fillna("")

    df["If_chor"] = df["Lineage"].apply(lambda x: "Y" if _lineage_has_taxon(x, "Chordata") else "N")
    df["If_vert"] = df["Lineage"].apply(lambda x: "Y" if _lineage_has_taxon(x, "Vertebrata") else "N")
    df["If_mamm"] = df["Lineage"].apply(lambda x: "Y" if _lineage_has_taxon(x, "Mammalia") else "N")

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
    logging.info(
        "[Stage 2: filter] Saved %s (%d runs, %d BioSamples)",
        out_tsv,
        len(df),
        _unique_bs(df),
    )
    return out_tsv
