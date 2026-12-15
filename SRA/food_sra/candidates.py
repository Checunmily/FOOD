"""Stage 5: Deterministic candidate selection, metadata QC filtering, and audit reports."""

from __future__ import annotations

from datetime import datetime
import logging
from pathlib import Path
import re
import pandas as pd

from .config import PipelineConfig
from .io_utils import (
    FunnelTracker,
    atomic_write_tsv,
    atomic_write_xlsx,
    load_exclude_biosamples,
)

_DIS_PLACEHOLDER_PAT = re.compile(
    r"(?:disease|host_disease)\s*=\s*(?:missing|not\s+applicable|not\s+collected|not\s+provided|"
    r"not\s+determined|na|n/a|none|normal|healthy|control|no|wt|wild[\s_-]?type)\b",
    re.IGNORECASE,
)
_DIS_KEY_PAT = re.compile(r"(?:disease|host_disease)\s*=\s*([^;]+)", re.IGNORECASE)
_TUMOR_TISSUE_PAT = re.compile(
    r"\b(tumou?r|cancer|carcinoma|melanoma|lymphoma|sarcoma|leukem\w*|glioma|adenoma|neoplasm|metasta\w*)\b",
    re.IGNORECASE,
)

_CELL_PLACEHOLDER_PAT = re.compile(
    r"(?:cell_line|cell\s*type|cell_type|sample_type)\s*=\s*(?:missing|not\s+applicable|not\s+collected|"
    r"not\s+provided|not\s+determined|na|n/a|none)\b",
    re.IGNORECASE,
)
_CELL_LINE_KEY_PAT = re.compile(r"cell_line\s*=\s*([^;]+)", re.IGNORECASE)
_CELL_LINE_KW_PAT = re.compile(
    r"\b(cell[\s_-]?line|lymphoblast|lymphoblastoid|lcl|ebv[\s_-]?transform\w*|coriell|"
    r"gm\d{4,5}|hg0\d{4}|na\d{5}|chm13|hap1|hela|k562|hek293\w*|colo829|hcc\d{3,4}|"
    r"mcf-?7|a549|jurkat|u2os|ipsc|hesc|embryonic\s+stem|parthenogen\w*|organoid|"
    r"atcc|cho|immortaliz\w*|subclone|stem\s+cell)\b",
    re.IGNORECASE,
)

_PURE_GERMLINE_PAT = re.compile(
    r"^\s*(sperm|semen|spermatozoa|oocyte|ovum|gamete|gonad|testis|testes|ovary|ovaries|blastocyst)\s*$",
    re.IGNORECASE,
)
_HYBRID_EXEMPT_PAT = re.compile(r"\b(f1|hybrid|cross|outbred|wild)\b", re.IGNORECASE)


def _row_str(row: pd.Series, col: str) -> str:
    if col not in row.index or pd.isna(row[col]):
        return ""
    return str(row[col]).strip()


def _is_biosample_disease_or_tumor(row: pd.Series) -> bool:
    note = _row_str(row, "Sample_Attributes_Note")
    tissue = _row_str(row, "Tissue")
    cleaned_note = _DIS_PLACEHOLDER_PAT.sub("", note)
    for m in _DIS_KEY_PAT.finditer(cleaned_note):
        if m.group(1).strip():
            return True
    if _TUMOR_TISSUE_PAT.search(tissue):
        return True
    return False


def _is_cell_line(row: pd.Series) -> bool:
    note = _row_str(row, "Sample_Attributes_Note")
    tissue = _row_str(row, "Tissue")
    sample_names = _row_str(row, "Sample_Names")
    cleaned_note = _CELL_PLACEHOLDER_PAT.sub("", note)
    for m in _CELL_LINE_KEY_PAT.finditer(cleaned_note):
        if m.group(1).strip():
            return True
    blob = " ".join(part for part in (tissue, cleaned_note, sample_names) if part)
    return bool(_CELL_LINE_KW_PAT.search(blob))


def _is_pure_germline_or_gamete(row: pd.Series) -> bool:
    tissue = _row_str(row, "Tissue")
    return bool(_PURE_GERMLINE_PAT.match(tissue))


def _is_inbred_strain(row: pd.Series, compiled_patterns: list[re.Pattern[str]]) -> bool:
    if not compiled_patterns:
        return False
    strain = _row_str(row, "Strain_Genotype")
    note = _row_str(row, "Sample_Attributes_Note")
    blob = " ".join(part for part in (strain, note) if part)
    if not blob:
        return False
    if _HYBRID_EXEMPT_PAT.search(blob):
        return False
    return any(pat.search(blob) for pat in compiled_patterns)


def _apply_metadata_step(
    df: pd.DataFrame,
    drop_mask: pd.Series,
    reason: str,
    step_name: str,
    note: str,
    tracker: FunnelTracker,
    excluded_frames: list[pd.DataFrame],
) -> pd.DataFrame:
    drop_mask = drop_mask.fillna(False).astype(bool)
    n_in = len(df)
    if drop_mask.any():
        dropped_df = df[drop_mask].copy()
        dropped_df["Exclusion_Reason"] = reason
        excluded_frames.append(dropped_df)
        kept_df = df[~drop_mask].copy()
    else:
        kept_df = df
    tracker.add(
        "select_candidates",
        step_name,
        "biosamples",
        n_in,
        len(kept_df),
        dropped_count=n_in - len(kept_df),
        note=note,
    )
    return kept_df


def _format_summary_markdown(
    cfg: PipelineConfig,
    tracker: FunnelTracker,
    df_all: pd.DataFrame,
    df_cand: pd.DataFrame,
    df_excl_ref: pd.DataFrame,
    df_excl_meta: pd.DataFrame,
) -> str:
    now_str = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    lines = [
        "# FOOD SRA Pipeline Summary Report",
        "",
        f"- **Generated at**: {now_str}",
        f"- **Config**: `{cfg.config_path or 'runtime'}`",
        f"- **Fetch Mode**: `{cfg.fetch.mode}` (`{cfg.fetch.start_date} .. {cfg.fetch.end_date}`)",
        f"- **Target Taxon**: `{cfg.filter.target_taxon}`",
        f"- **Run Filters**: `public_only={cfg.filter.public_only}`, `min_avg_read_len={cfg.filter.min_avg_read_len}`, "
        f"`exclude_disease={cfg.filter.exclude_disease}`, `exclude_tumor={cfg.filter.exclude_tumor}`, "
        f"`exclude_bioprojects={len(cfg.filter.exclude_bioprojects)}`",
        f"- **Completeness Rule**: `Complete Genome / Chromosome` PASS, or `scaffold-N90 >= {cfg.ref_select.min_n90:,}` PASS",
        f"- **Depth Threshold**: `Depth >= {cfg.candidates.min_depth}`"
        + (
            f" (priority orders `{', '.join(cfg.candidates.priority_orders)}` >= `{cfg.candidates.priority_min_depth}`)"
            if cfg.candidates.priority_orders
            else ""
        ),
        f"- **Metadata Rules**: `disease={cfg.candidates.exclude_biosample_disease}`, "
        f"`cell_lines={cfg.candidates.exclude_cell_lines}`, `germline={cfg.candidates.exclude_germline_gametes}`, "
        f"`inbred_strains={cfg.candidates.exclude_inbred_strains}`",
        "",
        "## 1. Stage-by-Stage Funnel",
        "",
        "| Stage | Step | Unit | Input | Kept | Dropped | Note |",
        "|---|---|---|---:|---:|---:|---|",
    ]
    for r in tracker.records:
        lines.append(
            f"| {r.stage} | {r.step} | {r.unit} | {r.input_count:,} | {r.kept_count:,} | {r.dropped_count:,} | {r.note} |"
        )

    lines.extend(
        [
            "",
            "## 2. Reference QC & Final Candidate Overview",
            "",
            f"- Total Stage 4 BioSamples evaluated: **{len(df_all):,}** ({df_all['TaxID'].nunique():,} TaxIDs)",
            f"- Reference QC `PASS`: **{int((df_all['Ref_QC_Status'] == 'PASS').sum()):,}**",
            f"- Excluded (`LOW_QUAL` + `NO_REF`): **{len(df_excl_ref):,}** (`05_excluded_lowqual_noref.tsv`)",
            f"- Excluded by BioSample metadata QC: **{len(df_excl_meta):,}** (`05_excluded_metadata.tsv`)",
            f"- **Final Candidates (`05_candidates`)**: **{len(df_cand):,}** BioSamples across **{df_cand['TaxID'].nunique() if not df_cand.empty else 0:,}** TaxIDs",
            "",
        ]
    )

    if not df_excl_meta.empty and "Exclusion_Reason" in df_excl_meta.columns:
        meta_counts = df_excl_meta["Exclusion_Reason"].value_counts()
        lines.extend(["### Metadata Exclusions Breakdown", "", "| Exclusion_Reason | BioSamples |", "|---|---:|"])
        for k, v in meta_counts.items():
            lines.append(f"| {k} | {int(v):,} |")
        lines.append("")

    if not df_all.empty:
        dec_counts = df_all["Ref_Decision"].value_counts()
        lines.extend(["### Reference Decisions (All Stage 4 BioSamples)", "", "| Ref_Decision | BioSamples |", "|---|---:|"])
        for k, v in dec_counts.items():
            lines.append(f"| {k} | {int(v):,} |")
        lines.append("")

    if not df_cand.empty:
        cls_counts = df_cand["Class"].fillna("(Unclassified)").replace("", "(Unclassified)").value_counts()
        lines.extend(["### Final Candidates by Class", "", "| Class | BioSamples | Unique TaxIDs |", "|---|---:|---:|"])
        for cls_name, cnt in cls_counts.items():
            sub = df_cand[df_cand["Class"].fillna("").replace("", "(Unclassified)") == cls_name]
            lines.append(f"| {cls_name} | {int(cnt):,} | {sub['TaxID'].nunique():,} |")
        lines.append("")

        cong = df_cand[df_cand["Ref_Decision"] == "CONGENER_PASS"]
        lines.append(f"### Congener Substitutions in Final Candidates ({len(cong)} samples)")
        lines.append("")
        if not cong.empty:
            lines.append("| BioSample | Sample Species | TaxID | Assembly | Source Species | Scaffold_N90 | Depth |")
            lines.append("|---|---|---:|---|---|---:|---:|")
            for r in cong.head(30).itertuples(index=False):
                lines.append(
                    f"| {r.BioSample} | {r.ScientificName} | {r.TaxID} | {r.Assembly} | {r.Ref_Source_Species} | {r.Scaffold_N90} | {r.Depth} |"
                )
            if len(cong) > 30:
                lines.append(f"| ... | ({len(cong) - 30} more rows omitted) | | | | | |")
            lines.append("")

    return "\n".join(lines) + "\n"


def run_select_candidates(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Filter PASS+depth-qualified+metadata-QC candidates and write TSV, XLSX, Run list, and Markdown report."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "04_biosample_with_ref.tsv"
    stage2_tsv = out_dir / "02_sra_runs_filtered.tsv"

    cand_tsv = out_dir / "05_candidates.tsv"
    cand_xlsx = out_dir / "05_candidates.xlsx"
    cand_runs_tsv = out_dir / "05_candidates_runs.tsv"
    excl_ref_tsv = out_dir / "05_excluded_lowqual_noref.tsv"
    excl_meta_tsv = out_dir / "05_excluded_metadata.tsv"
    summary_md = out_dir / "pipeline_summary.md"

    if cand_tsv.exists() and cand_xlsx.exists() and cand_runs_tsv.exists() and excl_meta_tsv.exists() and not overwrite:
        logging.info("[Stage 5: select_candidates] Reusing existing %s", cand_tsv)
        return cand_tsv
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 4 output: {in_tsv}")

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("select_candidates")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    df["Depth_num"] = pd.to_numeric(df["Depth"], errors="coerce")
    df["TaxID_num"] = pd.to_numeric(df["TaxID"], errors="coerce").fillna(0).astype(int)

    # 1. Split PASS vs LOW_QUAL / NO_REF
    df_excl_ref = df[df["Ref_QC_Status"] != "PASS"].drop(columns=["Depth_num", "TaxID_num"]).copy()
    df_pass = df[df["Ref_QC_Status"] == "PASS"].copy()
    tracker.add(
        "select_candidates",
        "require_ref_qc_pass",
        "biosamples",
        len(df),
        len(df_pass),
        dropped_count=len(df_excl_ref),
        note="dropped LOW_QUAL + NO_REF -> 05_excluded_lowqual_noref.tsv",
    )

    # 2. Depth threshold filter
    priority_orders = {o.strip().lower() for o in cfg.candidates.priority_orders if o.strip()}
    if not df_pass.empty:
        req_depth = df_pass["Order"].fillna("").str.strip().str.lower().apply(
            lambda o: cfg.candidates.priority_min_depth if o in priority_orders else cfg.candidates.min_depth
        )
        df_pass["Required_Min_Depth"] = req_depth
        keep_mask = df_pass["Depth_num"].notna() & (df_pass["Depth_num"] >= req_depth)
        df_cand = df_pass[keep_mask].copy()
    else:
        df_pass["Required_Min_Depth"] = pd.Series(dtype=float)
        df_cand = df_pass.copy()

    tracker.add(
        "select_candidates",
        "min_depth_threshold",
        "biosamples",
        len(df_pass),
        len(df_cand),
        dropped_count=len(df_pass) - len(df_cand),
        note=f"min_depth={cfg.candidates.min_depth}, priority_orders={len(priority_orders)}",
    )

    # 3. Deterministic BioSample-level metadata exclusions (archived to 05_excluded_metadata.tsv)
    excluded_frames: list[pd.DataFrame] = []

    if cfg.candidates.min_avg_read_len > 0 and "Avg_Read_Len" in df_cand.columns and not df_cand.empty:
        rl_num = pd.to_numeric(df_cand["Avg_Read_Len"], errors="coerce").fillna(0.0)
        df_cand = _apply_metadata_step(
            df_cand,
            rl_num < float(cfg.candidates.min_avg_read_len),
            f"avg_read_len_lt_{int(cfg.candidates.min_avg_read_len)}",
            "min_avg_read_len",
            f"rl>={cfg.candidates.min_avg_read_len}",
            tracker,
            excluded_frames,
        )
    else:
        tracker.add(
            "select_candidates",
            "min_avg_read_len",
            "biosamples",
            len(df_cand),
            len(df_cand),
            dropped_count=0,
            note="disabled" if cfg.candidates.min_avg_read_len <= 0 else "no_rows_or_col",
        )

    if cfg.candidates.exclude_biosample_disease and not df_cand.empty:
        dis_mask = df_cand.apply(_is_biosample_disease_or_tumor, axis=1)
        df_cand = _apply_metadata_step(
            df_cand,
            dis_mask,
            "biosample_disease_or_tumor",
            "exclude_biosample_disease",
            "enabled=true",
            tracker,
            excluded_frames,
        )
    else:
        tracker.add(
            "select_candidates",
            "exclude_biosample_disease",
            "biosamples",
            len(df_cand),
            len(df_cand),
            dropped_count=0,
            note="disabled" if not cfg.candidates.exclude_biosample_disease else "empty",
        )

    if cfg.candidates.exclude_cell_lines and not df_cand.empty:
        cl_mask = df_cand.apply(_is_cell_line, axis=1)
        df_cand = _apply_metadata_step(
            df_cand,
            cl_mask,
            "cell_line_or_culture",
            "exclude_cell_lines",
            "enabled=true",
            tracker,
            excluded_frames,
        )
    else:
        tracker.add(
            "select_candidates",
            "exclude_cell_lines",
            "biosamples",
            len(df_cand),
            len(df_cand),
            dropped_count=0,
            note="disabled" if not cfg.candidates.exclude_cell_lines else "empty",
        )

    if cfg.candidates.exclude_germline_gametes and not df_cand.empty:
        germ_mask = df_cand.apply(_is_pure_germline_or_gamete, axis=1)
        df_cand = _apply_metadata_step(
            df_cand,
            germ_mask,
            "pure_germline_or_gamete",
            "exclude_germline_gametes",
            "enabled=true",
            tracker,
            excluded_frames,
        )
    else:
        tracker.add(
            "select_candidates",
            "exclude_germline_gametes",
            "biosamples",
            len(df_cand),
            len(df_cand),
            dropped_count=0,
            note="disabled" if not cfg.candidates.exclude_germline_gametes else "empty",
        )

    if cfg.candidates.exclude_inbred_strains and not df_cand.empty:
        compiled_inbred = [re.compile(p, re.IGNORECASE) for p in cfg.candidates.inbred_strain_patterns if p]
        inbred_mask = df_cand.apply(lambda row: _is_inbred_strain(row, compiled_inbred), axis=1)
        df_cand = _apply_metadata_step(
            df_cand,
            inbred_mask,
            "inbred_strain",
            "exclude_inbred_strains",
            f"patterns={len(compiled_inbred)}",
            tracker,
            excluded_frames,
        )
    else:
        tracker.add(
            "select_candidates",
            "exclude_inbred_strains",
            "biosamples",
            len(df_cand),
            len(df_cand),
            dropped_count=0,
            note="disabled" if not cfg.candidates.exclude_inbred_strains else "empty",
        )

    # Sort candidates by Class, Order, ScientificName, Depth DESC
    df_cand = (
        df_cand.sort_values(
            ["Class", "Order", "ScientificName", "Depth_num"],
            ascending=[True, True, True, False],
            na_position="last",
        )
        .drop(columns=["Depth_num", "TaxID_num"])
        .reset_index(drop=True)
    )

    if excluded_frames:
        df_excl_meta = (
            pd.concat(excluded_frames, ignore_index=True)
            .drop(columns=["Depth_num", "TaxID_num"], errors="ignore")
            .reset_index(drop=True)
        )
    else:
        df_excl_meta = pd.DataFrame(columns=list(df_cand.columns) + ["Exclusion_Reason"])

    # Verification assertions
    assert df_cand["BioSample"].is_unique, "Duplicate BioSample in final candidates"
    assert set(df_cand["Ref_QC_Status"].unique()) <= {"PASS"}, "Non-PASS row leaked into candidates"
    if cfg.filter.public_only and "Consent" in df_cand.columns and not df_cand.empty:
        non_empty_consent = {c.strip().lower() for c in df_cand["Consent"].dropna() if str(c).strip()}
        assert non_empty_consent <= {"public"}, f"Non-public Consent leaked into candidates: {non_empty_consent}"
    excluded_bs = load_exclude_biosamples(cfg.paths.exclude_biosamples_file)
    overlap = set(df_cand["BioSample"]) & excluded_bs
    assert not overlap, f"Excluded BioSamples leaked into candidates: {sorted(overlap)[:5]}"

    # Extract corresponding Stage 2 Runs for final candidates
    cand_bs = set(df_cand["BioSample"])
    if stage2_tsv.exists() and cand_bs:
        runs_df = pd.read_csv(stage2_tsv, sep="\t", dtype=str, low_memory=False)
        cand_runs_df = runs_df[runs_df["BioSample"].isin(cand_bs)].reset_index(drop=True)
    else:
        cand_runs_df = pd.DataFrame(columns=["Run", "BioSample"])
    assert set(cand_runs_df["BioSample"].dropna()) == cand_bs, "Run BioSample set mismatch with candidates"

    tracker.save()
    atomic_write_tsv(df_excl_ref, excl_ref_tsv)
    atomic_write_tsv(df_excl_meta, excl_meta_tsv)
    atomic_write_tsv(df_cand, cand_tsv)
    atomic_write_tsv(cand_runs_df, cand_runs_tsv)

    # Excel workbook with Candidates + Summary Funnel + Excluded tables
    funnel_df = pd.DataFrame([vars(r) for r in tracker.records])
    atomic_write_xlsx(
        {
            "Candidates": df_cand,
            "QC_Funnel": funnel_df,
            "Excluded_LowQual_NoRef": df_excl_ref,
            "Excluded_Metadata": df_excl_meta,
        },
        cand_xlsx,
    )

    md_text = _format_summary_markdown(cfg, tracker, df, df_cand, df_excl_ref, df_excl_meta)
    summary_md.write_text(md_text, encoding="utf-8")

    logging.info(
        "[Stage 5: select_candidates] Saved %s (%d BioSamples, %d Runs; excluded_meta=%d) and %s",
        cand_tsv,
        len(df_cand),
        len(cand_runs_df),
        len(df_excl_meta),
        summary_md,
    )
    return cand_tsv
