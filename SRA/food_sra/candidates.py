"""Stage 5: Deterministic candidate selection, metadata QC filtering, and audit reports."""

from __future__ import annotations

from datetime import datetime
from decimal import Decimal
import logging
from pathlib import Path
import re
import pandas as pd

from .config import PipelineConfig, config_fingerprint
from .io_utils import (
    FunnelTracker,
    atomic_write_tsv,
    atomic_write_xlsx,
    is_stage_fresh,
    load_exclude_biosamples,
    write_stage_manifest,
)

_BENIGN_OR_UNKNOWN_DIS = {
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

_NON_TUMOR_VALS = {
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

_NEGATION_PHRASES_RE = re.compile(
    r"\b(?:non[\s_-]+tumou?r\w*|no[\s_-]+tumou?r\w*|tumou?r[\s_-]+free|"
    r"non[\s_-]+cancer\w*|cancer[\s_-]+free)\b",
    re.IGNORECASE,
)

_DISEASE_CLINICAL_KW_RE = re.compile(
    r"\b(tumou?r|cancer|carcinoma|adenocarcinoma|melanoma|lymphoma|sarcoma|"
    r"leukem\w*|leukaem\w*|glioma|adenoma|neoplasm|metasta\w*|"
    r"lusc|luad|nsclc|sclc|ccrcc|pdac|aml|gbm|"
    r"pulmonary\s+arterial\s+hypertension)\b",
    re.IGNORECASE,
)

_PATIENT_RE = re.compile(r"\bpatient\b", re.IGNORECASE)

_CELL_LINE_PLACEHOLDERS = {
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
    "no",
    "-",
}

# Primary somatic tissues sometimes mistakenly put into a generic `cell_line` XML slot
_NON_CELLLINE_TISSUE_VALS = {
    "primary fibroblast",
    "fibroblast",
    "spleen",
    "blood",
    "whole blood",
    "liver",
    "muscle",
    "skin",
    "brain",
    "kidney",
    "heart",
    "lung",
    "whole organism",
}

_CELL_LINE_KW_RE = re.compile(
    r"\b(cell\s+line|cell\s+bank|lymphoblast|lymphoblastoid|lcl|ebv\s+transform\w*|coriell|"
    r"gm\d{4,5}|hg0\d{2,4}|na\d{5}|chm13|hela|k562|hek293\w*|colo829|hcc\d{3,4}|"
    r"mcf\s*7|a549|dld\s*1|jurkat|u2os|ipscs?|hescs?|embryonic\s+stem\s+cells?|"
    r"embryonic\s+stem|parthenogen\w*|organoids?|cho(?:\s+k1)?|immortaliz\w*|"
    r"parental\s+clone|ko\s+clone|subclone|stem\s+cells?)\b",
    re.IGNORECASE,
)

_GERMLINE_TOKEN_RE = re.compile(
    r"^(?:sperm|semen|milt|spermatozoa|oocytes?|ovum|ova|gametes?|gonads?|"
    r"testis|testes|testicular\s+tissue|testis\s+tissue|ovary|ovaries|ovarian\s+tissue|"
    r"blastocysts?|germ\s+cells?)$",
    re.IGNORECASE,
)

_WT_STRIP_RE = re.compile(r"\b(?:wild[\s_-]+type|wt)\b", re.IGNORECASE)
_HYBRID_EXEMPT_RE = re.compile(
    r"(?:\b(?:f1|hybrid|cross|outbred|wild[\s_-]+derived|wild[\s_-]+caught)\b|(?:^|\s)[x×](?:\s|$))",
    re.IGNORECASE,
)


def _row_str(row: pd.Series, col: str) -> str:
    if col not in row.index or pd.isna(row[col]):
        return ""
    return str(row[col]).strip()


def _parse_kv_note(note: str) -> dict[str, list[str]]:
    kv: dict[str, list[str]] = {}
    if not note:
        return kv
    for part in str(note).split(";"):
        chunk = part.strip()
        if "=" not in chunk:
            continue
        k, v = chunk.split("=", 1)
        kn = re.sub(r"[\s_-]+", "_", k.strip().lower())
        val = v.strip()
        if kn and val:
            kv.setdefault(kn, []).append(val)
    return kv


def _norm_tokens(text: str) -> str:
    return re.sub(r"[\s_-]+", " ", str(text or "")).strip()


def _is_biosample_disease_or_tumor(row: pd.Series) -> bool:
    note = _row_str(row, "Sample_Attributes_Note")
    tissue = _row_str(row, "Tissue")
    kv = _parse_kv_note(note)

    for key in ("disease", "host_disease"):
        for val in kv.get(key, []):
            v_norm = val.strip().lower()
            if v_norm not in _BENIGN_OR_UNKNOWN_DIS:
                return True

    for val in kv.get("tumor", []):
        v_norm = val.strip().lower()
        if v_norm not in _NON_TUMOR_VALS:
            return True

    # Mask localized negation ("non-tumour lung") while preserving cancer cohort tags ("LUSC") & isolate disease
    tis_masked = _NEGATION_PHRASES_RE.sub(" ", _norm_tokens(tissue))
    if _DISEASE_CLINICAL_KW_RE.search(tis_masked):
        return True

    for key in ("isolate", "source_name"):
        for val in kv.get(key, []):
            val_masked = _NEGATION_PHRASES_RE.sub(" ", _norm_tokens(val))
            if _DISEASE_CLINICAL_KW_RE.search(val_masked) or _PATIENT_RE.search(val_masked):
                return True

    return False


def _is_cell_line(row: pd.Series) -> bool:
    note = _row_str(row, "Sample_Attributes_Note")
    tissue = _row_str(row, "Tissue")
    sample_names = _row_str(row, "Sample_Names")
    lib_names = _row_str(row, "Library_Names")
    taxid = _row_str(row, "TaxID")
    kv = _parse_kv_note(note)

    for val in kv.get("cell_line", []):
        vl = val.strip().lower()
        if vl in _CELL_LINE_PLACEHOLDERS or vl in _NON_CELLLINE_TISSUE_VALS:
            continue
        if re.search(r"\bhap1\b", vl) and taxid not in {"", "9606"}:
            continue
        return True

    # Inspect structured biological fields + sample/library identifiers (excluding biomaterial_provider)
    struct_vals = [tissue]
    for key in ("cell_line", "cell_type", "sample_type", "isolate", "source_name"):
        struct_vals.extend(kv.get(key, []))
    # Check explicit cell-line repositories in biomaterial_provider (ignore generic ATCC alone)
    for prov in kv.get("biomaterial_provider", []):
        pl = prov.lower()
        if any(tok in pl for tok in ("coriell", "cell line", "cell bank", "dsmz", "ecacc")):
            struct_vals.append(prov)

    combined = _norm_tokens(" ".join(v for v in (*struct_vals, sample_names, lib_names) if v))
    if _CELL_LINE_KW_RE.search(combined):
        return True
    if taxid == "9606" and re.search(r"\bhap1\b", combined, re.IGNORECASE):
        return True
    return False


def _is_pure_germline_or_gamete(row: pd.Series) -> bool:
    tissue = _row_str(row, "Tissue")
    if not tissue:
        return False
    tokens = [t.strip() for t in re.split(r"[,;/&+]|\band\b", tissue, flags=re.IGNORECASE) if t.strip()]
    if not tokens:
        return False
    return all(_GERMLINE_TOKEN_RE.match(_norm_tokens(t)) for t in tokens)


def _is_inbred_strain(row: pd.Series, compiled_patterns: list[re.Pattern[str]]) -> bool:
    if not compiled_patterns:
        return False
    strain = _row_str(row, "Strain_Genotype")
    note = _row_str(row, "Sample_Attributes_Note")
    sample_names = _row_str(row, "Sample_Names")
    raw_blob = " ".join(part for part in (strain, note, sample_names) if part)
    if not raw_blob:
        return False
    # Replace underscores before regex matching so C57BL/6J_Female matches \b, and keep wild-type non-exempt
    norm_blob = re.sub(r"_+", " ", raw_blob)
    exempt_check = _WT_STRIP_RE.sub(" ", norm_blob)
    if _HYBRID_EXEMPT_RE.search(exempt_check):
        return False
    return any(pat.search(norm_blob) for pat in compiled_patterns)


def _row_meets_depth(row: pd.Series, req_depth: float) -> bool:
    """Exact unrounded Depth check via Total_Bases >= Decimal(req_depth) * GenomeSize."""
    req_dec = Decimal(str(req_depth))
    tb_str = _row_str(row, "Total_Bases")
    gs_str = _row_str(row, "GenomeSize")
    if tb_str and gs_str:
        try:
            tb = Decimal(tb_str)
            gs = Decimal(gs_str)
            if gs > 0:
                return tb >= req_dec * gs
            return False
        except Exception:
            pass
    d_str = _row_str(row, "Depth")
    if not d_str:
        return False
    try:
        return Decimal(d_str) >= req_dec
    except Exception:
        return False


def _row_below_min_rl(row: pd.Series, min_rl: float) -> bool:
    """Exact unrounded Avg_Read_Len check via Total_Bases < Decimal(min_rl) * Spots."""
    rl_dec = Decimal(str(min_rl))
    tb_str = _row_str(row, "Total_Bases")
    sp_str = _row_str(row, "Spots")
    if tb_str and sp_str:
        try:
            tb = Decimal(tb_str)
            sp = Decimal(sp_str)
            if sp > 0:
                return tb < rl_dec * sp
        except Exception:
            pass
    avg_str = _row_str(row, "Avg_Read_Len")
    if not avg_str:
        return False
    try:
        return Decimal(avg_str) < rl_dec
    except Exception:
        return False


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
        f"- **Completeness Rule**: `Complete Genome / Chromosome` PASS, or `scaffold-N90 >= {cfg.ref_select.min_n90:,}` PASS "
        "(plus `PASS_PINNED` for pinned Atlas production species)",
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

    n_pass = int((df_all["Ref_QC_Status"] == "PASS").sum()) if not df_all.empty else 0
    n_pinned = int((df_all["Ref_QC_Status"] == "PASS_PINNED").sum()) if not df_all.empty else 0
    lines.extend(
        [
            "",
            "## 2. Reference QC & Final Candidate Overview",
            "",
            f"- Total Stage 4 BioSamples evaluated: **{len(df_all):,}** ({df_all['TaxID'].nunique() if not df_all.empty else 0:,} TaxIDs)",
            f"- Reference Qualified: **{n_pass + n_pinned:,}** (`PASS={n_pass:,}`, `PASS_PINNED={n_pinned:,}`)",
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
    """Filter qualified+depth+metadata-QC candidates and write TSV, XLSX, Run list, and Markdown report."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "04_biosample_with_ref.tsv"
    stage2_tsv = out_dir / "02_sra_runs_filtered.tsv"
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 4 output: {in_tsv}")

    cand_tsv = out_dir / "05_candidates.tsv"
    cand_xlsx = out_dir / "05_candidates.xlsx"
    cand_runs_tsv = out_dir / "05_candidates_runs.tsv"
    excl_ref_tsv = out_dir / "05_excluded_lowqual_noref.tsv"
    excl_meta_tsv = out_dir / "05_excluded_metadata.tsv"
    summary_md = out_dir / "pipeline_summary.md"

    outputs = [cand_tsv, cand_xlsx, cand_runs_tsv, excl_ref_tsv, excl_meta_tsv, summary_md]
    inputs = [in_tsv] + ([stage2_tsv] if stage2_tsv.exists() else [])
    fp = config_fingerprint(cfg, ("paths", "filter", "candidates"))
    if not overwrite and is_stage_fresh(out_dir, "select_candidates", fp, inputs, outputs):
        logging.info("[Stage 5: select_candidates] Reusing existing verified %s", cand_tsv)
        return cand_tsv

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("select_candidates")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    df["Depth_num"] = pd.to_numeric(df["Depth"], errors="coerce") if "Depth" in df.columns else pd.Series(dtype=float)

    # 1. Split PASS/PASS_PINNED vs LOW_QUAL / NO_REF
    qual_statuses = {"PASS", "PASS_PINNED"}
    df_excl_ref = df[~df["Ref_QC_Status"].isin(qual_statuses)].drop(columns=["Depth_num"], errors="ignore").copy()
    df_pass = df[df["Ref_QC_Status"].isin(qual_statuses)].copy()
    tracker.add(
        "select_candidates",
        "require_ref_qc_pass",
        "biosamples",
        len(df),
        len(df_pass),
        dropped_count=len(df_excl_ref),
        note="dropped LOW_QUAL + NO_REF -> 05_excluded_lowqual_noref.tsv",
    )

    # 2. Exact unrounded Depth threshold filter
    priority_orders = {o.strip().lower() for o in cfg.candidates.priority_orders if o.strip()}
    if not df_pass.empty:
        req_depth = df_pass["Order"].fillna("").str.strip().str.lower().apply(
            lambda o: cfg.candidates.priority_min_depth if o in priority_orders else cfg.candidates.min_depth
        )
        df_pass["Required_Min_Depth"] = req_depth
        keep_mask = df_pass.apply(lambda r: _row_meets_depth(r, float(r["Required_Min_Depth"])), axis=1)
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

    if cfg.candidates.min_avg_read_len > 0 and not df_cand.empty:
        rl_drop = df_cand.apply(lambda r: _row_below_min_rl(r, float(cfg.candidates.min_avg_read_len)), axis=1)
        df_cand = _apply_metadata_step(
            df_cand,
            rl_drop,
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
            note="disabled" if cfg.candidates.min_avg_read_len <= 0 else "empty",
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
    if not df_cand.empty:
        df_cand = (
            df_cand.sort_values(
                ["Class", "Order", "ScientificName", "Depth_num"],
                ascending=[True, True, True, False],
                na_position="last",
            )
            .drop(columns=["Depth_num"], errors="ignore")
            .reset_index(drop=True)
        )
    else:
        df_cand = df_cand.drop(columns=["Depth_num"], errors="ignore").reset_index(drop=True)

    if excluded_frames:
        df_excl_meta = (
            pd.concat(excluded_frames, ignore_index=True)
            .drop(columns=["Depth_num"], errors="ignore")
            .reset_index(drop=True)
        )
    else:
        df_excl_meta = pd.DataFrame(columns=list(df_cand.columns) + ["Exclusion_Reason"])

    # Strict explicit validations (do not rely on assert, which -O disables)
    if not df_cand["BioSample"].is_unique:
        raise ValueError("Duplicate BioSample in final candidates")
    bad_status = set(df_cand["Ref_QC_Status"].unique()) - qual_statuses
    if bad_status:
        raise ValueError(f"Unqualified Ref_QC_Status leaked into candidates: {bad_status}")
    if cfg.filter.public_only and not df_cand.empty:
        if "Consent" not in df_cand.columns:
            raise ValueError("filter.public_only=True requires 'Consent' column in 04_biosample_with_ref.tsv")
        cons_vals = df_cand["Consent"].fillna("").astype(str).str.strip().str.lower()
        if (cons_vals != "public").any():
            raise ValueError(f"Non-public or empty Consent leaked into candidates: {set(cons_vals.unique())}")

    excluded_bs = load_exclude_biosamples(cfg.paths.exclude_biosamples_file)
    overlap = set(df_cand["BioSample"]) & excluded_bs
    if overlap:
        raise ValueError(f"Excluded BioSamples leaked into candidates: {sorted(overlap)[:5]}")

    # Extract exact counted Stage 2 Runs for final candidates and verify RunCount / Bases / Spots
    cand_bs = set(df_cand["BioSample"])
    if stage2_tsv.exists():
        runs_df = pd.read_csv(stage2_tsv, sep="\t", dtype=str, low_memory=False)
        if cand_bs:
            if "Runs" in df_cand.columns:
                counted_runs_set = {
                    rid.strip()
                    for rstr in df_cand["Runs"].dropna()
                    for rid in str(rstr).split(",")
                    if rid.strip()
                }
                cand_runs_df = runs_df[
                    runs_df["BioSample"].isin(cand_bs) & runs_df["Run"].isin(counted_runs_set)
                ].reset_index(drop=True)
            else:
                cand_runs_df = runs_df[runs_df["BioSample"].isin(cand_bs)].reset_index(drop=True)
        else:
            cand_runs_df = runs_df.iloc[0:0].copy()
    else:
        cand_runs_df = pd.DataFrame(columns=["Run", "BioSample"])

    if set(cand_runs_df["BioSample"].dropna()) != cand_bs:
        raise ValueError("Run BioSample set mismatch with final candidates")

    if not df_cand.empty and "Runs" in df_cand.columns:
        runs_by_bs = {
            bs: set(grp["Run"].astype(str).str.strip())
            for bs, grp in cand_runs_df.groupby("BioSample")
        }
        bases_by_bs = (
            cand_runs_df.assign(_b=pd.to_numeric(cand_runs_df["bases"], errors="coerce").fillna(0).astype("int64"))
            .groupby("BioSample")["_b"]
            .sum()
            .to_dict()
            if "bases" in cand_runs_df.columns
            else {}
        )
        for row in df_cand.itertuples(index=False):
            bs = str(row.BioSample).strip()
            expected_runs = {x.strip() for x in str(row.Runs).split(",") if x.strip()}
            got_runs = runs_by_bs.get(bs, set())
            if got_runs != expected_runs:
                raise ValueError(f"Run set mismatch for BioSample {bs}: expected {sorted(expected_runs)}, got {sorted(got_runs)}")
            if hasattr(row, "RunCount") and int(row.RunCount) != len(got_runs):
                raise ValueError(f"RunCount mismatch for {bs}: {row.RunCount} vs {len(got_runs)}")
            if bases_by_bs and hasattr(row, "Total_Bases") and int(row.Total_Bases) != int(bases_by_bs.get(bs, 0)):
                raise ValueError(
                    f"Total_Bases mismatch for {bs}: {row.Total_Bases} vs {bases_by_bs.get(bs, 0)}"
                )

    if cfg.filter.public_only and "Consent" in cand_runs_df.columns and not cand_runs_df.empty:
        bad_run_cons = cand_runs_df["Consent"].fillna("").astype(str).str.strip().str.lower() != "public"
        if bad_run_cons.any():
            raise ValueError("Non-public Consent found in 05_candidates_runs.tsv")

    tracker.save()
    atomic_write_tsv(df_excl_ref, excl_ref_tsv)
    atomic_write_tsv(df_excl_meta, excl_meta_tsv)
    atomic_write_tsv(df_cand, cand_tsv)
    atomic_write_tsv(cand_runs_df, cand_runs_tsv)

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
    write_stage_manifest(out_dir, "select_candidates", fp, inputs, outputs)

    logging.info(
        "[Stage 5: select_candidates] Saved %s (%d BioSamples, %d Runs; excluded_meta=%d) and %s",
        cand_tsv,
        len(df_cand),
        len(cand_runs_df),
        len(df_excl_meta),
        summary_md,
    )
    return cand_tsv
