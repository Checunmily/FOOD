"""Shared I/O, JSONL cache, QC funnel tracking, and Atlas input extraction helpers."""

from __future__ import annotations

from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any
import json
import pandas as pd

MISSING_PLACEHOLDERS = {"", "-", "NA", "N/A", "NAN", "NONE", "NO_REF", "NULL"}


def is_missing(val: Any) -> bool:
    if val is None:
        return True
    try:
        if pd.isna(val):
            return True
    except TypeError:
        pass
    return str(val).strip().upper() in MISSING_PLACEHOLDERS


def norm_yn(val: Any) -> str:
    if is_missing(val):
        return ""
    s = str(val).strip().upper()
    if s in {"Y", "YES", "TRUE", "1"}:
        return "Y"
    if s in {"N", "NO", "FALSE", "0"}:
        return "N"
    return s


def atomic_write_tsv(df: pd.DataFrame, path: str | Path, float_format: str | None = None) -> Path:
    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    df.to_csv(tmp, sep="\t", index=False, float_format=float_format)
    tmp.replace(dest)
    return dest


def atomic_write_xlsx(sheets: dict[str, pd.DataFrame], path: str | Path) -> Path:
    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    with pd.ExcelWriter(tmp, engine="openpyxl") as writer:
        for name, df in sheets.items():
            df.to_excel(writer, sheet_name=name[:31], index=False)
    tmp.replace(dest)
    return dest


class JsonlCache:
    """Persistent append-only JSONL key-value cache."""

    def __init__(self, path: str | Path, key_field: str):
        self.path = Path(path)
        self.key_field = key_field
        self.data: dict[str, dict[str, Any]] = {}
        if self.path.exists():
            with open(self.path, "r", encoding="utf-8") as fh:
                for line in fh:
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        rec = json.loads(line)
                    except json.JSONDecodeError:
                        continue
                    key = str(rec.get(self.key_field, "")).strip()
                    if key:
                        self.data[key] = rec

    def get(self, key: str) -> dict[str, Any] | None:
        return self.data.get(str(key).strip())

    def put_many(self, records: list[dict[str, Any]]) -> None:
        if not records:
            return
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.path, "a", encoding="utf-8") as fh:
            for rec in records:
                key = str(rec.get(self.key_field, "")).strip()
                if not key:
                    continue
                self.data[key] = rec
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")


@dataclass
class FunnelRecord:
    stage: str
    step: str
    unit: str  # runs | biosamples
    input_count: int
    kept_count: int
    dropped_count: int
    note: str = ""

    def validate(self) -> None:
        if self.input_count < 0 or self.kept_count < 0 or self.dropped_count < 0:
            raise ValueError(
                f"Negative count in funnel {self.stage}/{self.step} ({self.unit}): "
                f"input={self.input_count}, kept={self.kept_count}, dropped={self.dropped_count}"
            )
        if self.input_count != self.kept_count + self.dropped_count:
            raise ValueError(
                f"Funnel conservation failed at {self.stage}/{self.step} ({self.unit}): "
                f"input={self.input_count} != kept={self.kept_count} + dropped={self.dropped_count}"
            )


class FunnelTracker:
    """Persists per-stage funnel statistics and verifies conservation."""

    def __init__(self, output_dir: str | Path):
        self.funnel_tsv = Path(output_dir) / "qc_funnel.tsv"
        self.funnel_json = Path(output_dir) / "qc_funnel.json"
        self.records: list[FunnelRecord] = []
        if self.funnel_json.exists():
            with open(self.funnel_json, "r", encoding="utf-8") as fh:
                raw = json.load(fh)
            self.records = [FunnelRecord(**item) for item in raw]

    def reset_stage(self, stage: str) -> None:
        self.records = [r for r in self.records if r.stage != stage]

    def add(
        self,
        stage: str,
        step: str,
        unit: str,
        input_count: int,
        kept_count: int,
        dropped_count: int | None = None,
        note: str = "",
    ) -> FunnelRecord:
        if dropped_count is None:
            dropped_count = input_count - kept_count
        rec = FunnelRecord(
            stage=stage,
            step=step,
            unit=unit,
            input_count=int(input_count),
            kept_count=int(kept_count),
            dropped_count=int(dropped_count),
            note=note,
        )
        rec.validate()
        self.records.append(rec)
        return rec

    def save(self) -> Path:
        for rec in self.records:
            rec.validate()
        self.funnel_tsv.parent.mkdir(parents=True, exist_ok=True)
        with open(self.funnel_json, "w", encoding="utf-8") as fh:
            json.dump([asdict(r) for r in self.records], fh, ensure_ascii=False, indent=2)
        df = pd.DataFrame([asdict(r) for r in self.records])
        return atomic_write_tsv(df, self.funnel_tsv)


def file_sig(path: str | Path) -> dict[str, Any]:
    """Return lightweight mtime+size signature for freshness checking."""
    p = Path(path)
    if not p.exists():
        return {"path": str(p), "exists": False}
    st = p.stat()
    return {"path": str(p.resolve()), "exists": True, "size": int(st.st_size), "mtime_ns": int(st.st_mtime_ns)}


def write_stage_manifest(
    out_dir: str | Path,
    stage: str,
    fingerprint: str,
    inputs: list[str | Path],
    outputs: list[str | Path],
) -> Path:
    manifest_dir = Path(out_dir) / "cache" / "manifests"
    manifest_dir.mkdir(parents=True, exist_ok=True)
    mpath = manifest_dir / f"{stage}.json"
    payload = {
        "stage": stage,
        "fingerprint": fingerprint,
        "inputs": [file_sig(p) for p in inputs],
        "outputs": [file_sig(p) for p in outputs],
    }
    tmp = mpath.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload, sort_keys=True, indent=2), encoding="utf-8")
    tmp.replace(mpath)
    return mpath


def is_stage_fresh(
    out_dir: str | Path,
    stage: str,
    fingerprint: str,
    inputs: list[str | Path],
    outputs: list[str | Path],
) -> bool:
    """True only when manifest matches current config fingerprint, inputs, and all outputs."""
    mpath = Path(out_dir) / "cache" / "manifests" / f"{stage}.json"
    if not mpath.exists():
        return False
    for out_p in outputs:
        if not Path(out_p).exists():
            return False
    try:
        data = json.loads(mpath.read_text(encoding="utf-8"))
    except Exception:
        return False
    if data.get("fingerprint") != fingerprint:
        return False
    if data.get("inputs") != [file_sig(p) for p in inputs]:
        return False
    if data.get("outputs") != [file_sig(p) for p in outputs]:
        return False
    return True


def load_exclude_biosamples(path: str | Path | None) -> set[str]:
    if not path:
        return set()
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"exclude_biosamples_file not found: {p}")
    df = pd.read_csv(p, sep="\t", dtype=str)
    col = "BioSample" if "BioSample" in df.columns else df.columns[0]
    return {str(x).strip() for x in df[col].dropna() if str(x).strip()}


def load_existing_refs(path: str | Path | None) -> dict[int, dict[str, Any]]:
    """Load TaxID -> reference mapping and assert zero conflicts."""
    if not path:
        return {}
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"existing_refs_file not found: {p}")
    df = pd.read_csv(p, sep="\t", dtype=str)
    refs: dict[int, dict[str, Any]] = {}
    for _, row in df.iterrows():
        tx_raw = str(row.get("TaxID", "")).strip()
        asm = str(row.get("Assembly", "")).strip()
        if not tx_raw or is_missing(asm):
            continue
        tx = int(float(tx_raw))
        if tx in refs and refs[tx]["Assembly"] != asm:
            raise ValueError(
                f"Conflicting existing Assembly for TaxID {tx}: {refs[tx]['Assembly']} vs {asm}"
            )
        rs = norm_yn(row.get("RefSeq", ""))
        if not rs:
            rs = "Y" if asm.startswith("GCF_") else ("N" if asm.startswith("GCA_") else "")
        gs_raw = row.get("GenomeSize", "")
        gs = int(float(gs_raw)) if not is_missing(gs_raw) else None
        refs[tx] = {
            "TaxID": tx,
            "Assembly": asm,
            "RefSeq": rs,
            "Assembly_level": "" if is_missing(row.get("Assembly_level")) else str(row.get("Assembly_level")).strip(),
            "GenomeSize": gs,
            "HasGFF": norm_yn(row.get("HasGFF", "")),
            "HasGTF": norm_yn(row.get("HasGTF", "")),
            "SourceTier": "" if is_missing(row.get("SourceTier")) else str(row.get("SourceTier")).strip(),
        }
    return refs


def export_atlas_inputs(
    fpdc_xlsx: str | Path | None,
    tier_list_xlsx: str | Path | None,
    out_exclude_tsv: str | Path,
    out_refs_tsv: str | Path,
) -> tuple[int, int]:
    """Extract deduplicated in-house BioSamples and unique TaxID->Assembly mappings."""
    if not fpdc_xlsx and not tier_list_xlsx:
        raise ValueError("export_atlas_inputs requires at least one of --fpdc or --tier-list.")

    bs_sources: dict[str, set[str]] = {}
    refs: dict[int, dict[str, Any]] = {}

    if fpdc_xlsx:
        xl = pd.ExcelFile(fpdc_xlsx, engine="openpyxl")
        for sheet in xl.sheet_names:
            df = xl.parse(sheet, dtype=str)
            bs_col = next((c for c in df.columns if str(c).strip().lower() == "biosample"), None)
            if not bs_col:
                continue
            for val in df[bs_col].dropna():
                bs = str(val).strip()
                if not is_missing(bs):
                    bs_sources.setdefault(bs, set()).add(f"fpdc:{sheet}")

    if tier_list_xlsx:
        xl = pd.ExcelFile(tier_list_xlsx, engine="openpyxl")
        for sheet in xl.sheet_names:
            df = xl.parse(sheet, dtype=str)
            bs_col = next((c for c in df.columns if str(c).strip().lower() == "biosample"), None)
            if bs_col:
                for val in df[bs_col].dropna():
                    bs = str(val).strip()
                    if not is_missing(bs):
                        bs_sources.setdefault(bs, set()).add(f"tier_list:{sheet}")

            if {"TaxID", "Assembly"}.issubset(df.columns):
                for _, row in df.iterrows():
                    tx_val = row.get("TaxID")
                    asm_val = row.get("Assembly")
                    if is_missing(tx_val) or is_missing(asm_val):
                        continue
                    tx = int(float(str(tx_val).strip()))
                    asm = str(asm_val).strip()
                    if tx in refs and refs[tx]["Assembly"] != asm:
                        raise ValueError(
                            f"Conflict in {tier_list_xlsx} [{sheet}] TaxID {tx}: "
                            f"{refs[tx]['Assembly']} vs {asm}"
                        )
                    rs = norm_yn(row.get("RefSeq"))
                    if not rs:
                        rs = "Y" if asm.startswith("GCF_") else ("N" if asm.startswith("GCA_") else "")
                    gs_val = row.get("GenomeSize")
                    gs = int(float(str(gs_val).strip())) if not is_missing(gs_val) else ""
                    cand = {
                        "TaxID": tx,
                        "Assembly": asm,
                        "RefSeq": rs,
                        "Assembly_level": "" if is_missing(row.get("Assembly_level")) else str(row.get("Assembly_level")).strip(),
                        "GenomeSize": gs,
                        "HasGFF": norm_yn(row.get("HasGFF")),
                        "HasGTF": norm_yn(row.get("HasGTF")),
                        "SourceTier": sheet,
                    }
                    if tx not in refs:
                        refs[tx] = cand
                    else:
                        # Prefer rows with fuller annotation metadata
                        for k in ("Assembly_level", "GenomeSize", "HasGFF", "HasGTF", "RefSeq"):
                            if not refs[tx][k] and cand[k]:
                                refs[tx][k] = cand[k]

    ex_cols = ["BioSample", "Sources"]
    ex_rows = [{"BioSample": bs, "Sources": ",".join(sorted(srcs))} for bs, srcs in sorted(bs_sources.items())]
    ex_df = pd.DataFrame(ex_rows, columns=ex_cols)
    atomic_write_tsv(ex_df, out_exclude_tsv)

    ref_cols = ["TaxID", "Assembly", "RefSeq", "Assembly_level", "GenomeSize", "HasGFF", "HasGTF", "SourceTier"]
    ref_rows = [refs[tx] for tx in sorted(refs.keys())]
    ref_df = pd.DataFrame(ref_rows, columns=ref_cols)
    atomic_write_tsv(ref_df, out_refs_tsv)
    return len(ex_df), len(ref_df)
