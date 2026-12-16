"""YAML configuration loading, validation, and deterministic fingerprinting."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from datetime import datetime
import hashlib
import json
from pathlib import Path
from typing import Any
import os
import yaml


def expand_path(value: str | None, base_dir: Path | None = None) -> str | None:
    """Expand user home (~) and resolve relative paths if a base_dir is given."""
    if value is None or str(value).strip() == "":
        return None
    expanded = os.path.expanduser(str(value).strip())
    p = Path(expanded)
    if not p.is_absolute() and base_dir is not None:
        return str((base_dir / p).resolve())
    return str(p)


@dataclass
class PathsConfig:
    output_dir: str
    ref_dir: str
    taxonkit_db: str = "~/.taxonkit"
    exclude_biosamples_file: str | None = None
    existing_refs_file: str | None = None


@dataclass
class FetchConfig:
    mode: str = "incremental_merge"  # incremental_merge | full_chunked | local_only
    query: str = (
        "Oxford Nanopore [Platform] NOT rna data [Filter] "
        "NOT coronavirus [Organism] NOT metagenome [Organism]"
    )
    start_date: str = "2026/04/01"
    end_date: str = "3000/12/31"
    chunk_days: int = 90
    historical_runinfo_files: list[str] = field(default_factory=list)
    retries: int = 3
    retry_backoff_sec: float = 5.0
    timeout_sec: int = 600
    max_records_per_chunk: int = 4000
    epost_batch_size: int = 2500


@dataclass
class FilterConfig:
    target_taxon: str = "Vertebrata"
    min_bases: int = 1
    public_only: bool = True
    min_avg_read_len: float = 500.0
    library_strategies: list[str] = field(default_factory=lambda: ["WGS"])
    library_selections: list[str] = field(
        default_factory=lambda: ["random", "unspecified", "other", "size fractionation"]
    )
    library_sources: list[str] = field(default_factory=lambda: ["GENOMIC"])
    exclude_disease: bool = True
    exclude_tumor: bool = True
    exclude_taxids: list[int] = field(default_factory=list)
    exclude_bioprojects: list[str] = field(default_factory=list)


@dataclass
class AggregateConfig:
    batch_size: int = 120
    rate_limit_sec: float = 0.38
    max_retries: int = 4
    timeout_sec: int = 30
    use_cache: bool = True
    dedup_identical_runs: bool = True


@dataclass
class RefSelectConfig:
    min_genome_size: int = 1_000_000
    min_n90: int = 1_000_000
    max_ftp_candidates_per_taxid: int = 20
    max_ftp_candidates_per_genus: int = 15
    ftp_workers: int = 8
    ftp_timeout_sec: int = 12
    ftp_retries: int = 2
    reuse_existing: bool = True
    allow_congener_fallback: bool = True
    verify_reuse_via_ftp_if_missing: bool = True
    allow_custom_pinned_refs: bool = False


DEFAULT_INBRED_STRAIN_PATTERNS: list[str] = [
    r"\bC57BL/6[A-Za-z0-9-]*\b",
    r"\bC57/Bl6[A-Za-z0-9-]*\b",
    r"\bBALB/c[A-Za-z0-9-]*\b",
    r"\b129/Sv[A-Za-z0-9-]*\b",
    r"\b129/Ola\b",
    r"\b129[SP]\d+\b",
    r"\bFVB/N[A-Za-z0-9-]*\b",
    r"\bDBA/2[A-Za-z0-9-]*\b",
    r"\bC3H/[A-Za-z0-9-]+\b",
    r"\bNOD-scid\b",
    r"\bNSG\b",
    r"\bA/J\b",
    r"\bE14Tg2a\b",
    r"\bF344\b",
    r"\bFischer\s*344\b",
]


@dataclass
class CandidateConfig:
    min_depth: float = 20.0
    priority_min_depth: float = 10.0
    priority_orders: list[str] = field(default_factory=list)
    min_avg_read_len: float = 500.0
    exclude_biosample_disease: bool = True
    exclude_cell_lines: bool = True
    exclude_germline_gametes: bool = True
    exclude_inbred_strains: bool = True
    inbred_strain_patterns: list[str] = field(default_factory=lambda: list(DEFAULT_INBRED_STRAIN_PATTERNS))


@dataclass
class PipelineConfig:
    paths: PathsConfig
    fetch: FetchConfig = field(default_factory=FetchConfig)
    filter: FilterConfig = field(default_factory=FilterConfig)
    aggregate: AggregateConfig = field(default_factory=AggregateConfig)
    ref_select: RefSelectConfig = field(default_factory=RefSelectConfig)
    candidates: CandidateConfig = field(default_factory=CandidateConfig)
    config_path: str | None = None


_VALID_TOP_SECTIONS = {"paths", "fetch", "filter", "aggregate", "ref_select", "candidates"}


def _build_section(cls, raw: dict[str, Any] | None):
    raw = raw or {}
    if not isinstance(raw, dict):
        raise ValueError(f"Expected mapping for config section {cls.__name__}, got {type(raw).__name__}")
    valid = {f for f in cls.__dataclass_fields__}
    unknown = set(raw.keys()) - valid
    if unknown:
        raise ValueError(f"Unknown keys in {cls.__name__}: {sorted(unknown)}")
    return cls(**raw)


def _parse_cfg_date(val: str) -> datetime:
    s = str(val).strip().replace("-", "/")
    return datetime.strptime(s, "%Y/%m/%d")


def validate_config(cfg: PipelineConfig) -> None:
    """Validate configuration domains, types, bounds, and date ranges."""
    if cfg.fetch.mode not in {"incremental_merge", "full_chunked", "local_only"}:
        raise ValueError(f"Unsupported fetch.mode: {cfg.fetch.mode}")
    if cfg.fetch.mode != "local_only":
        s_dt = _parse_cfg_date(cfg.fetch.start_date)
        e_dt = _parse_cfg_date(cfg.fetch.end_date)
        if s_dt > e_dt:
            raise ValueError(f"fetch.start_date ({cfg.fetch.start_date}) > fetch.end_date ({cfg.fetch.end_date})")

    non_neg = [
        ("filter.min_bases", cfg.filter.min_bases),
        ("filter.min_avg_read_len", cfg.filter.min_avg_read_len),
        ("aggregate.rate_limit_sec", cfg.aggregate.rate_limit_sec),
        ("ref_select.min_genome_size", cfg.ref_select.min_genome_size),
        ("ref_select.min_n90", cfg.ref_select.min_n90),
        ("candidates.min_depth", cfg.candidates.min_depth),
        ("candidates.priority_min_depth", cfg.candidates.priority_min_depth),
        ("candidates.min_avg_read_len", cfg.candidates.min_avg_read_len),
    ]
    for name, val in non_neg:
        if float(val) < 0:
            raise ValueError(f"{name} must be >= 0, got {val}")

    pos_int = [
        ("fetch.chunk_days", cfg.fetch.chunk_days),
        ("fetch.retries", cfg.fetch.retries),
        ("fetch.timeout_sec", cfg.fetch.timeout_sec),
        ("fetch.max_records_per_chunk", cfg.fetch.max_records_per_chunk),
        ("fetch.epost_batch_size", cfg.fetch.epost_batch_size),
        ("aggregate.batch_size", cfg.aggregate.batch_size),
        ("aggregate.max_retries", cfg.aggregate.max_retries),
        ("aggregate.timeout_sec", cfg.aggregate.timeout_sec),
        ("ref_select.max_ftp_candidates_per_taxid", cfg.ref_select.max_ftp_candidates_per_taxid),
        ("ref_select.max_ftp_candidates_per_genus", cfg.ref_select.max_ftp_candidates_per_genus),
        ("ref_select.ftp_workers", cfg.ref_select.ftp_workers),
        ("ref_select.ftp_timeout_sec", cfg.ref_select.ftp_timeout_sec),
    ]
    for name, val in pos_int:
        if int(val) < 1:
            raise ValueError(f"{name} must be >= 1, got {val}")


def config_fingerprint(cfg: PipelineConfig, sections: tuple[str, ...] | None = None) -> str:
    """Deterministic SHA-256 hex digest for the resolved config sections."""
    full = asdict(cfg)
    full.pop("config_path", None)
    if sections is not None:
        payload = {k: full[k] for k in sections if k in full}
    else:
        payload = full
    blob = json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def load_config(config_path: str | Path) -> PipelineConfig:
    """Load and validate pipeline configuration from a YAML file."""
    cfg_file = Path(expand_path(str(config_path))).resolve()
    if not cfg_file.exists():
        raise FileNotFoundError(f"Config file not found: {cfg_file}")

    with open(cfg_file, "r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}
    if not isinstance(raw, dict):
        raise ValueError(f"Top-level YAML must be a mapping in {cfg_file}")

    unknown_top = set(raw.keys()) - _VALID_TOP_SECTIONS
    if unknown_top:
        raise ValueError(f"Unknown top-level YAML sections in {cfg_file}: {sorted(unknown_top)}")

    base_dir = cfg_file.parent
    paths_raw = dict(raw.get("paths") or {})
    if "output_dir" not in paths_raw or "ref_dir" not in paths_raw:
        raise ValueError("Config 'paths' must define both 'output_dir' and 'ref_dir'.")

    paths_raw["output_dir"] = expand_path(paths_raw["output_dir"], base_dir)
    paths_raw["ref_dir"] = expand_path(paths_raw["ref_dir"], base_dir)
    paths_raw["taxonkit_db"] = expand_path(paths_raw.get("taxonkit_db", "~/.taxonkit"), base_dir)
    if paths_raw.get("exclude_biosamples_file"):
        paths_raw["exclude_biosamples_file"] = expand_path(paths_raw["exclude_biosamples_file"], base_dir)
    if paths_raw.get("existing_refs_file"):
        paths_raw["existing_refs_file"] = expand_path(paths_raw["existing_refs_file"], base_dir)

    fetch_raw = dict(raw.get("fetch") or {})
    if "historical_runinfo_files" in fetch_raw and fetch_raw["historical_runinfo_files"]:
        fetch_raw["historical_runinfo_files"] = [
            expand_path(p, base_dir) for p in fetch_raw["historical_runinfo_files"] if p
        ]

    cfg = PipelineConfig(
        paths=_build_section(PathsConfig, paths_raw),
        fetch=_build_section(FetchConfig, fetch_raw),
        filter=_build_section(FilterConfig, raw.get("filter")),
        aggregate=_build_section(AggregateConfig, raw.get("aggregate")),
        ref_select=_build_section(RefSelectConfig, raw.get("ref_select")),
        candidates=_build_section(CandidateConfig, raw.get("candidates")),
        config_path=str(cfg_file),
    )
    validate_config(cfg)
    return cfg
