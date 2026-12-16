"""Stage 4: Reference genome QC selection, production pinning, congener fallback, FTP verification, and Depth."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from dataclasses import dataclass
import logging
from pathlib import Path
import re
import ssl
import threading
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
    load_existing_refs,
    norm_yn,
    write_stage_manifest,
)

ASSEMBLY_SUMMARY_COLS = [
    "assembly_accession",
    "bioproject",
    "biosample",
    "wgs_master",
    "refseq_category",
    "taxid",
    "species_taxid",
    "organism_name",
    "infraspecific_name",
    "isolate",
    "version_status",
    "assembly_level",
    "release_type",
    "genome_rep",
    "seq_rel_date",
    "asm_name",
    "asm_submitter",
    "gbrs_paired_asm",
    "paired_asm_comp",
    "ftp_path",
    "excluded_from_refseq",
    "relation_to_type_material",
    "asm_not_live_date",
    "assembly_type",
    "group",
    "genome_size",
    "genome_size_ungapped",
    "gc_percent",
    "replicon_count",
    "scaffold_count",
    "contig_count",
    "annotation_provider",
    "annotation_name",
    "annotation_date",
    "total_gene_count",
    "protein_coding_gene_count",
    "non_coding_gene_count",
    "pubmed_id",
]

CHROM_LEVELS = {"Complete Genome", "Chromosome"}
NCBI_ACC_RE = re.compile(r"^GC[AF]_\d+\.\d+$")
_HYBRID_OR_UNNAMED_RE = re.compile(r"(?:\s+[x×]\s+|\b(?:sp\.|cf\.|aff\.|uncultured|environmental)\b)", re.IGNORECASE)
_thread_local = threading.local()


def _is_hybrid_or_unnamed(name: str) -> bool:
    s = re.sub(r"^[a-z]__", "", str(name or "").strip())
    return bool(_HYBRID_OR_UNNAMED_RE.search(s))


def load_taxdump_species_map(taxonkit_db: str | Path | None) -> dict[int, int]:
    """Build TaxID -> species-rank TaxID map from NCBI taxdump nodes.dmp + merged.dmp if present."""
    if not taxonkit_db:
        return {}
    db_dir = Path(taxonkit_db)
    nodes_path = db_dir / "nodes.dmp"
    if not nodes_path.exists():
        return {}

    parent: dict[int, int] = {}
    rank: dict[int, str] = {}
    with open(nodes_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split("\t|\t")
            if len(parts) < 3:
                continue
            try:
                tid = int(parts[0].strip())
                pid = int(parts[1].strip())
            except ValueError:
                continue
            rk = parts[2].strip().lower()
            parent[tid] = pid
            rank[tid] = rk

    merged: dict[int, int] = {}
    merged_path = db_dir / "merged.dmp"
    if merged_path.exists():
        with open(merged_path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 2 and parts[0] and parts[1]:
                    try:
                        merged[int(parts[0])] = int(parts[1])
                    except ValueError:
                        continue

    sp_map: dict[int, int] = {}
    for tid in parent:
        cur = tid
        seen = 0
        while cur in parent and seen < 64:
            if rank.get(cur) == "species":
                sp_map[tid] = cur
                break
            nxt = parent[cur]
            if nxt == cur or nxt <= 0:
                break
            cur = nxt
            seen += 1

    for old_id, new_id in merged.items():
        if new_id in sp_map and old_id not in sp_map:
            sp_map[old_id] = sp_map[new_id]
    return sp_map


@dataclass
class AssemblyCandidate:
    accession: str
    source: str  # refseq | genbank
    taxid: int
    species_taxid: int
    organism_name: str
    assembly_level: str
    genome_size: int
    seq_rel_date: str
    ftp_path: str
    summary_contig_count: int | None
    summary_has_annot: bool
    match_tier: str = ""  # exact_taxid | species_taxid | genus_species | congener | reuse_existing
    scaffold_n90: int = 0
    scaffold_n50: int = 0
    scaffold_l50: int = 0
    scaffold_count: int | None = None
    contig_count: int | None = None
    has_gff: str = ""
    has_gtf: str = ""
    ftp_stats_ok: bool = False
    n90_status: str = "unknown"  # ok | unknown
    qc_pass: bool = False

    @property
    def is_refseq(self) -> bool:
        return self.accession.startswith("GCF_") or self.source == "refseq"

    @property
    def refseq_flag(self) -> str:
        return "Y" if self.is_refseq else "N"


def evaluate_qc_pass(assembly_level: str, scaffold_n90: int, min_n90: int, n90_status: str = "ok") -> bool:
    if assembly_level in CHROM_LEVELS:
        return True
    if n90_status != "ok" and int(scaffold_n90 or 0) <= 0:
        return False
    return int(scaffold_n90 or 0) >= int(min_n90)


def candidate_rank_key(c: AssemblyCandidate) -> tuple:
    """Rank assemblies: QC pass > RefSeq > Chrom/Complete > Has GFF/GTF > exact TaxID tie-break > N90 > contig."""
    eff_contig = (
        c.contig_count
        if c.contig_count is not None
        else (c.summary_contig_count if c.summary_contig_count is not None else 10**9)
    )
    return (
        1 if c.qc_pass else 0,
        1 if c.is_refseq else 0,
        1 if c.assembly_level in CHROM_LEVELS else 0,
        1 if (c.has_gff == "Y" or c.has_gtf == "Y") else 0,
        1 if (c.has_gff == "Y" and c.has_gtf == "Y") else 0,
        1 if c.match_tier == "exact_taxid" else 0,
        int(c.scaffold_n90 or 0),
        -int(eff_contig),
        str(c.seq_rel_date or ""),
        str(c.accession or ""),
    )


def parse_assembly_stats_text(text: str) -> dict[str, int]:
    """Parse all/all/all/all metrics from an NCBI *_assembly_stats.txt payload."""
    metrics: dict[str, int] = {}
    target_keys = {
        "total-length",
        "scaffold-count",
        "scaffold-N50",
        "scaffold-L50",
        "scaffold-N90",
        "contig-count",
        "contig-N50",
    }
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        if parts[0] == "all" and parts[1] == "all" and parts[2] == "all" and parts[3] == "all":
            k = parts[4].strip()
            if k in target_keys:
                try:
                    metrics[k] = int(float(parts[5].strip()))
                except ValueError:
                    pass
    return metrics


def compute_n90_from_assembly_report(text: str) -> tuple[int, int]:
    """Compute exact (N90, seq_count) from an NCBI *_assembly_report.txt using 10*cum >= 9*total."""
    len_idx = 8
    role_idx = 1
    lengths: list[int] = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("#"):
            hdr = line.lstrip("#").strip()
            if "Sequence-Length" in hdr:
                cols = [c.strip() for c in hdr.split("\t")]
                if "Sequence-Length" in cols:
                    len_idx = cols.index("Sequence-Length")
                if "Sequence-Role" in cols:
                    role_idx = cols.index("Sequence-Role")
            continue
        parts = line.split("\t")
        if len(parts) <= len_idx:
            continue
        if len(parts) > role_idx and parts[role_idx].strip().lower() in {"alt-scaffold", "fix-patch", "novel-patch"}:
            continue
        val_str = parts[len_idx].strip()
        try:
            length = int(val_str)
        except ValueError:
            continue
        if length > 0:
            lengths.append(length)

    if not lengths:
        return 0, 0
    lengths.sort(reverse=True)
    total = sum(lengths)
    cum = 0
    for length in lengths:
        cum += length
        if 10 * cum >= 9 * total:
            return length, len(lengths)
    return lengths[-1], len(lengths)


class _NcbiSSLAdapter(HTTPAdapter):
    def init_poolmanager(self, *args, **kwargs):
        ctx = ssl.create_default_context()
        if hasattr(ssl, "OP_IGNORE_UNEXPECTED_EOF"):
            ctx.options |= ssl.OP_IGNORE_UNEXPECTED_EOF
        kwargs["ssl_context"] = ctx
        return super().init_poolmanager(*args, **kwargs)


def _get_session() -> requests.Session:
    sess = getattr(_thread_local, "session", None)
    if sess is None:
        sess = requests.Session()
        sess.mount("https://", _NcbiSSLAdapter())
        sess.headers.update({"User-Agent": "FOOD-SRA-Pipeline/2.0"})
        _thread_local.session = sess
    return sess


def _ftp_to_https_base(ftp_path: str) -> tuple[str, str]:
    base = ftp_path.strip().rstrip("/")
    if base.startswith("ftp://"):
        base = "https://" + base[len("ftp://") :]
    basename = base.split("/")[-1]
    return base, basename


def query_assembly_ftp(
    accession: str, ftp_path: str, timeout_sec: int = 12, retries: int = 2
) -> dict[str, object]:
    """Fetch assembly_stats.txt / assembly_report.txt and HEAD-check genomic GFF/GTF on NCBI FTP/HTTPS."""
    if is_missing(ftp_path) or "/" not in ftp_path:
        return {
            "accession": accession,
            "ftp_stats_ok": False,
            "scaffold_n90": 0,
            "scaffold_n50": 0,
            "scaffold_l50": 0,
            "scaffold_count": None,
            "contig_count": None,
            "has_gff": "",
            "has_gtf": "",
            "gff_http": 0,
            "gtf_http": 0,
            "n90_status": "unknown",
            "n90_source": "none",
        }

    base, basename = _ftp_to_https_base(ftp_path)
    sess = _get_session()

    stats_metrics: dict[str, int] = {}
    stats_ok = False
    stats_http = 0
    stats_url = f"{base}/{basename}_assembly_stats.txt"
    for _ in range(retries + 1):
        try:
            r = sess.get(stats_url, timeout=timeout_sec)
            stats_http = int(r.status_code)
            if r.status_code == 200 and r.text:
                parsed = parse_assembly_stats_text(r.text)
                if parsed:
                    stats_metrics = parsed
                    stats_ok = True
                    break
            if r.status_code == 404:
                break
        except Exception:
            pass

    n90_val = int(stats_metrics.get("scaffold-N90", 0))
    n90_source = "assembly_stats" if n90_val > 0 else "none"
    report_http = 0
    report_seq_count: int | None = None
    if n90_val <= 0:
        report_url = f"{base}/{basename}_assembly_report.txt"
        for _ in range(retries + 1):
            try:
                r = sess.get(report_url, timeout=timeout_sec)
                report_http = int(r.status_code)
                if r.status_code == 200 and r.text:
                    rep_n90, rep_cnt = compute_n90_from_assembly_report(r.text)
                    if rep_n90 > 0 and rep_cnt > 0:
                        n90_val = rep_n90
                        n90_source = "assembly_report"
                        report_seq_count = rep_cnt
                    break
                if r.status_code == 404:
                    break
            except Exception:
                pass

    if n90_val > 0:
        n90_status = "ok"
    elif stats_http in {200, 404} and report_http in {200, 404}:
        n90_status = "unavailable"
    else:
        n90_status = "unknown"

    def _head_exists(url: str) -> tuple[str, int]:
        last_code = 0
        for _ in range(retries + 1):
            try:
                r = sess.head(url, allow_redirects=True, timeout=timeout_sec)
                last_code = int(r.status_code)
                if r.status_code == 200:
                    return "Y", 200
                if r.status_code == 404:
                    return "N", 404
            except Exception:
                pass
        return "", last_code

    has_gff, gff_code = _head_exists(f"{base}/{basename}_genomic.gff.gz")
    has_gtf, gtf_code = _head_exists(f"{base}/{basename}_genomic.gtf.gz")

    return {
        "accession": accession,
        "ftp_stats_ok": stats_ok,
        "scaffold_n90": n90_val,
        "scaffold_n50": int(stats_metrics.get("scaffold-N50", 0)),
        "scaffold_l50": int(stats_metrics.get("scaffold-L50", 0)),
        "scaffold_count": stats_metrics.get("scaffold-count"),
        "contig_count": stats_metrics.get("contig-count") or report_seq_count,
        "has_gff": has_gff,
        "has_gtf": has_gtf,
        "gff_http": gff_code,
        "gtf_http": gtf_code,
        "n90_status": n90_status,
        "n90_source": n90_source,
    }


def _read_assembly_summary(fpath: Path) -> pd.DataFrame:
    """Read NCBI assembly_summary_*.txt safely without mid-line '#' comment truncation."""
    header_cols: list[str] | None = None
    data_start_line = 0
    with open(fpath, "r", encoding="utf-8", errors="replace") as fh:
        for idx, line in enumerate(fh):
            if line.startswith("#"):
                if "assembly_accession" in line and "taxid" in line:
                    header_cols = [c.strip() for c in line.lstrip("#").rstrip("\r\n").split("\t")]
                data_start_line = idx + 1
            else:
                break
    cols = header_cols if header_cols and len(header_cols) >= len(ASSEMBLY_SUMMARY_COLS) else ASSEMBLY_SUMMARY_COLS
    df = pd.read_csv(
        fpath,
        sep="\t",
        names=cols,
        skiprows=data_start_line,
        header=None,
        dtype=str,
        low_memory=False,
        quoting=csv.QUOTE_NONE,
        on_bad_lines="warn",
    )
    return df


def _pre_rank_pool(cands: list[AssemblyCandidate]) -> list[AssemblyCandidate]:
    """Pre-rank candidates deterministically by RefSeq, Chrom/Complete, summary annot, low contig, date."""
    return sorted(
        cands,
        key=lambda c: (
            1 if c.is_refseq else 0,
            1 if c.assembly_level in CHROM_LEVELS else 0,
            1 if c.summary_has_annot else 0,
            -(c.summary_contig_count if c.summary_contig_count is not None else 10**9),
            c.seq_rel_date,
            c.accession,
        ),
        reverse=True,
    )


class AssemblyIndex:
    """In-memory index over RefSeq + GenBank assembly summaries."""

    def __init__(self, ref_dir: Path, min_genome_size: int):
        frames = []
        for source, fname in (("refseq", "assembly_summary_refseq.txt"), ("genbank", "assembly_summary_genbank.txt")):
            fpath = ref_dir / fname
            if not fpath.exists():
                raise FileNotFoundError(f"Missing assembly summary: {fpath}")
            df = _read_assembly_summary(fpath)
            df["source"] = source
            frames.append(df)

        all_df = pd.concat(frames, ignore_index=True)
        all_df["genome_size"] = pd.to_numeric(all_df["genome_size"], errors="coerce").fillna(0).astype("int64")
        all_df["taxid"] = pd.to_numeric(all_df["taxid"], errors="coerce")
        all_df["species_taxid"] = pd.to_numeric(all_df["species_taxid"], errors="coerce")
        all_df["contig_count_num"] = pd.to_numeric(all_df["contig_count"], errors="coerce")

        # Core biological & quality prefilters
        all_df = all_df[
            (all_df["version_status"].fillna("").str.strip() == "latest")
            & (all_df["genome_rep"].fillna("").str.strip() == "Full")
            & (all_df["genome_size"] >= int(min_genome_size))
            & (~all_df["excluded_from_refseq"].fillna("").str.contains("contaminated", case=False, na=False))
            & all_df["taxid"].notna()
        ].copy()

        all_df["taxid"] = all_df["taxid"].astype(int)
        all_df["species_taxid"] = all_df["species_taxid"].fillna(all_df["taxid"]).astype(int)

        self.by_acc: dict[str, AssemblyCandidate] = {}
        self.by_taxid: dict[int, list[AssemblyCandidate]] = {}
        self.by_species_taxid: dict[int, list[AssemblyCandidate]] = {}
        self.by_genus_species: dict[str, list[AssemblyCandidate]] = {}
        self.by_genus: dict[str, list[AssemblyCandidate]] = {}

        for row in all_df.itertuples(index=False):
            acc = str(row.assembly_accession).strip()
            org = str(row.organism_name or "").strip()
            annot = str(row.annotation_name or "").strip()
            has_annot = annot != "" and annot.lower() != "na"
            contig_num = int(row.contig_count_num) if pd.notna(row.contig_count_num) else None

            cand = AssemblyCandidate(
                accession=acc,
                source=str(row.source),
                taxid=int(row.taxid),
                species_taxid=int(row.species_taxid),
                organism_name=org,
                assembly_level=str(row.assembly_level or "").strip(),
                genome_size=int(row.genome_size),
                seq_rel_date=str(row.seq_rel_date or "").strip(),
                ftp_path=str(row.ftp_path or "").strip(),
                summary_contig_count=contig_num,
                summary_has_annot=has_annot,
                contig_count=contig_num,
            )
            self.by_acc[acc] = cand
            self.by_taxid.setdefault(cand.taxid, []).append(cand)
            self.by_species_taxid.setdefault(cand.species_taxid, []).append(cand)

            words = org.split()
            if len(words) >= 2 and not _is_hybrid_or_unnamed(org):
                gs_key = f"{words[0]} {words[1]}".lower()
                self.by_genus_species.setdefault(gs_key, []).append(cand)
            if words and not _is_hybrid_or_unnamed(org):
                self.by_genus.setdefault(words[0].lower(), []).append(cand)

    def clone_cand(self, c: AssemblyCandidate, match_tier: str) -> AssemblyCandidate:
        return AssemblyCandidate(
            accession=c.accession,
            source=c.source,
            taxid=c.taxid,
            species_taxid=c.species_taxid,
            organism_name=c.organism_name,
            assembly_level=c.assembly_level,
            genome_size=c.genome_size,
            seq_rel_date=c.seq_rel_date,
            ftp_path=c.ftp_path,
            summary_contig_count=c.summary_contig_count,
            summary_has_annot=c.summary_has_annot,
            match_tier=match_tier,
            contig_count=c.summary_contig_count,
        )

    def get_same_species_tiers(
        self,
        taxid: int,
        scientific_name: str,
        species_name: str,
        taxdump_species_map: dict[int, int] | None = None,
    ) -> list[tuple[str, list[AssemblyCandidate]]]:
        """Same-species pools: exact-only for hybrids/sp., pooled TaxID tiers then Genus species for clean species."""
        seen_acc: set[str] = set()
        tiers: list[tuple[str, list[AssemblyCandidate]]] = []

        # Exact TaxID candidates (only tier allowed for hybrids & unnamed Genus sp.)
        t1: list[AssemblyCandidate] = []
        for c in self.by_taxid.get(taxid, []):
            if c.accession not in seen_acc:
                seen_acc.add(c.accession)
                t1.append(self.clone_cand(c, "exact_taxid"))

        # Disable species_taxid & Genus species expansion for hybrids / unnamed Genus sp.
        if _is_hybrid_or_unnamed(scientific_name):
            if t1:
                tiers.append(("exact_taxid", t1))
            return tiers

        # Authoritative species_taxid via TaxDump (fallback to summary species_taxid or taxid)
        sp_tx: int | None = taxdump_species_map.get(taxid) if taxdump_species_map else None
        if sp_tx is None and taxid in self.by_taxid:
            sp_tx = self.by_taxid[taxid][0].species_taxid
        if sp_tx is None:
            sp_tx = taxid

        t2: list[AssemblyCandidate] = []
        for c in self.by_species_taxid.get(sp_tx, []):
            if c.accession not in seen_acc:
                seen_acc.add(c.accession)
                t2.append(self.clone_cand(c, "species_taxid"))

        # Pool exact_taxid + species_taxid so RefSeq/annotated species assemblies beat unannotated subspecies drafts
        pooled_taxid = t1 + t2
        if pooled_taxid:
            tiers.append(("same_species_taxid", pooled_taxid))

        # Fallback: two-word Genus species (only for named clean binomials when TaxID pool lacks PASS)
        keys: list[str] = []
        for nm in (species_name, scientific_name):
            clean_nm = re.sub(r"^[a-z]__", "", str(nm or "").strip())
            if not clean_nm or _is_hybrid_or_unnamed(clean_nm):
                continue
            words = clean_nm.split()
            if len(words) >= 2:
                keys.append(f"{words[0]} {words[1]}".lower())
        t3: list[AssemblyCandidate] = []
        for k in dict.fromkeys(keys):
            for c in self.by_genus_species.get(k, []):
                if c.accession not in seen_acc:
                    seen_acc.add(c.accession)
                    t3.append(self.clone_cand(c, "genus_species"))
        if t3:
            tiers.append(("genus_species", t3))

        return tiers

    def get_congener_candidates(
        self, genus: str, scientific_name: str, exclude_accessions: set[str]
    ) -> list[AssemblyCandidate]:
        g_key = re.sub(r"^[a-z]__", "", str(genus or "").strip()).lower()
        if not g_key and scientific_name:
            clean_sci = re.sub(r"^[a-z]__", "", str(scientific_name).strip())
            parts = clean_sci.split()
            g_key = parts[0].lower() if parts else ""
        if not g_key:
            return []
        return [
            self.clone_cand(c, "congener")
            for c in self.by_genus.get(g_key, [])
            if c.accession not in exclude_accessions
        ]


def _merge_ftp_records(old_rec: dict[str, object] | None, new_rec: dict[str, object]) -> dict[str, object]:
    """Merge FTP query result non-destructively so transient errors never erase prior confirmed evidence."""
    if not old_rec:
        return new_rec
    merged = dict(new_rec)
    for col in ("has_gff", "has_gtf"):
        old_val = norm_yn(old_rec.get(col))
        new_val = norm_yn(new_rec.get(col))
        if not new_val and old_val in {"Y", "N"}:
            merged[col] = old_val
    old_n90 = int(old_rec.get("scaffold_n90") or 0)
    new_n90 = int(new_rec.get("scaffold_n90") or 0)
    if new_n90 <= 0 and old_n90 > 0:
        merged["scaffold_n90"] = old_n90
        merged["n90_status"] = old_rec.get("n90_status") or "ok"
        merged["n90_source"] = old_rec.get("n90_source") or "legacy_cache"
    return merged


def _enrich_candidates_ftp(
    candidates: list[AssemblyCandidate],
    ftp_cache: JsonlCache,
    cfg: PipelineConfig,
) -> None:
    """Concurrent FTP inspection with non-destructive JSONL caching."""
    to_query: dict[str, AssemblyCandidate] = {}
    for c in candidates:
        cached = ftp_cache.get(c.accession)
        if cached is None:
            to_query.setdefault(c.accession, c)
            continue
        cached_n90 = int(cached.get("scaffold_n90") or 0)
        cached_n90_status = cached.get("n90_status")
        n90_known = (cached_n90_status == "ok") or (cached_n90_status is None and cached_n90 > 0)
        n90_transient = cached_n90_status == "unknown"
        needs_n90_refresh = (
            not is_missing(c.ftp_path)
            and (
                n90_transient
                or (c.assembly_level not in CHROM_LEVELS and not n90_known and cached_n90_status != "unavailable")
            )
        )
        missing_annot_status = (
            not is_missing(c.ftp_path)
            and (norm_yn(cached.get("has_gff")) == "" or norm_yn(cached.get("has_gtf")) == "")
        )
        if needs_n90_refresh or missing_annot_status:
            to_query.setdefault(c.accession, c)

    if to_query:
        logging.info("Querying NCBI FTP stats & GFF/GTF for %d assemblies...", len(to_query))
        results: list[dict[str, object]] = []
        with ThreadPoolExecutor(max_workers=max(1, int(cfg.ref_select.ftp_workers))) as ex:
            futs = {
                ex.submit(
                    query_assembly_ftp,
                    acc,
                    cand.ftp_path,
                    cfg.ref_select.ftp_timeout_sec,
                    cfg.ref_select.ftp_retries,
                ): acc
                for acc, cand in to_query.items()
            }
            for fut in as_completed(futs):
                acc = futs[fut]
                res = fut.result()
                results.append(_merge_ftp_records(ftp_cache.get(acc), res))
        ftp_cache.put_many(results)

    for c in candidates:
        meta = ftp_cache.get(c.accession) or {}
        c.ftp_stats_ok = bool(meta.get("ftp_stats_ok", False))
        c.scaffold_n90 = int(meta.get("scaffold_n90") or 0)
        c.scaffold_n50 = int(meta.get("scaffold_n50") or 0)
        c.scaffold_l50 = int(meta.get("scaffold_l50") or 0)
        c.scaffold_count = meta.get("scaffold_count")
        ftp_contig = meta.get("contig_count")
        c.contig_count = int(ftp_contig) if ftp_contig is not None else c.summary_contig_count
        c.has_gff = norm_yn(meta.get("has_gff"))
        c.has_gtf = norm_yn(meta.get("has_gtf"))
        if "n90_status" in meta:
            c.n90_status = str(meta["n90_status"])
        elif c.scaffold_n90 > 0:
            c.n90_status = "ok"
        else:
            c.n90_status = "unknown"
        c.qc_pass = evaluate_qc_pass(c.assembly_level, c.scaffold_n90, cfg.ref_select.min_n90, c.n90_status)


def _evaluate_pool_in_batches(
    pool: list[AssemblyCandidate],
    batch_limit: int,
    ftp_cache: JsonlCache,
    cfg: PipelineConfig,
) -> list[AssemblyCandidate]:
    """Evaluate pre-ranked candidates in batches; continue scanning if first batch has no qc_pass."""
    if not pool:
        return []
    ordered = _pre_rank_pool(pool)
    step = max(1, int(batch_limit))
    evaluated: list[AssemblyCandidate] = []
    for i in range(0, len(ordered), step):
        batch = ordered[i : i + step]
        _enrich_candidates_ftp(batch, ftp_cache, cfg)
        evaluated.extend(batch)
        if any(c.qc_pass for c in batch):
            break
    return evaluated


def _select_pinned_existing_ref(
    taxid: int,
    er: dict,
    scientific_name: str,
    genus: str,
    index: AssemblyIndex,
    ftp_cache: JsonlCache,
    cfg: PipelineConfig,
) -> dict[str, object] | None:
    """Resolve a pinned existing Atlas reference without swapping production coordinates."""
    asm = str(er.get("Assembly") or "").strip()
    if is_missing(asm):
        return None
    is_valid_acc = bool(NCBI_ACC_RE.match(asm))
    summary_hit = index.by_acc.get(asm) if is_valid_acc else None

    if summary_hit is not None:
        c = index.clone_cand(summary_hit, "reuse_existing")
        _enrich_candidates_ftp([c], ftp_cache, cfg)
        has_gff = c.has_gff if c.has_gff in {"Y", "N"} else norm_yn(er.get("HasGFF"))
        has_gtf = c.has_gtf if c.has_gtf in {"Y", "N"} else norm_yn(er.get("HasGTF"))
        legacy_gs = er.get("GenomeSize")
        gs_note = (
            f"; synced GenomeSize {legacy_gs}->{summary_hit.genome_size}"
            if legacy_gs and int(legacy_gs) != int(summary_hit.genome_size)
            else ""
        )
        if c.qc_pass:
            decision = "REUSE_VERIFIED"
            status = "PASS"
        else:
            decision = "REUSE_PINNED_LEGACY"
            status = "PASS_PINNED"
        return {
            "TaxID": taxid,
            "Sample_ScientificName": scientific_name,
            "Sample_Genus": genus,
            "Ref_Decision": decision,
            "Ref_QC_Status": status,
            "Ref_Match_Level": "reuse_existing",
            "RefSeq": summary_hit.refseq_flag,
            "Assembly": asm,
            "Assembly_level": summary_hit.assembly_level,
            "HasGFF": has_gff,
            "HasGTF": has_gtf,
            "GenomeSize": int(summary_hit.genome_size),
            "Scaffold_N90": c.scaffold_n90 if c.n90_status == "ok" else "",
            "Contig_Count": c.contig_count if c.contig_count is not None else "",
            "Ref_Source_TaxID": summary_hit.taxid,
            "Ref_Source_Species": summary_hit.organism_name,
            "FTP_path": summary_hit.ftp_path,
            "Note": f"Pinned production ref ({er.get('SourceTier', 'existing')}){gs_note}",
        }

    legacy_gs = int(er.get("GenomeSize") or 0)
    if is_valid_acc and legacy_gs >= int(cfg.ref_select.min_genome_size):
        latest_hits = _pre_rank_pool(index.by_taxid.get(taxid, []))
        latest_note = f"; current latest available={latest_hits[0].accession}" if latest_hits else ""
        return {
            "TaxID": taxid,
            "Sample_ScientificName": scientific_name,
            "Sample_Genus": genus,
            "Ref_Decision": "REUSE_PINNED_SUPERSEDED",
            "Ref_QC_Status": "PASS_PINNED",
            "Ref_Match_Level": "reuse_existing",
            "RefSeq": "Y" if asm.startswith("GCF_") else "N",
            "Assembly": asm,
            "Assembly_level": er.get("Assembly_level") or "",
            "HasGFF": norm_yn(er.get("HasGFF")),
            "HasGTF": norm_yn(er.get("HasGTF")),
            "GenomeSize": legacy_gs,
            "Scaffold_N90": "",
            "Contig_Count": "",
            "Ref_Source_TaxID": taxid,
            "Ref_Source_Species": scientific_name,
            "FTP_path": "",
            "Note": f"Pinned production ref not in current latest summary ({er.get('SourceTier', 'existing')}){latest_note}",
        }

    if (not is_valid_acc) and cfg.ref_select.allow_custom_pinned_refs and legacy_gs >= int(cfg.ref_select.min_genome_size):
        return {
            "TaxID": taxid,
            "Sample_ScientificName": scientific_name,
            "Sample_Genus": genus,
            "Ref_Decision": "REUSE_PINNED_CUSTOM",
            "Ref_QC_Status": "PASS_PINNED",
            "Ref_Match_Level": "reuse_custom",
            "RefSeq": "N",
            "Assembly": asm,
            "Assembly_level": er.get("Assembly_level") or "",
            "HasGFF": norm_yn(er.get("HasGFF")),
            "HasGTF": norm_yn(er.get("HasGTF")),
            "GenomeSize": legacy_gs,
            "Scaffold_N90": "",
            "Contig_Count": "",
            "Ref_Source_TaxID": taxid,
            "Ref_Source_Species": scientific_name,
            "FTP_path": "",
            "Note": f"Pinned custom non-NCBI production ref ({er.get('SourceTier', 'existing')})",
        }

    logging.warning(
        "Invalid or undersized existing ref for TaxID %d (%r, size=%s); falling back to automated selection.",
        taxid,
        asm,
        er.get("GenomeSize"),
    )
    return None


def select_reference_for_taxon(
    taxid: int,
    scientific_name: str,
    species_name: str,
    genus: str,
    index: AssemblyIndex,
    existing_refs: dict[int, dict],
    ftp_cache: JsonlCache,
    cfg: PipelineConfig,
    taxdump_species_map: dict[int, int] | None = None,
) -> dict[str, object]:
    """Select pinned production reference or optimal QC-verified reference for a single TaxID."""
    # 1. Production reference pinning (never swap already-analysed species off its production coords)
    if cfg.ref_select.reuse_existing and taxid in existing_refs:
        pinned = _select_pinned_existing_ref(
            taxid, existing_refs[taxid], scientific_name, genus, index, ftp_cache, cfg
        )
        if pinned is not None:
            return pinned

    # 2. Strict sequential 3-tier same-species matching (earlier tier PASS cannot be overridden by lower tiers)
    tiers = index.get_same_species_tiers(taxid, scientific_name, species_name, taxdump_species_map)
    all_same_raw = [c for _, cands in tiers for c in cands]
    evaluated_same: list[AssemblyCandidate] = []
    best_pass_same: AssemblyCandidate | None = None

    for tier_name, tier_cands in tiers:
        eval_batch = _evaluate_pool_in_batches(
            tier_cands, cfg.ref_select.max_ftp_candidates_per_taxid, ftp_cache, cfg
        )
        evaluated_same.extend(eval_batch)
        passing = [c for c in eval_batch if c.qc_pass]
        if passing:
            best_pass_same = max(passing, key=candidate_rank_key)
            return {
                "TaxID": taxid,
                "Sample_ScientificName": scientific_name,
                "Sample_Genus": genus,
                "Ref_Decision": "SAME_SPECIES_PASS",
                "Ref_QC_Status": "PASS",
                "Ref_Match_Level": best_pass_same.match_tier or tier_name,
                "RefSeq": best_pass_same.refseq_flag,
                "Assembly": best_pass_same.accession,
                "Assembly_level": best_pass_same.assembly_level,
                "HasGFF": best_pass_same.has_gff,
                "HasGTF": best_pass_same.has_gtf,
                "GenomeSize": best_pass_same.genome_size,
                "Scaffold_N90": best_pass_same.scaffold_n90 if best_pass_same.n90_status == "ok" else "",
                "Contig_Count": best_pass_same.contig_count if best_pass_same.contig_count is not None else "",
                "Ref_Source_TaxID": best_pass_same.taxid,
                "Ref_Source_Species": best_pass_same.organism_name,
                "FTP_path": best_pass_same.ftp_path,
                "Note": f"Same-species PASS via {best_pass_same.match_tier or tier_name} (tier_pool={len(tier_cands)}, checked={len(eval_batch)})",
            }

    best_same = max(evaluated_same, key=candidate_rank_key) if evaluated_same else None

    # 3. Congener fallback (only when NO same-species tier produced a PASS reference)
    cong_raw: list[AssemblyCandidate] = []
    evaluated_cong: list[AssemblyCandidate] = []
    if cfg.ref_select.allow_congener_fallback:
        same_accs = {c.accession for c in all_same_raw}
        cong_raw = index.get_congener_candidates(genus, scientific_name, same_accs)
        evaluated_cong = _evaluate_pool_in_batches(
            cong_raw, cfg.ref_select.max_ftp_candidates_per_genus, ftp_cache, cfg
        )
        passing_cong = [c for c in evaluated_cong if c.qc_pass]
        if passing_cong:
            best_cong = max(passing_cong, key=candidate_rank_key)
            same_note = (
                f"upgraded from low-qual {best_same.accession} (N90={best_same.scaffold_n90}, status={best_same.n90_status})"
                if best_same is not None
                else "no same-species ref"
            )
            return {
                "TaxID": taxid,
                "Sample_ScientificName": scientific_name,
                "Sample_Genus": genus,
                "Ref_Decision": "CONGENER_PASS",
                "Ref_QC_Status": "PASS",
                "Ref_Match_Level": "congener",
                "RefSeq": best_cong.refseq_flag,
                "Assembly": best_cong.accession,
                "Assembly_level": best_cong.assembly_level,
                "HasGFF": best_cong.has_gff,
                "HasGTF": best_cong.has_gtf,
                "GenomeSize": best_cong.genome_size,
                "Scaffold_N90": best_cong.scaffold_n90 if best_cong.n90_status == "ok" else "",
                "Contig_Count": best_cong.contig_count if best_cong.contig_count is not None else "",
                "Ref_Source_TaxID": best_cong.taxid,
                "Ref_Source_Species": best_cong.organism_name,
                "FTP_path": best_cong.ftp_path,
                "Note": f"Congener fallback from {best_cong.organism_name} ({same_note})",
            }

    # 4. Low quality / unresolved N90 or No reference
    n_unknown_same = sum(1 for c in evaluated_same if c.n90_status != "ok" and c.assembly_level not in CHROM_LEVELS)
    n_unknown_cong = sum(1 for c in evaluated_cong if c.n90_status != "ok" and c.assembly_level not in CHROM_LEVELS)
    if best_same is not None:
        return {
            "TaxID": taxid,
            "Sample_ScientificName": scientific_name,
            "Sample_Genus": genus,
            "Ref_Decision": "SAME_SPECIES_LOW_QUAL",
            "Ref_QC_Status": "LOW_QUAL",
            "Ref_Match_Level": best_same.match_tier,
            "RefSeq": best_same.refseq_flag,
            "Assembly": best_same.accession,
            "Assembly_level": best_same.assembly_level,
            "HasGFF": best_same.has_gff,
            "HasGTF": best_same.has_gtf,
            "GenomeSize": best_same.genome_size,
            "Scaffold_N90": best_same.scaffold_n90 if best_same.n90_status == "ok" else "",
            "Contig_Count": best_same.contig_count if best_same.contig_count is not None else "",
            "Ref_Source_TaxID": best_same.taxid,
            "Ref_Source_Species": best_same.organism_name,
            "FTP_path": best_same.ftp_path,
            "Note": (
                f"Best same-species candidate failed N90>={cfg.ref_select.min_n90} "
                f"(N90={best_same.scaffold_n90}, n90_status={best_same.n90_status}, "
                f"unresolved_same={n_unknown_same}, unresolved_cong={n_unknown_cong})"
            ),
        }

    return {
        "TaxID": taxid,
        "Sample_ScientificName": scientific_name,
        "Sample_Genus": genus,
        "Ref_Decision": "NO_REF",
        "Ref_QC_Status": "NO_REF",
        "Ref_Match_Level": "none",
        "RefSeq": "",
        "Assembly": "",
        "Assembly_level": "",
        "HasGFF": "",
        "HasGTF": "",
        "GenomeSize": "",
        "Scaffold_N90": "",
        "Contig_Count": "",
        "Ref_Source_TaxID": "",
        "Ref_Source_Species": "",
        "FTP_path": "",
        "Note": (
            f"No passing assembly found (same_pool={len(all_same_raw)}, "
            f"congener_pool={len(cong_raw)}, unresolved_cong={n_unknown_cong})"
        ),
    }


def run_ref_select(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Assign QC-verified or pinned reference genomes by TaxID and compute decimal Depth."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "03_biosample_integrated.tsv"
    out_tsv = out_dir / "04_biosample_with_ref.tsv"
    audit_tsv = out_dir / "04_ref_selection_audit.tsv"
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 3 output: {in_tsv}")

    ref_dir = Path(cfg.paths.ref_dir)
    in_files = [
        in_tsv,
        ref_dir / "assembly_summary_refseq.txt",
        ref_dir / "assembly_summary_genbank.txt",
    ]
    if cfg.paths.existing_refs_file:
        in_files.append(Path(cfg.paths.existing_refs_file))

    fp = config_fingerprint(cfg, ("paths", "ref_select"))
    if not overwrite and is_stage_fresh(out_dir, "ref_select", fp, in_files, [out_tsv, audit_tsv]):
        logging.info("[Stage 4: ref_select] Reusing existing verified %s", out_tsv)
        return out_tsv

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("ref_select")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    ref_cols_to_merge = [
        "TaxID",
        "Ref_Decision",
        "Ref_QC_Status",
        "Ref_Match_Level",
        "RefSeq",
        "Assembly",
        "Assembly_level",
        "HasGFF",
        "HasGTF",
        "GenomeSize",
        "Scaffold_N90",
        "Contig_Count",
        "Ref_Source_TaxID",
        "Ref_Source_Species",
        "FTP_path",
        "Note",
    ]

    if df.empty:
        audit_df = pd.DataFrame(
            columns=["TaxID", "Sample_ScientificName", "Sample_Genus", *[c for c in ref_cols_to_merge if c != "TaxID"]]
        )
        df_out = df.copy()
        for col in [c for c in ref_cols_to_merge if c != "TaxID"] + ["Depth"]:
            df_out[col] = pd.Series(dtype=str)
        tracker.add("ref_select", "reference_qc_annotation", "biosamples", 0, 0, dropped_count=0, note="empty input")
        atomic_write_tsv(audit_df, audit_tsv)
        atomic_write_tsv(df_out, out_tsv)
        tracker.save()
        write_stage_manifest(out_dir, "ref_select", fp, in_files, [out_tsv, audit_tsv])
        return out_tsv

    df["TaxID_num"] = pd.to_numeric(df["TaxID"], errors="coerce").fillna(0).astype(int)
    df["TaxID"] = df["TaxID_num"]
    df = df.drop(columns=["TaxID_num"])

    index = AssemblyIndex(ref_dir, min_genome_size=cfg.ref_select.min_genome_size)
    logging.info(
        "Loaded AssemblyIndex: %d valid assemblies (%d taxids, %d genera)",
        len(index.by_acc),
        len(index.by_taxid),
        len(index.by_genus),
    )
    taxdump_species_map = load_taxdump_species_map(cfg.paths.taxonkit_db)
    existing_refs = load_existing_refs(cfg.paths.existing_refs_file) if cfg.ref_select.reuse_existing else {}
    ftp_cache = JsonlCache(out_dir / "cache" / "assembly_ftp_cache.jsonl", key_field="accession")

    tax_meta = (
        df[["TaxID", "ScientificName", "Species", "Genus"]]
        .fillna("")
        .drop_duplicates(subset=["TaxID"], keep="first")
    )
    audit_rows: list[dict[str, object]] = []
    for i, row in enumerate(tax_meta.itertuples(index=False), start=1):
        if i % 50 == 0 or i == 1:
            logging.info("Selecting reference for TaxID %d/%d (taxid=%s)...", i, len(tax_meta), row.TaxID)
        audit_rows.append(
            select_reference_for_taxon(
                taxid=int(row.TaxID),
                scientific_name=str(row.ScientificName),
                species_name=str(row.Species),
                genus=str(row.Genus),
                index=index,
                existing_refs=existing_refs,
                ftp_cache=ftp_cache,
                cfg=cfg,
                taxdump_species_map=taxdump_species_map,
            )
        )

    audit_df = pd.DataFrame(audit_rows)
    df_out = df.merge(audit_df[ref_cols_to_merge], on="TaxID", how="left")

    # Enforce strict RefSeq / HasGFF / HasGTF domain (Y / N / "")
    for yn_col in ("RefSeq", "HasGFF", "HasGTF"):
        df_out[yn_col] = df_out[yn_col].map(norm_yn)
        bad = set(df_out[yn_col].unique()) - {"Y", "N", ""}
        if bad:
            raise ValueError(f"Unexpected values in {yn_col}: {bad}")

    # Compute display decimal Depth = round(Total_Bases / GenomeSize, 2)
    gs_num = pd.to_numeric(df_out["GenomeSize"], errors="coerce")
    df_out["Depth"] = pd.NA
    valid_mask = gs_num.notna() & (gs_num > 0)
    df_out.loc[valid_mask, "Depth"] = (
        df_out.loc[valid_mask, "Total_Bases"].astype(float) / gs_num.loc[valid_mask].astype(float)
    ).round(2)

    n_total = len(df_out)
    n_pass = int((df_out["Ref_QC_Status"] == "PASS").sum())
    n_pinned = int((df_out["Ref_QC_Status"] == "PASS_PINNED").sum())
    n_low = int((df_out["Ref_QC_Status"] == "LOW_QUAL").sum())
    n_noref = int((df_out["Ref_QC_Status"] == "NO_REF").sum())

    # Stage 4 annotates references; Stage 5 performs the single authoritative drop of LOW_QUAL + NO_REF
    tracker.add(
        "ref_select",
        "reference_qc_annotation",
        "biosamples",
        n_total,
        n_total,
        dropped_count=0,
        note=(
            f"PASS={n_pass}, PASS_PINNED={n_pinned}, LOW_QUAL={n_low}, NO_REF={n_noref}; "
            f"SAME={int((df_out['Ref_Decision']=='SAME_SPECIES_PASS').sum())}, "
            f"CONGENER={int((df_out['Ref_Decision']=='CONGENER_PASS').sum())}, "
            f"REUSE_VERIFIED={int((df_out['Ref_Decision']=='REUSE_VERIFIED').sum())}"
        ),
    )

    atomic_write_tsv(audit_df, audit_tsv)
    atomic_write_tsv(df_out, out_tsv)
    tracker.save()
    write_stage_manifest(out_dir, "ref_select", fp, in_files, [out_tsv, audit_tsv])
    logging.info(
        "[Stage 4: ref_select] Done. PASS=%d, PASS_PINNED=%d, LOW_QUAL=%d, NO_REF=%d",
        n_pass,
        n_pinned,
        n_low,
        n_noref,
    )
    return out_tsv
