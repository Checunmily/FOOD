"""Stage 4: Reference genome QC selection, congener fallback, FTP annotation check, and Depth calculation."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, asdict
import logging
from pathlib import Path
import re
import ssl
import threading
import pandas as pd
import requests
from requests.adapters import HTTPAdapter

from .config import PipelineConfig
from .io_utils import (
    FunnelTracker,
    JsonlCache,
    atomic_write_tsv,
    is_missing,
    load_existing_refs,
    norm_yn,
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
_thread_local = threading.local()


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
    match_tier: str = ""  # exact_taxid | species_taxid | genus_species | congener
    scaffold_n90: int = 0
    scaffold_n50: int = 0
    scaffold_l50: int = 0
    scaffold_count: int | None = None
    contig_count: int | None = None
    has_gff: str = "N"
    has_gtf: str = "N"
    ftp_stats_ok: bool = False
    qc_pass: bool = False

    @property
    def is_refseq(self) -> bool:
        return self.accession.startswith("GCF_") or self.source == "refseq"

    @property
    def refseq_flag(self) -> str:
        return "Y" if self.is_refseq else "N"


def evaluate_qc_pass(assembly_level: str, scaffold_n90: int, min_n90: int) -> bool:
    if assembly_level in CHROM_LEVELS:
        return True
    return int(scaffold_n90 or 0) >= int(min_n90)


def candidate_rank_key(c: AssemblyCandidate) -> tuple:
    """Rank assemblies: QC pass > RefSeq > Chrom/Complete > Has GFF/GTF > N90 desc > contig asc > newest."""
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
        int(c.scaffold_n90 or 0),
        -int(eff_contig),
        str(c.seq_rel_date or ""),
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
    """Compute (N90, seq_count) from an NCBI *_assembly_report.txt payload."""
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
    target = 0.90 * sum(lengths)
    cum = 0
    for length in lengths:
        cum += length
        if cum >= target:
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
    """Fetch assembly_stats.txt and HEAD-check genomic GFF/GTF on NCBI FTP/HTTPS."""
    if is_missing(ftp_path) or "/" not in ftp_path:
        return {
            "accession": accession,
            "ftp_stats_ok": False,
            "scaffold_n90": 0,
            "scaffold_n50": 0,
            "scaffold_l50": 0,
            "scaffold_count": None,
            "contig_count": None,
            "has_gff": "N",
            "has_gtf": "N",
            "n90_source": "none",
        }

    base, basename = _ftp_to_https_base(ftp_path)
    sess = _get_session()

    stats_metrics: dict[str, int] = {}
    stats_ok = False
    stats_url = f"{base}/{basename}_assembly_stats.txt"
    for attempt in range(retries + 1):
        try:
            r = sess.get(stats_url, timeout=timeout_sec)
            if r.status_code == 200 and r.text:
                stats_metrics = parse_assembly_stats_text(r.text)
                stats_ok = True
                break
            if r.status_code == 404:
                break
        except Exception:
            pass

    n90_val = int(stats_metrics.get("scaffold-N90", 0))
    n90_source = "assembly_stats" if n90_val > 0 else "none"
    report_seq_count: int | None = None
    if n90_val <= 0:
        report_url = f"{base}/{basename}_assembly_report.txt"
        for attempt in range(retries + 1):
            try:
                r = sess.get(report_url, timeout=timeout_sec)
                if r.status_code == 200 and r.text:
                    rep_n90, rep_cnt = compute_n90_from_assembly_report(r.text)
                    if rep_n90 > 0:
                        n90_val = rep_n90
                        n90_source = "assembly_report"
                        report_seq_count = rep_cnt
                    break
                if r.status_code == 404:
                    break
            except Exception:
                pass

    def _head_exists(url: str) -> str:
        for _ in range(retries + 1):
            try:
                r = sess.head(url, allow_redirects=True, timeout=timeout_sec)
                if r.status_code == 200:
                    return "Y"
                if r.status_code == 404:
                    return "N"
            except Exception:
                pass
        return "N"

    has_gff = _head_exists(f"{base}/{basename}_genomic.gff.gz")
    has_gtf = _head_exists(f"{base}/{basename}_genomic.gtf.gz")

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
        "n90_source": n90_source,
    }


def _shortlist_candidates(cands: list[AssemblyCandidate], max_n: int) -> list[AssemblyCandidate]:
    """Prune oversized candidate pools before FTP calls while preserving top RefSeq/GenBank/low-contig."""
    if len(cands) <= max_n:
        return cands

    def pre_key(c: AssemblyCandidate) -> tuple:
        return (
            1 if c.is_refseq else 0,
            1 if c.assembly_level in CHROM_LEVELS else 0,
            1 if c.summary_has_annot else 0,
            -(c.summary_contig_count if c.summary_contig_count is not None else 10**9),
            c.seq_rel_date,
        )

    ordered = sorted(cands, key=pre_key, reverse=True)
    chrom_refseq = [c for c in ordered if c.is_refseq and c.assembly_level in CHROM_LEVELS]
    chrom_gb = [c for c in ordered if (not c.is_refseq) and c.assembly_level in CHROM_LEVELS]
    non_chrom = sorted(
        [c for c in ordered if c.assembly_level not in CHROM_LEVELS],
        key=lambda c: (
            1 if c.is_refseq else 0,
            1 if c.summary_has_annot else 0,
            -(c.summary_contig_count if c.summary_contig_count is not None else 10**9),
            c.seq_rel_date,
        ),
        reverse=True,
    )

    picked: list[AssemblyCandidate] = []
    seen: set[str] = set()
    for pool, cap in ((chrom_refseq, max(6, max_n // 2)), (chrom_gb, max(6, max_n // 3)), (non_chrom, max_n)):
        cnt = 0
        for c in pool:
            if c.accession in seen:
                continue
            picked.append(c)
            seen.add(c.accession)
            cnt += 1
            if len(picked) >= max_n or cnt >= cap:
                break
        if len(picked) >= max_n:
            break
    return picked[:max_n]


class AssemblyIndex:
    """In-memory index over RefSeq + GenBank assembly summaries."""

    def __init__(self, ref_dir: Path, min_genome_size: int):
        frames = []
        for source, fname in (("refseq", "assembly_summary_refseq.txt"), ("genbank", "assembly_summary_genbank.txt")):
            fpath = ref_dir / fname
            if not fpath.exists():
                raise FileNotFoundError(f"Missing assembly summary: {fpath}")
            df = pd.read_csv(
                fpath,
                sep="\t",
                comment="#",
                names=ASSEMBLY_SUMMARY_COLS,
                header=None,
                dtype=str,
                low_memory=False,
                on_bad_lines="warn",
            )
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
            )
            self.by_acc[acc] = cand
            self.by_taxid.setdefault(cand.taxid, []).append(cand)
            self.by_species_taxid.setdefault(cand.species_taxid, []).append(cand)
            words = org.split()
            if len(words) >= 2:
                gs = f"{words[0]} {words[1]}".lower()
                self.by_genus_species.setdefault(gs, []).append(cand)
            if len(words) >= 1 and words[0]:
                self.by_genus.setdefault(words[0].lower(), []).append(cand)

        logging.info(
            "Loaded AssemblyIndex: %d valid assemblies (%d taxids, %d genera)",
            len(self.by_acc),
            len(self.by_taxid),
            len(self.by_genus),
        )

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

    def get_same_species_candidates(
        self, taxid: int, scientific_name: str, species_name: str
    ) -> list[AssemblyCandidate]:
        """3-tier same-species matching: exact TaxID -> species_taxid -> Genus species."""
        picked: dict[str, AssemblyCandidate] = {}

        # Tier 1: exact taxid
        for c in self.by_taxid.get(taxid, []):
            picked.setdefault(c.accession, self.clone_cand(c, "exact_taxid"))

        # Tier 2: species_taxid (matches both ways when sample is subspecies whose species exists)
        for c in self.by_species_taxid.get(taxid, []):
            picked.setdefault(c.accession, self.clone_cand(c, "species_taxid"))
        if taxid in self.by_taxid:
            sp_tx = self.by_taxid[taxid][0].species_taxid
            for c in self.by_species_taxid.get(sp_tx, []):
                picked.setdefault(c.accession, self.clone_cand(c, "species_taxid"))

        # Tier 3: Genus species (from TaxonKit Species or ScientificName first two words)
        keys: list[str] = []
        for nm in (species_name, scientific_name):
            clean_nm = re.sub(r"^[a-z]__", "", str(nm or "").strip())
            words = clean_nm.split()
            if len(words) >= 2:
                keys.append(f"{words[0]} {words[1]}".lower())
        for k in dict.fromkeys(keys):
            for c in self.by_genus_species.get(k, []):
                picked.setdefault(c.accession, self.clone_cand(c, "genus_species"))

        return list(picked.values())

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


def _enrich_candidates_ftp(
    candidates: list[AssemblyCandidate],
    ftp_cache: JsonlCache,
    cfg: PipelineConfig,
) -> None:
    """Concurrent FTP inspection with JSONL caching for unique accessions."""
    to_query: dict[str, AssemblyCandidate] = {}
    for c in candidates:
        cached = ftp_cache.get(c.accession)
        needs_n90_refresh = (
            cached is not None
            and c.assembly_level not in CHROM_LEVELS
            and int(cached.get("scaffold_n90") or 0) == 0
            and "n90_source" not in cached
        )
        if cached is None or needs_n90_refresh:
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
                results.append(fut.result())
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
        c.has_gff = norm_yn(meta.get("has_gff")) or "N"
        c.has_gtf = norm_yn(meta.get("has_gtf")) or "N"
        c.qc_pass = evaluate_qc_pass(c.assembly_level, c.scaffold_n90, cfg.ref_select.min_n90)


def select_reference_for_taxon(
    taxid: int,
    scientific_name: str,
    species_name: str,
    genus: str,
    index: AssemblyIndex,
    existing_refs: dict[int, dict],
    ftp_cache: JsonlCache,
    cfg: PipelineConfig,
) -> dict[str, object]:
    """Select optimal verified reference assembly for a single TaxID."""
    # 1. Reuse existing Tier1-6 reference
    if cfg.ref_select.reuse_existing and taxid in existing_refs:
        er = existing_refs[taxid]
        asm = str(er["Assembly"]).strip()
        summary_hit = index.by_acc.get(asm)
        genome_size = er.get("GenomeSize") or (summary_hit.genome_size if summary_hit else None)
        asm_level = er.get("Assembly_level") or (summary_hit.assembly_level if summary_hit else "")
        has_gff = norm_yn(er.get("HasGFF"))
        has_gtf = norm_yn(er.get("HasGTF"))
        refseq_flag = norm_yn(er.get("RefSeq")) or ("Y" if asm.startswith("GCF_") else "N")

        n90_val = 0
        contig_val = summary_hit.summary_contig_count if summary_hit else None
        if cfg.ref_select.verify_reuse_via_ftp_if_missing and (not has_gff or not has_gtf or not genome_size) and summary_hit:
            c = index.clone_cand(summary_hit, "reuse_existing")
            _enrich_candidates_ftp([c], ftp_cache, cfg)
            has_gff = has_gff or c.has_gff
            has_gtf = has_gtf or c.has_gtf
            n90_val = c.scaffold_n90
            contig_val = c.contig_count

        return {
            "TaxID": taxid,
            "Sample_ScientificName": scientific_name,
            "Sample_Genus": genus,
            "Ref_Decision": "REUSE",
            "Ref_QC_Status": "PASS",
            "Ref_Match_Level": "reuse_existing",
            "RefSeq": refseq_flag,
            "Assembly": asm,
            "Assembly_level": asm_level,
            "HasGFF": has_gff or "N",
            "HasGTF": has_gtf or "N",
            "GenomeSize": int(genome_size) if genome_size else "",
            "Scaffold_N90": n90_val,
            "Contig_Count": contig_val if contig_val is not None else "",
            "Ref_Source_TaxID": taxid,
            "Ref_Source_Species": summary_hit.organism_name if summary_hit else scientific_name,
            "FTP_path": summary_hit.ftp_path if summary_hit else "",
            "Note": f"Reused existing reference ({er.get('SourceTier', 'existing')})",
        }

    # 2. Same-species 3-tier matching + FTP completeness/annotation check
    same_raw = index.get_same_species_candidates(taxid, scientific_name, species_name)
    same_short = _shortlist_candidates(same_raw, cfg.ref_select.max_ftp_candidates_per_taxid)
    _enrich_candidates_ftp(same_short, ftp_cache, cfg)
    best_same = max(same_short, key=candidate_rank_key) if same_short else None

    if best_same is not None and best_same.qc_pass:
        return {
            "TaxID": taxid,
            "Sample_ScientificName": scientific_name,
            "Sample_Genus": genus,
            "Ref_Decision": "SAME_SPECIES_PASS",
            "Ref_QC_Status": "PASS",
            "Ref_Match_Level": best_same.match_tier,
            "RefSeq": best_same.refseq_flag,
            "Assembly": best_same.accession,
            "Assembly_level": best_same.assembly_level,
            "HasGFF": best_same.has_gff,
            "HasGTF": best_same.has_gtf,
            "GenomeSize": best_same.genome_size,
            "Scaffold_N90": best_same.scaffold_n90,
            "Contig_Count": best_same.contig_count if best_same.contig_count is not None else "",
            "Ref_Source_TaxID": best_same.taxid,
            "Ref_Source_Species": best_same.organism_name,
            "FTP_path": best_same.ftp_path,
            "Note": f"Same-species PASS via {best_same.match_tier} (candidates={len(same_short)})",
        }

    # 3. Congener fallback (only if same-species failed QC or had no candidate)
    if cfg.ref_select.allow_congener_fallback:
        same_accs = {c.accession for c in same_raw}
        cong_raw = index.get_congener_candidates(genus, scientific_name, same_accs)
        cong_short = _shortlist_candidates(cong_raw, cfg.ref_select.max_ftp_candidates_per_genus)
        _enrich_candidates_ftp(cong_short, ftp_cache, cfg)
        best_cong = max(cong_short, key=candidate_rank_key) if cong_short else None

        if best_cong is not None and best_cong.qc_pass and (
            best_same is None or candidate_rank_key(best_cong) > candidate_rank_key(best_same)
        ):
            same_note = (
                f"upgraded from low-qual {best_same.accession} (N90={best_same.scaffold_n90})"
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
                "Scaffold_N90": best_cong.scaffold_n90,
                "Contig_Count": best_cong.contig_count if best_cong.contig_count is not None else "",
                "Ref_Source_TaxID": best_cong.taxid,
                "Ref_Source_Species": best_cong.organism_name,
                "FTP_path": best_cong.ftp_path,
                "Note": f"Congener fallback from {best_cong.organism_name} ({same_note})",
            }

    # 4. Low quality or No reference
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
            "Scaffold_N90": best_same.scaffold_n90,
            "Contig_Count": best_same.contig_count if best_same.contig_count is not None else "",
            "Ref_Source_TaxID": best_same.taxid,
            "Ref_Source_Species": best_same.organism_name,
            "FTP_path": best_same.ftp_path,
            "Note": f"Best candidate failed N90>={cfg.ref_select.min_n90} (N90={best_same.scaffold_n90})",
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
        "Note": "No assembly >= min_genome_size found at species or genus level",
    }


def run_ref_select(cfg: PipelineConfig, overwrite: bool = False) -> Path:
    """Assign QC-verified reference genomes by TaxID and compute decimal Depth."""
    out_dir = Path(cfg.paths.output_dir)
    in_tsv = out_dir / "03_biosample_integrated.tsv"
    out_tsv = out_dir / "04_biosample_with_ref.tsv"
    audit_tsv = out_dir / "04_ref_selection_audit.tsv"

    if out_tsv.exists() and audit_tsv.exists() and not overwrite:
        logging.info("[Stage 4: ref_select] Reusing existing %s", out_tsv)
        return out_tsv
    if not in_tsv.exists():
        raise FileNotFoundError(f"Missing Stage 3 output: {in_tsv}")

    tracker = FunnelTracker(out_dir)
    tracker.reset_stage("ref_select")

    df = pd.read_csv(in_tsv, sep="\t", dtype=str, low_memory=False)
    df["TaxID"] = pd.to_numeric(df["TaxID"], errors="coerce").fillna(0).astype(int)
    df["Total_Bases"] = pd.to_numeric(df["Total_Bases"], errors="coerce").fillna(0).astype("int64")

    existing_refs = load_existing_refs(cfg.paths.existing_refs_file)
    index = AssemblyIndex(Path(cfg.paths.ref_dir), cfg.ref_select.min_genome_size)
    ftp_cache = JsonlCache(out_dir / "cache" / "assembly_ftp_cache.jsonl", key_field="accession")

    # Deduplicate by TaxID for reference selection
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
            )
        )

    audit_df = pd.DataFrame(audit_rows)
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
    df_out = df.merge(audit_df[ref_cols_to_merge], on="TaxID", how="left")

    # Enforce strict RefSeq / HasGFF / HasGTF domain
    for yn_col in ("RefSeq", "HasGFF", "HasGTF"):
        df_out[yn_col] = df_out[yn_col].map(norm_yn)
        bad = set(df_out[yn_col].unique()) - {"Y", "N", ""}
        assert not bad, f"Unexpected values in {yn_col}: {bad}"

    # Compute decimal Depth = round(Total_Bases / GenomeSize, 2)
    gs_num = pd.to_numeric(df_out["GenomeSize"], errors="coerce")
    df_out["Depth"] = pd.NA
    valid_mask = gs_num.notna() & (gs_num > 0)
    df_out.loc[valid_mask, "Depth"] = (
        df_out.loc[valid_mask, "Total_Bases"].astype(float) / gs_num.loc[valid_mask].astype(float)
    ).round(2)

    n_total = len(df_out)
    n_pass = int((df_out["Ref_QC_Status"] == "PASS").sum())
    n_low = int((df_out["Ref_QC_Status"] == "LOW_QUAL").sum())
    n_noref = int((df_out["Ref_QC_Status"] == "NO_REF").sum())
    tracker.add(
        "ref_select",
        "reference_qc_pass",
        "biosamples",
        n_total,
        n_pass,
        dropped_count=n_low + n_noref,
        note=f"PASS={n_pass} (REUSE={int((df_out['Ref_Decision']=='REUSE').sum())}, "
        f"SAME={int((df_out['Ref_Decision']=='SAME_SPECIES_PASS').sum())}, "
        f"CONGENER={int((df_out['Ref_Decision']=='CONGENER_PASS').sum())}); "
        f"LOW_QUAL={n_low}; NO_REF={n_noref}",
    )

    atomic_write_tsv(audit_df, audit_tsv)
    atomic_write_tsv(df_out, out_tsv)
    tracker.save()
    logging.info("[Stage 4: ref_select] Done. PASS=%d, LOW_QUAL=%d, NO_REF=%d", n_pass, n_low, n_noref)
    return out_tsv
