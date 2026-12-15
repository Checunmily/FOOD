"""Unit and synthetic end-to-end tests for the standardized FOOD SRA pipeline."""

from __future__ import annotations

import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import pandas as pd

SRA_DIR = Path(__file__).resolve().parents[1]
if str(SRA_DIR) not in sys.path:
    sys.path.insert(0, str(SRA_DIR))

from food_sra.config import (
    AggregateConfig,
    CandidateConfig,
    FetchConfig,
    FilterConfig,
    PathsConfig,
    PipelineConfig,
    RefSelectConfig,
    expand_path,
)
from food_sra.fetch import (
    _fetch_pdat_range_recursive,
    build_pdat_chunks,
    read_runinfo_file,
    run_fetch,
)
from food_sra.filter import run_filter
from food_sra.aggregate import parse_biosample_xml_records, run_aggregate
from food_sra.ref_select import (
    ASSEMBLY_SUMMARY_COLS,
    AssemblyIndex,
    compute_n90_from_assembly_report,
    parse_assembly_stats_text,
    run_ref_select,
    select_reference_for_taxon,
)
from food_sra.candidates import run_select_candidates
from food_sra.io_utils import FunnelTracker, JsonlCache


def _make_asm_row(
    acc: str,
    taxid: int,
    species_taxid: int,
    org: str,
    level: str,
    genome_size: int = 2_000_000_000,
    contig_count: int = 100,
    seq_rel_date: str = "2025-01-01",
    annot: str = "na",
    excluded: str = "na",
) -> str:
    cols = {c: "na" for c in ASSEMBLY_SUMMARY_COLS}
    cols["assembly_accession"] = acc
    cols["taxid"] = str(taxid)
    cols["species_taxid"] = str(species_taxid)
    cols["organism_name"] = org
    cols["version_status"] = "latest"
    cols["assembly_level"] = level
    cols["genome_rep"] = "Full"
    cols["seq_rel_date"] = seq_rel_date
    cols["ftp_path"] = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{acc}"
    cols["excluded_from_refseq"] = excluded
    cols["genome_size"] = str(genome_size)
    cols["contig_count"] = str(contig_count)
    cols["annotation_name"] = annot
    return "\t".join(cols[c] for c in ASSEMBLY_SUMMARY_COLS)


class TestFoodSraPipeline(unittest.TestCase):
    def test_expand_path_and_no_hardcoded_ucloud_paths(self):
        expanded = expand_path("~/.taxonkit")
        self.assertTrue(expanded.startswith(os.path.expanduser("~")))
        self.assertNotIn("~", expanded)

        for py_file in (SRA_DIR).rglob("*.py"):
            if py_file.name == "test_pipeline.py":
                continue
            txt = py_file.read_text(encoding="utf-8")
            self.assertNotIn("/home/ubuntu", txt, f"Hardcoded host path found in {py_file}")

    def test_read_runinfo_strips_duplicate_headers_and_build_chunks(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "runinfo.csv"
            p.write_text(
                "Run,Platform,BioSample,bases\n"
                "SRR1,OXFORD_NANOPORE,SAMN1,1000\n"
                "Run,Platform,BioSample,bases\n"
                "SRR2,OXFORD_NANOPORE,SAMN2,2000\n",
                encoding="utf-8",
            )
            df = read_runinfo_file(p)
            self.assertEqual(list(df["Run"]), ["SRR1", "SRR2"])

        chunks = build_pdat_chunks("2026/04/01", "3000/12/31", chunk_days=90)
        self.assertGreaterEqual(len(chunks), 1)
        self.assertLess(len(chunks), 20)
        self.assertEqual(chunks[-1][1], "3000/12/31")

    def test_adaptive_pdat_bisection_and_epost_fallback(self):
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            cfg = PipelineConfig(
                paths=PathsConfig(output_dir=str(tdir / "out"), ref_dir=str(tdir / "ref")),
                fetch=FetchConfig(max_records_per_chunk=100, epost_batch_size=100, retries=1),
            )
            seen_ranges = []

            def fake_esearch(query, s, e, c, api_key=None, retmax=0, retstart=0):
                seen_ranges.append((s, e, retmax, retstart))
                if s == "2026/05/01" and e == "2026/05/04":
                    return {"count": "150", "webenv": "W0", "querykey": "1"}
                return {"count": "75", "webenv": f"W_{s}_{e}", "querykey": "1"}

            def fake_dl(webenv, qkey, c):
                return f"Run,Platform,BioSample\nSRR_{webenv},OXFORD_NANOPORE,SAMN_{webenv}\n"

            with patch("food_sra.fetch._esearch_sra", side_effect=fake_esearch), patch(
                "food_sra.fetch._download_runinfo_webenv", side_effect=fake_dl
            ):
                leaves = _fetch_pdat_range_recursive(
                    "q", "2026/05/01", "2026/05/04", tdir / "chunks", cfg, overwrite=True
                )

            self.assertEqual([p.name for p in leaves], ["chunk_20260501_20260502.csv", "chunk_20260503_20260504.csv"])
            self.assertEqual(seen_ranges[0][:2], ("2026/05/01", "2026/05/04"))

            # Single-day overflow triggers epost UID batching
            def fake_esearch_day(query, s, e, c, api_key=None, retmax=0, retstart=0):
                if retmax == 0:
                    return {"count": "250"}
                return {"count": "250", "idlist": [str(1000 + i) for i in range(250)]}

            epost_batches = []

            def fake_epost(uids, c, api_key=None):
                epost_batches.append(len(uids))
                return f"WE_{len(epost_batches)}", "1"

            with patch("food_sra.fetch._esearch_sra", side_effect=fake_esearch_day), patch(
                "food_sra.fetch._epost_uids", side_effect=fake_epost
            ), patch("food_sra.fetch._download_runinfo_webenv", side_effect=fake_dl), patch(
                "food_sra.fetch.time.sleep", return_value=None
            ):
                day_leaves = _fetch_pdat_range_recursive(
                    "q", "2026/05/05", "2026/05/05", tdir / "chunks", cfg, overwrite=True
                )

            self.assertEqual([p.name for p in day_leaves], ["chunk_20260505_20260505.csv"])
            self.assertEqual(epost_batches, [100, 100, 50])
            txt = day_leaves[0].read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(txt), 4)  # 1 header + 3 epost batches

    def test_parse_biosample_xml_and_assembly_stats(self):
        xml = """
        <BioSampleSet>
          <BioSample accession="SAMN12345">
            <Attributes>
              <Attribute attribute_name="sex">female</Attribute>
              <Attribute harmonized_name="tissue">liver</Attribute>
              <Attribute attribute_name="cell_line">HeLa</Attribute>
              <Attribute attribute_name="strain">C57BL/6J</Attribute>
              <Attribute attribute_name="breed">missing</Attribute>
            </Attributes>
          </BioSample>
        </BioSampleSet>
        """
        rec = parse_biosample_xml_records(xml)
        self.assertEqual(rec["SAMN12345"]["Sex"], "female")
        self.assertEqual(rec["SAMN12345"]["Tissue"], "liver")
        self.assertIn("cell_line=HeLa", rec["SAMN12345"]["Sample_Attributes_Note"])
        self.assertEqual(rec["SAMN12345"]["Strain_Genotype"], "strain=C57BL/6J")

        stats = (
            "all\tall\tall\tall\ttotal-length\t2500000000\n"
            "all\tall\tall\tall\tscaffold-N90\t12500000\n"
            "all\tall\tall\tall\tcontig-count\t42\n"
        )
        m = parse_assembly_stats_text(stats)
        self.assertEqual(m["total-length"], 2500000000)
        self.assertEqual(m["scaffold-N90"], 12500000)
        self.assertEqual(m["contig-count"], 42)

        report = (
            "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tType\tGenBank-Accn\tRel\tRefSeq-Accn\tUnit\tSequence-Length\tUCSC\n"
            "ctg1\tunplaced-scaffold\tna\tna\tJ1\t<>\tna\tPrimary\t5000000\tna\n"
            "ctg2\tunplaced-scaffold\tna\tna\tJ2\t<>\tna\tPrimary\t3500000\tna\n"
            "ctg3\tunplaced-scaffold\tna\tna\tJ3\t<>\tna\tPrimary\t1000000\tna\n"
            "ctg4\tunplaced-scaffold\tna\tna\tJ4\t<>\tna\tPrimary\t500000\tna\n"
            "alt1\talt-scaffold\tna\tna\tJ5\t<>\tna\tAlt\t9000000\tna\n"
        )
        n90, cnt = compute_n90_from_assembly_report(report)
        self.assertEqual(cnt, 4)
        self.assertEqual(n90, 1000000)  # sum=10M, 90%=9M, cum(5M+3.5M+1M)=9.5M >= 9M

    def test_reference_selection_ranking_and_congener_rules(self):
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            ref_dir = tdir / "ref"
            ref_dir.mkdir()
            (ref_dir / "assembly_summary_refseq.txt").write_text(
                "\n".join(
                    [
                        "#" + "\t".join(ASSEMBLY_SUMMARY_COLS),
                        # Species 1001: low-quality RefSeq Scaffold (N90=200k)
                        _make_asm_row("GCF_000001001.1", 1001, 1001, "Alpha lowref", "Scaffold", contig_count=5000),
                        # Species 1002: RefSeq Chrom + GenBank Chrom -> RefSeq wins
                        _make_asm_row("GCF_000001002.1", 1002, 1002, "Beta good", "Chromosome", contig_count=120),
                        # Genus Beta congener for 1003 (same-species only has low-qual GenBank)
                        _make_asm_row("GCF_000001099.1", 1099, 1099, "Gamma chrom", "Chromosome", contig_count=60),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            (ref_dir / "assembly_summary_genbank.txt").write_text(
                "\n".join(
                    [
                        "#" + "\t".join(ASSEMBLY_SUMMARY_COLS),
                        # Species 1001: high-quality GenBank Chromosome -> must beat low-qual RefSeq!
                        _make_asm_row("GCA_000001001.2", 1001, 1001, "Alpha lowref", "Chromosome", contig_count=80),
                        # Species 1002: GenBank Chromosome
                        _make_asm_row("GCA_000001002.2", 1002, 1002, "Beta good", "Chromosome", contig_count=50),
                        # Species 1003: low-qual same-species Scaffold -> congener Gamma chrom (same genus Gamma) wins!
                        _make_asm_row("GCA_000001003.1", 1003, 1003, "Gamma bad", "Scaffold", contig_count=9000),
                        # Species 1004: Contig with higher N90 & fewer contigs vs Scaffold (both N90 >= 1M) -> Contig wins!
                        _make_asm_row("GCA_000001004.1", 1004, 1004, "Delta sp", "Scaffold", contig_count=300),
                        _make_asm_row("GCA_000001004.2", 1004, 1004, "Delta sp", "Contig", contig_count=120),
                        # Species 1005: only low-qual candidate, no congener -> LOW_QUAL
                        _make_asm_row("GCA_000001005.1", 1005, 1005, "Epsilon bad", "Scaffold", contig_count=4000),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )

            cfg = PipelineConfig(
                paths=PathsConfig(output_dir=str(tdir / "out"), ref_dir=str(ref_dir)),
                ref_select=RefSelectConfig(min_n90=1_000_000, ftp_workers=1),
            )
            idx = AssemblyIndex(ref_dir, min_genome_size=1_000_000)
            cache = JsonlCache(tdir / "ftp_cache.jsonl", key_field="accession")
            cache.put_many(
                [
                    {"accession": "GCF_000001001.1", "ftp_stats_ok": True, "scaffold_n90": 200_000, "contig_count": 5000, "has_gff": "Y", "has_gtf": "Y"},
                    {"accession": "GCA_000001001.2", "ftp_stats_ok": True, "scaffold_n90": 15_000_000, "contig_count": 80, "has_gff": "Y", "has_gtf": "N"},
                    {"accession": "GCF_000001002.1", "ftp_stats_ok": True, "scaffold_n90": 20_000_000, "contig_count": 120, "has_gff": "Y", "has_gtf": "Y"},
                    {"accession": "GCA_000001002.2", "ftp_stats_ok": True, "scaffold_n90": 25_000_000, "contig_count": 50, "has_gff": "Y", "has_gtf": "Y"},
                    {"accession": "GCA_000001003.1", "ftp_stats_ok": True, "scaffold_n90": 50_000, "contig_count": 9000, "has_gff": "N", "has_gtf": "N"},
                    {"accession": "GCF_000001099.1", "ftp_stats_ok": True, "scaffold_n90": 30_000_000, "contig_count": 60, "has_gff": "Y", "has_gtf": "Y"},
                    {"accession": "GCA_000001004.1", "ftp_stats_ok": True, "scaffold_n90": 1_200_000, "contig_count": 300, "has_gff": "Y", "has_gtf": "N"},
                    {"accession": "GCA_000001004.2", "ftp_stats_ok": True, "scaffold_n90": 1_800_000, "contig_count": 120, "has_gff": "Y", "has_gtf": "N"},
                    {"accession": "GCA_000001005.1", "ftp_stats_ok": True, "scaffold_n90": 150_000, "contig_count": 4000, "has_gff": "N", "has_gtf": "N"},
                ]
            )

            existing = {
                9999: {
                    "TaxID": 9999,
                    "Assembly": "GCF_000000001.1",
                    "RefSeq": "Y",
                    "Assembly_level": "Chromosome",
                    "GenomeSize": 2_500_000_000,
                    "HasGFF": "Y",
                    "HasGTF": "Y",
                    "SourceTier": "tier1",
                }
            }

            # 0. Existing reference reuse
            r_reuse = select_reference_for_taxon(9999, "Sus scrofa", "Sus scrofa", "Sus", idx, existing, cache, cfg)
            self.assertEqual(r_reuse["Ref_Decision"], "REUSE")
            self.assertEqual(r_reuse["Assembly"], "GCF_000000001.1")
            self.assertEqual(r_reuse["RefSeq"], "Y")

            # 1. GenBank Chromosome beats Low-Qual RefSeq Scaffold
            r1 = select_reference_for_taxon(1001, "Alpha lowref", "Alpha lowref", "Alpha", idx, existing, cache, cfg)
            self.assertEqual(r1["Assembly"], "GCA_000001001.2")
            self.assertEqual(r1["RefSeq"], "N")
            self.assertEqual(r1["Ref_QC_Status"], "PASS")

            # 2. RefSeq Chrom beats GenBank Chrom
            r2 = select_reference_for_taxon(1002, "Beta good", "Beta good", "Beta", idx, existing, cache, cfg)
            self.assertEqual(r2["Assembly"], "GCF_000001002.1")
            self.assertEqual(r2["RefSeq"], "Y")

            # 3. Congener fallback triggers & tags properly (also verify g__/s__ prefixes are stripped defensively)
            r3 = select_reference_for_taxon(1003, "Gamma bad", "s__Gamma bad", "g__Gamma", idx, existing, cache, cfg)
            self.assertEqual(r3["Ref_Decision"], "CONGENER_PASS")
            self.assertEqual(r3["Ref_Match_Level"], "congener")
            self.assertEqual(r3["Ref_Source_Species"], "Gamma chrom")
            self.assertEqual(r3["Assembly"], "GCF_000001099.1")

            # 4. Contig (N90=1.8M, fewer contigs) beats Scaffold (N90=1.2M)
            r4 = select_reference_for_taxon(1004, "Delta sp", "Delta sp", "Delta", idx, existing, cache, cfg)
            self.assertEqual(r4["Assembly"], "GCA_000001004.2")
            self.assertEqual(r4["Ref_QC_Status"], "PASS")

            # 5. All low qual -> LOW_QUAL
            r5 = select_reference_for_taxon(1005, "Epsilon bad", "Epsilon bad", "Epsilon", idx, existing, cache, cfg)
            self.assertEqual(r5["Ref_QC_Status"], "LOW_QUAL")

            # 6. Missing -> NO_REF
            r6 = select_reference_for_taxon(1006, "Zeta missing", "Zeta missing", "Zeta", idx, existing, cache, cfg)
            self.assertEqual(r6["Ref_QC_Status"], "NO_REF")

    def test_end_to_end_synthetic_stages_and_funnel_conservation(self):
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            out_dir = tdir / "out"
            ref_dir = tdir / "ref"
            ref_dir.mkdir()

            hist_csv = tdir / "hist.csv"
            # Construct synthetic ONT RunInfo covering: duplicate header, in-house excluded BioSample,
            # RNA non-WGS drop, non-vertebrate drop, non-public Consent drop, short-read drop,
            # low-depth drop, LOW_QUAL drop, and PASS>=20x keep.
            hist_csv.write_text(
                "Run,ReleaseDate,LoadDate,spots,bases,avgLength,size_MB,Experiment,LibraryStrategy,LibrarySelection,LibrarySource,Platform,Model,SRAStudy,BioProject,BioSample,TaxID,ScientificName,SampleName,Disease,Tumor,Consent\n"
                "Run,ReleaseDate,LoadDate,spots,bases,avgLength,size_MB,Experiment,LibraryStrategy,LibrarySelection,LibrarySource,Platform,Model,SRAStudy,BioProject,BioSample,TaxID,ScientificName,SampleName,Disease,Tumor,Consent\n"
                "SRR100,2026-01-01,2026-01-02,1000000,50000000000,50000,45000,SRX1,WGS,RANDOM,GENOMIC,OXFORD_NANOPORE,PromethION,SRP1,PRJ1,SAMN_KEEP,1001,Alpha pass,S1,,no,public\n"
                "SRR106,2026-01-01,2026-01-02,1000000,40000000000,40000,36000,SRX7,WGS,size fractionation,GENOMIC,OXFORD_NANOPORE,PromethION,SRP1,PRJ1,SAMN_KEEP_SF,1001,Alpha pass,S2,,no,public\n"
                "SRR101,2026-01-01,2026-01-02,500000,10000000000,20000,9000,SRX2,WGS,RANDOM,GENOMIC,OXFORD_NANOPORE,PromethION,SRP1,PRJ1,SAMN_LOWDEPTH,1001,Alpha pass,S3,,no,public\n"
                "SRR102,2026-01-01,2026-01-02,2500000,50000000000,20000,9000,SRX3,WGS,RANDOM,GENOMIC,OXFORD_NANOPORE,PromethION,SRP1,PRJ1,SAMN_LOWQUAL,1005,Epsilon bad,S4,,no,public\n"
                "SRR103,2026-01-01,2026-01-02,2500000,50000000000,20000,9000,SRX4,RNA-Seq,cDNA,TRANSCRIPTOMIC,OXFORD_NANOPORE,MinION,SRP1,PRJ1,SAMN_RNA,1001,Alpha pass,S5,,no,public\n"
                "SRR104,2026-01-01,2026-01-02,2500000,50000000000,20000,9000,SRX5,WGS,RANDOM,GENOMIC,OXFORD_NANOPORE,MinION,SRP1,PRJ1,SAMN_INVERT,7227,Drosophila melanogaster,S6,,no,public\n"
                "SRR105,2026-01-01,2026-01-02,2500000,50000000000,20000,9000,SRX6,WGS,RANDOM,GENOMIC,OXFORD_NANOPORE,MinION,SRP1,PRJ1,SAMN_EXCLUDED,1001,Alpha pass,S7,,no,public\n"
                "SRR107,2026-01-01,2026-01-02,2500000,50000000000,20000,9000,SRX8,WGS,RANDOM,GENOMIC,OXFORD_NANOPORE,MinION,SRP1,PRJ1,SAMN_DBGAP,1001,Alpha pass,S8,,no,GRU\n"
                "SRR108,2026-01-01,2026-01-02,500000000,50000000000,100,9000,SRX9,WGS,RANDOM,GENOMIC,OXFORD_NANOPORE,GridION,SRP1,PRJ1,SAMN_SHORT,1001,Alpha pass,S9,,no,public\n",
                encoding="utf-8",
            )
            excl_tsv = tdir / "exclude.tsv"
            excl_tsv.write_text("BioSample\tSources\nSAMN_EXCLUDED\tfpdc:BioSample\n", encoding="utf-8")

            (ref_dir / "assembly_summary_refseq.txt").write_text(
                "\n".join(
                    [
                        "#" + "\t".join(ASSEMBLY_SUMMARY_COLS),
                        _make_asm_row("GCF_000001001.1", 1001, 1001, "Alpha pass", "Chromosome", genome_size=2_000_000_000),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            (ref_dir / "assembly_summary_genbank.txt").write_text(
                "\n".join(
                    [
                        "#" + "\t".join(ASSEMBLY_SUMMARY_COLS),
                        _make_asm_row("GCA_000001005.1", 1005, 1005, "Epsilon bad", "Scaffold", genome_size=2_000_000_000),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )

            cfg = PipelineConfig(
                paths=PathsConfig(
                    output_dir=str(out_dir),
                    ref_dir=str(ref_dir),
                    taxonkit_db=str(tdir / "tk"),
                    exclude_biosamples_file=str(excl_tsv),
                ),
                fetch=FetchConfig(mode="local_only", historical_runinfo_files=[str(hist_csv)]),
                ref_select=RefSelectConfig(ftp_workers=1),
                candidates=CandidateConfig(min_depth=20.0),
            )

            run_fetch(cfg, overwrite=True)

            fake_tax = pd.DataFrame(
                [
                    {
                        "TaxID": 1001,
                        "Lineage": "Eukaryota;Metazoa;Chordata;Vertebrata;Mammalia;Primates",
                        "Superkingdom": "Eukaryota",
                        "Phylum": "Chordata",
                        "Class": "Mammalia",
                        "Order": "Primates",
                        "Family": "Hominidae",
                        "Genus": "Alpha",
                        "Species": "Alpha pass",
                    },
                    {
                        "TaxID": 1005,
                        "Lineage": "Eukaryota;Metazoa;Chordata;Vertebrata;Mammalia;Carnivora",
                        "Superkingdom": "Eukaryota",
                        "Phylum": "Chordata",
                        "Class": "Mammalia",
                        "Order": "Carnivora",
                        "Family": "Canidae",
                        "Genus": "Epsilon",
                        "Species": "Epsilon bad",
                    },
                    {
                        "TaxID": 7227,
                        "Lineage": "Eukaryota;Metazoa;Arthropoda;Insecta;Diptera",
                        "Superkingdom": "Eukaryota",
                        "Phylum": "Arthropoda",
                        "Class": "Insecta",
                        "Order": "Diptera",
                        "Family": "Drosophilidae",
                        "Genus": "Drosophila",
                        "Species": "Drosophila melanogaster",
                    },
                ]
            )
            with patch("food_sra.filter.annotate_taxonomy_with_taxonkit", return_value=fake_tax):
                run_filter(cfg, overwrite=True)

            # Seed caches so aggregate & ref_select run fully offline
            JsonlCache(out_dir / "cache" / "biosample_cache.jsonl", "BioSample").put_many(
                [
                    {"BioSample": "SAMN_KEEP", "Sex": "male", "Tissue": "blood", "Strain_Genotype": "", "Sample_Attributes_Note": "", "status": "ok"},
                    {"BioSample": "SAMN_KEEP_SF", "Sex": "female", "Tissue": "muscle", "Strain_Genotype": "", "Sample_Attributes_Note": "", "status": "ok"},
                    {"BioSample": "SAMN_LOWDEPTH", "Sex": "", "Tissue": "", "Strain_Genotype": "", "Sample_Attributes_Note": "", "status": "ok"},
                    {"BioSample": "SAMN_LOWQUAL", "Sex": "", "Tissue": "", "Strain_Genotype": "", "Sample_Attributes_Note": "", "status": "ok"},
                ]
            )
            run_aggregate(cfg, overwrite=True)

            JsonlCache(out_dir / "cache" / "assembly_ftp_cache.jsonl", "accession").put_many(
                [
                    {"accession": "GCF_000001001.1", "ftp_stats_ok": True, "scaffold_n90": 20_000_000, "contig_count": 50, "has_gff": "Y", "has_gtf": "Y"},
                    {"accession": "GCA_000001005.1", "ftp_stats_ok": True, "scaffold_n90": 100_000, "contig_count": 5000, "has_gff": "N", "has_gtf": "N"},
                ]
            )
            run_ref_select(cfg, overwrite=True)
            cand_path = run_select_candidates(cfg, overwrite=True)

            cand = pd.read_csv(cand_path, sep="\t", dtype=str)
            self.assertEqual(sorted(cand["BioSample"].tolist()), ["SAMN_KEEP", "SAMN_KEEP_SF"])
            cand_by_bs = cand.set_index("BioSample")
            self.assertEqual(cand_by_bs.loc["SAMN_KEEP", "RefSeq"], "Y")
            self.assertEqual(float(cand_by_bs.loc["SAMN_KEEP", "Depth"]), 25.0)
            self.assertEqual(float(cand_by_bs.loc["SAMN_KEEP_SF", "Depth"]), 20.0)

            excl = pd.read_csv(out_dir / "05_excluded_lowqual_noref.tsv", sep="\t", dtype=str)
            self.assertEqual(list(excl["BioSample"]), ["SAMN_LOWQUAL"])

            runs = pd.read_csv(out_dir / "05_candidates_runs.tsv", sep="\t", dtype=str)
            self.assertEqual(sorted(runs["Run"].tolist()), ["SRR100", "SRR106"])

            tracker = FunnelTracker(out_dir)
            self.assertGreater(len(tracker.records), 5)
            for rec in tracker.records:
                rec.validate()
            self.assertTrue((out_dir / "05_candidates.xlsx").exists())
            self.assertTrue((out_dir / "05_excluded_metadata.tsv").exists())
            self.assertTrue((out_dir / "pipeline_summary.md").exists())

    def test_deterministic_metadata_qc_filters(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp)
            cfg = PipelineConfig(
                paths=PathsConfig(output_dir=str(out_dir), ref_dir=str(out_dir / "ref")),
                candidates=CandidateConfig(
                    min_depth=20.0,
                    min_avg_read_len=500.0,
                    exclude_biosample_disease=True,
                    exclude_cell_lines=True,
                    exclude_germline_gametes=True,
                    exclude_inbred_strains=True,
                ),
            )
            rows = [
                # Keep: healthy blood, placeholder cell_line/disease
                {
                    "BioSample": "SAMN_KEEP_HEALTHY",
                    "Class": "Mammalia",
                    "Order": "Carnivora",
                    "ScientificName": "Canis lupus",
                    "TaxID": "9612",
                    "Tissue": "Blood",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "cell_line=not applicable; disease=healthy",
                    "Sample_Names": "Wolf1",
                    "Avg_Read_Len": "12000",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "SAME_SPECIES_PASS",
                    "Ref_Source_Species": "Canis lupus",
                    "Assembly": "GCF_1",
                    "Scaffold_N90": "10000000",
                    "Depth": "30.0",
                },
                # Keep: primary Fibroblast + hybrid F1 mouse exemption
                {
                    "BioSample": "SAMN_KEEP_FIBRO_F1",
                    "Class": "Mammalia",
                    "Order": "Diprotodontia",
                    "ScientificName": "Notamacropus eugenii",
                    "TaxID": "9315",
                    "Tissue": "Fibroblast",
                    "Strain_Genotype": "strain=C57BL/6 x CAST F1 hybrid",
                    "Sample_Attributes_Note": "disease=missing",
                    "Sample_Names": "Wallaby1",
                    "Avg_Read_Len": "15000",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "SAME_SPECIES_PASS",
                    "Ref_Source_Species": "Notamacropus eugenii",
                    "Assembly": "GCF_2",
                    "Scaffold_N90": "12000000",
                    "Depth": "25.0",
                },
                # Keep: multi-tissue pool containing testis (should NOT hit standalone germline regex)
                {
                    "BioSample": "SAMN_KEEP_MULTITISSUE",
                    "Class": "Actinopteri",
                    "Order": "Beloniformes",
                    "ScientificName": "Oryzias latipes",
                    "TaxID": "8090",
                    "Tissue": "Heart, spleen and testis",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "",
                    "Sample_Names": "Medaka1",
                    "Avg_Read_Len": "20000",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "REUSE",
                    "Ref_Source_Species": "Oryzias latipes",
                    "Assembly": "GCF_3",
                    "Scaffold_N90": "15000000",
                    "Depth": "30.0",
                },
                # Drop: short Avg_Read_Len
                {
                    "BioSample": "SAMN_DROP_RL",
                    "Class": "Actinopteri",
                    "Order": "Mugiliformes",
                    "ScientificName": "Mugil sp",
                    "TaxID": "9001",
                    "Tissue": "Muscle",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "",
                    "Sample_Names": "Fish1",
                    "Avg_Read_Len": "100",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "SAME_SPECIES_PASS",
                    "Ref_Source_Species": "Mugil sp",
                    "Assembly": "GCF_4",
                    "Scaffold_N90": "10000000",
                    "Depth": "50.0",
                },
                # Drop: biosample disease
                {
                    "BioSample": "SAMN_DROP_DIS",
                    "Class": "Mammalia",
                    "Order": "Primates",
                    "ScientificName": "Macaca fascicularis",
                    "TaxID": "9541",
                    "Tissue": "Blood",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "disease=Simian Immunodeficiency Virus",
                    "Sample_Names": "Macaque1",
                    "Avg_Read_Len": "12000",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "REUSE",
                    "Ref_Source_Species": "Macaca fascicularis",
                    "Assembly": "GCF_5",
                    "Scaffold_N90": "20000000",
                    "Depth": "30.0",
                },
                # Drop: cell line
                {
                    "BioSample": "SAMN_DROP_CELL",
                    "Class": "Mammalia",
                    "Order": "Rodentia",
                    "ScientificName": "Cricetulus griseus",
                    "TaxID": "10029",
                    "Tissue": "Ovary",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "cell_line=CHO-K1",
                    "Sample_Names": "CHO1",
                    "Avg_Read_Len": "13000",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "SAME_SPECIES_PASS",
                    "Ref_Source_Species": "Cricetulus griseus",
                    "Assembly": "GCF_6",
                    "Scaffold_N90": "20000000",
                    "Depth": "30.0",
                },
                # Drop: pure germline / gonad
                {
                    "BioSample": "SAMN_DROP_GONAD",
                    "Class": "Actinopteri",
                    "Order": "Scombriformes",
                    "ScientificName": "Thunnus albacares",
                    "TaxID": "8236",
                    "Tissue": "Gonad",
                    "Strain_Genotype": "",
                    "Sample_Attributes_Note": "",
                    "Sample_Names": "Tuna1",
                    "Avg_Read_Len": "4500",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "SAME_SPECIES_PASS",
                    "Ref_Source_Species": "Thunnus albacares",
                    "Assembly": "GCF_7",
                    "Scaffold_N90": "20000000",
                    "Depth": "30.0",
                },
                # Drop: inbred mouse strain
                {
                    "BioSample": "SAMN_DROP_INBRED",
                    "Class": "Mammalia",
                    "Order": "Rodentia",
                    "ScientificName": "Mus musculus",
                    "TaxID": "10090",
                    "Tissue": "Liver",
                    "Strain_Genotype": "strain=C57BL/6J",
                    "Sample_Attributes_Note": "",
                    "Sample_Names": "Mouse1",
                    "Avg_Read_Len": "8000",
                    "Consent": "public",
                    "Ref_QC_Status": "PASS",
                    "Ref_Decision": "REUSE",
                    "Ref_Source_Species": "Mus musculus",
                    "Assembly": "GCF_8",
                    "Scaffold_N90": "20000000",
                    "Depth": "30.0",
                },
            ]
            pd.DataFrame(rows).to_csv(out_dir / "04_biosample_with_ref.tsv", sep="\t", index=False)
            runs_rows = [{"Run": f"SRR_{i}", "BioSample": r["BioSample"]} for i, r in enumerate(rows)]
            pd.DataFrame(runs_rows).to_csv(out_dir / "02_sra_runs_filtered.tsv", sep="\t", index=False)

            cand_path = run_select_candidates(cfg, overwrite=True)
            cand = pd.read_csv(cand_path, sep="\t", dtype=str)
            self.assertEqual(
                sorted(cand["BioSample"].tolist()),
                ["SAMN_KEEP_FIBRO_F1", "SAMN_KEEP_HEALTHY", "SAMN_KEEP_MULTITISSUE"],
            )

            excl_meta = pd.read_csv(out_dir / "05_excluded_metadata.tsv", sep="\t", dtype=str)
            reason_by_bs = dict(zip(excl_meta["BioSample"], excl_meta["Exclusion_Reason"]))
            self.assertEqual(
                reason_by_bs,
                {
                    "SAMN_DROP_RL": "avg_read_len_lt_500",
                    "SAMN_DROP_DIS": "biosample_disease_or_tumor",
                    "SAMN_DROP_CELL": "cell_line_or_culture",
                    "SAMN_DROP_GONAD": "pure_germline_or_gamete",
                    "SAMN_DROP_INBRED": "inbred_strain",
                },
            )
            tracker = FunnelTracker(out_dir)
            for rec in tracker.records:
                rec.validate()


if __name__ == "__main__":
    unittest.main()
