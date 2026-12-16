# FOOD SRA Collection & QC Pipeline (`food_sra`)

A standardized, YAML-configured bioinformatics workflow for retrieving, filtering, reference-validating, and selecting publicly available Oxford Nanopore Technologies (ONT) whole-genome sequencing datasets from NCBI SRA for downstream comparative epigenomic / allelic methylation analysis.

## Pipeline Scope & Boundary

- **`FOOD/SRA` covers reproducible pre-screening (`Stage 0` → `Stage 5`)**:
  deterministic Run-level rules, BioSample attribute retrieval, intra-BioSample hash deduplication, NCBI reference assembly completeness QC (`N90 >= 1 Mb`) or production coordinate pinning (`existing_refs_file`), decimal sequencing depth, and deterministic metadata exclusions (`public_only`, read length, disease/tumor, cell lines, pure germline/gametes, classic laboratory inbred strains).
- **Out of scope for `FOOD`**:
  manual/LLM-assisted BioProject literature curation, de novo genome assembly of `NO_REF` / `LOW_QUAL` samples, and downstream signal/methylation analysis (handled downstream in Atlas).

## Pipeline Stages

| Stage | Module | Output | Key Deterministic Rules |
|---|---|---|---|
| **0. `prepare`** | `food_sra/prepare.py` | TaxDump + RefSeq/GenBank snapshots | Checks CLI tools (`esearch`, `efetch`, `taxonkit`), validates TaxonKit DB, downloads/reuses dated `assembly_summary_{refseq,genbank}.txt` (verifies header + data), validates exclusion & reuse inputs |
| **1. `fetch`** | `food_sra/fetch.py` | `01_sra_runinfo_merged.tsv` | Lossless adaptive PDAT chunking (`max_records_per_chunk: 4000`) + single-day `epost` UID batching with count/CSV/UID completeness checks, historical pool merging, timestamp-based `Run` deduplication (latest `LoadDate`), `OXFORD_NANOPORE` enforcement, subtraction of existing BioSamples |
| **2. `filter`** | `food_sra/filter.py` | `02_sra_runs_filtered.tsv` | `bases >= 1`, strict `Consent == public` (`public_only`), exact unrounded `avg_read_len >= 500`, `WGS`, `random/unspecified/other/size fractionation`, `GENOMIC`, Run-level `Disease`/`Tumor` exclusion, case-insensitive multi-ID `exclude_bioprojects`, strict integer `TaxID`, exact TaxonKit lineage node match (default `Vertebrata`) |
| **3. `aggregate`** | `food_sra/aggregate.py` | `03_biosample_integrated.tsv` | Batched & non-destructive cached E-utilities BioSample XML retrieval (`Sex`, multi-value `Tissue`, `Strain_Genotype`, attribute notes), intra-BioSample `(RunHash, ReadHash, bases, spots)` deduplication + `Cross_Sample_Dup_Flag`, decimal GB (`Total_Bases / 1e9`), paired `Avg_Read_Len`, `Consent`, `Sample_Names`, `Library_Names` |
| **4. `ref_select`** | `food_sra/ref_select.py` | `04_biosample_with_ref.tsv`, `04_ref_selection_audit.tsv` | Optional production reference pinning (`REUSE_VERIFIED` `PASS` / `REUSE_PINNED_*` `PASS_PINNED` with official summary GenomeSize & FTP N90 sync); safe summary parser (no mid-line `#` truncation); TaxDump-backed sequential 3-tier same-species match (`exact_taxid → species_taxid → Genus species`, with hybrid/`sp.` collision guard); FTP `assembly_stats.txt` / exact integer `assembly_report.txt` N90 (`>= 1 Mb`) & `HEAD` GFF/GTF verification; batched scanning & tagged congener fallback |
| **5. `select_candidates`** | `food_sra/candidates.py` | `05_candidates.{tsv,xlsx}`, `05_candidates_runs.tsv`, `05_excluded_lowqual_noref.tsv`, `05_excluded_metadata.tsv`, `pipeline_summary.md` | Keeps `Ref_QC_Status in {PASS, PASS_PINNED}` + exact unrounded `Decimal` `Depth >= threshold` (default `20.0`, configurable priority orders), strict `Consent == public` & Run–BioSample metric assertions, deterministic BioSample metadata QC (`min_avg_read_len`, `exclude_biosample_disease`, `exclude_cell_lines`, `exclude_germline_gametes`, `exclude_inbred_strains` with F1/hybrid/outbred/wild exemption); manifest freshness & funnel conservation (`qc_funnel.tsv`) |

## Quick Start

1. **Create or activate environment**:
```bash
conda env create -f environment.yml
conda activate ont_datafetch
```

2. **Run full pipeline from YAML config**:
```bash
python3 run_food_sra.py --config config/default.yaml --stage all
```

3. **Export exclusion & existing-reference tables from Atlas Excel workbooks**:
```bash
python3 run_food_sra.py export-inputs \
  --fpdc /path/to/Findme_Public_Data_Collection.xlsx \
  --tier-list /path/to/tier_list.xlsx \
  --out-exclude inputs/exclude_biosamples.tsv \
  --out-refs inputs/existing_refs.tsv
```

4. **Submit on HPC SLURM (`cpu` queue, <=40 threads)**:
```bash
mkdir -p logs && sbatch slurm/run_food_sra.slurm config/atlas_expansion_example.yaml all
```

5. **Run unit tests**:
```bash
python3 -m unittest discover -s tests -v
```
