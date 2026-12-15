# FOOD SRA Collection & QC Pipeline (`food_sra`)

A standardized, YAML-configured bioinformatics workflow for retrieving, filtering, reference-validating, and selecting publicly available Oxford Nanopore Technologies (ONT) whole-genome sequencing datasets from NCBI SRA for downstream comparative epigenomic / allelic methylation analysis.

## Pipeline Scope & Boundary

- **`FOOD/SRA` covers reproducible pre-screening (`Stage 0` → `Stage 5`)**:
  deterministic Run-level rules, BioSample attribute retrieval, NCBI reference assembly completeness QC (`N90 >= 1 Mb`), decimal sequencing depth, and deterministic metadata exclusions (`public_only`, read length, disease/tumor, cell lines, pure germline/gametes, classic laboratory inbred strains).
- **Out of scope for `FOOD`**:
  manual/LLM-assisted BioProject literature curation, de novo genome assembly of `NO_REF` / `LOW_QUAL` samples, and downstream signal/methylation analysis (handled downstream in Atlas).

## Pipeline Stages

| Stage | Module | Output | Key Deterministic Rules |
|---|---|---|---|
| **0. `prepare`** | `food_sra/prepare.py` | TaxDump + RefSeq/GenBank snapshots | Checks CLI tools (`esearch`, `efetch`, `taxonkit`), validates TaxonKit DB, downloads/reuses dated `assembly_summary_{refseq,genbank}.txt`, validates exclusion & reuse inputs |
| **1. `fetch`** | `food_sra/fetch.py` | `01_sra_runinfo_merged.tsv` | Lossless adaptive PDAT chunking (`max_records_per_chunk: 4000`) + single-day `epost` batching, historical pool merging, duplicate CSV header cleanup, `Run` deduplication (latest `LoadDate`), subtraction of existing BioSamples |
| **2. `filter`** | `food_sra/filter.py` | `02_sra_runs_filtered.tsv` | `bases >= 1`, `Consent == public`, `avg_read_len >= 500`, `WGS`, `random/unspecified/other/size fractionation`, `GENOMIC`, Run-level `Disease`/`Tumor` exclusion, configurable `exclude_bioprojects` (HPRC/1KG/HGSVC/GIAB/cell-line consortia), TaxonKit lineage/rank annotation, target taxon selection (default `Vertebrata`) |
| **3. `aggregate`** | `food_sra/aggregate.py` | `03_biosample_integrated.tsv` | Batched & cached E-utilities BioSample XML retrieval (`Sex`, `Tissue`, `Strain_Genotype`, attribute notes) + BioSample aggregation in decimal GB (`Total_Bases / 1e9`), `Avg_Read_Len`, `Consent`, and `Sample_Names` |
| **4. `ref_select`** | `food_sra/ref_select.py` | `04_biosample_with_ref.tsv`, `04_ref_selection_audit.tsv` | Historical `TaxID → Assembly` reuse; RefSeq+GenBank 3-tier same-species match (`TaxID → species_taxid → Genus species`); FTP `assembly_stats.txt` / `assembly_report.txt` (`Complete/Chromosome` or real `N90 >= 1 Mb`) & `HEAD` GFF/GTF verification; completeness-first ranking; tagged congener fallback; decimal `Depth` calculation |
| **5. `select_candidates`** | `food_sra/candidates.py` | `05_candidates.{tsv,xlsx}`, `05_candidates_runs.tsv`, `05_excluded_lowqual_noref.tsv`, `05_excluded_metadata.tsv`, `pipeline_summary.md` | Keeps `Ref_QC_Status == PASS` + `Depth >= threshold` (default `20.0`, configurable priority orders), then applies deterministic BioSample metadata QC (`min_avg_read_len`, `exclude_biosample_disease`, `exclude_cell_lines`, `exclude_germline_gametes`, `exclude_inbred_strains` with hybrid/outbred/wild exemption); enforces funnel conservation (`qc_funnel.tsv`) |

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
sbatch slurm/run_food_sra.slurm config/atlas_expansion_example.yaml all
```

5. **Run unit tests**:
```bash
python3 -m unittest discover -s tests -v
```
