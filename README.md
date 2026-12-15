# FOOD: Find ONT Open Data

A reproducible collection of scripts and standardized workflows for discovering, filtering, quality-controlling, and selecting publicly available Oxford Nanopore Technologies (ONT) whole-genome sequencing (WGS) datasets across public repositories.

## Repository Structure

```plaintext
./
├── SRA/           # Standardized NCBI SRA ONT WGS collection, ref QC & pre-screening pipeline (food_sra)
├── GSA/           # Helper scripts for Genome Sequence Archive (GSA)
├── genomeark/     # Helper scripts for GenomeArk
├── org.one/       # Helper scripts for org.one
├── QC/            # Downstream signal/read quality control (LongBow)
├── table/         # Table utilities
└── README.md      # This documentation file
```

## Core SRA Workflow

See [SRA/README.md](SRA/README.md) for the standardized 6-stage SRA pipeline (`prepare` → `fetch` → `filter` → `aggregate` → `ref_select` → `select_candidates`), deterministic pre-screening rules, YAML configuration schema (`SRA/config/default.yaml` & `SRA/config/atlas_expansion_example.yaml`), SLURM template, and unit tests. Downstream BioProject literature curation and de novo reference assembly rescue are kept outside `FOOD`.
