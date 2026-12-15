"""Unified CLI entrypoints for the FOOD SRA pipeline."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
import sys

from .config import PipelineConfig, load_config
from .prepare import run_prepare
from .fetch import run_fetch
from .filter import run_filter
from .aggregate import run_aggregate
from .ref_select import run_ref_select
from .candidates import run_select_candidates
from .io_utils import export_atlas_inputs

STAGES = ("prepare", "fetch", "filter", "aggregate", "ref_select", "select_candidates")


def run_pipeline(cfg: PipelineConfig, stage: str = "all", overwrite: bool = False) -> None:
    if stage == "all":
        run_prepare(cfg, overwrite=overwrite)
        run_fetch(cfg, overwrite=overwrite)
        run_filter(cfg, overwrite=overwrite)
        run_aggregate(cfg, overwrite=overwrite)
        run_ref_select(cfg, overwrite=overwrite)
        run_select_candidates(cfg, overwrite=overwrite)
    elif stage == "prepare":
        run_prepare(cfg, overwrite=overwrite)
    elif stage == "fetch":
        run_fetch(cfg, overwrite=overwrite)
    elif stage == "filter":
        run_filter(cfg, overwrite=overwrite)
    elif stage == "aggregate":
        run_aggregate(cfg, overwrite=overwrite)
    elif stage == "ref_select":
        run_ref_select(cfg, overwrite=overwrite)
    elif stage == "select_candidates":
        run_select_candidates(cfg, overwrite=overwrite)
    else:
        raise ValueError(f"Unknown stage: {stage}")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="FOOD SRA standardized collection & QC pipeline")
    sub = p.add_subparsers(dest="command", required=False)

    # Default run subcommand (or top-level flags)
    p.add_argument("-c", "--config", type=str, help="Path to YAML pipeline configuration.")
    p.add_argument(
        "-s",
        "--stage",
        type=str,
        default="all",
        choices=["all", *STAGES],
        help="Stage to run (default: all).",
    )
    p.add_argument("-f", "--overwrite", action="store_true", help="Overwrite existing stage outputs.")
    p.add_argument("--log-level", type=str, default="INFO", help="Logging level (INFO/DEBUG).")

    exp = sub.add_parser("export-inputs", help="Export exclude_biosamples.tsv and existing_refs.tsv from Atlas Excel workbooks.")
    exp.add_argument("--fpdc", type=str, default=None, help="Path to Findme_Public_Data_Collection.xlsx")
    exp.add_argument("--tier-list", type=str, default=None, help="Path to tier_list.xlsx")
    exp.add_argument("--out-exclude", type=str, required=True, help="Output exclude_biosamples.tsv")
    exp.add_argument("--out-refs", type=str, required=True, help="Output existing_refs.tsv")
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=getattr(logging, args.log_level.upper(), logging.INFO),
        format="%(asctime)s [%(levelname)s] %(message)s",
    )

    if args.command == "export-inputs":
        n_bs, n_ref = export_atlas_inputs(
            fpdc_xlsx=args.fpdc,
            tier_list_xlsx=args.tier_list,
            out_exclude_tsv=args.out_exclude,
            out_refs_tsv=args.out_refs,
        )
        logging.info("Exported %d excluded BioSamples and %d existing TaxID->Assembly mappings.", n_bs, n_ref)
        return 0

    if not args.config:
        parser.error("--config is required when running the pipeline.")
    cfg = load_config(args.config)
    run_pipeline(cfg, stage=args.stage, overwrite=args.overwrite)
    return 0


if __name__ == "__main__":
    sys.exit(main())
