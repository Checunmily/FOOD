"""Stage 0: Environment, TaxonKit DB, NCBI assembly summary snapshot, and input validation."""

from __future__ import annotations

import logging
from pathlib import Path
import shutil
import subprocess
import tarfile
import requests

from .config import PipelineConfig, config_fingerprint
from .io_utils import load_exclude_biosamples, load_existing_refs, write_stage_manifest

TAXDUMP_URL = "https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz"
ASSEMBLY_URLS = {
    "assembly_summary_refseq.txt": "https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_refseq.txt",
    "assembly_summary_genbank.txt": "https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_genbank.txt",
}
REQUIRED_TAXDUMP_FILES = ("names.dmp", "nodes.dmp", "delnodes.dmp", "merged.dmp")


def _download_file(url: str, dest: Path, timeout: int = 300) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    logging.info("Downloading %s -> %s", url, dest)
    with requests.get(url, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
    if tmp.stat().st_size == 0:
        raise RuntimeError(f"Downloaded empty file from {url}")
    tmp.replace(dest)


def _validate_assembly_summary(path: Path) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise RuntimeError(f"Missing or empty assembly summary: {path}")
    has_header = False
    has_data = False
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                if "assembly_accession" in line and "taxid" in line:
                    has_header = True
                continue
            if line.strip():
                if len(line.rstrip("\r\n").split("\t")) >= 20:
                    has_data = True
                    break
                raise RuntimeError(f"Malformed data line in assembly summary: {path}")
    if not has_header or not has_data:
        raise RuntimeError(f"Incomplete or header-only assembly summary file: {path}")


def run_prepare(cfg: PipelineConfig, overwrite: bool = False) -> dict[str, str]:
    """Validate dependencies, taxdump, assembly snapshots, and exclusion/reuse inputs."""
    logging.info("[Stage 0: prepare] Checking CLI dependencies...")
    required_cmds = ["taxonkit"]
    if cfg.fetch.mode != "local_only":
        required_cmds.extend(["esearch", "efetch"])
    missing_cmds = [cmd for cmd in required_cmds if shutil.which(cmd) is None]
    if missing_cmds:
        raise EnvironmentError(f"Required commands not found in PATH: {missing_cmds}")

    # Ensure output directory exists
    Path(cfg.paths.output_dir).mkdir(parents=True, exist_ok=True)

    # Check or download TaxonKit taxdump
    taxonkit_dir = Path(cfg.paths.taxonkit_db)
    missing_tax = [f for f in REQUIRED_TAXDUMP_FILES if not (taxonkit_dir / f).exists()]
    if missing_tax:
        logging.info("Missing TaxonKit files %s in %s, downloading taxdump...", missing_tax, taxonkit_dir)
        taxonkit_dir.mkdir(parents=True, exist_ok=True)
        tar_path = taxonkit_dir / "taxdump.tar.gz"
        _download_file(TAXDUMP_URL, tar_path)
        with tarfile.open(tar_path, "r:gz") as tar:
            tar.extractall(path=taxonkit_dir)
        still_missing = [f for f in REQUIRED_TAXDUMP_FILES if not (taxonkit_dir / f).exists()]
        if still_missing:
            raise RuntimeError(f"Failed to extract taxdump files: {still_missing}")
    logging.info("TaxonKit database verified at %s", taxonkit_dir)

    # Check or download RefSeq + GenBank assembly summaries
    ref_dir = Path(cfg.paths.ref_dir)
    ref_dir.mkdir(parents=True, exist_ok=True)
    for fname, url in ASSEMBLY_URLS.items():
        fpath = ref_dir / fname
        if overwrite or not fpath.exists() or fpath.stat().st_size == 0:
            _download_file(url, fpath)
        else:
            logging.info("Reusing existing assembly summary: %s", fpath)
        _validate_assembly_summary(fpath)

    # Validate input exclusion & reference reuse files
    excluded = load_exclude_biosamples(cfg.paths.exclude_biosamples_file)
    existing_refs = load_existing_refs(cfg.paths.existing_refs_file)
    logging.info(
        "[Stage 0: prepare] Done. exclude_biosamples=%d, existing_refs=%d",
        len(excluded),
        len(existing_refs),
    )
    out_paths = [Path(cfg.paths.ref_dir) / fname for fname in ASSEMBLY_URLS]
    if cfg.paths.exclude_biosamples_file:
        out_paths.append(Path(cfg.paths.exclude_biosamples_file))
    if cfg.paths.existing_refs_file:
        out_paths.append(Path(cfg.paths.existing_refs_file))
    write_stage_manifest(
        cfg.paths.output_dir,
        "prepare",
        config_fingerprint(cfg, ("paths",)),
        [],
        out_paths,
    )
    return {
        "taxonkit_db": str(taxonkit_dir),
        "ref_dir": str(ref_dir),
        "exclude_biosamples_count": str(len(excluded)),
        "existing_refs_count": str(len(existing_refs)),
    }
