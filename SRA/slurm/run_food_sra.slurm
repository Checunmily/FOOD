#!/bin/bash
#SBATCH --job-name=food_sra
#SBATCH --partition=cpu
#SBATCH -n 16
#SBATCH --ntasks-per-node=16
#SBATCH --output=logs/food_sra_%j.out
#SBATCH --error=logs/food_sra_%j.err

set -euo pipefail

# Activate conda environment (reuse existing findme-sra or ont_datafetch)
source ~/.bashrc
conda activate findme-sra

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG_PATH="${1:-${SCRIPT_DIR}/config/atlas_expansion_261209.yaml}"
STAGE="${2:-all}"

python3 "${SCRIPT_DIR}/run_food_sra.py" --config "${CONFIG_PATH}" --stage "${STAGE}"
