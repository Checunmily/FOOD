#!/bin/bash
#SBATCH --job-name=food_sra
#SBATCH --partition=cpu
#SBATCH -n 16
#SBATCH --ntasks-per-node=16
#SBATCH --output=logs/food_sra_%j.out
#SBATCH --error=logs/food_sra_%j.err

set -euo pipefail

# Activate conda environment (defaults to environment.yml env name: ont_datafetch)
source ~/.bashrc
conda activate "${FOOD_CONDA_ENV:-ont_datafetch}"

SRA_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
mkdir -p "${SRA_DIR}/logs"

CONFIG_PATH="${1:-${SRA_DIR}/config/default.yaml}"
STAGE="${2:-all}"

python3 "${SRA_DIR}/run_food_sra.py" --config "${CONFIG_PATH}" --stage "${STAGE}"
