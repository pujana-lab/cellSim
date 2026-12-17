#!/usr/bin/env bash
#SBATCH --job-name=exp105_sens
#SBATCH --partition=bio
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=/home/vmanso/cellSim_abc/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/logs/sensitivity_%j.out
#SBATCH --error=/home/vmanso/cellSim_abc/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/logs/sensitivity_%j.err
set -euo pipefail
cd /home/vmanso/cellSim_abc/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric
source .venv/bin/activate
python3 python/sensitivity.py runs/final_turnover
echo "[sens] done $(date)"
