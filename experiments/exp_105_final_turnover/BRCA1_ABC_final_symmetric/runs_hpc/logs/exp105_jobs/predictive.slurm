#!/usr/bin/env bash
#SBATCH --job-name=exp105_ppc
#SBATCH --partition=bio
#SBATCH --nodelist=bioc01
#SBATCH --cpus-per-task=32
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/vmanso/cellSim_abc/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/logs/predictive_%j.out
#SBATCH --error=/home/vmanso/cellSim_abc/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/logs/predictive_%j.err
set -euo pipefail
cd /home/vmanso/cellSim_abc/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric
source .venv/bin/activate
echo "[ppc] start $(date) on $(hostname), threads=${SLURM_CPUS_PER_TASK}"
python3 python/predictive.py runs/final_turnover --threads ${SLURM_CPUS_PER_TASK} --tissues 2000
echo "[ppc] done $(date)"
