#!/usr/bin/env bash
#SBATCH --job-name=brca1_abc_worker
#SBATCH --output=logs/worker_%A_%a.out
#SBATCH --error=logs/worker_%A_%a.err
#SBATCH --array=1-16
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=4-00:00:00

set -euo pipefail

OUTDIR="${1:?Usage: sbatch worker_array.slurm <outdir> [threads_per_worker]}"
THREADS="${2:-${SLURM_CPUS_PER_TASK:-16}}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="${SLURM_SUBMIT_DIR}"
ADDR_FILE="${OUTDIR}/coordinator_addr.txt"

echo "[worker ${SLURM_ARRAY_TASK_ID:-0}] Waiting for ${ADDR_FILE}..."
for _ in $(seq 1 60); do
    if [[ -s "${ADDR_FILE}" ]]; then
        break
    fi
    sleep 2
done

if [[ ! -s "${ADDR_FILE}" ]]; then
    echo "ERROR: ${ADDR_FILE} not found" >&2
    exit 1
fi

COORD_URL="$(cat "${ADDR_FILE}")"
echo "[worker ${SLURM_ARRAY_TASK_ID:-0}] Connecting to ${COORD_URL} with ${THREADS} threads"

cd "${PKG_ROOT}"
if [[ -f ".venv/bin/activate" ]]; then
    # shellcheck disable=SC1091
    source .venv/bin/activate
fi

exec python3 python/worker.py \
    --coordinator-url "${COORD_URL}" \
    --threads "${THREADS}" --max-idle-seconds 7200 \
    --worker-id "slurm-${SLURM_JOB_ID:-local}-${SLURM_ARRAY_TASK_ID:-0}"
