#!/usr/bin/env bash
set -euo pipefail

# Launch distributed ABC-SMC coordinator on IDIBELL HPC (SLURM)
# Usage: bash scripts/slurm/launch_coordinator.sh <outdir> <analysis_id> [port]

OUTDIR="${1:?Usage: $0 <outdir> <analysis_id> [port]}"
ANALYSIS_ID="${2:?Usage: $0 <outdir> <analysis_id> [port]}"
PORT="${3:-8765}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
ADDR_FILE="${OUTDIR}/coordinator_addr.txt"

mkdir -p "${OUTDIR}"
HOST_IP="$(hostname -I | awk '{print $1}')"
echo "http://${HOST_IP}:${PORT}" > "${ADDR_FILE}"
echo "[coordinator] Listening on http://${HOST_IP}:${PORT} (published to ${ADDR_FILE})"

cd "${PKG_ROOT}"
if [[ -f ".venv/bin/activate" ]]; then
    # shellcheck disable=SC1091
    source .venv/bin/activate
fi

exec python3 python/coordinator.py "${OUTDIR}" \
    --analysis-id "${ANALYSIS_ID}" \
    --host 0.0.0.0 \
    --port "${PORT}"
