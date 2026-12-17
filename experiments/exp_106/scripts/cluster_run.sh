#!/usr/bin/env bash
set -euo pipefail

# Generic cluster entrypoint for distributed ABC-SMC.
# Usage:
#   Coordinator mode: bash scripts/cluster_run.sh coordinator <outdir> <analysis_id> [port]
#   Worker mode:      bash scripts/cluster_run.sh worker <coordinator_url> [threads]

MODE="${1:?Usage: $0 <coordinator|worker> ...}"
shift

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${PKG_ROOT}"

if [[ -f ".venv/bin/activate" ]]; then
    # shellcheck disable=SC1091
    source .venv/bin/activate
fi

case "${MODE}" in
    coordinator)
        OUTDIR="${1:?Missing <outdir>}"
        ANALYSIS_ID="${2:?Missing <analysis_id>}"
        PORT="${3:-8765}"
        exec python3 python/coordinator.py "${OUTDIR}" --analysis-id "${ANALYSIS_ID}" --host 0.0.0.0 --port "${PORT}"
        ;;
    worker)
        COORD_URL="${1:?Missing <coordinator_url>}"
        THREADS="${2:-8}"
        exec python3 python/worker.py --coordinator-url "${COORD_URL}" --threads "${THREADS}"
        ;;
    *)
        echo "Unknown mode: ${MODE} (expected 'coordinator' or 'worker')" >&2
        exit 1
        ;;
esac
