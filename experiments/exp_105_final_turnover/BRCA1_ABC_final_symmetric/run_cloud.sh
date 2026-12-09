#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_DYNAMIC=FALSE
PY=${PYTHON:-python3}
THREADS=${THREADS:-$(getconf _NPROCESSORS_ONLN)}
OUT=${1:-runs/final_turnover}
A=${ANALYSIS_ID:-262}
"$PY" -u python/abc_smc.py "$OUT" --analysis-id "$A" --master-seed 20261208 --n 1000 --tissues 500 --q .5 --target-eps 1.9 --ess-fraction .5 --stable-transitions 2 --min-acc 0 --max-gens 25 --gen-budget "${GEN_BUDGET:-50000}" --stability-bootstrap 1000 --threads "$THREADS"
"$PY" python/stability.py "$OUT" > "$OUT/stability_report.txt"
if "$PY" -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))["status"]=="stable" else 1)' "$OUT/STATUS.json"; then
    "$PY" -u python/predictive.py "$OUT" --threads "$THREADS" --tissues 2000
else
    echo "Calibration stopped without satisfying operational stability; review STATUS.json before costly prediction."
fi
"$PY" python/sensitivity.py "$OUT"
