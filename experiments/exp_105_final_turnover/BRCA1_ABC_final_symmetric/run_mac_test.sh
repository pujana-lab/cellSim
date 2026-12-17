#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
BASE=../BRCA1_ONSET_ABC_wide
PY=${PYTHON:-$BASE/.venv/bin/python}
BIN=${BRCA1_ONSET_BIN:-$BASE/turnover}
export BRCA1_ONSET_BIN="$BIN" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_DYNAMIC=FALSE
"$PY" verify.py
"$PY" -u python/abc_smc.py runs/mac_test --bin "$BIN" --analysis-id 263 --master-seed 20261208 --n 20 --tissues 20 --max-gens 2 --min-acc 0 --stability-bootstrap 100 --threads "${THREADS:-14}"
"$PY" -u python/predictive.py runs/mac_test --bin "$BIN" --threads "${THREADS:-14}" --tissues 50
"$PY" python/sensitivity.py runs/mac_test
