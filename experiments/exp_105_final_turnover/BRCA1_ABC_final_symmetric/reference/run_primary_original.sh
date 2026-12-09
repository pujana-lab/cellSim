#!/usr/bin/env bash
# Primary ABC-SMC calibration (agreed design) + posterior predictive check with 1,000 fresh tissues per final particle.
# Resumable: if interrupted (Ctrl-C, sleep, power loss), run the same command again.
#   usage: scripts/run_primary.sh [OUTDIR]     (default: runs/primary)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${1:-$ROOT/runs/primary}"
export BRCA1_ONSET_BIN="${BRCA1_ONSET_BIN:-$ROOT/build/run_bootstrapping}"
PY="${PYTHON:-python3}"
"$PY" "$ROOT/python/abc_smc.py" "$OUT" --analysis-id 1 --n 200 --tissues 200 --q 0.5 \
      --stable-transitions 2 --min-acc 0.02 --max-gens 25
G=$("$PY" -c "import json,sys; print(json.load(open(sys.argv[1]))['generation'])" "$OUT/STATUS.json")
cat "$OUT/STATUS.json"; echo
"$PY" "$ROOT/python/predictive.py" "$OUT/gen_$(printf %02d "$G").csv" "$OUT/predictive_1000_tissues.csv" --analysis-id 1 --tissues 1000
"$PY" "$ROOT/python/stability.py" "$OUT" > "$OUT/stability_report.txt"
echo "Done: $OUT"
