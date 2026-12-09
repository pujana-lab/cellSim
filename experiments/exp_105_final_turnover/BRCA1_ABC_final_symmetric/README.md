# BRCA1-ONSET final ABC-SMC package

Read `PROTOCOL.md` and `MODEL.md` before launching. Same revised turnover C++ simulator, independent genetic-rate priors, global regularized Gaussian kernel at covariance scale 0.75. Production settings are defined in `run_cloud.sh`. One main calibration, fresh PPC after operational stability, sensitivity reweighting. The historical sources and data in `reference/` are regression/reference only and do not determine the new priors or final particle acceptance.

## Mac verification (uses the already compiled previous simulator)

Extract under `~/Downloads` next to `BRCA1_ONSET_ABC_wide` (the previously verified package with `.venv` and `turnover`).

```bash
cd ~/Downloads/BRCA1_ABC_final_symmetric
THREADS=14 caffeinate -i bash run_mac_test.sh
```

This executes historical regression, 20 particles x 20 tissues in two populations, small fresh PPC and sensitivity. Test results are deliberately not scientific. `runs/mac_test` uses ID 263. No production files are touched. To run again, keep the same settings; no need to re-extract.

## Linux/cloud production (recommended)

```bash
cd BRCA1_ABC_final_symmetric
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
bash build.sh
python verify.py
THREADS=32 bash run_cloud.sh
```

Use the actual allocated vCPU count instead of 32; default is getconf. GCC with OpenMP and C++20 required. Preserve the compiled binary and environment for reproducible resume. Do not rebuild on resume because the engine hash is verified. Record GCC and Python versions, CPU allocation, pip freeze. The package includes source, not a platform-specific binary. Production defaults: analysis ID 262, master seed 20261208; confirm ID not already allocated before production. If moving to a different machine or changing engine, start a new namespace/run directory; do not reuse partially completed scientific runs with a different binary. The binary is unchanged from the old source, but cross-platform binary hashes differ.

## Production on Mac (possible but expensive)

Only after successful Mac verification:

```bash
cd ~/Downloads/BRCA1_ABC_final_symmetric
PYTHON=../BRCA1_ONSET_ABC_wide/.venv/bin/python \
BRCA1_ONSET_BIN=../BRCA1_ONSET_ABC_wide/turnover \
THREADS=14 caffeinate -i bash run_cloud.sh
```

Use one production machine, not two running the same namespace separately. `caffeinate` prevents idle sleep, not power-loss or lid-close shutdown. Do not run two processes on the same output directory. New production default path `runs/final_turnover`. To resume on the same machine, run exactly the same launch command. Checkpoint after each simulated proposal. At the 50,000 simulated-proposal generation budget the program exits with code 2 without claiming convergence. Review before resuming with `GEN_BUDGET=100000` (or an agreed larger number); this changes only an operational budget. The generation cap of 25 is a terminal non-stability status if reached without satisfying the rule. No PPC automatically for a non-stable status.

## Monitoring and return

```bash
cat runs/final_turnover/diagnostics.csv
ls -lht runs/final_turnover
```

`diagnostics.csv` updates after each completed population. Progress printed every 100 in-support simulations. `STATUS.json` is written only on terminal completion or generation cap. If paused in a partial population, there may be no status yet; keep state and log files. When complete, return:

```bash
zip -r BRCA1_final_results.zip runs/final_turnover PROTOCOL.md MODEL.md
```

For an intermediate review, send settings, diagnostics and the latest complete generation CSV/summary/stability CSV; keep the larger proposal logs, states and raw predictive results locally. Do not treat test results, paused populations or a cap-limited status as the definitive calibration. If explicitly requested after a cap-limited run, run `python python/predictive.py runs/final_turnover --threads ... --tissues 2000` with the same binary/environment and `python python/sensitivity.py runs/final_turnover`; the predictive report identifies the status.

## Contents

`turnover.cpp` and `brca1_onset_abc/` are the reference model sources; `python/common.py` defines prior transforms and the simulator adapter; `python/abc_smc.py` performs ABC-SMC; `python/stability.py` provides heuristic diagnostics; `python/predictive.py` runs fresh simulations; `python/sensitivity.py` reweights to nested prior alternatives; `verify.py` regression checks; `reference/` historical records. `VERIFICATION.md` records tests actually performed. Full production has not been run and performance at epsilon 1.9 remains untested.

Symmetric revision: both genetic-rate priors are iid log-uniform [.001,.009]. Verification corner simulations use ID 264; Linux smoke used ID 265. Production ID 262 and Mac test ID 263 are separate from the superseded package. The Mac test is not a scientific calibration. Save its results using `zip -r symmetric_mac_test_results.zip runs/mac_test PROTOCOL.md VERIFICATION.md`.
