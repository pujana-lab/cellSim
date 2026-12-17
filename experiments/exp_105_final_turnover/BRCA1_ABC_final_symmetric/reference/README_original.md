# BRCA1-ONSET: revised turnover model — ABC-SMC

Candidate production package, 4 December 2026. Linux x86-64/ARM64 with GCC C++20 and OpenMP; Python 3.10+ and NumPy/pandas. Windows: WSL2 Ubuntu or a Linux cloud VM. No external CellSim checkout is required. The exact source tree from the final LHS is bundled. Do not mix outputs with older model calibrations.

## Quick start (Ubuntu/Debian)

```bash
sudo apt-get update
sudo apt-get install -y build-essential python3 python3-venv unzip tmux
unzip BRCA1_ONSET_ABC_turnover.zip
cd BRCA1_ONSET_ABC_turnover
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash build.sh
python verify.py
```

Use a persistent local SSD for the working directory (not a network-synced folder). `verify.py` checks 40 historical tissues, same-run equivalence at 1/4 OpenMP threads, lineage diagnostics and prior constraints. On another standard-library/compiler combination, exact stochastic replay may differ; if the replay check fails, stop and inspect before production rather than suppressing it. Use the same binary and dependency versions throughout an analysis.

### Production (400 particles, 500 tissues per evaluation)

```bash
tmux new -s brca1
source .venv/bin/activate
THREADS=32 bash run_cloud.sh 2>&1 | tee -a cloud.log
```

Replace 32 by the CPU threads actually assigned to the VM/job; default if omitted is `nproc`. Start with physical cores, then benchmark if simultaneous multithreading helps. OpenMP distributes independent tissues dynamically; no GPU is required. Python proposals remain sequential to preserve the original algorithm and checkpoints. BLAS is limited to one thread. Do not launch multiple instances of the same analysis. Use a single machine for this package, not multiple nodes sharing a directory. No measured claim of acceleration on Luis's hardware is made.

Detach tmux with Ctrl-B then D; reconnect with `tmux attach -t brca1`. Monitor from another shell using `tail -f cloud.log` and `cat runs/primary_turnover/diagnostics.csv`. After interruption run the identical command again. The engine and Python source hashes and numerical settings are checked on resume; do not rebuild or edit code mid-run. Changing only thread count is allowed. Checkpoints are written after every simulated proposal. A computation interrupted mid-proposal is repeated with the same ID and RNG state. Keep all run files together. Do not launch using an already used analysis ID in a different directory.

The default analysis ID is **200** (new namespace chosen for this package); test ID 201 is reserved. Before production check against the laboratory-wide namespace registry. Earlier LHS used 199, historical ABC used lower IDs. To choose another unused ID, set `ANALYSIS_ID` and use a new output directory; keep that ID unchanged for resume. ID partitions: `A*2^40 + proposal_index*T + k` for calibration, `A*2^40+2^39+i*1000+k` for predictive. G0 uses prior initialization; no screening result is reused as a particle.

## Statistical design

- 400 particles, 500 tissues per simulated proposal, 1,000 initial cells/capacity, 80 years.
- Six marginal clinical penetrance values (RRSO-censored Kuchenbaecker 2017); wSSE with CI widths / 3.92. Composition is not an ABC acceptance target.
- Independent U(0,1) coordinates, transformed to the ten physical parameters as in the final LHS (see MODEL.md). The uniform cube density cancels in weights; OLCM and proposal mixture density are evaluated in this same coordinate system. This is a deliberate coordinate change, not identical geometry to OLCM on physical parameters. No Jacobian is missing when working in unit coordinates. All physical parameters and derived quantities are exported.
- G0 tolerance infinity; thereafter unweighted median of accepted distances from previous generation. OLCM covariance about each previous particle using previous particles satisfying the new tolerance, weighted and regularized, as in the supplied code. Out-of-prior proposals are rejected before simulation. Weight of accepted proposal = reciprocal of weighted OLCM mixture density (constant prior in cube), normalized by generation.
- Stability: same supplied weighted KS / pooled null reference (ESS-rounded sample sizes), weighted median shift <= 2 combined bootstrap SE, 1,000 replicates, all monitored quantities pass in two consecutive transitions. Monitor ten physical parameters, delta0, xi, G (13 quantities). These are heuristic stability diagnostics, not proof of convergence or identifiability.
- Stop after completed population if simulation acceptance <2%, or after two stable transitions, or after 25 populations (G0–G24). Acceptance floor takes precedence. The first and last of these non-stability reasons are computational limits, not convergence. The acceptance denominator excludes prior-only rejections; these are logged separately. No within-generation acceptance-floor cutoff is added, so a difficult population may take substantial time. Pause externally if needed. The two unspecified amendments mentioned in discussion could not be separately identified; this package implements the rule in the supplied December 2 package, including the primary launcher's two consecutive transitions.
- Fresh posterior predictive: 1,000 tissues for every one of the final 400 weighted particles (400,000 total); predictive runs after the driver writes STATUS.json, regardless of which stopping reason was reached. Interpret non-stable final populations accordingly. Retains raw per-tissue records, weighted marginal penetrance summaries and weighted tumor-conditional frequencies. These intervals describe variation across posterior particles including finite simulation error, not independent clinical validation.

## Results to return

```bash
zip -r BRCA1_ONSET_ABC_turnover_results.zip runs/primary_turnover cloud.log
```

Keep `settings.json`, `STATUS.json`, diagnostics, every generation CSV, proposal log, state and stability file, and `predictive/` (one raw CSV per particle, summary, predictive JSON). Results may be large. For an interim review send `settings.json`, `diagnostics.csv` and latest completed generation CSV/stability CSV; keep raw state locally. Record VM CPU model, allocated CPUs, GCC and Python versions and pip freeze. If stopped manually before STATUS exists, do not label it a completed calibration; predictive is intentionally not automatically started from an incomplete run.

## Verification and limitations

See VERIFICATION.md. Full production inference has not been run in preparation. No benchmark on the target VM. The code only implements the heterogeneous primary calibration; a separately designed and equivalently calibrated sigma=0 analysis remains to be done. Founder diagnostics are added read-only to the historical simulation engine; the >=10% substantial-lineage threshold is a descriptive output and not a calibration criterion. Raw files also include first appearance, endpoint genotype counts, healthy population histories, actual threshold and annual detection lag. The model remains a 1,000-cell effective model; the previous 10^7-cell extension is not recalibrated by this package.
