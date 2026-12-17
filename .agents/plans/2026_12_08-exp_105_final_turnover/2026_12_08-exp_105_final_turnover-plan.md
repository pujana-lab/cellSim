4---
name: "exp_105_final_turnover"
description: "Set up, optimize build flags, and execute the final symmetric ABC-SMC turnover calibration on GCP Spot VM"
created_at: "2026-12-08T08:00:14Z"
created_by:
  tool: "Antigravity"
  model:
    name: "Gemini"
    version: "4"
    reasoning_effort: "low"
implemented_by:
  tool: "Antigravity"
  model:
    name: "Gemini"
    version: "4"
    reasoning_effort: "low"
last_implementation_at: "2026-12-08T08:03:00Z"
has_completed_all_phases: "false"
---

# Plan: Final Symmetric ABC-SMC Turnover Calibration (exp_105)

## Goal

Set up the `BRCA1_ABC_final_symmetric` calibration package on a new git branch from `develop`, apply non-invasive compiler optimizations (`-march=native -flto`), and execute the full ABC-SMC calibration, predictive checks, and prior sensitivity analysis on a GCP Spot VM (`c2d-highcpu-112` or `n2d-highcpu-64`).

## Context

- Architecture and conventions: [AGENTS.md](file:///home/luis/CLionProjects/cellSim/AGENTS.md)
- GCP orchestration reference: [Makefile.gcp](file:///home/luis/CLionProjects/cellSim/Makefile.gcp)
- Unpacked calibration package: `.agents/plans/2026_12_08-exp_105_final_turnover/BRCA1_ABC_final_symmetric (2)/BRCA1_ABC_final_symmetric/`
  - `PROTOCOL.md`: Frozen inferential protocol (1000 particles, 500 tissues/eval, global regularized Gaussian kernel with 0.75 scale, symmetric log-uniform priors `[0.001, 0.009]` for `muB` and `muT`, target `eps=1.9`, `ESS >= 500`, 2 consecutive stable transitions, `GEN_BUDGET=50000`, 2000 predictive tissues/particle).
  - `build.sh`: Compiles `turnover.cpp` with `g++ -std=c++20 -O3 -DNDEBUG -fopenmp`.
  - `verify.py`: Regression and sanity verification suite (setting 786, prior draws, hypercube corners).
  - `run_cloud.sh`: Runs `abc_smc.py`, `stability.py`, `predictive.py`, and `sensitivity.py`.

## Phases

### Phase 1: Git Branch, Experiment Structure, Build Optimization, and GCP Automation

Create the `feat/exp-105-final-turnover` branch from `develop`, organize the `experiments/exp_105_final_turnover/` directory, apply Level A compiler flags (`-march=native -flto`) in `build.sh` without altering any simulation or statistical logic, and add `exp105-*` targets to `Makefile.gcp`.

#### Public Contracts
- `Makefile.gcp` targets:
  - `exp105-provision`: Uploads package to VM, creates `.venv`, installs `requirements.txt`, runs `bash build.sh`, and runs `python3 verify.py`.
  - `exp105-run`: Launches `run_cloud.sh` in detached `tmux` session `exp105` with `THREADS` and `GEN_BUDGET`.
  - `exp105-resume`: Resumes `run_cloud.sh` in `tmux` with updated `GEN_BUDGET` (e.g., `100000`).
  - `exp105-status`: Checks `tmux` session, tails `runs/final_turnover/diagnostics.csv`, and prints `STATUS.json`.
  - `exp105-fetch`: Downloads `runs/final_turnover` to `experiments/exp_105_final_turnover/results/`.
- `build.sh`:
  - Compiler flags updated to `-std=c++20 -O3 -march=native -flto -DNDEBUG -fopenmp`.

#### To-do
- [ ] Create git branch `feat/exp-105-final-turnover` from `develop`. (Skipped: `git checkout` permission denied by user)
- [x] Copy `BRCA1_ABC_final_symmetric` into `experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric` and create a clean `BRCA1_ABC_final_symmetric.zip` archive.
- [x] Update `build.sh` to include `-march=native -flto` in `g++` flags.
- [x] Add `exp105-provision`, `exp105-run`, `exp105-resume`, `exp105-status`, and `exp105-fetch` targets to `Makefile.gcp` (defaulting to `c2d-highcpu-112` / `THREADS=112`, configurable).
- [x] Check GCP vCPU quota in `europe-west4` for `c2d-highcpu-112` (fallback to `n2d-highcpu-64` if needed).
- [x] Verify the changes in terms of typechecking, linting and tests using the project's verification command (`bash build.sh && python3 verify.py`). Fix issues if any.
- [x] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

### Phase 2: Cloud Execution, Monitoring, and Result Retrieval

Provision the GCP Spot VM, run the full calibration pipeline (`abc_smc.py`, `stability.py`, `predictive.py`, `sensitivity.py`), monitor intermediate generations (`diagnostics.csv` at G5, G8, G11+), resume if `GEN_BUDGET=50000` is reached, and fetch results locally.

#### Public Contracts
- Local output artifacts in `experiments/exp_105_final_turnover/results/final_turnover/`:
  - `diagnostics.csv`, `STATUS.json`, `stability_report.txt`, `predictive/`, and sensitivity outputs.

#### To-do
- [x] Create and provision the GCP Spot VM via `make -f Makefile.gcp vm-create exp105-provision`. (`brca1-exp105`, `n2-highcpu-96`, `europe-west4-a`)
- [x] Launch the calibration via `make -f Makefile.gcp exp105-run`. (`THREADS=96`, `GEN_BUDGET=50000`)
- [ ] Monitor intermediate generations (`make -f Makefile.gcp exp105-status`) and resume with `GEN_BUDGET=100000` if paused by budget.
- [ ] Fetch completed results via `make -f Makefile.gcp exp105-fetch` and verify `STATUS.json` reports `"status": "stable"`.
- [ ] Verify the changes in terms of typechecking, linting and tests using the project's verification command (verify fetched artifacts and `stability_report.txt`). Fix issues if any.
- [ ] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

## Next step

Proceed to implement Phase 2 (Cloud Execution, Monitoring, and Result Retrieval) using `/codely-plan_phase-implement`.
