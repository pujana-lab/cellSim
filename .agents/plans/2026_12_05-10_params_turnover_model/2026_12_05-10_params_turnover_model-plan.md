---
name: "10-params-turnover-model"
description: "Integrate the 10-parameter revised turnover model into a local feature branch with unit tests, and run the ABC-SMC calibration on GCP."
created_at: "2026-12-05T07:52:25Z"

created_by:
  tool: "Antigravity"
  model:
    name: "Gemini"
    version: "3.0"
    reasoning_effort: "low"
---

# Goal

Integrate the 10-parameter revised turnover model (`BRCA1_ONSET_ABC_turnover`) into a dedicated local branch of `cellSim` with unit tests, and execute the full ABC-SMC calibration and posterior predictive checks on the GCP Spot VM (`brca1-wide-prior`).

# Context

- Architecture and conventions: [AGENTS.md](file:///home/luis/CLionProjects/cellSim/AGENTS.md) (strict inward dependency: `application/` -> `domain/` -> `shared/`).
- New 10-parameter package: [reresultadosdelacalibracinabcsmc](file:///home/luis/CLionProjects/cellSim/experiments/exp_104_version_10_params/reresultadosdelacalibracinabcsmc) (`BRCA1_ONSET_ABC_turnover.zip`, `README.md`, `MODEL.md`, `VERIFICATION.md`, `run_cloud.sh`, `verify.py`).
- Core domain files to update:
  - [ICell.h](file:///home/luis/CLionProjects/cellSim/cell_scale/src/domain/ports/ICell.h)
  - [AgenticCell.h](file:///home/luis/CLionProjects/cellSim/cell_scale/src/domain/cell/AgenticCell.h) and [AgenticCell.cpp](file:///home/luis/CLionProjects/cellSim/cell_scale/src/domain/cell/AgenticCell.cpp)
  - [CellConfig.h](file:///home/luis/CLionProjects/cellSim/cell_scale/src/domain/cell/CellConfig.h)
  - [Tissue.h](file:///home/luis/CLionProjects/cellSim/cell_scale/src/domain/tissue/Tissue.h) and [Tissue.cpp](file:///home/luis/CLionProjects/cellSim/cell_scale/src/domain/tissue/Tissue.cpp)
- GCP automation: [Makefile.gcp](file:///home/luis/CLionProjects/cellSim/Makefile.gcp) (VM `brca1-wide-prior`, `e2-highcpu-32`, `europe-west4-a`, currently `TERMINATED`).

## Public contracts affected

- **Domain (`cell_scale/src/domain/`):**
  - `ICell` / `AgenticCell`: add `liveNoThrow()`, Poisson tumor expansion governed by `tau_T` ($G = 2^{1/\tau_T}$), and per-tissue log-normal `theta_D2` support.
  - `Tissue`: `O(N)` dead-cell compaction, `liveNoThrow()` execution path, `delta0` physiological turnover, and passive clonality tracking.
  - `CellConfig.h`: parameters for `tau_T`, `sigma_theta_D2`, `theta_D1`, `theta_D2`, and `kappa`.
- **Tests (`cell_scale/tests/`):** new unit test cases covering `delta0` neutrality, Poisson `tau_T` expansion, log-normal `theta_D2` heterogeneity, `liveNoThrow()` vs `live()` equivalence, `O(N)` `Tissue` compaction, and passive clonality tracking.
- **GCP Makefile (`Makefile.gcp`):** configurable variables/targets for `exp_104` (`BRCA1_ONSET_ABC_turnover.zip`, `run_cloud.sh`, and output directory).

# Phases

## Phase 1: Local branch, domain integration, and unit tests

Create a local feature branch, port the 10-parameter turnover mechanics from `BRCA1_ONSET_ABC_turnover/brca1_onset_abc/cpp/current/src/` into `cell_scale/src/`, and add unit tests in `cell_scale/tests/`.

- [ ] Create and switch to a new local branch (e.g., `feat/10-params-turnover-model`).
- [ ] Integrate domain changes (`CellConfig.h`, `ICell.h`, `AgenticCell.{h,cpp}`, `Tissue.{h,cpp}`) following `AGENTS.md` layer boundaries.
- [ ] Add unit tests in `cell_scale/tests/` for:
  - Physiological turnover `delta0` calculation and non-neoplastic-only targeting.
  - Poisson tumor expansion (`tau_T`) preserving mother cell and `founder_lineage_id`.
  - Log-normal inter-tissue `theta_D2` heterogeneity (mean and dispersion).
  - `liveNoThrow()` vs `live()` functional equivalence without throwing on cell death.
  - `O(N)` dead-cell compaction in `Tissue`.
  - Passive clonality tracking without perturbing simulation RNG streams.
- [ ] Verify the changes in terms of typechecking, linting and tests using the project's verification command (`cmake --build build && ctest --test-dir build --output-on-failure`). Fix issues if any.
- [ ] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

## Phase 2: GCP Makefile adaptation and remote ABC-SMC execution

Adapt `Makefile.gcp` for `BRCA1_ONSET_ABC_turnover.zip`, start `brca1-wide-prior`, validate the remote build, and launch `run_cloud.sh` in `tmux` with 32 threads.

- [ ] Update `Makefile.gcp` to support `BRCA1_ONSET_ABC_turnover.zip` (`ZIP_PATH`, `OUT_DIR`, `run_cloud.sh` execution, and status monitoring).
- [ ] Start `brca1-wide-prior` (`europe-west4-a`, `e2-highcpu-32`), upload `BRCA1_ONSET_ABC_turnover.zip`, run `build.sh` and `verify.py` remotely.
- [ ] Launch `run_cloud.sh` inside a detached `tmux` session (`THREADS=32`) and confirm initial generations are progressing.
- [ ] Verify the changes in terms of typechecking, linting and tests using the project's verification command. Fix issues if any.
- [ ] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

## Phase 3: Results retrieval, VM shutdown, and validation

Download the completed ABC-SMC, posterior predictive, and stability results from GCP, stop the VM, and verify output artifacts.

- [ ] Fetch remote `runs/` outputs into `experiments/exp_104_version_10_params/results/`.
- [ ] Stop `brca1-wide-prior` (`TERMINATED`) to avoid compute charges.
- [ ] Verify `STATUS.json`, `predictive.py`, and `stability.py` outputs are complete and consistent.
- [ ] Verify the changes in terms of typechecking, linting and tests using the project's verification command. Fix issues if any.
- [ ] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

# Next step

Implement Phase 1 by creating the local feature branch, integrating the 10-parameter turnover model into `cell_scale/src/`, and adding the unit test suite.
