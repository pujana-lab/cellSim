---
name: "distributed_multinode_abc_smc"
description: "Preserve and fetch exp_105 calibration data (G00-G06), implement an infrastructure-agnostic distributed multi-worker ABC-SMC engine with mathematical equivalence verification, and provide deployment scripts for both IDIBELL HPC (SLURM) and cloud fallback."
created_at: "2026-12-09T09:06:00Z"

created_by:
  tool: "Antigravity"
  model:
    name: "Gemini"
    version: "3.8 Flash"
    reasoning_effort: "low"
---

# Plan: Distributed Multi-Node ABC-SMC Engine (IDIBELL HPC / Cloud Agnostic)

## Goal

Preserve and retrieve the existing calibration state (G00–G06) from `brca1-exp105`, implement an infrastructure-agnostic coordinator-worker parallelization engine for ABC-SMC that evaluates proposals across multiple nodes without altering the underlying C++ simulation or statistical protocol, verify deterministic and distributional equivalence, and provide deployment scripts targeting the IDIBELL HPC cluster (SLURM) with cloud fallback.

## Context

- Core domain rules and architecture: [AGENTS.md](file:///home/luis/CLionProjects/cellSim/AGENTS.md)
- Frozen calibration protocol: [PROTOCOL.md](file:///home/luis/CLionProjects/cellSim/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/PROTOCOL.md)
- Single-machine orchestration: [abc_smc.py](file:///home/luis/CLionProjects/cellSim/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/python/abc_smc.py), [common.py](file:///home/luis/CLionProjects/cellSim/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/python/common.py)
- C++ turnover simulation entrypoint: [turnover.cpp](file:///home/luis/CLionProjects/cellSim/experiments/exp_105_final_turnover/BRCA1_ABC_final_symmetric/turnover.cpp)
- GCP infrastructure reference: [Makefile.gcp](file:///home/luis/CLionProjects/cellSim/Makefile.gcp)

## Phases

### Phase 1: Retrieve and Secure Existing exp_105 Calibration Data (G00–G06)

Safeguard the active run on `brca1-exp105` by enabling systemd user lingering to prevent session teardown, taking a remote backup snapshot of `runs/final_turnover`, downloading the full checkpoint package to local storage, and verifying checkpoint consistency across all completed generations.

#### Public Contracts
- Remote artifact preservation:
  - Remote snapshot: `~/BRCA1_ABC_final_symmetric/runs/final_turnover_backup_g06` on `brca1-exp105`.
- Local storage destination:
  - `experiments/exp_105_final_turnover/results/final_turnover/` containing `diagnostics.csv`, `gen_00` to `gen_05` full summaries/CSVs, and the in-progress `gen_06_state.json` (at particle 809/1000).

#### To-do
- [ ] Enable systemd user lingering on `brca1-exp105` via `sudo loginctl enable-linger luis`.
- [ ] Create an immutable remote snapshot of `runs/final_turnover` on the VM before any operation.
- [ ] Fetch the complete run directory from `brca1-exp105` to `experiments/exp_105_final_turnover/results/final_turnover/` via `make -f Makefile.gcp exp105-fetch VM_NAME=brca1-exp105`.
- [ ] Validate checkpoint file integrity locally (ensure `gen_06_state.json` particle count matches proposal rows and `log_bytes` synchronizes with `gen_06_proposals.csv`).
- [ ] Verify the changes in terms of typechecking, linting and tests using the project's verification command. Fix issues if any.
- [ ] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

### Phase 2: Infrastructure-Agnostic Distributed ABC-SMC Engine & Equivalence Test Suite

Design and implement a decoupled coordinator-worker execution framework where the proposal generator deterministically produces candidate parameters and assigned tissue ID namespaces, while stateless workers simulate proposals in parallel using bounded thread pools. Build an automated equivalence test suite ensuring identical results between single-process and multi-worker execution.

#### Public Contracts
- New application service / modules:
  - `python/coordinator.py`:
    - `ProposalBatch`: Container holding assigned `seq`, `parent`, $\theta$ in unit coordinates, `tissue_id0`, and physical parameters.
    - `ProposalResult`: Container holding `seq`, `wsse`, $F_a$ vector, and accepted flag.
    - `Coordinator`: Pre-generates candidate batches according to generation RNG stream, tracks in-flight tasks, computes importance weights upon acceptance, and manages atomic state transitions into `gen_XX_state.json`.
  - `python/worker.py`:
    - Stateless worker interface: receives `ProposalBatch`, invokes `./turnover` binary with dedicated thread limits (e.g., 8–16 threads), and returns `ProposalResult`.
    - Communication protocol: Supports both direct in-memory queues (for local multi-process testing) and lightweight TCP/HTTP/socket transport (for multi-node execution).
- Test suites:
  - `tests/test_distributed_equivalence.py`:
    - `test_deterministic_sequence_order`: verifies that candidate $\theta$ draws and tissue IDs match `abc_smc.py` sequence bit-for-bit.
    - `test_mini_calibration_equivalence`: runs a miniature ABC-SMC problem ($N=30$, $M=20$, 2 generations) under single-process and multi-worker modes, verifying identical accepted parameter values and summary weights.
    - `test_worker_fault_tolerance`: tests coordinator timeout and task re-dispatch if a worker disconnects or crashes mid-proposal.

#### To-do
- [ ] Implement `ProposalBatch`, `ProposalResult`, and the deterministic coordinator logic in `python/coordinator.py`.
- [ ] Implement the stateless multi-threaded execution worker in `python/worker.py`.
- [ ] Add the regression test suite `tests/test_distributed_equivalence.py` to validate bit-for-bit equivalence on fixed master seeds.
- [ ] Ensure full backward compatibility with existing single-node `abc_smc.py` CLI arguments and checkpoint schemas.
- [ ] Verify the changes in terms of typechecking, linting and tests using the project's verification command (`python3 -m unittest discover tests`). Fix issues if any.
- [ ] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

### Phase 3: Generic Cluster Deployment (IDIBELL SLURM HPC & Cloud Fallback) and Resume

Provide standard execution adapters for the IDIBELL HPC cluster (using SLURM array jobs) and multi-VM cloud fallback, configure shared-storage coordination, and test seamless resumption of the calibration from the G06 checkpoint.

#### Public Contracts
- HPC deployment scripts:
  - `scripts/slurm/launch_coordinator.sh`: Launches the coordinator on a submission or compute node.
  - `scripts/slurm/worker_array.slurm`: SLURM batch script (`#SBATCH --array=1-N --cpus-per-task=32`) allocating worker instances across IDIBELL compute nodes.
- Cloud / Generic cluster adapters:
  - `scripts/cluster_run.sh`: Unified entrypoint taking coordinator address and worker configuration.
  - Updated `Makefile.gcp`: generic multi-VM targets (`cluster-create`, `cluster-run`, `cluster-status`, `cluster-fetch`).

#### To-do
- [ ] Create SLURM cluster deployment scripts (`launch_coordinator.sh`, `worker_array.slurm`) tailored for institutional HPC environments with shared filesystem access.
- [ ] Add cloud fallback targets to `Makefile.gcp` for provisioning and orchestrating multiple Spot VMs across availability zones.
- [ ] Implement automated checkpoint resumption validating that loading `gen_06_state.json` seamlessly continues particle collection up to $N=1000$ and triggers G07.
- [ ] Document cluster setup, prerequisites (Python virtual environment, shared filesystem or network ports), and execution instructions in `experiments/exp_105_final_turnover/DISTRIBUTED_README.md`.
- [ ] Verify the changes in terms of typechecking, linting and tests using the project's verification command. Fix issues if any.
- [ ] STOP. Present the changes to the user for review and suggest commit messages. Do NOT proceed to the next phase until the user explicitly asks.

## Next step

Proceed to implement Phase 1 by executing `/codely-plan_phase-implement .agents/plans/2026_12_09-distributed_multinode_abc_smc/2026_12_09-distributed_multinode_abc_smc-plan.md` to retrieve and secure the active calibration data from `brca1-exp105`.
