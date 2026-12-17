# Distributed Multi-Node ABC-SMC (`exp_105_final_turnover`)

## Architecture

- **`python/coordinator.py`**: Deterministic proposal generator, strict `seq`-ordered committer, and HTTP/JSON server (`GET /next_batch`, `POST /submit_result`). Preserves bit-for-bit equivalence with single-node `python/abc_smc.py`.
- **`python/worker.py`**: Stateless worker that evaluates `ProposalBatch` via `./turnover` using dedicated OpenMP threads (`--threads`).

## Prerequisites

- Python 3.10+ with `numpy` and `pandas` (e.g., `.venv` in `BRCA1_ABC_final_symmetric/`).
- Compiled `./turnover` binary (`bash build.sh`).
- TCP connectivity between worker nodes and the coordinator port (default `8765`).

## 1. IDIBELL HPC (SLURM)

1. Start the coordinator (writes `coordinator_addr.txt` into `<outdir>`):
   ```bash
   bash scripts/slurm/launch_coordinator.sh runs/final_turnover 105 8765
   ```
2. Submit the worker array:
   ```bash
   mkdir -p logs
   sbatch scripts/slurm/worker_array.slurm runs/final_turnover 16
   ```

## 2. Cloud Multi-VM Fallback (GCP)

Using `Makefile.gcp` from the repository root:

```bash
make -f Makefile.gcp cluster-create VM_NAME=brca1-exp105
make -f Makefile.gcp cluster-run VM_NAME=brca1-exp105
make -f Makefile.gcp cluster-status VM_NAME=brca1-exp105
make -f Makefile.gcp cluster-fetch VM_NAME=brca1-exp105
```

## 3. Verification

Run the equivalence and fault-tolerance test suite from `BRCA1_ABC_final_symmetric/`:

```bash
python3 -m unittest discover -v tests
```
