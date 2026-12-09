"""Equivalence and fault-tolerance tests for distributed ABC-SMC."""
import json
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PKG_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PKG_ROOT / "python"))

from common import NAMES
from coordinator import Coordinator, ProposalResult
from worker import Worker


class TestDistributedEquivalence(unittest.TestCase):
    def test_deterministic_sequence_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            coord = Coordinator(
                outdir=Path(tmp),
                analysis_id=99,
                master_seed=12345,
                n=10,
                tissues=10,
                prefetch=5,
            )
            coord.outdir.mkdir(parents=True, exist_ok=True)
            coord._init_generation(0)

            bg = np.random.PCG64(np.random.SeedSequence([12345, 0]))
            rng = np.random.Generator(bg)

            for _ in range(5):
                batch = coord.next_batch(timeout=1.0)
                self.assertIsNotNone(batch)
                expected_th = rng.random(len(NAMES))
                np.testing.assert_allclose(batch.theta, expected_th, rtol=0, atol=0)

    def test_mini_calibration_equivalence(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            seq_dir = tmp_path / "seq"
            dist_dir = tmp_path / "dist"

            cmd = [
                sys.executable,
                str(PKG_ROOT / "python" / "abc_smc.py"),
                str(seq_dir),
                "--analysis-id",
                "77",
                "--master-seed",
                "2026",
                "--n",
                "8",
                "--tissues",
                "10",
                "--max-gens",
                "2",
                "--stability-bootstrap",
                "20",
                "--threads",
                "2",
            ]
            subprocess.run(cmd, check=True, capture_output=True, text=True)

            coord = Coordinator(
                outdir=dist_dir,
                analysis_id=77,
                master_seed=2026,
                n=8,
                tissues=10,
                max_gens=2,
                stability_bootstrap=20,
                prefetch=4,
            )
            workers = [Worker(tissues=10, threads=2, worker_id=f"w{i}") for i in range(2)]
            rc = coord.run_with_local_workers(workers)
            self.assertEqual(rc, 0)

            for g in (0, 1):
                df_seq = pd.read_csv(seq_dir / f"gen_{g:02d}.csv", float_precision="round_trip")
                df_dist = pd.read_csv(dist_dir / f"gen_{g:02d}.csv", float_precision="round_trip")
                self.assertEqual(len(df_seq), len(df_dist))
                np.testing.assert_array_equal(df_seq["tissue_id0"].values, df_dist["tissue_id0"].values)
                np.testing.assert_allclose(df_seq["wsse"].values, df_dist["wsse"].values, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(df_seq["weight"].values, df_dist["weight"].values, rtol=1e-12, atol=1e-12)
                for col in NAMES:
                    np.testing.assert_allclose(df_seq[col].values, df_dist[col].values, rtol=0, atol=0)

    def test_worker_fault_tolerance(self):
        with tempfile.TemporaryDirectory() as tmp:
            coord = Coordinator(
                outdir=Path(tmp),
                analysis_id=55,
                master_seed=42,
                n=2,
                tissues=5,
                task_timeout=0.05,
                prefetch=1,
            )
            coord.outdir.mkdir(parents=True, exist_ok=True)
            coord._init_generation(0)

            b1 = coord.next_batch(timeout=1.0)
            self.assertIsNotNone(b1)
            # Simulate worker crash/error
            coord.submit_result(
                ProposalResult(
                    gen=b1.gen,
                    seq=b1.seq,
                    sim_idx=b1.sim_idx,
                    wsse=float("inf"),
                    F=[],
                    worker_id="dead",
                    error="simulated crash",
                )
            )
            # Should be re-queued and available again
            time.sleep(0.06)
            b_retry = coord.next_batch(timeout=1.0)
            self.assertIsNotNone(b_retry)
            self.assertEqual(b_retry.seq, b1.seq)


if __name__ == "__main__":
    unittest.main()
