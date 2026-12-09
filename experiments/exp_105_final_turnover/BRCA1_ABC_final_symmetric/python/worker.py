"""Stateless ABC-SMC Worker: executes ProposalBatch via ./turnover and returns ProposalResult."""
from __future__ import annotations

import argparse
import json
import socket
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Optional

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import default_bin, simulate_physical
from coordinator import ProposalBatch, ProposalResult


class Worker:
    """Stateless worker that evaluates a ProposalBatch using the turnover binary."""

    def __init__(
        self,
        binary: Optional[str] = None,
        tissues: int = 500,
        threads: int = 8,
        worker_id: Optional[str] = None,
    ):
        self.binary = default_bin(binary)
        self.tissues = tissues
        self.threads = threads
        self.worker_id = worker_id or f"{socket.gethostname()}-{threads}t"

    def evaluate(self, batch: ProposalBatch) -> ProposalResult:
        try:
            F, wsse, _ = simulate_physical(
                self.binary,
                batch.physical_params,
                self.tissues,
                batch.tissue_id0,
                threads=self.threads,
                alpha=batch.alpha,
            )
            return ProposalResult(
                gen=batch.gen,
                seq=batch.seq,
                sim_idx=batch.sim_idx,
                wsse=float(wsse),
                F=[float(x) for x in F],
                worker_id=self.worker_id,
                error=None,
            )
        except Exception as exc:
            return ProposalResult(
                gen=batch.gen,
                seq=batch.seq,
                sim_idx=batch.sim_idx,
                wsse=float("inf"),
                F=[],
                worker_id=self.worker_id,
                error=str(exc),
            )


def run_http_worker(
    coordinator_url: str,
    worker: Worker,
    poll_interval: float = 0.2,
    max_idle_seconds: Optional[float] = None,
) -> int:
    """Poll coordinator over HTTP/JSON for ProposalBatch and submit ProposalResult."""
    base = coordinator_url.rstrip("/")
    last_work = time.time()

    while True:
        try:
            req = urllib.request.Request(f"{base}/next_batch", method="GET")
            with urllib.request.urlopen(req, timeout=10.0) as resp:
                if resp.status == 204:
                    if max_idle_seconds is not None and (time.time() - last_work) > max_idle_seconds:
                        return 0
                    time.sleep(poll_interval)
                    continue
                payload = json.loads(resp.read().decode("utf-8"))
        except (urllib.error.URLError, ConnectionError, OSError):
            if max_idle_seconds is not None and (time.time() - last_work) > max_idle_seconds:
                return 0
            time.sleep(poll_interval)
            continue

        last_work = time.time()
        batch = ProposalBatch(**payload)
        res = worker.evaluate(batch)

        data = json.dumps(
            {
                "gen": res.gen,
                "seq": res.seq,
                "sim_idx": res.sim_idx,
                "wsse": res.wsse,
                "F": res.F,
                "worker_id": res.worker_id,
                "error": res.error,
            }
        ).encode("utf-8")
        post_req = urllib.request.Request(
            f"{base}/submit_result",
            data=data,
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        try:
            with urllib.request.urlopen(post_req, timeout=10.0):
                pass
        except (urllib.error.URLError, ConnectionError, OSError):
            time.sleep(poll_interval)


def main() -> int:
    ap = argparse.ArgumentParser(description="Stateless Distributed ABC-SMC Worker")
    ap.add_argument("--coordinator-url", required=True, help="e.g. http://10.0.0.1:8765")
    ap.add_argument("--tissues", type=int, default=500)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--bin", default=None)
    ap.add_argument("--worker-id", default=None)
    ap.add_argument("--max-idle-seconds", type=float, default=30.0)
    a = ap.parse_args()

    w = Worker(binary=a.bin, tissues=a.tissues, threads=a.threads, worker_id=a.worker_id)
    return run_http_worker(a.coordinator_url, w, max_idle_seconds=a.max_idle_seconds)


if __name__ == "__main__":
    sys.exit(main())
