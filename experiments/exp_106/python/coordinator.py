"""Distributed ABC-SMC Coordinator: deterministic proposal generation, ordered commit, and HTTP/in-memory dispatch."""
from __future__ import annotations

import argparse
import http.server
import json
import os
import queue
import socketserver
import sys
import threading
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from abc_smc import (
    LOG_COLS,
    finalize_generation,
    global_kernel,
    kernel_mixture_density,
    settings_check,
    truncate,
)
from common import (
    AGES,
    NAMES,
    atomic_write_json,
    default_bin,
    physical,
    calib_tissue_id,
)


@dataclass
class ProposalBatch:
    gen: int
    seq: int
    sim_idx: int
    parent: int
    theta: List[float]
    tissue_id0: int
    physical_params: Dict[str, float]
    alpha: float


@dataclass
class ProposalResult:
    gen: int
    seq: int
    sim_idx: int
    wsse: float
    F: List[float]
    worker_id: str = ""
    error: Optional[str] = None


class Coordinator:
    """Deterministic proposal generator and ordered committer for distributed ABC-SMC."""

    def __init__(
        self,
        outdir: Path,
        analysis_id: int,
        master_seed: int = 20261202,
        n: int = 1000,
        tissues: int = 500,
        q: float = 0.5,
        fixed: Optional[Dict[str, float]] = None,
        target_eps: float = 1.9,
        ess_fraction: float = 0.5,
        gen_budget: int = 100000,
        max_gens: int = 25,
        min_acc: float = 0.02,
        stable_transitions: int = 2,
        stability_bootstrap: int = 1000,
        task_timeout: float = 600.0,
        prefetch: int = 32,
    ):
        self.outdir = Path(outdir)
        self.analysis_id = analysis_id
        self.master_seed = master_seed
        self.n = n
        self.tissues = tissues
        self.q = q
        self.fixed = fixed or {"alpha": 1e-5}
        self.target_eps = target_eps
        self.ess_fraction = ess_fraction
        self.gen_budget = gen_budget
        self.max_gens = max_gens
        self.min_acc = min_acc
        self.stable_transitions = stable_transitions
        self.stability_bootstrap = stability_bootstrap
        self.task_timeout = task_timeout
        self.prefetch = prefetch

        self._lock = threading.Lock()
        self._stop_event = threading.Event()
        self._gen_done_event = threading.Event()

        # Per-generation runtime state
        self._g = 0
        self._st: Dict[str, Any] = {}
        self._Pp = None
        self._wp = None
        self._L = None
        self._Linv = None
        self._logdet = 0.0
        self._low = np.zeros(len(NAMES))
        self._upp = np.ones(len(NAMES))
        self._gen_rng: Optional[np.random.Generator] = None
        self._next_seq = 0
        self._next_sim_idx = 0
        self._commit_seq = 1
        self._pending_batches: Dict[int, ProposalBatch] = {}
        self._prior_rejects: Dict[int, tuple] = {}
        self._pending_results: Dict[int, ProposalResult] = {}
        self._in_flight: Dict[int, tuple[ProposalBatch, float]] = {}
        self._ready_queue: queue.Queue[ProposalBatch] = queue.Queue()
        self._logf = None
        self._lpath: Optional[Path] = None
        self._spath: Optional[Path] = None

    def _init_generation(self, g: int) -> bool:
        """Initialize or resume generation g. Returns True if already complete."""
        self._g = g
        self._spath = self.outdir / f"gen_{g:02d}_state.json"
        self._lpath = self.outdir / f"gen_{g:02d}_proposals.csv"

        if g == 0:
            self._Pp = None
            self._wp = None
            eps = float("inf")
            sim_index0 = 0
        else:
            prev = pd.read_csv(self.outdir / f"gen_{g-1:02d}.csv", float_precision="round_trip")
            self._Pp = prev[NAMES].values
            self._wp = prev.weight.values / prev.weight.sum()
            eps = max(self.target_eps, float(np.quantile(prev.wsse.values, self.q)))
            self._L, self._Linv, self._logdet = global_kernel(self._Pp, self._wp)
            pst = json.load(open(self.outdir / f"gen_{g-1:02d}_state.json"))
            sim_index0 = pst["sim_index0"] + pst["n_sim"]

        if self._spath.exists():
            self._st = json.load(open(self._spath))
        else:
            bg = np.random.PCG64(np.random.SeedSequence([self.master_seed, g]))
            self._st = dict(
                gen=g,
                eps=eps,
                sim_index0=sim_index0,
                n_sim=0,
                n_prior_reject=0,
                seq=0,
                accepted=[],
                log_bytes=0,
                rng=bg.state,
                complete=False,
            )
            atomic_write_json(self._spath, self._st)

        if self._st["complete"]:
            return True

        assert self._st["sim_index0"] == sim_index0 and (self._st["eps"] == eps or g == 0)
        bg = np.random.PCG64()
        bg.state = self._st["rng"]
        self._gen_rng = np.random.Generator(bg)

        if self._st["log_bytes"] and (
            not self._lpath.exists() or self._lpath.stat().st_size < self._st["log_bytes"]
        ):
            raise RuntimeError("proposal log shorter than checkpoint")
        truncate(self._lpath, self._st["log_bytes"])
        new_log = not self._lpath.exists() or self._st["log_bytes"] == 0
        self._logf = open(self._lpath, "a")
        if new_log:
            self._logf.write(",".join(LOG_COLS) + "\n")
            self._logf.flush()

        self._next_seq = self._st["seq"]
        self._next_sim_idx = self._st["n_sim"]
        self._commit_seq = self._st["seq"] + 1
        self._pending_batches.clear()
        self._prior_rejects.clear()
        self._pending_results.clear()
        self._in_flight.clear()
        while not self._ready_queue.empty():
            try:
                self._ready_queue.get_nowait()
            except queue.Empty:
                break
        self._gen_done_event.clear()
        self._refill_queue()
        return False

    def _refill_queue(self) -> None:
        """Generate proposals deterministically up to prefetch + in_flight."""
        while (
            not self._gen_done_event.is_set()
            and len(self._pending_batches) < self.prefetch
            and self._next_sim_idx < self.gen_budget
        ):
            self._next_seq += 1
            seq = self._next_seq
            if self._g == 0:
                parent = -1
                th = self._low + self._gen_rng.random(len(NAMES)) * (self._upp - self._low)
            else:
                parent = int(self._gen_rng.choice(len(self._Pp), p=self._wp))
                th = self._Pp[parent] + self._L @ self._gen_rng.standard_normal(len(NAMES))

            if not (np.all(th >= self._low) and np.all(th <= self._upp)):
                self._prior_rejects[seq] = (parent, [float(x) for x in th])
                continue

            sim_idx = self._next_sim_idx
            self._next_sim_idx += 1
            tid = calib_tissue_id(self.analysis_id, self._st["sim_index0"] + sim_idx, self.tissues)
            p_dict = {k: float(v) for k, v in physical(th).items()}
            batch = ProposalBatch(
                gen=self._g,
                seq=seq,
                sim_idx=sim_idx,
                parent=parent,
                theta=[float(x) for x in th],
                tissue_id0=int(tid),
                physical_params=p_dict,
                alpha=float(self.fixed["alpha"]),
            )
            self._pending_batches[seq] = batch
            self._ready_queue.put(batch)

    def next_batch(self, timeout: float = 0.5) -> Optional[ProposalBatch]:
        """Get next proposal batch for a worker, re-queuing timed-out tasks if needed."""
        with self._lock:
            if self._gen_done_event.is_set():
                return None
            now = time.time()
            for seq, (batch, ts) in list(self._in_flight.items()):
                if now - ts > self.task_timeout:
                    del self._in_flight[seq]
                    self._ready_queue.put(batch)
            self._refill_queue()

        try:
            batch = self._ready_queue.get(timeout=timeout)
        except queue.Empty:
            return None

        with self._lock:
            if self._gen_done_event.is_set() or batch.gen != self._g or batch.seq < self._commit_seq:
                return None
            self._in_flight[batch.seq] = (batch, time.time())
            return batch

    def submit_result(self, res: ProposalResult) -> None:
        """Accept a worker result and commit in strict seq order."""
        with self._lock:
            if res.gen != self._g or self._gen_done_event.is_set():
                return
            self._in_flight.pop(res.seq, None)
            if res.error is not None:
                # Re-queue failed proposal
                batch = self._pending_batches.get(res.seq)
                if batch is not None:
                    self._ready_queue.put(batch)
                return
            if res.seq not in self._pending_results and res.seq >= self._commit_seq:
                self._pending_results[res.seq] = res
            self._commit_in_order()
            self._refill_queue()

    def _commit_in_order(self) -> None:
        """Commit prior rejects and simulated results strictly in seq order."""
        while not self._gen_done_event.is_set():
            seq = self._commit_seq
            if seq in self._prior_rejects:
                parent, th = self._prior_rejects.pop(seq)
                self._st["seq"] = seq
                self._st["n_prior_reject"] += 1
                self._logf.write(
                    ",".join(
                        [str(self._g), str(seq), "prior_reject", str(parent)]
                        + [repr(float(x)) for x in th]
                        + [""] * (2 + len(AGES))
                        + ["0", ""]
                    )
                    + "\n"
                )
                self._commit_seq += 1
                continue

            if seq not in self._pending_results:
                break

            res = self._pending_results.pop(seq)
            batch = self._pending_batches.pop(seq)
            th = np.array(batch.theta, dtype=float)
            F = np.array(res.F, dtype=float)
            wsse = float(res.wsse)
            tid = batch.tissue_id0
            parent = batch.parent

            self._st["seq"] = seq
            self._st["n_sim"] += 1
            accepted = wsse <= self._st["eps"]
            wr: Any = ""
            if accepted:
                wr = (
                    1.0
                    if self._g == 0
                    else 1.0 / kernel_mixture_density(th, self._Pp, self._wp, self._Linv, self._logdet)
                )
                r = dict(zip(NAMES, map(float, th)))
                r.update(
                    weight_raw=wr,
                    wsse=wsse,
                    tissue_id0=int(tid),
                    parent=parent,
                    seq=seq,
                )
                r.update({f"F{x}": float(F[i]) for i, x in enumerate(AGES)})
                self._st["accepted"].append(r)

            self._logf.write(
                ",".join(
                    [str(self._g), str(seq), "simulated", str(parent)]
                    + [repr(float(x)) for x in th]
                    + [str(int(tid)), repr(wsse)]
                    + [repr(float(x)) for x in F]
                    + [str(int(accepted)), repr(wr) if wr != "" else ""]
                )
                + "\n"
            )
            self._logf.flush()
            os.fsync(self._logf.fileno())
            self._st["log_bytes"] = self._lpath.stat().st_size
            self._st["rng"] = self._gen_rng.bit_generator.state
            atomic_write_json(self._spath, self._st)

            self._commit_seq += 1
            if len(self._st["accepted"]) >= self.n or self._st["n_sim"] >= self.gen_budget:
                self._gen_done_event.set()
                break

    def run_with_local_workers(self, workers: List[Any]) -> int:
        """Run ABC-SMC using in-memory worker objects (e.g. for testing or single-node)."""
        self.outdir.mkdir(parents=True, exist_ok=True)
        if (self.outdir / "STATUS.json").exists():
            return 0

        for g in range(self.max_gens):
            already_complete = self._init_generation(g)
            if not already_complete:
                threads = []
                for w in workers:
                    t = threading.Thread(target=self._local_worker_loop, args=(w,), daemon=True)
                    t.start()
                    threads.append(t)

                while not self._gen_done_event.is_set():
                    time.sleep(0.01)

                for t in threads:
                    t.join(timeout=2.0)

                self._logf.close()
                if len(self._st["accepted"]) >= self.n:
                    self._st["complete"] = True
                    atomic_write_json(self._spath, self._st)
                else:
                    return 2

            dummy_args = argparse.Namespace(
                master_seed=self.master_seed,
                stability_bootstrap=self.stability_bootstrap,
            )
            D = finalize_generation(self.outdir, g, self._st, dummy_args, self._low, self._upp, self.n)
            last = D.iloc[-1]
            status = None
            if g > 0 and last["acc_rate"] < self.min_acc and last["eps"] > self.target_eps:
                status = dict(
                    status="acceptance_below_floor",
                    generation=g,
                    note="computational limitation: acceptance rate below floor; NOT evidence of convergence",
                )
            elif (
                g >= self.stable_transitions
                and "stable" in D
                and D["stable"].tail(self.stable_transitions).fillna(False).astype(bool).all()
                and (D.eps.tail(self.stable_transitions + 1) <= self.target_eps).all()
                and (D.ess_pct.tail(self.stable_transitions + 1) >= 100 * self.ess_fraction).all()
            ):
                status = dict(
                    status="stable",
                    generation=g,
                    note=f"operational stability: {self.stable_transitions} consecutive fixed-target transitions; not proof of convergence",
                )
            elif g == self.max_gens - 1:
                status = dict(status="max_generations", generation=g)
            if status:
                atomic_write_json(self.outdir / "STATUS.json", status)
                return 0
        return 0

    def _local_worker_loop(self, worker: Any) -> None:
        while not self._gen_done_event.is_set():
            batch = self.next_batch(timeout=0.05)
            if batch is None:
                continue
            res = worker.evaluate(batch)
            self.submit_result(res)


class _ThreadedHTTPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
    daemon_threads = True


def serve_coordinator(coord: Coordinator, host: str = "0.0.0.0", port: int = 8765) -> int:
    """Run HTTP coordinator server for multi-node workers."""

    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: Any) -> None:
            return

        def do_GET(self) -> None:
            if self.path == "/health":
                self._send_json(200, {"status": "ok", "gen": coord._g})
            elif self.path == "/next_batch":
                batch = coord.next_batch(timeout=0.5)
                if batch is None:
                    self._send_json(204, {})
                else:
                    self._send_json(200, asdict(batch))
            else:
                self._send_json(404, {"error": "not found"})

        def do_POST(self) -> None:
            if self.path == "/submit_result":
                length = int(self.headers.get("Content-Length", "0"))
                body = json.loads(self.rfile.read(length).decode("utf-8"))
                res = ProposalResult(**body)
                coord.submit_result(res)
                self._send_json(200, {"status": "accepted"})
            else:
                self._send_json(404, {"error": "not found"})

        def _send_json(self, code: int, payload: Dict[str, Any]) -> None:
            data = json.dumps(payload).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            if code != 204:
                self.wfile.write(data)

    server = _ThreadedHTTPServer((host, port), Handler)
    srv_thread = threading.Thread(target=server.serve_forever, daemon=True)
    srv_thread.start()

    try:
        coord.outdir.mkdir(parents=True, exist_ok=True)
        if (coord.outdir / "STATUS.json").exists():
            return 0
        for g in range(coord.max_gens):
            already_complete = coord._init_generation(g)
            if not already_complete:
                while not coord._gen_done_event.is_set():
                    time.sleep(0.1)
                coord._logf.close()
                if len(coord._st["accepted"]) >= coord.n:
                    coord._st["complete"] = True
                    atomic_write_json(coord._spath, coord._st)
                else:
                    return 2
            dummy_args = argparse.Namespace(
                master_seed=coord.master_seed,
                stability_bootstrap=coord.stability_bootstrap,
            )
            D = finalize_generation(coord.outdir, g, coord._st, dummy_args, coord._low, coord._upp, coord.n)
            last = D.iloc[-1]
            status = None
            if g > 0 and last["acc_rate"] < coord.min_acc and last["eps"] > coord.target_eps:
                status = dict(status="acceptance_below_floor", generation=g)
            elif (
                g >= coord.stable_transitions
                and "stable" in D
                and D["stable"].tail(coord.stable_transitions).fillna(False).astype(bool).all()
                and (D.eps.tail(coord.stable_transitions + 1) <= coord.target_eps).all()
                and (D.ess_pct.tail(coord.stable_transitions + 1) >= 100 * coord.ess_fraction).all()
            ):
                status = dict(status="stable", generation=g)
            elif g == coord.max_gens - 1:
                status = dict(status="max_generations", generation=g)
            if status:
                atomic_write_json(coord.outdir / "STATUS.json", status)
                return 0
        return 0
    finally:
        server.shutdown()
        server.server_close()


def main() -> int:
    ap = argparse.ArgumentParser(description="Distributed ABC-SMC Coordinator")
    ap.add_argument("outdir")
    ap.add_argument("--analysis-id", type=int, required=True)
    ap.add_argument("--master-seed", type=int, default=20261202)
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--tissues", type=int, default=500)
    ap.add_argument("--q", type=float, default=0.5)
    ap.add_argument("--fixed", nargs="*", default=[])
    ap.add_argument("--target-eps", type=float, default=1.9)
    ap.add_argument("--ess-fraction", type=float, default=0.5)
    ap.add_argument("--gen-budget", type=int, default=100000)
    ap.add_argument("--max-gens", type=int, default=25)
    ap.add_argument("--min-acc", type=float, default=0.02)
    ap.add_argument("--stable-transitions", type=int, default=2)
    ap.add_argument("--stability-bootstrap", type=int, default=1000)
    ap.add_argument("--bin", default=None)
    ap.add_argument("--host", default="0.0.0.0")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--task-timeout", type=float, default=600.0)
    ap.add_argument("--prefetch", type=int, default=32)
    a = ap.parse_args()

    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    a.threads = None
    s = settings_check(a, outdir)
    coord = Coordinator(
        outdir=outdir,
        analysis_id=a.analysis_id,
        master_seed=a.master_seed,
        n=a.n,
        tissues=a.tissues,
        q=a.q,
        fixed=s["fixed"],
        target_eps=a.target_eps,
        ess_fraction=a.ess_fraction,
        gen_budget=a.gen_budget,
        max_gens=a.max_gens,
        min_acc=a.min_acc,
        stable_transitions=a.stable_transitions,
        stability_bootstrap=a.stability_bootstrap,
        task_timeout=a.task_timeout,
        prefetch=a.prefetch,
    )
    return serve_coordinator(coord, host=a.host, port=a.port)


if __name__ == "__main__":
    sys.exit(main())
