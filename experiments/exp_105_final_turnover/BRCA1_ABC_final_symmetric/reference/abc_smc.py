"""ABC-SMC calibration of BRCA1-ONSET (five parameters), with exact checkpoint/resume.

Primary design (do not change without documenting): theta = (log10 d, log10 xi, delta_low, delta_high, nu);
uniform priors on these scales with delta_high > delta_low; mu_TP53 and mu_BRCA1 from (d, xi) via the neutral-mean
constraint; fixed theta_D1 = 2, theta_D2 = 5, kappa_BRCA1 = 2, alpha = 1e-5; RRSO-censored targets; N = 200 particles;
T = 200 tissues of 1,000 cells per proposal; tolerance eps_g = median of the previous generation's distances;
proposals from the optimal local covariance kernel (Filippi et al. 2013) in every generation g >= 1.

Checkpointing: after every simulated proposal the complete numpy bit-generator state, the proposal counters, the accepted
particles and the byte length of the proposal log are written atomically (gen_XX_state.json). Prior-rejected proposals are
re-drawn identically after a restart because the generator state is restored exactly; the proposal log is truncated to
the checkpointed length before continuing. Interrupting and resuming (at any point, including SIGKILL) reproduces an
uninterrupted run exactly (see tests/test_checkpoint.py). Run the same command again to resume.

Stopping: after each generation the posterior-stability diagnostics (stability.py) are computed against the previous
generation; sampling stops after --stable-transitions consecutive stable transitions (status 'stable'). If a generation's
acceptance rate is below --min-acc, sampling stops with status 'acceptance_below_floor' (a computational limitation, not
convergence). --max-gens caps the number of generations (status 'max_generations').
"""
import argparse, io, json, os, sys, time
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (NAMES, AGES, PRIMARY_LOW, PRIMARY_UPP, default_bin, simulate, calib_tissue_id, atomic_write_json,
                    atomic_write_text, parse_fixed)
import stability

LOG_COLS = ['gen', 'seq', 'kind', 'parent'] + NAMES + ['tissue_id0', 'wsse'] + [f'F{a}' for a in AGES] + ['accepted', 'weight_raw']
RESUMABLE_ONLY = {'max_seconds', 'stop_after_sims', 'threads', 'bin', 'outdir'}


def parse():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('outdir')
    ap.add_argument('--analysis-id', type=int, required=True, help='unique per independent analysis (tissue-id namespace)')
    ap.add_argument('--master-seed', type=int, default=20261202)
    ap.add_argument('--n', type=int, default=200); ap.add_argument('--tissues', type=int, default=200)
    ap.add_argument('--q', type=float, default=0.5, help='tolerance quantile of previous distances (0.5 = median)')
    ap.add_argument('--d-max', type=float, default=10 ** PRIMARY_UPP[0]); ap.add_argument('--xi-max', type=float, default=10 ** PRIMARY_UPP[1])
    ap.add_argument('--fixed', nargs='*', default=[], help='override fixed parameters, e.g. t2=4 (sensitivity analyses only)')
    ap.add_argument('--max-gens', type=int, default=25); ap.add_argument('--min-acc', type=float, default=0.02)
    ap.add_argument('--stable-transitions', type=int, default=1)
    ap.add_argument('--stability-bootstrap', type=int, default=1000)
    ap.add_argument('--bin', default=None); ap.add_argument('--threads', type=int, default=None)
    ap.add_argument('--max-seconds', type=float, default=None, help='pause cleanly after this wall time (resume later)')
    ap.add_argument('--stop-after-sims', type=int, default=None, help='testing: exit after this many simulated proposals')
    return ap.parse_args()


def settings_check(a, outdir):
    s = {k: v for k, v in vars(a).items() if k not in RESUMABLE_ONLY}
    s['fixed'] = parse_fixed(a.fixed); s['prior_low'] = PRIMARY_LOW.tolist()
    s['prior_upp'] = [float(np.log10(a.d_max)), float(np.log10(a.xi_max))] + PRIMARY_UPP[2:].tolist()
    s['rng_engine'] = 'wide (64-bit tissue ids, std::seed_seq)'; s['numpy_bitgen'] = 'PCG64'
    p = outdir / 'settings.json'
    if p.exists():
        old = json.load(open(p))
        diff = {k: (old.get(k), v) for k, v in s.items() if old.get(k) != v}
        if diff:
            raise SystemExit(f'settings differ from the existing run in {outdir}: {diff}')
    else:
        atomic_write_json(p, s)
    return s


def wcov_local(Pp, wp, wsse, eps, low, upp):
    sel = wsse <= eps; ws = wp[sel] / wp[sel].sum(); Ps = Pp[sel]; reg = np.diag((1e-3 * (upp - low)) ** 2)
    C = np.array([((Ps - t) * ws[:, None]).T @ (Ps - t) + reg for t in Pp])
    L = np.linalg.cholesky(C); logdet = 2 * np.log(np.diagonal(L, axis1=1, axis2=2)).sum(1)
    return C, np.linalg.inv(L), logdet


def kernel_mixture_density(th, Pp, wp, Linv, logdet):
    z = np.einsum('kij,kj->ki', Linv, th - Pp)
    return float(np.sum(wp * np.exp(-0.5 * (z ** 2).sum(1) - 0.5 * logdet - 0.5 * Pp.shape[1] * np.log(2 * np.pi))))


def truncate(path, nbytes):
    if path.exists():
        with open(path, 'r+b') as f:
            f.truncate(nbytes)


def finalize_generation(outdir, g, st, a, low, upp, N):
    """Idempotent: writes gen_XX.csv, gen_XX_summary.json and gen_XX_stability.csv from the saved state."""
    gpath = outdir / f'gen_{g:02d}.csv'
    acc = pd.DataFrame(st['accepted'])
    df = acc[NAMES + ['weight_raw', 'wsse', 'tissue_id0'] + [f'F{x}' for x in AGES]].copy()
    df.insert(len(NAMES), 'weight', df.weight_raw / df.weight_raw.sum()); df = df.drop(columns='weight_raw')
    if not gpath.exists():
        buf = io.StringIO(); df.to_csv(buf, index=False, float_format='%.17g'); atomic_write_text(gpath, buf.getvalue())
    df = pd.read_csv(gpath)
    sp = outdir / f'gen_{g:02d}_summary.json'
    if not sp.exists():
        w = df.weight.values; summ = dict(gen=g, eps=st['eps'], simulated=st['n_sim'], prior_rejected=st['n_prior_reject'],
                                          accepted=N, acc_rate=N / st['n_sim'], ess=float(1 / (w ** 2).sum()),
                                          ess_pct=float(100 / (w ** 2).sum() / N), wsse_median=float(df.wsse.median()),
                                          wsse_q25=float(df.wsse.quantile(.25)), wsse_q75=float(df.wsse.quantile(.75)),
                                          kernel='prior' if g == 0 else 'olcm', tissue_id_first=int(df.tissue_id0.min()))
        atomic_write_json(sp, summ)
    stp = outdir / f'gen_{g:02d}_stability.csv'
    if g > 0 and not stp.exists():
        R = stability.compare(pd.read_csv(outdir / f'gen_{g-1:02d}.csv'), df, seed=[a.master_seed, 7919, g], B=a.stability_bootstrap)
        buf = io.StringIO(); R.to_csv(buf, index=False, float_format='%.10g'); atomic_write_text(stp, buf.getvalue())
    # regenerate diagnostics.csv from all summaries (deterministic, idempotent)
    S = [json.load(open(p)) for p in sorted(outdir.glob('gen_[0-9][0-9]_summary.json'))]
    rows = []
    for s in S:
        f = outdir / f'gen_{s["gen"]:02d}_stability.csv'
        if f.exists():
            R = pd.read_csv(f); s = dict(s, stable=bool(R['pass'].all()), n_quantities_failing=int((~R['pass']).sum()))
        rows.append(s)
    buf = io.StringIO(); pd.DataFrame(rows).to_csv(buf, index=False, float_format='%.10g'); atomic_write_text(outdir / 'diagnostics.csv', buf.getvalue())
    return pd.DataFrame(rows)


def main():
    a = parse(); outdir = Path(a.outdir); outdir.mkdir(parents=True, exist_ok=True)
    s = settings_check(a, outdir); binary = default_bin(a.bin); fixed = s['fixed']
    low = np.array(s['prior_low']); upp = np.array(s['prior_upp']); N = a.n
    if (outdir / 'STATUS.json').exists():
        print('run already finished:', json.load(open(outdir / 'STATUS.json'))); return 0
    t0 = time.time(); sims_this_call = 0
    for g in range(a.max_gens):
        spath = outdir / f'gen_{g:02d}_state.json'; lpath = outdir / f'gen_{g:02d}_proposals.csv'
        gpath = outdir / f'gen_{g:02d}.csv'
        if g == 0:
            Pp = wp = None; eps = float('inf'); sim_index0 = 0
        else:
            prev = pd.read_csv(outdir / f'gen_{g-1:02d}.csv'); Pp = prev[NAMES].values; wp = prev.weight.values / prev.weight.sum()
            eps = float(np.quantile(prev.wsse.values, a.q))
            C, Linv, logdet = wcov_local(Pp, wp, prev.wsse.values, eps, low, upp)
            pst = json.load(open(outdir / f'gen_{g-1:02d}_state.json')); sim_index0 = pst['sim_index0'] + pst['n_sim']
        if spath.exists():
            st = json.load(open(spath))
        else:
            bg = np.random.PCG64(np.random.SeedSequence([a.master_seed, g]))
            st = dict(gen=g, eps=eps, sim_index0=sim_index0, n_sim=0, n_prior_reject=0, seq=0, accepted=[], log_bytes=0,
                      rng=bg.state, complete=False)
            atomic_write_json(spath, st)
        if not st['complete']:
            assert st['sim_index0'] == sim_index0 and (st['eps'] == eps or g == 0)
            bg = np.random.PCG64(); bg.state = st['rng']; rng = np.random.Generator(bg)
            truncate(lpath, st['log_bytes'])
            new_log = not lpath.exists() or st['log_bytes'] == 0
            logf = open(lpath, 'a')
            if new_log:
                logf.write(','.join(LOG_COLS) + '\n')
            while len(st['accepted']) < N:
                if a.max_seconds is not None and time.time() - t0 > a.max_seconds:
                    logf.close(); print(f'paused at generation {g} ({len(st["accepted"])}/{N} accepted)'); return 2
                if a.stop_after_sims is not None and sims_this_call >= a.stop_after_sims:
                    logf.close(); return 3
                st['seq'] += 1
                if g == 0:
                    parent = -1; th = low + rng.random(len(NAMES)) * (upp - low)
                else:
                    parent = int(rng.choice(len(Pp), p=wp)); th = rng.multivariate_normal(Pp[parent], C[parent])
                if not (np.all(th >= low) and np.all(th <= upp) and th[3] > th[2]):
                    st['n_prior_reject'] += 1
                    logf.write(','.join([str(g), str(st['seq']), 'prior_reject', str(parent)] + [repr(float(x)) for x in th] +
                                        [''] * (2 + len(AGES)) + ['0', '']) + '\n')
                    continue
                tid = calib_tissue_id(a.analysis_id, st['sim_index0'] + st['n_sim'], a.tissues)
                F, wsse, _ = simulate(binary, th, a.tissues, tid, fixed, a.threads)
                st['n_sim'] += 1; sims_this_call += 1
                accepted = wsse <= eps
                wr = ''
                if accepted:
                    wr = 1.0 if g == 0 else 1.0 / kernel_mixture_density(th, Pp, wp, Linv, logdet)
                    r = dict(zip(NAMES, map(float, th))); r.update(weight_raw=wr, wsse=wsse, tissue_id0=int(tid), parent=parent, seq=st['seq'])
                    r.update({f'F{x}': float(F[i]) for i, x in enumerate(AGES)}); st['accepted'].append(r)
                logf.write(','.join([str(g), str(st['seq']), 'simulated', str(parent)] + [repr(float(x)) for x in th] +
                                    [str(int(tid)), repr(wsse)] + [repr(float(x)) for x in F] + [str(int(accepted)), repr(wr) if wr != '' else '']) + '\n')
                logf.flush(); os.fsync(logf.fileno())
                st['log_bytes'] = lpath.stat().st_size; st['rng'] = rng.bit_generator.state
                atomic_write_json(spath, st)
            logf.close()
            st['complete'] = True; atomic_write_json(spath, st)
        D = finalize_generation(outdir, g, st, a, low, upp, N)
        last = D.iloc[-1]
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in last.to_dict().items()}), flush=True)
        status = None
        if g > 0 and last['acc_rate'] < a.min_acc:
            status = dict(status='acceptance_below_floor', generation=g,
                          note='computational limitation: acceptance rate below floor; NOT evidence of convergence')
        elif g >= a.stable_transitions and 'stable' in D and D['stable'].tail(a.stable_transitions).fillna(False).astype(bool).all():
            status = dict(status='stable', generation=g, note=f'{a.stable_transitions} consecutive stable transition(s)')
        elif g == a.max_gens - 1:
            status = dict(status='max_generations', generation=g)
        if status:
            atomic_write_json(outdir / 'STATUS.json', status); print(status); return 0
    return 0


if __name__ == '__main__':
    sys.exit(main())
