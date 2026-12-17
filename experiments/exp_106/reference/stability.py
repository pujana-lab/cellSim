"""Posterior-stability diagnostics between successive ABC-SMC generations.

Quantities (8): log10 d, log10 xi, delta_low, delta_high, nu, log10 mu_TP53, log10 mu_BRCA1, log10(nu/d).
For generations g-1 and g and each quantity:
  * weighted two-sample KS distance D.
  * Monte Carlo reference for D: B draws of two independent samples of sizes ESS_{g-1} and ESS_g (rounded) from the pooled
    weighted distribution (equal mixture of the two weighted empirical distributions); KS_null_q95 = 95th percentile.
    This calibrates D for the effective sample sizes: with ESS ~100, differences of D ~0.19 arise from sampling alone.
  * weighted medians m_{g-1}, m_g and their Monte Carlo standard errors from B weighted bootstrap resamples
    (N particles drawn with probabilities equal to the weights, which reflects weight degeneracy).
  * pass if D <= KS_null_q95 and |m_g - m_{g-1}| <= 2 * sqrt(SE_{g-1}^2 + SE_g^2).
A transition is 'stable' when all 8 quantities pass. The driver stops after the requested number of consecutive stable
transitions. An acceptance rate below the configured floor (default 2%) stops sampling and is reported as a computational
limitation, not as convergence.
"""
import numpy as np, pandas as pd
from common import NAMES, derived

QUANTITIES = NAMES + ['log10_mu_tp53', 'log10_mu_brca1', 'log10_nu_over_d']


def table(df):
    th = df[NAMES].values; D = derived(th); out = {k: df[k].values for k in NAMES}; out.update(D); return out


def wmedian(x, w):
    o = np.argsort(x); xs, ws = x[o], w[o] / w.sum(); c = np.cumsum(ws) - 0.5 * ws
    return float(np.interp(0.5, c, xs))


def wks(x1, w1, x2, w2):
    g = np.sort(np.concatenate([x1, x2]))
    def ecdf(x, w):
        o = np.argsort(x); xs = x[o]; cw = np.cumsum(w[o]) / w.sum()
        idx = np.searchsorted(xs, g, side='right'); return np.where(idx > 0, cw[np.maximum(idx - 1, 0)], 0.0)
    return float(np.max(np.abs(ecdf(x1, w1) - ecdf(x2, w2))))


def ks_unweighted(a, b):
    g = np.sort(np.concatenate([a, b]))
    fa = np.searchsorted(np.sort(a), g, side='right') / len(a); fb = np.searchsorted(np.sort(b), g, side='right') / len(b)
    return float(np.max(np.abs(fa - fb)))


def ess(w):
    w = w / w.sum(); return float(1 / (w ** 2).sum())


def compare(prev, cur, seed, B=1000):
    rng = np.random.default_rng(seed)
    w1 = prev.weight.values / prev.weight.sum(); w2 = cur.weight.values / cur.weight.sum()
    n1, n2 = max(2, int(round(ess(w1)))), max(2, int(round(ess(w2))))
    T1, T2 = table(prev), table(cur); rows = []
    for q in QUANTITIES:
        x1, x2 = T1[q], T2[q]
        D = wks(x1, w1, x2, w2)
        pool = np.concatenate([x1, x2]); pw = np.concatenate([w1, w2]) / 2
        null = np.array([ks_unweighted(rng.choice(pool, n1, p=pw), rng.choice(pool, n2, p=pw)) for _ in range(B)])
        m1, m2 = wmedian(x1, w1), wmedian(x2, w2)
        b1 = np.array([np.median(x1[rng.choice(len(x1), len(x1), p=w1)]) for _ in range(B)])
        b2 = np.array([np.median(x2[rng.choice(len(x2), len(x2), p=w2)]) for _ in range(B)])
        se = float(np.sqrt(b1.var() + b2.var()))
        rows.append(dict(quantity=q, ks=D, ks_null_q95=float(np.quantile(null, .95)), ks_pass=bool(D <= np.quantile(null, .95)),
                         median_prev=m1, median_cur=m2, median_shift=m2 - m1, mc_se_shift=se,
                         median_pass=bool(abs(m2 - m1) <= 2 * se), ess_prev=float(ess(w1)), ess_cur=float(ess(w2))))
    R = pd.DataFrame(rows); R['pass'] = R.ks_pass & R.median_pass
    return R


if __name__ == '__main__':
    import argparse, glob, os
    ap = argparse.ArgumentParser(description='Report posterior stability for all generations of a run directory')
    ap.add_argument('rundir'); a = ap.parse_args()
    gens = sorted(int(os.path.basename(f)[4:6]) for f in glob.glob(f'{a.rundir}/gen_[0-9][0-9].csv'))
    for g in gens[1:]:
        R = pd.read_csv(f'{a.rundir}/gen_{g:02d}_stability.csv')
        print(f'generation {g-1} -> {g}: all pass = {bool(R["pass"].all())}')
        print(R[['quantity', 'ks', 'ks_null_q95', 'median_shift', 'mc_se_shift', 'pass']].round(3).to_string(index=False))
