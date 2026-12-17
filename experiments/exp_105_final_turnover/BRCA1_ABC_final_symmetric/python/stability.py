import numpy as np, pandas as pd
from common import NAMES, PHYSICAL, derived

QUANTITIES = PHYSICAL + ['delta0','xi','G','RD1','RD2']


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
        b1 = np.array([np.median(x1[rng.choice(len(x1), n1, p=w1)]) for _ in range(B)])
        b2 = np.array([np.median(x2[rng.choice(len(x2), n2, p=w2)]) for _ in range(B)])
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
