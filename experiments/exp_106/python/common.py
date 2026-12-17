"""Turnover simulator adapter, unit-prior transform and disjoint 64-bit tissue namespaces."""
import math, os, subprocess, tempfile, json
from pathlib import Path
import numpy as np

PKG_ROOT = Path(__file__).resolve().parent.parent
AGES = [30, 40, 50, 60, 70, 80]
# RRSO-censored cumulative breast cancer risk, BRCA1 carriers (Kuchenbaecker et al., JAMA 2017)
OBS = np.array([4, 26, 46, 58, 65, 70.]); LO = np.array([2, 22, 41, 52, 56, 60.]); HI = np.array([7, 30, 52, 65, 73, 80.])
SIG = (HI - LO) / 3.92
PHYSICAL = ['beta', 'mu', 'delta_low', 'delta_high', 'nu', 'thetaD2']
NAMES = ['u_' + x for x in PHYSICAL]
PRIMARY_LOW = np.zeros(6); PRIMARY_UPP = np.ones(6)
FIXED = dict(alpha=1e-5, thetaD1=2.0, kappa=2.0, cap=0, tumor_fraction=0.05)
STRIDE=2**40
MAX_TISSUES_PER_BLOCK=1000

def default_bin(arg=None):
    b=Path(arg or os.environ.get('BRCA1_ONSET_BIN') or PKG_ROOT/'turnover').resolve()
    if not b.is_file(): raise SystemExit(f'engine not found: {b}')
    return str(b)

def physical(theta):
    u = np.asarray(theta)
    return dict(
        beta=5e-4 * 100 ** u[..., 0],                   # log-U[0.0005, 0.05]
        mu=2e-4 * 25 ** u[..., 1],                      # log-U[0.0002, 0.005]
        delta_low=0.003 * (3.5 / 0.003) ** u[..., 2],   # log-U[0.003, 3.5]
        delta_high=0.1 * 35 ** u[..., 3],               # log-U[0.1, 3.5]
        nu=0.05 + 0.55 * u[..., 4],                     # U[0.05, 0.60]
        thetaD2=2.0 + 78.0 * u[..., 5],                 # U[2, 80]
    )


def prior_valid(theta):
    p = physical(theta)
    return bool(p['delta_high'] > p['delta_low'])


def derived(theta, fixed=FIXED):
    p = physical(np.atleast_2d(theta)); b, m, dl = p['beta'], p['mu'], p['delta_low']
    d = 1 / ((1 - b) * (1 - m)) - 1
    return dict(**p, d=d, xi=b / m,
                tau1=np.sqrt(2 / ((b + m) * dl)),
                tstar=(p['thetaD2'] - fixed['thetaD1']) / dl,
                nstar=np.floor((fixed['thetaD1'] - 1) / p['delta_high']) + 1)

def calib_tissue_id(analysis, sim_index, tissues):
    assert tissues <= MAX_TISSUES_PER_BLOCK and 0 <= sim_index * tissues < 2 ** 39
    return analysis * STRIDE + sim_index * tissues


def predictive_tissue_id(analysis, particle):
    assert 0 <= particle * 2000 and (particle+1)*2000 <= 2 ** 38
    return analysis * STRIDE + 2 ** 39 + particle * 2000


def matched_tissue_id(analysis, particle):
    assert 0 <= particle * 1000 < 2 ** 38
    return analysis * STRIDE + 2 ** 39 + 2 ** 38 + particle * 1000


def engine_cmd(binary, p, n_tissues, tissue_id0, fixed=FIXED):
    b, m = p['beta'], p['mu']
    d = 1 / ((1 - b) * (1 - m)) - 1
    return [binary, *map(str, [
        d, b / m, p['delta_low'], p['nu'], n_tissues, tissue_id0,
        fixed['cap'], fixed['alpha'], fixed['thetaD1'], p['thetaD2'],
        p['delta_high'] / p['delta_low'], fixed['kappa'], 'wide',
        fixed['tumor_fraction'], b, m])]


def simulate(binary, theta, n_tissues, tissue_id0, fixed=FIXED, threads=None, raw=None):
    p = {k: float(v) for k, v in physical(theta).items()}
    return simulate_physical(binary, p, n_tissues, tissue_id0, threads, raw, fixed)


def simulate_physical(binary, p, n_tissues, tissue_id0, threads=None, raw=None, fixed=FIXED):
    import pandas as pd, io
    cmd = engine_cmd(binary, p, n_tissues, tissue_id0, fixed)
    env=dict(os.environ); env['OMP_NUM_THREADS']=str(threads or 1); env['OMP_DYNAMIC']='FALSE'
    result=subprocess.run(cmd,capture_output=True,text=True,check=True,env=env)
    df=pd.read_csv(io.StringIO(result.stdout),float_precision='round_trip')
    if len(df)!=n_tissues or not np.array_equal(df.seed.to_numpy(),np.arange(tissue_id0,tissue_id0+n_tissues,dtype=np.int64)) or (df.cap_violation!=0).any(): raise RuntimeError('invalid tissue IDs or capacity')
    on=df.onset_year.to_numpy(); F=np.array([100*np.mean((on>0)&(on<=a)) for a in AGES]); score=float(np.sum(((F-OBS)/SIG)**2))
    if raw is not None: atomic_write_text(raw,result.stdout)
    return F,score,on

def atomic_write_text(path, text):
    path = Path(path); tmp = path.with_suffix(path.suffix + '.tmp')
    with open(tmp, 'w') as f:
        f.write(text); f.flush(); os.fsync(f.fileno())
    os.replace(tmp, path)


def atomic_write_json(path, obj):
    atomic_write_text(path, json.dumps(obj, indent=1, sort_keys=True))


def parse_fixed(items):
    fixed = dict(FIXED)
    for kv in items or []:
        k, v = kv.split('=')
        if k not in fixed:
            raise SystemExit(f'unknown fixed parameter {k}; allowed {list(fixed)}')
        fixed[k] = float(v)
    return fixed
