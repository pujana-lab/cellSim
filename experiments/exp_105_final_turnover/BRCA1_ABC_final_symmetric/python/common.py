"""Turnover simulator adapter, unit-prior transform and disjoint 64-bit tissue namespaces."""
import math, os, subprocess, tempfile, json
from pathlib import Path
import numpy as np

PKG_ROOT = Path(__file__).resolve().parent.parent
AGES = [30, 40, 50, 60, 70, 80]
# RRSO-censored cumulative breast cancer risk, BRCA1 carriers (Kuchenbaecker et al., JAMA 2017)
OBS = np.array([4, 26, 46, 58, 65, 70.]); LO = np.array([2, 22, 41, 52, 56, 60.]); HI = np.array([7, 30, 52, 65, 73, 80.])
SIG = (HI - LO) / 3.92
PHYSICAL = ['d','muB','muT','delta_low','delta_high','thetaD1','thetaD2','kappa','tauT','sigmaThetaD2']
NAMES = ['u_'+x for x in PHYSICAL]
PRIMARY_LOW=np.zeros(10); PRIMARY_UPP=np.ones(10)
FIXED=dict(alpha=1e-5)
STRIDE=2**40
MAX_TISSUES_PER_BLOCK=1000

def default_bin(arg=None):
    b=Path(arg or os.environ.get('BRCA1_ONSET_BIN') or PKG_ROOT/'turnover').resolve()
    if not b.is_file(): raise SystemExit(f'engine not found: {b}')
    return str(b)

def physical(theta):
    u=np.asarray(theta); d=.025*4**u[...,0]; m=.001*9**u[...,2]
    b=.001*9**u[...,1]
    return dict(d=d,muB=b,muT=m,delta_low=.003+.022*u[...,3],delta_high=.08+.27*u[...,4],thetaD1=3.5+3.5*u[...,5],thetaD2=7+7*u[...,6],kappa=1+7*u[...,7],tauT=.25+.45*u[...,8],sigmaThetaD2=.25+.75*u[...,9])

def derived(theta):
    p=physical(np.atleast_2d(theta)); d,b,m=p['d'],p['muB'],p['muT']
    return dict(**p,delta0=1-1/((1-b)*(1-m)*(1+d)),xi=b/m,G=np.exp2(1/p['tauT']), RD1=(p['thetaD1']-1)/p['delta_high'], RD2=(p['thetaD2']-1)/(p['kappa']*p['delta_high']))

def calib_tissue_id(analysis, sim_index, tissues):
    assert tissues <= MAX_TISSUES_PER_BLOCK and 0 <= sim_index * tissues < 2 ** 39
    return analysis * STRIDE + sim_index * tissues


def predictive_tissue_id(analysis, particle):
    assert 0 <= particle * 2000 and (particle+1)*2000 <= 2 ** 38
    return analysis * STRIDE + 2 ** 39 + particle * 2000


def matched_tissue_id(analysis, particle):
    assert 0 <= particle * 1000 < 2 ** 38
    return analysis * STRIDE + 2 ** 39 + 2 ** 38 + particle * 1000


def simulate(binary, theta, n_tissues, tissue_id0, fixed=FIXED, threads=None, raw=None):
    p={k:float(v) for k,v in physical(theta).items()}
    return simulate_physical(binary,p,n_tissues,tissue_id0,threads,raw,fixed['alpha'])

def simulate_physical(binary,p,n_tissues,tissue_id0,threads=None,raw=None,alpha=1e-5):
    import pandas as pd, io
    cmd=[binary,*map(str,[p['d'],1,p['delta_low'],0,n_tissues,tissue_id0,1000,alpha,p['thetaD1'],p['thetaD2'],p['delta_high']/p['delta_low'],p['kappa'],'wide',.05,p['muB'],p['muT'],p['tauT'],p['sigmaThetaD2']])]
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
