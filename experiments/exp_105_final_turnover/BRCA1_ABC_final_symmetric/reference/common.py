"""Shared definitions for the BRCA1-ONSET ABC-SMC workflow (no hard-coded paths).

Engine binary: --bin argument, else $BRCA1_ONSET_BIN, else <package>/build/run_bootstrapping.
Random streams: the engine is always called with --rng wide (64-bit tissue ids, std::seed_seq cell streams).
Tissue-id allocation (64-bit, disjoint by construction):
    calibration, analysis A, simulated proposal n (global count over generations), tissue k:  A*2^40 + n*T + k
    posterior predictive, analysis A, particle i, tissue k:                                   A*2^40 + 2^39 + i*1000 + k   (T <= 1000)
    matched re-evaluation (common random numbers, intentional), analysis A, particle i:      A*2^40 + 2^39 + 2^38 + i*1000 + k
Use a different analysis id for every independent analysis (primary, wide prior, each recalibration, ...).
"""
import math, os, subprocess, tempfile, json
from pathlib import Path
import numpy as np

PKG_ROOT = Path(__file__).resolve().parent.parent
AGES = [30, 40, 50, 60, 70, 80]
# RRSO-censored cumulative breast cancer risk, BRCA1 carriers (Kuchenbaecker et al., JAMA 2017)
OBS = np.array([4, 26, 46, 58, 65, 70.]); LO = np.array([2, 22, 41, 52, 56, 60.]); HI = np.array([7, 30, 52, 65, 73, 80.])
SIG = (HI - LO) / 3.92
NAMES = ['log10_d', 'log10_xi', 'dl', 'dh', 'nu']
PRIMARY_LOW = np.array([-3.0, 0.0, 0.05, 0.10, 0.05])
PRIMARY_UPP = np.array([-1.0, 2.0, 0.30, 0.60, 1.00])
FIXED = dict(t1=2.0, t2=5.0, kap=2.0, alpha=1e-5)
N_CELLS = 1000
STRIDE = 2 ** 40
MAX_TISSUES_PER_BLOCK = 1000


def default_bin(arg=None):
    b = arg or os.environ.get('BRCA1_ONSET_BIN') or str(PKG_ROOT / 'build' / 'run_bootstrapping')
    if not Path(b).exists():
        raise SystemExit(f'engine binary not found: {b} (build it, set --bin or $BRCA1_ONSET_BIN)')
    return b


def mu_beta(d, xi):
    """Neutral-mean constraint (1-mu_B)(1-mu_T)(1+d) = 1 with mu_B = xi*mu_T; root in (0, 1/xi)."""
    c = 1 / (1 + d)
    mu = 2 * (1 - c) / ((1 + xi) + math.sqrt((1 + xi) ** 2 - 4 * xi * (1 - c)))
    return mu, xi * mu


def derived(theta):
    """theta: (n,5) array on the sampling scale -> dict of derived quantities (log10)."""
    theta = np.atleast_2d(theta); d = 10 ** theta[:, 0]; xi = 10 ** theta[:, 1]
    c = 1 / (1 + d); mu = 2 * (1 - c) / ((1 + xi) + np.sqrt((1 + xi) ** 2 - 4 * xi * (1 - c)))
    return {'log10_mu_tp53': np.log10(mu), 'log10_mu_brca1': np.log10(xi * mu), 'log10_nu_over_d': np.log10(theta[:, 4] / d)}


def calib_tissue_id(analysis, sim_index, tissues):
    assert tissues <= MAX_TISSUES_PER_BLOCK and 0 <= sim_index * tissues < 2 ** 39
    return analysis * STRIDE + sim_index * tissues


def predictive_tissue_id(analysis, particle):
    assert 0 <= particle * 1000 < 2 ** 38
    return analysis * STRIDE + 2 ** 39 + particle * 1000


def matched_tissue_id(analysis, particle):
    assert 0 <= particle * 1000 < 2 ** 38
    return analysis * STRIDE + 2 ** 39 + 2 ** 38 + particle * 1000


def simulate(binary, theta, n_tissues, tissue_id0, fixed=FIXED, threads=None):
    """Run n_tissues tissues (ids tissue_id0 .. +n-1); return (penetrance % at AGES, CI-weighted SSE, onsets)."""
    d, xi = 10 ** theta[0], 10 ** theta[1]
    mu, beta = mu_beta(d, xi)
    fd, out = tempfile.mkstemp(suffix='.csv'); os.close(fd)
    cmd = [binary, '--rng', 'wide', '--seed-offset', str(int(tissue_id0)), '--n-runs', str(n_tissues),
           '--n-cells', str(N_CELLS), '--max-healthy-cells', str(N_CELLS), '--big-bang', '--stop-at-onset',
           '--division-rate', f'{d:.12g}', '--tp53-rate', f'{mu:.12g}', '--brca1-rate', f'{beta:.12g}',
           '--low-delta', f'{theta[2]:.12g}', '--high-delta', f'{theta[3]:.12g}', '--neoplastic-div-rate', f'{theta[4]:.12g}',
           '--d1-threshold', repr(float(fixed['t1'])), '--d2-threshold', repr(float(fixed['t2'])),
           '--kappa-brca1', repr(float(fixed['kap'])), '--age-drift', repr(float(fixed['alpha'])), '--output', out]
    env = dict(os.environ)
    if threads:
        env['OMP_NUM_THREADS'] = str(threads)
    try:
        subprocess.run(cmd, capture_output=True, text=True, check=True, env=env)
        on = np.loadtxt(out, delimiter=',', skiprows=1, usecols=1, ndmin=1)
    finally:
        if os.path.exists(out):
            os.unlink(out)
    F = np.array([100 * ((on >= 0) & (on <= a)).mean() for a in AGES])
    return F, float((((F - OBS) / SIG) ** 2).sum()), on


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
