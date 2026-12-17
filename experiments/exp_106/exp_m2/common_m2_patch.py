"""Cambios sobre common.py de exp_105 para M2 (M0 + thetaD2 libre).

El motor `turnover` no cambia. Se usa su modo de 17 argumentos:
  d xi delta_low nu n tissue_id0 cap alpha thetaD1 thetaD2 ratio kappa mode tumor_fraction muB muT
Con 17 argumentos: crecimiento tumoral Bernoulli(nu) (no Poisson), sigma = 0
(theta_D2 igual en todos los tejidos) y delta0 = 1 - 1/((1-muB)(1-muT)(1+d)),
que vale 0 si d se calcula por neutralidad como abajo.
"""
import numpy as np

PHYSICAL = ['beta', 'mu', 'delta_low', 'delta_high', 'nu', 'thetaD2']
NAMES = ['u_' + x for x in PHYSICAL]
PRIMARY_LOW = np.zeros(6); PRIMARY_UPP = np.ones(6)
FIXED = dict(alpha=1e-5, thetaD1=2.0, kappa=2.0, cap=0, tumor_fraction=0.05)

# Control (theta_D2 fijo = 5): quitar 'thetaD2' de PHYSICAL y fijar thetaD2=5 en physical().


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
    """Restriccion de orden como en M0: delta_high > delta_low.
    En abc_smc.py, una propuesta con prior_valid False se rechaza sin simular,
    igual que una fuera del cubo [0,1]^6 (tambien en G0: muestrear del prior hasta cumplirla)."""
    p = physical(theta)
    return bool(p['delta_high'] > p['delta_low'])


def derived(theta, fixed=FIXED):
    p = physical(np.atleast_2d(theta)); b, m, dl = p['beta'], p['mu'], p['delta_low']
    d = 1 / ((1 - b) * (1 - m)) - 1
    return dict(**p, d=d, xi=b / m,
                tau1=np.sqrt(2 / ((b + m) * dl)),
                tstar=(p['thetaD2'] - fixed['thetaD1']) / dl,
                nstar=np.floor((fixed['thetaD1'] - 1) / p['delta_high']) + 1)


def engine_cmd(binary, p, n_tissues, tissue_id0, fixed=FIXED):
    """Argumentos del motor para una particula de M2 (17 argumentos -> Bernoulli, sigma=0)."""
    b, m = p['beta'], p['mu']
    d = 1 / ((1 - b) * (1 - m)) - 1  # delta0 = 0 (el motor lo recorta a 0 si sale -1e-16)
    return [binary, *map(str, [
        d, b / m, p['delta_low'], p['nu'], n_tissues, tissue_id0,
        fixed['cap'], fixed['alpha'], fixed['thetaD1'], p['thetaD2'],
        p['delta_high'] / p['delta_low'], fixed['kappa'], 'wide',
        fixed['tumor_fraction'], b, m])]

# simulate_physical(): sustituir la construccion de `cmd` por engine_cmd(...).
# El resto (lectura del CSV, F por edad, wSSE con OBS/SIG) no cambia.
