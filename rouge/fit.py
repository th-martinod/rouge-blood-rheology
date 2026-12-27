"""Least-squares fit of the selected model to the six step experiments (same objective as the notebook)."""
import numpy as np
from scipy.optimize import least_squares

from .model import ETA_PLASMA, Y_REST, integrate, shear_stress

FREE = ('etapC', 'tau_C', 'etaR', 'tau_R', 'tau_lam')
BOUNDS = {'etapC': (1e-5, 1e-1), 'tau_C': (1e-4, 1.0), 'etaR': (1e-5, 1e-1), 'tau_R': (1e-4, 1.0),
          'tau_lam': (1e-2, 1e2)}
START = dict(etapC=4e-3, tau_C=3e-2, etaR=8e-3, tau_R=5e-3, tau_lam=0.27)
HOLD_RATE, HOLD_TIME = 0.1, 10.0


def rate_function(record):
    t, g = record['t'], record['rate']
    return lambda s: np.interp(s, t, g)


def simulate_steps(p, data, **opts):
    """Pre-shear hold, each step-up, and each step-down from the final state of its step-up."""
    pre = integrate(p, lambda t: HOLD_RATE, Y_REST, [HOLD_TIME], **opts)
    if pre is None:
        return None
    out = {}
    for g in (5, 10, 20):
        y0 = pre[:, -1]
        for kind in ('start', 'relax'):
            e = data[(kind, g)]
            rate = rate_function(e)
            y = integrate(p, rate, y0, e['t'], **opts)
            if y is None:
                return None
            out[(kind, g)] = dict(y=y, stress=shear_stress(p, y, rate(e['t'])))
            y0 = y[:, -1]
    return out


def residuals(sims, data):
    return np.concatenate([(sims[c]['stress'] - data[c]['stress']) / np.max(np.abs(data[c]['stress']))
                           / np.sqrt(data[c]['t'].size) for c in data])


def cost(p, data, **opts):
    return 0.5 * np.sum(residuals(simulate_steps(p, data, **opts), data) ** 2)


def fit(data, m=1.5, fixed=None, start=None, max_nfev=200):
    """Fits the free variables in logarithmic form. `fixed` maps names of FREE to fixed values."""
    fixed = dict(fixed or {})
    start = {**START, **(start or {})}
    free = [k for k in FREE if k not in fixed]
    lb = np.log([BOUNDS[k][0] for k in free])
    ub = np.log([BOUNDS[k][1] for k in free])
    x0 = np.clip(np.log([start[k] for k in free]), lb + 1e-6, ub - 1e-6)
    n = sum(e['t'].size for e in data.values())

    def params(x):
        return dict(zip(free, np.exp(x)), **fixed, eta_C=ETA_PLASMA, m=m)

    def fun(x):
        sims = simulate_steps(params(x), data)
        return np.full(n, 10.0) if sims is None else residuals(sims, data)

    opt = least_squares(fun, x0, bounds=(lb, ub), method='trf', diff_step=1e-3, x_scale='jac',
                        max_nfev=max_nfev, ftol=1e-8, xtol=1e-8, gtol=1e-8)
    k = len(free)
    cov = np.sum(opt.fun ** 2) / (n - k) * np.linalg.pinv(opt.jac.T @ opt.jac)
    p = {key: float(v) for key, v in params(opt.x).items()}
    return dict(params=p, cost=float(opt.cost), free=free,
                rel_err=dict(zip(free, np.sqrt(np.diag(cov)).tolist())),
                at_bound=[v for v, x, lo, hi in zip(free, opt.x, lb, ub) if min(x - lo, hi - x) < 1e-3])
