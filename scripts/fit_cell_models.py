#!/usr/bin/env python
"""Fits of the step data with a shear-thinning cellular stress (Table S5 of the supplementary material).

    python scripts/fit_cell_models.py

The cellular stress of the selected model (fit E2, Oldroyd-B) is replaced by the White-Metzner-Cross form
of the t-ETV, whose viscosity is a function of the cellular stress [Eqs. (5)-(9) of J. Rheol. 66, 327 (2022)],
or completed with a Cross viscosity that depends on the shear rate. Each model is fitted from three starting points.
Writes results/tables/cell_models.csv. Takes about two minutes.
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from rouge import data, fit, model   # noqa: E402

M = 1.5
DATA = data.load_steps('FEB20')
N = sum(e['t'].size for e in DATA.values())
ROULEAUX = [dict(etaR=8e-3, tau_R=5e-3, tau_lam=0.27), dict(etaR=4e-3, tau_R=4e-3, tau_lam=5.0),
            dict(etaR=1e-2, tau_R=1e-2, tau_lam=1.0)]
CELLS = [dict(mu_inf=2e-3, dmu=4.5e-3, tau_Cr=0.029, G_C=0.4), dict(mu_inf=4e-3, dmu=3e-3, tau_Cr=0.3, G_C=0.2),
         dict(mu_inf=1e-3, dmu=2e-2, tau_Cr=1.0, G_C=1.0)]
# name -> (White-Metzner-Cross?, solvent viscosity, extra starting values)
MODELS = {'WMC': (True, 0.0, {}), 'WMC and plasma viscosity': (True, model.ETA_PLASMA, {}),
          'Oldroyd-B and Cross viscosity': (False, 0.0, {'tau_C': 0.03})}


def cross(g, p):
    return p['mu_inf'] + p['dmu'] / (1 + p['tau_Cr'] * np.abs(g))


def cross_from_stress(s_xx, p):
    """Cross viscosity as a function of the normal stress sigma_C,xx, as in the t-ETV.

    In steady shear sigma_xx = 2 (mu gdot)^2 / G_C, and the result equals cross(gdot, p).
    """
    q = p['tau_Cr'] * np.sqrt(np.maximum(p['G_C'] * s_xx, 0.0) / 2)
    b = q - p['mu_inf'] - p['dmu']
    return (-b + np.sqrt(b * b + 4 * p['mu_inf'] * q)) / 2


def rhs(t, y, rate, p):
    g = rate(t)
    xC, sC, xR, sR, lam = y
    k = p['G_C'] / cross_from_stress(p['G_C'] * (xC - 1), p) if p['wmc'] else 1 / p['tau_C']
    e = np.exp(2 * (xR - np.log(xR - sR * sR) - 1))
    return [2 * g * sC - (xC - 1) * k, g - sC * k,
            2 * g * sR - (xR - 1) / p['tau_R'], g - sR / p['tau_R'],
            -2 * lam * g * sR + (1 - lam) / p['tau_lam'] * (1 - max(lam, 0.0) ** (2 - M) * e)]


def integrate(p, rate, y0, t):
    with np.errstate(all='ignore'):
        s = solve_ivp(rhs, (0, t[-1]), y0, t_eval=t, method='LSODA', args=(rate, p), rtol=1e-6, atol=1e-9,
                      max_step=0.05, first_step=1e-5)
    return s.y if s.success and s.y.shape[1] == len(t) and np.all(np.isfinite(s.y)) else None


def simulate(p):
    pre = integrate(p, lambda t: fit.HOLD_RATE, model.Y_REST, np.array([fit.HOLD_TIME]))
    if pre is None:
        return None
    out = {}
    for g in data.RATES:
        y0 = pre[:, -1]
        for kind in ('start', 'relax'):
            e = DATA[(kind, g)]
            rate = fit.rate_function(e)
            y = integrate(p, rate, y0, e['t'])
            if y is None:
                return None
            gd = rate(e['t'])
            solvent = p['eta_C'] if p['wmc'] else cross(gd, p)
            stress = solvent * gd + p['G_C'] * y[1] + p['etaR'] / p['tau_R'] * np.clip(y[4], 0, None) ** M * y[3]
            out[(kind, g)] = dict(stress=stress)
            y0 = y[:, -1]
    return out


def run(job):
    name, i = job
    wmc, eta_C, extra = MODELS[name]
    start = {**ROULEAUX[i], **extra, **CELLS[i]}
    free = list(start)
    x0 = np.log([start[k] for k in free])

    def residuals(x):
        sims = simulate(dict(zip(free, np.exp(x)), wmc=wmc, eta_C=eta_C))
        return np.full(N, 10.0) if sims is None else fit.residuals(sims, DATA)

    o = least_squares(residuals, x0, bounds=(x0 - np.log(300), x0 + np.log(300)), x_scale='jac', diff_step=1e-3,
                      ftol=1e-7, xtol=1e-7, max_nfev=60)
    k = len(free)
    err = np.sqrt(np.diag(np.sum(o.fun ** 2) / (N - k) * np.linalg.pinv(o.jac.T @ o.jac)))
    row = dict(model=name, start=i + 1, k=k, cost=o.cost, AIC=N * np.log(2 * o.cost / N) + 2 * k)
    row.update(zip(free, np.exp(o.x)))
    row['relerr_tau_lam'] = err[free.index('tau_lam')]
    return row


def main():
    e2 = fit.fit(DATA)
    p = e2['params']
    rows = [dict(model='Oldroyd-B (E2)', start=1, k=5, cost=e2['cost'], AIC=N * np.log(2 * e2['cost'] / N) + 10,
                 etaR=p['etaR'], tau_R=p['tau_R'], tau_lam=p['tau_lam'], tau_C=p['tau_C'],
                 G_C=p['etapC'] / p['tau_C'], relerr_tau_lam=e2['rel_err']['tau_lam'])]
    with Pool() as pool:
        rows += pool.map(run, [(name, i) for name in MODELS for i in range(3)])
    t = pd.DataFrame(rows)
    t.insert(5, 'delta_AIC', t.pop('AIC') - rows[0]['AIC'])
    t.to_csv(os.path.join(data.ROOT, 'results', 'tables', 'cell_models.csv'), index=False, float_format='%.5g')
    print(t.to_string())


if __name__ == '__main__':
    main()
