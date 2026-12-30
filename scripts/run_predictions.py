#!/usr/bin/env python
"""Predictions and checks with the selected model: second dataset, steady shear, LAOS and UDLAOS,
normal stress differences, sensitivity to m and identifiability of tau_R.

    python scripts/run_predictions.py

Writes results/predictions/ and figures/supplementary/. Takes a few minutes.
"""
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from rouge import data, fit, model, oscillatory   # noqa: E402

RES = os.path.join(data.ROOT, 'results', 'predictions')
FIG = os.path.join(data.ROOT, 'figures', 'supplementary')
RATES = data.RATES
COLORS = ['#000000', '#0000FF', '#FF0000']
LS = ['-', '--', '-.']
MARKERS = ['o', 's', '^']
SECOND_START = dict(etapC=1e-2, tau_C=1e-2, etaR=2e-2, tau_R=2e-2, tau_lam=1.0)

plt.rcParams.update({
    'text.usetex': True, 'font.family': 'serif', 'font.serif': ['Latin Modern Roman'],
    'text.latex.preamble': r'\usepackage{lmodern}\usepackage{amsmath}',
    'axes.labelsize': 20, 'xtick.labelsize': 16, 'ytick.labelsize': 16,
    'legend.fontsize': 14, 'lines.linewidth': 1.8, 'savefig.dpi': 300,
})

NUMBERS = {}


def figure(name, xlabel, ylabel, draw, xscale='linear', yscale='linear', xmax=None):
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    draw(ax)
    ax.set_xscale(xscale)
    ax.set_yscale(yscale)
    if xmax is not None:
        ax.set_xlim(right=xmax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, alpha=0.3, ls=':')
    ax.legend(loc='best', framealpha=0.95)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name + '.pdf'), bbox_inches='tight', metadata={'CreationDate': None})
    plt.close(fig)


def best_fit(d, **kw):
    """Best of two starting points."""
    fits = [fit.fit(d, **kw), fit.fit(d, start=SECOND_START, **kw)]
    return min(fits, key=lambda r: r['cost'])


def donors():
    rows = {}
    for name in data.DATASETS:
        r = best_fit(data.load_steps(name))
        p = r['params']
        rows[name] = dict(cost=r['cost'], etapC=p['etapC'], tau_C=p['tau_C'], etaR=p['etaR'],
                          tau_R=p['tau_R'], tau_lam=p['tau_lam'],
                          **{'relerr_' + k: v for k, v in r['rel_err'].items()})
    t = pd.DataFrame(rows).T
    t.to_csv(os.path.join(RES, 'donors.csv'), index_label='dataset', float_format='%.6g')
    print(t[['cost', 'etapC', 'tau_C', 'etaR', 'tau_R', 'tau_lam']])


def m_sensitivity():
    d = data.load_steps('FEB20')
    rows = []
    for m in np.round(np.arange(1.1, 1.91, 0.1), 2):
        r = best_fit(d, m=float(m))
        rows.append(dict(m=m, cost=r['cost'], **{k: r['params'][k] for k in fit.FREE}))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(RES, 'm_sensitivity.csv'), index=False, float_format='%.6g')
    print(t)
    figure('m_cost', r'$m$', r'$10^2\,\Phi$',
           lambda ax: ax.plot(t['m'], 100 * t['cost'], 'o-', color=COLORS[0], label='refitted model'))


def tau_r_profile():
    d = data.load_steps('FEB20')
    values = [1e-4, 5e-4, 1e-3, 2e-3, 3e-3, 4e-3, 5e-3, 6e-3, 7e-3, 8e-3, 1e-2, 1.2e-2, 1.5e-2, 2e-2]
    rows = []
    for tr in values:
        r = best_fit(d, fixed={'tau_R': tr})
        rows.append(dict(tau_R=tr, cost=r['cost'], **{k: r['params'][k] for k in fit.FREE if k != 'tau_R'}))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(RES, 'tau_R_profile.csv'), index=False, float_format='%.6g')
    print(t)
    figure('tau_R_profile', r'$\tau_R$ [s]', r'$10^2\,\Phi$',
           lambda ax: ax.plot(t['tau_R'], 100 * t['cost'], 'o-', color=COLORS[0],
                              label=r'other four variables refitted'), xscale='log')


def late_spikes():
    """E2 refitted without the irregular part (t > 8 s) of the step-up to 10 1/s."""
    d = data.load_steps('FEB20')
    e = d[('start', 10)]
    d[('start', 10)] = {k: v[e['t'] <= 8] for k, v in e.items()}
    r = best_fit(d)
    NUMBERS['no_spikes_cost'] = r['cost']
    for k in fit.FREE:
        NUMBERS['no_spikes_' + k] = r['params'][k]


def selected():
    with open(os.path.join(data.ROOT, 'results', 'params_final.json')) as f:
        return model.params_from_fit(json.load(f))


def steady(p):
    rate, stress = data.load_steady('FEB20')
    mod = np.array([model.shear_stress(p, model.steady_state(p, g), g) for g in rate])
    t = pd.DataFrame(dict(rate=rate, data=stress, model=mod, rel_diff=mod / stress - 1))
    t.to_csv(os.path.join(RES, 'steady.csv'), index=False, float_format='%.6g')
    print(t)
    grid = np.logspace(np.log10(rate.min()), np.log10(rate.max()), 200)
    sg = [model.steady_state(p, g) for g in grid]

    def draw(ax):
        ax.plot(rate, stress, 'o', mfc='none', mec=COLORS[0], ms=8, label='data')
        ax.plot(grid, [model.shear_stress(p, y, g) for y, g in zip(sg, grid)], color=COLORS[2],
                label='ROUGE, prediction')
    figure('steady_stress', r'$\dot\gamma$ [s$^{-1}$]', r'$-\tau_{xy}$ [Pa]', draw, 'log', 'log')
    n1 = [model.normal_stress_differences(p, y)[0] for y in sg]
    pd.DataFrame(dict(rate=grid, N1=n1)).to_csv(os.path.join(RES, 'steady_N1.csv'), index=False,
                                                float_format='%.6g')
    figure('steady_N1', r'$\dot\gamma$ [s$^{-1}$]', r'$N_1$ [Pa]',
           lambda ax: ax.plot(grid, n1, color=COLORS[0], label='ROUGE, prediction'), 'log', 'log')
    for g in (0.1, 5, 10, 20, 100):
        NUMBERS[f'steady_N1_at_{g:g}'] = float(model.normal_stress_differences(p, model.steady_state(p, g))[0])


def step_normal_stress(p):
    d = data.load_steps('FEB20')
    pre = model.integrate(p, lambda t: fit.HOLD_RATE, model.Y_REST, [fit.HOLD_TIME])[:, -1]
    curves = {}
    for g in RATES:
        e = d[('start', g)]
        t = np.concatenate([[0], np.logspace(-4, np.log10(e['t'][-1]), 1500)])
        y = model.integrate(p, fit.rate_function(e), pre, t, rtol=1e-7, atol=1e-10)
        n1 = model.normal_stress_differences(p, y)[0]
        curves[g] = (t, n1)
        NUMBERS[f'step_up_{g}_N1_peak'] = float(n1.max())
        NUMBERS[f'step_up_{g}_N1_peak_time'] = float(t[np.argmax(n1)])
        NUMBERS[f'step_up_{g}_N1_end'] = float(n1[-1])

    def draw(ax):
        for k, g in enumerate(RATES):
            t, n1 = curves[g]
            ax.plot(t[1:], n1[1:], color=COLORS[k], ls=LS[k], marker=MARKERS[k], markevery=0.08,
                    label=fr'$\dot\gamma_0={g}$ s$^{{-1}}$')
    figure('startup_N1', r'$t$ [s]', r'$N_1$ [Pa]', draw, 'log', xmax=10)


LAOS_SHOWN = {('laos', 1.0, 50.0), ('laos', 1.0, 1.0), ('laos', 5.0, 50.0),
              ('udlaos', 1.0, 10.0), ('udlaos', 1.0, 0.5)}


def oscillatory_predictions(p):
    rows = []
    for kind in ('laos', 'udlaos'):
        for omega in (0.5, 1.0, 5.0):
            for g0 in (0.5, 1.0, 5.0, 10.0, 50.0, 100.0):
                rec = data.load_oscillatory(kind, omega, g0)
                if rec is None:
                    continue
                r = oscillatory.predict(p, kind, omega, rec)
                if r is None:
                    rows.append(dict(kind=kind, omega=omega, gamma0=g0, error=np.nan))
                    continue
                rows.append(dict(kind=kind, omega=omega, gamma0=g0, error=r['error'],
                                 max_data=np.abs(r['stress']).max(), max_model=np.abs(r['model']).max()))
                if (kind, omega, g0) in LAOS_SHOWN:
                    name = f'{kind}_w{omega:g}_g{g0:g}'
                    sel = r['t'] >= r['t'][-1] - 4 * np.pi / omega

                    def draw(ax, r=r, sel=sel):
                        ax.plot(r['t'][sel], r['stress'][sel], ls='none', marker='o', ms=4, mfc='none',
                                mec=COLORS[0], label='data')
                        ax.plot(r['t'][sel], r['model'][sel], color=COLORS[2], label='ROUGE, prediction')
                    figure(name, r'$t$ [s]', r'$-\tau_{xy}$ [Pa]', draw)
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(RES, 'oscillatory_errors.csv'), index=False, float_format='%.6g')
    print(t.to_string())

    def draw(ax):
        for k, om in enumerate((0.5, 1.0, 5.0)):
            s = t[(t.kind == 'laos') & (t.omega == om)]
            ax.plot(s.gamma0, s.error, color=COLORS[k], ls=LS[k], marker=MARKERS[k],
                    label=fr'LAOS, $\omega={om:g}$ rad/s')
        s = t[t.kind == 'udlaos']
        ax.plot(s.gamma0, s.error, color=COLORS[1], ls=':', marker='D', mfc='none',
                label=r'UDLAOS, $\omega=1$ rad/s')
    figure('oscillatory_errors', r'$\gamma_0$', 'relative RMS error', draw, 'log')


def main():
    os.makedirs(RES, exist_ok=True)
    os.makedirs(FIG, exist_ok=True)
    p = selected()
    NUMBERS['E2_cost'] = float(fit.cost(p, data.load_steps('FEB20')))
    donors()
    late_spikes()
    steady(p)
    step_normal_stress(p)
    oscillatory_predictions(p)
    m_sensitivity()
    tau_r_profile()
    with open(os.path.join(RES, 'numbers.json'), 'w') as f:
        json.dump(NUMBERS, f, indent=1)
    print(json.dumps(NUMBERS, indent=1))


if __name__ == '__main__':
    main()
