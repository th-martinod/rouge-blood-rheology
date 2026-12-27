"""Minimal automatic checks. Run with: python -m pytest tests"""
import json
import os

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from rouge import data, fit, model

with open(os.path.join(data.ROOT, 'results', 'params_final.json')) as f:
    P = model.params_from_fit(json.load(f))
DATA = data.load_steps('FEB20')


def test_e2_cost_reproduced():
    assert fit.cost(P, DATA) == pytest.approx(1.7670e-2, abs=5e-6)


def test_e2_refit():
    r = fit.fit(DATA)
    assert r['cost'] == pytest.approx(1.7670e-2, abs=5e-6)
    assert r['params']['tau_C'] == pytest.approx(29.7e-3, rel=2e-2)
    assert r['params']['tau_R'] == pytest.approx(5.09e-3, rel=2e-2)
    assert r['params']['tau_lam'] == pytest.approx(0.265, rel=2e-2)


@pytest.mark.parametrize('rate', [5.0, 20.0, 100.0])
def test_bounds_and_entropy_with_reversal(rate):
    t = np.concatenate([[0], np.logspace(-4, 1, 400)])
    up = model.integrate(P, lambda s: rate, model.Y_REST, t)
    back = model.integrate(P, lambda s: -rate, up[:, -1], t)
    rest = model.integrate(P, lambda s: 0.0, back[:, -1], t)
    for y in (up, back, rest):
        assert np.all(y[4] >= -1e-9) and np.all(y[4] <= 1 + 1e-9)
        for s in model.entropy_generation(P, y):
            assert np.all(s >= -1e-12)


def test_bounds_and_entropy_measured_histories():
    sims = fit.simulate_steps(P, DATA)
    for sim in sims.values():
        assert np.all((sim['y'][4] >= -1e-9) & (sim['y'][4] <= 1 + 1e-9))
        for s in model.entropy_generation(P, sim['y']):
            assert np.all(s >= -1e-12)


def test_n2_vanishes_with_full_tensor_equations():
    """Integrates the full upper-convected equations and builds the 3x3 stress."""
    rate = 10.0
    L = np.zeros((3, 3))
    L[1, 0] = rate                                        # (grad v)_ij = d_i v_j
    d = np.eye(3)

    def f(t, y):
        cC, cR, lam = y[:9].reshape(3, 3), y[9:18].reshape(3, 3), y[18]
        D = np.trace(cR) - np.log(np.linalg.det(cR)) - 3
        dC = L.T @ cC + cC @ L - (cC - d) / P['tau_C']
        dR = L.T @ cR + cR @ L - (cR - d) / P['tau_R']
        dlam = (-lam * np.sum((cR - d) * (L + L.T))
                + (1 - lam) / P['tau_lam'] * (1 - lam ** (2 - P['m']) * np.exp(2 * D)))
        return np.r_[dC.ravel(), dR.ravel(), dlam]

    sol = solve_ivp(f, (0, 1.0), np.r_[d.ravel(), d.ravel(), 1.0], method='LSODA', rtol=1e-9, atol=1e-12)
    y = sol.y[:, -1]
    cC, cR, lam = y[:9].reshape(3, 3), y[9:18].reshape(3, 3), y[18]
    G_C, G_R = model.moduli(P)
    tau = -P['eta_C'] * (L + L.T) - G_C * (cC - d) - G_R * lam ** P['m'] * (cR - d)
    assert -(tau[1, 1] - tau[2, 2]) == pytest.approx(0.0, abs=1e-12)
    reduced = model.integrate(P, lambda s: rate, model.Y_REST, [1.0], rtol=1e-9, atol=1e-12)[:, -1]
    N1, N2 = model.normal_stress_differences(P, reduced)
    assert -(tau[0, 0] - tau[1, 1]) == pytest.approx(N1, rel=1e-5)
    assert N2 == 0
    assert -tau[0, 1] == pytest.approx(model.shear_stress(P, reduced, rate), rel=1e-5)


def test_steady_state_matches_integration():
    for rate in (0.1, 5.0, 100.0):
        y = model.integrate(P, lambda s: rate, model.Y_REST, [200.0], rtol=1e-9, atol=1e-12)[:, -1]
        assert model.steady_state(P, rate) == pytest.approx(y, rel=1e-4)
