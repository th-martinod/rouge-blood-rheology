"""Selected ROUGE model (fit E2) in simple shear.

State y = (cC_xx, cC_xy, cR_xx, cR_xy, lambda). Starting from rest the yy and zz components
of both conformation tensors stay equal to one, so this reduced form is exact.
The shear stress returned is -tau_xy, the quantity measured by the rheometer.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

Y_REST = np.array([1.0, 0.0, 1.0, 0.0, 1.0])
ETA_PLASMA = 1.2e-3   # Pa s
T_KELVIN = 310.0



def params_from_fit(p):
    """Converts a parameter dictionary of the notebook (G_C, tau_C, ...) to the one used here."""
    return dict(etapC=p['G_C'] * p['tau_C'], tau_C=p['tau_C'], etaR=p['G_R'] * p['tau_R'],
                tau_R=p['tau_R'], tau_lam=p['tau_lam'], eta_C=p['eta_C'], m=p['m'])


def _d_r(cxx, cxy):
    return cxx - np.log(cxx - cxy * cxy) - 1.0


def rhs(t, y, rate, p):
    g = rate(t)
    xC, sC, xR, sR, lam = y
    m, tc, tr, tl = p['m'], p['tau_C'], p['tau_R'], p['tau_lam']
    e = np.exp(2.0 * _d_r(xR, sR))
    lam_p = max(lam, 0.0)
    return [2 * g * sC - (xC - 1) / tc, g - sC / tc,
            2 * g * sR - (xR - 1) / tr, g - sR / tr,
            -2 * lam * g * sR + (1 - lam) / tl * (1 - lam_p ** (2 - m) * e)]


def jac(t, y, rate, p):
    g = rate(t)
    xC, sC, xR, sR, lam = y
    m, tc, tr, tl = p['m'], p['tau_C'], p['tau_R'], p['tau_lam']
    det = xR - sR * sR
    e = np.exp(2.0 * _d_r(xR, sR))
    lam_p = max(lam, 1e-300)
    J = np.zeros((5, 5))
    J[0, 0], J[0, 1], J[1, 1] = -1 / tc, 2 * g, -1 / tc
    J[2, 2], J[2, 3], J[3, 3] = -1 / tr, 2 * g, -1 / tr
    J[4, 2] = -(1 - lam) / tl * lam_p ** (2 - m) * e * 2 * (1 - 1 / det)
    J[4, 3] = -2 * lam * g - (1 - lam) / tl * lam_p ** (2 - m) * e * 4 * sR / det
    J[4, 4] = (-2 * g * sR - (1 - lam_p ** (2 - m) * e) / tl
               - (1 - lam) / tl * (2 - m) * lam_p ** (1 - m) * e)
    return J


def integrate(p, rate, y0, t_eval, rtol=1e-6, atol=1e-9, max_step=0.05, method='LSODA'):
    """Integrates from t = 0 to t_eval[-1]. Returns the states (5, n) or None if it fails."""
    t_eval = np.asarray(t_eval, dtype=float)
    try:
        with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
            sol = solve_ivp(rhs, (0.0, t_eval[-1]), y0, t_eval=t_eval, method=method, jac=jac,
                            args=(rate, p), rtol=rtol, atol=atol, max_step=max_step, first_step=1e-5)
    except (ValueError, ZeroDivisionError, OverflowError, FloatingPointError):
        return None
    if not sol.success or sol.y.shape[1] != t_eval.size or not np.all(np.isfinite(sol.y)):
        return None
    return sol.y


def moduli(p):
    return p['etapC'] / p['tau_C'], p['etaR'] / p['tau_R']


def shear_stress(p, y, rate):
    """-tau_xy."""
    G_C, G_R = moduli(p)
    xC, sC, xR, sR, lam = y
    return p['eta_C'] * np.asarray(rate) + G_C * sC + G_R * np.clip(lam, 0, None) ** p['m'] * sR


def normal_stress_differences(p, y):
    """(N1, N2) with N1 = -(tau_xx - tau_yy) and N2 = -(tau_yy - tau_zz), positive in tension.

    With tau = -eta_C gdot - G_C (c^C - delta) - G_R lambda^m (c^R - delta) and c_yy = c_zz = 1,
    N2 vanishes identically in simple shear.
    """
    G_C, G_R = moduli(p)
    xC, sC, xR, sR, lam = y
    N1 = G_C * (xC - 1) + G_R * np.clip(lam, 0, None) ** p['m'] * (xR - 1)
    return N1, np.zeros_like(N1)


def entropy_generation(p, y):
    """(sdot_C, sdot_R, sdot_lambda) per unit volume, W K^-1 m^-3."""
    G_C, G_R = moduli(p)
    m = p['m']
    xC, sC, xR, sR, lam = y
    lam = np.clip(lam, 1e-300, 1.0)

    def Q(x, s):
        return x + (1 + x) / (x - s * s) - 3

    e = np.exp(2 * _d_r(xR, sR))
    sC_ = G_C / (2 * T_KELVIN * p['tau_C']) * Q(xC, sC)
    sR_ = G_R / (2 * T_KELVIN * p['tau_R']) * lam ** 2 * e * Q(xR, sR)
    sL_ = G_R / (2 * T_KELVIN * p['tau_lam']) * lam ** (m - 1) * (1 - lam) * (lam ** (2 - m) * e - 1) ** 2
    return sC_, sR_, sL_


def steady_state(p, rate):
    """Exact steady state in steady simple shear at the given rate (rate >= 0)."""
    wC, wR = p['tau_C'] * rate, p['tau_R'] * rate
    xC, xR = 1 + 2 * wC ** 2, 1 + 2 * wR ** 2
    if rate == 0:
        return Y_REST.copy()
    e = np.exp(2 * _d_r(xR, wR))
    m, tl = p['m'], p['tau_lam']

    def f(lam):
        return -2 * lam * rate * wR + (1 - lam) / tl * (1 - lam ** (2 - m) * e)

    lam = brentq(f, 0.0, min(1.0, 1.001 * e ** (-1.0 / (2 - m))), xtol=1e-300, rtol=1e-14, maxiter=500)
    return np.array([xC, wC, xR, wR, lam])
