"""LAOS and UDLAOS predictions (no refitting).

The imposed rate is reconstructed from the recorded strain, gamma(t) = A sin(omega t + phi),
whose amplitude and phase are fitted to each record. In UDLAOS the recorded strain holds only
the oscillatory part, and the imposed rate is gamma0 omega [1 + cos(omega t + phi)].
"""
import numpy as np

from .model import Y_REST, integrate, shear_stress


def strain_phase(t, strain, omega):
    m = t > 2 * np.pi / omega
    A = np.c_[np.sin(omega * t[m]), np.cos(omega * t[m]), np.ones(m.sum())]
    s, c, _ = np.linalg.lstsq(A, strain[m], rcond=None)[0]
    return float(np.hypot(s, c)), float(np.arctan2(c, s))


def rate_function(kind, omega, amplitude, phase):
    offset = 1.0 if kind == 'udlaos' else 0.0
    return lambda t: amplitude * omega * (offset + np.cos(omega * t + phase))


def predict(p, kind, omega, record, rtol=1e-7, atol=1e-10):
    """Simulates from rest and returns the comparison over the periodic regime.

    The first two periods are discarded. The error is the RMS difference divided by the
    largest measured stress magnitude.
    """
    t, stress, strain = record
    amp, phase = strain_phase(t, strain, omega)
    rate = rate_function(kind, omega, amp, phase)
    period = 2 * np.pi / omega
    y = integrate(p, rate, Y_REST, t, rtol=rtol, atol=atol, max_step=period / 200)
    if y is None:
        return None
    model = shear_stress(p, y, rate(t))
    keep = t > 2 * period
    error = np.sqrt(np.mean((model[keep] - stress[keep]) ** 2)) / np.max(np.abs(stress[keep]))
    return dict(t=t[keep], stress=stress[keep], model=model[keep], rate=rate(t[keep]),
                strain=amp * np.sin(omega * t[keep] + phase), error=float(error),
                lam=y[4][keep], periods=float((t[-1] - 2 * period) / period))
