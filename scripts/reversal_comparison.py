#!/usr/bin/env python
"""Structure parameter after a sudden reversal of the flow, in ROUGE and in the t-ETV.

    python scripts/reversal_comparison.py

The kinetics of the t-ETV is that of Eqs. (10)-(13) of Armstrong et al., J. Rheol. 66, 327 (2022), driven by the
plastic part of the shear rate, with the parameters of donor 3 (Table VII). Both models start from steady shear.
Writes results/predictions/reversal_comparison.csv.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from rouge import data, model   # noqa: E402

TAU_BREAK, TAU_AGGR, TAU_LAM, D = 1.147, 4.12e-2, 1.7941, 0.5     # gamma_0,R = 1
OPTS = dict(method='LSODA', rtol=1e-9, atol=1e-12)


def tetv(t, y, g):
    lam, elastic = y
    x = elastic / lam                                              # elastic strain over its maximum
    plastic = g / (2 - x) if g >= 0 else g / (2 + x)
    dlam = (-lam * TAU_BREAK * abs(plastic) + (1 - lam) * (abs(TAU_AGGR * plastic) ** D + 1)) / TAU_LAM
    return [dlam, plastic - x * abs(plastic) + (x * dlam if dlam < 0 else 0)]


def main():
    with open(os.path.join(data.ROOT, 'results', 'params_final.json')) as f:
        p = model.params_from_fit(json.load(f))
    t = np.concatenate([[0], np.logspace(-5, 1.3, 6000)])
    rows = []
    for g in data.RATES:
        steady = solve_ivp(tetv, (0, 200), [1, 0], args=(g,), max_step=0.5, **OPTS).y[:, -1]
        after = solve_ivp(tetv, (0, t[-1]), steady, args=(-g,), max_step=0.01, t_eval=t, **OPTS).y[0]
        rouge = model.integrate(p, lambda s: -g, model.steady_state(p, g), t, rtol=1e-9, atol=1e-12)[4]
        for name, lam in (('t-ETV', after), ('ROUGE', rouge)):
            k = lam.argmax()
            rows.append(dict(model=name, rate=g, steady=lam[0], largest_increase=lam[k] - lam[0], time_of_peak=t[k]))
    out = pd.DataFrame(rows).sort_values(['model', 'rate'])
    out.to_csv(os.path.join(data.ROOT, 'results', 'predictions', 'reversal_comparison.csv'), index=False, float_format='%.4g')
    print(out.to_string(index=False))


if __name__ == '__main__':
    main()
