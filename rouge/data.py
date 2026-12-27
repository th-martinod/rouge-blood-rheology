"""Experimental records.

The step records of donor 3 are the CSV files in data/experimental/. The other records are
derived from the original spreadsheets (not distributed here) with `extract`, and stored as CSV.
"""
import glob
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP_DIR = os.path.join(ROOT, 'data', 'experimental')
RATES = (5, 10, 20)

# folder name -> (subfolder of data/experimental, step sheet)
# 14DEC is left out: in its spreadsheet the step-ups to 10 and 20 1/s repeat the record to 5 1/s.
DATASETS = {'FEB20': '', 'FEB19': 'FEB19'}

_STEP_LABELS = {
    'start': {g: ('.1-->%d' % g, '0.1-->%d' % g) for g in RATES},
    'relax': {g: ('%d-->.1' % g, '%d-->0.1' % g) for g in RATES},
}


def _read(path):
    df = pd.read_csv(path, skiprows=3, header=None).apply(pd.to_numeric, errors='coerce').dropna()
    return df.to_numpy().T


def load_steps(dataset='FEB20'):
    """{(kind, rate): {'t', 'stress', 'rate'}} for the six step experiments."""
    out = {}
    for kind in ('start', 'relax'):
        for g in RATES:
            a = _read(os.path.join(EXP_DIR, DATASETS[dataset], f'{kind}_{g}.csv'))
            out[(kind, g)] = dict(t=a[0], stress=a[1], rate=a[3])
    return out


def load_steady(dataset='FEB20'):
    a = pd.read_csv(os.path.join(EXP_DIR, DATASETS[dataset], 'steady.csv'))
    return a['rate'].to_numpy(), a['stress'].to_numpy()


def load_oscillatory(kind, omega, gamma0, dataset='FEB20'):
    """kind 'laos' or 'udlaos'. Returns (t, stress, strain_oscillatory) or None if not measured."""
    path = os.path.join(EXP_DIR, DATASETS[dataset], f'{kind}_w{omega:g}_g{gamma0:g}.csv')
    if not os.path.exists(path):
        return None
    a = pd.read_csv(path)
    return a['time'].to_numpy(), a['stress'].to_numpy(), a['strain'].to_numpy()


# --------------------------------------------------------------------- extraction from spreadsheets

def _rows(path):
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return {ws.title.strip(): list(ws.iter_rows(values_only=True)) for ws in wb.worksheets}


def _numbers(rows, first_row, cols):
    out = [[r[c] for c in cols] for r in rows[first_row:]
           if max(cols) < len(r) and all(isinstance(r[c], (int, float)) for c in cols)]
    return np.array(out, dtype=float)


def _label(s):
    return str(s).replace('(1/s)', '').replace(' ', '')


def extract(spreadsheet, dataset):
    """Writes the CSV files of one dataset from its original spreadsheet."""
    sheets = _rows(spreadsheet)
    out_dir = os.path.join(EXP_DIR, DATASETS[dataset])
    os.makedirs(out_dir, exist_ok=True)
    steps = sheets['Steps'] if 'Steps' in sheets else sheets['Step UpDown']
    head = {_label(v): c for c, v in enumerate(steps[0]) if v is not None}
    for kind in ('start', 'relax'):
        for g in RATES:
            col = next(head[k] for k in _STEP_LABELS[kind][g] if k in head)
            a = _numbers(steps, 3, [col, col + 1, col + 2, col + 3])
            target = os.path.join(out_dir, f'{kind}_{g}.csv')
            if dataset == 'FEB20' and os.path.exists(target):
                old = _read(target).T
                if old.shape != a.shape or not np.allclose(old, a, rtol=6e-3, atol=1e-5):
                    raise ValueError(f'{target} differs from the spreadsheet')
                continue
            title = f'{dataset} step {kind} {g} 1/s'
            with open(target, 'w') as f:
                f.write(f'{title},,,\nStep time,Stress,Strain,Shear rate\ns,Pa,%,1/s\n')
                for r in a:
                    f.write(','.join(f'{v:.10g}' for v in r) + '\n')
    ss = next(v for k, v in sheets.items() if k.startswith('SS'))
    block = []                       # first block only: the sheet may stack other datasets below
    for r in ss[1:]:
        if isinstance(r[0], (int, float)) and isinstance(r[1], (int, float)):
            block.append(r[:2])
        elif block:
            break
    a = np.array(block, dtype=float)
    pd.DataFrame(a, columns=['rate', 'stress']).to_csv(os.path.join(out_dir, 'steady.csv'), index=False)
    for name, rows in sheets.items():
        kind = 'udlaos' if name.startswith('UDLAOS') else 'laos' if name.startswith('LAOS') else None
        if kind is None:
            continue
        for c, v in enumerate(rows[0]):
            if v is None or 'omega=' not in str(v):
                continue
            omega = float(str(v).split('omega=')[1].replace(';', ' ').split()[0])
            gamma0 = float(str(v).split('Gamma=')[1])
            a = _numbers(rows, 3, [c, c + 1, c + 2])
            if len(a) == 0:
                continue
            df = pd.DataFrame(dict(time=a[:, 0], stress=a[:, 1], strain=a[:, 2] / 100))
            df.to_csv(os.path.join(out_dir, f'{kind}_w{omega:g}_g{gamma0:g}.csv'), index=False,
                      float_format='%.8g')


def extract_all(folder):
    """`folder` holds one subfolder per unzipped dataset (FEB20, FEB19)."""
    for dataset in DATASETS:
        path = glob.glob(os.path.join(folder, dataset, '**', '*.xlsx'), recursive=True)[0]
        extract(path, dataset)
