# ROUGE: a thermodynamically consistent rheological model of human blood

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Code, data, and results of the article

> T. Martinod, A. Córdoba, and J. D. Schieber, *Thermodynamically consistent thixotropic viscoelastic modeling of human
> blood from a conformational free energy*, submitted to the Journal of Rheology (2026).

**ROUGE** (*ROUleaux model Guided by free Energy*) describes the deformation of single red blood cells and of rouleaux
with two conformation tensors, and the degree of aggregation with a structure parameter λ between 0 and 1. One free energy
determines the stress, the relaxation of the three variables, and the entropy generation, so the second law holds in any
flow. ROUGE is a family of models that reproduces the rouleaux stress of the t-ETV model of Armstrong *et al.*
(J. Rheol. 66, 327–347, 2022). Here we test one simple member of it, with a Langmuir coupling, against step experiments on
human blood.

## The model

The free energy per unit mass contains one free function φ, which couples aggregation to the deformation of the rouleaux.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/equations/free_energy-dark.svg">
  <img alt="Conformational free energy of ROUGE" src="docs/equations/free_energy-light.svg">
</picture>

The stress that follows from it does not depend on φ.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/equations/stress-dark.svg">
  <img alt="Stress of ROUGE" src="docs/equations/stress-light.svg">
</picture>

The data select the low-coverage limit of the Langmuir coupling, without shear activation (fit E2). In simple shear from
rest it reads

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/equations/simple_shear-dark.svg">
  <img alt="Selected model in simple shear" src="docs/equations/simple_shear-light.svg">
</picture>

with these parameters.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/equations/parameters-dark.svg">
  <img alt="Parameters of the selected model" src="docs/equations/parameters-light.svg">
</picture>

## Quick start

```bash
git clone https://github.com/th-martinod/rouge-blood-rheology.git
cd rouge-blood-rheology
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python -m pytest                                      # a few seconds
```

Simulate the stress after a step in shear rate with the selected model:

```python
import json
import numpy as np
from rouge import model

p = model.params_from_fit(json.load(open('results/params_final.json')))
t = np.logspace(-3, 1, 200)                                # s
y = model.integrate(p, lambda s: 10.0, model.Y_REST, t)    # shear rate of 10 1/s, from rest
stress = model.shear_stress(p, y, 10.0)                    # Pa
structure = y[4]                                           # λ
```

## Repository structure

| Folder | Content |
|---|---|
| [`rouge/`](rouge) | Python package: selected model, data readers, least-squares fit, oscillatory predictions |
| [`notebooks/`](notebooks) | Symbolic derivation of the model, sequence of fits, and figures of the article |
| [`scripts/`](scripts) | Predictions without refitting, second dataset, sensitivity studies, and other cellular stresses |
| [`data/`](data) | Experimental data, with their origin and format |
| [`results/`](results) | Fitted parameters, tables, and predictions |
| [`figures/`](figures) | Figures of the article and of the supplementary material, and exploratory ones |
| [`tests/`](tests) | Checks: fit reproduced, 0 ≤ λ ≤ 1, nonnegative entropy generation, zero second normal stress difference |
| [`docs/equations/`](docs/equations) | LaTeX source of the equations on this page |

## Reproducing the results

| Command | Produces | Time |
|---|---|---|
| `cd notebooks && jupyter nbconvert --to notebook --execute --inplace ROUGE_model_fits_figures.ipynb` | `results/fits.json`, `results/tables/`, `figures/article/`, most of `figures/supplementary/` | 5 min |
| `python scripts/run_predictions.py` | `results/predictions/` and the other supplementary figures | 10 min |
| `python scripts/fit_cell_models.py` | `results/tables/cell_models.csv` | 2 min |
| `python scripts/reversal_comparison.py` | `results/predictions/reversal_comparison.csv` | a few seconds |

Set `RUN_FITS = False` in the notebook to read the fits from `results/fits.json` instead of repeating them. The figure
labels are typeset with LaTeX and need the `lmodern`, `amsmath`, and `cm-super` packages and `dvipng`, which are part of a
full TeX Live or MiKTeX installation.

## Where each figure and table comes from

| Article | File |
|---|---|
| Table I, sequence of fits | `results/tables/fit_sequence.csv` |
| Table III, selected parameters | `results/tables/parameters_E2.csv` |
| Fig. 3, shear stress | `figures/article/*_exp_stress.pdf` |
| Fig. 4, structure parameter | `figures/article/*_exp_lambda.pdf` |
| Fig. 5, entropy generation | `figures/article/*_exp_entropy.pdf` |
| Fig. 6, flow reversal | `figures/article/reversal_*.pdf` |
| Sec. VII D, reversal compared with the t-ETV | `results/predictions/reversal_comparison.csv` |

| Supplementary material | File |
|---|---|
| Tables S3 and S4, all fits | `results/tables/parameters_all_fits.csv`, `relative_errors.csv` |
| Table S5, other cellular stresses | `results/tables/cell_models.csv` |
| Table S6, second dataset | `results/predictions/donors.csv` |
| Table S7 and Fig. S8, exponent *m* | `results/predictions/m_sensitivity.csv`, `figures/supplementary/m_cost.pdf` |
| Fig. S1, shear-rate histories | `figures/supplementary/*_exp_rate.pdf` |
| Figs. S2 and S3, fits and residuals | `figures/supplementary/start_*.pdf`, `relax_*.pdf`, `*_residuals.pdf` |
| Figs. S4 to S7, oscillatory and steady shear | `figures/supplementary/oscillatory_errors.pdf`, `laos_*.pdf`, `udlaos_*.pdf`, `steady_stress.pdf` |
| Fig. S9, first normal stress difference | `figures/supplementary/startup_N1.pdf`, `steady_N1.pdf` |
| Fig. S10, rouleaux relaxation time | `figures/supplementary/tau_R_profile.pdf` |
| Fig. S11, contributions to the entropy generation | `figures/supplementary/*_entropy_{C,R,lambda}.pdf` |

The [correlation matrices and the cost of each experiment](results/README.md) are given only here, for every fit.

## Data and license

The code is released under the [MIT License](LICENSE). The experimental data were measured by M. Armstrong and coworkers
and are published in Mendeley Data under CC BY 4.0 (doi:[10.17632/s672yykhf2.1](https://doi.org/10.17632/s672yykhf2.1) and
doi:[10.17632/8pbktvbx2z.1](https://doi.org/10.17632/8pbktvbx2z.1)). Please cite them if you use the data, and see
[`data/README.md`](data/README.md). To cite the code, use [`CITATION.cff`](CITATION.cff).
