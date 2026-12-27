# ROUGE: a thermodynamically consistent rheological model of human blood

**ROUGE** (*ROUleaux model Guided by free Energy*) is a fully tensorial structural model of human blood. It describes the
deformation of individual red blood cells and of rouleaux with two conformation tensors, $\boldsymbol c^C$ and
$\boldsymbol c^R$, and the degree of aggregation with a scalar structure parameter $\lambda\in[0,1]$. A single postulated
Helmholtz free energy determines the stress, the relaxation of the three microstructural variables and the entropy
generation, so the model satisfies the second law of thermodynamics in any flow.

ROUGE extends the tensorial enhanced thixotropic viscoelastic (t-ETV) model of Armstrong *et al.* (J. Rheol., 2022) and
is fitted here to their published step-up and step-down shear experiments. This repository contains the code, data and
results of the accompanying article:

> T. Martinod, A. Córdoba and J. D. Schieber, *Thermodynamically consistent thixotropic viscoelastic modeling of human
> blood from a conformational free energy* (in preparation).

## Selected model

In simple shear $\boldsymbol v=(\dot\gamma(t)\,y,0,0)$, starting from rest, the selected model (fit E2: low-coverage limit
of the Langmuir coupling, no shear activation, solvent viscosity equal to that of plasma) reads

$$
\begin{aligned}
-\tau_{xy} &= \eta_C\dot\gamma + G_C\,c^C_{xy} + G_R\lambda^m c^R_{xy},\\
\dot c^A_{xx} &= 2\dot\gamma\,c^A_{xy} - (c^A_{xx}-1)/\tau_A, \qquad \dot c^A_{xy} = \dot\gamma - c^A_{xy}/\tau_A, \qquad A\in\{C,R\},\\
\dot\lambda &= -2\lambda\dot\gamma\,c^R_{xy} + \frac{1-\lambda}{\tau_\lambda}\left(1-\lambda^{2-m}e^{2D_R}\right),
\qquad D_R = c^R_{xx}-\ln\left[c^R_{xx}-(c^R_{xy})^2\right]-1 .
\end{aligned}
$$

| Parameter | Value | |
|---|---|---|
| $\eta_p^C=G_C\tau_C$ | $4.13\times10^{-3}$ Pa s | fitted |
| $\tau_C$ | $2.97\times10^{-2}$ s | fitted |
| $\eta_R=G_R\tau_R$ | $8.05\times10^{-3}$ Pa s | fitted |
| $\tau_R$ | $5.09\times10^{-3}$ s | fitted |
| $\tau_\lambda$ | $0.265$ s | fitted |
| $\eta_C$ | $1.2\times10^{-3}$ Pa s | fixed (plasma at 37 °C) |
| $m$ | $3/2$ | fixed (t-ETV) |

The full parameter set is in [`results/params_final.json`](results/params_final.json).

## Repository structure

```
├── notebooks/
│   └── ROUGE_model_fits_figures.ipynb   # the whole analysis (see below)
├── data/
│   └── experimental/                    # step-up (start_*) and step-down (relax_*) data, donor 3
├── results/                             # fits, selected parameters, tables of the article and of the SM
├── figures/
│   ├── final/                           # article figures with the selected model
│   ├── fit_comparison/                  # initial parameters, fit 1 and E2 against each experiment
│   └── initial/                         # exploratory simulations with the initial parameters
└── requirements.txt
```

The notebook has four sections:

1. **Symbolic model (SymPy)** – free energy, kinematics, stress, relaxation functions and entropy generation, with
   symbolic checks of the admissibility conditions and of the stress proposition.
2. **Lambdify and exploratory simulations** – numerical versions of the four model variants; startup, relaxation and
   reversal with the initial parameters.
3. **Experiments and parameter estimation** – objective function, bounds and the fit sequence 1, B1, B2, C1, C2, D, E1,
   E2 of the article (Table II).
4. **Article figures** – figures, numbers quoted in the text and supplementary tables.

## Reproducing the results

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
cd notebooks
jupyter nbconvert --to notebook --execute ROUGE_model_fits_figures.ipynb --inplace
```

or open the notebook in Jupyter and run all cells. The notebook must be run from `notebooks/`, since its paths are
relative to that folder.

* With `RUN_FITS = True` (default) the eight fits are recomputed in about 5 minutes and saved to `results/fits.json`.
  With `RUN_FITS = False` they are read from that file and the notebook runs in about a minute.
* The figure labels are typeset with LaTeX using Latin Modern fonts, which requires a LaTeX distribution with the
  `lmodern`, `amsmath` and `cm-super` packages, and `dvipng` (all included in a full TeX Live or MiKTeX installation).

The notebook is stored without outputs; the figures are tracked as PDF in `figures/` (PNG copies are generated locally
but ignored by git).

## Revision computations

```bash
python scripts/run_all.py   # tables and numbers in results/revision/, figures in figures/revision/
python -m pytest            # E2 reproduced, 0 <= lambda <= 1, entropy generation >= 0, N2 = 0
```

`rouge/` holds the selected model, the data readers, the fitting routine and the oscillatory predictions.
The CSV files added for the revision (`data/experimental/`) were derived from the original spreadsheets
with `rouge.data.extract_all`; the spreadsheets themselves are not part of the repository.
The LAOS, UDLAOS and steady-shear results are predictions with the parameters of the step fit.

## Data

The experimental data are those of donor 3 of Armstrong *et al.*, published in the Mendeley dataset
doi:[10.17632/s672yykhf2.1](https://doi.org/10.17632/s672yykhf2.1). No new measurements were performed for this work.
See [`data/README.md`](data/README.md) for details.

## Correspondence with the figures of the article

| Article | Files in `figures/final/` |
|---|---|
| Fig. 1, shear-rate histories | `startup_exp_rate`, `relaxation_exp_rate` |
| Fig. 2, shear stress | `startup_exp_stress`, `relaxation_exp_stress` |
| Fig. 3, structure parameter | `startup_exp_lambda`, `relaxation_exp_lambda` |
| Fig. 4, entropy generation | `startup_exp_entropy`, `relaxation_exp_entropy` |
| Fig. 5, flow reversal | `reversal_stress`, `reversal_dlambda`, `reversal_entropy` |
| Supplementary material | `*_entropy_C`, `*_entropy_R`, `*_entropy_lambda`, `*_residuals`, `figures/fit_comparison/` |

The development history of the model (earlier t-ETV, logarithmic and Langmuir notebooks) is preserved in the git history
before this restructuring.
