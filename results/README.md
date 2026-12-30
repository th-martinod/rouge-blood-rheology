# Results

| File or folder | Content |
|---|---|
| `fits.json` | every fit: starting point, parameters, cost, relative errors, correlations |
| `params_final.json` | parameters of the selected model (fit E2) |
| `tables/` | tables of the article and of the supplementary material, and those below, as CSV |
| `predictions/` | predictions without refitting, second dataset, and sensitivity studies |

## Fits

| Fit | Model |
|---|---|
| 1 | Langmuir coupling, activation on, all free |
| B1 | ζ<sub>c</sub> = 2, activation on |
| B2 | ζ<sub>c</sub> → ∞, activation on |
| C1 | ζ<sub>c</sub> = 2, activation off |
| C2 | ζ<sub>c</sub> = 2, activation on with free exponent <i>d</i> |
| D | C1 written with the viscosities of the two modes |
| E1 | ζ<sub>c</sub> = 2, activation off, plasma viscosity |
| E2 | ζ<sub>c</sub> → ∞, activation off, plasma viscosity (selected) |

## Cost of each experiment

Contribution of each step experiment to the cost Φ, multiplied by 100. Rates in s⁻¹.

| Fit | Up, 5 | Up, 10 | Up, 20 | Down, 5 | Down, 10 | Down, 20 | Total |
|---|---|---|---|---|---|---|---|
| 1 | 0.438 | 0.341 | 0.186 | 0.383 | 0.156 | 0.265 | 1.7703 |
| B1 | 0.461 | 0.354 | 0.208 | 0.384 | 0.153 | 0.274 | 1.8343 |
| B2 | 0.437 | 0.341 | 0.184 | 0.384 | 0.157 | 0.265 | 1.7675 |
| C1 | 0.460 | 0.354 | 0.207 | 0.384 | 0.153 | 0.274 | 1.8331 |
| C2 | 0.461 | 0.354 | 0.207 | 0.384 | 0.153 | 0.274 | 1.8335 |
| D | 0.460 | 0.354 | 0.207 | 0.384 | 0.153 | 0.274 | 1.8331 |
| E1 | 0.447 | 0.373 | 0.231 | 0.380 | 0.146 | 0.275 | 1.8508 |
| E2 | 0.438 | 0.339 | 0.182 | 0.385 | 0.158 | 0.265 | 1.7669 |

## Correlations of the fitting variables

From the covariance matrix linearized about each optimum. The variables are fitted as logarithms, and ζ<sub>c</sub> through its
excess over the admissibility bound. In the fits with a variable at its bound (1, B1, B2, C2) the linearized matrix is
sensitive to the numerical derivatives, and repeating the fit with other library versions can change some entries by about 0.1.

### Fit 1

| | G<sub>C</sub> | η<sub>C</sub> | τ<sub>C</sub> | G<sub>R</sub> | τ<sub>R</sub> | τ<sub>λ</sub> | τ<sub>aggr</sub> | ζ<sub>c</sub> |
|---|---|---|---|---|---|---|---|---|
| G<sub>C</sub> | 1.00 |  |  |  |  |  |  |  |
| η<sub>C</sub> | 0.01 | 1.00 |  |  |  |  |  |  |
| τ<sub>C</sub> | −0.96 | −0.00 | 1.00 |  |  |  |  |  |
| G<sub>R</sub> | −0.20 | −0.91 | 0.20 | 1.00 |  |  |  |  |
| τ<sub>R</sub> | −0.09 | 0.79 | 0.05 | −0.92 | 1.00 |  |  |  |
| τ<sub>λ</sub> | −0.58 | −0.17 | 0.47 | 0.18 | 0.06 | 1.00 |  |  |
| τ<sub>aggr</sub> | −0.66 | −0.45 | 0.54 | 0.45 | −0.15 | 0.92 | 1.00 |  |
| ζ<sub>c</sub> | −0.47 | 0.16 | 0.34 | −0.14 | 0.29 | 0.85 | 0.63 | 1.00 |

### Fit B1

| | G<sub>C</sub> | η<sub>C</sub> | τ<sub>C</sub> | G<sub>R</sub> | τ<sub>R</sub> | τ<sub>λ</sub> | τ<sub>aggr</sub> |
|---|---|---|---|---|---|---|---|
| G<sub>C</sub> | 1.00 |  |  |  |  |  |  |
| η<sub>C</sub> | 0.01 | 1.00 |  |  |  |  |  |
| τ<sub>C</sub> | −0.97 | 0.01 | 1.00 |  |  |  |  |
| G<sub>R</sub> | −0.15 | −0.94 | 0.12 | 1.00 |  |  |  |
| τ<sub>R</sub> | −0.02 | 0.86 | 0.02 | −0.96 | 1.00 |  |  |
| τ<sub>λ</sub> | −0.15 | −0.29 | 0.18 | 0.28 | −0.19 | 1.00 |  |
| τ<sub>aggr</sub> | −0.38 | −0.73 | 0.32 | 0.70 | −0.53 | 0.75 | 1.00 |

### Fit B2

| | G<sub>C</sub> | η<sub>C</sub> | τ<sub>C</sub> | G<sub>R</sub> | τ<sub>R</sub> | τ<sub>λ</sub> | τ<sub>aggr</sub> |
|---|---|---|---|---|---|---|---|
| G<sub>C</sub> | 1.00 |  |  |  |  |  |  |
| η<sub>C</sub> | 0.09 | 1.00 |  |  |  |  |  |
| τ<sub>C</sub> | −0.97 | −0.06 | 1.00 |  |  |  |  |
| G<sub>R</sub> | −0.31 | −0.90 | 0.28 | 1.00 |  |  |  |
| τ<sub>R</sub> | 0.07 | 0.79 | −0.07 | −0.93 | 1.00 |  |  |
| τ<sub>λ</sub> | −0.40 | −0.59 | 0.37 | 0.59 | −0.38 | 1.00 |  |
| τ<sub>aggr</sub> | −0.54 | −0.72 | 0.46 | 0.72 | −0.46 | 0.92 | 1.00 |

### Fit C1

| | G<sub>C</sub> | η<sub>C</sub> | τ<sub>C</sub> | G<sub>R</sub> | τ<sub>R</sub> | τ<sub>λ</sub> |
|---|---|---|---|---|---|---|
| G<sub>C</sub> | 1.00 |  |  |  |  |  |
| η<sub>C</sub> | −0.43 | 1.00 |  |  |  |  |
| τ<sub>C</sub> | −0.96 | 0.38 | 1.00 |  |  |  |
| G<sub>R</sub> | 0.18 | −0.88 | −0.15 | 1.00 |  |  |
| τ<sub>R</sub> | −0.28 | 0.81 | 0.24 | −0.97 | 1.00 |  |
| τ<sub>λ</sub> | 0.21 | 0.56 | −0.10 | −0.50 | 0.36 | 1.00 |

### Fit C2

| | G<sub>C</sub> | η<sub>C</sub> | τ<sub>C</sub> | G<sub>R</sub> | τ<sub>R</sub> | τ<sub>λ</sub> | τ<sub>aggr</sub> | d |
|---|---|---|---|---|---|---|---|---|
| G<sub>C</sub> | 1.00 |  |  |  |  |  |  |  |
| η<sub>C</sub> | −0.21 | 1.00 |  |  |  |  |  |  |
| τ<sub>C</sub> | −0.97 | 0.20 | 1.00 |  |  |  |  |  |
| G<sub>R</sub> | 0.02 | −0.91 | −0.01 | 1.00 |  |  |  |  |
| τ<sub>R</sub> | −0.16 | 0.84 | 0.13 | −0.96 | 1.00 |  |  |  |
| τ<sub>λ</sub> | 0.11 | 0.23 | −0.02 | −0.21 | 0.17 | 1.00 |  |  |
| τ<sub>aggr</sub> | −0.27 | −0.44 | 0.23 | 0.43 | −0.31 | 0.24 | 1.00 |  |
| d | −0.08 | 0.09 | 0.07 | −0.05 | 0.05 | −0.17 | 0.45 | 1.00 |

### Fit D

| | η<sub>p</sub><sup>C</sup> | τ<sub>C</sub> | η<sub>R</sub> | τ<sub>R</sub> | η<sub>C</sub> | τ<sub>λ</sub> |
|---|---|---|---|---|---|---|
| η<sub>p</sub><sup>C</sup> | 1.00 |  |  |  |  |  |
| τ<sub>C</sub> | −0.73 | 1.00 |  |  |  |  |
| η<sub>R</sub> | −0.26 | 0.21 | 1.00 |  |  |  |
| τ<sub>R</sub> | −0.30 | 0.24 | −0.37 | 1.00 |  |  |
| η<sub>C</sub> | −0.43 | 0.38 | −0.64 | 0.81 | 1.00 |  |
| τ<sub>λ</sub> | 0.37 | −0.10 | −0.71 | 0.36 | 0.56 | 1.00 |

### Fit E1

| | η<sub>p</sub><sup>C</sup> | τ<sub>C</sub> | η<sub>R</sub> | τ<sub>R</sub> | τ<sub>λ</sub> |
|---|---|---|---|---|---|
| η<sub>p</sub><sup>C</sup> | 1.00 |  |  |  |  |
| τ<sub>C</sub> | −0.63 | 1.00 |  |  |  |
| η<sub>R</sub> | −0.68 | 0.57 | 1.00 |  |  |
| τ<sub>R</sub> | 0.15 | −0.20 | 0.36 | 1.00 |  |
| τ<sub>λ</sub> | 0.81 | −0.35 | −0.48 | −0.12 | 1.00 |

### Fit E2

| | η<sub>p</sub><sup>C</sup> | τ<sub>C</sub> | η<sub>R</sub> | τ<sub>R</sub> | τ<sub>λ</sub> |
|---|---|---|---|---|---|
| η<sub>p</sub><sup>C</sup> | 1.00 |  |  |  |  |
| τ<sub>C</sub> | −0.62 | 1.00 |  |  |  |
| η<sub>R</sub> | −0.70 | 0.56 | 1.00 |  |  |
| τ<sub>R</sub> | 0.20 | −0.26 | 0.28 | 1.00 |  |
| τ<sub>λ</sub> | 0.79 | −0.33 | −0.52 | −0.16 | 1.00 |
