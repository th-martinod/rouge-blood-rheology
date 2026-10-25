# Experimental data

Shear rheology of human blood, donor 3 (hematocrit 42.2 %), from

* M. Armstrong *et al.*, *Tensorial formulations for improved thixotropic viscoelastic modeling of human blood*,
  J. Rheol. (2022).
* Mendeley dataset doi:[10.17632/s672yykhf2.1](https://doi.org/10.17632/s672yykhf2.1).

Measured with a strain-controlled ARES-G2 rheometer (TA Instruments) in a double-wall Couette geometry at 37 °C, after a
pre-shear of 300 s⁻¹ for 30 s. No new measurements were performed for this work.

## Files

| File | Protocol |
|---|---|
| `experimental/start_{5,10,20}.csv` | step-up from 0.1 s⁻¹ to 5, 10 and 20 s⁻¹ |
| `experimental/relax_{5,10,20}.csv` | step-down from 5, 10 and 20 s⁻¹ to 0.1 s⁻¹ |

Each file has three header rows (protocol, column names, units) followed by the columns

| Column | Units |
|---|---|
| Step time | s |
| Stress (measured shear stress, $-\tau_{xy}$ in the convention of the article) | Pa |
| Strain | % |
| Shear rate | s⁻¹ |

Each record lasts about 63 s and is sampled at logarithmically spaced times (390 stress points in total).

Before making this repository public, check that the license of the Mendeley dataset allows redistribution; otherwise
replace these files by download instructions.
