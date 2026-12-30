# Experimental data

Shear rheology of human blood measured by M. Armstrong and coworkers. No new measurements were performed for this work.

| Folder | Dataset | Source |
|---|---|---|
| `experimental/FEB20/` | Donor 3 of the article, hematocrit 42.2 % | doi:[10.17632/s672yykhf2.1](https://doi.org/10.17632/s672yykhf2.1) |
| `experimental/FEB19/` | Second dataset, supplementary material | doi:[10.17632/8pbktvbx2z.1](https://doi.org/10.17632/8pbktvbx2z.1) |

Both are published in Mendeley Data by M. Armstrong under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and
described in M. Armstrong *et al.*, J. Rheol. 66, 327–347 (2022). The CSV files are a selection of the original
spreadsheets, converted with `rouge.data.extract`. The values were not changed, apart from rounding and from the strain of the oscillatory
files, given here as a fraction instead of a percentage.

The measurements used a strain-controlled ARES-G2 rheometer (TA Instruments) in a double-wall Couette geometry at 37 °C,
after a preshear of 300 s⁻¹ for 30 s.

## Files

| File | Protocol | Columns |
|---|---|---|
| `start_{5,10,20}.csv` | step-up from 0.1 s⁻¹ to 5, 10, and 20 s⁻¹ | step time (s), stress (Pa), strain (%), shear rate (s⁻¹), after three header rows |
| `relax_{5,10,20}.csv` | step-down from 5, 10, and 20 s⁻¹ to 0.1 s⁻¹ | same as above |
| `steady.csv` | steady shear | rate (s⁻¹), stress (Pa) |
| `laos_w{ω}_g{γ0}.csv` | large amplitude oscillatory shear, ω in rad/s | time (s), stress (Pa), strain |
| `udlaos_w{ω}_g{γ0}.csv` | unidirectional large amplitude oscillatory shear | time (s), stress (Pa), strain |

The stress is the one reported by the rheometer, −τ<sub>xy</sub> in the convention of the article.
