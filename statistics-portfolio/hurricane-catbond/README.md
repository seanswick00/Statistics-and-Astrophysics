# Modeling Atlantic Hurricanes for Catastrophe Bonds

STAT 544 (Applied Probability) final project, George Mason University, Fall 2026.

**Question.** Hurricane counts are Poisson once the seasonal rate λ is known. Is λ fixed, Gamma-distributed
(giving a negative binomial), or split into two climate regimes? And does that choice change the price of a
catastrophe bond?

**Data.** NOAA IBTrACS v04r01, North Atlantic, 1980–2025: 46 seasons, 743 storms, 319 hurricanes
(peak wind ≥ 64 kt). Mean 6.93 hurricanes per season, variance 9.26.

**Models for λ.**

| # | Assumption about λ | Count distribution |
|---|---|---|
| 1 | Fixed every season | Poisson |
| 2 | New Gamma draw each season | Negative binomial |
| 3 | λ₁ for 1980–94, λ₂ for 1995–2025 (Atlantic Multidecadal Oscillation shift, taken from the literature) | Poisson per regime |

**Bond.** A hypothetical parametric bond modeled on the World Bank's Jamaica cat bond. A storm triggers a loss
if its central pressure inside a Gulf of Mexico + Florida box (24–31°N, 98–79°W) reaches 960 mb or lower. The
loss slides from 30% of principal at 960 mb to 100% at 920 mb. Thinning gives a trigger rate of
6.93 × 0.107 = 0.74 storms per season.

## Key results

- **The climate-regime model fits best.** AIC is 223.5 for regimes, against 233.3 (fixed) and 233.5 (Gamma).
  The likelihood-ratio test of regimes vs. fixed gives p = 0.001.
- **Trigger storms are clearly overdispersed** (dispersion 1.71, p = 0.002). Gamma and regimes fit them
  about equally well (AIC 113.1 and 113.3), and both beat the fixed Poisson (117.0).
- **The model changes the price.** The 2026 interest per $100 of principal is $40.15 (fixed), $34.70 (Gamma)
  and $48.28 (regimes).
- **Backtest, 2000–2025** ($100 per season): investors' running total ends at −$274 (fixed), −$437 (Gamma)
  and −$18 (regimes). Only the regime model priced the post-1995 risk about right.

## Files

| Path | What it is |
|---|---|
| `catbond_analysis.py` | Main analysis: fits the three models, runs the dispersion, χ² and AIC comparisons, prices the 2026 bond, runs the backtest, and writes all figures and tables. |
| `catbond_trigger.R` | Earlier R script used to design the trigger (box and pressure threshold) and compare Poisson and negative binomial fits to trigger counts. |
| `results_output.txt` | Printed output from `catbond_analysis.py`. |
| `tables/season_counts.csv` | Hurricanes, trigger storms and capped loss for each season, 1980–2025. |
| `tables/trigger_events.csv` | The 34 qualifying storms: ID, season, minimum pressure in the box, loss fraction. |
| `tables/backtest_by_season.csv` | Each model's interest and the actual loss, per season. |
| `figures/` | The five report figures. |
| `docs/` | Project proposal and progress report. |

## How to run

The raw IBTrACS file (about 57 MB) is not included. Download `ibtracs.NA.list.v04r01.csv` from
[NOAA NCEI](https://www.ncei.noaa.gov/products/international-best-track-archive) (CSV files, "NA" basin) and save it
as `data/ibtracs.NA.list.v04r01.csv`. Then, from this folder:

```
python3 catbond_analysis.py        # Python 3 with numpy, pandas, scipy, matplotlib
Rscript catbond_trigger.R          # R with dplyr, MASS, ggplot2
```

The script runs in a few seconds. Prices and backtest totals are Monte Carlo estimates, so a rerun can differ
from the report by about $2 on the backtest totals. NOAA updates the file regularly; the copy used here was
downloaded on 2026-12-20 and gives the counts above.

**Reading the file:** row 2 is a units row, and "NA" is the North Atlantic basin code, so it must not be read as
missing. Both scripts handle this.

## Data source

Gahtan, J., et al. (2024). International Best Track Archive for Climate Stewardship (IBTrACS), Version 4r01.
NOAA National Centers for Environmental Information.
