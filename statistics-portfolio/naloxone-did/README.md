# Naloxone Access Laws and Opioid Overdose Deaths

STAT 689 (Causal Inference) final project. A staggered difference-in-differences study of whether
state naloxone access laws reduced opioid overdose deaths, 2005–2016.

**Question.** Did a state's first law letting people get naloxone without their own prescription
(pharmacist dispensing or third-party prescribing) change its opioid overdose death rate?

**Estimand.** ATT(g, t) = E[Y_t(1) − Y_t(0) | G = g], averaged by years since adoption, e = t − g.

**Design.** Callaway–Sant'Anna difference-in-differences with not-yet-treated states as controls, a
universal base year (g − 1), and a state-cluster bootstrap. HonestDiD sensitivity analysis for
violations of parallel trends.

**Main finding.** No detectable effect in the first three years: +1.34 deaths per 100,000 (95% CI
about −2.7 to 5.4). Pre-adoption estimates are consistently negative, which means adopting states'
deaths were already rising faster before the law. States selected into treatment based on trends,
so parallel trends fails. If the pre-adoption differential trend is extended linearly and
subtracted, the interval is −3.7 to 2.1, centred near zero.

## Folder structure

```
data/raw/        downloaded source files (unchanged)
  nchs_state_drug.csv          NCHS drug poisoning mortality by state, 1999–2016
  kff_state_opioid_raw.csv     the KFF tables extracted, before cleaning
  pdaps/naloxone_laws.xlsx     PDAPS naloxone law data (use the "Statistical" sheet)
data/clean/      analysis-ready panels
  state_year_opioid_rates_1999_2024.csv   OUTCOME: opioid and all-drug death rates per 100k
  state_year_drug_deaths_1999_2016.csv    NCHS deaths and population (population weights)
  naloxone_law_adoption_dates.csv         first effective date of each law type, by state
  naloxone_law_state_year.csv             TREATMENT: state x year law indicators, 1999–2024
scripts/         run in numbered order from the project root
output/          estimates (CSV), run logs, figures used in the slides
```

## How to run

Run every script from the project folder (the one containing this README).

```
python3 scripts/01_get_outcome_data.py        # downloads + builds the outcome panel
python3 scripts/02_build_treatment.py         # downloads PDAPS + builds treatment panels
Rscript scripts/03_main_analysis.R            # main spec (unweighted, either law)
Rscript scripts/03_main_analysis.R weighted   # population-weighted (backup slide)
Rscript scripts/03_main_analysis.R pharm_only # pharmacist dispensing only
python3 scripts/04_python_cross_check.py      # hand-written CS estimator + TWFE contrast
Rscript scripts/05_robustness_thirdparty.R    # treatment-definition robustness
Rscript scripts/06_upgrade_robustness.R       # standing order -> direct authority (backup)
python3 scripts/07_figures.py                 # figures for the slides
```

Scripts 01 and 02 re-download the source data. The clean panels are already in `data/clean`, so you
can start at step 03. Two downloaded files are left out of this repository: the KFF web page
(`data/raw/kff.html`, needed by scripts 01 and 07) and the PDAPS codebook PDF. Running script 01
re-downloads the KFF page; the codebook is on the PDAPS site linked below.

### Software

Tested with R 4.3.3 (did 2.5.1, HonestDiD 0.2.8, CVXR 1.0-12, dplyr) and Python 3.13 (pandas, numpy,
statsmodels, matplotlib, openpyxl).

HonestDiD depends on CVXR. Recent CVXR versions need the Matrix package 1.7 or newer, which needs
R 4.4 or newer. On R 4.4+, `install.packages(c("did", "HonestDiD", "dplyr"))` works. On R 4.3,
install CVXR 1.0-12 from the CRAN archive first, then `install.packages("HonestDiD", dependencies = FALSE)`.

## Variables and coding

**Outcome** (`opioid_rate`): age-adjusted opioid overdose deaths per 100,000. These are deaths with
a drug-overdose underlying cause (ICD-10 X40–X44, X60–X64, X85, Y10–Y14) and an opioid
multiple-cause code (T40.0–T40.4, T40.6). Source: CDC WONDER Multiple Cause of Death files, as
compiled by KFF. Cells based on fewer than 20 deaths are suppressed (44 cells, all in 1999–2013,
mostly small states). The KFF all-drug rates match NCHS for all 918 overlapping state-years (largest
difference 0.05, from rounding), and spot checks of 2018–2024 against CDC WONDER matched exactly.

**Treatment** (`G`): the first year in which pharmacist dispensing without a patient-specific
prescription (any method) or third-party prescribing was in effect for at least half the year.
Adoption is treated as absorbing. Three provisions are later coded off in PDAPS (DC direct
authority, New Mexico prescriber immunity, Virginia third-party prescribing); none affects the main
treatment, since DC keeps pharmacist access.

**Sample**: 49 states + DC, 2005–2016. North Dakota is dropped because most of its counts are
suppressed. The sample ends in 2016 because every state had adopted by 2017, leaving no
not-yet-treated comparison states. Cohorts: 2007 (1), 2010 (2), 2013 (7), 2014 (12), 2015 (14),
2016 (8), and 2017 (6; comparison states only).

## Key results (main spec unless noted)

| Result | File | Value |
|---|---|---|
| Average effect, e = 0–3 | `output/average_effect.csv` | +1.34 (SE ≈ 2.0) |
| Pre-period estimates, e = −8 to −2 | `output/event_study.csv` | −0.86 to −1.75 |
| HonestDiD, exact parallel trends (M̄ = 0) | `output/honestdid.csv` | −1.95 to 4.61 |
| HonestDiD, M̄ = 1 | `output/honestdid.csv` | −3.52 to 7.41 |
| Linear pre-trend extended (smoothness, M = 0) | `output/honestdid.csv` | −3.65 to 2.08 |
| Population-weighted average effect | `output/average_effect_popw.csv` | +1.39 (SE ≈ 0.97) |
| Pharmacist-only treatment | `output/average_effect_pharmonly.csv` | +0.53 (SE ≈ 1.8) |
| Treatment-definition robustness | `output/robustness_treatment_definition.csv` | all CIs include 0 |
| Upgrade to direct authority (4 treated states) | `output/robustness_upgrade_direct_authority.csv` | −3.4 to −0.2, all CIs include 0 |

Point estimates and HonestDiD bounds are deterministic. Standard errors come from a bootstrap and
move slightly between package versions: this rerun gives SE 2.05 for the main estimate, against
2.02 in the slides. For the same reason, the number of pre-period intervals that exclude zero is
5 or 6 of 7 depending on the run, because e = −7 and e = −8 sit right at the boundary. Saying "most"
is safe.

## Sources

- Center for Public Health Law Research. *Naloxone Overdose Prevention Laws*. Prescription Drug Abuse
  Policy System (PDAPS), Temple University Beasley School of Law. Data through January 1, 2022.
  https://pdaps.org/datasets/laws-regulating-administration-of-naloxone-1501695139
- Centers for Disease Control and Prevention, National Center for Health Statistics. Multiple Cause of
  Death files, 1999–2024, CDC WONDER Online Database, compiled by KFF State Health Facts, "Opioid
  Overdose Death Rates and All Drug Overdose Death Rates per 100,000 Population (Age-Adjusted)."
  https://www.kff.org/state-health-policy-data/state-indicator/opioid-overdose-death-rates/
- National Center for Health Statistics. Drug Poisoning Mortality by State: United States.
  https://data.cdc.gov/resource/xbxb-epbu
- Callaway, B. and Sant'Anna, P. H. C. (2021). Difference-in-differences with multiple time periods.
  *Journal of Econometrics*.
- Rambachan, A. and Roth, J. (2023). A more credible approach to parallel trends. *Review of Economic
  Studies*.
