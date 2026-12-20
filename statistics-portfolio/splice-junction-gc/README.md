# STAT 554 final project: GC content at splice junctions

**Question.** Is the average GC fraction (share of G and C letters) of 60-letter DNA windows centered on an
EI (exon -> intron) junction higher than for ordinary windows with no junction (N)?
Data: Kaggle "Splice-junction Gene Sequences Dataset" (muhammetvarl), 3,186 windows.
Design: 48 EI + 48 N windows, random sample with seed 554, duplicate sequences removed (every copy), GC computed
without the 4 central junction-motif positions (indices 29-32 in R, 28-31 in Python).

## Folder
```
data/
  dna.csv                  the Kaggle file (3,186 rows; 180 one-hot columns + class: 1 = EI, 2 = IE, 3 = N)
  sample_ei_vs_n.csv       the exact 96 sampled windows (row_id, class, group, gc); written by code/analysis.py
code/
  analysis.py              decodes the data, removes duplicates, draws the sample (seed 554), runs all tests (Python)
  gc_analysis.R            the same analysis in base R: assumption checks, Welch t, permutation, Wilcoxon
  gc_onesided.R            one-sided versions (EI > N) of the three tests + one-sided permutation figure
  gc_figures.R             the five slide figures (ggplot2)
  power_design_check.py    early power simulation that led to the EI vs N, 48-per-group design
figures/                   figures made by the R scripts (the ones used on the slides)
output/
  results.txt              full Python output
  gc_analysis_R_output.txt, gc_onesided_R_output.txt   full R output
  python_figures/          earlier matplotlib versions of the figures
```

## How to run
Python (3.9+, numpy, pandas, scipy, matplotlib), from this folder:
`python3 code/analysis.py data/dna.csv output`  (rewrites sample_ei_vs_n.csv and results.txt)

R (base R for the analysis; ggplot2 for figures), from this folder, e.g. in R:
`setwd("path/to/stat554_project"); source("code/gc_analysis.R"); source("code/gc_onesided.R"); source("code/gc_figures.R")`

## Decoding
Each window has 60 letters x 3 bits: A = 100, C = 010, G = 001, T = 000 (checked: GT at positions 31-32 in 99% of EI windows,
AG at 29-30 in 99.5% of IE windows).

## Results (n = 48 EI, 48 N)
| | EI | N |
|---|---|---|
| mean GC | 0.544 | 0.509 |
| SD | 0.117 | 0.134 |
Gap 0.035; standard error of the difference 0.026 (about 1.4 SEs).

Assumptions: Shapiro-Wilk EI p = 0.36, N p = 0.039; Levene p = 0.27 (mean-centered), 0.26 (median-centered); no outliers by 1.5 x IQR.

| Test | Two-sided p | One-sided (EI > N) p |
|---|---|---|
| Welch t-test | 0.177 (95% CI -0.016 to 0.086) | 0.089 (95% lower bound -0.008) |
| Permutation (10,000 shuffles, set.seed(554) in R) | 0.190 | 0.094 |
| Wilcoxon rank-sum | 0.105 | 0.052 |

Fail to reject in every case. For context: the full de-duplicated data (619 EI, 1,651 N) have a gap of 0.055, Welch p = 5.8e-20;
repeated random 48 + 48 samples reach p < .05 in about 57% (Welch) and 61% (Mann-Whitney) of draws.

## Notes
- The Python and R permutation p-values differ slightly (0.182 vs 0.190) because the two random number generators differ; the slides use R's.
- EI was chosen over IE after seeing the full-data means (EI 0.562, IE 0.529, N 0.507), so this comparison is exploratory.
- The one-sided hypothesis was adopted after the two-sided analysis (the two-sided p-values are in the table above).
- Windows from related genes may not be fully independent; the data have no gene labels, so this cannot be checked.
