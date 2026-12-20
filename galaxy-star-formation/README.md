# Cross-Comparison of Star Formation Rates for SDSS Galaxies

Undergraduate research, University of Mary Washington, 2024–2025 (advisor: Dr. Matthew Fleenor).
Presented at the UMW Summer Science Institute (2024) and at the Virginia Academy of Science 103rd Annual
Meeting (2025), where it won **First Place, Best Speaker**.

**Question.** Star formation rate (SFR) can be estimated from a galaxy's spectrum in several ways. How well
do three common methods agree for the same galaxies, and which galaxies do they disagree on?

**Data.** 79,859 galaxies from SDSS DR7, with photometric and spectroscopic properties, matched to the MPIA/JHU
catalog for stellar masses and SFRs.

**Methods compared.**

| Method | Based on |
|---|---|
| Kennicutt (1998) | Hα luminosity from line flux and distance (Hubble law, H₀ = 70) |
| Hopkins et al. (2003) | Hα equivalent width and r-band absolute magnitude, with a Balmer-decrement (Hα/Hβ) dust correction |
| MPIA/JHU (Brinchmann et al. 2004) | Catalog SFRs from model fits to the full spectrum |

Star-forming galaxies are selected with a BPT diagram cut (the Kauffmann et al. 2003 line), which removes
galaxies whose emission is driven by an active nucleus. All SFRs are compared in log space with linear regression.

## Key results

| Comparison | Slope | R² |
|---|---|---|
| Hopkins vs. JHU | 0.51 | 0.51 |
| Hopkins vs. Kennicutt | 0.57 | 0.59 |
| Kennicutt vs. JHU | 0.74 | 0.59 |

- The methods agree only moderately: each explains about half to 60% of the variance in another, and every
  slope is below 1.
- A group of a few hundred **anomalous galaxies** has very high Hopkins SFRs while the other two methods give
  ordinary values (red points below). Their Hα equivalent widths average only a few percent to about 17% of the
  sample's, so the equivalent-width method becomes unreliable when the Hα line is weak.

<p>
<img src="figures/hopkins_vs_jhu.png" width="32%" alt="Hopkins vs JHU SFR, anomalous galaxies in red">
<img src="figures/hopkins_vs_kennicutt.png" width="32%" alt="Hopkins vs Kennicutt SFR, anomalous galaxies in red">
<img src="figures/kennicutt_vs_jhu.png" width="32%" alt="Kennicutt vs JHU SFR">
</p>

## Files

| Path | What it is |
|---|---|
| `galspec3.ipynb` | Research notebook, with saved outputs and plots. |
| `data/galspecFinal.csv.gz` | Final matched catalog: 79,859 galaxies, 55 columns (compressed; pandas reads it directly). |
| `figures/` | The three comparison plots above, from the notebook. |

## Running the notebook

Requires Python 3 with pandas, numpy, matplotlib, scipy, scikit-learn and astropy. Run from this folder.

- **Cells 7–9** are the final analysis and run on the included data. Run them in order, since cells 8 and 9
  reuse a table built in cell 7.
- **Cells 0–6** are earlier exploratory steps (BPT diagram, stellar mass vs. color, file stitching, FITS
  conversion). They read intermediate files from the SDSS and JHU queries that are not included here.
- **Cell 10** is an unfinished dust-map correction that needs the `dustmaps` package and the SFD map files.

I removed Python warning messages and the error output from cell 10 so the notebook reads cleanly. The code
and results are unchanged.

## References

- Kennicutt, R. C. (1998). Star formation in galaxies along the Hubble sequence. *ARA&A*, 36, 189.
- Hopkins, A. M., et al. (2003). Star formation rate indicators in the Sloan Digital Sky Survey. *ApJ*, 599, 971.
- Brinchmann, J., et al. (2004). The physical properties of star-forming galaxies in the low-redshift universe. *MNRAS*, 351, 1151.
- Kauffmann, G., et al. (2003). The host galaxies of active galactic nuclei. *MNRAS*, 346, 1055.
- Abazajian, K. N., et al. (2009). The seventh data release of the Sloan Digital Sky Survey. *ApJS*, 182, 543.
