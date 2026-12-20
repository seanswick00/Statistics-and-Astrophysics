# Statistics Projects

Sean Swick · M.S. Statistics, George Mason University (expected 2027) · B.S. Physics, University of Mary Washington

Graduate course projects in applied probability, causal inference and applied statistics. Each folder has its own
README with the question, data, methods, results and instructions to reproduce them.

| Project | Question | Methods | Tools |
|---|---|---|---|
| [Hurricane frequency and catastrophe bonds](hurricane-catbond/) | How should the Atlantic hurricane rate be modeled, and does the choice change a cat bond's price? | Poisson, negative binomial (Gamma-mixed Poisson) and regime models; AIC and likelihood-ratio tests; thinning; Monte Carlo pricing; backtest | Python, R |
| [Naloxone access laws and overdose deaths](naloxone-did/) | Did state naloxone access laws reduce opioid overdose deaths? | Staggered difference-in-differences (Callaway–Sant'Anna), event study, HonestDiD sensitivity analysis | R, Python |
| [GC content at splice junctions](splice-junction-gc/) | Do DNA windows at exon→intron junctions have more G and C than ordinary windows? | Welch t-test, permutation test, Mann–Whitney U; assumption checks; power simulation | R, Python |

## Main findings

- **Hurricanes:** a two-regime model with a 1995 climate shift fit best (AIC 223.5 vs. 233.3), and it was the
  only model whose bond prices held up in a 2000–2025 backtest.
- **Naloxone:** no detectable effect in the first three years (+1.34 deaths per 100,000, 95% CI about −2.7
  to 5.4). States adopted the laws after their death rates rose, so parallel trends fails and the design
  can't identify an effect.
- **Splice junctions:** with 48 windows per group, none of the three tests found a significant difference
  (p = 0.11 to 0.19), consistent with the design's roughly 57% power.

## Contact

seanswick00@gmail.com
