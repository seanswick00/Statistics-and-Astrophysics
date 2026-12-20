"""
Step 4: cross-check of the Callaway-Sant'Anna estimates with a hand-written estimator, plus a
two-way fixed effects (TWFE) regression for comparison (not used in the final deck).

The hand-written estimator builds every ATT(g,t) as a 2x2 difference-in-differences:
  (mean change from g-1 to t among cohort g) - (mean change among states not yet treated at t and g-1),
then averages cells by event time e = t - g (weighted by cohort size). Cohorts first treated after
2016 are treated as never treated in the window (same convention as the R did package).
The ATT(g,t) cells match did::att_gt exactly; the overall average weights cells by cohort size,
while did averages the four event-time estimates equally, so the two overall numbers differ slightly.

Usage (from the project root):  python3 scripts/04_python_cross_check.py [pharm_only]
"""
import sys
import numpy as np, pandas as pd, statsmodels.formula.api as smf

Y0, Y1 = 2005, 2016
PHARM_ONLY = 'pharm_only' in sys.argv

y = pd.read_csv('data/clean/state_year_opioid_rates_1999_2024.csv')
law = pd.read_csv('data/clean/naloxone_law_state_year.csv')
law['treat'] = law.pharm_any if PHARM_ONLY else ((law.pharm_any == 1) | (law.third_party == 1)).astype(int)
d = y.merge(law[['state', 'year', 'treat']], on=['state', 'year'])
G = d[d.treat == 1].groupby('state').year.min().astype(float)
d['G'] = d.state.map(G).fillna(np.inf)
d.loc[d.G > Y1, 'G'] = np.inf
d = d[d.year.between(Y0, Y1) & (d.state != 'North Dakota')]

W = d.pivot(index='state', columns='year', values='opioid_rate')
Gs = d.groupby('state').G.first().loc[W.index]

cells = []
for g in sorted(Gs[np.isfinite(Gs)].unique()):
    b = int(g) - 1
    for t in range(Y0, Y1 + 1):
        if t == b:
            continue
        tr = Gs.index[Gs == g]
        ct = Gs.index[(Gs > max(t, b)) & (Gs != g)]
        dt = (W.loc[tr, t] - W.loc[tr, b]).dropna(); dc = (W.loc[ct, t] - W.loc[ct, b]).dropna()
        if len(dt) and len(dc):
            cells.append((int(g), t, t - int(g), dt.mean() - dc.mean(), len(dt), len(dc)))
a = pd.DataFrame(cells, columns=['g', 't', 'e', 'att', 'n_treat', 'n_ctrl'])
ev = a[a.e.between(-8, 3)].groupby('e').apply(lambda x: np.average(x.att, weights=x.n_treat), include_groups=False)
post = a[a.e.between(0, 3)]
print('Event study (hand-written CS):'); print(ev.round(2).to_string())
print(f'\nOverall (cells e=0..3, cohort-size weights): {np.average(post.att, weights=post.n_treat):.2f}')
print(f'Equal-weight average of e=0..3 (did convention): {ev.loc[0:3].mean():.2f}')
a.to_csv('output/att_gt_python_check.csv', index=False)

# TWFE contrast
pop = pd.read_csv('data/clean/state_year_drug_deaths_1999_2016.csv')
pop = pop[pop.year.between(Y0, Y1)].groupby('state').population.mean()
dd = d.dropna(subset=['opioid_rate']).copy()
dd['D'] = (dd.year >= dd.G).astype(int); dd['w'] = dd.state.map(pop)
for w in [False, True]:
    f = 'opioid_rate ~ D + C(state) + C(year)'
    m = (smf.wls(f, data=dd, weights=dd.w) if w else smf.ols(f, data=dd)).fit(
        cov_type='cluster', cov_kwds={'groups': dd.state})
    print(f"TWFE ({'population-weighted' if w else 'unweighted'}): {m.params.D:.2f} (SE {m.bse.D:.2f})")
