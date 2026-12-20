"""
Step 7: figures used in the slide deck (run after 03_main_analysis.R).

  output/figures/national_trend.png      U.S. opioid overdose death rate, 1999-2024
  output/figures/adoption_timing.png     states adopting their first access law, by year
  output/figures/event_study.png         Callaway-Sant'Anna event study (unweighted, main spec)
  output/figures/honestdid.png           HonestDiD relative-magnitudes bounds (backup slide)
  output/figures/eq_*.png                equations rendered for the slides

Usage (from the project root):  python3 scripts/07_figures.py
"""
import json, re
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

INK, MUTE, BG, BLUE, ORANGE, GRID = '#1B2433', '#4A5568', '#F6F4EF', '#1F5A8B', '#B8541A', '#D9D6CE'
plt.rcParams.update({'font.size': 20, 'axes.edgecolor': MUTE, 'axes.labelcolor': INK, 'xtick.color': MUTE,
                     'ytick.color': MUTE, 'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.facecolor': BG, 'axes.facecolor': BG, 'savefig.facecolor': BG,
                     'font.family': 'DejaVu Sans', 'mathtext.fontset': 'cm', 'axes.linewidth': 1.2})
def save(f, n): f.tight_layout(); f.savefig(f'output/figures/{n}.png', dpi=200); plt.close(f)

# national trend (KFF United States row)
html = open('data/raw/kff.html', encoding='utf8', errors='ignore').read()
i = html.find('"gdocsObject":'); obj, _ = json.JSONDecoder().raw_decode(html[i + len('"gdocsObject":'):])
us = pd.Series({int(tf): float([r for r in t if r[0] == 'United States'][0][1])
                for tf, t in obj if re.fullmatch(r'\d{4}', str(tf))}).sort_index()
f, ax = plt.subplots(figsize=(11, 5.6))
ax.axvspan(2012.5, 2017.5, color=ORANGE, alpha=0.13, lw=0)
ax.plot(us.index, us.values, color=BLUE, lw=4)
ax.set_ylabel('Opioid deaths per 100k\n(age-adjusted, U.S.)'); ax.set_ylim(0, 27); ax.grid(axis='y', color=GRID)
ax.set_xticks([2000, 2005, 2010, 2015, 2020, 2024])
ax.text(2015, 25.6, 'most state laws\nadopted 2013–2017', ha='center', va='top', color=ORANGE, fontsize=19)
save(f, 'national_trend')

# adoption timing (first pharmacist-dispensing or third-party-prescribing law)
l = pd.read_csv('data/clean/naloxone_law_state_year.csv')
l['treat'] = ((l.pharm_any == 1) | (l.third_party == 1)).astype(int)
fa = l[l.treat == 1].groupby('state').year.min().value_counts().sort_index()
yrs = range(2005, 2019); a = [fa.get(y, 0) for y in yrs]; x = np.arange(len(yrs))
f, ax = plt.subplots(figsize=(11, 5.6))
ax.bar(x, a, 0.62, color=BLUE)
for xi, v in zip(x, a):
    if v: ax.text(xi, v + 0.35, str(v), ha='center', va='bottom', color=INK, fontsize=19)
ax.set_xticks(x); ax.set_xticklabels([str(y) if y % 5 == 0 else str(y)[2:] for y in yrs])
ax.set_ylabel('States adopting'); ax.set_ylim(0, 17.5); ax.set_yticks([0, 5, 10, 15]); ax.grid(axis='y', color=GRID)
ax.text(0.02, 0.95, 'First pharmacist-dispensing or\nthird-party-prescribing law (51 states)',
        transform=ax.transAxes, va='top', color=MUTE, fontsize=19)
save(f, 'adoption_timing')

# event study (unweighted, main spec)
u = pd.read_csv('output/event_study.csv'); se = u.se.fillna(0); pre = u.e <= -2
f, ax = plt.subplots(figsize=(13, 6.2))
ax.axhline(0, color=MUTE, lw=1.2); ax.axvline(-0.5, color=MUTE, lw=1.2, ls='--')
ax.errorbar(u.e[pre], u.att[pre], yerr=1.96 * se[pre], fmt='o', color=ORANGE, ms=11, capsize=4, lw=2.6)
ax.errorbar(u.e[~pre], u.att[~pre], yerr=1.96 * se[~pre], fmt='o', color=BLUE, ms=11, capsize=4, lw=2.6)
ax.set_xlabel('Years relative to first naloxone access law'); ax.set_ylabel('ATT, deaths per 100k')
ax.set_xticks(range(-8, 4)); ax.set_ylim(-7, 10.5); ax.grid(axis='y', color=GRID)
ax.text(-4.5, 8.8, 'pre-periods = negative controls', ha='center', color=ORANGE, fontsize=19)
ax.text(1.5, 8.8, 'post-adoption', ha='center', color=BLUE, fontsize=19)
save(f, 'event_study')

# HonestDiD relative magnitudes (unweighted, main spec)
h = pd.read_csv('output/honestdid.csv'); r = h[h.restriction == 'relative_magnitudes']
f, ax = plt.subplots(figsize=(11, 6))
ax.axhline(0, color=MUTE, lw=1.2); ax.vlines(r.param, r.lb, r.ub, color=BLUE, lw=9)
ax.set_xlabel('M̄ = allowed violation ÷ largest pre-period jump')
ax.set_ylabel('95% CI, average post effect\n(deaths per 100k)')
ax.set_xticks([0, 0.25, 0.5, 0.75, 1, 1.25, 1.5]); ax.grid(axis='y', color=GRID)
save(f, 'honestdid')

# equations
eqs = {'eq_estimand': r'$\mathrm{ATT}(g,t)=E\,[\,Y_t(1)-Y_t(0)\mid G=g\,]$',
       'eq_decomp': r'$E[Y_t\mid G=g]-E[Y_t\mid G>t]\;=\;\mathrm{ATT}(g,t)\;+\;\{E[Y_t(0)\mid G=g]-E[Y_t(0)\mid G>t]\}$',
       'eq_parallel_trends': r'$E\,[\,Y_t(0)-Y_{g-1}(0)\mid G=g\,]\;=\;E\,[\,Y_t(0)-Y_{g-1}(0)\mid G>t\,]$'}
for n, e in eqs.items():
    f = plt.figure(figsize=(0.01, 0.01)); f.text(0, 0, e, fontsize=30, color=INK)
    f.savefig(f'output/figures/{n}.png', dpi=200, bbox_inches='tight', pad_inches=0.08, facecolor=BG); plt.close(f)
print('figures written to output/figures/')
