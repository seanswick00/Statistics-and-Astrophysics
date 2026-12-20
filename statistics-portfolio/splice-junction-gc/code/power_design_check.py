"""Early design check: how much power do samples under n = 100 have for the GC question?
Usage: python3 -I power_design_check.py <dna.csv>
(This is the exploration that led to choosing EI vs N with 48 windows per group.)"""
import sys
import numpy as np, pandas as pd
from scipy import stats

df = pd.read_csv(sys.argv[1])
y = df['class'].values
X = df.drop(columns='class').values.reshape(len(df), 60, 3)
is_gc = (X[:, :, 1] + X[:, :, 2]) > 0
keep = np.ones(60, bool); keep[28:32] = False   # drop the invariant junction motif positions
gc = is_gc[:, keep].mean(1)
seq = pd.Series([''.join(r) for r in X.reshape(len(df), -1).astype(str)])
d = pd.DataFrame({'y': y, 'gc': gc, 'seq': seq})[~seq.duplicated(keep=False).values].reset_index(drop=True)
print('after removing duplicated sequences:', d.shape[0], d.y.value_counts().sort_index().to_dict())
print('full-data GC means:', d.groupby('y').gc.mean().round(3).to_dict())

rng = np.random.default_rng(0)
for n in (20, 25, 30):                           # three-class designs (ANOVA / Kruskal-Wallis)
    pa = pk = 0; R = 2000
    for _ in range(R):
        g = [d[d.y == c].gc.sample(n, random_state=rng.integers(1e9)).values for c in (1, 2, 3)]
        pa += stats.f_oneway(*g).pvalue < .05
        pk += stats.kruskal(*g).pvalue < .05
    print(f'n={n}/class (total {3*n}): ANOVA power={pa/R:.2f}  KW power={pk/R:.2f}')

rng = np.random.default_rng(1); R = 3000
def pw(classes, n, tests):                        # two-class designs
    hits = np.zeros(len(tests))
    for _ in range(R):
        g = [d[d.y == c].gc.sample(n, random_state=rng.integers(1e9)).values for c in classes]
        for i, t in enumerate(tests): hits[i] += t(*g) < .05
    return (hits / R).round(2)
t = lambda a, b: stats.ttest_ind(a, b, equal_var=False).pvalue
u = lambda a, b: stats.mannwhitneyu(a, b).pvalue
print('EI vs N, n=48/group (96 total): Welch t, MWU =', pw((1, 3), 48, [t, u]))
print('EI vs IE, n=48/group: Welch t, MWU =', pw((1, 2), 48, [t, u]))
g = d.groupby('y').gc
print('SD by class:', g.std().round(3).to_dict(), ' Cohen d EI vs N:', round((g.mean()[1]-g.mean()[3])/np.sqrt((g.var()[1]+g.var()[3])/2),2))
