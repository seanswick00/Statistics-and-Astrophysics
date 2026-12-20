"""STAT 554 project: does GC content differ between EI splice-junction windows and N (no-junction) windows?

Usage: python3 -I analysis.py <dna.csv> <output_dir>
Writes sample_ei_vs_n.csv (the 96 sampled windows), results.txt and the Python versions of the figures.
"""
import sys, os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

path, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
SEED = 554          # fixed in advance (course number); NOT tuned
N_PER_GROUP = 48
B = 10_000

# ---------------------------------------------------------------- load + decode
df = pd.read_csv(path)
df["row_id"] = np.arange(1, len(df) + 1)                    # 1-based row number in the csv
bits = df.drop(columns=["class", "row_id"]).values.reshape(len(df), 60, 3)
# encoding (verified against GT/AG motifs): A=100, C=010, G=001, T=000
is_gc = (bits[:, :, 1] + bits[:, :, 2]) > 0
keep = np.ones(60, bool)
keep[28:32] = False                                         # drop the 4 junction-motif positions
df["gc"] = is_gc[:, keep].mean(axis=1)
df["seq"] = [''.join(r) for r in bits.reshape(len(df), -1).astype(str)]
df["group"] = df["class"].map({1: "EI", 2: "IE", 3: "N"})

out = []
def log(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.append(s)

log(f"rows read: {len(df)}; decoded positions used for GC: {keep.sum()} of 60")
dup = df["seq"].duplicated(keep=False)
log(f"rows whose sequence appears more than once (all copies dropped): {dup.sum()}")
d = df[~dup].copy()
log("after de-duplication:", len(d), d["group"].value_counts().sort_index().to_dict())

# ---------------------------------------------------------------- sample
rng = np.random.default_rng(SEED)
parts = []
for g in ("EI", "N"):
    pool = d[d["group"] == g]
    idx = rng.choice(pool.index.values, size=N_PER_GROUP, replace=False)
    parts.append(d.loc[idx])
s = pd.concat(parts).sort_values(["group", "row_id"]).reset_index(drop=True)
s[["row_id", "class", "group", "gc"]].to_csv(os.path.join(outdir, "sample_ei_vs_n.csv"), index=False)
ei = s.loc[s.group == "EI", "gc"].values
nn = s.loc[s.group == "N", "gc"].values
log(f"\nsample: seed={SEED}, {N_PER_GROUP} per group, n={len(s)}")

# ---------------------------------------------------------------- descriptives
def desc(x):
    q1, q3 = np.percentile(x, [25, 75])
    return dict(n=len(x), mean=x.mean(), sd=x.std(ddof=1), median=np.median(x), q1=q1, q3=q3, min=x.min(), max=x.max())
D = pd.DataFrame({"EI": desc(ei), "N": desc(nn)}).T
log("\nDescriptives (GC fraction):\n" + D.round(4).to_string())

# ---------------------------------------------------------------- assumptions
log("\nAssumption checks")
for name, x in (("EI", ei), ("N", nn)):
    w, p = stats.shapiro(x)
    q1, q3 = np.percentile(x, [25, 75]); iqr = q3 - q1
    nout = int(((x < q1 - 1.5 * iqr) | (x > q3 + 1.5 * iqr)).sum())
    log(f"  {name}: Shapiro-Wilk W={w:.3f}, p={p:.3f}; skew={stats.skew(x):.2f}; 1.5*IQR outliers={nout}")
lev = stats.levene(ei, nn, center="median")
log(f"  Brown-Forsythe (Levene, median) equal-variance test: W={lev.statistic:.3f}, p={lev.pvalue:.3f}; SD ratio={ei.std(ddof=1)/nn.std(ddof=1):.2f}")

# ---------------------------------------------------------------- Welch t-test
diff = ei.mean() - nn.mean()
v1, v2 = ei.var(ddof=1) / len(ei), nn.var(ddof=1) / len(nn)
se = np.sqrt(v1 + v2)
dfw = (v1 + v2) ** 2 / (v1 ** 2 / (len(ei) - 1) + v2 ** 2 / (len(nn) - 1))
tstat = diff / se
pw = 2 * stats.t.sf(abs(tstat), dfw)
tcrit = stats.t.ppf(0.975, dfw)
ci = (diff - tcrit * se, diff + tcrit * se)
sp = np.sqrt(((len(ei) - 1) * ei.var(ddof=1) + (len(nn) - 1) * nn.var(ddof=1)) / (len(ei) + len(nn) - 2))
dcoh = diff / sp
se_d = np.sqrt((len(ei) + len(nn)) / (len(ei) * len(nn)) + dcoh ** 2 / (2 * (len(ei) + len(nn))))
log("\nWelch two-sample t-test (two-sided)")
log(f"  mean EI - mean N = {diff:.4f}; t={tstat:.3f}, df={dfw:.1f}, p={pw:.4f}; 95% CI ({ci[0]:.4f}, {ci[1]:.4f})")
log(f"  Cohen's d = {dcoh:.2f}; approx 95% CI ({dcoh - 1.96 * se_d:.2f}, {dcoh + 1.96 * se_d:.2f})")

# ---------------------------------------------------------------- permutation test
prng = np.random.default_rng(SEED)
pooled = np.concatenate([ei, nn]); n1 = len(ei)
perm = np.empty(B)
for i in range(B):
    prng.shuffle(pooled)
    perm[i] = pooled[:n1].mean() - pooled[n1:].mean()
pperm = (np.sum(np.abs(perm) >= abs(diff) - 1e-12) + 1) / (B + 1)
log(f"\nPermutation test (difference in means, {B:,} shuffles, two-sided): p={pperm:.4f}")

# ---------------------------------------------------------------- Mann-Whitney
mw = stats.mannwhitneyu(ei, nn, alternative="two-sided")
cl = mw.statistic / (len(ei) * len(nn))
log(f"Mann-Whitney U (two-sided): U={mw.statistic:.1f}, p={mw.pvalue:.4f}; P(EI > N, ties half)={cl:.3f}; rank-biserial r={2 * cl - 1:.2f}")

# ---------------------------------------------------------------- context: how stable is this at n=48/group?
srng = np.random.default_rng(1)
R = 2000
pe = d.index[d.group == "EI"].values; pn = d.index[d.group == "N"].values
hit_t = hit_u = 0; diffs = []
for _ in range(R):
    a = d.loc[srng.choice(pe, N_PER_GROUP, replace=False), "gc"].values
    b = d.loc[srng.choice(pn, N_PER_GROUP, replace=False), "gc"].values
    hit_t += stats.ttest_ind(a, b, equal_var=False).pvalue < 0.05
    hit_u += stats.mannwhitneyu(a, b).pvalue < 0.05
    diffs.append(a.mean() - b.mean())
log(f"\nContext: across {R} repeated random samples of {N_PER_GROUP}+{N_PER_GROUP}: Welch p<.05 in {hit_t / R:.0%}, Mann-Whitney p<.05 in {hit_u / R:.0%}; "
    f"sample mean differences ranged {np.percentile(diffs, 2.5):.3f} to {np.percentile(diffs, 97.5):.3f} (middle 95%)")
fa = d.loc[d.group == "EI", "gc"].values; fb = d.loc[d.group == "N", "gc"].values
log(f"Reference, all de-duplicated rows (EI n={len(fa)}, N n={len(fb)}): mean EI={fa.mean():.4f}, mean N={fb.mean():.4f}, "
    f"diff={fa.mean() - fb.mean():.4f}, Welch p={stats.ttest_ind(fa, fb, equal_var=False).pvalue:.2e}, MW p={stats.mannwhitneyu(fa, fb).pvalue:.2e}")

with open(os.path.join(outdir, "results.txt"), "w") as f:
    f.write("\n".join(out) + "\n")

# ================================================================= figures
BLUE, ORANGE = "#2a78d6", "#eb6834"      # categorical slots 1 and 2 of the reference palette
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": "white", "axes.facecolor": "white"})
LAB = {"EI": "EI junction", "N": "N (no junction)"}
COL = {"EI": BLUE, "N": ORANGE}

def save(fig, name):
    fig.tight_layout(); fig.savefig(os.path.join(outdir, name), dpi=200); plt.close(fig)

# Fig 1: class counts in the full (de-duplicated) data
fig, ax = plt.subplots(figsize=(6.4, 4.0))
cts = d["group"].value_counts().reindex(["EI", "IE", "N"])
bars = ax.bar([ {"EI": "EI junction", "IE": "IE junction", "N": "N (no junction)"}[k] for k in cts.index], cts.values,
              color=["#2a78d6", "#a9a8a2", "#eb6834"], width=0.6)
for b_, v in zip(bars, cts.values):
    ax.text(b_.get_x() + b_.get_width() / 2, v + 25, f"{v:,}", ha="center", color=INK)
ax.set_ylabel("Number of 60-letter DNA windows"); ax.set_ylim(0, cts.max() * 1.12)
ax.set_title("Windows in the dataset by type (duplicates removed)", loc="left", fontsize=11.5)
ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
save(fig, "fig1_class_counts.png")

# Fig 2: GC distribution by group (box + points)
fig, ax = plt.subplots(figsize=(6.4, 4.4))
jr = np.random.default_rng(3)
for i, (g, x) in enumerate((("EI", ei), ("N", nn))):
    bp = ax.boxplot(x, positions=[i], widths=0.45, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=1.6), whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED),
                    boxprops=dict(edgecolor=MUTED))
    bp["boxes"][0].set_facecolor(COL[g] + "33")
    ax.scatter(i + jr.uniform(-0.16, 0.16, len(x)), x, s=22, color=COL[g], edgecolor="white", linewidth=0.8, zorder=3, alpha=0.9)
    ax.scatter([i], [x.mean()], marker="D", s=46, color="white", edgecolor=INK, linewidth=1.4, zorder=4)
ax.set_xticks([0, 1]); ax.set_xticklabels([f"{LAB['EI']}\n(n = {len(ei)})", f"{LAB['N']}\n(n = {len(nn)})"])
ax.set_ylabel("GC fraction of window"); ax.set_xlim(-0.6, 1.6)
ax.set_title("GC content by window type", loc="left", fontsize=11.5)
ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.text(1.0, 1.02, "◇ = group mean    line = median", transform=ax.transAxes, ha="right", va="bottom", color=MUTED, fontsize=9)
save(fig, "fig2_gc_by_group.png")

# Fig 3: histograms (one panel per group, shared axes so they compare directly)
fig, axes = plt.subplots(2, 1, figsize=(6.4, 5.0), sharex=True, sharey=True)
bins = np.linspace(min(ei.min(), nn.min()), max(ei.max(), nn.max()), 14)
for ax, (g, x) in zip(axes, (("EI", ei), ("N", nn))):
    ax.hist(x, bins=bins, color=COL[g], edgecolor="white", linewidth=1.2)
    ax.axvline(x.mean(), color=INK, lw=1.4, ls="--")
    ax.set_title(f"{LAB[g]}  (n = {len(x)}, mean = {x.mean():.3f}, dashed line)", loc="left", fontsize=10.5)
    ax.set_ylabel("Number of windows"); ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
axes[1].set_xlabel("GC fraction of window")
save(fig, "fig3_gc_histograms.png")

# Fig 4: normal Q-Q plots (assumption check)
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.9), sharey=True)
for ax, (g, x) in zip(axes, (("EI", ei), ("N", nn))):
    (tq, oq), (slope, icpt, r) = stats.probplot(x, dist="norm")
    ax.plot(tq, slope * tq + icpt, color=MUTED, lw=1.2)
    ax.scatter(tq, oq, s=22, color=COL[g], edgecolor="white", linewidth=0.8, zorder=3)
    ax.set_title(LAB[g], loc="left", fontsize=11)
    ax.set_xlabel("Theoretical normal quantiles"); ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
axes[0].set_ylabel("Observed GC fraction")
save(fig, "fig4_qq_plots.png")

# Fig 5: permutation null distribution
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.hist(perm, bins=50, color="#a9a8a2", edgecolor="white", linewidth=0.6)
for sgn in (1, -1):
    ax.axvline(sgn * abs(diff), color=BLUE if sgn == 1 else MUTED, lw=1.8, ls="-" if sgn == 1 else "--")
ax.text(abs(diff), ax.get_ylim()[1] * 0.97, f" observed\n difference\n {diff:+.3f}", color=INK, va="top", ha="left", fontsize=9.5)
ax.set_xlabel("Difference in mean GC fraction (EI − N) after shuffling labels"); ax.set_ylabel("Number of shuffles")
ax.set_title(f"Permutation null distribution ({B:,} shuffles); p = {pperm:.3f}", loc="left", fontsize=11.5)
save(fig, "fig5_permutation_null.png")
print("\nfigures + results written to", outdir)
