"""
Modeling Atlantic Hurricanes for Catastrophe Bonds - full analysis.

Input:  IBTrACS North Atlantic file, ibtracs.NA.list.v04r01.csv (NOAA NCEI)
Output: printed results, five figures in ./figures/ and derived tables in ./tables/

Models for the seasonal hurricane rate lambda:
  1. fixed      N ~ Poisson(lambda)
  2. gamma      lambda ~ Gamma(mu, r)  ->  N ~ NegBin(mu, r)
  3. regimes    lambda1 for 1980-94, lambda2 for 1995-2025 (break from literature)
"""
import os
import numpy as np
import pandas as pd
from scipy import stats, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = "data/ibtracs.NA.list.v04r01.csv"
OUT = "figures"
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(2026)
YRS = np.arange(1980, 2026)
BRK = 1995
PRE, POST = YRS < BRK, YRS >= BRK

# ---------------------------------------------------------------- data
# "NA" is the North Atlantic basin code, so pandas must not read it as missing.
df = pd.read_csv(DATA, skiprows=[1], low_memory=False, keep_default_na=False,
                 na_values=[" ", ""],
                 usecols=["SID", "SEASON", "BASIN", "LAT", "LON",
                          "WMO_WIND", "USA_WIND", "WMO_PRES", "USA_PRES"])
for c in ["LAT", "LON", "WMO_WIND", "USA_WIND", "WMO_PRES", "USA_PRES"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")
df = df[(df.BASIN == "NA") & df.SEASON.between(1980, 2025)]

# Hurricanes per season: storms whose peak wind reaches 64 kt
peak = (df.groupby(["SID", "SEASON"])[["WMO_WIND", "USA_WIND"]]
          .max().max(axis=1).reset_index(name="wind"))
H = peak[peak.wind >= 64].groupby("SEASON").size().reindex(YRS, fill_value=0).values
print(f"storms {peak.SID.nunique()}, hurricanes {H.sum()}, "
      f"mean {H.mean():.2f}, var {H.var(ddof=1):.2f}")

# Trigger: minimum central pressure inside the Gulf + Florida box (24-31N, 98-79W)
df["pres"] = df.USA_PRES.fillna(df.WMO_PRES)
box = df[df.LAT.between(24, 31) & df.LON.between(-98, -79)]
ev = box.groupby(["SID", "SEASON"]).pres.min().reset_index()
ev = ev[ev.pres <= 960].copy()
ev["loss"] = np.clip(0.3 + 0.7 * (960 - ev.pres) / 40, 0.3, 1.0)   # 30% at 960 mb -> 100% at 920 mb
T = ev.groupby("SEASON").size().reindex(YRS, fill_value=0).values
L = ev.groupby("SEASON").loss.sum().reindex(YRS, fill_value=0).clip(upper=1).values
os.makedirs("tables", exist_ok=True)
pd.DataFrame({"season": YRS, "hurricanes": H, "trigger_storms": T, "season_loss": L}).to_csv(
    "tables/season_counts.csv", index=False)
ev.rename(columns={"SEASON": "season", "pres": "min_pressure_mb"}).to_csv(
    "tables/trigger_events.csv", index=False)
print(f"trigger storms {T.sum()}, thinning p = {T.sum()/H.sum():.3f}, "
      f"trigger rate {H.mean()*T.sum()/H.sum():.2f}")

# ---------------------------------------------------------------- model fits
def fit_fixed(x):
    return {"lam": x.mean()}

def fit_gamma(x):
    """Negative binomial MLE for shape r with mean fixed at the sample mean."""
    mu = x.mean()
    if x.var(ddof=1) <= mu:
        return {"mu": mu, "r": 1e6}
    nll = lambda a: -stats.nbinom.logpmf(x, np.exp(a), np.exp(a) / (np.exp(a) + mu)).sum()
    a = optimize.minimize_scalar(nll, bounds=(-5, 12), method="bounded").x
    return {"mu": mu, "r": float(np.exp(a))}

def fit_regimes(x, yy=YRS):
    return {"l1": x[yy < BRK].mean(), "l2": x[yy >= BRK].mean()}

def loglik(x):
    f, g, t = fit_fixed(x), fit_gamma(x), fit_regimes(x)
    ll = {
        "fixed":   stats.poisson.logpmf(x, f["lam"]),
        "gamma":   stats.nbinom.logpmf(x, g["r"], g["r"] / (g["r"] + g["mu"])),
        "regimes": np.where(PRE, stats.poisson.logpmf(x, t["l1"]),
                                 stats.poisson.logpmf(x, t["l2"])),
    }
    return ll, {"fixed": f, "gamma": g, "regimes": t}

K = {"fixed": 1, "gamma": 2, "regimes": 2}

def pmf(model, p, k):
    if model == "fixed":
        return stats.poisson.pmf(k, p["lam"])
    if model == "gamma":
        return stats.nbinom.pmf(k, p["r"], p["r"] / (p["r"] + p["mu"]))
    n1, n2 = PRE.sum(), POST.sum()
    return (n1 * stats.poisson.pmf(k, p["l1"]) + n2 * stats.poisson.pmf(k, p["l2"])) / (n1 + n2)

def chisq(x, model, p, bins):
    n = len(x)
    O = np.array([((x >= a) & (x <= b)).sum() for a, b in bins])
    E = np.array([n * pmf(model, p, np.arange(a, min(b, 80) + 1)).sum() for a, b in bins])
    E = E / E.sum() * n
    X = ((O - E) ** 2 / E).sum()
    return stats.chi2.sf(X, len(bins) - 1 - K[model])

def report(name, x, bins=None):
    ll, par = loglik(x)
    n = len(x)
    D = x.var(ddof=1) / x.mean()
    print(f"\n== {name}: mean {x.mean():.2f}, var {x.var(ddof=1):.2f}")
    print(f"dispersion {D:.2f} (test p = {stats.chi2.sf((n-1)*D, n-1):.3f}); "
          f"pre-1995 {x[PRE].var(ddof=1)/x[PRE].mean():.2f}, "
          f"post-1995 {x[POST].var(ddof=1)/x[POST].mean():.2f}")
    for m in ll:
        s = ll[m].sum()
        line = f"{m:8s} logL {s:8.2f}  AIC {2*K[m]-2*s:7.2f}  gain over fixed {s-ll['fixed'].sum():+.2f}"
        if bins:
            line += f"  chi2 p {chisq(x, m, par[m], bins):.2f}"
        print(line)
    lr = 2 * (ll["regimes"].sum() - ll["fixed"].sum())
    print(f"LR regimes vs fixed: {lr:.2f}, p = {stats.chi2.sf(lr, 1):.3f}")
    print(par)
    return ll, par

llH, parH = report("hurricanes", H, bins=[(0, 3), (4, 5), (6, 7), (8, 9), (10, 99)])
llT, parT = report("trigger storms", T)

# ---------------------------------------------------------------- pricing 2026
def draw(model, p, M):
    if model == "fixed":
        return rng.poisson(p["lam"], M)
    if model == "gamma":
        return rng.negative_binomial(p["r"], p["r"] / (p["r"] + p["mu"]), M)
    return rng.poisson(p["l2"], M)            # regimes: current (post-1995) rate

def season_loss(N, losses):
    """Each storm's loss is drawn from past events; season total capped at 100%."""
    out = np.zeros(len(N))
    for k in range(1, N.max() + 1):
        i = N >= k
        out[i] += rng.choice(losses, i.sum())
    return np.minimum(out, 1)

print("\n2026 price per $100: interest (= expected loss), P(any loss), P(total loss)")
print(f"observed 1980-2025 ${100*L.mean():.2f}  {(T>0).mean():.1%}  {(L>=1).mean():.1%}")
print(f"observed 1995-2025 ${100*L[POST].mean():.2f}  {(T[POST]>0).mean():.1%}  {(L[POST]>=1).mean():.1%}")
for m in ["fixed", "gamma", "regimes"]:
    S = season_loss(draw(m, parT[m], 200_000), ev.loss.values)
    print(f"{m:8s} ${100*S.mean():.2f}  {(S>0).mean():.1%}  {(S>=1).mean():.1%}")

# ---------------------------------------------------------------- rolling backtest
rows = []
for t in range(2000, 2026):
    past = YRS < t
    xp, losses = T[past], ev[ev.SEASON < t].loss.values
    pars = {"fixed": fit_fixed(xp), "gamma": fit_gamma(xp),
            "regimes": {"l2": T[POST & past].mean()}}
    row = {m: season_loss(draw(m, pars[m], 40_000), losses).mean() for m in pars}
    rows.append({"yr": t, **row, "loss": L[YRS == t][0]})
B = pd.DataFrame(rows)
B.to_csv("tables/backtest_by_season.csv", index=False)
print(f"\nbacktest 2000-2025, $100 per season; actual loss ${100*B.loss.sum():.0f}")
for m in ["fixed", "gamma", "regimes"]:
    print(f"{m:8s} interest ${100*B[m].sum():.0f}  running total ${100*(B[m]-B.loss).sum():+.0f}")

# ---------------------------------------------------------------- figures
plt.rcParams.update({"font.size": 15, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e2e2e2", "axes.axisbelow": True})
COL = {"fixed": "#2a78d6", "gamma": "#eb6834", "regimes": "#1baf7a"}
MK = {"fixed": "o", "gamma": "s", "regimes": "D"}
LAB = {"fixed": "1. Fixed λ (Poisson)", "gamma": "2. Gamma λ (neg. binomial)",
       "regimes": "3. Two regimes, 1995 break"}

def hist(x, par, kmax, fn, xlabel, step):
    k = np.arange(kmax + 1)
    fig, ax = plt.subplots(figsize=(10, 5.6))
    ax.bar(k, [(x == j).sum() for j in k], color="#c8c8c8", width=0.8, label="Observed seasons")
    for m in COL:
        ax.plot(k, len(x) * pmf(m, par[m], k), marker=MK[m], color=COL[m], lw=2, label=LAB[m])
    ax.set_xticks(k[::step]); ax.set_xlabel(xlabel); ax.set_ylabel("Number of seasons")
    ax.legend(frameon=False, fontsize=12)
    fig.tight_layout(); fig.savefig(f"{OUT}/{fn}", dpi=160); plt.close(fig)

hist(H, parH, 16, "hurricane_counts.png", "Hurricanes per season (North Atlantic, 1980–2025)", 2)
hist(T, parT, 6, "trigger_counts.png", "Trigger storms per season (Gulf + Florida box, ≤ 960 mb)", 1)

# cumulative log-likelihood gain over the fixed model
fig, ax = plt.subplots(figsize=(10, 5.6))
for m in COL:
    gain = np.cumsum(llH[m] - llH["fixed"])
    ax.plot(YRS, gain, color=COL[m], lw=2.5, label=LAB[m])
    ax.text(2025.5, gain[-1], f"{gain[-1]:+.1f}", va="center")
ax.axvline(1994.5, color="k", ls=":", lw=1)
ax.set_ylabel("Cumulative log-likelihood gain\nover fixed λ"); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(f"{OUT}/loglik_gain.png", dpi=160); plt.close(fig)

# hurricanes and trigger storms by season
fig, ax = plt.subplots(figsize=(10, 5.6))
ax.bar(YRS, H, color="#c8c8c8", width=0.8, label="Hurricanes")
ax.bar(YRS, T, color="#2a78d6", width=0.8, label="Trigger storms")
for a, b in [(1980, 1994), (1995, 2025)]:
    m = (YRS >= a) & (YRS <= b)
    ax.hlines(H[m].mean(), a - 0.4, b + 0.4, color="k", lw=2, ls="--")
    ax.text((a + b) / 2, H[m].mean() + 0.4, f"mean {H[m].mean():.1f}", ha="center", fontsize=12)
ax.set_ylabel("Storms"); ax.legend(frameon=False, loc="upper left")
fig.tight_layout(); fig.savefig(f"{OUT}/timeline.png", dpi=160); plt.close(fig)

# backtest running totals
fig, ax = plt.subplots(figsize=(10, 5.6))
for m in COL:
    cum = (100 * (B[m] - B.loss)).cumsum()
    ax.plot(B.yr, cum, color=COL[m], lw=2.5, marker=MK[m], markevery=5, label=LAB[m])
    ax.text(2025.5, cum.iloc[-1], f"{cum.iloc[-1]:+.0f}", va="center")
ax.axhline(0, color="k", lw=1)
ax.set_ylabel("Running total, $100 per season ($)"); ax.legend(frameon=False, loc="lower left")
fig.tight_layout(); fig.savefig(f"{OUT}/backtest.png", dpi=160); plt.close(fig)
