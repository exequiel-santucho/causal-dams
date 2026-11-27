# %% [markdown]
# # 04 - The number that matters: the average effect of +1 m
#
# Module 01 showed that the individual coefficients of an HST fit are unstable:
# with a 4th-degree level polynomial they swing wildly from one resample to the
# next, while the fitted curve hardly moves. Modules 02 and 03 showed that what
# goes into the regression has to come from the causal graph: season confounds
# the level, so the seasonal terms must stay in.
#
# This module puts both lessons together into **one number to report**: the
# **average marginal effect (AME)** of raising the reservoir by 1 m, computed
# from the *whole* fitted model by **g-computation**.
#
# Everything below runs on a **simulated** dam with a fixed seed, so the true
# effect is known. The last section only *reads* results that the repository's
# real-data pipeline already produced (`results/numeros.json`); no monitoring
# data is shipped or used here.

# %%
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SEED = 2026

try:
    HERE = Path(__file__).resolve().parent
except NameError:  # running inside the notebook
    HERE = Path.cwd()
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. The idea: ask the fitted model a "what if" for every week
#
# A fitted HST model is a machine that, given a level, a date and an elapsed
# time, returns a predicted displacement. To ask it *"what does +1 m of water
# do?"* we do not need to read any single coefficient. We can simply:
#
# 1. take every week we actually observed, with its own season and its own
#    elapsed time, exactly as they were;
# 2. ask the model for the displacement at the observed level, and again at the
#    observed level **plus 1 m**;
# 3. take the difference for each week, and average those differences.
#
# That average is the **average marginal effect** of +1 m. The recipe (predict
# under a modified treatment, keep everything else as observed, average) is
# called **g-computation**. In symbols, with `f̂(h, s, t)` the fitted model,
# `h_i` the level, `s_i` the season terms and `t_i` the time terms of week `i`:
#
# ```
#            1   n
#   AME  =  ---  Σ  [ f̂(h_i + 1, s_i, t_i)  -  f̂(h_i, s_i, t_i) ]
#            n  i=1
# ```
#
# Season and time are held at their observed values, so they cancel out of each
# difference. What is left depends on the whole level polynomial at once, which
# is why it is stable even when its four coefficients are not.

# %% [markdown]
# ## 2. A simulated dam with a curved level response
#
# Same causal story as module 02 (season drives both the reservoir level and the
# concrete temperature), with three changes that make it closer to a real arch
# dam:
#
# * the hydrostatic response is **curved**: each extra metre pushes harder when
#   the reservoir is already high, `g(h) = 0.60 (h - 400) + 0.025 (h - 400)²` mm;
# * the level wanders from week to week on top of its seasonal cycle
#   (autocorrelated operation, AR(1) noise);
# * there is a slow irreversible **drift** of 0.15 mm per year.
#
# ```
#            Season
#           /      \
#          v        v
#   Temperature    Reservoir level
#          \        /
#           v      v
#     Pendulum displacement  <--  Time (drift)
# ```
#
# Because the response is curved, the effect of +1 m is different at every
# level: about 0.2 mm at 392 m and 1.0 mm at 408 m. "The" effect of +1 m is
# therefore an **average over the weeks we observed**, and its true value can be
# computed exactly from the equations: `mean_i [ g(h_i + 1) - g(h_i) ]`.

# %%
N_YEARS = 12
THERMAL = -0.30          # mm per °C of concrete temperature
DRIFT = 0.15             # mm per year
START = pd.Timestamp("2000-01-01")


def g_hydro(h):
    """True hydrostatic response, mm (downstream positive)."""
    return 0.60 * (h - 400) + 0.025 * (h - 400) ** 2


def simulate(seasonal_amp, innov_sd, seed):
    """One simulated dam. `seasonal_amp` sets how strongly season drives the level."""
    rng = np.random.default_rng(seed)
    dates = pd.date_range(START, periods=int(52.18 * N_YEARS), freq="7D")
    n = dates.size
    s = 2 * np.pi * dates.day_of_year.values / 365.25
    years = (dates - START).days.values / 365.25
    temperature = 15 + 10 * np.sin(s - 1.9) + rng.normal(0, 1.5, n)
    wander = np.zeros(n)                      # AR(1) operating noise on the level
    e = rng.normal(0, innov_sd, n)
    for i in range(1, n):
        wander[i] = 0.85 * wander[i - 1] + e[i]
    level = 400 - seasonal_amp * np.sin(s - 1.6) + wander
    disp = g_hydro(level) + THERMAL * (temperature - 15) + DRIFT * years + rng.normal(0, 0.4, n)
    return pd.DataFrame({"h": level, "temperature": temperature, "y": disp}, index=dates)


def true_ame(frame):
    h = frame["h"].to_numpy()
    return float(np.mean(g_hydro(h + 1) - g_hydro(h)))


strong = simulate(seasonal_amp=5.0, innov_sd=0.8, seed=SEED)
print(f"n = {len(strong)} weekly readings over {N_YEARS} years")
print(f"level range {strong.h.min():.1f} - {strong.h.max():.1f} m, "
      f"corr(level, temperature) = {strong[['h', 'temperature']].corr().iloc[0, 1]:.2f}")
print(f"True AME of +1 m (average over observed weeks): {true_ame(strong):.3f} mm/m")

# %% [markdown]
# ## 3. The HST model and g-computation
#
# The HST design is the one used on the real data in this repository: a
# 4th-degree polynomial in the normalised level `z = (h - h_min) / (h_max - h_min)`,
# two pairs of seasonal harmonics, and the time terms `t` and `log t`. The
# **naive** model keeps the level polynomial and drops everything else, as the
# naive model of the real-data analysis does.
#
# `ame()` is g-computation written out: build the design matrix at `h + 1` and
# at `h`, predict both with the same coefficients, average the difference.

# %%
def design(frame, h, scale, season=True, time=True, degree=4):
    h0, span = scale
    z = (h - h0) / span
    cols = [np.ones(len(frame))] + [z ** k for k in range(1, degree + 1)]
    if season:
        s = 2 * np.pi * frame.index.day_of_year.values / 365.25
        cols += [np.cos(s), np.sin(s), np.cos(2 * s), np.sin(2 * s)]
    if time:
        t = (frame.index - START).days.values / 365.25 + 1
        cols += [t, np.log(t)]
    return np.column_stack(cols)


SPECS = {
    "hst": dict(season=True, time=True, degree=4),          # adjusted: level^1..4 + season + time
    "hst_linear": dict(season=True, time=True, degree=1),   # same adjustment, straight-line level
    "naive": dict(season=False, time=False, degree=4),      # level polynomial only
}


class Fit:
    """Precomputes the design at h and at h + 1 so that resampling is cheap."""

    def __init__(self, frame, spec):
        h = frame["h"].to_numpy()
        scale = (h.min(), h.max() - h.min())
        self.y = frame["y"].to_numpy()
        self.X = design(frame, h, scale, **spec)
        self.X1 = design(frame, h + 1.0, scale, **spec)     # same weeks, level + 1 m
        self.years = frame.index.year.to_numpy()

    def coef(self, rows=slice(None)):
        return np.linalg.lstsq(self.X[rows], self.y[rows], rcond=None)[0]

    def ame(self, rows=slice(None)):
        beta = self.coef(rows)
        return float(np.mean(self.X1[rows] @ beta - self.X[rows] @ beta))

    def per_week_effect(self):
        beta = self.coef()
        return self.X1 @ beta - self.X @ beta


# %% [markdown]
# ## 4. Uncertainty: bootstrap by whole years
#
# Monitoring readings are not independent: a wet year is wet for months, and the
# level wanders slowly. Resampling single weeks would pretend there is far more
# information than there is. The **year-block bootstrap** resamples *whole
# calendar years* with replacement, refits the model on each pseudo-record and
# recomputes the AME; the 2.5 and 97.5 percentiles of those replicates give the
# 95% interval.

# %%
N_BOOT = 1000


def year_draws(years, n_boot, seed):
    rng = np.random.default_rng(seed)
    unique = np.unique(years)
    groups = {y: np.flatnonzero(years == y) for y in unique}
    return [np.concatenate([groups[y] for y in rng.choice(unique, unique.size)])
            for _ in range(n_boot)]


def estimate(frame, seed=SEED + 1):
    """AME, 95% year-block bootstrap CI and polynomial coefficients for each spec."""
    fits = {name: Fit(frame, spec) for name, spec in SPECS.items()}
    draws = year_draws(fits["hst"].years, N_BOOT, seed)
    out = {}
    for name, fit in fits.items():
        reps = np.array([fit.ame(rows) for rows in draws])
        coefs = np.array([fit.coef(rows) for rows in draws])
        out[name] = {"ame": fit.ame(), "ci_low": np.percentile(reps, 2.5),
                     "ci_high": np.percentile(reps, 97.5), "coef": fit.coef(),
                     "coef_ci": np.percentile(coefs, [2.5, 97.5], axis=0), "fit": fit}
    return out


def report(title, frame, res):
    truth = true_ame(frame)
    print(f"{title}: truth {truth:.3f} mm/m")
    labels = {"hst": "HST (adjusted) AME", "hst_linear": "HST, linear level, AME",
              "naive": "Naive (no season) AME"}
    for name, label in labels.items():
        r = res[name]
        print(f"  {label + ':':<26} {r['ame']:.3f} mm/m [{r['ci_low']:.3f}, {r['ci_high']:.3f}]"
              f"   bias {100 * (r['ame'] - truth) / truth:+.0f}%")
    return truth


res_strong = estimate(strong)
truth_strong = report("Strong seasonal confounding", strong, res_strong)

# %% [markdown]
# The adjusted HST model recovers the true average effect, and its interval
# covers it. The naive model, with the *same* 4th-degree level polynomial but no
# seasonal terms, is far off: high water arrives with cold concrete, and the
# cold pushes the wall downstream too. Its interval is narrow and wrong.
#
# Replacing the polynomial by a straight line in level, while keeping the
# seasonal terms, changes the AME very little. **The adjustment set decides the
# answer; the shape of the level polynomial barely does.**
#
# ## 5. The coefficients are still unstable, the AME is not
#
# The same year-block bootstrap applied to the four polynomial coefficients
# `a1..a4` of the adjusted model gives intervals that are huge and cross zero,
# exactly as in module 01. None of them is "the effect of the level"; together
# they define a curve, and the AME summarises that curve over the observed weeks.

# %%
hst = res_strong["hst"]
print("Adjusted HST, polynomial coefficients (mm, normalised level), 95% bootstrap CI:")
for k in range(1, 5):
    lo, hi = hst["coef_ci"][:, k]
    print(f"  a{k} = {hst['coef'][k]:9.2f}   [{lo:9.2f}, {hi:9.2f}]   crosses 0: {lo < 0 < hi}")
print(f"AME = {hst['ame']:.3f} mm/m   [{hst['ci_low']:.3f}, {hst['ci_high']:.3f}]")

# %% [markdown]
# ## 6. Not luck: 300 simulated dams
#
# One dataset could be a lucky draw. Re-simulating the dam 300 times (new noise
# each time) and computing the AME point estimates shows the pattern is
# systematic: the adjusted AME is centred on the truth, the naive one is not.

# %%
def monte_carlo(label, seasonal_amp, innov_sd, n_rep=300, seed0=10_000):
    rows = []
    for r in range(n_rep):
        f = simulate(seasonal_amp, innov_sd, seed=seed0 + r)
        truth = true_ame(f)
        rows.append({name: (Fit(f, spec).ame() - truth) / truth * 100 for name, spec in SPECS.items()})
    rows = pd.DataFrame(rows)
    for name in SPECS:
        print(f"MC {label:<6} {name:<11} mean bias {rows[name].mean():+6.1f}%   sd {rows[name].std():5.1f}%")
    return rows


mc_strong = monte_carlo("strong", seasonal_amp=5.0, innov_sd=0.8)

# %% [markdown]
# ## 7. When the confounding is weak, naive ≈ adjusted
#
# Seasonal adjustment matters *because* season drives the level. On a dam where
# the level is driven mostly by operation and inflows, with only a faint
# seasonal cycle, the naive model and the adjusted one agree. This is the
# situation of pendulum CB3 in the real data (section 9), while CB2 looks like
# the strong case.

# %%
weak = simulate(seasonal_amp=0.5, innov_sd=2.0, seed=SEED)
print(f"level range {weak.h.min():.1f} - {weak.h.max():.1f} m, "
      f"corr(level, temperature) = {weak[['h', 'temperature']].corr().iloc[0, 1]:.2f}")
res_weak = estimate(weak)
truth_weak = report("Weak seasonal confounding", weak, res_weak)
mc_weak = monte_carlo("weak", seasonal_amp=0.5, innov_sd=2.0, seed0=20_000)

# %% [markdown]
# ## 8. Figures

# %%
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#2f9e6e"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
})


def draw_gcomputation(ax):
    h = strong["h"].to_numpy()
    eff = hst["fit"].per_week_effect()
    ax.scatter(h, eff, s=14, color=BLUE, alpha=0.55, edgecolors="none", zorder=2,
               label="each observed week: f̂(h+1) - f̂(h)")
    xs = np.linspace(h.min(), h.max(), 100)
    ax.plot(xs, g_hydro(xs + 1) - g_hydro(xs), color=INK2, lw=1.8, ls=":", zorder=3,
            label="true effect of +1 m at each level")
    ax.axhline(hst["ame"], color=BLUE, lw=2.5, zorder=3,
               label=f"AME = average over weeks, {hst['ame']:.2f} mm/m")
    ax.set_xlabel("Observed reservoir level (m a.s.l.)")
    ax.set_ylabel("Predicted change for +1 m (mm)")
    ax.grid(color=GRID, lw=0.8, zorder=0)
    ax.legend(loc="upper left", frameon=False, fontsize=10.5)
    ax.set_title("g-computation: one 'what if' per week,\nthen average",
                 loc="left", fontsize=13, color=INK)


def draw_coefficients(axc, axa):
    names = [f"$a_{k}$" for k in range(1, 5)]
    ys = np.arange(4)[::-1]
    for y, k in zip(ys, range(1, 5)):
        lo, hi = hst["coef_ci"][:, k]
        axc.plot([lo, hi], [y, y], color=BLUE, lw=3, solid_capstyle="round")
        axc.plot(hst["coef"][k], y, "o", color=BLUE, ms=8, mec=SURF, mew=1.5)
    axc.axvline(0, color=INK2, lw=1.2)
    axc.set_yticks(ys, names)
    axc.set_xlabel("Coefficient (mm, normalised level)")
    axc.grid(axis="x", color=GRID, lw=0.8)
    axc.set_title("Polynomial coefficients:\nintervals cross zero", loc="left", fontsize=13, color=INK)
    axa.plot([hst["ci_low"], hst["ci_high"]], [0, 0], color=BLUE, lw=3, solid_capstyle="round")
    axa.plot(hst["ame"], 0, "o", color=BLUE, ms=8, mec=SURF, mew=1.5)
    axa.axvline(truth_strong, color=INK2, lw=1.5, ls=":")
    axa.text(truth_strong, 0.35, f"truth {truth_strong:.2f}", ha="center", color=INK2, fontsize=11,
             bbox=dict(facecolor=SURF, edgecolor="none", pad=1))
    axa.axvline(0, color=INK2, lw=1.2)
    axa.set_yticks([0], ["AME"])
    axa.set_ylim(-1, 1)
    axa.set_xlim(-0.1, 1.2)
    axa.set_xlabel("AME (mm/m)")
    axa.grid(axis="x", color=GRID, lw=0.8)
    axa.set_title("Average effect\nof +1 m", loc="left", fontsize=13, color=INK)


def draw_forest(ax):
    rows = [("Strong: HST adjusted", res_strong["hst"], BLUE, truth_strong),
            ("Strong: HST, linear level", res_strong["hst_linear"], GREEN, truth_strong),
            ("Strong: naive (no season)", res_strong["naive"], ORANGE, truth_strong),
            ("Weak: HST adjusted", res_weak["hst"], BLUE, truth_weak),
            ("Weak: naive (no season)", res_weak["naive"], ORANGE, truth_weak)]
    ys = np.array([5.4, 4.4, 3.4, 1.4, 0.4])
    for y, (label, r, col, truth) in zip(ys, rows):
        ax.errorbar(r["ame"], y, xerr=[[r["ame"] - r["ci_low"]], [r["ci_high"] - r["ame"]]],
                    fmt="o", color=col, ms=9, mec=SURF, mew=2, capsize=5, lw=2, zorder=3)
        ax.text(r["ci_high"] + 0.03, y, f"{r['ame']:.2f}", va="center", color=col,
                fontsize=12, fontweight="bold")
    for (lo, hi), truth in [((2.9, 5.9), truth_strong), ((-0.1, 1.9), truth_weak)]:
        ax.plot([truth, truth], [lo, hi], color=INK2, lw=1.5, ls=":", zorder=1)
        ax.text(truth, hi, f"truth {truth:.2f}", ha="center", va="bottom", color=INK2, fontsize=10.5)
    ax.set_yticks(ys, [r[0] for r in rows])
    ax.set_ylim(-0.3, 6.5)
    ax.set_xlabel("AME of +1 m (mm/m, 95% year-block bootstrap CI)")
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.set_title("Seasonal adjustment is what matters,\nwhen season drives the level",
                 loc="left", fontsize=13, color=INK)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6.2), constrained_layout=True,
                               gridspec_kw={"width_ratios": [1, 1.1]})
draw_gcomputation(ax1)
draw_forest(ax2)
fig.savefig(FIG_DIR / "average_effect.png", dpi=200)

f, a = plt.subplots(figsize=(7.4, 6.0), constrained_layout=True)
draw_gcomputation(a)
f.savefig(FIG_DIR / "a_gcomputation.png", dpi=200)
plt.close(f)

f, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.8), constrained_layout=True,
                           gridspec_kw={"width_ratios": [1.6, 1]})
draw_coefficients(a1, a2)
f.savefig(FIG_DIR / "b_coefficients_vs_ame.png", dpi=200)
plt.close(f)

f, a = plt.subplots(figsize=(8.2, 5.6), constrained_layout=True)
draw_forest(a)
f.savefig(FIG_DIR / "c_ame_adjusted_vs_naive.png", dpi=200)
plt.close(f)

plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
for name in ["average_effect.png", "a_gcomputation.png", "b_coefficients_vs_ame.png",
             "c_ame_adjusted_vs_naive.png"]:
    print(f"Saved figures/{name}")

# %% [markdown]
# ## 9. The same number on real data (read, not recomputed)
#
# The repository's real-data pipeline (`python -m causal_dams`) fits this same
# HST design to pendulums CB2 and CB3 of the ICOLD 2022 Theme A benchmark dam and
# writes its headline numbers to `results/numeros.json`. The raw data is not in
# the repository; this cell only reads the stored results, if the file is there.
# (The pipeline takes the slope of the fitted curve at each week, a step of
# ±0.05 m instead of +1 m; for this smooth curve the two are close.)

# %%
NUMBERS = HERE.parents[1] / "results" / "numeros.json"
if NUMBERS.exists():
    num = {k: v for k, v in json.loads(NUMBERS.read_text(encoding="utf-8")).items()}

    def val(key):
        return float(num[key].replace("−", "-").replace(".", "").replace(",", "."))

    for tag, name in [("cbii", "CB2"), ("cbiii", "CB3")]:
        print(f"{name}: HST AME {val(tag + 'Hst'):.2f} mm/m "
              f"(95% CI {val(tag + 'HstLow'):.2f}-{val(tag + 'HstHigh'):.2f}), "
              f"without seasonal adjustment {val(tag + 'Naive'):.2f} mm/m")
else:
    print("results/numeros.json not found: run from the repository to see the real-data numbers.")
