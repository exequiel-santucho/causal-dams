# %% [markdown]
# # 05 - "Raise the reservoir 1 m" is not one question
#
# Module 04 turned the HST fit into one number to report: the average effect of
# +1 m of reservoir level. This module asks what that "+1 m" actually means.
#
# A dam responds with **memory**. Water seeps into the foundation and the
# concrete over days and weeks, uplift builds up slowly, and part of the wall's
# response to a change in load arrives late. So *"what if the level were 1 m
# higher?"* has several versions, and each one is a different intervention
# `do(...)` on a **time series**, with a different answer:
#
# * **(a) a sudden rise today**: +1 m today, the recent history of the level
#   unchanged (short-run, instantaneous effect);
# * **(b) a sustained rise**: +1 m kept for months (long-run effect);
# * **(c) what an HST fit with only the current level reports**: an average over
#   the observed history, which mixes (a) and (b) in a proportion set by how the
#   reservoir happened to be operated.
#
# Everything below runs on a **simulated** dam with a fixed seed, so the true
# answers to (a) and (b) are known. The last section only *reads* results that
# the repository's real-data pipeline already produced (`results/numeros.json`
# and `results/results.json`); no monitoring data is shipped or used here.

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
# ## 1. A simulated dam with memory
#
# Same causal story as modules 02 and 04 (season drives both the reservoir level
# and the concrete temperature), now on a **daily** time line, with a pendulum
# read once a week. The new ingredient is a **delayed** level effect: the
# displacement depends on today's level *and* on the mean level of the previous
# 30 days, a crude stand-in for slow seepage and uplift.
#
# ```
#            Season ---------------------.
#           /      \                      \
#          v        v                      v
#   Temperature   Level(today)  -->  Level mean of the previous 30 days
#          \        |                     /
#           v       v                    v
#            Pendulum displacement  <--  Time (drift)
# ```
#
# | Term | Value | In words |
# |---|---|---|
# | instantaneous level effect `A` | 0.40 mm per m of today's level | the elastic push of the water, felt the same day |
# | delayed level effect `B` | 0.50 mm per m of the 30-day mean level | the slow part: seepage, uplift, foundation |
# | thermal effect | -0.30 mm per °C | cold concrete moves the crest downstream |
# | drift | 0.15 mm per year | slow irreversible movement |
#
# With these equations the two interventions have exact answers:
#
# * **(a)** raise today's level by 1 m, previous 30 days unchanged: `A = 0.40` mm;
# * **(b)** raise the level by 1 m and keep it there for at least 30 days:
#   `A + B = 0.90` mm. After 30 days nothing more changes in this toy dam.

# %%
N_YEARS = 12
A_INST = 0.40            # mm per m of today's level
B_LAG = 0.50             # mm per m of the mean level over the previous WINDOW days
WINDOW = 30              # days
THERMAL = -0.30          # mm per °C
DRIFT = 0.15             # mm per year
START = pd.Timestamp("2000-01-01")
BURN_IN = 120            # extra days simulated before START so the first mean is defined

TRUE_INST = A_INST
TRUE_SUST = A_INST + B_LAG


def simulate(phi, innov_sd, seed, seasonal_amp=5.0):
    """One simulated dam. `phi` is the day-to-day persistence of the operating wander."""
    rng = np.random.default_rng(seed)
    days = pd.date_range(START - pd.Timedelta(days=BURN_IN),
                         START + pd.Timedelta(days=int(365.25 * N_YEARS) - 1), freq="D")
    n = days.size
    s = 2 * np.pi * days.day_of_year.values / 365.25
    temperature = 15 + 10 * np.sin(s - 1.9) + rng.normal(0, 1.5, n)
    wander = np.zeros(n)                       # AR(1) operating wander on the level
    e = rng.normal(0, innov_sd, n)
    for i in range(1, n):
        wander[i] = phi * wander[i - 1] + e[i]
    level = 400 - seasonal_amp * np.sin(s - 1.6) + wander
    daily = pd.DataFrame({"h": level, "temperature": temperature}, index=days)
    daily["h_mean30"] = daily["h"].shift(1).rolling(WINDOW).mean()   # previous 30 days, not today
    years = (days - START).days.values / 365.25
    daily["y"] = (A_INST * (daily["h"] - 400) + B_LAG * (daily["h_mean30"] - 400)
                  + THERMAL * (daily["temperature"] - 15) + DRIFT * years + rng.normal(0, 0.4, n))
    weekly = daily.loc[START:].iloc[::7]       # one pendulum reading a week
    return daily, weekly


SLOW = dict(phi=0.97, innov_sd=0.35)           # level wanders for about a month
daily, dam = simulate(**SLOW, seed=SEED)
print(f"n = {len(dam)} weekly readings over {N_YEARS} years (daily level)")
print(f"level range {dam.h.min():.1f} - {dam.h.max():.1f} m, "
      f"corr(level, temperature) = {dam[['h', 'temperature']].corr().iloc[0, 1]:.2f}, "
      f"corr(level, 30-day mean) = {dam[['h', 'h_mean30']].corr().iloc[0, 1]:.2f}")
print(f"True instantaneous effect (+1 m today, history fixed): {TRUE_INST:.3f} mm/m")
print(f"True sustained effect (+1 m kept >= {WINDOW} days):       {TRUE_SUST:.3f} mm/m")

# %% [markdown]
# ## 2. Each question is a different intervention on the time series
#
# On a time series an intervention is a whole *path* of the level, not a single
# value. The two paths below start from the same observed history:
#
# * **pulse**: the level is 1 m higher today only; the previous 30 days are as
#   observed. The pendulum moves `A` today, and then a little (`B/30` per day)
#   for the next 30 days, because today's extra metre enters their moving mean.
# * **sustained step**: the level is 1 m higher from today on. The response
#   starts at `A` and climbs as the moving mean catches up, reaching `A + B`
#   after 30 days.
#
# The "effect of +1 m" is the height of one of these curves at one moment. Which
# moment you mean has to be said.

# %%
lags = np.arange(-10, 61)


def true_response(kind):
    """True extra displacement (mm) on each day relative to the start of the intervention."""
    out = np.zeros(lags.size)
    for i, d in enumerate(lags):
        if kind == "sustained" and d >= 0:
            out[i] = A_INST + B_LAG * min(d, WINDOW) / WINDOW
        if kind == "pulse":
            out[i] = A_INST if d == 0 else (B_LAG / WINDOW if 1 <= d <= WINDOW else 0.0)
    return out


for d in [0, 1, 15, 30, 60]:
    i = int(np.flatnonzero(lags == d)[0])
    print(f"day {d:>2}: pulse {true_response('pulse')[i]:.3f} mm, "
          f"sustained {true_response('sustained')[i]:.3f} mm")

# %% [markdown]
# ## 3. One model, two g-computations
#
# The fitted model mirrors the repository's real-data analysis: a 4th-degree
# polynomial in today's normalised level, two pairs of seasonal harmonics, the
# time terms `t` and `log t`, **plus the mean level of the previous 30 days**.
# With `f̂(h, m, s, t)` the fitted model and `m` the 30-day mean:
#
# ```
#   (a) instantaneous  =  mean_i [ f̂(h_i + 1, m_i,     s_i, t_i) - f̂(h_i, m_i, s_i, t_i) ]
#   (b) sustained      =  mean_i [ f̂(h_i + 1, m_i + 1, s_i, t_i) - f̂(h_i, m_i, s_i, t_i) ]
# ```
#
# Same model, same weeks, two different "what ifs": in (a) the history is held
# as observed, in (b) it is shifted by 1 m too (the level has been 1 m higher
# for at least 30 days).
#
# For comparison, **(c)** is the module-04 HST model: the same design *without*
# the 30-day mean, and its AME of +1 m.

# %%
def design(frame, h, m, scale, history=True, degree=4):
    h0, span = scale
    z = (h - h0) / span
    cols = [np.ones(len(frame))] + [z ** k for k in range(1, degree + 1)]
    s = 2 * np.pi * frame.index.day_of_year.values / 365.25
    cols += [np.cos(s), np.sin(s), np.cos(2 * s), np.sin(2 * s)]
    t = (frame.index - START).days.values / 365.25 + 1
    cols += [t, np.log(t)]
    if history:
        cols.append(m)
    return np.column_stack(cols)


class Fit:
    """Precomputes the designs for each counterfactual so that resampling is cheap."""

    def __init__(self, frame, history=True, h_col="h_mean30"):
        h = frame["h"].to_numpy()
        m = frame[h_col].to_numpy()
        scale = (h.min(), h.max() - h.min())
        self.y = frame["y"].to_numpy()
        self.X = design(frame, h, m, scale, history)
        self.X_inst = design(frame, h + 1.0, m, scale, history)         # today +1 m, history as observed
        self.X_sust = design(frame, h + 1.0, m + 1.0, scale, history)   # today and history +1 m
        self.years = frame.index.year.to_numpy()

    def coef(self, rows=slice(None)):
        return np.linalg.lstsq(self.X[rows], self.y[rows], rcond=None)[0]

    def effects(self, rows=slice(None)):
        beta = self.coef(rows)
        base = self.X[rows] @ beta
        return (float(np.mean(self.X_inst[rows] @ beta - base)),
                float(np.mean(self.X_sust[rows] @ beta - base)))


# %% [markdown]
# ## 4. Uncertainty: bootstrap by whole years
#
# As in module 04, whole calendar years are resampled with replacement (1000
# replicates), the models are refitted and both g-computations redone; the 2.5
# and 97.5 percentiles give the 95% interval. The 30-day means are computed on
# the full daily record *before* resampling, so each week keeps its real history.

# %%
N_BOOT = 1000


def year_draws(years, n_boot, seed):
    rng = np.random.default_rng(seed)
    unique = np.unique(years)
    groups = {y: np.flatnonzero(years == y) for y in unique}
    return [np.concatenate([groups[y] for y in rng.choice(unique, unique.size)])
            for _ in range(n_boot)]


def estimate(frame, seed=SEED + 1):
    with_hist, current_only = Fit(frame, history=True), Fit(frame, history=False)
    draws = year_draws(with_hist.years, N_BOOT, seed)
    reps = np.array([with_hist.effects(r) + (current_only.effects(r)[0],) for r in draws])
    point = with_hist.effects() + (current_only.effects()[0],)
    lo, hi = np.percentile(reps, [2.5, 97.5], axis=0)
    names = ["instantaneous", "sustained", "current_only"]
    return {k: {"est": point[j], "low": lo[j], "high": hi[j]} for j, k in enumerate(names)}


def report(title, res):
    print(f"{title}:")
    rows = [("(a) Instantaneous, history fixed", "instantaneous", TRUE_INST),
            ("(b) Sustained >= 30 days", "sustained", TRUE_SUST),
            ("(c) Current level only (HST)", "current_only", None)]
    for label, key, truth in rows:
        r = res[key]
        tail = f"   truth {truth:.3f}" if truth is not None else \
            f"   truths {TRUE_INST:.2f} (a) / {TRUE_SUST:.2f} (b)"
        print(f"  {label + ':':<34} {r['est']:.3f} mm/m [{r['low']:.3f}, {r['high']:.3f}]{tail}")


res = estimate(dam)
report("Slow operation (level wanders for about a month)", res)

# %% [markdown]
# The model with the 30-day mean recovers both truths, and both intervals cover
# them. The current-level-only model gives a single number that sits between
# the two: it is neither the effect of raising the level today nor the effect of
# keeping it higher. Its interval covers neither truth.
#
# ## 5. The current-level-only number depends on how the dam was operated
#
# Why does (c) land where it does? Without the 30-day mean in the model, today's
# level also stands in for the recent history it is correlated with. The more
# slowly the operator moves the level, the more today's level "carries" the
# history, and the closer (c) gets to the sustained effect. The dam is the same;
# only the operation changes.
#
# Below, the same dam is simulated with a **fast** operation (the level wanders
# for about a week instead of a month).

# %%
FAST = dict(phi=0.85, innov_sd=0.75)           # level wanders for about a week
_, dam_fast = simulate(**FAST, seed=SEED)
print(f"Fast operation: corr(level, 30-day mean) = {dam_fast[['h', 'h_mean30']].corr().iloc[0, 1]:.2f}")
res_fast = estimate(dam_fast)
report("Fast operation (level wanders for about a week)", res_fast)

# %% [markdown]
# Same equations for the dam, same truths, and the current-level-only number
# moves towards the instantaneous effect. (c) is not a property of the dam: it
# is a property of the dam **and** of the level history it happened to see.
#
# ## 6. Not luck: 300 simulated dams per operating regime
#
# Re-simulating each regime 300 times (point estimates only):

# %%
def monte_carlo(label, regime, n_rep=300, seed0=10_000):
    rows = []
    for r in range(n_rep):
        _, f = simulate(**regime, seed=seed0 + r)
        inst, sust = Fit(f, history=True).effects()
        rows.append({"instantaneous": inst, "sustained": sust,
                     "current_only": Fit(f, history=False).effects()[0]})
    rows = pd.DataFrame(rows)
    for name in rows:
        print(f"MC {label:<5} {name:<14} mean {rows[name].mean():.3f}   sd {rows[name].std():.3f}")
    return rows


mc_slow = monte_carlo("slow", SLOW)
mc_fast = monte_carlo("fast", FAST, seed0=20_000)

# %% [markdown]
# ## 7. The window is a modelling choice
#
# Here we know the delayed effect works through exactly a 30-day mean. On a real
# dam nobody knows the lag structure. Refitting the slow-operation dam with
# other windows shows how much the answers lean on that choice.

# %%
for w in [7, 15, 30, 60, 90]:
    col = f"h_mean{w}"
    d = daily.copy()
    d[col] = d["h"].shift(1).rolling(w).mean()
    f = d.loc[START:].iloc[::7]
    inst, sust = Fit(f, history=True, h_col=col).effects()
    print(f"window {w:>2} days: instantaneous {inst:.3f}, sustained {sust:.3f} mm/m")

# %% [markdown]
# With a window shorter than the true memory, part of the delayed effect is
# lost and the sustained number falls. With a longer one, the long mean is a
# blurred proxy for the recent weeks, and today's level takes over part of
# their effect: the instantaneous number rises. The sustained number moves less
# than the instantaneous one, but neither is free of the choice.
#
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


def fitted_response(kind, r):
    """Response implied by the fitted model (instantaneous part + linear build-up of the rest)."""
    inst, lag = r["instantaneous"]["est"], r["sustained"]["est"] - r["instantaneous"]["est"]
    out = np.zeros(lags.size)
    for i, d in enumerate(lags):
        if kind == "sustained" and d >= 0:
            out[i] = inst + lag * min(d, WINDOW) / WINDOW
        if kind == "pulse":
            out[i] = inst if d == 0 else (lag / WINDOW if 1 <= d <= WINDOW else 0.0)
    return out


def draw_response(ax):
    for kind, col, label in [("sustained", BLUE, "sustained step: +1 m from day 0 on"),
                             ("pulse", ORANGE, "pulse: +1 m on day 0 only")]:
        ax.step(lags, true_response(kind), where="post", color=col, lw=2.6, label=f"{label} (truth)")
        ax.step(lags, fitted_response(kind, res), where="post", color=col, lw=1.4, ls="--")
    ax.plot([], [], color=INK2, lw=1.4, ls="--", label="dashed: estimated from the fitted model")
    for y, text in [(TRUE_INST, f"(a) instantaneous A = {TRUE_INST:.2f}"),
                    (TRUE_SUST, f"(b) sustained A + B = {TRUE_SUST:.2f}")]:
        ax.axhline(y, color=INK2, lw=0.9, ls=":", zorder=0)
        ax.text(60, y + 0.015, text, va="bottom", ha="right", color=INK2, fontsize=10.5)
    ax.axvline(WINDOW, color=GRID, lw=1.2, zorder=0)
    ax.text(WINDOW + 0.8, 1.03, "30 days", color=INK2, fontsize=10.5)
    ax.set_xlim(-10, 61)
    ax.set_ylim(-0.05, 1.12)
    ax.set_xlabel("Days since the level was raised")
    ax.set_ylabel("Extra displacement (mm)")
    ax.grid(color=GRID, lw=0.8, zorder=0)
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.1), frameon=False, fontsize=10)
    ax.set_title("Same +1 m, different paths:\nthe answer depends on when you look",
                 loc="left", fontsize=13, color=INK)


def draw_forest(ax):
    rows = [("Slow op.: (a) instantaneous", res["instantaneous"], BLUE),
            ("Slow op.: (b) sustained", res["sustained"], GREEN),
            ("Slow op.: (c) current level only", res["current_only"], ORANGE),
            ("Fast op.: (a) instantaneous", res_fast["instantaneous"], BLUE),
            ("Fast op.: (b) sustained", res_fast["sustained"], GREEN),
            ("Fast op.: (c) current level only", res_fast["current_only"], ORANGE)]
    ys = np.array([6.4, 5.4, 4.4, 2.2, 1.2, 0.2])
    for y, (label, r, col) in zip(ys, rows):
        ax.errorbar(r["est"], y, xerr=[[r["est"] - r["low"]], [r["high"] - r["est"]]],
                    fmt="o", color=col, ms=9, mec=SURF, mew=2, capsize=5, lw=2, zorder=3)
        ax.text(r["high"] + 0.03, y, f"{r['est']:.2f}", va="center", color=col,
                fontsize=12, fontweight="bold")
    for truth, text in [(TRUE_INST, "truth (a)"), (TRUE_SUST, "truth (b)")]:
        ax.plot([truth, truth], [-0.4, 6.9], color=INK2, lw=1.5, ls=":", zorder=1)
        ax.text(truth, 7.0, f"{text} {truth:.2f}", ha="center", va="bottom", color=INK2, fontsize=10.5,
                zorder=4, bbox=dict(facecolor=SURF, edgecolor="none", pad=2))
    ax.set_yticks(ys, [r[0] for r in rows])
    ax.set_ylim(-0.4, 7.6)
    ax.set_xlim(0.2, 1.15)
    ax.set_xlabel("Effect of +1 m (mm/m, 95% year-block bootstrap CI)")
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.set_title("A model with the 30-day mean answers (a) and (b);\n"
                 "the current level alone answers neither", loc="left", fontsize=13, color=INK)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.2), constrained_layout=True,
                               gridspec_kw={"width_ratios": [1, 1.05]})
draw_response(ax1)
draw_forest(ax2)
fig.savefig(FIG_DIR / "raise_one_metre.png", dpi=200)

f, a = plt.subplots(figsize=(8.0, 5.8), constrained_layout=True)
draw_response(a)
f.savefig(FIG_DIR / "a_step_response.png", dpi=200)
plt.close(f)

f, a = plt.subplots(figsize=(8.6, 5.8), constrained_layout=True)
draw_forest(a)
f.savefig(FIG_DIR / "b_estimates_vs_truths.png", dpi=200)
plt.close(f)

plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
for name in ["raise_one_metre.png", "a_step_response.png", "b_estimates_vs_truths.png"]:
    print(f"Saved figures/{name}")

# %% [markdown]
# ## 9. The same three questions on real data (read, not recomputed)
#
# The repository's real-data pipeline (`python -m causal_dams`) asks these
# questions of pendulums CB2 and CB3 of the ICOLD 2022 Theme A benchmark dam:
#
# * **HST AME**: the module-04 number, current level only (question c);
# * **30-day history fixed**: the same HST design plus the mean level of the
#   previous 30 days, and the AME of today's level with that mean held as
#   observed (question a);
# * **sustained**: that AME plus the coefficient of the 30-day mean, i.e. today's
#   level and its previous-30-day mean both +1 m (question b). This one was
#   added *after* seeing the history result and is labelled post hoc in
#   `docs/decisiones.md`.
#
# The pipeline takes the slope at each week (a central difference of ±0.05 m)
# instead of a +1 m step. The raw data is not in the repository; this cell only
# reads the stored results, if the files are there.

# %%
RESULTS = HERE.parents[1] / "results"
if (RESULTS / "numeros.json").exists() and (RESULTS / "results.json").exists():
    num = json.loads((RESULTS / "numeros.json").read_text(encoding="utf-8"))
    icold = json.loads((RESULTS / "results.json").read_text(encoding="utf-8"))["icold"]

    def val(key):
        return float(num[key].replace("−", "-").replace(".", "").replace(",", "."))

    for tag, sensor, name in [("cbii", "cb2", "CB2"), ("cbiii", "cb3", "CB3")]:
        hist = icold[sensor]["refutations"]["history"]
        print(f"{name}: (c) HST AME {val(tag + 'Hst'):.2f} mm/m "
              f"[{val(tag + 'HstLow'):.2f}, {val(tag + 'HstHigh'):.2f}]")
        print(f"     (a) 30-day history fixed {val(tag + 'Hist'):.2f} mm/m "
              f"[{hist['low']:.2f}, {hist['high']:.2f}], {val(tag + 'HistChange'):.0f}% below the HST AME")
        print(f"     (b) sustained {val(tag + 'Sustained'):.2f} mm/m "
              f"[{val(tag + 'SustainedLow'):.2f}, {val(tag + 'SustainedHigh'):.2f}]")
else:
    print("results/numeros.json not found: run from the repository to see the real-data numbers.")
