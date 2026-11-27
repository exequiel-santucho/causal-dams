# %% [markdown]
# # 06 - Try to break your result
#
# Modules 02-05 produced one number to report: the average effect of +1 m of
# reservoir level on a pendulum. This module asks how much that number deserves
# to be believed.
#
# An estimate is only credible after you have **tried hard to break it**. A
# *refutation test* is a check whose answer you know in advance *if the model is
# right*: a cause that cannot act must show no effect, a fake treatment must show
# no effect, and the real effect should not jump around between two halves of
# the record. If the model fails one of these checks, something is wrong. If it
# passes all of them, it has survived, which is not the same as being proven.
#
# Four refutations, each with its dam intuition:
#
# 1. **Negative control.** The reservoir level two months *from now* cannot push
#    the wall today. If the model "finds" an effect of the future level, the
#    model is picking up something else that moves with the level, such as an
#    omitted slow cause or a trend.
# 2. **Placebo treatment.** Replace the real level by the level of the same
#    calendar day in *another year*. That fake level has the right seasonal
#    shape but did not act on this year's wall, so its "effect" must vanish.
# 3. **Stability.** Estimate the effect separately on the early and the late
#    half of the record. The dam is the same; the effect should not change wildly.
# 4. **Hidden confounder (sensitivity).** Simulate a cause the model cannot see
#    and measure how wrong, and how *overconfident*, the estimate becomes.
#
# Everything below runs on a **simulated** dam with a fixed seed, so the truth is
# known and each refutation can be checked against it. The last section only
# *reads* the refutations that the repository's real-data pipeline already ran
# (`results/numeros.json` and `results/results.json`); no monitoring data is
# shipped or used here.

# %%
import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import lfilter

SEED = 2026
T0 = time.perf_counter()

try:
    HERE = Path(__file__).resolve().parent
except NameError:  # running inside the notebook
    HERE = Path.cwd()
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. The simulated dam, with and without a hidden cause
#
# Same causal story as modules 02-05: the season drives both the reservoir level
# and the concrete temperature. Daily time line, one pendulum reading a week,
# 12 years. The level effect is linear: **+1 m moves the pendulum 0.80 mm**, in
# every world below. That is the truth every estimate is judged against.
#
# Two worlds share everything except one ingredient:
#
# * **Clean world**: the concrete temperature follows the season (a 30-day
#   smoothed air temperature). Season, which the model adjusts for, is the only
#   common cause of level and displacement.
# * **Hidden-cause world**: on top of that, a slow, unmeasured **anomaly of the
#   internal concrete temperature** `U` (1 °C typical size) wanders for months
#   (daily persistence 0.997, a memory of about a year). A warm, dry spell warms
#   the concrete *and* lowers the reservoir (less inflow). `U` is not in the
#   data, so the model cannot adjust for it.
#
# ```
#   Season                -->  Level, Concrete temperature
#   U (hidden)            -->  Level, Concrete temperature   (hidden-cause world only)
#   Level                 -->  Pendulum   0.80 mm/m: the effect we want
#   Concrete temperature  -->  Pendulum   -0.30 mm/°C
#   Time                  -->  Pendulum   drift
# ```
#
# | Variable | Equation (plus noise) | In words |
# |---|---|---|
# | Air temperature (°C) | `15 + 10 sin(season - 1.9)` | Warm in summer, cold in winter. |
# | Concrete temperature (°C) | 30-day smoothed air temperature `+ U` | The wall follows the air with a lag; `U` is a slow anomaly. |
# | Level (m) | `400 - 5 sin(season - 1.6) + wander - 0.8 U` | Seasonal cycle, AR(1) operating wander, lower in warm dry spells. |
# | Displacement (mm) | `0.80 (h - 400) - 0.30 (T_concrete - 15) + 0.15 · years` | Water push, thermal movement, drift; the noise is autocorrelated. |
#
# The model is the one of module 04, as in the real pipeline: a 4th-degree
# polynomial in normalised level, seasonal harmonics `cos s, sin s, cos 2s,
# sin 2s`, and `t, log t`; the effect of +1 m is its **average marginal effect**
# (AME), and uncertainty comes from a **year-block bootstrap**. The model never
# sees the concrete temperature, in either world.

# %%
N_YEARS = 12
EFFECT = 0.80            # mm per m: the truth in every world
THERMAL = -0.30          # mm per °C of concrete temperature
DRIFT = 0.15             # mm per year
U_SD = 1.0               # °C, size of the hidden concrete-temperature anomaly
U_PHI = 0.997            # daily persistence of the anomaly (memory of about a year)
U_TO_LEVEL = -0.8        # m per °C: warm, dry spells lower the reservoir
LEAD = 60                # days ahead for the negative control, as in the real pipeline
START = pd.Timestamp("2000-01-01")
BURN_IN = 400            # days simulated before START (filters warm up, future level defined)
DAYS = pd.date_range(START - pd.Timedelta(days=BURN_IN),
                     pd.Timestamp(START.year + N_YEARS - 1, 12, 31) + pd.Timedelta(days=LEAD), freq="D")


def ar1(rng, n, phi, sd):
    """Stationary AR(1) with marginal standard deviation `sd`."""
    shocks = rng.normal(0, sd * np.sqrt(1 - phi**2), n)
    return lfilter([1.0], [1.0, -phi], shocks)


def ema(x, tau=30):
    a = 1 / tau
    return lfilter([a], [1, a - 1], x, zi=[(1 - a) * x[0]])[0]


def simulate(seed, hidden=False):
    """Daily record of one simulated dam; `hidden=True` switches the unmeasured anomaly U on."""
    rng = np.random.default_rng(seed)
    n = DAYS.size
    s = 2 * np.pi * DAYS.day_of_year.values / 365.25
    air = 15 + 10 * np.sin(s - 1.9) + rng.normal(0, 2.0, n)
    wander = ar1(rng, n, 0.97, 1.5)
    u = ar1(rng, n, U_PHI, U_SD)
    noise = rng.normal(0, 0.5, n) + ar1(rng, n, 0.9, 0.5)
    if not hidden:
        u = np.zeros(n)
    concrete = ema(air) + u
    level = 400 - 5 * np.sin(s - 1.6) + wander + U_TO_LEVEL * u
    years = (DAYS - START).days.values / 365.25
    y = EFFECT * (level - 400) + THERMAL * (concrete - 15) + DRIFT * years + noise
    daily = pd.DataFrame({"h": level, "y": y, "concrete": concrete}, index=DAYS)
    daily["h_lead60"] = daily["h"].shift(-LEAD)
    return daily


def weekly(daily):
    """One pendulum reading a week over the 12 observed years."""
    end = pd.Timestamp(START.year + N_YEARS - 1, 12, 31)
    return daily.loc[START:end].iloc[::7].copy()


clean = simulate(SEED)
hidden = simulate(SEED, hidden=True)          # same seed: identical except for U
dam_clean, dam_hidden = weekly(clean), weekly(hidden)
print(f"n = {len(dam_clean)} weekly readings over {N_YEARS} years (daily level)")
print(f"True effect of +1 m in both worlds: {EFFECT:.2f} mm/m")
print(f"Hidden-cause world: corr(level, U) = {np.corrcoef(dam_hidden.h, dam_hidden.concrete - weekly(clean).concrete)[0, 1]:.2f}")

# %% [markdown]
# ## 2. The estimator: HST average effect with a year-block bootstrap
#
# Fitting is ordinary least squares. To bootstrap many times quickly, the
# sums `X'X`, `X'y` and the derivative of the design are accumulated per
# calendar year; a bootstrap replicate is then just a multiset of years.
# This gives exactly the same estimates as refitting on the stacked rows.

# %%
N_BOOT = 400


def design(frame, h, scale, season=True, extra=None):
    """HST design: polynomial in normalised level, harmonics, t and log t, optional extra columns."""
    h0, span = scale
    z = (h - h0) / span
    cols = [np.ones(len(frame)), z, z**2, z**3, z**4]
    if season:
        s = 2 * np.pi * frame.index.day_of_year.values / 365.25
        cols += [np.cos(s), np.sin(s), np.cos(2 * s), np.sin(2 * s)]
    t = (frame.index - START).days.values / 365.25 + 1
    cols += [(t - 6.5) / 3.5, np.log(t)]
    for column in extra or []:
        cols.append(frame[column].to_numpy(dtype=float) - 400)
    return np.column_stack(cols)


class Fit:
    """One model on one data set, ready for year-block bootstrap."""

    def __init__(self, frame, h=None, season=True, extra=None, step=0.05):
        h = frame["h"].to_numpy(dtype=float) if h is None else h
        scale = (frame["h"].min(), frame["h"].max() - frame["h"].min())
        X = design(frame, h, scale, season, extra)
        dX = (design(frame, h + step, scale, season, extra)
              - design(frame, h - step, scale, season, extra)) / (2 * step)
        y = frame["y"].to_numpy(dtype=float)
        years = frame.index.year.to_numpy()
        self.labels = np.unique(years)
        groups = [years == k for k in self.labels]
        self.XtX = np.stack([X[g].T @ X[g] for g in groups])
        self.Xty = np.stack([X[g].T @ y[g] for g in groups])
        self.dXs = np.stack([dX[g].sum(axis=0) for g in groups])
        self.n = np.array([g.sum() for g in groups], dtype=float)

    def _stats(self, counts):
        beta = np.linalg.solve(np.einsum("bk,kij->bij", counts, self.XtX),
                               np.einsum("bk,ki->bi", counts, self.Xty)[..., None])[..., 0]
        ame = np.einsum("bi,bi->b", counts @ self.dXs, beta) / (counts @ self.n)
        return ame, beta

    def estimate(self, n_boot=N_BOOT, seed=7):
        """(AME, AME CI, last coefficient, its CI): the last coefficient is the extra column, if any."""
        rng = np.random.default_rng(seed)
        k = len(self.labels)
        counts = np.stack([np.bincount(rng.integers(0, k, k), minlength=k) for _ in range(n_boot)]).astype(float)
        ame0, beta0 = self._stats(np.ones((1, k)))
        ame, beta = self._stats(counts)
        return (ame0[0], np.percentile(ame, [2.5, 97.5]),
                beta0[0, -1], np.percentile(beta[:, -1], [2.5, 97.5]))


def show(label, est, ci, unit="mm/m"):
    print(f"  {label:<38} {est:6.2f} {unit} [{ci[0]:.2f}, {ci[1]:.2f}]")


ame_clean = Fit(dam_clean).estimate()
ame_hidden = Fit(dam_hidden).estimate()
print("Effect of +1 m (HST AME, 95% year-block CI), truth 0.80:")
show("Clean world", *ame_clean[:2])
show("Hidden-cause world", *ame_hidden[:2])

# %% [markdown]
# ## 3. Refutation 1: negative control with the future level
#
# Add the level **60 days later**, `h(t + 60 d)`, to the model, exactly as the
# real pipeline does. Given today's level, the future level cannot act on
# today's wall, so its coefficient must be about zero.
#
# In the hidden-cause world it is not: `U` lasts for months, so the level two
# months later still carries information about today's `U`, which the model
# cannot see. The future level then "explains" part of today's displacement.
# The test does not need to know what `U` is.
#
# How loudly it rings is another matter. On this particular simulated record
# the hidden-cause coefficient is positive, but its CI still touches 0: the
# test **passes**, while the effect estimate above is wrong and its CI misses
# the truth. Section 6 repeats the experiment many times to see how often the
# alarm actually sounds.

# %%
nc_clean = Fit(dam_clean, extra=["h_lead60"]).estimate()
nc_hidden = Fit(dam_hidden, extra=["h_lead60"]).estimate()
print("Negative control: coefficient of the level 60 days ahead (should be 0):")
show("Clean world", nc_clean[2], nc_clean[3])
show("Hidden-cause world", nc_hidden[2], nc_hidden[3])

# %% [markdown]
# ## 4. Refutation 2: placebo levels from other years
#
# As in the real pipeline, the placebo level of a reading is the level of the
# **same calendar date in another year**, shifting whole years circularly
# (shift 1 takes 2001 for 2000, ..., 2000 for 2011). With 12 years there are 11
# possible shifts, and all of them are reported. Each placebo level keeps the
# seasonal shape of the reservoir but did not act on that year's wall, so its
# AME must be near zero and its CI should contain 0.
#
# The test is shown for two models: the HST model, and a **naive** model
# without seasonal terms. The naive model's placebos fail: the fake level is
# still "high in spring", and with no season in the model, that is enough to
# borrow the thermal movement. A placebo test catches confounding that travels
# with the calendar.

# %%
def placebo_level(frame, daily, shift):
    years = list(range(START.year, START.year + N_YEARS))
    out = []
    for date in frame.index:
        year = years[(date.year - years[0] + shift) % N_YEARS]
        day = 28 if (date.month == 2 and date.day == 29) else date.day
        out.append(daily.at[pd.Timestamp(year, date.month, day), "h"])
    return np.asarray(out)


SHIFTS = range(1, N_YEARS)
placebo = {"HST": [], "Naive (no season)": []}
for shift in SHIFTS:
    level = placebo_level(dam_clean, clean, shift)
    placebo["HST"].append(Fit(dam_clean, h=level).estimate()[:2])
    placebo["Naive (no season)"].append(Fit(dam_clean, h=level, season=False).estimate()[:2])
for name, rows in placebo.items():
    ok = sum(lo <= 0 <= hi for _, (lo, hi) in rows)
    biggest = max(abs(e) for e, _ in rows)
    print(f"Placebo, {name}: {ok} of {len(rows)} CIs contain 0; largest |placebo AME| {biggest:.2f} mm/m")

placebo_hidden = [Fit(dam_hidden, h=placebo_level(dam_hidden, hidden, s)).estimate()[:2] for s in SHIFTS]
ok = sum(lo <= 0 <= hi for _, (lo, hi) in placebo_hidden)
print(f"Placebo, HST in the hidden-cause world: {ok} of {len(placebo_hidden)} CIs contain 0")

# %% [markdown]
# Note that the placebo also **passes in the hidden-cause world**: the level of
# another year carries another year's `U`, unrelated to this year's wall. A
# placebo checks that the model does not manufacture an effect out of the
# calendar; it does not check that the real effect is unconfounded.
#
# ## 5. Refutation 3: early vs late halves
#
# Fit the same model on the first six years and on the last six, as the real
# pipeline does with 2000-2006 and 2007-2012. The effect is the same in every
# year of the simulation, so the two halves should agree within their CIs.

# %%
HALF = START.year + N_YEARS // 2
periods = {}
for name, dam in [("Clean world", dam_clean), ("Hidden-cause world", dam_hidden)]:
    early = Fit(dam[dam.index.year < HALF]).estimate()[:2]
    late = Fit(dam[dam.index.year >= HALF]).estimate()[:2]
    periods[name] = (early, late)
    overlap = early[1][0] <= late[1][1] and late[1][0] <= early[1][1]
    print(f"{name}:")
    show(f"early {START.year}-{HALF - 1}", *early)
    show(f"late  {HALF}-{START.year + N_YEARS - 1}", *late)
    print(f"  CIs overlap: {'yes' if overlap else 'no'}")

# %% [markdown]
# Halves can agree and both be wrong: if the hidden cause is present all the
# time, it biases both halves the same way. Stability rules out an effect that
# changes over time (ageing, a sensor change, a different operating rule); it
# says nothing about a confounder that never went away.
#
# ## 6. Refutation 4: what a hidden confounder does to the CI
#
# One data set can be lucky or unlucky. To see what the hidden cause does *on
# average*, both worlds are re-simulated many times, and in each replica the
# year-block bootstrap CI of the AME is checked: does it contain the truth 0.80?
# A 95% CI should do so about 95% of the time. The share of replicas in which
# it does is the **coverage**.
#
# The negative control is run in every replica too, to see how often it rings
# the alarm (its CI excludes 0) in each world.

# %%
N_REPLICAS = 300
N_BOOT_MC = 200


def replica(seed, hidden_on):
    dam = weekly(simulate(seed, hidden_on))
    est, ci, _, _ = Fit(dam).estimate(N_BOOT_MC, seed)
    _, _, nc, nc_ci = Fit(dam, extra=["h_lead60"]).estimate(N_BOOT_MC, seed)
    return {"ame": est, "covered": ci[0] <= EFFECT <= ci[1], "width": ci[1] - ci[0],
            "nc": nc, "alarm": not (nc_ci[0] <= 0 <= nc_ci[1])}


mc = {}
for name, flag in [("Clean world", False), ("Hidden-cause world", True)]:
    mc[name] = pd.DataFrame([replica(100_000 + i, flag) for i in range(N_REPLICAS)])
print(f"{N_REPLICAS} replicas per world, {N_BOOT_MC} bootstrap draws each; truth 0.80 mm/m")
print(f"  {'':<20}{'mean AME':>10}{'bias':>8}{'CI width':>10}{'coverage':>10}{'mean NC':>9}{'NC alarm':>10}")
for name, rows in mc.items():
    bias = 100 * (rows.ame.mean() - EFFECT) / EFFECT
    print(f"  {name:<20}{rows.ame.mean():>10.2f}{bias:>7.0f}%{rows.width.mean():>10.2f}"
          f"{100 * rows.covered.mean():>9.0f}%{rows.nc.mean():>9.3f}{100 * rows.alarm.mean():>9.0f}%")

# %% [markdown]
# Three things to read in that table:
#
# * **Overconfidence.** In the hidden-cause world the CIs are as **narrow** as in
#   the clean world, but they sit in the wrong place, and they contain the truth
#   only about half the time instead of the 95% they promise. Nothing in the CI
#   itself warns about this: a tight interval is a statement about noise, not
#   about confounding. (Even in the clean world coverage is a bit under 95%:
#   twelve years are only twelve bootstrap blocks.)
# * **The negative control points the right way, but weakly.** Its coefficient is
#   centred on zero in the clean world and clearly off zero in the hidden-cause
#   world *on average*, yet in a single record its CI excludes zero only in a
#   minority of replicas. Passing it is weak evidence; failing it would be strong.
# * **It works only because `U` is slow.** A hidden cause without memory would
#   leave no trace in the level two months later. Placebo and stability checks
#   do not react to this hidden cause at all.

# %% [markdown]
# ## 7. The refutation dashboard
#
# One figure with the four checks on the simulated dam:
#
# * **(a) negative control**: coefficient of the level 60 days ahead in every
#   replica, and how often its CI excludes 0 (the "alarm");
# * **(b) placebos**: the 11 placebo AMEs of the HST and the naive model, against
#   the real AME;
# * **(c) stability**: early and late halves in both worlds;
# * **(d) coverage**: how often the 95% CI contains the truth, over the replicas.

# %%
BLUE, RED, GREY, GREEN = "#2b6cb0", "#c53030", "#718096", "#2f855a"
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.spines.top": False,
                     "axes.spines.right": False})


def draw_negative_control(ax):
    jitter = np.random.default_rng(1).uniform(-0.18, 0.18, N_REPLICAS)
    for i, (name, colour) in enumerate([("Clean world", BLUE), ("Hidden-cause world", RED)]):
        rows = mc[name]
        ax.scatter(i + jitter, rows.nc, s=6, color=colour, alpha=0.35, lw=0)
        ax.plot([i - 0.28, i + 0.28], [rows.nc.mean()] * 2, color="black", lw=2.5)
        ax.text(i, 0.03, f"CI excludes 0\nin {100 * rows.alarm.mean():.0f}%", ha="center", va="bottom",
                fontsize=10.5, transform=ax.get_xaxis_transform())
    low = min(mc[n].nc.min() for n in mc)
    ax.axhline(0, color="black", lw=1)
    ax.set_xticks([0, 1], ["Clean", "Hidden\ncause"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(low - 0.05, None)
    ax.set_ylabel(f"coefficient (mm/m), {N_REPLICAS} replicas")
    ax.set_title("(a) Negative control: level 60 days ahead\nshould have no effect")


def draw_placebos(ax):
    x = np.array(list(SHIFTS))
    for name, colour, dx in [("HST", BLUE, -0.15), ("Naive (no season)", GREY, 0.15)]:
        est = np.array([e for e, _ in placebo[name]])
        lo = np.array([c[0] for _, c in placebo[name]])
        hi = np.array([c[1] for _, c in placebo[name]])
        ax.errorbar(x + dx, est, yerr=[est - lo, hi - est], fmt="o", color=colour, ms=5, capsize=0,
                    lw=1.5, label=f"placebo, {name}")
    ax.axhline(0, color="black", lw=1)
    ax.axhline(ame_clean[0], color=GREEN, lw=2, ls="--", label="real level, HST")
    ax.set_xlabel("placebo: level of the same date, shifted by ... years")
    ax.set_ylabel("AME (mm/m)")
    ax.set_xticks(x)
    ax.legend(fontsize=9, loc="center right", frameon=False)
    ax.set_title("(b) Placebo levels from other years\nshould have no effect")


def draw_periods(ax):
    for j, (name, colour) in enumerate([("Clean world", BLUE), ("Hidden-cause world", RED)]):
        for i, (est, ci) in enumerate(periods[name]):
            xpos = j * 2.5 + i
            ax.errorbar(xpos, est, yerr=[[est - ci[0]], [ci[1] - est]], fmt="o", color=colour, ms=8,
                        capsize=6, lw=2)
    ax.axhline(EFFECT, color="black", lw=1, ls="--")
    ax.text(-0.55, EFFECT, "truth", va="bottom", fontsize=10)
    ax.set_xticks([0, 1, 2.5, 3.5], ["early", "late", "early", "late"])
    ax.text(0.5, -0.17, "clean", transform=ax.get_xaxis_transform(), ha="center", color=BLUE)
    ax.text(3.0, -0.17, "hidden cause", transform=ax.get_xaxis_transform(), ha="center", color=RED)
    ax.set_xlim(-0.6, 4.4)
    ax.set_ylabel("AME (mm/m)")
    ax.set_title("(c) Early vs late halves\nshould agree")


def draw_coverage(ax):
    names = list(mc)
    cover = [100 * mc[n].covered.mean() for n in names]
    bars = ax.bar([0, 1], cover, color=[BLUE, RED], width=0.6)
    for bar, value in zip(bars, cover):
        ax.text(bar.get_x() + bar.get_width() / 2, value - 4, f"{value:.0f}%", ha="center", va="top",
                fontsize=14, fontweight="bold", color="white")
    ax.axhline(95, color="black", lw=1, ls="--")
    ax.text(1.45, 95, "95%\npromised", va="center", fontsize=10)
    ax.set_xticks([0, 1], ["Clean", "Hidden\ncause"])
    ax.set_xlim(-0.5, 1.9)
    ax.set_ylim(0, 110)
    ax.set_ylabel(f"% of {N_REPLICAS} replicas")
    ax.set_title("(d) How often the 95% CI\ncontains the true effect")


panels = [("a_negative_control.png", draw_negative_control), ("b_placebos.png", draw_placebos),
          ("c_early_late.png", draw_periods), ("d_coverage.png", draw_coverage)]
fig, axes = plt.subplots(2, 2, figsize=(12, 9.5))
for ax, (_, draw) in zip(axes.flat, panels):
    draw(ax)
fig.suptitle("Trying to break the effect of +1 m on a simulated dam (truth 0.80 mm/m)", fontsize=15)
fig.tight_layout()
fig.savefig(FIG_DIR / "refutation_dashboard.png", dpi=150)
for name, draw in panels:
    single, ax = plt.subplots(figsize=(6.5, 5))
    draw(ax)
    single.tight_layout()
    single.savefig(FIG_DIR / name, dpi=150)
plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
for name in ["refutation_dashboard.png", *[p for p, _ in panels]]:
    print(f"Saved figures/{name}")

# %% [markdown]
# ## 8. The same refutations on real data (read, not recomputed)
#
# The repository's real-data pipeline (`python -m causal_dams`) ran these checks
# on pendulums CB2 and CB3 of the ICOLD 2022 Theme A benchmark dam, with the HST
# AME and a year-block bootstrap (400 draws, seed 7):
#
# * **negative control**: the coefficient of `h(t + 60 d)` in an HST model that
#   also includes the 30-day mean air temperature (mm per m);
# * **placebo**: the HST AME with the level of the same date in another year,
#   for each of the 12 circular shifts of 2000-2012, per pendulum;
# * **early vs late**: the HST AME on 2000-2006 and on 2007-2012;
# * **random common cause**: a column of pure noise added to the model, and the
#   change of the AME (registered threshold: less than 5%);
# * **thermal sensitivity**: the range of the AME across the registered thermal
#   adjustment sets (7- to 90-day air-temperature windows);
# * **hidden confounder**: the pipeline's own synthetic simulation (scenarios A,
#   B, C; 500 replicas, coverage from the first 200 with 200 bootstrap draws).
#
# The raw data is not in the repository; this cell only reads the stored
# results, if the files are there.

# %%
RESULTS = HERE.parents[1] / "results"
if (RESULTS / "numeros.json").exists() and (RESULTS / "results.json").exists():
    num = json.loads((RESULTS / "numeros.json").read_text(encoding="utf-8"))
    res = json.loads((RESULTS / "results.json").read_text(encoding="utf-8"))

    def val(key):
        return float(num[key].replace("−", "-").replace(".", "").replace(",", "."))

    for tag, sensor, name in [("cbii", "cb2", "CB2"), ("cbiii", "cb3", "CB3")]:
        ref = res["icold"][sensor]["refutations"]
        failed = [p["shift_years"] for p in ref["placebo"] if not p["contains_zero"]]
        print(f"{name}: HST AME {val(tag + 'Hst'):.2f} mm/m [{val(tag + 'HstLow'):.2f}, {val(tag + 'HstHigh'):.2f}]")
        print(f"     negative control h(t+60 d) {val(tag + 'Control'):.2f} "
              f"[{val(tag + 'ControlLow'):.2f}, {val(tag + 'ControlHigh'):.2f}] mm/m")
        print(f"     placebo: {num[tag + 'PlaceboOk']} of {num[tag + 'PlaceboTotal']} CIs contain 0, "
              f"largest |AME| {val(tag + 'PlaceboMax'):.2f} mm/m, failing shifts (years): {failed}")
        print(f"     early 2000-2006 {val(tag + 'Early'):.2f} [{val(tag + 'EarlyLow'):.2f}, {val(tag + 'EarlyHigh'):.2f}]"
              f" vs late 2007-2012 {val(tag + 'Late'):.2f} [{val(tag + 'LateLow'):.2f}, {val(tag + 'LateHigh'):.2f}]"
              f", overlap: {ref['periods_overlap']}")
        print(f"     random common cause: AME changes {val(tag + 'Noise'):.2f}%; thermal sets: "
              f"{val(tag + 'ThermalMin'):.2f} to {val(tag + 'ThermalMax'):.2f} mm/m")
    print(f"Placebos, both pendulums: {int(val('placeboAll')) - int(val('placeboFail'))} of "
          f"{num['placeboAll']} contain 0 ({num['placeboFail']} do not)")
    sim = res["simulation"]
    print(f"Pipeline simulation ({sim['n_replicas']} replicas; coverage from {sim['n_coverage']}):")
    for key, label in [("A", "A, no hidden cause"), ("B", "B, level warms the concrete"),
                       ("C", "C, hidden yearly cause of level and displacement")]:
        print(f"     {label:<50} truth {val('sim' + key + 'Truth'):.2f}, HST {val('sim' + key + 'Hst'):.2f} "
              f"(bias {num['sim' + key + 'HstBias']}%), coverage {num['sim' + key + 'HstCov']}%")
else:
    print("results/numeros.json not found: run from the repository to see the real-data numbers.")

# %%
print(f"Runtime: {time.perf_counter() - T0:.0f} s")
