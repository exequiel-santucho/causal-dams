# %% [markdown]
# # 02 - Seeing vs doing: correlation vs `do()`
#
# A tiny **simulated** concrete dam, written as a structural causal model (SCM):
# every variable is computed from its causes by one equation. Because we wrote
# the equations, we know the true effect of raising the reservoir by 1 m.
#
# Three ways to answer "how much does the pendulum move per metre of level?":
#
# * **A. Seeing**: regress displacement on level in the observed data.
# * **B. Doing**: intervene, `do(level = x)`, by replacing the level equation and
#   re-running the model.
# * **C. Adjusting**: regress displacement on level *and* season (or temperature).
#
# A is wrong, B is right by construction, and C matches B, but only because we
# know the graph. No real data is used; everything is generated with a fixed seed.

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm

SEED = 2026
rng = np.random.default_rng(SEED)

try:
    HERE = Path(__file__).resolve().parent
except NameError:  # running inside the notebook
    HERE = Path.cwd()
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. The structural causal model
#
# ```
#            Season
#           /      \
#          v        v
#   Temperature    Reservoir level
#          \        /
#           v      v
#      Pendulum displacement
# ```
#
# * **Season** (day of the year) drives the **temperature** of the air and the
#   concrete: warm in summer, cold in winter.
# * **Season** also drives the **reservoir level**: the operator fills the
#   reservoir in the wet, cold season and draws it down in the dry, warm one.
# * **Level** pushes the wall downstream: +1 m of water gives `+0.80 mm` of
#   pendulum displacement. This is the number we want.
# * **Temperature** moves the wall too: warm concrete expands and the arch moves
#   *upstream*, `-0.30 mm` per °C.
#
# Weekly readings over 10 years. Each variable also gets its own independent
# noise (weather, operation, instrument).

# %%
TRUE_EFFECT = 0.80     # mm of displacement per +1 m of reservoir level
THERMAL = -0.30        # mm per °C of concrete temperature

n_years = 10
t_days = np.arange(0, 365.25 * n_years, 7.0)
n = t_days.size
season = 2 * np.pi * (t_days % 365.25) / 365.25      # angle of the yearly cycle


def f_temperature(season, noise):
    """Concrete temperature, °C: warmest in mid-summer."""
    return 15 + 10 * np.sin(season - 1.9) + noise


def f_level(season, noise):
    """Reservoir level, m a.s.l.: high in the wet (cold) season, low in the dry one."""
    return 400 - 5 * np.sin(season - 1.6) + noise


def f_displacement(level, temperature, noise):
    """Pendulum displacement, mm (downstream positive)."""
    return TRUE_EFFECT * (level - 400) + THERMAL * (temperature - 15) + noise


# independent noise terms, drawn once and reused below
u_temp = rng.normal(0, 1.5, n)
u_level = rng.normal(0, 1.2, n)
u_disp = rng.normal(0, 0.5, n)

temperature = f_temperature(season, u_temp)
level = f_level(season, u_level)
disp = f_displacement(level, temperature, u_disp)

obs = pd.DataFrame({"t_days": t_days, "season": season, "temperature": temperature,
                    "level": level, "disp": disp})
print(f"n = {n} weekly readings")
print(f"corr(level, temperature) = {np.corrcoef(level, temperature)[0, 1]:.2f}")
print(f"True effect of +1 m of level: {TRUE_EFFECT:.2f} mm")

# %% [markdown]
# ## 2. Part A - Seeing: P(displacement | level)
#
# The natural first move: plot displacement against level and fit a line. The
# slope answers "when I *see* a higher level, how much higher is the displacement
# on average?". That is a correlation question.
#
# High levels come in winter, and winter also means cold concrete, which pushes
# the wall downstream by itself. So the line mixes two things: the water and the
# cold that arrives with it. Season is a **confounder**.


# %%
def ols_slope(y, X, name="level"):
    """OLS fit; returns slope of `name` with its 95% CI."""
    fit = sm.OLS(y, sm.add_constant(X)).fit()
    lo, hi = fit.conf_int(0.05).loc[name]
    return {"slope": fit.params[name], "ci_low": lo, "ci_high": hi}


naive = ols_slope(obs.disp, obs[["level"]])
print(f"A. Naive slope (disp ~ level):       {naive['slope']:.3f} mm/m "
      f"[{naive['ci_low']:.3f}, {naive['ci_high']:.3f}]   truth {TRUE_EFFECT:.2f}")

# %% [markdown]
# ## 3. Part B - Doing: P(displacement | do(level = x))
#
# `do(level = x)` means: *we* set the level to `x`, whatever the season. In the
# model that is one surgical change: replace the level equation by `level = x`.
# This cuts the arrow `Season -> Level`; everything else (season, temperature,
# their noise, the displacement equation) stays as it was.
#
# We do it for a grid of levels, re-run the model each time, and average the
# displacement over the 10 years. The slope of that curve is the interventional
# answer.

# %%
x_grid = np.arange(394.0, 406.5, 1.0)
do_mean = np.empty_like(x_grid)
do_rows = []
for k, x in enumerate(x_grid):
    level_do = np.full(n, x)                                      # level := x
    disp_do = f_displacement(level_do, temperature, rng.normal(0, 0.5, n))
    do_mean[k] = disp_do.mean()
    do_rows.append(pd.DataFrame({"level": level_do, "disp": disp_do}))
do_df = pd.concat(do_rows, ignore_index=True)

interventional = ols_slope(do_df.disp, do_df[["level"]])
print(f"B. Interventional slope (do(level)): {interventional['slope']:.3f} mm/m "
      f"[{interventional['ci_low']:.3f}, {interventional['ci_high']:.3f}]")

# %% [markdown]
# ## 4. Part C - Adjusting: recover `do()` from observational data
#
# In practice we cannot run the dam at arbitrary levels. But if we know the
# graph, we know what to hold fixed: season (or temperature, which carries all
# of season's effect on displacement that does not go through level). Adding it
# to the regression compares readings *at the same point of the season*, which
# is what the intervention does.

# %%
obs["sin_s"], obs["cos_s"] = np.sin(obs.season), np.cos(obs.season)
adj_season = ols_slope(obs.disp, obs[["level", "sin_s", "cos_s"]])
adj_temp = ols_slope(obs.disp, obs[["level", "temperature"]])
print(f"C. Adjusted for season (sin, cos):   {adj_season['slope']:.3f} mm/m "
      f"[{adj_season['ci_low']:.3f}, {adj_season['ci_high']:.3f}]")
print(f"C. Adjusted for temperature:         {adj_temp['slope']:.3f} mm/m "
      f"[{adj_temp['ci_low']:.3f}, {adj_temp['ci_high']:.3f}]")

summary = pd.DataFrame(
    [naive, interventional, adj_season, adj_temp],
    index=["A. seeing: disp ~ level", "B. doing: do(level = x)",
           "C. disp ~ level + season", "C. disp ~ level + temperature"],
)
summary["bias_vs_truth_%"] = 100 * (summary.slope - TRUE_EFFECT) / TRUE_EFFECT
print(f"\nTrue effect: {TRUE_EFFECT:.3f} mm/m")
print(summary.round(3).to_string())

# %% [markdown]
# ## 5. Figures

# %%
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#2f9e6e"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
})


def draw_scatter(ax):
    day = obs.t_days % 365.25
    sc = ax.scatter(obs.level, obs.disp, c=day, cmap="twilight_shifted", vmin=0, vmax=365.25,
                    s=18, alpha=0.85, edgecolors="none", zorder=2)
    xs = np.linspace(obs.level.min(), obs.level.max(), 50)
    a0 = obs.disp.mean() - naive["slope"] * obs.level.mean()
    ax.plot(xs, a0 + naive["slope"] * xs, color=ORANGE, lw=2.5, zorder=3,
            label=f"seeing: fitted line, {naive['slope']:.2f} mm/m")
    b0 = do_mean.mean() - interventional["slope"] * x_grid.mean()
    ax.plot(xs, b0 + interventional["slope"] * xs, color=BLUE, lw=2.5, ls="--", zorder=3,
            label=f"doing: do(level = x), {interventional['slope']:.2f} mm/m")
    ax.set_xlabel("Reservoir level (m a.s.l.)")
    ax.set_ylabel("Pendulum displacement (mm)")
    ax.grid(color=GRID, lw=0.8, zorder=0)
    ax.legend(loc="upper left", frameon=False, fontsize=11)
    cb = plt.colorbar(sc, ax=ax, pad=0.02)
    cb.set_ticks([15, 106, 197, 288], labels=["Jan", "Apr", "Jul", "Oct"])
    cb.set_label("Day of the year (season)")
    cb.outline.set_visible(False)
    ax.set_title("Observed readings, coloured by season:\nhigh water comes with winter cold",
                 loc="left", fontsize=13, color=INK)


def draw_slopes(ax):
    rows = [("Seeing\ndisp ~ level", naive, ORANGE),
            ("Doing\ndo(level = x)", interventional, BLUE),
            ("Adjusting\n+ season", adj_season, GREEN),
            ("Adjusting\n+ temperature", adj_temp, GREEN)]
    ys = np.arange(len(rows))[::-1]
    ax.axvline(TRUE_EFFECT, color=INK2, lw=1.5, ls=":", zorder=1)
    ax.text(TRUE_EFFECT, ys[0] + 0.55, f"true effect\n{TRUE_EFFECT:.2f} mm/m", color=INK2,
            ha="center", va="bottom", fontsize=11,
            bbox=dict(facecolor=SURF, edgecolor="none", pad=1))
    for y, (label, r, col) in zip(ys, rows):
        ax.errorbar(r["slope"], y, xerr=[[r["slope"] - r["ci_low"]], [r["ci_high"] - r["slope"]]],
                    fmt="o", color=col, ms=10, mec=SURF, mew=2, capsize=5, lw=2, zorder=3)
        ax.text(r["ci_high"] + 0.03, y, f"{r['slope']:.2f}", va="center", color=col,
                fontsize=12, fontweight="bold")
    ax.set_yticks(ys, [r[0] for r in rows])
    ax.set_ylim(-0.6, len(rows) - 0.1)
    ax.set_xlim(0.6, max(naive["ci_high"], 1.2) + 0.2)
    ax.set_xlabel("Displacement per +1 m of level (mm/m, 95% CI)")
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.set_title("Same dam, three questions:\nonly seeing misses the truth",
                 loc="left", fontsize=13, color=INK)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.2), constrained_layout=True,
                               gridspec_kw={"width_ratios": [1.25, 1]})
draw_scatter(ax1)
draw_slopes(ax2)
fig.savefig(FIG_DIR / "seeing_vs_doing.png", dpi=200)

for name, fn, size in [("a_scatter_by_season.png", draw_scatter, (7.6, 6.2)),
                       ("b_slopes_vs_truth.png", draw_slopes, (6.8, 5.6))]:
    f, a = plt.subplots(figsize=size, constrained_layout=True)
    fn(a)
    f.savefig(FIG_DIR / name, dpi=200)
    plt.close(f)

plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
print("Saved figures to figures/")
