# %% [markdown]
# # 01 - Predicting is not explaining
#
# A classic HST (Hydrostatic-Seasonal-Time) model fitted to a **simulated** dam
# pendulum series. The goal is to show, with numbers, that:
#
# 1. the model predicts very well (high R²), but
# 2. the individual coefficients of the level polynomial are not interpretable
#    (huge VIF, wide confidence intervals, wild swings across bootstrap
#    resamples), while
# 3. the quantity an engineer actually cares about, the level-response curve and
#    the average effect of raising the reservoir by 1 m, is stable.
#
# No real data is used. Everything is generated below with a fixed seed.

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor

SEED = 2026
rng = np.random.default_rng(SEED)

try:
    HERE = Path(__file__).resolve().parent
except NameError:  # running inside the notebook
    HERE = Path.cwd()
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. Simulate the data
#
# * Weekly readings over 12 years.
# * Air temperature: annual cycle + noise.
# * Reservoir level: annual cycle **correlated with temperature** (drawdown in
#   the warm season) + a slowly wandering operational component.
# * Pendulum displacement (mm, downstream positive) =
#   smooth nonlinear function of level + lagged seasonal thermal term +
#   slow irreversible drift in time + noise.

# %%
n_years = 12
t_days = np.arange(0, 365.25 * n_years, 7.0)
n = t_days.size
s = 2 * np.pi * (t_days % 365.25) / 365.25          # seasonal angle
years = t_days / 365.25

air_temp = 15 + 10 * np.sin(s - 0.35) + rng.normal(0, 2.0, n)

# operational component: smooth AR(1) wander
op = np.zeros(n)
for i in range(1, n):
    op[i] = 0.97 * op[i - 1] + rng.normal(0, 0.45)
level = 412 - 0.45 * (air_temp - 15) + op + rng.normal(0, 0.3, n)   # m a.s.l.


def true_hydrostatic(h):
    """True (unknown to the analyst) level response, mm."""
    x = (h - 400) / 20
    return 14 * x**3 + 4 * x


thermal = -2.2 * np.sin(s - 0.35 - 0.9)            # concrete lags the air
drift = 0.35 * years + 1.2 * (1 - np.exp(-years / 2))
noise = rng.normal(0, 0.6, n)
disp = true_hydrostatic(level) + thermal + drift + noise

df = pd.DataFrame({"t_days": t_days, "level": level, "air_temp": air_temp, "disp": disp})
print(f"n = {n} readings, level range {level.min():.1f} - {level.max():.1f} m")
print(f"corr(level, air temp) = {np.corrcoef(level, air_temp)[0, 1]:.2f}")

# %% [markdown]
# ## 2. Fit the classic HST model
#
# disp = a0 + a1 z + a2 z² + a3 z³ + a4 z⁴ + b1 sin s + b2 cos s + b3 sin 2s +
# b4 cos 2s + c1 t + c2 ln(1 + t) + e
#
# with z the level normalized to [0, 1] and t in years.

# %%
H_MIN, H_MAX = level.min(), level.max()


def design(h, t_d):
    z = (h - H_MIN) / (H_MAX - H_MIN)
    ang = 2 * np.pi * (t_d % 365.25) / 365.25
    ty = t_d / 365.25
    X = pd.DataFrame({
        "z": z, "z2": z**2, "z3": z**3, "z4": z**4,
        "sin_s": np.sin(ang), "cos_s": np.cos(ang),
        "sin_2s": np.sin(2 * ang), "cos_2s": np.cos(2 * ang),
        "t": ty, "ln_1pt": np.log1p(ty),
    })
    return sm.add_constant(X)


X = design(df.level.values, df.t_days.values)
y = df.disp.values
fit = sm.OLS(y, X).fit()
print(fit.summary())

# %% [markdown]
# ## 3. Prediction looks great; the level coefficients do not

# %%
LEVEL_TERMS = ["z", "z2", "z3", "z4"]
vif = pd.Series(
    [variance_inflation_factor(X.values, X.columns.get_loc(c)) for c in LEVEL_TERMS],
    index=LEVEL_TERMS, name="VIF",
)
ci = fit.conf_int(0.05).loc[LEVEL_TERMS]
ci.columns = ["ci_low", "ci_high"]
coef_table = pd.concat([fit.params[LEVEL_TERMS].rename("coef"), fit.bse[LEVEL_TERMS].rename("se"), ci, vif], axis=1)
coef_table["crosses_0"] = (coef_table.ci_low < 0) & (coef_table.ci_high > 0)

print(f"R² = {fit.rsquared:.3f}   (adj. {fit.rsquared_adj:.3f})")
print(f"Residual SD = {np.sqrt(fit.scale):.2f} mm")
print(coef_table.round(2).to_string())
print(f"Max VIF among level terms: {vif.max():,.0f}")
print(f"Level CIs crossing 0: {int(coef_table.crosses_0.sum())} of 4")

# %% [markdown]
# ## 4. The quantity that matters: the level-response curve and the AME of +1 m
#
# Average marginal effect (AME) of raising the reservoir by 1 m: for every
# observed reading, predict the displacement at its level and at level + 1 m
# (everything else unchanged), and average the difference. Only the level
# terms change, so the seasonal and time terms cancel out.


# %%
def level_curve(params, h):
    """Hydrostatic part of the fitted model on a level grid (mm)."""
    z = (h - H_MIN) / (H_MAX - H_MIN)
    return sum(params[c] * z**k for k, c in enumerate(LEVEL_TERMS, start=1))


def ame_plus_1m(params, h):
    return float(np.mean(level_curve(params, h + 1.0) - level_curve(params, h)))


h_obs = df.level.values
ame_hat = ame_plus_1m(fit.params, h_obs)
ame_true = float(np.mean(true_hydrostatic(h_obs + 1) - true_hydrostatic(h_obs)))
print(f"AME of +1 m (point estimate): {ame_hat:.3f} mm   (true value in the simulation: {ame_true:.3f} mm)")

# %% [markdown]
# ## 5. Bootstrap: refit on 1,000 resamples
#
# Block bootstrap by calendar year (keeps the within-year autocorrelation),
# refit the same HST model, store the level coefficients, the fitted
# level-response curve and the AME.

# %%
B = 1000
h_grid = np.linspace(H_MIN, H_MAX, 120)
year_id = (df.t_days.values // 365.25).astype(int)
blocks = [np.flatnonzero(year_id == k) for k in np.unique(year_id)]

boot_coef = np.empty((B, 4))
boot_curve = np.empty((B, h_grid.size))
boot_ame = np.empty(B)
for b in range(B):
    idx = np.concatenate([blocks[k] for k in rng.integers(0, len(blocks), len(blocks))])
    p = sm.OLS(y[idx], X.iloc[idx]).fit().params
    boot_coef[b] = p[LEVEL_TERMS].values
    c = level_curve(p, h_grid)
    boot_curve[b] = c - c[0]          # anchor at the lowest level (curves are relative)
    boot_ame[b] = ame_plus_1m(p, h_obs)

coef_q = np.percentile(boot_coef, [2.5, 97.5], axis=0)
sign_flip = [(np.mean(boot_coef[:, j] > 0)) for j in range(4)]
boot_summary = pd.DataFrame({
    "boot_2.5%": coef_q[0], "boot_97.5%": coef_q[1],
    "share_positive": sign_flip,
}, index=LEVEL_TERMS)
print(boot_summary.round(2).to_string())

ame_lo, ame_hi = np.percentile(boot_ame, [2.5, 97.5])
print(f"AME of +1 m: {ame_hat:.3f} mm, bootstrap 95% CI [{ame_lo:.3f}, {ame_hi:.3f}]")

# relative spread: coefficients vs curve
coef_cv = boot_coef.std(axis=0) / np.abs(boot_coef.mean(axis=0))
curve_top = boot_curve[:, -1]
print("Bootstrap SD / |mean| of each level coefficient:", np.round(coef_cv, 2))
print(f"Bootstrap SD / mean of the AME: {boot_ame.std() / boot_ame.mean():.3f}")
print(f"Bootstrap SD / mean of total level response (min->max level): {curve_top.std() / curve_top.mean():.3f}")

# %% [markdown]
# ## 6. Figures

# %%
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
BLUE, ORANGE, GRAY = "#2a78d6", "#eb6834", "#b8b7b1"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
})

N_SHOW = 200                      # resamples drawn as gray context
HIGHLIGHT = 6                     # resamples drawn in color in both panels
show_idx = rng.choice(B, N_SHOW, replace=False)
# highlight resamples spread across the range of the z³ coefficient
order = show_idx[np.argsort(boot_coef[show_idx, 2])]
hl_idx = order[np.linspace(3, N_SHOW - 4, HIGHLIGHT).astype(int)]
labels = ["z", "z²", "z³", "z⁴"]


def draw_coefficients(ax):
    xs = np.arange(4)
    for b in show_idx:
        ax.plot(xs, boot_coef[b], color=GRAY, lw=0.6, alpha=0.35, zorder=1)
    for b in hl_idx:
        ax.plot(xs, boot_coef[b], color=BLUE, lw=2, marker="o", ms=8,
                mec=SURF, mew=2, zorder=3)
    ax.axhline(0, color=INK2, lw=1, zorder=2)
    ax.set_xticks(xs, labels)
    ax.set_xlim(-0.3, 3.3)
    ax.set_xlabel("Level polynomial term")
    ax.set_ylabel("Coefficient value (mm)")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_title("(a) Individual coefficients: they swing\nand flip sign across resamples",
                 loc="left", fontsize=13, color=INK)


def draw_curves(ax):
    for b in show_idx:
        ax.plot(h_grid, boot_curve[b], color=GRAY, lw=0.6, alpha=0.35, zorder=1)
    for b in hl_idx:
        ax.plot(h_grid, boot_curve[b], color=BLUE, lw=2, zorder=3)
    true_c = true_hydrostatic(h_grid) - true_hydrostatic(h_grid[0])
    ax.plot(h_grid, true_c, color=ORANGE, lw=2, ls="--", zorder=4)
    ax.annotate("true response\n(simulation, dashed)", xy=(h_grid[90], true_c[90]),
                xytext=(h_grid[45], true_c[-1] * 0.7), color=INK2, fontsize=11,
                ha="right", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.set_xlabel("Reservoir level (m a.s.l.)")
    ax.set_ylabel("Hydrostatic displacement (mm,\nrelative to lowest level)")
    ax.grid(color=GRID, lw=0.8)
    ax.set_title(f"(b) Level-response curves: stable\nAME of +1 m = {ame_hat:.2f} mm "
                 f"[{ame_lo:.2f}, {ame_hi:.2f}]", loc="left", fontsize=13, color=INK)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 6.2), constrained_layout=True)
draw_coefficients(ax1)
draw_curves(ax2)
fig.suptitle(f"Same {N_SHOW} bootstrap refits of a classic HST model (R² = {fit.rsquared:.2f})"
             f" · blue: the same {HIGHLIGHT} resamples in both panels",
             x=0.01, ha="left", fontsize=12, color=INK2)
fig.savefig(FIG_DIR / "coefficients_vs_curves.png", dpi=200)

for name, fn, size in [("a_coefficients_bootstrap.png", draw_coefficients, (6.8, 6.2)),
                       ("b_level_response_bootstrap.png", draw_curves, (6.8, 6.2))]:
    f, a = plt.subplots(figsize=size, constrained_layout=True)
    fn(a)
    f.savefig(FIG_DIR / name, dpi=200)
    plt.close(f)

plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
print("Saved figures to figures/")
