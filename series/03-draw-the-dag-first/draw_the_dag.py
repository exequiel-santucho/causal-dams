# %% [markdown]
# # 03 - Draw the DAG before choosing variables
#
# Module 02 showed that adjusting for the right variable (season or temperature)
# turns a confounded slope into the true effect of the reservoir level. That
# raises the obvious next question: **which variables are the right ones?**
#
# A tempting answer is "all of them": a dam has dozens of instruments, so put
# every sensor in the regression and let it sort things out. This module shows
# why that fails. We extend module 02's **simulated** dam with two more
# instruments, a foundation **piezometer** and a joint **extensometer**, and
# estimate the effect of +1 m of level under five different adjustment sets.
#
# The answer depends entirely on the causal graph (DAG). The graph tells us which
# variables to adjust for, which to leave out, and which question each
# regression actually answers. No real data is used; everything is generated
# with a fixed seed.

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from matplotlib.patches import FancyArrowPatch

SEED = 2026
rng = np.random.default_rng(SEED)

try:
    HERE = Path(__file__).resolve().parent
except NameError:  # running inside the notebook
    HERE = Path.cwd()
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. What a DAG is
#
# A **DAG** (directed acyclic graph) is a drawing of what causes what. Each node
# is a variable; each arrow `A -> B` says "A is one of the direct causes of B".
# *Acyclic* means you can never follow the arrows back to where you started.
# The missing arrows matter as much as the drawn ones: no arrow means "no direct
# effect", which is a strong claim.
#
# Any DAG, however large, is built from three basic pieces. Each one behaves
# differently when you put a variable into a regression ("adjust for it",
# "condition on it", "hold it fixed"):
#
# | Structure | Shape | Dam example | Adjust for the middle node? |
# |---|---|---|---|
# | **Fork** (confounder) | `Level <- Season -> Temperature -> Displacement` | The season fills the reservoir and cools the concrete at the same time. | **Yes**: it blocks a non-causal path. |
# | **Chain** (mediator) | `Level -> Uplift pressure -> Displacement` | Water raises the pore pressure under the dam, which pushes the wall. | **Depends on the question**: it removes the part of the effect that goes through it. |
# | **Collider** | `Level -> Joint opening <- Foundation rotation` | The heel joint opens when the water rises *or* when the foundation rotates. | **No**: it opens a path that was closed. |
#
# ## 2. The structural causal model
#
# Module 02's dam (season, temperature, level, pendulum displacement) plus three
# new variables:
#
# * **Uplift pressure** (m of water head), what a **foundation piezometer** reads.
#   Higher reservoir, higher pressure under the dam. It pushes the wall
#   downstream: part of the level's effect travels *through* it (a mediator).
# * **Foundation rotation** (arbitrary units), small movements of the rock under
#   the dam caused by things we do not model (rainfall, seepage, rock mass). It
#   tilts the block downstream and opens the upstream heel joint.
#   **It is not measured.**
# * **Joint opening** (mm) at the upstream heel, what an **extensometer** reads.
#   It opens with reservoir level (hydrostatic thrust) and with foundation
#   rotation. It is a collider.
#
# The true effects, by construction:
#
# * **Direct effect** of +1 m (water pushing the wall, not via uplift): `0.50 mm`.
# * **Via uplift**: `+1 m -> +0.60 m` of pressure head `-> 0.60 x 0.50 = 0.30 mm`.
# * **Total effect**: `0.50 + 0.30 = 0.80 mm`, the same number as in module 02.

# %%
DIRECT = 0.50          # mm per +1 m of level, not going through uplift
UPLIFT_PER_M = 0.60    # m of uplift head per +1 m of level
DISP_PER_UPLIFT = 0.50 # mm per +1 m of uplift head
THERMAL = -0.30        # mm per °C of concrete temperature
ROT_TO_DISP = 0.40     # mm per unit of foundation rotation
JOINT_PER_M = 0.25     # mm of joint opening per +1 m of level
ROT_TO_JOINT = 0.20    # mm of joint opening per unit of foundation rotation

TRUE_TOTAL = DIRECT + UPLIFT_PER_M * DISP_PER_UPLIFT   # 0.80
TRUE_DIRECT = DIRECT                                   # 0.50

n_years = 10
t_days = np.arange(0, 365.25 * n_years, 7.0)
n = t_days.size
season = 2 * np.pi * (t_days % 365.25) / 365.25


def f_temperature(season, noise):
    """Concrete temperature, °C (same as module 02)."""
    return 15 + 10 * np.sin(season - 1.9) + noise


def f_level(season, noise):
    """Reservoir level, m a.s.l. (same as module 02)."""
    return 400 - 5 * np.sin(season - 1.6) + noise


def f_uplift(level, noise):
    """Uplift pressure head under the dam, m (foundation piezometer)."""
    return 20 + UPLIFT_PER_M * (level - 400) + noise


def f_displacement(level, temperature, uplift, rotation, noise):
    """Pendulum displacement, mm (downstream positive)."""
    return (DIRECT * (level - 400) + DISP_PER_UPLIFT * (uplift - 20)
            + THERMAL * (temperature - 15) + ROT_TO_DISP * rotation + noise)


def f_joint(level, rotation, noise):
    """Opening of the upstream heel joint, mm (extensometer)."""
    return 0.5 + JOINT_PER_M * (level - 400) + ROT_TO_JOINT * rotation + noise


u = {k: rng.normal(0, s, n) for k, s in
     [("temp", 1.5), ("level", 1.2), ("uplift", 0.6), ("disp", 0.5), ("joint", 0.05)]}
rotation = rng.normal(0, 1.0, n)            # exogenous and NOT measured

temperature = f_temperature(season, u["temp"])
level = f_level(season, u["level"])
uplift = f_uplift(level, u["uplift"])
disp = f_displacement(level, temperature, uplift, rotation, u["disp"])
joint = f_joint(level, rotation, u["joint"])

obs = pd.DataFrame({"t_days": t_days, "season": season, "temperature": temperature,
                    "level": level, "uplift": uplift, "disp": disp, "joint": joint})
obs["sin_s"], obs["cos_s"] = np.sin(season), np.cos(season)
print(f"n = {n} weekly readings")
print(f"True total effect of +1 m:  {TRUE_TOTAL:.2f} mm")
print(f"True direct effect of +1 m: {TRUE_DIRECT:.2f} mm")

# %% [markdown]
# ### Checking the truths with `do()`
#
# As in module 02, an intervention replaces an equation. The **total** effect is
# `do(level = x)` with everything downstream left free. The **direct** effect is
# `do(level = x)` while the uplift is held at the value it would have had
# anyway, so only the path that bypasses the piezometer is active.

# %%
x_grid = np.arange(394.0, 406.5, 1.0)
tot_mean, dir_mean = [], []
for x in x_grid:
    lv = np.full(n, x)
    tot_mean.append(f_displacement(lv, temperature, f_uplift(lv, u["uplift"]), rotation,
                                   u["disp"]).mean())
    dir_mean.append(f_displacement(lv, temperature, uplift, rotation, u["disp"]).mean())
do_total = np.polyfit(x_grid, tot_mean, 1)[0]
do_direct = np.polyfit(x_grid, dir_mean, 1)[0]
print(f"do(): total {do_total:.3f} mm/m, direct {do_direct:.3f} mm/m")

# %% [markdown]
# ## 3. Five adjustment sets
#
# Same data, same outcome, same "treatment". Only the list of covariates changes.
# Each line below is a regression an engineer could plausibly run.


# %%
def ols_slope(y, X, name="level"):
    """OLS fit; returns the slope of `name` with its 95% CI."""
    fit = sm.OLS(y, sm.add_constant(X)).fit()
    lo, hi = fit.conf_int(0.05).loc[name]
    return {"slope": fit.params[name], "ci_low": lo, "ci_high": hi}


SETS = [
    ("none", ["level"], "total"),
    ("+ temperature", ["level", "temperature"], "total"),
    ("+ temperature + piezometer", ["level", "temperature", "uplift"], "direct"),
    ("+ temperature + extensometer", ["level", "temperature", "joint"], "total"),
    ("everything", ["level", "temperature", "sin_s", "cos_s", "uplift", "joint"], "direct"),
]
rows = []
for label, cols, target in SETS:
    r = ols_slope(obs.disp, obs[cols])
    truth = TRUE_TOTAL if target == "total" else TRUE_DIRECT
    rows.append({"adjustment set": label, **r, "target": target, "truth": truth,
                 "bias_%": 100 * (r["slope"] - truth) / truth})
table = pd.DataFrame(rows).set_index("adjustment set")
for label, r in table.iterrows():
    print(f"Set {label:<30} {r.slope:6.3f} mm/m [{r.ci_low:6.3f}, {r.ci_high:6.3f}]"
          f"   target {r.target} = {r.truth:.2f}   bias {r['bias_%']:+.0f}%")

# %% [markdown]
# One simulated decade is one sample: its estimates wobble around their targets
# (here "+ temperature" and "+ temperature + piezometer" both land a little low,
# their intervals just touching the truth).
# To separate **bias** from that wobble, re-simulate the same dam 300 times with
# fresh noise and look at where each estimator lands on average.


# %%
def simulate(rng):
    """One fresh decade of weekly readings from the same SCM."""
    e = {k: rng.normal(0, s, n) for k, s in
         [("temp", 1.5), ("level", 1.2), ("uplift", 0.6), ("disp", 0.5), ("joint", 0.05)]}
    rot = rng.normal(0, 1.0, n)
    tp = f_temperature(season, e["temp"])
    lv = f_level(season, e["level"])
    up = f_uplift(lv, e["uplift"])
    return pd.DataFrame({"temperature": tp, "level": lv, "uplift": up,
                         "disp": f_displacement(lv, tp, up, rot, e["disp"]),
                         "joint": f_joint(lv, rot, e["joint"]),
                         "sin_s": np.sin(season), "cos_s": np.cos(season)})


mc_rng = np.random.default_rng(SEED + 1)
mc = []
for _ in range(300):
    d = simulate(mc_rng)
    mc.append([sm.OLS(d.disp, sm.add_constant(d[cols])).fit().params["level"]
               for _, cols, _ in SETS])
mc = pd.DataFrame(mc, columns=table.index)
table["mc_mean"] = mc.mean()
table["mc_p2.5"], table["mc_p97.5"] = mc.quantile(0.025), mc.quantile(0.975)
for label, r in table.iterrows():
    print(f"MC  {label:<30} mean {r.mc_mean:6.3f} mm/m  95% of runs in "
          f"[{r['mc_p2.5']:6.3f}, {r['mc_p97.5']:6.3f}]   target {r.truth:.2f}")

# %% [markdown]
# Reading the table with the DAG in hand:
#
# * **none**: confounded by season, as in module 02. Far too high.
# * **+ temperature**: blocks the fork. The level's arrows into displacement
#   (direct and through uplift) are all left open, so this is the **total effect**.
# * **+ temperature + piezometer**: also blocks the chain through uplift. What is
#   left is the **direct effect**. Not wrong: it answers a different question
#   ("how much does the water push the wall *at fixed uplift*?"). If someone
#   wants to know how much the pendulum moves when the reservoir rises, the
#   answer is the total, and the piezometer must stay out.
# * **+ temperature + extensometer**: the joint opening is a collider. Holding it
#   fixed means comparing readings where the joint opened by the same amount;
#   among those, a high level implies the foundation rotated *less*, and less
#   rotation means less displacement. The regression attributes that to the
#   level. Biased low, even though "+ temperature" alone was fine.
# * **everything**: the mediator and the collider errors add up. The model
#   reports almost no effect of the water. Every extra sensor made it worse.

# %% [markdown]
# ### The collider in one picture: explaining away
#
# The foundation rotation and the reservoir level are unrelated in this dam
# (independent by construction). Remove the seasonal swing from both the level
# and the joint opening, then look only at the weeks when the extensometer shows
# the joint unusually wide open (top 20% of anomalies): the joint opened *because of*
# either high water or a rotation. If the water was high, the rotation did not
# need to be. Selecting on the collider creates a negative association out of
# nothing.

# %%
lvl_anom = obs.level - sm.OLS(obs.level, sm.add_constant(obs[["sin_s", "cos_s"]])).fit().fittedvalues
season_X = sm.add_constant(obs[["sin_s", "cos_s"]])
joint_anom = obs.joint - sm.OLS(obs.joint, season_X).fit().fittedvalues
wide = joint_anom >= joint_anom.quantile(0.80)
r_all = np.corrcoef(lvl_anom, rotation)[0, 1]
r_wide = np.corrcoef(lvl_anom[wide], rotation[wide])[0, 1]
print(f"corr(level anomaly, rotation): all weeks {r_all:+.2f}, joint wide open {r_wide:+.2f}")

# %% [markdown]
# ## 4. Figures

# %%
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
BLUE, ORANGE, GREEN, RED, GREY = "#2a78d6", "#eb6834", "#2f9e6e", "#c8364a", "#8a8984"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
})


def draw_dag(ax, nodes, edges, fontsize=11):
    """Draw a DAG with matplotlib only.

    nodes: {key: (x, y, label, colour, dashed)} in axes coordinates (0-1).
    edges: [(from, to, colour, rad)]; rad bends the arrow (0 = straight).
    """
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    boxes = {}
    for key, (x, y, label, col, dashed) in nodes.items():
        boxes[key] = ax.text(
            x, y, label, ha="center", va="center", fontsize=fontsize, color=INK, zorder=3,
            linespacing=1.15,
            bbox=dict(boxstyle="round,pad=0.45,rounding_size=0.6", facecolor=SURF,
                      edgecolor=col, lw=2.2, ls="--" if dashed else "-"))
    ax.figure.canvas.draw()   # size the boxes so arrows stop at their edges
    for a, b, col, rad in edges:
        ax.add_patch(FancyArrowPatch(
            nodes[a][:2], nodes[b][:2], arrowstyle="-|>", mutation_scale=18, lw=1.8,
            color=col, connectionstyle=f"arc3,rad={rad}", zorder=2,
            patchA=boxes[a].get_bbox_patch(), patchB=boxes[b].get_bbox_patch(),
            shrinkA=3, shrinkB=3))


FULL_NODES = {
    "season": (0.30, 0.90, "Season", ORANGE, False),
    "temp": (0.72, 0.90, "Temperature", INK2, False),
    "level": (0.10, 0.56, "Reservoir\nlevel", INK, False),
    "disp": (0.90, 0.56, "Displacement\n(pendulum)", INK, False),
    "uplift": (0.50, 0.36, "Uplift pressure\n(piezometer)", BLUE, False),
    "joint": (0.36, 0.08, "Joint opening\n(extensometer)", RED, False),
    "rot": (0.84, 0.10, "Foundation\nrotation\n(not measured)", GREY, True),
}
FULL_EDGES = [
    ("season", "temp", ORANGE, 0), ("season", "level", ORANGE, 0), ("temp", "disp", ORANGE, 0),
    ("level", "disp", INK, 0), ("level", "uplift", BLUE, 0), ("uplift", "disp", BLUE, 0),
    ("level", "joint", RED, 0), ("rot", "joint", RED, 0), ("rot", "disp", GREY, 0),
]


def draw_full_dag(ax):
    draw_dag(ax, FULL_NODES, FULL_EDGES)
    ax.set_title("The toy dam's DAG", loc="left", fontsize=13, color=INK)
    ax.text(0.0, -0.06, "orange: confounder   blue: mediator   red: collider   "
            "dashed: not measured", transform=ax.transAxes, fontsize=10, color=INK2)


def draw_three_structures(axes):
    specs = [
        ("Fork: confounder\nadjust for it",
         {"s": (0.30, 0.85, "Season", ORANGE, False),
          "t": (0.78, 0.85, "Temperature", INK2, False),
          "l": (0.15, 0.25, "Level", INK, False),
          "d": (0.85, 0.25, "Displacement", INK, False)},
         [("s", "t", ORANGE, 0), ("s", "l", ORANGE, 0), ("t", "d", ORANGE, 0),
          ("l", "d", INK, 0)]),
        ("Chain: mediator\nadjusting gives the direct effect",
         {"l": (0.15, 0.25, "Level", INK, False),
          "u": (0.5, 0.85, "Uplift\n(piezometer)", BLUE, False),
          "d": (0.85, 0.25, "Displacement", INK, False)},
         [("l", "u", BLUE, 0), ("u", "d", BLUE, 0), ("l", "d", INK, 0)]),
        ("Collider\nadjusting opens a false path",
         {"l": (0.15, 0.80, "Level", INK, False),
          "r": (0.85, 0.80, "Foundation\nrotation", GREY, True),
          "j": (0.5, 0.18, "Joint opening\n(extensometer)", RED, False)},
         [("l", "j", RED, 0), ("r", "j", RED, 0)]),
    ]
    for ax, (title, nodes, edges) in zip(axes, specs):
        draw_dag(ax, nodes, edges, fontsize=10.5)
        ax.set_title(title, fontsize=12, color=INK)


def draw_adjustment_sets(ax):
    labels = list(table.index)
    ys = np.arange(len(labels))[::-1]
    ax.axvline(TRUE_TOTAL, color=GREEN, lw=1.6, ls=":", zorder=1)
    ax.axvline(TRUE_DIRECT, color=BLUE, lw=1.6, ls=":", zorder=1)
    ax.axvline(0, color=GRID, lw=1.2, zorder=0)
    top = ys[0] + 0.55
    ax.text(TRUE_TOTAL, top, f"true total\n{TRUE_TOTAL:.2f}", color=GREEN, ha="center",
            va="bottom", fontsize=10.5, bbox=dict(facecolor=SURF, edgecolor="none", pad=1))
    ax.text(TRUE_DIRECT, top, f"true direct\n{TRUE_DIRECT:.2f}", color=BLUE, ha="center",
            va="bottom", fontsize=10.5, bbox=dict(facecolor=SURF, edgecolor="none", pad=1))
    for y, (label, r) in zip(ys, table.iterrows()):
        ok = abs(r.mc_mean - r.truth) < 0.1 * r.truth   # unbiased on average
        col = (GREEN if r.target == "total" else BLUE) if ok else RED
        ax.errorbar(r.slope, y, xerr=[[r.slope - r.ci_low], [r.ci_high - r.slope]], fmt="o",
                    color=col, ms=10, mec=SURF, mew=2, capsize=5, lw=2, zorder=3)
        ax.text(r.ci_high + 0.04, y, f"{r.slope:.2f}", va="center", color=col, fontsize=12,
                fontweight="bold", zorder=4, bbox=dict(facecolor=SURF, edgecolor="none", pad=1))
    ax.set_yticks(ys, labels)
    ax.set_ylim(-0.6, len(labels) + 0.2)
    ax.set_xlim(-0.15, max(table.ci_high.max(), 1.2) + 0.25)
    ax.set_xlabel("Estimated effect of +1 m of level (mm/m, 95% CI)\n"
                  "green: total effect   blue: direct effect   red: biased", fontsize=11)
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.set_title("Same data, five adjustment sets:\nmore sensors is not better",
                 loc="left", fontsize=13, color=INK)


def draw_collider_scatter(ax):
    ax.scatter(lvl_anom[~wide], rotation[~wide], s=14, color=GREY, alpha=0.45,
               edgecolors="none", label="all other weeks")
    ax.scatter(lvl_anom[wide], rotation[wide], s=20, color=RED, alpha=0.85, edgecolors="none",
               label=f"joint unusually wide open, top 20% (r = {r_wide:+.2f})")
    b = np.polyfit(lvl_anom[wide], rotation[wide], 1)
    xs = np.linspace(lvl_anom[wide].min(), lvl_anom[wide].max(), 20)
    ax.plot(xs, np.polyval(b, xs), color=RED, lw=2.2)
    ax.set_xlabel("Reservoir level anomaly (m, season removed)")
    ax.set_ylabel("Foundation rotation (not measured)")
    ax.grid(color=GRID, lw=0.8, zorder=0)
    ax.legend(loc="lower left", frameon=False, fontsize=10.5)
    ax.set_title(f"Independent causes (r = {r_all:+.2f}) become linked\nonce you select on the collider",
                 loc="left", fontsize=13, color=INK)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6.2), constrained_layout=True,
                               gridspec_kw={"width_ratios": [1.05, 1]})
draw_full_dag(ax1)
draw_adjustment_sets(ax2)
fig.savefig(FIG_DIR / "draw_the_dag.png", dpi=200)

f, a = plt.subplots(figsize=(7.4, 6.0), constrained_layout=True)
draw_full_dag(a)
f.savefig(FIG_DIR / "a_dag.png", dpi=200)
plt.close(f)

f, axs = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True)
draw_three_structures(axs)
f.savefig(FIG_DIR / "b_three_structures.png", dpi=200)
plt.close(f)

for name, fn, size in [("c_adjustment_sets.png", draw_adjustment_sets, (7.4, 5.6)),
                       ("d_collider_explaining_away.png", draw_collider_scatter, (7.2, 5.8))]:
    f, a = plt.subplots(figsize=size, constrained_layout=True)
    fn(a)
    f.savefig(FIG_DIR / name, dpi=200)
    plt.close(f)

plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
print("Saved figures to figures/")
