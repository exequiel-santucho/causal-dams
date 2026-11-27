# %% [markdown]
# # 07 - Causal discovery and its limits
#
# Modules 02-06 started from a causal graph (a DAG) drawn from **engineering
# knowledge**: the season drives level and temperature, the level pushes the
# wall, the temperature moves it, and so on. Every adjustment and every effect
# came from that drawing.
#
# **Causal discovery** tries to go the other way: learn the graph from the data.
# The tools are *conditional independences* and *time order*:
#
# * if two readings stop being related once you account for a third one, there
#   is probably no direct arrow between them (the third one explains the link);
# * a cause cannot come after its effect, so a reading from last week can point
#   to this week, never the reverse.
#
# The **PC algorithm** starts from a graph where everything is linked to
# everything and deletes each link that some set of other variables "explains
# away". **PCMCI+** adapts this to time series: candidate causes are past values
# (lags) and same-time values of every variable, it conditions on each
# variable's own past to handle autocorrelation, and it orients the
# same-time links it can.
#
# What the algorithm needs to be right:
#
# 1. **Causal sufficiency**: no hidden common cause of two measured variables.
# 2. **Faithfulness**: no independence in the data that the graph does not
#    imply (no exact cancellations, no near-deterministic links).
# 3. **Enough data** for the independence tests to have power.
# 4. **Correct lags**: the maximum lag covers the real delays.
# 5. **Stationarity**: the same causal mechanism over the whole record, no
#    trends or cycles that the variables share without causing each other.
#
# Below, a **simulated** dam where the true graph is known: first a clean case,
# then one broken assumption at a time. The last section only *reads* what the
# repository's real-data pipeline found with PCMCI+ on pendulums CB2 and CB3
# (`results/results.json`); no monitoring data is shipped or used here.

# %%
import json
import os
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch
from scipy import stats

SEED = 2026
N_SEEDS = 20          # records per scenario for the accuracy summary
TAU_MAX = 3           # weeks
PC_ALPHA = 0.01       # same significance as the real-data run
T0 = time.perf_counter()

try:
    HERE = Path(__file__).resolve().parent
except NameError:  # running inside the notebook
    HERE = Path.cwd()
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(exist_ok=True)

# tigramite (PCMCI+) is a dependency of the repository. If it is missing, or if
# CAUSAL_DAMS_NO_TIGRAMITE=1, a small PC-style search written in numpy is used.
try:
    if os.environ.get("CAUSAL_DAMS_NO_TIGRAMITE") == "1":
        raise ImportError
    from tigramite import data_processing as pp
    from tigramite.independence_tests.parcorr import ParCorr
    from tigramite.pcmci import PCMCI
    ENGINE = "PCMCI+ (tigramite, ParCorr)"
except ImportError:
    PCMCI = None
    ENGINE = "PC-style fallback (numpy partial correlations)"
print(f"Discovery engine: {ENGINE}")

# %% [markdown]
# ## 1. The simulated dam and its true graph
#
# Weekly readings of four instruments: temperature `T` (°C), reservoir level `h`
# (m), a piezometer `p` (m) and a pendulum displacement `d` (mm). The season
# drives `T` and `h` (cycles), and each instrument has its own memory
# (autocorrelation). The causal arrows between instruments are:
#
# ```
#   h(t)   -->  d(t)    water push, same week          0.80 mm/m
#   h(t-1) -->  p(t)    uplift follows the level with one week of delay
#   T(t-1) -->  d(t)    thermal movement, one week of delay   -0.30 mm/°C
# ```
#
# There is **no** arrow between `T` and `h`, and **no** arrow from the
# piezometer to the pendulum. Like the real pipeline, discovery runs on weekly
# **anomalies**: each series minus a fitted mean, two annual harmonics and a
# linear trend. The score below counts only links between different
# instruments (each one's own memory is not scored): a lagged link must have the
# right direction and lag; a same-week link counts as found if the two
# variables are joined, whatever the orientation.

# %%
NAMES = ["T", "h", "p", "d"]
TRUE_EDGES = {("h", "d", 0), ("h", "p", 1), ("T", "d", 1)}


def simulate(seed, weeks=520, hidden=0.0, rule=False):
    """One weekly record. hidden: strength of an unmeasured internal temperature U.
    rule: the level follows an operating rule set from last week's temperature."""
    rng = np.random.default_rng(seed)
    n = weeks + 60                                    # burn-in
    t = np.arange(n)
    s = 2 * np.pi * t / 52.18
    U = np.zeros(n)                                   # slow internal temperature anomaly (hidden)
    eU = rng.normal(0, 0.25, n)
    for k in range(1, n):
        U[k] = 0.97 * U[k - 1] + eU[k]
    T = 12 + 8 * np.sin(s - 1.9) + np.zeros(n)
    Ta = np.zeros(n)
    ha = np.zeros(n)
    h = np.zeros(n)
    p = np.zeros(n)
    d = np.zeros(n)
    eT, eh, ep, ed = (rng.normal(0, sd, n) for sd in (1.0, 0.5, 0.4, 0.6))
    for k in range(1, n):
        Ta[k] = 0.5 * Ta[k - 1] + eT[k]
        T[k] = 12 + 8 * np.sin(s[k] - 1.9) + Ta[k]
        if rule:  # rule curve: last week's temperature anomaly sets the level, little discretion
            ha[k] = 0.6 * Ta[k - 1] + 0.05 * rng.normal()
        else:
            ha[k] = 0.8 * ha[k - 1] + eh[k] - 0.6 * hidden * U[k]
        h[k] = 400 - 5 * np.sin(s[k] - 1.6) + ha[k]
        p[k] = 0.5 * p[k - 1] + 0.6 * (h[k - 1] - 400) + hidden * U[k] + ep[k]
        d[k] = (0.5 * d[k - 1] + 0.8 * (h[k] - 400) - 0.30 * (T[k - 1] - 12)
                + 0.002 * k + hidden * U[k] + ed[k])
    keep = slice(60, n)
    return np.c_[T[keep], h[keep], p[keep], d[keep]]


def anomalies(raw):
    """Remove mean, two annual harmonics and a linear trend from each column, as the real pipeline does."""
    t = np.arange(len(raw))
    s = 2 * np.pi * t / 52.18
    A = np.c_[np.ones_like(s), np.cos(s), np.sin(s), np.cos(2 * s), np.sin(2 * s), t / len(t)]
    beta = np.linalg.lstsq(A, raw, rcond=None)[0]
    return raw - A @ beta


# %% [markdown]
# ## 2. The discovery step
#
# PCMCI+ with partial-correlation tests (`ParCorr`), lags 0 to 3 weeks and
# `pc_alpha = 0.01`, the significance used on the real data. The fallback, used
# only without tigramite, is a plain PC-style search: for each instrument it
# starts with every lag of every variable as a candidate cause and removes a
# candidate when a partial correlation with the strongest remaining candidates
# is not significant.

# %%
def fisher_p(x, y, Z):
    if Z.shape[1]:
        Z1 = np.c_[np.ones(len(x)), Z]
        x = x - Z1 @ np.linalg.lstsq(Z1, x, rcond=None)[0]
        y = y - Z1 @ np.linalg.lstsq(Z1, y, rcond=None)[0]
    r = np.clip(np.corrcoef(x, y)[0, 1], -0.999999, 0.999999)
    z = np.sqrt(len(x) - Z.shape[1] - 3) * np.arctanh(abs(r))
    return 2 * stats.norm.sf(z), r


def pc_fallback(data, tau_max, alpha):
    n, m = data.shape
    lagged = {(i, tau): data[tau_max - tau:n - tau, i] for i in range(m) for tau in range(tau_max + 1)}
    parents = {}
    for j in range(m):
        y = lagged[(j, 0)]
        cand = {(i, tau): 1.0 for i in range(m) for tau in range(tau_max + 1) if (i, tau) != (j, 0)}
        size = 0
        while size < len(cand):
            for c in sorted(cand, key=cand.get, reverse=True):
                others = [o for o in sorted(cand, key=cand.get, reverse=True) if o != c][:size]
                Z = np.c_[[lagged[o] for o in others]].T if others else np.empty((len(y), 0))
                pval, r = fisher_p(lagged[c], y, Z)
                if pval > alpha:
                    del cand[c]
                else:
                    cand[c] = abs(r)
            size += 1
        parents[j] = set(cand)
    edges = set()
    for j in range(m):
        for i, tau in parents[j]:
            if i == j:
                continue
            if tau > 0:
                edges.add((NAMES[i], NAMES[j], tau))
            elif (j, 0) in parents[i]:          # same-week link must survive from both sides
                a, b = sorted([NAMES[i], NAMES[j]], key=NAMES.index)
                edges.add((a, b, 0))
    return edges


def discover(data):
    """Set of cross-variable links (source, target, lag); same-week links as (a, b, 0) in NAMES order."""
    if PCMCI is None:
        return pc_fallback(data, TAU_MAX, PC_ALPHA)
    frame = pp.DataFrame(data, var_names=NAMES)
    out = PCMCI(dataframe=frame, cond_ind_test=ParCorr(significance="analytic"), verbosity=0).run_pcmciplus(
        tau_min=0, tau_max=TAU_MAX, pc_alpha=PC_ALPHA)
    graph = out["graph"]
    edges = set()
    for i in range(len(NAMES)):
        for j in range(len(NAMES)):
            if i == j:
                continue
            for tau in range(TAU_MAX + 1):
                if graph[i, j, tau] == "":
                    continue
                if tau > 0:
                    edges.add((NAMES[i], NAMES[j], tau))
                elif i < j:
                    edges.add((NAMES[i], NAMES[j], 0))
    return edges


def canon(edges):
    """Same-week links ignore orientation."""
    out = set()
    for a, b, tau in edges:
        if tau == 0:
            a, b = sorted([a, b], key=NAMES.index)
        out.add((a, b, tau))
    return out


def score(found, truth):
    found, truth = canon(found), canon(truth)
    hit = len(found & truth)
    precision = hit / len(found) if found else 1.0
    return precision, hit / len(truth)


# %% [markdown]
# ## 3. Five scenarios: a clean one, then one broken assumption at a time
#
# | Scenario | What changes | Broken assumption |
# |---|---|---|
# | Clean | 10 years of weekly anomalies | none |
# | Hidden common cause | an unmeasured, slow internal-temperature anomaly `U` raises `p` and `d` and lowers `h` | causal sufficiency |
# | Seasonality left in | the same data, but discovery runs on the raw series (cycles and drift not removed) | stationarity (the season is a shared driver) |
# | Short record | 1.5 years (78 weeks) of clean anomalies | enough data |
# | Rigid operating rule | the level is set almost deterministically from last week's temperature (true link `T(t-1) -> h(t)` added) | faithfulness |
#
# Each scenario is run on the same 20 seeds and scored against its own true graph.

# %%
SCENARIOS = {
    "Clean": dict(make=lambda sd: anomalies(simulate(sd)), truth=TRUE_EDGES),
    "Hidden common cause": dict(make=lambda sd: anomalies(simulate(sd, hidden=1.0)), truth=TRUE_EDGES),
    "Seasonality left in": dict(make=lambda sd: simulate(sd), truth=TRUE_EDGES),
    "Short record": dict(make=lambda sd: anomalies(simulate(sd, weeks=78)), truth=TRUE_EDGES),
    "Rigid operating rule": dict(make=lambda sd: anomalies(simulate(sd, rule=True)),
                                 truth=TRUE_EDGES | {("T", "h", 1)}),
}
seeds = [SEED + k for k in range(N_SEEDS)]
results = {}
example = {}
for name, sc in SCENARIOS.items():
    rows = []
    for sd in seeds:
        found = discover(sc["make"](sd))
        rows.append((*score(found, sc["truth"]), found, sd))
    results[name] = rows
    # the record shown in the figure: the one closest to the scenario's mean precision and recall
    mp, mr = np.mean([r[0] for r in rows]), np.mean([r[1] for r in rows])
    example[name] = min(rows, key=lambda r: abs(r[0] - mp) + abs(r[1] - mr))

print(f"Edge accuracy over {N_SEEDS} seeds (cross-variable links; lags 0-{TAU_MAX} weeks; alpha {PC_ALPHA}):")
print(f"{'Scenario':<22} {'precision':>9} {'recall':>7} {'exact graph':>12} {'wrong links/record':>19}")
summary = {}
for name, rows in results.items():
    prec = np.array([r[0] for r in rows])
    rec = np.array([r[1] for r in rows])
    truth = canon(SCENARIOS[name]["truth"])
    exact = np.mean([canon(r[2]) == truth for r in rows])
    wrong = np.mean([len(canon(r[2]) - truth) for r in rows])
    summary[name] = dict(precision=prec.mean(), recall=rec.mean(), exact=exact, wrong=wrong,
                         prec_sd=prec.std(), rec_sd=rec.std())
    print(f"{name:<22} {prec.mean():9.2f} {rec.mean():7.2f} {100 * exact:11.0f}% {wrong:19.1f}")


def fmt(edges):
    return ", ".join(f"{a}(t-{tau})->{b}" if tau else f"{a}--{b}" for a, b, tau in
                     sorted(canon(edges), key=lambda e: (e[2], NAMES.index(e[0]), NAMES.index(e[1]))))


print(f"\nTrue links: {fmt(TRUE_EDGES)}")
print("Recovered on a typical record (the seed closest to the scenario's mean accuracy):")
for name, (_, _, found, sd) in example.items():
    truth = canon(SCENARIOS[name]["truth"])
    extra = canon(found) - truth
    miss = truth - canon(found)
    print(f"  {name:<22} seed {sd}  wrong: [{fmt(extra)}]  missed: [{fmt(miss)}]")

print(f"\nHow often each link is found ({N_SEEDS} records; true links, then wrong links found in >= 20%):")
for name, rows in results.items():
    truth = canon(SCENARIOS[name]["truth"])
    counts = {}
    for r in rows:
        for e in canon(r[2]):
            counts[e] = counts.get(e, 0) + 1
    true_part = ", ".join(f"{fmt({e})} {100 * counts.get(e, 0) / N_SEEDS:.0f}%" for e in sorted(truth, key=str))
    wrong_part = ", ".join(f"{fmt({e})} {100 * c / N_SEEDS:.0f}%" for e, c in
                           sorted(counts.items(), key=lambda kv: -kv[1]) if e not in truth and c >= 0.2 * N_SEEDS)
    print(f"  {name:<22} true: {true_part} | wrong: {wrong_part or 'none'}")

# %% [markdown]
# **Reading.** In the clean case the three true links come back in every
# record, and 18 of 20 records give exactly the true graph. Each broken
# assumption damages the graph in its own way:
#
# * a **hidden common cause** adds links between the instruments it touches:
#   a same-week level-piezometer link in every record, a piezometer-pendulum
#   link in 70% of them, extra lags of the level on the piezometer. Recall stays
#   high, so the graph looks *richer*, not weaker, and nothing in the output says
#   which links are spurious;
# * **seasonality left in** turns the season, which drives both temperature and
#   level, into a temperature-level link (70% of records), and the drift and
#   cycles add a lagged level-pendulum link;
# * a **short record** (78 weeks) loses the weaker thermal link a third of the
#   time and gains a few wrong ones: an absent arrow then means "not detected",
#   not "not there";
# * a **rigid operating rule** makes the level almost a copy of last week's
#   temperature, so the tests cannot tell which of the two moves the pendulum:
#   the arrow we care most about, `h -> d`, is found in only 20% of records.
#   Nothing is wrong in what is found; what is missing is the problem.

# %% [markdown]
# ## 4. Figures: true graph vs recovered graphs, and edge accuracy

# %%
POS = {"T": (0.0, 1.0), "h": (0.0, 0.0), "p": (1.0, 0.0), "d": (1.0, 1.0)}
LABEL = {"T": "T\ntemp.", "h": "h\nlevel", "p": "p\npiezo.", "d": "d\npend."}
BLUE, RED, GREY = "#1f5fa8", "#c0392b", "#9a9a9a"


def draw_graph(ax, edges, truth, title):
    edges, truth = canon(edges), canon(truth)
    groups = {}
    for a, b, tau in edges | truth:
        key = (a, b) if tau else tuple(sorted([a, b], key=NAMES.index))
        groups.setdefault(key, []).append((a, b, tau))
    for (a, b), items in groups.items():
        for k, (_, _, tau) in enumerate(sorted(items, key=lambda e: e[2])):
            e = (a, b, tau) if tau else tuple(sorted([a, b], key=NAMES.index)) + (0,)
            status = "ok" if e in edges and e in truth else ("wrong" if e in edges else "missed")
            color = {"ok": BLUE, "wrong": RED, "missed": GREY}[status]
            rad = 0.18 * (k - (len(items) - 1) / 2) + (0.12 if (b, a) in groups and tau else 0)
            arrow = FancyArrowPatch(POS[a], POS[b], connectionstyle=f"arc3,rad={rad}",
                                    arrowstyle="-|>" if tau else "-", mutation_scale=16,
                                    lw=2.4 if status != "missed" else 1.6, color=color,
                                    ls="--" if status == "missed" else "-", shrinkA=26, shrinkB=26, zorder=1)
            ax.add_patch(arrow)
            (x0, y0), (x1, y1) = POS[a], POS[b]
            mx, my = (x0 + x1) / 2, (y0 + y1) / 2
            nx, ny = -(y1 - y0), (x1 - x0)
            norm = np.hypot(nx, ny)
            ax.text(mx - rad * nx / norm * 0.55 * norm, my - rad * ny / norm * 0.55 * norm,
                    f"lag {tau}" if tau else "same wk", fontsize=8, color=color, ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=3)
    for v, (x, y) in POS.items():
        ax.scatter([x], [y], s=1900, color="#f4f1ea", edgecolor="black", zorder=2)
        ax.text(x, y, LABEL[v], ha="center", va="center", fontsize=9, zorder=4)
    ax.set_xlim(-0.35, 1.35)
    ax.set_ylim(-0.35, 1.35)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=11)


fig, axes = plt.subplots(2, 3, figsize=(14, 9.6))
draw_graph(axes[0, 0], TRUE_EDGES, TRUE_EDGES, "True graph\n(rule scenario adds T(t-1) -> h)")
for ax, (name, (_, _, found, sd)) in zip(axes.flat[1:], example.items()):
    s = summary[name]
    draw_graph(ax, found, SCENARIOS[name]["truth"],
               f"{name} (seed {sd})\n{N_SEEDS}-seed mean: precision {s['precision']:.2f}, recall {s['recall']:.2f}")
handles = [plt.Line2D([], [], color=BLUE, lw=2.4, label="true link, found"),
           plt.Line2D([], [], color=RED, lw=2.4, label="wrong link"),
           plt.Line2D([], [], color=GREY, lw=1.6, ls="--", label="true link, missed")]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=11)
fig.suptitle(f"Causal discovery on a simulated dam: true graph and a typical recovered graph per scenario "
             f"({ENGINE.split(' (')[0]})",
             fontsize=14)
fig.tight_layout(rect=(0, 0.04, 1, 0.97))
fig.savefig(FIG_DIR / "graphs_true_vs_recovered.png", dpi=150)

fig2, ax = plt.subplots(figsize=(9, 5))
names = list(summary)
x = np.arange(len(names))
for off, key, color, label in [(-0.18, "precision", BLUE, "precision (found links that are true)"),
                               (0.18, "recall", "#e08e2b", "recall (true links that are found)")]:
    vals = [summary[n][key] for n in names]
    sds = [summary[n][key[:4] + "_sd" if key == "precision" else "rec_sd"] for n in names]
    bars = ax.bar(x + off, vals, width=0.36, color=color, label=label, yerr=sds, capsize=3,
                  error_kw=dict(lw=1, ecolor="#555555"))
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, 0.03, f"{v:.2f}", ha="center", va="bottom",
                fontsize=9, color="white", fontweight="bold")
ax.set_xticks(x, [n.replace(" ", "\n", 1) for n in names])
ax.set_ylim(0, 1.15)
ax.set_ylabel(f"mean over {N_SEEDS} seeds (bars: ±1 sd)")
ax.set_title("Edge accuracy against the true graph, by scenario")
ax.legend(loc="upper right", fontsize=9, frameon=False)
fig2.tight_layout()
fig2.savefig(FIG_DIR / "edge_accuracy.png", dpi=150)
plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
for name in ["graphs_true_vs_recovered.png", "edge_accuracy.png"]:
    print(f"Saved figures/{name}")

# %% [markdown]
# ## 5. What PCMCI+ found on real data (read, not recomputed)
#
# The repository's real-data pipeline (`src/causal_dams/analysis.py`, function
# `discovery`) ran PCMCI+ on pendulums CB2 and CB3 of the ICOLD 2022 Theme A
# benchmark dam: weekly means of level `h`, air temperature `T` and the pendulum
# from 2000, anomalies after removing a mean, two annual harmonics and a linear
# trend, missing weeks flagged, `ParCorr`, lags 0 to 6 weeks, `pc_alpha = 0.01`.
# That specification comes from the pilot and is registered as exploratory in
# `docs/decisiones.md`. This cell only reads the stored links, if the file is
# there.

# %%
RESULTS = HERE.parents[1] / "results" / "results.json"
if RESULTS.exists():
    real = json.loads(RESULTS.read_text(encoding="utf-8"))["discovery"]
    for sensor in ["cb2", "cb3"]:
        r = real[sensor]
        print(f"{sensor.upper()}: {r['valid_weeks']} valid pendulum weeks of {r['weeks']}")
        for link in r["links"]:
            if link["source"] == link["target"]:
                continue
            src, tgt, typ = link["source"], link["target"], link["type"]
            if typ == "<--":
                src, tgt, typ = tgt, src, "-->"
            when = f"(t-{link['lag']})" if link["lag"] else "(t)"
            print(f"     {src}{when} {typ} {tgt}(t)   r = {link['r']:.2f}")
else:
    print("results/results.json not found: run from the repository to see the real-data links.")

# %%
print(f"Runtime: {time.perf_counter() - T0:.0f} s")
