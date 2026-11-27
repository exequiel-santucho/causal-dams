# %% [markdown]
# # 08 - Takeaways: a causal workflow for monitoring data
#
# Modules 01-07 each isolated one idea. This module puts them back together as
# **one reusable workflow**, written as small functions you can copy and adapt
# to your own instrument:
#
# 1. **State the question.** "+1 m" today with the recent history unchanged, or
#    +1 m sustained for weeks? (module 05)
# 2. **Write the DAG as code** and derive the adjustment set from it, instead of
#    choosing regressors by habit. (modules 02, 03, 07)
# 3. **Fit the HST-style model** with exactly that set. (modules 01, 04)
# 4. **Compute the average effect of +1 m** (AME) by g-computation, with a
#    year-block bootstrap CI. (module 04)
# 5. **Try to break it**: negative control with the future level, placebo levels
#    from other years, early vs late halves. (module 06)
# 6. **Write a short report**: the number, the assumptions it rests on, and its
#    limits.
#
# The script is self-contained on purpose (numpy, pandas, scipy, matplotlib; no
# causal-inference library): it re-implements, compactly, the pieces of modules
# 03-06 so that this one file can be copied next to your own data. Everything
# marked **ADAPT** is what changes for a real instrument; the rest is generic.
#
# Here it runs on a **simulated** toy dam with a fixed seed, so every number
# can be checked against the truth.

# %%
import itertools
import time
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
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
# ## 0. The data (ADAPT: load your own instrument here)
#
# The workflow needs one table indexed by date, with one row per reading of the
# instrument and one column per DAG node you measured. Season and elapsed time
# are computed from the date, so they need no column.
#
# The toy dam below has the causal story of the whole series, daily, 12 years,
# one pendulum reading a week:
#
# * season drives the reservoir level and the (unmeasured) concrete temperature;
# * the level has memory: the mean level of the previous 30 days (`level_past`)
#   pushes today's level, because the reservoir is operated slowly;
# * a **piezometer** (`uplift`, m of head) responds a little to today's level
#   and mostly to the last 30 days (seepage is slow);
# * the pendulum moves with today's level (elastic push), with uplift, with the
#   concrete temperature, and drifts with time;
# * a **joint meter** (`joint`) opens with both the level and the pendulum.
#
# | Equation (plus noise) | Meaning |
# |---|---|
# | `uplift = 0.20 (h - 400) + 0.80 (h30 - 400)` | head in the foundation, mostly from the last 30 days |
# | `pendulum = 0.30 (h - 400) + 0.50 uplift - 0.30 (T_concrete - 15) + 0.15 years` | elastic push, uplift, thermal movement, drift |
# | `joint = 0.5 (h - 400) + 0.8 pendulum` | a sensor that both causes open: a collider |
#
# So the two questions have exact answers on the toy dam:
#
# * **instant** (+1 m today, last 30 days as they were): `0.30 + 0.50 · 0.20 = 0.40` mm/m;
# * **sustained** (+1 m kept for 30 days or more): `0.30 + 0.50 · 1.00 = 0.80` mm/m.

# %%
N_YEARS = 12
START = pd.Timestamp("2000-01-01")
END = pd.Timestamp(START.year + N_YEARS - 1, 12, 31)
LEAD = 60                # days ahead for the negative control
WINDOW = 30              # days in the "recent history" of the level
TRUTH = {"instant": 0.30 + 0.50 * 0.20, "sustained": 0.30 + 0.50 * 1.00}   # toy dam only


def ema(x, tau=WINDOW):
    a = 1 / tau
    return lfilter([a], [1, a - 1], x, zi=[(1 - a) * x[0]])[0]


def simulate_toy_dam(seed=SEED):
    """Daily record of the toy dam, and one pendulum reading a week. Replace with your loader."""
    rng = np.random.default_rng(seed)
    days = pd.date_range(START - pd.Timedelta(days=400), END + pd.Timedelta(days=LEAD), freq="D")
    n = days.size
    s = 2 * np.pi * days.day_of_year.values / 365.25
    concrete = ema(15 + 10 * np.sin(s - 1.9) + rng.normal(0, 2.0, n))
    wander = lfilter([1.0], [1.0, -0.97], rng.normal(0, 0.35, n))
    level = 400 - 5 * np.sin(s - 1.6) + wander
    daily = pd.DataFrame({"level": level}, index=days)
    daily["level_past"] = daily["level"].shift(1).rolling(WINDOW).mean()
    years = (days - START).days.values / 365.25
    daily["uplift"] = (0.20 * (daily["level"] - 400) + 0.80 * (daily["level_past"] - 400)
                       + rng.normal(0, 0.1, n))
    daily["pendulum"] = (0.30 * (daily["level"] - 400) + 0.50 * daily["uplift"]
                         - 0.30 * (concrete - 15) + 0.15 * years + rng.normal(0, 0.4, n))
    daily["joint"] = 0.5 * (daily["level"] - 400) + 0.8 * daily["pendulum"] + rng.normal(0, 0.3, n)
    daily["level_lead"] = daily["level"].shift(-LEAD)          # for the negative control only
    return daily, daily.loc[START:END].iloc[::7].copy()


daily, dam = simulate_toy_dam()
print(f"n = {len(dam)} weekly readings over {N_YEARS} years; columns: {', '.join(dam.columns)}")

# %% [markdown]
# ## 1. State the question (ADAPT)
#
# On a time series "+1 m" is a path of the level, not a value. Write down which
# path you mean before fitting anything. A question names the **treatment**
# nodes that are set by the intervention, the **outcome**, and a plain-language
# sentence for the report.

# %%
@dataclass
class Question:
    name: str
    treatment: tuple          # DAG nodes shifted by +1 (unit of the level) under the intervention
    outcome: str
    sentence: str
    unit: str = "mm/m"


QUESTIONS = [
    Question("instant", ("level",), "pendulum",
             "How much does the pendulum move if today's level is 1 m higher, "
             "with the last 30 days as they were?"),
    Question("sustained", ("level", "level_past"), "pendulum",
             "How much does the pendulum move once the level has been 1 m higher for 30 days or more?"),
]
for q in QUESTIONS:
    print(f"[{q.name}] {q.sentence}\n    treatment = {list(q.treatment)}, outcome = {q.outcome}")

# %% [markdown]
# ## 2. Write the DAG as code and derive the adjustment set (ADAPT the edges)
#
# The DAG is an edge list: one line per arrow you are willing to defend with
# engineering judgement. Nodes you did not measure go in the graph anyway (here,
# the concrete temperature): leaving them out would hide the paths that need
# blocking.
#
# The adjustment set is then **derived**, not chosen. A set `Z` is valid for the
# effect of `X` on `Y` (the *back-door criterion*) when
#
# * no variable in `Z` is a descendant of `X` (no mediators, no colliders made
#   by the treatment), and
# * `Z` blocks every path from `X` to `Y` that starts with an arrow *into* `X`.
#
# The check below uses the classic d-separation test (keep the ancestors of the
# variables involved, marry co-parents, drop directions, delete `Z`, look for a
# path) and tries every subset of measured variables, smallest first. Measured
# variables that only cause the outcome (here, elapsed time) are added as
# **precision** terms: they are safe and shrink the noise.

# %%
DAG = [                                   # ADAPT: one arrow per line
    ("season", "level_past"), ("season", "level"), ("season", "concrete_temp"),
    ("level_past", "level"), ("level_past", "uplift"), ("level", "uplift"),
    ("level", "pendulum"), ("uplift", "pendulum"), ("concrete_temp", "pendulum"),
    ("time", "pendulum"),
    ("level", "joint"), ("pendulum", "joint"),
]
OBSERVED = {"season", "time", "level_past", "level", "uplift", "pendulum", "joint"}   # ADAPT


def parents(edges, node):
    return {a for a, b in edges if b == node}


def descendants(edges, nodes):
    out, stack = set(), list(nodes)
    while stack:
        for a, b in edges:
            if a == stack[-1] and b not in out:
                out.add(b)
                stack.append(b)
                break
        else:
            stack.pop()
    return out


def ancestors(edges, nodes):
    return descendants([(b, a) for a, b in edges], nodes) | set(nodes)


def d_separated(edges, xs, ys, zs):
    """True if every path between xs and ys is blocked by zs (moralised ancestral graph)."""
    keep = ancestors(edges, set(xs) | set(ys) | set(zs))
    sub = [(a, b) for a, b in edges if a in keep and b in keep]
    links = {frozenset(e) for e in sub}
    for child in keep:                    # marry the parents of each child
        links |= {frozenset(p) for p in itertools.combinations(sorted(parents(sub, child)), 2)}
    reach, stack = set(xs), list(xs)
    while stack:
        node = stack.pop()
        for link in links:
            if node in link:
                (other,) = link - {node}
                if other not in reach and other not in zs:
                    reach.add(other)
                    stack.append(other)
    return not (reach & set(ys))


def backdoor_ok(edges, treatment, outcome, z):
    """Back-door criterion for a (possibly joint) treatment."""
    if set(z) & descendants(edges, treatment):
        return False
    cut = [(a, b) for a, b in edges if a not in treatment]   # remove arrows out of the treatment
    return d_separated(cut, set(treatment), {outcome}, set(z))


def adjustment_sets(edges, q, observed):
    """All smallest valid adjustment sets among measured non-descendants of the treatment."""
    pool = sorted(observed - set(q.treatment) - {q.outcome} - descendants(edges, q.treatment))
    for size in range(len(pool) + 1):
        found = [set(z) for z in itertools.combinations(pool, size)
                 if backdoor_ok(edges, q.treatment, q.outcome, z)]
        if found:
            return found
    return []


def precision_terms(edges, q, observed, z):
    """Measured parents of the outcome that are not in the treatment, not in z, and not caused by it."""
    return sorted((parents(edges, q.outcome) & observed) - set(q.treatment) - set(z)
                  - descendants(edges, q.treatment)
                  - {v for v in observed if not d_separated(edges, {v}, set(q.treatment), set())})


PLAN = {}
for q in QUESTIONS:
    sets = adjustment_sets(DAG, q, OBSERVED)
    z = sorted(sets[0])
    PLAN[q.name] = {"adjust": z, "precision": precision_terms(DAG, q, OBSERVED, z)}
    print(f"[{q.name}] valid smallest adjustment sets: {[sorted(s) for s in sets]}")
    print(f"    model terms: treatment {list(q.treatment)} + adjust {z} + precision {PLAN[q.name]['precision']}")
    for bad in ["uplift", "joint"]:
        verdict = "valid" if backdoor_ok(DAG, q.treatment, q.outcome, set(z) | {bad}) else "NOT valid"
        print(f"    adding the {bad} sensor: {verdict}")

# %% [markdown]
# Read that output as module 03 would. The piezometer is caused by the level
# (a **mediator**) and the joint meter by both level and pendulum (a
# **collider**): adding either to the regression changes the question or breaks
# it. For the instant question, the recent history of the level is a
# **confounder** (it moves today's level and, through uplift, the pendulum), so
# it must be in the model; for the sustained question it is part of the
# treatment. Both questions end up with the same regressors, but they will be
# read through two different g-computations.

# %% [markdown]
# ## 3. Fit the HST-style model with that set
#
# Each DAG node becomes design columns, as in the real-data pipeline of the
# repository: the current level as a 4th-degree polynomial of the normalised
# level; season as two pairs of harmonics; time as `t` and `log t`; any other
# measured node as a linear term (ADAPT `COLUMNS` if a node needs another shape).

# %%
def season_cols(frame):
    s = 2 * np.pi * frame.index.day_of_year.values / 365.25
    return [np.cos(s), np.sin(s), np.cos(2 * s), np.sin(2 * s)]


def time_cols(frame):
    t = (frame.index - START).days.values / 365.25 + 1
    return [t, np.log(t)]


COLUMNS = {                               # ADAPT: how each node enters the model
    "season": lambda f, sc: season_cols(f),
    "time": lambda f, sc: time_cols(f),
    "level": lambda f, sc: [((f["level"].to_numpy() - sc[0]) / sc[1]) ** k for k in range(1, 5)],
}


def design(frame, terms, scale):
    cols = [np.ones(len(frame))]
    for term in terms:
        make = COLUMNS.get(term, lambda f, sc, term=term: [f[term].to_numpy(dtype=float)])
        cols += make(frame, scale)
    return np.column_stack(cols)


class Model:
    """HST-style least squares on `terms`, with g-computation of a +1 shift of the treatment."""

    def __init__(self, frame, q, terms, extra=()):
        self.terms = list(dict.fromkeys([*q.treatment, *terms, *extra]))
        scale = (frame["level"].min(), frame["level"].max() - frame["level"].min())
        shifted = frame.copy()
        shifted[list(q.treatment)] += 1.0                          # do(treatment + 1)
        self.X = design(frame, self.terms, scale)
        self.X1 = design(shifted, self.terms, scale)
        self.y = frame[q.outcome].to_numpy(dtype=float)
        self.years = frame.index.year.to_numpy()

    def beta(self, rows=slice(None)):
        return np.linalg.lstsq(self.X[rows], self.y[rows], rcond=None)[0]

    def r2(self):
        resid = self.y - self.X @ self.beta()
        return 1 - resid.var() / self.y.var()


models = {q.name: Model(dam, q, PLAN[q.name]["adjust"] + PLAN[q.name]["precision"]) for q in QUESTIONS}
for name, m in models.items():
    print(f"[{name}] terms {m.terms}: {m.X.shape[1]} columns, R² = {m.r2():.3f}")

# %% [markdown]
# ## 4. The average effect of +1 m, with a year-block bootstrap
#
# The AME is the average, over every observed reading, of the predicted change
# when the treatment is shifted by +1 m and everything else is left as observed
# (g-computation, module 04). Its uncertainty comes from resampling **whole
# calendar years** with replacement, which keeps the autocorrelation inside a
# year intact.

# %%
N_BOOT = 400


def year_draws(years, n_boot=N_BOOT, seed=7):
    rng = np.random.default_rng(seed)
    labels = np.unique(years)
    groups = {y: np.flatnonzero(years == y) for y in labels}
    return [np.concatenate([groups[y] for y in rng.choice(labels, labels.size)]) for _ in range(n_boot)]


def ame(model, rows=slice(None)):
    return float(np.mean((model.X1[rows] - model.X[rows]) @ model.beta(rows)))


def coefficient(model, rows=slice(None)):
    return float(model.beta(rows)[-1])        # last column: the extra term, if any


def with_ci(model, stat=ame):
    reps = [stat(model, r) for r in year_draws(model.years)]
    low, high = np.percentile(reps, [2.5, 97.5])
    return {"est": stat(model), "low": float(low), "high": float(high)}


def fmt(r, unit="mm/m"):
    return f"{r['est']:.2f} {unit} [{r['low']:.2f}, {r['high']:.2f}]"


estimates = {name: with_ci(m) for name, m in models.items()}
for q in QUESTIONS:
    print(f"[{q.name}] AME of +1 m: {fmt(estimates[q.name])}   (toy-dam truth {TRUTH[q.name]:.2f})")

everything = Model(dam, QUESTIONS[0], ["season", "time", "level_past", "uplift", "joint"])
print(f"For contrast, instant AME with every sensor in the model: {fmt(with_ci(everything))}")

# %% [markdown]
# ## 5. Try to break it
#
# Three refutations from module 06, each with an answer known in advance *if the
# model and the DAG are right*:
#
# * **negative control**: add the level `LEAD` days ahead; it cannot push the
#   wall today, so its coefficient must be about 0;
# * **placebo**: replace the treatment columns by the values of the same
#   calendar date in another year (every circular shift of whole years); the
#   fake level did not act on this year's wall, so its AME should be about 0;
# * **early vs late**: the effect on the first and the second half of the record
#   should agree.
#
# Passing all three is survival, not proof (module 06): none of them can rule
# out a slow cause you did not measure.

# %%
def same_date_other_year(frame, source, columns, shift):
    """Values of `columns` from `source` on the same calendar date, `shift` years later (circular)."""
    years = np.arange(START.year, START.year + N_YEARS)
    out = frame.copy()
    target = [pd.Timestamp(years[(d.year - years[0] + shift) % N_YEARS], d.month,
                           28 if (d.month, d.day) == (2, 29) else d.day) for d in frame.index]
    out[list(columns)] = source.loc[target, list(columns)].to_numpy()
    return out


def refute(frame, source, q, terms):
    nc = with_ci(Model(frame, q, terms, extra=["level_lead"]), coefficient)
    placebos = [with_ci(Model(same_date_other_year(frame, source, q.treatment, s), q, terms))
                for s in range(1, N_YEARS)]
    half = START.year + N_YEARS // 2
    early = with_ci(Model(frame[frame.index.year < half], q, terms))
    late = with_ci(Model(frame[frame.index.year >= half], q, terms))
    return {
        "negative_control": nc,
        "nc_pass": nc["low"] <= 0 <= nc["high"],
        "placebos": placebos,
        "placebo_pass": sum(p["low"] <= 0 <= p["high"] for p in placebos),
        "early": early, "late": late,
        "halves_pass": early["low"] <= late["high"] and late["low"] <= early["high"],
    }


refutations = {}
for q in QUESTIONS:
    r = refute(dam, daily, q, PLAN[q.name]["adjust"] + PLAN[q.name]["precision"])
    refutations[q.name] = r
    print(f"[{q.name}]")
    print(f"    negative control, level {LEAD} d ahead: {fmt(r['negative_control'])}  "
          f"-> {'pass' if r['nc_pass'] else 'FAIL'}")
    print(f"    placebo, same date other year: {r['placebo_pass']} of {len(r['placebos'])} CIs contain 0; "
          f"largest |AME| {max(abs(p['est']) for p in r['placebos']):.2f} mm/m")
    print(f"    early half {fmt(r['early'])} vs late half {fmt(r['late'])}  "
          f"-> {'overlap' if r['halves_pass'] else 'NO overlap'}")

# %% [markdown]
# ## 6. The short report
#
# The report is the deliverable: the number with its unit and interval, the
# question it answers, the assumptions it rests on, how it survived the
# refutations, and what it cannot tell you. The assumptions are generated from
# the DAG, so changing the graph changes the report.

# %%
def report(q, plan, est, ref, edges, observed, truth=None):
    hidden = sorted({n for e in edges for n in e} - observed)
    lines = [
        f"QUESTION   {q.sentence}",
        f"ESTIMATE   {fmt(est, q.unit)}  (AME by g-computation, 95% year-block bootstrap, {N_BOOT} draws)",
        f"MODEL      {q.outcome} ~ {' + '.join(q.treatment)} | adjust {', '.join(plan['adjust']) or 'nothing'}"
        f" | precision {', '.join(plan['precision']) or 'none'}",
        "ASSUMES    the DAG above is complete: no other common cause of level and "
        f"{q.outcome}; unmeasured nodes ({', '.join(hidden) or 'none'}) act only through the paths drawn",
        "           season harmonics capture what the season does; the effect is the same in every year",
        "           the +1 m shifts stay inside the range of levels actually observed",
        f"REFUTED?   negative control {'passed' if ref['nc_pass'] else 'FAILED'}, "
        f"placebos {ref['placebo_pass']}/{len(ref['placebos'])} contain 0, "
        f"halves {'agree' if ref['halves_pass'] else 'DISAGREE'}",
        "LIMITS     survival is not proof: a slow cause you did not measure can bias the estimate and keep the CI tight",
        "           one instrument, one dam, one range of operation; it does not transfer to another structure",
    ]
    if truth is not None:
        lines.append(f"CHECK      toy dam only: true effect {truth:.2f} {q.unit}")
    return "\n".join(lines)


for q in QUESTIONS:
    print(f"===== {q.name} effect of +1 m =====")
    print(report(q, PLAN[q.name], estimates[q.name], refutations[q.name], DAG, OBSERVED, TRUTH[q.name]))
    print()

# %% [markdown]
# ## 7. The workflow on one page
#
# A flow diagram of the six steps, each with the module of the series that
# explains it. Refutations that fail send you back to the DAG, and causal
# discovery (module 07) can question the DAG, not write it.

# %%
INK, BLUE, RED, GREY, PALE = "#1a202c", "#2b6cb0", "#c53030", "#718096", "#ebf4ff"
STEPS = [
    ("1  Question", "instant or sustained\n+1 m?", "module 05"),
    ("2  DAG as code", "derive the\nadjustment set", "modules 02, 03"),
    ("3  Fit", "HST model with\nexactly that set", "module 01"),
    ("4  Effect", "AME of +1 m\n+ year-block CI", "module 04"),
    ("5  Try to break it", "negative control,\nplacebo, halves", "module 06"),
    ("6  Report", "number, assumptions,\nlimits", "this module"),
]


def draw_workflow(ax):
    w, h = 2.7, 1.55
    pos = [(0, 2.2), (3.4, 2.2), (6.8, 2.2), (6.8, 0), (3.4, 0), (0, 0)]   # snake: left-right, then back
    for (x, y), (title, body, tag) in zip(pos, STEPS):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.15",
                                    fc=PALE, ec=BLUE, lw=2))
        ax.text(x + 0.15, y + h - 0.2, title, fontsize=14, fontweight="bold", color=INK, va="top")
        ax.text(x + 0.15, y + h - 0.62, body, fontsize=12, color=INK, va="top", linespacing=1.15)
        ax.text(x + w - 0.12, y + 0.12, tag, fontsize=10, color=GREY, ha="right", va="bottom", style="italic")

    def arrow(a, b, colour=BLUE, rad=0.0, ls="-"):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=20, lw=2.2, color=colour,
                                     connectionstyle=f"arc3,rad={rad}", linestyle=ls))

    arrow((w, 2.2 + h / 2), (3.4, 2.2 + h / 2))
    arrow((3.4 + w, 2.2 + h / 2), (6.8, 2.2 + h / 2))
    arrow((6.8 + w / 2, 2.2), (6.8 + w / 2, h))
    arrow((6.8, h / 2), (3.4 + w, h / 2))
    arrow((3.4, h / 2), (w, h / 2))
    arrow((3.4 + w / 2, h), (3.4 + w / 2, 2.2), colour=RED, ls="--")        # fail -> revise the DAG
    ax.text(3.4 + w / 2 + 0.1, 1.85, "fails? revise\nthe DAG", fontsize=10.5, color=RED, va="center")
    ax.text(3.4 + w / 2, 4.15, "causal discovery (module 07): questions the DAG, does not write it",
            fontsize=10.5, color=GREY, ha="center", va="bottom")
    arrow((3.4 + w / 2, 4.12), (3.4 + w / 2, 2.2 + h), colour=GREY, ls="--")
    ax.set_xlim(-0.2, 9.7)
    ax.set_ylim(-0.25, 4.6)
    ax.set_aspect("equal")
    ax.axis("off")


fig, ax = plt.subplots(figsize=(10, 5))
draw_workflow(ax)
fig.tight_layout()
fig.savefig(FIG_DIR / "causal_workflow.png", dpi=150)
plt.close("all") if plt.get_backend().lower() == "agg" else plt.show()
print("Saved figures/causal_workflow.png")

# %%
print(f"Runtime: {time.perf_counter() - T0:.0f} s")
