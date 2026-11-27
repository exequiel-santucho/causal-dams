# 05 - "Raise the reservoir 1 m" is not one question

![Response to a 1 m pulse and a sustained 1 m step, and the estimates of each effect against the truths](figures/raise_one_metre.png)

## The idea in plain language

Module 04 turned the HST fit into one number: the average effect of +1 m of
reservoir level. This module asks what *"+1 m"* means.

A dam responds with **memory**. Water seeps into the foundation and the
concrete over days and weeks, uplift builds up slowly, and part of the wall's
response to a change in load arrives late. So *"what if the level were 1 m
higher?"* has several versions:

* **(a) a sudden rise today**: +1 m today, with the recent history of the level
  unchanged. This is the **short-run** (instantaneous) effect.
* **(b) a sustained rise**: +1 m kept for weeks or months. This is the
  **long-run** effect.
* **(c) what an HST fit with only the current level reports**: an average over
  the observed history, which mixes (a) and (b) in a proportion set by how the
  reservoir happened to be operated.

On a time series an intervention is a whole *path* of the level, not one
value. Each version is a different `do(...)`, and each has a different answer.

## The simulated dam

Same causal story as modules 02 and 04 (season drives both the reservoir level
and the concrete temperature), now on a **daily** time line with a pendulum read
once a week, over 12 years, fixed seed `2026`. The new ingredient is a
**delayed** level effect: the displacement depends on today's level *and* on the
mean level of the previous 30 days, a crude stand-in for slow seepage and uplift.

```
           Season ---------------------.
          /      \                      \
         v        v                      v
  Temperature   Level(today)  -->  Level mean of the previous 30 days
         \        |                     /
          v       v                    v
           Pendulum displacement  <--  Time (drift)
```

| Variable | Equation (plus noise) | In words |
|---|---|---|
| Temperature (°C) | `15 + 10 sin(season - 1.9)` | Warm in summer, cold in winter. |
| Level (m), daily | `400 - 5 sin(season - 1.6) + wander` | Seasonal cycle plus AR(1) operating wander. |
| 30-day mean level `m` | mean of the level over the previous 30 days (today excluded) | The "memory" of the load. |
| Displacement (mm) | `0.40 (h - 400) + 0.50 (m - 400) - 0.30 (T - 15) + 0.15 · years` | Instantaneous push, delayed push, thermal movement, drift. |

The two interventions have exact answers from the equations:

| Intervention | `do(...)` | True effect |
|---|---|---|
| (a) instantaneous | today's level +1 m, previous 30 days as observed | **0.40 mm** |
| (b) sustained | level +1 m today and for at least the previous 30 days | **0.90 mm** |

Two operating regimes for the same dam:

* **Slow operation** (daily persistence 0.97): the level wanders for about a month.
* **Fast operation** (daily persistence 0.85): the level wanders for about a week.

Models, fitted by least squares on the weekly readings:

| Model | Terms |
|---|---|
| **HST + 30-day mean** | 4th-degree polynomial in normalised level + `cos s, sin s, cos 2s, sin 2s` + `t, log t` + the 30-day mean level. The design of the real-data history check. |
| HST (current level only) | The same without the 30-day mean: the module-04 model. |

From the first model, **g-computation** answers each question, over the
observed weeks, with `f̂(h, m, s, t)` the fitted model:

```
  (a) instantaneous  =  mean_i [ f̂(h_i + 1, m_i,     s_i, t_i) - f̂(h_i, m_i, s_i, t_i) ]
  (b) sustained      =  mean_i [ f̂(h_i + 1, m_i + 1, s_i, t_i) - f̂(h_i, m_i, s_i, t_i) ]
```

Same model, same weeks, two different "what ifs". (c) is the AME of +1 m of the
current-level-only model. Uncertainty: year-block bootstrap (1000 replicates);
the 30-day means are computed on the full daily record before resampling.

## What the analysis shows

Effect of +1 m (mm/m), 95% year-block bootstrap CI:

| Regime | Question | Estimate | 95% CI | Truth |
|---|---|---|---|---|
| Slow | (a) instantaneous, history fixed | **0.368** | [0.315, 0.430] | 0.40 |
| Slow | (b) sustained ≥ 30 days | **0.876** | [0.832, 0.929] | 0.90 |
| Slow | (c) current level only (HST) | **0.671** | [0.618, 0.696] | neither |
| Fast | (a) instantaneous, history fixed | **0.380** | [0.342, 0.419] | 0.40 |
| Fast | (b) sustained ≥ 30 days | **0.851** | [0.795, 0.902] | 0.90 |
| Fast | (c) current level only (HST) | **0.466** | [0.425, 0.492] | neither |

* **One model, two answers.** With the 30-day mean in the model, g-computation
  recovers both the instantaneous and the sustained effect, and every interval
  covers its truth.
* **The current level alone answers neither question.** Its number sits between
  the two truths and its interval covers neither: today's level stands in for
  the recent history it is correlated with.
* **That number depends on the operation, not only on the dam.** Same dam, same
  truths: with slow operation the current-level-only number is 0.67, with fast
  operation 0.47. The more slowly the level moves, the more today's level
  carries the history, and the closer (c) gets to the sustained effect.

**Not luck.** Re-simulating each regime 300 times (point estimates only):

| Regime | (a) instantaneous | (b) sustained | (c) current level only |
|---|---|---|---|
| Slow: mean (sd) | 0.401 (0.026) | 0.900 (0.021) | 0.704 (0.027) |
| Fast: mean (sd) | 0.402 (0.018) | 0.899 (0.030) | 0.488 (0.022) |

**The window is a modelling choice.** Refitting the slow-operation dam with
other windows for the mean (the true memory is 30 days):

| Window (days) | 7 | 15 | 30 | 60 | 90 |
|---|---|---|---|---|---|
| (a) instantaneous | 0.235 | 0.259 | 0.368 | 0.522 | 0.584 |
| (b) sustained | 0.734 | 0.796 | 0.876 | 0.924 | 0.933 |

A window shorter than the true memory loses part of the delayed effect, so (b)
falls; a longer one is a blurred proxy for the recent weeks, so today's level
takes over part of their effect and (a) rises. (b) moves less than (a), but
neither is free of the choice.

### Figures

* [`figures/raise_one_metre.png`](figures/raise_one_metre.png): summary figure, both panels below side by side.
* [`figures/a_step_response.png`](figures/a_step_response.png): the extra displacement, day by day, after a 1 m **pulse** (one day) and a 1 m **sustained step**, true (solid) and implied by the fitted model (dashed). The step response starts at the instantaneous effect and reaches the sustained one after 30 days.
* [`figures/b_estimates_vs_truths.png`](figures/b_estimates_vs_truths.png): the three estimates with 95% CIs in both operating regimes, against the two truths.

## On real data: ICOLD 2022 Theme A pendulums

The repository's real-data pipeline (`src/causal_dams`) asks the same three
questions of pendulums **CB2** and **CB3** of the ICOLD 2022 Theme A benchmark
arch dam, with the year-block bootstrap. Its results are stored in
[`results/numeros.json`](../../results/numeros.json) and
[`results/results.json`](../../results/results.json); no monitoring data is in
the repository. The last cell of the notebook reads them from those files.

How each real estimate is defined (`src/causal_dams/analysis.py`, `data.py`):

* **HST AME (c):** the HST model (4th-degree level polynomial, seasonal
  harmonics, `t`, `log t`), current level only; the AME of the level.
* **30-day history fixed (a):** the same HST design plus `h_hist30`, the mean
  level of the 30 days *before* each reading (at least 24 valid days), fitted on
  the readings where that mean exists; the AME of today's level with `h_hist30`
  held as observed. It was registered before running, as a refutation check.
* **Sustained (b):** from that same model, the AME of today's level **plus** the
  coefficient of `h_hist30`: today's level and its previous-30-day mean both
  +1 m. It was added **after** seeing the history result and is labelled post
  hoc in [`docs/decisiones.md`](../../docs/decisiones.md) (section C).

| Pendulum | (c) HST AME | (a) 30-day history fixed | (b) sustained (post hoc) |
|---|---|---|---|
| CB2 | 1.08 [0.75, 1.38] | 0.82 [0.47, 1.15], 24% lower | 1.13 [0.80, 1.43] |
| CB3 | 0.28 [0.23, 0.32] | 0.20 [0.14, 0.25], 29% lower | 0.30 [0.24, 0.33] |

mm/m, 95% year-block bootstrap CI. The CI of (a) is in `results.json`, the rest
in `numeros.json`.

The pattern is the one of the slow-operation simulation: holding the recent
history fixed lowers the effect, and letting the history move with the level
brings it back close to the HST number. On this dam the HST AME reads more like
*"1 m sustained"* than *"1 m today"*. The intervals of (a) and (b) overlap, so
the real data do not pin down the size of the gap as cleanly as the simulation.

Differences from the simulation worth knowing: the pipeline takes the slope at
each reading (central difference of ±0.05 m) instead of a +1 m step; the history
term enters linearly while today's level enters through the polynomial; and in
the real model "sustained" means "for at least the 30 days the model can see",
not "for months". Any response slower than 30 days is outside the model.

**To reproduce:** follow *How to run* in the [root README](../../README.md#how-to-run).
`python -m causal_dams --skip-pdf --skip-notebook` downloads the benchmark CSV
into the gitignored `data/raw/`, checks its SHA-256 and regenerates the results.

## How to read the number

> **Before quoting "the effect of +1 m", say which +1 m.** Today with the recent
> history fixed, or held for weeks? The first is what a sudden filling does to
> the wall in the first days; the second is what a new normal operating level
> does once the foundation has caught up. For safety questions about a
> sustained higher level, (b) is usually the relevant one.
>
> **What the current-level-only HST AME is.** A mix of short-run and long-run
> response, weighted by how persistent the observed level history was. It can
> change between two periods of the same dam simply because the reservoir was
> operated differently.
>
> **What none of these numbers is.** A proven causal effect. They read as causal
> only if the DAG behind the adjustment is right and the lag structure is close
> to the one assumed.

## Glossary

* **Dynamic (lagged) effect**: an effect that is not complete at the moment the
  cause changes; part of the response arrives later. Here, through the mean
  level of the previous 30 days.
* **Short-run vs long-run effect**: the response right after a change (with the
  past held as it was) versus the response once the change has been held long
  enough for every delayed part to arrive. With a 30-day memory, "long enough"
  is 30 days.
* **Intervention on a time series**: setting a whole path of the treatment
  (a one-day pulse, a step held from a date on, ...) rather than a single value.
  Different paths are different interventions, with different effects.
* **Moving average**: the mean of a variable over a sliding window, here the 30
  days before each reading. A simple way to give a model memory; the window
  length is an assumption, not a measurement.

## How to run

From the repository root, after installing the project (`pip install -e ".[series]"`, see the root README):

```bash
# plain script: prints the numbers and writes the figures to figures/
python series/05-raise-one-metre/raise_one_metre.py

# or the notebook (already executed, outputs saved)
jupyter notebook series/05-raise-one-metre/05_raise_one_metre.ipynb
```

The notebook and the script contain the same code (the notebook is generated
from the `# %%` cells of the script). Runtime: about 10 seconds.

## Limits

* **Toy model.** The delayed effect works through exactly one 30-day mean and
  is linear. Real seepage and uplift have their own, unknown dynamics, possibly
  over months, and may depend on the level itself.
* **The real lag structure is unknown.** The ICOLD dataset has **no
  piezometers**, so the path from level to uplift to displacement cannot be
  observed; the 30-day mean is a proxy for it, not a measurement of it.
* **A 30-day window is a modelling choice.** The simulation shows that both
  answers move with the window, the instantaneous one more than the sustained
  one. On the real data only 30 days was tried.
* **Seasonal confounding is assumed captured** by the harmonics, as in module 04.
  If the delayed term also absorbs a slow thermal effect, (a) and (b) are biased.
* **Few blocks.** Twelve or thirteen years give that many bootstrap blocks;
  percentile intervals from so few blocks are approximate.
