# 06 - Try to break your result

![Refutation dashboard on the simulated dam: negative control, placebo levels, early vs late halves, and coverage of the 95% CI with and without a hidden cause](figures/refutation_dashboard.png)

## The idea in plain language

Modules 02-05 ended with one number to report: the average effect of +1 m of
reservoir level on a pendulum. This module asks how much that number deserves
to be believed.

An estimate is only credible after you have **tried hard to break it**. A
*refutation test* is a check whose answer you know in advance *if the model is
right*. If the model fails it, something is wrong. If the model passes every
check, it has survived, which is not the same as being proven.

1. **Negative control.** The reservoir level two months *from now* cannot push
   the wall today. Add it to the model: its coefficient must be about zero. If
   the model "finds" an effect of the future level, it is picking up something
   else that moves with the level, such as an omitted slow cause or a trend.
2. **Placebo treatment.** Replace the real level by the level of the same
   calendar day in *another year*. The fake level has the right seasonal shape,
   but it never acted on this year's wall, so its "effect" must vanish.
3. **Stability.** Estimate the effect separately on the early and the late part
   of the record. Same dam, same physics: the effect should not change wildly.
4. **Hidden confounder (sensitivity).** Simulate a cause the model cannot see,
   for example a slow anomaly of the internal concrete temperature, and measure
   how wrong, and how *overconfident*, the estimate becomes.

## The simulated dam

Same causal story as modules 02-05 (season drives both the reservoir level and
the concrete temperature), on a daily time line with one pendulum reading a
week, over 12 years, fixed seed `2026`. The level effect is linear and the same
everywhere: **+1 m moves the pendulum 0.80 mm**.

Two worlds share everything except one ingredient:

* **Clean world**: the concrete temperature follows the season. Season, which
  the model adjusts for, is the only common cause of level and displacement.
* **Hidden-cause world**: on top of that, an unmeasured **anomaly of the
  internal concrete temperature** `U` (typical size 1 °C) wanders for months
  (daily persistence 0.997, a memory of about a year). A warm, dry spell warms
  the concrete *and* lowers the reservoir (less inflow). `U` is not in the data.

```
  Season                -->  Level, Concrete temperature
  U (hidden)            -->  Level, Concrete temperature   (hidden-cause world only)
  Level                 -->  Pendulum   0.80 mm/m: the effect we want
  Concrete temperature  -->  Pendulum   -0.30 mm/°C
  Time                  -->  Pendulum   drift
```

| Variable | Equation (plus noise) | In words |
|---|---|---|
| Air temperature (°C) | `15 + 10 sin(season - 1.9)` | Warm in summer, cold in winter. |
| Concrete temperature (°C) | 30-day smoothed air temperature `+ U` | The wall follows the air with a lag; `U` is a slow anomaly. |
| Level (m) | `400 - 5 sin(season - 1.6) + wander - 0.8 U` | Seasonal cycle, AR(1) operating wander, lower in warm dry spells. |
| Displacement (mm) | `0.80 (h - 400) - 0.30 (T_concrete - 15) + 0.15 · years` | Water push, thermal movement, drift; autocorrelated noise. |

The estimator is the one of module 04 and of the real pipeline: an HST fit
(4th-degree polynomial in normalised level, `cos s, sin s, cos 2s, sin 2s`,
`t, log t`), the **average marginal effect** (AME) of the level, and a
**year-block bootstrap** CI. The model never sees the concrete temperature.
Each refutation is built the way `src/causal_dams/analysis.py` builds it on the
real data.

## What the analysis shows

Effect of +1 m on the single simulated record (mm/m, 95% year-block CI, truth 0.80):

| World | HST AME |
|---|---|
| Clean | **0.82** [0.78, 0.87] |
| Hidden cause | **0.91** [0.81, 0.96], misses the truth |

**1. Negative control** (coefficient of `h(t + 60 d)` added to the HST model,
should be 0):

| World | Coefficient (mm/m) | Verdict |
|---|---|---|
| Clean | -0.01 [-0.05, 0.04] | passes, correctly |
| Hidden cause | 0.06 [-0.03, 0.08] | passes, **wrongly**: the CI still touches 0 |

**2. Placebo** (level of the same date shifted by 1 to 11 whole years; each
placebo AME should be 0):

| Model | CIs containing 0 | Largest placebo AME |
|---|---|---|
| HST, clean world | 10 of 11 | 0.14 mm/m |
| HST, hidden-cause world | 9 of 11 | |
| Naive (no seasonal terms), clean world | **0 of 11** | 0.78 mm/m |

The placebo test catches the naive model at once: a fake level that is still
"high in spring" borrows the seasonal thermal movement when the season is not in
the model. It does not react to `U`: another year's level carries another
year's `U`.

**3. Early vs late halves** (2000-2005 vs 2006-2011):

| World | Early | Late | CIs overlap |
|---|---|---|---|
| Clean | 0.83 [0.78, 0.92] | 0.79 [0.73, 0.84] | yes |
| Hidden cause | 0.92 [0.83, 0.95] | 0.82 [0.74, 0.89] | yes |

Both worlds pass. A hidden cause present all the time biases both halves.

**4. Hidden confounder: coverage over 300 replicas per world** (200 bootstrap
draws each; "NC alarm" = negative-control CI excludes 0):

| World | Mean AME | Bias | Mean CI width | Coverage of the 95% CI | Mean NC coefficient | NC alarm |
|---|---|---|---|---|---|---|
| Clean | 0.80 | 0% | 0.09 | **89%** | 0.001 | 8% |
| Hidden cause | 0.86 | +7% | 0.11 | **52%** | 0.032 | 24% |

* **Overconfidence.** With the hidden cause the CIs are as narrow as without
  it, but they contain the truth only about half the time instead of 95%.
  Nothing in the interval warns about it: a tight CI is a statement about noise,
  not about confounding. (Even the clean world is a bit under 95%: twelve years
  are only twelve bootstrap blocks.)
* **The negative control points the right way, but weakly.** Its coefficient is
  centred on 0 in the clean world and off 0 in the hidden-cause world on
  average, yet on a single record it rings the alarm only one time in four.
  Failing it would be strong evidence; passing it is weak evidence.
* **It only works because `U` is slow.** A hidden cause without memory would
  leave no trace in the level two months later. Placebo and stability do not
  react to this hidden cause at all.

On the one record shown above, **every refutation passes and the estimate is
still wrong**. That is the honest lesson of this module.

### Figures

* [`figures/refutation_dashboard.png`](figures/refutation_dashboard.png): summary figure, the four panels below.
* [`figures/a_negative_control.png`](figures/a_negative_control.png): coefficient of the level 60 days ahead in each of the 300 replicas per world, its mean, and how often its CI excludes 0.
* [`figures/b_placebos.png`](figures/b_placebos.png): the 11 placebo AMEs with CIs for the HST and the naive model, against the AME of the real level.
* [`figures/c_early_late.png`](figures/c_early_late.png): early and late halves in both worlds, against the truth.
* [`figures/d_coverage.png`](figures/d_coverage.png): share of replicas whose 95% CI contains the truth, against the promised 95%.

## On real data: ICOLD 2022 Theme A pendulums

The repository's real-data pipeline (`src/causal_dams`) ran these refutations
on pendulums **CB2** and **CB3** of the ICOLD 2022 Theme A benchmark arch dam,
with the HST AME and a year-block bootstrap (400 draws, seed 7). The checks were
registered in [`docs/decisiones.md`](../../docs/decisiones.md) before running.
Results are stored in [`results/numeros.json`](../../results/numeros.json) and
[`results/results.json`](../../results/results.json); no monitoring data is in
the repository. The last cell of the notebook reads them from those files.

How each real check is defined (`src/causal_dams/analysis.py`, `data.py`,
`simulation.py`):

* **Negative control:** the coefficient of `h(t + 60 d)`, the level 60 days
  later, in the HST model plus the 30-day mean air temperature.
* **Placebo:** the HST AME with `h` replaced by the level of the same date in
  another year, shifting whole years circularly over 2000-2012; all 12 shifts
  are reported for each pendulum.
* **Early vs late:** the HST AME on 2000-2006 and on 2007-2012.
* **Random common cause:** a column of pure noise added to the model; the change
  of the AME is reported (registered threshold: below 5%).
* **Thermal sensitivity:** the range of the AME over the registered thermal
  adjustment sets (air-temperature windows of 7 to 90 days, with and without
  seasonal terms). A sensitivity to the specification, not a refutation.
* **Hidden confounder:** the pipeline's own synthetic simulation with a known
  effect, 500 replicas (coverage from the first 200, 200 bootstrap draws each),
  three scenarios: **A** no hidden cause; **B** the level warms the concrete
  (a path through the internal temperature, part of the true effect); **C** an
  unmeasured cause that changes from year to year and shifts both the level and
  the displacement.

| Check | CB2 | CB3 | Expected if the model is right |
|---|---|---|---|
| HST AME (mm/m) | 1.08 [0.75, 1.38] | 0.28 [0.23, 0.32] | |
| Negative control `h(t + 60 d)` (mm/m) | -0.03 [-0.09, 0.06] | -0.02 [-0.05, 0.01] | CI contains 0 |
| Placebo CIs containing 0 | 11 of 12 | 10 of 12 | all |
| Largest placebo AME (absolute, mm/m) | 0.47 | 0.15 | near 0 |
| Failing placebo shifts (years) | 4 | 4, 9 | none |
| Early 2000-2006 (mm/m) | 0.98 [0.40, 1.62] | 0.27 [0.16, 0.35] | overlaps late |
| Late 2007-2012 (mm/m) | 1.12 [0.90, 1.52] | 0.29 [0.23, 0.38] | overlaps early |
| Random common cause: change of the AME | 0.01% | 0.15% | below 5% |
| Thermal adjustment sets: AME range (mm/m) | 0.95 to 1.10 | 0.28 to 0.29 | narrow |

Pipeline simulation (HST AME; truth = average effect of `do(h + 0.05 m)`):

| Scenario | Truth | HST mean | Bias | Coverage of the 95% CI |
|---|---|---|---|---|
| A, no hidden cause | 0.90 | 0.90 | 0.1% | 98% |
| B, level warms the concrete | 0.86 | 0.88 | 2.0% | 86% |
| C, hidden year-to-year cause | 0.90 | 1.01 | 12% | **47%** |

In scenario C, adding the 30-day air temperature covers the truth in 33% of
replicas, and even adding the true internal temperature in 32%: the hidden cause
is not a temperature, so no temperature fixes it.

### An honest reading

* **Passed.** The negative control contains 0 for both pendulums, and its CI
  rules out a future-level coefficient larger than about 0.09 mm/m on CB2 and
  0.05 mm/m on CB3. The early and late periods overlap. Adding pure noise does
  not move the AME, and the thermal window barely does.
* **Did not pass completely.** **3 of 24 placebo CIs exclude 0** (shift 4 on
  both pendulums, shift 9 on CB3), so the registered expectation was not fully
  met; the specification was not changed afterwards. The two pendulums share the
  same placebo levels, so these are not 24 independent tests, and shift 4 failing
  on both is one fact seen twice. More telling than the count is the size: the
  largest placebo AME is 0.47 mm/m on CB2 and 0.15 mm/m on CB3, a large share of
  the real effects (1.08 and 0.28). A level that did not act on the wall can still
  borrow a sizeable "effect" here; on the simulated dam the largest HST placebo
  was 0.14 against an effect of 0.82.
* **Weak tests.** The CB2 early period has a CI from 0.40 to 1.62: overlap with
  that is easy. The random-common-cause check only detects numerical fragility;
  pure noise is uncorrelated with everything by construction.
* **What no refutation can rule out.** The simulation above shows the main
  limit: a hidden cause can bias the estimate and shrink its real coverage to
  about one half while every check passes. The negative control only sees hidden
  causes slow enough to leave a trace in the level two months later; a cause
  without memory, or one that moves with the level within the same days, leaves
  none. Placebos from other years do not see a cause that changes from year to
  year with the level (scenario C). The ICOLD data has no internal concrete
  temperature and no piezometers, so these causes cannot be adjusted for or
  tested directly.

**To reproduce:** follow *How to run* in the [root README](../../README.md#how-to-run).
`python -m causal_dams --skip-pdf --skip-notebook` downloads the benchmark CSV
into the gitignored `data/raw/`, checks its SHA-256 and regenerates the results.

## How to read the number

> **Report the refutations next to the effect, including the ones that failed.**
> "1.08 mm/m, negative control passed, 11 of 12 placebos passed" says much more
> than "1.08 mm/m".
>
> **Passing is not proof.** Each test can only catch the kind of error it was
> designed for. A tight CI after passing every test can still miss the truth
> half the time if a cause the tests cannot see is at work.
>
> **Write the tests down before running them**, as `docs/decisiones.md` does, and
> keep the result when it is inconvenient. A refutation that is redefined until
> it passes refutes nothing.

## Glossary

* **Refutation test**: a check whose result is known in advance if the model is
  right (no effect, same effect). Failing it shows that something is wrong;
  passing it only means the model survived that particular attack.
* **Negative control**: a variable that cannot be a cause of the outcome (here,
  the level 60 days later), put in the model as if it were one. A clearly
  non-zero effect signals confounding, trend leakage or a wrong model.
* **Placebo test**: the analysis rerun with a fake treatment that has the
  structure of the real one but cannot have acted (here, the level of another
  year on the same date). Its effect should be about zero.
* **Sensitivity analysis**: asking how much the estimate changes under
  assumptions or choices you cannot check in the data, such as a hidden cause of
  a given strength or a different thermal window.
* **Coverage**: the share of repeated experiments in which an interval contains
  the true value. A 95% CI should have coverage close to 95%; it can be measured
  only on simulated data, where the truth is known.

## How to run

From the repository root, after installing the project (`pip install -e ".[series]"`, see the root README):

```bash
# plain script: prints the numbers and writes the figures to figures/
python series/06-try-to-break-your-result/break_your_result.py

# or the notebook (already executed, outputs saved)
jupyter notebook series/06-try-to-break-your-result/06_try_to_break_your_result.ipynb
```

The notebook and the script contain the same code (the notebook is generated
from the `# %%` cells of the script). Runtime: about 10 seconds; most of it is
the 600 simulated records of section 6.

## Limits

* **Toy model.** One linear level effect, one hidden cause with one memory. The
  power of each test depends on those choices: a stronger or slower hidden cause
  makes the negative control ring more often, a weaker one less.
* **Bootstrap from twelve years.** Year blocks respect the seasonal structure,
  but twelve blocks give approximate percentile intervals; even the clean world
  covers 89%, not 95%.
* **The real tests are as weak as their intervals.** Wide CIs, such as the CB2
  early period, make "passing" easy.
* **No test here checks the DAG.** All four take the adjustment set as given.
  An omitted cause that the tests cannot see, or a wrong arrow, stays invisible.
