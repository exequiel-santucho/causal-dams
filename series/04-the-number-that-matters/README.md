# 04 - The number that matters: the average effect of +1 m

![g-computation per week, and the AME of +1 m with and without seasonal adjustment](figures/average_effect.png)

## The idea in plain language

Module 01 showed that the individual coefficients of an HST fit are unstable:
a 4th-degree level polynomial can predict very well while its four coefficients
swing from positive to negative from one resample to the next. Modules 02 and 03
showed that the variables in the regression must come from the causal graph:
season drives the reservoir level *and* moves the wall through temperature, so
the seasonal terms have to stay in.

So what should an engineer actually report? Not a coefficient, but an answer to
the question *"how much does the pendulum move if the reservoir rises 1 m?"*,
computed from the **whole fitted model**:

1. take every week you observed, with its own season and elapsed time, as it was;
2. ask the fitted model for the displacement at the observed level, and again
   at the observed level **+1 m**;
3. average the week-by-week differences.

That average is the **average marginal effect (AME)** of +1 m, and the recipe is
called **g-computation**. With `f̂(h, s, t)` the fitted HST model and `h_i`,
`s_i`, `t_i` the level, season terms and time terms of week `i`:

```
           1   n
  AME  =  ---  Σ  [ f̂(h_i + 1, s_i, t_i)  -  f̂(h_i, s_i, t_i) ]
           n  i=1
```

Season and time stay at their observed values and cancel out of each
difference; what is left uses the whole level polynomial at once. That is why
the AME is stable when the coefficients are not.

## The simulated dam

Same causal story as module 02 (season drives level and concrete temperature),
made closer to an arch dam. Weekly readings over 12 years, fixed seed `2026`.

```
           Season
          /      \
         v        v
  Temperature    Reservoir level
         \        /
          v      v
    Pendulum displacement  <--  Time (drift)
```

| Variable | Equation (plus noise) | In words |
|---|---|---|
| Temperature (°C) | `15 + 10 sin(season - 1.9)` | Warm in summer, cold in winter. |
| Reservoir level (m) | `400 - A sin(season - 1.6) + wander` | Seasonal cycle of amplitude `A`, plus AR(1) week-to-week operation. |
| Displacement (mm) | `g(level) - 0.30 (temperature - 15) + 0.15 · years` | Curved water push, thermal movement, slow drift. |
| Hydrostatic response | `g(h) = 0.60 (h - 400) + 0.025 (h - 400)²` | Each metre pushes harder when the reservoir is already high. |

Because `g` is curved, the effect of +1 m changes with the level (about 0.2 mm
at 392 m, 1.0 mm at 408 m). The true AME is computed exactly from the equations
as `mean_i [ g(h_i + 1) - g(h_i) ]` over the observed weeks.

Two scenarios:

* **Strong confounding** (`A = 5` m): high water arrives with winter cold,
  corr(level, temperature) = -0.86. Like module 02.
* **Weak confounding** (`A = 0.5` m, larger operating wander): the level barely
  follows the season, corr(level, temperature) = -0.06.

Three models, all fitted by least squares:

| Model | Terms |
|---|---|
| **HST (adjusted)** | 4th-degree polynomial in normalised level + `cos s, sin s, cos 2s, sin 2s` + `t, log t`. The design used on the real data. |
| HST, linear level | Same adjustment, straight line in level. |
| **Naive** | The same 4th-degree level polynomial, nothing else (no season, no time), as the naive model of the real-data analysis. |

Uncertainty comes from a **year-block bootstrap**: whole calendar years are
resampled with replacement (1000 replicates), the model is refitted and the AME
recomputed; the 2.5 and 97.5 percentiles give the 95% interval.

## What the analysis shows

AME of +1 m (mm/m), 95% year-block bootstrap CI:

| Scenario | Model | AME | 95% CI | vs truth |
|---|---|---|---|---|
| Strong | **truth** | **0.617** | | |
| Strong | HST (adjusted) | **0.622** | [0.578, 0.670] | +1% |
| Strong | HST, linear level | 0.605 | [0.544, 0.678] | -2% |
| Strong | Naive (no season) | **1.046** | [0.948, 1.116] | +70% |
| Weak | **truth** | **0.604** | | |
| Weak | HST (adjusted) | **0.610** | [0.555, 0.661] | +1% |
| Weak | HST, linear level | 0.559 | [0.504, 0.615] | -8% |
| Weak | Naive (no season) | **0.653** | [0.491, 0.788] | +8% |

* **Strong confounding:** the adjusted AME recovers the truth and its interval
  covers it; the naive AME, with the *same* level polynomial, is 70% too high and
  its interval is narrow and wrong.
* **Weak confounding:** naive ≈ adjusted, and both intervals cover the truth.
  The naive one is about three times wider: the seasonal thermal movement it
  ignores is left as noise.
* **The polynomial is not the point.** Swapping the 4th-degree polynomial for a
  straight line moves the AME by a few percent; dropping the seasonal terms moves
  it by 70% when season drives the level.
* **The coefficients are still unstable.** For the adjusted model in the strong
  scenario, all four polynomial coefficients have bootstrap intervals that cross
  zero (`a1` 5.3 [-2.7, 9.7], `a2` -2.0 [-17.4, 22.1], `a3` 12.3 [-17.3, 33.3],
  `a4` -5.2 [-16.1, 9.0]), while the AME is pinned down to ±0.05 mm/m.

**Not luck.** Re-simulating each scenario 300 times (point estimates only):

| Scenario | HST adjusted | HST, linear level | Naive |
|---|---|---|---|
| Strong: mean bias (sd) | -0.1% (3.0%) | -4.4% (4.9%) | +63.4% (5.3%) |
| Weak: mean bias (sd) | -0.1% (1.2%) | -4.0% (2.9%) | +7.8% (11.0%) |

Even with weak confounding the naive model is slightly biased on average and
much noisier; "naive ≈ adjusted" is a check that the seasonal confounding is
small, not a reason to drop the seasonal terms.

### Figures

* [`figures/average_effect.png`](figures/average_effect.png): summary figure, both panels below side by side.
* [`figures/a_gcomputation.png`](figures/a_gcomputation.png): the predicted change for +1 m in each observed week, plotted against that week's level, with the true per-level effect and their average (the AME). The AME is an average over the observed level range.
* [`figures/b_coefficients_vs_ame.png`](figures/b_coefficients_vs_ame.png): bootstrap intervals of the four polynomial coefficients (all cross zero) next to the AME interval.
* [`figures/c_ame_adjusted_vs_naive.png`](figures/c_ame_adjusted_vs_naive.png): AME with 95% CIs for the three models in both scenarios, against the truth.

## On real data: ICOLD 2022 Theme A pendulums

The repository's real-data pipeline (`src/causal_dams`) fits this same HST
design to pendulums **CB2** and **CB3** of the ICOLD 2022 Theme A benchmark arch
dam, with the same year-block bootstrap. Its results are stored in
[`results/numeros.json`](../../results/numeros.json); no monitoring data is in
the repository. The last cell of the notebook reads them from that file:

| Pendulum | HST AME (mm/m) | 95% CI | Without seasonal adjustment (level polynomial only) |
|---|---|---|---|
| CB2 | **1.08** | 0.75 - 1.38 | 0.65 |
| CB3 | **0.28** | 0.23 - 0.32 | 0.26 |

CB2 looks like the strong scenario: removing the seasonal terms changes the
answer by about 40%, here downwards (the direction depends on how the level
cycle lines up with the thermal cycle at that dam). CB3 looks like the weak
one: naive and adjusted agree.

The real data shows the same contrast between coefficients and AME as the
simulation:

![Polynomial coefficients vs AME on CB2 and CB3](../../results/figures/coeficientes_vs_ame.png)

[`results/figures/coeficientes_vs_ame.png`](../../results/figures/coeficientes_vs_ame.png)
(labels in Spanish: *coeficientes del polinomio*, *efecto medio*): the
coefficient intervals cross zero, the AME intervals do not.

The pipeline computes the AME as the slope of the fitted curve at each week
(central difference of ±0.05 m) rather than a +1 m step; for this smooth curve
the two are close.

**To reproduce:** follow *How to run* in the [root README](../../README.md#how-to-run).
`python -m causal_dams --skip-pdf --skip-notebook` downloads the benchmark CSV
into the gitignored `data/raw/`, checks its SHA-256 (see the *Data* section of
the root README and [`docs/verificacion_datos_icold.md`](../../docs/verificacion_datos_icold.md))
and regenerates `results/numeros.json` and the figures.

## How to read the number

> **What the AME is.** The average, over the weeks you observed, of how much the
> fitted model says the pendulum would move if each week had had 1 m more water,
> everything else as it was. It depends on the observed level range: with a
> curved response, a dam operated higher has a larger AME. Report it with the
> level range and the period it was computed over.
>
> **What it is not.** It is not a proven causal effect. It reads as causal only if
> the DAG behind the adjustment set is right: season and time terms must capture
> everything that drives both level and displacement. In the ICOLD dataset there
> is **no internal concrete temperature and no piezometers**, so the thermal path
> relies on seasonal harmonics and uplift cannot be modelled. It is also not the
> effect at a particular level (that is the local slope of the curve), and not a
> prediction for levels outside the observed range.

## Glossary

* **AME (average marginal effect)**: the average, over observed units (here,
  weeks), of the change in the model's prediction when the treatment (level)
  is increased by one unit, holding each unit's other variables as observed.
* **g-computation**: estimating an effect by predicting every observed unit
  under a modified treatment with a fitted outcome model and averaging. Also
  called the *g-formula* or *standardisation*. It is only as good as the model
  and the adjustment set behind it.
* **Block bootstrap**: resampling contiguous blocks (here, whole calendar years)
  instead of single readings, so that the autocorrelation within a block is
  preserved and intervals are not falsely narrow.
* **Marginal vs conditional effect**: a *conditional* effect is the effect for a
  given value of the other variables (e.g. at 405 m in January); a *marginal*
  effect averages the conditional effects over the distribution of those
  variables in the data. With a curved response they differ; the AME is a
  marginal effect.

## How to run

From the repository root, after installing the project (`pip install -e ".[series]"`, see the root README):

```bash
# plain script: prints the numbers and writes the figures to figures/
python series/04-the-number-that-matters/average_effect.py

# or the notebook (already executed, outputs saved)
jupyter notebook series/04-the-number-that-matters/04_the_number_that_matters.ipynb
```

The notebook and the script contain the same code (the notebook is generated
from the `# %%` cells of the script). Runtime: about 10 seconds.

## Limits

* **Toy model.** One confounder, known and well captured by two harmonics.
  Real thermal response lags the air temperature and is not purely seasonal.
* **The adjustment is assumed right.** In the simulation we know the DAG; on a
  real dam it is a claim to be defended (module 03) and tested (module 06).
* **One number hides the curve.** The AME averages a level-dependent effect.
  It also hides time: module 05 shows that +1 m held for a day and +1 m held
  for months are different interventions with different answers.
* **Few blocks.** Twelve years give twelve blocks; percentile intervals from so
  few blocks are approximate.
