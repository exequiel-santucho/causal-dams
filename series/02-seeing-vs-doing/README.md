# 02 - Seeing vs doing: correlation vs `do()`

![Seeing vs doing: scatter coloured by season and slopes vs the true effect](figures/seeing_vs_doing.png)

## The idea in plain language

Look at a year of monitoring data and you will see the pendulum go downstream
when the reservoir is high. Fit a line and you get "so many millimetres per
metre". It is tempting to read that slope as *what the water does to the wall*.

But in many dams the reservoir is not high at random. It follows the season:
filled in the wet, cold months, drawn down in the dry, warm ones. And the season
also moves the wall on its own, through the temperature of the concrete. So
when you *see* high water you are also seeing winter cold, and the slope mixes
both. That is a **confounder** at work.

The question an engineer actually asks is different: *if we raise the reservoir
by 1 m, how much does the pendulum move?* That is a question about **doing**,
not seeing. This module builds a tiny simulated dam where the true answer is
known (**0.80 mm per metre**) and shows that:

* **seeing** (regressing displacement on level) gives **1.31 mm/m**, 64% too high;
* **doing** (intervening on the level in the model) gives back **0.80 mm/m**;
* **adjusting** for season or temperature in the regression also recovers it,
  but only because we know which variable to adjust for.

## The model

```
           Season
          /      \
         v        v
  Temperature    Reservoir level
         \        /
          v      v
     Pendulum displacement
```

Each arrow is one equation (weekly readings over 10 years, fixed seed `2026`):

| Variable | Equation (plus independent noise) | In words |
|---|---|---|
| Temperature (°C) | `15 + 10 sin(season - 1.9)` | Warm in summer, cold in winter. |
| Reservoir level (m) | `400 - 5 sin(season - 1.6)` | Filled in the wet, cold season, drawn down in the dry, warm one. |
| Displacement (mm) | `0.80 (level - 400) - 0.30 (temperature - 15)` | Water pushes the wall downstream; warm concrete expands and pulls it upstream. |

Level and temperature end up strongly correlated (r = -0.88), though neither
causes the other: they share a cause, the season.

## What `do()` means

`do(level = x)` is the notation for an intervention: *we* set the level to `x`,
instead of letting the season decide it. In a structural model this is one
surgical change: the equation for level is replaced by `level = x`, which cuts
the arrow `Season -> Level`, and everything else is left untouched. The average
displacement we then observe, `P(displacement | do(level = x))`, answers the
engineering question; the ordinary conditional `P(displacement | level = x)`,
what we see in the data, generally does not.

## What the analysis shows

Slope of displacement per +1 m of level, with OLS 95% confidence intervals:

| Approach | Slope (mm/m) | 95% CI | vs truth |
|---|---|---|---|
| True effect (in the equations) | **0.800** | | |
| A. Seeing: `disp ~ level` | **1.313** | [1.287, 1.339] | +64% |
| B. Doing: `do(level = x)`, model re-run on a 394-406 m grid | **0.801** | [0.787, 0.815] | +0.1% |
| C. Adjusting: `disp ~ level + sin(season) + cos(season)` | **0.837** | [0.787, 0.887] | +4.7% |
| C. Adjusting: `disp ~ level + temperature` | **0.798** | [0.774, 0.822] | -0.3% |

The naive interval is narrow and far from the truth: more data would make it
narrower, not right. Confounding is a bias, not noise.

Adjusting works here because we drew the graph: we know season is the only
common cause of level and displacement, and that temperature carries all of
season's effect on the wall. On a real dam that knowledge has to be written
down before choosing the regression. That is the subject of module 03,
*Draw the DAG first*.

### Figures

* [`figures/seeing_vs_doing.png`](figures/seeing_vs_doing.png): both panels side by side (summary figure).
* [`figures/a_scatter_by_season.png`](figures/a_scatter_by_season.png): observed readings coloured by day of the year, with the fitted line (seeing) and the interventional line (doing). Within any one season the points follow the shallower slope; across seasons they climb the steeper one.
* [`figures/b_slopes_vs_truth.png`](figures/b_slopes_vs_truth.png): the four slopes with their 95% CIs against the true effect.

## Glossary

* **Pendulum**: a wire hung inside the dam with a weight at its end; a reading
  station measures how far the wall has moved relative to it, typically in mm,
  downstream positive.
* **Reservoir level**: the elevation of the water surface behind the dam (m above
  sea level). More water means more pressure on the wall.
* **HST**: the classic Hydrostatic-Seasonal-Time regression used to interpret dam
  readings (see module 01). Its seasonal terms play the role of temperature.
* **Confounder**: a variable that causes both the "treatment" (here, level) and the
  outcome (displacement), so that their correlation mixes the effect we want with
  the confounder's own effect. Here: the season.
* **`do()`**: the intervention operator. `do(level = x)` means the level is *set*
  to `x` from outside, breaking its usual causes, instead of merely observed at `x`.

## How to run

From the repository root, after installing the project (`pip install -e ".[series]"`, see the root README):

```bash
# plain script: prints the numbers and writes the figures to figures/
python series/02-seeing-vs-doing/seeing_vs_doing.py

# or the notebook (already executed, outputs saved)
jupyter notebook series/02-seeing-vs-doing/02_seeing_vs_doing.ipynb
```

The notebook and the script contain the same code (the notebook is generated
from the `# %%` cells of the script). Runtime: a few seconds.

## Limits

* **Toy model.** Three causes, one confounder, all of them known. Real dams have
  more of everything: lagged thermal response, uplift, creep, operating rules that
  react to inflows and forecasts.
* **Linear and additive.** The effect of 1 m is the same at every level and in
  every season, so "the effect" is a single number. Module 04 drops that
  (curved response) and module 05 too (delayed response).
* **Simple noise.** Independent Gaussian noise per reading. Real monitoring series
  are autocorrelated, have gaps and instrument changes, so naive confidence
  intervals on them are too narrow.
* **The intervention is free here.** In the model we can set any level at any
  time. On a real dam we cannot, which is why the adjustment route (C), and the
  graph that justifies it, matters.
