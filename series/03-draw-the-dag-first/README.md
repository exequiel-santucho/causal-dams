# 03 - Draw the DAG before choosing variables

![The toy dam's DAG and the effect of +1 m under five adjustment sets](figures/draw_the_dag.png)

## The idea in plain language

Module 02 ended with a fix: put temperature (or season) into the regression and
the confounded slope turns into the true effect of the reservoir level. The
natural next step is to think "if one extra variable helped, more will help
more". A dam has piezometers, extensometers, thermometers, drains, weirs. Why
not put every sensor into the regression?

Because each variable plays a **role** relative to the question, and the role,
not the variable, decides whether adjusting for it helps or hurts. The roles
come from a drawing of what causes what: a **DAG**. This module extends module
02's simulated dam with a foundation **piezometer** and a joint **extensometer**
and shows, on the same data:

* adjusting for nothing gives **1.30 mm/m** (confounded by season, as in module 02);
* adjusting for temperature gives **0.77 mm/m**, the **total effect** (truth **0.80**);
* adding the piezometer gives **0.44 mm/m**, the **direct effect** (truth **0.50**):
  a different question, not a mistake;
* adding the extensometer instead gives **0.34 mm/m**, wrong for both questions;
* throwing **every sensor** in gives **0.00 mm/m**: the regression says the
  water does not move the wall at all.

None of these regressions is more "complete" than the others in any useful
sense. Only the DAG says which one answers the question being asked.

## A DAG in plain words

A DAG (directed acyclic graph) is a drawing where each box is a variable and
each arrow `A -> B` says "A directly causes B". *Acyclic*: following the arrows
you never return to where you started. Missing arrows are claims too: no arrow
means "no direct effect".

Every DAG is made of three basic pieces, and each reacts differently when you
adjust for (condition on, hold fixed) the middle variable:

![Fork, chain and collider](figures/b_three_structures.png)

| Structure | Dam example | Adjust for the middle node? |
|---|---|---|
| **Fork** (confounder): `Level <- Season -> Temperature -> Displacement` | The season fills the reservoir *and* cools the concrete. Without adjustment, the cold that arrives with high water is credited to the water. | **Yes.** It blocks a non-causal path. |
| **Chain** (mediator): `Level -> Uplift pressure -> Displacement` | Higher water raises the pore pressure under the dam (what a foundation piezometer reads), which pushes the wall. | **Depends on the question.** Holding uplift fixed removes the part of the effect that goes through it: you get the direct effect, not the total. |
| **Collider**: `Level -> Joint opening <- Foundation rotation` | The upstream heel joint (read by an extensometer) opens when the water is high *or* when the foundation rotates. | **No.** Conditioning on it links its causes and opens a path that was closed. |

## The model

```
      Season ---------> Temperature
        |                    |
        v                    v
  Reservoir level ------> Displacement (pendulum) <---- Foundation rotation
        |   \                ^                           (not measured)
        |    v               |                                |
        |   Uplift pressure -+                                |
        |   (piezometer)                                      |
        v                                                     |
  Joint opening (extensometer) <------------------------------+
```

Weekly readings over 10 years, fixed seed `2026`. Season, temperature and level
are exactly as in module 02. Each variable gets independent Gaussian noise.

| Variable | Equation (plus noise) | In words |
|---|---|---|
| Temperature (°C) | `15 + 10 sin(season - 1.9)` | As module 02. |
| Reservoir level (m) | `400 - 5 sin(season - 1.6)` | As module 02. |
| Uplift head (m) | `20 + 0.60 (level - 400)` | +1 m of water gives +0.6 m of pressure head under the dam. |
| Foundation rotation | `N(0, 1)`, not measured | Rock movements driven by things outside the model. |
| Displacement (mm) | `0.50 (level - 400) + 0.50 (uplift - 20) - 0.30 (temperature - 15) + 0.40 rotation` | Water pushes the wall directly and through uplift; warm concrete pulls it upstream; rotation tilts it downstream. |
| Joint opening (mm) | `0.5 + 0.25 (level - 400) + 0.20 rotation` | Opens with hydrostatic thrust and with foundation rotation. |

The true effects of +1 m of level, by construction (and checked by re-running
the model under `do(level = x)`):

* **direct**: `0.50 mm` (water on the wall, at fixed uplift);
* **through uplift**: `0.60 x 0.50 = 0.30 mm`;
* **total**: `0.50 + 0.30 = 0.80 mm`, the same number as module 02.

## What the analysis shows

Slope of displacement on level for each adjustment set, OLS 95% CI, one
simulated decade. The last columns repeat the whole simulation 300 times with
fresh noise and report where the estimate lands on average: that separates
**bias** (the estimator aims at the wrong number) from sampling wobble.

| Adjustment set | Estimates | Slope (mm/m) | 95% CI | 300 runs: mean | 300 runs: 95% range |
|---|---|---|---|---|---|
| none | total (0.80) | **1.304** | [1.274, 1.333] | 1.314 | [1.290, 1.341] |
| + temperature | total (0.80) | **0.765** | [0.731, 0.800] | 0.800 | [0.765, 0.832] |
| + temperature + piezometer | direct (0.50) | **0.437** | [0.373, 0.501] | 0.500 | [0.437, 0.561] |
| + temperature + extensometer | total (0.80) | **0.337** | [0.271, 0.402] | 0.329 | [0.261, 0.392] |
| everything (temperature, season, piezometer, extensometer) | direct (0.50) | **0.003** | [-0.075, 0.081] | 0.030 | [-0.047, 0.117] |

![Five adjustment sets against the true total and direct effects](figures/c_adjustment_sets.png)

Reading it with the DAG:

* **none**: the fork through season is open. Biased high (+63%).
* **+ temperature**: the fork is blocked; both causal paths from level to
  displacement are open. This is the **total effect**: unbiased on average
  (0.800 over 300 runs). This particular decade lands a little low, with the
  interval just touching 0.80.
* **+ temperature + piezometer**: the chain through uplift is blocked too. This
  is the **direct effect**, unbiased on average (0.500). It answers "how much
  does the water push the wall *at fixed uplift*?". Useful, for example, to
  separate structural response from foundation behaviour, but it is not "how
  much does the pendulum move when the reservoir rises 1 m?". For that, the
  piezometer must stay out.
* **+ temperature + extensometer**: the joint opening is a collider. Holding it
  fixed means comparing weeks with the same opening; among those, higher water
  implies less foundation rotation, and less rotation means less displacement.
  The regression credits that to the level: biased low (-58%), even though the
  set without the extensometer was fine.
* **everything**: the mediator removes 0.30, the collider removes about 0.47
  more. The model reports almost no effect of the water. Every extra sensor made
  the answer worse, and the interval is just as narrow and confident as the
  good ones.

### The collider in one picture: explaining away

![Selecting on the joint opening links level and foundation rotation](figures/d_collider_explaining_away.png)

Level and foundation rotation are independent in this dam (r = -0.05 after
removing the seasonal swing). Keep only the weeks where the joint is unusually
wide open (top 20% of season-removed openings) and they become strongly linked
(r = -0.60): if the joint opened and the water was high, the rotation did not
need to be. Nothing physical connects them; the selection did.

### Figures

* [`figures/draw_the_dag.png`](figures/draw_the_dag.png): DAG and adjustment sets side by side (summary figure).
* [`figures/a_dag.png`](figures/a_dag.png): the full DAG of the toy dam, colour-coded by role.
* [`figures/b_three_structures.png`](figures/b_three_structures.png): fork, chain and collider with their dam examples.
* [`figures/c_adjustment_sets.png`](figures/c_adjustment_sets.png): the five estimates with 95% CIs against the true total and direct effects.
* [`figures/d_collider_explaining_away.png`](figures/d_collider_explaining_away.png): selecting on the extensometer creates a level-rotation association.

All DAGs are drawn with matplotlib only (no graphviz needed).

## Glossary

* **DAG** (directed acyclic graph): a drawing of what causes what. Boxes are
  variables, arrows are direct causal effects, no loops.
* **Adjusting for a variable**: including it in the regression (or stratifying
  on it), so that comparisons are made at a fixed value of it.
* **Confounder**: a common cause of the treatment and the outcome (here, season
  causes both level and, through temperature, displacement). Adjust for it.
* **Mediator**: a variable on the causal path from treatment to outcome (here,
  uplift pressure). Adjusting for it removes the part of the effect that flows
  through it.
* **Collider**: a variable caused by two others on a path (here, joint opening,
  caused by level and by foundation rotation). The path is closed as it is;
  adjusting for the collider opens it.
* **Total effect**: how much the outcome changes when the treatment changes,
  through every path (here, 0.80 mm per metre).
* **Direct effect**: how much it changes through the paths that bypass a given
  mediator, holding that mediator fixed (here, 0.50 mm per metre at fixed uplift).
* **Uplift**: the water pressure acting upward on the base of the dam, from water
  seeping through the foundation. It rises with the reservoir.
* **Piezometer**: an instrument that measures water pressure at a point, here in
  the foundation under the dam, usually expressed as metres of water head.
* **Extensometer**: an instrument that measures the change in distance between two
  points, here the opening of the joint at the upstream heel of the dam.
* **Pendulum**: see module 02. Displacement in mm, downstream positive.

## How to run

From the repository root, after installing the project (`pip install -e ".[series]"`, see the root README):

```bash
# plain script: prints the numbers and writes the figures to figures/
python series/03-draw-the-dag-first/draw_the_dag.py

# or the notebook (already executed, outputs saved)
jupyter notebook series/03-draw-the-dag-first/03_draw_the_dag_first.ipynb
```

The notebook and the script contain the same code (the notebook is generated
from the `# %%` cells of the script). Runtime: a few seconds.

## Limits

* **Toy linear model.** Every effect is linear, additive and instantaneous, so
  "the" direct and total effects are single numbers and plain OLS recovers them
  with the right adjustment set. Real responses are nonlinear, lagged and
  interacting.
* **The DAG is known here, by construction.** That is the whole point of the
  exercise and also its main simplification. On a real dam the graph is an
  assumption that has to be argued from engineering knowledge, and parts of it
  can be wrong.
* **The arrows chosen are plausible, not established.** Whether a given
  extensometer behaves as a collider, or a given piezometer as a pure mediator,
  depends on the structure, its foundation and where the instruments sit. Uplift,
  for instance, may also respond to drainage, rainfall or grout curtain ageing.
* **Not the ICOLD dam's DAG.** The graph used for the real-data analysis of the
  ICOLD benchmark (see `docs/` at the repository root) is a working hypothesis
  that still has to be reviewed with engineering judgement; nothing in this
  module validates it. That dataset has no piezometers, so the mediator question
  cannot even be asked there.
* **Simple noise, one realisation.** Independent Gaussian noise per reading; real
  series are autocorrelated, so their naive confidence intervals are too narrow.
  The Monte Carlo columns show how much a single decade can wobble.
