# 08 - Takeaways: a causal workflow for monitoring data

![The causal workflow of the series as a flow diagram: question, DAG as code, fit, effect, try to break it, report; failed refutations send you back to the DAG, and causal discovery questions the DAG](figures/causal_workflow.png)

The series ends here. Modules 01-07 each isolated one idea on a simulated dam
where the truth is known. This module puts them back together: seven takeaways
in plain language, one reusable script that runs the whole workflow, a
checklist for applying it to your own instrument, and the honest limits of the
whole series.

## The seven takeaways

1. **Predicting is not explaining.** An HST model with R² above 0.9 can have
   individual coefficients that flip sign from one bootstrap sample to the next.
   A good fit says the model reproduces the readings, not that each term means
   what its name suggests.
   [Module 01](../01-predicting-is-not-explaining/)
2. **Seeing is not doing.** The level and the pendulum moving together is not
   the same as what the pendulum would do if you *set* the level. The season
   drives both, so the naive slope mixes the water push with the thermal
   movement.
   [Module 02](../02-seeing-vs-doing/)
3. **Draw the DAG first.** The causal graph, not the number of sensors you
   have, decides what goes into the regression. Adjust for confounders; leave
   out mediators (unless you want the direct effect) and colliders. Putting
   every instrument in can make the level effect vanish.
   [Module 03](../03-draw-the-dag-first/)
4. **Report a stable effect in physical units, not coefficients.** The number
   to report is the average effect of +1 m (AME, in mm per m), computed from the
   whole fitted model by g-computation, with a year-block bootstrap interval.
   A polynomial coefficient depends on where you put the origin of the level;
   the AME does not.
   [Module 04](../04-the-number-that-matters/)
5. **Define the intervention.** "+1 m" today with the last weeks unchanged and
   "+1 m" kept for weeks are different questions on a dam with memory, with
   different answers. A model with only the current level gives a number in
   between that answers neither.
   [Module 05](../05-raise-one-metre/)
6. **Try to break the result, and know what that cannot do.** Negative
   controls, placebos and stability checks catch many mistakes. They cannot rule
   out a cause you did not measure: a slow hidden cause can bias the estimate,
   keep the interval tight and pass every test.
   [Module 06](../06-try-to-break-your-result/)
7. **Use causal discovery to question the DAG, not to replace domain
   knowledge.** Algorithms can flag edges that the data contradicts or does not
   support. They cannot settle the direction of every arrow from monitoring
   data, and they do not know what the instruments are.
   [Module 07](../07-causal-discovery-and-its-limits/)

## The workflow as one script

[`causal_workflow.py`](causal_workflow.py) (and its executed twin
[`08_takeaways.ipynb`](08_takeaways.ipynb)) runs the whole series, end to end,
as small functions. It needs only numpy, pandas, scipy and matplotlib, and it
is self-contained on purpose: it re-implements, compactly, the pieces of
modules 03-06, so that one file can be copied next to your own data. The parts
marked **ADAPT** are the ones that change for a real instrument.

| Step | Function(s) | What it does |
|---|---|---|
| 0. Data | `simulate_toy_dam()` | One table indexed by date, one column per measured DAG node. Replace with your loader. |
| 1. Question | `Question(...)` | Names the treatment nodes shifted by +1 m, the outcome and a sentence for the report. |
| 2. DAG | `DAG`, `OBSERVED`, `adjustment_sets()` | The graph as an edge list; the smallest valid adjustment sets are derived with a back-door check (d-separation, no extra libraries). Measured causes of the outcome only (elapsed time) are added as precision terms. |
| 3. Fit | `Model(...)`, `COLUMNS` | HST-style least squares: 4th-degree polynomial of the level, seasonal harmonics, `t` and `log t`, linear terms for other nodes. |
| 4. Effect | `ame()`, `with_ci()` | AME of +1 m by g-computation; 95% CI from a bootstrap of whole calendar years (400 draws). |
| 5. Refutations | `refute()` | Negative control with the level 60 days ahead, placebo levels from the same date in other years (all 11 shifts), early vs late halves. |
| 6. Report | `report()` | The number, the model, the assumptions (generated from the DAG), the refutations, and the limits. |

### The toy dam

Daily, 12 years, one pendulum reading a week, fixed seed `2026`. The season
drives the level and the unmeasured concrete temperature; the level has memory
(the mean of the previous 30 days pushes today's level); a piezometer
responds a little to today's level and mostly to the last 30 days; a joint
meter opens with both level and pendulum.

```
  season      --> level_past, level, concrete_temp (not measured)
  level_past  --> level, uplift (piezometer)
  level       --> uplift, pendulum, joint
  uplift      --> pendulum
  concrete_temp, time --> pendulum
  pendulum    --> joint
```

| Equation (plus noise) | Meaning |
|---|---|
| `uplift = 0.20 (h - 400) + 0.80 (h30 - 400)` | head in the foundation, mostly from the last 30 days |
| `pendulum = 0.30 (h - 400) + 0.50 uplift - 0.30 (T_concrete - 15) + 0.15 years` | elastic push, uplift, thermal movement, drift |
| `joint = 0.5 (h - 400) + 0.8 pendulum` | a collider |

True answers: **instant** effect (+1 m today, last 30 days unchanged)
`0.30 + 0.50 · 0.20 = 0.40` mm/m; **sustained** effect (+1 m kept for 30 days or
more) `0.30 + 0.50 · 1.00 = 0.80` mm/m.

### What the workflow finds

| | Instant | Sustained |
|---|---|---|
| Treatment | `level` | `level`, `level_past` |
| Derived adjustment set | `level_past`, `season` | `season` |
| Precision terms | `time` | `time` |
| Piezometer or joint meter in the set? | not valid (mediator / collider) | not valid |
| **AME of +1 m**, 95% CI | **0.41 mm/m [0.38, 0.43]** | **0.81 mm/m [0.79, 0.84]** |
| Truth (toy dam only) | 0.40 | 0.80 |
| Negative control, level 60 d ahead | -0.01 [-0.04, 0.02]: pass | -0.01 [-0.04, 0.02]: pass |
| Placebos containing 0 | 11 of 11 | 10 of 11 (largest 0.18) |
| Early vs late halves | 0.41 [0.38, 0.44] vs 0.41 [0.36, 0.46] | 0.83 [0.77, 0.89] vs 0.81 [0.77, 0.85] |

For contrast, the instant model with **every** sensor in it (piezometer and
joint meter added) gives **-0.24 mm/m [-0.30, -0.19]**: the wrong sign, with a
tight interval.

Both questions end up with the same regressors (level, recent level, season,
time); what differs is the derivation and the g-computation. In the instant
question the recent history is a confounder to adjust for; in the sustained
question it is part of the intervention. One placebo out of eleven fails for the
sustained effect, about what a 95% interval allows: a single failure is a reason
to look, not a verdict.

The script ends with a short report per question, for example:

```
QUESTION   How much does the pendulum move once the level has been 1 m higher for 30 days or more?
ESTIMATE   0.81 mm/m [0.79, 0.84]  (AME by g-computation, 95% year-block bootstrap, 400 draws)
MODEL      pendulum ~ level + level_past | adjust season | precision time
ASSUMES    the DAG above is complete: no other common cause of level and pendulum; unmeasured nodes (concrete_temp) act only through the paths drawn
           season harmonics capture what the season does; the effect is the same in every year
           the +1 m shifts stay inside the range of levels actually observed
REFUTED?   negative control passed, placebos 10/11 contain 0, halves agree
LIMITS     survival is not proof: a slow cause you did not measure can bias the estimate and keep the CI tight
           one instrument, one dam, one range of operation; it does not transfer to another structure
```

## How to apply this to your own instrument

- [ ] **Write the question in one sentence** before opening the data: which
      instrument, which intervention (instant, sustained, after how long), in
      which units.
- [ ] **Load one table** indexed by date: one row per reading, one column per
      measured node. Keep the level series daily so that recent means and future
      levels can be computed before thinning to the reading dates.
- [ ] **Draw the DAG as an edge list**, including what you did not measure
      (internal temperature, uplift, ageing). Each arrow should be defensible to
      a colleague; ask them to look for a missing common cause.
- [ ] **Let the code derive the adjustment set.** If no valid set exists with
      what you measured, the honest answer is "this instrument cannot answer
      the question", not a regression with whatever is at hand.
- [ ] **Adapt `COLUMNS`** if a node needs another shape (a temperature window,
      a different seasonal basis), and check the fit (residuals, R²) only as a
      sanity check.
- [ ] **Report the AME in physical units with its year-block interval**, and
      say which intervention it answers.
- [ ] **Run the refutations** and write down the result before deciding
      whether you like the number. A failed check sends you back to the DAG.
- [ ] **Optionally run causal discovery** (module 07) on the same variables and
      list the edges where it disagrees with your DAG; argue each one with the
      physics, not with the algorithm.
- [ ] **Publish the report** with its assumptions and limits next to the number.

## Honest limits of the whole series

- **Nothing here proves a causal effect.** Every number is causal only under
  the DAG and assumptions stated with it. Refutations can expose some mistakes;
  they cannot certify the absence of what was not measured.
- **The simulated dams are simulated.** They encode the causal story the series
  argues for, so recovering their truth shows the method works *when the story
  is right*, not that the story is right for a real dam.
- **One public dam dataset.** The real-data side of the repository uses one
  benchmark arch dam (ICOLD 2022 Theme A, pendulums CB2 and CB3) and one range
  of observed levels. Nothing transfers automatically to another structure, to
  another instrument or to levels outside that range.
- **No internal concrete temperature and no piezometers** in that dataset:
  thermal effects rely on air temperature and season, and uplift cannot be
  modelled.
- **Averaged data, not the raw series.** Results are computed on the CSV
  redistribution and the daily workbook it matches, not on the original raw
  readings, which the repository does not redistribute.

## Glossary

The terms used here (DAG, confounder, mediator, collider, back-door criterion,
`do()`, g-computation, AME, year-block bootstrap, negative control, placebo,
causal discovery) are introduced in plain language where they first appear in
modules [01](../01-predicting-is-not-explaining/), [02](../02-seeing-vs-doing/),
[03](../03-draw-the-dag-first/), [04](../04-the-number-that-matters/),
[05](../05-raise-one-metre/), [06](../06-try-to-break-your-result/) and
[07](../07-causal-discovery-and-its-limits/).

## Files

| File | Contents |
|---|---|
| `causal_workflow.py` | The end-to-end workflow as reusable functions; plain Python, runs as a script. |
| `08_takeaways.ipynb` | The same code, executed, with outputs. |
| `figures/causal_workflow.png` | The workflow as a flow diagram. |

## How to run

From the repository root (Python 3.12, base dependencies):

```sh
.venv/Scripts/python series/08-takeaways/causal_workflow.py   # on Linux/macOS: .venv/bin/python
```

It takes a few seconds and writes `figures/causal_workflow.png` next to the
script.
