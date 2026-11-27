# 07 - Causal discovery and its limits

![True graph of the simulated dam and a typical graph recovered by PCMCI+ in five scenarios: clean, hidden common cause, seasonality left in, short record, rigid operating rule](figures/graphs_true_vs_recovered.png)

## The idea in plain language

Modules 02-06 started from a causal graph (a DAG) drawn from **engineering
knowledge**: the season drives level and temperature, the level pushes the wall,
the temperature moves it. Every adjustment set and every effect came from that
drawing.

**Causal discovery** tries to go the other way and learn the graph from the
data. It has two clues:

* **Conditional independence.** If two readings stop being related once a third
  one is accounted for, there is probably no direct arrow between them: the third
  one explains the link.
* **Time order.** A cause cannot come after its effect. Last week's reading can
  point to this week's, never the reverse.

The **PC algorithm** starts from a graph where everything is linked to
everything and deletes each link that some set of other variables explains away;
then it orients what it can. **PCMCI+** adapts this to time series: the
candidate causes are the past values (lags) and the same-time values of every
variable, each test also conditions on the variables' own past, so
autocorrelation does not create false links, and same-time links are oriented
only when the data allow it (otherwise they stay as `o-o`, "linked, direction
unknown").

The algorithm is only as good as its assumptions:

1. **Causal sufficiency**: no hidden common cause of two measured variables.
2. **Faithfulness**: the data show no independence that the graph does not
   imply (no exact cancellations, no near-deterministic relations).
3. **Enough data** for the independence tests to have power.
4. **Correct lags**: the maximum lag covers the real delays.
5. **Stationarity**: the same mechanism over the whole record, and no trends or
   cycles that variables share without causing each other.

## The simulated dam

Weekly readings over 10 years (520 weeks) of four instruments: temperature `T`,
reservoir level `h`, a piezometer `p` and a pendulum displacement `d`. The
season drives `T` and `h` with annual cycles, every instrument has its own
memory, and the pendulum drifts slowly. The true links between instruments are:

```
  h(t)   -->  d(t)    water push, same week                 0.80 mm/m
  h(t-1) -->  p(t)    uplift follows the level one week later
  T(t-1) -->  d(t)    thermal movement, one week later      -0.30 mm/°C
```

There is no arrow between `T` and `h` and none from the piezometer to the
pendulum. As in the real pipeline, discovery runs on weekly **anomalies** (each
series minus a mean, two annual harmonics and a linear trend), with PCMCI+,
partial-correlation tests (`ParCorr`), lags 0 to 3 weeks and `pc_alpha = 0.01`.

Five scenarios, 20 records each (seeds 2026-2045), scored against the true
graph. Only links between different instruments count. A lagged link must have
the right direction and lag; a same-week link counts if the two variables are
joined, whatever the orientation. **Precision** is the share of found links
that are true; **recall** the share of true links that are found.

| Scenario | What changes | Broken assumption |
|---|---|---|
| Clean | 10 years of weekly anomalies | none |
| Hidden common cause | an unmeasured, slow anomaly of the internal concrete temperature `U` raises `p` and `d` and lowers `h` | causal sufficiency |
| Seasonality left in | the same data, but discovery runs on the raw series (cycles and drift not removed) | stationarity: the season is a shared driver |
| Short record | 1.5 years (78 weeks) of clean anomalies | enough data |
| Rigid operating rule | the level is set almost deterministically from last week's temperature (the true link `T(t-1) -> h(t)` is added to the truth) | faithfulness |

## What the analysis shows

![Precision and recall of the recovered links in each scenario, mean over 20 seeds](figures/edge_accuracy.png)

| Scenario | Precision | Recall | Exact graph | Wrong links per record |
|---|---|---|---|---|
| Clean | **0.97** | **1.00** | 90% | 0.1 |
| Hidden common cause | **0.54** | 0.95 | 0% | 2.5 |
| Seasonality left in | 0.72 | 0.95 | 20% | 1.2 |
| Short record | 0.85 | 0.85 | 45% | 0.6 |
| Rigid operating rule | 0.96 | **0.56** | 5% | 0.1 |

How often each link is found over the 20 records:

| Scenario | True links found | Most frequent wrong links |
|---|---|---|
| Clean | `T(t-1)->d` 100%, `h--d` 100%, `h(t-1)->p` 100% | none above 20% |
| Hidden common cause | `T(t-1)->d` 85%, `h--d` 100%, `h(t-1)->p` 100% | `h--p` 100%, `p--d` 70%, `h(t-2)->p` 40%, `d(t-1)->p` 20% |
| Seasonality left in | `T(t-1)->d` 85%, `h--d` 100%, `h(t-1)->p` 100% | `T--h` 70%, `h(t-1)->d` 25% |
| Short record | `T(t-1)->d` 65%, `h--d` 100%, `h(t-1)->p` 90% | `h(t-2)->p` 25% |
| Rigid operating rule | `T(t-1)->h` 100%, `T(t-1)->d` 85%, `h--d` **20%**, `h(t-1)->p` 20% | none above 20% |

* **Clean.** With the assumptions met, the graph comes back: all three true links
  in every record, and exactly the true graph in 18 of 20.
* **Hidden common cause.** `U` adds links between the instruments it touches. The
  graph looks *richer*, not weaker: recall stays at 0.95, and nothing in the
  output says which links are spurious. Half of what is found is wrong.
* **Seasonality left in.** The season, a common driver of temperature and level,
  shows up as a temperature-level link in 70% of the records. A cycle that two
  series share is a hidden common cause in disguise.
* **Short record.** With 78 weeks the weaker thermal link is missed a third of
  the time and some wrong links appear. A missing arrow means "not detected",
  not "not there".
* **Rigid operating rule.** When the level is almost a copy of last week's
  temperature, the tests cannot tell which of the two moves the pendulum. The
  arrow that matters most here, `h -> d`, is found in only one record of five.
  What is found is right; what is missing is the problem.

Each broken assumption leaves a different signature, and in none of them does
the algorithm warn you. On a real dam several can be broken at the same time.

### Figures

* [`figures/graphs_true_vs_recovered.png`](figures/graphs_true_vs_recovered.png): the true graph and, for each scenario, the record whose precision and recall are closest to the scenario's mean (blue: true link found; red: wrong link; grey dashed: true link missed).
* [`figures/edge_accuracy.png`](figures/edge_accuracy.png): mean precision and recall per scenario over 20 seeds, with ±1 standard deviation.

## On real data: ICOLD 2022 Theme A pendulums

The repository's real-data pipeline ran PCMCI+ on pendulums **CB2** and **CB3**
of the ICOLD 2022 Theme A benchmark arch dam (`discovery` in
[`src/causal_dams/analysis.py`](../../src/causal_dams/analysis.py), called from
[`src/causal_dams/__main__.py`](../../src/causal_dams/__main__.py); the first
version is in [`pilot/pilot.py`](../../pilot/pilot.py)):

* weekly means of reservoir level `h`, air temperature `T` and the pendulum,
  from 2000-01-01 to the pendulum's last reading;
* anomalies: each series minus a fitted mean, two annual harmonics and a linear
  trend; weeks without a reading are flagged as missing;
* tigramite PCMCI+, `ParCorr` (analytic significance), lags 0 to 6 weeks,
  `pc_alpha = 0.01`, three variables per run (`h`, `T` and one pendulum).

That specification comes from the pilot and is registered as **exploratory**
(fixed after looking at data) in [`docs/decisiones.md`](../../docs/decisiones.md).
The links are stored in [`results/results.json`](../../results/results.json)
(key `discovery`) and discussed in the guide
([`docs/inferencia_causal_presas.pdf`](../../docs/inferencia_causal_presas.pdf),
section "Descubrimiento causal y sus límites"). The last cell of the notebook
reads them from that file; no monitoring data is in the repository.

Links between different variables (`r` is the partial correlation reported by
PCMCI+; each variable's own memory is left out):

| | CB2 (483 valid weeks of 679) | CB3 (478 valid weeks of 679) |
|---|---|---|
| Level → pendulum | `h(t-1) --> CB2`, r = 0.18 | `h(t) --> CB3`, r = 0.44, and `h(t-1) --> CB3`, r = -0.19 |
| Temperature – pendulum | `T(t) o-o CB2`, r = -0.29 (same week, not oriented) | none |
| Temperature – level | none | `T(t) --> h(t)`, r = 0.14 |

### An honest reading

* **Same dam, same method, different graphs.** The level and temperature series
  are the same in both runs and the physics of the dam is one, yet the two graphs
  disagree: the level acts with a one-week lag on CB2 but in the same week on
  CB3; temperature is linked to CB2 and not to CB3; and a temperature → level
  arrow appears only in the CB3 run, although `h` and `T` are identical in both.
* **Why this is not surprising.** The simulation shows each of the likely
  culprits: no internal concrete temperature or piezometers are measured (a
  possible hidden common cause), the level follows the season through operation,
  readings are irregular (about 30% of the weeks have no pendulum value) and
  the anomalies are weekly means of smoothed signals. Any of them can add, drop
  or move links without warning.
* **What it does not show.** That causal discovery is useless in general, or
  that either pendulum's graph is the right one. The point is narrower: on these
  data, the discovered graph is not stable enough to replace the DAG drawn from
  engineering knowledge.

**To reproduce:** follow *How to run* in the [root README](../../README.md#how-to-run).
`python -m causal_dams --skip-pdf --skip-notebook` downloads the benchmark CSV
into the gitignored `data/raw/`, checks its SHA-256 and regenerates the results.

## How to use causal discovery

> **Use it to question your DAG, not to replace it.** A link that discovery finds
> and your DAG lacks is a question for the engineer (is there a path I forgot,
> or a hidden common cause?). A link your DAG has and discovery misses may be
> weak, masked or real but undetectable with this record.
>
> **Check the assumptions before reading the arrows.** Hidden causes,
> shared cycles, short records and rigid operating rules each change the graph in
> their own way, and the output looks equally confident in every case.
>
> **Look for stability.** Rerun on sister instruments, on halves of the record,
> with other lags. A link that comes and goes is a hypothesis, not a finding.

## Glossary

* **Causal discovery**: learning the causal graph, or part of it, from data,
  instead of drawing it from knowledge of the system.
* **Conditional independence**: two variables are independent given a third if,
  once the third is known, one tells you nothing more about the other. Here it is
  tested with partial correlations.
* **PC algorithm**: a discovery method that starts with every pair of variables
  linked, removes a link when some set of other variables makes the pair
  conditionally independent, and then orients the links it can.
* **PCMCI+**: a version of PC for time series (Runge, 2020). Candidate causes are
  lagged and same-time values; tests condition on the variables' own past to
  handle autocorrelation; same-time links stay unoriented when the data cannot
  decide.
* **Causal sufficiency**: the assumption that every common cause of two measured
  variables is itself measured. A hidden common cause creates links that are
  not there.
* **Faithfulness**: the assumption that every independence in the data comes
  from the graph, not from effects that cancel or from near-deterministic
  relations between variables. When it fails, real links disappear.
* **Stationarity**: the statistical behaviour, and the causal mechanism, stay the
  same over the record. Trends and shared cycles break it.

## How to run

From the repository root, after installing the project (`pip install -e ".[series]"`, see the root README):

```bash
# plain script: prints the numbers and writes the figures to figures/
python series/07-causal-discovery-and-its-limits/causal_discovery.py

# or the notebook (already executed, outputs saved)
jupyter notebook series/07-causal-discovery-and-its-limits/07_causal_discovery_and_its_limits.ipynb
```

The notebook and the script contain the same code (the notebook is generated
from the `# %%` cells of the script). Runtime: about 20 seconds for the 100
PCMCI+ runs.

PCMCI+ comes from [tigramite](https://github.com/jakobrunge/tigramite), already a
dependency of the repository. Without it (or with the environment variable
`CAUSAL_DAMS_NO_TIGRAMITE=1`) the script falls back to a short PC-style search
written in numpy: for each instrument it removes candidate causes with partial
correlation tests, with no momentary-conditional-independence step. The fallback
shows the same pattern across scenarios, but it is less precise, also in the
clean case (precision 0.86 instead of 0.97), so the numbers above are those of
PCMCI+.

## Limits

* **Toy model.** Linear links, Gaussian noise, four instruments, one size for
  each effect. Weaker effects, nonlinear responses (the level effect of an arch
  dam is not linear) or more variables make discovery harder, not easier.
* **One setting of the algorithm.** `pc_alpha = 0.01` and lags up to 3 weeks.
  Another significance level trades wrong links for missed ones.
* **Scoring ignores orientation of same-week links**, which is often where
  PCMCI+ is least sure.
* **Weekly anomalies are already a choice.** Removing harmonics and a trend fixes
  the seasonality of the clean case only because the simulated season is a pure
  annual cycle; a cycle whose shape changes from year to year would leave part of
  it in.
