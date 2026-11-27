# causal-dams

**Causal inference for dam monitoring: what HST coefficients do and do not tell you.**

I am a dam engineer with nine years of monitoring data behind me. For most of that
time the workhorse for interpreting instrument readings has been the statistical
**HST model** (Hydrostatic – Seasonal – Time): a regression that predicts each
reading from reservoir level, season and elapsed time. HST models predict well,
but engineers routinely ask them *causal* questions: *how much does the crest move
if the reservoir rises 1 m?*, *is the dam drifting, or is it just the season?*

This repository works through the tools built for those questions (causal
graphs, the `do()` operator, average effects, refutation tests and causal
discovery) and tests them against both real and simulated monitoring data. It
has two parts:

* a **series of eight short modules** (`series/`), each isolating one idea on a
  simulated dam where the truth is known, and ending with a reusable workflow
  script you can adapt to your own instrument;
* a **real-data analysis** (`src/causal_dams/`) of the ICOLD 2022 Theme A
  benchmark dam, with a didactic guide in Spanish (`docs/`).

Central question: **how much does a pendulum move when the reservoir rises one
metre, and how much of that response can be defended as causal?**

**Short answer of the series:** state which "+1 m" you mean, draw the causal
graph before choosing regressors, report the average effect in mm per m with a
year-block interval, try hard to break it, and say what it rests on. Start with
[module 08](series/08-takeaways/) for the takeaways and the workflow on one page.

## Repository layout

```
.
├── src/causal_dams/    # real-data analysis: data loading, HST and AME, refutations, simulation, figures
├── results/            # aggregated results (JSON) and figures
├── notebooks/          # executed walkthrough of the real-data analysis
├── docs/               # guide (Spanish PDF + LaTeX source), pre-registered decisions, data verification
├── series/             # short self-contained modules on simulated data
├── scripts/            # one-off checks (e.g. comparing the CSV against the original workbook)
├── pilot/              # original pilot, kept unchanged
├── tests/
├── pyproject.toml
└── LICENSE
```

| Path | Contents |
| --- | --- |
| `src/causal_dams/` | Analysis of the **ICOLD 2022 Theme A** benchmark arch dam, pendulums **CB2** and **CB3**: HST fits, average marginal effect (AME) of +1 m of reservoir level, placebo and refutation tests, PCMCI+ causal discovery, and a simulation with a known effect. |
| `results/` | `results.json`, `numeros.json` and the figures used in the guide. |
| `notebooks/recorrido.ipynb` | Executed notebook walking through the analysis. |
| `docs/inferencia_causal_presas.pdf` | Didactic guide (in Spanish), with its `.tex` source. |
| `docs/decisiones.md` | What was fixed before and after seeing results. |
| `docs/verificacion_datos_icold.md` | Check of the CSV redistribution against the original ICOLD workbook. |
| `series/` | A series of short modules, each a notebook plus a plain-Python twin, on simulated data with fixed seeds. |

## The series

The series is complete. Each module isolates one idea on simulated data with a
fixed seed, where the true data-generating process is known and the answer can
be checked; each is an executed notebook plus a plain-Python twin, a README and
its figures, and is covered by a test.

| # | Module | Core idea | Status |
| --- | --- | --- | --- |
| 01 | [Predicting is not explaining](series/01-predicting-is-not-explaining/) | An HST fit with R² > 0.9 can have meaningless individual coefficients; the level-response curve and the average effect of +1 m are what is stable. | done |
| 02 | [Seeing vs doing: correlation vs `do()`](series/02-seeing-vs-doing/) | Seeing level and displacement move together is not the same as setting the level: season confounds the naive slope, `do()` and the right adjustment recover the true effect. | done |
| 03 | [Draw the DAG before choosing variables](series/03-draw-the-dag-first/) | Confounders, mediators and colliders: the causal graph, not the number of sensors, decides what goes into the regression. Adjusting for every instrument makes the level effect vanish. | done |
| 04 | [The number that matters: the average effect of +1 m](series/04-the-number-that-matters/) | The average marginal effect of +1 m, computed from the whole fitted model by g-computation, is the quantity to report, not a polynomial coefficient; the seasonal adjustment, not the polynomial, decides it. | done |
| 05 | ["Raise the reservoir 1 m" is not one question](series/05-raise-one-metre/) | A dam responds with memory: +1 m today with the recent history unchanged and +1 m sustained for weeks are different interventions on a time series, with different answers; an HST fit with only the current level mixes them. | done |
| 06 | [Try to break your result](series/06-try-to-break-your-result/) | Refutation tests: a negative control with the future level, placebo levels from other years, early vs late halves, and what a hidden confounder does to the coverage of a tight 95% CI. Passing every test is not proof. | done |
| 07 | [Causal discovery and its limits](series/07-causal-discovery-and-its-limits/) | PCMCI+ recovers the graph of a simulated dam when its assumptions hold; a hidden common cause, shared seasonality, a short record or a rigid operating rule each add or drop links without warning. On CB2 and CB3 it gave inconsistent graphs: use discovery to question the DAG, not to replace it. | done |
| 08 | [Takeaways: a causal workflow for monitoring data](series/08-takeaways/) | The seven takeaways in plain language, one reusable script that runs the whole workflow (question, DAG as code, adjustment set, HST fit, AME with year-block CI, refutations, report), a checklist for your own instrument and the limits of the series. | done |

## Data

- **ICOLD 2022 Theme A**, through the [Canari CSV redistribution](https://github.com/Bayes-Works/canari). The licence of the measurements is **not confirmed**, so the data is **not redistributed** here: `data/raw/` is gitignored, and `python -m causal_dams` downloads the CSV, verifies its SHA-256 and only then runs the analysis. Figures show estimates, not the raw series. The CSV matches the original `ThemeA_data_fmt03.xlsx` workbook (see `docs/verificacion_datos_icold.md`).
- **Hellgren et al.** ([Mendeley, CC BY 4.0](https://doi.org/10.17632/fhf2n75spb.2)), used only for an audit; not included either. It has no reservoir level and no runs with intervened temperature, so it cannot validate these effects. That is why a separate, clearly labelled synthetic simulation is used.
- The `series/` modules use only simulated data.

## Limits

- **No causal effect is proven.** The effects can be read as causal only under the DAG and assumptions stated in the guide and in each module.
- The `series/` modules run on simulated dams that encode the causal story the series argues for: recovering their truth shows the methods work when that story is right, not that it is right for a real dam.
- The ICOLD CSV has **no internal concrete temperature and no piezometers**, so thermal effects rely on air temperature and uplift cannot be modelled.
- One dam, one benchmark, a range of observed levels: nothing here transfers automatically to another structure or to levels outside that range.
- Real-data results are computed on the averaged CSV redistribution (which matches the daily workbook), not on the original raw series.

## How to run

Requires Python 3.12 and, to rebuild the PDF, `xelatex`.

```sh
python -m venv .venv
.venv/Scripts/python -m pip install -e ".[dev,series]"   # on Linux/macOS: .venv/bin/python
.venv/Scripts/python -m causal_dams                       # download data, regenerate results, figures, notebook and PDF
.venv/Scripts/python series/01-predicting-is-not-explaining/simulate_hst.py
.venv/Scripts/python series/02-seeing-vs-doing/seeing_vs_doing.py
.venv/Scripts/python series/03-draw-the-dag-first/draw_the_dag.py
.venv/Scripts/python series/04-the-number-that-matters/average_effect.py
.venv/Scripts/python series/05-raise-one-metre/raise_one_metre.py
.venv/Scripts/python series/06-try-to-break-your-result/break_your_result.py
.venv/Scripts/python series/07-causal-discovery-and-its-limits/causal_discovery.py
.venv/Scripts/python series/08-takeaways/causal_workflow.py
```

Each series script runs on its own in seconds to a few minutes, needs no
downloaded data, and writes its figures to the `figures/` folder next to it.
`python -m causal_dams --skip-pdf --skip-notebook` skips the slow steps. The
`series` extra only adds Jupyter for opening the module notebooks; the scripts
run with the base dependencies.

## Tests

```sh
.venv/Scripts/python -m pytest
```

Tests marked `data` need the downloaded ICOLD data and are skipped otherwise.

## Credits and licence

Data loading and the HST setup reuse ideas from [`loadaware-ae`](https://github.com/exequiel-santucho/loadaware-ae).

Code under the [MIT License](LICENSE) © 2026 Exequiel Santucho. This is a learning
project: it is not a substitute for engineering judgement or for the monitoring
procedures of any specific dam.
