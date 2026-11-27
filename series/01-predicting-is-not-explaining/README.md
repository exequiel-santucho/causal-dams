# 01 - Predicting is not explaining

![Bootstrap: coefficients vs level-response curves](figures/coefficients_vs_curves.png)

## The idea in plain language

The HST model explains a dam reading (here, a pendulum displacement) with three
families of terms:

* **H**ydrostatic: a 4th-degree polynomial in the normalized reservoir level,
  `z + z² + z³ + z⁴`;
* **S**easonal: `sin` / `cos` of the day of the year, standing in for temperature;
* **T**ime: terms in elapsed time for slow irreversible drift.

It usually fits beautifully: R² above 0.9 is routine. The temptation is to then
read the coefficients one by one ("the z³ term is large and positive, so...").

That reading does not survive scrutiny. The four level terms are almost the
same variable (`z`, `z²`, `z³`, `z⁴` over `[0, 1]` are nearly collinear), so the
data cannot tell them apart. The model only pins down their **sum**, the shape
of the level-response curve. Any individual coefficient can swing wildly, even
flip sign, from one sample to another, while the curve barely moves.

So the question worth answering is not "what is `a3`?" but **"how much does the
displacement change if the reservoir rises 1 m?"**, an average marginal effect
(AME) computed from the whole curve. That number is stable and close to the
truth.

## What the analysis shows

Simulated weekly pendulum series, 12 years (627 readings), fixed seed `2026`.
The true level response is a smooth cubic; reservoir level is correlated with air
temperature (r = -0.87); there is a lagged thermal term, a slow drift and 0.6 mm
of noise.

| Check | Result |
|---|---|
| R² of the HST fit | **0.984** (residual SD 0.59 mm) |
| VIF of level terms `z, z², z³, z⁴` | 644 / 10,098 / **17,989** / 3,485 |
| 95% CIs of level coefficients | `z` [1.10, 12.41], `z²` [-26.79, 14.70], `z³` [-9.11, 50.94], `z⁴` [-19.49, 10.21] → **3 of 4 cross 0** |
| Bootstrap (1,000 year-block resamples): share of resamples with a positive coefficient | `z` 91%, `z²` 34%, `z³` 86%, `z⁴` 34% (signs flip) |
| Bootstrap SD / \|mean\| of each coefficient | 0.77 / 3.59 / 1.11 / 2.82 |
| **AME of +1 m** | **1.007 mm**, bootstrap 95% CI **[0.972, 1.047]** (true value 1.019 mm) |
| Bootstrap SD / mean of the AME | 0.019 |

Same data, same model, same resamples: the coefficients are noise, the curve and
the AME are signal.

### Figures

* [`figures/coefficients_vs_curves.png`](figures/coefficients_vs_curves.png): both panels side by side (summary figure).
* [`figures/a_coefficients_bootstrap.png`](figures/a_coefficients_bootstrap.png): (a) the four level coefficients for 200 bootstrap refits; each line is one resample.
* [`figures/b_level_response_bootstrap.png`](figures/b_level_response_bootstrap.png): (b) the fitted level-response curves of the same 200 refits, with the true response dashed.

The blue lines are the same six resamples in both panels: wildly different
coefficients, almost the same curve.

## How to run

From the repository root, after installing the project (`pip install -e ".[series]"`, see the root README):

```bash
# plain script: prints the tables and writes the figures to figures/
python series/01-predicting-is-not-explaining/simulate_hst.py

# or the notebook (already executed, outputs saved)
jupyter notebook series/01-predicting-is-not-explaining/01_predicting_is_not_explaining.ipynb
```

The notebook and the script contain the same code (the notebook is generated
from the `# %%` cells of the script). Runtime: well under a minute.

## Limits

* **Simulated data.** The data-generating process is known, which is exactly what
  makes it possible to check the AME against the truth. Real dams have more
  complex thermal behaviour, gaps, instrument changes and hysteresis.
* **This is not yet causal inference.** The AME here is a property of the fitted
  regression. Calling it the *effect* of raising the reservoir requires
  assumptions (what else moves with the level, e.g. temperature) that later modules
  make explicit with a DAG.
* **Real-data check.** The same pattern appears in the real-data analysis of this
  repository (`src/causal_dams`, ICOLD 2022 benchmark, CB2 pendulum): R² 0.931, maximum VIF of about
  51,662, and 4 confidence intervals crossing 0. The ICOLD data is **not**
  redistributed in this repository (see the root [README](../../README.md)).
