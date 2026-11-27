"""Simulación propia con efecto conocido. Datos SINTÉTICOS: no representan una presa real.

La especificación se fijó en ``docs/decisiones.md`` antes de ejecutar.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.signal import lfilter

from causal_dams.hst import Model, Scale, Spec, boot

SEED = 20261121
N_REPLICAS = 500
N_COVERAGE = 200
N_BOOT = 200
DELTA = 0.05
TAU_DAYS = 30
SCENARIOS = ("A", "B", "C")
DATES = pd.date_range("2000-01-01", "2012-12-31", freq="D")
ESTIMATORS = {
    "naive": Spec(season=False, time=False),
    "hst": Spec(),
    "hst_t30": Spec(temp="T30"),
    "oracle_Th": Spec(temp="Th"),
}


def _ar1(rng: np.random.Generator, n: int, phi: float, sd: float, burn: int = 500) -> np.ndarray:
    shocks = rng.normal(0, sd * np.sqrt(1 - phi**2), n + burn)
    return lfilter([1.0], [1.0, -phi], shocks)[burn:]


def _ema(x: np.ndarray, tau: float = TAU_DAYS) -> np.ndarray:
    alpha = 1 / tau
    return lfilter([alpha], [1, alpha - 1], x, zi=[(1 - alpha) * x[0]])[0]


def draw_noise(rng: np.random.Generator) -> dict[str, np.ndarray]:
    n = len(DATES)
    years = DATES.year.to_numpy()
    annual = rng.normal(0, 1, years.max() - years.min() + 1)
    return {
        "T": _ar1(rng, n, 0.8, 3.0),
        "h": _ar1(rng, n, 0.98, 4.0),
        "y": _ar1(rng, n, 0.7, 0.5),
        "U": annual[years - years.min()],
    }


def structural(noise: dict[str, np.ndarray], scenario: str, shift: float = 0.0) -> pd.DataFrame:
    """Evalúa el modelo causal; ``shift`` implementa do(h := h + shift)."""
    s = 2 * np.pi * DATES.day_of_year.values / 365.25
    t = (DATES - DATES[0]).days.values / 365.25 + 1
    u = noise["U"] if scenario == "C" else np.zeros(len(DATES))
    t_air = 9 - 11 * np.cos(s - 0.35) + noise["T"]
    h = 215 - 10 * np.cos(s - 0.05) + noise["h"] + 3 * u + shift
    t_h = _ema(t_air)
    if scenario == "B":
        t_h = t_h + 0.05 * (_ema(h) - 215)
    d = h - 215
    y = 0.9 * d + 0.012 * d**2 - 0.8 * t_h + 0.25 * t + 0.5 * np.log(t) + u + noise["y"]
    return pd.DataFrame({"h": h, "y": y, "T": t_air, "Th": t_h}, index=DATES)


def replicate(rng: np.random.Generator, scenario: str, coverage: bool = False) -> dict[str, float]:
    noise = draw_noise(rng)
    base = structural(noise, scenario)
    up = structural(noise, scenario, DELTA)
    down = structural(noise, scenario, -DELTA)
    base["T30"] = base["T"].rolling(30, min_periods=1).mean()
    obs = np.arange(0, len(DATES), 7)
    frame = base.iloc[obs]
    truth = float(np.mean((up["y"].to_numpy()[obs] - down["y"].to_numpy()[obs]) / (2 * DELTA)))
    direct = float(np.mean(0.9 + 0.024 * (frame["h"].to_numpy() - 215)))
    scale = Scale.of(frame["h"])
    out: dict[str, float] = {"truth": truth, "direct": direct}
    for name, spec in ESTIMATORS.items():
        model = Model(frame, scale, spec)
        out[name] = model.ame()
        if name == "hst":
            out["first_coef"] = float(model.coef()[1] / scale.span)
        if coverage:
            seed = int(rng.integers(2**31))
            (low, high), _ = boot(model.ame, model.years, N_BOOT, seed)
            out[f"{name}_covered"] = float(low <= truth <= high)
    return out


def run(n_replicas: int = N_REPLICAS, n_coverage: int = N_COVERAGE, seed: int = SEED) -> dict:
    results: dict[str, dict] = {}
    for offset, scenario in enumerate(SCENARIOS):
        rng = np.random.default_rng([seed, offset])
        rows = pd.DataFrame([replicate(rng, scenario, i < n_coverage) for i in range(n_replicas)])
        truth = float(rows["truth"].mean())
        summary: dict[str, dict[str, float]] = {}
        for name in [*ESTIMATORS, "first_coef"]:
            error = rows[name] - rows["truth"]
            entry = {
                "mean": float(rows[name].mean()),
                "bias": float(error.mean()),
                "bias_pct": float(100 * error.mean() / truth),
                "rmse": float(np.sqrt((error**2).mean())),
            }
            if f"{name}_covered" in rows:
                entry["coverage"] = float(rows[f"{name}_covered"].mean())
            summary[name] = entry
        results[scenario] = {"truth": truth, "direct": float(rows["direct"].mean()), "estimators": summary}
    return {"seed": seed, "n_replicas": n_replicas, "n_coverage": n_coverage, "n_boot": N_BOOT, "scenarios": results}
