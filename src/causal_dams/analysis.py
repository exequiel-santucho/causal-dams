"""Análisis de ICOLD, refutaciones, descubrimiento causal y auditoría de Hellgren."""

from __future__ import annotations

import numpy as np
import pandas as pd
from statsmodels.stats.outliers_influence import variance_inflation_factor

from causal_dams.data import START, THERMAL_WINDOWS, sensor_frame
from causal_dams.hst import N_POLY, Model, Scale, Spec, boot, harmonics, marginal_curve

SENSORS = ("cb2", "cb3")
N_BOOT = 400
N_BOOT_COEF = 500
PLACEBO_YEARS = tuple(range(2000, 2013))


def adjustment_sets() -> dict[str, Spec]:
    specs = {
        "naive": Spec(season=False, time=False),
        "h_time": Spec(season=False),
        "hst": Spec(),
    }
    for window in THERMAL_WINDOWS:
        specs[f"htt_T{window}"] = Spec(season=False, temp=f"T{window}")
    specs["hst_T30"] = Spec(temp="T30")
    specs["hst_T90"] = Spec(temp="T90")
    return specs


def _interval(estimate: float, ci: np.ndarray) -> dict[str, float]:
    return {"estimate": float(estimate), "low": float(ci[0]), "high": float(ci[1])}


def _ame_entry(model: Model, n: int = N_BOOT) -> dict[str, float]:
    ci, _ = boot(model.ame, model.years, n)
    return _interval(model.ame(), ci)


def _coef_entry(model: Model, index: int) -> dict[str, float]:
    ci, _ = boot(lambda rows: model.coef(rows)[index], model.years, N_BOOT)
    return _interval(model.coef()[index], ci)


def placebo_level(frame: pd.DataFrame, raw: pd.DataFrame, shift: int) -> np.ndarray:
    """Nivel de la misma fecha en otro año (desplazamiento circular de años completos)."""
    n_years = len(PLACEBO_YEARS)
    values = []
    for date in frame.index:
        year = PLACEBO_YEARS[0] + (date.year - PLACEBO_YEARS[0] + shift) % n_years
        day = 28 if date.month == 2 and date.day == 29 else date.day
        values.append(raw.at[pd.Timestamp(year, date.month, day), "h"])
    return np.asarray(values, dtype=float)


def refutations(frame: pd.DataFrame, raw: pd.DataFrame, scale: Scale, reference: float) -> dict:
    placebo = []
    for shift in range(1, len(PLACEBO_YEARS)):
        level = placebo_level(frame, raw, shift)
        keep = np.isfinite(level)
        subset = frame[keep]
        entry = _ame_entry(Model(subset, scale, Spec(), level[keep]))
        entry["shift_years"] = shift
        entry["contains_zero"] = bool(entry["low"] <= 0 <= entry["high"])
        placebo.append(entry)

    noisy = frame.copy()
    noisy["noise"] = np.random.default_rng(7).normal(size=len(noisy))
    with_noise = Model(noisy, scale, Spec(extra="noise")).ame()

    early = _ame_entry(Model(frame[frame.index.year <= 2006], scale, Spec()))
    late = _ame_entry(Model(frame[frame.index.year >= 2007], scale, Spec()))

    history_frame = frame.dropna(subset=["h_hist30"])
    history_spec = Spec(extra="h_hist30")
    history_model = Model(history_frame, scale, history_spec)
    history = _ame_entry(history_model)
    history["change_pct"] = 100 * (history["estimate"] - reference) / reference

    # Análisis posterior (ver docs/decisiones.md, sección C): un aumento sostenido
    # mueve a la vez el nivel actual y su media de los 30 días previos.
    def sustained_effect(rows: np.ndarray | None = None) -> float:
        return history_model.ame(rows) + float(history_model.coef(rows)[history_spec.extra_index])

    sustained_ci, _ = boot(sustained_effect, history_model.years, N_BOOT)
    sustained = _interval(sustained_effect(), sustained_ci)

    return {
        "placebo": placebo,
        "placebo_contains_zero": int(sum(p["contains_zero"] for p in placebo)),
        "placebo_total": len(placebo),
        "random_cause": {"estimate": with_noise, "change_pct": 100 * (with_noise - reference) / reference},
        "period_2000_2006": early,
        "period_2007_2012": late,
        "periods_overlap": bool(early["low"] <= late["high"] and late["low"] <= early["high"]),
        "history": history,
        "sustained": sustained,
    }


def analyse_sensor(raw: pd.DataFrame, sensor: str) -> tuple[dict, dict]:
    """Devuelve (resultados serializables, réplicas para figuras)."""
    frame = sensor_frame(raw, sensor)
    scale = Scale.of(frame["h"])
    hst = Model(frame, scale, Spec())
    beta = hst.coef()
    vif = max(variance_inflation_factor(hst.X, i) for i in range(1, 1 + N_POLY))
    coef_ci, coef_draws = boot(hst.coef, hst.years, N_BOOT_COEF)

    ame = {name: _ame_entry(Model(frame, scale, spec)) | {"r2": Model(frame, scale, spec).r2()}
           for name, spec in adjustment_sets().items()}
    _, ame_draws = boot(hst.ame, hst.years, N_BOOT_COEF)

    temperature = {}
    for window in THERMAL_WINDOWS:
        spec = Spec(temp=f"T{window}")
        temperature[f"T{window}"] = _coef_entry(Model(frame, scale, spec), spec.temp_index)

    control_spec = Spec(temp="T30", extra="h_lead60")
    control = _coef_entry(Model(frame, scale, control_spec), control_spec.extra_index)
    control["contains_zero"] = bool(control["low"] <= 0 <= control["high"])

    grid = np.linspace(*np.percentile(frame["h"], [5, 95]), 40)
    curve = marginal_curve(hst, grid)
    curve_ci, _ = boot(lambda rows: marginal_curve(hst, grid, rows), hst.years, N_BOOT)

    result = {
        "n": len(frame),
        "first": str(frame.index.min().date()),
        "last": str(frame.index.max().date()),
        "sd_y": float(frame["y"].std()),
        "h_min": float(frame["h"].min()),
        "h_max": float(frame["h"].max()),
        "r2_hst": hst.r2(),
        "max_vif": float(vif),
        "corr_h_T90": float(frame["h"].corr(frame["T90"])),
        "coefficients": [
            {"name": f"a{i}", "estimate": float(beta[i]), "low": float(coef_ci[0, i]), "high": float(coef_ci[1, i]),
             "crosses_zero": bool(coef_ci[0, i] < 0 < coef_ci[1, i])}
            for i in range(1, 1 + N_POLY)
        ],
        "ame": ame,
        "temperature": temperature,
        "negative_control": control,
        "refutations": refutations(frame, raw, scale, ame["hst"]["estimate"]),
        "curve": {"h": grid.tolist(), "slope": curve.tolist(), "low": curve_ci[0].tolist(), "high": curve_ci[1].tolist()},
    }
    return result, {"coef": coef_draws[:, 1:1 + N_POLY], "ame": ame_draws}


def discovery(raw: pd.DataFrame, sensor: str, frame_end: pd.Timestamp) -> dict:
    """PCMCI+ sobre anomalías semanales. Se presenta como advertencia, no como método central."""
    from tigramite import data_processing as pp
    from tigramite.independence_tests.parcorr import ParCorr
    from tigramite.pcmci import PCMCI

    weekly = raw[raw.index >= START].resample("W").agg({"h": "mean", "T": "mean", sensor: "mean"}).loc[:frame_end]
    trend = (weekly.index - START).days.values / 3652.5
    A = np.c_[np.ones(len(weekly)), harmonics(weekly.index), trend]
    anomalies = pd.DataFrame(index=weekly.index)
    for column in ["h", "T", sensor]:
        ok = weekly[column].notna().values
        beta = np.linalg.lstsq(A[ok], weekly[column].values[ok], rcond=None)[0]
        anomalies[column] = weekly[column] - A @ beta
    names = ["h", "T", sensor]
    data = pp.DataFrame(anomalies.fillna(-999.0).values, var_names=names, missing_flag=-999.0)
    pcmci = PCMCI(dataframe=data, cond_ind_test=ParCorr(significance="analytic"), verbosity=0)
    output = pcmci.run_pcmciplus(tau_min=0, tau_max=6, pc_alpha=0.01)
    graph, values = output["graph"], output["val_matrix"]
    links = []
    for i in range(3):
        for j in range(3):
            for tau in range(7):
                if graph[i, j, tau] != "" and (tau > 0 or i < j):
                    links.append({"source": names[i], "lag": tau, "type": str(graph[i, j, tau]),
                                  "target": names[j], "r": float(values[i, j, tau])})
    return {"valid_weeks": int(weekly[sensor].notna().sum()), "weeks": len(weekly), "links": links}


def audit_hellgren(frame: pd.DataFrame) -> dict:
    """Determina qué efectos verdaderos permite conocer el archivo."""
    columns = [c for c in frame.columns if c != "timestamp"]
    runs = [c for c in columns if c not in ("Outside", "Inside", "Water")]
    damage = [c for c in runs if c != "UD"]
    has_level = any(key in c.lower() for c in columns for key in ("level", "nivel", "head"))
    before = frame["timestamp"] < pd.Timestamp("2000-01-13")
    max_gap = max(float((frame.loc[before, c] - frame.loc[before, "UD"]).abs().max()) for c in damage)
    return {
        "n": len(frame),
        "first": str(frame["timestamp"].min().date()),
        "last": str(frame["timestamp"].max().date()),
        "step_days": int(frame["timestamp"].diff().dt.days.median()),
        "displacement_runs": len(runs),
        "damage_runs": len(damage),
        "temperature_realizations": sum(c == "Outside" for c in columns),
        "has_level_column": has_level,
        "max_gap_before_damage_mm": max_gap,
        "permits_true_level_effect": False if not has_level else None,
        "permits_true_temperature_effect": False,
        "reason": (
            "El archivo no tiene nivel de embalse y las diez corridas comparten una única "
            "realización de las tres temperaturas: no hay corrida con temperatura intervenida. "
            "Solo contiene contrafactuales de daño (dañada frente a UD), que son otro estimando."
        ),
    }
