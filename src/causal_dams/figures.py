"""Figuras del material. Muestran estimaciones, nunca las mediciones crudas de ICOLD."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

BLUE = "#2a78d6"
ORANGE = "#eb6834"
INK = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e4e3df"
SENSOR_LABEL = {"cb2": "CB2", "cb3": "CB3"}
SENSOR_COLOR = {"cb2": BLUE, "cb3": ORANGE}

AME_LABELS = {
    "naive": "Sin ajustar (solo h)",
    "h_time": "h + tiempo",
    "hst": "HST (h + estación + tiempo)",
    "htt_T7": "h + T 7 d + tiempo",
    "htt_T15": "h + T 15 d + tiempo",
    "htt_T30": "h + T 30 d + tiempo",
    "htt_T60": "h + T 60 d + tiempo",
    "htt_T90": "h + T 90 d + tiempo",
    "hst_T30": "HST + T 30 d",
    "hst_T90": "HST + T 90 d",
}
SIM_LABELS = {
    "first_coef": "Primer coef. HST",
    "naive": "Ingenuo",
    "hst": "AME HST",
    "hst_t30": "AME HST + T aire",
    "oracle_Th": "AME con T interna",
}
SCENARIO_TITLES = {"A": "A. Confusión estacional", "B": "B. Con mediador térmico", "C": "C. Confusor no medido"}

comma = FuncFormatter(lambda value, _: f"{value:g}".replace(".", ","))


def _style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
        "xtick.color": MUTED, "ytick.color": INK, "xtick.major.width": 0.6, "ytick.major.size": 0,
        "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "savefig.dpi": 220, "figure.facecolor": "white",
    })


def _save(fig, out: Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def _interval_row(ax, y, entry, color, size=30) -> None:
    ax.plot([entry["low"], entry["high"]], [y, y], color=color, lw=2, solid_capstyle="round", zorder=2)
    ax.scatter(entry["estimate"], y, s=size, color=color, edgecolor="white", linewidth=1, zorder=3)


def coefficients_vs_ame(results: dict, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.5), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.28})
    icold = results["icold"]
    for offset, sensor in zip((0.17, -0.17), ("cb2", "cb3")):
        color = SENSOR_COLOR[sensor]
        for i, entry in enumerate(icold[sensor]["coefficients"]):
            _interval_row(axes[0], 3 - i + offset, entry, color, 22)
        _interval_row(axes[1], offset, icold[sensor]["ame"]["hst"], color)
        axes[1].annotate(SENSOR_LABEL[sensor], (icold[sensor]["ame"]["hst"]["high"], offset),
                         xytext=(5, 0), textcoords="offset points", va="center", color=INK)
    axes[0].axvline(0, color=MUTED, lw=0.8)
    axes[0].set_yticks(range(4), [f"$a_{4 - i}$" for i in range(4)])
    axes[0].set_title("Coeficientes del polinomio: los IC95 cruzan 0")
    axes[0].set_xlabel("Coeficiente (mm, con nivel normalizado)")
    axes[1].axvline(0, color=MUTED, lw=0.8)
    axes[1].set_yticks([])
    axes[1].set_ylim(-0.8, 0.8)
    axes[1].set_xlim(-0.1, 1.75)
    axes[1].spines["left"].set_visible(False)
    axes[1].set_title("Efecto medio de +1 m")
    axes[1].set_xlabel("AME (mm/m)")
    for ax in axes:
        ax.xaxis.set_major_formatter(comma)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    _save(fig, out, "coeficientes_vs_ame")


def adjustment_forest(results: dict, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.3), sharey=True, gridspec_kw={"wspace": 0.08})
    names = list(AME_LABELS)
    for ax, sensor in zip(axes, ("cb2", "cb3")):
        ame = results["icold"][sensor]["ame"]
        for i, name in enumerate(names):
            _interval_row(ax, len(names) - 1 - i, ame[name], MUTED if name in ("naive", "h_time") else SENSOR_COLOR[sensor], 24)
        ax.axvline(ame["hst"]["estimate"], color=SENSOR_COLOR[sensor], lw=0.7, ls=(0, (3, 3)), zorder=1)
        ax.axvline(0, color=MUTED, lw=0.8)
        ax.set_title(SENSOR_LABEL[sensor])
        ax.set_xlabel("Efecto medio de +1 m (mm/m), IC95")
        ax.xaxis.set_major_formatter(comma)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes[0].set_yticks(range(len(names)), [AME_LABELS[n] for n in reversed(names)])
    _save(fig, out, "ajustes_forest")


def marginal_curves(results: dict, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.3), gridspec_kw={"wspace": 0.22})
    for ax, sensor in zip(axes, ("cb2", "cb3")):
        entry = results["icold"][sensor]
        curve = entry["curve"]
        color = SENSOR_COLOR[sensor]
        ax.fill_between(curve["h"], curve["low"], curve["high"], color=color, alpha=0.18, lw=0)
        ax.plot(curve["h"], curve["slope"], color=color, lw=2)
        ax.axhline(entry["ame"]["hst"]["estimate"], color=MUTED, lw=0.8, ls=(0, (3, 3)))
        ax.axhline(0, color=MUTED, lw=0.6)
        ax.set_title(f"{SENSOR_LABEL[sensor]}: pendiente local del HST")
        ax.set_xlabel("Nivel h (m, datum del taller)")
        ax.set_ylabel("dy/dh (mm/m)")
        ax.yaxis.set_major_formatter(comma)
        ax.grid(axis="y", color=GRID, lw=0.6)
    _save(fig, out, "pendiente_local")


def placebo(results: dict, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.0), gridspec_kw={"wspace": 0.12})
    for ax, sensor in zip(axes, ("cb2", "cb3")):
        entry = results["icold"][sensor]
        values = [p["estimate"] for p in entry["refutations"]["placebo"]]
        jitter = np.linspace(-0.16, 0.16, len(values))
        ax.scatter(values, jitter, s=26, color=MUTED, edgecolor="white", linewidth=0.8, label="Placebos (12)", zorder=3)
        _interval_row(ax, 0.55, entry["ame"]["hst"], SENSOR_COLOR[sensor], 36)
        ax.text(entry["ame"]["hst"]["estimate"], 0.72, "Nivel real", ha="center", color=INK)
        ax.text(0, -0.36, "Nivel de otro año", ha="center", color=INK, zorder=4,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.2})
        ax.axvline(0, color=MUTED, lw=0.8)
        ax.set_ylim(-0.5, 0.95)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_title(SENSOR_LABEL[sensor])
        ax.set_xlabel("AME (mm/m)")
        ax.xaxis.set_major_formatter(comma)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    _save(fig, out, "placebo")


def simulation(results: dict, out: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.5), sharex=True, sharey=True, gridspec_kw={"wspace": 0.07})
    names = list(SIM_LABELS)
    for ax, key in zip(axes, ("A", "B", "C")):
        scenario = results["simulation"]["scenarios"][key]
        ax.axvline(scenario["truth"], color=ORANGE, lw=1.6, zorder=1)
        for i, name in enumerate(names):
            ax.scatter(scenario["estimators"][name]["mean"], len(names) - 1 - i, s=38, color=BLUE,
                       edgecolor="white", linewidth=1, zorder=3)
        ax.text(scenario["truth"] + 0.02, len(names) - 0.42, f"verdad {scenario['truth']:.2f}".replace(".", ","),
                color=INK, fontsize=7.5, ha="left")
        ax.set_title(SCENARIO_TITLES[key], fontsize=8)
        ax.set_xlim(0.3, 1.2)
        ax.set_ylim(-0.5, len(names) - 0.1)
        ax.xaxis.set_major_formatter(comma)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes[0].set_yticks(range(len(names)), [SIM_LABELS[n] for n in reversed(names)])
    fig.supxlabel("Media de las réplicas (mm/m)", fontsize=8.5, y=-0.04)
    _save(fig, out, "simulacion")


def make_all(results: dict, out: Path) -> None:
    _style()
    coefficients_vs_ame(results, out)
    adjustment_forest(results, out)
    marginal_curves(results, out)
    placebo(results, out)
    simulation(results, out)
