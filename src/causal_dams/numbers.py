"""Convierte resultados en cifras citables: el PDF solo usa estas macros."""

from __future__ import annotations

from pathlib import Path


def dec(value: float, digits: int = 2) -> str:
    """Formato español con signo menos tipográfico."""
    text = f"{abs(value):.{digits}f}".replace(".", ",")
    negative = value < 0 and any(c in "123456789" for c in text)
    return f"−{text}" if negative else text


def thousands(value: float) -> str:
    return f"{round(value):,}".replace(",", ".")


def collect(results: dict) -> dict[str, str]:
    out: dict[str, str] = {}
    for sensor, tag in (("cb2", "cbii"), ("cb3", "cbiii")):
        r = results["icold"][sensor]
        ame = r["ame"]
        ref = r["refutations"]
        thermal = [v["estimate"] for k, v in ame.items() if k.startswith("htt_") or k.startswith("hst_")]
        out |= {
            f"{tag}N": str(r["n"]),
            f"{tag}Naive": dec(ame["naive"]["estimate"]),
            f"{tag}Hst": dec(ame["hst"]["estimate"]),
            f"{tag}HstLow": dec(ame["hst"]["low"]),
            f"{tag}HstHigh": dec(ame["hst"]["high"]),
            f"{tag}ThermalMin": dec(min(thermal)),
            f"{tag}ThermalMax": dec(max(thermal)),
            f"{tag}Rsq": dec(r["r2_hst"], 3),
            f"{tag}Vif": thousands(r["max_vif"]),
            f"{tag}Temp": dec(r["temperature"]["T30"]["estimate"]),
            f"{tag}TempLow": dec(r["temperature"]["T30"]["low"]),
            f"{tag}TempHigh": dec(r["temperature"]["T30"]["high"]),
            f"{tag}Control": dec(r["negative_control"]["estimate"]),
            f"{tag}ControlLow": dec(r["negative_control"]["low"]),
            f"{tag}ControlHigh": dec(r["negative_control"]["high"]),
            f"{tag}PlaceboOk": str(ref["placebo_contains_zero"]),
            f"{tag}PlaceboTotal": str(ref["placebo_total"]),
            f"{tag}PlaceboMax": dec(max(abs(p["estimate"]) for p in ref["placebo"])),
            f"{tag}Early": dec(ref["period_2000_2006"]["estimate"]),
            f"{tag}EarlyLow": dec(ref["period_2000_2006"]["low"]),
            f"{tag}EarlyHigh": dec(ref["period_2000_2006"]["high"]),
            f"{tag}Late": dec(ref["period_2007_2012"]["estimate"]),
            f"{tag}LateLow": dec(ref["period_2007_2012"]["low"]),
            f"{tag}LateHigh": dec(ref["period_2007_2012"]["high"]),
            f"{tag}Noise": dec(abs(ref["random_cause"]["change_pct"])),
            f"{tag}Hist": dec(ref["history"]["estimate"]),
            f"{tag}HistChange": dec(abs(ref["history"]["change_pct"]), 0),
            f"{tag}Sustained": dec(ref["sustained"]["estimate"]),
            f"{tag}SustainedLow": dec(ref["sustained"]["low"]),
            f"{tag}SustainedHigh": dec(ref["sustained"]["high"]),
            f"{tag}Weeks": str(results["discovery"][sensor]["valid_weeks"]),
        }
    for key, scenario in results["simulation"]["scenarios"].items():
        tag = f"sim{key}"
        est = scenario["estimators"]
        out |= {f"{tag}Truth": dec(scenario["truth"]), f"{tag}Direct": dec(scenario["direct"])}
        for name, label in (("naive", "Naive"), ("first_coef", "First"), ("hst", "Hst"),
                            ("hst_t30", "HstT"), ("oracle_Th", "Oracle")):
            out[f"{tag}{label}"] = dec(est[name]["mean"])
            out[f"{tag}{label}Bias"] = dec(est[name]["bias_pct"], 0 if abs(est[name]["bias_pct"]) >= 10 else 1)
            if "coverage" in est[name]:
                out[f"{tag}{label}Cov"] = dec(100 * est[name]["coverage"], 0)
    placebos = [results["icold"][s]["refutations"] for s in ("cb2", "cb3")]
    total = sum(r["placebo_total"] for r in placebos)
    out |= {"placeboAll": str(total), "placeboFail": str(total - sum(r["placebo_contains_zero"] for r in placebos))}
    sim = results["simulation"]
    hell = results["hellgren"]
    out |= {
        "simReplicas": str(sim["n_replicas"]), "simCoverage": str(sim["n_coverage"]), "simBoot": str(sim["n_boot"]),
        "hellN": str(hell["n"]), "hellStep": str(hell["step_days"]), "hellRuns": str(hell["displacement_runs"]),
        "hellDamage": str(hell["damage_runs"]),
    }
    return out


def write_tex(numbers: dict[str, str], path: Path) -> None:
    lines = ["% Generado por `python -m causal_dams`. No editar a mano."]
    for key, value in sorted(numbers.items()):
        lines.append(f"\\newcommand{{\\{key}}}{{{value.replace('−', '\\ensuremath{-}')}}}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
