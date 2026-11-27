"""Comando único: ``python -m causal_dams`` reproduce resultados, figuras, notebook y PDF."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

from causal_dams import analysis, data, figures, numbers, simulation

ROOT = Path(__file__).resolve().parents[2]


def compute(raw_dir: Path) -> dict:
    icold_path = data.fetch(data.ICOLD_URL, raw_dir / data.ICOLD_FILENAME, data.ICOLD_SHA256)
    hellgren_path = data.fetch(data.HELLGREN_URL, raw_dir / data.HELLGREN_FILENAME, data.HELLGREN_SHA256)
    raw = data.load_icold(icold_path)
    icold, found = {}, {}
    for sensor in analysis.SENSORS:
        print(f"ICOLD {sensor}...", flush=True)
        icold[sensor], _ = analysis.analyse_sensor(raw, sensor)
        found[sensor] = analysis.discovery(raw, sensor, pd.Timestamp(icold[sensor]["last"]))
    print("Hellgren...", flush=True)
    hellgren = analysis.audit_hellgren(data.load_hellgren(hellgren_path))
    print("Simulación (unos 2 minutos)...", flush=True)
    return {"icold": icold, "discovery": found, "hellgren": hellgren, "simulation": simulation.run()}


def run_notebook() -> None:
    subprocess.run([sys.executable, "-m", "jupyter", "nbconvert", "--to", "notebook", "--execute", "--inplace",
                    "--ExecutePreprocessor.timeout=600", str(ROOT / "notebooks" / "recorrido.ipynb")],
                   check=True, cwd=ROOT,
                   # El kernel ejecuta "python": debe resolver al del entorno actual.
                   env={**os.environ, "JUPYTER_PATH": str(Path(sys.prefix) / "share" / "jupyter"),
                        "PATH": str(Path(sys.executable).parent) + os.pathsep + os.environ.get("PATH", "")})


def build_pdf() -> None:
    for _ in range(2):
        subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", "inferencia_causal_presas.tex"],
                       check=True, cwd=ROOT / "docs", stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "data" / "raw")
    parser.add_argument("--skip-notebook", action="store_true")
    parser.add_argument("--skip-pdf", action="store_true")
    args = parser.parse_args()

    results = compute(args.raw_dir)
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    (out / "results.json").write_text(json.dumps(results, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    cited = numbers.collect(results)
    (out / "numeros.json").write_text(json.dumps(cited, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    numbers.write_tex(cited, ROOT / "docs" / "numeros.tex")
    figures.make_all(results, out / "figures")
    if not args.skip_notebook:
        run_notebook()
    if not args.skip_pdf:
        build_pdf()
    print("Listo: results/, docs/numeros.tex" + ("" if args.skip_pdf else ", docs/inferencia_causal_presas.pdf"))


if __name__ == "__main__":
    main()
