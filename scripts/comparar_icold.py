"""Compara el CSV de Canari con el libro diario del Tema A de ICOLD 2022.

El libro es ``ThemeA_data_fmt03.xlsx``, dentro del zip público del taller.
Con ``--fmt01`` también contrasta ese libro con la serie original
``ThemeA_data_fmt01.xlsx``, que es la que la formulación cuenta en la tabla 1.

No descarga nada, no escribe resultados y no copia datos crudos.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import pandas as pd
from python_calamine import CalamineWorkbook

PAIRS = (
    ("cb2", "CB2_236_196"),
    ("cb3", "CB3_195_161"),
    ("water level", "Water_Level"),
    ("temperature a", "Ta"),
    ("temperature b", "Tb"),
)
FMT01_SHEETS = (
    ("CB2_236_196", "CB2_236_196", "CB2_236_196"),
    ("CB3_195_161", "CB3_195_161", "CB3_195_161"),
    ("Water_level", "Water_Level", "Water_Level"),
    ("Ta", "Ta", "Ta"),
    ("Tb", "Tb", "Tb"),
)
TOLERANCES = (0.0, 1e-9, 1e-6, 1e-3, 1e-2)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_workbook(path: Path, sheet: str) -> pd.DataFrame:
    rows = CalamineWorkbook.from_path(str(path)).get_sheet_by_name(sheet).to_python()
    frame = pd.DataFrame(rows[1:], columns=rows[0])
    frame["Date"] = pd.to_datetime(frame["Date"])
    return frame.set_index("Date").sort_index()


def load_fmt03(path: Path) -> pd.DataFrame:
    frame = load_workbook(path, "Sheet1")
    for column in frame.columns:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame.index = frame.index.normalize()
    return frame


def load_csv(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, parse_dates=["DateTime"], na_values=["NaN"])
    frame = frame.set_index("DateTime").sort_index()
    frame.index = frame.index.normalize()
    return frame


def load_fmt01_series(path: Path, sheet: str, column: str) -> pd.Series:
    frame = load_workbook(path, sheet)
    values = pd.to_numeric(frame[column], errors="coerce").dropna()
    values.index = pd.to_datetime(values.index)
    return values.sort_index()


def report_pair(csv: pd.DataFrame, book: pd.DataFrame, left: str, right: str, tolerance: float) -> bool:
    both = csv.index.intersection(book.index)
    observed = csv.loc[both, left]
    official = book.loc[both, right]
    both_present = observed.notna() & official.notna()
    only_csv = int((observed.notna() & official.isna()).sum())
    only_book = int((observed.isna() & official.notna()).sum())
    gap = (observed[both_present] - official[both_present]).abs()
    print(f"\n{left} frente a {right}")
    print(f"  no nulos en común: {int(both_present.sum())}")
    print(f"  solo en el CSV: {only_csv}")
    print(f"  solo en fmt03: {only_book}")
    if gap.empty:
        print("  sin pares numéricos")
        return only_csv == 0 and only_book == 0
    print(f"  diferencia absoluta máxima: {float(gap.max()):.3e}")
    print(f"  diferencia absoluta media: {float(gap.mean()):.3e}")
    for limit in TOLERANCES:
        print(f"  pares con |diferencia| > {limit:g}: {int((gap > limit).sum())}")
    over = gap[gap > tolerance].sort_values(ascending=False).head(5)
    for stamp, value in over.items():
        print(
            f"  ejemplo {stamp.date().isoformat()}: "
            f"csv={float(observed.loc[stamp]):.10g} "
            f"fmt03={float(official.loc[stamp]):.10g} "
            f"|diferencia|={float(value):.3e}"
        )
    return only_csv == 0 and only_book == 0 and bool((gap <= tolerance).all())


def _lista(values) -> str:
    return "[" + ", ".join(f"{float(item):.10g}" for item in values) + "]"


def report_fmt01(path: Path, book: pd.DataFrame) -> None:
    print("\nSerie original fmt01, promedio diario frente a fmt03")
    for sheet, column, target in FMT01_SHEETS:
        series = load_fmt01_series(path, sheet, column)
        days = series.index.normalize()
        per_day = days.value_counts()
        multi = per_day[per_day > 1]
        daily = series.groupby(days).mean()
        official = book[target].dropna()
        common = daily.index.intersection(official.index)
        gap = (daily.loc[common] - official.loc[common]).abs()
        print(f"\n{sheet}")
        print(f"  lecturas no nulas: {len(series)}")
        print(f"  días distintos: {int(per_day.size)}")
        print(f"  días con más de una lectura: {len(multi)}")
        print(f"  lecturas de más respecto del día: {int((per_day - 1).clip(lower=0).sum())}")
        print(f"  no nulos en fmt03: {len(official)}")
        print(f"  días solo en el promedio de fmt01: {len(daily.index.difference(official.index))}")
        print(f"  días solo en fmt03: {len(official.index.difference(daily.index))}")
        if not gap.empty:
            print(f"  |promedio diario − fmt03| máximo: {float(gap.max()):.3e}")
            for limit in (0.0, 1e-9, 1e-6, 1e-4, 1e-3):
                print(f"  días con |diferencia| > {limit:g}: {int((gap > limit).sum())}")
            largest = gap[gap > 1e-9].sort_values(ascending=False).head(3)
            for day, value in largest.items():
                readings = series[days == day]
                print(
                    f"  mayor residuo {day.date().isoformat()}: "
                    f"lecturas={_lista(readings)} "
                    f"promedio={float(daily.loc[day]):.10g} "
                    f"fmt03={float(book.loc[day, target]):.10g} "
                    f"|diferencia|={float(value):.3e}"
                )
        shown = 0
        for day in multi.sort_index().index:
            if shown == 3:
                break
            readings = series[days == day]
            print(
                f"  ejemplo {day.date().isoformat()}: "
                f"lecturas={_lista(readings)} "
                f"promedio={float(daily.loc[day]):.10g} "
                f"fmt03={float(book.loc[day, target]):.10g}"
            )
            shown += 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, required=True, help="CSV de Canari, icold_2022.csv")
    parser.add_argument("--fmt03", type=Path, required=True, help="ThemeA_data_fmt03.xlsx")
    parser.add_argument("--fmt01", type=Path, help="ThemeA_data_fmt01.xlsx, opcional")
    parser.add_argument("--tolerancia", type=float, default=0.0, help="Umbral absoluto para dar por coincidentes dos valores")
    args = parser.parse_args()

    csv = load_csv(args.csv)
    book = load_fmt03(args.fmt03)
    print(f"csv sha256 {sha256_file(args.csv)}")
    print(f"fmt03 sha256 {sha256_file(args.fmt03)}")
    print(f"filas csv {len(csv)} fmt03 {len(book)}")
    print(f"csv {csv.index.min().date().isoformat()} a {csv.index.max().date().isoformat()}")
    print(f"fmt03 {book.index.min().date().isoformat()} a {book.index.max().date().isoformat()}")
    print(f"mismas fechas: {set(csv.index) == set(book.index)}")
    print(f"fechas solo en el CSV: {len(set(csv.index) - set(book.index))}")
    print(f"fechas solo en fmt03: {len(set(book.index) - set(csv.index))}")
    print(f"índice duplicado csv: {int(csv.index.duplicated().sum())} fmt03: {int(book.index.duplicated().sum())}")
    print(f"tolerancia absoluta: {args.tolerancia:g}")

    agreed = set(csv.index) == set(book.index)
    agreed = not csv.index.has_duplicates and not book.index.has_duplicates and agreed
    for left, right in PAIRS:
        agreed = report_pair(csv, book, left, right, args.tolerancia) and agreed
    if args.fmt01 is not None:
        report_fmt01(args.fmt01, book)
    print("\nresultado:", "coinciden" if agreed else "hay diferencias")
    return 0 if agreed else 1


if __name__ == "__main__":
    sys.exit(main())
