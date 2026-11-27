"""Descarga verificada y carga de datos.

La carga de ICOLD y Hellgren sigue las ideas de ``exequiel-santucho/loadaware-ae``
(``docs/data.md`` y ``src/loadaware_ae/hellgren.py``). Los archivos nunca se commitean.
"""

from __future__ import annotations

import hashlib
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ICOLD_URL = "https://raw.githubusercontent.com/Bayes-Works/canari/main/data/icold2022/icold_2022.csv"
ICOLD_SHA256 = "4688ac19d01bd623d055cd0831a4853c7d734afabb73262fec7fc9c8d883914a"
ICOLD_FILENAME = "icold_2022.csv"

HELLGREN_URL = (
    "https://data.mendeley.com/public-files/datasets/fhf2n75spb/files/"
    "b7fccccb-b5ce-4bd4-a43b-45602698a61a/file_downloaded"
)
HELLGREN_SHA256 = "cf364c6ad9a80a65477de4b6211c596cb47338db5e3adadb2f28199196d348ef"
HELLGREN_FILENAME = "simulationDatav2.xls"

START = pd.Timestamp("2000-01-01")
THERMAL_WINDOWS = (7, 15, 30, 60, 90)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch(url: str, dest: Path, expected: str) -> Path:
    """Descarga ``url`` si hace falta y exige el SHA-256 esperado."""
    dest = Path(dest)
    if dest.exists():
        found = sha256_file(dest)
        if found != expected:
            raise ValueError(f"SHA-256 de {dest} es {found}; se esperaba {expected}.")
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    partial = dest.with_suffix(dest.suffix + ".part")
    request = urllib.request.Request(url, headers={"User-Agent": "causal-dams/0.1"})
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            partial.write_bytes(response.read())
        found = sha256_file(partial)
        if found != expected:
            raise ValueError(f"SHA-256 descargado es {found}; se esperaba {expected}.")
        partial.replace(dest)
    finally:
        if partial.exists():
            partial.unlink()
    return dest


def load_icold(path: Path) -> pd.DataFrame:
    """Serie diaria con cargas interpoladas (hasta 7 días) y variables derivadas."""
    raw = (
        pd.read_csv(path, parse_dates=["DateTime"], na_values=["NaN"])
        .set_index("DateTime")
        .sort_index()
        .rename(columns={"water level": "h", "temperature b": "T"})
    )
    raw = raw[~raw.index.duplicated()].asfreq("D")
    raw["h"] = raw["h"].interpolate(limit=7)
    raw["T"] = raw["T"].interpolate(limit=7)
    for window in THERMAL_WINDOWS:
        raw[f"T{window}"] = raw["T"].rolling(window, min_periods=int(0.8 * window)).mean()
    raw["h_lead60"] = raw["h"].shift(-60)
    raw["h_hist30"] = raw["h"].shift(1).rolling(30, min_periods=24).mean()
    return raw


def sensor_frame(raw: pd.DataFrame, sensor: str) -> pd.DataFrame:
    """Filas con lectura válida del péndulo, con la misma selección del piloto."""
    frame = raw[raw[sensor].notna()].rename(columns={sensor: "y"})
    frame = frame.dropna(subset=["y", "h", "T", "T90", "h_lead60"])
    return frame[frame.index >= START]


def load_hellgren(path: Path) -> pd.DataFrame:
    """Una fila por muestra de 14 días; desplazamientos en mm y temperaturas en °C."""
    raw = pd.read_excel(path, header=None, engine="calamine")
    names = [str(value) for value in raw.iloc[1, 1:14]]
    frame = raw.iloc[3:, :14].copy()
    frame.columns = ["timestamp", *names]
    frame["timestamp"] = pd.to_datetime(frame["timestamp"])
    for column in names:
        frame[column] = pd.to_numeric(frame[column], errors="coerce").astype(np.float64)
    return frame.sort_values("timestamp").reset_index(drop=True)
