"""Modelo HST y efecto medio marginal (AME) con bootstrap por año calendario."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from causal_dams.data import START

N_POLY = 4
DELTA = 0.05


@dataclass(frozen=True)
class Spec:
    """Conjunto de ajuste: qué términos acompañan al polinomio en ``h``."""

    season: bool = True
    time: bool = True
    temp: str | None = None
    extra: str | None = None

    @property
    def temp_index(self) -> int:
        return 1 + N_POLY + 4 * self.season + 2 * self.time

    @property
    def extra_index(self) -> int:
        return self.temp_index + (self.temp is not None)


@dataclass(frozen=True)
class Scale:
    """Normalización del nivel: ``z = (h - h0) / span``."""

    h0: float
    span: float

    @classmethod
    def of(cls, h: pd.Series | np.ndarray) -> "Scale":
        values = np.asarray(h, dtype=float)
        return cls(float(values.min()), float(values.max() - values.min()))


def harmonics(index: pd.DatetimeIndex) -> np.ndarray:
    s = 2 * np.pi * index.day_of_year.values / 365.25
    return np.c_[np.cos(s), np.sin(s), np.cos(2 * s), np.sin(2 * s)]


def design(frame: pd.DataFrame, scale: Scale, spec: Spec, h: np.ndarray | None = None) -> np.ndarray:
    level = frame["h"].to_numpy(dtype=float) if h is None else h
    z = (level - scale.h0) / scale.span
    columns: list[np.ndarray] = [np.ones(len(frame)), z, z**2, z**3, z**4]
    if spec.season:
        columns += list(harmonics(frame.index).T)
    if spec.time:
        t = (frame.index - START).days.values / 365.25 + 1
        columns += [t, np.log(t)]
    if spec.temp:
        columns.append(frame[spec.temp].to_numpy(dtype=float))
    if spec.extra:
        columns.append(frame[spec.extra].to_numpy(dtype=float))
    return np.column_stack(columns)


def solve(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    return np.linalg.lstsq(X, y, rcond=None)[0]


class Model:
    """Matrices precalculadas de una especificación, para remuestrear rápido."""

    def __init__(self, frame: pd.DataFrame, scale: Scale, spec: Spec, h: np.ndarray | None = None):
        level = frame["h"].to_numpy(dtype=float) if h is None else h
        self.spec = spec
        self.scale = scale
        self.y = frame["y"].to_numpy(dtype=float)
        self.X = design(frame, scale, spec, level)
        self.dX = (design(frame, scale, spec, level + DELTA) - design(frame, scale, spec, level - DELTA)) / (2 * DELTA)
        self.years = frame.index.year.to_numpy()

    def coef(self, rows: np.ndarray | None = None) -> np.ndarray:
        if rows is None:
            return solve(self.X, self.y)
        return solve(self.X[rows], self.y[rows])

    def ame(self, rows: np.ndarray | None = None) -> float:
        beta = self.coef(rows)
        slope = self.dX if rows is None else self.dX[rows]
        return float(np.mean(slope @ beta))

    def r2(self) -> float:
        residual = self.y - self.X @ self.coef()
        return float(1 - np.var(residual) / np.var(self.y))


def year_draws(years: np.ndarray, n: int, seed: int = 7) -> list[np.ndarray]:
    """Índices de cada réplica: años completos remuestreados con reposición."""
    rng = np.random.default_rng(seed)
    unique = pd.unique(years)
    groups = {year: np.flatnonzero(years == year) for year in unique}
    return [np.concatenate([groups[y] for y in rng.choice(unique, len(unique))]) for _ in range(n)]


def boot(statistic, years: np.ndarray, n: int = 400, seed: int = 7) -> tuple[np.ndarray, np.ndarray]:
    """Devuelve (percentiles 2,5 y 97,5; réplicas)."""
    draws = np.array([statistic(rows) for rows in year_draws(years, n, seed)])
    return np.percentile(draws, [2.5, 97.5], axis=0), draws


def marginal_curve(model: Model, grid: np.ndarray, rows: np.ndarray | None = None) -> np.ndarray:
    """Pendiente dy/dh (mm/m) del polinomio en cada nivel de ``grid``."""
    beta = model.coef(rows)[1:1 + N_POLY]
    z = (grid - model.scale.h0) / model.scale.span
    basis = np.column_stack([np.ones_like(z), 2 * z, 3 * z**2, 4 * z**3])
    return basis @ beta / model.scale.span
