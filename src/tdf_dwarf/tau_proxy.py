"""τ-like coherence proxy quantities for dwarf galaxies."""

from __future__ import annotations

from typing import Mapping

import numpy as np
import pandas as pd

PROXY_COLUMNS = [
    "Q_tau_dyn",
    "Q_tau_baryon",
    "Q_tau_metal",
    "Q_tau_combined",
]


def _safe_radius(radius_pc: pd.Series, min_radius_pc: float) -> pd.Series:
    return np.maximum(radius_pc.astype(float), min_radius_pc)


def compute_Q_tau_dyn(
    velocity_dispersion_kms: pd.Series,
    half_light_radius_pc: pd.Series,
    min_radius_pc: float = 1.0,
) -> pd.Series:
    """Dynamical τ proxy: σ² / R_half."""
    r = _safe_radius(half_light_radius_pc, min_radius_pc)
    sigma = velocity_dispersion_kms.astype(float)
    return (sigma ** 2) / r


def compute_Q_tau_baryon(
    stellar_mass_msun: pd.Series,
    half_light_radius_pc: pd.Series,
    min_radius_pc: float = 1.0,
) -> pd.Series:
    """Baryonic τ proxy: M_* / R_half²."""
    r = _safe_radius(half_light_radius_pc, min_radius_pc)
    mass = stellar_mass_msun.astype(float)
    return mass / (r ** 2)


def compute_Q_tau_metal(
    metallicity_feh: pd.Series,
    velocity_dispersion_kms: pd.Series,
    half_light_radius_pc: pd.Series,
    min_radius_pc: float = 1.0,
) -> pd.Series:
    """Metallicity-weighted τ proxy: |Fe/H| × σ / R_half."""
    r = _safe_radius(half_light_radius_pc, min_radius_pc)
    feh = metallicity_feh.astype(float)
    sigma = velocity_dispersion_kms.astype(float)
    return np.abs(feh) * sigma / r


def _min_max_normalize(series: pd.Series) -> pd.Series:
    lo, hi = series.min(), series.max()
    if hi == lo or not np.isfinite(hi):
        return pd.Series(0.0, index=series.index)
    return (series - lo) / (hi - lo)


def compute_Q_tau_combined(
    q_dyn: pd.Series,
    q_baryon: pd.Series,
    q_metal: pd.Series,
    weights: Mapping[str, float] | None = None,
) -> pd.Series:
    """Normalized weighted combination of individual τ proxies."""
    default_weights = {
        "Q_tau_dyn": 0.4,
        "Q_tau_baryon": 0.35,
        "Q_tau_metal": 0.25,
    }
    w = {**default_weights, **(weights or {})}
    total_w = sum(w.values())
    if total_w <= 0:
        raise ValueError("Combined proxy weights must sum to a positive value.")

    norm_dyn = _min_max_normalize(q_dyn)
    norm_baryon = _min_max_normalize(q_baryon)
    norm_metal = _min_max_normalize(q_metal)

    combined = (
        w["Q_tau_dyn"] * norm_dyn
        + w["Q_tau_baryon"] * norm_baryon
        + w["Q_tau_metal"] * norm_metal
    )
    return combined / total_w


def add_tau_proxies(
    df: pd.DataFrame,
    min_radius_pc: float = 1.0,
    weights: Mapping[str, float] | None = None,
) -> pd.DataFrame:
    """Append all τ proxy columns to a catalog dataframe."""
    out = df.copy()
    out["Q_tau_dyn"] = compute_Q_tau_dyn(
        out["velocity_dispersion_kms"],
        out["half_light_radius_pc"],
        min_radius_pc=min_radius_pc,
    )
    out["Q_tau_baryon"] = compute_Q_tau_baryon(
        out["stellar_mass_msun"],
        out["half_light_radius_pc"],
        min_radius_pc=min_radius_pc,
    )
    if "metallicity_feh" in out.columns:
        out["Q_tau_metal"] = compute_Q_tau_metal(
            out["metallicity_feh"],
            out["velocity_dispersion_kms"],
            out["half_light_radius_pc"],
            min_radius_pc=min_radius_pc,
        )
    else:
        out["Q_tau_metal"] = np.nan

    out["Q_tau_combined"] = compute_Q_tau_combined(
        out["Q_tau_dyn"],
        out["Q_tau_baryon"],
        out["Q_tau_metal"],
        weights=weights,
    )
    return out
