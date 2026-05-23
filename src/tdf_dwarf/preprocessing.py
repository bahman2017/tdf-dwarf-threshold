"""Clean and validate dwarf catalog inputs."""

from __future__ import annotations

from typing import Iterable

import numpy as np
import pandas as pd

REQUIRED_COLUMNS = [
    "galaxy_name",
    "half_light_radius_pc",
    "velocity_dispersion_kms",
    "stellar_mass_msun",
]


def clean_catalog(
    df: pd.DataFrame,
    drop_missing: Iterable[str] | None = None,
    min_radius_pc: float = 1.0,
) -> pd.DataFrame:
    """Drop invalid rows and enforce minimum structural scales.

    Parameters
    ----------
    df
        Input catalog.
    drop_missing
        Columns that must be non-null; rows with any missing value are dropped.
    min_radius_pc
        Floor applied to ``half_light_radius_pc`` to avoid division by zero.

    Returns
    -------
    pd.DataFrame
        Cleaned catalog (copy).
    """
    out = df.copy()
    missing_cols = [c for c in REQUIRED_COLUMNS if c not in out.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    if drop_missing:
        out = out.dropna(subset=list(drop_missing))

    out["half_light_radius_pc"] = np.maximum(
        out["half_light_radius_pc"].astype(float),
        float(min_radius_pc),
    )
    return out.reset_index(drop=True)
