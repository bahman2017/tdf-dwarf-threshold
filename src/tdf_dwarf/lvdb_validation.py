"""Validate LVDB catalog files before replication pipeline runs."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from tdf_dwarf.ingestion import CatalogNotFoundError, load_catalog

DYNAMICAL_REQUIRED = (
    "velocity_dispersion_kms",
    "half_light_radius_pc",
    "stellar_mass_msun",
)

DEFAULT_LVDB_CONFIG: dict[str, Any] = {
    "ingestion": {
        "enabled": True,
        "format": "csv",
        "source_catalog": "LVDB",
        "mass_to_light_ratio": 1.0,
    },
    "data": {"preserve_extra_columns": True},
}


def _count_nonnull(df: pd.DataFrame, column: str) -> int:
    if column not in df.columns:
        return 0
    return int(pd.to_numeric(df[column], errors="coerce").notna().sum())


def _mask_luminosity_or_mass(df: pd.DataFrame) -> pd.Series:
    lum = (
        pd.to_numeric(df.get("luminosity_lsun"), errors="coerce")
        if "luminosity_lsun" in df.columns
        else pd.Series(np.nan, index=df.index)
    )
    mass = (
        pd.to_numeric(df.get("stellar_mass_msun"), errors="coerce")
        if "stellar_mass_msun" in df.columns
        else pd.Series(np.nan, index=df.index)
    )
    abs_mag = (
        pd.to_numeric(df.get("abs_mag_v"), errors="coerce")
        if "abs_mag_v" in df.columns
        else pd.Series(np.nan, index=df.index)
    )
    return lum.notna() | mass.notna() | abs_mag.notna()


def _mask_dynamical_usable(df: pd.DataFrame) -> pd.Series:
    mask = pd.Series(True, index=df.index)
    for col in DYNAMICAL_REQUIRED:
        if col not in df.columns:
            return pd.Series(False, index=df.index)
        mask &= pd.to_numeric(df[col], errors="coerce").notna()
    return mask


def validate_lvdb_catalog(
    catalog_path: str | Path,
    config: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """
    Load and validate ``data/raw/lvdb_catalog.csv`` for replication readiness.

    Returns summary metrics and a one-column summary table suitable for CSV export.
    """
    path = Path(catalog_path)
    cfg = config if config is not None else DEFAULT_LVDB_CONFIG

    if not path.exists():
        msg = f"LVDB catalog not found: {path}"
        empty = pd.DataFrame([{"metric": "status", "value": "missing_file", "count": 0}])
        return {
            "ok": False,
            "skipped": True,
            "message": msg,
            "catalog_path": path,
            "summary": empty,
        }

    try:
        df = load_catalog(path, cfg)
    except CatalogNotFoundError as exc:
        empty = pd.DataFrame([{"metric": "status", "value": "load_error", "count": 0}])
        return {
            "ok": False,
            "skipped": True,
            "message": str(exc),
            "catalog_path": path,
            "summary": empty,
        }

    total = len(df)
    n_sigma = _count_nonnull(df, "velocity_dispersion_kms")
    n_rh = _count_nonnull(df, "half_light_radius_pc")
    n_lum_mass = int(_mask_luminosity_or_mass(df).sum())
    n_dyn = int(_mask_dynamical_usable(df).sum())

    summary = pd.DataFrame(
        [
            {"metric": "total_rows", "value": "", "count": total},
            {"metric": "rows_with_velocity_dispersion_kms", "value": "", "count": n_sigma},
            {"metric": "rows_with_half_light_radius_pc", "value": "", "count": n_rh},
            {"metric": "rows_with_luminosity_or_stellar_mass", "value": "", "count": n_lum_mass},
            {"metric": "rows_usable_for_dynamical_compactness", "value": "", "count": n_dyn},
            {
                "metric": "status",
                "value": "ok" if n_dyn >= 5 else "insufficient_dynamical_rows",
                "count": n_dyn,
            },
        ]
    )

    return {
        "ok": n_dyn >= 5,
        "skipped": False,
        "message": "",
        "catalog_path": path,
        "dataframe": df,
        "total_rows": total,
        "n_velocity_dispersion": n_sigma,
        "n_half_light_radius": n_rh,
        "n_luminosity_or_mass": n_lum_mass,
        "n_dynamical_usable": n_dyn,
        "summary": summary,
    }


def write_validation_summary(
    result: dict[str, Any],
    output_path: str | Path,
) -> Path:
    """Write validation summary CSV."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    result.get("summary", pd.DataFrame()).to_csv(out, index=False)
    return out
