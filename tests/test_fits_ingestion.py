"""Tests for FITS catalog ingestion and canonical schema."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.table import Table

from tdf_dwarf.ingestion import CANONICAL_COLUMNS, canonicalize_schema, load_catalog


@pytest.fixture
def tiny_fits_path(tmp_path: Path) -> Path:
    table = Table()
    table["Name"] = ["GalA", "GalB"]
    table["M_V"] = [-10.0, -12.0]
    table["rh"] = [2.0, 3.0]
    table["sigma"] = [8.0, 10.0]
    table["FeH"] = [-2.0, -1.5]
    path = tmp_path / "tiny.fits"
    table.write(path, overwrite=True)
    return path


def test_fits_load_and_canonical_columns(tiny_fits_path: Path) -> None:
    config = {
        "ingestion": {
            "enabled": True,
            "format": "fits",
            "source_catalog": "test",
            "mass_to_light_ratio": 1.0,
        },
        "data": {"preserve_extra_columns": False},
    }
    df = load_catalog(tiny_fits_path, config)

    for col in CANONICAL_COLUMNS:
        assert col in df.columns

    assert len(df) == 2
    assert df["galaxy_name"].tolist() == ["GalA", "GalB"]
    assert df["source_catalog"].iloc[0] == "test"
    assert bool(df["is_visible"].all())


def test_luminosity_derived_from_mv(tiny_fits_path: Path) -> None:
    config = {
        "ingestion": {
            "source_catalog": "test",
            "mass_to_light_ratio": 1.0,
        },
    }
    raw = Table.read(tiny_fits_path).to_pandas()
    from tdf_dwarf.ingestion import normalize_column_names

    normalized, _ = normalize_column_names(raw, log_unmapped=False)
    df = canonicalize_schema(normalized, config)

    expected = 10 ** ((4.83 - (-10.0)) / 2.5)
    assert df["luminosity_lsun"].iloc[0] == pytest.approx(expected)
    assert np.isfinite(df["stellar_mass_msun"].iloc[0])


def test_lvdb_column_aliases_normalize() -> None:
    from tdf_dwarf.ingestion import normalize_column_names

    raw = pd.DataFrame(
        {
            "object_name": ["DwarfA"],
            "D": [100.0],
            "rhalf_pc": [50.0],
            "sigma_v": [9.0],
            "M_star": [1e6],
            "[Fe/H]": [-2.1],
        }
    )
    normalized, _ = normalize_column_names(raw, log_unmapped=False)
    assert "galaxy_name" in normalized.columns
    assert "distance_kpc" in normalized.columns
    assert "half_light_radius_pc" in normalized.columns
    assert "velocity_dispersion_kms" in normalized.columns
    assert "stellar_mass_msun" in normalized.columns
    assert "metallicity_feh" in normalized.columns


def test_missing_numeric_columns_filled_with_nan(tmp_path: Path) -> None:
    table = Table()
    table["Name"] = ["OnlyName"]
    path = tmp_path / "minimal.fits"
    table.write(path, overwrite=True)

    config = {"ingestion": {"source_catalog": "test", "mass_to_light_ratio": 1.0}}
    df = load_catalog(path, config)

    assert pd.isna(df["velocity_dispersion_kms"].iloc[0])
    assert pd.isna(df["half_light_radius_pc"].iloc[0])
    assert bool(df["is_visible"].iloc[0]) is True
