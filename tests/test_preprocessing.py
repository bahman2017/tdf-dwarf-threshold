"""Tests for catalog preprocessing."""

import pandas as pd

from tdf_dwarf.preprocessing import REQUIRED_COLUMNS, clean_catalog
from tdf_dwarf.tau_proxy import add_tau_proxies


def test_clean_catalog_keeps_required_columns() -> None:
    df = pd.DataFrame(
        {
            "galaxy_name": ["X"],
            "half_light_radius_pc": [50.0],
            "velocity_dispersion_kms": [8.0],
            "stellar_mass_msun": [1e5],
            "metallicity_feh": [-2.0],
            "is_visible": [1],
        }
    )
    cleaned = clean_catalog(df, drop_missing=["half_light_radius_pc"])
    with_tau = add_tau_proxies(cleaned)

    for col in REQUIRED_COLUMNS:
        assert col in with_tau.columns
    assert "Q_tau_dyn" in with_tau.columns
    assert len(with_tau) == 1


def test_drop_rows_with_missing_values() -> None:
    df = pd.DataFrame(
        {
            "galaxy_name": ["A", "B"],
            "half_light_radius_pc": [100.0, None],
            "velocity_dispersion_kms": [10.0, 5.0],
            "stellar_mass_msun": [1e5, 2e4],
        }
    )
    cleaned = clean_catalog(df, drop_missing=["half_light_radius_pc"])
    assert len(cleaned) == 1
    assert cleaned.iloc[0]["galaxy_name"] == "A"
