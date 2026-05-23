"""Tests for LVDB catalog validation."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from tdf_dwarf.lvdb_validation import validate_lvdb_catalog, write_validation_summary


def _lvdb_config() -> dict:
    return {
        "ingestion": {
            "enabled": True,
            "format": "csv",
            "source_catalog": "LVDB",
            "mass_to_light_ratio": 1.0,
        },
        "data": {"preserve_extra_columns": True},
    }


def test_validation_counts_on_tiny_csv(tmp_path: Path) -> None:
    csv_path = tmp_path / "lvdb_catalog.csv"
    pd.DataFrame(
        {
            "galaxy_name": ["A", "B", "C", "D"],
            "distance_kpc": [50.0, 60.0, 70.0, 80.0],
            "stellar_mass_msun": [1e6, 2e6, 3e6, 4e6],
            "half_light_radius_pc": [100.0, 200.0, 300.0, 400.0],
            "velocity_dispersion_kms": [8.0, 9.0, 10.0, None],
            "luminosity_lsun": [1e6, None, 3e6, 4e6],
        }
    ).to_csv(csv_path, index=False)

    result = validate_lvdb_catalog(csv_path, _lvdb_config())
    assert not result["skipped"]
    assert result["total_rows"] == 4
    assert result["n_velocity_dispersion"] == 3
    assert result["n_half_light_radius"] == 4
    assert result["n_luminosity_or_mass"] == 4
    assert result["n_dynamical_usable"] == 3
    assert result["ok"] is False  # need >= 5 for ok

    out = write_validation_summary(result, tmp_path / "summary.csv")
    assert out.exists()
    summary = pd.read_csv(out)
    assert int(summary.loc[summary["metric"] == "total_rows", "count"].iloc[0]) == 4
    assert (
        int(
            summary.loc[
                summary["metric"] == "rows_usable_for_dynamical_compactness", "count"
            ].iloc[0]
        )
        == 3
    )


def test_validation_ok_when_enough_dynamical_rows(tmp_path: Path) -> None:
    rows = {
        "galaxy_name": [f"G{i}" for i in range(6)],
        "distance_kpc": [40.0] * 6,
        "stellar_mass_msun": [1e6] * 6,
        "half_light_radius_pc": [80.0] * 6,
        "velocity_dispersion_kms": [7.0 + i * 0.1 for i in range(6)],
    }
    path = tmp_path / "ok.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    result = validate_lvdb_catalog(path, _lvdb_config())
    assert result["n_dynamical_usable"] == 6
    assert result["ok"] is True


def test_missing_lvdb_file_does_not_crash(tmp_path: Path) -> None:
    missing = tmp_path / "no_lvdb.csv"
    result = validate_lvdb_catalog(missing)
    assert result["skipped"]
    assert not result["ok"]
    assert "not found" in result["message"].lower()
    write_validation_summary(result, tmp_path / "summary.csv")
    assert (tmp_path / "summary.csv").exists()


def test_lvdb_column_aliases_via_ingestion(tmp_path: Path) -> None:
    path = tmp_path / "aliases.csv"
    pd.DataFrame(
        {
            "object_name": ["DwarfX"],
            "D": [90.0],
            "rhalf_pc": [120.0],
            "sigma_v": [6.5],
            "M_star": [5e5],
        }
    ).to_csv(path, index=False)
    result = validate_lvdb_catalog(path, _lvdb_config())
    assert result["n_dynamical_usable"] == 1
    assert result["n_half_light_radius"] == 1
