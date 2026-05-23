"""Tests for Gaia/orbital-environment analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.orbits import (
    compute_orbital_tau_proxies,
    load_orbit_catalog,
    merge_orbit_catalog,
    orbit_environment_model_comparison,
    run_orbit_analysis,
)
from tdf_dwarf.environment import infer_host_system, prepare_environment_table


def _catalog() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "galaxy_name": ["Draco", "Sculptor", "M31_dwarf"],
            "distance_kpc": [76.0, 86.0, 200.0],
            "velocity_dispersion_kms": [10.0, 9.0, 8.0],
            "half_light_radius_pc": [200.0, 280.0, 100.0],
            "luminosity_lsun": [1e5, 2e6, 1e4],
            "metallicity_feh": [-2.5, -1.7, -2.0],
            "stellar_mass_msun": [1e5, 2e6, 1e4],
            "Q_tau_dyn": [0.5, 0.3, 0.2],
            "Q_tau_combined": [0.4, 0.35, 0.25],
            "log_stellar_mass_msun": [5.0, 6.3, 4.0],
            "log_luminosity_lsun": [5.0, 6.3, 4.0],
            "log_half_light_radius_pc": [2.3, 2.45, 2.0],
            "log_Q_tau_dyn": [-0.3, -0.52, -0.7],
            "log_Q_tau_baryon": [0.5, 0.2, 1.0],
            "log_Q_tau_combined": [-0.4, -0.46, -0.6],
        }
    )


def _residuals() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "galaxy_name": ["Draco", "Sculptor", "M31_dwarf"],
            "family": ["mass_metallicity"] * 3,
            "residual_improvement": [0.2, 0.1, -0.05],
        }
    )


def _orbit_csv(tmp_path) -> pd.DataFrame:
    path = tmp_path / "orbits.csv"
    pd.DataFrame(
        {
            "galaxy_name": ["Draco", "Sculptor"],
            "galactocentric_distance_kpc": [76.0, 86.0],
            "pericenter_kpc": [19.0, 68.0],
            "apocenter_kpc": [90.0, 90.0],
            "eccentricity": [0.65, 0.14],
            "proper_motion_quality": ["high", "high"],
            "orbit_source": ["test", "test"],
        }
    ).to_csv(path, index=False)
    return path


def test_missing_orbit_csv_does_not_fail(tmp_path) -> None:
    df, msg = load_orbit_catalog(tmp_path / "missing.csv")
    assert df.empty
    assert "not found" in msg.lower()


def test_merge_normalized_names(tmp_path) -> None:
    cat = prepare_environment_table(_catalog(), _residuals())
    orbit_path = _orbit_csv(tmp_path)
    orbit_df, _ = load_orbit_catalog(orbit_path)
    merged = merge_orbit_catalog(cat, orbit_df)
    draco = merged[merged["galaxy_name"].astype(str).str.contains("Draco")].iloc[0]
    assert draco["has_orbit_data"]
    assert draco["pericenter_kpc"] == pytest.approx(19.0)
    assert cat.loc[cat["galaxy_name"].astype(str).str.contains("Draco"), "distance_kpc"].iloc[
        0
    ] == pytest.approx(76.0)


def test_orbital_proxies_handle_nan_and_zero() -> None:
    cat = prepare_environment_table(_catalog(), _residuals())
    cat = merge_orbit_catalog(
        cat,
        pd.DataFrame(
            {
                "galaxy_name": ["Draco"],
                "galactocentric_distance_kpc": [76.0],
                "pericenter_kpc": [0.0],
                "apocenter_kpc": [90.0],
                "eccentricity": [0.5],
                "proper_motion_quality": ["high"],
                "orbit_source": ["test"],
            }
        ),
    )
    out = compute_orbital_tau_proxies(cat)
    row = out[out["galaxy_name"].astype(str).str.contains("Draco")].iloc[0]
    assert np.isfinite(row["orbital_tidal_tau_proxy"])
    assert row["orbital_tidal_tau_proxy"] > 0

    cat2 = out[out["galaxy_name"].astype(str).str.contains("M31")].iloc[0]
    assert np.isnan(cat2["orbital_tidal_tau_proxy"])


def test_model_comparison_skips_insufficient_orbit_data() -> None:
    cat = prepare_environment_table(_catalog(), _residuals())
    models = orbit_environment_model_comparison(cat)
    assert models.empty


def test_run_orbit_analysis_with_orbit_csv(tmp_path) -> None:
    n = 20
    rng = np.random.default_rng(2)
    names = [f"Draco_{i}" for i in range(n)]
    cat = pd.DataFrame(
        {
            "galaxy_name": names,
            "distance_kpc": rng.uniform(20, 100, n),
            "velocity_dispersion_kms": rng.uniform(5, 15, n),
            "half_light_radius_pc": rng.uniform(50, 300, n),
            "luminosity_lsun": 10 ** rng.uniform(4, 6, n),
            "metallicity_feh": rng.uniform(-2.5, -1.5, n),
            "stellar_mass_msun": 10 ** rng.uniform(4, 6, n),
            "Q_tau_dyn": rng.uniform(0.1, 2, n),
            "Q_tau_combined": rng.uniform(0.1, 1, n),
            "log_stellar_mass_msun": rng.uniform(4, 6, n),
            "log_luminosity_lsun": rng.uniform(4, 6, n),
            "log_half_light_radius_pc": rng.uniform(1.7, 2.5, n),
            "log_Q_tau_dyn": rng.uniform(-1, 0.5, n),
            "log_Q_tau_baryon": rng.uniform(0, 2, n),
            "log_Q_tau_combined": rng.uniform(-1, 0.5, n),
        }
    )
    res = pd.DataFrame(
        {
            "galaxy_name": names,
            "family": "mass_metallicity",
            "residual_improvement": rng.uniform(-0.1, 0.3, n),
        }
    )
    orbit_path = tmp_path / "orbits.csv"
    pd.DataFrame(
        {
            "galaxy_name": names,
            "galactocentric_distance_kpc": rng.uniform(20, 100, n),
            "pericenter_kpc": rng.uniform(10, 80, n),
            "apocenter_kpc": rng.uniform(50, 150, n),
            "eccentricity": rng.uniform(0.1, 0.8, n),
            "proper_motion_quality": ["high"] * n,
            "orbit_source": ["test"] * n,
        }
    ).to_csv(orbit_path, index=False)

    config = {
        "orbit_analysis": {
            "orbit_csv": "orbits.csv",
            "correlation_table": "orbital_tau_correlations.csv",
            "model_table": "orbital_environment_models.csv",
        }
    }
    result = run_orbit_analysis(
        cat,
        res,
        config,
        resolve_path=lambda p: tmp_path / p,
    )
    assert not result["skipped"]
    assert result["correlation_path"].exists()
    assert result["model_path"].exists()
    assert "environment_tau_combined" in result["dataframe"].columns
