"""Tests for environment-aware τ analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.environment import (
    environment_augmented_baseline,
    environment_correlation_analysis,
    estimate_host_distance_proxy,
    infer_host_system,
    prepare_environment_table,
    run_environment_analysis,
    tidal_proxy,
)
from tdf_dwarf.structural_analysis import safe_log10


def _catalog() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "galaxy_name": ["Draco", "Segue_1", "M31_companion", "RandomDwarf"],
            "distance_kpc": [76.0, 23.0, 200.0, 500.0],
            "velocity_dispersion_kms": [10.0, 16.0, 8.0, 5.0],
            "half_light_radius_pc": [200.0, 30.0, 100.0, 150.0],
            "luminosity_lsun": [1e5, 1e4, 1e6, 1e7],
            "metallicity_feh": [-2.5, -2.4, -1.5, -2.0],
            "stellar_mass_msun": [1e5, 1e4, 1e6, 1e7],
            "Q_tau_dyn": [0.5, 2.0, 0.3, 0.1],
            "Q_tau_combined": [0.4, 0.8, 0.3, 0.2],
            "log_stellar_mass_msun": [5.0, 4.0, 6.0, 7.0],
            "log_luminosity_lsun": [5.0, 4.0, 6.0, 7.0],
            "log_half_light_radius_pc": [2.3, 1.5, 2.0, 2.2],
            "log_Q_tau_dyn": [-0.3, 0.3, -0.5, -1.0],
            "log_Q_tau_baryon": [0.5, 1.0, 0.2, 0.0],
            "log_Q_tau_combined": [-0.4, -0.1, -0.5, -0.7],
        }
    )


def _residuals() -> pd.DataFrame:
    rows = []
    for name in ["Draco", "Segue_1", "M31_companion"]:
        rows.append(
            {
                "galaxy_name": name,
                "family": "mass_metallicity",
                "residual_improvement": 0.15,
            }
        )
    return pd.DataFrame(rows)


def test_host_system_created() -> None:
    hosts = infer_host_system(_catalog())
    assert hosts.iloc[0] == "MW"
    assert hosts.iloc[1] == "MW"
    assert hosts.iloc[2] == "M31"
    assert hosts.iloc[3] == "Unknown"


def test_tidal_proxy_handles_nan_and_zero() -> None:
    df = estimate_host_distance_proxy(_catalog())
    df.loc[df["galaxy_name"] == "RandomDwarf", "host_distance_kpc"] = np.nan
    out = tidal_proxy(df)
    unknown = out[out["galaxy_name"] == "RandomDwarf"].iloc[0]
    assert np.isnan(unknown["tidal_tau_proxy"])
    assert np.isnan(unknown["log_tidal_tau_proxy"])

    mw = out[out["galaxy_name"] == "Draco"].iloc[0]
    assert np.isfinite(mw["tidal_tau_proxy"])
    assert mw["tidal_tau_proxy"] > 0
    assert np.isfinite(mw["log_tidal_tau_proxy"])


def test_tidal_proxy_zero_distance_safe() -> None:
    df = _catalog().iloc[:1].copy()
    df["host_system"] = "MW"
    df["host_distance_kpc"] = 0.0
    out = tidal_proxy(df)
    assert np.isfinite(out["tidal_tau_proxy"].iloc[0])


def test_environment_correlation_table_created() -> None:
    env_df = prepare_environment_table(_catalog(), _residuals())
    corr = environment_correlation_analysis(env_df)
    assert not corr.empty
    assert "variable" in corr.columns
    assert "pearson_r" in corr.columns


def test_model_comparison_table_created() -> None:
    n = 20
    rng = np.random.default_rng(1)
    cat = pd.DataFrame(
        {
            "galaxy_name": [f"Draco_{i}" for i in range(n)],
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
            "galaxy_name": cat["galaxy_name"],
            "family": "mass_metallicity",
            "residual_improvement": rng.uniform(-0.1, 0.3, n),
        }
    )
    env_df = prepare_environment_table(cat, res)
    models = environment_augmented_baseline(env_df)
    assert not models.empty
    assert "model_type" in models.columns
    assert "baseline" in set(models["model_type"])


def test_run_environment_analysis_writes_csvs(tmp_path) -> None:
    config = {
        "environment_analysis": {
            "correlation_table": "environment_tau_correlations.csv",
            "model_table": "environment_augmented_models.csv",
        }
    }
    result = run_environment_analysis(
        _catalog(),
        _residuals(),
        config,
        resolve_path=lambda p: tmp_path / p,
    )
    assert result["correlation_path"].exists()
    assert result["model_path"].exists()


def test_safe_log10_zero_tidal() -> None:
    assert np.isnan(safe_log10(pd.Series([0.0])).iloc[0])
