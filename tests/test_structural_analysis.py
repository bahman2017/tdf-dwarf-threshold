"""Tests for structural τ-correlation analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.structural_analysis import (
    add_log_columns,
    compute_partial_tau_correlations,
    compute_structural_tau_correlations,
    rank_structural_correlations,
    run_structural_analysis,
    safe_log10,
)


def test_safe_log10_handles_zero_and_negative() -> None:
    s = pd.Series([1.0, 10.0, 0.0, -2.0, np.nan])
    out = safe_log10(s)
    assert out.iloc[0] == pytest.approx(0.0)
    assert out.iloc[1] == pytest.approx(1.0)
    assert np.isnan(out.iloc[2])
    assert np.isnan(out.iloc[3])
    assert np.isnan(out.iloc[4])


def test_structural_correlation_table_created() -> None:
    n = 30
    rng = np.random.default_rng(42)
    df = pd.DataFrame(
        {
            "metallicity_feh": rng.normal(-2.0, 0.3, n),
            "luminosity_lsun": 10 ** rng.uniform(4, 7, n),
            "stellar_mass_msun": 10 ** rng.uniform(4, 7, n),
            "velocity_dispersion_kms": rng.uniform(3, 15, n),
            "half_light_radius_pc": rng.uniform(50, 500, n),
            "Q_tau_dyn": rng.uniform(0.1, 2.0, n),
            "Q_tau_baryon": rng.uniform(1, 50, n),
            "Q_tau_metal": rng.uniform(0.01, 0.5, n),
            "Q_tau_combined": rng.uniform(0.1, 1.0, n),
        }
    )
    corr = compute_structural_tau_correlations(df)
    ranked = rank_structural_correlations(corr)
    assert not ranked.empty
    assert "rank" in ranked.columns
    assert "tau_proxy" in ranked.columns
    assert "structural_variable" in ranked.columns


def test_partial_correlation_finite_with_sufficient_data() -> None:
    n = 40
    mass = np.linspace(1e5, 1e7, n)
    radius = np.linspace(100, 400, n)
    tau = mass / radius**2 * 0.01 + np.random.default_rng(0).normal(0, 0.1, n)
    feh = -2.0 + 0.3 * np.log10(mass) + np.random.default_rng(1).normal(0, 0.05, n)

    df = pd.DataFrame(
        {
            "stellar_mass_msun": mass,
            "half_light_radius_pc": radius,
            "Q_tau_combined": tau,
            "metallicity_feh": feh,
            "luminosity_lsun": mass,
            "velocity_dispersion_kms": np.linspace(5, 12, n),
        }
    )
    partial = compute_partial_tau_correlations(df)
    assert not partial.empty
    row = partial.iloc[0]
    assert np.isfinite(row["pearson_r"])
    assert np.isfinite(row["spearman_r"])
    assert row["n"] >= 5


def test_add_log_columns() -> None:
    df = pd.DataFrame(
        {
            "luminosity_lsun": [100.0, 0.0],
            "Q_tau_dyn": [1.0, 2.0],
        }
    )
    out = add_log_columns(df)
    assert "log_luminosity_lsun" in out.columns
    assert np.isfinite(out["log_luminosity_lsun"].iloc[0])
    assert np.isnan(out["log_luminosity_lsun"].iloc[1])


def test_run_structural_analysis_writes_tables(tmp_path) -> None:
    df = pd.DataFrame(
        {
            "metallicity_feh": [-2.0, -1.5, -1.8],
            "luminosity_lsun": [1e5, 2e5, 5e4],
            "stellar_mass_msun": [1e5, 2e5, 5e4],
            "velocity_dispersion_kms": [8.0, 10.0, 6.0],
            "half_light_radius_pc": [200.0, 150.0, 300.0],
            "Q_tau_dyn": [0.3, 0.5, 0.2],
            "Q_tau_baryon": [2.0, 5.0, 1.0],
            "Q_tau_metal": [0.1, 0.2, 0.05],
            "Q_tau_combined": [0.4, 0.6, 0.3],
        }
    )
    config = {
        "structural_analysis": {
            "outputs": {
                "structural_correlations": "structural_tau_correlations.csv",
                "partial_correlations": "partial_tau_correlations.csv",
            }
        }
    }

    def resolve(p: str):
        return tmp_path / p

    result = run_structural_analysis(df, config, resolve_path=resolve)
    assert result["structural_path"].exists()
    assert result["partial_path"].exists()
