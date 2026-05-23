"""Tests for τ-threshold emergence analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.thresholds import (
    add_normalized_threshold_variables,
    mark_fragile_systems,
    piecewise_linear_fit,
    quantile_transition_test,
    run_threshold_analysis,
)


def _catalog(n: int = 35) -> pd.DataFrame:
    rng = np.random.default_rng(3)
    log_mass = rng.uniform(5, 8, n)
    log_r = rng.uniform(1.5, 3, n)
    q_tau = np.exp(rng.uniform(-1, 1, n))
    sigma = 5 + log_mass - log_r + rng.normal(0, 0.3, n)
    return pd.DataFrame(
        {
            "galaxy_name": [f"g{i}" for i in range(n)],
            "half_light_radius_pc": 10 ** log_r,
            "velocity_dispersion_kms": sigma,
            "stellar_mass_msun": 10 ** log_mass,
            "luminosity_lsun": 10 ** (log_mass + 0.1),
            "metallicity_feh": -2.0 + 0.1 * log_mass + rng.normal(0, 0.1, n),
            "distance_kpc": rng.uniform(30, 200, n),
            "Q_tau_dyn": q_tau,
            "Q_tau_combined": q_tau * 1.1,
            "log_stellar_mass_msun": log_mass,
            "log_half_light_radius_pc": log_r,
            "log_Q_tau_dyn": np.log10(q_tau),
        }
    )


def test_normalized_threshold_variables() -> None:
    df = _catalog()
    out = add_normalized_threshold_variables(df)
    assert "normalized_Q_tau_dyn" in out.columns
    assert "normalized_Q_tau_dyn_pct" in out.columns
    assert out["normalized_Q_tau_dyn_pct"].between(0, 1).all()
    assert abs(out["normalized_Q_tau_dyn"].mean()) < 0.2


def test_piecewise_aic_vs_single() -> None:
    rng = np.random.default_rng(0)
    x = np.linspace(0.1, 2.0, 40)
    y = np.where(x < 0.8, 2 * x + 1, 0.2 * x + 3) + rng.normal(0, 0.05, len(x))
    result = piecewise_linear_fit(x, y)
    assert not result.get("skipped", True)
    assert result["delta_aic_piecewise_minus_single"] < 0


def test_quantile_transition_variance_ratio() -> None:
    rng = np.random.default_rng(1)
    q = rng.uniform(0.1, 2, 50)
    y = np.where(q < np.percentile(q, 25), rng.normal(3, 1.5, 50), rng.normal(0.5, 0.3, 50))
    qt = quantile_transition_test(q, np.abs(y), 25.0)
    assert qt["variance_ratio_below_over_above"] > 1.0
    assert qt["n_below"] >= 3


def test_mark_fragile_systems() -> None:
    df = _catalog()
    df.loc[0, "luminosity_lsun"] = 5e3
    df.loc[0, "metallicity_feh"] = -2.5
    residuals = pd.DataFrame(
        {
            "galaxy_name": df["galaxy_name"],
            "family": "dynamical_compactness",
            "baseline_residual": np.linspace(-2, 2, len(df)),
            "tau_residual": np.zeros(len(df)),
            "residual_improvement": np.ones(len(df)),
        }
    )
    fragile = mark_fragile_systems(df, residuals)
    assert "is_fragile" in fragile.columns
    assert "fragility_score" in fragile.columns
    assert fragile["is_fragile"].any()


def test_run_threshold_writes_csv(tmp_path) -> None:
    df = _catalog()
    config = {
        "ingestion": {"source_catalog": "test_threshold"},
        "threshold_analysis": {
            "enabled": True,
            "output_table": "tau_threshold_tests.csv",
            "rolling_window": 9,
        },
    }
    result = run_threshold_analysis(df, config, resolve_path=lambda p: tmp_path / p)
    assert not result.get("skipped", True)
    assert (tmp_path / "tau_threshold_tests.csv").exists()
    tests = pd.read_csv(tmp_path / "tau_threshold_tests.csv")
    assert "piecewise_vs_single_line" in tests["test_name"].values
