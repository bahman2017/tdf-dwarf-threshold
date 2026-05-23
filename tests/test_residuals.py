"""Tests for per-galaxy residual and outlier analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.residuals import (
    add_outlier_flags,
    compute_model_residuals,
    rank_tau_helped_and_hurt,
    run_residual_analysis,
)


def _df_with_names(n: int = 30) -> pd.DataFrame:
    rng = np.random.default_rng(1)
    names = [f"Gal_{i}" for i in range(n)]
    log_mass = rng.uniform(4, 7, n)
    log_lum = log_mass + rng.normal(0, 0.05, n)
    log_r = rng.uniform(1.5, 3, n)
    return pd.DataFrame(
        {
            "galaxy_name": names,
            "metallicity_feh": -2.0 + 0.2 * log_mass + rng.normal(0, 0.1, n),
            "velocity_dispersion_kms": 5 + 2 * log_mass - 1.5 * log_r + rng.normal(0, 0.5, n),
            "log_stellar_mass_msun": log_mass,
            "log_luminosity_lsun": log_lum,
            "log_half_light_radius_pc": log_r,
            "log_Q_tau_dyn": rng.uniform(-1, 1, n),
            "log_Q_tau_baryon": rng.uniform(0, 2, n),
            "log_Q_tau_combined": rng.uniform(0, 1, n),
        }
    )


def test_per_galaxy_residuals_created(tmp_path) -> None:
    df = _df_with_names()
    config = {
        "residual_analysis": {
            "per_galaxy_table": "per_galaxy_residuals.csv",
            "rankings_table": "tau_outlier_rankings.csv",
        }
    }
    result = run_residual_analysis(df, config, resolve_path=lambda p: tmp_path / p)
    assert result["per_galaxy_path"] is not None
    assert result["per_galaxy_path"].exists()
    assert not result["per_galaxy"].empty


def test_residual_improvement_formula() -> None:
    df = _df_with_names(40)
    per = compute_model_residuals(df)
    assert not per.empty
    expected = per["baseline_residual"].abs() - per["tau_residual"].abs()
    assert np.allclose(per["residual_improvement"], expected)


def test_outlier_flags_exist() -> None:
    df = _df_with_names(40)
    per = add_outlier_flags(compute_model_residuals(df))
    for col in (
        "tau_helped_strongly",
        "tau_hurt_strongly",
        "extreme_baseline_outlier",
        "extreme_tau_outlier",
    ):
        assert col in per.columns
    assert per["tau_helped_strongly"].dtype == bool


def test_rankings_non_empty() -> None:
    df = _df_with_names(40)
    per = compute_model_residuals(df)
    rankings = rank_tau_helped_and_hurt(per)
    assert not rankings.empty
    assert "most_helped" in rankings["rank_type"].values
    assert "most_worsened" in rankings["rank_type"].values
    assert (rankings["rank"] >= 1).all()
