"""Tests for baseline vs τ-augmented model comparison."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.baselines import (
    adjusted_r2,
    compare_models,
    compute_aic,
    fit_model,
    loocv_r2,
    run_baseline_comparison,
)
from tdf_dwarf.baselines import ModelSpec, BASELINE_SPECS


def _synthetic_df(n: int = 25) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    log_mass = rng.uniform(4, 7, n)
    log_lum = log_mass + rng.normal(0, 0.05, n)
    log_r = rng.uniform(1.5, 3, n)
    log_tau_dyn = rng.uniform(-1, 1, n)
    log_tau_baryon = rng.uniform(0, 2, n)
    log_tau_combined = rng.uniform(0, 1, n)
    feh = -2.0 + 0.2 * log_mass + rng.normal(0, 0.1, n)
    sigma = 5 + 2 * log_mass - 1.5 * log_r + rng.normal(0, 0.5, n)
    return pd.DataFrame(
        {
            "metallicity_feh": feh,
            "velocity_dispersion_kms": sigma,
            "log_stellar_mass_msun": log_mass,
            "log_luminosity_lsun": log_lum,
            "log_half_light_radius_pc": log_r,
            "log_Q_tau_dyn": log_tau_dyn,
            "log_Q_tau_baryon": log_tau_baryon,
            "log_Q_tau_combined": log_tau_combined,
        }
    )


def test_metrics_table_created(tmp_path) -> None:
    df = _synthetic_df()
    config = {
        "baseline_comparison": {
            "output_table": "baseline_vs_tau_models.csv",
        }
    }
    result = run_baseline_comparison(df, config, resolve_path=lambda p: tmp_path / p)
    assert result["output_path"].exists()
    metrics = result["metrics"]
    assert not metrics.empty
    assert "r2" in metrics.columns
    assert "delta_aic" in metrics.columns
    assert (metrics["is_baseline"]).any()


def test_adjusted_r2_handles_small_n() -> None:
    assert np.isnan(adjusted_r2(0.9, n=3, n_params=2))
    adj = adjusted_r2(0.9, n=20, n_params=2)
    assert np.isfinite(adj)
    assert adj < 0.9


def test_aic_finite_when_residual_variance_nonzero() -> None:
    spec = BASELINE_SPECS[0]
    df = _synthetic_df(30)
    fit = fit_model(spec, df)
    assert fit is not None
    aic = compute_aic(fit.n, float(np.sum(fit.residuals**2)), len(spec.features) + 1)
    assert np.isfinite(aic)


def test_aic_nan_when_residual_variance_zero() -> None:
    aic = compute_aic(10, rss=0.0, n_params=2)
    assert np.isnan(aic)


def test_loocv_works_small_dataset() -> None:
    df = _synthetic_df(15)
    subset = df[["log_stellar_mass_msun", "metallicity_feh"]].dropna()
    X = subset[["log_stellar_mass_msun"]].values
    y = subset["metallicity_feh"].values
    cv = loocv_r2(X, y)
    assert np.isfinite(cv)


def test_compare_models_delta_aic() -> None:
    df = _synthetic_df(30)
    fits = []
    for spec in BASELINE_SPECS:
        f = fit_model(spec, df)
        if f:
            fits.append(f)
    from tdf_dwarf.baselines import _augmented_specs

    for spec in _augmented_specs()[:1]:
        f = fit_model(spec, df)
        if f:
            fits.append(f)

    table = compare_models(fits)
    baseline_rows = table[table["is_baseline"]]
    aug_rows = table[~table["is_baseline"]]
    assert (baseline_rows["delta_aic"] == 0).all()
    assert aug_rows["delta_aic"].notna().any()
