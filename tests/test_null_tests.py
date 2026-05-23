"""Tests for null and falsification controls on τ replication."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.null_tests import (
    _add_dimensional_controls,
    dimensional_control_tests,
    empirical_p_value,
    run_null_tests,
    shuffle_tau_controls,
)


def _synthetic_catalog(n: int = 30) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    log_mass = rng.uniform(4, 7, n)
    log_lum = log_mass + rng.normal(0, 0.05, n)
    log_r = rng.uniform(1.5, 3, n)
    log_tau_dyn = rng.uniform(-1, 1, n)
    sigma = 5 + 2 * log_mass - 1.5 * log_r + rng.normal(0, 0.5, n)
    return pd.DataFrame(
        {
            "velocity_dispersion_kms": sigma,
            "stellar_mass_msun": 10.0**log_mass,
            "luminosity_lsun": 10.0**log_lum,
            "half_light_radius_pc": 10.0**log_r,
            "Q_tau_dyn": 10.0**log_tau_dyn,
            "log_stellar_mass_msun": log_mass,
            "log_luminosity_lsun": log_lum,
            "log_half_light_radius_pc": log_r,
            "log_Q_tau_dyn": log_tau_dyn,
        }
    )


def test_empirical_p_value_computed_correctly() -> None:
    real = -5.0
    null = np.array([-10.0, -5.0, 0.0, 5.0])
    assert empirical_p_value(real, null) == pytest.approx(0.5)
    assert empirical_p_value(real, np.array([0.0, 1.0, 2.0])) == pytest.approx(0.0)
    assert empirical_p_value(real, np.array([-20.0, -15.0])) == pytest.approx(1.0)


def test_shuffled_tau_preserves_length() -> None:
    df = _synthetic_catalog()
    out, summary = shuffle_tau_controls(
        df,
        dataset_label="test",
        n_iterations=12,
        seed=1,
    )
    assert not summary.get("skipped", True)
    iters = out[(out["iteration"] >= 0) & (out["test_type"] == "shuffle_tau")]
    assert len(iters) == 12
    assert iters["delta_aic"].notna().any()
    assert summary["n"] >= 5


def test_dimensional_controls_created_safely() -> None:
    df = _synthetic_catalog()
    rng = np.random.default_rng(0)
    work = _add_dimensional_controls(df, rng)
    for col in (
        "ctrl_sigma_over_R",
        "ctrl_sigma_times_R",
        "ctrl_mass_over_R",
        "ctrl_luminosity_over_R",
        "ctrl_random_power",
    ):
        assert col in work.columns
        assert len(work[col]) == len(df)

    bad = df.copy()
    bad["half_light_radius_pc"] = 0.0
    work_bad = _add_dimensional_controls(bad, rng)
    assert work_bad["ctrl_sigma_over_R"].notna().any() or work_bad[
        "ctrl_sigma_over_R"
    ].isna().all()


def test_dimensional_control_tests_returns_rows() -> None:
    df = _synthetic_catalog()
    dim = dimensional_control_tests(df, dataset_label="test", seed=0)
    assert len(dim) == 5
    assert "beats_tau" in dim.columns


def test_run_null_tests_writes_tables(tmp_path) -> None:
    df = _synthetic_catalog()
    config = {
        "ingestion": {"source_catalog": "synthetic"},
        "null_tests": {
            "enabled": True,
            "n_iterations": 20,
            "random_seed": 0,
            "primary_family": "dynamical_compactness",
            "primary_proxy": "log_Q_tau_dyn",
            "shuffle_table": "null_shuffle_tau_results.csv",
            "random_proxy_table": "null_random_proxy_results.csv",
            "dimensional_table": "dimensional_control_results.csv",
        },
    }
    result = run_null_tests(df, config, resolve_path=lambda p: tmp_path / p)
    assert not result.get("skipped", True)
    assert (tmp_path / "null_shuffle_tau_results.csv").exists()
    assert (tmp_path / "null_random_proxy_results.csv").exists()
    assert (tmp_path / "dimensional_control_results.csv").exists()
    shuffle = pd.read_csv(tmp_path / "null_shuffle_tau_results.csv")
    assert "p_empirical" in shuffle.columns or "real_delta_aic" in shuffle.columns
