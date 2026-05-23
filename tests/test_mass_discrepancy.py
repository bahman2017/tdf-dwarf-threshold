"""Tests for dwarf dynamical–stellar mass discrepancy models."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.mass_discrepancy import (
    add_mass_discrepancy_columns,
    run_mass_discrepancy_analysis,
    wolf_mass_msun,
)


def test_wolf_mass_formula() -> None:
    rh = pd.Series([10.0])
    sigma = pd.Series([5.0])
    m = wolf_mass_msun(rh, sigma, factor=580)
    assert m.iloc[0] == pytest.approx(580 * 10 * 25)


def test_mass_discrepancy_columns() -> None:
    df = pd.DataFrame(
        {
            "half_light_radius_pc": [100.0, 50.0],
            "velocity_dispersion_kms": [10.0, 8.0],
            "stellar_mass_msun": [1e6, 2e6],
        }
    )
    out = add_mass_discrepancy_columns(df)
    assert "M_dyn_half" in out.columns
    assert "mass_discrepancy" in out.columns
    assert "log_mass_discrepancy" in out.columns
    assert out["M_dyn_half"].iloc[0] == pytest.approx(580 * 100 * 100)
    assert out["mass_discrepancy"].iloc[0] == pytest.approx(
        out["M_dyn_half"].iloc[0] / 1e6
    )


def _synthetic_catalog(n: int = 30) -> pd.DataFrame:
    rng = np.random.default_rng(1)
    log_mass = rng.uniform(5, 8, n)
    log_r = rng.uniform(1.5, 3, n)
    log_tau = rng.uniform(-1, 1, n)
    sigma = 5 + log_mass - log_r + rng.normal(0, 0.3, n)
    rh = 10 ** log_r
    mass = 10 ** log_mass
    dist = rng.uniform(20, 200, n)
    return pd.DataFrame(
        {
            "galaxy_name": [f"g{i}" for i in range(n)],
            "half_light_radius_pc": rh,
            "velocity_dispersion_kms": sigma,
            "stellar_mass_msun": mass,
            "distance_kpc": dist,
            "Q_tau_dyn": 10.0**log_tau,
            "log_stellar_mass_msun": log_mass,
            "log_half_light_radius_pc": log_r,
            "log_Q_tau_dyn": log_tau,
        }
    )


def test_run_mass_discrepancy_writes_table(tmp_path) -> None:
    df = _synthetic_catalog()
    config = {
        "ingestion": {"source_catalog": "synthetic"},
        "mass_discrepancy": {
            "enabled": True,
            "wolf_factor": 580,
            "include_environment": True,
            "output_table": "mass_discrepancy_results.csv",
        },
    }
    result = run_mass_discrepancy_analysis(
        df, config, resolve_path=lambda p: tmp_path / p
    )
    assert not result.get("skipped", True)
    path = tmp_path / "mass_discrepancy_results.csv"
    assert path.exists()
    metrics = pd.read_csv(path)
    assert "baseline" in metrics["model_id"].values
    assert "tau_plus_Q_tau_dyn" in metrics["model_id"].values
    assert result["n"] >= 5


def test_mass_discrepancy_models_improve_with_tau_signal(tmp_path) -> None:
    """Strong τ–discrepancy coupling should yield negative ΔAIC for τ model."""
    rng = np.random.default_rng(2)
    n = 40
    log_mass = rng.uniform(5, 8, n)
    log_r = rng.uniform(1.5, 3, n)
    log_tau = rng.uniform(-0.5, 1.5, n)
    log_disc = 1.2 + 0.8 * log_tau + 0.1 * log_mass + rng.normal(0, 0.05, n)
    rh = 10 ** log_r
    mass = 10 ** log_mass
    m_dyn = 10 ** (log_disc + np.log10(mass))
    sigma = np.sqrt(np.maximum(m_dyn / (580 * rh), 1e-6))
    df = pd.DataFrame(
        {
            "galaxy_name": [f"g{i}" for i in range(n)],
            "half_light_radius_pc": rh,
            "velocity_dispersion_kms": sigma,
            "stellar_mass_msun": mass,
            "distance_kpc": rng.uniform(30, 150, n),
            "Q_tau_dyn": 10.0**log_tau,
            "log_stellar_mass_msun": log_mass,
            "log_half_light_radius_pc": log_r,
            "log_Q_tau_dyn": log_tau,
            "log_mass_discrepancy": log_disc,
        }
    )
    config = {
        "ingestion": {"source_catalog": "synthetic_tau"},
        "mass_discrepancy": {
            "enabled": True,
            "output_table": "mass_discrepancy_results.csv",
        },
    }
    result = run_mass_discrepancy_analysis(
        df, config, resolve_path=lambda p: tmp_path / p
    )
    metrics = result["metrics"]
    tau = metrics[metrics["model_id"] == "tau_plus_Q_tau_dyn"].iloc[0]
    assert float(tau["delta_aic"]) < -2
