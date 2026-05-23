"""Tests for τ-dominance dwarf anomaly prediction."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.anomaly_prediction import (
    ANOMALY_LABELS,
    build_anomaly_labels,
    prediction_models,
    run_anomaly_prediction,
    tau_anomaly_enrichment,
)


def _frame(n: int = 40) -> pd.DataFrame:
    rng = np.random.default_rng(9)
    log_mass = rng.uniform(5, 8, n)
    log_lum = log_mass + rng.normal(0, 0.05, n)
    log_r = rng.uniform(1.5, 3, n)
    mass = 10 ** log_mass
    m_dyn = mass * rng.uniform(20, 200, n)
    m_tau = (m_dyn - mass).clip(0)
    return pd.DataFrame(
        {
            "galaxy_name": [f"g{i}" for i in range(n)],
            "stellar_mass_msun": mass,
            "luminosity_lsun": 10 ** log_lum,
            "metallicity_feh": rng.uniform(-2.5, -1.5, n),
            "half_light_radius_pc": 10 ** log_r,
            "velocity_dispersion_kms": rng.uniform(3, 15, n),
            "M_dyn_half_msun": m_dyn,
            "M_tau_eff_msun": m_tau,
            "tau_mass_fraction": np.clip(m_tau / m_dyn, 0, 1),
            "tau_to_stellar_ratio": (m_tau / mass).clip(1),
            "a_tau_eff_kms2": rng.uniform(0.01, 1, n),
            "log_stellar_mass_msun": log_mass,
            "log_luminosity_lsun": log_lum,
            "log_half_light_radius_pc": log_r,
            "log_tau_to_stellar_ratio": np.log10((m_tau / mass).clip(1)),
            "log_a_tau_eff": np.log10(rng.uniform(0.01, 1, n)),
        }
    )


def test_build_anomaly_labels_columns() -> None:
    labeled = build_anomaly_labels(_frame())
    for col in ANOMALY_LABELS:
        assert col in labeled.columns
    assert "anomaly_score" in labeled.columns
    assert labeled["tau_mass_fraction"].between(0, 1).all()


def test_prediction_models_outputs_rows() -> None:
    labeled = build_anomaly_labels(_frame(50))
    pred = prediction_models(labeled, dataset="test")
    assert not pred.empty
    assert "baseline" in pred["model_id"].values
    assert "tau_dominance" in pred["model_id"].values


def test_tau_enrichment_odds_ratio() -> None:
    labeled = build_anomaly_labels(_frame(50))
    enrich = tau_anomaly_enrichment(labeled, dataset="test", top_k_values=[10, 20])
    assert not enrich.empty
    assert "enrichment_ratio" in enrich.columns
    assert "odds_ratio" in enrich.columns


def test_run_anomaly_prediction_writes_tables(tmp_path) -> None:
    df = _frame(35)
    recon = df[
        [
            "galaxy_name",
            "M_dyn_half_msun",
            "stellar_mass_msun",
            "M_tau_eff_msun",
            "tau_mass_fraction",
            "tau_to_stellar_ratio",
            "a_tau_eff_kms2",
            "log_tau_to_stellar_ratio",
            "log_a_tau_eff",
        ]
    ]
    config = {
        "ingestion": {"source_catalog": "synthetic"},
        "anomaly_prediction": {
            "enabled": True,
            "prediction_table": "anomaly_prediction_results.csv",
            "enrichment_table": "tau_anomaly_enrichment.csv",
        },
        "tau_reconstruction": {
            "per_galaxy_table": "per_galaxy_tau_reconstruction.csv",
        },
    }
    result = run_anomaly_prediction(
        df,
        config,
        resolve_path=lambda p: tmp_path / p,
        tau_df=recon,
    )
    assert not result.get("skipped", True)
    assert (tmp_path / "anomaly_prediction_results.csv").exists()
    assert (tmp_path / "tau_anomaly_enrichment.csv").exists()
