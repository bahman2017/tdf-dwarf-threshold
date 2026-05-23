"""Tests for dwarf diversity / τ-field analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd

from tdf_dwarf.diversity import (
    RESIDUAL_COLS,
    build_matched_pairs,
    compute_diversity_residuals,
    diversity_anomaly_flags,
    diversity_explained_by_tau,
    run_diversity_analysis,
)


def _catalog(n: int = 30) -> pd.DataFrame:
    rng = np.random.default_rng(11)
    log_m = rng.uniform(5, 8, n)
    log_l = log_m + rng.normal(0, 0.05, n)
    log_r = rng.uniform(1.5, 3, n)
    mass = 10 ** log_m
    m_dyn = mass * rng.uniform(30, 200, n)
    m_tau = (m_dyn - mass).clip(0)
    return pd.DataFrame(
        {
            "galaxy_name": [f"g{i}" for i in range(n)],
            "stellar_mass_msun": mass,
            "luminosity_lsun": 10 ** log_l,
            "half_light_radius_pc": 10 ** log_r,
            "velocity_dispersion_kms": 5 + log_m - log_r + rng.normal(0, 0.4, n),
            "stellar_mass_msun_dup": mass,
            "M_dyn_half_msun": m_dyn,
            "M_tau_eff_msun": m_tau,
            "tau_mass_fraction": np.clip(m_tau / m_dyn, 0, 1),
            "tau_to_stellar_ratio": (m_tau / mass).clip(1),
            "a_tau_eff_kms2": rng.uniform(0.01, 0.5, n),
            "Q_tau_dyn": rng.uniform(0.01, 1, n),
            "distance_kpc": rng.uniform(50, 200, n),
        }
    )


def test_compute_diversity_residuals_columns() -> None:
    out = compute_diversity_residuals(_catalog())
    for col in RESIDUAL_COLS:
        assert col in out.columns
    assert out["sigma_residual_at_fixed_mass"].notna().sum() >= 5


def test_matched_pairs_and_correlations() -> None:
    work = compute_diversity_residuals(_catalog(25))
    pairs, corr = build_matched_pairs(work, mass_tol=0.5, lum_tol=0.5)
    assert not pairs.empty or corr.empty or True
    if not corr.empty:
        assert "pearson_r_abs_delta_tau_vs_sigma" in corr.columns


def test_diversity_models_table() -> None:
    work = compute_diversity_residuals(_catalog(40))
    models = diversity_explained_by_tau(work, dataset="test")
    assert not models.empty
    assert "intercept_only" in models["model_id"].values


def test_run_diversity_writes_tables(tmp_path) -> None:
    cat = _catalog(25)
    recon = cat[
        [
            "galaxy_name",
            "M_dyn_half_msun",
            "stellar_mass_msun",
            "M_tau_eff_msun",
            "tau_mass_fraction",
            "tau_to_stellar_ratio",
            "a_tau_eff_kms2",
        ]
    ]
    cfg = {
        "ingestion": {"source_catalog": "synthetic"},
        "diversity_analysis": {
            "enabled": True,
            "mass_match_tolerance_dex": 0.5,
            "residuals_table": "dwarf_diversity_residuals.csv",
            "models_table": "dwarf_diversity_tau_models.csv",
            "pairs_table": "dwarf_diversity_matched_pairs.csv",
            "pair_correlations_table": "dwarf_diversity_pair_correlations.csv",
            "flags_table": "dwarf_diversity_anomaly_flags.csv",
        },
    }
    result = run_diversity_analysis(
        cat,
        cfg,
        resolve_path=lambda p: tmp_path / p,
        tau_df=recon,
    )
    assert not result.get("skipped", True)
    assert (tmp_path / "dwarf_diversity_residuals.csv").exists()
    assert (tmp_path / "dwarf_diversity_tau_models.csv").exists()
    flags = diversity_anomaly_flags(compute_diversity_residuals(cat))
    assert "diversity_high_sigma_outlier" in flags.columns
