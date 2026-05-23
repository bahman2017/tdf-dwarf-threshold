"""Tests for non-kinematic validation (metallicity / SFH vs τ)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from tdf_dwarf.nonkinematic_validation import (
    CHEMICAL_RESIDUAL_COLS,
    METALLICITY_COL,
    build_chemical_matched_pairs,
    chemical_residuals,
    history_proxy_tests,
    run_nonkinematic_validation,
    tau_explains_chemical_scatter,
)


def _catalog(n: int = 30, *, with_sfh: bool = True) -> pd.DataFrame:
    rng = np.random.default_rng(7)
    log_m = rng.uniform(5, 8, n)
    mass = 10 ** log_m
    m_dyn = mass * rng.uniform(30, 200, n)
    m_tau = (m_dyn - mass).clip(0)
    data = {
        "galaxy_name": [f"g{i}" for i in range(n)],
        "stellar_mass_msun": mass,
        "luminosity_lsun": 10 ** (log_m + rng.normal(0, 0.05, n)),
        "half_light_radius_pc": 10 ** rng.uniform(1.5, 3, n),
        "velocity_dispersion_kms": rng.uniform(5, 25, n),
        METALLICITY_COL: rng.uniform(-2.5, -0.5, n),
        "M_dyn_half_msun": m_dyn,
        "M_tau_eff_msun": m_tau,
        "tau_mass_fraction": np.clip(m_tau / m_dyn, 0, 1),
        "tau_to_stellar_ratio": (m_tau / mass).clip(1),
        "a_tau_eff_kms2": rng.uniform(0.01, 0.5, n),
    }
    if with_sfh:
        data["star_formation_age_gyr"] = rng.uniform(1, 12, n)
    return pd.DataFrame(data)


def test_chemical_residuals_columns() -> None:
    out = chemical_residuals(_catalog())
    for col in CHEMICAL_RESIDUAL_COLS:
        assert col in out.columns
    assert out["metallicity_residual_at_fixed_mass"].notna().sum() >= 5


def test_tau_chemical_models_table() -> None:
    work = chemical_residuals(_catalog(40))
    work["log_tau_to_stellar_ratio"] = np.log10(work["tau_to_stellar_ratio"])
    work["log_a_tau_eff"] = np.log10(work["a_tau_eff_kms2"])
    models = tau_explains_chemical_scatter(work, dataset="test")
    assert not models.empty
    assert "intercept_only" in models["model_id"].values


def test_matched_pairs_and_correlations() -> None:
    work = chemical_residuals(_catalog(25))
    pairs, corr = build_chemical_matched_pairs(work, mass_tol=0.5)
    assert isinstance(pairs, pd.DataFrame)
    assert isinstance(corr, pd.DataFrame)


def test_history_proxy_skip_without_sfh() -> None:
    df = _catalog(20, with_sfh=False)
    models, note = history_proxy_tests(df, dataset="test")
    assert "SFH unavailable" in note
    assert models.iloc[0]["status"] == "skipped"


def test_run_nonkinematic_writes_tables(tmp_path) -> None:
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
    recon["log_tau_to_stellar_ratio"] = np.log10(recon["tau_to_stellar_ratio"])
    recon["log_a_tau_eff"] = np.log10(recon["a_tau_eff_kms2"])
    cfg = {
        "ingestion": {"source_catalog": "synthetic"},
        "nonkinematic_validation": {
            "enabled": True,
            "mass_match_tolerance_dex": 0.5,
            "residuals_table": "nonkinematic_residuals.csv",
            "models_table": "nonkinematic_tau_models.csv",
            "sfh_models_table": "sfh_tau_models.csv",
            "pairs_table": "nonkinematic_matched_pairs.csv",
            "pair_correlations_table": "nonkinematic_pair_correlations.csv",
        },
    }
    result = run_nonkinematic_validation(
        cat,
        cfg,
        resolve_path=lambda p: tmp_path / p,
        tau_df=recon,
    )
    assert not result.get("skipped", True)
    assert (tmp_path / "nonkinematic_residuals.csv").exists()
    assert (tmp_path / "nonkinematic_tau_models.csv").exists()
    assert (tmp_path / "sfh_tau_models.csv").exists()
