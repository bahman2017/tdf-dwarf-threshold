"""Tests for τ-dominant dwarf population analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.tau_dominance import (
    anomaly_linking,
    classify_tau_dominance,
    compare_tau_dominant_populations,
    run_tau_dominance,
    summarize_tau_dominance,
)


def _recon_df(n: int = 20) -> pd.DataFrame:
    rng = np.random.default_rng(4)
    mass = 10 ** rng.uniform(4, 7, n)
    m_dyn = mass * rng.uniform(50, 500, n)
    m_tau = m_dyn - mass
    frac = m_tau / m_dyn
    return pd.DataFrame(
        {
            "galaxy_name": [f"g{i}" for i in range(n)],
            "M_dyn_half_msun": m_dyn,
            "stellar_mass_msun": mass,
            "M_tau_eff_msun": m_tau.clip(min=0),
            "tau_mass_fraction": np.clip(frac, 0, 1),
            "tau_to_stellar_ratio": (m_tau / mass).clip(min=0),
            "luminosity_lsun": mass,
            "metallicity_feh": rng.uniform(-2.5, -1.5, n),
            "half_light_radius_pc": 10 ** rng.uniform(1.5, 2.5, n),
            "velocity_dispersion_kms": rng.uniform(3, 12, n),
        }
    )


def test_classify_tau_dominance_labels() -> None:
    df = _recon_df()
    df.loc[0, "tau_mass_fraction"] = 0.95
    df.loc[1, "tau_mass_fraction"] = 0.995
    df.loc[2, "tau_to_stellar_ratio"] = 150
    df.loc[3, "tau_to_stellar_ratio"] = 2000
    out = classify_tau_dominance(df)
    assert out.loc[0, "tau_dominated"]
    assert out.loc[1, "extreme_tau_dominated"]
    assert out.loc[2, "high_tau_to_stellar"]
    assert out.loc[3, "extreme_tau_to_stellar"]


def test_summarize_includes_top20() -> None:
    summary = summarize_tau_dominance(_recon_df(25), top_n=5)
    assert (summary["record_type"] == "summary").any()
    top = summary[summary["record_type"] == "top_tau_to_stellar"]
    assert len(top) == 5


def test_population_tests_mannwhitney() -> None:
    df = classify_tau_dominance(_recon_df(30))
    tests = compare_tau_dominant_populations(df)
    assert not tests.empty
    assert "mannwhitney_p" in tests.columns


def test_anomaly_linking_flags() -> None:
    df = classify_tau_dominance(_recon_df())
    df.loc[0, "luminosity_lsun"] = 5000
    df.loc[0, "tau_dominated"] = True
    links = anomaly_linking(df)
    if not links.empty:
        assert "ultra_faint_tau_dominant" in links.columns


def test_run_tau_dominance_writes_outputs(tmp_path) -> None:
    catalog = _recon_df()
    catalog["distance_kpc"] = np.full(len(catalog), 100.0)
    config = {
        "tau_dominance": {
            "enabled": True,
            "summary_table": "tau_dominance_summary.csv",
            "population_tests_table": "tau_dominant_population_tests.csv",
            "anomaly_links_table": "tau_dominant_anomaly_links.csv",
        },
        "tau_reconstruction": {
            "per_galaxy_table": "per_galaxy_tau_reconstruction.csv",
        },
    }
    recon = catalog[
        [
            "galaxy_name",
            "M_dyn_half_msun",
            "stellar_mass_msun",
            "M_tau_eff_msun",
            "tau_mass_fraction",
            "tau_to_stellar_ratio",
        ]
    ]
    recon.to_csv(tmp_path / "per_galaxy_tau_reconstruction.csv", index=False)
    result = run_tau_dominance(
        catalog,
        config,
        resolve_path=lambda p: tmp_path / p,
        tau_df=recon,
    )
    assert not result.get("skipped", True)
    assert (tmp_path / "tau_dominance_summary.csv").exists()
    assert (tmp_path / "tau_dominant_population_tests.csv").exists()
    assert (tmp_path / "tau_dominant_anomaly_links.csv").exists()
