"""Tests for orbit-aware τ robustness checks."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.robustness import (
    bootstrap_orbit_robustness,
    leave_one_out_orbit_robustness,
    outlier_sensitivity,
    run_orbit_robustness,
)


def _orbit_ready_catalog(n: int = 10) -> pd.DataFrame:
    """Synthetic MW satellites with orbit columns and τ features."""
    rng = np.random.default_rng(0)
    names = [f"Sat_{i}" for i in range(n)]
    dist = rng.uniform(25, 120, n)
    peri = rng.uniform(15, 80, n)
    ecc = rng.uniform(0.1, 0.7, n)
    rh = rng.uniform(80, 400, n)
    sigma = rng.uniform(5, 12, n)
    mass = 10 ** rng.uniform(4.5, 6.5, n)
    lum = 10 ** rng.uniform(4.5, 6.5, n)
    feh = rng.uniform(-2.5, -1.5, n)

    orbital_tidal = (sigma ** 2) / (rh * peri)
    memory = ecc / peri

    return pd.DataFrame(
        {
            "galaxy_name": names,
            "host_system": ["MW"] * n,
            "has_orbit_data": [True] * n,
            "distance_kpc": dist,
            "pericenter_kpc": peri,
            "apocenter_kpc": peri * rng.uniform(2, 4, n),
            "eccentricity": ecc,
            "galactocentric_distance_kpc": dist,
            "velocity_dispersion_kms": sigma,
            "half_light_radius_pc": rh,
            "luminosity_lsun": lum,
            "stellar_mass_msun": mass,
            "metallicity_feh": feh,
            "Q_tau_dyn": rng.uniform(0.1, 2, n),
            "Q_tau_baryon": rng.uniform(0.1, 2, n),
            "Q_tau_combined": rng.uniform(0.1, 1, n),
            "log_stellar_mass_msun": np.log10(mass),
            "log_luminosity_lsun": np.log10(lum),
            "log_half_light_radius_pc": np.log10(rh),
            "log_Q_tau_dyn": np.log10(rng.uniform(0.1, 2, n)),
            "log_Q_tau_baryon": np.log10(rng.uniform(0.1, 2, n)),
            "log_Q_tau_combined": np.log10(rng.uniform(0.1, 1, n)),
            "log_tidal_tau_proxy": np.log10(rng.uniform(1e-4, 1e-2, n)),
            "orbital_tidal_tau_proxy": orbital_tidal,
            "log_orbital_tidal_tau_proxy": np.log10(orbital_tidal),
            "orbit_memory_proxy": memory,
        }
    )


def test_leave_one_out_creates_table() -> None:
    cat = _orbit_ready_catalog(10)
    loo = leave_one_out_orbit_robustness(cat)
    assert not loo.empty
    assert "left_out_galaxy" in loo.columns
    assert "delta_aic_orbit_vs_tau" in loo.columns
    assert loo["family"].nunique() >= 1
    assert len(loo) >= 10


def test_bootstrap_small_n() -> None:
    cat = _orbit_ready_catalog(8)
    boot = bootstrap_orbit_robustness(cat, n_bootstrap=25, seed=1)
    assert not boot.empty
    assert len(boot) >= 25
    assert "delta_aic_orbit_vs_tau" in boot.columns
    assert boot["bootstrap_id"].max() == 24


def test_outlier_sensitivity_small_sample() -> None:
    cat = _orbit_ready_catalog(6)
    out = outlier_sensitivity(cat, max_drop=3)
    assert not out.empty
    assert "exclusion_level" in out.columns
    full = out[out["exclusion_level"] == "full"]
    assert not full.empty
    drop3 = out[out["exclusion_level"] == "drop_top_3"]
    if not drop3.empty and drop3.iloc[0].get("skipped", False):
        assert drop3.iloc[0]["n"] < 6


def test_outlier_insufficient_sample_returns_empty() -> None:
    cat = _orbit_ready_catalog(3)
    out = outlier_sensitivity(cat)
    assert out.empty


def test_run_orbit_robustness_writes_csv(tmp_path: Path) -> None:
    cat = _orbit_ready_catalog(10)
    cfg = {
        "orbit_robustness": {
            "enabled": True,
            "n_bootstrap": 30,
            "loo_table": "orbit_leave_one_out_robustness.csv",
            "bootstrap_table": "orbit_bootstrap_robustness.csv",
            "outlier_table": "orbit_outlier_sensitivity.csv",
        }
    }
    result = run_orbit_robustness(
        cat, cfg, resolve_path=lambda p: tmp_path / p
    )
    assert not result["skipped"]
    assert result["loo_path"].exists()
    assert result["bootstrap_path"].exists()
    assert result["outlier_path"].exists()
    assert len(pd.read_csv(result["loo_path"])) > 0
