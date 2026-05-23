"""Tests for per-galaxy τ reconstruction."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.tau_reconstruction import (
    compare_tau_to_standard_dm,
    reconstruct_tau_per_galaxy,
    run_tau_reconstruction,
    tau_profile_family,
)


def _catalog(n: int = 25) -> pd.DataFrame:
    rng = np.random.default_rng(7)
    log_mass = rng.uniform(5, 8, n)
    log_r = rng.uniform(1.5, 3, n)
    sigma = 8 + log_mass - log_r + rng.normal(0, 0.5, n)
    rh = 10 ** log_r
    mass = 10 ** log_mass
    m_dyn = 580 * rh * sigma**2
    return pd.DataFrame(
        {
            "galaxy_name": [f"g{i}" for i in range(n)],
            "half_light_radius_pc": rh,
            "velocity_dispersion_kms": sigma,
            "stellar_mass_msun": mass,
            "luminosity_lsun": mass * 1.5,
            "metallicity_feh": -2.0 + 0.1 * log_mass,
            "distance_kpc": rng.uniform(30, 150, n),
            "Q_tau_dyn": (sigma**2) / rh,
        }
    )


def test_M_tau_eff_never_negative() -> None:
    df = _catalog()
    df.loc[0, "stellar_mass_msun"] = 1e12
    out = reconstruct_tau_per_galaxy(df)
    assert (out["M_tau_eff_msun"] >= 0).all()
    assert out["M_tau_eff_msun"].iloc[0] == 0.0


def test_tau_mass_fraction_bounded() -> None:
    out = reconstruct_tau_per_galaxy(_catalog())
    frac = out["tau_mass_fraction"].dropna()
    assert (frac >= 0).all()
    assert (frac <= 1).all()


def test_logs_safe_at_zero_tau() -> None:
    df = _catalog()
    df.loc[1, "stellar_mass_msun"] = 1e15
    out = reconstruct_tau_per_galaxy(df)
    assert np.isnan(out.loc[1, "log_M_tau_eff"])
    assert np.isnan(out.loc[1, "log_tau_to_stellar_ratio"])


def test_tau_profile_family_columns() -> None:
    rec = reconstruct_tau_per_galaxy(_catalog())
    prof = tau_profile_family(rec)
    assert "tau_profile_constant_core_msun" in prof.columns
    assert "tau_profile_powerlaw_msun" in prof.columns
    assert "tau_profile_cored_msun" in prof.columns


def test_run_tau_reconstruction_writes_tables(tmp_path) -> None:
    config = {
        "tau_reconstruction": {
            "enabled": True,
            "per_galaxy_table": "per_galaxy_tau_reconstruction.csv",
            "correlation_table": "tau_reconstruction_correlations.csv",
            "dominant_table": "tau_dominant_dwarfs.csv",
        }
    }
    result = run_tau_reconstruction(
        _catalog(), config, resolve_path=lambda p: tmp_path / p
    )
    assert not result.get("skipped", True)
    assert (tmp_path / "per_galaxy_tau_reconstruction.csv").exists()
    assert (tmp_path / "tau_reconstruction_correlations.csv").exists()
    assert (tmp_path / "tau_dominant_dwarfs.csv").exists()
    corr = compare_tau_to_standard_dm(result["reconstructed"])
    assert not corr.empty
