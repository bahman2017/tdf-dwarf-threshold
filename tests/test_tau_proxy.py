"""Tests for τ-proxy computations."""

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.tau_proxy import (
    PROXY_COLUMNS,
    add_tau_proxies,
    compute_Q_tau_baryon,
    compute_Q_tau_dyn,
    compute_Q_tau_metal,
)


@pytest.fixture
def sample_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "galaxy_name": ["A", "B"],
            "velocity_dispersion_kms": [10.0, 5.0],
            "half_light_radius_pc": [100.0, 0.0],
            "stellar_mass_msun": [1e5, 2e4],
            "metallicity_feh": [-2.0, -1.5],
        }
    )


def test_no_division_by_zero(sample_frame: pd.DataFrame) -> None:
    """Zero radius must not produce inf/nan in dynamical proxy."""
    q = compute_Q_tau_dyn(
        sample_frame["velocity_dispersion_kms"],
        sample_frame["half_light_radius_pc"],
        min_radius_pc=1.0,
    )
    assert np.all(np.isfinite(q))
    assert q.iloc[1] == pytest.approx(25.0)


def test_proxy_columns_created(sample_frame: pd.DataFrame) -> None:
    out = add_tau_proxies(sample_frame, min_radius_pc=1.0)
    for col in PROXY_COLUMNS:
        assert col in out.columns
        assert out[col].notna().all()


def test_baryon_and_metal_formulas(sample_frame: pd.DataFrame) -> None:
    r = np.maximum(sample_frame["half_light_radius_pc"], 1.0)
    q_b = compute_Q_tau_baryon(
        sample_frame["stellar_mass_msun"],
        sample_frame["half_light_radius_pc"],
        min_radius_pc=1.0,
    )
    assert q_b.iloc[0] == pytest.approx(1e5 / 100.0 ** 2)

    q_m = compute_Q_tau_metal(
        sample_frame["metallicity_feh"],
        sample_frame["velocity_dispersion_kms"],
        sample_frame["half_light_radius_pc"],
        min_radius_pc=1.0,
    )
    assert q_m.iloc[0] == pytest.approx(2.0 * 10.0 / 100.0)
