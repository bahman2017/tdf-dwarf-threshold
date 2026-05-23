"""Tests for population separation analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.populations import (
    BINARY_POPULATION_LABELS,
    assign_host_group,
    classify_populations,
    compare_populations,
    merge_tau_sensitivity,
    run_population_analysis,
    top_population_summary,
)


def _catalog(n: int = 25) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    return pd.DataFrame(
        {
            "galaxy_name": [f"Draco_{i}" if i % 2 else f"Segue_{i}" for i in range(n)],
            "luminosity_lsun": rng.uniform(1e3, 1e7, n),
            "metallicity_feh": rng.uniform(-2.8, -1.0, n),
            "half_light_radius_pc": rng.uniform(50, 400, n),
            "velocity_dispersion_kms": rng.uniform(3, 16, n),
        }
    )


def _residuals(names: list[str]) -> pd.DataFrame:
    rows = []
    for name in names:
        for imp in [0.1, -0.05, 0.2]:
            rows.append(
                {
                    "galaxy_name": name,
                    "family": "mass_metallicity",
                    "residual_improvement": imp,
                }
            )
    return pd.DataFrame(rows)


def test_population_labels_exist() -> None:
    df = classify_populations(_catalog())
    for label in BINARY_POPULATION_LABELS:
        assert label in df.columns
    assert "host_group" in df.columns
    assert assign_host_group("*Draco") == "Local_Group_other_or_MW_like"
    assert assign_host_group("Andromeda_I") == "M31_group"


def test_tau_sensitive_score_computed() -> None:
    cat = _catalog(10)
    res = _residuals(cat["galaxy_name"].tolist())
    merged = merge_tau_sensitivity(cat, res)
    assert merged["tau_sensitive_score"].notna().all()
    assert (merged["helped_count"] >= 0).all()
    expected_mean = res.groupby("galaxy_name")["residual_improvement"].mean()
    for name in cat["galaxy_name"]:
        row = merged[merged["galaxy_name"] == name].iloc[0]
        assert row["mean_residual_improvement"] == pytest.approx(
            expected_mean[name], rel=1e-5
        )


def test_population_csvs_created(tmp_path) -> None:
    cat = _catalog(20)
    res = _residuals(cat["galaxy_name"].tolist())
    config = {
        "population_analysis": {
            "comparison_table": "population_tau_sensitivity.csv",
            "summary_table": "tau_sensitive_population_summary.csv",
        }
    }
    result = run_population_analysis(
        cat, res, config, resolve_path=lambda p: tmp_path / p
    )
    assert result["comparison_path"].exists()
    assert result["summary_path"].exists()
    assert not result["comparison"].empty
    assert len(result["top_summary"]) <= 20


def test_empty_residuals_handled_safely() -> None:
    cat = _catalog(5)
    merged = merge_tau_sensitivity(cat, pd.DataFrame())
    assert "tau_sensitive_score" in merged.columns
    comp = compare_populations(merged)
    assert comp.empty or comp["n_galaxies"].min() >= 0


def test_small_groups_mannwhitney_safe() -> None:
    cat = _catalog(4)
    res = _residuals(cat["galaxy_name"].tolist()[:2])
    merged = merge_tau_sensitivity(cat, res)
    comp = compare_populations(merged)
    assert "mannwhitney_p_vs_opposite" in comp.columns


def test_top_summary_columns() -> None:
    cat = _catalog(15)
    res = _residuals(cat["galaxy_name"].tolist())
    merged = merge_tau_sensitivity(cat, res)
    top = top_population_summary(merged, top_n=5)
    assert len(top) == 5
    assert "luminosity_lsun" in top.columns
