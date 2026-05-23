"""Tests for LVDB dwarf-only filtering."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from tdf_dwarf.lvdb_filters import (
    DWARF_ONLY_OUTCOME_STRONG,
    build_filter_summary,
    dwarf_only_replication_verdict,
    filter_lvdb_dwarfs,
    run_lvdb_dwarf_filter,
)
from tdf_dwarf.pipeline import run_pipeline


def _dwarf_row(name: str = "DracoLike") -> dict:
    return {
        "galaxy_name": name,
        "distance_kpc": 80.0,
        "half_light_radius_pc": 250.0,
        "luminosity_lsun": 1e6,
        "stellar_mass_msun": 1e6,
        "velocity_dispersion_kms": 9.0,
        "type": "dwarf_galaxy",
        "table": "dwarf_mw",
    }


def _compact_cluster_row(name: str = "NGC104") -> dict:
    return {
        "galaxy_name": name,
        "distance_kpc": 5.0,
        "half_light_radius_pc": 5.0,
        "luminosity_lsun": 1e5,
        "stellar_mass_msun": 1e5,
        "velocity_dispersion_kms": 15.0,
        "type": "dwarf_galaxy",
        "table": "gc_harris",
    }


def test_compact_systems_removed() -> None:
    df = pd.DataFrame([_dwarf_row("GoodDwarf"), _compact_cluster_row("Pal5")])
    out = filter_lvdb_dwarfs(df)
    assert bool(out.loc[out["galaxy_name"] == "GoodDwarf", "is_dwarf_candidate"].iloc[0])
    assert not bool(out.loc[out["galaxy_name"] == "Pal5", "is_dwarf_candidate"].iloc[0])
    reason = out.loc[out["galaxy_name"] == "Pal5", "exclusion_reason"].iloc[0]
    assert "name_cluster_like" in reason or "half_light_radius_below_20pc"


def test_dwarf_candidates_retained() -> None:
    df = pd.DataFrame([_dwarf_row(f"Dwarf_{i}") for i in range(8)])
    out = filter_lvdb_dwarfs(df)
    assert out["is_dwarf_candidate"].sum() == 8


def test_exclusion_reason_counts() -> None:
    df = pd.DataFrame(
        [
            _dwarf_row("Keep"),
            _compact_cluster_row("Terzan1"),
            {
                "galaxy_name": "Tiny",
                "half_light_radius_pc": 10.0,
                "luminosity_lsun": 1e6,
                "stellar_mass_msun": 1e6,
                "velocity_dispersion_kms": 8.0,
            },
        ]
    )
    annotated = filter_lvdb_dwarfs(df)
    summary = build_filter_summary(annotated)
    excl = summary[summary["metric"] == "exclusion_reason"]
    assert not excl.empty
    assert int(excl["count"].sum()) >= 2


def test_dwarf_only_verdict_strings() -> None:
    assert dwarf_only_replication_verdict(-15.0) == DWARF_ONLY_OUTCOME_STRONG
    assert "partial" in dwarf_only_replication_verdict(-3.0)
    assert "failed" in dwarf_only_replication_verdict(2.0)


def test_pipeline_dwarf_only_config(tmp_path: Path) -> None:
    raw_path = tmp_path / "data" / "raw" / "lvdb_catalog.csv"
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    rows = [_dwarf_row(f"Dwarf_{i}") for i in range(12)]
    pd.DataFrame(rows).to_csv(raw_path, index=False)

    config_dir = tmp_path / "configs"
    config_dir.mkdir()
    ref_baseline = tmp_path / "outputs" / "tables" / "baseline_vs_tau_models.csv"
    ref_baseline.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        [
            {
                "family": "dynamical_compactness",
                "model_id": "baseline",
                "target": "velocity_dispersion_kms",
                "features": "log_stellar_mass_msun,log_half_light_radius_pc",
                "is_baseline": True,
                "n": 10,
                "r2": 0.4,
                "adj_r2": 0.3,
                "rmse": 1.0,
                "aic": 100.0,
                "delta_aic": 0.0,
                "loocv_r2": np.nan,
            },
            {
                "family": "dynamical_compactness",
                "model_id": "baseline_plus_log_Q_tau_dyn",
                "target": "velocity_dispersion_kms",
                "features": "log_stellar_mass_msun,log_half_light_radius_pc,log_Q_tau_dyn",
                "is_baseline": False,
                "n": 10,
                "r2": 0.5,
                "adj_r2": 0.4,
                "rmse": 0.9,
                "aic": 80.0,
                "delta_aic": -20.0,
                "loocv_r2": np.nan,
            },
        ]
    ).to_csv(ref_baseline, index=False)

    cfg = {
        "data": {
            "input_csv": "data/raw/lvdb_catalog.csv",
            "mode": "real",
            "processed_csv": "data/processed/lvdb_dwarf_test.csv",
        },
        "ingestion": {
            "enabled": True,
            "format": "csv",
            "source_catalog": "LVDB",
            "mass_to_light_ratio": 1.0,
        },
        "filters": {"dwarf_only": True},
        "outputs": {
            "figures_dir": "outputs/figures",
            "tables_dir": "outputs/tables",
            "reports_dir": "outputs/reports",
            "model_summary": "outputs/tables/model_summary.csv",
            "report": "outputs/reports/lvdb_dwarf_test_report.md",
        },
        "tau_proxy": {
            "weights": {"Q_tau_dyn": 0.4, "Q_tau_baryon": 0.35, "Q_tau_metal": 0.25},
            "min_radius_pc": 1.0,
        },
        "analysis": {
            "target_column": "is_visible",
            "proxy_columns": ["Q_tau_dyn"],
        },
        "preprocessing": {
            "drop_rows_missing": [
                "half_light_radius_pc",
                "velocity_dispersion_kms",
                "stellar_mass_msun",
            ],
        },
        "structural_analysis": {"enabled": False},
        "residual_analysis": {"enabled": False},
        "population_analysis": {"enabled": False},
        "baseline_comparison": {
            "enabled": True,
            "output_table": "outputs/tables/lvdb_dwarf_only_baseline_vs_tau_models.csv",
        },
        "replication": {
            "enabled": True,
            "reference_results_csv": "outputs/tables/baseline_vs_tau_models.csv",
            "dwarf_only_output_table": "outputs/tables/lvdb_dwarf_only_replication_summary.csv",
        },
    }
    cfg_path = config_dir / "lvdb_dwarf_only.yaml"
    cfg_path.write_text(yaml.dump(cfg), encoding="utf-8")

    result = run_pipeline(cfg_path)
    assert len(result) >= 8
    assert (tmp_path / "outputs/tables/lvdb_dwarf_filter_summary.csv").exists()
    assert (
        tmp_path / "outputs/tables/lvdb_dwarf_only_replication_summary.csv"
    ).exists()

    filt = run_lvdb_dwarf_filter(pd.DataFrame(rows), cfg, resolve_path=lambda p: tmp_path / p)
    assert filt["n_dwarf"] == 12
