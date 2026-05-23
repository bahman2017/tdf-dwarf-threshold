"""Tests for McConnachie vs LVDB replication."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from tdf_dwarf.replication import (
    OUTCOME_FAIL,
    OUTCOME_PARTIAL,
    OUTCOME_PASS,
    classify_delta_aic,
    compare_replication_results,
    run_replication,
)
from tdf_dwarf.pipeline import run_pipeline


def _metrics_row(family: str, model_id: str, delta_aic: float, n: int = 50) -> dict:
    return {
        "family": family,
        "model_id": model_id,
        "target": "velocity_dispersion_kms",
        "features": "x",
        "is_baseline": model_id == "baseline",
        "n": n,
        "r2": 0.5,
        "adj_r2": 0.48,
        "rmse": 1.0,
        "aic": 100.0,
        "delta_aic": delta_aic,
        "loocv_r2": np.nan,
    }


def test_classify_delta_aic_strong_partial_fail() -> None:
    assert classify_delta_aic(-15.0) == "strong"
    assert classify_delta_aic(-5.0) == "partial"
    assert classify_delta_aic(1.0) == "fail"
    assert classify_delta_aic(np.nan) == "unknown"


def test_compare_replication_outcomes() -> None:
    ref = pd.DataFrame(
        [
            _metrics_row("dynamical_compactness", "baseline", 0.0),
            _metrics_row(
                "dynamical_compactness", "baseline_plus_log_Q_tau_dyn", -25.0
            ),
        ]
    )
    new_strong = pd.DataFrame(
        [
            _metrics_row("dynamical_compactness", "baseline", 0.0),
            _metrics_row(
                "dynamical_compactness", "baseline_plus_log_Q_tau_dyn", -12.0
            ),
        ]
    )
    summary = compare_replication_results(ref, new_strong)
    primary = summary[summary["is_primary"]].iloc[0]
    assert primary["replication_outcome"] == OUTCOME_PASS

    new_fail = pd.DataFrame(
        [
            _metrics_row("dynamical_compactness", "baseline", 0.0),
            _metrics_row(
                "dynamical_compactness", "baseline_plus_log_Q_tau_dyn", 2.0
            ),
        ]
    )
    summary_fail = compare_replication_results(ref, new_fail)
    assert summary_fail[summary_fail["is_primary"]].iloc[0]["replication_outcome"] == OUTCOME_FAIL

    new_partial = pd.DataFrame(
        [
            _metrics_row("dynamical_compactness", "baseline", 0.0),
            _metrics_row(
                "dynamical_compactness", "baseline_plus_log_Q_tau_dyn", -3.0
            ),
        ]
    )
    summary_part = compare_replication_results(ref, new_partial)
    assert (
        summary_part[summary_part["is_primary"]].iloc[0]["replication_outcome"]
        == OUTCOME_PARTIAL
    )


def test_run_replication_writes_summary(tmp_path: Path) -> None:
    ref = pd.DataFrame(
        [
            _metrics_row("dynamical_compactness", "baseline", 0.0),
            _metrics_row(
                "dynamical_compactness", "baseline_plus_log_Q_tau_dyn", -20.0
            ),
        ]
    )
    ref_path = tmp_path / "reference.csv"
    ref.to_csv(ref_path, index=False)

    new_metrics = pd.DataFrame(
        [
            _metrics_row("dynamical_compactness", "baseline", 0.0),
            _metrics_row(
                "dynamical_compactness", "baseline_plus_log_Q_tau_dyn", -8.0
            ),
        ]
    )
    cfg = {
        "replication": {
            "enabled": True,
            "reference_results_csv": "reference.csv",
            "output_table": "replication_summary.csv",
        }
    }
    result = run_replication(
        {"metrics": new_metrics},
        cfg,
        resolve_path=lambda p: tmp_path / p,
    )
    assert not result["skipped"]
    assert result["output_path"].exists()
    assert result["replication_outcome"] == OUTCOME_PARTIAL


def test_missing_lvdb_catalog_skips_gracefully(tmp_path: Path) -> None:
    config_dir = tmp_path / "configs"
    config_dir.mkdir()
    cfg_path = config_dir / "lvdb.yaml"
    cfg_path.write_text(
        """
data:
  input_csv: data/raw/lvdb_catalog.csv
  mode: real
  processed_csv: data/processed/lvdb.csv
ingestion:
  enabled: true
  format: csv
  source_catalog: LVDB
outputs:
  figures_dir: outputs/figures
  tables_dir: outputs/tables
  reports_dir: outputs/reports
  model_summary: outputs/tables/model_summary.csv
  report: outputs/reports/lvdb_report.md
tau_proxy:
  weights:
    Q_tau_dyn: 0.4
    Q_tau_baryon: 0.35
    Q_tau_metal: 0.25
  min_radius_pc: 1.0
analysis:
  target_column: is_visible
  proxy_columns: [Q_tau_dyn]
preprocessing:
  drop_rows_missing: [half_light_radius_pc, velocity_dispersion_kms, stellar_mass_msun]
structural_analysis:
  enabled: false
baseline_comparison:
  enabled: false
replication:
  enabled: true
  reference_results_csv: outputs/tables/baseline_vs_tau_models.csv
""",
        encoding="utf-8",
    )
    result = run_pipeline(cfg_path)
    assert len(result) == 0
    report = (tmp_path / "outputs" / "reports" / "lvdb_report.md").read_text(
        encoding="utf-8"
    )
    assert "Independent replication" in report
    assert "not found" in report.lower() or "LVDB" in report
