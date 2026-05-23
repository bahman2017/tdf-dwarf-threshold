"""Independent replication of McConnachie τ results against LVDB."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from tdf_dwarf.ingestion import CatalogNotFoundError

logger = logging.getLogger(__name__)

STATUS_STRONG = "strong"
STATUS_PARTIAL = "partial"
STATUS_FAIL = "fail"
OUTCOME_PASS = "pass"
OUTCOME_PARTIAL = "partial"
OUTCOME_FAIL = "fail"


def classify_delta_aic(delta_aic: float, *, strong_threshold: float = -10.0) -> str:
    """Classify τ-augmented improvement vs baseline (negative ΔAIC is better)."""
    if not np.isfinite(delta_aic):
        return "unknown"
    if delta_aic < strong_threshold:
        return STATUS_STRONG
    if delta_aic < 0:
        return STATUS_PARTIAL
    return STATUS_FAIL


def _tau_model_id(primary_proxy: str) -> str:
    proxy = primary_proxy.strip()
    if not proxy.startswith("log_"):
        proxy = f"log_{proxy}"
    return f"baseline_plus_{proxy}"


def _row_for_model(
    df: pd.DataFrame,
    family: str,
    model_id: str,
) -> pd.Series | None:
    if df.empty:
        return None
    mask = (df["family"] == family) & (df["model_id"] == model_id)
    hits = df.loc[mask]
    if hits.empty:
        return None
    return hits.iloc[0]


def compare_replication_results(
    reference_df: pd.DataFrame,
    new_df: pd.DataFrame,
    *,
    primary_family: str = "dynamical_compactness",
    primary_proxy: str = "log_Q_tau_dyn",
    strong_threshold: float = -10.0,
) -> pd.DataFrame:
    """
    Compare McConnachie (reference) and LVDB (new) baseline-comparison tables.

    Primary criterion: τ-augmented dynamical compactness has ΔAIC < 0 vs baseline.
    Replication outcome on LVDB: pass (ΔAIC < -10), partial (-10 ≤ ΔAIC < 0), fail (≥ 0).
    """
    model_id = _tau_model_id(primary_proxy)
    ref_row = _row_for_model(reference_df, primary_family, model_id)
    new_row = _row_for_model(new_df, primary_family, model_id)

    rows: list[dict[str, Any]] = []

    def _pack_row(
        label: str,
        family: str,
        mid: str,
        ref: pd.Series | None,
        new: pd.Series | None,
        *,
        is_primary: bool = False,
    ) -> None:
        ref_daic = float(ref["delta_aic"]) if ref is not None else np.nan
        new_daic = float(new["delta_aic"]) if new is not None else np.nan
        ref_status = classify_delta_aic(ref_daic, strong_threshold=strong_threshold)
        new_status = classify_delta_aic(new_daic, strong_threshold=strong_threshold)

        discovery_confirmed = np.isfinite(ref_daic) and ref_daic < 0
        if not discovery_confirmed:
            outcome = OUTCOME_FAIL
        elif new_status == STATUS_STRONG:
            outcome = OUTCOME_PASS
        elif new_status == STATUS_PARTIAL:
            outcome = OUTCOME_PARTIAL
        else:
            outcome = OUTCOME_FAIL

        rows.append(
            {
                "criterion": label,
                "family": family,
                "model_id": mid,
                "is_primary": is_primary,
                "reference_delta_aic": ref_daic,
                "reference_status": ref_status,
                "reference_n": int(ref["n"]) if ref is not None and pd.notna(ref.get("n")) else np.nan,
                "lvdb_delta_aic": new_daic,
                "lvdb_status": new_status,
                "lvdb_n": int(new["n"]) if new is not None and pd.notna(new.get("n")) else np.nan,
                "reference_discovery_signal": discovery_confirmed,
                "replication_outcome": outcome,
                "strong_threshold": strong_threshold,
            }
        )

    _pack_row(
        "primary_tau_dynamical_compactness",
        primary_family,
        model_id,
        ref_row,
        new_row,
        is_primary=True,
    )

    if not new_df.empty:
        for family in sorted(new_df["family"].dropna().unique()):
            for proxy in ("log_Q_tau_dyn", "log_Q_tau_baryon", "log_Q_tau_combined"):
                mid = _tau_model_id(proxy)
                if family == primary_family and mid == model_id:
                    continue
                _pack_row(
                    f"secondary_{family}_{proxy}",
                    family,
                    mid,
                    _row_for_model(reference_df, family, mid),
                    _row_for_model(new_df, family, mid),
                )

    return pd.DataFrame(rows)


def _replication_interpretation(summary: pd.DataFrame) -> str:
    if summary.empty:
        return "Replication not evaluated (missing reference or LVDB model metrics)."

    primary = summary[summary.get("is_primary", False) == True]  # noqa: E712
    if primary.empty:
        primary = summary.iloc[[0]]

    row = primary.iloc[0]
    outcome = row.get("replication_outcome", OUTCOME_FAIL)
    ref_d = row.get("reference_delta_aic", np.nan)
    lvdb_d = row.get("lvdb_delta_aic", np.nan)

    parts = [
        "McConnachie was the discovery dataset; LVDB is an independent replication catalog. "
        "τ-proxy weights and model families were fixed from McConnachie (no re-tuning on LVDB).",
    ]

    if not row.get("reference_discovery_signal", False):
        parts.append(
            f" Reference dynamical-compactness τ signal was not present (ΔAIC={ref_d:.1f}); "
            "replication is inconclusive."
        )
        return " ".join(parts)

    if outcome == OUTCOME_PASS:
        parts.append(
            f" **Replication: pass (strong).** LVDB τ-augmented dynamical compactness "
            f"improves over baseline (ΔAIC={lvdb_d:.1f}, same sign as reference ΔAIC={ref_d:.1f})."
        )
    elif outcome == OUTCOME_PARTIAL:
        parts.append(
            f" **Replication: partial.** LVDB shows a modest τ gain (ΔAIC={lvdb_d:.1f}) "
            f"while McConnachie was stronger (ΔAIC={ref_d:.1f})."
        )
    else:
        parts.append(
            f" **Replication: fail.** LVDB does not reproduce the McConnachie τ improvement "
            f"(LVDB ΔAIC={lvdb_d:.1f} vs reference ΔAIC={ref_d:.1f})."
        )

    return " ".join(parts)


def run_replication(
    baseline_result: dict[str, Any],
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Load McConnachie reference metrics, compare to current run, write summary."""
    rep_cfg = config.get("replication", {})
    if not rep_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "Replication disabled in config."}

    ref_path = resolve_path(
        rep_cfg.get(
            "reference_results_csv",
            "outputs/tables/baseline_vs_tau_models.csv",
        )
    )
    out_path = resolve_path(
        rep_cfg.get(
            "output_table",
            "outputs/tables/replication_summary.csv",
        )
    )

    if not ref_path.exists():
        msg = (
            f"Reference baseline table missing: {ref_path}. "
            "Run configs/real_catalog.yaml first to produce McConnachie discovery metrics."
        )
        logger.warning(msg)
        return {"skipped": True, "interpretation": msg, "summary": pd.DataFrame()}

    new_metrics = baseline_result.get("metrics", pd.DataFrame())
    if new_metrics.empty:
        return {
            "skipped": True,
            "interpretation": "LVDB baseline comparison produced no metrics.",
            "summary": pd.DataFrame(),
        }

    reference_df = pd.read_csv(ref_path)
    summary = compare_replication_results(
        reference_df,
        new_metrics,
        primary_family=str(rep_cfg.get("primary_family", "dynamical_compactness")),
        primary_proxy=str(rep_cfg.get("primary_proxy", "log_Q_tau_dyn")),
        strong_threshold=float(rep_cfg.get("strong_threshold", -10.0)),
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out_path, index=False)

    interpretation = _replication_interpretation(summary)
    primary = summary[summary.get("is_primary", False) == True]  # noqa: E712
    outcome = (
        primary.iloc[0]["replication_outcome"]
        if not primary.empty
        else OUTCOME_FAIL
    )

    return {
        "skipped": False,
        "summary": summary,
        "output_path": out_path,
        "reference_path": ref_path,
        "interpretation": interpretation,
        "replication_outcome": outcome,
        "reference_metrics": reference_df,
        "lvdb_metrics": new_metrics,
    }


def try_load_lvdb_catalog(path: Path, config: dict[str, Any]) -> tuple[pd.DataFrame | None, str]:
    """Load LVDB catalog or return (None, message) when file is absent."""
    from tdf_dwarf.ingestion import load_catalog

    if not path.exists():
        return None, f"LVDB catalog not found: {path}"
    try:
        return load_catalog(path, config), ""
    except CatalogNotFoundError as exc:
        return None, str(exc)
