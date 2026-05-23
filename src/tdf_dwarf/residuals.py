"""Per-galaxy residuals and outlier analysis for τ-augmented models."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression

from tdf_dwarf.baselines import (
    BASELINE_SPECS,
    MIN_SAMPLES,
    ModelSpec,
    _augmented_specs,
    fit_model,
)
from tdf_dwarf.structural_analysis import add_log_columns

NAME_COLUMN = "galaxy_name"


def _augmented_for_family(family: str) -> list[ModelSpec]:
    return [s for s in _augmented_specs() if s.family == family]


def best_tau_model_for_family(family: str, df: pd.DataFrame) -> ModelSpec | None:
    """Select τ-augmented model with lowest AIC within a baseline family."""
    best_spec: ModelSpec | None = None
    best_aic = np.inf
    for spec in _augmented_for_family(family):
        fit = fit_model(spec, df)
        if fit is None or not np.isfinite(fit.aic):
            continue
        if fit.aic < best_aic:
            best_aic = fit.aic
            best_spec = spec
    return best_spec


def predict_per_galaxy(spec: ModelSpec, df: pd.DataFrame) -> pd.DataFrame | None:
    """Fit model and return per-galaxy observed values and predictions."""
    if NAME_COLUMN not in df.columns:
        return None

    cols = [NAME_COLUMN, spec.target, *spec.features]
    missing = [c for c in cols if c not in df.columns]
    if missing:
        return None

    subset = df[cols].dropna().copy()
    n_params = len(spec.features) + 1
    if len(subset) < max(MIN_SAMPLES, n_params + 1):
        return None

    y = subset[spec.target].astype(float)
    X = subset[list(spec.features)].astype(float)
    model = LinearRegression()
    model.fit(X, y)
    pred = model.predict(X)

    return pd.DataFrame(
        {
            NAME_COLUMN: subset[NAME_COLUMN].astype(str).values,
            "observed": y.values,
            "predicted": pred,
            "residual": (y - pred).values,
        }
    )


def compute_model_residuals(df: pd.DataFrame) -> pd.DataFrame:
    """Per-galaxy baseline vs best τ-augmented residuals for each family."""
    work = add_log_columns(df) if "log_Q_tau_dyn" not in df.columns else df
    rows: list[dict[str, Any]] = []

    for base_spec in BASELINE_SPECS:
        family = base_spec.family
        tau_spec = best_tau_model_for_family(family, work)
        if tau_spec is None:
            continue

        base_pred = predict_per_galaxy(base_spec, work)
        tau_pred = predict_per_galaxy(tau_spec, work)
        if base_pred is None or tau_pred is None:
            continue

        merged = base_pred.merge(
            tau_pred,
            on=NAME_COLUMN,
            suffixes=("_baseline", "_tau"),
        )
        merged["family"] = family
        merged["target"] = base_spec.target
        merged["tau_model_id"] = tau_spec.model_id
        merged["baseline_residual"] = merged["residual_baseline"]
        merged["tau_residual"] = merged["residual_tau"]
        merged["residual_improvement"] = merged["baseline_residual"].abs() - merged[
            "tau_residual"
        ].abs()

        for _, row in merged.iterrows():
            rows.append(
                {
                    NAME_COLUMN: row[NAME_COLUMN],
                    "family": family,
                    "target": base_spec.target,
                    "tau_model_id": tau_spec.model_id,
                    "observed": row["observed_baseline"],
                    "baseline_pred": row["predicted_baseline"],
                    "tau_pred": row["predicted_tau"],
                    "baseline_residual": row["baseline_residual"],
                    "tau_residual": row["tau_residual"],
                    "residual_improvement": row["residual_improvement"],
                }
            )

    return pd.DataFrame(rows)


def add_outlier_flags(residuals: pd.DataFrame) -> pd.DataFrame:
    """Flag τ-helped/hurt galaxies and extreme residuals."""
    out = residuals.copy()
    out["tau_helped_strongly"] = False
    out["tau_hurt_strongly"] = False
    out["extreme_baseline_outlier"] = False
    out["extreme_tau_outlier"] = False

    for family, group in out.groupby("family"):
        imp = group["residual_improvement"]
        p75 = imp.quantile(0.75)
        p25 = imp.quantile(0.25)

        base_std = group["baseline_residual"].std()
        tau_std = group["tau_residual"].std()
        base_thr = 2.0 * base_std if base_std > 0 else np.inf
        tau_thr = 2.0 * tau_std if tau_std > 0 else np.inf

        idx = group.index
        out.loc[idx, "tau_helped_strongly"] = imp > p75
        out.loc[idx, "tau_hurt_strongly"] = imp < p25
        out.loc[idx, "extreme_baseline_outlier"] = group["baseline_residual"].abs() > base_thr
        out.loc[idx, "extreme_tau_outlier"] = group["tau_residual"].abs() > tau_thr

    return out


def rank_tau_helped_and_hurt(residuals: pd.DataFrame) -> pd.DataFrame:
    """Rank galaxies most improved or worsened by τ within each family."""
    rows: list[dict[str, Any]] = []

    for family, group in residuals.groupby("family"):
        helped = group.sort_values("residual_improvement", ascending=False)
        hurt = group.sort_values("residual_improvement", ascending=True)

        for rank, (_, row) in enumerate(helped.iterrows(), start=1):
            rows.append(
                {
                    "family": family,
                    NAME_COLUMN: row[NAME_COLUMN],
                    "rank_type": "most_helped",
                    "rank": rank,
                    "residual_improvement": row["residual_improvement"],
                    "baseline_residual": row["baseline_residual"],
                    "tau_residual": row["tau_residual"],
                    "tau_model_id": row.get("tau_model_id", ""),
                }
            )
        for rank, (_, row) in enumerate(hurt.iterrows(), start=1):
            rows.append(
                {
                    "family": family,
                    NAME_COLUMN: row[NAME_COLUMN],
                    "rank_type": "most_worsened",
                    "rank": rank,
                    "residual_improvement": row["residual_improvement"],
                    "baseline_residual": row["baseline_residual"],
                    "tau_residual": row["tau_residual"],
                    "tau_model_id": row.get("tau_model_id", ""),
                }
            )

    return pd.DataFrame(rows)


def _distribution_summary(residuals: pd.DataFrame) -> dict[str, Any]:
    """Summarize whether τ gains are outlier-driven or broad."""
    helped = residuals["tau_helped_strongly"].sum()
    hurt = residuals["tau_hurt_strongly"].sum()
    n_families = residuals["family"].nunique()
    n_rows = len(residuals)
    median_imp = residuals.groupby("family")["residual_improvement"].median()
    return {
        "n_galaxy_family_rows": n_rows,
        "n_families": n_families,
        "n_tau_helped_strongly": int(helped),
        "n_tau_hurt_strongly": int(hurt),
        "median_improvement_by_family": median_imp.to_dict(),
        "fraction_positive_improvement": float((residuals["residual_improvement"] > 0).mean()),
    }


def run_residual_analysis(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Compute residuals, rankings, flags, and save tables."""
    res_cfg = config.get("residual_analysis", {})
    per_galaxy = compute_model_residuals(df)
    if per_galaxy.empty:
        return {
            "per_galaxy": per_galaxy,
            "rankings": pd.DataFrame(),
            "summary": {},
            "per_galaxy_path": None,
            "rankings_path": None,
        }

    per_galaxy = add_outlier_flags(per_galaxy)
    rankings = rank_tau_helped_and_hurt(per_galaxy)

    per_path = resolve_path(
        res_cfg.get("per_galaxy_table", "outputs/tables/per_galaxy_residuals.csv")
    )
    rank_path = resolve_path(
        res_cfg.get("rankings_table", "outputs/tables/tau_outlier_rankings.csv")
    )
    per_path.parent.mkdir(parents=True, exist_ok=True)
    per_galaxy.to_csv(per_path, index=False)
    rankings.to_csv(rank_path, index=False)

    summary = _distribution_summary(per_galaxy)
    top_helped = (
        per_galaxy.sort_values("residual_improvement", ascending=False)
        .groupby("family")
        .head(3)
    )
    top_hurt = (
        per_galaxy.sort_values("residual_improvement", ascending=True)
        .groupby("family")
        .head(3)
    )

    return {
        "per_galaxy": per_galaxy,
        "rankings": rankings,
        "summary": summary,
        "top_helped": top_helped,
        "top_hurt": top_hurt,
        "per_galaxy_path": per_path,
        "rankings_path": rank_path,
    }
