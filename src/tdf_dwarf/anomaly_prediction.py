"""Predict dwarf anomaly categories from τ-dominance and structural baselines."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.preprocessing import StandardScaler

from tdf_dwarf.mass_discrepancy import add_mass_discrepancy_columns
from tdf_dwarf.populations import (
    LOW_METALLICITY_THRESHOLD,
    ULTRA_FAINT_LUM_THRESHOLD,
    merge_tau_sensitivity,
)
from tdf_dwarf.structural_analysis import add_log_columns, safe_log10
from tdf_dwarf.tau_dominance import classify_tau_dominance, merge_catalog_with_tau_reconstruction

logger = logging.getLogger(__name__)

NAME_COLUMN = "galaxy_name"
ULTRA_FAINT_LUM = ULTRA_FAINT_LUM_THRESHOLD
LOW_METALLICITY = LOW_METALLICITY_THRESHOLD

BASELINE_FEATURES = (
    "log_stellar_mass_msun",
    "log_half_light_radius_pc",
    "log_luminosity_lsun",
)
TAU_FEATURES = (
    "tau_mass_fraction",
    "log_tau_to_stellar_ratio",
    "log_a_tau_eff",
)
ANOMALY_LABELS = [
    "anomaly_high_mass_discrepancy",
    "anomaly_ultra_faint",
    "anomaly_low_metallicity",
    "anomaly_high_dispersion",
    "anomaly_diffuse",
    "anomaly_environment_sensitive",
]
MIN_CLASS = 3
MIN_CV = 15


def _logistic_log_likelihood(y: np.ndarray, prob: np.ndarray) -> float:
    eps = 1e-12
    p = np.clip(prob, eps, 1.0 - eps)
    return float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))


def _aic_from_loglik(loglik: float, n_params: int) -> float:
    return float(-2 * loglik + 2 * n_params)


def _luminosity_residual(
    df: pd.DataFrame,
    target_col: str,
    lum_col: str = "log_luminosity_lsun",
) -> pd.Series:
    """Residual of log target vs log luminosity (OLS)."""
    sub = df[[lum_col, target_col]].dropna()
    if len(sub) < 5:
        return pd.Series(np.nan, index=df.index)
    x = sub[lum_col].astype(float).values
    y = sub[target_col].astype(float).values
    X = np.column_stack([np.ones(len(x)), x])
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ coef
    resid = pd.Series(np.nan, index=df.index)
    resid.loc[sub.index] = y - pred
    return resid


def build_anomaly_labels(df: pd.DataFrame) -> pd.DataFrame:
    """Binary anomaly flags from catalog + τ reconstruction (dataset-local percentiles)."""
    work = add_log_columns(df.copy())
    if "log_mass_discrepancy" not in work.columns:
        work = add_mass_discrepancy_columns(work)

    log_md = pd.to_numeric(work["log_mass_discrepancy"], errors="coerce")
    p75_md = log_md.quantile(0.75)
    work["anomaly_high_mass_discrepancy"] = log_md > p75_md

    lum = pd.to_numeric(work.get("luminosity_lsun"), errors="coerce")
    work["anomaly_ultra_faint"] = lum < ULTRA_FAINT_LUM

    feh = pd.to_numeric(work.get("metallicity_feh"), errors="coerce")
    work["anomaly_low_metallicity"] = feh < LOW_METALLICITY

    if "log_velocity_dispersion_kms" not in work.columns and "velocity_dispersion_kms" in work.columns:
        work["log_velocity_dispersion_kms"] = safe_log10(work["velocity_dispersion_kms"])

    sigma_res = _luminosity_residual(work, "log_velocity_dispersion_kms")
    work["sigma_lum_residual"] = sigma_res
    p75_sig = sigma_res.quantile(0.75)
    work["anomaly_high_dispersion"] = sigma_res > p75_sig

    if "log_half_light_radius_pc" in work.columns:
        rh_res = _luminosity_residual(work, "log_half_light_radius_pc")
        work["rh_lum_residual"] = rh_res
        p75_rh = rh_res.quantile(0.75)
        work["anomaly_diffuse"] = rh_res > p75_rh
    else:
        work["anomaly_diffuse"] = False

    env_flags: list[pd.Series] = []
    if "tau_sensitive_score" in work.columns:
        score = pd.to_numeric(work["tau_sensitive_score"], errors="coerce")
        if score.notna().sum() >= MIN_CLASS:
            env_flags.append(score > score.quantile(0.75))

    if "pericenter_kpc" in work.columns:
        peri = pd.to_numeric(work["pericenter_kpc"], errors="coerce")
        if peri.notna().sum() >= MIN_CLASS:
            env_flags.append(peri < peri.quantile(0.25))

    if env_flags:
        combined = env_flags[0]
        for s in env_flags[1:]:
            combined = combined | s
        work["anomaly_environment_sensitive"] = combined.fillna(False)
    else:
        work["anomaly_environment_sensitive"] = False

    work["anomaly_score"] = work[ANOMALY_LABELS].astype(int).sum(axis=1)
    return work


def _fit_logistic_model(
    X: np.ndarray,
    y: np.ndarray,
    *,
    n_folds: int = 5,
) -> dict[str, Any]:
    """Fit scaled logistic regression and return metrics."""
    n = len(y)
    n_params = X.shape[1] + 1
    scaler = StandardScaler()
    Xs = scaler.fit_transform(X)
    model = LogisticRegression(max_iter=2000, random_state=42)
    model.fit(Xs, y)
    prob = model.predict_proba(Xs)[:, 1]
    pred = (prob >= 0.5).astype(int)

    loglik = _logistic_log_likelihood(y, prob)
    out: dict[str, Any] = {
        "n": n,
        "n_params": n_params,
        "accuracy": float(accuracy_score(y, pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y, pred)),
        "log_likelihood": loglik,
        "aic": _aic_from_loglik(loglik, n_params),
        "roc_auc": np.nan,
        "cv_balanced_accuracy": np.nan,
    }

    if len(np.unique(y)) >= 2:
        try:
            out["roc_auc"] = float(roc_auc_score(y, prob))
        except ValueError:
            pass

    min_class = min(int((y == 0).sum()), int((y == 1).sum()))
    if n >= MIN_CV and min_class >= 2:
        n_splits = min(n_folds, min_class)
        try:
            cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)
            cv_pred = cross_val_predict(model, Xs, y, cv=cv, method="predict")
            out["cv_balanced_accuracy"] = float(balanced_accuracy_score(y, cv_pred))
        except ValueError:
            pass

    return out


def prediction_models(
    df: pd.DataFrame,
    *,
    dataset: str = "",
) -> pd.DataFrame:
    """Compare baseline vs τ-augmented logistic models per anomaly label."""
    rows: list[dict[str, Any]] = []

    for label in ANOMALY_LABELS:
        if label not in df.columns:
            continue
        base_cols = [c for c in BASELINE_FEATURES if c in df.columns]
        tau_cols = base_cols + [c for c in TAU_FEATURES if c in df.columns]
        cols_needed = list(dict.fromkeys(tau_cols + [label]))
        sub = df[cols_needed].dropna()
        y = sub[label].astype(int).values
        if len(np.unique(y)) < 2 or min(int((y == 0).sum()), int((y == 1).sum())) < MIN_CLASS:
            rows.append(
                {
                    "dataset": dataset,
                    "anomaly_label": label,
                    "model_id": "skipped",
                    "n": len(sub),
                    "n_positive": int(y.sum()),
                    "accuracy": np.nan,
                    "balanced_accuracy": np.nan,
                    "roc_auc": np.nan,
                    "log_likelihood": np.nan,
                    "aic": np.nan,
                    "cv_balanced_accuracy": np.nan,
                    "delta_aic_vs_baseline": np.nan,
                    "features": "",
                }
            )
            continue

        for model_id, feats in (
            ("baseline", base_cols),
            ("tau_dominance", tau_cols),
        ):
            if len(feats) < 2:
                continue
            X = sub[feats].astype(float).values
            metrics = _fit_logistic_model(X, y)
            rows.append(
                {
                    "dataset": dataset,
                    "anomaly_label": label,
                    "model_id": model_id,
                    "n": metrics["n"],
                    "n_positive": int(y.sum()),
                    "accuracy": metrics["accuracy"],
                    "balanced_accuracy": metrics["balanced_accuracy"],
                    "roc_auc": metrics["roc_auc"],
                    "log_likelihood": metrics["log_likelihood"],
                    "aic": metrics["aic"],
                    "cv_balanced_accuracy": metrics["cv_balanced_accuracy"],
                    "delta_aic_vs_baseline": np.nan,
                    "features": ",".join(feats),
                }
            )

        base_row = next((r for r in rows if r["anomaly_label"] == label and r["model_id"] == "baseline"), None)
        tau_row = next((r for r in rows if r["anomaly_label"] == label and r["model_id"] == "tau_dominance"), None)
        if base_row and tau_row and np.isfinite(base_row["aic"]) and np.isfinite(tau_row["aic"]):
            tau_row["delta_aic_vs_baseline"] = float(tau_row["aic"] - base_row["aic"])

    return pd.DataFrame(rows)


def tau_anomaly_enrichment(
    df: pd.DataFrame,
    *,
    dataset: str = "",
    top_k_values: list[int] | None = None,
) -> pd.DataFrame:
    """Rank by tau_to_stellar_ratio; enrichment and odds ratio per anomaly."""
    if "tau_to_stellar_ratio" not in df.columns:
        return pd.DataFrame()

    top_k_values = top_k_values or [10, 20]
    ranked = df.sort_values("tau_to_stellar_ratio", ascending=False)
    n_total = len(ranked)
    base_rate: dict[str, float] = {}
    for label in ANOMALY_LABELS:
        if label in ranked.columns:
            base_rate[label] = float(ranked[label].mean())

    rows: list[dict[str, Any]] = []
    for label in ANOMALY_LABELS:
        if label not in ranked.columns:
            continue
        y_all = ranked[label].astype(bool)
        for k in top_k_values:
            if k > n_total:
                continue
            top = ranked.head(k)
            y_top = top[label].astype(bool)
            enrich = float(y_top.mean() / base_rate[label]) if base_rate[label] > 0 else np.nan

            a = int(y_top.sum())
            b = k - a
            c = int(y_all.sum()) - a
            d = n_total - k - c
            if b > 0 and c > 0:
                odds_ratio = (a * d) / (b * c) if b * c > 0 else np.nan
            else:
                odds_ratio = np.nan

            rows.append(
                {
                    "dataset": dataset,
                    "anomaly_label": label,
                    "top_k": k,
                    "n_total": n_total,
                    "n_anomaly_in_top_k": a,
                    "fraction_anomaly_in_top_k": float(y_top.mean()),
                    "baseline_fraction": base_rate[label],
                    "enrichment_ratio": enrich,
                    "odds_ratio": odds_ratio,
                }
            )

    return pd.DataFrame(rows)


def prepare_anomaly_frame(
    catalog: pd.DataFrame,
    tau_df: pd.DataFrame,
    *,
    residuals: pd.DataFrame | None = None,
    orbit_df: pd.DataFrame | None = None,
    td_cfg: dict[str, Any] | None = None,
) -> pd.DataFrame:
    """Merge inputs and build anomaly + τ-dominance labels."""
    merged = merge_catalog_with_tau_reconstruction(catalog, tau_df)
    if residuals is not None and not residuals.empty:
        merged = merge_tau_sensitivity(merged, residuals)
    if orbit_df is not None and not orbit_df.empty:
        if "pericenter_kpc" in orbit_df.columns:
            ocols = [NAME_COLUMN, "pericenter_kpc"]
            merged = merged.merge(
                orbit_df[ocols].drop_duplicates(NAME_COLUMN),
                on=NAME_COLUMN,
                how="left",
            )

    td_cfg = td_cfg or {}
    merged = classify_tau_dominance(
        merged,
        tau_dominated_threshold=float(
            td_cfg.get("tau_dominated_threshold", 0.90)
        ),
        extreme_tau_threshold=float(td_cfg.get("extreme_tau_threshold", 0.99)),
        high_tau_stellar_threshold=float(
            td_cfg.get("high_tau_to_stellar_threshold", 100)
        ),
        extreme_tau_stellar_threshold=float(
            td_cfg.get("extreme_tau_to_stellar_threshold", 1000)
        ),
    )
    return build_anomaly_labels(merged)


def _interpret_prediction(
    pred_df: pd.DataFrame,
    enrich_df: pd.DataFrame,
    dataset: str,
) -> str:
    parts = [
        f"Dataset **{dataset}**: anomaly labels use in-sample 75th-percentile cuts "
        "(and fixed ultra-faint / low-metallicity thresholds) — not tuned per anomaly.",
        "If τ-dominance features improve logistic prediction (lower AIC, higher AUC) "
        "or enrich top-τ ranks with anomalies, τ behaves like an effective DM-like "
        "organizer for dwarf oddities. If not, τ may mainly restate dynamical mass discrepancy.",
    ]

    if not pred_df.empty:
        tau = pred_df[pred_df["model_id"] == "tau_dominance"]
        improved = tau[
            pd.to_numeric(tau["delta_aic_vs_baseline"], errors="coerce") < -2
        ]
        if not improved.empty:
            labs = ", ".join(improved["anomaly_label"].tolist())
            parts.append(f"τ model beats baseline (ΔAIC<-2) for: {labs}.")

    if not enrich_df.empty:
        strong = enrich_df[enrich_df["enrichment_ratio"] > 1.5]
        if not strong.empty:
            ex = strong.sort_values("enrichment_ratio", ascending=False).iloc[0]
            parts.append(
                f"Strong top-k enrichment: {ex['anomaly_label']} "
                f"(k={int(ex['top_k'])}, ratio={ex['enrichment_ratio']:.2f})."
            )

    return " ".join(parts)


def _append_dataset_csv(path: Path, df: pd.DataFrame, dataset: str) -> None:
    if path.exists() and not df.empty and "dataset" in df.columns:
        existing = pd.read_csv(path)
        existing = existing[existing["dataset"] != dataset]
        df = pd.concat([existing, df], ignore_index=True)
    df.to_csv(path, index=False)


def run_anomaly_prediction(
    catalog: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
    tau_df: pd.DataFrame | None = None,
    residuals: pd.DataFrame | None = None,
    orbit_df: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Run anomaly prediction and enrichment; save tables."""
    ap_cfg = config.get("anomaly_prediction", {})
    if not ap_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "Anomaly prediction disabled."}

    dataset = config.get("ingestion", {}).get("source_catalog", "catalog")

    if tau_df is None:
        recon_path = ap_cfg.get(
            "reconstruction_table",
            config.get("tau_reconstruction", {}).get(
                "per_galaxy_table",
                "outputs/tables/per_galaxy_tau_reconstruction.csv",
            ),
        )
        path = resolve_path(recon_path)
        if not path.exists():
            return {
                "skipped": True,
                "interpretation": f"τ reconstruction table not found: {path}",
            }
        tau_df = pd.read_csv(path)

    td_cfg = config.get("tau_dominance", {})
    frame = prepare_anomaly_frame(
        catalog,
        tau_df,
        residuals=residuals,
        orbit_df=orbit_df,
        td_cfg=td_cfg,
    )
    if len(frame) < 10:
        return {
            "skipped": True,
            "interpretation": "Insufficient galaxies for anomaly prediction.",
        }

    top_k = ap_cfg.get("top_k_values", [10, 20])
    pred_df = prediction_models(frame, dataset=dataset)
    enrich_df = tau_anomaly_enrichment(frame, dataset=dataset, top_k_values=top_k)

    pred_path = resolve_path(
        ap_cfg.get(
            "prediction_table",
            "outputs/tables/anomaly_prediction_results.csv",
        )
    )
    enrich_path = resolve_path(
        ap_cfg.get(
            "enrichment_table",
            "outputs/tables/tau_anomaly_enrichment.csv",
        )
    )
    for p in (pred_path, enrich_path):
        p.parent.mkdir(parents=True, exist_ok=True)

    _append_dataset_csv(Path(pred_path), pred_df, dataset)
    _append_dataset_csv(Path(enrich_path), enrich_df, dataset)

    interpretation = _interpret_prediction(pred_df, enrich_df, dataset)

    return {
        "skipped": False,
        "frame": frame,
        "prediction": pred_df,
        "enrichment": enrich_df,
        "prediction_path": pred_path,
        "enrichment_path": enrich_path,
        "interpretation": interpretation,
        "dataset": dataset,
    }
