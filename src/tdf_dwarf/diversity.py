"""Dwarf diversity problem: τ-effective explanations at fixed mass/luminosity."""

from __future__ import annotations

import logging
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LinearRegression

from tdf_dwarf.baselines import (
    MIN_SAMPLES,
    adjusted_r2,
    compute_aic,
    loocv_r2,
)
from tdf_dwarf.mass_discrepancy import add_mass_discrepancy_columns
from tdf_dwarf.structural_analysis import add_log_columns, safe_log10
from tdf_dwarf.tau_dominance import merge_catalog_with_tau_reconstruction

logger = logging.getLogger(__name__)

NAME_COLUMN = "galaxy_name"
LOOCV_MAX_N = 120
DEFAULT_MASS_TOL = 0.25
DEFAULT_LUM_TOL = 0.25

RESIDUAL_COLS = [
    "sigma_residual_at_fixed_mass",
    "sigma_residual_at_fixed_luminosity",
    "mass_discrepancy_residual_at_fixed_mass",
    "tau_ratio_residual_at_fixed_mass",
]

BASELINE_FITS = [
    ("sigma_at_mass", "log_velocity_dispersion_kms", ("log_stellar_mass_msun",), "sigma_residual_at_fixed_mass"),
    ("sigma_at_lum", "log_velocity_dispersion_kms", ("log_luminosity_lsun",), "sigma_residual_at_fixed_luminosity"),
    ("md_at_mass", "log_mass_discrepancy", ("log_stellar_mass_msun",), "mass_discrepancy_residual_at_fixed_mass"),
    ("tau_ratio_at_mass", "log_tau_to_stellar_ratio", ("log_stellar_mass_msun",), "tau_ratio_residual_at_fixed_mass"),
]

TAU_PREDICTORS = [
    "tau_mass_fraction",
    "log_tau_to_stellar_ratio",
    "log_a_tau_eff",
]
ENV_PREDICTORS = ["host_distance_kpc", "pericenter_kpc", "eccentricity"]


def _fit_residuals(
    df: pd.DataFrame,
    target: str,
    features: tuple[str, ...],
    out_col: str,
) -> pd.Series:
    """OLS residuals of target ~ features, aligned to df.index."""
    resid = pd.Series(np.nan, index=df.index)
    cols = [target, *features]
    if any(c not in df.columns for c in cols):
        return resid

    sub = df[cols].dropna()
    if len(sub) < MIN_SAMPLES:
        return resid

    y = sub[target].astype(float).values
    X = sub[list(features)].astype(float).values
    model = LinearRegression()
    model.fit(X, y)
    pred = model.predict(X)
    resid.loc[sub.index] = y - pred
    return resid


def compute_diversity_residuals(df: pd.DataFrame) -> pd.DataFrame:
    """Per-galaxy residuals from standard mass/luminosity scaling relations."""
    work = add_log_columns(df.copy())
    if "log_mass_discrepancy" not in work.columns:
        work = add_mass_discrepancy_columns(work)
    if "log_velocity_dispersion_kms" not in work.columns and "velocity_dispersion_kms" in work.columns:
        work["log_velocity_dispersion_kms"] = safe_log10(work["velocity_dispersion_kms"])
    if "log_tau_to_stellar_ratio" not in work.columns and "tau_to_stellar_ratio" in work.columns:
        work["log_tau_to_stellar_ratio"] = safe_log10(work["tau_to_stellar_ratio"])

    for _, target, feats, out_col in BASELINE_FITS:
        work[out_col] = _fit_residuals(work, target, feats, out_col)

    return work


def _fit_residual_explained(
    y: np.ndarray,
    X: np.ndarray | None,
    *,
    n_params: int,
) -> dict[str, Any]:
    """OLS metrics for predicting diversity residual (intercept-only if X is None)."""
    n = len(y)
    if n < MIN_SAMPLES:
        return {"n": n, "r2": np.nan, "adj_r2": np.nan, "rmse": np.nan, "aic": np.nan, "loocv_r2": np.nan}

    if X is None or X.shape[1] == 0:
        y_pred = np.full(n, float(np.mean(y)))
        n_params = 1
    else:
        model = LinearRegression()
        model.fit(X, y)
        y_pred = model.predict(X)

    residuals = y - y_pred
    rss = float(np.sum(residuals**2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - rss / ss_tot if ss_tot > 0 else np.nan
    rmse = float(np.sqrt(rss / n))
    adj = adjusted_r2(r2, n, max(n_params - 1, 1)) if X is not None else np.nan
    aic = compute_aic(n, rss, n_params)
    loocv = np.nan
    if X is not None and X.shape[1] > 0 and n < LOOCV_MAX_N:
        loocv = loocv_r2(X, y)

    return {
        "n": n,
        "r2": float(r2) if np.isfinite(r2) else np.nan,
        "adj_r2": float(adj) if np.isfinite(adj) else np.nan,
        "rmse": rmse,
        "aic": aic,
        "loocv_r2": float(loocv) if np.isfinite(loocv) else np.nan,
    }


def diversity_explained_by_tau(
    df: pd.DataFrame,
    *,
    dataset: str = "",
) -> pd.DataFrame:
    """Test whether τ (and environment) explain diversity residuals."""
    rows: list[dict[str, Any]] = []
    tau_feats = [c for c in TAU_PREDICTORS if c in df.columns]
    env_feats = [c for c in ENV_PREDICTORS if c in df.columns]
    extra = [c for c in ("log_Q_tau_dyn", "Q_tau_dyn") if c in df.columns]

    for resid_col in RESIDUAL_COLS:
        if resid_col not in df.columns:
            continue
        cols_needed = [resid_col] + tau_feats + env_feats + extra
        sub = df[cols_needed].dropna(subset=[resid_col])
        if len(sub) < MIN_SAMPLES:
            continue

        y = sub[resid_col].astype(float).values

        specs = [
            ("intercept_only", None, 1),
            ("tau_model", tau_feats, len(tau_feats) + 1),
            (
                "tau_plus_environment",
                tau_feats + env_feats,
                len(tau_feats) + len(env_feats) + 1,
            ),
        ]

        base_aic = np.nan
        for model_id, feat_list, n_p in specs:
            if feat_list:
                sub2 = sub[[resid_col, *feat_list]].dropna()
                if len(sub2) < max(MIN_SAMPLES, n_p + 1):
                    continue
                y2 = sub2[resid_col].astype(float).values
                X = sub2[list(feat_list)].astype(float).values
                metrics = _fit_residual_explained(y2, X, n_params=n_p)
                n_used = metrics["n"]
            else:
                metrics = _fit_residual_explained(y, None, n_params=1)
                n_used = metrics["n"]

            if model_id == "intercept_only":
                base_aic = metrics["aic"]

            delta_aic = (
                metrics["aic"] - base_aic
                if np.isfinite(metrics["aic"]) and np.isfinite(base_aic)
                else np.nan
            )

            rows.append(
                {
                    "dataset": dataset,
                    "residual_target": resid_col,
                    "model_id": model_id,
                    "n": n_used,
                    "r2": metrics["r2"],
                    "adj_r2": metrics["adj_r2"],
                    "rmse": metrics["rmse"],
                    "aic": metrics["aic"],
                    "delta_aic_vs_intercept": delta_aic,
                    "loocv_r2": metrics["loocv_r2"],
                    "features": ",".join(feat_list) if feat_list else "intercept",
                }
            )

    return pd.DataFrame(rows)


def build_matched_pairs(
    df: pd.DataFrame,
    *,
    mass_tol: float = DEFAULT_MASS_TOL,
    lum_tol: float = DEFAULT_LUM_TOL,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Matched pairs by mass and luminosity; correlation of |Δτ| vs |Δσ|."""
    work = df.copy()
    if "log_mass_discrepancy" not in work.columns and "mass_discrepancy" in work.columns:
        work["log_mass_discrepancy"] = safe_log10(work["mass_discrepancy"])

    pair_frames: list[pd.DataFrame] = []
    for log_col, tol in (
        ("log_stellar_mass_msun", mass_tol),
        ("log_luminosity_lsun", lum_tol),
    ):
        pairs = _matched_pairs_simple(work, log_col, tol)
        if not pairs.empty:
            pair_frames.append(pairs)

    all_pairs = pd.concat(pair_frames, ignore_index=True) if pair_frames else pd.DataFrame()

    corr_rows: list[dict[str, Any]] = []
    if not all_pairs.empty:
        for match_type, group in all_pairs.groupby("match_type"):
            d_tau = group["delta_tau_to_stellar_ratio"].abs()
            d_sig = group["delta_sigma"].abs()
            mask = d_tau.notna() & d_sig.notna()
            if mask.sum() >= 5:
                pr, pp = stats.pearsonr(d_tau[mask], d_sig[mask])
                sr, sp = stats.spearmanr(d_tau[mask], d_sig[mask])
            else:
                pr, pp, sr, sp = np.nan, np.nan, np.nan, np.nan
            corr_rows.append(
                {
                    "match_type": match_type,
                    "n_pairs": len(group),
                    "pearson_r_abs_delta_tau_vs_sigma": float(pr) if np.isfinite(pr) else np.nan,
                    "pearson_p": float(pp) if np.isfinite(pp) else np.nan,
                    "spearman_r": float(sr) if np.isfinite(sr) else np.nan,
                    "spearman_p": float(sp) if np.isfinite(sp) else np.nan,
                }
            )

    return all_pairs, pd.DataFrame(corr_rows)


def _matched_pairs_simple(
    df: pd.DataFrame,
    log_col: str,
    tolerance: float,
) -> pd.DataFrame:
    """Build matched pair table for one matching variable."""
    if log_col not in df.columns:
        return pd.DataFrame()

    sub = df.dropna(subset=[log_col, "velocity_dispersion_kms"]).copy()
    rows: list[dict[str, Any]] = []

    for i, j in combinations(range(len(sub)), 2):
        ri, rj = sub.iloc[i], sub.iloc[j]
        li = float(ri[log_col])
        lj = float(rj[log_col])
        if abs(li - lj) > tolerance:
            continue

        md_i = pd.to_numeric(ri.get("mass_discrepancy"), errors="coerce")
        md_j = pd.to_numeric(rj.get("mass_discrepancy"), errors="coerce")
        delta_md = np.nan
        if np.isfinite(md_i) and np.isfinite(md_j) and md_i > 0 and md_j > 0:
            delta_md = float(np.log10(md_j) - np.log10(md_i))

        row = {
            "match_type": log_col,
            f"{NAME_COLUMN}_1": str(ri[NAME_COLUMN]),
            f"{NAME_COLUMN}_2": str(rj[NAME_COLUMN]),
            "delta_log_match": lj - li,
            "delta_sigma": float(rj["velocity_dispersion_kms"] - ri["velocity_dispersion_kms"]),
            "delta_mass_discrepancy": delta_md,
            "delta_tau_to_stellar_ratio": float(
                pd.to_numeric(rj.get("tau_to_stellar_ratio"), errors="coerce")
                - pd.to_numeric(ri.get("tau_to_stellar_ratio"), errors="coerce")
            ),
            "delta_tau_mass_fraction": float(
                pd.to_numeric(rj.get("tau_mass_fraction"), errors="coerce")
                - pd.to_numeric(ri.get("tau_mass_fraction"), errors="coerce")
            ),
            "delta_pericenter_kpc": (
                float(
                    pd.to_numeric(rj.get("pericenter_kpc"), errors="coerce")
                    - pd.to_numeric(ri.get("pericenter_kpc"), errors="coerce")
                )
                if "pericenter_kpc" in sub.columns
                else np.nan
            ),
        }
        rows.append(row)

    return pd.DataFrame(rows)


def diversity_anomaly_flags(df: pd.DataFrame) -> pd.DataFrame:
    """Flag galaxies with extreme diversity residuals or τ outliers."""
    work = df.copy()
    flags = pd.DataFrame({NAME_COLUMN: work[NAME_COLUMN]})

    if "sigma_residual_at_fixed_mass" in work.columns:
        sr = work["sigma_residual_at_fixed_mass"].abs()
        thr = sr.quantile(0.75)
        flags["diversity_high_sigma_outlier"] = sr > thr

    if "mass_discrepancy_residual_at_fixed_mass" in work.columns:
        mr = work["mass_discrepancy_residual_at_fixed_mass"].abs()
        thr = mr.quantile(0.75)
        flags["diversity_high_mass_discrepancy_outlier"] = mr > thr

    tau_ext = pd.Series(False, index=work.index)
    if "tau_ratio_residual_at_fixed_mass" in work.columns:
        tr = work["tau_ratio_residual_at_fixed_mass"].abs()
        tau_ext = tau_ext | (tr > tr.quantile(0.75))
    if "tau_to_stellar_ratio" in work.columns:
        ratio = pd.to_numeric(work["tau_to_stellar_ratio"], errors="coerce")
        tau_ext = tau_ext | (ratio > ratio.quantile(0.90))
    flags["diversity_tau_extreme_outlier"] = tau_ext

    return flags


def prepare_diversity_frame(
    catalog: pd.DataFrame,
    tau_df: pd.DataFrame,
    *,
    orbit_df: pd.DataFrame | None = None,
    anomaly_frame: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Merge catalog, τ reconstruction, optional orbit and anomaly columns."""
    merged = merge_catalog_with_tau_reconstruction(catalog, tau_df)
    if orbit_df is not None and not orbit_df.empty:
        ocols = [NAME_COLUMN]
        for c in ("pericenter_kpc", "eccentricity", "host_distance_kpc"):
            if c in orbit_df.columns:
                ocols.append(c)
        merged = merged.merge(
            orbit_df[ocols].drop_duplicates(NAME_COLUMN),
            on=NAME_COLUMN,
            how="left",
        )
    if anomaly_frame is not None and not anomaly_frame.empty:
        acols = [NAME_COLUMN] + [c for c in anomaly_frame.columns if c.startswith("anomaly_")]
        acols = [c for c in acols if c in anomaly_frame.columns]
        merged = merged.merge(
            anomaly_frame[acols].drop_duplicates(NAME_COLUMN),
            on=NAME_COLUMN,
            how="left",
        )
    return merged


def _interpret_diversity(
    models_df: pd.DataFrame,
    pair_corr: pd.DataFrame,
    dataset: str,
) -> str:
    parts = [
        "Dwarf diversity analysis tests whether τ-effective quantities explain "
        "scatter in dynamics at fixed stellar mass or luminosity — a natural TDF "
        "prediction if τ is galaxy-specific and non-universal.",
    ]

    if not models_df.empty:
        tau = models_df[models_df["model_id"] == "tau_model"]
        improved = tau[pd.to_numeric(tau["delta_aic_vs_intercept"], errors="coerce") < -2]
        if not improved.empty:
            targets = ", ".join(improved["residual_target"].unique())
            parts.append(f"τ features improve over intercept-only for: {targets} (ΔAIC<-2).")
        else:
            parts.append(
                "τ features do not consistently beat intercept-only on diversity residuals."
            )

        env = models_df[models_df["model_id"] == "tau_plus_environment"]
        if not env.empty:
            best = env.loc[env["r2"].idxmax()] if env["r2"].notna().any() else None
            if best is not None and np.isfinite(best["r2"]):
                parts.append(
                    f"Best τ+environment fit: {best['residual_target']} (R²={best['r2']:.3f})."
                )

    if not pair_corr.empty:
        for _, row in pair_corr.iterrows():
            if np.isfinite(row.get("pearson_p", np.nan)) and row["pearson_p"] < 0.05:
                parts.append(
                    f"Matched pairs ({row['match_type']}): |Δτ| correlates with |Δσ| "
                    f"(r={row['pearson_r_abs_delta_tau_vs_sigma']:.3f}, p={row['pearson_p']:.3g})."
                )

    return " ".join(parts)


def _append_dataset_csv(path: Path, df: pd.DataFrame, dataset: str) -> None:
    if path.exists() and not df.empty and "dataset" in df.columns:
        existing = pd.read_csv(path)
        existing = existing[existing["dataset"] != dataset]
        df = pd.concat([existing, df], ignore_index=True)
    df.to_csv(path, index=False)


def run_diversity_analysis(
    catalog: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
    tau_df: pd.DataFrame | None = None,
    orbit_df: pd.DataFrame | None = None,
    anomaly_frame: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Run full dwarf diversity analysis pipeline stage."""
    div_cfg = config.get("diversity_analysis", {})
    if not div_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "Diversity analysis disabled."}

    dataset = config.get("ingestion", {}).get("source_catalog", "catalog")

    if tau_df is None:
        recon_path = div_cfg.get(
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

    frame = prepare_diversity_frame(
        catalog, tau_df, orbit_df=orbit_df, anomaly_frame=anomaly_frame
    )
    if len(frame) < MIN_SAMPLES:
        return {
            "skipped": True,
            "interpretation": "Insufficient galaxies for diversity analysis.",
        }

    mass_tol = float(div_cfg.get("mass_match_tolerance_dex", DEFAULT_MASS_TOL))
    lum_tol = float(div_cfg.get("luminosity_match_tolerance_dex", DEFAULT_LUM_TOL))

    work = compute_diversity_residuals(frame)
    resid_export = work[
        [NAME_COLUMN]
        + [c for c in RESIDUAL_COLS if c in work.columns]
        + [
            c
            for c in (
                "log_stellar_mass_msun",
                "log_luminosity_lsun",
                "velocity_dispersion_kms",
                "tau_mass_fraction",
                "tau_to_stellar_ratio",
            )
            if c in work.columns
        ]
    ].copy()
    resid_export.insert(0, "dataset", dataset)

    models_df = diversity_explained_by_tau(work, dataset=dataset)
    pairs_df, pair_corr = build_matched_pairs(work, mass_tol=mass_tol, lum_tol=lum_tol)
    if not pairs_df.empty:
        pairs_df.insert(0, "dataset", dataset)
    if not pair_corr.empty:
        pair_corr.insert(0, "dataset", dataset)

    flags_df = diversity_anomaly_flags(work)
    flags_df.insert(0, "dataset", dataset)

    paths = {
        "residuals": resolve_path(
            div_cfg.get("residuals_table", "outputs/tables/dwarf_diversity_residuals.csv")
        ),
        "models": resolve_path(
            div_cfg.get("models_table", "outputs/tables/dwarf_diversity_tau_models.csv")
        ),
        "pairs": resolve_path(
            div_cfg.get("pairs_table", "outputs/tables/dwarf_diversity_matched_pairs.csv")
        ),
        "pair_corr": resolve_path(
            div_cfg.get(
                "pair_correlations_table",
                "outputs/tables/dwarf_diversity_pair_correlations.csv",
            )
        ),
        "flags": resolve_path(
            div_cfg.get("flags_table", "outputs/tables/dwarf_diversity_anomaly_flags.csv")
        ),
    }
    for p in paths.values():
        p.parent.mkdir(parents=True, exist_ok=True)

    _append_dataset_csv(Path(paths["residuals"]), resid_export, dataset)
    _append_dataset_csv(Path(paths["models"]), models_df, dataset)
    _append_dataset_csv(Path(paths["pairs"]), pairs_df, dataset)
    _append_dataset_csv(Path(paths["pair_corr"]), pair_corr, dataset)
    _append_dataset_csv(Path(paths["flags"]), flags_df, dataset)

    interpretation = _interpret_diversity(models_df, pair_corr, dataset)

    return {
        "skipped": False,
        "frame": work,
        "residuals": resid_export,
        "models": models_df,
        "pairs": pairs_df,
        "pair_correlations": pair_corr,
        "flags": flags_df,
        "residuals_path": paths["residuals"],
        "models_path": paths["models"],
        "pairs_path": paths["pairs"],
        "pair_corr_path": paths["pair_corr"],
        "flags_path": paths["flags"],
        "interpretation": interpretation,
        "dataset": dataset,
    }
