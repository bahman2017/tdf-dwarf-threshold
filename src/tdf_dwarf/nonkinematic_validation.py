"""Non-kinematic validation: τ vs metallicity and star-formation history proxies."""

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
from tdf_dwarf.structural_analysis import add_log_columns
from tdf_dwarf.tau_dominance import merge_catalog_with_tau_reconstruction

logger = logging.getLogger(__name__)

NAME_COLUMN = "galaxy_name"
LOOCV_MAX_N = 120
DEFAULT_MASS_TOL = 0.25
METALLICITY_COL = "metallicity_feh"
SFH_COL = "star_formation_age_gyr"

CHEMICAL_RESIDUAL_COLS = [
    "metallicity_residual_at_fixed_mass",
    "metallicity_residual_at_fixed_luminosity",
    "metallicity_residual_at_fixed_mass_radius",
]

CHEMICAL_BASELINE_FITS = [
    (METALLICITY_COL, ("log_stellar_mass_msun",), "metallicity_residual_at_fixed_mass"),
    (METALLICITY_COL, ("log_luminosity_lsun",), "metallicity_residual_at_fixed_luminosity"),
    (
        METALLICITY_COL,
        ("log_stellar_mass_msun", "log_half_light_radius_pc"),
        "metallicity_residual_at_fixed_mass_radius",
    ),
]

TAU_PREDICTORS = [
    "tau_mass_fraction",
    "log_tau_to_stellar_ratio",
    "log_a_tau_eff",
]
ENV_PREDICTORS = ["host_distance_kpc", "pericenter_kpc", "eccentricity"]

DIVERSITY_RESIDUAL_COLS = [
    "sigma_residual_at_fixed_mass",
    "sigma_residual_at_fixed_luminosity",
    "mass_discrepancy_residual_at_fixed_mass",
    "tau_ratio_residual_at_fixed_mass",
]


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


def chemical_residuals(df: pd.DataFrame) -> pd.DataFrame:
    """Metallicity residuals from mass, luminosity, and mass+radius scaling relations."""
    if METALLICITY_COL not in df.columns:
        return df.copy()

    work = add_log_columns(df.copy())
    for target, feats, out_col in CHEMICAL_BASELINE_FITS:
        work[out_col] = _fit_residuals(work, target, feats, out_col)
    return work


def _fit_residual_explained(
    y: np.ndarray,
    X: np.ndarray | None,
    *,
    n_params: int,
) -> dict[str, Any]:
    n = len(y)
    if n < MIN_SAMPLES:
        return {
            "n": n,
            "r2": np.nan,
            "adj_r2": np.nan,
            "rmse": np.nan,
            "aic": np.nan,
            "loocv_r2": np.nan,
        }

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


def _tau_model_rows(
    df: pd.DataFrame,
    residual_cols: list[str],
    *,
    dataset: str,
    analysis: str,
) -> pd.DataFrame:
    """Compare intercept-only, τ, and τ+environment models for residual columns."""
    rows: list[dict[str, Any]] = []
    tau_feats = [c for c in TAU_PREDICTORS if c in df.columns]
    env_feats = [c for c in ENV_PREDICTORS if c in df.columns]

    for resid_col in residual_cols:
        if resid_col not in df.columns:
            continue
        cols_needed = [resid_col] + tau_feats + env_feats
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
            if model_id == "tau_model" and not feat_list:
                continue
            if model_id == "tau_plus_environment" and not env_feats:
                continue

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
                    "analysis": analysis,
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


def tau_explains_chemical_scatter(
    df: pd.DataFrame,
    *,
    dataset: str = "",
) -> pd.DataFrame:
    """Test whether τ explains metallicity residuals at fixed mass/luminosity/size."""
    avail = [c for c in CHEMICAL_RESIDUAL_COLS if c in df.columns]
    return _tau_model_rows(
        df,
        avail,
        dataset=dataset,
        analysis="metallicity",
    )


def history_proxy_tests(
    df: pd.DataFrame,
    *,
    dataset: str = "",
) -> tuple[pd.DataFrame, str]:
    """SFH proxy: age ~ mass, then test age residuals vs τ features."""
    if SFH_COL not in df.columns:
        return (
            pd.DataFrame(
                {
                    "dataset": [dataset],
                    "status": ["skipped"],
                    "message": ["SFH unavailable in this catalog."],
                }
            ),
            "SFH unavailable in this catalog.",
        )

    work = add_log_columns(df.copy())
    age = pd.to_numeric(work[SFH_COL], errors="coerce")
    if age.notna().sum() < MIN_SAMPLES:
        return (
            pd.DataFrame(
                {
                    "dataset": [dataset],
                    "status": ["skipped"],
                    "message": ["SFH unavailable in this catalog."],
                }
            ),
            "SFH unavailable in this catalog.",
        )

    work["sfh_age_residual_at_fixed_mass"] = _fit_residuals(
        work,
        SFH_COL,
        ("log_stellar_mass_msun",),
        "sfh_age_residual_at_fixed_mass",
    )

    models = _tau_model_rows(
        work,
        ["sfh_age_residual_at_fixed_mass"],
        dataset=dataset,
        analysis="sfh_age",
    )
    if models.empty:
        msg = "SFH column present but insufficient data for age–mass residual models."
        return (
            pd.DataFrame(
                {
                    "dataset": [dataset],
                    "status": ["skipped"],
                    "message": [msg],
                }
            ),
            msg,
        )

    return models, ""


def _metallicity_matched_pairs(
    df: pd.DataFrame,
    tolerance: float,
) -> pd.DataFrame:
    if METALLICITY_COL not in df.columns or "log_stellar_mass_msun" not in df.columns:
        return pd.DataFrame()

    sub = df.dropna(subset=["log_stellar_mass_msun", METALLICITY_COL]).copy()
    if len(sub) < 2:
        return pd.DataFrame()

    rows: list[dict[str, Any]] = []
    for i, j in combinations(range(len(sub)), 2):
        ri, rj = sub.iloc[i], sub.iloc[j]
        li = float(ri["log_stellar_mass_msun"])
        lj = float(rj["log_stellar_mass_msun"])
        if abs(li - lj) > tolerance:
            continue

        row: dict[str, Any] = {
            "match_type": "log_stellar_mass_msun",
            f"{NAME_COLUMN}_1": str(ri[NAME_COLUMN]),
            f"{NAME_COLUMN}_2": str(rj[NAME_COLUMN]),
            "delta_log_match": lj - li,
            "delta_metallicity": float(rj[METALLICITY_COL] - ri[METALLICITY_COL]),
            "delta_tau_to_stellar_ratio": float(
                pd.to_numeric(rj.get("tau_to_stellar_ratio"), errors="coerce")
                - pd.to_numeric(ri.get("tau_to_stellar_ratio"), errors="coerce")
            ),
            "delta_tau_mass_fraction": float(
                pd.to_numeric(rj.get("tau_mass_fraction"), errors="coerce")
                - pd.to_numeric(ri.get("tau_mass_fraction"), errors="coerce")
            ),
        }
        for orbit_col in ("pericenter_kpc", "eccentricity", "host_distance_kpc"):
            if orbit_col in sub.columns:
                row[f"delta_{orbit_col}"] = float(
                    pd.to_numeric(rj.get(orbit_col), errors="coerce")
                    - pd.to_numeric(ri.get(orbit_col), errors="coerce")
                )
        rows.append(row)

    return pd.DataFrame(rows)


def build_chemical_matched_pairs(
    df: pd.DataFrame,
    *,
    mass_tol: float = DEFAULT_MASS_TOL,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Mass-matched pairs; correlate |Δτ| with |Δ[Fe/H]|."""
    pairs = _metallicity_matched_pairs(df, mass_tol)
    corr_rows: list[dict[str, Any]] = []

    if not pairs.empty:
        d_tau = pairs["delta_tau_to_stellar_ratio"].abs()
        d_fe = pairs["delta_metallicity"].abs()
        mask = d_tau.notna() & d_fe.notna()
        if mask.sum() >= 5:
            pr, pp = stats.pearsonr(d_tau[mask], d_fe[mask])
            sr, sp = stats.spearmanr(d_tau[mask], d_fe[mask])
        else:
            pr, pp, sr, sp = np.nan, np.nan, np.nan, np.nan
        corr_rows.append(
            {
                "match_type": "log_stellar_mass_msun",
                "n_pairs": len(pairs),
                "pearson_r_abs_delta_tau_vs_metallicity": float(pr) if np.isfinite(pr) else np.nan,
                "pearson_p": float(pp) if np.isfinite(pp) else np.nan,
                "spearman_r": float(sr) if np.isfinite(sr) else np.nan,
                "spearman_p": float(sp) if np.isfinite(sp) else np.nan,
            }
        )

    return pairs, pd.DataFrame(corr_rows)


def prepare_nonkinematic_frame(
    catalog: pd.DataFrame,
    tau_df: pd.DataFrame,
    *,
    orbit_df: pd.DataFrame | None = None,
    diversity_frame: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Merge catalog, τ reconstruction, orbit, and optional diversity residuals."""
    merged = merge_catalog_with_tau_reconstruction(catalog, tau_df)

    if METALLICITY_COL not in merged.columns:
        for alt in ("metallicity_spectroscopic", "feh", "[Fe/H]"):
            if alt in merged.columns:
                merged[METALLICITY_COL] = pd.to_numeric(merged[alt], errors="coerce")
                break

    if orbit_df is not None and not orbit_df.empty:
        ocols = [NAME_COLUMN]
        for c in ENV_PREDICTORS:
            if c in orbit_df.columns:
                ocols.append(c)
        merged = merged.merge(
            orbit_df[ocols].drop_duplicates(NAME_COLUMN),
            on=NAME_COLUMN,
            how="left",
        )

    if diversity_frame is not None and not diversity_frame.empty:
        dcols = [NAME_COLUMN] + [
            c for c in DIVERSITY_RESIDUAL_COLS if c in diversity_frame.columns
        ]
        if len(dcols) > 1:
            merged = merged.merge(
                diversity_frame[dcols].drop_duplicates(NAME_COLUMN),
                on=NAME_COLUMN,
                how="left",
            )

    return merged


def _interpret_nonkinematic(
    chem_models: pd.DataFrame,
    pair_corr: pd.DataFrame,
    sfh_note: str,
    *,
    has_metallicity: bool,
) -> str:
    parts = [
        "Non-kinematic validation tests whether τ-effective quantities explain "
        "metallicity and star-formation-history scatter, reducing reliance on "
        "σ- and R-derived dynamical estimators alone.",
    ]

    if not has_metallicity:
        parts.append("Metallicity column unavailable; chemical tests skipped.")
        if sfh_note:
            parts.append(sfh_note)
        return " ".join(parts)

    if not chem_models.empty:
        tau = chem_models[
            (chem_models["model_id"] == "tau_model")
            & (chem_models["analysis"] == "metallicity")
        ]
        improved = tau[pd.to_numeric(tau["delta_aic_vs_intercept"], errors="coerce") < -2]
        if not improved.empty:
            targets = ", ".join(improved["residual_target"].unique())
            parts.append(
                f"τ features improve metallicity residuals for: {targets} (ΔAIC<-2), "
                "supporting τ as more than kinematic re-labeling."
            )
        else:
            parts.append(
                "τ does not consistently beat intercept-only on metallicity residuals; "
                "current τ evidence remains primarily dynamical."
            )

        env = chem_models[
            (chem_models["model_id"] == "tau_plus_environment")
            & (chem_models["analysis"] == "metallicity")
        ]
        if not env.empty and env["r2"].notna().any():
            best = env.loc[env["r2"].idxmax()]
            if np.isfinite(best.get("r2", np.nan)):
                parts.append(
                    f"Best τ+environment metallicity fit: {best['residual_target']} "
                    f"(R²={best['r2']:.3f})."
                )

    if not pair_corr.empty:
        for _, row in pair_corr.iterrows():
            if np.isfinite(row.get("pearson_p", np.nan)) and row["pearson_p"] < 0.05:
                parts.append(
                    f"Mass-matched pairs: |Δτ| correlates with |Δ[Fe/H]| "
                    f"(r={row['pearson_r_abs_delta_tau_vs_metallicity']:.3f}, "
                    f"p={row['pearson_p']:.3g})."
                )

    if sfh_note:
        parts.append(sfh_note)
    elif not chem_models.empty:
        sfh = chem_models[chem_models["analysis"] == "sfh_age"]
        if not sfh.empty:
            tau_sfh = sfh[sfh["model_id"] == "tau_model"]
            if not tau_sfh.empty and np.isfinite(tau_sfh.iloc[0].get("r2", np.nan)):
                parts.append(
                    f"SFH proxy: τ explains age residuals at fixed mass "
                    f"(R²={tau_sfh.iloc[0]['r2']:.3f})."
                )

    return " ".join(parts)


def _append_dataset_csv(path: Path, df: pd.DataFrame, dataset: str) -> None:
    if path.exists() and not df.empty and "dataset" in df.columns:
        existing = pd.read_csv(path)
        existing = existing[existing["dataset"] != dataset]
        df = pd.concat([existing, df], ignore_index=True)
    df.to_csv(path, index=False)


def run_nonkinematic_validation(
    catalog: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
    tau_df: pd.DataFrame | None = None,
    orbit_df: pd.DataFrame | None = None,
    diversity_frame: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Run full non-kinematic validation pipeline stage."""
    nk_cfg = config.get("nonkinematic_validation", {})
    if not nk_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "Non-kinematic validation disabled."}

    dataset = config.get("ingestion", {}).get("source_catalog", "catalog")

    if tau_df is None:
        recon_path = nk_cfg.get(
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

    if diversity_frame is None:
        div_path = nk_cfg.get(
            "diversity_residuals_table",
            config.get("diversity_analysis", {}).get(
                "residuals_table",
                "outputs/tables/dwarf_diversity_residuals.csv",
            ),
        )
        dpath = resolve_path(div_path)
        if dpath.exists():
            div_df = pd.read_csv(dpath)
            if "dataset" in div_df.columns:
                div_df = div_df[div_df["dataset"] == dataset]
            diversity_frame = div_df

    frame = prepare_nonkinematic_frame(
        catalog,
        tau_df,
        orbit_df=orbit_df,
        diversity_frame=diversity_frame,
    )

    has_metallicity = METALLICITY_COL in frame.columns and frame[METALLICITY_COL].notna().sum() >= MIN_SAMPLES
    if not has_metallicity and SFH_COL not in frame.columns:
        return {
            "skipped": True,
            "interpretation": "No metallicity or SFH columns for non-kinematic validation.",
        }

    mass_tol = float(nk_cfg.get("mass_match_tolerance_dex", DEFAULT_MASS_TOL))

    work = chemical_residuals(frame) if has_metallicity else frame.copy()

    resid_export_cols = [NAME_COLUMN] + [
        c for c in CHEMICAL_RESIDUAL_COLS + TAU_PREDICTORS + [METALLICITY_COL]
        if c in work.columns
    ]
    resid_export = work[resid_export_cols].copy()
    resid_export.insert(0, "dataset", dataset)

    chem_models = (
        tau_explains_chemical_scatter(work, dataset=dataset)
        if has_metallicity
        else pd.DataFrame()
    )
    sfh_models, sfh_note = history_proxy_tests(work, dataset=dataset)

    pairs_df, pair_corr = (
        build_chemical_matched_pairs(work, mass_tol=mass_tol)
        if has_metallicity
        else (pd.DataFrame(), pd.DataFrame())
    )
    if not pairs_df.empty:
        pairs_df.insert(0, "dataset", dataset)
    if not pair_corr.empty:
        pair_corr.insert(0, "dataset", dataset)

    paths = {
        "residuals": resolve_path(
            nk_cfg.get("residuals_table", "outputs/tables/nonkinematic_residuals.csv")
        ),
        "models": resolve_path(
            nk_cfg.get("models_table", "outputs/tables/nonkinematic_tau_models.csv")
        ),
        "sfh": resolve_path(
            nk_cfg.get("sfh_models_table", "outputs/tables/sfh_tau_models.csv")
        ),
        "pairs": resolve_path(
            nk_cfg.get("pairs_table", "outputs/tables/nonkinematic_matched_pairs.csv")
        ),
        "pair_corr": resolve_path(
            nk_cfg.get(
                "pair_correlations_table",
                "outputs/tables/nonkinematic_pair_correlations.csv",
            )
        ),
    }
    for p in paths.values():
        p.parent.mkdir(parents=True, exist_ok=True)

    _append_dataset_csv(Path(paths["residuals"]), resid_export, dataset)
    _append_dataset_csv(Path(paths["models"]), chem_models, dataset)
    _append_dataset_csv(Path(paths["sfh"]), sfh_models, dataset)
    _append_dataset_csv(Path(paths["pairs"]), pairs_df, dataset)
    _append_dataset_csv(Path(paths["pair_corr"]), pair_corr, dataset)

    interpretation = _interpret_nonkinematic(
        pd.concat([chem_models, sfh_models], ignore_index=True)
        if not sfh_models.empty and "status" not in sfh_models.columns
        else chem_models,
        pair_corr,
        sfh_note,
        has_metallicity=has_metallicity,
    )

    return {
        "skipped": False,
        "frame": work,
        "residuals": resid_export,
        "models": chem_models,
        "sfh_models": sfh_models,
        "pairs": pairs_df,
        "pair_correlations": pair_corr,
        "residuals_path": paths["residuals"],
        "models_path": paths["models"],
        "sfh_path": paths["sfh"],
        "pairs_path": paths["pairs"],
        "pair_corr_path": paths["pair_corr"],
        "interpretation": interpretation,
        "sfh_note": sfh_note,
        "dataset": dataset,
    }
