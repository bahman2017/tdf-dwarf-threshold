"""Environment-aware τ analysis: host distance, tidal proxy, augmented models."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from tdf_dwarf.baselines import BASELINE_SPECS, ModelSpec, fit_model
from tdf_dwarf.populations import merge_tau_sensitivity
from tdf_dwarf.residuals import best_tau_model_for_family
from tdf_dwarf.structural_analysis import add_log_columns, safe_log10

NAME_COLUMN = "galaxy_name"
MIN_HOST_DISTANCE_KPC = 1.0
MIN_RADIUS_PC = 1.0

MW_SATELLITE_KEYWORDS = (
    "segue",
    "bootes",
    "draco",
    "ursa",
    "leo",
    "sextans",
    "sculptor",
    "fornax",
    "carina",
    "canes",
    "hercules",
    "hydra",
    "pisces",
    "crater",
)


def _normalize_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(name).strip().lstrip("*").lower())


def infer_host_system(df: pd.DataFrame) -> pd.Series:
    """Assign Milky Way, M31, or Unknown host from galaxy name heuristics."""
    if NAME_COLUMN not in df.columns:
        raise ValueError(f"Missing column: {NAME_COLUMN}")

    hosts: list[str] = []
    for raw in df[NAME_COLUMN].astype(str):
        n = _normalize_name(raw)
        if "andromeda" in n or "m31" in n or n.startswith("m32") or n.startswith("m33"):
            hosts.append("M31")
        elif any(kw in n for kw in MW_SATELLITE_KEYWORDS):
            hosts.append("MW")
        else:
            hosts.append("Unknown")
    return pd.Series(hosts, index=df.index, name="host_system")


def estimate_host_distance_proxy(df: pd.DataFrame) -> pd.DataFrame:
    """First-order host distance proxy from catalog distance_kpc."""
    out = df.copy()
    if "host_system" not in out.columns:
        out["host_system"] = infer_host_system(out)

    dist = pd.to_numeric(out.get("distance_kpc"), errors="coerce")
    out["approximation_used"] = False
    out["host_distance_kpc"] = np.nan

    mw = out["host_system"] == "MW"
    m31 = out["host_system"] == "M31"

    out.loc[mw, "host_distance_kpc"] = dist[mw]
    out.loc[m31, "host_distance_kpc"] = dist[m31]
    out.loc[m31, "approximation_used"] = True

    return out


def tidal_proxy(df: pd.DataFrame) -> pd.DataFrame:
    """Tidal influence proxy: σ² / (R_half × D_host)."""
    out = df.copy()
    sigma = pd.to_numeric(out.get("velocity_dispersion_kms"), errors="coerce")
    rh = pd.to_numeric(out.get("half_light_radius_pc"), errors="coerce")
    d_host = pd.to_numeric(out.get("host_distance_kpc"), errors="coerce")

    denom = np.maximum(rh, MIN_RADIUS_PC) * np.maximum(d_host, MIN_HOST_DISTANCE_KPC)
    tidal = (sigma ** 2) / denom
    tidal = tidal.where(d_host.notna() & rh.notna() & sigma.notna())
    out["tidal_tau_proxy"] = tidal
    out["log_tidal_tau_proxy"] = safe_log10(tidal)
    return out


def prepare_environment_table(
    catalog: pd.DataFrame,
    residuals: pd.DataFrame,
) -> pd.DataFrame:
    """Full per-galaxy table with host, distance, tidal, and τ sensitivity."""
    merged = merge_tau_sensitivity(catalog, residuals)
    merged = estimate_host_distance_proxy(merged)
    return tidal_proxy(merged)


def environment_correlation_analysis(env_df: pd.DataFrame) -> pd.DataFrame:
    """Correlate tau_sensitive_score with environment and τ variables."""
    predictors = [
        "host_distance_kpc",
        "tidal_tau_proxy",
        "log_tidal_tau_proxy",
        "Q_tau_dyn",
        "Q_tau_combined",
    ]
    if "tau_sensitive_score" not in env_df.columns:
        return pd.DataFrame()

    y = env_df["tau_sensitive_score"].astype(float)
    rows: list[dict[str, Any]] = []

    for col in predictors:
        if col not in env_df.columns:
            continue
        x = env_df[col].astype(float)
        mask = x.notna() & y.notna()
        if mask.sum() < 3:
            continue
        xv, yv = x[mask].values, y[mask].values
        pr, pp = stats.pearsonr(xv, yv)
        sr, sp = stats.spearmanr(xv, yv)
        rows.append(
            {
                "variable": col,
                "pearson_r": float(pr),
                "pearson_p": float(pp),
                "spearman_r": float(sr),
                "spearman_p": float(sp),
                "n": int(mask.sum()),
            }
        )

    return pd.DataFrame(rows)


def _fit_metrics(spec: ModelSpec, df: pd.DataFrame) -> dict[str, Any] | None:
    fit = fit_model(spec, df)
    if fit is None:
        return None
    return {
        "family": spec.family,
        "model_id": spec.model_id,
        "target": spec.target,
        "features": ",".join(spec.features),
        "n": fit.n,
        "r2": fit.r2,
        "adj_r2": fit.adj_r2,
        "rmse": fit.rmse,
        "aic": fit.aic,
    }


def environment_augmented_baseline(df: pd.DataFrame) -> pd.DataFrame:
    """Compare baseline, best τ, and τ + environment models per family."""
    work = add_log_columns(df)
    if "log_tidal_tau_proxy" not in work.columns:
        work = tidal_proxy(work)
        work["log_tidal_tau_proxy"] = safe_log10(work["tidal_tau_proxy"])

    rows: list[dict[str, Any]] = []
    baseline_aic: dict[str, float] = {}

    for base_spec in BASELINE_SPECS:
        family = base_spec.family
        metrics = _fit_metrics(base_spec, work)
        if metrics:
            baseline_aic[family] = metrics["aic"]
            metrics["model_type"] = "baseline"
            rows.append(metrics)

        best_tau = best_tau_model_for_family(family, work)
        if best_tau is None:
            continue

        tau_metrics = _fit_metrics(best_tau, work)
        if tau_metrics:
            tau_metrics["model_type"] = "tau_only"
            rows.append(tau_metrics)

        env_features = best_tau.features + ("log_tidal_tau_proxy",)
        env_spec = ModelSpec(
            family=family,
            model_id=f"{best_tau.model_id}_plus_environment",
            target=best_tau.target,
            features=env_features,
            is_baseline=False,
        )
        env_metrics = _fit_metrics(env_spec, work)
        if env_metrics:
            env_metrics["model_type"] = "tau_plus_environment"
            rows.append(env_metrics)

    result = pd.DataFrame(rows)
    if result.empty:
        return result

    result["delta_aic_vs_baseline"] = result.apply(
        lambda r: (
            r["aic"] - baseline_aic[r["family"]]
            if np.isfinite(r["aic"]) and r["family"] in baseline_aic
            else np.nan
        ),
        axis=1,
    )
    return result


def _environment_interpretation(
    correlations: pd.DataFrame,
    models: pd.DataFrame,
) -> str:
    lines: list[str] = []

    if not correlations.empty:
        dist = correlations[correlations["variable"] == "host_distance_kpc"]
        tidal = correlations[correlations["variable"] == "log_tidal_tau_proxy"]
        if not dist.empty and dist.iloc[0]["pearson_p"] < 0.05:
            r = dist.iloc[0]["pearson_r"]
            direction = "increases" if r > 0 else "decreases"
            lines.append(
                f"τ-sensitive score {direction} with host-distance proxy "
                f"(Pearson r={r:.3f}, p={dist.iloc[0]['pearson_p']:.3g})."
            )
        else:
            lines.append(
                "No significant linear trend of τ sensitivity with host-distance "
                "proxy at p < 0.05."
            )

        if not tidal.empty and tidal.iloc[0]["pearson_p"] < 0.05:
            lines.append(
                f"Tidal proxy correlates with τ sensitivity "
                f"(r={tidal.iloc[0]['pearson_r']:.3f})."
            )

    if not models.empty:
        env_models = models[models["model_type"] == "tau_plus_environment"]
        tau_models = models[models["model_type"] == "tau_only"]
        for family in env_models["family"].unique():
            env_row = env_models[env_models["family"] == family]
            tau_row = tau_models[tau_models["family"] == family]
            if env_row.empty or tau_row.empty:
                continue
            d_aic = env_row.iloc[0]["aic"] - tau_row.iloc[0]["aic"]
            if d_aic < -2:
                lines.append(
                    f"{family}: adding environment/tidal proxy improves AIC over τ-only."
                )

    if not lines:
        return (
            "Environment and tidal proxies do not show strong associations with "
            "τ sensitivity in this sample."
        )

    lines.append(
        "Limitations: host distances are approximate; M31 systems use galaxy "
        "distance as a placeholder (approximation_used=True); Unknown hosts "
        "excluded from distance-based tidal estimates."
    )
    return " ".join(lines)


def run_environment_analysis(
    catalog: pd.DataFrame,
    residuals: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
    population_summary: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Run environment-aware τ workflow."""
    _ = population_summary  # reserved for future cross-checks
    env_cfg = config.get("environment_analysis", {})

    env_df = prepare_environment_table(catalog, residuals)
    correlations = environment_correlation_analysis(env_df)
    models = environment_augmented_baseline(env_df)

    corr_path = resolve_path(
        env_cfg.get(
            "correlation_table",
            "outputs/tables/environment_tau_correlations.csv",
        )
    )
    model_path = resolve_path(
        env_cfg.get(
            "model_table",
            "outputs/tables/environment_augmented_models.csv",
        )
    )
    corr_path.parent.mkdir(parents=True, exist_ok=True)
    correlations.to_csv(corr_path, index=False)
    models.to_csv(model_path, index=False)

    return {
        "dataframe": env_df,
        "correlations": correlations,
        "models": models,
        "correlation_path": corr_path,
        "model_path": model_path,
        "interpretation": _environment_interpretation(correlations, models),
    }
