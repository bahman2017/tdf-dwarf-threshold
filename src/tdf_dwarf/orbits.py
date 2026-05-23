"""Gaia/orbital-environment proxies for Milky Way dwarf satellites."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from tdf_dwarf.baselines import BASELINE_SPECS, ModelSpec, fit_model
from tdf_dwarf.environment import (
    _normalize_name,
    estimate_host_distance_proxy,
    infer_host_system,
    prepare_environment_table,
    tidal_proxy,
)
from tdf_dwarf.residuals import best_tau_model_for_family
from tdf_dwarf.structural_analysis import add_log_columns, safe_log10

logger = logging.getLogger(__name__)

NAME_COLUMN = "galaxy_name"
MIN_RADIUS_PC = 1.0
MIN_PERICENTER_KPC = 0.1
MIN_SAMPLES_ORBIT = 3

ORBIT_CSV_COLUMNS = [
    "galaxy_name",
    "galactocentric_distance_kpc",
    "pericenter_kpc",
    "apocenter_kpc",
    "eccentricity",
    "proper_motion_quality",
    "orbit_source",
]

ORBIT_CORRELATION_VARS = [
    "galactocentric_distance_kpc",
    "pericenter_kpc",
    "apocenter_kpc",
    "eccentricity",
    "orbital_tidal_tau_proxy",
    "orbit_memory_proxy",
    "environment_tau_combined",
]

ENV_TAU_COMBINED_WEIGHTS = {
    "log_Q_tau_dyn": 0.25,
    "log_tidal_tau_proxy": 0.25,
    "log_orbital_tidal_tau_proxy": 0.25,
    "orbit_memory_proxy": 0.25,
}


def load_orbit_catalog(path: str | Path) -> tuple[pd.DataFrame, str]:
    """Load optional MW satellite orbit table; return empty frame if missing."""
    catalog_path = Path(path)
    if not catalog_path.exists():
        msg = (
            f"Orbit catalog not found: {catalog_path}. "
            "Continuing with crude host_distance_kpc tidal proxy only."
        )
        logger.warning(msg)
        return pd.DataFrame(), msg

    orbit_df = pd.read_csv(catalog_path)
    missing = [c for c in ORBIT_CSV_COLUMNS if c not in orbit_df.columns]
    if missing:
        msg = f"Orbit CSV missing columns {missing}; orbit merge skipped."
        logger.warning(msg)
        return pd.DataFrame(), msg

    return orbit_df, ""


def merge_orbit_catalog(df: pd.DataFrame, orbit_df: pd.DataFrame) -> pd.DataFrame:
    """Left-merge orbit parameters by normalized galaxy name."""
    out = df.copy()
    if orbit_df.empty:
        for col in ORBIT_CSV_COLUMNS:
            if col != NAME_COLUMN and col not in out.columns:
                out[col] = np.nan
        out["has_orbit_data"] = False
        return out

    orbit = orbit_df.copy()
    orbit["_name_key"] = orbit[NAME_COLUMN].map(_normalize_name)
    out["_name_key"] = out[NAME_COLUMN].map(_normalize_name)

    orbit_cols = [c for c in ORBIT_CSV_COLUMNS if c != NAME_COLUMN]
    merged = out.merge(
        orbit[[NAME_COLUMN, "_name_key", *orbit_cols]].rename(
            columns={NAME_COLUMN: "orbit_galaxy_name"}
        ),
        on="_name_key",
        how="left",
    )
    merged.drop(columns=["_name_key"], inplace=True, errors="ignore")
    merged["has_orbit_data"] = merged["pericenter_kpc"].notna()
    return merged


def _min_max_normalize(series: pd.Series) -> pd.Series:
    lo, hi = series.min(), series.max()
    if hi == lo or not np.isfinite(hi):
        return pd.Series(0.0, index=series.index)
    return (series - lo) / (hi - lo)


def compute_orbital_tau_proxies(df: pd.DataFrame) -> pd.DataFrame:
    """Orbital tidal and memory proxies plus combined environment τ score."""
    out = df.copy()
    if "log_Q_tau_dyn" not in out.columns:
        out = add_log_columns(out)
    if "tidal_tau_proxy" not in out.columns:
        if "host_distance_kpc" not in out.columns:
            out = estimate_host_distance_proxy(out)
        out = tidal_proxy(out)

    sigma = pd.to_numeric(out.get("velocity_dispersion_kms"), errors="coerce")
    rh = pd.to_numeric(out.get("half_light_radius_pc"), errors="coerce")
    peri = pd.to_numeric(out.get("pericenter_kpc"), errors="coerce")
    ecc = pd.to_numeric(out.get("eccentricity"), errors="coerce")

    denom_orb = np.maximum(rh, MIN_RADIUS_PC) * np.maximum(peri, MIN_PERICENTER_KPC)
    orbital_tidal = (sigma ** 2) / denom_orb
    orbital_tidal = orbital_tidal.where(peri.notna() & rh.notna() & sigma.notna())

    memory = ecc / np.maximum(peri, MIN_PERICENTER_KPC)
    memory = memory.where(peri.notna() & ecc.notna())

    out["orbital_tidal_tau_proxy"] = orbital_tidal
    out["log_orbital_tidal_tau_proxy"] = safe_log10(orbital_tidal)
    out["orbit_memory_proxy"] = memory

    components: dict[str, pd.Series] = {}
    for col in ENV_TAU_COMBINED_WEIGHTS:
        if col == "orbit_memory_proxy":
            if out["orbit_memory_proxy"].notna().any():
                components[col] = _min_max_normalize(out["orbit_memory_proxy"])
            else:
                components[col] = pd.Series(0.0, index=out.index)
        elif col in out.columns:
            components[col] = _min_max_normalize(out[col].astype(float))
        else:
            components[col] = pd.Series(0.0, index=out.index)

    combined = sum(
        ENV_TAU_COMBINED_WEIGHTS[k] * components[k] for k in ENV_TAU_COMBINED_WEIGHTS
    )
    total_w = sum(ENV_TAU_COMBINED_WEIGHTS.values())
    out["environment_tau_combined"] = combined / total_w
    return out


def _orbit_subset(df: pd.DataFrame) -> pd.DataFrame:
    """MW satellites with usable pericenter orbit data."""
    if "pericenter_kpc" not in df.columns:
        return pd.DataFrame()

    work = df.copy()
    if "host_system" not in work.columns:
        work["host_system"] = infer_host_system(work)

    mask = (work["host_system"] == "MW") & work["pericenter_kpc"].notna()
    if "has_orbit_data" in work.columns:
        mask = mask & work["has_orbit_data"]
    return work.loc[mask].copy()


def _fit_metrics_row(spec: ModelSpec, df: pd.DataFrame) -> dict[str, Any] | None:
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


def orbit_environment_model_comparison(df: pd.DataFrame) -> pd.DataFrame:
    """Compare baseline, τ-only, crude tidal, and orbital-augmented models (orbit rows)."""
    work = _orbit_subset(df)
    if len(work) < MIN_SAMPLES_ORBIT:
        return pd.DataFrame()

    work = add_log_columns(work)
    rows: list[dict[str, Any]] = []
    baseline_aic: dict[str, float] = {}

    for base_spec in BASELINE_SPECS:
        family = base_spec.family
        base_metrics = _fit_metrics_row(base_spec, work)
        if not base_metrics:
            continue
        baseline_aic[family] = base_metrics["aic"]
        base_metrics["model_type"] = "baseline"
        rows.append(base_metrics)

        best_tau = best_tau_model_for_family(family, work)
        if best_tau is None:
            continue

        tau_metrics = _fit_metrics_row(best_tau, work)
        if tau_metrics:
            tau_metrics["model_type"] = "tau_only"
            rows.append(tau_metrics)

        crude_spec = ModelSpec(
            family=family,
            model_id=f"{best_tau.model_id}_plus_crude_tidal",
            target=best_tau.target,
            features=best_tau.features + ("log_tidal_tau_proxy",),
            is_baseline=False,
        )
        crude_metrics = _fit_metrics_row(crude_spec, work)
        if crude_metrics:
            crude_metrics["model_type"] = "tau_plus_crude_tidal"
            rows.append(crude_metrics)

        orbital_spec = ModelSpec(
            family=family,
            model_id=f"{best_tau.model_id}_plus_orbital",
            target=best_tau.target,
            features=best_tau.features
            + ("log_orbital_tidal_tau_proxy", "orbit_memory_proxy"),
            is_baseline=False,
        )
        orbital_metrics = _fit_metrics_row(orbital_spec, work)
        if orbital_metrics:
            orbital_metrics["model_type"] = "tau_plus_orbital"
            rows.append(orbital_metrics)

    result = pd.DataFrame(rows)
    if result.empty:
        return result

    result["delta_aic_vs_baseline"] = result.apply(
        lambda r: (
            r["aic"] - baseline_aic.get(r["family"], np.nan)
            if np.isfinite(r["aic"])
            else np.nan
        ),
        axis=1,
    )
    result["n_orbit_galaxies"] = len(work)
    return result


def orbit_correlation_analysis(df: pd.DataFrame) -> pd.DataFrame:
    """Correlate tau_sensitive_score with orbital variables (MW + orbit data)."""
    work = _orbit_subset(df)
    if "tau_sensitive_score" not in work.columns or len(work) < 3:
        return pd.DataFrame()

    y = work["tau_sensitive_score"].astype(float)
    rows: list[dict[str, Any]] = []

    for col in ORBIT_CORRELATION_VARS:
        if col not in work.columns:
            continue
        x = work[col].astype(float)
        mask = x.notna() & y.notna()
        if mask.sum() < 3:
            continue
        xv, yv = x[mask].values, y[mask].values
        if np.std(xv) == 0 or np.std(yv) == 0:
            continue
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


def run_orbit_analysis(
    catalog: pd.DataFrame,
    residuals: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Run Gaia/orbital-environment analysis for MW satellites."""
    orbit_cfg = config.get("orbit_analysis", {})
    orbit_path = resolve_path(
        orbit_cfg.get("orbit_csv", "data/raw/mw_satellite_orbits.csv")
    )
    require_orbit = bool(orbit_cfg.get("require_orbit_data", False))

    orbit_df, warning = load_orbit_catalog(orbit_path)
    env_df = prepare_environment_table(catalog, residuals)
    merged = merge_orbit_catalog(env_df, orbit_df)
    merged = compute_orbital_tau_proxies(merged)

    n_orbit = int(merged["has_orbit_data"].sum()) if "has_orbit_data" in merged.columns else 0
    correlations = pd.DataFrame()
    models = pd.DataFrame()
    if n_orbit >= MIN_SAMPLES_ORBIT:
        correlations = orbit_correlation_analysis(merged)
        models = orbit_environment_model_comparison(merged)

    skipped = n_orbit < MIN_SAMPLES_ORBIT
    if skipped and require_orbit:
        warning = warning or "Orbit data required but insufficient matches."

    corr_path = resolve_path(
        orbit_cfg.get(
            "correlation_table",
            "outputs/tables/orbital_tau_correlations.csv",
        )
    )
    model_path = resolve_path(
        orbit_cfg.get(
            "model_table",
            "outputs/tables/orbital_environment_models.csv",
        )
    )
    corr_path.parent.mkdir(parents=True, exist_ok=True)
    correlations.to_csv(corr_path, index=False)
    models.to_csv(model_path, index=False)

    return {
        "dataframe": merged,
        "correlations": correlations,
        "models": models,
        "correlation_path": corr_path,
        "model_path": model_path,
        "skipped": skipped,
        "warning": warning,
        "n_orbit_galaxies": n_orbit,
        "interpretation": _orbit_interpretation(skipped, warning, n_orbit, models),
    }


def _orbit_interpretation(
    skipped: bool,
    warning: str,
    n_orbit: int,
    models: pd.DataFrame,
) -> str:
    if skipped:
        base = (
            "Gaia/orbital step skipped or limited: no sufficient MW satellite orbit "
            "matches in the optional catalog. Crude host-distance tidal proxies "
            "from environment analysis still apply for M31/Unknown systems."
        )
        if warning:
            return f"{base} ({warning})"
        return base

    lines = [
        f"Orbital analysis uses {n_orbit} MW satellites with pericenter data.",
        "More physical proxies (σ²/(R_half×r_peri), e/r_peri) replace crude distance "
        "for these systems; M31 and Unknown hosts remain approximate.",
    ]
    if not models.empty:
        orb = models[models["model_type"] == "tau_plus_orbital"]
        crude = models[models["model_type"] == "tau_plus_crude_tidal"]
        for family in orb["family"].unique():
            o = orb[orb["family"] == family]
            c = crude[crude["family"] == family]
            if not o.empty and not c.empty:
                d = o.iloc[0]["aic"] - c.iloc[0]["aic"]
                if d < -2:
                    lines.append(
                        f"{family}: orbital proxies beat crude tidal (ΔAIC={d:.1f})."
                    )
    lines.append(
        "Orbital claims require validated Gaia/LVDB orbits; do not over-interpret "
        "heuristic name matching."
    )
    return " ".join(lines)
