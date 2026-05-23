"""Dwarf-scale dynamical vs stellar mass discrepancy and τ-proxy models."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd

from tdf_dwarf.baselines import FitResult, ModelSpec, compare_models, fit_model
from tdf_dwarf.environment import estimate_host_distance_proxy, tidal_proxy
from tdf_dwarf.structural_analysis import add_log_columns, safe_log10

logger = logging.getLogger(__name__)

WOLF_FACTOR_DEFAULT = 580.0
MIN_RADIUS_PC = 1.0
MIN_STELLAR_MASS_MSUN = 1.0
TARGET = "log_mass_discrepancy"
BASE_FEATURES = ("log_stellar_mass_msun", "log_half_light_radius_pc")
FAMILY = "mass_discrepancy"


def wolf_mass_msun(
    half_light_radius_pc: pd.Series | np.ndarray,
    velocity_dispersion_kms: pd.Series | np.ndarray,
    *,
    factor: float = WOLF_FACTOR_DEFAULT,
) -> pd.Series:
    """Approximate Wolf-style dynamical mass within half-light radius (M☉)."""
    rh = pd.to_numeric(half_light_radius_pc, errors="coerce")
    sigma = pd.to_numeric(velocity_dispersion_kms, errors="coerce")
    rh = rh.clip(lower=MIN_RADIUS_PC)
    m_dyn = factor * rh * sigma**2
    return m_dyn


def add_mass_discrepancy_columns(
    df: pd.DataFrame,
    *,
    wolf_factor: float = WOLF_FACTOR_DEFAULT,
) -> pd.DataFrame:
    """Add M_dyn_half, mass_discrepancy, and log_mass_discrepancy."""
    out = df.copy()
    rh = pd.to_numeric(out.get("half_light_radius_pc"), errors="coerce")
    if "half_light_radius_pc" in out.columns:
        out["half_light_radius_pc"] = np.maximum(rh, MIN_RADIUS_PC)
    sigma = pd.to_numeric(out.get("velocity_dispersion_kms"), errors="coerce")
    mass = pd.to_numeric(out.get("stellar_mass_msun"), errors="coerce")

    out["M_dyn_half"] = wolf_mass_msun(
        out["half_light_radius_pc"], sigma, factor=wolf_factor
    )
    mass_safe = mass.clip(lower=MIN_STELLAR_MASS_MSUN)
    out["mass_discrepancy"] = out["M_dyn_half"] / mass_safe
    out["log_mass_discrepancy"] = safe_log10(out["mass_discrepancy"])
    return out


def mass_discrepancy_model_specs(*, include_environment: bool) -> list[ModelSpec]:
    """Baseline, τ, and optional τ + environment models."""
    specs = [
        ModelSpec(
            family=FAMILY,
            model_id="baseline",
            target=TARGET,
            features=BASE_FEATURES,
            is_baseline=True,
        ),
        ModelSpec(
            family=FAMILY,
            model_id="tau_plus_Q_tau_dyn",
            target=TARGET,
            features=BASE_FEATURES + ("log_Q_tau_dyn",),
            is_baseline=False,
        ),
    ]
    if include_environment:
        specs.append(
            ModelSpec(
                family=FAMILY,
                model_id="tau_plus_environment",
                target=TARGET,
                features=BASE_FEATURES + ("log_Q_tau_dyn", "log_tidal_tau_proxy"),
                is_baseline=False,
            )
        )
    return specs


def _environment_usable(df: pd.DataFrame, specs: list[ModelSpec]) -> bool:
    env_spec = next((s for s in specs if s.model_id == "tau_plus_environment"), None)
    if env_spec is None:
        return False
    cols = [env_spec.target, *env_spec.features]
    return len(df[cols].dropna()) >= 5


def _interpret_mass_discrepancy(metrics: pd.DataFrame, n: int) -> str:
    if metrics.empty or n < 5:
        return "Mass discrepancy models not fitted (insufficient dynamical data)."

    base = metrics[metrics["model_id"] == "baseline"]
    tau = metrics[metrics["model_id"] == "tau_plus_Q_tau_dyn"]
    env = metrics[metrics["model_id"] == "tau_plus_environment"]

    parts: list[str] = [
        "This test asks whether τ-like proxies explain dwarf-scale "
        "effective dark-matter-like mass discrepancy (M_dyn / M_*), "
        "not full dark-matter replacement.",
    ]

    if not tau.empty and not base.empty:
        d_tau = float(tau.iloc[0]["delta_aic"])
        r2_tau = float(tau.iloc[0]["r2"])
        if np.isfinite(d_tau) and d_tau < -2:
            parts.append(
                f"τ (log Q_τ,dyn) improves the baseline discrepancy model "
                f"(ΔAIC={d_tau:.1f}, R²={r2_tau:.3f}), suggesting τ organizes "
                "dwarf dynamical mass excess beyond mass and size alone."
            )
        elif np.isfinite(d_tau) and d_tau >= -2:
            parts.append(
                f"τ adds little beyond mass and radius for log(M_dyn/M_*) "
                f"(ΔAIC={d_tau:.1f})."
            )

    if not env.empty:
        d_env = float(env.iloc[0]["delta_aic"])
        if np.isfinite(d_env) and d_env < -2:
            parts.append(
                f"Tidal environment proxy further improves the fit (ΔAIC vs baseline={d_env:.1f})."
            )
        elif not tau.empty and np.isfinite(d_env):
            d_vs_tau = d_env - float(tau.iloc[0]["delta_aic"])
            if d_vs_tau < -2:
                parts.append(
                    "Environment augments τ for mass discrepancy beyond τ alone."
                )

    if not tau.empty and float(tau.iloc[0]["r2"]) > 0.99:
        parts.append(
            "Caution: Q_τ,dyn is built from σ and R_half, which also enter M_dyn,1/2; "
            "near-perfect τ fits may partly reflect shared constructs rather than "
            "independent dark-matter phenomenology."
        )

    return " ".join(parts)


def _fit_table_with_predictions(
    work: pd.DataFrame,
    fit: FitResult,
) -> pd.DataFrame:
    """Per-galaxy observed/predicted log mass discrepancy for one fit."""
    cols = [fit.spec.target, *fit.spec.features]
    subset = work[cols].dropna()
    out = subset.copy()
    out["log_mass_discrepancy_obs"] = fit.y_true
    out["log_mass_discrepancy_pred"] = fit.y_pred
    out["residual_mass_discrepancy"] = fit.residuals
    if "log_Q_tau_dyn" in work.columns:
        out["log_Q_tau_dyn"] = work.loc[subset.index, "log_Q_tau_dyn"].values
    if "galaxy_name" in work.columns:
        out["galaxy_name"] = work.loc[subset.index, "galaxy_name"].values
    return out


def run_mass_discrepancy_analysis(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Fit mass-discrepancy models; save metrics and return plot payloads."""
    md_cfg = config.get("mass_discrepancy", {})
    if not md_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "Mass discrepancy analysis disabled."}

    dataset = config.get("ingestion", {}).get("source_catalog", "catalog")
    wolf_factor = float(md_cfg.get("wolf_factor", WOLF_FACTOR_DEFAULT))
    work = add_mass_discrepancy_columns(
        add_log_columns(df),
        wolf_factor=wolf_factor,
    )
    if "log_tidal_tau_proxy" not in work.columns:
        work = tidal_proxy(estimate_host_distance_proxy(work))

    include_env = bool(md_cfg.get("include_environment", True))
    specs = mass_discrepancy_model_specs(include_environment=include_env)
    if include_env and not _environment_usable(work, specs):
        specs = mass_discrepancy_model_specs(include_environment=False)
        logger.info(
            "Mass discrepancy: log_tidal_tau_proxy insufficient; skipping τ+environment model."
        )

    fits: list[FitResult] = []
    for spec in specs:
        result = fit_model(spec, work)
        if result is not None:
            fits.append(result)

    metrics = compare_models(fits)
    if not metrics.empty:
        metrics.insert(0, "dataset", dataset)

    current_metrics = metrics.copy()

    out_path = resolve_path(
        md_cfg.get("output_table", "outputs/tables/mass_discrepancy_results.csv")
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if out_path.exists() and not current_metrics.empty:
        existing = pd.read_csv(out_path)
        if "dataset" in existing.columns:
            existing = existing[existing["dataset"] != dataset]
        metrics = pd.concat([existing, current_metrics], ignore_index=True)
    else:
        metrics = current_metrics

    metrics.to_csv(out_path, index=False)

    tau_fit = next((f for f in fits if f.spec.model_id == "tau_plus_Q_tau_dyn"), None)
    plot_df = _fit_table_with_predictions(work, tau_fit) if tau_fit else pd.DataFrame()
    scatter_df = work[
        ["log_mass_discrepancy", "log_Q_tau_dyn", "mass_discrepancy", "Q_tau_dyn"]
    ].dropna(subset=["log_mass_discrepancy", "log_Q_tau_dyn"])

    n = int(tau_fit.n) if tau_fit else 0
    interpretation = _interpret_mass_discrepancy(current_metrics, n)

    return {
        "skipped": current_metrics.empty,
        "metrics": current_metrics,
        "all_metrics": metrics,
        "fits": fits,
        "plot_df": plot_df,
        "scatter_df": scatter_df,
        "output_path": out_path,
        "interpretation": interpretation,
        "dataset": dataset,
        "n": n,
    }
