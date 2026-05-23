"""Robustness checks for orbit-aware τ model comparisons."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from tdf_dwarf.baselines import BASELINE_SPECS, MIN_SAMPLES, ModelSpec, fit_model
from tdf_dwarf.orbits import MIN_SAMPLES_ORBIT, _orbit_subset, compute_orbital_tau_proxies
from tdf_dwarf.residuals import NAME_COLUMN, best_tau_model_for_family, predict_per_galaxy
from tdf_dwarf.structural_analysis import add_log_columns

logger = logging.getLogger(__name__)

DEFAULT_N_BOOTSTRAP = 1000
DEFAULT_BOOTSTRAP_SEED = 42


def _family_orbit_specs(
    family: str, work: pd.DataFrame
) -> tuple[ModelSpec | None, ModelSpec | None, ModelSpec | None]:
    """Return (baseline, best τ-only, τ+orbital) specs for one baseline family."""
    base = next((s for s in BASELINE_SPECS if s.family == family), None)
    if base is None:
        return None, None, None
    tau = best_tau_model_for_family(family, work)
    if tau is None:
        return base, None, None
    orbital = ModelSpec(
        family=family,
        model_id=f"{tau.model_id}_plus_orbital",
        target=tau.target,
        features=tau.features
        + ("log_orbital_tidal_tau_proxy", "orbit_memory_proxy"),
        is_baseline=False,
    )
    return base, tau, orbital


def _fit_metrics(spec: ModelSpec, df: pd.DataFrame) -> dict[str, float] | None:
    fit = fit_model(spec, df)
    if fit is None:
        return None
    return {
        "n": float(fit.n),
        "aic": float(fit.aic) if np.isfinite(fit.aic) else np.nan,
        "rmse": float(fit.rmse),
        "r2": float(fit.r2) if np.isfinite(fit.r2) else np.nan,
    }


def _delta_orbit_vs_tau(
    tau: dict[str, float] | None, orbit: dict[str, float] | None
) -> tuple[float, float]:
    if tau is None or orbit is None:
        return np.nan, np.nan
    daic = orbit["aic"] - tau["aic"]
    drmse = orbit["rmse"] - tau["rmse"]
    return daic, drmse


def _prepare_orbit_work(df: pd.DataFrame) -> pd.DataFrame:
    work = _orbit_subset(df)
    if work.empty:
        return work
    if "log_Q_tau_dyn" not in work.columns:
        work = add_log_columns(work)
    if "log_orbital_tidal_tau_proxy" not in work.columns:
        work = compute_orbital_tau_proxies(work)
    return work


def leave_one_out_orbit_robustness(df: pd.DataFrame) -> pd.DataFrame:
    """
    Leave-one-out refits for baseline, τ-only, and τ+orbital models on MW orbit rows.

    Records ΔAIC and RMSE relative to baseline and τ-only at each exclusion.
    """
    work = _prepare_orbit_work(df)
    if len(work) < MIN_SAMPLES_ORBIT:
        return pd.DataFrame()

    rows: list[dict[str, Any]] = []
    for base_spec in BASELINE_SPECS:
        family = base_spec.family
        _, tau_spec, orbit_spec = _family_orbit_specs(family, work)
        if tau_spec is None or orbit_spec is None:
            continue

        full_base = _fit_metrics(base_spec, work)
        full_tau = _fit_metrics(tau_spec, work)
        full_orbit = _fit_metrics(orbit_spec, work)
        if full_base is None or full_tau is None or full_orbit is None:
            continue

        full_daic_ot, full_drmse_ot = _delta_orbit_vs_tau(full_tau, full_orbit)

        for idx in work.index:
            left_out = str(work.loc[idx, NAME_COLUMN])
            train = work.drop(index=idx)
            if len(train) < max(MIN_SAMPLES, len(orbit_spec.features) + 2):
                continue

            base_m = _fit_metrics(base_spec, train)
            tau_m = _fit_metrics(tau_spec, train)
            orbit_m = _fit_metrics(orbit_spec, train)
            if base_m is None or tau_m is None or orbit_m is None:
                continue

            daic_ot, drmse_ot = _delta_orbit_vs_tau(tau_m, orbit_m)
            rows.append(
                {
                    "family": family,
                    "left_out_galaxy": left_out,
                    "n_train": int(len(train)),
                    "baseline_aic": base_m["aic"],
                    "baseline_rmse": base_m["rmse"],
                    "baseline_r2": base_m["r2"],
                    "tau_only_aic": tau_m["aic"],
                    "tau_only_rmse": tau_m["rmse"],
                    "tau_only_r2": tau_m["r2"],
                    "tau_orbit_aic": orbit_m["aic"],
                    "tau_orbit_rmse": orbit_m["rmse"],
                    "tau_orbit_r2": orbit_m["r2"],
                    "delta_aic_tau_vs_baseline": tau_m["aic"] - base_m["aic"],
                    "delta_aic_orbit_vs_baseline": orbit_m["aic"] - base_m["aic"],
                    "delta_aic_orbit_vs_tau": daic_ot,
                    "delta_rmse_tau_vs_baseline": tau_m["rmse"] - base_m["rmse"],
                    "delta_rmse_orbit_vs_tau": drmse_ot,
                    "full_sample_delta_aic_orbit_vs_tau": full_daic_ot,
                    "full_sample_delta_rmse_orbit_vs_tau": full_drmse_ot,
                }
            )

    return pd.DataFrame(rows)


def bootstrap_orbit_robustness(
    df: pd.DataFrame,
    *,
    n_bootstrap: int = DEFAULT_N_BOOTSTRAP,
    seed: int = DEFAULT_BOOTSTRAP_SEED,
) -> pd.DataFrame:
    """Bootstrap MW orbit rows; compare τ-only vs τ+orbital AIC/RMSE/R²."""
    work = _prepare_orbit_work(df)
    if len(work) < MIN_SAMPLES_ORBIT or n_bootstrap < 1:
        return pd.DataFrame()

    rng = np.random.default_rng(seed)
    n = len(work)
    rows: list[dict[str, Any]] = []

    for base_spec in BASELINE_SPECS:
        family = base_spec.family
        _, tau_spec, orbit_spec = _family_orbit_specs(family, work)
        if tau_spec is None or orbit_spec is None:
            continue

        for boot_id in range(n_bootstrap):
            idx = rng.integers(0, n, size=n)
            sample = work.iloc[idx]
            tau_m = _fit_metrics(tau_spec, sample)
            orbit_m = _fit_metrics(orbit_spec, sample)
            if tau_m is None or orbit_m is None:
                continue

            daic, drmse = _delta_orbit_vs_tau(tau_m, orbit_m)
            dr2 = orbit_m["r2"] - tau_m["r2"]
            rows.append(
                {
                    "family": family,
                    "bootstrap_id": boot_id,
                    "n_sample": int(len(sample)),
                    "tau_only_aic": tau_m["aic"],
                    "tau_orbit_aic": orbit_m["aic"],
                    "delta_aic_orbit_vs_tau": daic,
                    "tau_only_rmse": tau_m["rmse"],
                    "tau_orbit_rmse": orbit_m["rmse"],
                    "delta_rmse_orbit_vs_tau": drmse,
                    "tau_only_r2": tau_m["r2"],
                    "tau_orbit_r2": orbit_m["r2"],
                    "delta_r2_orbit_vs_tau": dr2,
                }
            )

    return pd.DataFrame(rows)


def _leverage_ranking(
    orbit_spec: ModelSpec, work: pd.DataFrame
) -> pd.DataFrame:
    """Rank galaxies by |residual| under the τ+orbital model (influence proxy)."""
    pred = predict_per_galaxy(orbit_spec, work)
    if pred is None or pred.empty:
        return pd.DataFrame()
    pred = pred.copy()
    pred["leverage_score"] = pred["residual"].abs()
    pred = pred.sort_values("leverage_score", ascending=False)
    pred["leverage_rank"] = np.arange(1, len(pred) + 1)
    return pred[[NAME_COLUMN, "leverage_rank", "leverage_score"]]


def outlier_sensitivity(df: pd.DataFrame, *, max_drop: int = 3) -> pd.DataFrame:
    """
    Refit models excluding top leverage galaxies (by |τ+orbital residual|).

    Runs full sample and drop-top-1/2/3 exclusion sets per family.
    """
    work = _prepare_orbit_work(df)
    if len(work) < MIN_SAMPLES_ORBIT:
        return pd.DataFrame()

    rows: list[dict[str, Any]] = []

    for base_spec in BASELINE_SPECS:
        family = base_spec.family
        base, tau_spec, orbit_spec = _family_orbit_specs(family, work)
        if base is None or tau_spec is None or orbit_spec is None:
            continue

        lev = _leverage_ranking(orbit_spec, work)
        if lev.empty:
            continue

        ranked_names = lev[NAME_COLUMN].astype(str).tolist()
        exclusion_levels = [("full", [])]
        for k in range(1, min(max_drop, len(ranked_names)) + 1):
            exclusion_levels.append((f"drop_top_{k}", ranked_names[:k]))

        for level, excluded in exclusion_levels:
            subset = work[~work[NAME_COLUMN].astype(str).isin(excluded)]
            n_needed = len(orbit_spec.features) + 2
            if len(subset) < max(MIN_SAMPLES, n_needed):
                rows.append(
                    {
                        "family": family,
                        "exclusion_level": level,
                        "excluded_galaxies": ",".join(excluded),
                        "n": len(subset),
                        "skipped": True,
                        "top_leverage_galaxy": ranked_names[0] if ranked_names else "",
                    }
                )
                continue

            base_m = _fit_metrics(base, subset)
            tau_m = _fit_metrics(tau_spec, subset)
            orbit_m = _fit_metrics(orbit_spec, subset)
            if base_m is None or tau_m is None or orbit_m is None:
                continue

            daic_ot, drmse_ot = _delta_orbit_vs_tau(tau_m, orbit_m)
            rows.append(
                {
                    "family": family,
                    "exclusion_level": level,
                    "excluded_galaxies": ",".join(excluded),
                    "n": int(len(subset)),
                    "skipped": False,
                    "top_leverage_galaxy": ranked_names[0],
                    "baseline_aic": base_m["aic"],
                    "tau_only_aic": tau_m["aic"],
                    "tau_orbit_aic": orbit_m["aic"],
                    "baseline_rmse": base_m["rmse"],
                    "tau_only_rmse": tau_m["rmse"],
                    "tau_orbit_rmse": orbit_m["rmse"],
                    "delta_aic_orbit_vs_tau": daic_ot,
                    "delta_rmse_orbit_vs_tau": drmse_ot,
                    "delta_aic_tau_vs_baseline": tau_m["aic"] - base_m["aic"],
                    "delta_aic_orbit_vs_baseline": orbit_m["aic"] - base_m["aic"],
                }
            )

    return pd.DataFrame(rows)


def _robustness_interpretation(
    loo: pd.DataFrame,
    boot: pd.DataFrame,
    outlier: pd.DataFrame,
) -> str:
    if loo.empty and boot.empty:
        return (
            "Orbit robustness checks skipped: insufficient MW satellites with orbit data."
        )

    parts: list[str] = []

    if not loo.empty and "delta_aic_orbit_vs_tau" in loo.columns:
        for family in loo["family"].unique():
            sub = loo[loo["family"] == family]
            valid = sub["delta_aic_orbit_vs_tau"].dropna()
            if valid.empty:
                continue
            frac = float((valid < 0).mean())
            worst = sub.loc[valid.idxmax(), "left_out_galaxy"] if (valid > 0).any() else ""
            parts.append(
                f"{family} leave-one-out: τ+orbit beats τ-only in "
                f"{frac:.0%} of exclusions ({len(valid)} galaxies)."
            )
            if worst and valid.max() > 2:
                parts.append(
                    f" Largest LOO degradation when omitting {worst} "
                    f"(ΔAIC orbit−τ = {valid.max():.1f})."
                )

    if not boot.empty and "delta_aic_orbit_vs_tau" in boot.columns:
        for family in boot["family"].unique():
            d = boot.loc[boot["family"] == family, "delta_aic_orbit_vs_tau"].dropna()
            if d.empty:
                continue
            med = float(np.median(d))
            parts.append(
                f"{family} bootstrap median ΔAIC(orbit−τ) = {med:.2f} "
                f"({(d < 0).mean():.0%} of {len(d)} draws favor orbit)."
            )

    if not outlier.empty:
        skip_col = outlier["skipped"] if "skipped" in outlier.columns else False
        full = outlier[(outlier["exclusion_level"] == "full") & (~skip_col)]
        drop1 = outlier[outlier["exclusion_level"] == "drop_top_1"]
        if not full.empty and not drop1.empty:
            for family in full["family"].unique():
                f0 = full[full["family"] == family]
                f1 = drop1[drop1["family"] == family]
                if f0.empty or f1.empty or f1.iloc[0].get("skipped", False):
                    continue
                d0 = f0.iloc[0]["delta_aic_orbit_vs_tau"]
                d1 = f1.iloc[0]["delta_aic_orbit_vs_tau"]
                top = f1.iloc[0].get("top_leverage_galaxy", "?")
                if np.isfinite(d0) and np.isfinite(d1):
                    swing = abs(d1 - d0)
                    if swing > 4:
                        parts.append(
                            f"{family}: excluding top-leverage {top} shifts "
                            f"ΔAIC(orbit−τ) by {swing:.1f} — result may depend on one system."
                        )
                    else:
                        parts.append(
                            f"{family}: excluding {top} changes ΔAIC(orbit−τ) modestly "
                            f"({d0:.1f} → {d1:.1f})."
                        )

    if not parts:
        return "Robustness tables were empty or fits failed for all families."
    return " ".join(parts)


def run_orbit_robustness(
    orbit_df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Run LOO, bootstrap, and outlier sensitivity; write tables."""
    rob_cfg = config.get("orbit_robustness", {})
    if not rob_cfg.get("enabled", True):
        return {"skipped": True, "interpretation": "Orbit robustness disabled in config."}

    n_boot = int(rob_cfg.get("n_bootstrap", DEFAULT_N_BOOTSTRAP))
    seed = int(rob_cfg.get("bootstrap_seed", DEFAULT_BOOTSTRAP_SEED))

    loo = leave_one_out_orbit_robustness(orbit_df)
    boot = bootstrap_orbit_robustness(orbit_df, n_bootstrap=n_boot, seed=seed)
    outlier = outlier_sensitivity(orbit_df, max_drop=int(rob_cfg.get("max_drop", 3)))

    skipped = loo.empty and boot.empty
    loo_path = resolve_path(
        rob_cfg.get("loo_table", "outputs/tables/orbit_leave_one_out_robustness.csv")
    )
    boot_path = resolve_path(
        rob_cfg.get("bootstrap_table", "outputs/tables/orbit_bootstrap_robustness.csv")
    )
    outlier_path = resolve_path(
        rob_cfg.get("outlier_table", "outputs/tables/orbit_outlier_sensitivity.csv")
    )
    for p in (loo_path, boot_path, outlier_path):
        p.parent.mkdir(parents=True, exist_ok=True)
    loo.to_csv(loo_path, index=False)
    boot.to_csv(boot_path, index=False)
    outlier.to_csv(outlier_path, index=False)

    interpretation = _robustness_interpretation(loo, boot, outlier)
    if skipped:
        interpretation = (
            "Orbit robustness skipped: need at least "
            f"{MIN_SAMPLES_ORBIT} MW satellites with orbit data."
        )

    return {
        "skipped": skipped,
        "loo": loo,
        "bootstrap": boot,
        "outlier": outlier,
        "loo_path": loo_path,
        "bootstrap_path": boot_path,
        "outlier_path": outlier_path,
        "interpretation": interpretation,
        "n_bootstrap": n_boot,
    }
