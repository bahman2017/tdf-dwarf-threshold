"""Null and falsification tests for τ-proxy model improvements."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd

from tdf_dwarf.baselines import BASELINE_SPECS, ModelSpec, fit_model
from tdf_dwarf.structural_analysis import add_log_columns, safe_log10

logger = logging.getLogger(__name__)

MIN_RADIUS_PC = 1.0


def empirical_p_value(real_delta_aic: float, null_delta_aic: np.ndarray) -> float:
    """
    Fraction of null ΔAIC at least as good as real (more negative or equal).

    Lower p means the real τ improvement is in the extreme tail of nulls.
    """
    null = np.asarray(null_delta_aic, dtype=float)
    null = null[np.isfinite(null)]
    if null.size == 0 or not np.isfinite(real_delta_aic):
        return np.nan
    return float(np.mean(null <= real_delta_aic))


def _tau_log_name(primary_proxy: str) -> str:
    proxy = primary_proxy.strip()
    return proxy if proxy.startswith("log_") else f"log_{proxy}"


def _primary_specs(
    family: str,
    primary_proxy: str,
) -> tuple[ModelSpec, ModelSpec, str]:
    base = next(s for s in BASELINE_SPECS if s.family == family)
    tau_col = _tau_log_name(primary_proxy)
    tau_spec = ModelSpec(
        family=family,
        model_id=f"baseline_plus_{tau_col}",
        target=base.target,
        features=base.features + (tau_col,),
        is_baseline=False,
    )
    return base, tau_spec, tau_col


def _fit_delta_aic(
    baseline_spec: ModelSpec,
    augmented_spec: ModelSpec,
    df: pd.DataFrame,
) -> tuple[float, float, int]:
    """Return (delta_aic, baseline_aic, n) for augmented vs baseline."""
    base_fit = fit_model(baseline_spec, df)
    aug_fit = fit_model(augmented_spec, df)
    if base_fit is None or aug_fit is None:
        return np.nan, np.nan, 0
    if not np.isfinite(base_fit.aic) or not np.isfinite(aug_fit.aic):
        return np.nan, base_fit.aic, base_fit.n
    return float(aug_fit.aic - base_fit.aic), float(base_fit.aic), int(base_fit.n)


def _prepare_work(df: pd.DataFrame) -> pd.DataFrame:
    work = add_log_columns(df)
    rh = pd.to_numeric(work.get("half_light_radius_pc"), errors="coerce")
    if "half_light_radius_pc" in work.columns:
        work["half_light_radius_pc"] = np.maximum(rh, MIN_RADIUS_PC)
    return work


def shuffle_tau_controls(
    df: pd.DataFrame,
    *,
    dataset_label: str,
    family: str = "dynamical_compactness",
    primary_proxy: str = "log_Q_tau_dyn",
    n_iterations: int = 1000,
    seed: int = 42,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Shuffle τ proxy across galaxies; compare ΔAIC distribution to real τ model.
    """
    work = _prepare_work(df)
    base_spec, tau_spec, tau_col = _primary_specs(family, primary_proxy)
    real_delta, base_aic, n = _fit_delta_aic(base_spec, tau_spec, work)
    if n == 0:
        return pd.DataFrame(), {"skipped": True, "reason": "insufficient data for fit"}

    cols = [base_spec.target, *base_spec.features, tau_col]
    subset_idx = work[cols].dropna().index.to_numpy()
    rng = np.random.default_rng(seed)

    rows: list[dict[str, Any]] = []
    null_daic: list[float] = []

    for it in range(n_iterations):
        trial = work.loc[subset_idx].copy()
        shuffled = trial[tau_col].to_numpy().copy()
        rng.shuffle(shuffled)
        trial.loc[subset_idx, tau_col] = shuffled
        shuf_spec = ModelSpec(
            family=family,
            model_id="baseline_plus_shuffled_tau",
            target=base_spec.target,
            features=base_spec.features + (tau_col,),
            is_baseline=False,
        )
        delta, _, _ = _fit_delta_aic(base_spec, shuf_spec, trial)
        null_daic.append(delta)
        rows.append(
            {
                "dataset": dataset_label,
                "family": family,
                "test_type": "shuffle_tau",
                "variant": "shuffled_log_Q_tau_dyn",
                "iteration": it,
                "delta_aic": delta,
                "real_delta_aic": real_delta,
                "n": n,
            }
        )

    null_arr = np.array(null_daic, dtype=float)
    p_val = empirical_p_value(real_delta, null_arr)
    summary = {
        "dataset": dataset_label,
        "family": family,
        "real_delta_aic": real_delta,
        "baseline_aic": base_aic,
        "n": n,
        "n_iterations": n_iterations,
        "null_median_delta_aic": float(np.nanmedian(null_arr)),
        "null_mean_delta_aic": float(np.nanmean(null_arr)),
        "p_empirical": p_val,
        "skipped": False,
    }
    rows.append(
        {
            "dataset": dataset_label,
            "family": family,
            "test_type": "shuffle_tau",
            "variant": "summary",
            "iteration": -1,
            "delta_aic": summary["null_median_delta_aic"],
            "real_delta_aic": real_delta,
            "n": n,
            "p_empirical": p_val,
        }
    )
    return pd.DataFrame(rows), summary


def random_proxy_controls(
    df: pd.DataFrame,
    *,
    dataset_label: str,
    family: str = "dynamical_compactness",
    primary_proxy: str = "log_Q_tau_dyn",
    n_iterations: int = 1000,
    seed: int = 42,
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Fit baseline + fake random/permuted proxies; compare ΔAIC to real τ."""
    work = _prepare_work(df)
    base_spec, tau_spec, tau_col = _primary_specs(family, primary_proxy)
    real_delta, _, n = _fit_delta_aic(base_spec, tau_spec, work)
    if n == 0:
        return pd.DataFrame(), []

    cols = [base_spec.target, *base_spec.features, tau_col]
    subset_idx = work[cols].dropna().index.to_numpy()
    n_sub = len(subset_idx)
    rng = np.random.default_rng(seed)

    variants: list[tuple[str, str]] = [
        ("gaussian_random", "fake_gaussian"),
        ("uniform_random", "fake_uniform"),
        ("permuted_luminosity", "log_luminosity_lsun"),
        ("permuted_radius", "log_half_light_radius_pc"),
        ("permuted_velocity_dispersion", "velocity_dispersion_kms"),
    ]

    rows: list[dict[str, Any]] = []
    summaries: list[dict[str, Any]] = []

    for variant_name, _ in variants:
        null_daic: list[float] = []
        for it in range(n_iterations):
            trial = work.loc[subset_idx].copy()
            if variant_name == "gaussian_random":
                trial["_fake_proxy"] = rng.normal(size=n_sub)
            elif variant_name == "uniform_random":
                trial["_fake_proxy"] = rng.uniform(-1.0, 1.0, size=n_sub)
            elif variant_name == "permuted_luminosity":
                trial["_fake_proxy"] = (
                    trial["log_luminosity_lsun"].sample(frac=1.0, random_state=rng).values
                )
            elif variant_name == "permuted_radius":
                trial["_fake_proxy"] = (
                    trial["log_half_light_radius_pc"]
                    .sample(frac=1.0, random_state=rng)
                    .values
                )
            else:
                trial["_fake_proxy"] = (
                    trial["velocity_dispersion_kms"]
                    .sample(frac=1.0, random_state=rng)
                    .values
                )

            fake_spec = ModelSpec(
                family=family,
                model_id=f"baseline_plus_{variant_name}",
                target=base_spec.target,
                features=base_spec.features + ("_fake_proxy",),
                is_baseline=False,
            )
            delta, _, _ = _fit_delta_aic(base_spec, fake_spec, trial)
            null_daic.append(delta)
            rows.append(
                {
                    "dataset": dataset_label,
                    "family": family,
                    "test_type": "random_proxy",
                    "variant": variant_name,
                    "iteration": it,
                    "delta_aic": delta,
                    "real_delta_aic": real_delta,
                    "n": n,
                }
            )

        null_arr = np.array(null_daic, dtype=float)
        p_val = empirical_p_value(real_delta, null_arr)
        summaries.append(
            {
                "variant": variant_name,
                "real_delta_aic": real_delta,
                "p_empirical": p_val,
                "null_median_delta_aic": float(np.nanmedian(null_arr)),
            }
        )
        rows.append(
            {
                "dataset": dataset_label,
                "family": family,
                "test_type": "random_proxy",
                "variant": f"{variant_name}_summary",
                "iteration": -1,
                "delta_aic": float(np.nanmedian(null_arr)),
                "real_delta_aic": real_delta,
                "n": n,
                "p_empirical": p_val,
            }
        )

    return pd.DataFrame(rows), summaries


def _add_dimensional_controls(
    work: pd.DataFrame,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Add log-scaled dimensional control proxy columns."""
    out = work.copy()
    sigma = pd.to_numeric(out["velocity_dispersion_kms"], errors="coerce")
    rh = pd.to_numeric(out["half_light_radius_pc"], errors="coerce").clip(lower=MIN_RADIUS_PC)
    mass = pd.to_numeric(out["stellar_mass_msun"], errors="coerce")
    lum = pd.to_numeric(out["luminosity_lsun"], errors="coerce")

    out["ctrl_sigma_over_R"] = safe_log10(sigma / rh)
    out["ctrl_sigma_times_R"] = safe_log10(sigma * rh)
    out["ctrl_mass_over_R"] = safe_log10(mass / rh)
    out["ctrl_luminosity_over_R"] = safe_log10(lum / rh)

    a, b = float(rng.uniform(0, 3)), float(rng.uniform(0, 3))
    power = np.power(sigma.clip(lower=1e-6), a) / np.power(rh, b)
    out["ctrl_random_power"] = safe_log10(power)
    out["ctrl_random_power_ab"] = f"a={a:.3f},b={b:.3f}"
    return out


def dimensional_control_tests(
    df: pd.DataFrame,
    *,
    dataset_label: str,
    family: str = "dynamical_compactness",
    primary_proxy: str = "log_Q_tau_dyn",
    seed: int = 42,
) -> pd.DataFrame:
    """Compare single-fit dimensional proxies against real log_Q_tau_dyn."""
    rng = np.random.default_rng(seed)
    work = _add_dimensional_controls(_prepare_work(df), rng)
    base_spec, tau_spec, tau_col = _primary_specs(family, primary_proxy)
    real_delta, _, n = _fit_delta_aic(base_spec, tau_spec, work)
    if n == 0:
        return pd.DataFrame()

    controls = [
        ("sigma_over_R", "ctrl_sigma_over_R"),
        ("sigma_times_R", "ctrl_sigma_times_R"),
        ("mass_over_R", "ctrl_mass_over_R"),
        ("luminosity_over_R", "ctrl_luminosity_over_R"),
        ("random_power_proxy", "ctrl_random_power"),
    ]

    rows: list[dict[str, Any]] = []
    ab_note = work["ctrl_random_power_ab"].iloc[0] if "ctrl_random_power_ab" in work.columns else ""

    for name, col in controls:
        ctrl_spec = ModelSpec(
            family=family,
            model_id=f"baseline_plus_{name}",
            target=base_spec.target,
            features=base_spec.features + (col,),
            is_baseline=False,
        )
        delta, _, _ = _fit_delta_aic(base_spec, ctrl_spec, work)
        rows.append(
            {
                "dataset": dataset_label,
                "family": family,
                "control_name": name,
                "control_column": col,
                "random_power_ab": ab_note if name == "random_power_proxy" else "",
                "delta_aic": delta,
                "real_tau_delta_aic": real_delta,
                "delta_aic_minus_tau": (
                    delta - real_delta
                    if np.isfinite(delta) and np.isfinite(real_delta)
                    else np.nan
                ),
                "beats_tau": bool(
                    np.isfinite(delta)
                    and np.isfinite(real_delta)
                    and delta < real_delta
                ),
                "n": n,
            }
        )

    return pd.DataFrame(rows)


def run_null_tests(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Run shuffle, random-proxy, and dimensional null tests; write tables."""
    nt_cfg = config.get("null_tests", {})
    if not nt_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "Null tests disabled in config."}

    dataset = config.get("ingestion", {}).get("source_catalog", "catalog")
    family = str(nt_cfg.get("primary_family", "dynamical_compactness"))
    proxy = str(nt_cfg.get("primary_proxy", "log_Q_tau_dyn"))
    n_iter = int(nt_cfg.get("n_iterations", 1000))
    seed = int(nt_cfg.get("random_seed", 42))

    shuffle_df, shuffle_summary = shuffle_tau_controls(
        df,
        dataset_label=dataset,
        family=family,
        primary_proxy=proxy,
        n_iterations=n_iter,
        seed=seed,
    )
    random_df, random_summaries = random_proxy_controls(
        df,
        dataset_label=dataset,
        family=family,
        primary_proxy=proxy,
        n_iterations=n_iter,
        seed=seed + 1,
    )
    dim_df = dimensional_control_tests(
        df,
        dataset_label=dataset,
        family=family,
        primary_proxy=proxy,
        seed=seed + 2,
    )

    shuffle_path = resolve_path(
        nt_cfg.get("shuffle_table", "outputs/tables/null_shuffle_tau_results.csv")
    )
    random_path = resolve_path(
        nt_cfg.get("random_proxy_table", "outputs/tables/null_random_proxy_results.csv")
    )
    dim_path = resolve_path(
        nt_cfg.get("dimensional_table", "outputs/tables/dimensional_control_results.csv")
    )
    for p in (shuffle_path, random_path, dim_path):
        p.parent.mkdir(parents=True, exist_ok=True)
    shuffle_df.to_csv(shuffle_path, index=False)
    random_df.to_csv(random_path, index=False)
    dim_df.to_csv(dim_path, index=False)

    interpretation = _null_interpretation(
        shuffle_summary, random_summaries, dim_df, family=family
    )

    return {
        "skipped": shuffle_summary.get("skipped", shuffle_df.empty),
        "shuffle": shuffle_df,
        "shuffle_summary": shuffle_summary,
        "random": random_df,
        "random_summaries": random_summaries,
        "dimensional": dim_df,
        "shuffle_path": shuffle_path,
        "random_path": random_path,
        "dimensional_path": dim_path,
        "interpretation": interpretation,
    }


def _null_interpretation(
    shuffle_summary: dict[str, Any],
    random_summaries: list[dict[str, Any]],
    dim_df: pd.DataFrame,
    *,
    family: str,
) -> str:
    if shuffle_summary.get("skipped"):
        return "Null tests skipped: insufficient data for primary baseline family."

    parts: list[str] = []
    p_shuf = shuffle_summary.get("p_empirical", np.nan)
    real = shuffle_summary.get("real_delta_aic", np.nan)
    if np.isfinite(p_shuf):
        if p_shuf < 0.05:
            parts.append(
                f"Shuffled τ: real ΔAIC={real:.1f} lies in the extreme tail "
                f"(p_empirical={p_shuf:.3g}) — τ improvement is unlikely under label permutation."
            )
        else:
            parts.append(
                f"Shuffled τ: p_empirical={p_shuf:.3g} — shuffled τ often matches or beats real; "
                "τ signal may be a label-association artifact."
            )

    high_p_random = [
        s["variant"]
        for s in random_summaries
        if np.isfinite(s.get("p_empirical", np.nan)) and s["p_empirical"] >= 0.05
    ]
    low_p_random = [
        s["variant"]
        for s in random_summaries
        if np.isfinite(s.get("p_empirical", np.nan)) and s["p_empirical"] < 0.05
    ]
    if high_p_random:
        parts.append(
            f"Random/permuted proxies often match τ (p≥0.05): {', '.join(high_p_random)} — "
            "τ signal may be an artifact for those controls."
        )
    if low_p_random and not high_p_random:
        parts.append(
            f"Fake proxies rarely beat real τ (p<0.05 for all tested variants: "
            f"{', '.join(low_p_random)})."
        )
    elif low_p_random:
        parts.append(
            f"Real τ in extreme tail vs: {', '.join(low_p_random)} (p<0.05)."
        )

    if not dim_df.empty:
        beats = dim_df.loc[dim_df["beats_tau"], "control_name"].tolist()
        if beats:
            parts.append(
                f"Dimensional controls beating τ ({family}): {', '.join(beats)} — "
                "simple scaling alternatives explain dispersion as well or better."
            )
        else:
            parts.append(
                "No tested dimensional control beat τ — strengthens non-trivial τ interpretation."
            )

    return " ".join(parts) if parts else "Null tests completed; review CSV tables for details."
