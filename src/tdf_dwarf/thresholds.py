"""τ-threshold emergence analysis for dwarf galaxies."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LinearRegression

from tdf_dwarf.baselines import compute_aic
from tdf_dwarf.populations import (
    ULTRA_FAINT_LUM_THRESHOLD,
    classify_populations,
    merge_tau_sensitivity,
)
from tdf_dwarf.residuals import compute_model_residuals
from tdf_dwarf.structural_analysis import add_log_columns

logger = logging.getLogger(__name__)

NAME_COLUMN = "galaxy_name"
DEFAULT_FAMILY = "dynamical_compactness"
DEFAULT_TAU = "Q_tau_dyn"
DEFAULT_COMBINED = "Q_tau_combined"
MIN_SEGMENT = 5


def _zscore(series: pd.Series) -> pd.Series:
    s = pd.to_numeric(series, errors="coerce")
    std = s.std(ddof=0)
    if not np.isfinite(std) or std <= 0:
        return pd.Series(np.nan, index=s.index)
    return (s - s.mean()) / std


def _percentile_rank(series: pd.Series) -> pd.Series:
    s = pd.to_numeric(series, errors="coerce")
    return s.rank(method="average", pct=True)


def add_normalized_threshold_variables(df: pd.DataFrame) -> pd.DataFrame:
    """Z-score and percentile-rank normalization for primary τ proxies."""
    out = df.copy()
    for col, z_name, pct_name in (
        (DEFAULT_TAU, "normalized_Q_tau_dyn", "normalized_Q_tau_dyn_pct"),
        (DEFAULT_COMBINED, "normalized_Q_tau_combined", "normalized_Q_tau_combined_pct"),
    ):
        if col not in out.columns:
            continue
        out[z_name] = _zscore(out[col])
        out[pct_name] = _percentile_rank(out[col])
    return out


def _large_residual_flags(
    residuals: pd.DataFrame,
    family: str,
) -> pd.Series:
    """Per-galaxy flag: large |baseline residual| in primary structural family."""
    if residuals.empty or NAME_COLUMN not in residuals.columns:
        return pd.Series(dtype=bool)

    sub = residuals[residuals["family"] == family].copy()
    if sub.empty:
        return pd.Series(dtype=bool)

    sub["abs_baseline_residual"] = sub["baseline_residual"].abs()
    thr = sub["abs_baseline_residual"].quantile(0.75)
    flagged = sub[sub["abs_baseline_residual"] >= thr]
    out = pd.Series(False, index=residuals[NAME_COLUMN].unique())
    for name in flagged[NAME_COLUMN].astype(str):
        out[name] = True
    return out


def mark_fragile_systems(
    catalog: pd.DataFrame,
    residuals: pd.DataFrame,
    *,
    family: str = DEFAULT_FAMILY,
) -> pd.DataFrame:
    """
    Tag fragile dwarfs: ultra-faint, low metallicity, low luminosity,
    large structural residuals, high τ/environment sensitivity.
    """
    merged = merge_tau_sensitivity(classify_populations(catalog), residuals)
    lum = pd.to_numeric(merged.get("luminosity_lsun"), errors="coerce")
    lum_p25 = lum.quantile(0.25) if lum.notna().sum() >= 3 else ULTRA_FAINT_LUM_THRESHOLD

    large_res = _large_residual_flags(residuals, family)
    if not large_res.empty:
        merged["is_large_residual"] = (
            merged[NAME_COLUMN].astype(str).map(large_res).fillna(False).astype(bool)
        )
    else:
        merged["is_large_residual"] = False

    score = pd.to_numeric(merged.get("tau_sensitive_score"), errors="coerce")
    score_thr = score.quantile(0.75) if score.notna().sum() >= 5 else np.inf
    merged["is_high_tau_sensitivity"] = score > score_thr

    merged["is_low_luminosity"] = lum < lum_p25
    merged["fragility_score"] = (
        merged.get("is_ultra_faint", False).astype(int)
        + merged.get("is_low_metallicity", False).astype(int)
        + merged["is_low_luminosity"].astype(int)
        + merged["is_large_residual"].astype(int)
        + merged["is_high_tau_sensitivity"].astype(int)
    )
    merged["is_fragile"] = merged["fragility_score"] >= 2
    return merged


def _mannwhitney(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 2 or len(b) < 2:
        return np.nan
    try:
        _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        return float(p)
    except ValueError:
        return np.nan


def _segment_rss(x: np.ndarray, y: np.ndarray) -> tuple[float, int]:
    if len(x) < MIN_SEGMENT:
        return np.inf, 0
    model = LinearRegression()
    model.fit(x.reshape(-1, 1), y)
    pred = model.predict(x.reshape(-1, 1))
    rss = float(np.sum((y - pred) ** 2))
    return rss, 2


def piecewise_linear_fit(
    x: np.ndarray,
    y: np.ndarray,
    *,
    min_segment: int = MIN_SEGMENT,
) -> dict[str, Any]:
    """Broken-linear fit (separate slopes below/above threshold) vs single line."""
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    n = len(x)
    if n < 2 * min_segment:
        return {"skipped": True}

    order = np.argsort(x)
    x = x[order]
    y = y[order]

    model = LinearRegression()
    model.fit(x.reshape(-1, 1), y)
    pred_single = model.predict(x.reshape(-1, 1))
    rss_single = float(np.sum((y - pred_single) ** 2))
    aic_single = compute_aic(n, rss_single, 2)

    candidates = np.unique(np.quantile(x, np.linspace(0.15, 0.85, 15)))
    best_t = np.nan
    best_rss = np.inf
    best_slopes = (np.nan, np.nan)

    for t in candidates:
        left = x < t
        right = x >= t
        if left.sum() < min_segment or right.sum() < min_segment:
            continue
        rss_l, _ = _segment_rss(x[left], y[left])
        rss_r, _ = _segment_rss(x[right], y[right])
        rss_pw = rss_l + rss_r
        if rss_pw < best_rss:
            best_rss = rss_pw
            best_t = float(t)
            m_l = LinearRegression().fit(x[left].reshape(-1, 1), y[left])
            m_r = LinearRegression().fit(x[right].reshape(-1, 1), y[right])
            best_slopes = (float(m_l.coef_[0]), float(m_r.coef_[0]))

    if not np.isfinite(best_t):
        return {"skipped": True}

    aic_piecewise = compute_aic(n, best_rss, 4)
    delta_aic = aic_piecewise - aic_single if np.isfinite(aic_single) else np.nan

    return {
        "skipped": False,
        "threshold_x": best_t,
        "rss_single": rss_single,
        "rss_piecewise": best_rss,
        "aic_single": aic_single,
        "aic_piecewise": aic_piecewise,
        "delta_aic_piecewise_minus_single": delta_aic,
        "slope_below": best_slopes[0],
        "slope_above": best_slopes[1],
        "n": n,
    }


def _kde_peak(x: np.ndarray) -> dict[str, float]:
    x = x[np.isfinite(x)]
    if len(x) < 8:
        return {"kde_peak_x": np.nan, "kde_low_high_ratio": np.nan}
    try:
        kde = stats.gaussian_kde(x)
        grid = np.linspace(x.min(), x.max(), 80)
        dens = kde(grid)
        peak_x = float(grid[np.argmax(dens)])
        median = np.median(x)
        low = dens[grid < median].mean() if (grid < median).any() else np.nan
        high = dens[grid >= median].mean() if (grid >= median).any() else np.nan
        ratio = float(low / high) if np.isfinite(low) and np.isfinite(high) and high > 0 else np.nan
        return {"kde_peak_x": peak_x, "kde_low_high_ratio": ratio}
    except np.linalg.LinAlgError:
        return {"kde_peak_x": np.nan, "kde_low_high_ratio": np.nan}


def quantile_transition_test(
    q: np.ndarray,
    y: np.ndarray,
    percentile: float,
) -> dict[str, Any]:
    """Compare |residual| structure below vs above a τ percentile cut."""
    pct_thr = np.nanpercentile(q, percentile)
    below = y[q <= pct_thr]
    above = y[q > pct_thr]
    if len(below) < 3 or len(above) < 3:
        return {}
    return {
        "percentile_cut": percentile,
        "threshold_q": float(pct_thr),
        "mean_abs_residual_below": float(np.mean(below)),
        "mean_abs_residual_above": float(np.mean(above)),
        "var_abs_residual_below": float(np.var(below, ddof=1)),
        "var_abs_residual_above": float(np.var(above, ddof=1)),
        "variance_ratio_below_over_above": float(np.var(below, ddof=1) / np.var(above, ddof=1))
        if np.var(above, ddof=1) > 0
        else np.nan,
        "mannwhitney_p": _mannwhitney(below, above),
        "n_below": int(len(below)),
        "n_above": int(len(above)),
    }


def rolling_along_tau(
    df: pd.DataFrame,
    *,
    tau_col: str,
    value_col: str,
    window: int,
) -> pd.DataFrame:
    """Rolling std of a quantity along sorted τ proxy."""
    sub = df[[tau_col, value_col]].dropna().sort_values(tau_col)
    if len(sub) < window:
        return pd.DataFrame()
    w = max(3, min(window, len(sub) // 2))
    out = sub.copy()
    out["rolling_std"] = sub[value_col].rolling(w, center=True, min_periods=max(3, w // 2)).std()
    out["rolling_mean"] = sub[value_col].rolling(w, center=True, min_periods=max(3, w // 2)).mean()
    return out


def _build_analysis_frame(
    catalog: pd.DataFrame,
    residuals: pd.DataFrame,
    *,
    family: str,
    tau_col: str,
) -> pd.DataFrame:
    work = add_normalized_threshold_variables(add_log_columns(catalog))
    fragile = mark_fragile_systems(work, residuals, family=family)

    if not residuals.empty:
        fam_res = residuals[residuals["family"] == family][
            [NAME_COLUMN, "baseline_residual", "tau_residual", "residual_improvement"]
        ].rename(
            columns={
                "baseline_residual": f"{family}_baseline_residual",
                "tau_residual": f"{family}_tau_residual",
                "residual_improvement": f"{family}_residual_improvement",
            }
        )
        fragile = fragile.merge(fam_res, on=NAME_COLUMN, how="left")

    pct_col = f"{tau_col.replace('Q_tau', 'normalized_Q_tau')}_pct"
    if tau_col == DEFAULT_TAU:
        pct_col = "normalized_Q_tau_dyn_pct"
    elif tau_col == DEFAULT_COMBINED:
        pct_col = "normalized_Q_tau_combined_pct"

    if pct_col in fragile.columns:
        fragile["tau_percentile"] = fragile[pct_col]
    else:
        fragile["tau_percentile"] = _percentile_rank(fragile[tau_col])

    return fragile


def _record(rows: list[dict[str, Any]], **kwargs: Any) -> None:
    rows.append(kwargs)


def run_threshold_analysis(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
    residuals: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Run τ-threshold emergence tests; save summary table and plot payloads."""
    th_cfg = config.get("threshold_analysis", {})
    if not th_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "Threshold analysis disabled."}

    dataset = config.get("ingestion", {}).get("source_catalog", "catalog")
    family = str(th_cfg.get("primary_family", DEFAULT_FAMILY))
    tau_col = str(th_cfg.get("primary_tau", DEFAULT_TAU))
    percentiles = th_cfg.get("candidate_percentiles", [10, 25, 33, 50])
    rolling_window = int(th_cfg.get("rolling_window", 15))

    if residuals is None or residuals.empty:
        residuals = compute_model_residuals(df)

    analysis = _build_analysis_frame(df, residuals, family=family, tau_col=tau_col)
    res_col = f"{family}_baseline_residual"
    if res_col not in analysis.columns:
        return {
            "skipped": True,
            "interpretation": "No structural residuals for threshold analysis.",
        }

    sub = analysis.dropna(subset=[tau_col, res_col]).copy()
    if len(sub) < 10:
        return {
            "skipped": True,
            "interpretation": "Insufficient galaxies for τ-threshold analysis.",
        }

    q = sub[tau_col].astype(float).values
    abs_res = sub[res_col].abs().astype(float).values
    pct = sub["tau_percentile"].astype(float).values

    rows: list[dict[str, Any]] = []

    kde_info = _kde_peak(q)
    _record(
        rows,
        dataset=dataset,
        test_name="kde_density_peak",
        tau_proxy=tau_col,
        statistic="kde_peak_x",
        value=kde_info.get("kde_peak_x", np.nan),
        p_value=np.nan,
        notes="KDE mode along Q_tau",
    )
    _record(
        rows,
        dataset=dataset,
        test_name="kde_low_high_density_ratio",
        tau_proxy=tau_col,
        statistic="ratio",
        value=kde_info.get("kde_low_high_ratio", np.nan),
        p_value=np.nan,
        notes="Mean KDE density below vs above median Q_tau",
    )

    low_mask = pct <= 0.25
    high_mask = pct >= 0.75
    if low_mask.sum() >= 3 and high_mask.sum() >= 3:
        var_low = float(np.var(abs_res[low_mask], ddof=1))
        var_high = float(np.var(abs_res[high_mask], ddof=1))
        _record(
            rows,
            dataset=dataset,
            test_name="variance_increase_low_q_regime",
            tau_proxy=tau_col,
            statistic="variance_ratio_below_p25_over_above_p75",
            value=var_low / var_high if var_high > 0 else np.nan,
            p_value=_mannwhitney(abs_res[low_mask], abs_res[high_mask]),
            notes="Low-τ (≤p25) vs high-τ (≥p75) |baseline residual|",
        )

    for edge_lo, edge_hi, label in (
        (0.0, 0.10, "pct_0_10"),
        (0.10, 0.25, "pct_10_25"),
        (0.25, 0.50, "pct_25_50"),
    ):
        in_bin = (pct > edge_lo) & (pct <= edge_hi)
        _record(
            rows,
            dataset=dataset,
            test_name="clustering_near_percentile_boundary",
            tau_proxy=tau_col,
            statistic=f"count_{label}",
            value=float(in_bin.sum()),
            p_value=np.nan,
            notes=f"Galaxies with τ percentile in ({edge_lo}, {edge_hi}]",
        )

    best_transition: dict[str, Any] = {}
    for p in percentiles:
        qt = quantile_transition_test(q, abs_res, float(p))
        if not qt:
            continue
        _record(
            rows,
            dataset=dataset,
            test_name="quantile_transition_abs_residual",
            tau_proxy=tau_col,
            statistic=f"mean_below_p{int(p)}",
            value=qt["mean_abs_residual_below"],
            p_value=qt["mannwhitney_p"],
            notes=f"threshold_q={qt['threshold_q']:.4g}",
        )
        _record(
            rows,
            dataset=dataset,
            test_name="quantile_transition_abs_residual",
            tau_proxy=tau_col,
            statistic=f"variance_ratio_below_p{int(p)}",
            value=qt["variance_ratio_below_over_above"],
            p_value=qt["mannwhitney_p"],
            notes=f"n_below={qt['n_below']}, n_above={qt['n_above']}",
        )
        if not best_transition or qt["variance_ratio_below_over_above"] > best_transition.get(
            "variance_ratio_below_over_above", 0
        ):
            best_transition = qt

    pw = piecewise_linear_fit(q, abs_res)
    if not pw.get("skipped", True):
        _record(
            rows,
            dataset=dataset,
            test_name="piecewise_vs_single_line",
            tau_proxy=tau_col,
            statistic="delta_aic_piecewise_minus_single",
            value=pw["delta_aic_piecewise_minus_single"],
            p_value=np.nan,
            notes=(
                f"threshold_x={pw['threshold_x']:.4g}; "
                f"slope_below={pw['slope_below']:.4g}; slope_above={pw['slope_above']:.4g}"
            ),
        )
        _record(
            rows,
            dataset=dataset,
            test_name="piecewise_vs_single_line",
            tau_proxy=tau_col,
            statistic="aic_single",
            value=pw["aic_single"],
            p_value=np.nan,
            notes="OLS on |baseline residual| vs Q_tau",
        )

    fragile_frac_low = np.nan
    if "is_fragile" in sub.columns and low_mask.sum() > 0:
        fragile_frac_low = float(sub.loc[low_mask, "is_fragile"].mean())
        _record(
            rows,
            dataset=dataset,
            test_name="fragile_fraction_low_tau",
            tau_proxy=tau_col,
            statistic="fraction_fragile_below_p25",
            value=fragile_frac_low,
            p_value=np.nan,
            notes="Fragile systems in low-τ tail",
        )

    roll_res = rolling_along_tau(
        sub.assign(abs_residual=sub[res_col].abs()),
        tau_col=tau_col,
        value_col="abs_residual",
        window=rolling_window,
    )
    roll_feh = pd.DataFrame()
    if "metallicity_feh" in sub.columns:
        roll_feh = rolling_along_tau(sub, tau_col=tau_col, value_col="metallicity_feh", window=rolling_window)
    roll_lum = pd.DataFrame()
    if "luminosity_lsun" in sub.columns:
        roll_lum = rolling_along_tau(sub, tau_col=tau_col, value_col="luminosity_lsun", window=rolling_window)

    tests_df = pd.DataFrame(rows)
    out_path = resolve_path(
        th_cfg.get("output_table", "outputs/tables/tau_threshold_tests.csv")
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if out_path.exists() and not tests_df.empty:
        existing = pd.read_csv(out_path)
        if "dataset" in existing.columns:
            existing = existing[existing["dataset"] != dataset]
        tests_df = pd.concat([existing, tests_df], ignore_index=True)
    tests_df.to_csv(out_path, index=False)

    interpretation = _interpret_threshold(
        best_transition,
        pw if not pw.get("skipped", True) else {},
        kde_info,
        fragile_frac_low,
    )

    return {
        "skipped": False,
        "dataset": dataset,
        "analysis": analysis,
        "tests": tests_df,
        "current_tests": tests_df[tests_df["dataset"] == dataset]
        if "dataset" in tests_df.columns
        else tests_df,
        "piecewise": pw,
        "best_transition": best_transition,
        "rolling_residual": roll_res,
        "rolling_metallicity": roll_feh,
        "rolling_luminosity": roll_lum,
        "subplot_scatter": sub,
        "output_path": out_path,
        "interpretation": interpretation,
        "tau_col": tau_col,
        "family": family,
    }


def _interpret_threshold(
    transition: dict[str, Any],
    piecewise: dict[str, Any],
    kde_info: dict[str, float],
    fragile_frac_low: float,
) -> str:
    parts: list[str] = [
        "τ-threshold emergence tests look for transition/boundary behavior in τ proxies "
        "(allowed geometric regions) versus smooth scaling.",
    ]

    transition_like = False

    if transition:
        vr = transition.get("variance_ratio_below_over_above", np.nan)
        p = transition.get("mannwhitney_p", np.nan)
        if np.isfinite(vr) and vr > 1.5:
            transition_like = True
            parts.append(
                f"|Baseline residual| variance rises in the low-τ regime "
                f"(ratio≈{vr:.2f} below p{int(transition.get('percentile_cut', 25))})."
            )
        if np.isfinite(p) and p < 0.05:
            transition_like = True
            parts.append(
                f"Residual structure differs significantly across the τ percentile cut (p={p:.3g})."
            )

    if piecewise:
        daic = piecewise.get("delta_aic_piecewise_minus_single", np.nan)
        if np.isfinite(daic) and daic < -2:
            transition_like = True
            parts.append(
                f"Broken-linear |residual| vs Q_tau beats a single line (ΔAIC={daic:.1f})."
            )
        elif np.isfinite(daic) and daic > 2:
            parts.append(
                f"Single-line fit preferred over piecewise (ΔAIC={daic:.1f}) — more continuous behavior."
            )

    if np.isfinite(fragile_frac_low) and fragile_frac_low > 0.5:
        parts.append(
            f"Fragile dwarfs concentrate in the low-τ tail (fraction={fragile_frac_low:.2f})."
        )

    if transition_like:
        parts.append(
            "Transition-like behavior is present — consistent with τ-defined admissible "
            "regions for dwarf formation (exploratory; not proof of TDF)."
        )
    else:
        parts.append(
            "No strong threshold signature detected — TDF phenomenology may be more "
            "continuous than step-like in this sample."
        )

    return " ".join(parts)
