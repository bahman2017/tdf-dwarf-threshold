"""Structural τ-correlation analysis for observed (visible-only) catalogs."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LinearRegression

STRUCTURAL_VARIABLES = [
    "metallicity_feh",
    "luminosity_lsun",
    "stellar_mass_msun",
    "velocity_dispersion_kms",
    "half_light_radius_pc",
]

LOG_COLUMN_MAP = {
    "luminosity_lsun": "log_luminosity_lsun",
    "stellar_mass_msun": "log_stellar_mass_msun",
    "half_light_radius_pc": "log_half_light_radius_pc",
    "Q_tau_dyn": "log_Q_tau_dyn",
    "Q_tau_baryon": "log_Q_tau_baryon",
    "Q_tau_combined": "log_Q_tau_combined",
}

TAU_PROXIES_DEFAULT = [
    "Q_tau_dyn",
    "Q_tau_baryon",
    "Q_tau_metal",
    "Q_tau_combined",
]


def safe_log10(values: pd.Series | np.ndarray) -> pd.Series:
    """Base-10 log for strictly positive values; NaN otherwise."""
    if isinstance(values, pd.Series):
        arr = values.astype(float).to_numpy()
        index = values.index
    else:
        arr = np.asarray(values, dtype=float)
        index = None

    out = np.full(arr.shape, np.nan, dtype=float)
    positive = arr > 0
    out[positive] = np.log10(arr[positive])

    if index is not None:
        return pd.Series(out, index=index)
    return pd.Series(out)


def add_log_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Append safe log10 columns for structural and τ-proxy quantities."""
    out = df.copy()
    for source, log_name in LOG_COLUMN_MAP.items():
        if source in out.columns:
            out[log_name] = safe_log10(out[source])
    return out


def _correlate_pair(x: pd.Series, y: pd.Series, min_n: int = 3) -> dict[str, Any] | None:
    mask = x.notna() & y.notna()
    if mask.sum() < min_n:
        return None
    xv = x[mask].astype(float).values
    yv = y[mask].astype(float).values
    pr, pp = stats.pearsonr(xv, yv)
    sr, sp = stats.spearmanr(xv, yv)
    return {
        "pearson_r": float(pr),
        "pearson_p": float(pp),
        "spearman_r": float(sr),
        "spearman_p": float(sp),
        "n": int(mask.sum()),
    }


def compute_structural_tau_correlations(
    df: pd.DataFrame,
    proxy_columns: Iterable[str] | None = None,
    structural_variables: Iterable[str] | None = None,
    *,
    include_log_space: bool = True,
) -> pd.DataFrame:
    """Correlate τ proxies with structural observables (linear and log space)."""
    proxies = list(proxy_columns or TAU_PROXIES_DEFAULT)
    targets = list(structural_variables or STRUCTURAL_VARIABLES)
    work = add_log_columns(df) if include_log_space else df.copy()

    rows: list[dict[str, Any]] = []
    for proxy in proxies:
        if proxy not in work.columns:
            continue
        log_proxy = LOG_COLUMN_MAP.get(proxy)

        for target in targets:
            if target not in work.columns:
                continue
            log_target = LOG_COLUMN_MAP.get(target)

            for space, x_col, y_col in (
                ("linear", proxy, target),
                ("log10", log_proxy, log_target),
            ):
                if space == "log10":
                    if not x_col or not y_col:
                        continue
                    if x_col not in work.columns or y_col not in work.columns:
                        continue

                stats_row = _correlate_pair(work[x_col], work[y_col])
                if stats_row is None:
                    continue
                rows.append(
                    {
                        "tau_proxy": proxy,
                        "structural_variable": target,
                        "space": space,
                        **stats_row,
                    }
                )

    return pd.DataFrame(rows)


def rank_structural_correlations(corr_df: pd.DataFrame) -> pd.DataFrame:
    """Rank correlations by absolute Pearson r (descending)."""
    if corr_df.empty:
        return corr_df.copy()

    ranked = corr_df.copy()
    ranked["abs_pearson_r"] = ranked["pearson_r"].abs()
    ranked = ranked.sort_values(
        ["abs_pearson_r", "tau_proxy", "structural_variable", "space"],
        ascending=[False, True, True, True],
    ).reset_index(drop=True)
    ranked["rank"] = np.arange(1, len(ranked) + 1)
    return ranked.drop(columns=["abs_pearson_r"])


def _residualize(
    y: np.ndarray,
    controls: np.ndarray,
) -> np.ndarray:
    y_vec = np.asarray(y, dtype=float).ravel()
    ctrl = np.asarray(controls, dtype=float)
    if ctrl.ndim == 1:
        ctrl = ctrl.reshape(-1, 1)
    model = LinearRegression()
    model.fit(ctrl, y_vec)
    return y_vec - model.predict(ctrl).ravel()


def compute_partial_tau_correlations(
    df: pd.DataFrame,
    tau_proxy: str = "Q_tau_combined",
    structural_variables: Iterable[str] | None = None,
    control_columns: Iterable[str] | None = None,
    *,
    min_n: int = 5,
) -> pd.DataFrame:
    """Partial correlation via residual regression on control variables."""
    targets = list(structural_variables or STRUCTURAL_VARIABLES)
    controls = list(control_columns or ["stellar_mass_msun", "half_light_radius_pc"])
    rows: list[dict[str, Any]] = []

    if tau_proxy not in df.columns:
        return pd.DataFrame()

    for target in targets:
        if target not in df.columns:
            continue
        ctrl = [c for c in controls if c in df.columns and c not in {target, tau_proxy}]
        cols = list(dict.fromkeys([target, tau_proxy, *ctrl]))
        subset = df[cols].dropna()
        if len(subset) < min_n or len(ctrl) < 1:
            continue

        y = subset[target].astype(float).values
        x = subset[tau_proxy].astype(float).values
        c = subset[ctrl].astype(float).values

        y_res = _residualize(y, c)
        x_res = _residualize(x, c)
        pr, pp = stats.pearsonr(x_res, y_res)
        sr, sp = stats.spearmanr(x_res, y_res)
        rows.append(
            {
                "tau_proxy": tau_proxy,
                "structural_variable": target,
                "controls": ",".join(ctrl),
                "pearson_r": float(pr),
                "pearson_p": float(pp),
                "spearman_r": float(sr),
                "spearman_p": float(sp),
                "n": len(subset),
            }
        )

    return pd.DataFrame(rows)


def save_table(df: pd.DataFrame, output_path: str | Path) -> None:
    """Write analysis table to CSV."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)


def run_structural_analysis(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Run full structural τ analysis and return results for reporting."""
    sa_cfg = config.get("structural_analysis", {})
    proxy_columns = sa_cfg.get("tau_proxies", config.get("analysis", {}).get("proxy_columns"))
    structural_vars = sa_cfg.get("structural_variables", STRUCTURAL_VARIABLES)
    partial_proxy = sa_cfg.get("partial_tau_proxy", "Q_tau_combined")
    partial_controls = sa_cfg.get("partial_controls", ["stellar_mass_msun", "half_light_radius_pc"])

    with_logs = add_log_columns(df)
    correlations = compute_structural_tau_correlations(
        with_logs,
        proxy_columns=proxy_columns,
        structural_variables=structural_vars,
    )
    ranked = rank_structural_correlations(correlations)

    partial = compute_partial_tau_correlations(
        df,
        tau_proxy=partial_proxy,
        structural_variables=structural_vars,
        control_columns=partial_controls,
    )

    outputs = sa_cfg.get("outputs", config.get("outputs", {}))
    structural_path = resolve_path(
        outputs.get("structural_correlations", "outputs/tables/structural_tau_correlations.csv")
    )
    partial_path = resolve_path(
        outputs.get("partial_correlations", "outputs/tables/partial_tau_correlations.csv")
    )
    save_table(ranked, structural_path)
    save_table(partial, partial_path)

    return {
        "dataframe": with_logs,
        "correlations": ranked,
        "partial_correlations": partial,
        "structural_path": structural_path,
        "partial_path": partial_path,
    }
