"""τ-dominant dwarf population analysis and anomaly linking."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from tdf_dwarf.populations import (
    LOW_METALLICITY_THRESHOLD,
    ULTRA_FAINT_LUM_THRESHOLD,
    classify_populations,
    merge_tau_sensitivity,
)
from tdf_dwarf.environment import estimate_host_distance_proxy

logger = logging.getLogger(__name__)

NAME_COLUMN = "galaxy_name"
DEFAULT_TAU_DOMINATED = 0.90
DEFAULT_EXTREME_TAU = 0.99
DEFAULT_HIGH_TAU_STELLAR = 100.0
DEFAULT_EXTREME_TAU_STELLAR = 1000.0
DEFAULT_LOW_BARYON_EFF = 0.01

COMPARE_VARIABLES = [
    "stellar_mass_msun",
    "luminosity_lsun",
    "metallicity_feh",
    "half_light_radius_pc",
    "velocity_dispersion_kms",
    "host_distance_kpc",
    "pericenter_kpc",
]


def _mannwhitney(a: pd.Series, b: pd.Series) -> float:
    a = a.dropna()
    b = b.dropna()
    if len(a) < 2 or len(b) < 2:
        return np.nan
    try:
        _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        return float(p)
    except ValueError:
        return np.nan


def merge_catalog_with_tau_reconstruction(
    catalog: pd.DataFrame,
    tau_df: pd.DataFrame,
) -> pd.DataFrame:
    """Join processed catalog with per-galaxy τ reconstruction table."""
    if NAME_COLUMN not in catalog.columns or NAME_COLUMN not in tau_df.columns:
        raise ValueError(f"Both frames need `{NAME_COLUMN}` for merge.")

    cat = catalog.copy()
    tau_cols = [c for c in tau_df.columns if c != NAME_COLUMN]
    overlap = [c for c in tau_cols if c in cat.columns and c != NAME_COLUMN]
    cat = cat.drop(columns=overlap, errors="ignore")
    merged = cat.merge(
        tau_df,
        on=NAME_COLUMN,
        how="inner",
        suffixes=("", "_tau"),
    )
    return merged


def classify_tau_dominance(
    df: pd.DataFrame,
    *,
    tau_dominated_threshold: float = DEFAULT_TAU_DOMINATED,
    extreme_tau_threshold: float = DEFAULT_EXTREME_TAU,
    high_tau_stellar_threshold: float = DEFAULT_HIGH_TAU_STELLAR,
    extreme_tau_stellar_threshold: float = DEFAULT_EXTREME_TAU_STELLAR,
    low_baryon_efficiency_threshold: float = DEFAULT_LOW_BARYON_EFF,
) -> pd.DataFrame:
    """Add τ-dominance classification labels."""
    out = df.copy()
    frac = pd.to_numeric(out.get("tau_mass_fraction"), errors="coerce")
    ratio = pd.to_numeric(out.get("tau_to_stellar_ratio"), errors="coerce")
    m_dyn = pd.to_numeric(out.get("M_dyn_half_msun"), errors="coerce")
    m_star = pd.to_numeric(out.get("stellar_mass_msun"), errors="coerce")

    out["tau_dominated"] = frac >= tau_dominated_threshold
    out["extreme_tau_dominated"] = frac >= extreme_tau_threshold
    out["high_tau_to_stellar"] = ratio >= high_tau_stellar_threshold
    out["extreme_tau_to_stellar"] = ratio >= extreme_tau_stellar_threshold

    baryon_eff = np.where(m_dyn > 0, m_star / m_dyn, np.nan)
    out["baryon_mass_fraction"] = baryon_eff
    out["low_baryon_efficiency"] = baryon_eff <= low_baryon_efficiency_threshold

    return out


def summarize_tau_dominance(
    df: pd.DataFrame,
    *,
    top_n: int = 20,
) -> pd.DataFrame:
    """Build summary table (metric rows + top galaxies by τ/stellar ratio)."""
    rows: list[dict[str, Any]] = []
    n = len(df)

    def add(metric: str, value: Any) -> None:
        rows.append({"record_type": "summary", "metric": metric, "value": value})

    add("total_galaxies", n)
    if "tau_dominated" in df.columns:
        add("tau_dominated_count", int(df["tau_dominated"].sum()))
        add("extreme_tau_dominated_count", int(df["extreme_tau_dominated"].sum()))
    if "tau_mass_fraction" in df.columns:
        add("median_tau_mass_fraction", float(df["tau_mass_fraction"].median()))
    if "tau_to_stellar_ratio" in df.columns:
        add("median_tau_to_stellar_ratio", float(df["tau_to_stellar_ratio"].median()))

    if "tau_to_stellar_ratio" in df.columns and NAME_COLUMN in df.columns:
        top = df.sort_values("tau_to_stellar_ratio", ascending=False).head(top_n)
        for rank, (_, row) in enumerate(top.iterrows(), start=1):
            rows.append(
                {
                    "record_type": "top_tau_to_stellar",
                    "metric": f"rank_{rank}",
                    "value": row["tau_to_stellar_ratio"],
                    NAME_COLUMN: row[NAME_COLUMN],
                    "tau_mass_fraction": row.get("tau_mass_fraction", np.nan),
                    "tau_to_stellar_ratio": row["tau_to_stellar_ratio"],
                }
            )

    return pd.DataFrame(rows)


def compare_tau_dominant_populations(df: pd.DataFrame) -> pd.DataFrame:
    """Mann–Whitney U: τ-dominated vs non-τ-dominated across structural variables."""
    if "tau_dominated" not in df.columns:
        return pd.DataFrame()

    dominated = df[df["tau_dominated"] == True]  # noqa: E712
    other = df[df["tau_dominated"] == False]  # noqa: E712
    rows: list[dict[str, Any]] = []

    for var in COMPARE_VARIABLES:
        if var not in df.columns:
            continue
        a = dominated[var]
        b = other[var]
        rows.append(
            {
                "variable": var,
                "n_tau_dominated": int(a.notna().sum()),
                "n_non_dominated": int(b.notna().sum()),
                "median_tau_dominated": float(a.median()) if a.notna().any() else np.nan,
                "median_non_dominated": float(b.median()) if b.notna().any() else np.nan,
                "mean_tau_dominated": float(a.mean()) if a.notna().any() else np.nan,
                "mean_non_dominated": float(b.mean()) if b.notna().any() else np.nan,
                "mannwhitney_p": _mannwhitney(a, b),
            }
        )

    return pd.DataFrame(rows)


def anomaly_linking(
    df: pd.DataFrame,
    *,
    residuals: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """
    Flag τ-dominated dwarfs in known anomaly categories.

    Categories: ultra-faint, diffuse, low metallicity, high dispersion,
    environment-sensitive (high τ sensitivity score when available).
    """
    work = classify_populations(df)
    if residuals is not None and not residuals.empty:
        work = merge_tau_sensitivity(work, residuals)
    elif "tau_sensitive_score" not in work.columns:
        work["tau_sensitive_score"] = np.nan

    if "host_distance_kpc" not in work.columns and "distance_kpc" in work.columns:
        dist_col = work["distance_kpc"]
        if isinstance(dist_col, pd.Series) and len(dist_col) == len(work):
            work = estimate_host_distance_proxy(work)
        else:
            work["host_distance_kpc"] = np.nan
    elif "host_distance_kpc" not in work.columns:
        work["host_distance_kpc"] = np.nan

    rh = pd.to_numeric(work.get("half_light_radius_pc"), errors="coerce")
    sigma = pd.to_numeric(work.get("velocity_dispersion_kms"), errors="coerce")
    score = pd.to_numeric(work.get("tau_sensitive_score"), errors="coerce")

    rh_med = rh.median(skipna=True)
    sigma_p75 = sigma.quantile(0.75)
    score_p75 = score.quantile(0.75) if score.notna().sum() >= 5 else np.inf

    dom = work[work.get("tau_dominated", False) == True].copy()  # noqa: E712
    if dom.empty:
        return pd.DataFrame()

    rows: list[dict[str, Any]] = []
    for _, row in dom.iterrows():
        flags = {
            "ultra_faint_tau_dominant": bool(
                pd.notna(row.get("luminosity_lsun"))
                and row["luminosity_lsun"] < ULTRA_FAINT_LUM_THRESHOLD
            ),
            "diffuse_tau_dominant": bool(
                np.isfinite(rh_med)
                and pd.notna(row.get("half_light_radius_pc"))
                and row["half_light_radius_pc"] >= rh_med
            ),
            "low_metallicity_tau_dominant": bool(
                pd.notna(row.get("metallicity_feh"))
                and row["metallicity_feh"] < LOW_METALLICITY_THRESHOLD
            ),
            "high_dispersion_tau_dominant": bool(
                np.isfinite(sigma_p75)
                and pd.notna(row.get("velocity_dispersion_kms"))
                and row["velocity_dispersion_kms"] > sigma_p75
            ),
            "environment_sensitive_tau_dominant": bool(
                pd.notna(row.get("tau_sensitive_score"))
                and row["tau_sensitive_score"] > score_p75
            ),
        }
        rows.append(
            {
                NAME_COLUMN: row[NAME_COLUMN],
                "tau_mass_fraction": row.get("tau_mass_fraction", np.nan),
                "tau_to_stellar_ratio": row.get("tau_to_stellar_ratio", np.nan),
                **flags,
                "n_anomaly_flags": sum(flags.values()),
            }
        )

    return pd.DataFrame(rows)


def _interpret_dominance(
    summary: pd.DataFrame,
    pop_tests: pd.DataFrame,
    anomalies: pd.DataFrame,
) -> str:
    parts: list[str] = [
        "τ-dominated dwarfs have most dynamical mass in the effective τ component "
        "(M_τ,eff / M_dyn ≳ 0.9), treating τ as a dark-matter-like distributed field "
        "at half-light — exploratory, not proof of TDF.",
    ]

    if not summary.empty:
        summ = summary[summary["record_type"] == "summary"]
        for metric in ("tau_dominated_count", "median_tau_mass_fraction"):
            row = summ[summ["metric"] == metric]
            if not row.empty:
                parts.append(f"{metric.replace('_', ' ')}: **{row.iloc[0]['value']}**.")

    if not pop_tests.empty:
        sig = pop_tests[pop_tests["mannwhitney_p"] < 0.05]
        if not sig.empty:
            vars_sig = ", ".join(sig["variable"].tolist())
            parts.append(
                f"τ-dominated vs other dwarfs differ significantly (p<0.05) in: {vars_sig}."
            )
        else:
            parts.append(
                "No structural variable shows p<0.05 separation between τ-dominated "
                "and non-dominated samples at this size."
            )

    if not anomalies.empty and "n_anomaly_flags" in anomalies.columns:
        for col in (
            "ultra_faint_tau_dominant",
            "diffuse_tau_dominant",
            "low_metallicity_tau_dominant",
            "high_dispersion_tau_dominant",
            "environment_sensitive_tau_dominant",
        ):
            if col in anomalies.columns:
                n = int(anomalies[col].sum())
                if n > 0:
                    parts.append(f"{col}: {n} τ-dominated galaxies.")

    return " ".join(parts)


def run_tau_dominance(
    catalog: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
    tau_df: pd.DataFrame | None = None,
    residuals: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Run τ-dominance classification, summaries, tests, and anomaly links."""
    td_cfg = config.get("tau_dominance", {})
    if not td_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "τ-dominance analysis disabled."}

    if tau_df is None:
        recon_path = td_cfg.get(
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

    merged = merge_catalog_with_tau_reconstruction(catalog, tau_df)
    if len(merged) < 3:
        return {
            "skipped": True,
            "interpretation": "Too few galaxies after merging catalog with τ reconstruction.",
        }

    classified = classify_tau_dominance(
        merged,
        tau_dominated_threshold=float(
            td_cfg.get("tau_dominated_threshold", DEFAULT_TAU_DOMINATED)
        ),
        extreme_tau_threshold=float(
            td_cfg.get("extreme_tau_threshold", DEFAULT_EXTREME_TAU)
        ),
        high_tau_stellar_threshold=float(
            td_cfg.get("high_tau_to_stellar_threshold", DEFAULT_HIGH_TAU_STELLAR)
        ),
        extreme_tau_stellar_threshold=float(
            td_cfg.get("extreme_tau_to_stellar_threshold", DEFAULT_EXTREME_TAU_STELLAR)
        ),
    )

    summary = summarize_tau_dominance(classified, top_n=int(td_cfg.get("top_n", 20)))
    pop_tests = compare_tau_dominant_populations(classified)
    anomalies = anomaly_linking(classified, residuals=residuals)

    summary_path = resolve_path(
        td_cfg.get("summary_table", "outputs/tables/tau_dominance_summary.csv")
    )
    pop_path = resolve_path(
        td_cfg.get(
            "population_tests_table",
            "outputs/tables/tau_dominant_population_tests.csv",
        )
    )
    anomaly_path = resolve_path(
        td_cfg.get(
            "anomaly_links_table",
            "outputs/tables/tau_dominant_anomaly_links.csv",
        )
    )
    for p in (summary_path, pop_path, anomaly_path):
        p.parent.mkdir(parents=True, exist_ok=True)

    summary.to_csv(summary_path, index=False)
    pop_tests.to_csv(pop_path, index=False)
    anomalies.to_csv(anomaly_path, index=False)

    interpretation = _interpret_dominance(summary, pop_tests, anomalies)

    return {
        "skipped": False,
        "classified": classified,
        "summary": summary,
        "population_tests": pop_tests,
        "anomalies": anomalies,
        "summary_path": summary_path,
        "population_tests_path": pop_path,
        "anomaly_path": anomaly_path,
        "interpretation": interpretation,
    }
