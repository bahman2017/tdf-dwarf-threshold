"""Population separation for τ-sensitive dwarf galaxies."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

NAME_COLUMN = "galaxy_name"
ULTRA_FAINT_LUM_THRESHOLD = 1e5
LOW_METALLICITY_THRESHOLD = -2.0

MW_LIKE_KEYWORDS = (
    "leo",
    "draco",
    "ursa",
    "segue",
    "bootes",
    "hercules",
    "canes",
    "sextans",
    "sculptor",
    "fornax",
    "carina",
    "tucana",
    "phoenix",
    "wlm",
)

BINARY_POPULATION_LABELS = [
    "is_ultra_faint",
    "is_classical_dwarf",
    "is_low_metallicity",
    "is_high_metallicity",
    "is_compact",
    "is_diffuse",
    "is_high_dispersion",
    "is_low_dispersion",
]


def _normalize_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(name).strip().lstrip("*").lower())


def assign_host_group(galaxy_name: str) -> str:
    """Heuristic host association from galaxy name."""
    n = _normalize_name(galaxy_name)
    if "andromeda" in n or "m31" in n or "m32" in n or "m33" in n:
        return "M31_group"
    if any(kw in n for kw in MW_LIKE_KEYWORDS):
        return "Local_Group_other_or_MW_like"
    return "Unknown"


def classify_populations(df: pd.DataFrame) -> pd.DataFrame:
    """Add binary population labels and host_group to catalog dataframe."""
    out = df.copy()
    if NAME_COLUMN not in out.columns:
        raise ValueError(f"Missing column: {NAME_COLUMN}")

    lum = pd.to_numeric(out.get("luminosity_lsun"), errors="coerce")
    feh = pd.to_numeric(out.get("metallicity_feh"), errors="coerce")
    rh = pd.to_numeric(out.get("half_light_radius_pc"), errors="coerce")
    sigma = pd.to_numeric(out.get("velocity_dispersion_kms"), errors="coerce")

    out["is_ultra_faint"] = lum < ULTRA_FAINT_LUM_THRESHOLD
    out["is_classical_dwarf"] = lum >= ULTRA_FAINT_LUM_THRESHOLD
    out["is_low_metallicity"] = feh < LOW_METALLICITY_THRESHOLD
    out["is_high_metallicity"] = feh >= LOW_METALLICITY_THRESHOLD

    rh_median = rh.median(skipna=True)
    if np.isfinite(rh_median):
        out["is_compact"] = rh < rh_median
        out["is_diffuse"] = rh >= rh_median
    else:
        out["is_compact"] = False
        out["is_diffuse"] = False

    sigma_p25 = sigma.quantile(0.25)
    sigma_p75 = sigma.quantile(0.75)
    if np.isfinite(sigma_p25) and np.isfinite(sigma_p75):
        out["is_low_dispersion"] = sigma < sigma_p25
        out["is_high_dispersion"] = sigma > sigma_p75
    else:
        out["is_low_dispersion"] = False
        out["is_high_dispersion"] = False

    out["host_group"] = out[NAME_COLUMN].astype(str).map(assign_host_group)
    return out


def merge_tau_sensitivity(
    catalog: pd.DataFrame,
    residuals: pd.DataFrame,
) -> pd.DataFrame:
    """Aggregate per-galaxy τ residual metrics."""
    if residuals.empty or NAME_COLUMN not in residuals.columns:
        classified = classify_populations(catalog)
        classified["mean_residual_improvement"] = np.nan
        classified["max_residual_improvement"] = np.nan
        classified["helped_count"] = 0
        classified["hurt_count"] = 0
        classified["tau_sensitive_score"] = np.nan
        return classified

    agg = residuals.groupby(NAME_COLUMN).agg(
        mean_residual_improvement=("residual_improvement", "mean"),
        max_residual_improvement=("residual_improvement", "max"),
        helped_count=("residual_improvement", lambda s: int((s > 0).sum())),
        hurt_count=("residual_improvement", lambda s: int((s < 0).sum())),
    )
    agg["tau_sensitive_score"] = (
        agg["mean_residual_improvement"]
        + 0.5 * agg["helped_count"]
        - 0.5 * agg["hurt_count"]
    )

    classified = classify_populations(catalog)
    merged = classified.merge(agg, left_on=NAME_COLUMN, right_index=True, how="left")
    merged["helped_count"] = merged["helped_count"].fillna(0).astype(int)
    merged["hurt_count"] = merged["hurt_count"].fillna(0).astype(int)
    return merged


def _mannwhitney_safe(a: pd.Series, b: pd.Series) -> float:
    a = a.dropna()
    b = b.dropna()
    if len(a) < 2 or len(b) < 2:
        return np.nan
    try:
        _, pval = stats.mannwhitneyu(a, b, alternative="two-sided")
        return float(pval)
    except ValueError:
        return np.nan


def compare_populations(merged: pd.DataFrame) -> pd.DataFrame:
    """Compare tau_sensitive_score across binary population groups."""
    rows: list[dict[str, Any]] = []
    score = merged.get("tau_sensitive_score", pd.Series(dtype=float))

    for label in BINARY_POPULATION_LABELS:
        if label not in merged.columns:
            continue
        in_group = merged[merged[label] == True]  # noqa: E712
        out_group = merged[merged[label] == False]  # noqa: E712
        rows.append(
            {
                "population_label": label,
                "group": "in_group",
                "n_galaxies": len(in_group),
                "mean_tau_sensitive_score": in_group["tau_sensitive_score"].mean(),
                "median_tau_sensitive_score": in_group["tau_sensitive_score"].median(),
                "mannwhitney_p_vs_opposite": _mannwhitney_safe(
                    in_group["tau_sensitive_score"],
                    out_group["tau_sensitive_score"],
                ),
            }
        )
        rows.append(
            {
                "population_label": label,
                "group": "out_group",
                "n_galaxies": len(out_group),
                "mean_tau_sensitive_score": out_group["tau_sensitive_score"].mean(),
                "median_tau_sensitive_score": out_group["tau_sensitive_score"].median(),
                "mannwhitney_p_vs_opposite": np.nan,
            }
        )

    if "host_group" in merged.columns:
        for host in merged["host_group"].dropna().unique():
            in_group = merged[merged["host_group"] == host]
            out_group = merged[merged["host_group"] != host]
            rows.append(
                {
                    "population_label": f"host_group={host}",
                    "group": "in_group",
                    "n_galaxies": len(in_group),
                    "mean_tau_sensitive_score": in_group["tau_sensitive_score"].mean(),
                    "median_tau_sensitive_score": in_group["tau_sensitive_score"].median(),
                    "mannwhitney_p_vs_opposite": _mannwhitney_safe(
                        in_group["tau_sensitive_score"],
                        out_group["tau_sensitive_score"],
                    ),
                }
            )

    return pd.DataFrame(rows)


def top_population_summary(merged: pd.DataFrame, top_n: int = 20) -> pd.DataFrame:
    """Top τ-helped galaxies with population labels and key observables."""
    cols = [
        NAME_COLUMN,
        "tau_sensitive_score",
        "mean_residual_improvement",
        "helped_count",
        "hurt_count",
        "host_group",
        "is_ultra_faint",
        "is_classical_dwarf",
        "is_low_metallicity",
        "is_high_metallicity",
        "is_compact",
        "is_diffuse",
        "is_high_dispersion",
        "is_low_dispersion",
        "luminosity_lsun",
        "metallicity_feh",
        "half_light_radius_pc",
        "velocity_dispersion_kms",
    ]
    available = [c for c in cols if c in merged.columns]
    ranked = merged.sort_values("tau_sensitive_score", ascending=False, na_position="last")
    return ranked[available].head(top_n).reset_index(drop=True)


def _separation_interpretation(comparison: pd.DataFrame) -> str:
    """Short narrative on whether τ sensitivity separates populations."""
    if comparison.empty:
        return "No population comparison results available."

    in_rows = comparison[comparison["group"] == "in_group"].copy()
    sig = in_rows[in_rows["mannwhitney_p_vs_opposite"] < 0.05]
    if sig.empty:
        return (
            "No population label shows a statistically significant (p < 0.05) "
            "difference in τ-sensitive score at this sample size. τ help does not "
            "clearly cluster into ultra-faint, metallicity, compactness, dispersion, "
            "or host-group bins under these heuristics."
        )

    labels = ", ".join(sig["population_label"].head(5).tolist())
    return (
        f"Significant separation (Mann–Whitney p < 0.05) appears for: {labels}. "
        "Inspect top τ-helped galaxies in the summary table for whether gains "
        "concentrate in ultra-faint, low-metallicity, compact, or host-specific systems."
    )


def run_population_analysis(
    catalog: pd.DataFrame,
    residuals: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Run full population separation workflow."""
    pop_cfg = config.get("population_analysis", {})
    merged = merge_tau_sensitivity(catalog, residuals)
    comparison = compare_populations(merged)
    top_summary = top_population_summary(merged, top_n=int(pop_cfg.get("top_n", 20)))

    comp_path = resolve_path(
        pop_cfg.get(
            "comparison_table",
            "outputs/tables/population_tau_sensitivity.csv",
        )
    )
    summary_path = resolve_path(
        pop_cfg.get(
            "summary_table",
            "outputs/tables/tau_sensitive_population_summary.csv",
        )
    )
    comp_path.parent.mkdir(parents=True, exist_ok=True)
    comparison.to_csv(comp_path, index=False)
    top_summary.to_csv(summary_path, index=False)

    return {
        "merged": merged,
        "comparison": comparison,
        "top_summary": top_summary,
        "comparison_path": comp_path,
        "summary_path": summary_path,
        "interpretation": _separation_interpretation(comparison),
    }


def load_inputs(
    processed_path: str | Path,
    residuals_path: str | Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load processed catalog and per-galaxy residuals from disk."""
    catalog = pd.read_csv(processed_path)
    residuals = pd.read_csv(residuals_path)
    return catalog, residuals
