"""Conservative dwarf-galaxy filtering for LVDB mixed-population catalogs."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from tdf_dwarf.lvdb_validation import _mask_dynamical_usable
from tdf_dwarf.replication import classify_delta_aic, run_replication

NAME_COLUMN = "galaxy_name"

MIN_HALF_LIGHT_RADIUS_PC = 20.0
MIN_LUMINOSITY_LSUN = 1e3
MIN_STELLAR_MASS_MSUN = 1e3

NAME_EXCLUSION_PATTERNS = (
    "NGC",
    "Pal",
    "Terzan",
    "OmegaCen",
    "M54",
    "Cluster",
    "GC",
)

TYPE_EXCLUSION_TOKENS = (
    "globular_cluster",
    "star_cluster",
    "open_cluster",
    "nuclear_cluster",
)

LVDB_TABLE_GC_PREFIXES = ("gc_",)

TYPE_COLUMN_CANDIDATES = (
    "type",
    "object_type",
    "category",
    "object_category",
    "morphology",
    "table",
)

DWARF_ONLY_OUTCOME_STRONG = "strong dwarf-only replication"
DWARF_ONLY_OUTCOME_PARTIAL = "partial dwarf-only replication"
DWARF_ONLY_OUTCOME_FAIL = "dwarf-only replication failed"


def _numeric(series: pd.Series | None) -> pd.Series:
    if series is None:
        return pd.Series(dtype=float)
    return pd.to_numeric(series, errors="coerce")


def _name_series(df: pd.DataFrame) -> pd.Series:
    if NAME_COLUMN in df.columns:
        return df[NAME_COLUMN].astype(str)
    if "name" in df.columns:
        return df["name"].astype(str)
    return pd.Series([""] * len(df), index=df.index)


def _matches_name_pattern(names: pd.Series) -> pd.Series:
    upper = names.str.upper()
    mask = pd.Series(False, index=names.index)
    for pat in NAME_EXCLUSION_PATTERNS:
        mask |= upper.str.contains(pat.upper(), regex=False, na=False)
    return mask


def _type_text_columns(df: pd.DataFrame) -> list[str]:
    cols: list[str] = []
    for col in TYPE_COLUMN_CANDIDATES:
        if col in df.columns:
            cols.append(col)
    return cols


def _object_type_excluded(df: pd.DataFrame) -> pd.Series:
    mask = pd.Series(False, index=df.index)
    for col in _type_text_columns(df):
        text = df[col].astype(str).str.lower().str.replace(r"[\s-]+", "_", regex=True)
        for token in TYPE_EXCLUSION_TOKENS:
            mask |= text.str.contains(token, regex=False, na=False)
        if col == "table":
            for prefix in LVDB_TABLE_GC_PREFIXES:
                mask |= text.str.startswith(prefix, na=False)
    if "confirmed_star_cluster" in df.columns:
        sc = pd.to_numeric(df["confirmed_star_cluster"], errors="coerce")
        mask |= sc.fillna(0) >= 1
    return mask


def _assign_exclusion_reasons(df: pd.DataFrame) -> pd.DataFrame:
    """Annotate each row with exclusion_reason (pipe-separated) or empty if kept."""
    out = df.copy()
    names = _name_series(out)
    rh = _numeric(out.get("half_light_radius_pc"))
    lum = _numeric(out.get("luminosity_lsun"))
    mass = _numeric(out.get("stellar_mass_msun"))
    sigma = _numeric(out.get("velocity_dispersion_kms"))

    reasons: list[list[str]] = [[] for _ in range(len(out))]

    def _flag(idx: int, reason: str) -> None:
        if reason not in reasons[idx]:
            reasons[idx].append(reason)

    name_hit = _matches_name_pattern(names)
    type_hit = _object_type_excluded(out)

    for i in range(len(out)):
        if bool(name_hit.iloc[i]):
            _flag(i, "name_cluster_like")
        if bool(type_hit.iloc[i]):
            _flag(i, "object_type_cluster")
        if pd.notna(rh.iloc[i]) and rh.iloc[i] < MIN_HALF_LIGHT_RADIUS_PC:
            _flag(i, "half_light_radius_below_20pc")
        if pd.notna(lum.iloc[i]) and lum.iloc[i] < MIN_LUMINOSITY_LSUN:
            _flag(i, "luminosity_below_1e3")
        if pd.notna(mass.iloc[i]) and mass.iloc[i] < MIN_STELLAR_MASS_MSUN:
            _flag(i, "stellar_mass_below_1e3")
        if pd.notna(sigma.iloc[i]) and sigma.iloc[i] <= 0:
            _flag(i, "velocity_dispersion_nonpositive")

    keep_rh = rh >= MIN_HALF_LIGHT_RADIUS_PC
    keep_lum = lum >= MIN_LUMINOSITY_LSUN
    keep_mass = mass >= MIN_STELLAR_MASS_MSUN
    keep_sigma = sigma > 0
    keep_thresholds = keep_rh & keep_lum & keep_mass & keep_sigma

    exclusion_str = ["|".join(r) if r else "" for r in reasons]
    out["exclusion_reason"] = exclusion_str
    out["is_dwarf_candidate"] = (out["exclusion_reason"] == "") & keep_thresholds
    return out


def filter_lvdb_dwarfs(df: pd.DataFrame) -> pd.DataFrame:
    """
    Apply conservative dwarf-galaxy filters to an ingested LVDB dataframe.

    Adds ``is_dwarf_candidate`` and ``exclusion_reason``. Returns the full
    annotated frame (use ``df[df['is_dwarf_candidate']]`` for the subset).
    """
    return _assign_exclusion_reasons(df)


def build_filter_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Build summary table with totals and per-reason exclusion counts."""
    if "is_dwarf_candidate" not in df.columns:
        df = filter_lvdb_dwarfs(df)

    total = len(df)
    n_dwarf = int(df["is_dwarf_candidate"].sum())
    n_removed = total - n_dwarf
    n_dyn_all = int(_mask_dynamical_usable(df).sum())
    n_dyn_dwarf = int(_mask_dynamical_usable(df[df["is_dwarf_candidate"]]).sum())

    rows: list[dict[str, Any]] = [
        {"metric": "total_original_rows", "value": "", "count": total},
        {"metric": "rows_removed", "value": "", "count": n_removed},
        {"metric": "final_dwarf_rows", "value": "", "count": n_dwarf},
        {
            "metric": "dynamical_compactness_usable_all",
            "value": "",
            "count": n_dyn_all,
        },
        {
            "metric": "dynamical_compactness_usable_dwarf_only",
            "value": "",
            "count": n_dyn_dwarf,
        },
    ]

    reason_counts: dict[str, int] = {}
    for raw in df.loc[~df["is_dwarf_candidate"], "exclusion_reason"].astype(str):
        if not raw:
            continue
        for part in raw.split("|"):
            part = part.strip()
            if part:
                reason_counts[part] = reason_counts.get(part, 0) + 1

    for reason, count in sorted(reason_counts.items(), key=lambda x: (-x[1], x[0])):
        rows.append({"metric": "exclusion_reason", "value": reason, "count": count})

    return pd.DataFrame(rows)


def dwarf_only_replication_verdict(
    delta_aic: float,
    *,
    strong_threshold: float = -10.0,
) -> str:
    """Map ΔAIC to dwarf-only replication status string."""
    status = classify_delta_aic(delta_aic, strong_threshold=strong_threshold)
    if status == "strong":
        return DWARF_ONLY_OUTCOME_STRONG
    if status == "partial":
        return DWARF_ONLY_OUTCOME_PARTIAL
    return DWARF_ONLY_OUTCOME_FAIL


def run_lvdb_dwarf_filter(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Filter LVDB to dwarf candidates and write summary CSV."""
    annotated = filter_lvdb_dwarfs(df)
    summary = build_filter_summary(annotated)
    filt_cfg = config.get("filters", {})
    out_path = resolve_path(
        filt_cfg.get(
            "filter_summary_table",
            "outputs/tables/lvdb_dwarf_filter_summary.csv",
        )
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out_path, index=False)

    dwarf_df = annotated.loc[annotated["is_dwarf_candidate"]].copy()
    return {
        "annotated": annotated,
        "dwarf_subset": dwarf_df,
        "summary": summary,
        "filter_summary_path": out_path,
        "n_original": len(annotated),
        "n_dwarf": len(dwarf_df),
        "n_removed": len(annotated) - len(dwarf_df),
        "n_dynamical_usable_dwarf": int(_mask_dynamical_usable(dwarf_df).sum()),
        "n_dynamical_usable_all": int(_mask_dynamical_usable(annotated).sum()),
    }


def run_dwarf_only_replication(
    baseline_result: dict[str, Any],
    config: dict[str, Any],
    *,
    resolve_path: Any,
    unfiltered_baseline_path: Path | None = None,
) -> dict[str, Any]:
    """Replication on dwarf-only subset with dwarf-specific verdict labels."""
    rep_cfg = config.get("replication", {})
    dwarf_only_table = rep_cfg.get(
        "dwarf_only_output_table",
        "outputs/tables/lvdb_dwarf_only_replication_summary.csv",
    )
    dwarf_out = resolve_path(dwarf_only_table)
    mod_cfg = {
        **config,
        "replication": {**rep_cfg, "output_table": dwarf_only_table},
    }
    result = run_replication(baseline_result, mod_cfg, resolve_path=resolve_path)

    summary = result.get("summary", pd.DataFrame()).copy()
    verdict = DWARF_ONLY_OUTCOME_FAIL
    if not summary.empty:
        primary = summary[summary.get("is_primary", False) == True]  # noqa: E712
        if not primary.empty:
            daic = float(primary.iloc[0]["lvdb_delta_aic"])
            verdict = dwarf_only_replication_verdict(
                daic,
                strong_threshold=float(rep_cfg.get("strong_threshold", -10.0)),
            )
            summary["dwarf_only_verdict"] = ""
            summary.loc[primary.index, "dwarf_only_verdict"] = verdict

        unfiltered_daic = np.nan
        if unfiltered_baseline_path and unfiltered_baseline_path.exists():
            unf = pd.read_csv(unfiltered_baseline_path)
            fam = str(rep_cfg.get("primary_family", "dynamical_compactness"))
            proxy = str(rep_cfg.get("primary_proxy", "log_Q_tau_dyn"))
            if not proxy.startswith("log_"):
                proxy = f"log_{proxy}"
            mid = f"baseline_plus_{proxy}"
            hit = unf[(unf["family"] == fam) & (unf["model_id"] == mid)]
            if not hit.empty:
                unfiltered_daic = float(hit.iloc[0]["delta_aic"])

        summary["unfiltered_lvdb_delta_aic"] = np.nan
        summary["delta_aic_dwarf_minus_unfiltered"] = np.nan
        if not primary.empty and np.isfinite(unfiltered_daic):
            dwarf_daic = float(primary.iloc[0]["lvdb_delta_aic"])
            summary.loc[primary.index, "unfiltered_lvdb_delta_aic"] = unfiltered_daic
            summary.loc[primary.index, "delta_aic_dwarf_minus_unfiltered"] = (
                dwarf_daic - unfiltered_daic
            )

    dwarf_out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(dwarf_out, index=False)

    result["dwarf_only_summary"] = summary
    result["dwarf_only_output_path"] = dwarf_out
    result["dwarf_only_verdict"] = verdict
    return result
