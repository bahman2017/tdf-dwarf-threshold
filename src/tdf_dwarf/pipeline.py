"""End-to-end reproducible analysis pipeline."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

logger = logging.getLogger(__name__)

import numpy as np
import pandas as pd
import yaml

from tdf_dwarf.analysis import (
    build_model_summary,
    compare_visibility_groups,
    compute_correlations,
    run_logistic_regression,
    save_model_summary,
)
from tdf_dwarf.data_loader import load_catalog as load_csv_catalog
from tdf_dwarf.ingestion import load_catalog as ingest_catalog
from tdf_dwarf.baselines import run_baseline_comparison
from tdf_dwarf.environment import run_environment_analysis
from tdf_dwarf.orbits import run_orbit_analysis
from tdf_dwarf.lvdb_filters import run_dwarf_only_replication, run_lvdb_dwarf_filter
from tdf_dwarf.replication import OUTCOME_FAIL, try_load_lvdb_catalog
from tdf_dwarf.replication import run_replication
from tdf_dwarf.robustness import run_orbit_robustness
from tdf_dwarf.null_tests import run_null_tests
from tdf_dwarf.mass_discrepancy import run_mass_discrepancy_analysis
from tdf_dwarf.thresholds import run_threshold_analysis
from tdf_dwarf.tau_reconstruction import run_tau_reconstruction
from tdf_dwarf.tau_dominance import run_tau_dominance
from tdf_dwarf.anomaly_prediction import run_anomaly_prediction
from tdf_dwarf.diversity import run_diversity_analysis
from tdf_dwarf.nonkinematic_validation import run_nonkinematic_validation
from tdf_dwarf.plotting import (
    generate_all_plots,
    generate_baseline_plots,
    generate_environment_plots,
    generate_orbit_plots,
    generate_population_plots,
    generate_lvdb_dwarf_plots,
    generate_replication_plots,
    generate_residual_plots,
    generate_structural_plots,
    generate_null_plots,
    generate_mass_discrepancy_plots,
    generate_threshold_plots,
    generate_tau_reconstruction_plots,
    generate_tau_dominance_plots,
    generate_anomaly_prediction_plots,
    generate_diversity_plots,
    generate_nonkinematic_plots,
)
from tdf_dwarf.populations import run_population_analysis
from tdf_dwarf.residuals import run_residual_analysis
from tdf_dwarf.preprocessing import clean_catalog
from tdf_dwarf.structural_analysis import add_log_columns, run_structural_analysis
from tdf_dwarf.tau_proxy import add_tau_proxies


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML pipeline configuration."""
    with open(config_path, encoding="utf-8") as f:
        return yaml.safe_load(f)


def _load_raw_catalog(cfg: dict[str, Any], path: Path) -> pd.DataFrame:
    """Load catalog via ingestion layer or legacy CSV loader."""
    if cfg.get("ingestion", {}).get("enabled", False):
        return ingest_catalog(path, cfg)
    return load_csv_catalog(path)


def _should_run_structural_analysis(cfg: dict[str, Any]) -> bool:
    sa = cfg.get("structural_analysis", {})
    if sa.get("enabled") is False:
        return False
    if sa.get("enabled") is True:
        return True
    return cfg.get("data", {}).get("mode") == "real"


def _should_run_baseline_comparison(cfg: dict[str, Any]) -> bool:
    bl = cfg.get("baseline_comparison", {})
    if bl.get("enabled") is False:
        return False
    if bl.get("enabled") is True:
        return True
    return _should_run_structural_analysis(cfg)


def _should_run_residual_analysis(cfg: dict[str, Any]) -> bool:
    ra = cfg.get("residual_analysis", {})
    if ra.get("enabled") is False:
        return False
    if ra.get("enabled") is True:
        return True
    return _should_run_baseline_comparison(cfg)


def _should_run_population_analysis(cfg: dict[str, Any]) -> bool:
    pa = cfg.get("population_analysis", {})
    if pa.get("enabled") is False:
        return False
    if pa.get("enabled") is True:
        return True
    return _should_run_residual_analysis(cfg)


def _should_run_environment_analysis(cfg: dict[str, Any]) -> bool:
    ea = cfg.get("environment_analysis", {})
    if ea.get("enabled") is True:
        return True
    return _should_run_population_analysis(cfg)


def _should_run_orbit_analysis(cfg: dict[str, Any]) -> bool:
    oa = cfg.get("orbit_analysis", {})
    if oa.get("enabled") is True:
        return True
    return _should_run_environment_analysis(cfg)


def _should_run_orbit_robustness(cfg: dict[str, Any]) -> bool:
    rob = cfg.get("orbit_robustness", {})
    if rob.get("enabled") is False:
        return False
    return _should_run_orbit_analysis(cfg)


def _should_run_replication(cfg: dict[str, Any]) -> bool:
    return bool(cfg.get("replication", {}).get("enabled", False))


def _should_run_null_tests(cfg: dict[str, Any]) -> bool:
    nt = cfg.get("null_tests", {})
    if nt.get("enabled") is False:
        return False
    if nt.get("enabled") is True:
        return _should_run_baseline_comparison(cfg)
    return False


def _should_run_mass_discrepancy(cfg: dict[str, Any]) -> bool:
    md = cfg.get("mass_discrepancy", {})
    if md.get("enabled") is False:
        return False
    if md.get("enabled") is True:
        return _should_run_baseline_comparison(cfg)
    return False


def _should_run_threshold_analysis(cfg: dict[str, Any]) -> bool:
    th = cfg.get("threshold_analysis", {})
    if th.get("enabled") is False:
        return False
    if th.get("enabled") is True:
        return _should_run_baseline_comparison(cfg)
    return False


def _should_run_tau_reconstruction(cfg: dict[str, Any]) -> bool:
    tr = cfg.get("tau_reconstruction", {})
    if tr.get("enabled") is False:
        return False
    if tr.get("enabled") is True:
        return _should_run_baseline_comparison(cfg)
    return False


def _should_run_tau_dominance(cfg: dict[str, Any]) -> bool:
    td = cfg.get("tau_dominance", {})
    if td.get("enabled") is False:
        return False
    return bool(td.get("enabled"))


def _should_run_anomaly_prediction(cfg: dict[str, Any]) -> bool:
    ap = cfg.get("anomaly_prediction", {})
    if ap.get("enabled") is False:
        return False
    return bool(ap.get("enabled"))


def _should_run_diversity_analysis(cfg: dict[str, Any]) -> bool:
    da = cfg.get("diversity_analysis", {})
    if da.get("enabled") is False:
        return False
    return bool(da.get("enabled"))


def _should_run_nonkinematic_validation(cfg: dict[str, Any]) -> bool:
    nk = cfg.get("nonkinematic_validation", {})
    if nk.get("enabled") is False:
        return False
    return bool(nk.get("enabled"))


def _should_apply_dwarf_filter(cfg: dict[str, Any]) -> bool:
    return bool(cfg.get("filters", {}).get("dwarf_only", False))


def _write_lvdb_dwarf_only_report_section(
    lvdb_filter: dict[str, Any],
    replication: dict[str, Any] | None,
) -> list[str]:
    lines = [
        "## LVDB dwarf-only validation",
        "",
        "LVDB `comb_all.csv` mixes dwarf galaxies with globular clusters, "
        "ultra-compact systems, and other star-cluster-like entries. Mixed-population "
        "catalogs can inflate or distort τ fits if compact high-σ objects dominate "
        "the dynamical-compactness baseline.",
        "",
        "A **conservative dwarf-only filter** removes cluster-like names/types, "
        "LVDB `gc_*` table entries, and systems below minimum size/mass/σ thresholds. "
        "Replication is re-evaluated on the filtered subset only (no τ re-tuning).",
        "",
    ]

    lines.extend(
        [
            "### Filtering summary",
            "",
            f"- Original ingested rows: **{lvdb_filter.get('n_original', 0)}**",
            f"- Rows removed: **{lvdb_filter.get('n_removed', 0)}**",
            f"- Dwarf candidates retained: **{lvdb_filter.get('n_dwarf', 0)}**",
            f"- Dynamical-compactness usable (all): **{lvdb_filter.get('n_dynamical_usable_all', 0)}**",
            f"- Dynamical-compactness usable (dwarf-only): **{lvdb_filter.get('n_dynamical_usable_dwarf', 0)}**",
            "",
            f"- Filter table: `{lvdb_filter.get('filter_summary_path', '')}`",
            "",
        ]
    )

    summary_df = lvdb_filter.get("summary", pd.DataFrame())
    excl = summary_df[summary_df["metric"] == "exclusion_reason"] if not summary_df.empty else pd.DataFrame()
    if not excl.empty:
        lines.append("### Exclusion reason counts")
        lines.append("")
        lines.append("| Reason | Count |")
        lines.append("|--------|------:|")
        for _, row in excl.iterrows():
            lines.append(f"| {row['value']} | {int(row['count'])} |")
        lines.append("")

    if replication is None:
        lines.append("_Dwarf-only replication not run._")
        return lines

    verdict = replication.get("dwarf_only_verdict", "dwarf-only replication failed")
    lines.append(f"**Dwarf-only replication verdict:** {verdict}")
    lines.append("")

    dsum = replication.get("dwarf_only_summary", replication.get("summary", pd.DataFrame()))
    if not dsum.empty:
        primary = dsum[dsum.get("is_primary", False) == True]  # noqa: E712
        if not primary.empty:
            row = primary.iloc[0]
            lines.extend(
                [
                    "| Dataset | ΔAIC (τ dyn.) | n |",
                    "|---------|---------------|---|",
                    f"| McConnachie (reference) | {row['reference_delta_aic']:.2f} | "
                    f"{row.get('reference_n', '—')} |",
                    f"| LVDB dwarf-only | {row['lvdb_delta_aic']:.2f} | "
                    f"{row.get('lvdb_n', '—')} |",
                ]
            )
            unf = row.get("unfiltered_lvdb_delta_aic", np.nan)
            if pd.notna(unf):
                lines.append("")
                lines.append(
                    f"- Unfiltered LVDB ΔAIC (same model): **{unf:.2f}**"
                )
                lines.append(
                    f"- Dwarf-only minus unfiltered ΔAIC: **{row.get('delta_aic_dwarf_minus_unfiltered', np.nan):.2f}**"
                )

    surv = "survives" if "strong" in str(verdict) or "partial" in str(verdict) else "does not survive"
    lines.append("")
    lines.append(
        f"The τ dynamical-compactness signal **{surv}** conservative dwarf-only filtering "
        f"({verdict})."
    )
    lines.extend(
        [
            "",
            f"- `{replication.get('dwarf_only_output_path', '')}`",
            "",
        ]
    )
    return lines


def _write_replication_report_section(replication: dict[str, Any]) -> list[str]:
    lines = [
        "## Independent replication",
        "",
        "McConnachie (Nearby Galaxies) is the **discovery** dataset used to define "
        "τ-proxy weights, baseline families, and model comparison criteria. The "
        "**Local Volume Database (LVDB; Pace 2025)** is an independent catalog for "
        "replication only: τ proxies and thresholds are **not** re-tuned on LVDB.",
        "",
    ]

    if replication.get("skipped", True):
        lines.append(replication.get("interpretation", "_Replication skipped._"))
        lines.append("")
        lines.append(
            "Populate `data/raw/lvdb_catalog.csv` from `data/raw/lvdb_catalog_template.csv` "
            "and run `python scripts/run_pipeline.py --config configs/lvdb_catalog.yaml`."
        )
        return lines

    lines.append(replication.get("interpretation", ""))
    lines.append("")
    lines.append("### Replication criteria (primary)")
    lines.append("")
    lines.append("| LVDB ΔAIC (τ dyn. compactness) | Verdict |")
    lines.append("|-------------------------------|---------|")
    lines.append("| < −10 | **pass** (strong replication) |")
    lines.append("| −10 to 0 | **partial** replication |")
    lines.append("| ≥ 0 | **fail** (no replication) |")
    lines.append("")
    lines.append(
        f"Overall outcome: **{replication.get('replication_outcome', OUTCOME_FAIL)}**"
    )

    summary = replication.get("summary", pd.DataFrame())
    if not summary.empty:
        primary = summary[summary.get("is_primary", False) == True]  # noqa: E712
        if not primary.empty:
            row = primary.iloc[0]
            lines.extend(
                [
                    "",
                    "| Dataset | ΔAIC | Status | n |",
                    "|---------|------|--------|---|",
                    f"| McConnachie | {row['reference_delta_aic']:.2f} | "
                    f"{row['reference_status']} | {row.get('reference_n', '—')} |",
                    f"| LVDB | {row['lvdb_delta_aic']:.2f} | "
                    f"{row['lvdb_status']} | {row.get('lvdb_n', '—')} |",
                ]
            )

    lines.extend(
        [
            "",
            "### Replication outputs",
            "",
            f"- `{replication.get('output_path', '')}`",
            f"- Reference metrics: `{replication.get('reference_path', '')}`",
            "",
        ]
    )
    return lines


def _write_orbit_report_section(orbit: dict[str, Any]) -> list[str]:
    lines = [
        "## Gaia/orbital-environment τ analysis",
        "",
        "Tests whether τ sensitivity for **Milky Way satellites** correlates with "
        "orbital history (pericenter, eccentricity, orbital tidal proxy) when an "
        "optional Gaia/LVDB orbit table is supplied. M31 and Unknown systems remain "
        "on the crude distance-based approximation from the environment step.",
        "",
    ]

    if orbit.get("skipped", True):
        lines.append(orbit.get("interpretation", "_Orbit step skipped._"))
        lines.append("")
        lines.append(
            "Place orbit parameters in `data/raw/mw_satellite_orbits.csv` "
            "(see column schema in `docs/data_sources.md` or module docstring) "
            "to enable this analysis."
        )
        return lines

    lines.append(orbit.get("interpretation", ""))
    lines.append("")
    lines.append(f"- MW satellites with orbit matches: **{orbit.get('n_orbit_galaxies', 0)}**")

    correlations = orbit.get("correlations", pd.DataFrame())
    if not correlations.empty:
        lines.extend(["", "### Orbital correlations", ""])
        lines.append("| Variable | Pearson r | p | n |")
        lines.append("|----------|-----------|---|---|")
        for _, row in correlations.iterrows():
            lines.append(
                f"| {row['variable']} | {row['pearson_r']:.3f} | {row['pearson_p']:.3g} | {int(row['n'])} |"
            )

    models = orbit.get("models", pd.DataFrame())
    if not models.empty:
        lines.extend(["", "### Orbital model comparison (MW + orbits)", ""])
        lines.append("| Family | Model | R² | AIC | ΔAIC vs baseline |")
        lines.append("|--------|-------|-----|-----|------------------|")
        for _, row in models.iterrows():
            lines.append(
                f"| {row['family']} | {row['model_type']} | {row['r2']:.3f} | "
                f"{row['aic']:.1f} | {row['delta_aic_vs_baseline']:.1f} |"
            )

    lines.extend(
        [
            "",
            "This step is **necessary before any serious environment claim** involving "
            "tidal influence on MW dwarfs; without validated orbits, only exploratory "
            "distance proxies apply.",
            "",
            "### Orbital outputs",
            "",
            f"- `{orbit.get('correlation_path', '')}`",
            f"- `{orbit.get('model_path', '')}`",
            "",
        ]
    )

    robustness = orbit.get("robustness")
    if robustness and not robustness.get("skipped", True):
        lines.extend(
            [
                "### Orbit robustness checks",
                "",
                robustness.get("interpretation", ""),
                "",
                "Leave-one-out refits test whether τ+orbital improvements survive "
                "when each MW satellite is omitted. Bootstrap resampling ("
                f"{robustness.get('n_bootstrap', '?')} draws) estimates the "
                "distribution of ΔAIC(τ+orbit − τ-only). Outlier sensitivity "
                "drops the highest-|residual| systems under the orbital model.",
                "",
                "| Check | Interpretation |",
                "|-------|----------------|",
                "| Leave-one-out | If τ+orbit beats τ-only in most exclusions, "
                "gains are not driven by a single galaxy. |",
                "| Bootstrap median ΔAIC | Negative median implies orbit terms "
                "help on typical resampled subsets. |",
                "| Top-leverage drop | Large swing when excluding one name "
                "suggests a single outlier drives the effect. |",
                "",
                f"- `{robustness.get('loo_path', '')}`",
                f"- `{robustness.get('bootstrap_path', '')}`",
                f"- `{robustness.get('outlier_path', '')}`",
                "",
            ]
        )
        loo = robustness.get("loo", pd.DataFrame())
        if not loo.empty:
            lines.append(
                f"- LOO rows: **{len(loo)}** "
                f"({loo['family'].nunique()} families × satellites)"
            )
        boot = robustness.get("bootstrap", pd.DataFrame())
        if not boot.empty and "delta_aic_orbit_vs_tau" in boot.columns:
            med = boot.groupby("family")["delta_aic_orbit_vs_tau"].median()
            for fam, val in med.items():
                lines.append(f"- Bootstrap median ΔAIC (orbit−τ), {fam}: **{val:.2f}**")

    return lines


def _write_environment_report_section(environment: dict[str, Any]) -> list[str]:
    lines = [
        "## Environment-aware τ analysis",
        "",
        "Relates τ sensitivity to host environment using distance proxies and a "
        "tidal term σ² / (R_half × D_host). Tests whether τ effects strengthen "
        "near hosts or under higher tidal influence.",
        "",
    ]

    correlations = environment.get("correlations", pd.DataFrame())
    if correlations.empty:
        lines.append("_Environment correlations not computed._")
    else:
        lines.append("| Variable | Pearson r | p | Spearman r | n |")
        lines.append("|----------|-----------|---|------------|---|")
        for _, row in correlations.iterrows():
            lines.append(
                f"| {row['variable']} | {row['pearson_r']:.3f} | {row['pearson_p']:.3g} "
                f"| {row['spearman_r']:.3f} | {int(row['n'])} |"
            )

    lines.extend(["", environment.get("interpretation", ""), ""])

    models = environment.get("models", pd.DataFrame())
    if not models.empty:
        lines.append("### Environment-augmented models")
        lines.append("")
        lines.append("| Family | Model type | R² | RMSE | AIC | ΔAIC vs baseline |")
        lines.append("|--------|------------|-----|------|-----|------------------|")
        for _, row in models.iterrows():
            lines.append(
                f"| {row['family']} | {row['model_type']} | {row['r2']:.3f} | "
                f"{row['rmse']:.3g} | {row['aic']:.1f} | {row['delta_aic_vs_baseline']:.1f} |"
            )

    lines.extend(
        [
            "",
            "**Limitations:** Host distances are approximate. M31 satellites use "
            "galaxy distance as a placeholder (`approximation_used=True`). Unknown "
            "hosts lack `host_distance_kpc` and tidal estimates.",
            "",
            "### Environment outputs",
            "",
            f"- `{environment.get('correlation_path', '')}`",
            f"- `{environment.get('model_path', '')}`",
            "",
        ]
    )
    return lines


def _write_population_report_section(population: dict[str, Any]) -> list[str]:
    lines = [
        "## Population separation",
        "",
        "Tests whether galaxies strongly helped by τ-augmented models cluster in "
        "ultra-faint vs classical, low- vs high-metallicity, compact vs diffuse, "
        "dispersion outliers, or heuristic host groups (MW-like vs M31).",
        "",
    ]

    comparison = population.get("comparison", pd.DataFrame())
    if comparison.empty:
        lines.append("_Population comparison not available._")
        return lines

    lines.append(population.get("interpretation", ""))
    lines.append("")
    lines.append("### Group comparison (τ-sensitive score)")
    lines.append("")
    lines.append("| Label | Group | n | mean | median | p (vs opposite) |")
    lines.append("|-------|-------|---|------|--------|-----------------|")
    in_rows = comparison[comparison["group"] == "in_group"]
    for _, row in in_rows.iterrows():
        pval = row.get("mannwhitney_p_vs_opposite", np.nan)
        pstr = f"{pval:.3g}" if pd.notna(pval) else "—"
        mean_s = row.get("mean_tau_sensitive_score", np.nan)
        med_s = row.get("median_tau_sensitive_score", np.nan)
        lines.append(
            f"| {row['population_label']} | in | {int(row['n_galaxies'])} | "
            f"{mean_s:.3g} | {med_s:.3g} | {pstr} |"
        )

    lines.extend(["", "### Top τ-sensitive galaxies", ""])
    top = population.get("top_summary", pd.DataFrame())
    if top.empty:
        lines.append("_None listed._")
    else:
        for _, row in top.head(10).iterrows():
            lines.append(
                f"- **{row['galaxy_name']}** (score={row['tau_sensitive_score']:.3g}, "
                f"host={row.get('host_group', '?')}, "
                f"ultra-faint={bool(row.get('is_ultra_faint', False))})"
            )

    lines.extend(
        [
            "",
            "### Population outputs",
            "",
            f"- `{population.get('comparison_path', '')}`",
            f"- `{population.get('summary_path', '')}`",
            "",
        ]
    )
    return lines


def _write_residual_report_section(residual: dict[str, Any]) -> list[str]:
    lines = [
        "## Residual structure and τ-sensitive outliers",
        "",
        "Per-galaxy residuals compare each baseline scaling relation with its "
        "lowest-AIC τ-augmented extension. Positive residual improvement means "
        "the τ model fits that galaxy better (smaller absolute residual).",
        "",
    ]

    per_galaxy = residual.get("per_galaxy", pd.DataFrame())
    if per_galaxy.empty:
        lines.append("_Residual analysis not available._")
        return lines

    summary = residual.get("summary", {})
    frac_pos = summary.get("fraction_positive_improvement", np.nan)
    lines.append(
        f"- Fraction of galaxy–family rows with positive improvement: **{frac_pos:.1%}**"
    )
    lines.append(
        f"- Strongly τ-helped (top quartile): **{summary.get('n_tau_helped_strongly', 0)}**"
    )
    lines.append(
        f"- Strongly τ-hurt (bottom quartile): **{summary.get('n_tau_hurt_strongly', 0)}**"
    )
    lines.append("")

    if frac_pos > 0.5 and summary.get("n_tau_helped_strongly", 0) > 3:
        lines.append(
            "τ improvement appears **distributed** across many galaxies rather than "
            "driven by one or two points alone."
        )
    elif summary.get("n_tau_helped_strongly", 0) <= 2:
        lines.append(
            "τ improvement may be **outlier-driven** — only a few galaxies show "
            "strong gains."
        )
    else:
        lines.append(
            "τ effects are **mixed**: some galaxies improve, others worsen; inspect "
            "rankings for family-specific patterns."
        )
    lines.append("")

    lines.append("### Most improved by τ (top 3 per family)")
    top_helped = residual.get("top_helped", pd.DataFrame())
    if top_helped.empty:
        lines.append("_None listed._")
    else:
        for _, row in top_helped.iterrows():
            lines.append(
                f"- **{row['galaxy_name']}** ({row['family']}): "
                f"improvement = {row['residual_improvement']:.3g}"
            )

    lines.extend(["", "### Most worsened by τ (bottom 3 per family)", ""])
    top_hurt = residual.get("top_hurt", pd.DataFrame())
    if top_hurt.empty:
        lines.append("_None listed._")
    else:
        for _, row in top_hurt.iterrows():
            lines.append(
                f"- **{row['galaxy_name']}** ({row['family']}): "
                f"improvement = {row['residual_improvement']:.3g}"
            )

    lines.extend(
        [
            "",
            "### Residual outputs",
            "",
            f"- `{residual.get('per_galaxy_path', '')}`",
            f"- `{residual.get('rankings_path', '')}`",
            "",
        ]
    )
    return lines


def _write_nonkinematic_report_section(nonkinematic: dict[str, Any]) -> list[str]:
    lines = [
        "## Non-kinematic validation: chemistry and history",
        "",
        "Tests whether τ-effective quantities explain metallicity and star-formation "
        "scatter — independent of σ- and R-derived dynamical estimators.",
        "",
    ]
    if nonkinematic.get("skipped", True):
        lines.append(nonkinematic.get("interpretation", "_Non-kinematic validation skipped._"))
        return lines

    models = nonkinematic.get("models", pd.DataFrame())
    if not models.empty:
        lines.append("### τ models for metallicity residuals")
        lines.append("")
        lines.append("| Residual target | Model | R² | ΔAIC vs intercept | LOOCV R² |")
        lines.append("|-----------------|-------|-----|-------------------|----------|")
        for _, row in models.iterrows():
            daic = row.get("delta_aic_vs_intercept", np.nan)
            daic_s = f"{daic:.1f}" if pd.notna(daic) else "—"
            loocv = row.get("loocv_r2", np.nan)
            loocv_s = f"{loocv:.3f}" if pd.notna(loocv) else "—"
            lines.append(
                f"| {row['residual_target']} | {row['model_id']} | {row.get('r2', np.nan):.3f} | "
                f"{daic_s} | {loocv_s} |"
            )
        lines.append("")

    sfh = nonkinematic.get("sfh_models", pd.DataFrame())
    if not sfh.empty:
        if "status" in sfh.columns and (sfh["status"] == "skipped").any():
            lines.append(f"### Star-formation history\n\n{sfh.iloc[0].get('message', '')}\n")
        else:
            lines.append("### SFH proxy (age at fixed mass)")
            lines.append("")
            lines.append("| Model | R² | ΔAIC vs intercept |")
            lines.append("|-------|-----|-------------------|")
            for _, row in sfh.iterrows():
                daic = row.get("delta_aic_vs_intercept", np.nan)
                daic_s = f"{daic:.1f}" if pd.notna(daic) else "—"
                lines.append(
                    f"| {row['model_id']} | {row.get('r2', np.nan):.3f} | {daic_s} |"
                )
            lines.append("")

    pc = nonkinematic.get("pair_correlations", pd.DataFrame())
    if not pc.empty:
        lines.append("### Mass-matched pair correlations (|Δτ| vs |Δ[Fe/H]|)")
        lines.append("")
        lines.append("| n pairs | Pearson r | p |")
        lines.append("|--------:|----------:|---|")
        for _, row in pc.iterrows():
            lines.append(
                f"| {int(row['n_pairs'])} | "
                f"{row.get('pearson_r_abs_delta_tau_vs_metallicity', np.nan):.3f} | "
                f"{row.get('pearson_p', np.nan):.3g} |"
            )
        lines.append("")

    lines.extend(
        [
            "### Tables",
            "",
            f"- Residuals: `{nonkinematic.get('residuals_path', '')}`",
            f"- Models: `{nonkinematic.get('models_path', '')}`",
            f"- SFH: `{nonkinematic.get('sfh_path', '')}`",
            f"- Matched pairs: `{nonkinematic.get('pairs_path', '')}`",
            f"- Pair correlations: `{nonkinematic.get('pair_corr_path', '')}`",
            "",
            "### Interpretation",
            "",
            nonkinematic.get("interpretation", ""),
            "",
        ]
    )
    return lines


def _write_diversity_report_section(diversity: dict[str, Any]) -> list[str]:
    lines = [
        "## Dwarf diversity problem and τ-field interpretation",
        "",
        "Tests whether τ-effective quantities explain dynamical scatter among dwarfs "
        "at fixed stellar mass or luminosity — the diversity problem ΛCDM often addresses "
        "with feedback and halo assembly. TDF predicts non-universal, galaxy-specific τ.",
        "",
    ]
    if diversity.get("skipped", True):
        lines.append(diversity.get("interpretation", "_Diversity analysis skipped._"))
        return lines

    models = diversity.get("models", pd.DataFrame())
    if not models.empty:
        lines.append("### τ models explaining diversity residuals")
        lines.append("")
        lines.append("| Residual target | Model | R² | ΔAIC vs intercept | LOOCV R² |")
        lines.append("|-----------------|-------|-----|-------------------|----------|")
        for resid in models["residual_target"].unique():
            for _, row in models[models["residual_target"] == resid].iterrows():
                daic = row.get("delta_aic_vs_intercept", np.nan)
                daic_s = f"{daic:.1f}" if pd.notna(daic) else "—"
                loocv = row.get("loocv_r2", np.nan)
                loocv_s = f"{loocv:.3f}" if pd.notna(loocv) else "—"
                lines.append(
                    f"| {resid} | {row['model_id']} | {row.get('r2', np.nan):.3f} | "
                    f"{daic_s} | {loocv_s} |"
                )
        lines.append("")

    pc = diversity.get("pair_correlations", pd.DataFrame())
    if not pc.empty:
        lines.append("### Matched-pair correlations (|Δτ| vs |Δσ|)")
        lines.append("")
        lines.append("| Match type | n pairs | Pearson r | p |")
        lines.append("|------------|--------:|----------:|---|")
        for _, row in pc.iterrows():
            lines.append(
                f"| {row['match_type']} | {int(row['n_pairs'])} | "
                f"{row.get('pearson_r_abs_delta_tau_vs_sigma', np.nan):.3f} | "
                f"{row.get('pearson_p', np.nan):.3g} |"
            )
        lines.append("")

    lines.extend(
        [
            "### Tables",
            "",
            f"- Residuals: `{diversity.get('residuals_path', '')}`",
            f"- Models: `{diversity.get('models_path', '')}`",
            f"- Matched pairs: `{diversity.get('pairs_path', '')}`",
            f"- Pair correlations: `{diversity.get('pair_corr_path', '')}`",
            f"- Diversity flags: `{diversity.get('flags_path', '')}`",
            "",
            "### Interpretation",
            "",
            diversity.get("interpretation", ""),
            "",
        ]
    )
    return lines


def _write_anomaly_prediction_report_section(anomaly_pred: dict[str, Any]) -> list[str]:
    lines = [
        "## Dwarf anomaly prediction from τ dominance",
        "",
        "Tests whether τ-dominance metrics predict known dwarf anomaly classes "
        "(ultra-faint, mass discrepancy, low metallicity, dispersion/size outliers, "
        "environment sensitivity). Percentile-based labels are computed **within each "
        "catalog run** (McConnachie vs LVDB dwarf-only) without separate threshold tuning.",
        "",
        "If τ features improve logistic models or enrich high-τ ranks, TDF gains support "
        "as an effective DM-like framework. If not, τ reconstruction may only restate "
        "dynamical mass discrepancy.",
        "",
    ]
    if anomaly_pred.get("skipped", True):
        lines.append(anomaly_pred.get("interpretation", "_Anomaly prediction skipped._"))
        return lines

    pred = anomaly_pred.get("prediction", pd.DataFrame())
    if not pred.empty:
        lines.append("### Logistic models (baseline vs τ-dominance)")
        lines.append("")
        lines.append("| Anomaly | Model | Bal. acc. | ROC AUC | AIC | ΔAIC |")
        lines.append("|---------|-------|-----------|---------|-----|------|")
        for label in pred["anomaly_label"].unique():
            for _, row in pred[pred["anomaly_label"] == label].iterrows():
                if row["model_id"] == "skipped":
                    continue
                daic = row.get("delta_aic_vs_baseline", np.nan)
                daic_s = f"{daic:.1f}" if pd.notna(daic) else "—"
                auc = row.get("roc_auc", np.nan)
                auc_s = f"{auc:.3f}" if pd.notna(auc) else "—"
                lines.append(
                    f"| {row['anomaly_label']} | {row['model_id']} | "
                    f"{row.get('balanced_accuracy', np.nan):.3f} | {auc_s} | "
                    f"{row.get('aic', np.nan):.1f} | {daic_s} |"
                )
        lines.append("")

    enrich = anomaly_pred.get("enrichment", pd.DataFrame())
    if not enrich.empty:
        top20 = enrich[enrich["top_k"] == 20] if (enrich["top_k"] == 20).any() else enrich
        lines.append("### Top-20 τ/stellar enrichment")
        lines.append("")
        lines.append("| Anomaly | Enrichment | Odds ratio |")
        lines.append("|---------|------------|------------|")
        for _, row in top20.iterrows():
            lines.append(
                f"| {row['anomaly_label']} | {row.get('enrichment_ratio', np.nan):.2f} | "
                f"{row.get('odds_ratio', np.nan):.2f} |"
            )
        lines.append("")

    lines.extend(
        [
            "### Tables",
            "",
            f"- Predictions: `{anomaly_pred.get('prediction_path', '')}`",
            f"- Enrichment: `{anomaly_pred.get('enrichment_path', '')}`",
            "",
            "### Interpretation",
            "",
            anomaly_pred.get("interpretation", ""),
            "",
        ]
    )
    return lines


def _write_tau_dominance_report_section(tau_dom: dict[str, Any]) -> list[str]:
    lines = [
        "## τ-dominant dwarf populations",
        "",
        "Identifies dwarfs where dynamical mass is mostly in the effective τ component "
        "(τ mass fraction ≥ 0.9) and links dominance to ultra-faint, diffuse, "
        "low-metallicity, high-dispersion, and environment-sensitive anomalies. "
        "Supports interpreting τ as an effective dark-matter-like field in dwarfs — "
        "**exploratory**, not proof of TDF.",
        "",
    ]
    if tau_dom.get("skipped", True):
        lines.append(tau_dom.get("interpretation", "_τ-dominance analysis skipped._"))
        return lines

    summary = tau_dom.get("summary", pd.DataFrame())
    if not summary.empty:
        summ = summary[summary["record_type"] == "summary"]
        lines.append("### Summary")
        lines.append("")
        for _, row in summ.iterrows():
            lines.append(f"- **{row['metric']}**: {row['value']}")
        lines.append("")

    top = summary[summary["record_type"] == "top_tau_to_stellar"] if not summary.empty else pd.DataFrame()
    if not top.empty:
        lines.append("### Top τ/stellar ratio")
        lines.append("")
        lines.append("| Rank | Galaxy | Mτ/M* | τ fraction |")
        lines.append("|------|--------|-------|------------|")
        for _, row in top.head(10).iterrows():
            lines.append(
                f"| {row['metric'].replace('rank_', '')} | {row.get('galaxy_name', '')} | "
                f"{row.get('tau_to_stellar_ratio', np.nan):.3g} | "
                f"{row.get('tau_mass_fraction', np.nan):.3f} |"
            )
        lines.append("")

    pop = tau_dom.get("population_tests", pd.DataFrame())
    if not pop.empty:
        lines.append("### τ-dominated vs other (Mann–Whitney)")
        lines.append("")
        lines.append("| Variable | median (dom.) | median (other) | p |")
        lines.append("|----------|---------------|----------------|---|")
        for _, row in pop.iterrows():
            p = row.get("mannwhitney_p", np.nan)
            p_str = f"{p:.3g}" if pd.notna(p) else "—"
            lines.append(
                f"| {row['variable']} | {row['median_tau_dominated']:.3g} | "
                f"{row['median_non_dominated']:.3g} | {p_str} |"
            )
        lines.append("")

    lines.extend(
        [
            "### Tables",
            "",
            f"- Summary: `{tau_dom.get('summary_path', '')}`",
            f"- Population tests: `{tau_dom.get('population_tests_path', '')}`",
            f"- Anomaly links: `{tau_dom.get('anomaly_path', '')}`",
            "",
            "### Interpretation",
            "",
            tau_dom.get("interpretation", ""),
            "",
        ]
    )
    return lines


def _write_tau_reconstruction_report_section(tau_recon: dict[str, Any]) -> list[str]:
    lines = [
        "## Per-galaxy τ reconstruction",
        "",
        "Instead of a single universal τ formula, each dwarf receives an **effective "
        "τ component** inferred from kinematics: "
        r"$\sigma_{\mathrm{obs}}^2 = \sigma_{\mathrm{bar}}^2 + \sigma_{\tau}^2$, "
        "with $M_{\tau,\mathrm{eff}} = \max(M_{\mathrm{dyn,1/2}} - M_*, 0)$. "
        "This is a distributed geometric field analogue at half-light — **not** a "
        "full radial τ-map yet, and **not** proof of dark-matter replacement.",
        "",
    ]
    if tau_recon.get("skipped", True):
        lines.append(tau_recon.get("interpretation", "_τ reconstruction skipped._"))
        return lines

    lines.extend(
        [
            "### Outputs",
            "",
            f"- Per-galaxy table: `{tau_recon.get('per_galaxy_path', '')}`",
            f"- Correlations: `{tau_recon.get('correlation_path', '')}`",
            f"- τ-dominant rankings: `{tau_recon.get('dominant_path', '')}`",
            "",
        ]
    )

    corr = tau_recon.get("correlations", pd.DataFrame())
    if not corr.empty:
        lines.append("### Strongest τ correlations (|r|, p < 0.05)")
        lines.append("")
        sig = corr[corr["pearson_p"] < 0.05].copy()
        if sig.empty:
            lines.append("_No correlations significant at p < 0.05._")
        else:
            sig["abs_r"] = sig["pearson_r"].abs()
            sig = sig.sort_values("abs_r", ascending=False).head(8)
            lines.append("| τ metric | Variable | r | p | n |")
            lines.append("|----------|----------|---|---|---|")
            for _, row in sig.iterrows():
                lines.append(
                    f"| {row['tau_metric']} | {row['variable']} | "
                    f"{row['pearson_r']:.3f} | {row['pearson_p']:.3g} | {int(row['n'])} |"
                )
        lines.append("")

    lines.extend(
        [
            "### Interpretation",
            "",
            tau_recon.get("interpretation", ""),
            "",
        ]
    )
    return lines


def _write_threshold_report_section(threshold: dict[str, Any]) -> list[str]:
    lines = [
        "## τ-threshold emergence analysis",
        "",
        "Tests whether dwarf galaxies cluster near a τ-like emergence threshold "
        "(transition/boundary in Q_τ) versus smooth scaling. If transition-like "
        "behavior appears, this supports the idea of τ-defined admissible regions "
        "for dwarf-galaxy formation. If no threshold appears, TDF may behave more "
        "continuously than step-like. **This is exploratory phenomenology, not proof of TDF.**",
        "",
    ]
    if threshold.get("skipped", True):
        lines.append(threshold.get("interpretation", "_Threshold analysis skipped._"))
        return lines

    current = threshold.get("current_tests", pd.DataFrame())
    if not current.empty:
        lines.append("### Key tests")
        lines.append("")
        lines.append("| Test | Statistic | Value | p |")
        lines.append("|------|-----------|------:|---:|")
        show = current.head(12)
        for _, row in show.iterrows():
            p = row.get("p_value", np.nan)
            p_str = f"{p:.3g}" if pd.notna(p) else "—"
            val = row.get("value", np.nan)
            val_str = f"{val:.4g}" if pd.notna(val) else "—"
            lines.append(
                f"| {row['test_name']} | {row['statistic']} | {val_str} | {p_str} |"
            )
        lines.extend(
            [
                "",
                f"- Full table: `{threshold.get('output_path', '')}`",
                "",
            ]
        )

    pw = threshold.get("piecewise", {})
    if pw and not pw.get("skipped", True):
        lines.extend(
            [
                "### Piecewise vs single-line (|residual| vs Q_τ)",
                "",
                f"- Best breakpoint Q_τ ≈ **{pw.get('threshold_x', np.nan):.4g}**",
                f"- Slope below / above: **{pw.get('slope_below', np.nan):.3g}** / "
                f"**{pw.get('slope_above', np.nan):.3g}**",
                f"- ΔAIC (piecewise − single): **{pw.get('delta_aic_piecewise_minus_single', np.nan):.1f}**",
                "",
            ]
        )

    lines.extend(
        [
            "### Interpretation",
            "",
            threshold.get("interpretation", ""),
            "",
        ]
    )
    return lines


def _write_mass_discrepancy_report_section(mass_discrepancy: dict[str, Any]) -> list[str]:
    lines = [
        "## Dwarf mass discrepancy and τ",
        "",
        "An approximate Wolf-style estimator gives "
        r"$M_{\mathrm{dyn,1/2}} \approx 580\, R_{1/2}\,\sigma^2$ (M☉), "
        "and the effective discrepancy is $M_{\mathrm{dyn}}/M_*$. "
        "This probes whether τ-like proxies organize dwarf-scale dynamical "
        "mass excess beyond stellar mass and size. "
        "**It does not prove full dark-matter replacement** — only whether "
        "τ helps explain the observed dwarf dynamical–stellar mass gap.",
        "",
    ]
    if mass_discrepancy.get("skipped", True):
        lines.append(
            mass_discrepancy.get(
                "interpretation", "_Mass discrepancy analysis skipped._"
            )
        )
        return lines

    metrics = mass_discrepancy.get("metrics", pd.DataFrame())
    ds_metrics = metrics
    if not metrics.empty and "dataset" in metrics.columns:
        ds = mass_discrepancy.get("dataset", "")
        ds_metrics = metrics[metrics["dataset"] == ds] if ds else metrics

    if ds_metrics.empty:
        lines.append("_No mass discrepancy models fitted._")
        return lines

    lines.append("| Model | R² | adj R² | RMSE | AIC | ΔAIC | n |")
    lines.append("|-------|-----|--------|------|-----|------|---|")
    for _, row in ds_metrics.iterrows():
        lines.append(
            f"| {row['model_id']} | {row['r2']:.3f} | {row['adj_r2']:.3f} | "
            f"{row['rmse']:.3g} | {row['aic']:.1f} | {row['delta_aic']:.1f} | "
            f"{int(row['n'])} |"
        )

    lines.extend(
        [
            "",
            f"- Table: `{mass_discrepancy.get('output_path', '')}`",
            "",
            "### Interpretation",
            "",
            mass_discrepancy.get("interpretation", ""),
            "",
        ]
    )
    return lines


def _write_null_tests_report_section(null_tests: dict[str, Any]) -> list[str]:
    lines = [
        "## Null and falsification tests",
        "",
        "These tests ask whether τ-proxy improvements survive shuffled, random, and "
        "dimensional fake-proxy controls. If shuffled or random proxies often match τ, "
        "the τ signal is likely an artifact. If real τ lies in the extreme tail "
        "(low empirical p-value), the signal is nontrivial. If simple dimensional "
        "controls beat τ, a TDF interpretation weakens; if τ beats controls, it strengthens.",
        "",
    ]
    if null_tests.get("skipped", True):
        lines.append(null_tests.get("interpretation", "_Null tests skipped._"))
        return lines

    sh = null_tests.get("shuffle_summary", {})
    if sh and not sh.get("skipped"):
        lines.extend(
            [
                "### Shuffled τ (label permutation)",
                "",
                f"- Real ΔAIC: **{sh.get('real_delta_aic', np.nan):.1f}**",
                f"- Null median ΔAIC: **{sh.get('null_median_delta_aic', np.nan):.1f}**",
                f"- Empirical p-value: **{sh.get('p_empirical', np.nan):.3g}**",
                f"- Table: `{null_tests.get('shuffle_path', '')}`",
                "",
            ]
        )

    summaries = null_tests.get("random_summaries", [])
    if summaries:
        lines.append("### Random and permuted fake proxies")
        lines.append("")
        lines.append("| Variant | Null median ΔAIC | p_empirical |")
        lines.append("|---------|------------------|-------------|")
        for s in summaries:
            lines.append(
                f"| {s['variant']} | {s.get('null_median_delta_aic', np.nan):.1f} | "
                f"{s.get('p_empirical', np.nan):.3g} |"
            )
        lines.extend(
            [
                "",
                f"- Table: `{null_tests.get('random_path', '')}`",
                "",
            ]
        )

    dim_df = null_tests.get("dimensional", pd.DataFrame())
    if not dim_df.empty:
        lines.append("### Dimensional scaling controls")
        lines.append("")
        lines.append("| Control | ΔAIC | Beats τ? |")
        lines.append("|---------|------|----------|")
        for _, row in dim_df.iterrows():
            beats = "yes" if row.get("beats_tau") else "no"
            lines.append(
                f"| {row['control_name']} | {row['delta_aic']:.1f} | {beats} |"
            )
        lines.extend(
            [
                "",
                f"- Table: `{null_tests.get('dimensional_path', '')}`",
                "",
            ]
        )

    interp = null_tests.get("interpretation", "")
    if interp:
        lines.extend(["### Interpretation", "", interp, ""])
    return lines


def _write_baseline_report_section(baseline: dict[str, Any]) -> list[str]:
    lines = [
        "## Baseline comparison",
        "",
        "Standard dwarf scaling relations are compared with τ-augmented extensions. "
        "If τ-augmented models do not improve over baselines (higher AIC, lower R²), "
        "τ is not yet necessary to explain the structural scatter. If τ improves "
        "residual structure (lower AIC / ΔAIC < 0), this motivates a TDF interpretation.",
        "",
    ]
    metrics = baseline.get("metrics", pd.DataFrame())
    if metrics.empty:
        lines.append("_No baseline models fitted._")
        return lines

    lines.append("| Family | Model | R² | adj R² | RMSE | AIC | ΔAIC | LOOCV R² |")
    lines.append("|--------|-------|-----|--------|------|-----|------|----------|")
    for _, row in metrics.iterrows():
        loocv = row.get("loocv_r2", np.nan)
        loocv_str = f"{loocv:.3f}" if pd.notna(loocv) else "—"
        lines.append(
            f"| {row['family']} | {row['model_id']} | {row['r2']:.3f} | "
            f"{row['adj_r2']:.3f} | {row['rmse']:.3g} | {row['aic']:.1f} | "
            f"{row['delta_aic']:.1f} | {loocv_str} |"
        )

    lines.extend(
        [
            "",
            f"- Table: `{baseline.get('output_path', '')}`",
            "",
        ]
    )
    return lines


def _write_structural_report_section(structural: dict[str, Any]) -> list[str]:
    lines = [
        "## Real-catalog structural τ analysis",
        "",
        "Visibility classification is skipped because all observed systems in the "
        "McConnachie catalog are treated as visible. The current test checks whether "
        "τ-like coherence proxies organize dwarf structural scatter (metallicity, "
        "luminosity, mass, kinematics, and size).",
        "",
        "This is **not yet** a full dark-halo visibility test; it is a structural "
        "correlation phenomenology step using the observed sample.",
        "",
    ]

    ranked = structural.get("correlations", pd.DataFrame())
    if ranked.empty:
        lines.append("_No structural correlations computed._")
    else:
        lines.append("### Strongest τ–structure correlations (Pearson)")
        lines.append("")
        lines.append("| Rank | τ proxy | Variable | Space | r | p | n |")
        lines.append("|------|---------|----------|-------|---|---|---|")
        top = ranked.head(10)
        for _, row in top.iterrows():
            lines.append(
                f"| {int(row['rank'])} | {row['tau_proxy']} | "
                f"{row['structural_variable']} | {row['space']} | "
                f"{row['pearson_r']:.3f} | {row['pearson_p']:.3g} | {int(row['n'])} |"
            )

    partial = structural.get("partial_correlations", pd.DataFrame())
    lines.extend(["", "### Partial correlations (Q_tau_combined | mass, radius)", ""])
    if partial.empty:
        lines.append("_Partial correlations not computed (insufficient data)._")
    else:
        lines.append("| Variable | Pearson r | p | n | Controls |")
        lines.append("|----------|-----------|---|---|----------|")
        for _, row in partial.iterrows():
            lines.append(
                f"| {row['structural_variable']} | {row['pearson_r']:.3f} | "
                f"{row['pearson_p']:.3g} | {int(row['n'])} | {row['controls']} |"
            )

    lines.extend(
        [
            "",
            "### Structural outputs",
            "",
            f"- `{structural.get('structural_path', '')}`",
            f"- `{structural.get('partial_path', '')}`",
            "",
        ]
    )
    return lines


def _write_report(
    report_path: Path,
    n_galaxies: int,
    correlations: Any,
    group_comparison: Any,
    regression: dict[str, Any],
    figure_paths: list[Path],
    *,
    source_label: str = "",
    structural: dict[str, Any] | None = None,
    baseline: dict[str, Any] | None = None,
    residual: dict[str, Any] | None = None,
    population: dict[str, Any] | None = None,
    environment: dict[str, Any] | None = None,
    orbit: dict[str, Any] | None = None,
    replication: dict[str, Any] | None = None,
    lvdb_filter: dict[str, Any] | None = None,
    null_tests: dict[str, Any] | None = None,
    mass_discrepancy: dict[str, Any] | None = None,
    threshold: dict[str, Any] | None = None,
    tau_reconstruction: dict[str, Any] | None = None,
    tau_dominance: dict[str, Any] | None = None,
    anomaly_prediction: dict[str, Any] | None = None,
    diversity: dict[str, Any] | None = None,
    nonkinematic: dict[str, Any] | None = None,
) -> None:
    """Write a short markdown summary of pipeline results."""
    lines = [
        "# TDF Dwarf Threshold — Exploratory Report",
        "",
        "> **Disclaimer:** This analysis is *not* proof of TDF. It is a "
        "phenomenological exploratory test using τ-like coherence proxies.",
        "",
        "## Research question",
        "",
        "Is dwarf galaxy visibility structured by τ-like coherence proxies, "
        "rather than purely random scatter around halo mass?",
        "",
        "## Dataset",
        "",
        f"- Galaxies analyzed: **{n_galaxies}**",
    ]
    if source_label:
        lines.append(f"- Source: **{source_label}**")
    lines.extend(["", "## Correlations (proxies vs is_visible)", ""])

    if correlations.empty:
        lines.append("_No correlation results (missing target or proxies)._")
    else:
        lines.append("| Proxy | Pearson r | p | Spearman r | p | n |")
        lines.append("|-------|-----------|---|------------|---|---|")
        for _, row in correlations.iterrows():
            lines.append(
                f"| {row['proxy']} | {row['pearson_r']:.3f} | {row['pearson_p']:.3g} "
                f"| {row['spearman_r']:.3f} | {row['spearman_p']:.3g} | {int(row['n'])} |"
            )

    lines.extend(["", "## Visible vs not-visible (Mann–Whitney U)", ""])
    if group_comparison.empty:
        lines.append("_Group comparison skipped._")
    else:
        lines.append("| Proxy | mean visible | mean not visible | p |")
        lines.append("|-------|--------------|------------------|---|")
        for _, row in group_comparison.iterrows():
            lines.append(
                f"| {row['proxy']} | {row['mean_visible']:.3g} | "
                f"{row['mean_not_visible']:.3g} | {row['p_value']:.3g} |"
            )

    lines.extend(["", "## Logistic regression", ""])
    if regression.get("fitted"):
        lines.append(f"- Training accuracy: **{regression['accuracy']:.3f}**")
        lines.append(f"- Intercept: {regression['intercept']:.3f}")
        for name, coef in regression["coefficients"].items():
            lines.append(f"- {name}: {coef:.3f}")
    elif regression.get("skip_reason"):
        lines.append(regression["skip_reason"])
    else:
        lines.append("_Regression not fitted (insufficient data or missing target)._")

    if structural:
        lines.extend(_write_structural_report_section(structural))

    if baseline:
        lines.extend(_write_baseline_report_section(baseline))

    if null_tests is not None:
        lines.extend(_write_null_tests_report_section(null_tests))

    if mass_discrepancy is not None:
        lines.extend(_write_mass_discrepancy_report_section(mass_discrepancy))

    if threshold is not None:
        lines.extend(_write_threshold_report_section(threshold))

    if tau_reconstruction is not None:
        lines.extend(_write_tau_reconstruction_report_section(tau_reconstruction))

    if tau_dominance is not None:
        lines.extend(_write_tau_dominance_report_section(tau_dominance))

    if anomaly_prediction is not None:
        lines.extend(_write_anomaly_prediction_report_section(anomaly_prediction))

    if diversity is not None:
        lines.extend(_write_diversity_report_section(diversity))

    if nonkinematic is not None:
        lines.extend(_write_nonkinematic_report_section(nonkinematic))

    if residual:
        lines.extend(_write_residual_report_section(residual))

    if population:
        lines.extend(_write_population_report_section(population))

    if environment:
        lines.extend(_write_environment_report_section(environment))

    if orbit is not None:
        lines.extend(_write_orbit_report_section(orbit))

    if replication is not None and lvdb_filter is None:
        lines.extend(_write_replication_report_section(replication))

    if lvdb_filter is not None:
        lines.extend(_write_lvdb_dwarf_only_report_section(lvdb_filter, replication))

    lines.extend(["", "## Figures", ""])
    for p in figure_paths:
        lines.append(f"- `{p}`")

    lines.extend(
        [
            "",
            "## Future datasets",
            "",
            "- DES dwarf catalogs",
            "- SDSS ultra-faint dwarf catalogs",
            "- Gaia-based dwarf kinematic catalogs",
            "- Rubin Observatory future dwarf satellite discoveries",
            "",
        ]
    )

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines), encoding="utf-8")


def run_pipeline(config_path: str | Path) -> pd.DataFrame:
    """Execute the full analysis pipeline."""
    cfg = load_config(config_path)
    project_root = Path(config_path).resolve().parent.parent

    def resolve(p: str) -> Path:
        path = Path(p)
        return path if path.is_absolute() else project_root / path

    input_path = resolve(cfg["data"]["input_csv"])
    replication_only_skip = False
    if _should_run_replication(cfg):
        raw, load_msg = try_load_lvdb_catalog(input_path, cfg)
        if raw is None:
            replication_only_skip = True
            logger.warning("Pipeline input skipped: %s", load_msg)
    else:
        raw = _load_raw_catalog(cfg, input_path)

    if replication_only_skip:
        report_path = resolve(cfg["outputs"]["report"])
        report_path.parent.mkdir(parents=True, exist_ok=True)
        replication_stub = {
            "skipped": True,
            "interpretation": load_msg,
            "summary": pd.DataFrame(),
        }
        _write_report(
            report_path,
            n_galaxies=0,
            correlations=pd.DataFrame(),
            group_comparison=pd.DataFrame(),
            regression={"fitted": False, "skip_reason": load_msg},
            figure_paths=[],
            source_label=cfg.get("ingestion", {}).get("source_catalog", "LVDB"),
            replication=replication_stub,
        )
        return pd.DataFrame()

    lvdb_filter: dict[str, Any] | None = None
    if _should_apply_dwarf_filter(cfg):
        lvdb_filter = run_lvdb_dwarf_filter(raw, cfg, resolve_path=resolve)
        raw = lvdb_filter["dwarf_subset"]

    cleaned = clean_catalog(
        raw,
        drop_missing=cfg["preprocessing"].get("drop_rows_missing"),
        min_radius_pc=cfg["tau_proxy"].get("min_radius_pc", 1.0),
    )

    with_tau = add_tau_proxies(
        cleaned,
        min_radius_pc=cfg["tau_proxy"].get("min_radius_pc", 1.0),
        weights=cfg["tau_proxy"].get("weights"),
    )

    target = cfg["analysis"]["target_column"]
    proxies = cfg["analysis"]["proxy_columns"]

    correlations = compute_correlations(with_tau, proxies, target)
    group_comparison = compare_visibility_groups(with_tau, proxies, target)
    regression = run_logistic_regression(with_tau, proxies, target)

    summary = build_model_summary(correlations, group_comparison, regression)
    save_model_summary(summary, resolve(cfg["outputs"]["model_summary"]))

    structural: dict[str, Any] | None = None
    figure_paths: list[Path] = []

    figures_dir = resolve(cfg["outputs"]["figures_dir"])
    figure_paths.extend(
        generate_all_plots(
            with_tau,
            figures_dir,
            proxy_columns=proxies,
            target_column=target,
        )
    )

    baseline: dict[str, Any] | None = None
    null_tests: dict[str, Any] | None = None
    mass_discrepancy: dict[str, Any] | None = None
    threshold: dict[str, Any] | None = None
    tau_reconstruction: dict[str, Any] | None = None
    tau_dominance: dict[str, Any] | None = None
    anomaly_prediction: dict[str, Any] | None = None
    diversity: dict[str, Any] | None = None
    nonkinematic: dict[str, Any] | None = None
    residual: dict[str, Any] | None = None
    population: dict[str, Any] | None = None
    environment: dict[str, Any] | None = None
    orbit: dict[str, Any] | None = None
    replication: dict[str, Any] | None = None

    if _should_run_structural_analysis(cfg):
        structural = run_structural_analysis(with_tau, cfg, resolve_path=resolve)
        sa_cfg = cfg.get("structural_analysis", {})
        figure_paths.extend(
            generate_structural_plots(
                with_tau,
                figures_dir,
                control_columns=sa_cfg.get(
                    "partial_controls", ["stellar_mass_msun", "half_light_radius_pc"]
                ),
            )
        )

    if _should_run_baseline_comparison(cfg):
        bl_df = structural["dataframe"] if structural else add_log_columns(with_tau)
        baseline = run_baseline_comparison(bl_df, cfg, resolve_path=resolve)
        figure_paths.extend(generate_baseline_plots(baseline, figures_dir))

    if _should_run_null_tests(cfg) and baseline is not None:
        null_tests = run_null_tests(
            baseline["dataframe"],
            cfg,
            resolve_path=resolve,
        )
        figure_paths.extend(generate_null_plots(null_tests, figures_dir))

    md_df = (
        baseline["dataframe"]
        if baseline
        else structural["dataframe"]
        if structural
        else add_log_columns(with_tau)
    )
    if _should_run_mass_discrepancy(cfg):
        mass_discrepancy = run_mass_discrepancy_analysis(
            md_df,
            cfg,
            resolve_path=resolve,
        )
        figure_paths.extend(generate_mass_discrepancy_plots(mass_discrepancy, figures_dir))

    if _should_run_tau_reconstruction(cfg):
        tau_reconstruction = run_tau_reconstruction(
            md_df,
            cfg,
            resolve_path=resolve,
        )
        figure_paths.extend(
            generate_tau_reconstruction_plots(tau_reconstruction, figures_dir)
        )

    if _should_run_replication(cfg) and baseline is not None:
        if _should_apply_dwarf_filter(cfg):
            unf_csv = cfg.get("replication", {}).get(
                "unfiltered_baseline_csv",
                "outputs/tables/lvdb_baseline_vs_tau_models.csv",
            )
            replication = run_dwarf_only_replication(
                baseline,
                cfg,
                resolve_path=resolve,
                unfiltered_baseline_path=resolve(unf_csv),
            )
            figure_paths.extend(generate_replication_plots(replication, figures_dir))
        else:
            replication = run_replication(baseline, cfg, resolve_path=resolve)
            figure_paths.extend(generate_replication_plots(replication, figures_dir))

    if lvdb_filter is not None:
        figure_paths.extend(
            generate_lvdb_dwarf_plots(lvdb_filter, replication, figures_dir)
        )

    if _should_run_residual_analysis(cfg):
        res_df = (
            baseline["dataframe"]
            if baseline
            else structural["dataframe"]
            if structural
            else add_log_columns(with_tau)
        )
        residual = run_residual_analysis(res_df, cfg, resolve_path=resolve)
        figure_paths.extend(generate_residual_plots(residual, figures_dir))

    if _should_run_threshold_analysis(cfg):
        th_df = (
            baseline["dataframe"]
            if baseline
            else structural["dataframe"]
            if structural
            else add_log_columns(with_tau)
        )
        th_residuals = residual.get("per_galaxy") if residual else None
        threshold = run_threshold_analysis(
            th_df,
            cfg,
            resolve_path=resolve,
            residuals=th_residuals,
        )
        figure_paths.extend(generate_threshold_plots(threshold, figures_dir))

    processed_path = resolve(cfg["data"]["processed_csv"])
    processed_path.parent.mkdir(parents=True, exist_ok=True)
    export_df = structural["dataframe"] if structural else with_tau
    export_df.to_csv(processed_path, index=False)

    if _should_run_population_analysis(cfg) and residual is not None:
        per_galaxy = residual.get("per_galaxy", pd.DataFrame())
        if not per_galaxy.empty:
            population = run_population_analysis(
                export_df,
                per_galaxy,
                cfg,
                resolve_path=resolve,
            )
            figure_paths.extend(generate_population_plots(population, figures_dir))

    if _should_run_environment_analysis(cfg) and residual is not None:
        per_galaxy = residual.get("per_galaxy", pd.DataFrame())
        pop_summary = (
            population.get("top_summary", pd.DataFrame()) if population else None
        )
        if not per_galaxy.empty:
            environment = run_environment_analysis(
                export_df,
                per_galaxy,
                cfg,
                resolve_path=resolve,
                population_summary=pop_summary,
            )
            figure_paths.extend(generate_environment_plots(environment, figures_dir))

    if _should_run_orbit_analysis(cfg) and residual is not None:
        per_galaxy = residual.get("per_galaxy", pd.DataFrame())
        if not per_galaxy.empty:
            orbit = run_orbit_analysis(
                export_df,
                per_galaxy,
                cfg,
                resolve_path=resolve,
            )
            if _should_run_orbit_robustness(cfg) and not orbit.get("skipped", True):
                orbit["robustness"] = run_orbit_robustness(
                    orbit["dataframe"],
                    cfg,
                    resolve_path=resolve,
                )
            figure_paths.extend(generate_orbit_plots(orbit, figures_dir))

    if _should_run_tau_dominance(cfg):
        dom_catalog = structural["dataframe"] if structural else with_tau
        if orbit is not None and not orbit.get("skipped", True):
            odf = orbit.get("dataframe", pd.DataFrame())
            if not odf.empty and "pericenter_kpc" in odf.columns:
                dom_catalog = dom_catalog.merge(
                    odf[["galaxy_name", "pericenter_kpc"]].drop_duplicates(
                        "galaxy_name"
                    ),
                    on="galaxy_name",
                    how="left",
                )
        tau_dom_df = (
            tau_reconstruction.get("reconstructed")
            if tau_reconstruction and not tau_reconstruction.get("skipped", True)
            else None
        )
        dom_residuals = residual.get("per_galaxy") if residual else None
        tau_dominance = run_tau_dominance(
            dom_catalog,
            cfg,
            resolve_path=resolve,
            tau_df=tau_dom_df,
            residuals=dom_residuals,
        )
        figure_paths.extend(generate_tau_dominance_plots(tau_dominance, figures_dir))

    if _should_run_anomaly_prediction(cfg):
        ap_catalog = structural["dataframe"] if structural else with_tau
        ap_orbit = None
        if orbit is not None and not orbit.get("skipped", True):
            odf = orbit.get("dataframe", pd.DataFrame())
            if not odf.empty:
                ap_orbit = odf
        ap_tau = (
            tau_reconstruction.get("reconstructed")
            if tau_reconstruction and not tau_reconstruction.get("skipped", True)
            else None
        )
        ap_residuals = residual.get("per_galaxy") if residual else None
        anomaly_prediction = run_anomaly_prediction(
            ap_catalog,
            cfg,
            resolve_path=resolve,
            tau_df=ap_tau,
            residuals=ap_residuals,
            orbit_df=ap_orbit,
        )
        figure_paths.extend(
            generate_anomaly_prediction_plots(anomaly_prediction, figures_dir)
        )

    if _should_run_diversity_analysis(cfg):
        div_catalog = structural["dataframe"] if structural else with_tau
        div_orbit = None
        if orbit is not None and not orbit.get("skipped", True):
            odf = orbit.get("dataframe", pd.DataFrame())
            if not odf.empty:
                div_orbit = odf
        div_tau = (
            tau_reconstruction.get("reconstructed")
            if tau_reconstruction and not tau_reconstruction.get("skipped", True)
            else None
        )
        anom_frame = (
            anomaly_prediction.get("frame")
            if anomaly_prediction and not anomaly_prediction.get("skipped", True)
            else None
        )
        diversity = run_diversity_analysis(
            div_catalog,
            cfg,
            resolve_path=resolve,
            tau_df=div_tau,
            orbit_df=div_orbit,
            anomaly_frame=anom_frame,
        )
        figure_paths.extend(generate_diversity_plots(diversity, figures_dir))

    if _should_run_nonkinematic_validation(cfg):
        nk_catalog = structural["dataframe"] if structural else with_tau
        nk_orbit = None
        if orbit is not None and not orbit.get("skipped", True):
            odf = orbit.get("dataframe", pd.DataFrame())
            if not odf.empty:
                nk_orbit = odf
        nk_tau = (
            tau_reconstruction.get("reconstructed")
            if tau_reconstruction and not tau_reconstruction.get("skipped", True)
            else None
        )
        nk_div_frame = (
            diversity.get("frame")
            if diversity and not diversity.get("skipped", True)
            else None
        )
        nonkinematic = run_nonkinematic_validation(
            nk_catalog,
            cfg,
            resolve_path=resolve,
            tau_df=nk_tau,
            orbit_df=nk_orbit,
            diversity_frame=nk_div_frame,
        )
        figure_paths.extend(generate_nonkinematic_plots(nonkinematic, figures_dir))

    source_label = cfg.get("ingestion", {}).get("source_catalog", "")
    _write_report(
        resolve(cfg["outputs"]["report"]),
        n_galaxies=len(with_tau),
        correlations=correlations,
        group_comparison=group_comparison,
        regression=regression,
        figure_paths=figure_paths,
        source_label=source_label,
        structural=structural,
        baseline=baseline,
        null_tests=null_tests,
        mass_discrepancy=mass_discrepancy,
        threshold=threshold,
        tau_reconstruction=tau_reconstruction,
        tau_dominance=tau_dominance,
        anomaly_prediction=anomaly_prediction,
        diversity=diversity,
        nonkinematic=nonkinematic,
        residual=residual,
        population=population,
        environment=environment,
        orbit=orbit,
        replication=replication if lvdb_filter is None else None,
        lvdb_filter=lvdb_filter,
    )

    return export_df if structural else with_tau
