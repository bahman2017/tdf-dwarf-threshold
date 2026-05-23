"""Publication-style figures for τ-proxy exploratory analysis."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LinearRegression


def _ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def plot_visibility_vs_Q_tau_dyn(
    df: pd.DataFrame,
    output_dir: str | Path,
    target_column: str = "is_visible",
) -> Path:
    """Scatter visibility against dynamical τ proxy."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    if target_column in df.columns:
        for label, subset in [(1, "visible"), (0, "not visible")]:
            mask = df[target_column] == label
            ax.scatter(
                df.loc[mask, "Q_tau_dyn"],
                df.loc[mask, target_column] + 0.05 * (label - 0.5),
                label=subset,
                alpha=0.8,
            )
    else:
        ax.scatter(df["Q_tau_dyn"], np.zeros(len(df)), alpha=0.8)

    ax.set_xlabel(r"$Q_{\tau,\mathrm{dyn}}$ (km² s⁻² pc⁻¹)")
    ax.set_ylabel("is_visible (jittered)")
    ax.set_title("Visibility vs dynamical τ proxy")
    ax.legend(loc="best")
    fig.tight_layout()
    path = out_dir / "visibility_vs_Q_tau_dyn.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_metallicity_vs_Q_tau_combined(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Metallicity against combined τ proxy."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    if "metallicity_feh" not in df.columns:
        ax.text(0.5, 0.5, "metallicity_feh missing", ha="center", va="center", transform=ax.transAxes)
    else:
        ax.scatter(df["metallicity_feh"], df["Q_tau_combined"], alpha=0.8)
        for _, row in df.iterrows():
            ax.annotate(
                row.get("galaxy_name", ""),
                (row["metallicity_feh"], row["Q_tau_combined"]),
                fontsize=6,
                alpha=0.7,
            )

    ax.set_xlabel("[Fe/H]")
    ax.set_ylabel(r"$Q_{\tau,\mathrm{combined}}$ (normalized)")
    ax.set_title("Metallicity vs combined τ proxy")
    fig.tight_layout()
    path = out_dir / "metallicity_vs_Q_tau_combined.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_velocity_dispersion_vs_radius(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Structural plane: velocity dispersion vs half-light radius."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(
        df["half_light_radius_pc"],
        df["velocity_dispersion_kms"],
        c=df.get("is_visible", 0),
        cmap="viridis",
        alpha=0.8,
    )
    ax.set_xlabel(r"$R_{1/2}$ (pc)")
    ax.set_ylabel(r"$\sigma$ (km s⁻¹)")
    ax.set_title("Velocity dispersion vs half-light radius")
    fig.tight_layout()
    path = out_dir / "velocity_dispersion_vs_radius.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_correlation_matrix(
    df: pd.DataFrame,
    columns: list[str],
    output_dir: str | Path,
) -> Path:
    """Heatmap of Pearson correlations among numeric columns."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    cols = [c for c in columns if c in df.columns]
    numeric = df[cols].select_dtypes(include=[np.number])
    corr = numeric.corr(method="pearson")

    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.imshow(corr.values, vmin=-1, vmax=1, cmap="RdBu_r", aspect="auto")
    ax.set_xticks(range(len(corr.columns)))
    ax.set_yticks(range(len(corr.columns)))
    ax.set_xticklabels(corr.columns, rotation=45, ha="right")
    ax.set_yticklabels(corr.columns)
    fig.colorbar(im, ax=ax, label="Pearson r")
    ax.set_title("Correlation matrix")
    fig.tight_layout()
    path = out_dir / "correlation_matrix.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def _scatter_xy(
    ax: plt.Axes,
    df: pd.DataFrame,
    x_col: str,
    y_col: str,
    xlabel: str,
    ylabel: str,
    title: str,
) -> None:
    sub = df[[x_col, y_col]].dropna()
    ax.scatter(sub[x_col], sub[y_col], alpha=0.75)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)


def plot_tau_combined_vs_metallicity(df: pd.DataFrame, output_dir: str | Path) -> Path:
    """Combined τ proxy vs metallicity."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    _scatter_xy(
        ax,
        df,
        "metallicity_feh",
        "Q_tau_combined",
        "[Fe/H]",
        r"$Q_{\tau,\mathrm{combined}}$",
        r"$Q_{\tau,\mathrm{combined}}$ vs metallicity",
    )
    fig.tight_layout()
    path = out_dir / "tau_combined_vs_metallicity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_combined_vs_luminosity(df: pd.DataFrame, output_dir: str | Path) -> Path:
    """Combined τ proxy vs luminosity."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    _scatter_xy(
        ax,
        df,
        "luminosity_lsun",
        "Q_tau_combined",
        r"$L$ ($L_\odot$)",
        r"$Q_{\tau,\mathrm{combined}}$",
        r"$Q_{\tau,\mathrm{combined}}$ vs luminosity",
    )
    fig.tight_layout()
    path = out_dir / "tau_combined_vs_luminosity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_combined_vs_velocity_dispersion(df: pd.DataFrame, output_dir: str | Path) -> Path:
    """Combined τ proxy vs velocity dispersion."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    _scatter_xy(
        ax,
        df,
        "velocity_dispersion_kms",
        "Q_tau_combined",
        r"$\sigma$ (km s$^{-1}$)",
        r"$Q_{\tau,\mathrm{combined}}$",
        r"$Q_{\tau,\mathrm{combined}}$ vs $\sigma$",
    )
    fig.tight_layout()
    path = out_dir / "tau_combined_vs_velocity_dispersion.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_partial_residual_metallicity(
    df: pd.DataFrame,
    output_dir: str | Path,
    *,
    tau_proxy: str = "Q_tau_combined",
    control_columns: list[str] | None = None,
) -> Path:
    """Residualized τ vs metallicity after controlling for mass and size."""
    from sklearn.linear_model import LinearRegression

    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    controls = control_columns or ["stellar_mass_msun", "half_light_radius_pc"]
    cols = ["metallicity_feh", tau_proxy] + [c for c in controls if c in df.columns]
    subset = df[cols].dropna()
    ctrl = [c for c in controls if c in subset.columns]

    fig, ax = plt.subplots(figsize=(7, 5))
    if len(subset) < 5 or not ctrl:
        ax.text(0.5, 0.5, "Insufficient data for partial plot", ha="center", va="center")
    else:
        c = subset[ctrl].astype(float).values
        y = subset["metallicity_feh"].astype(float).values
        x = subset[tau_proxy].astype(float).values
        model = LinearRegression()
        model.fit(c, y)
        y_res = y - model.predict(c)
        model.fit(c, x)
        x_res = x - model.predict(c)
        ax.scatter(x_res, y_res, alpha=0.75)
        ax.set_xlabel(f"residual {tau_proxy}")
        ax.set_ylabel("residual [Fe/H]")
        ax.set_title("Partial: τ vs metallicity (controls: " + ", ".join(ctrl) + ")")

    fig.tight_layout()
    path = out_dir / "tau_partial_residual_metallicity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_baseline_vs_tau_metallicity_residuals(
    fits: list[Any],
    output_dir: str | Path,
) -> Path:
    """Residuals: mass-metallicity baseline vs best τ-augmented model."""
    from tdf_dwarf.baselines import FitResult

    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    family_fits = [
        f for f in fits if isinstance(f, FitResult) and f.spec.family == "mass_metallicity"
    ]
    baseline = next((f for f in family_fits if f.spec.is_baseline), None)
    augmented = [f for f in family_fits if not f.spec.is_baseline]
    best = (
        min(augmented, key=lambda f: f.aic if np.isfinite(f.aic) else np.inf)
        if augmented
        else None
    )

    if baseline is None:
        ax.text(0.5, 0.5, "No mass-metallicity fits", ha="center", va="center")
    else:
        ax.scatter(baseline.y_pred, baseline.residuals, alpha=0.6, label="baseline")
        if best is not None:
            ax.scatter(
                best.y_pred,
                best.residuals,
                alpha=0.6,
                label=best.spec.model_id,
            )
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel("fitted [Fe/H]")
        ax.set_ylabel("residual [Fe/H]")
        ax.set_title("Mass–metallicity: baseline vs τ-augmented")
        ax.legend(loc="best")

    fig.tight_layout()
    path = out_dir / "baseline_vs_tau_metallicity_residuals.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_baseline_vs_tau_velocity_residuals(
    fits: list[Any],
    output_dir: str | Path,
) -> Path:
    """Residuals: dynamical compactness baseline vs best τ-augmented model."""
    from tdf_dwarf.baselines import FitResult

    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    family_fits = [
        f for f in fits if isinstance(f, FitResult) and f.spec.family == "dynamical_compactness"
    ]
    baseline = next((f for f in family_fits if f.spec.is_baseline), None)
    augmented = [f for f in family_fits if not f.spec.is_baseline]
    best = (
        min(augmented, key=lambda f: f.aic if np.isfinite(f.aic) else np.inf)
        if augmented
        else None
    )

    if baseline is None:
        ax.text(0.5, 0.5, "No dynamical fits", ha="center", va="center")
    else:
        ax.scatter(baseline.y_pred, baseline.residuals, alpha=0.6, label="baseline")
        if best is not None:
            ax.scatter(
                best.y_pred,
                best.residuals,
                alpha=0.6,
                label=best.spec.model_id,
            )
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel(r"fitted $\sigma$ (km s$^{-1}$)")
        ax.set_ylabel(r"residual $\sigma$ (km s$^{-1}$)")
        ax.set_title("Dynamical compactness: baseline vs τ-augmented")
        ax.legend(loc="best")

    fig.tight_layout()
    path = out_dir / "baseline_vs_tau_velocity_residuals.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_model_improvement_bar(
    metrics: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Bar chart of ΔAIC (τ-augmented minus baseline) per family and τ feature."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(9, 5))

    if metrics.empty or "is_baseline" not in metrics.columns:
        ax.text(0.5, 0.5, "No baseline metrics", ha="center", va="center")
        fig.tight_layout()
        path = out_dir / "tau_model_improvement_bar.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        return path

    aug = metrics[~metrics["is_baseline"]].copy()
    if aug.empty:
        ax.text(0.5, 0.5, "No augmented models", ha="center", va="center")
    else:
        aug["label"] = aug["family"] + "\n" + aug["model_id"].str.replace("baseline_plus_", "")
        colors = aug["delta_aic"].apply(lambda d: "tab:green" if d < 0 else "tab:gray")
        ax.bar(range(len(aug)), aug["delta_aic"], color=colors, alpha=0.85)
        ax.set_xticks(range(len(aug)))
        ax.set_xticklabels(aug["label"], rotation=45, ha="right", fontsize=8)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_ylabel(r"$\Delta$AIC (augmented $-$ baseline)")
        ax.set_title("τ-augmented model improvement (negative = better)")

    fig.tight_layout()
    path = out_dir / "tau_model_improvement_bar.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_helped_vs_hurt_metallicity(
    residuals: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Metallicity families: residual improvement vs observed [Fe/H]."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    sub = residuals[residuals["target"] == "metallicity_feh"].copy()
    if sub.empty:
        ax.text(0.5, 0.5, "No metallicity residuals", ha="center", va="center")
    else:
        helped = sub[sub["tau_helped_strongly"]]
        hurt = sub[sub["tau_hurt_strongly"]]
        other = sub[~sub["tau_helped_strongly"] & ~sub["tau_hurt_strongly"]]
        if not other.empty:
            ax.scatter(
                other["observed"],
                other["residual_improvement"],
                c="lightgray",
                alpha=0.5,
                label="other",
            )
        if not helped.empty:
            ax.scatter(
                helped["observed"],
                helped["residual_improvement"],
                c="tab:green",
                alpha=0.8,
                label="τ helped strongly",
            )
        if not hurt.empty:
            ax.scatter(
                hurt["observed"],
                hurt["residual_improvement"],
                c="tab:red",
                alpha=0.8,
                label="τ hurt strongly",
            )
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel("[Fe/H] (observed)")
        ax.set_ylabel(r"$|\mathrm{res}_{base}| - |\mathrm{res}_{\tau}|$")
        ax.set_title("Metallicity models: τ helped vs hurt")
        ax.legend(loc="best", fontsize=8)

    fig.tight_layout()
    path = out_dir / "tau_helped_vs_hurt_metallicity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_helped_vs_hurt_velocity(
    residuals: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Dynamical family: residual improvement vs observed velocity dispersion."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    sub = residuals[residuals["family"] == "dynamical_compactness"].copy()
    if sub.empty:
        ax.text(0.5, 0.5, "No velocity residuals", ha="center", va="center")
    else:
        helped = sub[sub["tau_helped_strongly"]]
        hurt = sub[sub["tau_hurt_strongly"]]
        other = sub[~sub["tau_helped_strongly"] & ~sub["tau_hurt_strongly"]]
        if not other.empty:
            ax.scatter(
                other["observed"],
                other["residual_improvement"],
                c="lightgray",
                alpha=0.5,
                label="other",
            )
        if not helped.empty:
            ax.scatter(
                helped["observed"],
                helped["residual_improvement"],
                c="tab:green",
                alpha=0.8,
                label="τ helped strongly",
            )
        if not hurt.empty:
            ax.scatter(
                hurt["observed"],
                hurt["residual_improvement"],
                c="tab:red",
                alpha=0.8,
                label="τ hurt strongly",
            )
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel(r"$\sigma$ (km s$^{-1}$, observed)")
        ax.set_ylabel(r"$|\mathrm{res}_{base}| - |\mathrm{res}_{\tau}|$")
        ax.set_title("Velocity model: τ helped vs hurt")
        ax.legend(loc="best", fontsize=8)

    fig.tight_layout()
    path = out_dir / "tau_helped_vs_hurt_velocity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_per_galaxy_residual_improvement_top20(
    residuals: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Top 20 galaxies by residual improvement (all families)."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(9, 7))

    top = residuals.nlargest(20, "residual_improvement")
    if top.empty:
        ax.text(0.5, 0.5, "No residual data", ha="center", va="center")
    else:
        labels = [
            f"{row['galaxy_name']} ({row['family'][:4]})"
            for _, row in top.iterrows()
        ]
        ax.barh(range(len(top)), top["residual_improvement"], color="tab:blue", alpha=0.85)
        ax.set_yticks(range(len(top)))
        ax.set_yticklabels(labels, fontsize=7)
        ax.invert_yaxis()
        ax.set_xlabel("residual improvement")
        ax.set_title("Top 20 galaxies helped by τ (lowest-AIC augmented model)")

    fig.tight_layout()
    path = out_dir / "per_galaxy_residual_improvement_top20.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_baseline_residual_vs_tau_residual(
    residuals: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Scatter of baseline vs τ-augmented residuals."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    if residuals.empty:
        ax.text(0.5, 0.5, "No residuals", ha="center", va="center")
    else:
        for family in residuals["family"].unique():
            sub = residuals[residuals["family"] == family]
            ax.scatter(
                sub["baseline_residual"],
                sub["tau_residual"],
                alpha=0.7,
                label=family,
            )
        lims = [
            residuals["baseline_residual"].min(),
            residuals["baseline_residual"].max(),
        ]
        ax.plot(lims, lims, "k--", lw=0.8, alpha=0.5)
        ax.axhline(0, color="k", lw=0.5, alpha=0.3)
        ax.axvline(0, color="k", lw=0.5, alpha=0.3)
        ax.set_xlabel("baseline residual")
        ax.set_ylabel("τ-augmented residual")
        ax.set_title("Per-galaxy residuals: baseline vs τ")
        ax.legend(loc="best", fontsize=7)

    fig.tight_layout()
    path = out_dir / "baseline_residual_vs_tau_residual.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def _boxplot_two_groups(
    ax: plt.Axes,
    merged: pd.DataFrame,
    mask_a: pd.Series,
    mask_b: pd.Series,
    label_a: str,
    label_b: str,
    title: str,
) -> None:
    scores_a = merged.loc[mask_a, "tau_sensitive_score"].dropna()
    scores_b = merged.loc[mask_b, "tau_sensitive_score"].dropna()
    if len(scores_a) < 1 and len(scores_b) < 1:
        ax.text(0.5, 0.5, "Insufficient data", ha="center", va="center")
        return
    ax.boxplot(
        [scores_a.values, scores_b.values],
        labels=[label_a, label_b],
        showfliers=True,
    )
    ax.set_ylabel(r"$\tau$-sensitive score")
    ax.set_title(title)


def plot_tau_sensitivity_by_ultra_faint(
    merged: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score: ultra-faint vs classical dwarfs."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(6, 5))
    _boxplot_two_groups(
        ax,
        merged,
        merged["is_ultra_faint"] == True,  # noqa: E712
        merged["is_classical_dwarf"] == True,  # noqa: E712
        "ultra-faint",
        "classical",
        r"$\tau$ sensitivity by luminosity class",
    )
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_by_ultra_faint.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_by_metallicity_group(
    merged: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score: low vs high metallicity."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(6, 5))
    _boxplot_two_groups(
        ax,
        merged,
        merged["is_low_metallicity"] == True,  # noqa: E712
        merged["is_high_metallicity"] == True,  # noqa: E712
        "[Fe/H] < -2",
        "[Fe/H] $\geq$ -2",
        r"$\tau$ sensitivity by metallicity",
    )
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_by_metallicity_group.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_by_host_group(
    merged: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score by host_group."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(8, 5))

    if "host_group" not in merged.columns:
        ax.text(0.5, 0.5, "host_group missing", ha="center", va="center")
    else:
        groups = []
        labels = []
        for host in sorted(merged["host_group"].dropna().unique()):
            scores = merged.loc[merged["host_group"] == host, "tau_sensitive_score"].dropna()
            if len(scores) > 0:
                groups.append(scores.values)
                labels.append(host)
        if groups:
            ax.boxplot(groups, labels=labels, showfliers=True)
            ax.set_ylabel(r"$\tau$-sensitive score")
            ax.set_title(r"$\tau$ sensitivity by host group")
            ax.tick_params(axis="x", rotation=25)
        else:
            ax.text(0.5, 0.5, "No scores", ha="center", va="center")

    fig.tight_layout()
    path = out_dir / "tau_sensitivity_by_host_group.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_vs_luminosity(
    merged: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Scatter: luminosity vs τ-sensitive score."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = merged[["luminosity_lsun", "tau_sensitive_score"]].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.scatter(sub["luminosity_lsun"], sub["tau_sensitive_score"], alpha=0.75)
        ax.set_xscale("log")
        ax.set_xlabel(r"$L$ ($L_\odot$)")
        ax.set_ylabel(r"$\tau$-sensitive score")
        ax.set_title(r"$\tau$ sensitivity vs luminosity")
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_vs_luminosity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_vs_metallicity(
    merged: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Scatter: metallicity vs τ-sensitive score."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = merged[["metallicity_feh", "tau_sensitive_score"]].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.scatter(sub["metallicity_feh"], sub["tau_sensitive_score"], alpha=0.75)
        ax.set_xlabel("[Fe/H]")
        ax.set_ylabel(r"$\tau$-sensitive score")
        ax.set_title(r"$\tau$ sensitivity vs metallicity")
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_vs_metallicity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_vs_host_distance(
    env_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score vs host-distance proxy."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = env_df[["host_distance_kpc", "tau_sensitive_score"]].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No host distance data", ha="center", va="center")
    else:
        ax.scatter(sub["host_distance_kpc"], sub["tau_sensitive_score"], alpha=0.75)
        ax.set_xlabel("host distance proxy (kpc)")
        ax.set_ylabel(r"$\tau$-sensitive score")
        ax.set_title(r"$\tau$ sensitivity vs host distance")
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_vs_host_distance.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_vs_tidal_tau_proxy(
    env_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score vs tidal τ proxy."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = env_df[["log_tidal_tau_proxy", "tau_sensitive_score"]].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No tidal proxy data", ha="center", va="center")
    else:
        ax.scatter(sub["log_tidal_tau_proxy"], sub["tau_sensitive_score"], alpha=0.75)
        ax.set_xlabel(r"$\log_{10}$ tidal τ proxy")
        ax.set_ylabel(r"$\tau$-sensitive score")
        ax.set_title(r"$\tau$ sensitivity vs tidal proxy")
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_vs_tidal_tau_proxy.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_environment_model_improvement_bar(
    models: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """ΔAIC for τ+environment vs baseline by family."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(9, 5))

    env = models[models["model_type"] == "tau_plus_environment"].copy()
    if env.empty:
        ax.text(0.5, 0.5, "No environment models", ha="center", va="center")
    else:
        colors = env["delta_aic_vs_baseline"].apply(
            lambda d: "tab:green" if d < 0 else "tab:gray"
        )
        ax.bar(env["family"], env["delta_aic_vs_baseline"], color=colors, alpha=0.85)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_ylabel(r"$\Delta$AIC vs baseline")
        ax.set_title("Environment-augmented models (negative = better)")
        ax.tick_params(axis="x", rotation=20)

    fig.tight_layout()
    path = out_dir / "environment_model_improvement_bar.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tidal_proxy_by_host_system(
    env_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Tidal proxy distribution by host_system."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    if "host_system" not in env_df.columns:
        ax.text(0.5, 0.5, "host_system missing", ha="center", va="center")
    else:
        groups = []
        labels = []
        for host in ["MW", "M31", "Unknown"]:
            vals = env_df.loc[
                env_df["host_system"] == host, "log_tidal_tau_proxy"
            ].dropna()
            if len(vals) > 0:
                groups.append(vals.values)
                labels.append(host)
        if groups:
            ax.boxplot(groups, labels=labels, showfliers=True)
            ax.set_ylabel(r"$\log_{10}$ tidal τ proxy")
            ax.set_title("Tidal proxy by host system")
        else:
            ax.text(0.5, 0.5, "No tidal data", ha="center", va="center")

    fig.tight_layout()
    path = out_dir / "tidal_proxy_by_host_system.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_vs_pericenter(
    orbit_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score vs orbital pericenter (MW + orbit data)."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = orbit_df[["pericenter_kpc", "tau_sensitive_score", "host_system"]].dropna(
        subset=["pericenter_kpc", "tau_sensitive_score"]
    )
    sub = sub[sub.get("host_system", "MW") == "MW"] if "host_system" in sub.columns else sub
    if sub.empty:
        ax.text(0.5, 0.5, "No pericenter data", ha="center", va="center")
    else:
        ax.scatter(sub["pericenter_kpc"], sub["tau_sensitive_score"], alpha=0.75)
        ax.set_xlabel("pericenter (kpc)")
        ax.set_ylabel(r"$\tau$-sensitive score")
        ax.set_title(r"$\tau$ sensitivity vs pericenter")
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_vs_pericenter.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_vs_eccentricity(
    orbit_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score vs orbital eccentricity."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    cols = ["eccentricity", "tau_sensitive_score"]
    if "host_system" in orbit_df.columns:
        sub = orbit_df[orbit_df["host_system"] == "MW"]
    else:
        sub = orbit_df
    sub = sub[cols].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No eccentricity data", ha="center", va="center")
    else:
        ax.scatter(sub["eccentricity"], sub["tau_sensitive_score"], alpha=0.75)
        ax.set_xlabel("eccentricity")
        ax.set_ylabel(r"$\tau$-sensitive score")
        ax.set_title(r"$\tau$ sensitivity vs eccentricity")
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_vs_eccentricity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_sensitivity_vs_orbital_tidal_proxy(
    orbit_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """τ-sensitive score vs log orbital tidal proxy."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = orbit_df[["log_orbital_tidal_tau_proxy", "tau_sensitive_score"]].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No orbital tidal data", ha="center", va="center")
    else:
        ax.scatter(
            sub["log_orbital_tidal_tau_proxy"],
            sub["tau_sensitive_score"],
            alpha=0.75,
        )
        ax.set_xlabel(r"$\log_{10}$ orbital tidal τ proxy")
        ax.set_ylabel(r"$\tau$-sensitive score")
        ax.set_title(r"$\tau$ sensitivity vs orbital tidal proxy")
    fig.tight_layout()
    path = out_dir / "tau_sensitivity_vs_orbital_tidal_proxy.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_orbital_environment_model_improvement_bar(
    models: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """ΔAIC: orbital-augmented vs baseline by family."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(9, 5))

    if models.empty or "model_type" not in models.columns:
        ax.text(0.5, 0.5, "No orbital models", ha="center", va="center")
    else:
        orb = models[models["model_type"] == "tau_plus_orbital"].copy()
        if orb.empty:
            ax.text(0.5, 0.5, "No orbital-augmented fits", ha="center", va="center")
        else:
            colors = orb["delta_aic_vs_baseline"].apply(
                lambda d: "tab:green" if d < 0 else "tab:gray"
            )
            ax.bar(orb["family"], orb["delta_aic_vs_baseline"], color=colors, alpha=0.85)
            ax.axhline(0, color="k", lw=0.8)
            ax.set_ylabel(r"$\Delta$AIC vs baseline")
            ax.set_title("Orbital-augmented models (MW satellites with orbits)")
            ax.tick_params(axis="x", rotation=20)

    fig.tight_layout()
    path = out_dir / "orbital_environment_model_improvement_bar.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_orbit_bootstrap_delta_aic_hist(
    bootstrap: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Histogram of bootstrap ΔAIC(τ+orbit − τ-only) by family."""
    import matplotlib.pyplot as plt

    out_dir = Path(output_dir)
    fig, ax = plt.subplots(figsize=(8, 5))

    if bootstrap.empty or "delta_aic_orbit_vs_tau" not in bootstrap.columns:
        ax.text(0.5, 0.5, "No bootstrap data", ha="center", va="center")
    else:
        for family in bootstrap["family"].unique():
            d = bootstrap.loc[
                bootstrap["family"] == family, "delta_aic_orbit_vs_tau"
            ].dropna()
            if not d.empty:
                ax.hist(d, bins=30, alpha=0.55, label=family, density=True)
        ax.axvline(0, color="k", lw=0.8, linestyle="--")
        ax.set_xlabel(r"$\Delta$AIC (τ+orbit − τ-only)")
        ax.set_ylabel("Density")
        ax.set_title("Bootstrap orbit vs τ-only (MW satellites)")
        ax.legend(fontsize=8)

    fig.tight_layout()
    path = out_dir / "orbit_bootstrap_delta_aic_hist.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_orbit_leave_one_out_delta_aic(
    loo: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Leave-one-out ΔAIC(τ+orbit − τ-only) vs full-sample reference."""
    import matplotlib.pyplot as plt

    out_dir = Path(output_dir)
    fig, axes = plt.subplots(
        1,
        max(1, loo["family"].nunique() if not loo.empty else 1),
        figsize=(10, 4),
        squeeze=False,
    )

    if loo.empty or "delta_aic_orbit_vs_tau" not in loo.columns:
        axes[0, 0].text(0.5, 0.5, "No LOO data", ha="center", va="center")
    else:
        families = list(loo["family"].unique())
        for ax, family in zip(axes[0], families):
            sub = loo[loo["family"] == family].sort_values("delta_aic_orbit_vs_tau")
            ref = sub["full_sample_delta_aic_orbit_vs_tau"].dropna()
            ref_val = float(ref.iloc[0]) if not ref.empty else np.nan
            y = sub["delta_aic_orbit_vs_tau"].values
            labels = sub["left_out_galaxy"].astype(str).str[:12].values
            colors = ["tab:green" if v < 0 else "tab:orange" for v in y]
            ax.barh(range(len(y)), y, color=colors, alpha=0.85)
            if np.isfinite(ref_val):
                ax.axvline(ref_val, color="k", ls="--", lw=1, label="full sample")
            ax.set_yticks(range(len(labels)))
            ax.set_yticklabels(labels, fontsize=7)
            ax.axvline(0, color="gray", lw=0.6)
            ax.set_xlabel(r"$\Delta$AIC (orbit − τ)")
            ax.set_title(family)
            ax.invert_yaxis()
            if np.isfinite(ref_val):
                ax.legend(fontsize=7, loc="lower right")

    fig.suptitle("Leave-one-out: τ+orbit vs τ-only", y=1.02, fontsize=11)
    fig.tight_layout()
    path = out_dir / "orbit_leave_one_out_delta_aic.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_orbit_outlier_sensitivity(
    outlier: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """ΔAIC(τ+orbit − τ-only) vs leverage exclusion level."""
    import matplotlib.pyplot as plt

    out_dir = Path(output_dir)
    fig, ax = plt.subplots(figsize=(8, 5))

    if outlier.empty or "delta_aic_orbit_vs_tau" not in outlier.columns:
        ax.text(0.5, 0.5, "No outlier sensitivity data", ha="center", va="center")
    else:
        plot_df = outlier.copy()
        if "skipped" in plot_df.columns:
            plot_df = plot_df[~plot_df["skipped"].fillna(False)]
        order = ["full", "drop_top_1", "drop_top_2", "drop_top_3"]
        for family in plot_df["family"].unique():
            sub = plot_df[plot_df["family"] == family].copy()
            sub["exclusion_level"] = pd.Categorical(
                sub["exclusion_level"], categories=order, ordered=True
            )
            sub = sub.sort_values("exclusion_level")
            ax.plot(
                sub["exclusion_level"].astype(str),
                sub["delta_aic_orbit_vs_tau"],
                marker="o",
                label=family,
            )
        ax.axhline(0, color="k", lw=0.8, linestyle="--")
        ax.set_ylabel(r"$\Delta$AIC (τ+orbit − τ-only)")
        ax.set_xlabel("Exclusion set")
        ax.set_title("Outlier / leverage sensitivity")
        ax.tick_params(axis="x", rotation=25)
        ax.legend(fontsize=8)

    fig.tight_layout()
    path = out_dir / "orbit_outlier_sensitivity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_orbit_robustness_plots(
    robustness: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Figures for orbit-aware τ robustness checks."""
    out_dir = Path(output_dir)
    return [
        plot_orbit_bootstrap_delta_aic_hist(
            robustness.get("bootstrap", pd.DataFrame()), out_dir
        ),
        plot_orbit_leave_one_out_delta_aic(
            robustness.get("loo", pd.DataFrame()), out_dir
        ),
        plot_orbit_outlier_sensitivity(
            robustness.get("outlier", pd.DataFrame()), out_dir
        ),
    ]


def generate_orbit_plots(
    orbit_result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Generate Gaia/orbital-environment figures."""
    orbit_df = orbit_result.get("dataframe", pd.DataFrame())
    models = orbit_result.get("models", pd.DataFrame())
    out_dir = Path(output_dir)
    paths = [
        plot_tau_sensitivity_vs_pericenter(orbit_df, out_dir),
        plot_tau_sensitivity_vs_eccentricity(orbit_df, out_dir),
        plot_tau_sensitivity_vs_orbital_tidal_proxy(orbit_df, out_dir),
        plot_orbital_environment_model_improvement_bar(models, out_dir),
    ]
    if orbit_result.get("robustness") and not orbit_result["robustness"].get(
        "skipped", True
    ):
        paths.extend(
            generate_orbit_robustness_plots(orbit_result["robustness"], out_dir)
        )
    return paths


def generate_environment_plots(
    environment_result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Generate environment-aware τ figures."""
    env_df = environment_result.get("dataframe", pd.DataFrame())
    models = environment_result.get("models", pd.DataFrame())
    out_dir = Path(output_dir)
    return [
        plot_tau_sensitivity_vs_host_distance(env_df, out_dir),
        plot_tau_sensitivity_vs_tidal_tau_proxy(env_df, out_dir),
        plot_environment_model_improvement_bar(models, out_dir),
        plot_tidal_proxy_by_host_system(env_df, out_dir),
    ]


def generate_population_plots(
    population_result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Generate population separation figures."""
    merged = population_result.get("merged", pd.DataFrame())
    out_dir = Path(output_dir)
    return [
        plot_tau_sensitivity_by_ultra_faint(merged, out_dir),
        plot_tau_sensitivity_by_metallicity_group(merged, out_dir),
        plot_tau_sensitivity_by_host_group(merged, out_dir),
        plot_tau_sensitivity_vs_luminosity(merged, out_dir),
        plot_tau_sensitivity_vs_metallicity(merged, out_dir),
    ]


def generate_residual_plots(
    residual_result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Generate residual and outlier analysis figures."""
    per_galaxy = residual_result.get("per_galaxy", pd.DataFrame())
    out_dir = Path(output_dir)
    return [
        plot_tau_helped_vs_hurt_metallicity(per_galaxy, out_dir),
        plot_tau_helped_vs_hurt_velocity(per_galaxy, out_dir),
        plot_per_galaxy_residual_improvement_top20(per_galaxy, out_dir),
        plot_baseline_residual_vs_tau_residual(per_galaxy, out_dir),
    ]


def plot_replication_delta_aic_comparison(
    replication: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Bar comparison of ΔAIC (τ vs baseline) for McConnachie vs LVDB."""
    out_dir = Path(output_dir)
    fig, ax = plt.subplots(figsize=(9, 5))
    summary = replication.get("summary", pd.DataFrame())

    if summary.empty:
        ax.text(0.5, 0.5, "No replication summary", ha="center", va="center")
    else:
        plot_df = summary.copy()
        if "is_primary" in plot_df.columns:
            plot_df = plot_df.sort_values("is_primary", ascending=False)
        x = np.arange(len(plot_df))
        width = 0.35
        ref = plot_df["reference_delta_aic"].astype(float)
        lvdb = plot_df["lvdb_delta_aic"].astype(float)
        labels = plot_df["criterion"].astype(str).str.replace("secondary_", "", regex=False)
        ax.bar(x - width / 2, ref, width, label="McConnachie (reference)", alpha=0.85)
        ax.bar(x + width / 2, lvdb, width, label="LVDB (replication)", alpha=0.85)
        ax.axhline(0, color="k", lw=0.8)
        ax.axhline(-10, color="gray", ls=":", lw=0.8, label="strong threshold")
        ax.set_ylabel(r"$\Delta$AIC (τ-augmented vs baseline)")
        ax.set_title("Independent replication: ΔAIC comparison")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
        ax.legend(fontsize=8)

    fig.tight_layout()
    path = out_dir / "replication_delta_aic_comparison.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_replication_proxy_effect_comparison(
    replication: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """R² improvement (τ − baseline) for each τ proxy on the primary family."""
    out_dir = Path(output_dir)
    fig, ax = plt.subplots(figsize=(8, 5))
    ref_df = replication.get("reference_metrics", pd.DataFrame())
    lvdb_df = replication.get("lvdb_metrics", pd.DataFrame())
    rep_cfg_family = "dynamical_compactness"

    if ref_df.empty or lvdb_df.empty:
        ax.text(0.5, 0.5, "No baseline metrics", ha="center", va="center")
    else:
        proxies = ["log_Q_tau_dyn", "log_Q_tau_baryon", "log_Q_tau_combined"]
        x = np.arange(len(proxies))
        width = 0.35
        ref_dr2: list[float] = []
        lvdb_dr2: list[float] = []
        for proxy in proxies:
            mid = f"baseline_plus_{proxy}"
            base_ref = ref_df[
                (ref_df["family"] == rep_cfg_family) & (ref_df["model_id"] == "baseline")
            ]
            tau_ref = ref_df[
                (ref_df["family"] == rep_cfg_family) & (ref_df["model_id"] == mid)
            ]
            base_lv = lvdb_df[
                (lvdb_df["family"] == rep_cfg_family) & (lvdb_df["model_id"] == "baseline")
            ]
            tau_lv = lvdb_df[
                (lvdb_df["family"] == rep_cfg_family) & (lvdb_df["model_id"] == mid)
            ]
            ref_dr2.append(
                float(tau_ref.iloc[0]["r2"] - base_ref.iloc[0]["r2"])
                if not tau_ref.empty and not base_ref.empty
                else np.nan
            )
            lvdb_dr2.append(
                float(tau_lv.iloc[0]["r2"] - base_lv.iloc[0]["r2"])
                if not tau_lv.empty and not base_lv.empty
                else np.nan
            )
        ax.bar(x - width / 2, ref_dr2, width, label="McConnachie", alpha=0.85)
        ax.bar(x + width / 2, lvdb_dr2, width, label="LVDB", alpha=0.85)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(proxies, rotation=15, ha="right")
        ax.set_ylabel(r"$\Delta R^2$ (τ model − baseline)")
        ax.set_title(f"Replication: τ proxy effect ({rep_cfg_family})")
        ax.legend(fontsize=8)

    fig.tight_layout()
    path = out_dir / "replication_proxy_effect_comparison.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_lvdb_dwarf_filtering_flow(
    lvdb_filter: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Bar chart of dwarf filter flow: original → removed → retained."""
    out_dir = Path(output_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    n_orig = lvdb_filter.get("n_original", 0)
    n_removed = lvdb_filter.get("n_removed", 0)
    n_dwarf = lvdb_filter.get("n_dwarf", 0)
    n_dyn = lvdb_filter.get("n_dynamical_usable_dwarf", 0)

    labels = ["Ingested", "Removed", "Dwarf candidates", "Dyn. usable"]
    values = [n_orig, n_removed, n_dwarf, n_dyn]
    colors = ["tab:blue", "tab:orange", "tab:green", "tab:purple"]
    ax.bar(labels, values, color=colors, alpha=0.85)
    ax.set_ylabel("Row count")
    ax.set_title("LVDB dwarf-only filtering flow")
    ax.tick_params(axis="x", rotation=15)
    fig.tight_layout()
    path = out_dir / "lvdb_dwarf_filtering_flow.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_dwarf_only_replication_delta_aic(
    replication: dict[str, Any] | None,
    output_dir: str | Path,
) -> Path:
    """Compare McConnachie, unfiltered LVDB, and dwarf-only LVDB ΔAIC."""
    out_dir = Path(output_dir)
    fig, ax = plt.subplots(figsize=(8, 5))

    if replication is None:
        ax.text(0.5, 0.5, "No dwarf-only replication", ha="center", va="center")
    else:
        summary = replication.get(
            "dwarf_only_summary", replication.get("summary", pd.DataFrame())
        )
        primary = summary[summary.get("is_primary", False) == True]  # noqa: E712
        if primary.empty:
            ax.text(0.5, 0.5, "No primary replication row", ha="center", va="center")
        else:
            row = primary.iloc[0]
            labels = ["McConnachie", "LVDB unfiltered", "LVDB dwarf-only"]
            vals = [
                float(row["reference_delta_aic"]),
                float(row.get("unfiltered_lvdb_delta_aic", np.nan)),
                float(row["lvdb_delta_aic"]),
            ]
            mask = [np.isfinite(v) for v in vals]
            labels = [lab for lab, m in zip(labels, mask) if m]
            vals = [v for v, m in zip(vals, mask) if m]
            colors = ["tab:blue", "tab:gray", "tab:green"][: len(vals)]
            ax.bar(labels, vals, color=colors, alpha=0.85)
            ax.axhline(0, color="k", lw=0.8)
            ax.axhline(-10, color="gray", ls=":", lw=0.8)
            ax.set_ylabel(r"$\Delta$AIC (τ dyn. compactness)")
            ax.set_title("Dwarf-only replication vs reference")
            verdict = replication.get("dwarf_only_verdict", "")
            if verdict:
                ax.text(0.02, 0.98, verdict, transform=ax.transAxes, va="top", fontsize=9)

    fig.tight_layout()
    path = out_dir / "dwarf_only_replication_delta_aic.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_lvdb_dwarf_plots(
    lvdb_filter: dict[str, Any],
    replication: dict[str, Any] | None,
    output_dir: str | Path,
) -> list[Path]:
    """Figures for LVDB dwarf-only validation stage."""
    out_dir = Path(output_dir)
    return [
        plot_lvdb_dwarf_filtering_flow(lvdb_filter, out_dir),
        plot_dwarf_only_replication_delta_aic(replication, out_dir),
    ]


def generate_replication_plots(
    replication: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Figures for McConnachie vs LVDB replication."""
    if replication.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    return [
        plot_replication_delta_aic_comparison(replication, out_dir),
        plot_replication_proxy_effect_comparison(replication, out_dir),
    ]


def generate_baseline_plots(
    baseline_result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Generate baseline comparison figures."""
    fits = baseline_result.get("fits", [])
    metrics = baseline_result.get("metrics", pd.DataFrame())
    out_dir = Path(output_dir)
    return [
        plot_baseline_vs_tau_metallicity_residuals(fits, out_dir),
        plot_baseline_vs_tau_velocity_residuals(fits, out_dir),
        plot_tau_model_improvement_bar(metrics, out_dir),
    ]


def generate_structural_plots(
    df: pd.DataFrame,
    output_dir: str | Path,
    *,
    control_columns: list[str] | None = None,
) -> list[Path]:
    """Generate structural τ-correlation figures."""
    out_dir = Path(output_dir)
    return [
        plot_tau_combined_vs_metallicity(df, out_dir),
        plot_tau_combined_vs_luminosity(df, out_dir),
        plot_tau_combined_vs_velocity_dispersion(df, out_dir),
        plot_tau_partial_residual_metallicity(
            df, out_dir, control_columns=control_columns
        ),
    ]


def plot_mass_discrepancy_vs_tau(
    scatter_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Scatter log dynamical mass discrepancy vs log Q_tau_dyn."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    if scatter_df.empty:
        ax.text(0.5, 0.5, "No mass discrepancy data", ha="center", va="center")
    else:
        ax.scatter(
            scatter_df["log_Q_tau_dyn"],
            scatter_df["log_mass_discrepancy"],
            alpha=0.75,
            s=36,
        )
        if len(scatter_df) >= 3:
            xv = scatter_df["log_Q_tau_dyn"].astype(float).values
            yv = scatter_df["log_mass_discrepancy"].astype(float).values
            coef = np.polyfit(xv, yv, 1)
            xs = np.linspace(xv.min(), xv.max(), 50)
            ax.plot(xs, np.polyval(coef, xs), color="tab:red", lw=1.5, alpha=0.8)

    ax.set_xlabel(r"$\log_{10} Q_{\tau,\mathrm{dyn}}$")
    ax.set_ylabel(r"$\log_{10}(M_{\mathrm{dyn}}/M_*)$")
    ax.set_title("Dwarf mass discrepancy vs dynamical τ proxy")
    fig.tight_layout()
    path = out_dir / "mass_discrepancy_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_predicted_vs_observed_mass_discrepancy(
    plot_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Observed vs τ-model predicted log mass discrepancy."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(6, 6))

    if plot_df.empty:
        ax.text(0.5, 0.5, "No fitted predictions", ha="center", va="center")
    else:
        obs = plot_df["log_mass_discrepancy_obs"].astype(float)
        pred = plot_df["log_mass_discrepancy_pred"].astype(float)
        ax.scatter(obs, pred, alpha=0.75, s=36)
        lo = min(obs.min(), pred.min())
        hi = max(obs.max(), pred.max())
        ax.plot([lo, hi], [lo, hi], "k--", lw=1, alpha=0.6)

    ax.set_xlabel(r"Observed $\log_{10}(M_{\mathrm{dyn}}/M_*)$")
    ax.set_ylabel(r"Predicted (τ model)")
    ax.set_title("Mass discrepancy: τ model fit")
    ax.set_aspect("equal", adjustable="box")
    fig.tight_layout()
    path = out_dir / "predicted_vs_observed_mass_discrepancy.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_residual_mass_discrepancy_tau(
    plot_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    """Residuals of τ-augmented mass discrepancy model vs log Q_tau_dyn."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    if plot_df.empty or "log_Q_tau_dyn" not in plot_df.columns:
        ax.text(0.5, 0.5, "No residual data", ha="center", va="center")
    else:
        sub = plot_df.dropna(subset=["log_Q_tau_dyn", "residual_mass_discrepancy"])
        ax.scatter(
            sub["log_Q_tau_dyn"],
            sub["residual_mass_discrepancy"],
            alpha=0.75,
            s=36,
        )
        ax.axhline(0, color="k", lw=0.8)

    ax.set_xlabel(r"$\log_{10} Q_{\tau,\mathrm{dyn}}$")
    ax.set_ylabel(r"Residual $\log_{10}(M_{\mathrm{dyn}}/M_*)$")
    ax.set_title("τ-model residuals vs dynamical τ proxy")
    fig.tight_layout()
    path = out_dir / "residual_mass_discrepancy_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_mass_discrepancy_plots(
    result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Figures for dwarf mass discrepancy vs τ."""
    if result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    plot_df = result.get("plot_df", pd.DataFrame()).copy()
    if not plot_df.empty and "log_Q_tau_dyn" not in plot_df.columns:
        scatter = result.get("scatter_df", pd.DataFrame())
        if not scatter.empty and len(plot_df) == len(scatter):
            plot_df["log_Q_tau_dyn"] = scatter["log_Q_tau_dyn"].values
    return [
        plot_mass_discrepancy_vs_tau(result.get("scatter_df", pd.DataFrame()), out_dir),
        plot_predicted_vs_observed_mass_discrepancy(plot_df, out_dir),
        plot_residual_mass_discrepancy_tau(plot_df, out_dir),
    ]


def plot_tau_threshold_transition(
    result: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """KDE + piecewise threshold on |residual| vs Q_tau."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    sub = result.get("subplot_scatter", pd.DataFrame())
    tau_col = result.get("tau_col", "Q_tau_dyn")
    family = result.get("family", "dynamical_compactness")
    res_col = f"{family}_baseline_residual"

    if sub.empty or tau_col not in sub.columns:
        for ax in axes:
            ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        q = sub[tau_col].astype(float).values
        y = sub[res_col].abs().astype(float).values
        mask = np.isfinite(q) & np.isfinite(y)
        q, y = q[mask], y[mask]

        ax0 = axes[0]
        if len(q) >= 8:
            try:
                kde = stats.gaussian_kde(q)
                grid = np.linspace(q.min(), q.max(), 100)
                ax0.plot(grid, kde(grid), color="tab:blue", lw=2)
                ax0.fill_between(grid, kde(grid), alpha=0.2, color="tab:blue")
            except np.linalg.LinAlgError:
                ax0.hist(q, bins=20, density=True, alpha=0.6)
        ax0.set_xlabel(r"$Q_{\tau,\mathrm{dyn}}$")
        ax0.set_ylabel("KDE density")
        ax0.set_title("τ-proxy density")

        ax1 = axes[1]
        ax1.scatter(q, y, alpha=0.6, s=28, c="tab:gray")
        pw = result.get("piecewise", {})
        if pw and not pw.get("skipped", True):
            t = pw["threshold_x"]
            order = np.argsort(q)
            q_s = q[order]
            m_l = LinearRegression().fit(q[q < t].reshape(-1, 1), y[q < t])
            m_r = LinearRegression().fit(q[q >= t].reshape(-1, 1), y[q >= t])
            ax1.axvline(t, color="tab:red", ls="--", lw=1.5, label=f"threshold={t:.3g}")
            ql = q_s[q_s < t]
            qr = q_s[q_s >= t]
            if len(ql):
                ax1.plot(ql, m_l.predict(ql.reshape(-1, 1)), "tab:orange", lw=2)
            if len(qr):
                ax1.plot(qr, m_r.predict(qr.reshape(-1, 1)), "tab:green", lw=2)
        model = LinearRegression().fit(q.reshape(-1, 1), y)
        xs = np.linspace(q.min(), q.max(), 50)
        ax1.plot(xs, model.predict(xs.reshape(-1, 1)), "k:", lw=1, alpha=0.7, label="single line")
        ax1.set_xlabel(r"$Q_{\tau,\mathrm{dyn}}$")
        ax1.set_ylabel(r"$|$baseline residual$|$")
        ax1.set_title("Piecewise vs single-line |residual|")
        ax1.legend(loc="best", fontsize=8)

    fig.suptitle("τ-threshold transition structure", fontsize=11)
    fig.tight_layout()
    path = out_dir / "tau_threshold_transition.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_residual_scatter_vs_tau(
    result: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Rolling variance of |residual| along Q_tau."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    roll = result.get("rolling_residual", pd.DataFrame())
    if roll.empty:
        ax.text(0.5, 0.5, "Insufficient data for rolling residual", ha="center", va="center")
    else:
        ax.scatter(roll.iloc[:, 0], roll.iloc[:, 1], alpha=0.35, s=24, label="|residual|")
        ax.plot(
            roll.iloc[:, 0],
            roll["rolling_std"],
            color="tab:red",
            lw=2,
            label="rolling std",
        )
        ax.legend(loc="best")

    ax.set_xlabel(r"$Q_{\tau,\mathrm{dyn}}$")
    ax.set_ylabel(r"$|$baseline residual$|$ / rolling std")
    ax.set_title("Residual scatter vs τ (rolling variance)")
    fig.tight_layout()
    path = out_dir / "residual_scatter_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_metallicity_scatter_vs_tau(
    result: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Rolling metallicity scatter along Q_tau."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    roll = result.get("rolling_metallicity", pd.DataFrame())
    if roll.empty:
        ax.text(0.5, 0.5, "No metallicity rolling data", ha="center", va="center")
    else:
        tau_col = roll.columns[0]
        ax.scatter(roll[tau_col], roll.iloc[:, 1], alpha=0.35, s=24)
        ax.plot(roll[tau_col], roll["rolling_std"], color="tab:purple", lw=2)

    ax.set_xlabel(r"$Q_{\tau,\mathrm{dyn}}$")
    ax.set_ylabel("[Fe/H] / rolling std")
    ax.set_title("Metallicity scatter vs τ")
    fig.tight_layout()
    path = out_dir / "metallicity_scatter_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_dwarf_fragility_vs_tau(
    result: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Fragile vs non-fragile dwarfs along τ percentile."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    sub = result.get("subplot_scatter", pd.DataFrame())
    tau_col = result.get("tau_col", "Q_tau_dyn")
    if sub.empty or "is_fragile" not in sub.columns:
        ax.text(0.5, 0.5, "No fragility data", ha="center", va="center")
    else:
        for fragile, label, color in (
            (True, "fragile", "tab:red"),
            (False, "non-fragile", "tab:blue"),
        ):
            mask = sub["is_fragile"] == fragile  # noqa: E712
            ax.scatter(
                sub.loc[mask, tau_col],
                sub.loc[mask, "tau_percentile"],
                alpha=0.7,
                s=36,
                label=label,
                c=color,
            )
        ax.legend(loc="best")

    ax.set_xlabel(r"$Q_{\tau,\mathrm{dyn}}$")
    ax.set_ylabel("τ percentile rank")
    ax.set_title("Dwarf fragility vs τ proxy")
    fig.tight_layout()
    path = out_dir / "dwarf_fragility_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_threshold_plots(
    result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Figures for τ-threshold emergence analysis."""
    if result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    return [
        plot_tau_threshold_transition(result, out_dir),
        plot_residual_scatter_vs_tau(result, out_dir),
        plot_metallicity_scatter_vs_tau(result, out_dir),
        plot_dwarf_fragility_vs_tau(result, out_dir),
    ]


def plot_tau_mass_fraction_vs_stellar_mass(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = df[["stellar_mass_msun", "tau_mass_fraction"]].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.scatter(sub["stellar_mass_msun"], sub["tau_mass_fraction"], alpha=0.75, s=32)
        ax.set_xscale("log")
    ax.set_xlabel(r"$M_*$ (M☉)")
    ax.set_ylabel(r"$M_{\tau,\mathrm{eff}} / M_{\mathrm{dyn,1/2}}$")
    ax.set_title("τ mass fraction vs stellar mass")
    fig.tight_layout()
    path = out_dir / "tau_mass_fraction_vs_stellar_mass.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_to_stellar_ratio_vs_luminosity(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    if "luminosity_lsun" not in df.columns:
        ax.text(0.5, 0.5, "luminosity_lsun missing", ha="center", va="center")
    else:
        sub = df[["luminosity_lsun", "tau_to_stellar_ratio"]].dropna()
        if sub.empty:
            ax.text(0.5, 0.5, "No data", ha="center", va="center")
        else:
            ax.scatter(sub["luminosity_lsun"], sub["tau_to_stellar_ratio"], alpha=0.75, s=32)
            ax.set_xscale("log")
            ax.set_yscale("log")
    ax.set_xlabel(r"$L$ (L☉)")
    ax.set_ylabel(r"$M_{\tau,\mathrm{eff}} / M_*$")
    ax.set_title("τ-to-stellar mass ratio vs luminosity")
    fig.tight_layout()
    path = out_dir / "tau_to_stellar_ratio_vs_luminosity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_a_tau_eff_vs_radius(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = df[["half_light_radius_pc", "a_tau_eff_kms2"]].dropna()
    if sub.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.scatter(sub["half_light_radius_pc"], sub["a_tau_eff_kms2"], alpha=0.75, s=32)
        ax.set_xscale("log")
        ax.set_yscale("log")
    ax.set_xlabel(r"$R_{1/2}$ (pc)")
    ax.set_ylabel(r"$a_{\tau,\mathrm{eff}}$ [(km/s)²]")
    ax.set_title("Effective τ acceleration vs half-light radius")
    fig.tight_layout()
    path = out_dir / "a_tau_eff_vs_radius.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_dominant_top20(
    rankings: pd.DataFrame,
    output_dir: str | Path,
    *,
    top_n: int = 20,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, axes = plt.subplots(1, 3, figsize=(12, 5))

    specs = [
        ("by_tau_mass_fraction", "tau_mass_fraction", "τ mass fraction"),
        ("by_tau_to_stellar_ratio", "tau_to_stellar_ratio", "Mτ / M*"),
        ("by_a_tau_eff", "a_tau_eff_kms2", r"$a_{\tau}$ [(km/s)²]"),
    ]
    for ax, (rtype, col, title) in zip(axes, specs):
        sub = rankings[rankings["rank_type"] == rtype].sort_values("rank").head(top_n)
        if sub.empty or col not in sub.columns:
            ax.text(0.5, 0.5, "No rankings", ha="center", va="center")
            continue
        names = sub["galaxy_name"].astype(str).str.slice(0, 14)
        vals = sub[col].astype(float)
        ax.barh(range(len(vals)), vals, color="tab:purple", alpha=0.8)
        ax.set_yticks(range(len(vals)))
        ax.set_yticklabels(names, fontsize=7)
        ax.invert_yaxis()
        ax.set_xlabel(title)
        ax.set_title(f"Top {len(vals)}: {title}")

    fig.suptitle("τ-dominant dwarf galaxies", fontsize=11)
    fig.tight_layout()
    path = out_dir / "tau_dominant_top20.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_tau_reconstruction_plots(
    result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    if result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    df = result.get("reconstructed", pd.DataFrame())
    rankings = result.get("rankings", pd.DataFrame())
    top_n = int(result.get("top_n", 20))
    return [
        plot_tau_mass_fraction_vs_stellar_mass(df, out_dir),
        plot_tau_to_stellar_ratio_vs_luminosity(df, out_dir),
        plot_a_tau_eff_vs_radius(df, out_dir),
        plot_tau_dominant_top20(rankings, out_dir, top_n=top_n),
    ]


def plot_tau_mass_fraction_distribution(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    vals = df["tau_mass_fraction"].dropna() if "tau_mass_fraction" in df.columns else pd.Series()
    if vals.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.hist(vals, bins=25, color="tab:blue", alpha=0.75, edgecolor="white")
        ax.axvline(0.9, color="tab:red", ls="--", lw=1.2, label="τ-dominated (0.9)")
        ax.axvline(0.99, color="tab:orange", ls=":", lw=1.2, label="extreme (0.99)")
        ax.legend(loc="best", fontsize=8)
    ax.set_xlabel(r"$M_{\tau,\mathrm{eff}} / M_{\mathrm{dyn,1/2}}$")
    ax.set_ylabel("Count")
    ax.set_title("τ mass fraction distribution")
    fig.tight_layout()
    path = out_dir / "tau_mass_fraction_distribution.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_to_stellar_ratio_distribution(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    vals = df["tau_to_stellar_ratio"].dropna() if "tau_to_stellar_ratio" in df.columns else pd.Series()
    if vals.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.hist(np.log10(vals.clip(lower=1e-6)), bins=25, color="tab:purple", alpha=0.75)
        ax.set_xlabel(r"$\log_{10}(M_{\tau,\mathrm{eff}} / M_*)$")
    ax.set_ylabel("Count")
    ax.set_title("τ-to-stellar mass ratio distribution")
    fig.tight_layout()
    path = out_dir / "tau_to_stellar_ratio_distribution.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_dominance_vs_metallicity(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    if "metallicity_feh" not in df.columns:
        ax.text(0.5, 0.5, "metallicity missing", ha="center", va="center")
    else:
        sub = df.dropna(subset=["metallicity_feh", "tau_mass_fraction"])
        dom = sub["tau_dominated"] == True if "tau_dominated" in sub.columns else pd.Series(False, index=sub.index)  # noqa: E712
        ax.scatter(
            sub.loc[~dom, "metallicity_feh"],
            sub.loc[~dom, "tau_mass_fraction"],
            alpha=0.5,
            s=28,
            label="other",
            c="tab:gray",
        )
        ax.scatter(
            sub.loc[dom, "metallicity_feh"],
            sub.loc[dom, "tau_mass_fraction"],
            alpha=0.8,
            s=40,
            label="τ-dominated",
            c="tab:red",
        )
        ax.legend(loc="best")
    ax.set_xlabel("[Fe/H]")
    ax.set_ylabel(r"$\tau$ mass fraction")
    ax.set_title("τ dominance vs metallicity")
    fig.tight_layout()
    path = out_dir / "tau_dominance_vs_metallicity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_dominance_vs_luminosity(
    df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    if "luminosity_lsun" not in df.columns:
        ax.text(0.5, 0.5, "luminosity missing", ha="center", va="center")
    else:
        sub = df.dropna(subset=["luminosity_lsun", "tau_mass_fraction"])
        dom = sub["tau_dominated"] == True if "tau_dominated" in sub.columns else pd.Series(False, index=sub.index)  # noqa: E712
        ax.scatter(
            sub.loc[~dom, "luminosity_lsun"],
            sub.loc[~dom, "tau_mass_fraction"],
            alpha=0.5,
            s=28,
            c="tab:gray",
            label="other",
        )
        ax.scatter(
            sub.loc[dom, "luminosity_lsun"],
            sub.loc[dom, "tau_mass_fraction"],
            alpha=0.8,
            s=40,
            c="tab:red",
            label="τ-dominated",
        )
        ax.set_xscale("log")
        ax.legend(loc="best")
    ax.set_xlabel(r"$L$ (L☉)")
    ax.set_ylabel(r"$\tau$ mass fraction")
    ax.set_title("τ dominance vs luminosity")
    fig.tight_layout()
    path = out_dir / "tau_dominance_vs_luminosity.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_dominance_anomaly_counts(
    anomalies: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(8, 5))
    cols = [
        "ultra_faint_tau_dominant",
        "diffuse_tau_dominant",
        "low_metallicity_tau_dominant",
        "high_dispersion_tau_dominant",
        "environment_sensitive_tau_dominant",
    ]
    if anomalies.empty:
        ax.text(0.5, 0.5, "No anomaly links", ha="center", va="center")
    else:
        present = [c for c in cols if c in anomalies.columns]
        counts = [int(anomalies[c].sum()) for c in present]
        labels = [c.replace("_tau_dominant", "").replace("_", " ") for c in present]
        x = np.arange(len(labels))
        ax.bar(x, counts, color="tab:orange", alpha=0.85)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=30, ha="right")
    ax.set_ylabel("τ-dominated galaxies")
    ax.set_title("Anomaly category counts (τ-dominated sample)")
    fig.tight_layout()
    path = out_dir / "tau_dominance_anomaly_counts.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_tau_dominance_plots(
    result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    if result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    df = result.get("classified", pd.DataFrame())
    anomalies = result.get("anomalies", pd.DataFrame())
    return [
        plot_tau_mass_fraction_distribution(df, out_dir),
        plot_tau_to_stellar_ratio_distribution(df, out_dir),
        plot_tau_dominance_vs_metallicity(df, out_dir),
        plot_tau_dominance_vs_luminosity(df, out_dir),
        plot_tau_dominance_anomaly_counts(anomalies, out_dir),
    ]


def plot_tau_anomaly_enrichment_bar(
    enrich_df: pd.DataFrame,
    output_dir: str | Path,
    *,
    dataset: str = "",
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(9, 5))

    sub = enrich_df
    if dataset and "dataset" in enrich_df.columns:
        sub = enrich_df[enrich_df["dataset"] == dataset]
    if "top_k" in sub.columns:
        k_use = 20 if (sub["top_k"] == 20).any() else int(sub["top_k"].max())
        sub = sub[sub["top_k"] == k_use]

    if sub.empty:
        ax.text(0.5, 0.5, "No enrichment data", ha="center", va="center")
    else:
        labels = [r.replace("anomaly_", "") for r in sub["anomaly_label"]]
        vals = sub["enrichment_ratio"].astype(float)
        colors = ["tab:green" if v > 1 else "tab:gray" for v in vals]
        ax.bar(labels, vals, color=colors, alpha=0.85)
        ax.axhline(1.0, color="k", ls="--", lw=0.8)
        ax.set_xticklabels(labels, rotation=35, ha="right")

    ax.set_ylabel("Enrichment (top-20 τ/stellar vs sample rate)")
    ax.set_title("τ-rank anomaly enrichment")
    fig.tight_layout()
    path = out_dir / "tau_anomaly_enrichment_bar.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_tau_dominance_vs_anomaly_score(
    frame: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    if frame.empty or "anomaly_score" not in frame.columns:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        sub = frame.dropna(subset=["tau_mass_fraction", "anomaly_score"])
        sc = ax.scatter(
            sub["tau_mass_fraction"],
            sub["anomaly_score"],
            c=sub.get("tau_to_stellar_ratio", 1),
            cmap="viridis",
            alpha=0.75,
            s=36,
        )
        plt.colorbar(sc, ax=ax, label=r"$M_\tau/M_*$")
    ax.set_xlabel(r"$\tau$ mass fraction")
    ax.set_ylabel("Anomaly score (count of flags)")
    ax.set_title("τ dominance vs composite anomaly score")
    fig.tight_layout()
    path = out_dir / "tau_dominance_vs_anomaly_score.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_anomaly_prediction_auc(
    pred_df: pd.DataFrame,
    output_dir: str | Path,
    *,
    dataset: str = "",
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(9, 5))

    sub = pred_df[pred_df["model_id"].isin(["baseline", "tau_dominance"])]
    if dataset and "dataset" in sub.columns:
        sub = sub[sub["dataset"] == dataset]

    if sub.empty:
        ax.text(0.5, 0.5, "No prediction results", ha="center", va="center")
    else:
        labels = sub["anomaly_label"].unique()
        x = np.arange(len(labels))
        w = 0.35
        for i, mid in enumerate(["baseline", "tau_dominance"]):
            msub = sub[sub["model_id"] == mid]
            aucs = [msub[msub["anomaly_label"] == lab]["roc_auc"].iloc[0]
                    if len(msub[msub["anomaly_label"] == lab]) else np.nan
                    for lab in labels]
            ax.bar(x + (i - 0.5) * w, aucs, width=w, label=mid, alpha=0.85)

        ax.set_xticks(x)
        ax.set_xticklabels([l.replace("anomaly_", "") for l in labels], rotation=35, ha="right")
        ax.set_ylim(0, 1.05)
        ax.legend(loc="best")
        ax.axhline(0.5, color="k", ls=":", lw=0.6)

    ax.set_ylabel("ROC AUC")
    ax.set_title("Anomaly prediction: baseline vs τ-dominance")
    fig.tight_layout()
    path = out_dir / "anomaly_prediction_auc.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_anomaly_prediction_plots(
    result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    if result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    ds = result.get("dataset", "")
    return [
        plot_tau_anomaly_enrichment_bar(
            result.get("enrichment", pd.DataFrame()), out_dir, dataset=ds
        ),
        plot_tau_dominance_vs_anomaly_score(result.get("frame", pd.DataFrame()), out_dir),
        plot_anomaly_prediction_auc(
            result.get("prediction", pd.DataFrame()), out_dir, dataset=ds
        ),
    ]


def plot_diversity_sigma_residual_vs_tau(
    frame: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    sub = frame.dropna(subset=["sigma_residual_at_fixed_mass", "tau_mass_fraction"])
    if sub.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.scatter(
            sub["tau_mass_fraction"],
            sub["sigma_residual_at_fixed_mass"],
            alpha=0.7,
            s=32,
        )
        ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel(r"$\tau$ mass fraction")
    ax.set_ylabel(r"$\sigma$ residual at fixed $M_*$")
    ax.set_title("Diversity: velocity scatter vs τ")
    fig.tight_layout()
    path = out_dir / "diversity_sigma_residual_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_diversity_mass_discrepancy_residual_vs_tau(
    frame: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    col = "mass_discrepancy_residual_at_fixed_mass"
    sub = frame.dropna(subset=[col, "log_tau_to_stellar_ratio"])
    if sub.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.scatter(
            sub["log_tau_to_stellar_ratio"],
            sub[col],
            alpha=0.7,
            s=32,
        )
        ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel(r"$\log_{10}(M_\tau/M_*)$")
    ax.set_ylabel(r"$\log M_{\mathrm{dyn}}/M_*$ residual")
    ax.set_title("Diversity: mass discrepancy residual vs τ")
    fig.tight_layout()
    path = out_dir / "diversity_mass_discrepancy_residual_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_matched_pair_delta_sigma_vs_delta_tau(
    pairs_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    if pairs_df.empty:
        ax.text(0.5, 0.5, "No matched pairs", ha="center", va="center")
    else:
        sub = pairs_df.dropna(subset=["delta_tau_to_stellar_ratio", "delta_sigma"])
        ax.scatter(
            sub["delta_tau_to_stellar_ratio"].abs(),
            sub["delta_sigma"].abs(),
            alpha=0.5,
            s=24,
        )
    ax.set_xlabel(r"$|\Delta (M_\tau/M_*)|$")
    ax.set_ylabel(r"$|\Delta \sigma|$")
    ax.set_title("Matched pairs: dynamical diversity vs τ difference")
    fig.tight_layout()
    path = out_dir / "matched_pair_delta_sigma_vs_delta_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_diversity_tau_environment_plane(
    frame: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    xcol = "host_distance_kpc" if "host_distance_kpc" in frame.columns else None
    ycol = "pericenter_kpc" if "pericenter_kpc" in frame.columns else None
    if xcol is None or ycol is None:
        ax.text(0.5, 0.5, "Orbit/host columns missing", ha="center", va="center")
    else:
        sub = frame.dropna(subset=[xcol, ycol, "tau_mass_fraction"])
        if sub.empty:
            ax.text(0.5, 0.5, "No data", ha="center", va="center")
        else:
            sc = ax.scatter(
                sub[xcol],
                sub[ycol],
                c=sub["tau_mass_fraction"],
                cmap="plasma",
                alpha=0.75,
                s=40,
            )
            plt.colorbar(sc, ax=ax, label=r"$\tau$ mass fraction")
    ax.set_xlabel("Host distance (kpc)")
    ax.set_ylabel("Pericenter (kpc)")
    ax.set_title("τ–environment plane")
    fig.tight_layout()
    path = out_dir / "diversity_tau_environment_plane.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_metallicity_residual_vs_tau(
    frame: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    col = "metallicity_residual_at_fixed_mass"
    sub = frame.dropna(subset=[col, "tau_mass_fraction"])
    if sub.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center")
    else:
        ax.scatter(sub["tau_mass_fraction"], sub[col], alpha=0.7, s=32)
        ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel(r"$\tau$ mass fraction")
    ax.set_ylabel(r"[Fe/H] residual at fixed $M_*$")
    ax.set_title("Metallicity residual vs τ")
    fig.tight_layout()
    path = out_dir / "metallicity_residual_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_matched_pair_delta_metallicity_vs_delta_tau(
    pairs_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    if pairs_df.empty:
        ax.text(0.5, 0.5, "No matched pairs", ha="center", va="center")
    else:
        sub = pairs_df.dropna(subset=["delta_tau_to_stellar_ratio", "delta_metallicity"])
        ax.scatter(
            sub["delta_tau_to_stellar_ratio"].abs(),
            sub["delta_metallicity"].abs(),
            alpha=0.5,
            s=24,
        )
    ax.set_xlabel(r"$|\Delta (M_\tau/M_*)|$")
    ax.set_ylabel(r"$|\Delta [\mathrm{Fe/H}]|$")
    ax.set_title("Matched pairs: metallicity vs τ difference")
    fig.tight_layout()
    path = out_dir / "matched_pair_delta_metallicity_vs_delta_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_nonkinematic_tau_model_improvement(
    models_df: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(8, 5))
    if models_df.empty or "status" in models_df.columns:
        ax.text(0.5, 0.5, "No model results", ha="center", va="center")
    else:
        sub = models_df[
            models_df["model_id"].isin(["intercept_only", "tau_model", "tau_plus_environment"])
        ].copy()
        if sub.empty:
            ax.text(0.5, 0.5, "No model results", ha="center", va="center")
        else:
            sub["label"] = (
                sub["residual_target"].str.replace("metallicity_residual_", "", regex=False)
                + "\n"
                + sub["model_id"]
            )
            colors = sub["model_id"].map(
                {
                    "intercept_only": "tab:gray",
                    "tau_model": "tab:blue",
                    "tau_plus_environment": "tab:green",
                }
            )
            y = pd.to_numeric(sub["delta_aic_vs_intercept"], errors="coerce").fillna(0)
            ax.barh(range(len(sub)), y, color=colors)
            ax.set_yticks(range(len(sub)))
            ax.set_yticklabels(sub["label"], fontsize=8)
            ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel(r"$\Delta$AIC vs intercept-only")
    ax.set_title("Non-kinematic: τ model improvement")
    fig.tight_layout()
    path = out_dir / "nonkinematic_tau_model_improvement.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_metallicity_tau_environment_plane(
    frame: pd.DataFrame,
    output_dir: str | Path,
) -> Path:
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))
    xcol = "host_distance_kpc" if "host_distance_kpc" in frame.columns else None
    ycol = "pericenter_kpc" if "pericenter_kpc" in frame.columns else None
    ccol = "metallicity_residual_at_fixed_mass"
    if xcol is None or ycol is None or ccol not in frame.columns:
        ax.text(0.5, 0.5, "Orbit/metallicity columns missing", ha="center", va="center")
    else:
        sub = frame.dropna(subset=[xcol, ycol, ccol])
        if sub.empty:
            ax.text(0.5, 0.5, "No data", ha="center", va="center")
        else:
            sc = ax.scatter(sub[xcol], sub[ycol], c=sub[ccol], cmap="coolwarm", alpha=0.75, s=40)
            plt.colorbar(sc, ax=ax, label=r"[Fe/H] residual")
    ax.set_xlabel("Host distance (kpc)")
    ax.set_ylabel("Pericenter (kpc)")
    ax.set_title("Metallicity residual in τ–environment plane")
    fig.tight_layout()
    path = out_dir / "metallicity_tau_environment_plane.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_nonkinematic_plots(
    result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    if result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    frame = result.get("frame", pd.DataFrame())
    pairs = result.get("pairs", pd.DataFrame())
    models = result.get("models", pd.DataFrame())
    return [
        plot_metallicity_residual_vs_tau(frame, out_dir),
        plot_matched_pair_delta_metallicity_vs_delta_tau(pairs, out_dir),
        plot_nonkinematic_tau_model_improvement(models, out_dir),
        plot_metallicity_tau_environment_plane(frame, out_dir),
    ]


def generate_diversity_plots(
    result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    if result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    frame = result.get("frame", pd.DataFrame())
    pairs = result.get("pairs", pd.DataFrame())
    return [
        plot_diversity_sigma_residual_vs_tau(frame, out_dir),
        plot_diversity_mass_discrepancy_residual_vs_tau(frame, out_dir),
        plot_matched_pair_delta_sigma_vs_delta_tau(pairs, out_dir),
        plot_diversity_tau_environment_plane(frame, out_dir),
    ]


def plot_null_shuffle_tau_delta_aic_hist(
    null_result: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Histogram of shuffled-τ ΔAIC with real τ improvement marked."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(7, 5))

    shuffle_df = null_result.get("shuffle", pd.DataFrame())
    summary = null_result.get("shuffle_summary", {})
    if shuffle_df.empty:
        ax.text(0.5, 0.5, "No shuffle null results", ha="center", va="center")
    else:
        iters = shuffle_df[
            (shuffle_df["test_type"] == "shuffle_tau")
            & (shuffle_df["iteration"] >= 0)
        ]
        null_vals = iters["delta_aic"].dropna().values
        real = summary.get("real_delta_aic", np.nan)
        ax.hist(null_vals, bins=40, color="tab:gray", alpha=0.75, label="shuffled τ")
        if np.isfinite(real):
            ax.axvline(real, color="tab:red", lw=2, label=f"real τ (ΔAIC={real:.1f})")
        p_val = summary.get("p_empirical", np.nan)
        if np.isfinite(p_val):
            ax.text(
                0.98,
                0.98,
                f"p_empirical={p_val:.3g}",
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=9,
            )
        ax.legend(loc="best")

    ax.set_xlabel(r"$\Delta$AIC (baseline + shuffled τ)")
    ax.set_ylabel("Count")
    ax.set_title("Null test: label-shuffled dynamical τ proxy")
    fig.tight_layout()
    path = out_dir / "null_shuffle_tau_delta_aic_hist.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_null_random_proxy_delta_aic_hist(
    null_result: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Overlaid histograms of fake-proxy ΔAIC nulls vs real τ."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(8, 5))

    random_df = null_result.get("random", pd.DataFrame())
    summaries = null_result.get("random_summaries", [])
    if random_df.empty:
        ax.text(0.5, 0.5, "No random-proxy null results", ha="center", va="center")
    else:
        iters = random_df[
            (random_df["test_type"] == "random_proxy")
            & (random_df["iteration"] >= 0)
        ]
        real = (
            float(iters["real_delta_aic"].iloc[0])
            if not iters.empty and "real_delta_aic" in iters.columns
            else np.nan
        )
        colors = plt.cm.tab10(np.linspace(0, 1, max(len(summaries), 1)))
        for idx, summ in enumerate(summaries):
            variant = summ["variant"]
            sub = iters[iters["variant"] == variant]
            if sub.empty:
                continue
            ax.hist(
                sub["delta_aic"].dropna(),
                bins=30,
                alpha=0.35,
                color=colors[idx % len(colors)],
                label=variant,
            )
        if np.isfinite(real):
            ax.axvline(real, color="tab:red", lw=2, label=f"real τ (ΔAIC={real:.1f})")

    ax.set_xlabel(r"$\Delta$AIC (baseline + fake proxy)")
    ax.set_ylabel("Count")
    ax.set_title("Null test: random and permuted fake proxies")
    ax.legend(loc="best", fontsize=7)
    fig.tight_layout()
    path = out_dir / "null_random_proxy_delta_aic_hist.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_dimensional_controls_vs_tau(
    null_result: dict[str, Any],
    output_dir: str | Path,
) -> Path:
    """Bar comparison of dimensional controls vs real τ ΔAIC."""
    out_dir = Path(output_dir)
    _ensure_dir(out_dir)
    fig, ax = plt.subplots(figsize=(8, 5))

    dim_df = null_result.get("dimensional", pd.DataFrame())
    if dim_df.empty:
        ax.text(0.5, 0.5, "No dimensional control results", ha="center", va="center")
    else:
        real = float(dim_df["real_tau_delta_aic"].iloc[0])
        names = dim_df["control_name"].tolist()
        vals = dim_df["delta_aic"].astype(float).tolist()
        x = np.arange(len(names))
        ax.bar(x, vals, color="tab:blue", alpha=0.8, label="dimensional control")
        if np.isfinite(real):
            ax.axhline(real, color="tab:red", lw=2, label=f"real τ (ΔAIC={real:.1f})")
        ax.set_xticks(x)
        ax.set_xticklabels(names, rotation=35, ha="right")
        ax.legend(loc="best")

    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylabel(r"$\Delta$AIC")
    ax.set_title("Dimensional scaling controls vs τ")
    fig.tight_layout()
    path = out_dir / "dimensional_controls_vs_tau.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def generate_null_plots(
    null_result: dict[str, Any],
    output_dir: str | Path,
) -> list[Path]:
    """Figures for null and falsification tests."""
    if null_result.get("skipped", True):
        return []
    out_dir = Path(output_dir)
    return [
        plot_null_shuffle_tau_delta_aic_hist(null_result, out_dir),
        plot_null_random_proxy_delta_aic_hist(null_result, out_dir),
        plot_dimensional_controls_vs_tau(null_result, out_dir),
    ]


def generate_all_plots(
    df: pd.DataFrame,
    output_dir: str | Path,
    proxy_columns: list[str],
    target_column: str = "is_visible",
) -> list[Path]:
    """Generate and save all standard pipeline figures."""
    out_dir = Path(output_dir)
    paths = [
        plot_visibility_vs_Q_tau_dyn(df, out_dir, target_column=target_column),
        plot_metallicity_vs_Q_tau_combined(df, out_dir),
        plot_velocity_dispersion_vs_radius(df, out_dir),
    ]
    corr_cols = list(proxy_columns) + [target_column] if target_column in df.columns else list(proxy_columns)
    paths.append(plot_correlation_matrix(df, corr_cols, out_dir))
    return paths
