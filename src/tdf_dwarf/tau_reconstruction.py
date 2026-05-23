"""Per-galaxy effective τ reconstruction from dwarf dynamics."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from tdf_dwarf.environment import estimate_host_distance_proxy
from tdf_dwarf.mass_discrepancy import wolf_mass_msun
from tdf_dwarf.structural_analysis import safe_log10

logger = logging.getLogger(__name__)

NAME_COLUMN = "galaxy_name"
WOLF_FACTOR_DEFAULT = 580.0
G_PC_MSUN_KMS2_DEFAULT = 4.30091e-3
MIN_RADIUS_PC = 1.0
MIN_STELLAR_MASS_MSUN = 1.0
TOP_N_DEFAULT = 20

COMPARE_VARIABLES = [
    "stellar_mass_msun",
    "luminosity_lsun",
    "metallicity_feh",
    "half_light_radius_pc",
    "velocity_dispersion_kms",
    "Q_tau_dyn",
    "host_distance_kpc",
]

TAU_METRICS = [
    "tau_mass_fraction",
    "tau_to_stellar_ratio",
    "a_tau_eff_kms2",
]


def reconstruct_tau_per_galaxy(
    df: pd.DataFrame,
    *,
    wolf_factor: float = WOLF_FACTOR_DEFAULT,
    g_pc_msun_kms2: float = G_PC_MSUN_KMS2_DEFAULT,
) -> pd.DataFrame:
    """
    Reconstruct effective τ mass and acceleration per galaxy.

    sigma_obs^2 = sigma_bar^2 + sigma_tau^2  =>  M_tau_eff = max(M_dyn - M_bar, 0).
    """
    out = df.copy()
    rh = pd.to_numeric(out.get("half_light_radius_pc"), errors="coerce")
    if "half_light_radius_pc" in out.columns:
        out["half_light_radius_pc"] = np.maximum(rh, MIN_RADIUS_PC)
        rh = out["half_light_radius_pc"]

    sigma = pd.to_numeric(out.get("velocity_dispersion_kms"), errors="coerce")
    m_bar = pd.to_numeric(out.get("stellar_mass_msun"), errors="coerce").clip(
        lower=MIN_STELLAR_MASS_MSUN
    )

    m_dyn = wolf_mass_msun(rh, sigma, factor=wolf_factor)
    m_tau = (m_dyn - m_bar).clip(lower=0.0)

    out["M_dyn_half_msun"] = m_dyn
    out["M_bar_msun"] = m_bar
    out["M_tau_eff_msun"] = m_tau

    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(m_dyn > 0, m_tau / m_dyn, np.nan)
    out["tau_mass_fraction"] = np.clip(frac, 0.0, 1.0)
    out["tau_to_stellar_ratio"] = m_tau / m_bar

    rh_safe = rh.clip(lower=MIN_RADIUS_PC)
    out["a_tau_eff_kms2"] = g_pc_msun_kms2 * m_tau / (rh_safe**2)
    out["a_tau_eff_kms2_per_pc"] = out["a_tau_eff_kms2"] / rh_safe

    out["log_M_tau_eff"] = safe_log10(m_tau)
    out["log_tau_to_stellar_ratio"] = safe_log10(out["tau_to_stellar_ratio"])
    out["log_a_tau_eff"] = safe_log10(out["a_tau_eff_kms2"])

    return out


def tau_profile_family(
    df: pd.DataFrame,
    *,
    power_law_index: float = 2.0,
    core_fraction: float = 0.5,
) -> pd.DataFrame:
    """
    One-point enclosed τ mass at R_half for simple profile families.

    Families (half-light estimates only, not full radial grids):
    - constant_tau_core: all M_tau_eff within r < R_half
    - power_law_tau: enclosed fraction ~ (3-gamma)/(3-gamma) scaling at R_half
    - cored_tau: Burkert-like core; ~50% of mass within 0.5 R_half by default
    """
    out = df.copy()
    m_tau = pd.to_numeric(out.get("M_tau_eff_msun"), errors="coerce")
    rh = pd.to_numeric(out.get("half_light_radius_pc"), errors="coerce").clip(
        lower=MIN_RADIUS_PC
    )

    out["tau_profile_constant_core_msun"] = m_tau

    gamma = float(power_law_index)
    enc_frac = (3.0 - gamma) / 3.0 if gamma < 3.0 else 0.5
    enc_frac = float(np.clip(enc_frac, 0.2, 1.0))
    out["tau_profile_powerlaw_msun"] = m_tau * enc_frac
    out["tau_profile_powerlaw_index"] = gamma

    r_c = rh * float(core_fraction)
    x = rh / r_c.replace(0, np.nan)
    burkert_frac = (np.log1p(x) - x / (1.0 + x)).clip(0.05, 1.0)
    out["tau_profile_cored_msun"] = m_tau * burkert_frac
    out["tau_profile_core_radius_pc"] = r_c

    families = ["constant_tau_core", "power_law_tau", "cored_tau"]
    out["tau_profile_family_best"] = np.where(
        m_tau > 0,
        "constant_tau_core",
        "",
    )
    return out


def _correlate_pair(x: pd.Series, y: pd.Series, min_n: int = 5) -> dict[str, Any] | None:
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


def compare_tau_to_standard_dm(df: pd.DataFrame) -> pd.DataFrame:
    """Correlate τ reconstruction metrics with baryonic and proxy variables."""
    rows: list[dict[str, Any]] = []
    work = df.copy()
    if "host_distance_kpc" not in work.columns:
        work = estimate_host_distance_proxy(work)

    for tau_metric in TAU_METRICS:
        if tau_metric not in work.columns:
            continue
        y = work[tau_metric]
        for var in COMPARE_VARIABLES:
            if var not in work.columns:
                continue
            result = _correlate_pair(work[var], y)
            if result is None:
                continue
            rows.append(
                {
                    "tau_metric": tau_metric,
                    "variable": var,
                    **result,
                }
            )

    return pd.DataFrame(rows)


def rank_tau_dominant_dwarfs(
    df: pd.DataFrame,
    *,
    top_n: int = TOP_N_DEFAULT,
) -> pd.DataFrame:
    """Top galaxies by τ mass fraction, τ/stellar ratio, and effective acceleration."""
    if NAME_COLUMN not in df.columns:
        return pd.DataFrame()

    rank_specs = [
        ("tau_mass_fraction", "by_tau_mass_fraction"),
        ("tau_to_stellar_ratio", "by_tau_to_stellar_ratio"),
        ("a_tau_eff_kms2", "by_a_tau_eff"),
    ]
    rows: list[dict[str, Any]] = []

    for col, rank_type in rank_specs:
        if col not in df.columns:
            continue
        sub = df.dropna(subset=[col]).sort_values(col, ascending=False).head(top_n)
        for rank, (_, row) in enumerate(sub.iterrows(), start=1):
            rows.append(
                {
                    "rank_type": rank_type,
                    "rank": rank,
                    NAME_COLUMN: row[NAME_COLUMN],
                    "tau_mass_fraction": row.get("tau_mass_fraction", np.nan),
                    "tau_to_stellar_ratio": row.get("tau_to_stellar_ratio", np.nan),
                    "a_tau_eff_kms2": row.get("a_tau_eff_kms2", np.nan),
                    "M_tau_eff_msun": row.get("M_tau_eff_msun", np.nan),
                    "M_dyn_half_msun": row.get("M_dyn_half_msun", np.nan),
                    "stellar_mass_msun": row.get("stellar_mass_msun", np.nan),
                    "half_light_radius_pc": row.get("half_light_radius_pc", np.nan),
                    "velocity_dispersion_kms": row.get("velocity_dispersion_kms", np.nan),
                }
            )

    return pd.DataFrame(rows)


def _interpret_reconstruction(reconstructed: pd.DataFrame, correlations: pd.DataFrame) -> str:
    n = len(reconstructed.dropna(subset=["M_tau_eff_msun"]))
    if n < 3:
        return "Per-galaxy τ reconstruction skipped (insufficient dynamical data)."

    frac = reconstructed["tau_mass_fraction"].dropna()
    median_frac = float(frac.median()) if not frac.empty else np.nan
    n_tau_dom = int((frac > 0.5).sum())

    parts = [
        "Effective τ is reconstructed per galaxy as the dynamical mass excess "
        "M_τ,eff = max(M_dyn,½ − M_*, 0) required by dispersion-supported kinematics — "
        "a distributed geometric component, not a single universal τ formula.",
        f"Sample: **{n}** galaxies with usable Wolf estimates; median τ mass fraction "
        f"**{median_frac:.2f}**; **{n_tau_dom}** have τ fraction > 0.5.",
        "Each row in the per-galaxy table is a first step toward τ-map reconstruction "
        "(half-light effective estimates only).",
    ]

    if not correlations.empty:
        strong = correlations[
            correlations["pearson_p"] < 0.05
        ].sort_values("pearson_r", key=abs, ascending=False)
        if not strong.empty:
            top = strong.iloc[0]
            parts.append(
                f"Strongest association: {top['tau_metric']} vs {top['variable']} "
                f"(r={top['pearson_r']:.3f}, p={top['pearson_p']:.3g})."
            )

    return " ".join(parts)


def run_tau_reconstruction(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Run per-galaxy τ reconstruction, correlations, rankings, and save tables."""
    tr_cfg = config.get("tau_reconstruction", {})
    if not tr_cfg.get("enabled", False):
        return {"skipped": True, "interpretation": "τ reconstruction disabled."}

    wolf_factor = float(tr_cfg.get("wolf_factor", WOLF_FACTOR_DEFAULT))
    g_const = float(tr_cfg.get("G_pc_msun_kms2", G_PC_MSUN_KMS2_DEFAULT))
    top_n = int(tr_cfg.get("top_n", TOP_N_DEFAULT))
    power_idx = float(tr_cfg.get("power_law_index", 2.0))

    reconstructed = reconstruct_tau_per_galaxy(
        df, wolf_factor=wolf_factor, g_pc_msun_kms2=g_const
    )
    reconstructed = tau_profile_family(reconstructed, power_law_index=power_idx)

    usable = reconstructed.dropna(
        subset=["M_dyn_half_msun", "stellar_mass_msun", "velocity_dispersion_kms"]
    )
    if len(usable) < 3:
        return {
            "skipped": True,
            "interpretation": "Insufficient data for per-galaxy τ reconstruction.",
        }

    correlations = compare_tau_to_standard_dm(reconstructed)
    rankings = rank_tau_dominant_dwarfs(reconstructed, top_n=top_n)

    per_path = resolve_path(
        tr_cfg.get(
            "per_galaxy_table",
            "outputs/tables/per_galaxy_tau_reconstruction.csv",
        )
    )
    corr_path = resolve_path(
        tr_cfg.get(
            "correlation_table",
            "outputs/tables/tau_reconstruction_correlations.csv",
        )
    )
    rank_path = resolve_path(
        tr_cfg.get(
            "dominant_table",
            "outputs/tables/tau_dominant_dwarfs.csv",
        )
    )
    for p in (per_path, corr_path, rank_path):
        p.parent.mkdir(parents=True, exist_ok=True)

    priority = [
        NAME_COLUMN,
        "M_dyn_half_msun",
        "M_bar_msun",
        "M_tau_eff_msun",
        "tau_mass_fraction",
        "tau_to_stellar_ratio",
        "a_tau_eff_kms2",
        "a_tau_eff_kms2_per_pc",
        "log_M_tau_eff",
        "log_tau_to_stellar_ratio",
        "log_a_tau_eff",
        "tau_profile_constant_core_msun",
        "tau_profile_powerlaw_msun",
        "tau_profile_cored_msun",
        "stellar_mass_msun",
        "luminosity_lsun",
        "metallicity_feh",
        "half_light_radius_pc",
        "velocity_dispersion_kms",
        "Q_tau_dyn",
        "host_distance_kpc",
    ]
    export_cols = [c for c in priority if c in reconstructed.columns]
    reconstructed[export_cols].to_csv(per_path, index=False)
    correlations.to_csv(corr_path, index=False)
    rankings.to_csv(rank_path, index=False)

    interpretation = _interpret_reconstruction(reconstructed, correlations)

    return {
        "skipped": False,
        "reconstructed": reconstructed,
        "correlations": correlations,
        "rankings": rankings,
        "per_galaxy_path": per_path,
        "correlation_path": corr_path,
        "dominant_path": rank_path,
        "interpretation": interpretation,
        "top_n": top_n,
    }
