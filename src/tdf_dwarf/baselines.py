"""Baseline scaling relations vs τ-augmented structural models."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression

from tdf_dwarf.structural_analysis import add_log_columns

TAU_LOG_FEATURES = ["log_Q_tau_dyn", "log_Q_tau_baryon", "log_Q_tau_combined"]
LOOCV_MAX_N = 100
MIN_SAMPLES = 5


@dataclass(frozen=True)
class ModelSpec:
    """Specification for one OLS model."""

    family: str
    model_id: str
    target: str
    features: tuple[str, ...]
    is_baseline: bool


BASELINE_SPECS: list[ModelSpec] = [
    ModelSpec(
        family="mass_metallicity",
        model_id="baseline",
        target="metallicity_feh",
        features=("log_stellar_mass_msun",),
        is_baseline=True,
    ),
    ModelSpec(
        family="luminosity_metallicity",
        model_id="baseline",
        target="metallicity_feh",
        features=("log_luminosity_lsun",),
        is_baseline=True,
    ),
    ModelSpec(
        family="dynamical_compactness",
        model_id="baseline",
        target="velocity_dispersion_kms",
        features=("log_stellar_mass_msun", "log_half_light_radius_pc"),
        is_baseline=True,
    ),
]


def _augmented_specs() -> list[ModelSpec]:
    specs: list[ModelSpec] = []
    for base in BASELINE_SPECS:
        for tau in TAU_LOG_FEATURES:
            specs.append(
                ModelSpec(
                    family=base.family,
                    model_id=f"baseline_plus_{tau}",
                    target=base.target,
                    features=base.features + (tau,),
                    is_baseline=False,
                )
            )
    return specs


ALL_SPECS = BASELINE_SPECS + _augmented_specs()


def adjusted_r2(r2: float, n: int, n_params: int) -> float:
    """Adjusted R² with safe handling of small sample size."""
    if n <= n_params + 1:
        return np.nan
    return 1.0 - (1.0 - r2) * (n - 1) / (n - n_params - 1)


def compute_aic(n: int, rss: float, n_params: int) -> float:
    """Gaussian linear-model AIC; NaN if residual variance is zero."""
    if n <= 0 or n_params < 1:
        return np.nan
    sigma2 = rss / n
    if sigma2 <= 0 or not np.isfinite(sigma2):
        return np.nan
    return float(n * np.log(sigma2) + 2 * n_params)


def loocv_r2(X: np.ndarray, y: np.ndarray) -> float:
    """Leave-one-out cross-validated R²."""
    n = len(y)
    if n < MIN_SAMPLES:
        return np.nan

    preds = np.empty(n, dtype=float)
    for i in range(n):
        train = np.ones(n, dtype=bool)
        train[i] = False
        model = LinearRegression()
        model.fit(X[train], y[train])
        preds[i] = float(model.predict(X[i : i + 1])[0])

    ss_res = float(np.sum((y - preds) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    if ss_tot <= 0:
        return np.nan
    return 1.0 - ss_res / ss_tot


@dataclass
class FitResult:
    """Fitted model diagnostics."""

    spec: ModelSpec
    n: int
    r2: float
    adj_r2: float
    rmse: float
    aic: float
    loocv_r2: float
    y_true: np.ndarray
    y_pred: np.ndarray
    residuals: np.ndarray


def fit_model(spec: ModelSpec, df: pd.DataFrame) -> FitResult | None:
    """Fit one OLS model and return diagnostics."""
    cols = [spec.target, *spec.features]
    missing = [c for c in cols if c not in df.columns]
    if missing:
        return None

    subset = df[cols].dropna()
    n = len(subset)
    n_params = len(spec.features) + 1  # intercept
    if n < max(MIN_SAMPLES, n_params + 1):
        return None

    y = subset[spec.target].astype(float).values
    X = subset[list(spec.features)].astype(float).values

    model = LinearRegression()
    model.fit(X, y)
    y_pred = model.predict(X)
    residuals = y - y_pred
    rss = float(np.sum(residuals**2))

    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - rss / ss_tot if ss_tot > 0 else np.nan
    rmse = float(np.sqrt(rss / n))
    adj = adjusted_r2(r2, n, len(spec.features))
    aic = compute_aic(n, rss, n_params)
    cv_r2 = loocv_r2(X, y) if n < LOOCV_MAX_N else np.nan

    return FitResult(
        spec=spec,
        n=n,
        r2=float(r2),
        adj_r2=float(adj) if np.isfinite(adj) else np.nan,
        rmse=rmse,
        aic=aic,
        loocv_r2=float(cv_r2) if np.isfinite(cv_r2) else np.nan,
        y_true=y,
        y_pred=y_pred,
        residuals=residuals,
    )


def compare_models(fits: list[FitResult]) -> pd.DataFrame:
    """Build metrics table with ΔAIC relative to each family baseline."""
    baseline_aic: dict[str, float] = {}
    for fit in fits:
        if fit.spec.is_baseline:
            baseline_aic[fit.spec.family] = fit.aic

    rows: list[dict[str, Any]] = []
    for fit in fits:
        spec = fit.spec
        base_aic = baseline_aic.get(spec.family, np.nan)
        delta_aic = (
            fit.aic - base_aic
            if np.isfinite(fit.aic) and np.isfinite(base_aic)
            else np.nan
        )
        rows.append(
            {
                "family": spec.family,
                "model_id": spec.model_id,
                "target": spec.target,
                "features": ",".join(spec.features),
                "is_baseline": spec.is_baseline,
                "n": fit.n,
                "r2": fit.r2,
                "adj_r2": fit.adj_r2,
                "rmse": fit.rmse,
                "aic": fit.aic,
                "delta_aic": delta_aic,
                "loocv_r2": fit.loocv_r2,
            }
        )

    return pd.DataFrame(rows)


def run_baseline_comparison(
    df: pd.DataFrame,
    config: dict[str, Any],
    *,
    resolve_path: Any,
) -> dict[str, Any]:
    """Fit baseline and τ-augmented models; save metrics CSV."""
    work = add_log_columns(df)
    fits: list[FitResult] = []
    for spec in ALL_SPECS:
        result = fit_model(spec, work)
        if result is not None:
            fits.append(result)

    metrics = compare_models(fits)
    bl_cfg = config.get("baseline_comparison", {})
    out_path = resolve_path(
        bl_cfg.get("output_table", "outputs/tables/baseline_vs_tau_models.csv")
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(out_path, index=False)

    return {
        "metrics": metrics,
        "fits": fits,
        "output_path": out_path,
        "dataframe": work,
    }
