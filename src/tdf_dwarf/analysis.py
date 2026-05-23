"""Statistical analysis: correlations, group comparison, logistic regression."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score
from sklearn.preprocessing import StandardScaler


def compute_correlations(
    df: pd.DataFrame,
    proxy_columns: list[str],
    target_column: str,
) -> pd.DataFrame:
    """Pearson and Spearman correlations between proxies and a binary target."""
    rows: list[dict[str, Any]] = []
    if target_column not in df.columns:
        return pd.DataFrame(columns=["proxy", "pearson_r", "pearson_p", "spearman_r", "spearman_p"])

    y = df[target_column].astype(float)
    for col in proxy_columns:
        if col not in df.columns:
            continue
        x = df[col].astype(float)
        mask = x.notna() & y.notna()
        if mask.sum() < 3:
            continue
        xv, yv = x[mask].values, y[mask].values
        pr, pp = stats.pearsonr(xv, yv)
        sr, sp = stats.spearmanr(xv, yv)
        rows.append(
            {
                "proxy": col,
                "pearson_r": pr,
                "pearson_p": pp,
                "spearman_r": sr,
                "spearman_p": sp,
                "n": int(mask.sum()),
            }
        )
    return pd.DataFrame(rows)


def compare_visibility_groups(
    df: pd.DataFrame,
    proxy_columns: list[str],
    target_column: str = "is_visible",
) -> pd.DataFrame:
    """Compare proxy means between visible and non-visible galaxies."""
    if target_column not in df.columns:
        return pd.DataFrame()

    visible = df[df[target_column] == 1]
    hidden = df[df[target_column] == 0]
    rows: list[dict[str, Any]] = []

    for col in proxy_columns:
        if col not in df.columns:
            continue
        v_vals = visible[col].dropna()
        h_vals = hidden[col].dropna()
        if len(v_vals) < 2 or len(h_vals) < 2:
            stat, pval = np.nan, np.nan
        else:
            stat, pval = stats.mannwhitneyu(v_vals, h_vals, alternative="two-sided")
        rows.append(
            {
                "proxy": col,
                "mean_visible": v_vals.mean(),
                "mean_not_visible": h_vals.mean(),
                "n_visible": len(v_vals),
                "n_not_visible": len(h_vals),
                "mannwhitney_u": stat,
                "p_value": pval,
            }
        )
    return pd.DataFrame(rows)


def run_logistic_regression(
    df: pd.DataFrame,
    proxy_columns: list[str],
    target_column: str = "is_visible",
) -> dict[str, Any]:
    """Fit logistic regression predicting visibility from τ proxies."""
    result: dict[str, Any] = {
        "fitted": False,
        "coefficients": {},
        "intercept": np.nan,
        "accuracy": np.nan,
        "n_samples": 0,
        "feature_names": [],
        "skip_reason": "",
    }

    if target_column not in df.columns:
        result["skip_reason"] = "Target column missing."
        return result

    cols = [c for c in proxy_columns if c in df.columns]
    subset = df[cols + [target_column]].dropna()
    if len(subset) < 5:
        result["skip_reason"] = "Insufficient rows after dropping missing values."
        return result

    n_classes = subset[target_column].nunique()
    if n_classes < 2:
        result["skip_reason"] = (
            "Visibility classification skipped: observed catalog contains only "
            "visible systems."
        )
        return result

    X = subset[cols].values
    y = subset[target_column].astype(int).values

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    model = LogisticRegression(max_iter=1000, random_state=42)
    model.fit(X_scaled, y)
    y_pred = model.predict(X_scaled)

    result["fitted"] = True
    result["n_samples"] = len(subset)
    result["feature_names"] = cols
    result["intercept"] = float(model.intercept_[0])
    result["accuracy"] = float(accuracy_score(y, y_pred))
    for name, coef in zip(cols, model.coef_[0]):
        result["coefficients"][name] = float(coef)

    return result


def build_model_summary(
    correlations: pd.DataFrame,
    group_comparison: pd.DataFrame,
    regression: dict[str, Any],
) -> pd.DataFrame:
    """Flatten analysis outputs into a single summary table for export."""
    rows: list[dict[str, Any]] = []

    for _, row in correlations.iterrows():
        rows.append(
            {
                "metric_type": "correlation",
                "proxy": row["proxy"],
                "pearson_r": row.get("pearson_r"),
                "pearson_p": row.get("pearson_p"),
                "spearman_r": row.get("spearman_r"),
                "spearman_p": row.get("spearman_p"),
                "accuracy": np.nan,
                "coefficient": np.nan,
            }
        )

    for _, row in group_comparison.iterrows():
        rows.append(
            {
                "metric_type": "group_comparison",
                "proxy": row["proxy"],
                "pearson_r": row.get("mean_visible"),
                "pearson_p": row.get("mean_not_visible"),
                "spearman_r": row.get("mannwhitney_u"),
                "spearman_p": row.get("p_value"),
                "accuracy": np.nan,
                "coefficient": np.nan,
            }
        )

    if regression.get("fitted"):
        rows.append(
            {
                "metric_type": "logistic_regression",
                "proxy": "intercept",
                "pearson_r": np.nan,
                "pearson_p": np.nan,
                "spearman_r": np.nan,
                "spearman_p": np.nan,
                "accuracy": regression["accuracy"],
                "coefficient": regression["intercept"],
            }
        )
        for name, coef in regression["coefficients"].items():
            rows.append(
                {
                    "metric_type": "logistic_regression",
                    "proxy": name,
                    "pearson_r": np.nan,
                    "pearson_p": np.nan,
                    "spearman_r": np.nan,
                    "spearman_p": np.nan,
                    "accuracy": regression["accuracy"],
                    "coefficient": coef,
                }
            )

    return pd.DataFrame(rows)


def save_model_summary(summary: pd.DataFrame, output_path: str | Path) -> None:
    """Write model summary CSV."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(path, index=False)
