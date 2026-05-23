# TDF Dwarf-Galaxy Project — Paper Snapshot

**Snapshot date:** 2026-05-22  
**Scope:** Current reproducible pipeline state (`tdf-dwarf-threshold`)  
**Framework:** Five-Dimensional Time-Delay Field (TDF) applied phenomenologically to dwarf-galaxy dynamics  
**Interpretation (working):** Dark-matter-like dwarf dynamics may be *represented* by a distributed, non-universal, galaxy-specific τ-effective field rather than a particle halo — **not** established as a replacement for ΛCDM.

---

# 1. Current scientific status

## 1.1 Implemented analysis program

The pipeline is a **reproducible, exploratory phenomenology** study on two catalogs:

| Catalog | Role | Typical N (dynamics) |
|---------|------|----------------------|
| McConnachie et al. 2021 (PUBLIC FITS) | Primary discovery sample | ~83 galaxies |
| LVDB dwarf-only (`comb_all` + filters) | Replication / contamination control | ~84 galaxies |

**Core stages (all enabled in current configs):**

1. **Ingestion & τ proxies** — `Q_τ,dyn`, `Q_τ,baryon`, `Q_τ,metal`, `Q_τ,combined` from σ, R, M*, [Fe/H].
2. **Structural / partial correlations** — τ proxies vs dwarf properties.
3. **Baseline vs τ-augmented regressions** — mass–metallicity, luminosity–metallicity, dynamical compactness (σ vs M*, R).
4. **Replication** — McConnachie ↔ LVDB criterion matching (`replication_summary.csv`).
5. **LVDB dwarf-only filter** — removes clusters / UCD-like entries (1724 → 84 rows).
6. **Null / shuffle / random-proxy / dimensional controls** — falsification layer.
7. **Mass discrepancy (Wolf estimator)** — M_dyn,1/2 vs M_* vs M_τ,eff.
8. **τ-threshold / fragility** — piecewise residual structure vs Q_τ.
9. **Per-galaxy τ reconstruction** — M_τ,eff, τ mass fraction, a_τ,eff (one-point profiles).
10. **τ dominance & population tests** — τ-dominated dwarfs vs anomaly classes.
11. **Residual / outlier rankings** — per-galaxy improvement metrics.
12. **Population & environment** — host groups, distance, tidal proxies.
13. **Orbit augmentation** — pericenter, eccentricity (subset with orbits).
14. **Orbit robustness** — LOO, bootstrap, outlier sensitivity.
15. **Anomaly prediction** — logistic labels vs baseline structural features.
16. **Diversity analysis** — dynamical scatter at fixed M*/L vs τ (matched pairs).
17. **Non-kinematic validation** — [Fe/H] and SFH-proxy residuals vs τ.

## 1.2 Replicated dwarf-galaxy phenomenology

**Primary replicated signal (McConnachie reference, LVDB dwarf-only replication):**

- **Dynamical compactness** (σ ~ M*, R + log Q_τ,dyn):  
  - McConnachie ΔAIC ≈ **−24.9** (n≈83)  
  - LVDB dwarf-only ΔAIC ≈ **−41.6** (n≈84)  
  - Replication criterion: **pass** (`lvdb_dwarf_only_replication_summary.csv`)

**Cautions:** Q_τ,dyn is built from σ and R; improvement is **not independent** of the target regression variables. Treat as **internal coherence** of the τ parameterization, not external validation.

**Secondary families:**

- Mass/luminosity–metallicity with Q_τ,dyn: modest McConnachie gains (ΔAIC ≈ −4.8); **fails** strict dwarf-only LVDB replication for Q_τ,dyn (ΔAIC ≈ +1.5).
- Q_τ,baryon on compactness: **fails** replication (ΔAIC ≈ +2).
- Q_τ,combined: strong on compactness in both samples but **highly sample-dependent** (dwarf-only ΔAIC ≈ −283 vs unfiltered LVDB ≈ −79); use cautiously.

## 1.3 Null / shuffle tests

- **Label-shuffled τ:** real ΔAIC in extreme tail (**p_empirical ≈ 0**) for dynamical compactness (both catalogs).
- **Random / permuted fake proxies:** generally **do not** beat real τ (p < 0.05 in reports).
- **Dimensional controls:** **σ/R** matches τ ΔAIC on compactness (beats_tau ≈ True) — τ does not uniquely beat a one-dimensional scaling proxy.

**Wording:** null tests support that τ is **not a pure label artifact**, but **do not** establish unique physics beyond σ/R degeneracy.

## 1.4 Per-galaxy τ reconstruction

Exploratory **effective** quantities per galaxy (Wolf M_dyn,1/2, M_τ,eff = max(M_dyn − M_*, 0)):

- Median τ mass fraction ≈ **0.97** (McConnachie summary; most systems τ-dominated by this estimator).
- τ reconstruction correlates strongly with mass/luminosity (Spearman |r| up to ~0.82) — expected given M_* in M_dyn.

**Status:** phenomenological bookkeeping, **not** a spatial τ-map or N-body forward model.

## 1.5 Diversity problem analysis

Tests whether τ explains **residual dynamical diversity** at fixed M* or L:

- τ models show very high R² on σ residuals (e.g. LVDB R² ≈ 0.84, ΔAIC ≈ −140).
- **Matched pairs:** Spearman |Δτ| vs |Δσ| significant (LVDB p ≈ 1.3×10⁻⁴; McConnachie p ≈ 8×10⁻³); Pearson r weak (~0.08).

**Caution:** σ residuals and τ both trace σ-dependent quantities → **strong circularity**. Useful as exploratory organization, **not** as independent confirmation.

## 1.6 Anomaly prediction

Logistic classification of heuristic anomaly labels (mass discrepancy, ultra-faint, low [Fe/H], high σ, diffuse, environment-sensitive):

- **Strongest τ gains:** high-σ outliers (LVDB ΔAIC ≈ −49; McConnachie ≈ −44), mass-discrepancy (ΔAIC ≈ −17 / −19), AUC up to ~0.99 in-sample.
- **Weak / mixed:** low metallicity, ultra-faint (τ sometimes **worse** ΔAIC).
- Top-10 τ enrichment up to **4×** baseline rate for some labels.

**Status:** exploratory classification on **correlated** features; risk of overfitting (n ~ 80).

## 1.7 Non-kinematic validation (chemistry / SFH)

- **Metallicity residuals at fixed M*:** τ model **does not** improve AIC (LVDB ΔAIC ≈ +5; McConnachie ΔAIC ≈ −1.2, R² ≈ 0.14).
- **Matched pairs |Δτ| vs |Δ[Fe/H]|:** LVDB Spearman significant (p ≈ 3.7×10⁻⁵); McConnachie Pearson p ≈ 0.001 but Spearman n.s.
- **SFH:** `star_formation_age_gyr` **unavailable** in processed catalogs → tests skipped.

**Status:** **does not** currently support τ as an independent chemical/history field; dynamical τ linkage remains primary.

---

# 2. Strongest results

| Result | Key numbers | Paper value |
|--------|-------------|-------------|
| Primary τ compactness (McConnachie) | ΔAIC ≈ −24.9, n≈83 | **HIGH VALUE** |
| Dwarf-only LVDB replication (Q_τ,dyn compactness) | ΔAIC ≈ −41.6, verdict: strong | **HIGH VALUE** |
| Shuffle-null significance | p_empirical ≈ 0 | **HIGH VALUE** |
| Cross-catalog replication pass (primary criterion) | pass | **HIGH VALUE** |
| Anomaly: high-σ + mass-discrepancy τ logistic | ΔAIC ≈ −44 to −49; AUC≈0.99 | **MEDIUM** (in-sample) |
| τ dominance population (most galaxies τ_dominated) | ~59/83, median f_τ≈0.97 | **MEDIUM** (descriptive) |
| Matched-pair metallicity–τ (LVDB) | Spearman p ≈ 4×10⁻⁵ | **MEDIUM** (exploratory) |
| Diversity σ-residual τ R² | R²≈0.84, ΔAIC≈−140 | **LIKELY APPENDIX** (circular) |
| Mass discrepancy τ model R²→1 | ΔAIC ≈ −5700 (LVDB) | **LIKELY APPENDIX** (tautological) |
| Orbit/environment augmented models | small n_orbit (~20–54) | **LIKELY APPENDIX** |
| Q_τ,combined replication | unstable across filters | **LIKELY APPENDIX** |
| Visibility / is_visible classification | non-dynamical target | **REMOVE** from main text |

---

# 3. Weak / problematic areas

1. **Compactness degeneracy** — σ/R control matches τ ΔAIC on dynamical compactness.
2. **Circularity (σ, R)** — Q_τ,dyn and Wolf M_dyn built from same observables used in targets/residuals.
3. **Mass-discrepancy tautology** — M_τ,eff = M_dyn − M_* implies near-perfect τ fits to log(M_dyn/M_*).
4. **Diversity analysis circularity** — τ explaining σ residuals at fixed M* largely re-encodes σ.
5. **Weak metallicity evidence** — τ does not robustly beat intercept on [Fe/H] residuals (ΔAIC ≥ 0 LVDB).
6. **SFH unavailable** — no age-based independent validation in current processed tables.
7. **Small-N orbit subsample** — environment/orbit models use ~20–54 galaxies; unstable ΔAIC.
8. **No lensing / CMB / cluster-scale tests** — dwarf-only phenomenology.
9. **No full spatial τ-map reconstruction** — one-point effective parameters only.
10. **LVDB unfiltered vs dwarf-only** — mixed populations inflate some τ signals (ΔAIC −79 vs −42 dwarf-only).
11. **In-sample anomaly AUC** — no held-out external catalog.
12. **Non-universal τ interpretation** — not yet separated from baryonic + tidal systematics.

---

# 4. Recommended paper narrative

**A. TDF conceptual framework (brief)**  
Introduce τ as effective time-delay / geometric field; clarify scope = dwarf-galaxy **phenomenology**, not cosmological proof.

**B. Dwarf-galaxy motivation**  
Diversity problem, mass discrepancy, limitations of universal halo fits.

**C. Replicated τ phenomenology (core)**  
Baseline regressions, McConnachie discovery, LVDB dwarf-only replication, null tests, dimensional controls.

**D. Per-galaxy τ reconstruction (methods + descriptive)**  
Wolf estimator, τ mass fraction distribution, top τ-dominated systems — emphasize **effective** representation.

**E. Organization tests (diversity, anomalies, environment)**  
Present as **secondary exploratory** structure; lead with caveats; matched-pair metallicity as modest non-kinematic hint only.

**F. Limitations and future tests**  
Degeneracy, circularity, need independent tracers (SFH, gas, lensing), spatial τ maps, forward modeling.

---

# 5. Recommended figures

## KEEP (main text, ~6–8 panels)

| Figure | Rationale |
|--------|-----------|
| `replication_delta_aic_comparison.png` | Central replication story |
| `dwarf_only_replication_delta_aic.png` | LVDB contamination control |
| `null_shuffle_tau_delta_aic_hist.png` | Falsification |
| `tau_mass_fraction_distribution.png` | Per-galaxy τ phenomenology |
| `anomaly_prediction_auc.png` | Anomaly organization (with caveat caption) |
| `metallicity_residual_vs_tau.png` | Honest non-kinematic null result |
| `dimensional_controls_vs_tau.png` | Degeneracy transparency |

## OPTIONAL (supplement or appendix)

| Figure | Rationale |
|--------|-----------|
| `diversity_sigma_residual_vs_tau.png` | Only with circularity warning |
| `matched_pair_delta_metallicity_vs_delta_tau.png` | Exploratory chemistry link |
| `matched_pair_delta_sigma_vs_delta_tau.png` | Pair test; weak Pearson |
| `mass_discrepancy_vs_tau.png` | Descriptive; not causal |
| `tau_dominance_vs_metallicity.png` | Population context |
| `lvdb_dwarf_filtering_flow.png` | Methods transparency |
| `orbital_environment_model_improvement_bar.png` | Small-n orbit subset |
| `tau_threshold_transition.png` | Threshold hypothesis exploratory |
| `null_random_proxy_delta_aic_hist.png` | Supplement null tests |

## REMOVE or archive from main narrative

| Figure | Rationale |
|--------|-----------|
| `visibility_vs_Q_tau_dyn.png` | Non-scientific target |
| `correlation_matrix.png` | Redundant with tables |
| `tau_combined_vs_*` scatter trio | Redundant with partial plots |
| `metallicity_vs_Q_tau_combined.png` | Overlaps structural analysis |
| Multiple `tau_sensitivity_vs_*` orbit plots | Low n, noisy |
| `orbit_bootstrap_*`, `orbit_leave_one_out_*`, `orbit_outlier_*` | Technical robustness only |
| `baseline_vs_tau_*_residuals` duplicates | Pick one family |
| `tau_helped_vs_hurt_*` | Internal diagnostic |
| `predicted_vs_observed_mass_discrepancy.png` | Near-tautological |
| `residual_*` heat/scatter variants | Appendix only |
| `tidal_proxy_by_host_system.png` | Descriptive host list |

---

# 6. Recommended tables

## CORE PAPER

- `baseline_vs_tau_models.csv` / `lvdb_dwarf_only_baseline_vs_tau_models.csv`
- `replication_summary.csv` / `lvdb_dwarf_only_replication_summary.csv`
- `null_shuffle_tau_results.csv` (summary rows / aggregated in text)
- `dimensional_control_results.csv`
- `per_galaxy_tau_reconstruction.csv` (top-N subset in paper)
- `tau_dominance_summary.csv`
- `anomaly_prediction_results.csv` (selected rows)
- `lvdb_dwarf_filter_summary.csv`

## SUPPLEMENTARY

- `structural_tau_correlations.csv`, `partial_tau_correlations.csv`
- `null_random_proxy_results.csv`
- `mass_discrepancy_results.csv`
- `tau_threshold_tests.csv`
- `dwarf_diversity_tau_models.csv`, `dwarf_diversity_pair_correlations.csv`
- `nonkinematic_tau_models.csv`, `nonkinematic_pair_correlations.csv`
- `tau_anomaly_enrichment.csv`
- `orbital_environment_models.csv`, `orbit_*_robustness.csv`
- `per_galaxy_residuals.csv`, `tau_outlier_rankings.csv`
- Full matched-pair CSVs (large)

## REMOVE from paper body (keep repo)

- `model_summary.csv`, `lvdb_*_model_summary.csv` (visibility classification)
- `fits_columns.txt`
- Duplicate LVDB unfiltered tables if dwarf-only is canonical

---

# 7. Minimal publishable claim

> In two independent dwarf-galaxy catalogs (McConnachie 2021 and LVDB dwarf-only), a phenomenological τ_dyn proxy—constructed from classical structural observables—produces **statistically significant, replicated** improvements in exploratory dynamical-compactness regressions relative to mass–size baselines, survives label-shuffle null tests, and does not arise from arbitrary random proxies. This supports **further investigation** of a **non-universal, galaxy-dependent effective τ representation** of dwarf dynamics, while **not** demonstrating replacement of dark matter, uniqueness over σ/R degeneracy, or cosmological validity.

---

# 8. Overclaim warnings

The paper should **avoid**:

- “TDF disproves dark matter” / “dark matter does not exist”
- “TDF fully replaces ΛCDM” or “solves cosmology”
- “τ is detected” as a physical field (only **effective proxy** justified)
- “Independent confirmation” from diversity σ-residual or mass-discrepancy fits
- “Proves” non-universality without external held-out data
- “Validates TDF” from in-sample AUC / enrichment alone
- Ignoring σ/R dimensional degeneracy
- Presenting R²≈1 mass-discrepancy τ fits as empirical discovery
- Extrapolating dwarf τ phenomenology to clusters, CMB, or lensing
- Claiming metallicity support where ΔAIC > 0 (LVDB)

---

# 9. Suggested journal positioning

| Journal | Fit | Realistic likelihood | Notes |
|---------|-----|----------------------|-------|
| **Universe (MDPI)** | Good | **Moderate** | Short phenomenology + reproducibility; open methods; cautious claims fit scope |
| **Foundations of Physics** | Fair | **Low–moderate** | Needs sharper conceptual framing + limitation section |
| **International Journal of Theoretical Physics (IJTP)** | Fair | **Low–moderate** | Theoretical hook required; data-only may be thin without TDF formalism |
| **Classical and Quantum Gravity (CQG)** | Poor (now) | **Low** | Needs rigorous theory + stronger independent validation |

**Recommended primary target:** *Universe* or similar open phenomenology journal, with **explicit limitations** and supplementary null/degeneracy material.

**Future target (12–24 months):** CQG / ApJ only after independent tracers, forward models, and degeneracy-breaking tests.

---

*This document is descriptive of the repository state only; it does not modify analysis code or outputs.*
