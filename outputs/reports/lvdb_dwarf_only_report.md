# TDF Dwarf Threshold — Exploratory Report

> **Disclaimer:** This analysis is *not* proof of TDF. It is a phenomenological exploratory test using τ-like coherence proxies.

## Research question

Is dwarf galaxy visibility structured by τ-like coherence proxies, rather than purely random scatter around halo mass?

## Dataset

- Galaxies analyzed: **84**
- Source: **LVDB**

## Correlations (proxies vs is_visible)

| Proxy | Pearson r | p | Spearman r | p | n |
|-------|-----------|---|------------|---|---|
| Q_tau_dyn | nan | nan | nan | nan | 84 |
| Q_tau_baryon | nan | nan | nan | nan | 84 |
| Q_tau_metal | nan | nan | nan | nan | 69 |
| Q_tau_combined | nan | nan | nan | nan | 69 |

## Visible vs not-visible (Mann–Whitney U)

| Proxy | mean visible | mean not visible | p |
|-------|--------------|------------------|---|
| Q_tau_dyn | 1.16 | nan | nan |
| Q_tau_baryon | 333 | nan | nan |
| Q_tau_metal | 0.0688 | nan | nan |
| Q_tau_combined | 0.0472 | nan | nan |

## Logistic regression

Visibility classification skipped: observed catalog contains only visible systems.
## Real-catalog structural τ analysis

Visibility classification is skipped because all observed systems in the McConnachie catalog are treated as visible. The current test checks whether τ-like coherence proxies organize dwarf structural scatter (metallicity, luminosity, mass, kinematics, and size).

This is **not yet** a full dark-halo visibility test; it is a structural correlation phenomenology step using the observed sample.

### Strongest τ–structure correlations (Pearson)

| Rank | τ proxy | Variable | Space | r | p | n |
|------|---------|----------|-------|---|---|---|
| 1 | Q_tau_baryon | velocity_dispersion_kms | linear | 0.911 | 2.77e-33 | 84 |
| 2 | Q_tau_dyn | velocity_dispersion_kms | linear | 0.910 | 4.1e-33 | 84 |
| 3 | Q_tau_combined | half_light_radius_pc | log10 | -0.906 | 1.09e-26 | 69 |
| 4 | Q_tau_baryon | luminosity_lsun | log10 | 0.740 | 8.74e-16 | 84 |
| 5 | Q_tau_baryon | stellar_mass_msun | log10 | 0.740 | 8.74e-16 | 84 |
| 6 | Q_tau_combined | luminosity_lsun | log10 | -0.610 | 2.64e-08 | 69 |
| 7 | Q_tau_combined | stellar_mass_msun | log10 | -0.610 | 2.64e-08 | 69 |
| 8 | Q_tau_metal | metallicity_feh | linear | -0.526 | 3.54e-06 | 69 |
| 9 | Q_tau_combined | metallicity_feh | linear | -0.512 | 6.75e-06 | 69 |
| 10 | Q_tau_metal | half_light_radius_pc | linear | -0.447 | 0.000116 | 69 |

### Partial correlations (Q_tau_combined | mass, radius)

| Variable | Pearson r | p | n | Controls |
|----------|-----------|---|---|----------|
| metallicity_feh | -0.359 | 0.00243 | 69 | stellar_mass_msun,half_light_radius_pc |
| luminosity_lsun | 0.026 | 0.832 | 69 | stellar_mass_msun,half_light_radius_pc |
| stellar_mass_msun | -0.064 | 0.602 | 69 | half_light_radius_pc |
| velocity_dispersion_kms | -0.161 | 0.187 | 69 | stellar_mass_msun,half_light_radius_pc |
| half_light_radius_pc | -0.404 | 0.000574 | 69 | stellar_mass_msun |

### Structural outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/lvdb_dwarf_only_structural_tau_correlations.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/lvdb_dwarf_only_partial_tau_correlations.csv`

## Baseline comparison

Standard dwarf scaling relations are compared with τ-augmented extensions. If τ-augmented models do not improve over baselines (higher AIC, lower R²), τ is not yet necessary to explain the structural scatter. If τ improves residual structure (lower AIC / ΔAIC < 0), this motivates a TDF interpretation.

| Family | Model | R² | adj R² | RMSE | AIC | ΔAIC | LOOCV R² |
|--------|-------|-----|--------|------|-----|------|----------|
| mass_metallicity | baseline | 0.812 | 0.809 | 0.216 | -207.2 | 0.0 | 0.800 |
| luminosity_metallicity | baseline | 0.812 | 0.809 | 0.216 | -207.2 | 0.0 | 0.800 |
| dynamical_compactness | baseline | 0.445 | 0.432 | 7.53 | 345.3 | 0.0 | 0.121 |
| mass_metallicity | baseline_plus_log_Q_tau_dyn | 0.813 | 0.808 | 0.216 | -205.6 | 1.5 | 0.795 |
| mass_metallicity | baseline_plus_log_Q_tau_baryon | 0.812 | 0.807 | 0.216 | -205.3 | 1.9 | 0.795 |
| mass_metallicity | baseline_plus_log_Q_tau_combined | 0.827 | 0.822 | 0.208 | -210.9 | -3.7 | 0.802 |
| luminosity_metallicity | baseline_plus_log_Q_tau_dyn | 0.813 | 0.808 | 0.216 | -205.6 | 1.5 | 0.795 |
| luminosity_metallicity | baseline_plus_log_Q_tau_baryon | 0.812 | 0.807 | 0.216 | -205.3 | 1.9 | 0.795 |
| luminosity_metallicity | baseline_plus_log_Q_tau_combined | 0.827 | 0.822 | 0.208 | -210.9 | -3.7 | 0.802 |
| dynamical_compactness | baseline_plus_log_Q_tau_dyn | 0.670 | 0.658 | 5.81 | 303.6 | -41.6 | 0.346 |
| dynamical_compactness | baseline_plus_log_Q_tau_baryon | 0.445 | 0.425 | 7.53 | 347.3 | 2.0 | 0.121 |
| dynamical_compactness | baseline_plus_log_Q_tau_combined | 0.802 | 0.793 | 1.48 | 62.5 | -282.8 | 0.707 |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/lvdb_dwarf_only_baseline_vs_tau_models.csv`

## Null and falsification tests

These tests ask whether τ-proxy improvements survive shuffled, random, and dimensional fake-proxy controls. If shuffled or random proxies often match τ, the τ signal is likely an artifact. If real τ lies in the extreme tail (low empirical p-value), the signal is nontrivial. If simple dimensional controls beat τ, a TDF interpretation weakens; if τ beats controls, it strengthens.

### Shuffled τ (label permutation)

- Real ΔAIC: **-41.6**
- Null median ΔAIC: **1.6**
- Empirical p-value: **0**
- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/null_shuffle_tau_results.csv`

### Random and permuted fake proxies

| Variant | Null median ΔAIC | p_empirical |
|---------|------------------|-------------|
| gaussian_random | 1.5 | 0 |
| uniform_random | 1.5 | 0 |
| permuted_luminosity | 1.5 | 0 |
| permuted_radius | 1.5 | 0 |
| permuted_velocity_dispersion | 1.8 | 0.013 |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/null_random_proxy_results.csv`

### Dimensional scaling controls

| Control | ΔAIC | Beats τ? |
|---------|------|----------|
| sigma_over_R | -41.6 | yes |
| sigma_times_R | -41.6 | no |
| mass_over_R | 2.0 | no |
| luminosity_over_R | 2.0 | no |
| random_power_proxy | -41.6 | yes |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dimensional_control_results.csv`

### Interpretation

Shuffled τ: real ΔAIC=-41.6 lies in the extreme tail (p_empirical=0) — τ improvement is unlikely under label permutation. Fake proxies rarely beat real τ (p<0.05 for all tested variants: gaussian_random, uniform_random, permuted_luminosity, permuted_radius, permuted_velocity_dispersion). Dimensional controls beating τ (dynamical_compactness): sigma_over_R, random_power_proxy — simple scaling alternatives explain dispersion as well or better.

## Dwarf mass discrepancy and τ

An approximate Wolf-style estimator gives $M_{\mathrm{dyn,1/2}} \approx 580\, R_{1/2}\,\sigma^2$ (M☉), and the effective discrepancy is $M_{\mathrm{dyn}}/M_*$. This probes whether τ-like proxies organize dwarf-scale dynamical mass excess beyond stellar mass and size. **It does not prove full dark-matter replacement** — only whether τ helps explain the observed dwarf dynamical–stellar mass gap.

| Model | R² | adj R² | RMSE | AIC | ΔAIC | n |
|-------|-----|--------|------|-----|------|---|
| baseline | 0.808 | 0.804 | 0.32 | -185.7 | 0.0 | 84 |
| tau_plus_Q_tau_dyn | 1.000 | 1.000 | 5.45e-16 | -5896.4 | -5710.7 | 84 |
| tau_plus_environment | 1.000 | 1.000 | 6.82e-16 | -3482.2 | -3296.5 | 50 |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/mass_discrepancy_results.csv`

### Interpretation

This test asks whether τ-like proxies explain dwarf-scale effective dark-matter-like mass discrepancy (M_dyn / M_*), not full dark-matter replacement. τ (log Q_τ,dyn) improves the baseline discrepancy model (ΔAIC=-5710.7, R²=1.000), suggesting τ organizes dwarf dynamical mass excess beyond mass and size alone. Tidal environment proxy further improves the fit (ΔAIC vs baseline=-3296.5). Caution: Q_τ,dyn is built from σ and R_half, which also enter M_dyn,1/2; near-perfect τ fits may partly reflect shared constructs rather than independent dark-matter phenomenology.

## τ-threshold emergence analysis

Tests whether dwarf galaxies cluster near a τ-like emergence threshold (transition/boundary in Q_τ) versus smooth scaling. If transition-like behavior appears, this supports the idea of τ-defined admissible regions for dwarf-galaxy formation. If no threshold appears, TDF may behave more continuously than step-like. **This is exploratory phenomenology, not proof of TDF.**

### Key tests

| Test | Statistic | Value | p |
|------|-----------|------:|---:|
| kde_density_peak | kde_peak_x | 0.1235 | — |
| kde_low_high_density_ratio | ratio | 5.047 | — |
| variance_increase_low_q_regime | variance_ratio_below_p25_over_above_p75 | 0.3004 | 0.835 |
| clustering_near_percentile_boundary | count_pct_0_10 | 5 | — |
| clustering_near_percentile_boundary | count_pct_10_25 | 13 | — |
| clustering_near_percentile_boundary | count_pct_25_50 | 20 | — |
| quantile_transition_abs_residual | mean_below_p10 | 3.592 | 0.808 |
| quantile_transition_abs_residual | variance_ratio_below_p10 | 0.8891 | 0.808 |
| quantile_transition_abs_residual | mean_below_p25 | 4.104 | 0.102 |
| quantile_transition_abs_residual | variance_ratio_below_p25 | 0.6689 | 0.102 |
| quantile_transition_abs_residual | mean_below_p33 | 3.673 | 0.37 |
| quantile_transition_abs_residual | variance_ratio_below_p33 | 0.6356 | 0.37 |

- Full table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_threshold_tests.csv`

### Piecewise vs single-line (|residual| vs Q_τ)

- Best breakpoint Q_τ ≈ **0.1937**
- Slope below / above: **-8.21** / **12**
- ΔAIC (piecewise − single): **-7.0**

### Interpretation

τ-threshold emergence tests look for transition/boundary behavior in τ proxies (allowed geometric regions) versus smooth scaling. Broken-linear |residual| vs Q_tau beats a single line (ΔAIC=-7.0). Transition-like behavior is present — consistent with τ-defined admissible regions for dwarf formation (exploratory; not proof of TDF).

## Per-galaxy τ reconstruction

Instead of a single universal τ formula, each dwarf receives an **effective τ component** inferred from kinematics: $\sigma_{\mathrm{obs}}^2 = \sigma_{\mathrm{bar}}^2 + \sigma_{\tau}^2$, with $M_{	au,\mathrm{eff}} = \max(M_{\mathrm{dyn,1/2}} - M_*, 0)$. This is a distributed geometric field analogue at half-light — **not** a full radial τ-map yet, and **not** proof of dark-matter replacement.

### Outputs

- Per-galaxy table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/per_galaxy_tau_reconstruction.csv`
- Correlations: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_reconstruction_correlations.csv`
- τ-dominant rankings: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominant_dwarfs.csv`

### Strongest τ correlations (|r|, p < 0.05)

| τ metric | Variable | r | p | n |
|----------|----------|---|---|---|
| a_tau_eff_kms2 | Q_tau_dyn | 1.000 | 9.94e-128 | 84 |
| a_tau_eff_kms2 | velocity_dispersion_kms | 0.909 | 6.77e-33 | 84 |
| tau_mass_fraction | stellar_mass_msun | -0.651 | 2.07e-11 | 84 |
| tau_mass_fraction | luminosity_lsun | -0.651 | 2.07e-11 | 84 |
| tau_to_stellar_ratio | metallicity_feh | -0.529 | 3.03e-06 | 69 |
| tau_mass_fraction | velocity_dispersion_kms | -0.444 | 2.33e-05 | 84 |
| tau_mass_fraction | metallicity_feh | -0.428 | 0.00024 | 69 |
| tau_mass_fraction | half_light_radius_pc | -0.291 | 0.00726 | 84 |

### Interpretation

Effective τ is reconstructed per galaxy as the dynamical mass excess M_τ,eff = max(M_dyn,½ − M_*, 0) required by dispersion-supported kinematics — a distributed geometric component, not a single universal τ formula. Sample: **84** galaxies with usable Wolf estimates; median τ mass fraction **0.97**; **79** have τ fraction > 0.5. Each row in the per-galaxy table is a first step toward τ-map reconstruction (half-light effective estimates only). Strongest association: a_tau_eff_kms2 vs Q_tau_dyn (r=1.000, p=9.94e-128).

## τ-dominant dwarf populations

Identifies dwarfs where dynamical mass is mostly in the effective τ component (τ mass fraction ≥ 0.9) and links dominance to ultra-faint, diffuse, low-metallicity, high-dispersion, and environment-sensitive anomalies. Supports interpreting τ as an effective dark-matter-like field in dwarfs — **exploratory**, not proof of TDF.

### Summary

- **total_galaxies**: 84.0
- **tau_dominated_count**: 67.0
- **extreme_tau_dominated_count**: 25.0
- **median_tau_mass_fraction**: 0.9748556053258624
- **median_tau_to_stellar_ratio**: 38.77443324553313

### Top τ/stellar ratio

| Rank | Galaxy | Mτ/M* | τ fraction |
|------|--------|-------|------------|
| 1 | Tucana IV | 1e+03 | 0.999 |
| 2 | Ursa Major I | 718 | 0.999 |
| 3 | Tucana II | 652 | 0.998 |
| 4 | Ursa Major II | 638 | 0.998 |
| 5 | Eridanus IV | 630 | 0.998 |
| 6 | Columba I | 588 | 0.998 |
| 7 | Bootes III | 523 | 0.998 |
| 8 | Andromeda XXVI | 465 | 0.998 |
| 9 | Andromeda XXVII | 445 | 0.998 |
| 10 | Aquarius II | 430 | 0.998 |

### τ-dominated vs other (Mann–Whitney)

| Variable | median (dom.) | median (other) | p |
|----------|---------------|----------------|---|
| stellar_mass_msun | 1.07e+05 | 7.8e+06 | 1.95e-08 |
| luminosity_lsun | 1.07e+05 | 7.8e+06 | 1.95e-08 |
| metallicity_feh | -2.27 | -1.59 | 4.48e-05 |
| half_light_radius_pc | 244 | 825 | 0.00729 |
| velocity_dispersion_kms | 6.05 | 9.4 | 5.7e-05 |

### Tables

- Summary: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominance_summary.csv`
- Population tests: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominant_population_tests.csv`
- Anomaly links: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominant_anomaly_links.csv`

### Interpretation

τ-dominated dwarfs have most dynamical mass in the effective τ component (M_τ,eff / M_dyn ≳ 0.9), treating τ as a dark-matter-like distributed field at half-light — exploratory, not proof of TDF. tau dominated count: **67.0**. median tau mass fraction: **0.9748556053258624**. τ-dominated vs other dwarfs differ significantly (p<0.05) in: stellar_mass_msun, luminosity_lsun, metallicity_feh, half_light_radius_pc, velocity_dispersion_kms. ultra_faint_tau_dominant: 33 τ-dominated galaxies. diffuse_tau_dominant: 30 τ-dominated galaxies. low_metallicity_tau_dominant: 34 τ-dominated galaxies. high_dispersion_tau_dominant: 11 τ-dominated galaxies.

## Dwarf anomaly prediction from τ dominance

Tests whether τ-dominance metrics predict known dwarf anomaly classes (ultra-faint, mass discrepancy, low metallicity, dispersion/size outliers, environment sensitivity). Percentile-based labels are computed **within each catalog run** (McConnachie vs LVDB dwarf-only) without separate threshold tuning.

If τ features improve logistic models or enrich high-τ ranks, TDF gains support as an effective DM-like framework. If not, τ reconstruction may only restate dynamical mass discrepancy.

### Logistic models (baseline vs τ-dominance)

| Anomaly | Model | Bal. acc. | ROC AUC | AIC | ΔAIC |
|---------|-------|-----------|---------|-----|------|
| anomaly_high_mass_discrepancy | baseline | 0.793 | 0.931 | 57.9 | — |
| anomaly_high_mass_discrepancy | tau_dominance | 0.905 | 0.998 | 40.5 | -17.4 |
| anomaly_ultra_faint | baseline | 1.000 | 1.000 | 23.4 | — |
| anomaly_ultra_faint | tau_dominance | 0.985 | 1.000 | 28.1 | 4.6 |
| anomaly_low_metallicity | baseline | 0.831 | 0.947 | 58.1 | — |
| anomaly_low_metallicity | tau_dominance | 0.831 | 0.945 | 62.7 | 4.6 |
| anomaly_high_dispersion | baseline | 0.500 | 0.593 | 99.6 | — |
| anomaly_high_dispersion | tau_dominance | 0.857 | 0.992 | 50.8 | -48.8 |
| anomaly_diffuse | baseline | 0.762 | 0.998 | 51.0 | — |
| anomaly_diffuse | tau_dominance | 0.881 | 0.995 | 47.9 | -3.1 |

### Top-20 τ/stellar enrichment

| Anomaly | Enrichment | Odds ratio |
|---------|------------|------------|
| anomaly_high_mass_discrepancy | 4.00 | nan |
| anomaly_ultra_faint | 1.91 | 7.67 |
| anomaly_low_metallicity | 1.73 | 5.13 |
| anomaly_high_dispersion | 2.20 | 6.60 |
| anomaly_diffuse | 2.00 | 4.82 |
| anomaly_environment_sensitive | nan | nan |

### Tables

- Predictions: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/anomaly_prediction_results.csv`
- Enrichment: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_anomaly_enrichment.csv`

### Interpretation

Dataset **LVDB**: anomaly labels use in-sample 75th-percentile cuts (and fixed ultra-faint / low-metallicity thresholds) — not tuned per anomaly. If τ-dominance features improve logistic prediction (lower AIC, higher AUC) or enrich top-τ ranks with anomalies, τ behaves like an effective DM-like organizer for dwarf oddities. If not, τ may mainly restate dynamical mass discrepancy. τ model beats baseline (ΔAIC<-2) for: anomaly_high_mass_discrepancy, anomaly_high_dispersion, anomaly_diffuse. Strong top-k enrichment: anomaly_high_mass_discrepancy (k=10, ratio=4.00).

## Dwarf diversity problem and τ-field interpretation

Tests whether τ-effective quantities explain dynamical scatter among dwarfs at fixed stellar mass or luminosity — the diversity problem ΛCDM often addresses with feedback and halo assembly. TDF predicts non-universal, galaxy-specific τ.

### τ models explaining diversity residuals

| Residual target | Model | R² | ΔAIC vs intercept | LOOCV R² |
|-----------------|-------|-----|-------------------|----------|
| sigma_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| sigma_residual_at_fixed_mass | tau_model | 0.836 | -140.0 | 0.821 |
| sigma_residual_at_fixed_mass | tau_plus_environment | 0.836 | -140.0 | 0.821 |
| sigma_residual_at_fixed_luminosity | intercept_only | 0.000 | 0.0 | — |
| sigma_residual_at_fixed_luminosity | tau_model | 0.836 | -140.0 | 0.821 |
| sigma_residual_at_fixed_luminosity | tau_plus_environment | 0.836 | -140.0 | 0.821 |
| mass_discrepancy_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| mass_discrepancy_residual_at_fixed_mass | tau_model | 0.364 | -28.9 | 0.269 |
| mass_discrepancy_residual_at_fixed_mass | tau_plus_environment | 0.364 | -28.9 | 0.269 |
| tau_ratio_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| tau_ratio_residual_at_fixed_mass | tau_model | 0.436 | -41.6 | 0.276 |
| tau_ratio_residual_at_fixed_mass | tau_plus_environment | 0.436 | -41.6 | 0.276 |

### Matched-pair correlations (|Δτ| vs |Δσ|)

| Match type | n pairs | Pearson r | p |
|------------|--------:|----------:|---|
| log_luminosity_lsun | 377 | 0.080 | 0.119 |
| log_stellar_mass_msun | 377 | 0.080 | 0.119 |

### Tables

- Residuals: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_residuals.csv`
- Models: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_tau_models.csv`
- Matched pairs: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_matched_pairs.csv`
- Pair correlations: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_pair_correlations.csv`
- Diversity flags: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_anomaly_flags.csv`

### Interpretation

Dwarf diversity analysis tests whether τ-effective quantities explain scatter in dynamics at fixed stellar mass or luminosity — a natural TDF prediction if τ is galaxy-specific and non-universal. τ features improve over intercept-only for: sigma_residual_at_fixed_mass, sigma_residual_at_fixed_luminosity, mass_discrepancy_residual_at_fixed_mass, tau_ratio_residual_at_fixed_mass (ΔAIC<-2). Best τ+environment fit: sigma_residual_at_fixed_mass (R²=0.836).

## Non-kinematic validation: chemistry and history

Tests whether τ-effective quantities explain metallicity and star-formation scatter — independent of σ- and R-derived dynamical estimators.

### τ models for metallicity residuals

| Residual target | Model | R² | ΔAIC vs intercept | LOOCV R² |
|-----------------|-------|-----|-------------------|----------|
| metallicity_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| metallicity_residual_at_fixed_mass | tau_model | 0.014 | 5.0 | -0.093 |
| metallicity_residual_at_fixed_luminosity | intercept_only | 0.000 | 0.0 | — |
| metallicity_residual_at_fixed_luminosity | tau_model | 0.014 | 5.0 | -0.093 |
| metallicity_residual_at_fixed_mass_radius | intercept_only | 0.000 | 0.0 | — |
| metallicity_residual_at_fixed_mass_radius | tau_model | 0.010 | 5.3 | -0.101 |

### Star-formation history

SFH unavailable in this catalog.

### Mass-matched pair correlations (|Δτ| vs |Δ[Fe/H]|)

| n pairs | Pearson r | p |
|--------:|----------:|---|
| 293 | -0.232 | 6.09e-05 |

### Tables

- Residuals: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_residuals.csv`
- Models: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_tau_models.csv`
- SFH: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/sfh_tau_models.csv`
- Matched pairs: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_matched_pairs.csv`
- Pair correlations: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_pair_correlations.csv`

### Interpretation

Non-kinematic validation tests whether τ-effective quantities explain metallicity and star-formation-history scatter, reducing reliance on σ- and R-derived dynamical estimators alone. τ does not consistently beat intercept-only on metallicity residuals; current τ evidence remains primarily dynamical. Mass-matched pairs: |Δτ| correlates with |Δ[Fe/H]| (r=-0.232, p=6.09e-05). SFH unavailable in this catalog.

## LVDB dwarf-only validation

LVDB `comb_all.csv` mixes dwarf galaxies with globular clusters, ultra-compact systems, and other star-cluster-like entries. Mixed-population catalogs can inflate or distort τ fits if compact high-σ objects dominate the dynamical-compactness baseline.

A **conservative dwarf-only filter** removes cluster-like names/types, LVDB `gc_*` table entries, and systems below minimum size/mass/σ thresholds. Replication is re-evaluated on the filtered subset only (no τ re-tuning).

### Filtering summary

- Original ingested rows: **1724**
- Rows removed: **1640**
- Dwarf candidates retained: **84**
- Dynamical-compactness usable (all): **160**
- Dynamical-compactness usable (dwarf-only): **84**

- Filter table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/lvdb_dwarf_filter_summary.csv`

### Exclusion reason counts

| Reason | Count |
|--------|------:|
| name_cluster_like | 558 |
| object_type_cluster | 554 |
| half_light_radius_below_20pc | 403 |
| luminosity_below_1e3 | 57 |
| stellar_mass_below_1e3 | 57 |

_Dwarf-only replication not run._

## Figures

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/visibility_vs_Q_tau_dyn.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/metallicity_vs_Q_tau_combined.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/velocity_dispersion_vs_radius.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/correlation_matrix.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_combined_vs_metallicity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_combined_vs_luminosity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_combined_vs_velocity_dispersion.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_partial_residual_metallicity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/baseline_vs_tau_metallicity_residuals.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/baseline_vs_tau_velocity_residuals.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_model_improvement_bar.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/null_shuffle_tau_delta_aic_hist.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/null_random_proxy_delta_aic_hist.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/dimensional_controls_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/mass_discrepancy_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/predicted_vs_observed_mass_discrepancy.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/residual_mass_discrepancy_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_mass_fraction_vs_stellar_mass.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_to_stellar_ratio_vs_luminosity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/a_tau_eff_vs_radius.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_dominant_top20.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/replication_delta_aic_comparison.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/replication_proxy_effect_comparison.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/lvdb_dwarf_filtering_flow.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/dwarf_only_replication_delta_aic.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_threshold_transition.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/residual_scatter_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/metallicity_scatter_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/dwarf_fragility_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_mass_fraction_distribution.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_to_stellar_ratio_distribution.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_dominance_vs_metallicity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_dominance_vs_luminosity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_dominance_anomaly_counts.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_anomaly_enrichment_bar.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_dominance_vs_anomaly_score.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/anomaly_prediction_auc.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/diversity_sigma_residual_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/diversity_mass_discrepancy_residual_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/matched_pair_delta_sigma_vs_delta_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/diversity_tau_environment_plane.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/metallicity_residual_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/matched_pair_delta_metallicity_vs_delta_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/nonkinematic_tau_model_improvement.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/metallicity_tau_environment_plane.png`

## Future datasets

- DES dwarf catalogs
- SDSS ultra-faint dwarf catalogs
- Gaia-based dwarf kinematic catalogs
- Rubin Observatory future dwarf satellite discoveries
