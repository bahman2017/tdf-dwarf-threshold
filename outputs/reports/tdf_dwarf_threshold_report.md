# TDF Dwarf Threshold — Exploratory Report

> **Disclaimer:** This analysis is *not* proof of TDF. It is a phenomenological exploratory test using τ-like coherence proxies.

## Research question

Is dwarf galaxy visibility structured by τ-like coherence proxies, rather than purely random scatter around halo mass?

## Dataset

- Galaxies analyzed: **83**
- Source: **McConnachie_2021_PUBLIC**

## Correlations (proxies vs is_visible)

| Proxy | Pearson r | p | Spearman r | p | n |
|-------|-----------|---|------------|---|---|
| Q_tau_dyn | nan | nan | nan | nan | 83 |
| Q_tau_baryon | nan | nan | nan | nan | 83 |
| Q_tau_metal | nan | nan | nan | nan | 81 |
| Q_tau_combined | nan | nan | nan | nan | 81 |

## Visible vs not-visible (Mann–Whitney U)

| Proxy | mean visible | mean not visible | p |
|-------|--------------|------------------|---|
| Q_tau_dyn | 1.29 | nan | nan |
| Q_tau_baryon | 357 | nan | nan |
| Q_tau_metal | 0.0841 | nan | nan |
| Q_tau_combined | 0.0521 | nan | nan |

## Logistic regression

Visibility classification skipped: observed catalog contains only visible systems.
## Real-catalog structural τ analysis

Visibility classification is skipped because all observed systems in the McConnachie catalog are treated as visible. The current test checks whether τ-like coherence proxies organize dwarf structural scatter (metallicity, luminosity, mass, kinematics, and size).

This is **not yet** a full dark-halo visibility test; it is a structural correlation phenomenology step using the observed sample.

### Strongest τ–structure correlations (Pearson)

| Rank | τ proxy | Variable | Space | r | p | n |
|------|---------|----------|-------|---|---|---|
| 1 | Q_tau_baryon | velocity_dispersion_kms | linear | 0.886 | 9.02e-29 | 83 |
| 2 | Q_tau_dyn | velocity_dispersion_kms | linear | 0.884 | 2.08e-28 | 83 |
| 3 | Q_tau_combined | half_light_radius_pc | log10 | -0.789 | 2.06e-18 | 81 |
| 4 | Q_tau_baryon | luminosity_lsun | log10 | 0.775 | 8.55e-18 | 83 |
| 5 | Q_tau_baryon | stellar_mass_msun | log10 | 0.775 | 8.55e-18 | 83 |
| 6 | Q_tau_combined | velocity_dispersion_kms | linear | 0.751 | 6.75e-16 | 81 |
| 7 | Q_tau_baryon | luminosity_lsun | linear | 0.670 | 4.4e-12 | 83 |
| 8 | Q_tau_baryon | stellar_mass_msun | linear | 0.670 | 4.4e-12 | 83 |
| 9 | Q_tau_dyn | luminosity_lsun | linear | 0.654 | 2.04e-11 | 83 |
| 10 | Q_tau_dyn | stellar_mass_msun | linear | 0.654 | 2.04e-11 | 83 |

### Partial correlations (Q_tau_combined | mass, radius)

| Variable | Pearson r | p | n | Controls |
|----------|-----------|---|---|----------|
| metallicity_feh | 0.013 | 0.907 | 81 | stellar_mass_msun,half_light_radius_pc |
| luminosity_lsun | -0.027 | 0.81 | 81 | stellar_mass_msun,half_light_radius_pc |
| stellar_mass_msun | 0.594 | 4.88e-09 | 81 | half_light_radius_pc |
| velocity_dispersion_kms | 0.684 | 1.91e-12 | 81 | stellar_mass_msun,half_light_radius_pc |
| half_light_radius_pc | -0.381 | 0.000452 | 81 | stellar_mass_msun |

### Structural outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/structural_tau_correlations.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/partial_tau_correlations.csv`

## Baseline comparison

Standard dwarf scaling relations are compared with τ-augmented extensions. If τ-augmented models do not improve over baselines (higher AIC, lower R²), τ is not yet necessary to explain the structural scatter. If τ improves residual structure (lower AIC / ΔAIC < 0), this motivates a TDF interpretation.

| Family | Model | R² | adj R² | RMSE | AIC | ΔAIC | LOOCV R² |
|--------|-------|-----|--------|------|-----|------|----------|
| mass_metallicity | baseline | 0.626 | 0.622 | 0.301 | -190.8 | 0.0 | 0.601 |
| luminosity_metallicity | baseline | 0.626 | 0.622 | 0.301 | -190.8 | 0.0 | 0.601 |
| dynamical_compactness | baseline | 0.440 | 0.426 | 7.9 | 349.1 | 0.0 | 0.196 |
| mass_metallicity | baseline_plus_log_Q_tau_dyn | 0.657 | 0.648 | 0.288 | -195.6 | -4.8 | 0.613 |
| mass_metallicity | baseline_plus_log_Q_tau_baryon | 0.637 | 0.628 | 0.296 | -191.1 | -0.3 | 0.590 |
| mass_metallicity | baseline_plus_log_Q_tau_combined | 0.628 | 0.618 | 0.3 | -189.1 | 1.6 | 0.565 |
| luminosity_metallicity | baseline_plus_log_Q_tau_dyn | 0.657 | 0.648 | 0.288 | -195.6 | -4.8 | 0.613 |
| luminosity_metallicity | baseline_plus_log_Q_tau_baryon | 0.637 | 0.628 | 0.296 | -191.1 | -0.3 | 0.590 |
| luminosity_metallicity | baseline_plus_log_Q_tau_combined | 0.628 | 0.618 | 0.3 | -189.1 | 1.6 | 0.565 |
| dynamical_compactness | baseline_plus_log_Q_tau_dyn | 0.595 | 0.580 | 6.72 | 324.2 | -24.9 | 0.240 |
| dynamical_compactness | baseline_plus_log_Q_tau_baryon | 0.440 | 0.419 | 7.9 | 351.1 | 2.0 | 0.196 |
| dynamical_compactness | baseline_plus_log_Q_tau_combined | 0.574 | 0.558 | 6.97 | 322.5 | -26.5 | 0.257 |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/baseline_vs_tau_models.csv`

## Null and falsification tests

These tests ask whether τ-proxy improvements survive shuffled, random, and dimensional fake-proxy controls. If shuffled or random proxies often match τ, the τ signal is likely an artifact. If real τ lies in the extreme tail (low empirical p-value), the signal is nontrivial. If simple dimensional controls beat τ, a TDF interpretation weakens; if τ beats controls, it strengthens.

### Shuffled τ (label permutation)

- Real ΔAIC: **-24.9**
- Null median ΔAIC: **1.6**
- Empirical p-value: **0**
- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/null_shuffle_tau_results.csv`

### Random and permuted fake proxies

| Variant | Null median ΔAIC | p_empirical |
|---------|------------------|-------------|
| gaussian_random | 1.5 | 0 |
| uniform_random | 1.5 | 0 |
| permuted_luminosity | 1.5 | 0 |
| permuted_radius | 1.6 | 0 |
| permuted_velocity_dispersion | 1.7 | 0.006 |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/null_random_proxy_results.csv`

### Dimensional scaling controls

| Control | ΔAIC | Beats τ? |
|---------|------|----------|
| sigma_over_R | -24.9 | yes |
| sigma_times_R | -24.9 | no |
| mass_over_R | 2.0 | no |
| luminosity_over_R | 2.0 | no |
| random_power_proxy | -24.9 | no |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dimensional_control_results.csv`

### Interpretation

Shuffled τ: real ΔAIC=-24.9 lies in the extreme tail (p_empirical=0) — τ improvement is unlikely under label permutation. Fake proxies rarely beat real τ (p<0.05 for all tested variants: gaussian_random, uniform_random, permuted_luminosity, permuted_radius, permuted_velocity_dispersion). Dimensional controls beating τ (dynamical_compactness): sigma_over_R — simple scaling alternatives explain dispersion as well or better.

## Dwarf mass discrepancy and τ

An approximate Wolf-style estimator gives $M_{\mathrm{dyn,1/2}} \approx 580\, R_{1/2}\,\sigma^2$ (M☉), and the effective discrepancy is $M_{\mathrm{dyn}}/M_*$. This probes whether τ-like proxies organize dwarf-scale dynamical mass excess beyond stellar mass and size. **It does not prove full dark-matter replacement** — only whether τ helps explain the observed dwarf dynamical–stellar mass gap.

| Model | R² | adj R² | RMSE | AIC | ΔAIC | n |
|-------|-----|--------|------|-----|------|---|
| baseline | 0.673 | 0.665 | 0.519 | -103.0 | 0.0 | 83 |
| tau_plus_Q_tau_dyn | 1.000 | 1.000 | 9.91e-09 | -3051.3 | -2948.3 | 83 |
| tau_plus_environment | 1.000 | 1.000 | 9.18e-09 | -1988.7 | -1885.7 | 54 |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/mass_discrepancy_results.csv`

### Interpretation

This test asks whether τ-like proxies explain dwarf-scale effective dark-matter-like mass discrepancy (M_dyn / M_*), not full dark-matter replacement. τ (log Q_τ,dyn) improves the baseline discrepancy model (ΔAIC=-2948.3, R²=1.000), suggesting τ organizes dwarf dynamical mass excess beyond mass and size alone. Tidal environment proxy further improves the fit (ΔAIC vs baseline=-1885.7). Caution: Q_τ,dyn is built from σ and R_half, which also enter M_dyn,1/2; near-perfect τ fits may partly reflect shared constructs rather than independent dark-matter phenomenology.

## τ-threshold emergence analysis

Tests whether dwarf galaxies cluster near a τ-like emergence threshold (transition/boundary in Q_τ) versus smooth scaling. If transition-like behavior appears, this supports the idea of τ-defined admissible regions for dwarf-galaxy formation. If no threshold appears, TDF may behave more continuously than step-like. **This is exploratory phenomenology, not proof of TDF.**

### Key tests

| Test | Statistic | Value | p |
|------|-----------|------:|---:|
| kde_density_peak | kde_peak_x | 0.0002271 | — |
| kde_low_high_density_ratio | ratio | 17.5 | — |
| variance_increase_low_q_regime | variance_ratio_below_p25_over_above_p75 | 0.05741 | 0.756 |
| clustering_near_percentile_boundary | count_pct_0_10 | 8 | — |
| clustering_near_percentile_boundary | count_pct_10_25 | 12 | — |
| clustering_near_percentile_boundary | count_pct_25_50 | 20 | — |
| quantile_transition_abs_residual | mean_below_p10 | 3.108 | 0.533 |
| quantile_transition_abs_residual | variance_ratio_below_p10 | 0.1872 | 0.533 |
| quantile_transition_abs_residual | mean_below_p25 | 3.44 | 0.67 |
| quantile_transition_abs_residual | variance_ratio_below_p25 | 0.1532 | 0.67 |
| quantile_transition_abs_residual | mean_below_p33 | 3.619 | 0.916 |
| quantile_transition_abs_residual | variance_ratio_below_p33 | 0.1529 | 0.916 |

- Full table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_threshold_tests.csv`

### Piecewise vs single-line (|residual| vs Q_τ)

- Best breakpoint Q_τ ≈ **0.05177**
- Slope below / above: **-52** / **0.673**
- ΔAIC (piecewise − single): **3.0**

### Interpretation

τ-threshold emergence tests look for transition/boundary behavior in τ proxies (allowed geometric regions) versus smooth scaling. Single-line fit preferred over piecewise (ΔAIC=3.0) — more continuous behavior. No strong threshold signature detected — TDF phenomenology may be more continuous than step-like in this sample.

## Per-galaxy τ reconstruction

Instead of a single universal τ formula, each dwarf receives an **effective τ component** inferred from kinematics: $\sigma_{\mathrm{obs}}^2 = \sigma_{\mathrm{bar}}^2 + \sigma_{\tau}^2$, with $M_{	au,\mathrm{eff}} = \max(M_{\mathrm{dyn,1/2}} - M_*, 0)$. This is a distributed geometric field analogue at half-light — **not** a full radial τ-map yet, and **not** proof of dark-matter replacement.

### Outputs

- Per-galaxy table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/per_galaxy_tau_reconstruction.csv`
- Correlations: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_reconstruction_correlations.csv`
- τ-dominant rankings: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominant_dwarfs.csv`

### Strongest τ correlations (|r|, p < 0.05)

| τ metric | Variable | r | p | n |
|----------|----------|---|---|---|
| a_tau_eff_kms2 | Q_tau_dyn | 0.996 | 1.71e-86 | 83 |
| a_tau_eff_kms2 | velocity_dispersion_kms | 0.874 | 4.43e-27 | 83 |
| a_tau_eff_kms2 | stellar_mass_msun | 0.627 | 2.19e-10 | 83 |
| a_tau_eff_kms2 | luminosity_lsun | 0.627 | 2.19e-10 | 83 |
| tau_mass_fraction | stellar_mass_msun | -0.559 | 3.85e-08 | 83 |
| tau_mass_fraction | luminosity_lsun | -0.559 | 3.85e-08 | 83 |
| tau_mass_fraction | metallicity_feh | -0.464 | 1.27e-05 | 81 |
| tau_to_stellar_ratio | host_distance_kpc | -0.386 | 0.00395 | 54 |

### Interpretation

Effective τ is reconstructed per galaxy as the dynamical mass excess M_τ,eff = max(M_dyn,½ − M_*, 0) required by dispersion-supported kinematics — a distributed geometric component, not a single universal τ formula. Sample: **83** galaxies with usable Wolf estimates; median τ mass fraction **0.97**; **75** have τ fraction > 0.5. Each row in the per-galaxy table is a first step toward τ-map reconstruction (half-light effective estimates only). Strongest association: a_tau_eff_kms2 vs Q_tau_dyn (r=0.996, p=1.71e-86).

## τ-dominant dwarf populations

Identifies dwarfs where dynamical mass is mostly in the effective τ component (τ mass fraction ≥ 0.9) and links dominance to ultra-faint, diffuse, low-metallicity, high-dispersion, and environment-sensitive anomalies. Supports interpreting τ as an effective dark-matter-like field in dwarfs — **exploratory**, not proof of TDF.

### Summary

- **total_galaxies**: 83.0
- **tau_dominated_count**: 59.0
- **extreme_tau_dominated_count**: 24.0
- **median_tau_mass_fraction**: 0.973291640997906
- **median_tau_to_stellar_ratio**: 36.441461675784616

### Top τ/stellar ratio

| Rank | Galaxy | Mτ/M* | τ fraction |
|------|--------|-------|------------|
| 1 | Tucana2 | 2.49e+03 | 1.000 |
| 2 | Grus1 | 1.94e+03 | 0.999 |
| 3 | Bootes2 | 1.84e+03 | 0.999 |
| 4 | Phoenix2 | 1.53e+03 | 0.999 |
| 5 | UrsaMajor(1) | 823 | 0.999 |
| 6 | Segue(1) | 819 | 0.999 |
| 7 | UrsaMajor2 | 779 | 0.999 |
| 8 | Carina3 | 706 | 0.999 |
| 9 | Tucana4 | 643 | 0.998 |
| 10 | Aquarius2 | 569 | 0.998 |

### τ-dominated vs other (Mann–Whitney)

| Variable | median (dom.) | median (other) | p |
|----------|---------------|----------------|---|
| stellar_mass_msun | 4.61e+04 | 8.72e+06 | 3.61e-09 |
| luminosity_lsun | 4.61e+04 | 8.72e+06 | 3.61e-09 |
| metallicity_feh | -2.1 | -1.4 | 1.07e-07 |
| half_light_radius_pc | 219 | 478 | 0.0023 |
| velocity_dispersion_kms | 6.4 | 9.9 | 0.00325 |
| pericenter_kpc | 47 | 62.5 | 0.202 |

### Tables

- Summary: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominance_summary.csv`
- Population tests: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominant_population_tests.csv`
- Anomaly links: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_dominant_anomaly_links.csv`

### Interpretation

τ-dominated dwarfs have most dynamical mass in the effective τ component (M_τ,eff / M_dyn ≳ 0.9), treating τ as a dark-matter-like distributed field at half-light — exploratory, not proof of TDF. tau dominated count: **59.0**. median tau mass fraction: **0.973291640997906**. τ-dominated vs other dwarfs differ significantly (p<0.05) in: stellar_mass_msun, luminosity_lsun, metallicity_feh, half_light_radius_pc, velocity_dispersion_kms. ultra_faint_tau_dominant: 34 τ-dominated galaxies. diffuse_tau_dominant: 25 τ-dominated galaxies. low_metallicity_tau_dominant: 31 τ-dominated galaxies. high_dispersion_tau_dominant: 9 τ-dominated galaxies. environment_sensitive_tau_dominant: 12 τ-dominated galaxies.

## Dwarf anomaly prediction from τ dominance

Tests whether τ-dominance metrics predict known dwarf anomaly classes (ultra-faint, mass discrepancy, low metallicity, dispersion/size outliers, environment sensitivity). Percentile-based labels are computed **within each catalog run** (McConnachie vs LVDB dwarf-only) without separate threshold tuning.

If τ features improve logistic models or enrich high-τ ranks, TDF gains support as an effective DM-like framework. If not, τ reconstruction may only restate dynamical mass discrepancy.

### Logistic models (baseline vs τ-dominance)

| Anomaly | Model | Bal. acc. | ROC AUC | AIC | ΔAIC |
|---------|-------|-----------|---------|-----|------|
| anomaly_high_mass_discrepancy | baseline | 0.856 | 0.935 | 55.6 | — |
| anomaly_high_mass_discrepancy | tau_dominance | 0.929 | 0.997 | 36.2 | -19.3 |
| anomaly_ultra_faint | baseline | 0.985 | 1.000 | 24.0 | — |
| anomaly_ultra_faint | tau_dominance | 1.000 | 1.000 | 28.7 | 4.7 |
| anomaly_low_metallicity | baseline | 0.771 | 0.839 | 84.5 | — |
| anomaly_low_metallicity | tau_dominance | 0.750 | 0.844 | 88.3 | 3.8 |
| anomaly_high_dispersion | baseline | 0.483 | 0.676 | 93.7 | — |
| anomaly_high_dispersion | tau_dominance | 0.816 | 0.985 | 49.4 | -44.3 |
| anomaly_diffuse | baseline | 0.857 | 1.000 | 44.3 | — |
| anomaly_diffuse | tau_dominance | 0.968 | 0.998 | 40.7 | -3.6 |
| anomaly_environment_sensitive | baseline | 0.500 | 0.583 | 104.6 | — |
| anomaly_environment_sensitive | tau_dominance | 0.533 | 0.621 | 107.9 | 3.4 |

### Top-20 τ/stellar enrichment

| Anomaly | Enrichment | Odds ratio |
|---------|------------|------------|
| anomaly_high_mass_discrepancy | 3.95 | nan |
| anomaly_ultra_faint | 2.02 | 14.17 |
| anomaly_low_metallicity | 1.76 | 5.40 |
| anomaly_high_dispersion | 2.77 | 18.67 |
| anomaly_diffuse | 1.19 | 1.37 |
| anomaly_environment_sensitive | 1.56 | 2.62 |

### Tables

- Predictions: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/anomaly_prediction_results.csv`
- Enrichment: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_anomaly_enrichment.csv`

### Interpretation

Dataset **McConnachie_2021_PUBLIC**: anomaly labels use in-sample 75th-percentile cuts (and fixed ultra-faint / low-metallicity thresholds) — not tuned per anomaly. If τ-dominance features improve logistic prediction (lower AIC, higher AUC) or enrich top-τ ranks with anomalies, τ behaves like an effective DM-like organizer for dwarf oddities. If not, τ may mainly restate dynamical mass discrepancy. τ model beats baseline (ΔAIC<-2) for: anomaly_high_mass_discrepancy, anomaly_high_dispersion, anomaly_diffuse. Strong top-k enrichment: anomaly_high_mass_discrepancy (k=10, ratio=3.95).

## Dwarf diversity problem and τ-field interpretation

Tests whether τ-effective quantities explain dynamical scatter among dwarfs at fixed stellar mass or luminosity — the diversity problem ΛCDM often addresses with feedback and halo assembly. TDF predicts non-universal, galaxy-specific τ.

### τ models explaining diversity residuals

| Residual target | Model | R² | ΔAIC vs intercept | LOOCV R² |
|-----------------|-------|-----|-------------------|----------|
| sigma_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| sigma_residual_at_fixed_mass | tau_model | 0.853 | -178.8 | 0.839 |
| sigma_residual_at_fixed_mass | tau_plus_environment | 0.904 | 118.0 | 0.787 |
| sigma_residual_at_fixed_luminosity | intercept_only | 0.000 | 0.0 | — |
| sigma_residual_at_fixed_luminosity | tau_model | 0.853 | -178.8 | 0.839 |
| sigma_residual_at_fixed_luminosity | tau_plus_environment | 0.904 | 118.0 | 0.787 |
| mass_discrepancy_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| mass_discrepancy_residual_at_fixed_mass | tau_model | 0.385 | -71.7 | 0.325 |
| mass_discrepancy_residual_at_fixed_mass | tau_plus_environment | 0.553 | 54.1 | 0.002 |
| tau_ratio_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| tau_ratio_residual_at_fixed_mass | tau_model | 0.318 | -24.6 | 0.226 |
| tau_ratio_residual_at_fixed_mass | tau_plus_environment | 0.350 | 72.5 | -0.450 |

### Matched-pair correlations (|Δτ| vs |Δσ|)

| Match type | n pairs | Pearson r | p |
|------------|--------:|----------:|---|
| log_luminosity_lsun | 309 | 0.078 | 0.17 |
| log_stellar_mass_msun | 309 | 0.078 | 0.17 |

### Tables

- Residuals: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_residuals.csv`
- Models: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_tau_models.csv`
- Matched pairs: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_matched_pairs.csv`
- Pair correlations: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_pair_correlations.csv`
- Diversity flags: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/dwarf_diversity_anomaly_flags.csv`

### Interpretation

Dwarf diversity analysis tests whether τ-effective quantities explain scatter in dynamics at fixed stellar mass or luminosity — a natural TDF prediction if τ is galaxy-specific and non-universal. τ features improve over intercept-only for: sigma_residual_at_fixed_mass, sigma_residual_at_fixed_luminosity, mass_discrepancy_residual_at_fixed_mass, tau_ratio_residual_at_fixed_mass (ΔAIC<-2). Best τ+environment fit: sigma_residual_at_fixed_mass (R²=0.904).

## Non-kinematic validation: chemistry and history

Tests whether τ-effective quantities explain metallicity and star-formation scatter — independent of σ- and R-derived dynamical estimators.

### τ models for metallicity residuals

| Residual target | Model | R² | ΔAIC vs intercept | LOOCV R² |
|-----------------|-------|-----|-------------------|----------|
| metallicity_residual_at_fixed_mass | intercept_only | 0.000 | 0.0 | — |
| metallicity_residual_at_fixed_mass | tau_model | 0.136 | -1.2 | 0.023 |
| metallicity_residual_at_fixed_mass | tau_plus_environment | 0.492 | 138.8 | -0.584 |
| metallicity_residual_at_fixed_luminosity | intercept_only | 0.000 | 0.0 | — |
| metallicity_residual_at_fixed_luminosity | tau_model | 0.136 | -1.2 | 0.023 |
| metallicity_residual_at_fixed_luminosity | tau_plus_environment | 0.492 | 138.8 | -0.584 |
| metallicity_residual_at_fixed_mass_radius | intercept_only | 0.000 | 0.0 | — |
| metallicity_residual_at_fixed_mass_radius | tau_model | 0.074 | 4.5 | -0.053 |
| metallicity_residual_at_fixed_mass_radius | tau_plus_environment | 0.405 | 141.2 | -0.862 |

### Star-formation history

SFH unavailable in this catalog.

### Mass-matched pair correlations (|Δτ| vs |Δ[Fe/H]|)

| n pairs | Pearson r | p |
|--------:|----------:|---|
| 300 | 0.189 | 0.000973 |

### Tables

- Residuals: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_residuals.csv`
- Models: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_tau_models.csv`
- SFH: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/sfh_tau_models.csv`
- Matched pairs: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_matched_pairs.csv`
- Pair correlations: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/nonkinematic_pair_correlations.csv`

### Interpretation

Non-kinematic validation tests whether τ-effective quantities explain metallicity and star-formation-history scatter, reducing reliance on σ- and R-derived dynamical estimators alone. τ does not consistently beat intercept-only on metallicity residuals; current τ evidence remains primarily dynamical. Best τ+environment metallicity fit: metallicity_residual_at_fixed_mass (R²=0.492). Mass-matched pairs: |Δτ| correlates with |Δ[Fe/H]| (r=0.189, p=0.000973). SFH unavailable in this catalog.

## Residual structure and τ-sensitive outliers

Per-galaxy residuals compare each baseline scaling relation with its lowest-AIC τ-augmented extension. Positive residual improvement means the τ model fits that galaxy better (smaller absolute residual).

- Fraction of galaxy–family rows with positive improvement: **55.1%**
- Strongly τ-helped (top quartile): **60**
- Strongly τ-hurt (bottom quartile): **60**

τ improvement appears **distributed** across many galaxies rather than driven by one or two points alone.

### Most improved by τ (top 3 per family)
- **M32** (dynamical_compactness): improvement = 6.89
- **AndromedaXXVII** (dynamical_compactness): improvement = 6.48
- **AndromedaIX** (dynamical_compactness): improvement = 5.25
- **M32** (mass_metallicity): improvement = 0.316
- **M32** (luminosity_metallicity): improvement = 0.316
- **Bootes2** (mass_metallicity): improvement = 0.171
- **Bootes2** (luminosity_metallicity): improvement = 0.171
- **AndromedaXXV** (mass_metallicity): improvement = 0.152
- **AndromedaXXV** (luminosity_metallicity): improvement = 0.152

### Most worsened by τ (bottom 3 per family)

- **Tucana3** (dynamical_compactness): improvement = -14.9
- **SagittariusdSph** (dynamical_compactness): improvement = -9.72
- **Crater2** (dynamical_compactness): improvement = -3.37
- **Tucana3** (luminosity_metallicity): improvement = -0.357
- **Tucana3** (mass_metallicity): improvement = -0.357
- **Antlia2** (luminosity_metallicity): improvement = -0.157
- **Antlia2** (mass_metallicity): improvement = -0.157
- **AndromedaXIX** (mass_metallicity): improvement = -0.133
- **AndromedaXIX** (luminosity_metallicity): improvement = -0.133

### Residual outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/per_galaxy_residuals.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_outlier_rankings.csv`

## Population separation

Tests whether galaxies strongly helped by τ-augmented models cluster in ultra-faint vs classical, low- vs high-metallicity, compact vs diffuse, dispersion outliers, or heuristic host groups (MW-like vs M31).

No population label shows a statistically significant (p < 0.05) difference in τ-sensitive score at this sample size. τ help does not clearly cluster into ultra-faint, metallicity, compactness, dispersion, or host-group bins under these heuristics.

### Group comparison (τ-sensitive score)

| Label | Group | n | mean | median | p (vs opposite) |
|-------|-------|---|------|--------|-----------------|
| is_ultra_faint | in | 35 | 0.347 | 0.528 | 0.852 |
| is_classical_dwarf | in | 48 | 0.343 | 0.221 | 0.852 |
| is_low_metallicity | in | 33 | 0.208 | 0.34 | 0.697 |
| is_high_metallicity | in | 48 | 0.438 | 0.262 | 0.697 |
| is_compact | in | 41 | 0.591 | 1.23 | 0.152 |
| is_diffuse | in | 42 | 0.104 | 0.17 | 0.152 |
| is_high_dispersion | in | 21 | 0.573 | 0.442 | 0.366 |
| is_low_dispersion | in | 21 | 0.784 | 1.6 | 0.0981 |
| host_group=Unknown | in | 24 | -0.172 | 0.0671 | 0.099 |
| host_group=Local_Group_other_or_MW_like | in | 31 | 0.656 | 0.804 | 0.116 |
| host_group=M31_group | in | 28 | 0.465 | 0.238 | 1 |

### Top τ-sensitive galaxies

- **M32** (score=4.01, host=M31_group, ultra-faint=False)
- **Tucana2** (score=3.27, host=Local_Group_other_or_MW_like, ultra-faint=True)
- **UrsaMajor(1)** (score=2.86, host=Local_Group_other_or_MW_like, ultra-faint=True)
- **NGC205** (score=2.74, host=Unknown, ultra-faint=False)
- **Bootes2** (score=2.72, host=Local_Group_other_or_MW_like, ultra-faint=True)
- **AndromedaXVI** (score=2.7, host=M31_group, ultra-faint=False)
- **AndromedaXV** (score=2.69, host=M31_group, ultra-faint=False)
- **AndromedaXXX** (score=2.67, host=M31_group, ultra-faint=False)
- **AndromedaXXV** (score=2.59, host=M31_group, ultra-faint=False)
- **WLM** (score=2.47, host=Local_Group_other_or_MW_like, ultra-faint=False)

### Population outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/population_tau_sensitivity.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_sensitive_population_summary.csv`

## Environment-aware τ analysis

Relates τ sensitivity to host environment using distance proxies and a tidal term σ² / (R_half × D_host). Tests whether τ effects strengthen near hosts or under higher tidal influence.

| Variable | Pearson r | p | Spearman r | n |
|----------|-----------|---|------------|---|
| host_distance_kpc | -0.063 | 0.654 | -0.031 | 53 |
| tidal_tau_proxy | 0.336 | 0.014 | 0.106 | 53 |
| log_tidal_tau_proxy | 0.158 | 0.259 | 0.106 | 53 |
| Q_tau_dyn | 0.227 | 0.0417 | 0.112 | 81 |
| Q_tau_combined | 0.250 | 0.0244 | 0.164 | 81 |

No significant linear trend of τ sensitivity with host-distance proxy at p < 0.05. dynamical_compactness: adding environment/tidal proxy improves AIC over τ-only. Limitations: host distances are approximate; M31 systems use galaxy distance as a placeholder (approximation_used=True); Unknown hosts excluded from distance-based tidal estimates.

### Environment-augmented models

| Family | Model type | R² | RMSE | AIC | ΔAIC vs baseline |
|--------|------------|-----|------|-----|------------------|
| mass_metallicity | baseline | 0.626 | 0.301 | -190.8 | 0.0 |
| mass_metallicity | tau_only | 0.657 | 0.288 | -195.6 | -4.8 |
| mass_metallicity | tau_plus_environment | 0.698 | 0.229 | -148.3 | 42.4 |
| luminosity_metallicity | baseline | 0.626 | 0.301 | -190.8 | 0.0 |
| luminosity_metallicity | tau_only | 0.657 | 0.288 | -195.6 | -4.8 |
| luminosity_metallicity | tau_plus_environment | 0.698 | 0.229 | -148.3 | 42.4 |
| dynamical_compactness | baseline | 0.440 | 7.9 | 349.1 | 0.0 |
| dynamical_compactness | tau_only | 0.574 | 6.97 | 322.5 | -26.5 |
| dynamical_compactness | tau_plus_environment | 0.724 | 6.3 | 205.1 | -144.0 |

**Limitations:** Host distances are approximate. M31 satellites use galaxy distance as a placeholder (`approximation_used=True`). Unknown hosts lack `host_distance_kpc` and tidal estimates.

### Environment outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/environment_tau_correlations.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/environment_augmented_models.csv`

## Gaia/orbital-environment τ analysis

Tests whether τ sensitivity for **Milky Way satellites** correlates with orbital history (pericenter, eccentricity, orbital tidal proxy) when an optional Gaia/LVDB orbit table is supplied. M31 and Unknown systems remain on the crude distance-based approximation from the environment step.

Orbital analysis uses 20 MW satellites with pericenter data. More physical proxies (σ²/(R_half×r_peri), e/r_peri) replace crude distance for these systems; M31 and Unknown hosts remain approximate. Orbital claims require validated Gaia/LVDB orbits; do not over-interpret heuristic name matching.

- MW satellites with orbit matches: **20**

### Orbital correlations

| Variable | Pearson r | p | n |
|----------|-----------|---|---|
| galactocentric_distance_kpc | 0.399 | 0.0811 | 20 |
| pericenter_kpc | 0.350 | 0.131 | 20 |
| apocenter_kpc | 0.370 | 0.108 | 20 |
| eccentricity | 0.423 | 0.0628 | 20 |
| orbital_tidal_tau_proxy | 0.171 | 0.47 | 20 |
| orbit_memory_proxy | -0.113 | 0.637 | 20 |
| environment_tau_combined | -0.057 | 0.812 | 20 |

### Orbital model comparison (MW + orbits)

| Family | Model | R² | AIC | ΔAIC vs baseline |
|--------|-------|-----|-----|------------------|
| mass_metallicity | baseline | 0.612 | -50.6 | 0.0 |
| mass_metallicity | tau_only | 0.743 | -56.8 | -6.2 |
| mass_metallicity | tau_plus_crude_tidal | 0.751 | -55.5 | -4.9 |
| mass_metallicity | tau_plus_orbital | 0.778 | -55.8 | -5.2 |
| luminosity_metallicity | baseline | 0.612 | -50.6 | 0.0 |
| luminosity_metallicity | tau_only | 0.743 | -56.8 | -6.2 |
| luminosity_metallicity | tau_plus_crude_tidal | 0.751 | -55.5 | -4.9 |
| luminosity_metallicity | tau_plus_orbital | 0.778 | -55.8 | -5.2 |
| dynamical_compactness | baseline | 0.400 | 36.7 | 0.0 |
| dynamical_compactness | tau_only | 0.969 | -20.2 | -57.0 |
| dynamical_compactness | tau_plus_crude_tidal | 0.973 | -20.9 | -57.7 |
| dynamical_compactness | tau_plus_orbital | 0.972 | -18.3 | -55.0 |

This step is **necessary before any serious environment claim** involving tidal influence on MW dwarfs; without validated orbits, only exploratory distance proxies apply.

### Orbital outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/orbital_tau_correlations.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/orbital_environment_models.csv`

### Orbit robustness checks

mass_metallicity leave-one-out: τ+orbit beats τ-only in 15% of exclusions (20 galaxies).  Largest LOO degradation when omitting UrsaMinor (ΔAIC orbit−τ = 2.2). luminosity_metallicity leave-one-out: τ+orbit beats τ-only in 15% of exclusions (20 galaxies).  Largest LOO degradation when omitting UrsaMinor (ΔAIC orbit−τ = 2.2). dynamical_compactness leave-one-out: τ+orbit beats τ-only in 5% of exclusions (20 galaxies).  Largest LOO degradation when omitting Sextans(1) (ΔAIC orbit−τ = 2.5). mass_metallicity bootstrap median ΔAIC(orbit−τ) = -1.30 (60% of 1000 draws favor orbit). luminosity_metallicity bootstrap median ΔAIC(orbit−τ) = -1.19 (61% of 1000 draws favor orbit). dynamical_compactness bootstrap median ΔAIC(orbit−τ) = -0.44 (54% of 1000 draws favor orbit). mass_metallicity: excluding Fornax changes ΔAIC(orbit−τ) modestly (1.0 → -0.1). luminosity_metallicity: excluding Fornax changes ΔAIC(orbit−τ) modestly (1.0 → -0.1). dynamical_compactness: excluding Bootes2 changes ΔAIC(orbit−τ) modestly (2.0 → -1.7).

Leave-one-out refits test whether τ+orbital improvements survive when each MW satellite is omitted. Bootstrap resampling (1000 draws) estimates the distribution of ΔAIC(τ+orbit − τ-only). Outlier sensitivity drops the highest-|residual| systems under the orbital model.

| Check | Interpretation |
|-------|----------------|
| Leave-one-out | If τ+orbit beats τ-only in most exclusions, gains are not driven by a single galaxy. |
| Bootstrap median ΔAIC | Negative median implies orbit terms help on typical resampled subsets. |
| Top-leverage drop | Large swing when excluding one name suggests a single outlier drives the effect. |

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/orbit_leave_one_out_robustness.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/orbit_bootstrap_robustness.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/orbit_outlier_sensitivity.csv`

- LOO rows: **60** (3 families × satellites)
- Bootstrap median ΔAIC (orbit−τ), dynamical_compactness: **-0.44**
- Bootstrap median ΔAIC (orbit−τ), luminosity_metallicity: **-1.19**
- Bootstrap median ΔAIC (orbit−τ), mass_metallicity: **-1.30**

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
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_helped_vs_hurt_metallicity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_helped_vs_hurt_velocity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/per_galaxy_residual_improvement_top20.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/baseline_residual_vs_tau_residual.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_threshold_transition.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/residual_scatter_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/metallicity_scatter_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/dwarf_fragility_vs_tau.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_by_ultra_faint.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_by_metallicity_group.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_by_host_group.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_vs_luminosity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_vs_metallicity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_vs_host_distance.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_vs_tidal_tau_proxy.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/environment_model_improvement_bar.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tidal_proxy_by_host_system.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_vs_pericenter.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_vs_eccentricity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_sensitivity_vs_orbital_tidal_proxy.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/orbital_environment_model_improvement_bar.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/orbit_bootstrap_delta_aic_hist.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/orbit_leave_one_out_delta_aic.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/orbit_outlier_sensitivity.png`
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
