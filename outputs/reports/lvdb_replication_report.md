# TDF Dwarf Threshold — Exploratory Report

> **Disclaimer:** This analysis is *not* proof of TDF. It is a phenomenological exploratory test using τ-like coherence proxies.

## Research question

Is dwarf galaxy visibility structured by τ-like coherence proxies, rather than purely random scatter around halo mass?

## Dataset

- Galaxies analyzed: **160**
- Source: **LVDB**

## Correlations (proxies vs is_visible)

| Proxy | Pearson r | p | Spearman r | p | n |
|-------|-----------|---|------------|---|---|
| Q_tau_dyn | nan | nan | nan | nan | 160 |
| Q_tau_baryon | nan | nan | nan | nan | 160 |
| Q_tau_metal | nan | nan | nan | nan | 141 |
| Q_tau_combined | nan | nan | nan | nan | 141 |

## Visible vs not-visible (Mann–Whitney U)

| Proxy | mean visible | mean not visible | p |
|-------|--------------|------------------|---|
| Q_tau_dyn | 7.41 | nan | nan |
| Q_tau_baryon | 7.45e+03 | nan | nan |
| Q_tau_metal | 1.03 | nan | nan |
| Q_tau_combined | 0.0686 | nan | nan |

## Logistic regression

Visibility classification skipped: observed catalog contains only visible systems.
## Real-catalog structural τ analysis

Visibility classification is skipped because all observed systems in the McConnachie catalog are treated as visible. The current test checks whether τ-like coherence proxies organize dwarf structural scatter (metallicity, luminosity, mass, kinematics, and size).

This is **not yet** a full dark-halo visibility test; it is a structural correlation phenomenology step using the observed sample.

### Strongest τ–structure correlations (Pearson)

| Rank | τ proxy | Variable | Space | r | p | n |
|------|---------|----------|-------|---|---|---|
| 1 | Q_tau_combined | half_light_radius_pc | log10 | -0.919 | 4.49e-58 | 141 |
| 2 | Q_tau_dyn | half_light_radius_pc | log10 | -0.765 | 6.02e-32 | 160 |
| 3 | Q_tau_baryon | half_light_radius_pc | log10 | -0.730 | 6.62e-28 | 160 |
| 4 | Q_tau_dyn | velocity_dispersion_kms | linear | 0.509 | 6.19e-12 | 160 |
| 5 | Q_tau_combined | velocity_dispersion_kms | linear | 0.509 | 1.15e-10 | 141 |
| 6 | Q_tau_dyn | metallicity_feh | linear | 0.366 | 7.85e-06 | 141 |
| 7 | Q_tau_baryon | metallicity_feh | linear | 0.328 | 7e-05 | 141 |
| 8 | Q_tau_baryon | luminosity_lsun | log10 | 0.309 | 7.16e-05 | 160 |
| 9 | Q_tau_baryon | stellar_mass_msun | log10 | 0.309 | 7.16e-05 | 160 |
| 10 | Q_tau_combined | metallicity_feh | linear | 0.298 | 0.000339 | 141 |

### Partial correlations (Q_tau_combined | mass, radius)

| Variable | Pearson r | p | n | Controls |
|----------|-----------|---|---|----------|
| metallicity_feh | 0.339 | 3.97e-05 | 141 | stellar_mass_msun,half_light_radius_pc |
| luminosity_lsun | -0.001 | 0.991 | 141 | stellar_mass_msun,half_light_radius_pc |
| stellar_mass_msun | 0.027 | 0.75 | 141 | half_light_radius_pc |
| velocity_dispersion_kms | 0.635 | 2.62e-17 | 141 | stellar_mass_msun,half_light_radius_pc |
| half_light_radius_pc | -0.219 | 0.00921 | 141 | stellar_mass_msun |

### Structural outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/lvdb_structural_tau_correlations.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/lvdb_partial_tau_correlations.csv`

## Baseline comparison

Standard dwarf scaling relations are compared with τ-augmented extensions. If τ-augmented models do not improve over baselines (higher AIC, lower R²), τ is not yet necessary to explain the structural scatter. If τ improves residual structure (lower AIC / ΔAIC < 0), this motivates a TDF interpretation.

| Family | Model | R² | adj R² | RMSE | AIC | ΔAIC | LOOCV R² |
|--------|-------|-----|--------|------|-----|------|----------|
| mass_metallicity | baseline | 0.267 | 0.262 | 0.553 | -163.1 | 0.0 | — |
| luminosity_metallicity | baseline | 0.267 | 0.262 | 0.553 | -163.1 | 0.0 | — |
| dynamical_compactness | baseline | 0.372 | 0.364 | 7.06 | 631.3 | 0.0 | — |
| mass_metallicity | baseline_plus_log_Q_tau_dyn | 0.371 | 0.362 | 0.512 | -182.6 | -19.6 | — |
| mass_metallicity | baseline_plus_log_Q_tau_baryon | 0.438 | 0.429 | 0.485 | -198.3 | -35.3 | — |
| mass_metallicity | baseline_plus_log_Q_tau_combined | 0.347 | 0.338 | 0.522 | -177.3 | -14.2 | — |
| luminosity_metallicity | baseline_plus_log_Q_tau_dyn | 0.371 | 0.362 | 0.512 | -182.6 | -19.6 | — |
| luminosity_metallicity | baseline_plus_log_Q_tau_baryon | 0.438 | 0.429 | 0.485 | -198.3 | -35.3 | — |
| luminosity_metallicity | baseline_plus_log_Q_tau_combined | 0.347 | 0.338 | 0.522 | -177.3 | -14.2 | — |
| dynamical_compactness | baseline_plus_log_Q_tau_dyn | 0.621 | 0.613 | 5.48 | 552.6 | -78.7 | — |
| dynamical_compactness | baseline_plus_log_Q_tau_baryon | 0.372 | 0.359 | 7.06 | 633.3 | 2.0 | — |
| dynamical_compactness | baseline_plus_log_Q_tau_combined | 0.695 | 0.689 | 2.77 | 295.5 | -335.8 | — |

- Table: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/lvdb_baseline_vs_tau_models.csv`

## Residual structure and τ-sensitive outliers

Per-galaxy residuals compare each baseline scaling relation with its lowest-AIC τ-augmented extension. Positive residual improvement means the τ model fits that galaxy better (smaller absolute residual).

- Fraction of galaxy–family rows with positive improvement: **75.4%**
- Strongly τ-helped (top quartile): **105**
- Strongly τ-hurt (bottom quartile): **105**

τ improvement appears **distributed** across many galaxies rather than driven by one or two points alone.

### Most improved by τ (top 3 per family)
- **IC 1613** (dynamical_compactness): improvement = 6.05
- **Kim 1** (dynamical_compactness): improvement = 5.93
- **Segue 1** (dynamical_compactness): improvement = 5.81
- **Terzan 6** (mass_metallicity): improvement = 0.46
- **Terzan 6** (luminosity_metallicity): improvement = 0.46
- **UCD 330** (luminosity_metallicity): improvement = 0.405
- **UCD 330** (mass_metallicity): improvement = 0.405
- **Fornax-GC4** (luminosity_metallicity): improvement = 0.403
- **Fornax-GC4** (mass_metallicity): improvement = 0.403

### Most worsened by τ (bottom 3 per family)

- **Gaia 1** (dynamical_compactness): improvement = -6.26
- **Garro 1** (dynamical_compactness): improvement = -5.29
- **NGC 6822** (dynamical_compactness): improvement = -3.09
- **Andromeda XIX** (luminosity_metallicity): improvement = -0.488
- **Andromeda XIX** (mass_metallicity): improvement = -0.488
- **Fornax-GC3** (mass_metallicity): improvement = -0.439
- **Fornax-GC3** (luminosity_metallicity): improvement = -0.439
- **NGC 7078** (mass_metallicity): improvement = -0.439
- **NGC 7078** (luminosity_metallicity): improvement = -0.439

### Residual outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/per_galaxy_residuals.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_outlier_rankings.csv`

## Population separation

Tests whether galaxies strongly helped by τ-augmented models cluster in ultra-faint vs classical, low- vs high-metallicity, compact vs diffuse, dispersion outliers, or heuristic host groups (MW-like vs M31).

No population label shows a statistically significant (p < 0.05) difference in τ-sensitive score at this sample size. τ help does not clearly cluster into ultra-faint, metallicity, compactness, dispersion, or host-group bins under these heuristics.

### Group comparison (τ-sensitive score)

| Label | Group | n | mean | median | p (vs opposite) |
|-------|-------|---|------|--------|-----------------|
| is_ultra_faint | in | 74 | 1.53 | 1.92 | 0.202 |
| is_classical_dwarf | in | 86 | 1.21 | 1.78 | 0.202 |
| is_low_metallicity | in | 54 | 1.44 | 1.89 | 0.72 |
| is_high_metallicity | in | 87 | 1.32 | 1.89 | 0.72 |
| is_compact | in | 80 | 1.26 | 1.88 | 0.302 |
| is_diffuse | in | 80 | 1.5 | 1.91 | 0.302 |
| is_high_dispersion | in | 39 | 1.28 | 1.86 | 0.882 |
| is_low_dispersion | in | 40 | 1.31 | 1.85 | 0.647 |
| host_group=Unknown | in | 99 | 1.39 | 1.9 | 0.457 |
| host_group=Local_Group_other_or_MW_like | in | 35 | 1.36 | 1.86 | 0.826 |
| host_group=M31_group | in | 26 | 1.19 | 1.75 | 0.411 |

### Top τ-sensitive galaxies

- **IC 1613** (score=3.63, host=Unknown, ultra-faint=False)
- **Kim 1** (score=3.5, host=Unknown, ultra-faint=True)
- **Eridanus IV** (score=3.37, host=Unknown, ultra-faint=True)
- **Crater II** (score=3.29, host=Unknown, ultra-faint=False)
- **Willman 1** (score=3.25, host=Unknown, ultra-faint=True)
- **Cassiopeia III** (score=3.13, host=Unknown, ultra-faint=False)
- **Tucana IV** (score=3.1, host=Local_Group_other_or_MW_like, ultra-faint=True)
- **Columba I** (score=3.06, host=Unknown, ultra-faint=True)
- **Ursa Major II** (score=3.06, host=Local_Group_other_or_MW_like, ultra-faint=True)
- **Andromeda XXV** (score=3.03, host=M31_group, ultra-faint=False)

### Population outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/population_tau_sensitivity.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/tau_sensitive_population_summary.csv`

## Environment-aware τ analysis

Relates τ sensitivity to host environment using distance proxies and a tidal term σ² / (R_half × D_host). Tests whether τ effects strengthen near hosts or under higher tidal influence.

| Variable | Pearson r | p | Spearman r | n |
|----------|-----------|---|------------|---|
| host_distance_kpc | -0.263 | 0.0769 | -0.212 | 46 |
| tidal_tau_proxy | -0.432 | 0.0027 | -0.084 | 46 |
| log_tidal_tau_proxy | -0.186 | 0.216 | -0.084 | 46 |
| Q_tau_dyn | 0.096 | 0.259 | -0.115 | 141 |
| Q_tau_combined | -0.088 | 0.302 | -0.060 | 141 |

No significant linear trend of τ sensitivity with host-distance proxy at p < 0.05. dynamical_compactness: adding environment/tidal proxy improves AIC over τ-only. Limitations: host distances are approximate; M31 systems use galaxy distance as a placeholder (approximation_used=True); Unknown hosts excluded from distance-based tidal estimates.

### Environment-augmented models

| Family | Model type | R² | RMSE | AIC | ΔAIC vs baseline |
|--------|------------|-----|------|-----|------------------|
| mass_metallicity | baseline | 0.267 | 0.553 | -163.1 | 0.0 |
| mass_metallicity | tau_only | 0.438 | 0.485 | -198.3 | -35.3 |
| mass_metallicity | tau_plus_environment | 0.453 | 0.338 | -91.9 | 71.2 |
| luminosity_metallicity | baseline | 0.267 | 0.553 | -163.1 | 0.0 |
| luminosity_metallicity | tau_only | 0.438 | 0.485 | -198.3 | -35.3 |
| luminosity_metallicity | tau_plus_environment | 0.453 | 0.338 | -91.9 | 71.2 |
| dynamical_compactness | baseline | 0.372 | 7.06 | 631.3 | 0.0 |
| dynamical_compactness | tau_only | 0.695 | 2.77 | 295.5 | -335.8 |
| dynamical_compactness | tau_plus_environment | 0.889 | 0.916 | 1.9 | -629.4 |

**Limitations:** Host distances are approximate. M31 satellites use galaxy distance as a placeholder (`approximation_used=True`). Unknown hosts lack `host_distance_kpc` and tidal estimates.

### Environment outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/environment_tau_correlations.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/environment_augmented_models.csv`

## Gaia/orbital-environment τ analysis

Tests whether τ sensitivity for **Milky Way satellites** correlates with orbital history (pericenter, eccentricity, orbital tidal proxy) when an optional Gaia/LVDB orbit table is supplied. M31 and Unknown systems remain on the crude distance-based approximation from the environment step.

Orbital analysis uses 7 MW satellites with pericenter data. More physical proxies (σ²/(R_half×r_peri), e/r_peri) replace crude distance for these systems; M31 and Unknown hosts remain approximate. dynamical_compactness: orbital proxies beat crude tidal (ΔAIC=-19.7). Orbital claims require validated Gaia/LVDB orbits; do not over-interpret heuristic name matching.

- MW satellites with orbit matches: **7**

### Orbital correlations

| Variable | Pearson r | p | n |
|----------|-----------|---|---|
| galactocentric_distance_kpc | -0.008 | 0.987 | 7 |
| pericenter_kpc | 0.338 | 0.459 | 7 |
| apocenter_kpc | 0.210 | 0.651 | 7 |
| eccentricity | -0.180 | 0.699 | 7 |
| orbital_tidal_tau_proxy | -0.109 | 0.816 | 7 |
| orbit_memory_proxy | -0.168 | 0.719 | 7 |
| environment_tau_combined | -0.242 | 0.601 | 7 |

### Orbital model comparison (MW + orbits)

| Family | Model | R² | AIC | ΔAIC vs baseline |
|--------|-------|-----|-----|------------------|
| mass_metallicity | baseline | 0.715 | -14.6 | 0.0 |
| mass_metallicity | tau_only | 0.826 | -16.1 | -1.5 |
| mass_metallicity | tau_plus_crude_tidal | 0.828 | -14.1 | 0.5 |
| mass_metallicity | tau_plus_orbital | 0.847 | -13.0 | 1.6 |
| luminosity_metallicity | baseline | 0.715 | -14.6 | 0.0 |
| luminosity_metallicity | tau_only | 0.826 | -16.1 | -1.5 |
| luminosity_metallicity | tau_plus_crude_tidal | 0.828 | -14.1 | 0.5 |
| luminosity_metallicity | tau_plus_orbital | 0.847 | -13.0 | 1.6 |
| dynamical_compactness | baseline | 0.804 | 10.8 | 0.0 |
| dynamical_compactness | tau_only | 0.970 | -0.4 | -11.2 |
| dynamical_compactness | tau_plus_crude_tidal | 0.971 | 1.5 | -9.3 |
| dynamical_compactness | tau_plus_orbital | 0.999 | -18.1 | -28.9 |

This step is **necessary before any serious environment claim** involving tidal influence on MW dwarfs; without validated orbits, only exploratory distance proxies apply.

### Orbital outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/orbital_tau_correlations.csv`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/orbital_environment_models.csv`

## Independent replication

McConnachie (Nearby Galaxies) is the **discovery** dataset used to define τ-proxy weights, baseline families, and model comparison criteria. The **Local Volume Database (LVDB; Pace 2025)** is an independent catalog for replication only: τ proxies and thresholds are **not** re-tuned on LVDB.

McConnachie was the discovery dataset; LVDB is an independent replication catalog. τ-proxy weights and model families were fixed from McConnachie (no re-tuning on LVDB).  **Replication: pass (strong).** LVDB τ-augmented dynamical compactness improves over baseline (ΔAIC=-78.7, same sign as reference ΔAIC=-24.9).

### Replication criteria (primary)

| LVDB ΔAIC (τ dyn. compactness) | Verdict |
|-------------------------------|---------|
| < −10 | **pass** (strong replication) |
| −10 to 0 | **partial** replication |
| ≥ 0 | **fail** (no replication) |

Overall outcome: **pass**

| Dataset | ΔAIC | Status | n |
|---------|------|--------|---|
| McConnachie | -24.89 | strong | 83 |
| LVDB | -78.72 | strong | 160 |

### Replication outputs

- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/replication_summary.csv`
- Reference metrics: `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/tables/baseline_vs_tau_models.csv`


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
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/replication_delta_aic_comparison.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/replication_proxy_effect_comparison.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_helped_vs_hurt_metallicity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/tau_helped_vs_hurt_velocity.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/per_galaxy_residual_improvement_top20.png`
- `/Users/bahmanmasarratbakhsh/Library/Mobile Documents/com~apple~CloudDocs/TDF/dwarf/tdf-dwarf-threshold/outputs/figures/baseline_residual_vs_tau_residual.png`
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

## Future datasets

- DES dwarf catalogs
- SDSS ultra-faint dwarf catalogs
- Gaia-based dwarf kinematic catalogs
- Rubin Observatory future dwarf satellite discoveries
