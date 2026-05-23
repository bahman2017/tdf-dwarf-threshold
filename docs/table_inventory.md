# Table inventory

**Scan path:** `outputs/tables/`  
**Total files:** 50 CSV result tables + 1 auxiliary text file (`fits_columns.txt`)  
**Note:** Many tables append rows per `dataset` (McConnachie_2021_PUBLIC, LVDB); last pipeline run updates shared paths.

**Usefulness key:** CORE = main paper · SUPP = supplementary · ARCH = archive only / omit

---

## Replication & baselines

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `baseline_vs_tau_models.csv` | McConnachie baseline vs τ-augmented regressions (all families) | **CORE** |
| `lvdb_dwarf_only_baseline_vs_tau_models.csv` | LVDB dwarf-only baseline vs τ models | **CORE** |
| `lvdb_baseline_vs_tau_models.csv` | LVDB unfiltered baseline vs τ | SUPP |
| `replication_summary.csv` | Cross-catalog replication criteria | **CORE** |
| `lvdb_dwarf_only_replication_summary.csv` | Dwarf-only replication + unfiltered contrast | **CORE** |
| `lvdb_validation_summary.csv` | LVDB validation metrics | SUPP |
| `lvdb_dwarf_filter_summary.csv` | Row counts and exclusion reasons (1724→84) | **CORE** |

## Structural & partial correlations

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `structural_tau_correlations.csv` | Pearson/Spearman: τ proxies vs structural vars (McConnachie) | SUPP |
| `partial_tau_correlations.csv` | Partial correlations controlling M*, R | SUPP |
| `lvdb_structural_tau_correlations.csv` | LVDB unfiltered structural correlations | ARCH |
| `lvdb_partial_tau_correlations.csv` | LVDB unfiltered partial correlations | ARCH |
| `lvdb_dwarf_only_structural_tau_correlations.csv` | LVDB dwarf-only structural correlations | SUPP |
| `lvdb_dwarf_only_partial_tau_correlations.csv` | LVDB dwarf-only partial correlations | SUPP |

## Null tests & controls

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `null_shuffle_tau_results.csv` | 1000-iter shuffled τ ΔAIC (per iteration) | **CORE** (summarize) |
| `null_random_proxy_results.csv` | Random/permuted proxy null iterations | SUPP |
| `dimensional_control_results.csv` | σ/R scaling controls vs τ | **CORE** |

## Per-galaxy τ reconstruction & dominance

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `per_galaxy_tau_reconstruction.csv` | M_dyn, M_τ,eff, fractions, profile scalars | **CORE** (subset in paper) |
| `tau_reconstruction_correlations.csv` | Correlations of τ metrics with observables | SUPP |
| `tau_dominant_dwarfs.csv` | Ranked τ-dominated systems | SUPP |
| `tau_dominance_summary.csv` | Counts, medians, top-N τ systems | **CORE** |
| `tau_dominant_population_tests.csv` | Mann–Whitney τ-dom vs not by label | SUPP |
| `tau_dominant_anomaly_links.csv` | Cross-tab dominance × anomaly flags | SUPP |

## Mass discrepancy & thresholds

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `mass_discrepancy_results.csv` | log(M_dyn/M_*) models (τ tautological at R²≈1) | SUPP |
| `tau_threshold_tests.csv` | KDE/piecewise threshold candidates | SUPP |

## Residuals & outliers

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `per_galaxy_residuals.csv` | Per-galaxy baseline vs τ residual metrics | SUPP |
| `tau_outlier_rankings.csv` | Ranked outliers by τ improvement | SUPP |

## Population & environment

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `population_tau_sensitivity.csv` | Population comparison tests | SUPP |
| `tau_sensitive_population_summary.csv` | Summary of τ-sensitive populations | SUPP |
| `environment_tau_correlations.csv` | Host distance etc. vs τ | SUPP |
| `environment_augmented_models.csv` | Environment-augmented regressions | SUPP |

## Orbit analysis

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `orbital_tau_correlations.csv` | Orbit parameters vs τ | SUPP |
| `orbital_environment_models.csv` | Orbit+τ augmented models | SUPP |
| `orbit_leave_one_out_robustness.csv` | LOO ΔAIC stability | ARCH |
| `orbit_bootstrap_robustness.csv` | Bootstrap ΔAIC | ARCH |
| `orbit_outlier_sensitivity.csv` | Drop-k outlier tests | ARCH |

## Anomaly prediction

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `anomaly_prediction_results.csv` | Logistic baseline vs τ by anomaly label | **CORE** |
| `tau_anomaly_enrichment.csv` | Top-10/20 enrichment & odds ratios | SUPP |

## Diversity & non-kinematic

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `dwarf_diversity_residuals.csv` | σ, mass discrepancy, τ ratio residuals | SUPP |
| `dwarf_diversity_tau_models.csv` | τ explaining diversity residuals | SUPP |
| `dwarf_diversity_matched_pairs.csv` | Mass/L matched pairs (large) | ARCH |
| `dwarf_diversity_pair_correlations.csv` | \|Δτ\| vs \|Δσ\| correlations | SUPP |
| `dwarf_diversity_anomaly_flags.csv` | Diversity outlier flags | ARCH |
| `nonkinematic_residuals.csv` | [Fe/H] residuals at fixed M*, L, M*+R | SUPP |
| `nonkinematic_tau_models.csv` | τ vs metallicity residual models | **CORE** |
| `nonkinematic_matched_pairs.csv` | Mass-matched chemical pairs (large) | ARCH |
| `nonkinematic_pair_correlations.csv` | \|Δτ\| vs \|Δ[Fe/H]\| | SUPP |
| `sfh_tau_models.csv` | SFH age models or skip message | SUPP |

## Legacy / classification

| Filename | Description | Paper usefulness |
|----------|-------------|------------------|
| `model_summary.csv` | Visibility/classification models (McConnachie) | ARCH |
| `lvdb_model_summary.csv` | LVDB visibility models | ARCH |
| `lvdb_dwarf_only_model_summary.csv` | LVDB dwarf-only visibility models | ARCH |
| `fits_columns.txt` | FITS column manifest | ARCH |

---

## Summary counts

| Tag | Count |
|-----|------:|
| CORE | 14 |
| SUPP | 28 |
| ARCH | 9 |
