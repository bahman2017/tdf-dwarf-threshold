# Paper cleanup plan (documentation only)

**Policy:** No code changes, no file deletions in this step. Use this plan when preparing a journal submission branch or `paper_release/` archive.

---

## 1. Analyses to keep in main narrative

| Stage | Module | Rationale |
|-------|--------|-----------|
| Ingestion + τ proxies | `ingestion.py`, `tau_proxy.py` | Foundation |
| Baseline comparison | `baselines.py` | Core regressions |
| Replication | `replication.py`, `lvdb_validation.py` | Cross-catalog claim |
| LVDB dwarf filter | `lvdb_filters.py` | Contamination control |
| Null / shuffle / dimensional | `null_tests.py` | Falsification |
| Per-galaxy τ reconstruction | `tau_reconstruction.py` | Methods + descriptive |
| τ dominance (summary only) | `tau_dominance.py` | Population context |
| Anomaly prediction (selected labels) | `anomaly_prediction.py` | Organization test |
| Non-kinematic (metallicity only) | `nonkinematic_validation.py` | Honest null chemical result |

---

## 2. Analyses to move to supplementary material

| Stage | Module | Reason |
|-------|--------|--------|
| Threshold / fragility | `thresholds.py` | Exploratory, not replicated criterion |
| Mass discrepancy full tables | `mass_discrepancy.py` | R²≈1 tautology |
| Diversity full tables | `diversity.py` | Circular σ-residual story |
| Residual rankings | `residuals.py` | Internal diagnostics |
| Population sensitivity | `populations.py` | Many splits, small n |
| Environment correlations | `environment.py` | Secondary |
| Orbit + robustness | `orbits.py`, `robustness.py` | Small orbit-n |
| Matched-pair raw CSVs | diversity + nonkinematic | Large, archival |
| LVDB unfiltered replication | `lvdb_validation.py` outputs | Contrasts dwarf-only only |

---

## 3. Analyses to temporarily disable for paper build (optional config)

Suggested `enabled: false` in a `configs/paper_main.yaml` fork:

| Config block | Why disable |
|--------------|-------------|
| `analysis` (visibility target) | Non-physical classification |
| `orbit_robustness` | 3 large CSVs + 3 figures; low n |
| `threshold_analysis` | Not part of core claim |
| `residual_analysis` | Redundant with baselines |
| `population_analysis` | Expands figure count; weak add |
| `diversity_analysis` | Circular; appendix only if kept |

Keep enabled: `baseline_comparison`, `null_tests`, `tau_reconstruction`, `tau_dominance`, `anomaly_prediction`, `nonkinematic_validation`, `lvdb_filters` (LVDB config only).

---

## 4. Redundant pipeline stages / outputs

| Redundancy | Action |
|------------|--------|
| McConnachie + LVDB writing same filenames | Paper build: dataset-specific subdirs OR filter tables by `dataset` column |
| `tau_combined` vs `Q_tau_dyn` replication | Main text: **Q_tau_dyn only**; combined → supplement |
| Multiple residual scatter figures | Keep one; archive others |
| `model_summary.csv` visibility models | Exclude from paper entirely |
| Duplicate LVDB structural tables (filtered vs dwarf-only) | Canonical = **dwarf_only** |

---

## 5. Files safe to archive (not delete)

Create `archive/pre_paper_2026-05-22/` and **copy** (not move) if desired:

### Figures (29 tagged REMOVE in `figure_inventory.md`)

Examples: `visibility_vs_Q_tau_dyn.png`, `correlation_matrix.png`, `orbit_*`, most `tau_sensitivity_vs_*`, `tau_combined_vs_*`, `tau_helped_vs_hurt_*`.

### Tables (9 tagged ARCH in `table_inventory.md`)

Examples: `model_summary.csv`, `lvdb_model_summary.csv`, `fits_columns.txt`, orbit robustness trio, full matched-pair CSVs.

### Reports

- Keep latest `lvdb_dwarf_only_report.md` and `tdf_dwarf_threshold_report.md` as provenance.
- Paper manuscript should **not** paste auto-report text wholesale (too many caveats buried).

---

## 6. Suggested submission folder layout

```
paper_submission/
  manuscript/
  figures_main/          # 6–8 KEEP figures only
  figures_supplement/
  tables_main/           # CORE CSVs → LaTeX tables
  tables_supplement/
  code_availability/     # link to tdf-dwarf-threshold tag
  reproduce.sh           # runs configs/paper_main.yaml
```

---

## 7. Pre-submission checklist

- [ ] Single canonical sample: LVDB **dwarf-only** + McConnachie
- [ ] Main text cites **Q_tau_dyn** primary only
- [ ] Degeneracy figure (σ/R) in main or supplement
- [ ] Non-kinematic section reports **failure** on [Fe/H] ΔAIC (LVDB)
- [ ] Diversity / mass-discrepancy R²≈1 flagged as circular
- [ ] No visibility / is_visible language
- [ ] SFH gap stated explicitly
- [ ] Author list agrees on minimal claim (`paper_core_results.md` §9)
- [ ] Zenodo/code archive tag matches table hashes

---

## 8. Module dependency order (for methods section)

```
ingestion → preprocessing → tau_proxy → structural_analysis → baselines
  → replication / lvdb_filters → null_tests → tau_reconstruction
  → tau_dominance → anomaly_prediction → nonkinematic_validation
```

Optional branches: residuals, thresholds, mass_discrepancy, diversity, environment, orbits.

---

*This plan does not modify the repository; implement via separate branch or release script.*
