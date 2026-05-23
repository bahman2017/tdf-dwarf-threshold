# LVDB independent replication plan

## Purpose

The [Local Volume Database (LVDB)](https://doi.org/10.33232/001c.144859) (Pace 2025) provides an **independent** dwarf-galaxy property table. In `tdf-dwarf-threshold`, LVDB is used only to test whether the τ-dynamical / environment signals found in the **McConnachie** discovery catalog appear again under different data curation and object selection.

McConnachie remains the **discovery** dataset. LVDB is the **replication** dataset.

## Principles (no tuning on LVDB)

1. **Do not tune τ proxies on LVDB.** Use the same `tau_proxy.weights` and formulas as `configs/real_catalog.yaml`.
2. **Reuse McConnachie-defined baselines.** Same three families: mass–metallicity, luminosity–metallicity, dynamical compactness (`src/tdf_dwarf/baselines.py`).
3. **Reuse the same τ-augmented model IDs** (`baseline_plus_log_Q_tau_dyn`, etc.). Do not select proxies by minimizing AIC on LVDB alone for the primary claim.
4. **Preprocessing rules are shared** (drop rows missing `half_light_radius_pc`, `velocity_dispersion_kms`, `stellar_mass_msun`).

## Workflow

| Step | Config | Output |
|------|--------|--------|
| 1. Discovery | `configs/real_catalog.yaml` | `outputs/tables/baseline_vs_tau_models.csv` |
| 2. Prepare LVDB CSV | `scripts/prepare_lvdb_template.py` → fill `data/raw/lvdb_catalog.csv` | Manual export from LVDB |
| 3. Replication | `configs/lvdb_catalog.yaml` | `outputs/tables/lvdb_baseline_vs_tau_models.csv`, `replication_summary.csv` |

Column aliases for LVDB exports are documented in `docs/data_sources.md` and implemented in `src/tdf_dwarf/ingestion.py`.

## Primary replication criterion

**Family:** `dynamical_compactness`  
**Model:** `baseline_plus_log_Q_tau_dyn` (τ-augmented vs baseline)  
**Metric:** ΔAIC = AIC(τ model) − AIC(baseline); negative values favor τ.

| LVDB ΔAIC | Replication verdict |
|-----------|------------------------|
| < −10 | **pass** (strong) |
| −10 ≤ ΔAIC < 0 | **partial** |
| ΔAIC ≥ 0 | **fail** |

Replication is only meaningful if McConnachie also shows a discovery signal (reference ΔAIC < 0). The pipeline records both reference and LVDB statuses in `outputs/tables/replication_summary.csv`.

## Reporting

The LVDB run writes `outputs/reports/lvdb_replication_report.md` with an **Independent replication** section. State the outcome honestly: pass, partial, or fail—do not relabel a failed LVDB replication as a success because McConnachie looked good.

## Automatic download

LVDB combined tables are available from the [local_volume_database](https://github.com/apace7/local_volume_database) GitHub releases. This project does not auto-download them yet; paste or export rows into `data/raw/lvdb_catalog.csv` using the template schema.
