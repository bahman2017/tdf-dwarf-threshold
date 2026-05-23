# tdf-dwarf-threshold

Lightweight, reproducible pipeline to test a **TDF-inspired τ-threshold** phenomenology for ultra-faint dwarf galaxy visibility using public dwarf catalogs.

## Disclaimer

**This project is not proof of TDF.** It is an exploratory, phenomenological test: we ask whether dwarf visibility and structural scatter correlate with τ-like coherence proxies, instead of appearing as purely random scatter around halo mass.

## Research question

> **Is dwarf galaxy visibility structured by τ-like coherence proxies?**

## Quick start

Requires **Python 3.11+**.

```bash
cd tdf-dwarf-threshold
pip install -r requirements.txt
python scripts/download_catalogs.py
python scripts/run_pipeline.py --config configs/default.yaml
pytest
```

## Project layout

```
tdf-dwarf-threshold/
├── configs/default.yaml      # paths, proxy weights, analysis settings
├── docs/data_sources.md      # real catalog sources and citations
├── data/raw/                 # input catalogs (includes synthetic demo CSV)
├── data/processed/           # cleaned catalog + τ proxies
├── notebooks/                # exploratory analysis
├── src/tdf_dwarf/            # library modules
├── scripts/download_catalogs.py
├── scripts/download_or_prepare_lvdb.py
├── scripts/validate_lvdb_catalog.py
├── scripts/prepare_lvdb_template.py
├── scripts/inspect_fits_catalog.py
├── scripts/run_pipeline.py   # CLI entry point
├── configs/lvdb_catalog.yaml # LVDB replication (independent catalog)
├── configs/real_catalog.yaml # McConnachie FITS ingestion
├── outputs/                  # figures, tables, reports
└── tests/
```

## τ proxies

| Symbol | Definition |
|--------|------------|
| `Q_tau_dyn` | σ² / R_half |
| `Q_tau_baryon` | M_* / R_half² |
| `Q_tau_metal` | \|Fe/H\| × σ / R_half |
| `Q_tau_combined` | Min–max normalized weighted sum of the above |

Weights are configurable in `configs/default.yaml`.

## Data acquisition

Documented sources and download steps: [`docs/data_sources.md`](docs/data_sources.md).

```bash
python scripts/download_catalogs.py
```

Fetches verified McConnachie ancillary files from CADC when available (`References.dat`, `Comments.dat`, `Update.log`). If the legacy main table or network access fails, the script exits gracefully with manual instructions pointing to the [official CADC page](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/community/nearby/).

## Demo data (CSV)

`data/raw/sample_dwarfs.csv` contains **20 synthetic placeholder rows** inspired by Local Group naming conventions. Values are illustrative only—replace with real catalogs for science use.

```bash
python scripts/run_pipeline.py --config configs/default.yaml
```

## Real McConnachie FITS run

Download the FITS table from CADC (via `download_catalogs.py` or manually), then inspect and run:

```bash
python scripts/inspect_fits_catalog.py --input data/raw/NearbyGalaxies_Jan2021_PUBLIC.fits
python scripts/run_pipeline.py --config configs/real_catalog.yaml
```

`configs/real_catalog.yaml` enables FITS ingestion (`ingestion.format: fits`) and maps McConnachie columns (e.g. `GalaxyName`, `dmod`, `Vmag`, `rh`, `sigma_s`, `[Fe/H]`) to the canonical schema. Because the observed catalog is visible-only, the real run adds **structural τ-correlation analysis**, **baseline comparison**, **per-galaxy residual/outlier analysis**, **population separation**, **environment-aware analysis**, and optional **Gaia/orbital-environment analysis** for MW satellites (`data/raw/mw_satellite_orbits.csv`). Key tables live under `outputs/tables/`. If the FITS file is missing, the pipeline reports where to download it.

## Outputs

After a successful run:

- `data/processed/dwarfs_with_tau_proxy.csv`
- `outputs/tables/model_summary.csv`
- `outputs/figures/*.png`
- `outputs/reports/tdf_dwarf_threshold_report.md`

## Independent replication (LVDB)

McConnachie is the **discovery** catalog; the [Local Volume Database](https://doi.org/10.33232/001c.144859) (Pace 2025) is used for **replication** without re-tuning τ proxies. See [`docs/lvdb_ingestion_plan.md`](docs/lvdb_ingestion_plan.md).

```bash
python scripts/download_or_prepare_lvdb.py
python scripts/validate_lvdb_catalog.py
python scripts/run_pipeline.py --config configs/lvdb_catalog.yaml
```

**Dwarf-only validation** (removes cluster-like / compact LVDB entries before replication):

```bash
python scripts/run_pipeline.py --config configs/lvdb_dwarf_only.yaml
```

`download_or_prepare_lvdb.py` tries the LVDB GitHub release `comb_all.csv` when network access is available; otherwise it writes `data/raw/lvdb_catalog_template.csv` and prints manual export steps. Validation reports how many rows are usable for the primary `dynamical_compactness` replication test.

## Future real datasets

- DES dwarf catalogs
- SDSS ultra-faint dwarf catalogs
- Gaia-based dwarf kinematic catalogs
- Rubin Observatory future dwarf satellite discoveries

## License

Research code—adapt and cite as appropriate for your collaboration.
