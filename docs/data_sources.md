# Data sources for tdf-dwarf-threshold

This document lists real dwarf-galaxy catalogs intended for future ingestion.
The pipeline currently runs on synthetic demo data (`data/raw/sample_dwarfs.csv`).

Use `python scripts/download_catalogs.py` to fetch or print acquisition steps.

---

## 1. McConnachie (2012) Nearby Dwarf Galaxies catalog

**Official page (CADC):**  
https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/community/nearby/

Compilation of basic observational properties for nearby dwarf galaxies within ~3 Mpc
(Local Group satellites, outer LG dwarfs, and isolated dwarfs toward the nearest groups).

**Citation:** McConnachie, A.W. 2012, *AJ*, **144**, 4  
ADS: http://adsabs.harvard.edu/abs/2012AJ....144....4M

### Expected local paths (primary table bundle)

| File | Local path | Notes |
|------|------------|-------|
| Main catalog table | `data/raw/NearbyGalaxies.dat` | Legacy ASCII table; may no longer be hosted at the historical URL |
| References | `data/raw/References.dat` | Numbered bibliography for catalog entries |
| Comments | `data/raw/Comments.dat` | Per-value notes |
| Changelog | `data/raw/Update.log` | Last-update summary |

### Verified direct downloads (CADC vault, checked 2026)

These URLs returned HTTP 200 when last verified by `download_catalogs.py`:

- `References.dat` — `.../NearbyGals/References.dat`
- `Comments.dat` — `.../NearbyGals/Comments.dat`
- `Update.log` — `.../NearbyGals/Update.log`

### Current main table format on CADC

The community page now highlights an updated FITS table:

- `NearbyGalaxies_Jan2021_PUBLIC.fits` (includes systemic proper motions as of Jan 2021)

If `NearbyGalaxies.dat` is unavailable, download the FITS file from the official page and convert or map columns during a future ingestion step.

### Manual download steps

1. Open the [CADC Nearby Galaxies page](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/community/nearby/).
2. Download `References.dat`, `Comments.dat`, and `Update.log` (or run `scripts/download_catalogs.py`).
3. Download the main catalog (`NearbyGalaxies_Jan2021_PUBLIC.fits` and/or legacy `NearbyGalaxies.dat` if offered).
4. Place files under `data/raw/` using the names in the table above (rename FITS only if you add a separate ingestion path).

---

## 2. Local Volume Database (LVDB) — independent replication

**Citation:** Pace, A.B. 2025, *The Local Volume Database*, The Open Journal of Astrophysics  
**DOI:** [10.33232/001c.144859](https://doi.org/10.33232/001c.144859)  
**Article:** https://astro.theoj.org/article/144859  
**arXiv:** https://arxiv.org/abs/2411.07424  
**Code / data:** https://github.com/apace7/local_volume_database

LVDB is the **replication** catalog: McConnachie defines τ proxies and baselines; LVDB is
not used to tune them. See `docs/lvdb_ingestion_plan.md`.

| File | Path | Role |
|------|------|------|
| User-filled catalog | `data/raw/lvdb_catalog.csv` | Pipeline input for `configs/lvdb_catalog.yaml` |
| Column template | `data/raw/lvdb_catalog_template.csv` | Created by `scripts/prepare_lvdb_template.py` |
| LVDB baseline metrics | `outputs/tables/lvdb_baseline_vs_tau_models.csv` | Same model families as McConnachie |
| Replication verdict | `outputs/tables/replication_summary.csv` | pass / partial / fail vs McConnachie reference |

**Run replication** (after McConnachie discovery run):

```bash
python scripts/download_or_prepare_lvdb.py
python scripts/validate_lvdb_catalog.py
python scripts/run_pipeline.py --config configs/lvdb_catalog.yaml
```

`download_or_prepare_lvdb.py` attempts to fetch `comb_all.csv` from the LVDB GitHub release (version from `release_version.txt`). On failure it creates `lvdb_catalog_template.csv` and copies it to `lvdb_catalog.csv` with manual instructions.

### LVDB column aliases (ingestion)

Recognized source names are mapped to the canonical schema:

| LVDB / export alias | Canonical column |
|---------------------|------------------|
| `name`, `object_name`, `galaxy`, `Name` | `galaxy_name` |
| `distance_kpc`, `distance`, `D` | `distance_kpc` |
| `luminosity_lsun`, `L_V`, `L_V_sun` | `luminosity_lsun` |
| `abs_mag_v`, `M_V`, `MV` | `abs_mag_v` |
| `stellar_mass_msun`, `M_star`, `mstar` | `stellar_mass_msun` |
| `rhalf_pc`, `rh_pc`, `half_light_radius_pc` | `half_light_radius_pc` |
| `sigma_v`, `velocity_dispersion_kms`, `vdisp` | `velocity_dispersion_kms` |
| `metallicity_feh`, `feh`, `[Fe/H]` | `metallicity_feh` |

---

## 3. Optional MW satellite orbits (Gaia / literature)

**Local path:** `data/raw/mw_satellite_orbits.csv`  
**Template:** `data/raw/mw_satellite_orbits.csv.example`

If this file is missing, the pipeline logs a warning and continues with crude
`host_distance_kpc` tidal proxies from the environment step.

### Required columns

| Column | Description |
|--------|-------------|
| `galaxy_name` | Must match McConnachie names after normalization |
| `galactocentric_distance_kpc` | Galactocentric distance |
| `pericenter_kpc` | Orbital pericenter |
| `apocenter_kpc` | Orbital apocenter |
| `eccentricity` | Orbital eccentricity |
| `proper_motion_quality` | Gaia PM quality flag (metadata) |
| `orbit_source` | Provenance string |

**Populated file:** `data/raw/mw_satellite_orbits.csv` (20 MW satellites).

Orbital parameters are the central values from **Li et al. 2021, ApJ 916, 8**
([2021ApJ...916....8L](https://ui.adsabs.harvard.edu/abs/2021ApJ...916....8L)),
*Gaia EDR3 Proper Motions of Milky Way Dwarfs. I. 3D Motions and Orbits*,
**Table 4, PEHM** Milky Way potential (pericenter, apocenter, eccentricity).
`galaxy_name` matches McConnachie `GalaxyName` after ingestion (e.g. `Segue(1)`,
`Bootes(1)`, `UrsaMajor(1)`). `galactocentric_distance_kpc` is the present-day
distance from the ingested catalog (`distance_kpc`), not the orbital apocenter.

| Paper ID | McConnachie name |
|----------|------------------|
| BooI | Bootes(1) |
| BooII | Bootes2 |
| CVenI | CanesVenatici(1) |
| CVenII | CanesVenatici2 |
| CarI | Carina |
| CraII | Crater2 |
| DraI | Draco |
| FnxI | Fornax |
| HerI | Hercules |
| LeoI | Leo1 |
| LeoII | Leo2 |
| LeoIV | Leo4 |
| LeoV | Leo5 |
| SclI | Sculptor |
| SegI | Segue(1) |
| SegII | Segue2 |
| SxtI | Sextans(1) |
| UMaI | UrsaMajor(1) |
| UMaII | UrsaMajor2 |
| UMiI | UrsaMinor |

Pisces2 is omitted here because Li et al. (2021) quote only pericenter under PEHM
(unbound/high-\(P_\mathrm{unb}\) in Table 4); add Fritz et al. 2018 (Gaia DR2) if needed.

---

## Other catalogs (future)

Listed in the project README for later integration:

- DES dwarf catalogs
- SDSS ultra-faint dwarf catalogs
- Gaia-based dwarf kinematic catalogs
- Rubin Observatory future dwarf satellite discoveries
