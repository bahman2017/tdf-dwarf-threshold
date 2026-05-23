"""Catalog ingestion: FITS (McConnachie) and CSV with canonical schema normalization."""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

CADC_NEARBY_PAGE = (
    "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/community/nearby/"
)
FITS_FILENAME = "NearbyGalaxies_Jan2021_PUBLIC.fits"

CANONICAL_COLUMNS = [
    "galaxy_name",
    "source_catalog",
    "type",
    "distance_kpc",
    "luminosity_lsun",
    "stellar_mass_msun",
    "half_light_radius_pc",
    "velocity_dispersion_kms",
    "metallicity_feh",
    "star_formation_age_gyr",
    "is_visible",
    "notes",
]

# Aliases map source column names (lowercase) -> canonical name.
COLUMN_ALIASES: dict[str, str] = {
    "galaxyname": "galaxy_name",
    "name": "galaxy_name",
    "galaxy": "galaxy_name",
    "object_name": "galaxy_name",
    "dist": "distance_kpc",
    "d": "distance_kpc",
    "d_mw": "distance_kpc",
    "distance": "distance_kpc",
    "distance_kpc": "distance_kpc",
    "dmod": "distance_modulus",
    "m_v": "abs_mag_v",
    "mv": "abs_mag_v",
    "vmag": "apparent_mag_v",
    "rh": "half_light_radius_arcmin",
    "r_h": "half_light_radius_arcmin",
    "rhalf": "half_light_radius_arcmin",
    "rhalf_sph": "half_light_radius_arcmin",
    "vlos_sigma": "velocity_dispersion_kms",
    "vlos_sigma_kms": "velocity_dispersion_kms",
    "r_half": "half_light_radius_arcmin",
    "rhalf_pc": "half_light_radius_pc",
    "rh_pc": "half_light_radius_pc",
    "half_light_radius_pc": "half_light_radius_pc",
    "sigma_s": "velocity_dispersion_kms",
    "siglos": "velocity_dispersion_kms",
    "sigma": "velocity_dispersion_kms",
    "sigma_v": "velocity_dispersion_kms",
    "vdisp": "velocity_dispersion_kms",
    "velocity_dispersion": "velocity_dispersion_kms",
    "velocity_dispersion_kms": "velocity_dispersion_kms",
    "feh": "metallicity_feh",
    "[fe/h]": "metallicity_feh",
    "fe/h": "metallicity_feh",
    "metallicity": "metallicity_feh",
    "luminosity_lsun": "luminosity_lsun",
    "l_v": "luminosity_lsun",
    "l_v_sun": "luminosity_lsun",
    "stellar_mass_msun": "stellar_mass_msun",
    "stellar_mass": "stellar_mass_msun",
    "m_star": "stellar_mass_msun",
    "mstar": "stellar_mass_msun",
    "mass": "stellar_mass_msun",
    "type": "type",
    "morphology": "type",
    "age": "star_formation_age_gyr",
    "star_formation_age_gyr": "star_formation_age_gyr",
    "is_visible": "is_visible",
    "references": "notes",
}

MISSING_SENTINELS = {999.0, 9999.0, -999.0, -9999.0}
SOLAR_ABS_MAG_V = 4.83


class CatalogNotFoundError(FileNotFoundError):
    """Raised when a catalog file is missing, with acquisition guidance."""


def _is_fits(path: Path, config: dict[str, Any]) -> bool:
    ingestion = config.get("ingestion") or {}
    fmt = str(ingestion.get("format", "")).lower()
    return path.suffix.lower() in {".fits", ".fit"} or fmt == "fits"


def _read_raw_table(path: Path, config: dict[str, Any]) -> pd.DataFrame:
    if _is_fits(path, config):
        from astropy.table import Table

        table = Table.read(path)
        return table.to_pandas()
    return pd.read_csv(path)


def _normalize_key(name: str) -> str:
    return re.sub(r"\s+", "", str(name).strip().lower())


def normalize_column_names(
    df: pd.DataFrame,
    *,
    log_unmapped: bool = True,
) -> tuple[pd.DataFrame, list[str]]:
    """Rename known source columns to intermediate/canonical-friendly names."""
    out = df.copy()
    rename_map: dict[str, str] = {}
    unmapped: list[str] = []

    for col in out.columns:
        key = _normalize_key(col)
        if key in COLUMN_ALIASES:
            rename_map[col] = COLUMN_ALIASES[key]
        else:
            unmapped.append(str(col))

    if rename_map:
        out = out.rename(columns=rename_map)

    if log_unmapped and unmapped:
        logger.info("Unmapped catalog columns (%d): %s", len(unmapped), ", ".join(unmapped))

    return out, unmapped


def _to_numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def _replace_sentinels(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for col in out.select_dtypes(include=[np.number]).columns:
        out[col] = out[col].replace(list(MISSING_SENTINELS), np.nan)
    return out


def _distance_kpc_from_modulus(dmod: pd.Series) -> pd.Series:
    """Convert distance modulus (m-M) to distance in kpc."""
    dmod = _to_numeric(dmod)
    distance_pc = 10 ** ((dmod + 5.0) / 5.0)
    return distance_pc / 1000.0


def _arcmin_to_pc(rh_arcmin: pd.Series, distance_kpc: pd.Series) -> pd.Series:
    rh_arcmin = _to_numeric(rh_arcmin)
    distance_kpc = _to_numeric(distance_kpc)
    radians_per_arcmin = np.pi / (180.0 * 60.0)
    return rh_arcmin * radians_per_arcmin * distance_kpc * 1000.0


def _luminosity_from_abs_mag(abs_mag_v: pd.Series) -> pd.Series:
    abs_mag_v = _to_numeric(abs_mag_v)
    return 10 ** ((SOLAR_ABS_MAG_V - abs_mag_v) / 2.5)


def canonicalize_schema(
    df: pd.DataFrame,
    config: dict[str, Any],
) -> pd.DataFrame:
    """Map intermediate columns to the canonical schema; fill missing with NaN."""
    out = _replace_sentinels(df)
    ingestion = config.get("ingestion") or {}
    source_catalog = ingestion.get("source_catalog", "unknown")
    ml_ratio = float(ingestion.get("mass_to_light_ratio", 1.0))

    if "distance_modulus" in out.columns and "distance_kpc" not in out.columns:
        out["distance_kpc"] = _distance_kpc_from_modulus(out["distance_modulus"])

    if "apparent_mag_v" in out.columns and "distance_modulus" in out.columns:
        app_mag = _to_numeric(out["apparent_mag_v"])
        dmod = _to_numeric(out["distance_modulus"])
        out["abs_mag_v"] = app_mag - dmod
    elif "apparent_mag_v" in out.columns and "distance_kpc" in out.columns:
        # Fallback if only distance_kpc is available (no dmod): cannot derive abs mag reliably.
        pass

    if "half_light_radius_arcmin" in out.columns:
        if "distance_kpc" not in out.columns:
            out["half_light_radius_pc"] = np.nan
        else:
            out["half_light_radius_pc"] = _arcmin_to_pc(
                out["half_light_radius_arcmin"],
                out["distance_kpc"],
            )

    if "abs_mag_v" in out.columns and "luminosity_lsun" not in out.columns:
        out["luminosity_lsun"] = _luminosity_from_abs_mag(out["abs_mag_v"])

    if "luminosity_lsun" in out.columns and "stellar_mass_msun" not in out.columns:
        lum = _to_numeric(out["luminosity_lsun"])
        out["stellar_mass_msun"] = ml_ratio * lum

    if "galaxy_name" in out.columns:
        out["galaxy_name"] = out["galaxy_name"].astype(str).str.strip().str.lstrip("*")

    for col in CANONICAL_COLUMNS:
        if col not in out.columns:
            out[col] = np.nan

    out["source_catalog"] = source_catalog
    if out["type"].isna().all():
        out["type"] = "dwarf_galaxy"
    if out["is_visible"].isna().all():
        out["is_visible"] = True
    else:
        out["is_visible"] = out["is_visible"].fillna(True)

    if out["notes"].isna().all() and "References" in df.columns:
        out["notes"] = df["References"].astype(str)

    return out


def load_catalog(path: str | Path, config: dict[str, Any]) -> pd.DataFrame:
    """Load FITS or CSV catalog and return a canonical dataframe."""
    catalog_path = Path(path)
    if not catalog_path.exists():
        if catalog_path.name == FITS_FILENAME or catalog_path.suffix.lower() in {
            ".fits",
            ".fit",
        }:
            raise CatalogNotFoundError(
                f"McConnachie FITS catalog not found: {catalog_path}\n\n"
                f"Download '{FITS_FILENAME}' manually from:\n  {CADC_NEARBY_PAGE}\n"
                f"or run: python scripts/download_catalogs.py\n"
                f"Save the file to: data/raw/{FITS_FILENAME}"
            )
        ingestion = config.get("ingestion") or {}
        source = ingestion.get("source_catalog", "catalog")
        hint = ""
        if str(source).upper() == "LVDB":
            hint = (
                "\n\nLVDB: export rows to data/raw/lvdb_catalog.csv using the schema in "
                "data/raw/lvdb_catalog_template.csv (see scripts/prepare_lvdb_template.py "
                "and docs/lvdb_ingestion_plan.md)."
            )
        raise CatalogNotFoundError(f"Catalog not found: {catalog_path}{hint}")

    raw = _read_raw_table(catalog_path, config)
    normalized, _ = normalize_column_names(raw, log_unmapped=True)
    canonical = canonicalize_schema(normalized, config)

    if config.get("data", {}).get("preserve_extra_columns", False):
        extra = [c for c in normalized.columns if c not in canonical.columns]
        for col in extra:
            if col not in canonical.columns:
                canonical[col] = normalized[col]

    return canonical
