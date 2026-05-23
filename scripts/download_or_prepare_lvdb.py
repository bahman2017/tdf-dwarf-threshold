#!/usr/bin/env python3
"""Download or prepare data/raw/lvdb_catalog.csv for independent replication."""

from __future__ import annotations

import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
CATALOG_PATH = RAW_DIR / "lvdb_catalog.csv"
TEMPLATE_PATH = RAW_DIR / "lvdb_catalog_template.csv"
DOCS_PLAN = ROOT / "docs" / "lvdb_ingestion_plan.md"

LVDB_CITATION = "Pace 2025, The Local Volume Database"
LVDB_DOI = "10.33232/001c.144859"
LVDB_PAPER = "https://doi.org/10.33232/001c.144859"
LVDB_REPO = "https://github.com/apace7/local_volume_database"

# Set to a fixed CSV URL to skip release-version lookup; None = use GitHub release comb_all.csv
LVDB_DIRECT_CSV_URL: str | None = None

LVDB_VERSION_URL = (
    "https://raw.githubusercontent.com/apace7/local_volume_database/main/"
    "code/release_version.txt"
)
LVDB_RELEASE_CSV_URL_TEMPLATE = (
    "https://github.com/apace7/local_volume_database/releases/download/"
    "{version}/comb_all.csv"
)

CANONICAL_COLUMNS = [
    "galaxy_name",
    "distance_kpc",
    "luminosity_lsun",
    "abs_mag_v",
    "stellar_mass_msun",
    "half_light_radius_pc",
    "velocity_dispersion_kms",
    "metallicity_feh",
    "type",
    "star_formation_age_gyr",
    "is_visible",
    "notes",
]

EXAMPLE_ROW = [
    "ExampleDwarf",
    "100.0",
    "1000000.0",
    "-10.0",
    "1000000.0",
    "200.0",
    "8.5",
    "-2.0",
    "dwarf_galaxy",
    "",
    "True",
    "LVDB export; replace with real rows",
]


def ensure_raw_dir() -> Path:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    return RAW_DIR


def write_template(path: Path = TEMPLATE_PATH) -> Path:
    """Write canonical LVDB CSV template."""
    header = ",".join(CANONICAL_COLUMNS)
    example = ",".join(EXAMPLE_ROW)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"{header}\n{example}\n", encoding="utf-8")
    return path


def download_bytes(url: str, dest: Path, timeout: int = 120) -> bool:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "tdf-dwarf-threshold/0.1 (LVDB catalog fetch)"},
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            dest.write_bytes(response.read())
        return True
    except urllib.error.HTTPError as exc:
        print(f"  HTTP {exc.code} for {url}")
    except urllib.error.URLError as exc:
        print(f"  Network error: {exc.reason}")
    except TimeoutError:
        print(f"  Timed out after {timeout}s")
    return False


def fetch_release_version(timeout: int = 30) -> str | None:
    request = urllib.request.Request(
        LVDB_VERSION_URL,
        headers={"User-Agent": "tdf-dwarf-threshold/0.1"},
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            text = response.read().decode("utf-8", errors="replace").strip()
        match = re.search(r"v?\d+\.\d+\.\d+", text)
        return match.group(0) if match else text.split()[0] if text else None
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as exc:
        print(f"  Could not read LVDB release version: {exc}")
        return None


def resolve_csv_url() -> str | None:
    if LVDB_DIRECT_CSV_URL:
        return LVDB_DIRECT_CSV_URL
    version = fetch_release_version()
    if not version:
        return None
    if not version.startswith("v"):
        version = f"v{version}" if version[0].isdigit() else version
    return LVDB_RELEASE_CSV_URL_TEMPLATE.format(version=version)


def print_citation() -> None:
    print("Local Volume Database (independent replication catalog)")
    print(f"  Citation: {LVDB_CITATION}")
    print(f"  DOI: {LVDB_DOI}")
    print(f"  {LVDB_PAPER}")
    print(f"  Repository: {LVDB_REPO}\n")


def print_manual_instructions() -> None:
    print("--- Manual LVDB preparation ---\n")
    print("1. Open the LVDB paper and/or GitHub repository:")
    print(f"   {LVDB_PAPER}")
    print(f"   {LVDB_REPO}\n")
    print("2. Export or download a table with columns such as:")
    print("   - galaxy_name or object_name")
    print("   - distance_kpc")
    print("   - luminosity_lsun or M_V")
    print("   - stellar_mass_msun or M_star")
    print("   - half_light_radius_pc or rhalf_pc")
    print("   - velocity_dispersion_kms or sigma_v")
    print("   - metallicity_feh or [Fe/H]\n")
    print("3. Save the file as:")
    print(f"   {CATALOG_PATH.relative_to(ROOT)}\n")
    print("4. Validate before running replication:")
    print("   python scripts/validate_lvdb_catalog.py\n")
    print(f"Template (canonical columns): {TEMPLATE_PATH.relative_to(ROOT)}")
    if DOCS_PLAN.exists():
        print(f"Plan: {DOCS_PLAN.relative_to(ROOT)}")


def main() -> int:
    ensure_raw_dir()
    print("tdf-dwarf-threshold — LVDB catalog acquisition\n")
    print_citation()

    if CATALOG_PATH.exists():
        print(f"[skip] {CATALOG_PATH.relative_to(ROOT)} already exists")
        print("       Delete it to re-download, or run validate_lvdb_catalog.py")
        return 0

    url = resolve_csv_url()
    if url:
        print(f"Attempting download:\n  {url}\n")
        if download_bytes(url, CATALOG_PATH):
            print(f"Saved -> {CATALOG_PATH.relative_to(ROOT)}")
            print(
                "\nLVDB comb_all.csv uses LVDB column names; ingestion aliases map "
                "many fields automatically. Run:"
            )
            print("  python scripts/validate_lvdb_catalog.py")
            return 0
        print("Download failed.\n")
    else:
        print("No direct CSV URL available (release version lookup failed).\n")

    write_template(TEMPLATE_PATH)
    print(f"Wrote template -> {TEMPLATE_PATH.relative_to(ROOT)}")
    if not CATALOG_PATH.exists():
        CATALOG_PATH.write_text(TEMPLATE_PATH.read_text(encoding="utf-8"), encoding="utf-8")
        print(
            f"Copied template -> {CATALOG_PATH.relative_to(ROOT)} "
            "(replace example row with real LVDB data)"
        )

    print_manual_instructions()
    print(
        "\nAcquisition incomplete (non-fatal). "
        "Fill lvdb_catalog.csv, validate, then run configs/lvdb_catalog.yaml."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
