#!/usr/bin/env python3
"""Acquire or document real dwarf galaxy catalog files for tdf-dwarf-threshold."""

from __future__ import annotations

import sys
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
DOCS_PATH = ROOT / "docs" / "data_sources.md"

MCCONNACHIE_CADC_PAGE = (
    "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/community/nearby/"
)
MCCONNACHIE_VAULT_BASE = (
    "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/files/vault/PANDAS/NearbyGals/"
)

# Verified on CADC vault (HTTP 200). Do not add URLs here without re-checking.
VERIFIED_DOWNLOADS: dict[str, str] = {
    "References.dat": MCCONNACHIE_VAULT_BASE + "References.dat",
    "Comments.dat": MCCONNACHIE_VAULT_BASE + "Comments.dat",
    "Update.log": MCCONNACHIE_VAULT_BASE + "Update.log",
    "NearbyGalaxies_Jan2021_PUBLIC.fits": (
        MCCONNACHIE_VAULT_BASE + "NearbyGalaxies_Jan2021_PUBLIC.fits"
    ),
}

# Legacy main table path; URL may be retired — try once, then instruct manual fetch.
LEGACY_MAIN_TABLE = "NearbyGalaxies.dat"

EXPECTED_PATHS = [
    RAW_DIR / "NearbyGalaxies.dat",
    RAW_DIR / "NearbyGalaxies_Jan2021_PUBLIC.fits",
    RAW_DIR / "References.dat",
    RAW_DIR / "Comments.dat",
    RAW_DIR / "Update.log",
]


def ensure_raw_dir() -> Path:
    """Create data/raw/ if it does not exist."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    return RAW_DIR


def download_file(url: str, dest: Path, timeout: int = 60) -> bool:
    """Download a single file; return True on success."""
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "tdf-dwarf-threshold/0.1 (research catalog fetch)"},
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


def print_manual_instructions(missing: list[str]) -> None:
    """Print CADC manual download guidance."""
    print("\n--- Manual download required ---")
    print(f"Official McConnachie catalog page:\n  {MCCONNACHIE_CADC_PAGE}\n")
    print("Steps:")
    print("  1. Open the CADC page above.")
    print("  2. Download the main catalog (FITS: NearbyGalaxies_Jan2021_PUBLIC.fits")
    print("     and/or legacy NearbyGalaxies.dat if listed).")
    print("  3. Save ancillary files to data/raw/ with these names:")
    for path in EXPECTED_PATHS:
        mark = " (missing)" if path.name in missing or not path.exists() else ""
        print(f"       {path.relative_to(ROOT)}{mark}")
    print(f"\nFull documentation: {DOCS_PATH.relative_to(ROOT)}")
    print("Citation: McConnachie, A.W. 2012, AJ, 144, 4")


def status_report() -> list[str]:
    """Return basenames of expected files that are still missing."""
    return [p.name for p in EXPECTED_PATHS if not p.exists()]


def main() -> int:
    ensure_raw_dir()
    print("tdf-dwarf-threshold — catalog acquisition")
    print(f"Raw data directory: {RAW_DIR}\n")

    if not DOCS_PATH.exists():
        print(f"Note: {DOCS_PATH} not found (expected from repository).")

    print("Expected McConnachie files:")
    for path in EXPECTED_PATHS:
        print(f"  - {path.relative_to(ROOT)}")

    print("\nAttempting verified CADC downloads...")
    for filename, url in VERIFIED_DOWNLOADS.items():
        dest = RAW_DIR / filename
        if dest.exists():
            print(f"[skip] {filename} already present")
            continue
        print(f"[get]  {filename}")
        if download_file(url, dest):
            print(f"       saved -> {dest.relative_to(ROOT)}")
        else:
            print(f"       failed; use manual download from:\n       {MCCONNACHIE_CADC_PAGE}")

    main_table = RAW_DIR / LEGACY_MAIN_TABLE
    if not main_table.exists():
        legacy_url = MCCONNACHIE_VAULT_BASE + LEGACY_MAIN_TABLE
        print(f"\nTrying legacy main table: {LEGACY_MAIN_TABLE}")
        if download_file(legacy_url, main_table):
            print(f"       saved -> {main_table.relative_to(ROOT)}")
        else:
            print(
                "       Legacy NearbyGalaxies.dat not available at the historical URL.\n"
                "       The CADC page now distributes NearbyGalaxies_Jan2021_PUBLIC.fits.\n"
                "       Download it manually from the official page (see docs/data_sources.md)."
            )

    missing = status_report()
    print("\n--- Acquisition summary ---")
    for path in EXPECTED_PATHS:
        state = "present" if path.exists() else "missing"
        print(f"  {path.name}: {state}")

    if missing:
        print_manual_instructions(missing)
        print(
            "\nAcquisition incomplete (non-fatal). "
            "Pipeline can still run on data/raw/sample_dwarfs.csv."
        )
        return 0

    print("\nAll expected McConnachie paths are present.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
