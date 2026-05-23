#!/usr/bin/env python3
"""Write a canonical LVDB CSV template for manual export / paste."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "lvdb_catalog_template.csv"

COLUMNS = [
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


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    header = ",".join(COLUMNS)
    example = ",".join(EXAMPLE_ROW)
    OUT.write_text(f"{header}\n{example}\n", encoding="utf-8")
    print(f"Wrote template: {OUT}")
    print("Copy to data/raw/lvdb_catalog.csv and replace the example row with LVDB data.")
    print("See docs/lvdb_ingestion_plan.md and docs/data_sources.md for column aliases.")


if __name__ == "__main__":
    main()
