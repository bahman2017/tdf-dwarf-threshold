#!/usr/bin/env python3
"""Validate data/raw/lvdb_catalog.csv for replication pipeline readiness."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from tdf_dwarf.lvdb_validation import (  # noqa: E402
    validate_lvdb_catalog,
    write_validation_summary,
)

DEFAULT_CATALOG = ROOT / "data" / "raw" / "lvdb_catalog.csv"
DEFAULT_OUTPUT = ROOT / "outputs" / "tables" / "lvdb_validation_summary.csv"


def main() -> int:
    catalog = DEFAULT_CATALOG
    output = DEFAULT_OUTPUT

    if len(sys.argv) > 1:
        catalog = Path(sys.argv[1])
        if not catalog.is_absolute():
            catalog = ROOT / catalog
    if len(sys.argv) > 2:
        output = Path(sys.argv[2])
        if not output.is_absolute():
            output = ROOT / output

    result = validate_lvdb_catalog(catalog)
    write_validation_summary(result, output)

    if result.get("skipped"):
        print(result["message"])
        print(f"Summary written: {output.relative_to(ROOT)}")
        return 0

    print(f"Catalog: {catalog.relative_to(ROOT)}")
    print(f"  Total rows: {result['total_rows']}")
    print(f"  With velocity_dispersion_kms: {result['n_velocity_dispersion']}")
    print(f"  With half_light_radius_pc: {result['n_half_light_radius']}")
    print(f"  With luminosity or stellar mass: {result['n_luminosity_or_mass']}")
    print(f"  Usable for dynamical_compactness: {result['n_dynamical_usable']}")
    print(f"Summary written: {output.relative_to(ROOT)}")

    if not result.get("ok"):
        print(
            "\nWarning: fewer than 5 rows usable for dynamical_compactness "
            "(baseline replication may skip fits)."
        )
        return 0

    return 0


if __name__ == "__main__":
    sys.exit(main())
