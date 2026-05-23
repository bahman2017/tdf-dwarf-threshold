#!/usr/bin/env python3
"""Inspect a FITS dwarf catalog: HDUs, columns, sample rows."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from astropy.io import fits  # noqa: E402

from tdf_dwarf.ingestion import CADC_NEARBY_PAGE, FITS_FILENAME, CatalogNotFoundError  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description="Inspect McConnachie FITS catalog structure.")
    parser.add_argument(
        "--input",
        type=str,
        required=True,
        help="Path to FITS file (e.g. data/raw/NearbyGalaxies_Jan2021_PUBLIC.fits)",
    )
    parser.add_argument(
        "--output",
        type=str,
        default="outputs/tables/fits_columns.txt",
        help="Path to save column name list.",
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    if not input_path.is_absolute():
        input_path = ROOT / input_path

    if not input_path.exists():
        print(
            f"FITS file not found: {input_path}\n\n"
            f"Download '{FITS_FILENAME}' from:\n  {CADC_NEARBY_PAGE}\n"
            f"Save to: data/raw/{FITS_FILENAME}"
        )
        return 1

    print(f"File: {input_path}")
    print(f"Size: {input_path.stat().st_size / 1024:.1f} KiB\n")

    with fits.open(input_path) as hdul:
        print("HDU summary:")
        hdul.info()
        print()

        table_hdu = None
        for hdu in hdul:
            if hasattr(hdu, "columns") and hdu.columns is not None:
                table_hdu = hdu
                break
        if table_hdu is None:
            table_hdu = hdul[1] if len(hdul) > 1 else hdul[0]

        from astropy.table import Table

        table = Table.read(input_path)
        df = table.to_pandas()

    print(f"Table rows: {len(df)}")
    print(f"Columns ({len(df.columns)}):")
    for name in df.columns:
        print(f"  - {name}")

    print("\nFirst 5 rows:")
    print(df.head(5).to_string())

    output_path = Path(args.output)
    if not output_path.is_absolute():
        output_path = ROOT / output_path
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(str(c) for c in df.columns) + "\n", encoding="utf-8")
    print(f"\nColumn list saved to: {output_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except CatalogNotFoundError as exc:
        print(exc)
        raise SystemExit(1) from exc
