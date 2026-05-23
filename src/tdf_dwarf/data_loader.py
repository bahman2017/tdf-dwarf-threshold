"""Load dwarf galaxy catalog data from CSV."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def load_catalog(csv_path: str | Path) -> pd.DataFrame:
    """Load a dwarf galaxy catalog CSV.

    Parameters
    ----------
    csv_path
        Path to the catalog file.

    Returns
    -------
    pd.DataFrame
        Raw catalog table.
    """
    path = Path(csv_path)
    if not path.exists():
        raise FileNotFoundError(f"Catalog not found: {path}")
    return pd.read_csv(path)
