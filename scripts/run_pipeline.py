#!/usr/bin/env python3
"""CLI entry point for the TDF dwarf threshold pipeline."""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from tdf_dwarf.pipeline import run_pipeline  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run τ-proxy exploratory analysis for dwarf galaxy visibility."
    )
    parser.add_argument(
        "--config",
        type=str,
        default="configs/default.yaml",
        help="Path to YAML configuration file.",
    )
    args = parser.parse_args()
    config_path = Path(args.config)
    if not config_path.is_absolute():
        config_path = ROOT / config_path

    result = run_pipeline(config_path)
    print(f"Pipeline complete. Processed {len(result)} galaxies.")
    print(f"Outputs written under {ROOT / 'outputs'}")


if __name__ == "__main__":
    main()
