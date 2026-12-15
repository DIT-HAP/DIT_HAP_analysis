#!/usr/bin/env python3

"""
Cross-Source Enrichment Merge
=============================

Concatenate several standardized enrichment source tables (GO, FYPO, MONDO,
KEGG, STRING) into one table, keeping each row's own ``source`` / ``namespace``.
The merged table is the input to a single pooled dedup pass, so redundant terms
that share a gene set can collapse ACROSS sources, not only within one.

Input
-----
- Two or more standardized enrichment TSVs, each carrying ``STANDARD_COLUMNS``

Output
------
- ``--output``: concatenated table in canonical column order

Usage
-----
    python merge_enrichment_sources.py \\
        --input .../go_enrichment_full_filtered.tsv .../fypo_enrichment_full.tsv \\
        --output .../merged_enrichment_full.tsv
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
import argparse
from dataclasses import dataclass
from pathlib import Path
import sys

from loguru import logger
import pandas as pd

# Local project (resolved relative to this script, never the current directory)
SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enrichment.merge import merge_enrichment_tables
from enrichment.schema import STANDARD_COLUMNS, EnrichmentCol
from logging_setup import setup_logger


# =============================================================================
# 2. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class MergeConfig:
    """Source TSV paths and the merged output path."""

    input_paths: tuple[Path, ...]
    output: Path

    def validate(self) -> None:
        """Raise if fewer than two inputs exist or any input is missing, then create output dir."""
        if len(self.input_paths) < 2:
            raise ValueError(f"Need at least two sources to merge: {len(self.input_paths)}")
        missing = [str(path) for path in self.input_paths if not path.exists()]
        if missing:
            raise ValueError(f"Required input not found: {missing}")
        self.output.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 3. CORE LOGIC
# =============================================================================
def run(config: MergeConfig, frames: list[pd.DataFrame]) -> None:
    """Concatenate the source tables and write the merged TSV."""
    merged = merge_enrichment_tables(frames)
    merged.to_csv(config.output, sep="\t", index=False)
    counts = merged[EnrichmentCol.SOURCE].value_counts().sort_index().to_dict()
    logger.success(
        f"Merged {len(frames)} sources -> {len(merged):,} rows {counts} -> {config.output}"
    )


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Merge standardized enrichment source tables")
    parser.add_argument(
        "--input", type=Path, nargs="+", required=True, help="Standardized enrichment TSVs"
    )
    parser.add_argument("--output", type=Path, required=True, help="Merged output TSV")
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Validate the boundary once, then merge the source tables."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    config = MergeConfig(input_paths=tuple(args.input), output=args.output)

    try:
        config.validate()
        frames = [pd.read_csv(path, sep="\t") for path in config.input_paths]
        for path, frame in zip(config.input_paths, frames, strict=True):
            missing_columns = set(STANDARD_COLUMNS) - set(frame.columns)
            if missing_columns:
                logger.error(f"Missing required columns in {path}: {sorted(missing_columns)}")
                return 1
        run(config, frames)
    except Exception as error:
        logger.exception(f"Enrichment source merge failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
