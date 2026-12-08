#!/usr/bin/env python3

"""
STRING Network Enrichment
=========================

The STRING-db functional enrichment driver. Hits the STRING web API on a cache
miss (so its rule stays opt-in outside ``rule all``) and caches every response
under ``--cache-dir`` so re-runs are offline and deterministic.

Input
-----
- ``DIT_HAP_all_genes.txt`` + ``DIT_HAP_cluster_{n}_genes.txt`` from ``prepare_genesets.py``

Output
------
- ``network/string_enrichment_results.xlsx`` (workbook, one sheet)
- Optional ``--raw-output`` TSV (e.g. ``_work/string_raw.tsv``) consumed by
  ``finalize_enrichment.py``

Usage
-----
    python workflow/scripts/enrichment/run_string_enrichment.py \\
        --enrichment-dir results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01 \\
        --output-dir results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01/network \\
        --cache-dir resources/external/enrichment_cache/HD_DIT_HAP \\
        --raw-output results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01/_work/string_raw.tsv

Author:   Yusheng Yang (guidance) + Claude & Antigravity (implementation)
Date:     2026-12-08
Version:  2.1.0
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
import argparse
from pathlib import Path
import sys

from loguru import logger
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enrichment.network import StringNetworkConfig, run_string_enrichment
from logging_setup import setup_logger

# =============================================================================
# 2. CONSTANTS
# =============================================================================
WORKBOOK_NAME = "string_enrichment_results.xlsx"


# =============================================================================
# 3. CORE LOGIC
# =============================================================================
def write_string_outputs(config: StringNetworkConfig) -> None:
    """Run STRING enrichment and write the workbook (plus optional raw TSV)."""
    logger.info("STRING enrichment")
    string_df = run_string_enrichment(config)
    if config.raw_output is not None:
        config.raw_output.parent.mkdir(parents=True, exist_ok=True)
        string_df.to_csv(config.raw_output, sep="\t", index=False)
        logger.success(f"STRING raw TSV -> {config.raw_output}")

    sheet_df = string_df if not string_df.empty else pd.DataFrame({"note": ["no STRING results"]})
    output_path = config.output_dir / WORKBOOK_NAME
    with pd.ExcelWriter(output_path) as writer:
        sheet_df.to_excel(writer, sheet_name="STRING Enrichment", index=False)
    logger.success(f"STRING enrichment complete -> {output_path}")


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="STRING network enrichment (optional, cached)")
    parser.add_argument(
        "--enrichment-dir", type=Path, required=True, help="Enrichment results dir with gene lists"
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="Output dir for the STRING workbook"
    )
    parser.add_argument("--cache-dir", type=Path, required=True, help="Cache dir for API responses")
    parser.add_argument(
        "--raw-output",
        type=Path,
        default=None,
        help="Optional raw TSV path for finalize_enrichment.py",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Validate the boundary once, then run STRING enrichment."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    network = StringNetworkConfig(
        enrichment_dir=args.enrichment_dir,
        output_dir=args.output_dir,
        cache_dir=args.cache_dir,
        raw_output=args.raw_output,
    )

    try:
        network.validate()
        network.output_dir.mkdir(parents=True, exist_ok=True)
        write_string_outputs(network)
    except Exception as error:
        logger.exception(f"STRING enrichment failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
