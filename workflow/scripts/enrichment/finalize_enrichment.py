#!/usr/bin/env python3

"""
Enrichment Finalize (standardize & filter)
==========================================

Step 3 of the enrichment stage: standardizes raw enrichment tables from any
source (GO, FYPO, MONDO, KEGG pathway, KEGG BRITE, STRING, or future sources)
into one unified schema with consistent metric names and full-precision ratios,
then applies source-specific significance and term-size filters.

Input
-----
- Ontology pickle ``_work/{GO,FYPO,MONDO}_frames.pkl`` (from ``enrich_one_ontology.py``),
  OR a raw TSV / XLSX table (e.g. ``_work/kegg_pathway_raw.tsv``, ``_work/string_raw.tsv``)

Output
------
- ``--output-full``: unified significant enrichment table (``STANDARD_COLUMNS`` +
  retained optional columns like ``pop_items``, ``level``, ``depth``, ``defn``)
- Optional ``--output-filtered``: size- / namespace-filtered table (for GO & KEGG)
- Optional ``--output-slim``: unified slim enrichment table (when reading a pickle)

Usage
-----
    python workflow/scripts/enrichment/finalize_enrichment.py \\
        --source go \\
        --input results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01/_work/GO_frames.pkl \\
        --output-full .../go_enrichment_full.tsv \\
        --output-filtered .../go_enrichment_full_filtered.tsv \\
        --output-slim .../go_enrichment_slim.tsv \\
        --pop-count-max 350 --drop-namespaces MF

Author:   Yusheng Yang (guidance) + Claude & Antigravity (implementation)
Date:     2026-12-08
Version:  3.0.0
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

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enrichment.network import backfill_string_namespaces
from enrichment.schema import FINALIZE_INPUT_COLUMNS
from enrichment.standardize import standardize_enrichment_table
from logging_setup import setup_logger

# =============================================================================
# 2. CONFIGURATION
# =============================================================================


@dataclass(kw_only=True, frozen=True)
class FinalizeConfig:
    """Source name, input handle, output paths, and optional significance/size filters."""

    source: str
    input_path: Path
    output_full: Path
    output_filtered: Path | None = None
    output_slim: Path | None = None
    fdr_max: float | None = None
    pop_count_max: int | None = None
    drop_namespaces: tuple[str, ...] = ()

    def validate(self) -> None:
        """Raise if the input file is missing or numeric filter cutoffs are non-positive."""
        if not self.input_path.exists():
            raise ValueError(f"Required input not found: {self.input_path}")
        if self.fdr_max is not None and not 0.0 < self.fdr_max <= 1.0:
            raise ValueError(f"fdr_max must lie in (0, 1]: {self.fdr_max}")
        if self.pop_count_max is not None and self.pop_count_max <= 0:
            raise ValueError(f"pop_count_max must be positive: {self.pop_count_max}")
        for out_path in [self.output_full, self.output_filtered, self.output_slim]:
            if out_path is not None:
                out_path.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 3. CORE LOGIC
# =============================================================================
def load_raw_tables(config: FinalizeConfig) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Read raw enrichment frame(s) from pickle, TSV, or Excel at the I/O boundary."""
    suffix = config.input_path.suffix.lower()
    if suffix == ".pkl":
        bundle = pd.read_pickle(config.input_path)
        full_df = bundle["full"]
        slim_df = bundle["slim"] if config.output_slim is not None else None
        return full_df, slim_df
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(config.input_path), None
    return pd.read_csv(config.input_path, sep="\t"), None


def run(config: FinalizeConfig, full_raw: pd.DataFrame, slim_raw: pd.DataFrame | None) -> None:
    """Standardize the full (+ optional filtered/slim) tables and persist TSV outputs."""
    full_table = standardize_enrichment_table(
        full_raw,
        source=config.source,
        fdr_max=config.fdr_max,
    )
    full_table.to_csv(config.output_full, sep="\t", index=False)

    if config.output_filtered is not None:
        filtered_table = standardize_enrichment_table(
            full_table,
            source=config.source,
            pop_count_max=config.pop_count_max,
            drop_namespaces=config.drop_namespaces,
        )
        filtered_table.to_csv(config.output_filtered, sep="\t", index=False)

    if config.output_slim is not None and slim_raw is not None:
        slim_table = standardize_enrichment_table(
            slim_raw,
            source=f"{config.source}_slim",
        )
        slim_table.to_csv(config.output_slim, sep="\t", index=False)

    logger.success(f"[{config.source}] Finalized {len(full_table):,} rows -> {config.output_full}")


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Finalize enrichment: unify columns, compute stats, and filter by source"
    )
    parser.add_argument(
        "--source", required=True, help="Enrichment source label (e.g. go, kegg_pathway)"
    )
    parser.add_argument("--input", type=Path, required=True, help="Input .pkl, .tsv, or .xlsx")
    parser.add_argument("--output-full", type=Path, required=True, help="Standardized full TSV")
    parser.add_argument(
        "--output-filtered",
        type=Path,
        default=None,
        help="Optional size-/namespace-filtered TSV (for GO and KEGG)",
    )
    parser.add_argument(
        "--output-slim",
        type=Path,
        default=None,
        help="Optional standardized slim TSV (when input is an ontology .pkl)",
    )
    parser.add_argument(
        "--fdr-max",
        type=float,
        default=None,
        help="Optional exclusive p_fdr threshold (e.g. 0.05 for raw ORA tables)",
    )
    parser.add_argument(
        "--pop-count-max",
        type=int,
        default=None,
        help="Optional exclusive pop_count ceiling for --output-filtered (e.g. 350)",
    )
    parser.add_argument(
        "--drop-namespaces",
        nargs="*",
        default=[],
        help="Optional namespaces to drop in --output-filtered (e.g. MF)",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def _validate_columns(frame: pd.DataFrame) -> list[str]:
    """Return missing required input columns against ``FINALIZE_INPUT_COLUMNS``."""
    return sorted(set(FINALIZE_INPUT_COLUMNS) - set(frame.columns))


def main() -> int:
    """Validate the boundary once, then standardize and write finalized tables."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    config = FinalizeConfig(
        source=args.source,
        input_path=args.input,
        output_full=args.output_full,
        output_filtered=args.output_filtered,
        output_slim=args.output_slim,
        fdr_max=args.fdr_max,
        pop_count_max=args.pop_count_max,
        drop_namespaces=tuple(args.drop_namespaces),
    )

    try:
        config.validate()
        full_raw, slim_raw = load_raw_tables(config)
        if config.source == "string":
            full_raw = backfill_string_namespaces(full_raw)

        missing = _validate_columns(full_raw)
        if missing:
            logger.error(f"Missing required columns in {config.input_path}: {missing}")
            return 1
        if slim_raw is not None:
            missing_slim = _validate_columns(slim_raw)
            if missing_slim:
                logger.error(
                    f"Missing required slim columns in {config.input_path}: {missing_slim}"
                )
                return 1

        run(config, full_raw, slim_raw)
    except Exception as error:
        logger.exception(f"Enrichment finalize failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
