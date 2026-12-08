#!/usr/bin/env python3

"""
Enrichment Term Redundancy Reduction
====================================

Display-level two-layer deduplication for cluster enrichment TSV tables
(GO, FYPO, MONDO, KEGG, STRING), aligned with ``coherence/deduplicate_terms.py``
and ``coherence/build_signal_families.py``:

- Layer 1 clusters terms by ``study_items`` Jaccard similarity with complete
  linkage inside each ``(Cluster, namespace)`` (or ``Cluster`` when pooled).
- Layer 2 groups Layer 1 clusters into directed containment signal families
  guarded by both cluster-hit and background population size ratios.
- Optional ``--pop-count-max`` and ``--drop-namespaces`` filters let callers cap
  GO/KEGG term size while leaving FYPO and MONDO unfiltered.

Input
-----
- Enrichment TSV table carrying ``DEDUP_REQUIRED_COLUMNS``

Output
------
- ``--output-all``: all retained input rows annotated with cluster, family,
  representative, and collapsed-member columns
- ``--output-representatives``: representative rows only (``is_representative``)

Usage
-----
    python deduplicate_enrichment.py \\
        --input .../2026-06-01/go_enrichment_full_filtered.tsv \\
        --output-all .../2026-06-01/go_enrichment_deduplicated.tsv \\
        --output-representatives .../2026-06-01/go_enrichment_representatives.tsv \\
        --jaccard-threshold 0.65 --linkage complete --overlap-min 0.8 --ratio-min 0.2 \\
        --scope per_namespace --rep-mode balanced

Author:   Yusheng Yang (guidance) + Antigravity (implementation)
Date:     2026-12-08
Version:  1.0.0
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
# Standard library
import argparse
from dataclasses import dataclass
from pathlib import Path
import sys

# Third-party
from loguru import logger
import pandas as pd

# Local project (resolved relative to this script, never the current directory)
SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enrichment.deduplication import (
    DEDUP_SCOPES,
    LINKAGE_METHODS,
    REP_MODES,
    DedupParams,
    deduplicate_enrichment,
    filter_by_pop_count,
)
from enrichment.schema import DEDUP_REQUIRED_COLUMNS
from logging_setup import setup_logger


# =============================================================================
# 2. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class DedupEnrichmentConfig:
    """Validated paths, optional pre-filters, and two-layer dedup parameters."""

    input_path: Path
    output_all: Path
    output_representatives: Path
    pop_count_max: int | None
    drop_namespaces: tuple[str, ...]
    params: DedupParams

    def validate(self) -> None:
        """Raise if the input TSV is missing or params are invalid, then create output dirs."""
        if not self.input_path.exists():
            raise ValueError(f"Required input not found: {self.input_path}")
        if self.pop_count_max is not None and self.pop_count_max <= 0:
            raise ValueError(f"pop_count_max must be positive: {self.pop_count_max}")
        self.params.validate()
        self.output_all.parent.mkdir(parents=True, exist_ok=True)
        self.output_representatives.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 3. CORE LOGIC
# =============================================================================
def run(config: DedupEnrichmentConfig, enrichment: pd.DataFrame) -> None:
    """Optionally filter by pop_count/namespace, run two-layer dedup, and write TSVs."""
    if config.pop_count_max is not None or config.drop_namespaces:
        filtered = filter_by_pop_count(
            enrichment,
            pop_count_max=config.pop_count_max,
            drop_namespaces=config.drop_namespaces,
        )
    else:
        filtered = enrichment

    annotated = deduplicate_enrichment(filtered, config.params)
    representatives = annotated.loc[annotated["is_representative"].astype(bool)].reset_index(
        drop=True
    )

    annotated.to_csv(config.output_all, sep="\t", index=False)
    representatives.to_csv(config.output_representatives, sep="\t", index=False)
    logger.success(
        f"Deduplicated {len(filtered):,} -> {len(representatives):,} representative rows "
        f"({representatives['term_id'].nunique():,} unique terms) "
        f"-> {config.output_representatives}"
    )


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Two-layer enrichment term deduplication")
    parser.add_argument("--input", type=Path, required=True, help="Input enrichment TSV")
    parser.add_argument("--output-all", type=Path, required=True, help="Annotated all-rows TSV")
    parser.add_argument(
        "--output-representatives", type=Path, required=True, help="Representatives-only TSV"
    )
    parser.add_argument(
        "--pop-count-max",
        type=int,
        default=None,
        help="Optional exclusive pop_count ceiling (for GO/KEGG; omit for FYPO/MONDO)",
    )
    parser.add_argument(
        "--drop-namespaces",
        nargs="*",
        default=[],
        help="Optional namespaces to exclude before deduplication (e.g. MF)",
    )
    parser.add_argument("--jaccard-threshold", type=float, required=True, help="L1 Jaccard cutoff")
    parser.add_argument(
        "--linkage", choices=list(LINKAGE_METHODS), required=True, help="L1 linkage method"
    )
    parser.add_argument("--overlap-min", type=float, required=True, help="L2 overlap/min cutoff")
    parser.add_argument("--ratio-min", type=float, required=True, help="L2 size-ratio cutoff")
    parser.add_argument(
        "--scope", choices=list(DEDUP_SCOPES), required=True, help="Grouping scope for L1/L2"
    )
    parser.add_argument(
        "--rep-mode",
        choices=list(REP_MODES),
        required=True,
        help="Representative scoring mode",
    )
    parser.add_argument(
        "--force-representatives",
        nargs="*",
        default=[],
        help="term_ids forced as their cluster/family representative",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Validate the boundary once, then run enrichment deduplication."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    params = DedupParams(
        jaccard_threshold=args.jaccard_threshold,
        linkage=args.linkage,
        overlap_min=args.overlap_min,
        ratio_min=args.ratio_min,
        scope=args.scope,
        rep_mode=args.rep_mode,
        force_representatives=tuple(args.force_representatives),
    )
    config = DedupEnrichmentConfig(
        input_path=args.input,
        output_all=args.output_all,
        output_representatives=args.output_representatives,
        pop_count_max=args.pop_count_max,
        drop_namespaces=tuple(args.drop_namespaces),
        params=params,
    )

    try:
        config.validate()
        enrichment = pd.read_csv(config.input_path, sep="\t")
        missing_columns = set(DEDUP_REQUIRED_COLUMNS) - set(enrichment.columns)
        if missing_columns:
            logger.error(
                f"Missing required columns in {config.input_path}: {sorted(missing_columns)}"
            )
            return 1
        run(config, enrichment)
    except Exception as error:
        logger.exception(f"Enrichment deduplication failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
