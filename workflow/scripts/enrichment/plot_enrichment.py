#!/usr/bin/env python3

"""
Cluster Enrichment Dotplot
==========================

Per-source multi-page enrichment dotplot (one page per ``namespace``, without
top-N truncation so every representative term is shown). Long term names wrap
automatically onto multiple lines while each PDF page keeps its own fitted size.
``--combined`` draws all namespaces as one tall page and tags each y label with
its source, e.g. ``(go bp)``.

Input
-----
- Standardized / deduplicated enrichment TSV carrying ``ENRICHMENT_COLUMNS``

Output
------
- ``{source}_enrichment_dotplot.pdf`` (one page per namespace) + page-1
  ``.review.png``

Usage
-----
    python workflow/scripts/enrichment/plot_enrichment.py \\
        --enrichment .../grid9/2026-06-01/go_enrichment_representatives.tsv \\
        --output .../grid9/2026-06-01/go_enrichment_dotplot.pdf \\
        --variant-label "grid9 (go)"

Author:   Yusheng Yang (guidance) + Claude & Antigravity (implementation)
Date:     2026-12-08
Version:  2.0.0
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

from enrichment.plotting import (
    DEFAULT_WRAP_WIDTH,
    plot_combined_dotplot,
    plot_multipage_dotplot,
)
from enrichment.schema import ENRICHMENT_COLUMNS
from logging_setup import setup_logger

# =============================================================================
# 2. CONFIGURATION
# =============================================================================


@dataclass(kw_only=True, frozen=True)
class DotplotConfig:
    """Input table, output stem, title prefix, and optional row-selection cap."""

    enrichment: Path
    output: Path
    variant_label: str
    top_terms_per_cluster: int | None = None
    wrap_width: int = DEFAULT_WRAP_WIDTH
    combined: bool = False

    @property
    def output_stem(self) -> Path:
        """The extension-free stem ``plot_multipage_dotplot`` appends .pdf/.review.png to."""
        return self.output.with_suffix("")

    def validate(self) -> None:
        """Raise if the input table is missing or options are invalid, then create output dir."""
        if not self.enrichment.exists():
            raise ValueError(f"Required input not found: {self.enrichment}")
        if self.top_terms_per_cluster is not None and self.top_terms_per_cluster <= 0:
            raise ValueError(
                f"top_terms_per_cluster must be positive: {self.top_terms_per_cluster}"
            )
        if self.wrap_width <= 0:
            raise ValueError(f"wrap_width must be positive: {self.wrap_width}")
        self.output.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 3. CORE LOGIC
# =============================================================================
def run(config: DotplotConfig, enrichment: pd.DataFrame) -> None:
    """Render one PDF page per namespace, or one combined page when ``--combined``."""
    if config.combined:
        plot_combined_dotplot(
            enrichment,
            config.output_stem,
            title=config.variant_label,
            wrap_width=config.wrap_width,
        )
        logger.info(f"Plotted {enrichment['term_id'].nunique()} terms on one combined page")
        return

    pages = plot_multipage_dotplot(
        enrichment,
        config.output_stem,
        title_prefix=config.variant_label,
        top_terms_per_cluster=config.top_terms_per_cluster,
        wrap_width=config.wrap_width,
    )
    logger.info(
        f"Plotted {enrichment['term_id'].nunique()} terms across "
        f"{enrichment['namespace'].nunique()} namespaces ({pages} page(s))"
    )


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Plot multi-page enrichment dotplot by namespace")
    parser.add_argument("--enrichment", type=Path, required=True, help="Input enrichment TSV")
    parser.add_argument("--output", type=Path, required=True, help="Output PDF path")
    parser.add_argument("--variant-label", required=True, help="Title prefix shown on each page")
    parser.add_argument(
        "--top-terms-per-cluster",
        type=int,
        default=None,
        help="Optional per-cluster cap before the union (default: plot all terms)",
    )
    parser.add_argument(
        "--wrap-width",
        type=int,
        default=DEFAULT_WRAP_WIDTH,
        help=f"Maximum characters per wrapped y-label line (default: {DEFAULT_WRAP_WIDTH})",
    )
    parser.add_argument(
        "--combined",
        action="store_true",
        help="One page for all namespaces; y labels get a (source namespace) tag",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Validate the boundary once, then render."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    config = DotplotConfig(
        enrichment=args.enrichment,
        output=args.output,
        variant_label=args.variant_label,
        top_terms_per_cluster=args.top_terms_per_cluster,
        wrap_width=args.wrap_width,
        combined=args.combined,
    )

    try:
        config.validate()
        enrichment = pd.read_csv(config.enrichment, sep="\t")
        missing_columns = set(ENRICHMENT_COLUMNS) - set(enrichment.columns)
        if missing_columns:
            logger.error(
                f"Missing required columns in {config.enrichment}: {sorted(missing_columns)}"
            )
            return 1
        run(config, enrichment)
    except Exception as error:
        logger.exception(f"Dotplot failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
