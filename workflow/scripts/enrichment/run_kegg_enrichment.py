#!/usr/bin/env python3

"""
KEGG Pathway / BRITE Cluster Enrichment
=======================================

Per-cluster one-sided over-representation of the KEGG pathway and BRITE
classifications, run through the source-agnostic core in ``enrichment.ora``.
The gene-term tables come from the same kegg_parser derived tables the
coherence stage reads, so BRITE keeps its "deepest classification node" rule
and the KEGG-symbol resolution stays shared.

Each source is written under two universes: annotated (default, unsuffixed
names) and all background genes (``*_all_universe.tsv``, the STRING-style pool).
Only the all-genes background is used; the nonWT background of the GO/FYPO/MONDO
path is not run.

Input
-----
- final_clusters.tsv (Systematic ID, cluster) of one clustering finalize variant
- PomBase gene metadata (KEGG symbol -> systematic id) and the kegg_parser
  derived tables (pathway_gene_mapping.tsv, brite_flat.tsv)

Output
------
- {source}_enrichment.tsv and {source}_enrichment_all_universe.tsv per source,
  one row per cluster x tested term

Usage
-----
    python workflow/scripts/enrichment/run_kegg_enrichment.py \
        --final-clusters results/3b_clustering/HD_DIT_HAP/grid9/final_clusters.tsv \
        --pombase-dir resources/external/pombase/2026-06-01 \
        --kegg-dir resources/external/kegg/data/derived \
        --output-dir results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01

Author:   Yusheng Yang (guidance) + Claude (implementation)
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

# Data processing
import pandas as pd

# Local project (resolved relative to this script, never the current directory)
SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from coherence.sources import load_source
from enrichment.ora import (
    GENE_TERM_COLUMNS,
    ORA_UNIVERSES,
    RESULT_COLUMNS,
    GeneTermCol,
    over_representation,
)
from enrichment.schema import FINAL_CLUSTER_COLUMNS, ClusterCol, EnrichmentCol
from io_table import read_file
from logging_setup import setup_logger

# =============================================================================
# 2. CONFIGURATION
# =============================================================================
KEGG_SOURCES = ["kegg_pathway", "kegg_brite"]

# File-name suffix per universe; the annotated files keep the unsuffixed names.
UNIVERSE_SUFFIX = {"annotated": "", "all": "_all_universe"}

# coherence long-table column -> gene-term contract column.
KEGG_RENAME = {"group_id": GeneTermCol.TERM_ID, "group_name": GeneTermCol.TERM}


@dataclass(kw_only=True, frozen=True)
class KeggEnrichmentConfig:
    """Inputs and output dir for the KEGG pathway / BRITE cluster enrichment."""

    final_clusters: Path
    pombase_dir: Path
    kegg_dir: Path
    output_dir: Path

    def validate(self) -> None:
        """Raise if a required input is missing, then create the output directory."""
        for path in [self.final_clusters, self.pombase_dir, self.kegg_dir]:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        self.output_dir.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 3. CORE LOGIC
# =============================================================================
def enrich_clusters(
    gene_terms: pd.DataFrame, clusters: pd.DataFrame, universe: str
) -> pd.DataFrame:
    """Run the ORA for every cluster under one universe and stack the results."""
    background = clusters[ClusterCol.GENE_ID].tolist()
    cluster_genes = clusters.groupby(ClusterCol.CLUSTER)[ClusterCol.GENE_ID].apply(list).to_dict()

    frames = [
        over_representation(gene_terms, genes, background, universe=universe).assign(
            **{EnrichmentCol.CLUSTER: cluster}
        )
        for cluster, genes in cluster_genes.items()
    ]
    return pd.concat(frames, ignore_index=True)[[EnrichmentCol.CLUSTER, *RESULT_COLUMNS]]


def run(config: KeggEnrichmentConfig, clusters: pd.DataFrame) -> None:
    """Write one enrichment table per KEGG source and universe into the output dir."""
    for source in KEGG_SOURCES:
        long_table = load_source(source, config.pombase_dir, config.kegg_dir)
        gene_terms = long_table.rename(columns=KEGG_RENAME)[GENE_TERM_COLUMNS]
        for universe in ORA_UNIVERSES:
            result = enrich_clusters(gene_terms, clusters, universe)
            path = config.output_dir / f"{source}_enrichment{UNIVERSE_SUFFIX[universe]}.tsv"
            result.to_csv(path, sep="\t", index=False)
            logger.success(f"{source} [{universe} universe]: {len(result):,} rows -> {path.name}")


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="KEGG pathway / BRITE cluster enrichment")
    parser.add_argument(
        "--final-clusters", type=Path, required=True, help="Curated final_clusters.tsv"
    )
    parser.add_argument("--pombase-dir", type=Path, required=True, help="PomBase version directory")
    parser.add_argument(
        "--kegg-dir", type=Path, required=True, help="kegg_parser derived-table directory"
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="Results dir for the enrichment TSVs"
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Validate the boundary once, then hand the trusted frame to the core."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    config = KeggEnrichmentConfig(
        final_clusters=args.final_clusters,
        pombase_dir=args.pombase_dir,
        kegg_dir=args.kegg_dir,
        output_dir=args.output_dir,
    )

    try:
        config.validate()
        clusters = read_file(config.final_clusters)
        missing_columns = set(FINAL_CLUSTER_COLUMNS) - set(clusters.columns)
        if missing_columns:
            logger.error(
                f"Missing required columns in {config.final_clusters}: {sorted(missing_columns)}"
            )
            return 1
        run(config, clusters)
    except Exception as error:
        logger.exception(f"KEGG enrichment failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
