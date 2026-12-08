#!/usr/bin/env python3

"""
KEGG Pathway / BRITE Cluster Enrichment
=======================================

Per-cluster one-sided over-representation of the KEGG pathway and BRITE
classifications against the full background gene set, run through ``enrichment.ora``.
Reads ``genesets.pkl`` and ``id2name.pkl`` prepared by ``prepare_genesets.py``
alongside the derived KEGG tables from ``coherence.sources`` so gene sets,
background size, and PomBase gene names stay unified with GO/FYPO/MONDO.

Input
-----
- ``_work/genesets.pkl`` and ``_work/id2name.pkl`` from ``prepare_genesets.py``
- PomBase directory (gene metadata) and ``kegg_parser`` derived tables

Output
------
- ``_work/kegg_pathway_raw.tsv`` and ``_work/kegg_brite_raw.tsv`` (intermediate raw
  tables carrying unified counts, ``namespace``, and gene names in ``study_items``
  & ``pop_items`` for ``finalize_enrichment.py``)
- ``kegg_enrichment_results.xlsx`` (human-readable workbook with one sheet per source)

Usage
-----
    python workflow/scripts/enrichment/run_kegg_enrichment.py \\
        --genesets results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01/_work/genesets.pkl \\
        --id2name results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01/_work/id2name.pkl \\
        --pombase-dir resources/external/pombase/2026-06-01 \\
        --kegg-dir resources/external/kegg/data/derived \\
        --output-dir results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01 \\
        --work-dir results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01/_work

Author:   Yusheng Yang (guidance) + Claude & Antigravity (implementation)
Date:     2026-12-08
Version:  2.0.0
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
import argparse
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
import pickle
import sys

from loguru import logger
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from coherence.sources import load_source
from enrichment.cluster_enrichment import ClusterGeneSets
from enrichment.ora import (
    GENE_TERM_COLUMNS,
    RESULT_COLUMNS,
    GeneTermCol,
    over_representation,
)
from enrichment.schema import EnrichmentCol
from logging_setup import setup_logger

# =============================================================================
# 2. CONSTANTS & CONFIGURATION
# =============================================================================
KEGG_SOURCES = ("kegg_pathway", "kegg_brite")
KEGG_WORKBOOK_NAME = "kegg_enrichment_results.xlsx"
KEGG_SHEET_LABELS = {"kegg_pathway": "KEGG Pathway", "kegg_brite": "KEGG BRITE"}
KEGG_RENAME = {"group_id": GeneTermCol.TERM_ID, "group_name": GeneTermCol.TERM}


@dataclass(kw_only=True, frozen=True)
class KeggEnrichmentConfig:
    """Inputs and output/work dirs for KEGG pathway and BRITE cluster enrichment."""

    genesets: Path
    id2name: Path
    pombase_dir: Path
    kegg_dir: Path
    output_dir: Path
    work_dir: Path

    def validate(self) -> None:
        """Raise if a required input is missing, then create output directories."""
        for path in [self.genesets, self.id2name, self.pombase_dir, self.kegg_dir]:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.work_dir.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 3. FUNCTIONAL CORE
# =============================================================================
def enrich_clusters(
    gene_terms: pd.DataFrame,
    genesets: ClusterGeneSets,
    id2name: Mapping[str, str],
    namespace: str,
) -> pd.DataFrame:
    """Run full-background ORA for every cluster and attach Cluster + namespace."""
    frames = [
        over_representation(
            gene_terms,
            genes,
            genesets.bg_genes,
            gene_names=id2name,
        ).assign(
            **{
                EnrichmentCol.CLUSTER: cluster,
                EnrichmentCol.NAMESPACE: namespace,
            }
        )
        for cluster, genes in genesets.cluster_genes.items()
    ]
    ordered = [EnrichmentCol.CLUSTER, EnrichmentCol.NAMESPACE, *RESULT_COLUMNS]
    non_empty = [frame for frame in frames if not frame.empty]
    if not non_empty:
        return pd.DataFrame(columns=ordered)
    return pd.concat(non_empty, ignore_index=True)[ordered]


def _write_workbook(sheets: dict[str, pd.DataFrame], output_path: Path) -> None:
    """Write per-source KEGG tables into a single workbook."""
    with pd.ExcelWriter(output_path) as writer:
        for source, frame in sheets.items():
            table = frame if not frame.empty else pd.DataFrame({"note": ["no tested terms"]})
            table.to_excel(writer, sheet_name=KEGG_SHEET_LABELS[source], index=False)


def run(
    config: KeggEnrichmentConfig,
    genesets: ClusterGeneSets,
    id2name: Mapping[str, str],
) -> None:
    """Compute KEGG pathway & BRITE enrichment and write raw TSVs + workbook."""
    sheets: dict[str, pd.DataFrame] = {}
    for source in KEGG_SOURCES:
        long_table = load_source(source, config.pombase_dir, config.kegg_dir)
        gene_terms = long_table.rename(columns=KEGG_RENAME)[GENE_TERM_COLUMNS]
        result = enrich_clusters(gene_terms, genesets, id2name, namespace=source)
        sheets[source] = result

        raw_path = config.work_dir / f"{source}_raw.tsv"
        result.to_csv(raw_path, sep="\t", index=False)
        logger.success(f"{source} raw ORA: {len(result):,} rows -> {raw_path.name}")

    workbook_path = config.output_dir / KEGG_WORKBOOK_NAME
    _write_workbook(sheets, workbook_path)
    logger.success(f"KEGG workbook -> {workbook_path}")


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="KEGG pathway / BRITE cluster enrichment")
    parser.add_argument("--genesets", type=Path, required=True, help="Pickled ClusterGeneSets")
    parser.add_argument("--id2name", type=Path, required=True, help="Pickled id->name dict")
    parser.add_argument("--pombase-dir", type=Path, required=True, help="PomBase version directory")
    parser.add_argument(
        "--kegg-dir", type=Path, required=True, help="kegg_parser derived-table directory"
    )
    parser.add_argument("--output-dir", type=Path, required=True, help="Results dir for workbook")
    parser.add_argument("--work-dir", type=Path, required=True, help="Work dir for raw TSVs")
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Validate the boundary once, then compute KEGG pathway and BRITE enrichment."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    config = KeggEnrichmentConfig(
        genesets=args.genesets,
        id2name=args.id2name,
        pombase_dir=args.pombase_dir,
        kegg_dir=args.kegg_dir,
        output_dir=args.output_dir,
        work_dir=args.work_dir,
    )

    try:
        config.validate()
        genesets = pickle.loads(config.genesets.read_bytes())
        id2name = pickle.loads(config.id2name.read_bytes())
        run(config, genesets, id2name)
    except Exception as error:
        logger.exception(f"KEGG enrichment failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
