#!/usr/bin/env python3

"""
Compute UTR Anchor Tables
=========================

Builds the promoter-landmark tables from the prepared 4b_utr parquets and the
pinned GFF3 TSS reference. The analysis keeps protein-coding genes with
``DR < -0.5`` and ``0 < 5' UTR < 5000 bp``, collapses each genomic site to one
insertion-level DR (mean of the two orientations), and assigns it to a gene by
the release's coding annotation, then the containing 5' UTR interval, then the
nearest TSS within 500 bp.

Each assigned site is re-indexed against three landmarks (TSS - 30 bp, TSS, and
the start codon) and binned in 25 bp bins over +/-100 bp inside every 5' UTR-length
stratum. A fourth, gene-centred panel bins the sites 1-100 bp downstream of each
gene's stop codon. Box points are written under three point definitions: per
insertion, gene mean, and gene median.

Input
-----
- results/4b_utr/{dataset}/_work/fitting_results.parquet
- results/4b_utr/{dataset}/_work/annotations.parquet
- results/4b_utr/{dataset}/_work/gene_result.parquet
- results/4b_utr/reference/{pombase_version}/tss_gene.tsv

Output
------
- anchor_points.tsv — windowed site table behind the figures.
- anchor_control.tsv — in-gene control sites.
- anchor_stop_points.tsv — sites 1-100 bp downstream of each gene's stop codon.
- anchor_stratum_counts.tsv — genes with a site per stratum.
- anchor_bin_values[_gene_mean|_gene_median].tsv — box points.
- anchor_stop_bin_values[_gene_mean|_gene_median].tsv — stop-downstream box points.
- anchor_control_values[_gene_mean|_gene_median].tsv — control box points.
- anchor_bin_summary[_gene_mean|_gene_median].tsv — bin counts and quantiles.
- anchor_stop_summary[_gene_mean|_gene_median].tsv — stop-downstream counts and quantiles.
- anchor_control_summary[_gene_mean|_gene_median].tsv — control counts and quantiles.

Usage
-----
    python workflow/scripts/utr/compute_anchor_tables.py \\
        --tss-gene results/4b_utr/reference/2026-06-01/tss_gene.tsv \\
        --fitting-results results/4b_utr/HD_DIT_HAP/_work/fitting_results.parquet \\
        --annotations results/4b_utr/HD_DIT_HAP/_work/annotations.parquet \\
        --gene-result results/4b_utr/HD_DIT_HAP/_work/gene_result.parquet \\
        --output-dir results/4b_utr/HD_DIT_HAP/anchor

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-12-01
Version:  1.0.0
"""

# =============================================================================
# IMPORTS
# =============================================================================
# 1. Standard Library Imports
import argparse
from dataclasses import dataclass
from pathlib import Path
import sys

# 3. Third-party Imports
from loguru import logger

# 2. Data Processing Imports
import pandas as pd

# 4. Local Imports
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))

from io_table import read_parquet
from logging_setup import setup_logger
from utr.anchor import (
    AGGREGATIONS,
    POINT_COLUMNS,
    STOP_ANCHORS,
    STRATA,
    aggregate_bins,
    aggregation_suffix,
    assign_sites,
    build_control_values,
    build_genes,
    build_points,
    collapse_sites,
    filter_points,
    gene_dr_table,
    make_bin_table,
    prepare_annotations,
    select_control,
    select_genes,
    stop_points,
    stratum_gene_counts,
    summarise_bins,
    summarise_control,
    window_points,
)

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
REQUIRED_TSS_COLUMNS = (
    "Systematic ID",
    "Gene",
    "Chr",
    "Strand",
    "TSS_coordinate",
    "Start_codon_coordinate",
    "Stop_codon_coordinate",
    "Gene_type",
)
REQUIRED_FITTING_COLUMNS = ("Chr", "Coordinate", "DR")
REQUIRED_ANNOTATION_COLUMNS = (
    "Chr",
    "Coordinate",
    "Type",
    "Systematic ID",
    "Distance_to_stop_codon",
)
REQUIRED_GENE_COLUMNS = ("Systematic ID", "DR")


# =============================================================================
# CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class AnchorTableConfig:
    """Inputs and output directory for the anchor tables."""

    tss_gene: Path
    fitting_results: Path
    annotations: Path
    gene_result: Path
    output_dir: Path

    def validate(self) -> None:
        """Raise ValueError if an input is missing, then ensure the output dir exists."""
        for path in [
            self.tss_gene,
            self.fitting_results,
            self.annotations,
            self.gene_result,
        ]:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        self.output_dir.mkdir(parents=True, exist_ok=True)


# =============================================================================
# CORE LOGIC
# =============================================================================
def read_table(path: Path) -> pd.DataFrame:
    """Read a parquet intermediate, rejecting a Series result."""
    frame = read_parquet(path)
    if not isinstance(frame, pd.DataFrame):
        raise TypeError(f"{path} must be a table, not a Series")
    return frame


def require_columns(frame: pd.DataFrame, required: tuple[str, ...], path: Path) -> None:
    """Raise ValueError when a table is missing any required column."""
    missing = set(required) - set(frame.columns)
    if missing:
        raise ValueError(f"{path} is missing required columns: {sorted(missing)}")


def write_stratum_counts(counts: dict[tuple[int, int], int], path: Path) -> None:
    """Write the genes-with-a-site count per stratum."""
    frame = pd.DataFrame(
        [
            {"stratum_low": low, "stratum_high": high, "n_genes": counts[(low, high)]}
            for low, high in STRATA
        ]
    )
    frame.to_csv(path, sep="\t", index=False)


@logger.catch(reraise=True)
def run(config: AnchorTableConfig) -> None:
    """Build the per-site, bin-value, and summary tables."""
    config.validate()
    tss = pd.read_csv(config.tss_gene, sep="\t")
    # read_parquet restores the written index (Chr, Coordinate), so reset it
    # before the column contract is checked and the frames are merged.
    fitting = read_table(config.fitting_results).reset_index()
    annotations = read_table(config.annotations).reset_index()
    gene_result = read_table(config.gene_result)

    require_columns(tss, REQUIRED_TSS_COLUMNS, config.tss_gene)
    require_columns(fitting, REQUIRED_FITTING_COLUMNS, config.fitting_results)
    require_columns(annotations, REQUIRED_ANNOTATION_COLUMNS, config.annotations)
    require_columns(gene_result, REQUIRED_GENE_COLUMNS, config.gene_result)

    genes = build_genes(tss)
    sites = collapse_sites(fitting)
    prepared = prepare_annotations(annotations)
    gene_dr = gene_dr_table(gene_result)
    assigned = assign_sites(sites, genes, prepared)
    points = filter_points(build_points(assigned, genes, gene_dr))
    stop = stop_points(sites, select_genes(genes, gene_dr), prepared)
    logger.info(
        f"Genes: {len(genes):,}; sites with DR: {len(sites):,}; "
        f"assigned sites in DR-passing genes: {len(points):,} "
        f"({points['gene'].nunique():,} genes); "
        f"stop-downstream sites: {len(stop):,} ({stop['gene'].nunique():,} genes)"
    )

    control = select_control(points)
    counts = stratum_gene_counts(points)
    windowed = window_points(points)
    output = config.output_dir

    windowed[POINT_COLUMNS].to_csv(output / "anchor_points.tsv", sep="\t", index=False)
    control[POINT_COLUMNS].to_csv(output / "anchor_control.tsv", sep="\t", index=False)
    stop.to_csv(output / "anchor_stop_points.tsv", sep="\t", index=False)
    write_stratum_counts(counts, output / "anchor_stratum_counts.tsv")

    raw_bins = pd.concat(
        [make_bin_table(points, low, high) for low, high in STRATA], ignore_index=True
    )
    stop_bins = pd.concat(
        [make_bin_table(stop, low, high, STOP_ANCHORS) for low, high in STRATA],
        ignore_index=True,
    )
    for aggregation in AGGREGATIONS:
        suffix = aggregation_suffix(aggregation)
        bins = aggregate_bins(raw_bins, aggregation)
        stop_values = aggregate_bins(stop_bins, aggregation)
        control_values = build_control_values(control, aggregation)
        bins.to_csv(output / f"anchor_bin_values{suffix}.tsv", sep="\t", index=False)
        stop_values.to_csv(output / f"anchor_stop_bin_values{suffix}.tsv", sep="\t", index=False)
        control_values.to_csv(output / f"anchor_control_values{suffix}.tsv", sep="\t", index=False)
        summarise_bins(bins).to_csv(
            output / f"anchor_bin_summary{suffix}.tsv", sep="\t", index=False
        )
        summarise_bins(stop_values).to_csv(
            output / f"anchor_stop_summary{suffix}.tsv", sep="\t", index=False
        )
        summarise_control(control_values).to_csv(
            output / f"anchor_control_summary{suffix}.tsv", sep="\t", index=False
        )
    logger.success(f"Wrote anchor tables to {output}")


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments and return the populated namespace."""
    parser = argparse.ArgumentParser(description="Compute the UTR anchor tables")
    parser.add_argument("--tss-gene", type=Path, required=True, help="GFF3 gene TSS table")
    parser.add_argument(
        "--fitting-results", type=Path, required=True, help="Insertion-level fitting parquet"
    )
    parser.add_argument(
        "--annotations", type=Path, required=True, help="Insertion-level annotation parquet"
    )
    parser.add_argument(
        "--gene-result", type=Path, required=True, help="Gene-level fitting parquet"
    )
    parser.add_argument("--output-dir", type=Path, required=True, help="Output directory")
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Build the config, run the tables, and return an exit code."""
    args = parse_args()
    setup_logger(log_level="DEBUG" if args.verbose else "INFO")
    try:
        config = AnchorTableConfig(
            tss_gene=args.tss_gene,
            fitting_results=args.fitting_results,
            annotations=args.annotations,
            gene_result=args.gene_result,
            output_dir=args.output_dir,
        )
        run(config)
    except (ValueError, OSError) as exc:
        logger.error(f"Error: {exc}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
