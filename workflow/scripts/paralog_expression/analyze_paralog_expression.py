#!/usr/bin/env python3

"""
Paralog Expression vs DR — one page per GO term
================================================

Stage 4d: split each qualifying GO term's genes into three classes and plot
their DIT-HAP depletion (DR) distributions, one violin page per term.

A gene is classified from the deletion library's ``Kim_Paralog`` column plus the
1b feature matrix's mRNA abundance:

- ``no_paralog``: absent from the Kim_Paralog table;
- ``paralog_high_expression``: highest-expressed member of its paralog group;
- ``paralog_low_expression``: lowest-expressed member of its paralog group.

Paralog groups are the connected components of the (gene, paralog) edge list.
Groups with 3+ members contribute only their two ends; middle members and
members without an abundance measurement stay unclassified. The per-gene table
and the figures keep only genes with a gene-level DR, so a classified member with
no fitted depletion is absent from both.

A GO term gets a page when it contains every member of at least one paralog
group and has at least ``--min-paralog-per-class`` genes in each paralog class.
The GO tables are 3a_coherence's propagated BP and CC long tables.

DR comes from upstream DIT_HAP_snakemake's gene-level release table, so the
figure is per dataset.

Input
-----
- --paralogs: 1b deletion_library_paralogs.parquet (gene, paralog edges).
- --features: 1b pombe_coding_gene_protein_features.tsv (gene ids, names,
  mRNA abundance).
- --gene-level: upstream release gene_level/fitting_results.tsv (DR).
- --go-bp / --go-cc: 3a_coherence's propagated group_annotation_long.tsv.

Output
------
- --output-table: one row per analyzed gene (class, group, expression, DR).
- --output-by-term-table: one row per (term, gene) for the terms that get a page,
  with source / GO id / term name — plot-ready for per-term figures.
- --output-figure: one PDF page per qualifying GO term, plus a page-1
  .review.png via save_pdf_pages.

Usage
-----
    python analyze_paralog_expression.py \\
        --paralogs results/1b_features/{pombase_version}/deletion_library_paralogs.parquet \\
        --features results/1b_features/{pombase_version}/pombe_coding_gene_protein_features.tsv \\
        --gene-level {release_dir}/gene_level/fitting_results.tsv \\
        --go-bp results/3a_coherence/{dataset}/go_bp/group_annotation_long.tsv \\
        --go-cc results/3a_coherence/{dataset}/go_cc/group_annotation_long.tsv \\
        --expression-column mean_EMM_Proliferating_Cell_RNA_Abundance \\
        --min-paralog-per-class 3 \\
        --output-table results/4d_paralog_expression/{dataset}/paralog_expression_dr.tsv \\
        --output-by-term-table \\
            results/4d_paralog_expression/{dataset}/paralog_expression_dr_by_term.tsv \\
        --output-figure results/4d_paralog_expression/{dataset}/paralog_expression_dr_by_term.pdf

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-11-29
Version:  1.2.0
"""

# =============================================================================
# IMPORTS
# =============================================================================
# 1. Standard Library Imports
import argparse
from dataclasses import dataclass
from pathlib import Path
import sys
import textwrap

# 2. Data Processing Imports
import matplotlib as mpl

mpl.use("Agg")  # headless: this script only writes a PDF, never displays
import cnsplots as cns
from loguru import logger
from matplotlib.figure import Figure
import matplotlib.pyplot as plt
import pandas as pd

# 4. Local Imports
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))
from figures import PanelShape, apply_house_style, fit_panels, grid_axes, save_pdf_pages
from io_table import read_file, read_parquet
from logging_setup import setup_logger
from paralog_expression.core import (
    CLASS_COLUMN,
    GENE_COLUMN,
    GROUP_COLUMN,
    NO_PARALOG,
    PARALOG_CLASS_LABELS,
    PARALOG_CLASS_ORDER,
    TermFrame,
    build_paralog_groups,
    classify_paralog_members,
    genes_in_paralog_go_terms,
    term_class_frames,
)
from release_schema import normalize_legacy_metrics

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
# Characters per title line; the 150 pt page holds about this many at 8 pt.
_TITLE_WIDTH = 36


# =============================================================================
# CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, slots=True, frozen=True)
class ParalogExpressionConfig:
    """Inputs, outputs, and the abundance/per-class thresholds that shape the pages."""

    paralogs: Path
    features: Path
    gene_level: Path
    go_bp: Path
    go_cc: Path
    expression_column: str
    min_paralog_per_class: int
    output_table: Path
    output_by_term_table: Path
    output_figure: Path

    def validate(self) -> None:
        """Raise ValueError if an input is missing, then ensure the output dir exists."""
        for path in [self.paralogs, self.features, self.gene_level, self.go_bp, self.go_cc]:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        if self.min_paralog_per_class < 1:
            raise ValueError(
                f"min_paralog_per_class must be positive, got {self.min_paralog_per_class}"
            )
        self.output_table.parent.mkdir(parents=True, exist_ok=True)


@dataclass(kw_only=True, slots=True, frozen=True)
class Classification:
    """The per-gene analysis plus the inputs the per-term split still needs."""

    analysis: pd.DataFrame
    group_members: pd.DataFrame
    go_tables: list[pd.DataFrame]
    dropped_members: int


# =============================================================================
# CORE LOGIC
# =============================================================================
def classify(config: ParalogExpressionConfig) -> Classification:
    """Classify the universe genes, join DR, and keep the inputs for the per-term split."""
    pairs = read_parquet(config.paralogs)
    features = read_file(config.features)
    go_tables = [
        read_file(path, usecols=["source", "group_id", "group_name", "Systematic ID"])
        for path in [config.go_bp, config.go_cc]
    ]

    required = {"gene_systematic_id", "gene_name", config.expression_column}
    missing = required - set(features.columns)
    if missing:
        raise ValueError(f"Feature matrix missing required column(s) {sorted(missing)}")

    group_members = build_paralog_groups(pairs)
    paralog_genes = set(group_members[GENE_COLUMN])
    universe = genes_in_paralog_go_terms(go_tables, paralog_genes)
    universe &= set(features["gene_systematic_id"])
    expression = features.set_index("gene_systematic_id")[config.expression_column]

    classes = classify_paralog_members(group_members, expression, universe)

    fitting = pd.read_csv(config.gene_level, sep="\t", index_col=0)
    fitting = normalize_legacy_metrics(fitting)
    dr = fitting["DR"].dropna()

    analysis = classes.merge(dr, left_on=GENE_COLUMN, right_index=True, how="inner")
    analysis = analysis.merge(
        features[["gene_systematic_id", "gene_name"]], on=GENE_COLUMN, how="left"
    )
    analysis["expression"] = analysis[GENE_COLUMN].map(expression)
    analysis[CLASS_COLUMN] = pd.Categorical(
        analysis[CLASS_COLUMN], categories=PARALOG_CLASS_ORDER, ordered=True
    )
    analysis = analysis[
        [GENE_COLUMN, "gene_name", "paralog_group", CLASS_COLUMN, "expression", "DR"]
    ].sort_values([CLASS_COLUMN, GENE_COLUMN])

    dropped = len(set(group_members[GENE_COLUMN]) & universe) - int(
        classes[CLASS_COLUMN].ne(NO_PARALOG).sum()
    )
    return Classification(
        analysis=analysis.reset_index(drop=True),
        group_members=group_members,
        go_tables=go_tables,
        dropped_members=dropped,
    )


def render_term_page(term: TermFrame) -> Figure:
    """Draw one horizontal DR violin for a term's three classes."""
    ax = grid_axes(1, 1, labels=[], shape=PanelShape.WIDE)[0]
    plot_frame = term.genes.assign(
        class_label=term.genes[CLASS_COLUMN].map(PARALOG_CLASS_LABELS).astype(str)
    )
    cns.violinplot(
        data=plot_frame,
        x="DR",
        y="class_label",
        order=[PARALOG_CLASS_LABELS[name] for name in PARALOG_CLASS_ORDER],
        add_count=True,
        density_norm="width",
        ax=ax,
    )
    ax.set_title(textwrap.fill(f"{term.group_name} ({term.group_id})", _TITLE_WIDTH))
    ax.set_xlabel("DR")
    ax.set_ylabel("")
    fit_panels()
    return plt.gcf()


def plot_term_atlas(terms: list[TermFrame], output_figure: Path) -> None:
    """Render one page per qualifying term into a single multi-page PDF."""
    apply_house_style()
    pages = [render_term_page(term) for term in terms]
    save_pdf_pages(output_figure.with_suffix(""), pages)
    for page in pages:
        plt.close(page)


def term_table(terms: list[TermFrame]) -> pd.DataFrame:
    """Return one plot-ready row per (term, gene) for the terms that get a page."""
    rows = pd.concat(
        [
            frame.genes.assign(
                source=frame.source, group_id=frame.group_id, group_name=frame.group_name
            )
            for frame in terms
        ],
        ignore_index=True,
    )
    return rows[
        [
            "source",
            "group_id",
            "group_name",
            GENE_COLUMN,
            "gene_name",
            GROUP_COLUMN,
            CLASS_COLUMN,
            "expression",
            "DR",
        ]
    ]


# =============================================================================
# IMPERATIVE SHELL
# =============================================================================
@logger.catch(reraise=True)
def run(config: ParalogExpressionConfig) -> None:
    """Classify genes, write the per-gene table, render the per-term atlas."""
    config.validate()

    result = classify(config)
    result.analysis.to_csv(config.output_table, sep="\t", index=False)

    terms = term_class_frames(
        result.go_tables,
        result.group_members,
        result.analysis,
        config.min_paralog_per_class,
    )
    term_table(terms).to_csv(config.output_by_term_table, sep="\t", index=False)
    plot_term_atlas(terms, config.output_figure)

    counts = result.analysis[CLASS_COLUMN].value_counts().to_dict()
    logger.success(
        f"Paralog-expression classes: {counts} "
        f"({result.dropped_members:,} paralog-group members not in the figure: middle "
        f"members, no abundance, or no DR)"
    )
    logger.success(
        f"Wrote {config.output_table}, {config.output_by_term_table}, and "
        f"{len(terms)} term pages to {config.output_figure}"
    )


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments and return the populated namespace."""
    parser = argparse.ArgumentParser(
        description="Classify genes by paralog expression and render one DR violin per GO term"
    )
    parser.add_argument("--paralogs", type=Path, required=True, help="Kim_Paralog edge parquet")
    parser.add_argument("--features", type=Path, required=True, help="1b feature matrix TSV")
    parser.add_argument("--gene-level", type=Path, required=True, help="Upstream gene-level DR TSV")
    parser.add_argument("--go-bp", type=Path, required=True, help="3a go_bp long annotation TSV")
    parser.add_argument("--go-cc", type=Path, required=True, help="3a go_cc long annotation TSV")
    parser.add_argument(
        "--expression-column",
        type=str,
        required=True,
        help="Feature column with the mRNA abundance used to rank paralog groups",
    )
    parser.add_argument(
        "--min-paralog-per-class",
        type=int,
        required=True,
        help="Minimum genes per paralog class for a GO term to get a page",
    )
    parser.add_argument("--output-table", type=Path, required=True, help="Output per-gene TSV")
    parser.add_argument(
        "--output-by-term-table",
        type=Path,
        required=True,
        help="Output (term, gene) plot-ready TSV",
    )
    parser.add_argument("--output-figure", type=Path, required=True, help="Output atlas PDF")
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable verbose (DEBUG) logging"
    )
    return parser.parse_args()


def main() -> int:
    """Main orchestrator: build config, run the analysis, propagate exit status."""
    args = parse_args()
    setup_logger(log_level="DEBUG" if args.verbose else "INFO")
    try:
        config = ParalogExpressionConfig(
            paralogs=args.paralogs,
            features=args.features,
            gene_level=args.gene_level,
            go_bp=args.go_bp,
            go_cc=args.go_cc,
            expression_column=args.expression_column,
            min_paralog_per_class=args.min_paralog_per_class,
            output_table=args.output_table,
            output_by_term_table=args.output_by_term_table,
            output_figure=args.output_figure,
        )
        run(config)
    except ValueError as e:
        logger.error(f"Error: {e}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
