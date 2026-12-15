#!/usr/bin/env python3

"""
Cluster Enrichment Dotplot (interactive)
========================================

Per-source Altair interactive page: every ``namespace`` inside the source is
stacked vertically (``alt.vconcat``) so the reader can scroll continuously from
one namespace to the next without losing any term. Long y-axis labels wrap onto
multiple lines while hover tooltips carry full unwrapped names, FDR,
``query_fraction``, ``term_coverage``, ``fold_enrichment``, ``odds_ratio``, and
enriched genes. Clicking any term highlights its dots across clusters inside
that namespace; double-clicking clears the selection.

``--combined`` instead draws one chart over the whole table (cross-source merged
tables), with each y label suffixed by its source tag, e.g. ``(go bp)`` or
``(fypo)``.

Input
-----
- Standardized enrichment TSV (e.g. ``{source}_enrichment_representatives.tsv``)

Output
------
- ``{source}_enrichment_dotplot.html`` (self-contained page; vega-embed loads from CDN)

Usage
-----
    python workflow/scripts/enrichment/plot_enrichment_interactive.py \\
        --enrichment .../grid9/2026-06-01/go_enrichment_representatives.tsv \\
        --output .../grid9/2026-06-01/go_enrichment_dotplot.html \\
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
import math
from pathlib import Path
import sys
from typing import Any

import altair as alt
from loguru import logger
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enrichment.plotting import (
    DEFAULT_WRAP_WIDTH,
    compact_row_pitch,
    disambiguate_term_labels,
    dotplot_matrix,
    dotplot_terms,
    source_tags,
    wrap_term_labels,
)
from enrichment.schema import ENRICHMENT_COLUMNS, EnrichmentCol
from logging_setup import setup_logger

# =============================================================================
# 2. CONSTANTS & CONFIGURATION
# =============================================================================
TOOLTIP_COLUMNS = [
    EnrichmentCol.CLUSTER,
    EnrichmentCol.TERM_ID,
    EnrichmentCol.STUDY_COUNT,
    EnrichmentCol.POP_COUNT,
    EnrichmentCol.TERM_COVERAGE,
    EnrichmentCol.FOLD_ENRICHMENT,
    EnrichmentCol.ODDS_RATIO,
    EnrichmentCol.STUDY_ITEMS,
]
INTERACTIVE_REQUIRED_COLUMNS = [*ENRICHMENT_COLUMNS, *TOOLTIP_COLUMNS[2:]]
GENE_TRUNCATE = 12
CHART_WIDTH_PX = 420
VCONCAT_SPACING_PX = 24
HTML_LINE_HEIGHT_PX = 11.0
HTML_ROW_GUTTER_PX = 2.0
MAX_CIRCLE_DIAMETER_PX = 14.0
PAGE_CSS = """
<style>
  body { font-family: "Helvetica Neue", Arial, sans-serif; background: #ffffff; margin: 24px; }
  #vis { margin: 0 auto; }
</style>
"""


@dataclass(kw_only=True, frozen=True)
class InteractiveConfig:
    """Input table, output HTML path, title prefix, and wrapping options."""

    enrichment: Path
    output: Path
    variant_label: str
    top_terms_per_cluster: int | None = None
    wrap_width: int = DEFAULT_WRAP_WIDTH
    combined: bool = False

    def validate(self) -> None:
        """Raise if the input table is missing or options are non-positive, then create dir."""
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
# 3. CORE & CHART BUILDERS
# =============================================================================
def _truncate_genes(study_items: str) -> str:
    """Shorten a comma-separated gene list to the first few names plus a count."""
    genes = [gene for gene in str(study_items).split(",") if gene]
    if len(genes) <= GENE_TRUNCATE:
        return ", ".join(genes)
    return ", ".join(genes[:GENE_TRUNCATE]) + f" … (+{len(genes) - GENE_TRUNCATE} more)"


def prepare_dotplot_rows(
    enrichment: pd.DataFrame,
    top_terms_per_cluster: int | None,
    wrap_width: int,
    label_tags: pd.Series | None = None,
) -> tuple[pd.DataFrame, list[str]]:
    """Build plot rows and ordered wrapped labels for one slice (or the whole table)."""
    terms = dotplot_terms(enrichment, top_terms_per_cluster)
    matrix = dotplot_matrix(enrichment, terms)
    names = disambiguate_term_labels(terms).loc[terms[EnrichmentCol.TERM_ID]].to_numpy()
    if label_tags is not None:
        tags = terms[EnrichmentCol.TERM_ID].map(label_tags).to_numpy()
        names = names + " (" + tags + ")"
    wrapped = wrap_term_labels(names, width=wrap_width)
    label_map = dict(zip(terms[EnrichmentCol.TERM_ID], wrapped, strict=True))

    term_meta = terms.set_index(EnrichmentCol.TERM_ID)[
        [EnrichmentCol.TERM, EnrichmentCol.NAMESPACE]
    ]
    metrics = enrichment[TOOLTIP_COLUMNS].drop_duplicates(
        [EnrichmentCol.CLUSTER, EnrichmentCol.TERM_ID]
    )

    rows = matrix.join(term_meta, on=EnrichmentCol.TERM_ID)
    rows = rows.merge(
        metrics,
        on=[EnrichmentCol.CLUSTER, EnrichmentCol.TERM_ID],
        how="left",
        validate="many_to_one",
    )
    rows["label"] = rows[EnrichmentCol.TERM_ID].map(label_map)
    rows["genes"] = rows[EnrichmentCol.STUDY_ITEMS].map(_truncate_genes)
    return rows, wrapped


def _build_namespace_chart(
    rows: pd.DataFrame,
    label_order: list[str],
    subtitle: str,
    panel_index: int,
    cluster_domain: list[int],
) -> Any:
    """Build one scrollable dotplot subchart for a single namespace."""
    term_pick = alt.selection_point(
        fields=["label"], on="click", clear="dblclick", name=f"term_{panel_index}"
    )
    row_px = compact_row_pitch(
        label_order,
        line_height=HTML_LINE_HEIGHT_PX,
        line_spacing=1.0,
        gutter=HTML_ROW_GUTTER_PX,
    )
    height = max(140, round(row_px * len(label_order)))
    n_clusters = max(len(cluster_domain), 1)
    max_diameter = min(row_px - 1.0, CHART_WIDTH_PX / n_clusters - 2.0, MAX_CIRCLE_DIAMETER_PX)
    max_area = round(math.pi * (max_diameter / 2.0) ** 2, 1)

    base: Any = alt.Chart(rows).mark_circle(stroke="#4d4d4d", strokeWidth=0.4)
    chart = base.encode(
        x=alt.X(
            "Cluster:O",
            title="Cluster",
            axis=alt.Axis(labelAngle=0),
            scale=alt.Scale(domain=cluster_domain),
        ),
        y=alt.Y(
            "label:N",
            sort=label_order,
            title="",
            axis=alt.Axis(labelLimit=0, labelExpr="split(datum.value, '\\n')"),
        ),
        size=alt.Size(
            "query_fraction:Q",
            title="Query fraction",
            scale=alt.Scale(range=[10, max_area]),
            legend=alt.Legend(format=".2f"),
        ),
        color=alt.Color(
            "neg_log10_fdr:Q",
            title="-log10(FDR)",
            scale=alt.Scale(scheme="viridis"),
        ),
        opacity=alt.condition(term_pick, alt.value(1.0), alt.value(0.35)),
        tooltip=[
            alt.Tooltip("term:N", title="Term"),
            alt.Tooltip("term_id:N", title="Term ID"),
            alt.Tooltip("namespace:N", title="Namespace"),
            alt.Tooltip("Cluster:O", title="Cluster"),
            alt.Tooltip("p_fdr:Q", title="FDR", format=".3g"),
            alt.Tooltip("query_fraction:Q", title="Query fraction", format=".3f"),
            alt.Tooltip("term_coverage:Q", title="Term coverage", format=".3f"),
            alt.Tooltip("fold_enrichment:Q", title="Fold enrichment", format=".2f"),
            alt.Tooltip("odds_ratio:Q", title="Odds ratio", format=".2f"),
            alt.Tooltip("study_count:Q", title="Genes", format="d"),
            alt.Tooltip("pop_count:Q", title="Population", format="d"),
            alt.Tooltip("genes:N", title="Enriched genes"),
        ],
    )
    return chart.add_params(term_pick).properties(
        width=CHART_WIDTH_PX,
        height=height,
        title=alt.TitleParams(text=subtitle, anchor="start", fontSize=13),
    )


def build_stacked_chart(enrichment: pd.DataFrame, config: InteractiveConfig) -> Any:
    """Stack one independent subchart per namespace vertically for continuous scrolling."""
    # Disable Altair's default 5,000-row limit cleanly for large tables (like STRING).
    alt.data_transformers.disable_max_rows()
    if enrichment.empty:
        empty_df = pd.DataFrame({"note": ["no significant terms"]})
        base: Any = alt.Chart(empty_df).mark_text(text="no significant terms")
        return base.properties(width=CHART_WIDTH_PX, height=120, title=config.variant_label)

    # Every panel shares the full cluster axis, so absent clusters stay blank
    # instead of narrowing that panel's x-axis.
    cluster_domain = sorted(enrichment[EnrichmentCol.CLUSTER].unique().tolist())

    panels: list[Any] = []
    if config.combined:
        rows, label_order = prepare_dotplot_rows(
            enrichment,
            config.top_terms_per_cluster,
            config.wrap_width,
            label_tags=source_tags(enrichment),
        )
        subtitle = f"all sources ({len(label_order)} terms)"
        panels.append(_build_namespace_chart(rows, label_order, subtitle, 0, cluster_domain))
    else:
        for idx, (namespace, ns_df) in enumerate(
            enrichment.groupby(EnrichmentCol.NAMESPACE, sort=True)
        ):
            rows, label_order = prepare_dotplot_rows(
                ns_df, config.top_terms_per_cluster, config.wrap_width
            )
            subtitle = f"{namespace} ({len(label_order)} terms)"
            panels.append(_build_namespace_chart(rows, label_order, subtitle, idx, cluster_domain))

    stacked: Any = alt.vconcat(*panels, spacing=VCONCAT_SPACING_PX).resolve_scale(y="independent")
    return stacked.properties(
        title=alt.TitleParams(text=config.variant_label, anchor="start", fontSize=18)
    ).configure_view(stroke=None)


def save_page(chart: Any, output: Path) -> None:
    """Write the HTML page and inject the small house CSS block."""
    chart.save(output)
    html = output.read_text(encoding="utf-8")
    output.write_text(html.replace("</head>", f"{PAGE_CSS}</head>", 1), encoding="utf-8")


# =============================================================================
# 4. IMPERATIVE SHELL
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Write one source's stacked interactive enrichment page"
    )
    parser.add_argument("--enrichment", type=Path, required=True, help="Input enrichment TSV")
    parser.add_argument("--output", type=Path, required=True, help="Output HTML path")
    parser.add_argument("--variant-label", required=True, help="Page header title")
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
        help="One chart for all namespaces; y labels get a (source namespace) tag",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Validate the boundary once, then write the stacked interactive page."""
    args = parse_args()
    setup_logger("DEBUG" if args.verbose else "INFO")
    config = InteractiveConfig(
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
        missing_columns = set(INTERACTIVE_REQUIRED_COLUMNS) - set(enrichment.columns)
        if missing_columns:
            logger.error(
                f"Missing required columns in {config.enrichment}: {sorted(missing_columns)}"
            )
            return 1
        chart = build_stacked_chart(enrichment, config)
        save_page(chart, config.output)
        logger.success(f"Wrote interactive page -> {config.output}")
    except Exception as error:
        logger.exception(f"Interactive page failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
