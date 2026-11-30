#!/usr/bin/env python3

"""
Plot Feature Similarity — correlation clustermaps of the curve-fit features
============================================================================

The feature-selection view for the clustering stage: before the (DR, DL) pair is
fixed, every curve-fit feature is correlated with every other, under both
Pearson and Spearman, and the two matrices are drawn as clustermaps.

Why two coefficients: Pearson is the linear view, Spearman the rank view. Where
they disagree the relationship is monotone but not linear (or carried by a
tail), which is exactly what decides whether a feature adds information to the
clustering or repeats one already in it. The tree each panel is drawn in is
built on 1 - coefficient (average linkage), so the panels are ordered by that
panel's own similarity rather than by a shared order.

The clustering itself is untouched: it still reads only SELECTED_FEATURES
(DR, DL). This figure is the input-side diagnostic that justifies that choice.

Input
-----
- Gene-level curve-fitting statistics (release/gene_level/fitting_results.tsv)

Output
------
- feature_similarity.pdf + .review.png: Pearson | Spearman clustermaps, one
  shared correlation colourbar
- feature_similarity_pearson.tsv / feature_similarity_spearman.tsv: the two
  coefficient matrices (the numbers behind the cells)

Usage
-----
    python plot_feature_similarity.py \\
        --fitting-results .../release/gene_level/fitting_results.tsv \\
        --output-figure results/3b_clustering/{dataset}/feature_similarity.pdf \\
        --output-pearson results/3b_clustering/{dataset}/feature_similarity_pearson.tsv \\
        --output-spearman results/3b_clustering/{dataset}/feature_similarity_spearman.tsv

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-11-30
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
from typing import Any

# 2. Data Processing Imports
import matplotlib as mpl

mpl.use("Agg")  # headless: this script only writes artifacts, never displays
import cnsplots as cns
from loguru import logger
from matplotlib.axes import Axes
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# 3. Local Imports
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))
from clustering.similarity import (
    CORRELATION_METHODS,
    correlation_matrix,
    feature_linkage,
    load_feature_frame,
)
from figures import apply_house_style, panel_labels, save_dual
from logging_setup import setup_logger

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
# Correlation is bounded, so the diverging scale is fixed: a colour means the
# same strength in both panels and every run. RdBu_r is the house read of a
# signed scale (blue negative, red positive).
CORRELATION_MIN = -1.0
CORRELATION_MAX = 1.0
HEATMAP_CMAP = "RdBu_r"

# The page is set directly rather than derived from a PanelShape: cns.heatmapplot
# lays its composite (dendrograms, row names, body) out against the page and
# ignores the axes box it is handed, so a fitted grid cell would not hold a
# house-sized panel. Both dimensions are measured from the 12-feature render:
# at 520 pt the matrix body lands 148.2 pt wide, and each extra pt of page height
# adds 0.987 pt of body height, so 199 pt makes the 12 x 12 body square.
PAGE_WIDTH_PT = 520
PAGE_HEIGHT_PT = 199
# The panels take the page minus a strip on the right for the shared colourbar.
PANELS_RECT = (0.0, 0.0, 0.90, 1.0)
COLORBAR_BOUNDS = (0.935, 0.35, 0.012, 0.38)


# =============================================================================
# CONFIGURATION & DATACLASSES
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class FeatureSimilarityConfig:
    """Fitting table in; the two coefficient matrices + one clustermap figure out."""

    fitting_results: Path
    output_figure: Path
    output_pearson: Path
    output_spearman: Path

    def validate(self) -> None:
        """Raise ValueError if the input is missing, then ensure output dirs exist."""
        if not self.fitting_results.exists():
            raise ValueError(f"Required input not found: {self.fitting_results}")
        for out in [self.output_figure, self.output_pearson, self.output_spearman]:
            out.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# HELPERS — panels
# =============================================================================
def render_clustermap(ax: Axes, matrix: pd.DataFrame, tree: np.ndarray) -> Any:
    """Draw one coefficient matrix as a clustermap: row/col dendrogram + heatmap body."""
    return cns.heatmapplot(
        matrix,
        # Both axes are clustered with the same tree: the matrix is symmetric, so
        # one tree orders it consistently both ways and the 1.0 diagonal stays on
        # the diagonal. The tree's leaf indices refer to the matrix in ITS column
        # order, so the frame is passed un-permuted and the plotter applies it.
        row_cluster=True,
        col_cluster=True,
        row_dendrogram=True,
        col_dendrogram=True,
        row_dendrogram_kws={"linkage": tree},
        col_dendrogram_kws={"linkage": tree},
        cmap=HEATMAP_CMAP,
        vmin=CORRELATION_MIN,
        vmax=CORRELATION_MAX,
        label="Correlation",
        xlabel="",
        ylabel="",
        show_rownames=True,
        # Row names land on the right: PyComplexHeatmap forces that side whenever
        # a left dendrogram or annotation occupies the left edge.
        # The matrix is symmetric, so column names would repeat the row names.
        show_colnames=False,
        plot_legend=False,  # one shared colourbar is drawn below
        ax=ax,
    )


def label_panel(plotter: Any, letter: str, title: str) -> None:
    """Write the panel letter and name above the composite's measured content box.

    The plotter's axes cover the host axes, so an axes title lands under the
    body; both texts are drawn in figure space from the union of the composite's
    boxes instead.
    """
    figure = plotter.ax.figure
    boxes = [
        member.get_position()
        for member in (plotter.ax_heatmap, plotter.ax_row_dendrogram, plotter.ax_col_dendrogram)
        if member is not None
    ]
    left, right = min(box.x0 for box in boxes), max(box.x1 for box in boxes)
    above = max(box.y1 for box in boxes) + plt.rcParams["axes.titlepad"] / (
        figure.get_size_inches()[1] * 72
    )
    figure.text(
        left,
        above,
        letter,
        ha="left",
        va="bottom",
        fontweight=cns.settings.panel_label_fontweight,
    )
    figure.text(
        (left + right) / 2,
        above,
        title,
        ha="center",
        va="bottom",
        fontweight=plt.rcParams["axes.titleweight"],
    )


def strip_frames(figure: Figure) -> None:
    """Drop every spine of the composite's axes: the colour cells are the panel."""
    for member in figure.axes:
        for side in ("left", "right", "top", "bottom"):
            member.spines[side].set_visible(False)


def draw_colorbar(figure: Figure) -> None:
    """One shared correlation colourbar in the page's right strip."""
    colorbar = figure.colorbar(
        ScalarMappable(
            norm=Normalize(vmin=CORRELATION_MIN, vmax=CORRELATION_MAX),
            cmap=HEATMAP_CMAP,
        ),
        cax=figure.add_axes(COLORBAR_BOUNDS),
        ticks=[CORRELATION_MIN, 0, CORRELATION_MAX],
        extend="neither",
    )
    colorbar.set_label("Correlation")


# =============================================================================
# CORE LOGIC
# =============================================================================
@logger.catch(reraise=True)
def run(config: FeatureSimilarityConfig) -> None:
    """Write both coefficient matrices, then render them as a two-panel clustermap."""
    config.validate()

    frame = load_feature_frame(config.fitting_results)
    matrices = {method: correlation_matrix(frame, method) for method, _ in CORRELATION_METHODS}
    for (method, _), output in zip(
        CORRELATION_METHODS, (config.output_pearson, config.output_spearman), strict=True
    ):
        matrices[method].rename_axis("feature").to_csv(output, sep="\t")

    apply_house_style()
    cns.figure(width=PAGE_WIDTH_PT, height=PAGE_HEIGHT_PT, unit="pt")
    figure = plt.gcf()
    panel_axes = figure.subplots(1, len(CORRELATION_METHODS), squeeze=False)[0]
    plotters = [
        render_clustermap(ax, matrices[method], feature_linkage(matrices[method]))
        for ax, (method, _) in zip(panel_axes, CORRELATION_METHODS, strict=True)
    ]

    # w_pad keeps the first panel's row names clear of the second panel's dendrogram.
    figure.tight_layout(rect=PANELS_RECT, w_pad=3)
    # Each composite places its own axes during the draw, so the panel texts are
    # measured only after a draw.
    figure.canvas.draw()
    strip_frames(figure)
    for plotter, letter, (_, title) in zip(
        plotters, panel_labels(len(CORRELATION_METHODS)), CORRELATION_METHODS, strict=True
    ):
        label_panel(plotter, letter, title)
    draw_colorbar(figure)

    # save_dual keeps the full canvas, so the colourbar is not cropped away.
    save_dual(config.output_figure.with_suffix(""))
    logger.success(
        f"feature similarity ({frame.shape[0]} genes x {frame.shape[1]} features) "
        f"-> {config.output_figure}"
    )


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments and return the populated namespace."""
    parser = argparse.ArgumentParser(
        description="Render Pearson/Spearman clustermaps of the curve-fit features"
    )
    parser.add_argument(
        "--fitting-results",
        type=Path,
        required=True,
        help="Gene-level curve-fitting statistics tsv",
    )
    parser.add_argument(
        "--output-figure", type=Path, required=True, help="Output feature_similarity.pdf"
    )
    parser.add_argument(
        "--output-pearson", type=Path, required=True, help="Output Pearson matrix tsv"
    )
    parser.add_argument(
        "--output-spearman", type=Path, required=True, help="Output Spearman matrix tsv"
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable verbose (DEBUG) logging"
    )
    return parser.parse_args()


def main() -> int:
    """Main orchestrator: build config, write matrices, render the figure."""
    args = parse_args()
    setup_logger(log_level="DEBUG" if args.verbose else "INFO")
    try:
        config = FeatureSimilarityConfig(
            fitting_results=args.fitting_results,
            output_figure=args.output_figure,
            output_pearson=args.output_pearson,
            output_spearman=args.output_spearman,
        )
        run(config)
    except ValueError as e:
        logger.error(f"Error: {e}")
        return 1
    return 0


if __name__ == "__main__":
    setup_logger()
    sys.exit(main())
