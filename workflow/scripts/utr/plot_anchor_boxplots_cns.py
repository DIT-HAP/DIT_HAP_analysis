#!/usr/bin/env python3

"""
Anchor Boxplots — cnsplots rendering
====================================

Renders the UTR-stratified promoter-landmark grid from the tables written by
``compute_anchor_tables.py``: seven 5' UTR-length rows x four panels (TSS - 30 bp,
TSS, start codon, in-gene control), one box per 25 bp bin with the individual
points drawn on top. The number above each box is the sample size ``n`` — the
number of box points for that bin, i.e. insertions or genes depending on the
requested point definition.

The data are not recomputed here; the figure reads the value tables and the
per-site table (the latter only for the shared y-axis limits), following the
project's compute/plot decoupling.

Input
-----
- anchor_points.tsv — shared 1st-99th percentile y-axis limits.
- anchor_bin_values[_suffix].tsv — box points.
- anchor_control_values[_suffix].tsv — in-gene control box points.
- anchor_stratum_counts.tsv — row labels.

Output
------
- {output_stem}.pdf and {output_stem}.review.png (via save_dual).

Usage
-----
    python workflow/scripts/utr/plot_anchor_boxplots_cns.py \\
        --input-dir results/4b_utr/HD_DIT_HAP/anchor \\
        --output-stem results/4b_utr/HD_DIT_HAP/anchor/anchor_boxplots \\
        --aggregate none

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

# 2. Data Processing Imports
import cnsplots as cns

# 3. Third-party Imports
from loguru import logger
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# 4. Local Imports
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))

from figures import apply_house_style, save_dual
from logging_setup import setup_logger
from utr.anchor import (
    AGGREGATION_LABELS,
    AGGREGATION_UNITS,
    AGGREGATIONS,
    BIN_WIDTH,
    GENE_DR_CUTOFF,
    STRATA,
    STRATUM_LABELS,
    WINDOW,
    aggregation_suffix,
)

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
ANCHORS = (("TSS-30", "TSS - 30 bp"), ("TSS", "TSS"), ("ATG", "Start codon"))
BIN_EDGES = np.arange(-WINDOW, WINDOW + BIN_WIDTH, BIN_WIDTH)
BIN_LABELS = [str(int(edge)) for edge in BIN_EDGES[:-1]]
X_TICK_POSITIONS = [-0.5, 1.5, 3.5, 5.5, 7.5]
X_TICK_LABELS = ["-100", "-50", "0", "50", "100"]
PANEL_W = 150
PANEL_H = 150
STRIP_COLOR = "#222222"
STRIP_JITTER = 0.25


# =============================================================================
# CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class AnchorPlotConfig:
    """Input directory, output stem, and point definition for the figure."""

    input_dir: Path
    output_stem: Path
    aggregation: str = "none"

    def validate(self) -> None:
        """Raise ValueError for an unknown mode or missing input, then ensure the output dir."""
        if self.aggregation not in AGGREGATIONS:
            raise ValueError(f"Unknown aggregation: {self.aggregation!r}")
        suffix = aggregation_suffix(self.aggregation)
        for path in [
            self.input_dir / "anchor_points.tsv",
            self.input_dir / f"anchor_bin_values{suffix}.tsv",
            self.input_dir / f"anchor_control_values{suffix}.tsv",
            self.input_dir / "anchor_stratum_counts.tsv",
        ]:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        self.output_stem.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# CORE LOGIC
# =============================================================================
def load_stratum_counts(input_dir: Path) -> dict[tuple[int, int], int]:
    """Read the number of genes with at least one assigned site per stratum."""
    counts = pd.read_csv(input_dir / "anchor_stratum_counts.tsv", sep="\t")
    rows = counts[["stratum_low", "stratum_high", "n_genes"]].itertuples(index=False, name=None)
    return {(int(row[0]), int(row[1])): int(row[2]) for row in rows}


def load_tables(
    input_dir: Path, aggregation: str
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[tuple[int, int], int]]:
    """Read the points, box values, control values, and per-stratum gene counts."""
    suffix = aggregation_suffix(aggregation)
    points = pd.read_csv(input_dir / "anchor_points.tsv", sep="\t")
    bin_values = pd.read_csv(input_dir / f"anchor_bin_values{suffix}.tsv", sep="\t")
    control_values = pd.read_csv(input_dir / f"anchor_control_values{suffix}.tsv", sep="\t")
    return points, bin_values, control_values, load_stratum_counts(input_dir)


def panel_frame(bin_values: pd.DataFrame, low: int, high: int, anchor: str) -> pd.DataFrame:
    """Build one complete 8-bin frame for a stratum x anchor panel."""
    subset = bin_values[
        (bin_values["stratum_low"] == low)
        & (bin_values["stratum_high"] == high)
        & (bin_values["anchor"] == anchor)
    ]
    frame = pd.DataFrame(
        {
            "bin": subset["bin_left"].astype(int).astype(str),
            "ratio": subset["ratio"].to_numpy(),
        }
    )
    present = set(frame["bin"])
    missing = [label for label in BIN_LABELS if label not in present]
    if missing:
        frame = pd.concat(
            [frame, pd.DataFrame({"bin": missing, "ratio": np.nan})], ignore_index=True
        )
    return frame


def control_frame(control_values: pd.DataFrame, low: int, high: int) -> pd.DataFrame:
    """Build the one-category in-gene control frame for a stratum."""
    subset = control_values[
        (control_values["stratum_low"] == low) & (control_values["stratum_high"] == high)
    ]
    if subset.empty:
        return pd.DataFrame({"group": ["In-gene"], "ratio": [np.nan]})
    return pd.DataFrame({"group": ["In-gene"] * len(subset), "ratio": subset["ratio"].to_numpy()})


def bin_counts(frame: pd.DataFrame) -> pd.Series:
    """Number of box points per bin, with all eight bins present."""
    values = frame.dropna(subset=["ratio"])["bin"].value_counts()
    return pd.Series([int(values.get(label, 0)) for label in BIN_LABELS], index=BIN_LABELS)


def add_count_labels(axis: plt.Axes, counts: pd.Series) -> None:
    """Write the per-bin sample size above each box."""
    for position, label in enumerate(BIN_LABELS):
        axis.text(
            position,
            1.02,
            str(int(counts[label])),
            transform=axis.get_xaxis_transform(),
            ha="center",
            va="bottom",
            color="#666666",
            zorder=5,
        )


def draw_point_layer(axis: plt.Axes, frame: pd.DataFrame) -> None:
    """Draw every box point as a black stripplot over the box."""
    cns.stripplot(
        data=frame,
        x="bin",
        y="ratio",
        ax=axis,
        order=BIN_LABELS,
        size=1.0,
        showmedian=False,
        color=STRIP_COLOR,
        alpha=0.45,
        jitter=STRIP_JITTER,
        linewidth=0,
        zorder=3,
    )


def draw_anchor_panel(
    axis: plt.Axes,
    bin_values: pd.DataFrame,
    low: int,
    high: int,
    anchor: str,
    title: str,
    *,
    y_limits: tuple[float, float],
    color: str,
    top_row: bool,
    bottom_row: bool,
    first_col: bool,
) -> None:
    """Draw one landmark panel (TSS-30, TSS, or ATG) for a stratum."""
    frame = panel_frame(bin_values, low, high, anchor)
    # cnsplots' boxplot cannot draw an all-NaN frame, which is what a
    # stratum x landmark with no sites produces. Say so instead of aborting.
    if frame["ratio"].notna().any():
        cns.boxplot(
            data=frame,
            x="bin",
            y="ratio",
            ax=axis,
            order=BIN_LABELS,
            showoutliers=False,
            color=color,
            width=0.72,
        )
        draw_point_layer(axis, frame)
        counts = bin_counts(frame)
    else:
        axis.text(3.5, 0.5, "no data", ha="center", va="center", fontsize=8, color="#888888")
        counts = pd.Series(0, index=BIN_LABELS)
    add_count_labels(axis, counts)
    axis.axhline(0, color="#888888", linewidth=0.5, linestyle="--", zorder=0)
    axis.axhline(1, color="#888888", linewidth=0.5, linestyle=":", zorder=0)
    axis.axvline(3.5, color="#555555", linewidth=0.6, linestyle="--", zorder=0)
    axis.set_xlim(-0.6, len(BIN_LABELS) - 0.4)
    axis.set_ylim(*y_limits)
    axis.set_xticks(X_TICK_POSITIONS)
    axis.set_xticklabels(X_TICK_LABELS)
    axis.set_ylabel("Insertion DR / gene DR" if first_col else "")
    axis.set_xlabel("Distance to landmark (bp)" if bottom_row else "")
    if top_row:
        axis.set_title(title, pad=14)


def draw_control_panel(
    axis: plt.Axes,
    control_values: pd.DataFrame,
    low: int,
    high: int,
    *,
    y_limits: tuple[float, float],
    color: str,
    top_row: bool,
) -> None:
    """Draw the in-gene control panel for a stratum."""
    subset = control_frame(control_values, low, high)
    if subset["ratio"].notna().any():
        cns.boxplot(
            data=subset,
            x="group",
            y="ratio",
            ax=axis,
            order=["In-gene"],
            showoutliers=False,
            color=color,
            width=0.5,
        )
    else:
        axis.text(0, 0.5, "no data", ha="center", va="center", fontsize=8, color="#888888")
    axis.text(
        0,
        1.02,
        str(int(subset["ratio"].notna().sum())),
        transform=axis.get_xaxis_transform(),
        ha="center",
        va="bottom",
        color="#666666",
        zorder=5,
    )
    axis.axhline(0, color="#888888", linewidth=0.5, linestyle="--", zorder=0)
    axis.axhline(1, color="#888888", linewidth=0.5, linestyle=":", zorder=0)
    axis.set_xlim(-0.6, 0.6)
    axis.set_ylim(*y_limits)
    axis.set_xticks([0])
    axis.set_xticklabels(["In-gene"])
    axis.set_ylabel("")
    axis.set_xlabel("")
    axis.tick_params(axis="y", labelleft=False)
    if top_row:
        axis.set_title("In-gene control", pad=14)


def draw_row_labels(
    fig: plt.Figure, axes: np.ndarray, stratum_counts: dict[tuple[int, int], int]
) -> None:
    """Write the rotated stratum name and gene count in the left margin."""
    for row, (low, high) in enumerate(STRATA):
        bbox = axes[row, 0].get_position()
        fig.text(
            0.008,
            (bbox.y0 + bbox.y1) / 2,
            f"{STRATUM_LABELS[(low, high)]}\n{stratum_counts[(low, high)]} genes",
            rotation=90,
            ha="left",
            va="center",
        )


def draw_header(fig: plt.Figure, aggregation: str) -> None:
    """Write the figure title and the point-definition subtitle."""
    fig.suptitle("Insertion DR / gene DR around promoter landmarks - GFF3 TSS", y=0.988)
    fig.text(
        0.5,
        0.962,
        f"Genes with DR < {GENE_DR_CUTOFF:g} · {BIN_WIDTH} bp bins · numbers above boxes = "
        f"n {AGGREGATION_UNITS[aggregation]} · {AGGREGATION_LABELS[aggregation]}",
        ha="center",
        va="top",
    )


def draw_figure(
    points: pd.DataFrame,
    bin_values: pd.DataFrame,
    control_values: pd.DataFrame,
    stratum_counts: dict[tuple[int, int], int],
    aggregation: str,
    output_stem: Path,
) -> None:
    """Draw and save the stratum x 4 cnsplots boxplot grid."""
    apply_house_style()

    # Fixed limits from the raw insertion ratios keep the point definitions comparable.
    y_low, y_high = np.nanpercentile(points["ratio"].dropna(), [1, 99])
    y_limits = (min(float(y_low), -0.1), max(float(y_high), 1.2))
    logger.info(
        f"Ratio y-axis limits (1st-99th percentile): {y_limits[0]:.3f} to {y_limits[1]:.3f}"
    )

    cns.figure(width=4 * PANEL_W, height=len(STRATA) * PANEL_H)
    fig = plt.gcf()
    axes = fig.subplots(len(STRATA), 4, squeeze=False, sharey=True)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    for row, (low, high) in enumerate(STRATA):
        top = row == 0
        bottom = row == len(STRATA) - 1
        for col, (anchor, title) in enumerate(ANCHORS):
            draw_anchor_panel(
                axes[row, col],
                bin_values,
                low,
                high,
                anchor,
                title,
                y_limits=y_limits,
                color=colors[1],
                top_row=top,
                bottom_row=bottom,
                first_col=col == 0,
            )
        draw_control_panel(
            axes[row, 3],
            control_values,
            low,
            high,
            y_limits=y_limits,
            color=colors[6],
            top_row=top,
        )

    fig.subplots_adjust(left=0.10, right=0.995, top=0.90, bottom=0.065, wspace=0.22, hspace=0.45)
    draw_row_labels(fig, axes, stratum_counts)
    draw_header(fig, aggregation)
    save_dual(output_stem)
    logger.success(f"Wrote {output_stem}.pdf and {output_stem}.review.png")


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments and return the populated namespace."""
    parser = argparse.ArgumentParser(description="Render the anchor boxplots with cnsplots")
    parser.add_argument("--input-dir", type=Path, required=True, help="Anchor table directory")
    parser.add_argument("--output-stem", type=Path, required=True, help="Output path stem")
    parser.add_argument(
        "--aggregate", choices=list(AGGREGATIONS), default="none", help="Point definition"
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Load the tables, draw the figure, and return an exit code."""
    args = parse_args()
    setup_logger(log_level="DEBUG" if args.verbose else "INFO")
    try:
        config = AnchorPlotConfig(
            input_dir=args.input_dir,
            output_stem=args.output_stem,
            aggregation=args.aggregate,
        )
        config.validate()
        points, bin_values, control_values, stratum_counts = load_tables(
            config.input_dir, config.aggregation
        )
        logger.info(
            f"{config.aggregation}: {len(bin_values):,} box points, "
            f"{len(control_values):,} in-gene control points"
        )
        draw_figure(
            points,
            bin_values,
            control_values,
            stratum_counts,
            config.aggregation,
            config.output_stem,
        )
    except (ValueError, OSError) as exc:
        logger.error(f"Error: {exc}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
