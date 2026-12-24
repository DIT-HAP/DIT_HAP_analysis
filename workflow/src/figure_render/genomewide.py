"""Genome-wide proportional-width bidirectional chromosome insertion distribution.

Renders one row per chromosome with axes widths strictly proportional to
chromosome length in Mb, all left-aligned at 0 Mb. Each window shows plus-strand
insertions extending upward and minus-strand insertions mirrored downward on a
shared symmetric count scale, using the project Cell house style, with optional
exact-coordinate centromere, telomere, and rDNA (rRNA) landmark overlays.

Author:   Yusheng Yang (guidance) + Agent (implementation)
Date:     2026-12-24
Version:  1.0.0
"""

# =============================================================================
# IMPORTS
# =============================================================================
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
import sys

_SCRIPT_DIR = Path(__file__).resolve().parent
_SRC_DIR = _SCRIPT_DIR.parent
if str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

import cnsplots as cns
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Patch, Rectangle
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from figures import FURNITURE_COLOR, apply_house_style, house_colors, save_dual

from ._schema import require_columns

# =============================================================================
# CONSTANTS
# =============================================================================
REQUIRED_COLUMNS = (
    "Chr",
    "bin_start_mb",
    "bin_width_mb",
    "plus_count",
    "minus_count",
)

# Physical layout in points (fits well inside JOURNAL_WIDTH_PX = 493 pt)
MAX_CHROM_WIDTH_PT = 360.0
ROW_HEIGHT_PT = 78.0
ROW_GAP_PT = 36.0
LEFT_MARGIN_PT = 44.0
RIGHT_MARGIN_PT = 12.0
TOP_MARGIN_PT = 22.0
TOP_MARGIN_WITH_LANDMARKS_PT = 38.0
BOTTOM_MARGIN_PT = 28.0
X_PAD_WITH_LANDMARKS_MB = 0.03

ZERO_LINE_WIDTH_PT = 0.5
Y_AXIS_HEADROOM = 1.10
Y_TICK_HEADROOM = 1.05
Y_TICK_STEPS = (5, 10, 20, 25, 50, 100, 200, 500, 1000)
MAX_TICKS_PER_SIDE = 2.4

PLUS_STRAND_LABEL = "Plus (+) strand"
MINUS_STRAND_LABEL = "Minus (\u2212) strand"
CEN_LABEL = "Centromere"
TEL_LABEL = "Telomere"
RDNA_LABEL = "rDNA (rRNA)"

CEN_LABELS = {"I": "cen1", "II": "cen2", "III": "cen3"}
RDNA_CHROMOSOMES = frozenset({"III"})
CEN_SHADE_COLOR = "#E6E6E6"
CEN_EDGE_COLOR = "#BDBDBD"
CEN_MARKER_COLOR = "#4D4D4D"
TEL_SHADE_ALPHA = 0.25
RDNA_SHADE_ALPHA = 0.28
END_CAP_BOTTOM_FRAC = 0.93
CEN_TRIANGLE_Y_FRAC = 0.78
CEN_LABEL_Y_FRAC = 0.96


@dataclass(kw_only=True, frozen=True)
class ChromosomeLandmarks:
    """Per-chromosome centromere spans and left/right arm end boundaries in bp."""

    centromeres: Mapping[str, tuple[int, int]]
    left_ends: Mapping[str, int]
    right_starts: Mapping[str, int]
    rdna_chromosomes: frozenset[str] = RDNA_CHROMOSOMES


# =============================================================================
# HELPERS
# =============================================================================
def _symmetric_y_axis(max_count: int) -> tuple[float, list[int]]:
    """Compute a clean shared symmetric y-limit and integer ticks from the peak bin count."""
    if max_count <= 0:
        return 1.0, [-1, 0, 1]
    step = next((s for s in Y_TICK_STEPS if max_count / s <= MAX_TICKS_PER_SIDE), Y_TICK_STEPS[-1])
    n_steps = max(1, int(np.ceil(max_count / step)))
    ticks = list(range(-n_steps * step, n_steps * step + 1, step))
    y_limit = max(max_count * Y_AXIS_HEADROOM, n_steps * step * Y_TICK_HEADROOM)
    return y_limit, ticks


def _count_axis_label(bin_size_bp: int) -> str:
    """Format the shared y-axis label with the binning window size."""
    if bin_size_bp % 1000 == 0:
        return f"Insertions / {bin_size_bp // 1000} kb"
    return f"Insertions / {bin_size_bp} bp"


def _render_chromosome_axis(
    ax: Axes,
    sub: pd.DataFrame,
    *,
    chrom: str,
    length_bp: int,
    plus_color: str,
    minus_color: str,
    y_limit: float,
    y_ticks: list[int],
    y_label: str,
    x_pad_mb: float = 0.0,
) -> None:
    """Draw mirrored plus/minus strand insertion bars for one chromosome."""
    x_left = sub["bin_start_mb"].to_numpy()
    widths = sub["bin_width_mb"].to_numpy()
    plus = sub["plus_count"].to_numpy()
    minus = sub["minus_count"].to_numpy()
    total = int(plus.sum() + minus.sum())

    ax.bar(
        x_left,
        plus,
        width=widths,
        align="edge",
        color=plus_color,
        edgecolor="none",
        linewidth=0.0,
        zorder=2,
    )
    ax.bar(
        x_left,
        -minus,
        width=widths,
        align="edge",
        color=minus_color,
        edgecolor="none",
        linewidth=0.0,
        zorder=2,
    )
    length_mb = length_bp / 1e6
    if x_pad_mb > 0.0:
        ax.plot(
            [0.0, length_mb],
            [0.0, 0.0],
            color=FURNITURE_COLOR,
            linewidth=ZERO_LINE_WIDTH_PT,
            zorder=3,
        )
    else:
        ax.axhline(0.0, color=FURNITURE_COLOR, linewidth=ZERO_LINE_WIDTH_PT, zorder=3)

    ax.set_xlim(-x_pad_mb, length_mb + x_pad_mb)
    ax.set_ylim(-y_limit, y_limit)
    ax.set_xticks(np.arange(0, int(length_mb) + 1, 1))
    ax.set_yticks(y_ticks)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _pos: f"{abs(value):g}"))
    ax.set_xlabel("Position (Mb)")
    ax.set_ylabel(y_label)
    ax.set_title(f"Chromosome {chrom} (n = {total:,})", loc="left", pad=5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _draw_chromosome_landmarks(
    ax: Axes,
    *,
    chrom: str,
    length_bp: int,
    y_limit: float,
    landmarks: ChromosomeLandmarks,
    telomere_color: str,
    rdna_color: str,
) -> None:
    """Draw exact-width centromere, telomere, and rDNA (rRNA) shading and markers."""
    cen_start_bp, cen_end_bp = landmarks.centromeres[chrom]
    cen_start_mb = cen_start_bp / 1e6
    cen_end_mb = cen_end_bp / 1e6
    cen_mid_mb = (cen_start_mb + cen_end_mb) / 2.0
    ax.axvspan(cen_start_mb, cen_end_mb, color=CEN_SHADE_COLOR, linewidth=0.0, zorder=0)
    ax.scatter(
        [cen_mid_mb],
        [y_limit * CEN_TRIANGLE_Y_FRAC],
        marker="v",
        s=9.0,
        color=CEN_MARKER_COLOR,
        linewidths=0.0,
        zorder=4,
    )
    ax.text(
        cen_mid_mb,
        y_limit * CEN_LABEL_Y_FRAC,
        CEN_LABELS.get(chrom, f"cen{chrom}"),
        ha="center",
        va="top",
        fontsize=6.0,
        fontstyle="italic",
        color=CEN_MARKER_COLOR,
        zorder=4,
    )

    length_mb = length_bp / 1e6
    left_mb = landmarks.left_ends[chrom] / 1e6
    right_mb = landmarks.right_starts[chrom] / 1e6
    is_rdna = chrom in landmarks.rdna_chromosomes
    end_color = rdna_color if is_rdna else telomere_color
    shade_alpha = RDNA_SHADE_ALPHA if is_rdna else TEL_SHADE_ALPHA

    ax.axvspan(0.0, left_mb, color=end_color, alpha=shade_alpha, linewidth=0.0, zorder=0)
    ax.axvspan(right_mb, length_mb, color=end_color, alpha=shade_alpha, linewidth=0.0, zorder=0)

    cap_y0 = y_limit * END_CAP_BOTTOM_FRAC
    cap_h = y_limit - cap_y0
    ax.add_patch(
        Rectangle((0.0, cap_y0), left_mb, cap_h, facecolor=end_color, edgecolor="none", zorder=4)
    )
    ax.add_patch(
        Rectangle(
            (right_mb, cap_y0),
            length_mb - right_mb,
            cap_h,
            facecolor=end_color,
            edgecolor="none",
            zorder=4,
        )
    )


def _add_legend(
    fig: Figure,
    axes: list[Axes],
    *,
    fig_w: float,
    plus_color: str,
    minus_color: str,
    telomere_color: str,
    rdna_color: str,
    has_landmarks: bool,
) -> None:
    """Place the legend above the top chromosome axis (5-item figure legend with landmarks)."""
    handles = [
        Patch(facecolor=plus_color, edgecolor="none", label=PLUS_STRAND_LABEL),
        Patch(facecolor=minus_color, edgecolor="none", label=MINUS_STRAND_LABEL),
    ]
    if not has_landmarks:
        axes[0].legend(
            handles=handles,
            loc="lower right",
            bbox_to_anchor=(1.0, 1.02),
            ncol=2,
            frameon=False,
            handlelength=1.0,
            columnspacing=1.0,
            borderaxespad=0.0,
        )
        return

    handles.extend(
        [
            Patch(
                facecolor=CEN_SHADE_COLOR,
                edgecolor=CEN_EDGE_COLOR,
                linewidth=0.5,
                label=CEN_LABEL,
            ),
            Patch(facecolor=telomere_color, edgecolor="none", label=TEL_LABEL),
            Patch(facecolor=rdna_color, edgecolor="none", label=RDNA_LABEL),
        ]
    )
    fig.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(LEFT_MARGIN_PT / fig_w, 0.985),
        ncol=5,
        frameon=False,
        handlelength=0.9,
        handletextpad=0.45,
        columnspacing=0.9,
        borderpad=0.0,
        borderaxespad=0.0,
        fontsize=7.0,
    )


# =============================================================================
# PUBLIC RENDERERS
# =============================================================================
def build_genomewide_distribution_figure(
    df: pd.DataFrame,
    chrom_lengths: Mapping[str, int],
    *,
    bin_size_bp: int = 10_000,
    landmarks: ChromosomeLandmarks | None = None,
) -> tuple[Figure, list[Axes]]:
    """Build the proportional-width genome-wide insertion distribution figure."""
    require_columns(df, REQUIRED_COLUMNS, context="genomewide distribution input")
    if not chrom_lengths:
        raise ValueError("chrom_lengths must contain at least one chromosome")

    apply_house_style()
    plus_color, minus_color, telomere_color, rdna_color = house_colors((1, 0, 2, 6))

    has_landmarks = landmarks is not None
    top_margin_pt = TOP_MARGIN_WITH_LANDMARKS_PT if has_landmarks else TOP_MARGIN_PT
    x_pad_mb = X_PAD_WITH_LANDMARKS_MB if has_landmarks else 0.0

    n_rows = len(chrom_lengths)
    max_length_bp = max(chrom_lengths.values())
    fig_w = LEFT_MARGIN_PT + MAX_CHROM_WIDTH_PT + RIGHT_MARGIN_PT
    fig_h = BOTTOM_MARGIN_PT + n_rows * ROW_HEIGHT_PT + (n_rows - 1) * ROW_GAP_PT + top_margin_pt

    max_count = int(max(df["plus_count"].max(), df["minus_count"].max(), 0))
    y_limit, y_ticks = _symmetric_y_axis(max_count)
    y_label = _count_axis_label(bin_size_bp)

    cns.figure(width=fig_w, height=fig_h, unit="pt")
    fig = plt.gcf()
    axes: list[Axes] = []

    for row_idx, (chrom, length_bp) in enumerate(chrom_lengths.items()):
        y0_pt = BOTTOM_MARGIN_PT + (n_rows - 1 - row_idx) * (ROW_HEIGHT_PT + ROW_GAP_PT)
        ax_width_pt = MAX_CHROM_WIDTH_PT * (length_bp / max_length_bp)
        bounds = (
            LEFT_MARGIN_PT / fig_w,
            y0_pt / fig_h,
            ax_width_pt / fig_w,
            ROW_HEIGHT_PT / fig_h,
        )
        ax = fig.add_axes(bounds)
        sub = df.loc[df["Chr"] == chrom]
        _render_chromosome_axis(
            ax,
            sub,
            chrom=chrom,
            length_bp=length_bp,
            plus_color=plus_color,
            minus_color=minus_color,
            y_limit=y_limit,
            y_ticks=y_ticks,
            y_label=y_label,
            x_pad_mb=x_pad_mb,
        )
        if landmarks is not None:
            _draw_chromosome_landmarks(
                ax,
                chrom=chrom,
                length_bp=length_bp,
                y_limit=y_limit,
                landmarks=landmarks,
                telomere_color=telomere_color,
                rdna_color=rdna_color,
            )
        axes.append(ax)

    _add_legend(
        fig,
        axes,
        fig_w=fig_w,
        plus_color=plus_color,
        minus_color=minus_color,
        telomere_color=telomere_color,
        rdna_color=rdna_color,
        has_landmarks=has_landmarks,
    )
    return fig, axes


def render_genomewide_distribution_figure(
    df: pd.DataFrame,
    chrom_lengths: Mapping[str, int],
    output_stem: Path,
    *,
    bin_size_bp: int = 10_000,
    landmarks: ChromosomeLandmarks | None = None,
) -> None:
    """Build and save the proportional-width genome-wide distribution figure (PDF + PNG)."""
    fig, _axes = build_genomewide_distribution_figure(
        df, chrom_lengths, bin_size_bp=bin_size_bp, landmarks=landmarks
    )
    save_dual(output_stem)
    plt.close(fig)
