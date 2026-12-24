#!/usr/bin/env python3

"""
Figure S1 — Workflow schematic, orientation definitions, and library QC
========================================================================

An externally drawn workflow schematic, a vector definition of PB[ura4+]
insertion orientation across genomic contexts, three density scatter panels
from the 1a_pcr_qc stage, and four histograms of insertions per gene:

  A  the DIT-HAP workflow schematic, supplied as a vector PDF and overlaid on
     a reserved panel box (same mechanism as Figure 1's panel A);
  B  PB[ura4+] insertion orientation definitions across intergenic regions
     (reference-genome + / - strand) and coding genes (+ and - strand genes,
     relative-to-transcription Sense / Antisense);
  C  PBL versus PBR reads of one library (the two primers agree);
  D  technical replicate — one sample processed in two upstream projects;
  E  biological replicate — two samples within one project;
  F  how many retained in-gene insertions each DIT-HAP gene carries;
  G  the same DIT-HAP counts split by deletion-library essentiality:
     non-essential genes above the zero line, essential genes below;
  H  the same split for the LD_haploid library (Traditional Tn-Seq);
  I  the same split for the Spore2YES6_1328 library, stacked under H so the
     two libraries' distributions read as one vertical comparison.

The 1a_pcr_qc stage first drew the replicate panels (now C-E) inside its 2x2 QC
figure. This script re-renders them on a publication canvas: it imports no stage
module from ``workflow/src`` and carries its own copy of the density colouring,
log axes and n/r/P annotation, so retuning Figure S1 cannot change another
stage's output. Panels F-I are new here: they read each gene's
``total_insertions`` straight from that library's upstream insertion-density
report, which counts the in-gene insertion sites in the same filtered (and,
where biological replicates exist, FR-imputed) table the density analysis uses.
G-I split those counts by the 1c annotation reference's
``deletion_essentiality`` (E = essential, V = non-essential; Not_determined
genes appear in F but in neither half). Genes with no in-gene insertion are
absent from the report, so the distributions cover only the genes that carry at
least one. Each count panel marks every series' median with a dashed guide in
that series' colour and the median value.

The page is an A4 manuscript page (210 x 297 mm). ``cns.multipanel`` sizes only
the canvas width and lets the rows decide the height, so the flow below draws a
content-sized canvas, pypdf overlays the schematic into panel A, and the assembly
mounts the result 40 pt in from the A4 page's top-left corner, leaving the rest
of the page blank. Within the content, A is the full-width schematic row; B is
the full-width orientation-definition row; C-E fill the replicate row; F-H the
count row (all genes, then the DIT-HAP and Traditional Tn-Seq essentiality
splits), and I sits directly below H so those two libraries can be compared
up-down.
Each panel's box is its axes size plus the y-axis and title decoration
multipanel measures at render time, so a longer ylabel pushes its own panel
right instead of overlapping the previous one, and the titled count panels
keep their axes aligned; the panel letters are placed by multipanel at the left
edge of each panel's column.

Input
-----
- resources/figures/figureS1a.pdf            single-page schematic (panel A)
- results/1a_pcr_qc/_work/pbl_pbr.parquet   Columns: PBL, PBR
- results/1a_pcr_qc/_work/tech.parquet      Columns: Reads_1, Reads_2
- results/1a_pcr_qc/_work/bio.parquet       Columns: Reads_1, Reads_2
- projects/HD_DIT_HAP/reports/insertion_density_analysis/insertion_density_analysis.tsv
  Columns: Systematic ID, total_insertions (panels E, F)
- projects/LD_haploid/reports/insertion_density_analysis/insertion_density_analysis.tsv
  Columns: Systematic ID, total_insertions (panel G)
- projects/Spore2YES6_1328/reports/insertion_density_analysis/insertion_density_analysis.tsv
  Columns: Systematic ID, total_insertions (panel H)
- results/1c_annotation/<pombase>/<sgd>/gene_annotation_reference.<type>.parquet
  Column: deletion_essentiality (panels F-H), indexed by systematic gene id

Output
------
- results/7a_figures/figure_s1.pdf               content + schematic mounted on an A4 page
- results/7a_figures/figure_s1.review.png       360 dpi review raster
- results/7a_figures/_work/figure_s1_canvas.pdf canvas before the schematic overlay (debug)

Usage
-----
    python workflow/scripts/figures/figure_s1.py \\
        --schematic resources/figures/figureS1a.pdf \\
        --pbl-pbr results/1a_pcr_qc/_work/pbl_pbr.parquet \\
        --tech results/1a_pcr_qc/_work/tech.parquet \\
        --bio results/1a_pcr_qc/_work/bio.parquet \\
        --density <HD_DIT_HAP density report.tsv> \\
        --density-traditional <LD_haploid density report.tsv> \\
        --density-spore <Spore2YES6_1328 density report.tsv> \\
        --annotation-reference <annotation reference parquet> \\
        --output-pdf results/7a_figures/figure_s1.pdf \\
        --output-review results/7a_figures/figure_s1.review.png \\
        --canvas results/7a_figures/_work/figure_s1_canvas.pdf

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-12-21
Version:  1.4.0
"""

# =============================================================================
# 1. IMPORTS (Standard Library -> Third-Party)
# =============================================================================
import argparse
from dataclasses import dataclass
from pathlib import Path
import subprocess
import sys

import cnsplots as cns
from loguru import logger
from matplotlib.axes import Axes
from matplotlib.collections import PathCollection
from matplotlib.colors import Normalize, to_rgb
from matplotlib.figure import Figure
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullLocator
import numpy as np
import pandas as pd
from pypdf import PdfReader, PdfWriter, Transformation
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import gaussian_kde, pearsonr

# Local imports: the shared house style lives in workflow/src
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))
import figures

# =============================================================================
# 2. CONSTANTS (house style, layout, draw vocabulary)
# =============================================================================
# --- House style values this figure draws with (the style itself: workflow/src/figures.py)
HOUSE_PALETTE = "Cell"
HOUSE_FIGURE_DPI = 360
FURNITURE_COLOR = cns.GRAY  # guides and annotations, never data

# --- Canvas and panel geometry, in points -----------------------------------
# The manuscript page is A4 (210 x 297 mm). multipanel sizes the figure by
# width only, so the content canvas is A4 wide minus the page margins and the
# assembly mounts it PAGE_MARGIN_PT in from the page's top-left corner; the
# rest of the page stays blank.
MM_PER_INCH = 25.4
A4_WIDTH_PT = 210.0 / MM_PER_INCH * 72.0  # 595.28
A4_HEIGHT_PT = 297.0 / MM_PER_INCH * 72.0  # 841.89
PAGE_MARGIN_PT = 40.0  # white border at the left, top and right
# The content width is the page width minus the left and right margins, so the
# right margin comes for free and the figure cannot run off the page.
CANVAS_WIDTH_PT = A4_WIDTH_PT - 2 * PAGE_MARGIN_PT  # 515.28
# multipanel reserves each panel's letter column on the left, so a
# page-spanning axis gives that column back: 6 pt is the rendered width of a
# bold 8 pt "A". The schematic is wider than this area, so panel A fits it to
# the width at its own aspect ratio instead of overflowing the page.
PANEL_LABEL_COLUMN_PT = 6.0
SCHEMATIC_MAX_WIDTH_PT = CANVAS_WIDTH_PT - PANEL_LABEL_COLUMN_PT  # 509.28
# Three square panels across the page. 120 pt sits above the house 100 pt
# legible floor; the flow adds each panel's measured y-axis decoration and its
# right margin, so the three footprints total ~477 pt of the A4 page width.
PANEL_SIZE_PT = 120.0
BELOW_DECORATION_PT = 24.0  # x ticks + xlabel
# Orientation definition row B spans the full content width below A; replicate
# panels C-E share the next row; count panels F-H share the fourth row at the
# house SQUARE footprint (100 pt is the panel contract's baseline).
ROW_GAP_PT = 8.0
ORIENTATION_PANEL_HEIGHT_PT = 118.0
COUNT_PANEL_SIZE_PT = 100.0

# --- Panel B orientation schematic (Cell palette, isotropic points) ---------
ORIENT_SENSE_COLOR = cns.get_hexcolors_from_apalette([2], HOUSE_PALETTE)[0]
ORIENT_ANTISENSE_COLOR = cns.get_hexcolors_from_apalette([6], HOUSE_PALETTE)[0]
ORIENT_GENE_COLOR = cns.get_hexcolors_from_apalette([3], HOUSE_PALETTE)[0]
ORIENT_PLUS_COLOR = cns.get_hexcolors_from_apalette([1], HOUSE_PALETTE)[0]
ORIENT_MINUS_COLOR = cns.get_hexcolors_from_apalette([0], HOUSE_PALETTE)[0]
ORIENT_DNA_COLOR = "#4A4A4A"
ORIENT_ITR_COLOR = "#B8B8B8"
ORIENT_TEXT_COLOR = "#222222"
ORIENT_MUTED_COLOR = "#666666"
ORIENT_BORDER_COLOR = "#D4D4D4"
ORIENT_DIVIDER_COLOR = "#EAEAEA"
ORIENT_SUMMARY_BG = "#F3F4F6"

# --- Density scatter --------------------------------------------------------
# Point size and alpha are the dense-cloud exception from the house style:
# cnsplots' s=7 fills in once thousands of points overlap.
DENSITY_SCATTER_S = 1.5
DENSITY_SCATTER_ALPHA = 0.6
DENSITY_CBAR_BOUNDS = (0.82, 0.02, 0.035, 0.30)
DENSITY_CBAR_LABEL = "Density"

# KDE cost: gaussian_kde is O(n_eval x n_train), so above DENSITY_EXACT_MAX_N
# the KDE is fitted on a fixed-seed subsample, evaluated on a grid and
# interpolated back. 5000 points is ~2.5e7 kernel evaluations.
DENSITY_EXACT_MAX_N = 5000
DENSITY_KDE_SUBSAMPLE_N = 5000
DENSITY_GRID_SIZE = 128
DENSITY_SEED = 0  # fixed so repeat renders are identical

# --- Statistics annotation --------------------------------------------------
STATS_X = 0.05
STATS_Y = 0.95
P_UNDERFLOW_EXPONENT = -9  # below 1E-9 the text reports "P < 1E-9" instead of an exponent
P_UNDERFLOW = 10.0**P_UNDERFLOW_EXPONENT
P_UNDERFLOW_TEXT = rf"$P<1\mathrm{{E}}{{{P_UNDERFLOW_EXPONENT}}}$"
MINOR_TICK_LENGTH_RATIO = 0.57  # minor vs major tick length

# --- Count-panel vocabulary (panels E-H) ------------------------------------
# Counts come from each library's upstream insertion-density report, whose
# total_insertions column keeps the in-gene sites retained by the shared hard
# filter and the in-gene Distance_to_stop_codon cutoff. A gene absent from the
# report has no retained in-gene insertion and is therefore outside the
# distribution. Bins are COUNT_BIN_WIDTH insertions wide up to COUNT_TAIL_START,
# and everything above shares one bar, labelled so the last bar is not read as
# another bin-width.
DENSITY_GENE_COLUMN = "Systematic ID"
DENSITY_COUNT_COLUMN = "total_insertions"
DENSITY_COLUMNS = (DENSITY_GENE_COLUMN, DENSITY_COUNT_COLUMN)
COUNT_BIN_WIDTH = 2
COUNT_TAIL_START = 50  # the last linear bin edge
COUNT_TAIL_LABEL = f"≥{COUNT_TAIL_START}"
COUNT_LINEAR_EDGES = list(range(0, COUNT_TAIL_START, COUNT_BIN_WIDTH))
COUNT_BIN_EDGES = [*COUNT_LINEAR_EDGES, COUNT_TAIL_START, np.inf]
# Each bar spans its bin's actual count range on the x axis (bar 0 covers 0-2,
# bar 1 covers 2-4, ...); the tail bar is drawn as one bin width past 50.
COUNT_BIN_LEFT_EDGES = COUNT_BIN_EDGES[:-1]
COUNT_BIN_LABELS = [str(edge) for edge in COUNT_LINEAR_EDGES] + [COUNT_TAIL_LABEL]
COUNT_LABEL_EVERY = 5  # 26 bin edges do not fit under a 100 pt axes
COUNT_X_LABEL = "Insertions per gene"
COUNT_Y_LABEL = "Number of genes"
COUNT_BAR_WIDTH_RATIO = 0.9  # each bar fills this fraction of its bin range
COUNT_HEADROOM = 1.25  # tallest bar sits at 1 / COUNT_HEADROOM of the axes
COUNT_ZERO_LINE_WIDTH_PT = 0.5
COUNT_LEGEND_HANDLE_LENGTH = 1.0  # narrower swatch, so the key fits a 100 pt panel
COUNT_LEGEND_LABEL_SPACING = 0.3

# Median guide: a dashed line at each series' median, spanning that series' own
# half of the panel, in a darker shade of the bar colour so it stays visible
# over the bars it crosses. The value sits at the line's far end.
MEDIAN_LINE_WIDTH_PT = 0.75
MEDIAN_LINE_DARKEN_FACTOR = 0.6
MEDIAN_TEXT_PAD_PT = 1.5

# Essentiality groups. The two halves of F-H are the deletion library's called
# genes only; Not_determined genes stay in E's all-gene histogram and in neither
# half, so E is not the strict sum of F's two halves.
ESSENTIALITY_COLUMN = "deletion_essentiality"
NON_ESSENTIAL_LABEL = "Non-essential"
ESSENTIAL_LABEL = "Essential"
ESSENTIALITY_GROUP_LABELS = {"V": NON_ESSENTIAL_LABEL, "E": ESSENTIAL_LABEL}
ESSENTIALITY_GROUPS = tuple(ESSENTIALITY_GROUP_LABELS)

# The essentiality split carries figure 1's class colours — viable teal (slot 1)
# and inviable red (slot 0), panel E's inviable/viable pair — so essential
# (deletion inviable) and non-essential (deletion viable) read the same colour
# across figures. All genes takes figure 1 panel B's DIT-HAP colour (Cell
# slot 3), so the DIT-HAP library reads the same in both figures.
ALL_GENES_LABEL = "All genes"
ALL_GENE_BAR_COLOR = cns.get_hexcolors_from_apalette([3], HOUSE_PALETTE)[0]
GROUP_COLORS = {
    NON_ESSENTIAL_LABEL: cns.get_hexcolors_from_apalette([1], HOUSE_PALETTE)[0],
    ESSENTIAL_LABEL: cns.get_hexcolors_from_apalette([0], HOUSE_PALETTE)[0],
}
DIT_HAP_LABEL = "DIT-HAP"
TRADITIONAL_TNSEQ_LABEL = "Traditional Tn-Seq"
SPORE_LABEL = "Spore-to-YES6 1328"


# --- Panel vocabulary -------------------------------------------------------
@dataclass(kw_only=True, frozen=True)
class ScatterSpec:
    """One panel: which columns to compare and how to label the axes."""

    x: str
    y: str
    xlabel: str
    ylabel: str


PANEL_SPECS = (
    ScatterSpec(x="PBL", y="PBR", xlabel="PBL Reads", ylabel="PBR Reads"),
    ScatterSpec(
        x="Reads_1",
        y="Reads_2",
        xlabel="Reads of Technical Replicate 1",
        ylabel="Reads of Technical Replicate 2",
    ),
    ScatterSpec(
        x="Reads_1",
        y="Reads_2",
        xlabel="Reads of Biological Replicate 1",
        ylabel="Reads of Biological Replicate 2",
    ),
)
PANEL_LETTERS = ("C", "D", "E")


@dataclass(kw_only=True, frozen=True)
class CountSeries:
    """One bar series in a count panel: column, colour, legend label and sign."""

    column: str
    label: str
    color: str
    sign: int


ALL_GENE_SERIES = (
    CountSeries(column=ALL_GENES_LABEL, label=ALL_GENES_LABEL, color=ALL_GENE_BAR_COLOR, sign=1),
)
GROUP_SERIES = (
    CountSeries(
        column=NON_ESSENTIAL_LABEL,
        label=NON_ESSENTIAL_LABEL,
        color=GROUP_COLORS[NON_ESSENTIAL_LABEL],
        sign=1,
    ),
    CountSeries(
        column=ESSENTIAL_LABEL,
        label=ESSENTIAL_LABEL,
        color=GROUP_COLORS[ESSENTIAL_LABEL],
        sign=-1,
    ),
)


@dataclass(kw_only=True, frozen=True)
class CountPanel:
    """One count panel: its letter, title, binned counts, medians, series and stack anchor."""

    letter: str
    title: str
    frame: pd.DataFrame
    medians: dict[str, float]  # series column -> median per-gene count
    series: tuple[CountSeries, ...]
    below: str | None = None


# =============================================================================
# 3. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class FigureS1Config:
    """Resolved input/output paths for Figure S1."""

    schematic: Path
    pbl_pbr: Path
    tech: Path
    bio: Path
    density: Path
    density_traditional: Path
    density_spore: Path
    annotation_reference: Path
    output_pdf: Path
    output_review: Path
    canvas_pdf: Path

    def validate(self) -> None:
        """Raise if a required input is missing, then create the output dirs."""
        inputs = [
            self.schematic,
            self.pbl_pbr,
            self.tech,
            self.bio,
            self.density,
            self.density_traditional,
            self.density_spore,
            self.annotation_reference,
        ]
        for path in inputs:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        for output in [self.output_pdf, self.output_review, self.canvas_pdf]:
            output.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 4. DATA PREPARATION (pure; schemas are validated at the I/O boundary)
# =============================================================================
def build_scatter_frame(table: pd.DataFrame, spec: ScatterSpec) -> pd.DataFrame:
    """Keep the pairs both axes can draw: strictly positive read counts."""
    is_positive = (table[spec.x] > 0) & (table[spec.y] > 0)
    return table.loc[is_positive, [spec.x, spec.y]]


def build_insertion_counts(density: pd.DataFrame) -> pd.Series:
    """Take each gene's retained in-gene insertion count from the density report."""
    return density.set_index(DENSITY_GENE_COLUMN)[DENSITY_COUNT_COLUMN]


def build_count_histogram(counts: pd.Series) -> pd.DataFrame:
    """Bin one library's per-gene counts; the long tail shares one labelled bar."""
    binned = pd.cut(counts, bins=COUNT_BIN_EDGES, right=False, labels=COUNT_BIN_LABELS)
    return (
        binned.value_counts(sort=False).rename_axis("bin_label").reset_index(name=ALL_GENES_LABEL)
    )


def build_group_histogram(counts: pd.Series, essentiality: pd.Series) -> pd.DataFrame:
    """Cross-tabulate one library's count bins with the two called essentiality groups."""
    groups = essentiality.reindex(counts.index)
    is_called = groups.isin(ESSENTIALITY_GROUPS)
    binned = pd.cut(counts[is_called], bins=COUNT_BIN_EDGES, right=False, labels=COUNT_BIN_LABELS)
    table = pd.crosstab(binned, groups[is_called])
    table = table.reindex(COUNT_BIN_LABELS, fill_value=0)
    return table.rename(columns=ESSENTIALITY_GROUP_LABELS)


def build_group_medians(counts: pd.Series, essentiality: pd.Series) -> dict[str, float]:
    """Median per-gene count of each called group, over the same genes the histogram bins."""
    groups = essentiality.reindex(counts.index)
    return {
        ESSENTIALITY_GROUP_LABELS[group]: float(counts[groups == group].median())
        for group in ESSENTIALITY_GROUPS
    }


# =============================================================================
# 5. RENDERING
# =============================================================================
def draw_figure(
    frames: tuple[pd.DataFrame, ...],
    count_panels: tuple[CountPanel, ...],
    schematic_size_pt: tuple[float, float],
) -> tuple[cns.multipanel, Axes]:
    """Draw the schematic box, orientation diagram, replicate and count panels, and letters.

    Panel A is a blank container the assembly overlays the schematic onto.
    Panel B is the full-width vector orientation-definition schematic.
    Replicate panels C-E fill the third row, count panels F-H the fourth, with I
    stacked under H. Returns the multipanel itself, not just its figure:
    cnsplots keeps the measured-layout draw callback as a weak reference, so the
    caller must hold the object until the file is written or the panels stay
    unmeasured.
    """
    mp = cns.multipanel(max_width=CANVAS_WIDTH_PT, unit="pt")

    schematic_width_pt, schematic_height_pt = schematic_size_pt
    schematic_ax = mp.panel(
        "A",
        width=schematic_width_pt,
        height=schematic_height_pt,
        margin_bottom=ROW_GAP_PT,
    )
    blank_panel_axes(schematic_ax)

    mp.newline()  # orientation definition spans full content width under A
    orientation_ax = mp.panel(
        "B",
        width=SCHEMATIC_MAX_WIDTH_PT,
        height=ORIENTATION_PANEL_HEIGHT_PT,
        margin_bottom=ROW_GAP_PT,
    )
    render_orientation_panel(orientation_ax)

    mp.newline()  # starts the replicate row at the page's left edge, under B
    panels = zip(PANEL_LETTERS, PANEL_SPECS, frames, strict=True)
    for letter, spec, frame in panels:
        ax = mp.panel(
            letter, width=PANEL_SIZE_PT, height=PANEL_SIZE_PT, margin_bottom=BELOW_DECORATION_PT
        )
        render_replicate_panel(ax, frame, spec)

    mp.newline()  # starts the count-panel row at the page's left edge, under C
    for panel in count_panels:  # F-H flow left to right; I hangs below H on its own
        draw_count_panel(mp, panel)
    return mp, schematic_ax


def _draw_rounded_card(
    ax: Axes,
    x: float,
    y: float,
    width: float,
    height: float,
    *,
    facecolor: str = "white",
    edgecolor: str = ORIENT_BORDER_COLOR,
    linewidth: float = 0.65,
    rounding: float = 5.0,
    zorder: int = 1,
) -> None:
    """Draw a flat rounded card in isotropic point coordinates."""
    card = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle=f"round,pad=0,rounding_size={rounding}",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=linewidth,
        zorder=zorder,
    )
    ax.add_patch(card)


def _draw_flat_arrow(
    ax: Axes,
    x0: float,
    x1: float,
    y_center: float,
    height: float,
    *,
    direction: int,
    head_len: float,
    color: str,
    zorder: int = 2,
) -> None:
    """Draw a flat horizontal block arrow pointing right (+1) or left (-1)."""
    half_h = height / 2.0
    if direction > 0:
        pts = [
            (x0, y_center - half_h),
            (x1 - head_len, y_center - half_h),
            (x1, y_center),
            (x1 - head_len, y_center + half_h),
            (x0, y_center + half_h),
        ]
    else:
        pts = [
            (x1, y_center - half_h),
            (x0 + head_len, y_center - half_h),
            (x0, y_center),
            (x0 + head_len, y_center + half_h),
            (x1, y_center + half_h),
        ]
    ax.add_patch(Polygon(pts, closed=True, facecolor=color, edgecolor="none", zorder=zorder))


def _draw_cassette(
    ax: Axes,
    x_center: float,
    y_center: float,
    width: float,
    height: float,
    *,
    direction: int,
    color: str,
    itr_width: float,
    fontsize: float,
) -> None:
    """Draw a PB[ura4+] cassette with symmetric grey ITR caps and ura4+ arrow."""
    half_w = width / 2.0
    half_h = height / 2.0
    left = x_center - half_w
    right = x_center + half_w

    for cap_x in (left, right - itr_width):
        ax.add_patch(
            Rectangle(
                (cap_x, y_center - half_h),
                itr_width,
                height,
                facecolor=ORIENT_ITR_COLOR,
                edgecolor="white",
                linewidth=0.35,
                zorder=4,
            )
        )

    body_x0 = left + itr_width
    body_x1 = right - itr_width
    head_len = (body_x1 - body_x0) * 0.24
    _draw_flat_arrow(
        ax,
        body_x0,
        body_x1,
        y_center,
        height,
        direction=direction,
        head_len=head_len,
        color=color,
        zorder=5,
    )
    text_shift = -head_len * 0.24 * direction
    ax.text(
        x_center + text_shift,
        y_center,
        r"$\it{ura4}^+$",
        ha="center",
        va="center",
        color="white",
        fontsize=fontsize,
        fontweight="bold",
        zorder=6,
    )


def _draw_intergenic_orientation_card(ax: Axes) -> None:
    """Draw Panel B left card: reference-genome strand orientation in intergenic DNA."""
    _draw_rounded_card(ax, 0.5, 0.5, 230.0, 117.0)
    ax.text(
        10.0,
        110.0,
        "1. Intergenic region (Genomic strand)",
        fontsize=6.5,
        fontweight="bold",
        color=ORIENT_TEXT_COLOR,
        va="center",
    )
    ax.text(
        10.0,
        102.0,
        "No host gene → defined by reference genome (5'→3')",
        fontsize=5.0,
        color=ORIENT_MUTED_COLOR,
        va="center",
    )
    ax.plot([10.0, 221.0], [97.0, 97.0], color=ORIENT_DIVIDER_COLOR, linewidth=0.6)

    ax.text(
        10.0,
        90.0,
        "Reference dsDNA duplex",
        fontsize=5.0,
        fontweight="bold",
        color=ORIENT_MUTED_COLOR,
        va="center",
    )
    ax.text(16.0, 82.0, "5'", fontsize=5.0, fontweight="bold", ha="right", va="center")
    ax.annotate(
        "",
        xy=(126.0, 82.0),
        xytext=(18.0, 82.0),
        arrowprops={
            "arrowstyle": "-|>",
            "color": ORIENT_DNA_COLOR,
            "lw": 1.1,
            "mutation_scale": 6,
        },
    )
    ax.text(128.0, 82.0, "3'", fontsize=5.0, fontweight="bold", ha="left", va="center")
    ax.text(138.0, 82.0, "Plus (+) / Watson", fontsize=5.0, color=ORIENT_TEXT_COLOR, va="center")

    ax.text(16.0, 73.0, "3'", fontsize=5.0, fontweight="bold", ha="right", va="center")
    ax.annotate(
        "",
        xy=(18.0, 73.0),
        xytext=(126.0, 73.0),
        arrowprops={
            "arrowstyle": "-|>",
            "color": ORIENT_DNA_COLOR,
            "lw": 1.1,
            "mutation_scale": 6,
        },
    )
    ax.text(128.0, 73.0, "5'", fontsize=5.0, fontweight="bold", ha="left", va="center")
    ax.text(
        138.0,
        73.0,
        "Minus (\u2212) / Crick",
        fontsize=5.0,
        color=ORIENT_TEXT_COLOR,
        va="center",
    )
    ax.plot([72.0, 72.0], [69.5, 85.5], color=ORIENT_MUTED_COLOR, linestyle="--", linewidth=0.6)
    ax.text(72.0, 66.0, "TTAA", fontsize=4.6, ha="center", va="center", color=ORIENT_MUTED_COLOR)

    cases = (
        (51.0, 1, ORIENT_PLUS_COLOR, "Plus (+) strand", r"$\it{ura4}^+$ 5'→3' on + strand"),
        (
            28.0,
            -1,
            ORIENT_MINUS_COLOR,
            "Minus (\u2212) strand",
            r"$\it{ura4}^+$ 5'→3' on " + "\u2212 strand",
        ),
    )
    for y_case, direction, color, title, subtitle in cases:
        ax.plot([18.0, 126.0], [y_case, y_case], color=ORIENT_DNA_COLOR, linewidth=1.2, zorder=2)
        _draw_cassette(
            ax,
            72.0,
            y_case,
            64.0,
            10.5,
            direction=direction,
            color=color,
            itr_width=6.5,
            fontsize=5.0,
        )
        ax.text(
            135.0, y_case + 2.8, title, fontsize=5.6, fontweight="bold", color=color, va="center"
        )
        ax.text(135.0, y_case - 3.6, subtitle, fontsize=4.7, color=ORIENT_MUTED_COLOR, va="center")

    _draw_rounded_card(
        ax, 9.0, 4.5, 212.0, 10.5, facecolor=ORIENT_SUMMARY_BG, edgecolor="none", rounding=2.5
    )
    ax.text(
        115.0,
        9.75,
        "Symmetric ITR caps shown; tracks genomic + / \u2212 strand only.",
        fontsize=4.6,
        ha="center",
        va="center",
        color=ORIENT_MUTED_COLOR,
    )


def _draw_gene_orientation_row(
    ax: Axes,
    y_gene: float,
    *,
    gene_direction: int,
    row_title: str,
    sense_sublabel: str,
    antisense_sublabel: str,
) -> None:
    """Draw one coding gene (+ or -) with Sense (gold) and Antisense (purple) insertions."""
    ax.text(
        250.0,
        y_gene + 16.8,
        row_title,
        fontsize=5.2,
        fontweight="bold",
        color=ORIENT_GENE_COLOR,
        va="center",
    )
    left_end = "5'" if gene_direction > 0 else "3'"
    right_end = "3'" if gene_direction > 0 else "5'"
    ax.text(257.0, y_gene, left_end, fontsize=5.2, fontweight="bold", ha="right", va="center")
    _draw_flat_arrow(
        ax,
        260.0,
        490.0,
        y_gene,
        height=6.2,
        direction=gene_direction,
        head_len=10.0,
        color=ORIENT_GENE_COLOR,
        zorder=2,
    )
    ax.text(493.0, y_gene, right_end, fontsize=5.2, fontweight="bold", ha="left", va="center")

    x_sense = 322.0
    _draw_cassette(
        ax,
        x_sense,
        y_gene,
        58.0,
        9.8,
        direction=gene_direction,
        color=ORIENT_SENSE_COLOR,
        itr_width=6.0,
        fontsize=4.8,
    )
    ax.plot(
        [x_sense, x_sense],
        [y_gene + 4.9, y_gene + 10.4],
        color=ORIENT_SENSE_COLOR,
        linewidth=1.1,
        zorder=6,
    )
    ax.scatter([x_sense], [y_gene + 10.4], s=15.0, color=ORIENT_SENSE_COLOR, linewidths=0, zorder=7)
    ax.text(
        x_sense,
        y_gene - 9.2,
        "Sense",
        fontsize=5.3,
        fontweight="bold",
        color=ORIENT_SENSE_COLOR,
        ha="center",
        va="center",
    )
    ax.text(
        x_sense,
        y_gene - 14.5,
        sense_sublabel,
        fontsize=4.5,
        color=ORIENT_MUTED_COLOR,
        ha="center",
        va="center",
    )

    x_anti = 428.0
    _draw_cassette(
        ax,
        x_anti,
        y_gene,
        58.0,
        9.8,
        direction=-gene_direction,
        color=ORIENT_ANTISENSE_COLOR,
        itr_width=6.0,
        fontsize=4.8,
    )
    ax.plot(
        [x_anti, x_anti],
        [y_gene - 4.9, y_gene - 10.4],
        color=ORIENT_ANTISENSE_COLOR,
        linewidth=1.1,
        zorder=6,
    )
    ax.scatter(
        [x_anti], [y_gene - 10.4], s=15.0, color=ORIENT_ANTISENSE_COLOR, linewidths=0, zorder=7
    )
    ax.text(
        x_anti,
        y_gene + 14.5,
        "Antisense",
        fontsize=5.3,
        fontweight="bold",
        color=ORIENT_ANTISENSE_COLOR,
        ha="center",
        va="center",
    )
    ax.text(
        x_anti,
        y_gene + 9.2,
        antisense_sublabel,
        fontsize=4.5,
        color=ORIENT_MUTED_COLOR,
        ha="center",
        va="center",
    )


def _draw_coding_orientation_card(ax: Axes) -> None:
    """Draw Panel B right card: gene-relative Sense / Antisense on both strands."""
    _draw_rounded_card(ax, 240.5, 0.5, 268.3, 117.0)
    ax.text(
        250.0,
        110.0,
        "2. Coding gene (Gene-relative orientation)",
        fontsize=6.5,
        fontweight="bold",
        color=ORIENT_TEXT_COLOR,
        va="center",
    )
    ax.text(
        250.0,
        102.0,
        "Defined relative to host gene transcription (5'→3')",
        fontsize=5.0,
        color=ORIENT_MUTED_COLOR,
        va="center",
    )
    ax.plot([250.0, 499.0], [97.0, 97.0], color=ORIENT_DIVIDER_COLOR, linewidth=0.6)

    _draw_gene_orientation_row(
        ax,
        74.5,
        gene_direction=1,
        row_title="Gene on + strand (5'→3')",
        sense_sublabel="(+ insertion in + gene)",
        antisense_sublabel="(\u2212 insertion in + gene)",
    )
    ax.plot([250.0, 499.0], [56.5, 56.5], color=ORIENT_DIVIDER_COLOR, linewidth=0.6, linestyle=":")
    _draw_gene_orientation_row(
        ax,
        36.0,
        gene_direction=-1,
        row_title=r"Gene on " + "\u2212 strand (e.g., " + r"$\it{cdc7}$: 3'←5')",
        sense_sublabel="(\u2212 insertion in \u2212 gene)",
        antisense_sublabel="(+ insertion in \u2212 gene)",
    )

    _draw_rounded_card(
        ax, 250.0, 4.5, 249.0, 10.5, facecolor=ORIENT_SUMMARY_BG, edgecolor="none", rounding=2.5
    )
    ax.scatter([262.0], [9.75], s=14.0, color=ORIENT_SENSE_COLOR, linewidths=0, zorder=5)
    ax.text(
        268.0,
        9.75,
        "Insertion == Gene strand → Sense",
        fontsize=4.7,
        color=ORIENT_TEXT_COLOR,
        va="center",
    )
    ax.scatter([378.0], [9.75], s=14.0, color=ORIENT_ANTISENSE_COLOR, linewidths=0, zorder=5)
    ax.text(
        384.0,
        9.75,
        "Insertion ≠ Gene strand → Antisense",
        fontsize=4.7,
        color=ORIENT_TEXT_COLOR,
        va="center",
    )


def render_orientation_panel(ax: Axes) -> None:
    """Draw Panel B: two-context PB[ura4+] orientation definition in true points."""
    ax.set_xlim(0.0, SCHEMATIC_MAX_WIDTH_PT)
    ax.set_ylim(0.0, ORIENTATION_PANEL_HEIGHT_PT)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_axis_off()
    _draw_intergenic_orientation_card(ax)
    _draw_coding_orientation_card(ax)


def blank_panel_axes(ax: Axes) -> None:
    """Blank a container panel whose content is a later vector overlay.

    The empty y tick set is what matters: multipanel measures y-axis decoration
    even on an axis-off axes, and the placeholder ticks would widen the panel's
    left reserve until its box ran off the right edge of the page.
    """
    ax.set_yticks([])
    ax.set_axis_off()


def draw_count_panel(mp: cns.multipanel, panel: CountPanel) -> None:
    """Add one count panel to the flow (or below its anchor) and draw its bars."""
    ax = mp.panel(
        panel.letter,
        width=COUNT_PANEL_SIZE_PT,
        height=COUNT_PANEL_SIZE_PT,
        margin_top=ROW_GAP_PT,
        margin_bottom=BELOW_DECORATION_PT,
        below=panel.below,
    )
    render_count_panel(ax, panel)


def render_replicate_panel(ax: Axes, frame: pd.DataFrame, spec: ScatterSpec) -> None:
    """Draw one log-log density scatter with its identity guide and n/r/P block."""
    x = frame[spec.x].to_numpy()
    y = frame[spec.y].to_numpy()
    log_x = np.log10(x)
    log_y = np.log10(y)

    draw_density_scatter(ax, x, y, point_density(log_x, log_y))
    draw_identity_line(ax, x, y)
    annotate_fit_stats(ax, log_x, log_y)

    ax.set_xlabel(spec.xlabel)
    ax.set_ylabel(spec.ylabel)
    apply_log_scale(ax)


def render_count_panel(ax: Axes, panel: CountPanel) -> None:
    """Draw one count histogram; a negative series mirrors its group below zero."""
    bin_edges = np.asarray(COUNT_BIN_LEFT_EDGES, dtype=float)
    bar_positions = bin_edges + COUNT_BIN_WIDTH / 2
    bar_width = COUNT_BIN_WIDTH * COUNT_BAR_WIDTH_RATIO
    for spec in panel.series:
        heights = spec.sign * panel.frame[spec.column].to_numpy()
        ax.bar(
            bar_positions,
            heights,
            width=bar_width,
            color=spec.color,
            edgecolor="none",
            label=spec.label,
        )

    positive = max(panel.frame[spec.column].max() for spec in panel.series if spec.sign > 0)
    negative = max(
        (panel.frame[spec.column].max() for spec in panel.series if spec.sign < 0), default=0
    )
    ax.set_ylim(-negative * COUNT_HEADROOM, positive * COUNT_HEADROOM)

    if negative:
        ax.axhline(0, color=FURNITURE_COLOR, linewidth=COUNT_ZERO_LINE_WIDTH_PT)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _pos: f"{abs(value):g}"))

    for spec in panel.series:
        draw_median_guide(ax, panel.medians[spec.column], spec)

    tick_indices = list(range(0, len(panel.frame), COUNT_LABEL_EVERY))
    tick_positions = bin_edges[tick_indices]
    ax.set_xticks(tick_positions, [COUNT_BIN_LABELS[index] for index in tick_indices])
    ax.set_xlim(bin_edges[0], bin_edges[-1] + COUNT_BIN_WIDTH)
    ax.set_xlabel(COUNT_X_LABEL)
    ax.set_ylabel(COUNT_Y_LABEL)
    ax.set_title(panel.title)
    ax.legend(
        loc="upper right",
        frameon=False,
        borderpad=0,
        borderaxespad=0,
        labelspacing=COUNT_LEGEND_LABEL_SPACING,
        handlelength=COUNT_LEGEND_HANDLE_LENGTH,
    )


def median_position(median: float) -> float:
    """Count-space x of a median: bins are right-open and the tail starts at 50."""
    return min(median, COUNT_TAIL_START)


def draw_median_guide(ax: Axes, median: float, spec: CountSeries) -> None:
    """Dashed median line over the series' half, its value at the line's end."""
    color = tuple(channel * MEDIAN_LINE_DARKEN_FACTOR for channel in to_rgb(spec.color))
    x = median_position(median)
    is_upper = spec.sign > 0
    bottom, top = ax.get_ylim()
    anchor = top if is_upper else bottom
    vertical_alignment = "top" if is_upper else "bottom"
    offset = -MEDIAN_TEXT_PAD_PT if is_upper else MEDIAN_TEXT_PAD_PT

    ax.vlines(
        x,
        min(0, anchor),
        max(0, anchor),
        color=color,
        linestyle="--",
        linewidth=MEDIAN_LINE_WIDTH_PT,
    )
    ax.annotate(
        f"{median:g}",
        xy=(x, anchor),
        xytext=(MEDIAN_TEXT_PAD_PT, offset),
        textcoords="offset points",
        ha="left",
        va=vertical_alignment,
        color=color,
    )


def draw_density_scatter(ax: Axes, x: np.ndarray, y: np.ndarray, density: np.ndarray) -> None:
    """Colour the points by 2D density and inset the low/high colorbar."""
    # Ascending, so the crowded points draw last and are not buried under the
    # sparse ones.
    order = np.argsort(density)
    ranked = density[order]
    span = np.ptp(ranked)
    colour = (ranked - ranked.min()) / span

    # [0, 1]-normalized so the colorbar's ticks sit at the bar ends; density is
    # renormalised per panel, so only the ordering carries meaning.
    mappable = ax.scatter(
        x[order],
        y[order],
        c=colour,
        norm=Normalize(vmin=0, vmax=1),
        s=DENSITY_SCATTER_S,
        alpha=DENSITY_SCATTER_ALPHA,
        linewidths=0,
        rasterized=True,
    )
    add_density_colorbar(ax, mappable)


def add_density_colorbar(ax: Axes, mappable: PathCollection) -> None:
    """Inset a thin vertical colorbar labelled low/high inside the panel's bottom-right corner."""
    cax = ax.inset_axes(DENSITY_CBAR_BOUNDS)
    colorbar = ax.figure.colorbar(mappable, cax=cax, ticks=[0, 1])
    # Keep the low/high labels but drop the tick marks beside them.
    colorbar.ax.tick_params(length=0)

    labels = colorbar.ax.set_yticklabels(["low", "high"])
    # End ticks anchor their label on the tick centre, pushing half the text
    # past the bar; aligning each label inwards keeps both inside the panel.
    labels[0].set_verticalalignment("bottom")
    labels[-1].set_verticalalignment("top")
    # Above the bar, not beside it: the bar is far narrower than the word.
    colorbar.ax.set_title(DENSITY_CBAR_LABEL)


def draw_identity_line(ax: Axes, x: np.ndarray, y: np.ndarray) -> None:
    """Draw the dashed x = y guide across the data range."""
    low = min(x.min(), y.min())
    high = max(x.max(), y.max())
    ax.plot([low, high], [low, high], color=FURNITURE_COLOR, linestyle="--")


def annotate_fit_stats(ax: Axes, log_x: np.ndarray, log_y: np.ndarray) -> None:
    """Write n, Pearson r and its P value in the panel's top-left corner."""
    r, p = pearsonr(log_x, log_y)
    p_text = P_UNDERFLOW_TEXT if p < P_UNDERFLOW else _p_value_text(p)
    text = f"$n={log_x.size}$\n$r={r:.2f}$\n{p_text}"
    ax.text(STATS_X, STATS_Y, text, transform=ax.transAxes, ha="left", va="top")


def _p_value_text(p: float) -> str:
    """Format P as mantissa E exponent, e.g. 3.80E-29."""
    exponent = int(np.floor(np.log10(p)))
    mantissa = p / 10**exponent
    return rf"$P={mantissa:.2f}\mathrm{{E}}{{{exponent:+03d}}}$"


def apply_log_scale(ax: Axes) -> None:
    """Log-scale both axes, with minor ticks shorter than major ones."""
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.tick_params(
        which="minor",
        length=plt.rcParams["xtick.major.size"] * MINOR_TICK_LENGTH_RATIO,
    )

    # On these panels matplotlib places minor ticks on one log axis but not the
    # other (measured here: 0 on x, 80 on y). Uneven minors read as a bug, so
    # drop both. The locators answer without a canvas draw.
    x_minors = len(ax.xaxis.get_minor_locator()())
    y_minors = len(ax.yaxis.get_minor_locator()())
    if (x_minors > 0) != (y_minors > 0):
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_locator(NullLocator())


def point_density(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Estimate one 2D density value per point, in the space of the arrays given."""
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        raise ValueError("Cannot estimate point density: x or y has zero range")

    if len(x) <= DENSITY_EXACT_MAX_N:
        values = np.vstack([x, y])
        return gaussian_kde(values)(values)
    return _grid_density(x, y)


def _grid_density(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Fit a subsampled KDE, evaluate it on a grid, interpolate it back to every point."""
    rng = np.random.default_rng(DENSITY_SEED)
    picked = rng.choice(len(x), size=min(len(x), DENSITY_KDE_SUBSAMPLE_N), replace=False)
    kernel = gaussian_kde(np.vstack([x[picked], y[picked]]))

    x_edges = np.linspace(x.min(), x.max(), DENSITY_GRID_SIZE)
    y_edges = np.linspace(y.min(), y.max(), DENSITY_GRID_SIZE)
    x_mesh, y_mesh = np.meshgrid(x_edges, y_edges, indexing="ij")
    grid = kernel(np.vstack([x_mesh.ravel(), y_mesh.ravel()])).reshape(
        DENSITY_GRID_SIZE, DENSITY_GRID_SIZE
    )

    # fill_value=None extrapolates: rounding puts the min/max points a hair
    # outside the grid they defined.
    interpolate = RegularGridInterpolator(
        (x_edges, y_edges), grid, method="linear", bounds_error=False, fill_value=None
    )
    return interpolate(np.column_stack([x, y]))


# =============================================================================
# 6. ASSEMBLY (vector overlay and review raster)
# =============================================================================
def page_size_pt(pdf: Path) -> tuple[float, float]:
    """Return the first page's (width, height) in points."""
    page = PdfReader(str(pdf)).pages[0]
    return float(page.mediabox.width), float(page.mediabox.height)


def fit_schematic_size(width_pt: float, height_pt: float) -> tuple[float, float]:
    """Fit a schematic page into the content width at its own aspect ratio."""
    scale = min(1.0, SCHEMATIC_MAX_WIDTH_PT / width_pt)
    return width_pt * scale, height_pt * scale


def axes_box_pt(ax: Axes, figure: Figure) -> tuple[float, float, float, float]:
    """Return an axes box as (x, y, width, height) in points from the page's bottom-left."""
    width_in, height_in = figure.get_size_inches()
    width_pt, height_pt = width_in * 72, height_in * 72
    box = ax.get_position()
    return box.x0 * width_pt, box.y0 * height_pt, box.width * width_pt, box.height * height_pt


def assemble_page(
    canvas_pdf: Path,
    schematic_pdf: Path,
    output_pdf: Path,
    box_pt: tuple[float, float, float, float],
) -> None:
    """Overlay the schematic on the canvas, then mount the content atop an A4 page."""
    # The box is in PDF points already: bbox_inches=None keeps the page equal to
    # the figure, so the figure fractions flip straight into the page's origin.
    x_pt, y_pt, box_width_pt, box_height_pt = box_pt
    # The canvas page must belong to a writer before its content can grow: pypdf
    # 7 refuses content replacements on reader-owned pages.
    writer = PdfWriter(clone_from=str(canvas_pdf))
    canvas_page = writer.pages[0]
    schematic_page = PdfReader(str(schematic_pdf)).pages[0]

    source_width = float(schematic_page.mediabox.width)
    source_height = float(schematic_page.mediabox.height)
    scale = min(box_width_pt / source_width, box_height_pt / source_height)

    x_pt += (box_width_pt - source_width * scale) / 2
    y_pt += (box_height_pt - source_height * scale) / 2

    canvas_page.merge_transformed_page(
        schematic_page, Transformation().scale(scale).translate(x_pt, y_pt)
    )

    # A4 page: the canvas keeps its designed size, inset from the page's
    # top-left corner; the rest of the page stays blank.
    content_height_pt = float(canvas_page.mediabox.height)
    bottom_pt = A4_HEIGHT_PT - PAGE_MARGIN_PT - content_height_pt
    page = writer.add_blank_page(width=A4_WIDTH_PT, height=A4_HEIGHT_PT)
    page.merge_transformed_page(canvas_page, Transformation().translate(PAGE_MARGIN_PT, bottom_pt))
    writer.remove_page(0)  # the content now lives on the A4 page
    writer.write(str(output_pdf))


def rasterize_review(pdf: Path, review_png: Path) -> None:
    """Rasterize the assembled PDF at the house review resolution."""
    subprocess.run(
        [
            "pdftocairo",
            "-png",
            "-r",
            str(HOUSE_FIGURE_DPI),
            "-singlefile",
            str(pdf),
            str(review_png.with_suffix("")),
        ],
        check=True,
    )


# =============================================================================
# 7. IMPERATIVE SHELL (boundary validation, orchestration, CLI)
# =============================================================================
def read_panel_tables(config: FigureS1Config) -> tuple[pd.DataFrame, ...]:
    """Read the three parquet tables and fail once if a required column is missing."""
    paths = (config.pbl_pbr, config.tech, config.bio)
    tables = []

    for path, spec in zip(paths, PANEL_SPECS, strict=True):
        table = pd.read_parquet(path)
        missing_columns = {spec.x, spec.y} - set(table.columns)
        if missing_columns:
            raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
        tables.append(table)

    return tuple(tables)


def read_tsv_columns(path: Path, required: tuple[str, ...]) -> pd.DataFrame:
    """Read only the required TSV columns and fail once if any is missing."""
    table = pd.read_csv(path, sep="\t", usecols=lambda column: column in required)
    missing_columns = set(required) - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table


def read_essentiality(path: Path) -> pd.Series:
    """Read the deletion-library essentiality column, indexed by systematic gene id."""
    table = pd.read_parquet(path)
    missing_columns = {ESSENTIALITY_COLUMN} - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table[ESSENTIALITY_COLUMN]


def run(config: FigureS1Config) -> tuple[float, float]:
    """Build Figure S1 end to end and return the page's (width, height) in points."""
    config.validate()
    figures.apply_final_figure_style()

    schematic_size = fit_schematic_size(*page_size_pt(config.schematic))

    tables = read_panel_tables(config)
    frames = tuple(
        build_scatter_frame(table, spec) for table, spec in zip(tables, PANEL_SPECS, strict=True)
    )
    density = read_tsv_columns(config.density, DENSITY_COLUMNS)
    traditional_density = read_tsv_columns(config.density_traditional, DENSITY_COLUMNS)
    spore_density = read_tsv_columns(config.density_spore, DENSITY_COLUMNS)
    gene_counts = build_insertion_counts(density)
    traditional_counts = build_insertion_counts(traditional_density)
    spore_counts = build_insertion_counts(spore_density)
    essentiality = read_essentiality(config.annotation_reference)

    count_panels = (
        CountPanel(
            letter="F",
            title=DIT_HAP_LABEL,
            frame=build_count_histogram(gene_counts),
            medians={ALL_GENES_LABEL: float(gene_counts.median())},
            series=ALL_GENE_SERIES,
        ),
        CountPanel(
            letter="G",
            title=DIT_HAP_LABEL,
            frame=build_group_histogram(gene_counts, essentiality),
            medians=build_group_medians(gene_counts, essentiality),
            series=GROUP_SERIES,
        ),
        CountPanel(
            letter="H",
            title=TRADITIONAL_TNSEQ_LABEL,
            frame=build_group_histogram(traditional_counts, essentiality),
            medians=build_group_medians(traditional_counts, essentiality),
            series=GROUP_SERIES,
        ),
        CountPanel(
            letter="I",
            title=SPORE_LABEL,
            frame=build_group_histogram(spore_counts, essentiality),
            medians=build_group_medians(spore_counts, essentiality),
            series=GROUP_SERIES,
            below="H",
        ),
    )

    mp, schematic_ax = draw_figure(frames, count_panels, schematic_size)
    assert mp.fig is not None
    # cnsplots sets savefig.bbox to "tight"; pass bbox_inches=None so the page
    # keeps the multipanel canvas instead of cropping to the drawn artists. The
    # save draws the figure, which is also what settles multipanel's measured
    # layout before the box is read back.
    cns.savefig(config.canvas_pdf, fig=mp.fig, bbox_inches=None)
    assemble_page(
        config.canvas_pdf,
        config.schematic,
        config.output_pdf,
        axes_box_pt(schematic_ax, mp.fig),
    )
    rasterize_review(config.output_pdf, config.output_review)

    logger.success(
        f"Wrote {config.output_pdf} (A4 {A4_WIDTH_PT:.2f} x {A4_HEIGHT_PT:.2f} pt) "
        f"and {config.output_review}"
    )
    return A4_WIDTH_PT, A4_HEIGHT_PT


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Build the composite Figure S1")
    parser.add_argument(
        "--schematic", type=Path, required=True, help="Panel A workflow schematic PDF"
    )
    parser.add_argument("--pbl-pbr", type=Path, required=True, help="PBL vs PBR parquet")
    parser.add_argument("--tech", type=Path, required=True, help="Technical replicate parquet")
    parser.add_argument("--bio", type=Path, required=True, help="Biological replicate parquet")
    parser.add_argument(
        "--density", type=Path, required=True, help="HD_DIT_HAP insertion-density report TSV"
    )
    parser.add_argument(
        "--density-traditional",
        type=Path,
        required=True,
        help="LD_haploid (Traditional Tn-Seq) insertion-density report TSV",
    )
    parser.add_argument(
        "--density-spore",
        type=Path,
        required=True,
        help="Spore2YES6_1328 insertion-density report TSV",
    )
    parser.add_argument(
        "--annotation-reference",
        type=Path,
        required=True,
        help="1c annotation reference parquet with deletion_essentiality",
    )
    parser.add_argument("--output-pdf", type=Path, required=True, help="Final figure PDF")
    parser.add_argument("--output-review", type=Path, required=True, help="Review PNG")
    parser.add_argument("--canvas", type=Path, required=True, help="Canvas PDF before the A4 mount")
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable verbose (DEBUG) logging"
    )
    return parser.parse_args()


def setup_logger(verbose: bool) -> None:
    """Configure the loguru sink at INFO or DEBUG."""
    logger.remove()
    logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def main() -> int:
    """Build the config, render the figure, and report the outcome."""
    args = parse_args()
    setup_logger(args.verbose)
    config = FigureS1Config(
        schematic=args.schematic,
        pbl_pbr=args.pbl_pbr,
        tech=args.tech,
        bio=args.bio,
        density=args.density,
        density_traditional=args.density_traditional,
        density_spore=args.density_spore,
        annotation_reference=args.annotation_reference,
        output_pdf=args.output_pdf,
        output_review=args.output_review,
        canvas_pdf=args.canvas,
    )
    try:
        run(config)
    except Exception as e:
        logger.exception(f"Error: {e}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
