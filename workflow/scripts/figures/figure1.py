#!/usr/bin/env python3

"""
Figure 1 — DIT-HAP concept, coverage, spike-in, LFC trajectories, FACS, aggregation
===================================================================================

Assembles the first main-text figure from six panels:

  A  the DIT-HAP workflow schematic, drawn outside the pipeline and supplied as
     a one-page vector PDF;
  B  LFC gene coverage of Traditional Tn-Seq versus DIT-HAP, by FYPO viability
     class;
  C  spike-in dilution linearity;
  D  how one gene's insertion-level measurements become its gene-level LFC:
     a worked essential gene (cdc7), with every TTAA site's sense and antisense
     insertions (relative to host gene transcription) as fixed-length stems
     above and below the CDS/intron model on the real ORF coordinate, a compact
     mini PB[ura4+] orientation legend beside the gene model, an insertion-LFC
     and a normalised-weight heatmap below it (insertions left to right,
     generations top to bottom), the weighted-aggregation formula between, and
     every insertion trajectory plus the aggregated gene-level curve on the
     right;
  E  gene-level LFC through the 12.5-generation time course, one trajectory
     per gene, coloured by the two FYPO viability classes B highlights;
  F  FACS-validated genes: each gene's FACS depletion curves (two independent
     strains) against its DIT-HAP gene-level LFC, one small axes per gene.

Every drawing decision for this figure lives in this file. The script imports
no stage module from ``workflow/src`` and calls no upstream renderer, so
changing Figure 1 cannot change another stage's output.

Panel A is vector for a reason: matplotlib cannot embed PDF or SVG as vector
content (``imshow`` always rasterizes), so the canvas is drawn with A's region
left blank and ``pypdf`` then copies the schematic page into that region at
scale 1.0 (the panel box is the schematic's own page box) and merges the two
pages. The review PNG is rasterized from the merged PDF, not from the canvas,
so it shows the same picture the PDF does.

The page is an A4 manuscript page (210 x 297 mm). ``cns.multipanel`` sizes only
the canvas width and lets the panels decide the height, so the flow below draws
a content-sized canvas and the assembly mounts it 40 pt in from the A4 page's
top-left corner, leaving the rest of the page blank. A takes the schematic
page's actual size at the left of the first row. Row 2 holds B coverage (70 pt
wide) and D aggregation (353 x 120 pt) to its right; row 3 holds C spike-in, E
trajectories to its right, and F FACS (220 x 100 pt, 2 x 2) after E. Both rows
fit the A4 content width. Each panel's box is its axes size plus whatever
y-axis decoration multipanel measures at render time, so a wide ylabel pushes
only its own panel right; the letters are placed by multipanel at the left edge
of each panel's column.

Input
-----
- results/2a_coverage/cross_dataset/lfc_coverage_comparison.tsv
  Columns: dataset, fypo_class, n_total, n_dr, n_lfc, pct_dr, pct_lfc.
- results/1a_pcr_qc/spike_in_stats.tsv
  Columns: Sample, Name, Relative_Dilution_Ratio, Relative_Read_Ratio.
- <HD_DIT_HAP release>/gene_level/LFC.tsv
  Columns: Systematic ID, Name, FYPOviability, YES0..YES4 (log2 fold change
  per generation; YES0 is the 0-generation baseline).
- resources/curated/FACS_depletion_curves_from_XH.xlsx
  Columns: Name, Strain_alias, Generations, LFC (one row per gene x strain x
  timepoint; FACS LFC is depletion-positive, the opposite sign to the release).
- <HD_DIT_HAP release>/insertion_level/LFC.tsv
  Columns: Chr, Coordinate, Strand, Target, YES0..YES4 (one row per insertion
  orientation; panel D joins these onto the weights).
- <HD_DIT_HAP release>/insertion_level/insertion_weights.tsv
  Columns: Chr, Coordinate, Strand, Target, Timepoint, Weight, Systematic ID
  (gene-timepoint-normalised weights, sum 1 within each group).
- resources/external/pombase/<version>/genome_region/coding_gene_primary_transcripts.bed
  Columns: #Chr, Start, End, Transcript, Length, Strand, Feature, Systematic ID,
  ... ParentalRegion_start, ParentalRegion_end (panel D draws the CDS/intron
  model and maps each insertion's genomic coordinate onto the ORF from these).
- resources/figures/figure1a.pdf
  One page; its page box is its content box.

Output
------
- results/7a_figures/figure1.pdf                merged vector figure
- results/7a_figures/figure1.review.png         360 dpi review raster
- results/7a_figures/_work/figure1_canvas.pdf   canvas before the overlay (debug)

Usage
-----
    python workflow/scripts/figures/figure1.py \\
        --lfc-comparison results/2a_coverage/cross_dataset/lfc_coverage_comparison.tsv \\
        --spikein results/1a_pcr_qc/spike_in_stats.tsv \\
        --gene-lfc <HD_DIT_HAP release>/gene_level/LFC.tsv \\
        --facs resources/curated/FACS_depletion_curves_from_XH.xlsx \\
        --insertion-lfc <HD_DIT_HAP release>/insertion_level/LFC.tsv \\
        --insertion-weights <HD_DIT_HAP release>/insertion_level/insertion_weights.tsv \\
        --gene-intervals \\
            resources/external/pombase/<ver>/genome_region/coding_gene_primary_transcripts.bed \\
        --schematic resources/figures/figure1a.pdf \\
        --output-pdf results/7a_figures/figure1.pdf \\
        --output-review results/7a_figures/figure1.review.png \\
        --canvas results/7a_figures/_work/figure1_canvas.pdf

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-11-07
Version:  1.2.0
"""

# =============================================================================
# 1. IMPORTS (Standard Library -> Third-Party)
# =============================================================================
import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from math import ceil, floor
from pathlib import Path
import subprocess
import sys
from typing import cast

import cnsplots as cns
from loguru import logger
from matplotlib.artist import Artist
from matplotlib.axes import Axes
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import Colormap, LinearSegmentedColormap, Normalize
from matplotlib.container import BarContainer
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle
import numpy as np
import pandas as pd
from pypdf import PdfReader, PdfWriter, Transformation

# Local imports: the shared house style lives in workflow/src
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))
import figures

# =============================================================================
# 2. CONSTANTS (house style, layout, data vocabulary)
# =============================================================================
# --- House style values this figure draws with (the style itself: workflow/src/figures.py)
HOUSE_PALETTE = "Cell"
HOUSE_FIGURE_DPI = 360
FURNITURE_COLOR = cns.GRAY

# Series colours are palette positions 2/3, the greyscale-separable pair the
# house style reserves for a two-series contrast; panel B's highlight band uses
# position 0, the accent. Resolved from the palette so a palette change
# re-colours the figure.
SERIES_COLORS = cns.get_hexcolors_from_apalette([2, 3], HOUSE_PALETTE)
ACCENT_COLOR = cns.get_hexcolors_from_apalette([0], HOUSE_PALETTE)[0]
FOCUS_BAND_ALPHA = 0.08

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
ROW_GAP_PT = 6.0  # between panel rows

# Panel A takes the schematic PDF's own page box, so the artwork is embedded at
# its actual size (scale 1.0) rather than blown up to the page width.
# multipanel reserves each panel's letter column on the left, so a
# page-spanning axis gives that column back: 6 pt is the rendered width of a
# bold 8 pt "A".
PANEL_LABEL_COLUMN_PT = 6.0
# multipanel's pad_top is in display pixels (figure_dpi / 72 per point), so the
# letter band above A is the label's own height plus this clearance.
PANEL_LETTER_PAD_TOP_PX = round(2.8 * HOUSE_FIGURE_DPI / 72)

# C and E keep the 100 pt house SQUARE baseline; B is narrowed to 70 pt for the
# trial so the D column can sit beside it without running off the page.
ROW_PANEL_SIZE_PT = 100.0
COVERAGE_PANEL_WIDTH_PT = 70.0
# x ticks + xlabel; the legends sit above the row, and multipanel measures
# them as top decoration.
ROW_BELOW_DECORATION_PT = 26.0

# --- Panel B vocabulary -----------------------------------------------------
COVERAGE_CLASSES = ("inviable", "viable", "depends_on_conditions", "unknown", "total")
CLASS_LABELS = {
    "inviable": "Inviable",
    "viable": "Viable",
    "depends_on_conditions": "Depends on\nconditions",
    "unknown": "Unknown",
    "total": "Total",
}
COVERAGE_DATASETS = ("LD_haploid", "HD_DIT_HAP")
COVERAGE_LEGEND_TITLE = "Library"
DATASET_LABELS = {"LD_haploid": "Traditional Tn-Seq", "HD_DIT_HAP": "DIT-HAP"}

PERCENT_PER_UNIT = 100.0
AXIS_HEADROOM_PCT = 112
AXIS_TICK_VALUES = [0, 20, 40, 60, 80, 100]
COVERAGE_X_LABEL = "Covered genes (%)"
COVERAGE_Y_LABEL = "FYPO viability class"
FOCUS_CLASS_INDEX = 0  # Inviable is first in COVERAGE_CLASSES
BAR_COUNT_FONT_PT = 5  # fit-critical: the count must clear inside its bar
# A data hairline would vanish as a legend swatch, so the legend draws its own.
LEGEND_SWATCH_LINE_WIDTH_PT = 0.8
# Narrower than matplotlib's 2 em default: the horizontal legends are wide and
# sit over their own panel only.
LEGEND_COLUMN_SPACING_EM = 0.8

# --- Panel C vocabulary -----------------------------------------------------
SPIKEIN_REFERENCE_SAMPLE = "Spikein0"
SPIKEIN_SITE_PREFIX = "Spike-in Insertion "
SPIKEIN_SITE_LABEL_PREFIX = "#"
SPIKEIN_LEGEND_TITLE = "Spike-in"
SPIKEIN_POINT_SIZE = 25.0
SPIKEIN_X_LABEL = r"$\log_2$(relative dilution ratio)"
SPIKEIN_Y_LABEL = r"$\log_2$(relative read ratio)"

# --- Panel E vocabulary -----------------------------------------------------
# The release's five sampling points: the LFC columns in order, and the
# generations they stand for (upstream config's time_points).
GENERATION_COLUMNS = ("YES0", "YES1", "YES2", "YES3", "YES4")
GENERATIONS = (0.0, 2.352, 5.588, 9.104, 12.48)
# Display rounding only (the full-precision values are in the data and docs):
# three decimals collide under a 100 pt axes.
GENERATION_TICK_LABELS = ("0", "2.4", "5.6", "9.1", "12.5")
TRAJECTORY_CLASSES = ("inviable", "viable")
TRAJECTORY_LABELS = {"inviable": "Inviable", "viable": "Viable"}
# Inviable keeps panel B's accent, the colour B already uses for that class;
# viable takes palette slot 1, which no other series in this figure uses.
TRAJECTORY_COLORS = {
    "inviable": ACCENT_COLOR,
    "viable": cns.get_hexcolors_from_apalette([1], HOUSE_PALETTE)[0],
}
# Thousands of gene curves share one 100 pt axes, so each is a hairline and
# transparent: dense regions darken by overplotting, single genes stay legible.
TRAJECTORY_LINE_WIDTH_PT = 0.5
TRAJECTORY_LINE_ALPHA = 0.05
# Inviable draws over viable so the highlighted class keeps its accent where
# the two overlap (at the shared 0-generation baseline).
TRAJECTORY_ZORDER = {"inviable": 3, "viable": 2}
LFC_X_LABEL = "Generations"
LFC_Y_LABEL = r"Gene-level LFC ($\log_2$)"
# E's legend straddles its axes' top edge, so only its upper half counts as
# top decoration; E's pad_top gives the rest back to keep E on C's baseline.
LFC_LEGEND_HALF_HEIGHT_PT = 8.4

# --- Panel F vocabulary -----------------------------------------------------
DIT_HAP_SERIES = "DIT-HAP"
FACS_SERIES_PREFIX = "FACS "
# The workbook covers ten genes; panel F keeps only these four in a 2 x 2 grid
# (user decision on 2026-11-13). The tuple is the page order, row-major: leu1
# and cut8 on the top row, fal1 and rpl3601 below (user decision on 2026-12-01).
FACS_SHOWN_GENES = ("leu1", "cut8", "fal1", "rpl3601")
# The two FACS strains are independent isolates, not replicates, so both are
# drawn and each gets its own Cell-palette colour.
FACS_STRAIN_ORDER = ("Strain#1", "Strain#2")
FACS_STRAIN_COLORS = dict(
    zip(
        FACS_STRAIN_ORDER,
        cns.get_hexcolors_from_apalette([5, 6], HOUSE_PALETTE),
        strict=True,
    )
)
# FACS LFC is depletion-positive (the reference outgrows the mutant); the
# release reports depletion-negative values. Flipping FACS puts both curves on
# panel E's convention, so a depleted gene descends in both.
FACS_LFC_SIGN = -1.0
FACS_X_LABEL = "Generations"
FACS_Y_LABEL = r"LFC ($\log_2$)"
FACS_X_TICKS = (0.0, 4.0, 8.0, 12.0)
FACS_X_LIMITS = (-0.3, 12.8)
FACS_LINE_WIDTH_PT = 2.0  # user-specified, heavier than the 1.5 house default
# The two FACS strain curves are dashed (round dash ends); the DIT-HAP curve
# stays solid, so the pipeline reference is never confused with the measurements.
FACS_STRAIN_LINESTYLE = "--"
# A light alpha keeps the three curves from reading as opaque tubes where they
# overlap; the legend swatches stay fully opaque.
FACS_LINE_ALPHA = 0.8
FACS_Y_LABEL_CENTER_X_PT = 15.0  # centre of the rotated shared y label
FACS_X_LABEL_BOTTOM_PT = 3.0  # bottom of the shared x label

# --- Panel F geometry -------------------------------------------------------
# Four genes in a 2 x 2 grid. The bottom row's x axis must sit on panel E's
# axes bottom: with the row-top alignment F's container top is 110.15 pt above
# E's axes bottom, so the container is 110.15 + 22 (bottom band) = 132.15 pt
# tall and the two mini rows take (132.15 - 13 - 12.5 - 22) / 2 = 42.325 pt.
# The width stays 220 pt: 34 + 2*88 + 10 = 220.
FACS_GRID_COLUMNS = 2
FACS_CONTAINER_WIDTH_PT = 220.0
FACS_CONTAINER_HEIGHT_PT = 132.15
FACS_MINI_AXES_WIDTH_PT = 88.0
FACS_MINI_AXES_HEIGHT_PT = 42.325
FACS_COLUMN_GAP_PT = 10.0
FACS_ROW_GAP_PT = 12.5  # clears the lower row's 8 pt gene title
FACS_TITLE_BAND_PT = 13.0  # above the upper row's gene titles
FACS_BOTTOM_DECORATION_PT = 22.0  # x tick labels + the shared x label
FACS_LEFT_DECORATION_PT = 34.0  # y tick labels + the shared y label
# DIT-HAP takes the green of slot 4; the two FACS strains take slots 5 and 6
# (salmon, purple). No other panel uses those three slots.
DIT_HAP_COLOR = cns.get_hexcolors_from_apalette([4], HOUSE_PALETTE)[0]

# --- Panel D vocabulary -----------------------------------------------------
# The worked gene is fixed (not a per-run choice): cdc7 is the only inviable
# gene with >=10 measured TTAA sites spanning the ORF and >=3 terminal sites
# whose 12.5-generation LFC stays near zero.
AGGREGATION_GENE_ID = "SPBC21.06c"
# The lollipop no longer encodes weight: every insertion is a fixed-length stem,
# so the track only shows whether a site has a sense and/or antisense insertion
# relative to the host gene's transcription direction.
INSERTION_STEM_HEIGHT = 1.0
INSERTION_Y_MARGIN = 0.35
AGGREGATION_LFC_TICKS = (0, -2, -4, -6, -8)
AGGREGATION_LFC_LIMITS = (-8, 0)
AGGREGATION_X_LIMITS = (-0.3, 12.8)
AGGREGATE_AXIS_LABEL = r"Gene-level LFC ($\log_2$)"
TRANSITION_LABEL = "Weighted\naggregation"
AGGREGATION_LHS = r"$\mathrm{LFC}_{\mathrm{gene},t}=$"
AGGREGATION_RHS = r"$\frac{\sum_i w_i\cdot\mathrm{LFC}_{i,t}}{\sum_i w_i}$"
AGGREGATE_LEGEND_LABELS = ("Insertion-level LFC", "Gene-level LFC")
# The heatmaps run insertions (5' -> 3' left to right) against the five sampled
# generations (top to bottom). LFC uses the coral accent as a single-hue
# depletion ramp; the normalised weight uses the teal.
INSERTION_LFC_HEATMAP_LIMITS = (-8.0, 0.6)
INSERTION_WEIGHT_HEATMAP_MAX = 0.14
LFC_HEATMAP_LABEL = r"$\log_2$ LFC"
WEIGHT_HEATMAP_LABEL = "Weight"
INSERTION_X_AXIS_LABEL = "Insertions (5'→3')"
GENERATION_Y_AXIS_LABEL = "Generations"
MODEL_AXIS_LABEL = "Position along gene (bp)"
# Fit-critical: five generation rows over 28 pt; 4.5 pt keeps the labels clear.
HEATMAP_TICK_FONT_PT = 4.5
HEATMAP_SCALE_TITLE_FONT_PT = 5.0
HEATMAP_SCALE_TEXT_FONT_PT = 4.5
# The scale strip is right-aligned with the heatmap, its range centred beneath
# it; the heatmap's name sits at the band's top-left as a title.
HEATMAP_SCALE_STRIP_BOTTOM = 0.55
HEATMAP_SCALE_STRIP_TOP = 0.95
HEATMAP_SCALE_STRIP_WIDTH = 1.0 / 3.0
HEATMAP_SCALE_TITLE_Y = 0.70
HEATMAP_SCALE_TEXT_Y = 0.25
HEATMAP_X_LABEL_OFFSET_PT = 14.5
AGG_X_LABEL_FONT_PT = 8.0
GENE_MODEL_END_LABEL_PAD_PT = 1.0
# Gene-relative orientation takes two palette slots no other panel D element
# uses, so the stems never read as the LFC/weight ramps or the gene-model bar.
SENSE_INSERTION_COLOR = cns.get_hexcolors_from_apalette([2], HOUSE_PALETTE)[0]
ANTISENSE_INSERTION_COLOR = cns.get_hexcolors_from_apalette([6], HOUSE_PALETTE)[0]
ORIENT_BORDER_COLOR = "#D4D4D4"
ORIENT_DIVIDER_COLOR = "#EAEAEA"
ORIENT_ITR_COLOR = "#B8B8B8"
ORIENT_TEXT_COLOR = "#222222"
ORIENT_MUTED_COLOR = "#666666"
# The gene-level aggregate keeps the coral accent (cdc7 is inviable); the
# insertion cloud stays furniture grey, like D's population curves.
AGGREGATION_GENE_COLOR = ACCENT_COLOR
AGGREGATION_INSERTION_COLOR = FURNITURE_COLOR
WEIGHT_HEATMAP_COLOR = cns.get_hexcolors_from_apalette([1], HOUSE_PALETTE)[0]
# Single-hue depth ramps: coral darkens with depletion, teal with the
# gene-timepoint-normalised weight the aggregation formula consumes.
INSERTION_LFC_CMAP = LinearSegmentedColormap.from_list("insertion_lfc", [ACCENT_COLOR, "white"])
INSERTION_WEIGHT_CMAP = LinearSegmentedColormap.from_list(
    "insertion_weight", ["white", WEIGHT_HEATMAP_COLOR]
)
# The gene model is annotation furniture; the palette-3 blue keeps it legible.
GENE_MODEL_COLOR = cns.get_hexcolors_from_apalette([3], HOUSE_PALETTE)[0]
GENE_MODEL_BAR_HEIGHT = 0.5
GENE_MODEL_LINE_WIDTH_PT = 0.5
INSERTION_STEM_LINE_WIDTH_PT = 0.8
INSERTION_MARKER_SIZE_PT2 = 10.0
AGGREGATION_INSERTION_LINE_WIDTH_PT = 1.0
AGGREGATION_INSERTION_ALPHA = 0.3
AGGREGATION_GENE_LINE_WIDTH_PT = 3.0
# The aggregate keeps a blank band above y = 0 for its inside-top legend; the
# y ticks still run 0..-8. The band holds the two-row legend (16.7 pt) clear of
# the zero line.
AGGREGATE_HEADROOM = 1.5
AGGREGATE_Y_LIMITS = (AGGREGATION_LFC_LIMITS[0], AGGREGATION_LFC_LIMITS[1] + AGGREGATE_HEADROOM)
# A mis-joined insertion table would separate the drawn aggregate from the
# release's gene-level row; 1e-2 covers the release's three-decimal rounding
# (the real deviation is < 1e-3).
AGGREGATION_TOLERANCE = 1e-2

# --- Panel D geometry (353.33 x 120) ---------------------------------------
# The left block is 120 pt wide (25 pt decoration) after taking 20 pt of slack
# from the transition column; the right block is unchanged. Its top is the
# insertion map (fixed-height lollipop + gene model) with its bp axis; the rest
# stacks the LFC and weight heatmaps, each with a 10 pt depth-scale band above
# it.
AGG_HORIZONTAL_SCALE = 5.0 / 6.0
AGG_PANEL_HEIGHT_PT = 120.0
AGG_LEFT_DECORATION_PT = 30.0 * AGG_HORIZONTAL_SCALE  # 25; tick labels + labels
AGG_LEFT_AXES_WIDTH_PT = 120.0 * AGG_HORIZONTAL_SCALE + 20.0  # 120
AGG_LOLLIPOP_HEIGHT_PT = 22.0
AGG_GENE_X_DECORATION_PT = 18.0  # bp tick labels + "Position along gene (bp)"
AGG_HEATMAP_SCALE_BAND_PT = 10.0
AGG_HEATMAP_IMAGE_HEIGHT_PT = 24.0
AGG_HEATMAP_GAP_PT = 6.0
AGG_HEATMAP_BLOCK_HEIGHT_PT = AGG_HEATMAP_IMAGE_HEIGHT_PT + AGG_HEATMAP_SCALE_BAND_PT  # 34
AGG_WEIGHT_BLOCK_BOTTOM_PT = -10.0
AGG_WEIGHT_SCALE_BOTTOM_PT = AGG_WEIGHT_BLOCK_BOTTOM_PT + AGG_HEATMAP_IMAGE_HEIGHT_PT  # 14
AGG_LFC_BLOCK_BOTTOM_PT = (
    AGG_WEIGHT_BLOCK_BOTTOM_PT + AGG_HEATMAP_BLOCK_HEIGHT_PT + AGG_HEATMAP_GAP_PT
)  # 30
AGG_LFC_SCALE_BOTTOM_PT = AGG_LFC_BLOCK_BOTTOM_PT + AGG_HEATMAP_IMAGE_HEIGHT_PT  # 54
AGG_TRANSITION_X_PT = AGG_LEFT_DECORATION_PT + AGG_LEFT_AXES_WIDTH_PT
AGG_TRANSITION_WIDTH_PT = 100.0 * AGG_HORIZONTAL_SCALE  # 83.33
AGG_TRANSITION_HEIGHT_PT = AGG_PANEL_HEIGHT_PT
AGG_RIGHT_DECORATION_PT = 30.0 * AGG_HORIZONTAL_SCALE  # 25
AGG_RIGHT_X_PT = AGG_TRANSITION_X_PT + AGG_TRANSITION_WIDTH_PT + AGG_RIGHT_DECORATION_PT
AGG_RIGHT_AXES_WIDTH_PT = 120.0 * AGG_HORIZONTAL_SCALE  # 100
AGG_RIGHT_AXES_HEIGHT_PT = AGG_PANEL_HEIGHT_PT
AGG_PANEL_WIDTH_PT = (
    AGG_TRANSITION_X_PT
    + AGG_TRANSITION_WIDTH_PT
    + AGG_RIGHT_DECORATION_PT
    + AGG_RIGHT_AXES_WIDTH_PT
)
# The x tick labels and x titles sit below the 120 pt axes block, exactly like
# B/C/E's ROW_BELOW_DECORATION_PT.
AGG_BELOW_DECORATION_PT = 26.0
# The arrow/label/formula block is centred on the 120 pt panel so it lines up
# with the vertical middle of the left and right blocks.
AGG_ARROW_Y = 0.48  # fraction of the transition axes
AGG_LABEL_Y = 0.52
AGG_FORMULA_Y = 0.32  # vertical centre of the equation
AGGREGATION_LHS_FONT_PT = 7.0
AGGREGATION_RHS_FONT_PT = 10.0
AGGREGATION_FORMULA_GAP = 0.02  # fraction of the transition axes
AGG_ORIENT_LEGEND_PT = (153.0, 84.0, 74.0, 38.0)
# 80% of the initial 5.0 pt cassette (and 2.6 pt gene arrow) so the key stays airy.
ORIENT_CASSETTE_HEIGHT_PT = 4.0
ORIENT_GENE_BAR_HEIGHT_PT = 2.1
# One region per inset axes: (left, bottom, width, height) in container points.
AGG_SUB_AXES_PT = {
    "lollipop": (
        AGG_LEFT_DECORATION_PT,
        AGG_PANEL_HEIGHT_PT - AGG_LOLLIPOP_HEIGHT_PT,
        AGG_LEFT_AXES_WIDTH_PT,
        AGG_LOLLIPOP_HEIGHT_PT,
    ),
    "orientation_legend": AGG_ORIENT_LEGEND_PT,
    "lfc": (
        AGG_LEFT_DECORATION_PT,
        AGG_LFC_BLOCK_BOTTOM_PT,
        AGG_LEFT_AXES_WIDTH_PT,
        AGG_HEATMAP_IMAGE_HEIGHT_PT,
    ),
    "weight_map": (
        AGG_LEFT_DECORATION_PT,
        AGG_WEIGHT_BLOCK_BOTTOM_PT,
        AGG_LEFT_AXES_WIDTH_PT,
        AGG_HEATMAP_IMAGE_HEIGHT_PT,
    ),
    "lfc_scale": (
        AGG_LEFT_DECORATION_PT,
        AGG_LFC_SCALE_BOTTOM_PT,
        AGG_LEFT_AXES_WIDTH_PT,
        AGG_HEATMAP_SCALE_BAND_PT,
    ),
    "weight_scale": (
        AGG_LEFT_DECORATION_PT,
        AGG_WEIGHT_SCALE_BOTTOM_PT,
        AGG_LEFT_AXES_WIDTH_PT,
        AGG_HEATMAP_SCALE_BAND_PT,
    ),
    "transition": (
        AGG_TRANSITION_X_PT,
        0.0,
        AGG_TRANSITION_WIDTH_PT,
        AGG_TRANSITION_HEIGHT_PT,
    ),
    "aggregate": (
        AGG_RIGHT_X_PT,
        0.0,
        AGG_RIGHT_AXES_WIDTH_PT,
        AGG_RIGHT_AXES_HEIGHT_PT,
    ),
}

# --- Input contracts --------------------------------------------------------
COVERAGE_COLUMNS = ("dataset", "fypo_class", "n_lfc", "pct_lfc")
SPIKEIN_COLUMNS = ("Sample", "Name", "Relative_Dilution_Ratio", "Relative_Read_Ratio")
TRAJECTORY_COLUMNS = ("Systematic ID", "FYPOviability", *GENERATION_COLUMNS)
GENE_LFC_COLUMNS = ("Systematic ID", "Name", "FYPOviability", *GENERATION_COLUMNS)
FACS_COLUMNS = ("Name", "Strain_alias", "Generations", "LFC")
INSERTION_KEY_COLUMNS = ("Chr", "Coordinate", "Strand", "Target")
INSERTION_LFC_COLUMNS = (*INSERTION_KEY_COLUMNS, *GENERATION_COLUMNS)
INSERTION_WEIGHT_COLUMNS = (*INSERTION_KEY_COLUMNS, "Timepoint", "Weight", "Systematic ID")
GENE_INTERVAL_COLUMNS = (
    "Systematic ID",
    "Feature",
    "Start",
    "End",
    "Strand",
    "ParentalRegion_start",
    "ParentalRegion_end",
)
GENE_MODEL_FEATURES = ("CDS", "intron")


# =============================================================================
# 3. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class Figure1Config:
    """Resolved input/output paths for Figure 1."""

    lfc_comparison: Path
    spikein: Path
    gene_lfc: Path
    facs: Path
    insertion_lfc: Path
    insertion_weights: Path
    gene_intervals: Path
    schematic: Path
    output_pdf: Path
    output_review: Path
    canvas_pdf: Path

    def validate(self) -> None:
        """Raise if a required input is missing, then create the output dirs."""
        inputs = [
            self.lfc_comparison,
            self.spikein,
            self.gene_lfc,
            self.facs,
            self.insertion_lfc,
            self.insertion_weights,
            self.gene_intervals,
            self.schematic,
        ]
        for path in inputs:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        for output in [self.output_pdf, self.output_review, self.canvas_pdf]:
            output.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 4. DATA PREPARATION (pure; schemas are validated at the I/O boundary)
# =============================================================================
def build_coverage_frame(comparison: pd.DataFrame) -> pd.DataFrame:
    """Slice the two libraries into the long bar form, in display order."""
    missing_classes = set(COVERAGE_CLASSES) - set(comparison["fypo_class"])
    if missing_classes:
        raise ValueError(f"LFC comparison is missing FYPO classes: {sorted(missing_classes)}")

    is_selected = comparison["dataset"].isin(COVERAGE_DATASETS)
    frame = comparison.loc[is_selected, ["dataset", "fypo_class", "n_lfc", "pct_lfc"]].copy()
    frame["coverage_pct"] = frame["pct_lfc"] * PERCENT_PER_UNIT
    frame["class_label"] = frame["fypo_class"].map(CLASS_LABELS)
    frame["dataset_label"] = frame["dataset"].map(DATASET_LABELS)
    return frame


def build_spikein_frame(spikein: pd.DataFrame) -> pd.DataFrame:
    """Drop the zero-dilution reference and label each site as #1..#5."""
    is_measured = spikein["Sample"] != SPIKEIN_REFERENCE_SAMPLE
    frame = spikein.loc[is_measured].copy()
    frame["Name"] = frame["Name"].str.replace(SPIKEIN_SITE_PREFIX, SPIKEIN_SITE_LABEL_PREFIX)
    return frame.sort_values("Name", kind="stable")


def build_trajectory_frame(gene_lfc: pd.DataFrame) -> pd.DataFrame:
    """Reshape the wide per-generation LFC table into one row per gene and generation."""
    is_traced = gene_lfc["FYPOviability"].isin(TRAJECTORY_CLASSES)
    wide = gene_lfc.loc[is_traced, list(TRAJECTORY_COLUMNS)]
    long = wide.melt(
        id_vars=["Systematic ID", "FYPOviability"],
        var_name="generation_column",
        value_name="lfc",
    )
    long["generation"] = long["generation_column"].map(
        dict(zip(GENERATION_COLUMNS, GENERATIONS, strict=True))
    )
    return long


def build_facs_comparison_frame(facs: pd.DataFrame, gene_lfc: pd.DataFrame) -> pd.DataFrame:
    """Stack the FACS and DIT-HAP curves per gene on one sign convention."""
    is_shown = facs["Name"].isin(FACS_SHOWN_GENES)
    shown_facs = facs.loc[is_shown, list(FACS_COLUMNS)]
    genes = sorted(shown_facs["Name"].unique())
    missing_genes = set(genes) - set(gene_lfc["Name"])
    if missing_genes:
        raise ValueError(f"DIT-HAP LFC table is missing FACS genes: {sorted(missing_genes)}")

    facs_long = shown_facs.rename(columns={"Name": "gene", "Generations": "generation"})
    facs_long["series"] = FACS_SERIES_PREFIX + facs_long["Strain_alias"]
    facs_long["lfc"] = FACS_LFC_SIGN * facs_long["LFC"]

    is_facs_gene = gene_lfc["Name"].isin(genes)
    dit_hap = gene_lfc.loc[is_facs_gene, ["Name", *GENERATION_COLUMNS]]
    dit_hap_long = dit_hap.melt(id_vars="Name", var_name="generation_column", value_name="lfc")
    dit_hap_long["generation"] = dit_hap_long["generation_column"].map(
        dict(zip(GENERATION_COLUMNS, GENERATIONS, strict=True))
    )
    dit_hap_long = dit_hap_long.rename(columns={"Name": "gene"})
    dit_hap_long["series"] = DIT_HAP_SERIES

    columns = ["gene", "series", "generation", "lfc"]
    stacked = pd.concat([dit_hap_long[columns], facs_long[columns]], ignore_index=True)
    return stacked.sort_values(["gene", "series", "generation"], kind="stable")


def facs_gene_rows(frame: pd.DataFrame) -> int:
    """Return the number of grid rows the FACS gene set needs."""
    return ceil(frame["gene"].nunique() / FACS_GRID_COLUMNS)


def facs_panel_height_pt(n_rows: int) -> float:
    """Return panel F's container height for a grid of n_rows rows."""
    axes_height = n_rows * FACS_MINI_AXES_HEIGHT_PT
    gaps_height = (n_rows - 1) * FACS_ROW_GAP_PT
    return FACS_TITLE_BAND_PT + axes_height + gaps_height + FACS_BOTTOM_DECORATION_PT


@dataclass(kw_only=True, frozen=True)
class AggregationPanelData:
    """One gene's site- and orientation-level inputs plus its gene-level curve."""

    gene_name: str
    gene_strand: str
    span_bp: float
    site_lfc: pd.DataFrame  # index = bp from the start codon, columns YES0..YES4
    site_weight: pd.DataFrame  # same shape; normalised within each gene-timepoint
    insertion_lfc: pd.DataFrame  # rows = TTAA orientations in gene order, columns YES0..YES4
    insertion_weight: pd.DataFrame  # same shape; normalised within each gene-timepoint
    insertion_position: pd.Series  # bp from the start codon, aligned to the rows
    insertion_is_sense: pd.Series  # True when insertion strand matches gene_strand
    gene_curve: pd.Series  # index YES0..YES4, the release's gene-level LFC
    model: pd.DataFrame  # columns Feature/Start/End/lo/hi


def build_orientation_frame(
    insertion_lfc: pd.DataFrame,
    insertion_weights: pd.DataFrame,
) -> pd.DataFrame:
    """Join cdc7's per-orientation weights and LFCs into one long frame."""
    weights = insertion_weights.loc[insertion_weights["Systematic ID"] == AGGREGATION_GENE_ID]
    if weights.empty:
        raise ValueError(f"Weights table has no rows for {AGGREGATION_GENE_ID}")

    lfc_long = insertion_lfc.melt(
        id_vars=list(INSERTION_KEY_COLUMNS),
        value_vars=list(GENERATION_COLUMNS),
        var_name="Timepoint",
        value_name="lfc",
    )
    return weights.merge(lfc_long, on=[*INSERTION_KEY_COLUMNS, "Timepoint"], how="inner")


def collapse_site_frame(frame: pd.DataFrame) -> pd.DataFrame:
    """Collapse the two insertion orientations into one row per TTAA site-timepoint."""
    # The release treats an insertion's two TTAA orientations as independent
    # measurements (one row per orientation). They share one physical site, so
    # the right-hand aggregate draws one trajectory per coordinate: the site
    # weight is the summed normalised weight and its LFC the weight-weighted
    # mean. Summing the group preserves the gene-level aggregate exactly.
    frame = frame.assign(contribution=frame["Weight"] * frame["lfc"])
    site = frame.groupby(["Coordinate", "Timepoint"], as_index=False).agg(
        site_weight=("Weight", "sum"),
        contribution=("contribution", "sum"),
    )
    site["site_lfc"] = site["contribution"] / site["site_weight"]
    return site


def build_gene_model(
    gene_intervals: pd.DataFrame,
) -> tuple[pd.DataFrame, float, float, str]:
    """Return cdc7's CDS/intron segments in ORF coordinates plus the ORF bounds."""
    rows = gene_intervals.loc[gene_intervals["Systematic ID"] == AGGREGATION_GENE_ID]
    if rows.empty:
        raise ValueError(f"Gene interval table has no rows for {AGGREGATION_GENE_ID}")

    region_start = float(rows["ParentalRegion_start"].iloc[0])
    region_end = float(rows["ParentalRegion_end"].iloc[0])
    strand = cast(str, rows["Strand"].iloc[0])
    model = rows.loc[rows["Feature"].isin(GENE_MODEL_FEATURES), ["Feature", "Start", "End"]].copy()

    if strand == "+":
        model["lo"] = model["Start"] - region_start
        model["hi"] = model["End"] - region_start
    else:
        model["lo"] = region_end - model["End"]
        model["hi"] = region_end - model["Start"]
    return model.sort_values("lo", kind="stable"), region_start, region_end, strand


def position_along_gene(
    coordinates: pd.Series, region_start: float, region_end: float, strand: str
) -> pd.Series:
    """Convert genomic coordinates to bp from the start codon, 5' end first."""
    values = coordinates.to_numpy()
    offsets = np.where(strand == "+", values - region_start, region_end - values)
    return pd.Series(offsets, index=coordinates.index, dtype=float)


def build_aggregation_data(
    gene_lfc: pd.DataFrame,
    insertion_lfc: pd.DataFrame,
    insertion_weights: pd.DataFrame,
    gene_intervals: pd.DataFrame,
) -> AggregationPanelData:
    """Assemble cdc7's site- and orientation-level inputs plus its gene-level curve."""
    gene_row = gene_lfc.loc[gene_lfc["Systematic ID"] == AGGREGATION_GENE_ID]
    if len(gene_row) != 1:
        raise ValueError(
            f"Gene-level table must hold exactly one {AGGREGATION_GENE_ID} row, "
            f"found {len(gene_row)}"
        )
    record = gene_row.iloc[0]

    frame = build_orientation_frame(insertion_lfc, insertion_weights)
    site = collapse_site_frame(frame)
    model, region_start, region_end, strand = build_gene_model(gene_intervals)
    timepoints = list(GENERATION_COLUMNS)

    site_lfc = site.pivot_table(
        index="Coordinate", columns="Timepoint", values="site_lfc", aggfunc="first"
    )[timepoints]
    site_weight = site.pivot_table(
        index="Coordinate", columns="Timepoint", values="site_weight", aggfunc="first"
    )[timepoints]

    coordinates = pd.Series(site_lfc.index, index=site_lfc.index)
    positions = position_along_gene(coordinates, region_start, region_end, strand)
    order = positions.sort_values(kind="stable").index
    positions = positions.loc[order].to_numpy()

    site_lfc = site_lfc.loc[order]
    site_lfc.index = positions
    site_weight = site_weight.loc[order]
    site_weight.index = positions

    gene_curve = record.loc[timepoints].astype(float)
    deviation = float(((site_lfc * site_weight).sum() - gene_curve).abs().max())
    if deviation > AGGREGATION_TOLERANCE:
        raise ValueError(
            f"{AGGREGATION_GENE_ID}: the weighted site LFCs deviate from the release "
            f"gene-level row by {deviation:.4f}"
        )

    insertion_lfc = frame.pivot_table(
        index=["Coordinate", "Strand"], columns="Timepoint", values="lfc", aggfunc="first"
    )[timepoints]
    insertion_weight = frame.pivot_table(
        index=["Coordinate", "Strand"], columns="Timepoint", values="Weight", aggfunc="first"
    )[timepoints]

    orientation_index = insertion_lfc.index.to_frame(index=False)
    insertion_positions = position_along_gene(
        orientation_index["Coordinate"], region_start, region_end, strand
    )
    is_sense = orientation_index["Strand"] == strand
    sense_rank = np.where(is_sense, 0, 1)
    insertion_order = np.lexsort((sense_rank, insertion_positions.to_numpy()))
    insertion_lfc = insertion_lfc.iloc[insertion_order]
    insertion_weight = insertion_weight.iloc[insertion_order]
    insertion_positions = insertion_positions.iloc[insertion_order]
    insertion_positions.index = insertion_lfc.index
    insertion_is_sense = pd.Series(
        is_sense.to_numpy()[insertion_order], index=insertion_lfc.index, dtype=bool
    )

    logger.info(
        f"Panel D: {len(site_lfc)} TTAA sites, {len(insertion_lfc)} insertion orientations, "
        f"aggregate deviation {deviation:.2e}"
    )

    return AggregationPanelData(
        gene_name=cast(str, record["Name"]),
        gene_strand=strand,
        span_bp=region_end - region_start,
        site_lfc=site_lfc,
        site_weight=site_weight,
        insertion_lfc=insertion_lfc,
        insertion_weight=insertion_weight,
        insertion_position=insertion_positions,
        insertion_is_sense=insertion_is_sense,
        gene_curve=gene_curve,
        model=model,
    )


# =============================================================================
# 5. RENDERING
# =============================================================================
def draw_figure(
    coverage: pd.DataFrame,
    spikein: pd.DataFrame,
    trajectory: pd.DataFrame,
    facs_comparison: pd.DataFrame,
    aggregation: AggregationPanelData,
    schematic_size_pt: tuple[float, float],
) -> tuple[cns.multipanel, Axes]:
    """Draw the page: A's box, then the B/D row and the C/E/F row.

    Row 2: B coverage (70 pt wide) and D weighted aggregation (353 x 120 pt) to
    its right. Row 3: C spike-in, E trajectories to its right, then F FACS
    (220 x 100 pt, 2 x 2). Both rows fit the A4 content width.

    Returns the multipanel itself, not just its figure: cnsplots keeps the
    measured-layout draw callback as a weak reference, so the caller must hold
    the object until the page is written or the panels stay unmeasured.
    """
    mp = cns.multipanel(max_width=CANVAS_WIDTH_PT, unit="pt")

    schematic_width_pt, schematic_height_pt = schematic_size_pt
    schematic_ax = mp.panel(
        "A",
        width=schematic_width_pt,
        height=schematic_height_pt,
        pad_top=PANEL_LETTER_PAD_TOP_PX,
        margin_bottom=ROW_GAP_PT,
    )
    blank_panel_axes(schematic_ax)

    mp.newline()  # row 2 opens at the page's left edge, under A
    coverage_ax = mp.panel(
        "B",
        width=COVERAGE_PANEL_WIDTH_PT,
        height=ROW_PANEL_SIZE_PT,
        margin_bottom=ROW_BELOW_DECORATION_PT,
    )
    render_coverage_panel(coverage_ax, coverage)
    aggregation_ax = mp.panel(
        "D",
        width=AGG_PANEL_WIDTH_PT,
        height=AGG_PANEL_HEIGHT_PT,
        margin_bottom=AGG_BELOW_DECORATION_PT,  # x ticks + x titles below the axes block
    )
    blank_panel_axes(aggregation_ax)
    render_aggregation_panel(aggregation_ax, aggregation)

    mp.newline()  # row 3: C | E | F
    spikein_ax = mp.panel(
        "C",
        width=ROW_PANEL_SIZE_PT,
        height=ROW_PANEL_SIZE_PT,
        margin_bottom=ROW_BELOW_DECORATION_PT,
    )
    render_spikein_panel(spikein_ax, spikein)
    lfc_ax = mp.panel(
        "E",
        width=ROW_PANEL_SIZE_PT,
        height=ROW_PANEL_SIZE_PT,
        margin_bottom=ROW_BELOW_DECORATION_PT,
        pad_top=round(LFC_LEGEND_HALF_HEIGHT_PT * HOUSE_FIGURE_DPI / 72),
    )
    render_lfc_trajectory_panel(lfc_ax, trajectory)

    facs_ax = mp.panel(
        "F",
        width=FACS_CONTAINER_WIDTH_PT,
        height=facs_panel_height_pt(facs_gene_rows(facs_comparison)),
        margin_bottom=0,
    )
    blank_panel_axes(facs_ax)
    render_facs_panel(facs_ax, facs_comparison)
    return mp, schematic_ax


def blank_panel_axes(ax: Axes) -> None:
    """Blank a container panel whose content is insets or a later vector overlay.

    The empty y tick set is what matters: multipanel measures y-axis decoration
    even on an axis-off axes, and the placeholder ticks would widen the panel's
    left reserve until its box ran off the right edge of the page.
    """
    ax.set_yticks([])
    ax.set_axis_off()


def render_coverage_panel(ax: Axes, frame: pd.DataFrame) -> None:
    """Draw grouped horizontal bars: coverage percent per FYPO class, two libraries."""
    class_labels = [CLASS_LABELS[cls] for cls in COVERAGE_CLASSES]
    cns.barplot(
        data=frame,
        x="coverage_pct",
        y="class_label",
        orient="h",
        order=class_labels,
        hue="dataset_label",
        hue_order=[DATASET_LABELS[dataset] for dataset in COVERAGE_DATASETS],
        palette=SERIES_COLORS,
        ax=ax,
    )

    ax.axhspan(
        FOCUS_CLASS_INDEX - 0.5,
        FOCUS_CLASS_INDEX + 0.5,
        color=ACCENT_COLOR,
        alpha=FOCUS_BAND_ALPHA,
        linewidth=0,
        zorder=0,
    )
    focus_tick = ax.get_yticklabels()[FOCUS_CLASS_INDEX]
    focus_tick.set_color(ACCENT_COLOR)
    focus_tick.set_fontweight("bold")

    add_count_labels(ax, frame)
    ax.set_xlim(0, AXIS_HEADROOM_PCT)
    ax.set_xticks(AXIS_TICK_VALUES)
    ax.set_xlabel(COVERAGE_X_LABEL)
    ax.set_ylabel(COVERAGE_Y_LABEL)
    add_unframed_legend(ax, columns=1, title=COVERAGE_LEGEND_TITLE)


def legend_entries(
    ax: Axes, handles: Sequence[Artist] | None = None
) -> tuple[Sequence[Artist], list[str]]:
    """Return a legend's handles and labels, from explicit handles or the axes."""
    if handles is None:
        return ax.get_legend_handles_labels()
    return handles, [cast(str, handle.get_label()) for handle in handles]


def add_unframed_legend(
    ax: Axes,
    columns: int,
    title: str | None = None,
    handles: Sequence[Artist] | None = None,
    loc: str = "lower left",
    anchor: tuple[float, float] = (0.0, 1.0),
) -> None:
    """Draw an unframed legend at an axes-fraction anchor, above the axes by default."""
    entries, labels = legend_entries(ax, handles)
    ax.legend(
        entries,
        labels,
        title=title,
        loc=loc,
        bbox_to_anchor=anchor,
        borderaxespad=0,
        borderpad=0,
        ncol=columns,
        columnspacing=LEGEND_COLUMN_SPACING_EM,
        markerscale=1,
        frameon=False,
    )


def add_count_labels(ax: Axes, frame: pd.DataFrame) -> None:
    """Label every bar with its absolute covered-gene count."""
    for dataset, container in zip(COVERAGE_DATASETS, ax.containers, strict=True):
        counts = (
            frame[frame["dataset"] == dataset]
            .set_index("fypo_class")
            .loc[list(COVERAGE_CLASSES), "n_lfc"]
        )
        labels = [f"{int(count):,}" for count in counts]
        ax.bar_label(
            cast(BarContainer, container),
            labels=labels,
            padding=1,
            fontsize=BAR_COUNT_FONT_PT,
            color=FURNITURE_COLOR,
        )


def render_spikein_panel(ax: Axes, frame: pd.DataFrame) -> None:
    """Draw the dilution-linearity scatter with one overall fit."""
    # color=<column> (not hue=) gives one legend entry per site but a single
    # overall fit; hue= would fit and annotate five separate lines.
    cns.regplot(
        data=frame,
        x="Relative_Dilution_Ratio",
        y="Relative_Read_Ratio",
        color="Name",
        s=SPIKEIN_POINT_SIZE,
        add_equation=True,
        ax=ax,
    )
    ax.set_xlabel(SPIKEIN_X_LABEL)
    ax.set_ylabel(SPIKEIN_Y_LABEL)

    # cnsplots' own legend (with its column-name title) is replaced: the legend
    # above the axes carries the real title.
    add_unframed_legend(ax, columns=frame["Name"].nunique(), title=SPIKEIN_LEGEND_TITLE)


def render_lfc_trajectory_panel(ax: Axes, frame: pd.DataFrame) -> None:
    """Draw one LFC trajectory per gene, coloured by its viability class."""
    for viability in TRAJECTORY_CLASSES:
        shown = frame[frame["FYPOviability"] == viability]
        # One column per gene: a single plot call draws the whole class. The
        # lines carry no label — thousands of them would each become a legend
        # entry — so the legend uses one opaque swatch per class instead.
        curves = shown.pivot_table(index="generation", columns="Systematic ID", values="lfc")
        ax.plot(
            curves.index,
            curves.to_numpy(),
            color=TRAJECTORY_COLORS[viability],
            linewidth=TRAJECTORY_LINE_WIDTH_PT,
            alpha=TRAJECTORY_LINE_ALPHA,
            solid_capstyle="round",
            zorder=TRAJECTORY_ZORDER[viability],
        )

    class_sizes = frame.groupby("FYPOviability")["Systematic ID"].nunique()
    swatches = [
        Line2D(
            [],
            [],
            color=TRAJECTORY_COLORS[viability],
            linewidth=LEGEND_SWATCH_LINE_WIDTH_PT,
            label=f"{TRAJECTORY_LABELS[viability]} (n = {class_sizes[viability]:,})",
        )
        for viability in TRAJECTORY_CLASSES
    ]

    ax.axhline(0.0, color=FURNITURE_COLOR, linestyle="--", linewidth=0.5)
    ax.set_xticks(GENERATIONS, GENERATION_TICK_LABELS)
    ax.set_xlabel(LFC_X_LABEL)
    ax.set_ylabel(LFC_Y_LABEL)
    add_unframed_legend(ax, columns=1, handles=swatches, loc="center", anchor=(0.5, 1.0))


def render_facs_panel(container: Axes, frame: pd.DataFrame) -> None:
    """Draw one mini axes per FACS gene plus the grid's shared labels and legend."""
    genes = FACS_SHOWN_GENES
    n_rows = facs_gene_rows(frame)
    # One shared, outward-rounded scale lets the ten genes be compared directly.
    y_limits = floor(frame["lfc"].min()), ceil(frame["lfc"].max())
    for index, gene in enumerate(genes):
        row, column = divmod(index, FACS_GRID_COLUMNS)
        ax = container.inset_axes(facs_sub_axes_bounds(row, column, n_rows))
        render_facs_gene_axes(
            ax,
            gene,
            frame.loc[frame["gene"] == gene],
            y_limits,
            show_y_labels=column == 0,
            show_x_labels=row == n_rows - 1,
        )

    add_facs_axis_labels(container, n_rows)
    add_facs_legend(container)


def facs_sub_axes_bounds(row: int, column: int, n_rows: int) -> tuple[float, float, float, float]:
    """Return one mini axes' bounds as fractions of the panel F container."""
    row_from_bottom = n_rows - 1 - row
    x_pt = FACS_LEFT_DECORATION_PT + column * (FACS_MINI_AXES_WIDTH_PT + FACS_COLUMN_GAP_PT)
    y_pt = FACS_BOTTOM_DECORATION_PT + row_from_bottom * (
        FACS_MINI_AXES_HEIGHT_PT + FACS_ROW_GAP_PT
    )
    panel_height_pt = facs_panel_height_pt(n_rows)
    return (
        x_pt / FACS_CONTAINER_WIDTH_PT,
        y_pt / panel_height_pt,
        FACS_MINI_AXES_WIDTH_PT / FACS_CONTAINER_WIDTH_PT,
        FACS_MINI_AXES_HEIGHT_PT / panel_height_pt,
    )


def render_facs_gene_axes(
    ax: Axes,
    gene: str,
    curves: pd.DataFrame,
    y_limits: tuple[int, int],
    show_y_labels: bool,
    show_x_labels: bool,
) -> None:
    """Draw one gene's DIT-HAP and FACS curves under the shared axis conventions."""
    dit_hap = curves[curves["series"] == DIT_HAP_SERIES]
    ax.plot(
        dit_hap["generation"],
        dit_hap["lfc"],
        color=DIT_HAP_COLOR,
        linewidth=FACS_LINE_WIDTH_PT,
        alpha=FACS_LINE_ALPHA,
        solid_capstyle="round",
    )

    for strain in FACS_STRAIN_ORDER:
        facs = curves[curves["series"] == f"{FACS_SERIES_PREFIX}{strain}"]
        if facs.empty:
            continue  # fal1 has only Strain#1; an empty axis would still draw a line
        ax.plot(
            facs["generation"],
            facs["lfc"],
            color=FACS_STRAIN_COLORS[strain],
            linewidth=FACS_LINE_WIDTH_PT,
            alpha=FACS_LINE_ALPHA,
            linestyle=FACS_STRAIN_LINESTYLE,
            dash_capstyle="round",
        )

    ax.axhline(0.0, color=FURNITURE_COLOR, linestyle="--", linewidth=0.5)
    ax.set_xlim(*FACS_X_LIMITS)
    ax.set_ylim(*y_limits)
    ax.set_xticks(FACS_X_TICKS)
    lower, upper = y_limits
    ax.set_yticks(range(lower, upper + 1, 2))
    ax.set_title(gene, fontstyle="italic", fontweight="bold")
    # Only the shared labels are turned off; sizes stay at the house 8/7 pt.
    ax.tick_params(
        axis="both",
        labelleft=show_y_labels,
        labelbottom=show_x_labels,
    )


def add_facs_axis_labels(container: Axes, n_rows: int) -> None:
    """Centre one x label and one rotated y label on the whole mini-axes grid."""
    panel_height_pt = facs_panel_height_pt(n_rows)
    grid_height_pt = n_rows * FACS_MINI_AXES_HEIGHT_PT + (n_rows - 1) * FACS_ROW_GAP_PT
    grid_width_pt = (
        FACS_GRID_COLUMNS * FACS_MINI_AXES_WIDTH_PT + (FACS_GRID_COLUMNS - 1) * FACS_COLUMN_GAP_PT
    )
    container.text(
        FACS_Y_LABEL_CENTER_X_PT / FACS_CONTAINER_WIDTH_PT,
        (FACS_BOTTOM_DECORATION_PT + grid_height_pt / 2) / panel_height_pt,
        FACS_Y_LABEL,
        rotation=90,
        ha="center",
        va="center",
    )
    container.text(
        (FACS_LEFT_DECORATION_PT + grid_width_pt / 2) / FACS_CONTAINER_WIDTH_PT,
        FACS_X_LABEL_BOTTOM_PT / panel_height_pt,
        FACS_X_LABEL,
        ha="center",
        va="bottom",
    )


def add_facs_legend(container: Axes) -> None:
    """Draw panel F's three-entry legend as one row above the mini-axes grid."""
    swatches = [
        Line2D(
            [],
            [],
            color=DIT_HAP_COLOR,
            linewidth=FACS_LINE_WIDTH_PT,
            solid_capstyle="round",
            label=DIT_HAP_SERIES,
        ),
        *[
            Line2D(
                [],
                [],
                color=FACS_STRAIN_COLORS[strain],
                linewidth=FACS_LINE_WIDTH_PT,
                linestyle=FACS_STRAIN_LINESTYLE,
                dash_capstyle="round",
                label=f"{FACS_SERIES_PREFIX}{strain}",
            )
            for strain in FACS_STRAIN_ORDER
        ],
    ]
    grid_width_pt = (
        FACS_GRID_COLUMNS * FACS_MINI_AXES_WIDTH_PT + (FACS_GRID_COLUMNS - 1) * FACS_COLUMN_GAP_PT
    )
    anchor_x = (FACS_LEFT_DECORATION_PT + grid_width_pt / 2) / FACS_CONTAINER_WIDTH_PT
    add_unframed_legend(
        container,
        columns=len(swatches),
        handles=swatches,
        loc="lower center",
        anchor=(anchor_x, 1.0),
    )


# --- Panel D rendering ------------------------------------------------------
def render_aggregation_panel(container: Axes, data: AggregationPanelData) -> None:
    """Draw panel D: the insertion map, orientation legend, heatmaps, transition and aggregate."""
    axes = aggregation_axes(container)
    render_lollipop_axis(axes["lollipop"], data)
    render_orientation_legend(axes["orientation_legend"])
    render_heatmap_axes(axes, data)
    render_transition_axis(axes["transition"])
    render_aggregate_axis(axes["aggregate"], data)
    add_aggregation_legends(axes)
    container.text(
        (AGG_LEFT_DECORATION_PT + AGG_LEFT_AXES_WIDTH_PT / 2) / AGG_PANEL_WIDTH_PT,
        -HEATMAP_X_LABEL_OFFSET_PT / AGG_PANEL_HEIGHT_PT,
        INSERTION_X_AXIS_LABEL,
        ha="center",
        va="top",
        fontsize=AGG_X_LABEL_FONT_PT,
        transform=container.transAxes,
    )


def aggregation_sub_axes_bounds(
    x_pt: float, y_pt: float, width_pt: float, height_pt: float
) -> tuple[float, float, float, float]:
    """Return one panel-F inset's bounds as fractions of the container."""
    return (
        x_pt / AGG_PANEL_WIDTH_PT,
        y_pt / AGG_PANEL_HEIGHT_PT,
        width_pt / AGG_PANEL_WIDTH_PT,
        height_pt / AGG_PANEL_HEIGHT_PT,
    )


def aggregation_axes(container: Axes) -> dict[str, Axes]:
    """Create panel D's seven inset axes from the fixed point geometry."""
    return {
        name: container.inset_axes(aggregation_sub_axes_bounds(*bounds))
        for name, bounds in AGG_SUB_AXES_PT.items()
    }


def render_lollipop_axis(ax: Axes, data: AggregationPanelData) -> None:
    """Draw fixed-length stems above/below the gene model: sense up, antisense down."""
    is_sense = data.insertion_is_sense.to_numpy()
    heights = np.where(is_sense, INSERTION_STEM_HEIGHT, -INSERTION_STEM_HEIGHT)
    positions = data.insertion_position.to_numpy()
    stem_colors = np.where(is_sense, SENSE_INSERTION_COLOR, ANTISENSE_INSERTION_COLOR).tolist()

    ax.vlines(
        positions,
        0.0,
        heights,
        colors=stem_colors,
        linewidth=INSERTION_STEM_LINE_WIDTH_PT,
        zorder=2,
    )
    ax.scatter(
        positions,
        heights,
        s=INSERTION_MARKER_SIZE_PT2,
        color=stem_colors,
        linewidths=0,
        zorder=3,
    )
    render_gene_model(ax, data)

    ax.set_xlim(0, data.span_bp)
    ax.set_ylim(
        -INSERTION_STEM_HEIGHT - INSERTION_Y_MARGIN,
        INSERTION_STEM_HEIGHT + INSERTION_Y_MARGIN,
    )
    ticks = np.arange(0, data.span_bp + 1, 1000)
    ax.set_xticks(ticks, [f"{int(tick):,}" for tick in ticks])
    ax.set_yticks([])
    ax.tick_params(axis="x", length=0)
    ax.set_xlabel(MODEL_AXIS_LABEL, fontsize=AGG_X_LABEL_FONT_PT)
    for side in ("top", "left", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.set_title(data.gene_name, fontstyle="italic", fontweight="bold", loc="center", pad=2)


def render_gene_model(ax: Axes, data: AggregationPanelData) -> None:
    """Draw the CDS boxes on an intron line at the stems' shared baseline."""
    coding = data.model.loc[data.model["Feature"] == "CDS"]
    ax.hlines(
        0.0,
        0,
        data.span_bp,
        color=GENE_MODEL_COLOR,
        linewidth=GENE_MODEL_LINE_WIDTH_PT,
        zorder=4,
    )
    ax.barh(
        0.0,
        coding["hi"] - coding["lo"],
        left=coding["lo"],
        height=GENE_MODEL_BAR_HEIGHT,
        color=GENE_MODEL_COLOR,
        edgecolor="none",
        zorder=4,
    )
    ax.annotate(
        "5'",
        xy=(0.0, 0.0),
        xytext=(-GENE_MODEL_END_LABEL_PAD_PT, 0),
        textcoords="offset points",
        ha="right",
        va="center",
        clip_on=False,
    )
    ax.annotate(
        "3'",
        xy=(data.span_bp, 0.0),
        xytext=(GENE_MODEL_END_LABEL_PAD_PT, 0),
        textcoords="offset points",
        ha="left",
        va="center",
        clip_on=False,
    )


def render_heatmap_axes(axes: dict[str, Axes], data: AggregationPanelData) -> None:
    """Draw the stacked insertion-LFC and normalised-weight heatmaps and their depth scales."""
    render_heatmap(
        axes["lfc"],
        data.insertion_lfc.T,
        cmap=INSERTION_LFC_CMAP,
        norm=Normalize(*INSERTION_LFC_HEATMAP_LIMITS),
    )
    render_heatmap(
        axes["weight_map"],
        data.insertion_weight.T,
        cmap=INSERTION_WEIGHT_CMAP,
        norm=Normalize(0.0, INSERTION_WEIGHT_HEATMAP_MAX),
    )
    render_heatmap_scale(
        axes["lfc_scale"], INSERTION_LFC_CMAP, INSERTION_LFC_HEATMAP_LIMITS, LFC_HEATMAP_LABEL
    )
    render_heatmap_scale(
        axes["weight_scale"],
        INSERTION_WEIGHT_CMAP,
        (0.0, INSERTION_WEIGHT_HEATMAP_MAX),
        WEIGHT_HEATMAP_LABEL,
    )
    # Centre one shared "Generations" label vertically across both heatmaps (-10..54 pt).
    axes["lfc"].set_ylabel(GENERATION_Y_AXIS_LABEL, y=-1.0 / 3.0)


def render_heatmap(ax: Axes, matrix: pd.DataFrame, *, cmap: Colormap, norm: Normalize) -> None:
    """Draw one generation x insertion heatmap, insertions ordered 5' to 3' left to right."""
    ax.imshow(
        matrix.to_numpy(),
        aspect="auto",
        interpolation="nearest",
        cmap=cmap,
        norm=norm,
    )
    ax.set_xticks([])
    ax.set_yticks(np.arange(len(GENERATION_COLUMNS)), GENERATION_TICK_LABELS)
    ax.tick_params(axis="y", length=0, pad=1, labelsize=HEATMAP_TICK_FONT_PT)
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)


def render_heatmap_scale(ax: Axes, cmap: Colormap, limits: tuple[float, float], label: str) -> None:
    """Draw a right-aligned third-width strip, its centred range and the heatmap title."""
    ax.set_axis_off()
    strip_left = 1.0 - HEATMAP_SCALE_STRIP_WIDTH
    strip_right = 1.0
    gradient = np.linspace(0.0, 1.0, 256)[np.newaxis, :]
    ax.imshow(
        gradient,
        aspect="auto",
        cmap=cmap,
        extent=(strip_left, strip_right, HEATMAP_SCALE_STRIP_BOTTOM, HEATMAP_SCALE_STRIP_TOP),
        interpolation="bilinear",
    )
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.text(
        0.0,
        HEATMAP_SCALE_TITLE_Y,
        label,
        ha="left",
        va="center",
        fontsize=HEATMAP_SCALE_TITLE_FONT_PT,
    )
    low, high = limits
    ax.text(
        (strip_left + strip_right) / 2,
        HEATMAP_SCALE_TEXT_Y,
        f"{low:g} → {high:g}",
        ha="center",
        va="center",
        fontsize=HEATMAP_SCALE_TEXT_FONT_PT,
    )


def text_width_fraction(ax: Axes, text: str, fontsize: float) -> float:
    """Measure a text's rendered width as a fraction of the axes width."""
    renderer = cast(FigureCanvasAgg, ax.figure.canvas).get_renderer()
    artist = ax.text(0, 0, text, fontsize=fontsize)
    width_px = artist.get_window_extent(renderer).width
    artist.remove()
    return width_px / ax.get_window_extent(renderer).width


def render_transition_axis(ax: Axes) -> None:
    """Draw the right arrow, its label and the weighted-aggregation formula."""
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.add_patch(
        FancyArrowPatch(
            (0.06, AGG_ARROW_Y),
            (0.94, AGG_ARROW_Y),
            arrowstyle="-|>",
            mutation_scale=9,
            color="black",
            linewidth=0.8,
            shrinkA=0,
            shrinkB=0,
        )
    )
    ax.text(0.5, AGG_LABEL_Y, TRANSITION_LABEL, ha="center", va="bottom")
    lhs_w = text_width_fraction(ax, AGGREGATION_LHS, AGGREGATION_LHS_FONT_PT)
    rhs_w = text_width_fraction(ax, AGGREGATION_RHS, AGGREGATION_RHS_FONT_PT)
    x_start = 0.5 - (lhs_w + AGGREGATION_FORMULA_GAP + rhs_w) / 2
    ax.text(
        x_start,
        AGG_FORMULA_Y,
        AGGREGATION_LHS,
        ha="left",
        va="center",
        fontsize=AGGREGATION_LHS_FONT_PT,
    )
    ax.text(
        x_start + lhs_w + AGGREGATION_FORMULA_GAP,
        AGG_FORMULA_Y,
        AGGREGATION_RHS,
        ha="left",
        va="center",
        fontsize=AGGREGATION_RHS_FONT_PT,
    )


def render_aggregate_axis(ax: Axes, data: AggregationPanelData) -> None:
    """Draw every insertion trajectory in grey and the gene-level aggregate in coral."""
    # One column per site: a single plot call draws the whole insertion cloud.
    ax.plot(
        GENERATIONS,
        data.site_lfc.T.to_numpy(),
        color=AGGREGATION_INSERTION_COLOR,
        linewidth=AGGREGATION_INSERTION_LINE_WIDTH_PT,
        alpha=AGGREGATION_INSERTION_ALPHA,
        solid_capstyle="round",
        zorder=2,
    )
    ax.plot(
        GENERATIONS,
        data.gene_curve.to_numpy(),
        color=AGGREGATION_GENE_COLOR,
        linewidth=AGGREGATION_GENE_LINE_WIDTH_PT,
        solid_capstyle="round",
        zorder=4,
    )

    ax.axhline(0.0, color=FURNITURE_COLOR, linestyle="--", linewidth=0.5, zorder=1)
    ax.set_xlim(*AGGREGATION_X_LIMITS)
    ax.set_ylim(*AGGREGATE_Y_LIMITS)
    ax.set_xticks(GENERATIONS, GENERATION_TICK_LABELS)
    ax.set_yticks(AGGREGATION_LFC_TICKS)
    ax.set_xlabel(LFC_X_LABEL)
    ax.set_ylabel(AGGREGATE_AXIS_LABEL)


def draw_flat_arrow(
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


def draw_mini_cassette(
    ax: Axes,
    x_center: float,
    y_center: float,
    width: float,
    height: float,
    *,
    direction: int,
    color: str,
) -> None:
    """Draw a compact PB[ura4+] cassette with grey ITR caps and ura4+ arrow."""
    itr_width = 1.3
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
    draw_flat_arrow(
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
    # \mathbfit italicises the entire S. pombe gene symbol including numeral "4",
    # keeping the superscript "+" upright per PomBase nomenclature. Slight
    # downward shift keeps the superscript "+" inside the 4.0 pt cassette body.
    ax.text(
        x_center + text_shift,
        y_center - 0.25,
        r"$\mathbfit{ura4}^+$",
        ha="center",
        va="center",
        color="white",
        fontsize=2.7,
        zorder=6,
    )


def draw_orientation_legend_row(
    ax: Axes,
    y_row: float,
    *,
    is_sense: bool,
    color: str,
    title: str,
    subtitle: str,
) -> None:
    """Render one row: lollipop icon (left), label (center), PB[ura4+] gene diagram (right)."""
    stem_sign = 1.0 if is_sense else -1.0
    ax.plot([4.5, 10.5], [y_row, y_row], color=GENE_MODEL_COLOR, linewidth=1.0, zorder=3)
    ax.plot([7.5, 7.5], [y_row, y_row + 2.8 * stem_sign], color=color, linewidth=1.0, zorder=4)
    ax.scatter([7.5], [y_row + 2.8 * stem_sign], s=10.0, color=color, linewidths=0, zorder=5)

    ax.text(
        25.5,
        y_row + 1.2,
        title,
        ha="center",
        va="center",
        fontsize=4.6,
        fontweight="bold",
        color=ORIENT_TEXT_COLOR,
    )
    ax.text(
        25.5,
        y_row - 1.9,
        subtitle,
        ha="center",
        va="center",
        fontsize=3.4,
        color=ORIENT_MUTED_COLOR,
    )

    ax.text(42.6, y_row, "5'", ha="right", va="center", fontsize=3.3, color=ORIENT_TEXT_COLOR)
    draw_flat_arrow(
        ax,
        43.2,
        68.4,
        y_row,
        height=ORIENT_GENE_BAR_HEIGHT_PT,
        direction=1,
        head_len=2.0,
        color=GENE_MODEL_COLOR,
    )
    ax.text(69.0, y_row, "3'", ha="left", va="center", fontsize=3.3, color=ORIENT_TEXT_COLOR)
    draw_mini_cassette(
        ax,
        x_center=55.3,
        y_center=y_row,
        width=16.0,
        height=ORIENT_CASSETTE_HEIGHT_PT,
        direction=1 if is_sense else -1,
        color=color,
    )


def render_orientation_legend(ax: Axes) -> None:
    """Draw a compact vector PB[ura4+] gene-relative orientation legend."""
    width_pt, height_pt = AGG_ORIENT_LEGEND_PT[2], AGG_ORIENT_LEGEND_PT[3]
    ax.set_xlim(0.0, width_pt)
    ax.set_ylim(0.0, height_pt)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_axis_off()

    card = FancyBboxPatch(
        (0.3, 0.3),
        width_pt - 0.6,
        height_pt - 0.6,
        boxstyle="round,pad=0,rounding_size=2.0",
        facecolor="white",
        edgecolor=ORIENT_BORDER_COLOR,
        linewidth=0.55,
        zorder=1,
    )
    ax.add_patch(card)
    ax.text(
        width_pt / 2,
        33.4,
        r"PB[$\mathbfit{ura4}^+$] orientation",
        ha="center",
        va="center",
        fontsize=4.7,
        fontweight="bold",
        color=ORIENT_TEXT_COLOR,
        zorder=3,
    )
    ax.text(
        width_pt / 2,
        29.2,
        "(relative to gene 5'→3')",
        ha="center",
        va="center",
        fontsize=3.4,
        color=ORIENT_MUTED_COLOR,
        zorder=3,
    )
    ax.plot([3.0, width_pt - 3.0], [26.6, 26.6], color=ORIENT_DIVIDER_COLOR, linewidth=0.5)

    draw_orientation_legend_row(
        ax,
        19.2,
        is_sense=True,
        color=SENSE_INSERTION_COLOR,
        title="Sense",
        subtitle="same as gene",
    )
    draw_orientation_legend_row(
        ax,
        7.4,
        is_sense=False,
        color=ANTISENSE_INSERTION_COLOR,
        title="Antisense",
        subtitle="opposite",
    )


def add_aggregation_legends(axes: dict[str, Axes]) -> None:
    """Draw panel D's aggregate-series legend above the trajectory plot."""
    aggregate_swatches = [
        Line2D(
            [],
            [],
            color=AGGREGATION_INSERTION_COLOR,
            linewidth=AGGREGATION_INSERTION_LINE_WIDTH_PT,
            label=AGGREGATE_LEGEND_LABELS[0],
        ),
        Line2D(
            [],
            [],
            color=AGGREGATION_GENE_COLOR,
            linewidth=AGGREGATION_GENE_LINE_WIDTH_PT,
            label=AGGREGATE_LEGEND_LABELS[1],
        ),
    ]
    add_unframed_legend(
        axes["aggregate"],
        columns=1,
        handles=aggregate_swatches,
        loc="center",
        anchor=(0.7, 1.0),
    )


# =============================================================================
# 6. ASSEMBLY (vector overlay and review raster)
# =============================================================================
def page_size_pt(pdf: Path) -> tuple[float, float]:
    """Return the first page's (width, height) in points."""
    page = PdfReader(str(pdf)).pages[0]
    return float(page.mediabox.width), float(page.mediabox.height)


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
def require_columns(
    table: pd.DataFrame, path: Path, required_columns: tuple[str, ...]
) -> pd.DataFrame:
    """Fail once if a table is missing any column the figure reads."""
    missing_columns = set(required_columns) - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table


def read_tsv(path: Path, required_columns: tuple[str, ...]) -> pd.DataFrame:
    """Read a TSV and validate its columns."""
    return require_columns(pd.read_csv(path, sep="\t"), path, required_columns)


def read_excel(path: Path, required_columns: tuple[str, ...]) -> pd.DataFrame:
    """Read an Excel sheet and validate its columns."""
    return require_columns(pd.read_excel(path), path, required_columns)


def read_gene_intervals(path: Path, required_columns: tuple[str, ...]) -> pd.DataFrame:
    """Read PomBase's BED with its '#Chr' header and validate the columns."""
    table = pd.read_csv(path, sep="\t").rename(columns={"#Chr": "Chr"})
    return require_columns(table, path, required_columns)


def run(config: Figure1Config) -> tuple[float, float]:
    """Build Figure 1 end to end and return the page's (width, height) in points."""
    config.validate()
    figures.apply_final_figure_style()

    coverage = build_coverage_frame(read_tsv(config.lfc_comparison, COVERAGE_COLUMNS))
    spikein = build_spikein_frame(read_tsv(config.spikein, SPIKEIN_COLUMNS))
    gene_lfc = read_tsv(config.gene_lfc, GENE_LFC_COLUMNS)
    trajectory = build_trajectory_frame(gene_lfc)
    facs_comparison = build_facs_comparison_frame(read_excel(config.facs, FACS_COLUMNS), gene_lfc)
    aggregation = build_aggregation_data(
        gene_lfc,
        read_tsv(config.insertion_lfc, INSERTION_LFC_COLUMNS),
        read_tsv(config.insertion_weights, INSERTION_WEIGHT_COLUMNS),
        read_gene_intervals(config.gene_intervals, GENE_INTERVAL_COLUMNS),
    )

    # The schematic page's own box is the panel's box: scale 1.0, actual size.
    schematic_size = page_size_pt(config.schematic)

    mp, schematic_ax = draw_figure(
        coverage, spikein, trajectory, facs_comparison, aggregation, schematic_size
    )
    assert mp.fig is not None
    # cnsplots sets savefig.bbox to "tight", which would crop the page to the
    # drawn artists and shift panel A's box away from the overlay below; keep
    # the designed canvas. The save draws the figure, which is also what settles
    # multipanel's measured layout before the box is read back.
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
    parser = argparse.ArgumentParser(description="Build the composite Figure 1")
    parser.add_argument(
        "--lfc-comparison", type=Path, required=True, help="Combined LFC comparison TSV"
    )
    parser.add_argument("--spikein", type=Path, required=True, help="Spike-in stats TSV")
    parser.add_argument(
        "--gene-lfc", type=Path, required=True, help="Release gene-level LFC TSV (wide)"
    )
    parser.add_argument("--facs", type=Path, required=True, help="FACS depletion-curve workbook")
    parser.add_argument(
        "--insertion-lfc", type=Path, required=True, help="Release insertion-level LFC TSV"
    )
    parser.add_argument(
        "--insertion-weights", type=Path, required=True, help="Release insertion weights TSV"
    )
    parser.add_argument(
        "--gene-intervals", type=Path, required=True, help="PomBase primary-transcript BED"
    )
    parser.add_argument("--schematic", type=Path, required=True, help="Panel A schematic PDF")
    parser.add_argument("--output-pdf", type=Path, required=True, help="Final figure PDF")
    parser.add_argument("--output-review", type=Path, required=True, help="Review PNG")
    parser.add_argument("--canvas", type=Path, required=True, help="Canvas PDF before the overlay")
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
    config = Figure1Config(
        lfc_comparison=args.lfc_comparison,
        spikein=args.spikein,
        gene_lfc=args.gene_lfc,
        facs=args.facs,
        insertion_lfc=args.insertion_lfc,
        insertion_weights=args.insertion_weights,
        gene_intervals=args.gene_intervals,
        schematic=args.schematic,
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
