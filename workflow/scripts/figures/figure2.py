#!/usr/bin/env python3

"""
Figure 2 — Depletion kinetics: how one fitted curve defines DR, DL and A
========================================================================

Panel A is the model-definition panel that every downstream DR/DL feature is
read from. It has two halves joined by an arrow:

  left   the analysis flow — time-series LFC data, the Gompertz equation with
         the three parameter names colour-coded, and the extracted parameters;
  right  one example fit drawn from the release: the measured points and the
         fitted curve, with the three parameters written onto the geometry that
         defines them — A as the horizontal asymptote, DR as the slope of the tangent
         at the inflection, DL as that tangent's x-intercept — and the fit's R2
         in the empty lower-right corner.

Panel B sits directly below A at the same width: four example fits (tna1,
pst2, rpl3801, nrs1) in a 2 x 2 grid, each mini axes repeating panel A's plot
footprint. The grid shares one x scale and one y scale so the four curves are
directly comparable; only the left column carries y tick labels and only the
bottom row carries x tick labels. Each mini axes repeats the three guides in a
lighter weight; their text labels stay in A, and the four genes' fitted values
and R2 share one table under the grid.

Panel C sits to the right of A on the same row: the distributions of DR and DL
across every successful fit, one histogram each on its own count scale. In the
corner each histogram leaves empty (upper left for DR, upper right for DL) a
small inset stacks the same parameter for the two FYPO viability groups —
viable above, inviable below — tick-free and scaled to their own peaks, with
each mini's count ceiling printed beside it so the two are not read as sharing
a scale. The inset carries the shape of the split, not its counts. Together
they answer "where in this space do real genes fall, and how do genes that die
differ from genes that survive?", neither of which A's single example can show.

Panel D is a schematic drawn outside the pipeline — growth-phenotype strings
parsed by a custom script into growth categories — and supplied as a PDF. It
sits in B's row, under C, and takes C's column width, so the schematic's left
and right edges line up with C's plot. Its page box (297.72 x 113.4 pt) is
wider than that column, so ``pypdf`` scales the page down proportionally to the
panel box and copies it in as vector content (matplotlib cannot embed a PDF
without rasterizing it); the review PNG is rasterized from the merged PDF
rather than the canvas.

Panel E drops the schematic's five growth categories onto the DR axis: one
horizontal violin per category, most-arrested at the top, each row labelled
with its gene count. Left of the row labels a bracket groups the categories by
essentiality — spores, germinated and microcolonies as essential; small
colonies and WT-like as non-essential. Adjacent categories are compared
pairwise (two-sided Mann-Whitney U) and the four p values are written against a
bracket ladder to the right of the plot, so the severity gradient reads top to
bottom. E hangs below D in D's column, keeping the right half of the page to
itself.

Panel F closes the page on a full-width row: five colony-plate crops (tyw3,
pmt1, gos1, ifa38, alr2) drawn outside the pipeline and supplied as one PDF
page, embedded by the same pypdf overlay as D. The page is 566.93 pt wide —
wider than the canvas — so it takes a row of its own and the overlay scales it
to the canvas width; its plate images and gene names are part of the artwork,
so the panel itself draws nothing.

Panel G hangs below F: the verification stage's two paradoxical critical
groups as side-by-side donuts of their wet-lab verification results — WT-like
genes that deplete (WT2nonWT, DR < -0.35) and essential-category genes that do
not (E2V, DR > -0.35) — one wedge per verification bucket, with each wedge's
gene count and share of the group written outside the ring on its bisector and
one shared legend naming the colours, so the figure shows what each suspicious
set turned out to be when tested.

Panels H and J sit side by side below G and compare two discordant sets: WT2E
and E2WT (the same WT2nonWT and E2V tables under the comparison names). Left
in each panel is that group's tetrad-dissection example — a two-plate PDF
embedded by the same pypdf overlay as D and F — and right is the group's
verification donut with the same outside count/share labels as G; the two
donuts share one legend.

The genes are fixed (``PANEL_A_GENE`` and ``PANEL_B_GENES``): they are the
instances the figure tells its story with, not per-run choices. Each curve is
evaluated from its released amplitude, rate and lag (A, DR, DL); the five
``*_fitted`` columns are used only to confirm this script's model reproduces
the fit of record. Every drawing decision lives in this file; the script
imports no stage module from ``workflow/src`` and calls no upstream renderer.

The parameter colours are one system across the figure: each parameter has a
palette colour, its name in the equation sits on a tint of that colour, and the
matching guide in the plot (line, dots, label) uses it. Data and fit use
neutral colours so the three parameter colours never compete with the data.
Panel C's inset and panel E reuse house colours on purpose: the inset carries
the class colours figure 1 already uses — viable teal, inviable red — and E's
violins repeat panel D's category colours, so the five categories read as the
same red-to-green severity ramp in both panels. The accent red marks three
things: the spores violin (the most severe class), E's bracket ladder
(significance rather than a class), and G's E wedge (the verification stage's
essential phenotype). DR and DL themselves avoid red and teal and take purple
and green.

The page is an A4 manuscript page (210 x 297 mm). ``cns.multipanel`` sizes only
the canvas width and lets the rows decide the height, so the flow below draws a
content-sized canvas and the assembly mounts it 40 pt in from the A4 page's
top-left corner, leaving the rest of the page blank. The panel letter is placed
by multipanel at the left edge of the panel's column.

Input
-----
- <HD_DIT_HAP release>/gene_level/gene_level_fitting_statistics.tsv
  Columns: Name, time_points, A, DR, DL, R2, t_inflection, y_inflection,
  YES0..YES4, YES0_fitted..YES4_fitted (panel C additionally reads Status and
  FYPOviability).
- resources/figures/figure2d.pdf  panel D schematic, one page whose page box
  is its content box (297.72 x 113.4 pt).
- resources/figures/figure2f.pdf  panel F plate strip, one page whose page box
  is its content box (566.93 x 52.55 pt).
- resources/figures/figure2WT2E.pdf / figure2E2WT.pdf
  panels H/J tetrad example plates, one page each (~107.8 x 104 pt).
- results/2b_verification/<dataset>/_work/merged.parquet  panel E reads only
  Category (the curated growth label) and DR, one row per fitted gene.
- results/2b_verification/<dataset>/critical_genes/critical_genes_WT2nonWT.tsv
  panels G and H read Verification result bucket, one row per WT2nonWT gene.
- results/2b_verification/<dataset>/critical_genes/critical_genes_E2V.tsv
  the same column for the E2V group (panels G and J).

Output
------
- results/7a_figures/figure2.pdf                content mounted on an A4 page
- results/7a_figures/figure2.review.png         360 dpi review raster
- results/7a_figures/_work/figure2_canvas.pdf   canvas before the A4 mount (debug)

Usage
-----
    python workflow/scripts/figures/figure2.py \\
        --gene-fitting <release>/gene_level/gene_level_fitting_statistics.tsv \\
        --schematic resources/figures/figure2d.pdf \\
        --schematic-f resources/figures/figure2f.pdf \\
        --schematic-wt2e resources/figures/figure2WT2E.pdf \\
        --schematic-e2wt resources/figures/figure2E2WT.pdf \\
        --verification-merged results/2b_verification/HD_DIT_HAP/_work/merged.parquet \\
        --critical-genes \\
            results/2b_verification/HD_DIT_HAP/critical_genes/critical_genes_WT2nonWT.tsv \\
        --critical-genes-e2v \\
            results/2b_verification/HD_DIT_HAP/critical_genes/critical_genes_E2V.tsv \\
        --output-pdf results/7a_figures/figure2.pdf \\
        --output-review results/7a_figures/figure2.review.png \\
        --canvas results/7a_figures/_work/figure2_canvas.pdf

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-11-13
Version:  2.0.0
"""

# =============================================================================
# 1. IMPORTS (Standard Library -> Third-Party)
# =============================================================================
import argparse
from dataclasses import dataclass
from itertools import pairwise
from math import ceil, floor, log10
from pathlib import Path
import subprocess
import sys
from typing import cast

import cnsplots as cns
from loguru import logger
from matplotlib.axes import Axes
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Wedge
from matplotlib.text import Text
import numpy as np
import pandas as pd
from pypdf import PdfReader, PdfWriter, Transformation
from scipy.stats import mannwhitneyu

# Local imports: the shared house style lives in workflow/src; the DR/DL axis
# ranges live beside this script (direct execution and package import differ in
# what they put on sys.path, so add this directory explicitly).
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))
sys.path.append(str(SCRIPT_DIR))
from figure_limits import DL_AXIS_LIMITS, DR_AXIS_LIMITS

import figures

# =============================================================================
# 2. CONSTANTS (house style, layout, draw vocabulary)
# =============================================================================
# --- House style values this figure draws with (the style itself: workflow/src/figures.py)
HOUSE_PALETTE = "Cell"
HOUSE_FIGURE_DPI = 360
FURNITURE_COLOR = cns.GRAY  # box edges, arrows, guides that carry no parameter

# --- Canvas and panel geometry, in points -----------------------------------
# The manuscript page is A4 (210 x 297 mm). multipanel sizes the figure by
# width only, so the content canvas is A4 wide minus the page margins and the
# assembly mounts it PAGE_MARGIN_PT in from the page's top-left corner; the
# rest of the page stays blank.
MM_PER_INCH = 25.4
A4_WIDTH_PT = 210.0 / MM_PER_INCH * 72.0  # 595.28
A4_HEIGHT_PT = 297.0 / MM_PER_INCH * 72.0  # 841.89
PAGE_MARGIN_PT = 40.0  # white border at the left, top and right
CANVAS_WIDTH_PT = A4_WIDTH_PT - 2 * PAGE_MARGIN_PT  # 515.28

# Panel A is one container axes holding the whole composition. Its width is
# the flow column (80) + the arrow (20) + the plot's y-axis decoration (~24)
# + the plot (100) + a 6 pt right margin.
PANEL_WIDTH_PT = 236.0
PANEL_HEIGHT_PT = 100.0

# Left flow column: three boxes stacked, joined by short vertical arrows.
FLOW_X_PT = 2.0
FLOW_WIDTH_PT = 78.0
FLOW_CENTER_X_PT = FLOW_X_PT + FLOW_WIDTH_PT / 2
DATA_BOX_Y_PT = 80.0
DATA_BOX_HEIGHT_PT = 17.0
FORMULA_BOX_Y_PT = 40.0
FORMULA_BOX_HEIGHT_PT = 33.5
PARAMETER_BOX_Y_PT = 14.0
PARAMETER_BOX_HEIGHT_PT = 19.5
BOX_FACE_COLOR = "#f7f7f7"
BOX_EDGE_PT = 0.6
ARROW_HEAD_SCALE = 6.0
ARROW_LINE_WIDTH_PT = 0.8
# Horizontal arrow from the flow to the plot; 20 pt is the gap the composition
# was laid out around.
FLOW_ARROW_Y_PT = 56.0
FLOW_ARROW_END_X_PT = 101.0
FLOW_ARROW_HEAD_SCALE = 8.0

# Right plot: a 100 x 76 pt axes inset into the container. The container owns
# the plot's y-axis decoration and x label, so the panel box is exactly
# PANEL_WIDTH_PT x PANEL_HEIGHT_PT including them.
PLOT_X_PT = 126.0
PLOT_Y_PT = 22.0
PLOT_WIDTH_PT = 100.0
PLOT_HEIGHT_PT = 76.0

# Panel B sits below A at the same width: four example fits in a 2 x 2 grid of
# mini axes, each repeating panel A's plot footprint (100 x 76 pt). Only the
# left column carries y tick labels and only the bottom row x tick labels, so
# the two 100 pt columns fit inside the same 236 pt width.
PANEL_B_WIDTH_PT = PANEL_WIDTH_PT
B_GRID_COLUMNS = 2
B_MINI_WIDTH_PT = PLOT_WIDTH_PT
B_MINI_HEIGHT_PT = PLOT_HEIGHT_PT
B_LEFT_DECORATION_PT = 25.0
B_COLUMN_GAP_PT = 6.0
B_ROW_GAP_PT = 14.0  # clears the lower row's gene title
B_TOP_TITLE_BAND_PT = 12.0
B_BOTTOM_DECORATION_PT = 22.0
B_Y_LABEL_CENTER_X_PT = 12.0
B_X_LABEL_BOTTOM_PT = 3.0
B_GUIDE_LINE_WIDTH_PT = 0.8
B_GUIDE_DOT_SIZE = 8.0
B_Y_PADDING_BOTTOM = 0.08
B_Y_PADDING_TOP = 0.12
# The four genes' fitted values live in one table under the grid instead of
# four per-axes blocks; the band holds the table plus the gap above it.
B_TABLE_BAND_PT = 58.0
B_TABLE_BOTTOM_PT = 2.0
B_TABLE_HEADER_HEIGHT_PT = 10.0
B_TABLE_ROW_HEIGHT_PT = 9.0
B_TABLE_FONT_PT = 6.5
B_TABLE_GENE_X_PT = 42.0
B_TABLE_AMPLITUDE_RIGHT_PT = 111.0
B_TABLE_RATE_RIGHT_PT = 144.0
B_TABLE_LAG_RIGHT_PT = 177.0
B_TABLE_R2_RIGHT_PT = 214.0
B_TABLE_RULE_Y_PT = 38.0
PANEL_B_HEIGHT_PT = (
    B_TABLE_BAND_PT
    + B_BOTTOM_DECORATION_PT
    + 2 * B_MINI_HEIGHT_PT
    + B_ROW_GAP_PT
    + B_TOP_TITLE_BAND_PT
)
# Panel C sits to the right of A on the same row and answers "where in this
# space do real genes fall?": one histogram of every successful fit per
# parameter, each on its own count axis. Inside each histogram's empty corner a
# small unlabelled-count inset repeats the parameter for the two FYPO viability
# groups, so the split is visible without stealing the panel's space.
# The panel has to share A's row inside the 515.28 pt canvas, and multipanel
# charges each panel the width of its letter, so A's right margin is 0 and C is
# 34 + 99 + 15 + 99 + 18 = 265 pt wide (two letters + both panels = 512.6).
PANEL_C_WIDTH_PT = 265.0
PANEL_C_HEIGHT_PT = 100.0
C_PLOT_X_PT = 34.0  # left decoration: rotated ylabel + the count labels
C_PLOT_WIDTH_PT = 99.0
C_COLUMN_GAP_PT = 15.0  # holds the right plot's count labels, left of its axis
C_RIGHT_DECORATION_PT = 18.0  # slack right of the right plot's last x tick label
C_PLOT_Y_PT = 22.0  # bottom decoration: x tick labels + xlabel
C_Y_LABEL_CENTER_X_PT = 4.0
C_Y_HEADROOM = 1.08
# Ceilings the count axis may snap to, coarser than the headroom alone so the
# two ticks of each axes stay round numbers (1,500 / 3,500 / 300 / 500).
C_TICK_MULTIPLIERS = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 8.0, 10.0)
# The inset: two 20 pt mini histograms stacked in the corner the main bars do
# not reach — DR's upper left (bars there top out at 15 pt), DL's upper right
# (bars there top out at 2 pt). Only the shape matters here; the minis carry no
# ticks, so each is scaled to its own peak and prints that ceiling in its label
# — otherwise equal bar heights would read as equal counts.
C_INSET_X_PT = (3.0, 44.0)
C_INSET_WIDTH_PT = 52.0
C_INSET_TOP_PT = PLOT_HEIGHT_PT - 2.0
C_INSET_MINI_HEIGHT_PT = 20.0
C_INSET_LABEL_BAND_PT = 6.0
C_INSET_LABEL_FONT_PT = 5.5

ROW_GAP_PT = 10.0  # between panel A and panel B

# Panel D joins B's row, under C, and takes C's column width so the schematic's
# left and right edges line up with C's plot. Its height follows the PDF page's
# aspect ratio; the 297.72 pt page cannot sit beside B at its own size inside
# the 515.28 pt canvas, so the overlay scales it to this box proportionally.
PANEL_D_WIDTH_PT = PANEL_C_WIDTH_PT

# Panel E hangs below D in D's column: one violin row per growth category, with
# the essentiality brackets and the category labels on the left and the p-value
# ladder on the right. The height keeps D's subtree inside B's row, so the
# canvas height does not grow.
PANEL_E_WIDTH_PT = PANEL_D_WIDTH_PT
PANEL_E_HEIGHT_PT = 125.0
# Left decoration: one grouping bracket, then the row labels ("small colonies
# (n = 271)") and their ticks, read left to right.
E_PLOT_X_PT = 99.0
E_PLOT_Y_PT = 20.0  # bottom decoration: x tick labels + xlabel
E_PLOT_WIDTH_PT = 125.0
E_PLOT_HEIGHT_PT = PANEL_E_HEIGHT_PT - E_PLOT_Y_PT - 2.0
E_VIOLIN_WIDTH = 0.65  # body thickness as a share of the row pitch
E_ROW_PAD = 0.5  # half a row above the first row and below the last, so no body is clipped
E_TICK_STEP = 0.5  # on the shared DR_AXIS_LIMITS
# Points past the embedded box's whiskers draw as hollow circles in the row's
# category colour, like the measured-point markers elsewhere on the figure.
E_OUTLIER_MARKER_SIZE_PT = 2.0
E_OUTLIER_EDGE_WIDTH_PT = 0.4
E_OUTLIER_ALPHA = 0.25
# All four brackets share one vertical line, but each is inset from the shared
# row centres by E_BRACKET_ROW_GAP_PT: adjacent brackets' end ticks then sit
# 2 x gap apart instead of landing on the same point. The ticks no longer mark
# the y tick exactly — that is the point — while the labels stay in one column.
# Widths are in points and converted to axes fractions for drawing.
E_BRACKET_OFFSET_PT = 3.0  # bracket line's distance right of the plot edge
E_BRACKET_ROW_GAP_PT = 2.0  # vertical inset from each row centre
E_BRACKET_TICK_PT = 3.0
E_BRACKET_LINE_WIDTH_PT = 0.6
E_PVALUE_GAP_PT = 2.0
E_PVALUE_FONT_PT = 6.0
# The bracket ladder is the one place the figure writes in the accent red: it
# marks significance, not a phenotype class, and stays outside the plot area.
SIGNIFICANCE_COLOR = cns.get_hexcolors_from_apalette([0], HOUSE_PALETTE)[0]
# Left of the row labels, one bracket per essentiality group: the three
# pre-colony categories (spores, germinated, microcolonies) are essential, the
# two that still form colonies (small colonies, WT-like) are not. Same bracket
# vocabulary as the p ladder, in furniture grey because it groups categories
# rather than marking significance. X positions are container pt, like
# E_PLOT_X_PT; the labels are rotated so both groups fit the 99 pt left margin.
E_ESSENTIALITY_SPLIT = 3  # first group's size, in CATEGORY_ORDER
E_ESSENTIALITY_LABELS = ("Essential", "Non-essential")
E_GROUP_LINE_X_PT = 17.0
E_GROUP_LABEL_X_PT = 9.0
E_GROUP_TICK_PT = 3.0
E_GROUP_ROW_GAP_PT = 2.0
E_GROUP_LINE_WIDTH_PT = 0.6
E_GROUP_FONT_PT = 7.0

# Panel F is the colony-plate strip, a second externally drawn schematic. Its
# page is 566.93 pt wide — wider than the canvas — so it takes a row of its
# own. multipanel charges each panel's letter column inside the canvas width,
# so F's box is the canvas minus that column; the overlay then scales the page
# by 0.898 to fill it.
PANEL_LETTER_WIDTH_PT = 6.0
PANEL_F_WIDTH_PT = CANVAS_WIDTH_PT - PANEL_LETTER_WIDTH_PT

# Panel G closes the page below F: the two critical groups' wet-lab
# verification compositions as side-by-side donuts. Each wedge's count and
# share is written outside the ring on its bisector, because the smallest
# wedges are too narrow to hold text; one shared legend still names the
# colours. A lone row of its own after F; both label pads and the legend fit
# the canvas width.
G_DONUT_SIZE_PT = 80.0
G_LABEL_PAD_PT = 40.0  # room each side of a donut for the outside labels
G_DONUT_GAP_PT = 10.0
G_COLUMN_WIDTH_PT = G_DONUT_SIZE_PT + 2 * G_LABEL_PAD_PT
PANEL_G_WIDTH_PT = 2 * G_COLUMN_WIDTH_PT + G_DONUT_GAP_PT
G_LABEL_RADIUS = 1.08  # axes units; the ring's outer edge is radius 1
G_LABEL_FONT_PT = 5.5
# The shared legend must clear the right-hand labels of the second donut.
G_LEGEND_ANCHOR_X = 1.42

# Panels H and J place two discordant sets side by side: the tetrad-dissection
# example plates (left, externally drawn PDFs embedded like D/F) and the
# verification composition donut (right). The two donuts share the last one's
# legend, and each panel's right pad holds its labels clear of the next plate.
CRITICAL_PANEL_GROUPS = ("WT2E", "E2WT")
CRITICAL_PANEL_LETTERS = ("H", "J")
CRITICAL_ROW_HEIGHT_PT = 65.0
CRITICAL_PLATE_GAP_PT = 40.0  # clears the donut's left-hand wedge labels
CRITICAL_DONUT_SIZE_PT = 60.0
CRITICAL_RIGHT_PAD_PT = 40.0  # clears the donut's right-hand labels before the next panel
# The donut's legend must clear the wedge labels at this smaller size.
CRITICAL_LEGEND_ANCHOR_X = 1.55

# --- Panel vocabulary -------------------------------------------------------
PANEL_A_GENE = "mtf1"
PANEL_B_GENES = ("tna1", "pst2", "rpl3801", "nrs1")

# --- Panel C vocabulary -----------------------------------------------------
DISTRIBUTION_COLUMNS = ("Status", "FYPOviability", "DR", "DL")
SUCCESS_STATUS = "Success"
VIABILITY_COLUMN = "FYPOviability"
VIABILITY_GROUPS = ("viable", "inviable")  # inset row order, top first
ALL_GENES = "all"  # key for the main histograms, which pool every successful fit
# DR_AXIS_LIMITS / DL_AXIS_LIMITS (figure_limits.py) are the figure-wide ranges.
DR_BIN_WIDTH = 0.1
DL_BIN_WIDTH = 0.5
DR_X_LABEL = "Depletion rate (DR)"
DL_X_LABEL = "Depletion lag (DL)"
COUNT_Y_LABEL = "Number of genes"
NAME_COLUMN = "Name"
TIME_POINTS_COLUMN = "time_points"
AMPLITUDE_COLUMN = "A"
RATE_COLUMN = "DR"
LAG_COLUMN = "DL"
R2_COLUMN = "R2"
T_INFLECTION_COLUMN = "t_inflection"
Y_INFLECTION_COLUMN = "y_inflection"
VALUE_COLUMNS = ("YES0", "YES1", "YES2", "YES3", "YES4")
FITTED_COLUMNS = tuple(f"{column}_fitted" for column in VALUE_COLUMNS)
# The release keeps only a few decimals for A/DR/DL and the fitted values, so
# evaluating the model from the stored parameters can sit a few units in the
# last place away from the stored fit; 5e-3 covers the rounding of every
# parameter without accepting a different model.
FITTED_TOLERANCE = 5e-3

# --- Panel E vocabulary -----------------------------------------------------
# Curated deletion-library growth categories, most-arrested first. The order is
# the panel's top-to-bottom row order and the neighbour chain the pairwise tests
# walk (spores -> germinated -> ... -> WT-like), so each bracket compares one
# severity step with the next.
CATEGORY_ORDER = ("spores", "germinated", "microcolonies", "small colonies", "WT-like")
CATEGORY_COLUMN = "Category"
CATEGORY_DR_COLUMNS = (CATEGORY_COLUMN, RATE_COLUMN)
CATEGORY_LABEL_TEMPLATE = "{category} (n = {count:,})"
P_VALUE_TEMPLATE = "$p$={mantissa}E{exponent}"
# Panel D's category colours, most-arrested first (Cell slots 0 / 5 / 2 / 1 /
# 4): red, salmon, amber, teal, green. E repeats them so a category keeps its
# colour from D's schematic to E's rows.
CATEGORY_COLORS = dict(
    zip(
        CATEGORY_ORDER,
        cns.get_hexcolors_from_apalette([0, 5, 2, 1, 4], HOUSE_PALETTE),
        strict=True,
    )
)

# --- Panel G vocabulary -----------------------------------------------------
# The 2b stage's two critical-group tables (WT2nonWT: WT-like and DR < -0.35;
# E2V: spores/germinated/microcolonies and DR > -0.35), one row per gene plus
# its wet-lab verification bucket. Buckets follow the stage's severity order;
# both donuts take the same union order, so a bucket absent from one group
# still gets a zero-count legend row and the two legends read alike.
VERIFICATION_BUCKET_COLUMN = "Verification result bucket"
NOT_VERIFIED_BUCKET = "Not verified"
BUCKET_ORDER = ("E", "very small colonies", "small colonies", "WT", NOT_VERIFIED_BUCKET)
# Each wedge's outside label carries its count and its share of that group's
# whole ring (an unverified call counts in the denominator).
WEDGE_LABEL_TEMPLATE = "{count:,} ({share:.1f}%)"
# One colour per bucket in both donuts: rose for E, purple for very small
# colonies, teal for small colonies, green for WT, furniture grey for an
# unverified call.
BUCKET_COLORS = {
    "E": cns.get_hexcolors_from_apalette([8], HOUSE_PALETTE)[0],
    "very small colonies": cns.get_hexcolors_from_apalette([6], HOUSE_PALETTE)[0],
    "small colonies": CATEGORY_COLORS["small colonies"],
    "WT": CATEGORY_COLORS["WT-like"],
    NOT_VERIFIED_BUCKET: FURNITURE_COLOR,
}

# --- Parameter colours ------------------------------------------------------
# One colour per parameter, used by the equation chip, the guide and the label.
# Cell slots 2 (ochre), 6 (purple) and 4 (green) stay clear of red and teal:
# figure 1 reserves those for the inviable/viable classes, and panel C's inset
# reuses them for the same two classes.
AMPLITUDE_COLOR = cns.get_hexcolors_from_apalette([2], HOUSE_PALETTE)[0]
RATE_COLOR = cns.get_hexcolors_from_apalette([6], HOUSE_PALETTE)[0]
LAG_COLOR = cns.get_hexcolors_from_apalette([4], HOUSE_PALETTE)[0]
# Data and fit take neutral slots so no parameter colour is a data colour.
FIT_COLOR = cns.get_hexcolors_from_apalette([3], HOUSE_PALETTE)[0]
POINT_COLOR = cns.get_hexcolors_from_apalette([9], HOUSE_PALETTE)[0]
CHIP_ALPHA = 0.25
# Panel C's inset must match figure 1, where viable is Cell slot 1 and inviable
# the slot 0 red accent; the two are taken in VIABILITY_GROUPS order.
VIABILITY_COLORS = dict(
    zip(VIABILITY_GROUPS, cns.get_hexcolors_from_apalette([1, 0], HOUSE_PALETTE), strict=True)
)

# Panel C's two histogram recipes: column, range, bin width, colour, x label.
PARAMETER_HISTOGRAMS = (
    (RATE_COLUMN, DR_AXIS_LIMITS, DR_BIN_WIDTH, RATE_COLOR, DR_X_LABEL),
    (LAG_COLUMN, DL_AXIS_LIMITS, DL_BIN_WIDTH, LAG_COLOR, DL_X_LABEL),
)

# --- Panel A drawing sizes --------------------------------------------------
FLOW_TEXT_FONT_PT = 6.5
EQUATION_FONT_PT = 6.5
PLOT_TICK_FONT_PT = 6.5
PLOT_LABEL_FONT_PT = 7.0
EQUATION_LINE_GAP_PT = 0.7
FRACTION_BLOCK_GAP_PT = 1.0
FRACTION_ROW_SPACING_PT = 7.5
FRACTION_BAR_PAD_PT = 1.0
FRACTION_BAR_WIDTH_PT = 0.4
CHIP_PAD_PT = 0.8
CHIP_ROUNDING_PT = 1.0
CURVE_SAMPLES = 300
OBSERVED_MARKER_SIZE = 12.0
OBSERVED_MARKER_EDGE_PT = 0.4
GUIDE_LINE_WIDTH_PT = 1.0
GUIDE_DOT_SIZE = 16.0
ZERO_LINE_WIDTH_PT = 0.5

# --- Panel A text -----------------------------------------------------------
DATA_BOX_TEXT = "Time-series LFC data"
PARAMETER_BOX_TEXT = "Extracted parameters"
PARAMETER_NAMES = (
    (r"$DR$", RATE_COLOR),
    (r"$DL$", LAG_COLOR),
    (r"$A$", AMPLITUDE_COLOR),
)
PARAMETER_NAME_FONT_PT = 7.0
PARAMETER_NAME_GAP_PT = 9.0
PARAMETER_TITLE_NAMES_SPACING_PT = 8.5
X_LABEL = "Generations"
Y_LABEL = r"LFC ($\log_2$)"
ASYMPTOTE_LABEL = r"$A$ (asymptote)"
# The asymptote label sits on the line's right stretch, clear of the delay
# line and the early-time curve.
ASYMPTOTE_LABEL_X = 6.0
RATE_LABEL = r"$DR$ (slope)"
LAG_LABEL = r"$DL$ (intercept)"
# One decimal is the display precision the release's generation grid needs
# (2.352 -> 2.4); a trailing ".0" is dropped so the first tick reads 0.
TICK_DECIMALS = 1
Y_TICK_STEP = 2.0
# The data fill the middle band; the bottom is left for the asymptote label and
# the delay line's lower dot.
Y_PADDING_BOTTOM = 0.28
# Panel A's axes stop at this height: the top band only holds the tangent and
# its labels, so one unit above zero is enough headroom.
ANATOMY_Y_TOP = 1.0
X_PADDING = 0.03
# Panel B needs more room on the left than A: three of its four genes have
# DL = 0, and the delay guide must stay visibly inside the axes instead of
# hugging the spine.
B_X_PADDING_LEFT = 0.09
B_X_PADDING_RIGHT = 0.03
DELAY_BOTTOM_MARGIN = 0.15  # keeps the delay line's lower dot inside the axes

# --- Input contract ---------------------------------------------------------
GENE_FIT_COLUMNS = (
    NAME_COLUMN,
    TIME_POINTS_COLUMN,
    AMPLITUDE_COLUMN,
    RATE_COLUMN,
    LAG_COLUMN,
    R2_COLUMN,
    T_INFLECTION_COLUMN,
    Y_INFLECTION_COLUMN,
    *VALUE_COLUMNS,
    *FITTED_COLUMNS,
)
# Every critical-group donut (G-J) needs only the verification bucket.
CRITICAL_GROUP_COLUMNS = (VERIFICATION_BUCKET_COLUMN,)


# =============================================================================
# 3. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class Figure2Config:
    """Resolved input/output paths for Figure 2."""

    gene_fitting: Path
    schematic: Path
    schematic_f: Path
    schematic_wt2e: Path
    schematic_e2wt: Path
    verification_merged: Path
    critical_genes: Path
    critical_genes_e2v: Path
    output_pdf: Path
    output_review: Path
    canvas_pdf: Path

    def validate(self) -> None:
        """Raise if a required input is missing, then create the output dirs."""
        required_inputs = (
            self.gene_fitting,
            self.schematic,
            self.schematic_f,
            self.schematic_wt2e,
            self.schematic_e2wt,
            self.verification_merged,
            self.critical_genes,
            self.critical_genes_e2v,
        )
        for required in required_inputs:
            if not required.exists():
                raise ValueError(f"Required input not found: {required}")
        for output in [self.output_pdf, self.output_review, self.canvas_pdf]:
            output.parent.mkdir(parents=True, exist_ok=True)


@dataclass(kw_only=True, slots=True, frozen=True)
class GeneFit:
    """One gene's measured time course and its released Gompertz parameters."""

    name: str
    generations: np.ndarray
    observed: np.ndarray
    amplitude: float
    rate: float
    lag: float
    r2: float
    t_inflection: float
    y_inflection: float


@dataclass(kw_only=True, slots=True, frozen=True)
class CategoryDr:
    """One growth category's DR values, in panel row order."""

    category: str
    dr: np.ndarray


@dataclass(frozen=True)
class FormulaPiece:
    """One run of text in the equation, optionally sitting on a colour chip."""

    text: str
    color: str = "black"
    chip: tuple[float, float, float, float] | None = None


# =============================================================================
# 4. DATA PREPARATION (pure; schemas are validated at the I/O boundary)
# =============================================================================
def gompertz(generations: np.ndarray, amplitude: float, rate: float, lag: float) -> np.ndarray:
    """Evaluate the release's Gompertz model, clipped so exp cannot overflow."""
    if amplitude == 0:
        return np.zeros_like(generations)
    alpha = (rate * np.e) / amplitude
    exponent = alpha * (lag - generations) + 1
    return amplitude * np.exp(-np.exp(np.clip(exponent, -700, 700)))


def build_gene_fit(fitting: pd.DataFrame, gene_name: str) -> GeneFit:
    """Select one gene and tie this script's model to its released fit."""
    is_example = fitting[NAME_COLUMN] == gene_name
    matches = fitting.loc[is_example]
    if matches.empty:
        raise ValueError(f"{gene_name} is not in the gene-level fitting table")
    if len(matches) > 1:
        raise ValueError(f"{gene_name} appears {len(matches)} times in the fitting table")

    row = matches.iloc[0]
    generations = np.array(
        [float(point) for point in row[TIME_POINTS_COLUMN].split(",")], dtype=float
    )
    if len(generations) != len(VALUE_COLUMNS):
        raise ValueError(
            f"{gene_name} has {len(generations)} time points for {len(VALUE_COLUMNS)} values"
        )

    amplitude = float(row[AMPLITUDE_COLUMN])
    rate = float(row[RATE_COLUMN])
    lag = float(row[LAG_COLUMN])
    released_fitted = row[list(FITTED_COLUMNS)].to_numpy(dtype=float)
    model_fitted = gompertz(generations, amplitude, rate, lag)
    deviation = float(np.max(np.abs(model_fitted - released_fitted)))
    if deviation > FITTED_TOLERANCE:
        raise ValueError(
            f"{gene_name}: model from A/DR/DL deviates {deviation:.4f} from the released fit"
        )

    return GeneFit(
        name=str(row[NAME_COLUMN]),
        generations=generations,
        observed=row[list(VALUE_COLUMNS)].to_numpy(dtype=float),
        amplitude=amplitude,
        rate=rate,
        lag=lag,
        r2=float(row[R2_COLUMN]),
        t_inflection=float(row[T_INFLECTION_COLUMN]),
        y_inflection=float(row[Y_INFLECTION_COLUMN]),
    )


def build_parameter_distributions(table: pd.DataFrame) -> dict[tuple[str, str], np.ndarray]:
    """Return DR and DL for all genes and each viability group, keyed by (group, parameter)."""
    is_success = table["Status"] == SUCCESS_STATUS
    selected = table.loc[is_success]
    subsets = {ALL_GENES: selected}
    subsets |= {
        group: selected.loc[selected[VIABILITY_COLUMN] == group] for group in VIABILITY_GROUPS
    }
    return {
        (group, column): rows[column].to_numpy(dtype=float)
        for group, rows in subsets.items()
        for column, *_ in PARAMETER_HISTOGRAMS
    }


def build_category_dr(table: pd.DataFrame) -> tuple[CategoryDr, ...]:
    """Return one DR vector per growth category, in panel row order."""
    categories = []
    for category in CATEGORY_ORDER:
        is_category = table[CATEGORY_COLUMN] == category
        values = table.loc[is_category, RATE_COLUMN].to_numpy(dtype=float)
        if len(values) == 0:
            raise ValueError(f"{category!r} has no genes in the verification table")
        categories.append(CategoryDr(category=category, dr=values))
    return tuple(categories)


def adjacent_p_values(categories: tuple[CategoryDr, ...]) -> tuple[float, ...]:
    """Return the two-sided Mann-Whitney U p value of every neighbouring pair."""
    return tuple(
        float(mannwhitneyu(left.dr, right.dr, alternative="two-sided").pvalue)
        for left, right in pairwise(categories)
    )


def format_p_value(p_value: float) -> str:
    """Format a p value as the panel's compact mantissa/E-exponent label."""
    mantissa, exponent = f"{p_value:.1E}".split("E")
    return P_VALUE_TEMPLATE.format(mantissa=mantissa, exponent=int(exponent))


def category_frame(categories: tuple[CategoryDr, ...]) -> pd.DataFrame:
    """Return the long (category, DR) frame the violin plot takes."""
    return pd.DataFrame(
        {
            "category": np.concatenate(
                [np.full(len(category.dr), category.category) for category in categories]
            ),
            "dr": np.concatenate([category.dr for category in categories]),
        }
    )


def category_dr_ticks(limits: tuple[float, float]) -> np.ndarray:
    """Tick the E_TICK_STEP DR grid that falls inside the plotted range."""
    first = np.ceil(limits[0] / E_TICK_STEP) * E_TICK_STEP
    last = np.floor(limits[1] / E_TICK_STEP) * E_TICK_STEP
    return np.arange(first, last + E_TICK_STEP / 2, E_TICK_STEP)


def histogram_edges(low: float, high: float, width: float) -> np.ndarray:
    """Return bin edges covering [low, high], high included in the last bin."""
    return np.arange(low, high + width / 2, width)


def count_axis_ceiling(max_count: float) -> float:
    """Round the tallest bar up to a two-tick count axis ceiling."""
    target = max_count * C_Y_HEADROOM
    base = 10.0 ** floor(log10(target))
    return next(
        multiplier * base for multiplier in C_TICK_MULTIPLIERS if multiplier * base >= target
    )


def display_ticks(generations: np.ndarray) -> list[str]:
    """Format the generation grid at the panel's display precision."""
    labels = []
    for generation in generations:
        label = f"{generation:.{TICK_DECIMALS}f}"
        labels.append(label.removesuffix(".0"))
    return labels


def y_data_bounds(fit: GeneFit, curve: np.ndarray) -> tuple[float, float]:
    """Return the lowest and highest y among the points, the curve and the asymptote."""
    # The asymptote guide is drawn at A even when the sampled curve has not
    # reached it by the last generation, so A must be inside the axes.
    low = min(float(fit.observed.min()), float(curve.min()), fit.amplitude)
    high = max(float(fit.observed.max()), float(curve.max()))
    return low, high


def y_tick_values(low: float, high: float) -> np.ndarray:
    """Tick the 2-unit grid that falls inside the data bounds."""
    first = np.ceil(low / Y_TICK_STEP) * Y_TICK_STEP
    last = np.floor(high / Y_TICK_STEP) * Y_TICK_STEP
    return np.arange(first, last + Y_TICK_STEP / 2, Y_TICK_STEP)


@dataclass(frozen=True)
class EquationLayout:
    """Gompertz equation pieces: first line, stacked fraction, and trailing factor."""

    first_line: tuple[FormulaPiece, ...]
    numerator: tuple[FormulaPiece, ...]
    denominator: tuple[FormulaPiece, ...]
    tail: tuple[FormulaPiece, ...]


def equation_layout() -> EquationLayout:
    """Return the Gompertz equation split into rows, the parameters chipped."""
    return EquationLayout(
        first_line=(
            FormulaPiece(r"$\mathrm{LFC}(t)=$"),
            FormulaPiece(r"$A$", AMPLITUDE_COLOR, to_rgba(AMPLITUDE_COLOR, CHIP_ALPHA)),
            FormulaPiece(r"$\cdot\exp(-\exp[$"),
        ),
        numerator=(
            FormulaPiece(r"$DR$", RATE_COLOR, to_rgba(RATE_COLOR, CHIP_ALPHA)),
            FormulaPiece(r"$\cdot e$"),
        ),
        denominator=(FormulaPiece(r"$A$", AMPLITUDE_COLOR, to_rgba(AMPLITUDE_COLOR, CHIP_ALPHA)),),
        tail=(
            FormulaPiece(r"$($"),
            FormulaPiece(r"$DL$", LAG_COLOR, to_rgba(LAG_COLOR, CHIP_ALPHA)),
            FormulaPiece(r"$-t)+1])$"),
        ),
    )


# =============================================================================
# 5. RENDERING
# =============================================================================
def draw_figure(
    panel_a_fit: GeneFit,
    panel_b_fits: tuple[GeneFit, ...],
    distributions: dict[tuple[str, str], np.ndarray],
    panel_e_categories: tuple[CategoryDr, ...],
    bucket_groups: tuple[tuple[str, pd.DataFrame], ...],
    bucket_order: tuple[str, ...],
    critical_panels: tuple[tuple[str, pd.DataFrame, tuple[float, float]], ...],
    schematic_size_pt: tuple[float, float],
    schematic_f_size_pt: tuple[float, float],
) -> tuple[cns.multipanel, Axes, Axes, tuple[Axes, ...]]:
    """Draw panels A-J and return the multipanel plus the overlay target axes.

    Returns the multipanel itself, not just its figure: cnsplots keeps the
    measured-layout draw callback as a weak reference, so the caller must hold
    the object until the file is written or the panels stay unmeasured. The
    schematic panels' axes (D, F, and H/J's plates) are returned so the caller
    can read their settled boxes for the pypdf overlays.
    """
    mp = cns.multipanel(max_width=CANVAS_WIDTH_PT, unit="pt")
    # A gives up its right margin so C keeps A's row: the two letters plus both
    # panels have to fit inside the 515.28 pt canvas.
    container = mp.panel(
        "A", width=PANEL_WIDTH_PT, height=PANEL_HEIGHT_PT, margin_right=0, margin_bottom=0
    )
    blank_container(container)
    render_panel(container, panel_a_fit)

    container_c = mp.panel(
        "C",
        width=PANEL_C_WIDTH_PT,
        height=PANEL_C_HEIGHT_PT,
        margin_right=0,
        margin_bottom=0,
    )
    blank_container(container_c)
    render_panel_c(container_c, distributions)

    mp.newline()
    # D follows B in the same row, so B gives up its right margin: D's letter
    # column becomes the gap between the two.
    container_b = mp.panel(
        "B",
        width=PANEL_B_WIDTH_PT,
        height=PANEL_B_HEIGHT_PT,
        margin_top=ROW_GAP_PT,
        margin_bottom=0,
        margin_right=0,
    )
    blank_container(container_b)
    render_panel_b(container_b, panel_b_fits)

    # Panel D is the schematic: a blank axes under C, at C's column width, with
    # the height that keeps the PDF page's aspect ratio so the overlay fills it.
    schematic_width_pt, schematic_height_pt = schematic_size_pt
    container_d = mp.panel(
        "D",
        width=PANEL_D_WIDTH_PT,
        height=PANEL_D_WIDTH_PT * schematic_height_pt / schematic_width_pt,
        margin_top=ROW_GAP_PT,
        margin_bottom=0,
        margin_right=0,
    )
    blank_container(container_d)

    # E hangs below D in D's column (its own multipanel subtree), so the right
    # half of the page reads D then E while B keeps running down the left.
    container_e = mp.panel(
        "E",
        width=PANEL_E_WIDTH_PT,
        height=PANEL_E_HEIGHT_PT,
        below="D",
        margin_top=ROW_GAP_PT,
        margin_bottom=0,
        margin_right=0,
    )
    blank_container(container_e)
    render_panel_e(container_e, panel_e_categories)

    # F closes the page on a full-width row of its own: the plate strip is
    # wider than either column above it.
    schematic_f_width_pt, schematic_f_height_pt = schematic_f_size_pt
    mp.newline()
    container_f = mp.panel(
        "F",
        width=PANEL_F_WIDTH_PT,
        height=PANEL_F_WIDTH_PT * schematic_f_height_pt / schematic_f_width_pt,
        margin_top=ROW_GAP_PT,
        margin_bottom=0,
        margin_right=0,
    )
    blank_container(container_f)

    # G hangs below F on a row of its own: the labelled donuts plus the shared
    # legend still fit the canvas width.
    mp.newline()
    container_g = mp.panel(
        "G",
        width=PANEL_G_WIDTH_PT,
        height=G_DONUT_SIZE_PT,
        margin_top=ROW_GAP_PT,
        margin_bottom=0,
    )
    render_panel_g(container_g, bucket_groups, bucket_order)

    plate_axes = draw_critical_panels(mp, critical_panels, bucket_order)
    return mp, container_d, container_f, plate_axes


def draw_critical_panels(
    mp: cns.multipanel,
    critical_panels: tuple[tuple[str, pd.DataFrame, tuple[float, float]], ...],
    bucket_order: tuple[str, ...],
) -> tuple[Axes, ...]:
    """Draw H and J side by side and return their pypdf-overlay target axes."""
    mp.newline()
    plate_axes = []
    donut_axes = []
    for letter, (group, table, page_size) in zip(
        CRITICAL_PANEL_LETTERS, critical_panels, strict=True
    ):
        plate_width_pt = CRITICAL_ROW_HEIGHT_PT * page_size[0] / page_size[1]
        donut_left_pt = plate_width_pt + CRITICAL_PLATE_GAP_PT
        panel_width_pt = donut_left_pt + CRITICAL_DONUT_SIZE_PT + CRITICAL_RIGHT_PAD_PT
        container = mp.panel(
            letter,
            width=panel_width_pt,
            height=CRITICAL_ROW_HEIGHT_PT,
            margin_top=ROW_GAP_PT,
            margin_bottom=0,
            margin_right=0,
        )
        blank_container(container)
        container.set_xlim(0, panel_width_pt)
        container.set_ylim(0, CRITICAL_ROW_HEIGHT_PT)

        plate = container.inset_axes((0, 0, plate_width_pt / panel_width_pt, 1))
        blank_container(plate)
        plate_axes.append(plate)

        donut = container.inset_axes(
            (
                donut_left_pt / panel_width_pt,
                (CRITICAL_ROW_HEIGHT_PT - CRITICAL_DONUT_SIZE_PT) / 2 / CRITICAL_ROW_HEIGHT_PT,
                CRITICAL_DONUT_SIZE_PT / panel_width_pt,
                CRITICAL_DONUT_SIZE_PT / CRITICAL_ROW_HEIGHT_PT,
            )
        )
        render_critical_donut(donut, group, table, bucket_order)
        donut_axes.append(donut)

    # Both donuts share the last one's legend, as in G: the two wedge sets use
    # the same buckets, so one legend names both colours.
    for donut in donut_axes[:-1]:
        legend = donut.get_legend()
        assert legend is not None
        legend.remove()
    legend = donut_axes[-1].get_legend()
    assert legend is not None
    legend.set_title("Verification results")
    legend.set_bbox_to_anchor((CRITICAL_LEGEND_ANCHOR_X, 1.02))
    return tuple(plate_axes)


def blank_container(container: Axes) -> None:
    """Clear the ticks, turn the axis off and give the container a pt coordinate system."""
    # Clear the ticks before turning the axis off: multipanel measures y-axis
    # decoration even on an axis-off axes, and placeholder ticks would widen
    # the panel's left reserve.
    container.set_xticks([])
    container.set_yticks([])
    container.set_axis_off()


def render_panel(container: Axes, fit: GeneFit) -> None:
    """Draw the flow column, the horizontal arrow and the anatomy plot."""
    # The container's data coordinates are points, so every box and arrow below
    # is placed in the panel's own pt geometry.
    container.set_xlim(0, PANEL_WIDTH_PT)
    container.set_ylim(0, PANEL_HEIGHT_PT)
    draw_flow(container)
    draw_horizontal_arrow(container)

    plot = container.inset_axes(
        (
            PLOT_X_PT / PANEL_WIDTH_PT,
            PLOT_Y_PT / PANEL_HEIGHT_PT,
            PLOT_WIDTH_PT / PANEL_WIDTH_PT,
            PLOT_HEIGHT_PT / PANEL_HEIGHT_PT,
        )
    )
    render_anatomy_plot(plot, fit)


def render_panel_c(container: Axes, distributions: dict[tuple[str, str], np.ndarray]) -> None:
    """Draw the all-gene DR and DL histograms, each with the viability split inset."""
    container.set_xlim(0, PANEL_C_WIDTH_PT)
    container.set_ylim(0, PANEL_C_HEIGHT_PT)
    for column, (parameter, hist_range, bin_width, color, xlabel) in enumerate(
        PARAMETER_HISTOGRAMS
    ):
        edges = histogram_edges(hist_range[0], hist_range[1], bin_width)
        x_pt = C_PLOT_X_PT + column * (C_PLOT_WIDTH_PT + C_COLUMN_GAP_PT)
        ax = container.inset_axes(
            (
                x_pt / PANEL_C_WIDTH_PT,
                C_PLOT_Y_PT / PANEL_C_HEIGHT_PT,
                C_PLOT_WIDTH_PT / PANEL_C_WIDTH_PT,
                PLOT_HEIGHT_PT / PANEL_C_HEIGHT_PT,
            )
        )
        values = distributions[(ALL_GENES, parameter)]
        y_max = count_axis_ceiling(float(np.histogram(values, bins=edges)[0].max()))
        render_distribution_axes(ax, values, edges, color, xlabel, y_max)
        render_viability_inset(ax, distributions, parameter, edges, column)
    container.text(
        C_Y_LABEL_CENTER_X_PT,
        C_PLOT_Y_PT + PLOT_HEIGHT_PT / 2,
        COUNT_Y_LABEL,
        rotation=90,
        ha="center",
        va="center",
        fontsize=PLOT_LABEL_FONT_PT,
    )


def render_distribution_axes(
    ax: Axes,
    values: np.ndarray,
    edges: np.ndarray,
    color: str,
    xlabel: str,
    y_max: float,
) -> None:
    """Draw the all-gene count histogram on its own two-tick count axis."""
    cns.histplot(x=values, bins=edges, color=color, ax=ax, legend=False)
    ax.set_xlim(edges[0], edges[-1])
    ax.set_ylim(0, y_max)
    ax.set_yticks([0.0, y_max], [f"{0:,.0f}", f"{y_max:,.0f}"])
    ax.set_ylabel("")
    ax.set_xlabel(xlabel, fontsize=PLOT_LABEL_FONT_PT)
    ax.tick_params(axis="both", labelsize=PLOT_TICK_FONT_PT)
    # Both count axes label the left edge of their plot, so the scale is read on
    # the same side in either histogram; C_COLUMN_GAP_PT holds the right plot's
    # labels. The y ticks carry no mark: beside a positive count the dash reads
    # as a minus sign (1,500 -> -1,500).
    ax.tick_params(axis="y", length=0)


def render_viability_inset(
    ax: Axes,
    distributions: dict[tuple[str, str], np.ndarray],
    parameter: str,
    edges: np.ndarray,
    column: int,
) -> None:
    """Stack two mini histograms in the empty corner, each printing its count ceiling."""
    x_pt = C_INSET_X_PT[column]
    row_band_pt = C_INSET_LABEL_BAND_PT + C_INSET_MINI_HEIGHT_PT
    for row, group in enumerate(VIABILITY_GROUPS):
        bottom_pt = C_INSET_TOP_PT - (row + 1) * row_band_pt
        mini = ax.inset_axes(
            (
                x_pt / C_PLOT_WIDTH_PT,
                bottom_pt / PLOT_HEIGHT_PT,
                C_INSET_WIDTH_PT / C_PLOT_WIDTH_PT,
                C_INSET_MINI_HEIGHT_PT / PLOT_HEIGHT_PT,
            )
        )
        values = distributions[(group, parameter)]
        y_max = count_axis_ceiling(float(np.histogram(values, bins=edges)[0].max()))
        cns.histplot(x=values, bins=edges, color=VIABILITY_COLORS[group], ax=mini, legend=False)
        mini.set_xlim(edges[0], edges[-1])
        mini.set_ylim(0, y_max)
        mini.set_axis_off()
        ax.text(
            x_pt / C_PLOT_WIDTH_PT,
            (bottom_pt + C_INSET_MINI_HEIGHT_PT) / PLOT_HEIGHT_PT,
            f"{group} (max {y_max:,.0f})",
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=C_INSET_LABEL_FONT_PT,
            fontstyle="italic",
        )


def render_panel_b(container: Axes, fits: tuple[GeneFit, ...]) -> None:
    """Draw the 2 x 2 grid of example fits at panel A's plot footprint."""
    container.set_xlim(0, PANEL_B_WIDTH_PT)
    container.set_ylim(0, PANEL_B_HEIGHT_PT)
    n_rows = ceil(len(fits) / B_GRID_COLUMNS)
    data_bounds, y_limits = panel_b_y_limits(fits)
    x_limits = panel_b_x_limits(fits[0])
    for index, fit in enumerate(fits):
        row, column = divmod(index, B_GRID_COLUMNS)
        x_pt, y_pt = panel_b_position(index, n_rows)
        ax = container.inset_axes(
            (
                x_pt / PANEL_B_WIDTH_PT,
                y_pt / PANEL_B_HEIGHT_PT,
                B_MINI_WIDTH_PT / PANEL_B_WIDTH_PT,
                B_MINI_HEIGHT_PT / PANEL_B_HEIGHT_PT,
            )
        )
        render_example_axes(
            ax,
            fit,
            x_limits,
            y_limits,
            data_bounds,
            show_y_labels=column == 0,
            show_x_labels=row == n_rows - 1,
        )
    add_panel_b_labels(container, n_rows)
    add_panel_b_table(container, fits)


def panel_b_position(index: int, n_rows: int) -> tuple[float, float]:
    """Return one mini axes' lower-left corner in panel B points, top row first."""
    row, column = divmod(index, B_GRID_COLUMNS)
    x_pt = B_LEFT_DECORATION_PT + column * (B_MINI_WIDTH_PT + B_COLUMN_GAP_PT)
    y_pt = (
        B_TABLE_BAND_PT
        + B_BOTTOM_DECORATION_PT
        + (n_rows - 1 - row) * (B_MINI_HEIGHT_PT + B_ROW_GAP_PT)
    )
    return x_pt, y_pt


def panel_b_y_limits(
    fits: tuple[GeneFit, ...],
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Return the shared data bounds and the padded y limits across the example fits."""
    bounds = [y_data_bounds(fit, fit_curve(fit)[1]) for fit in fits]
    low = min(bound[0] for bound in bounds)
    high = max(bound[1] for bound in bounds)
    span = high - low
    return (low, high), (low - B_Y_PADDING_BOTTOM * span, high + B_Y_PADDING_TOP * span)


def render_example_axes(
    ax: Axes,
    fit: GeneFit,
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
    data_bounds: tuple[float, float],
    show_y_labels: bool,
    show_x_labels: bool,
) -> None:
    """Draw one example gene under the grid's shared axes conventions."""
    curve_x, curve_y = fit_curve(fit)
    draw_fit_series(ax, fit, curve_x, curve_y)
    ax.set_xlim(*x_limits)
    ax.set_ylim(*y_limits)
    draw_asymptote_guide(ax, fit, x_limits[1], with_label=False)
    draw_rate_guide(ax, fit, x_limits[0], x_limits[1], y_limits[1], y_limits[0], with_label=False)
    draw_delay_guide(ax, fit, y_limits[0], with_label=False)
    ax.set_xticks(fit.generations, display_ticks(fit.generations))
    ax.set_yticks(y_tick_values(*data_bounds))
    ax.tick_params(
        axis="both",
        labelsize=PLOT_TICK_FONT_PT,
        labelleft=show_y_labels,
        labelbottom=show_x_labels,
    )
    ax.set_title(fit.name, fontstyle="italic", fontweight="bold")


def add_panel_b_labels(container: Axes, n_rows: int) -> None:
    """Centre one x label and one rotated y label on the whole grid."""
    grid_height_pt = n_rows * B_MINI_HEIGHT_PT + (n_rows - 1) * B_ROW_GAP_PT
    grid_width_pt = B_GRID_COLUMNS * B_MINI_WIDTH_PT + (B_GRID_COLUMNS - 1) * B_COLUMN_GAP_PT
    container.text(
        B_Y_LABEL_CENTER_X_PT,
        B_TABLE_BAND_PT + B_BOTTOM_DECORATION_PT + grid_height_pt / 2,
        Y_LABEL,
        rotation=90,
        ha="center",
        va="center",
        fontsize=PLOT_LABEL_FONT_PT,
    )
    container.text(
        B_LEFT_DECORATION_PT + grid_width_pt / 2,
        B_TABLE_BAND_PT + B_X_LABEL_BOTTOM_PT,
        X_LABEL,
        ha="center",
        va="bottom",
        fontsize=PLOT_LABEL_FONT_PT,
    )


def add_panel_b_table(container: Axes, fits: tuple[GeneFit, ...]) -> None:
    """Write the four genes' fitted values and R2 in one table under the grid."""
    table_height = B_TABLE_HEADER_HEIGHT_PT + len(fits) * B_TABLE_ROW_HEIGHT_PT
    header_y = B_TABLE_BOTTOM_PT + table_height - B_TABLE_HEADER_HEIGHT_PT / 2
    container.text(
        B_TABLE_GENE_X_PT,
        header_y,
        "Gene",
        ha="left",
        va="center",
        fontsize=B_TABLE_FONT_PT,
        color=FURNITURE_COLOR,
    )
    headers = (
        (r"$A$", B_TABLE_AMPLITUDE_RIGHT_PT, AMPLITUDE_COLOR),
        (r"$DR$", B_TABLE_RATE_RIGHT_PT, RATE_COLOR),
        (r"$DL$", B_TABLE_LAG_RIGHT_PT, LAG_COLOR),
        (r"$R^2$", B_TABLE_R2_RIGHT_PT, FURNITURE_COLOR),
    )
    for text, x_pt, color in headers:
        container.text(
            x_pt, header_y, text, ha="right", va="center", fontsize=B_TABLE_FONT_PT, color=color
        )
    container.plot(
        [B_TABLE_GENE_X_PT, B_TABLE_R2_RIGHT_PT],
        [B_TABLE_RULE_Y_PT, B_TABLE_RULE_Y_PT],
        color=FURNITURE_COLOR,
        linewidth=0.4,
        zorder=1,
    )

    for index, fit in enumerate(fits):
        row_y = (
            header_y
            - B_TABLE_HEADER_HEIGHT_PT / 2
            - B_TABLE_ROW_HEIGHT_PT / 2
            - index * B_TABLE_ROW_HEIGHT_PT
        )
        lag = 0.0 if fit.lag == 0 else fit.lag
        container.text(
            B_TABLE_GENE_X_PT,
            row_y,
            fit.name,
            ha="left",
            va="center",
            fontsize=B_TABLE_FONT_PT,
            fontstyle="italic",
        )
        values = (
            (f"{fit.amplitude:.2f}", B_TABLE_AMPLITUDE_RIGHT_PT, AMPLITUDE_COLOR),
            (f"{fit.rate:.2f}", B_TABLE_RATE_RIGHT_PT, RATE_COLOR),
            (f"{lag:.2f}", B_TABLE_LAG_RIGHT_PT, LAG_COLOR),
            (f"{fit.r2:.3f}", B_TABLE_R2_RIGHT_PT, FURNITURE_COLOR),
        )
        for text, x_pt, color in values:
            container.text(
                x_pt, row_y, text, ha="right", va="center", fontsize=B_TABLE_FONT_PT, color=color
            )


def render_panel_e(container: Axes, categories: tuple[CategoryDr, ...]) -> None:
    """Draw the DR violins by growth category and their neighbouring-pair p values."""
    container.set_xlim(0, PANEL_E_WIDTH_PT)
    container.set_ylim(0, PANEL_E_HEIGHT_PT)
    labels = [category.category for category in categories]
    ax = container.inset_axes(
        (
            E_PLOT_X_PT / PANEL_E_WIDTH_PT,
            E_PLOT_Y_PT / PANEL_E_HEIGHT_PT,
            E_PLOT_WIDTH_PT / PANEL_E_WIDTH_PT,
            E_PLOT_HEIGHT_PT / PANEL_E_HEIGHT_PT,
        )
    )
    cns.violinplot(
        data=category_frame(categories),
        x="dr",
        y="category",
        order=labels,
        width=E_VIOLIN_WIDTH,
        add_box=True,
        ax=ax,
        # seaborn's default normalises each body's area, so a dense row draws
        # thinner than a sparse one; every violin gets the same maximum width
        # instead, and the rows read as one comparable set.
        density_norm="width",
        # cnsplots turns the embedded box's fliers off; show them as hollow
        # circles, one Line2D per row.
        box_kws={
            "showfliers": True,
            "flierprops": {
                "marker": "o",
                "markerfacecolor": "none",
                "markersize": E_OUTLIER_MARKER_SIZE_PT,
                "markeredgewidth": E_OUTLIER_EDGE_WIDTH_PT,
                "alpha": E_OUTLIER_ALPHA,
            },
        },
    )
    # The violin bodies are the collections, one per category in `order`; the
    # embedded box is a patch and keeps its white fill.
    for body, color in zip(
        ax.collections, [CATEGORY_COLORS[label] for label in labels], strict=True
    ):
        body.set_facecolor(color)
        body.set_edgecolor(color)
    # The fliers are the marker-only lines, one per category in `order`; ring
    # each row's outliers in that row's colour.
    fliers = [line for line in ax.lines if line.get_marker() == "o"]
    for flier, label in zip(fliers, labels, strict=True):
        flier.set_markeredgecolor(CATEGORY_COLORS[label])
    ax.set_yticks(
        range(len(categories)),
        [
            CATEGORY_LABEL_TEMPLATE.format(category=category.category, count=len(category.dr))
            for category in categories
        ],
    )
    ax.set_ylim(-E_ROW_PAD, len(categories) - 1 + E_ROW_PAD)
    ax.invert_yaxis()
    ax.set_xlim(*DR_AXIS_LIMITS)
    ax.set_xticks(category_dr_ticks(DR_AXIS_LIMITS))
    ax.set_xlabel(DR_X_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.set_ylabel("")
    ax.tick_params(axis="both", labelsize=PLOT_TICK_FONT_PT)
    draw_essentiality_brackets(ax, categories)
    draw_p_value_ladder(ax, categories)


def row_axes_fraction(ax: Axes, position: float) -> float:
    """Return the axes fraction of one categorical row centre."""
    display = ax.transData.transform((0.0, position))
    return float(ax.transAxes.inverted().transform(display)[1])


def draw_essentiality_brackets(ax: Axes, categories: tuple[CategoryDr, ...]) -> None:
    """Bracket the two essentiality groups left of the row labels."""
    tick = E_GROUP_TICK_PT / E_PLOT_WIDTH_PT
    gap = E_GROUP_ROW_GAP_PT / E_PLOT_HEIGHT_PT
    bracket_x = (E_GROUP_LINE_X_PT - E_PLOT_X_PT) / E_PLOT_WIDTH_PT
    label_x = (E_GROUP_LABEL_X_PT - E_PLOT_X_PT) / E_PLOT_WIDTH_PT
    bounds = ((0, E_ESSENTIALITY_SPLIT - 1), (E_ESSENTIALITY_SPLIT, len(categories) - 1))
    for label, (first, last) in zip(E_ESSENTIALITY_LABELS, bounds, strict=True):
        upper = row_axes_fraction(ax, first)
        lower = row_axes_fraction(ax, last)
        top = max(upper, lower) - gap
        bottom = min(upper, lower) + gap
        ax.plot(
            [bracket_x + tick, bracket_x, bracket_x, bracket_x + tick],
            [top, top, bottom, bottom],
            color=FURNITURE_COLOR,
            linewidth=E_GROUP_LINE_WIDTH_PT,
            clip_on=False,
            transform=ax.transAxes,
            solid_capstyle="butt",
        )
        ax.text(
            label_x,
            (top + bottom) / 2,
            label,
            transform=ax.transAxes,
            ha="center",
            va="center",
            rotation=90,
            fontsize=E_GROUP_FONT_PT,
            fontweight="bold",
            clip_on=False,
        )


def draw_p_value_ladder(ax: Axes, categories: tuple[CategoryDr, ...]) -> None:
    """Bracket each neighbouring pair right of the plot and write its p value."""
    tick = E_BRACKET_TICK_PT / E_PLOT_WIDTH_PT
    gap = E_PVALUE_GAP_PT / E_PLOT_WIDTH_PT
    row_gap = E_BRACKET_ROW_GAP_PT / E_PLOT_HEIGHT_PT
    bracket_x = 1 + E_BRACKET_OFFSET_PT / E_PLOT_WIDTH_PT
    for index, p_value in enumerate(adjacent_p_values(categories)):
        upper = row_axes_fraction(ax, index)
        lower = row_axes_fraction(ax, index + 1)
        top = max(upper, lower) - row_gap
        bottom = min(upper, lower) + row_gap
        ax.plot(
            [bracket_x - tick, bracket_x, bracket_x, bracket_x - tick],
            [top, top, bottom, bottom],
            color=SIGNIFICANCE_COLOR,
            linewidth=E_BRACKET_LINE_WIDTH_PT,
            clip_on=False,
            transform=ax.transAxes,
            solid_capstyle="butt",
        )
        ax.text(
            bracket_x + gap,
            (top + bottom) / 2,
            format_p_value(p_value),
            transform=ax.transAxes,
            ha="left",
            va="center",
            fontsize=E_PVALUE_FONT_PT,
            color=SIGNIFICANCE_COLOR,
            clip_on=False,
        )


def render_panel_g(
    container: Axes,
    groups: tuple[tuple[str, pd.DataFrame], ...],
    order: tuple[str, ...],
) -> None:
    """Draw the critical groups' verification donuts side by side."""
    blank_container(container)
    donut_axes = []
    for index, (group, table) in enumerate(groups):
        left = index * (G_COLUMN_WIDTH_PT + G_DONUT_GAP_PT) + G_LABEL_PAD_PT
        donut = container.inset_axes(
            (left / PANEL_G_WIDTH_PT, 0, G_DONUT_SIZE_PT / PANEL_G_WIDTH_PT, 1)
        )
        cns.donutplot(
            data=table, x=VERIFICATION_BUCKET_COLUMN, order=list(order), legend="right", ax=donut
        )
        for wedge, bucket in zip(donut.patches, order, strict=True):
            wedge.set_facecolor(BUCKET_COLORS[bucket])

        donut.set_title(group, fontsize=PLOT_LABEL_FONT_PT)
        # cnsplots writes the column name in the hole; the hole carries the
        # group size here.
        for text in donut.texts:
            if text.get_text() == VERIFICATION_BUCKET_COLUMN:
                text.set_text(f"{len(table):,}\ngenes")
        add_wedge_labels(donut, table, order)
        donut_axes.append(donut)

    # Both donuts share the last one's legend; an earlier legend would sit
    # between the two donuts. The group titles are one word each, so the phrase
    # they drop ("verification results") becomes the legend's title instead of
    # a subtitle row.
    for donut in donut_axes[:-1]:
        legend = donut.get_legend()
        assert legend is not None
        legend.remove()
    legend = donut_axes[-1].get_legend()
    assert legend is not None
    legend.set_title("Verification results")
    legend.set_bbox_to_anchor((G_LEGEND_ANCHOR_X, 1.02))
    # cnsplots' legend entries are proxy patches coloured by position, not the
    # wedges, so they need the same repaint as the ring.
    for _, bucket, handle in zip(legend.get_texts(), order, legend.get_patches(), strict=True):
        handle.set_facecolor(BUCKET_COLORS[bucket])
        handle.set_color(BUCKET_COLORS[bucket])


def add_wedge_labels(donut: Axes, table: pd.DataFrame, order: tuple[str, ...]) -> None:
    """Write each visible wedge's count and group share outside the ring."""
    counts = table[VERIFICATION_BUCKET_COLUMN].value_counts().reindex(order, fill_value=0)
    assert int(counts.sum()) == len(table)  # the labels account for the whole ring

    wedges = (cast(Wedge, patch) for patch in donut.patches)
    for wedge, bucket in zip(wedges, order, strict=True):
        count = int(counts[bucket])
        if count == 0:
            continue
        mid = np.deg2rad((wedge.theta1 + wedge.theta2) / 2)
        cosine, sine = float(np.cos(mid)), float(np.sin(mid))
        # shortcut: labels sit at a fixed radius on each wedge's bisector, so
        # two small neighbouring wedges could collide; add vertical spreading if
        # a new release produces that.
        donut.text(
            cosine * G_LABEL_RADIUS,
            sine * G_LABEL_RADIUS,
            WEDGE_LABEL_TEMPLATE.format(count=count, share=100 * count / len(table)),
            ha="left" if cosine >= 0 else "right",
            va="center",
            fontsize=G_LABEL_FONT_PT,
        )


def render_critical_donut(
    donut: Axes,
    group: str,
    table: pd.DataFrame,
    order: tuple[str, ...],
) -> None:
    """Draw one critical group's verification donut beside its tetrad plates."""
    present = set(table[VERIFICATION_BUCKET_COLUMN])
    labels = tuple(bucket for bucket in order if bucket in present)
    cns.donutplot(
        data=table, x=VERIFICATION_BUCKET_COLUMN, order=list(labels), legend="right", ax=donut
    )
    for wedge, bucket in zip(donut.patches, labels, strict=True):
        wedge.set_facecolor(BUCKET_COLORS[bucket])
    for text in donut.texts:
        if text.get_text() == VERIFICATION_BUCKET_COLUMN:
            text.set_text(f"{len(table):,}\ngenes")

    donut.set_title(group, fontsize=PLOT_LABEL_FONT_PT)
    add_wedge_labels(donut, table, labels)
    legend = donut.get_legend()
    assert legend is not None
    for _, bucket, handle in zip(legend.get_texts(), labels, legend.get_patches(), strict=True):
        handle.set_facecolor(BUCKET_COLORS[bucket])
        handle.set_color(BUCKET_COLORS[bucket])


def draw_flow(container: Axes) -> None:
    """Draw the three stacked flow boxes, their arrows, and the fitted equation."""
    draw_box(container, DATA_BOX_Y_PT, DATA_BOX_HEIGHT_PT)
    container.text(
        FLOW_CENTER_X_PT,
        DATA_BOX_Y_PT + DATA_BOX_HEIGHT_PT / 2,
        DATA_BOX_TEXT,
        ha="center",
        va="center",
        fontsize=FLOW_TEXT_FONT_PT,
    )
    draw_vertical_arrow(container, DATA_BOX_Y_PT, FORMULA_BOX_Y_PT + FORMULA_BOX_HEIGHT_PT)

    draw_box(container, FORMULA_BOX_Y_PT, FORMULA_BOX_HEIGHT_PT)
    draw_equation(container)

    draw_vertical_arrow(container, FORMULA_BOX_Y_PT, PARAMETER_BOX_Y_PT + PARAMETER_BOX_HEIGHT_PT)
    draw_box(container, PARAMETER_BOX_Y_PT, PARAMETER_BOX_HEIGHT_PT)
    container.text(
        FLOW_CENTER_X_PT,
        PARAMETER_BOX_Y_PT + PARAMETER_BOX_HEIGHT_PT / 2 + PARAMETER_TITLE_NAMES_SPACING_PT / 2,
        PARAMETER_BOX_TEXT,
        ha="center",
        va="center",
        fontsize=FLOW_TEXT_FONT_PT,
    )
    draw_parameter_names(container)


def draw_box(container: Axes, y_pt: float, height_pt: float) -> None:
    """Draw one rounded flow box in the left column."""
    container.add_patch(
        FancyBboxPatch(
            (FLOW_X_PT, y_pt),
            FLOW_WIDTH_PT,
            height_pt,
            boxstyle="round,pad=0,rounding_size=2.0",
            linewidth=BOX_EDGE_PT,
            edgecolor=FURNITURE_COLOR,
            facecolor=BOX_FACE_COLOR,
            zorder=1,
        )
    )


def draw_vertical_arrow(container: Axes, tail_pt: float, head_pt: float) -> None:
    """Draw the arrow between two stacked flow boxes."""
    container.add_patch(
        FancyArrowPatch(
            (FLOW_CENTER_X_PT, tail_pt),
            (FLOW_CENTER_X_PT, head_pt),
            arrowstyle="-|>",
            mutation_scale=ARROW_HEAD_SCALE,
            color=FURNITURE_COLOR,
            linewidth=ARROW_LINE_WIDTH_PT,
            shrinkA=0,
            shrinkB=0,
            zorder=2,
        )
    )


def draw_horizontal_arrow(container: Axes) -> None:
    """Draw the arrow from the flow column to the anatomy plot."""
    container.add_patch(
        FancyArrowPatch(
            (FLOW_X_PT + FLOW_WIDTH_PT, FLOW_ARROW_Y_PT),
            (FLOW_ARROW_END_X_PT, FLOW_ARROW_Y_PT),
            arrowstyle="-|>",
            mutation_scale=FLOW_ARROW_HEAD_SCALE,
            color=FURNITURE_COLOR,
            linewidth=ARROW_LINE_WIDTH_PT,
            shrinkA=0,
            shrinkB=0,
            zorder=2,
        )
    )


def text_extent_pt(container: Axes, text: str, fontsize: float) -> tuple[float, float]:
    """Measure a text's rendered width and height in points."""
    renderer = cast(FigureCanvasAgg, container.figure.canvas).get_renderer()
    artist = container.text(0, 0, text, fontsize=fontsize)
    bbox = artist.get_window_extent(renderer)
    artist.remove()
    return bbox.width * 72 / container.figure.dpi, bbox.height * 72 / container.figure.dpi


def draw_equation(container: Axes) -> None:
    """Draw the two-line equation with a stacked fraction, centred in the formula box."""
    layout = equation_layout()
    center_y = FORMULA_BOX_Y_PT + FORMULA_BOX_HEIGHT_PT / 2
    fraction_h = (
        FRACTION_ROW_SPACING_PT
        + (row_height(container, layout.numerator) + row_height(container, layout.denominator)) / 2
    )
    line_h = row_height(container, layout.first_line)
    top_y = center_y + (line_h + FRACTION_BLOCK_GAP_PT + fraction_h) / 2
    line_y = top_y - line_h / 2
    fraction_y = top_y - line_h - FRACTION_BLOCK_GAP_PT - fraction_h / 2

    draw_equation_row(
        container,
        layout.first_line,
        FLOW_CENTER_X_PT - row_width(container, layout.first_line) / 2,
        line_y,
    )

    # Second line: tall parentheses around the stacked fraction, then the trailing factor.
    open_text = r"$($"
    close_text = r"$)$"
    open_h = text_extent_pt(container, open_text, EQUATION_FONT_PT)[1]
    paren_font_pt = EQUATION_FONT_PT * fraction_h / open_h
    open_w = text_extent_pt(container, open_text, paren_font_pt)[0]
    close_w = text_extent_pt(container, close_text, paren_font_pt)[0]
    fraction_w = max(
        row_width(container, layout.numerator), row_width(container, layout.denominator)
    )
    tail_w = row_width(container, layout.tail)
    total_w = open_w + fraction_w + close_w + tail_w + 3 * EQUATION_LINE_GAP_PT
    x_pt = FLOW_CENTER_X_PT - total_w / 2
    container.text(
        x_pt, fraction_y, open_text, ha="left", va="center", fontsize=paren_font_pt, zorder=5
    )
    x_pt += open_w + EQUATION_LINE_GAP_PT
    draw_fraction(container, layout.numerator, layout.denominator, x_pt, fraction_y, fraction_w)
    x_pt += fraction_w + EQUATION_LINE_GAP_PT
    container.text(
        x_pt, fraction_y, close_text, ha="left", va="center", fontsize=paren_font_pt, zorder=5
    )
    x_pt += close_w + EQUATION_LINE_GAP_PT
    draw_equation_row(container, layout.tail, x_pt, fraction_y)


def row_width(container: Axes, pieces: tuple[FormulaPiece, ...]) -> float:
    """Measure one equation row's width in points."""
    widths = [text_extent_pt(container, piece.text, EQUATION_FONT_PT)[0] for piece in pieces]
    return sum(widths) + EQUATION_LINE_GAP_PT * (len(pieces) - 1)


def row_height(container: Axes, pieces: tuple[FormulaPiece, ...]) -> float:
    """Measure one equation row's tallest text in points."""
    return max(text_extent_pt(container, piece.text, EQUATION_FONT_PT)[1] for piece in pieces)


def draw_equation_row(
    container: Axes, pieces: tuple[FormulaPiece, ...], x_pt: float, y_pt: float
) -> None:
    """Draw one equation row left-to-right, with each chip behind its text."""
    widths = [text_extent_pt(container, piece.text, EQUATION_FONT_PT)[0] for piece in pieces]
    for piece, width_pt in zip(pieces, widths, strict=True):
        artist = container.text(
            x_pt,
            y_pt,
            piece.text,
            ha="left",
            va="center",
            fontsize=EQUATION_FONT_PT,
            color=piece.color,
            zorder=5,
        )
        if piece.chip is not None:
            draw_chip(container, artist, piece.chip)
        x_pt += width_pt + EQUATION_LINE_GAP_PT


def draw_fraction(
    container: Axes,
    numerator: tuple[FormulaPiece, ...],
    denominator: tuple[FormulaPiece, ...],
    x_pt: float,
    center_y_pt: float,
    width_pt: float,
) -> None:
    """Stack numerator over denominator around a horizontal bar."""
    numerator_w = row_width(container, numerator)
    denominator_w = row_width(container, denominator)
    draw_equation_row(
        container,
        numerator,
        x_pt + (width_pt - numerator_w) / 2,
        center_y_pt + FRACTION_ROW_SPACING_PT / 2,
    )
    draw_equation_row(
        container,
        denominator,
        x_pt + (width_pt - denominator_w) / 2,
        center_y_pt - FRACTION_ROW_SPACING_PT / 2,
    )
    container.plot(
        [x_pt - FRACTION_BAR_PAD_PT, x_pt + width_pt + FRACTION_BAR_PAD_PT],
        [center_y_pt, center_y_pt],
        color="black",
        linewidth=FRACTION_BAR_WIDTH_PT,
        solid_capstyle="butt",
        zorder=5,
    )


def draw_chip(container: Axes, artist: Text, chip: tuple[float, float, float, float]) -> None:
    """Draw a rounded tint behind one parameter name in the equation."""
    renderer = cast(FigureCanvasAgg, container.figure.canvas).get_renderer()
    bbox = artist.get_window_extent(renderer)
    inverse = container.transData.inverted()
    (x0, y0), (x1, y1) = inverse.transform([[bbox.x0, bbox.y0], [bbox.x1, bbox.y1]])
    container.add_patch(
        FancyBboxPatch(
            (x0 - CHIP_PAD_PT, y0 - CHIP_PAD_PT),
            (x1 - x0) + 2 * CHIP_PAD_PT,
            (y1 - y0) + 2 * CHIP_PAD_PT,
            boxstyle=f"round,pad=0,rounding_size={CHIP_ROUNDING_PT}",
            facecolor=chip,
            edgecolor="none",
            zorder=4,
        )
    )


def draw_parameter_names(container: Axes) -> None:
    """Draw the extracted parameters in their colours, centred in their box."""
    widths = [
        text_extent_pt(container, text, PARAMETER_NAME_FONT_PT)[0] for text, _ in PARAMETER_NAMES
    ]
    total = sum(widths) + PARAMETER_NAME_GAP_PT * (len(PARAMETER_NAMES) - 1)
    x_pt = FLOW_CENTER_X_PT - total / 2
    for (text, color), width_pt in zip(PARAMETER_NAMES, widths, strict=True):
        container.text(
            x_pt,
            PARAMETER_BOX_Y_PT + PARAMETER_BOX_HEIGHT_PT / 2 - PARAMETER_TITLE_NAMES_SPACING_PT / 2,
            text,
            ha="left",
            va="center",
            fontsize=PARAMETER_NAME_FONT_PT,
            color=color,
            fontweight="bold",
        )
        x_pt += width_pt + PARAMETER_NAME_GAP_PT


def fit_curve(fit: GeneFit) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate the fitted curve on a dense grid."""
    curve_x = np.linspace(fit.generations.min(), fit.generations.max(), CURVE_SAMPLES)
    return curve_x, gompertz(curve_x, fit.amplitude, fit.rate, fit.lag)


def panel_x_limits(fit: GeneFit) -> tuple[float, float]:
    """Return the shared x limits around the generation grid."""
    span = np.ptp(fit.generations)
    return fit.generations.min() - X_PADDING * span, fit.generations.max() + X_PADDING * span


def panel_b_x_limits(fit: GeneFit) -> tuple[float, float]:
    """Return panel B's x limits, with room left of generation 0 for a DL = 0 guide."""
    span = np.ptp(fit.generations)
    return (
        fit.generations.min() - B_X_PADDING_LEFT * span,
        fit.generations.max() + B_X_PADDING_RIGHT * span,
    )


def draw_fit_series(ax: Axes, fit: GeneFit, curve_x: np.ndarray, curve_y: np.ndarray) -> None:
    """Draw the fitted curve, the measured points and the zero baseline."""
    ax.plot(curve_x, curve_y, color=FIT_COLOR, linewidth=1.5, zorder=3)
    ax.scatter(
        fit.generations,
        fit.observed,
        s=OBSERVED_MARKER_SIZE,
        color=POINT_COLOR,
        edgecolors="white",
        linewidths=OBSERVED_MARKER_EDGE_PT,
        zorder=4,
    )
    ax.axhline(0, color=FURNITURE_COLOR, linestyle=(0, (1, 2)), linewidth=ZERO_LINE_WIDTH_PT)


def render_anatomy_plot(ax: Axes, fit: GeneFit) -> None:
    """Draw the example fit with A, DR and DL written onto their geometry."""
    curve_x, curve_y = fit_curve(fit)
    low, high = y_data_bounds(fit, curve_y)
    y_bottom = low - Y_PADDING_BOTTOM * (high - low)
    y_top = ANATOMY_Y_TOP
    x_left, x_right = panel_x_limits(fit)

    draw_fit_series(ax, fit, curve_x, curve_y)

    ax.set_xlim(x_left, x_right)
    ax.set_ylim(y_bottom, y_top)
    draw_asymptote_guide(ax, fit, x_right)
    draw_rate_guide(ax, fit, x_left, x_right, y_top, y_bottom)
    draw_delay_guide(ax, fit, y_bottom)
    ax.set_xticks(fit.generations, display_ticks(fit.generations))
    ax.set_yticks(y_tick_values(low, high))
    ax.tick_params(labelsize=PLOT_TICK_FONT_PT)
    ax.set_xlabel(X_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.set_ylabel(Y_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    # The fit's quality belongs to the example curve, not to the abstract flow.
    # Bottom right stays clear: the curve ends well above the asymptote line, and
    # the delay guide's label sits at the top.
    ax.text(
        0.97,
        0.02,
        rf"$R^2={fit.r2:.3f}$",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=PLOT_TICK_FONT_PT,
        color=FURNITURE_COLOR,
    )


def draw_asymptote_guide(
    ax: Axes,
    fit: GeneFit,
    x_right: float,
    *,
    with_label: bool = True,
    dot_size: float = GUIDE_DOT_SIZE,
    line_width: float = GUIDE_LINE_WIDTH_PT,
) -> None:
    """Draw the asymptote line, its end dot and its label."""
    ax.axhline(fit.amplitude, color=AMPLITUDE_COLOR, linestyle=(0, (4, 2)), linewidth=line_width)
    ax.scatter([x_right - 0.3], [fit.amplitude], s=dot_size, color=AMPLITUDE_COLOR, zorder=5)
    if not with_label:
        return
    # Above the asymptote on its right stretch: left of it the early-time curve
    # and the delay line run through the band this label needs.
    ax.text(
        ASYMPTOTE_LABEL_X,
        fit.amplitude + 0.12,
        ASYMPTOTE_LABEL,
        color=AMPLITUDE_COLOR,
        ha="left",
        va="bottom",
        fontsize=PLOT_TICK_FONT_PT,
    )


def draw_rate_guide(
    ax: Axes,
    fit: GeneFit,
    x_left: float,
    x_right: float,
    y_top: float,
    y_bottom: float,
    *,
    with_label: bool = True,
    dot_size: float = GUIDE_DOT_SIZE,
    line_width: float = GUIDE_LINE_WIDTH_PT,
) -> None:
    """Draw the inflection tangent, its inflection dot and the slope label."""
    tangent_x = _tangent_segment(fit, x_left, x_right, y_top, y_bottom)
    ax.plot(
        tangent_x,
        fit.rate * (tangent_x - fit.lag),
        color=RATE_COLOR,
        linestyle=(0, (5, 1.4, 0.8, 1.4)),
        linewidth=line_width,
        zorder=2,
    )
    ax.scatter([fit.t_inflection], [fit.y_inflection], s=dot_size, color=RATE_COLOR, zorder=5)
    if not with_label:
        return
    # Just right of the inflection dot and above the tangent, which keeps
    # descending through that band.
    ax.text(
        fit.t_inflection + 0.35,
        fit.y_inflection + 0.3,
        RATE_LABEL,
        color=RATE_COLOR,
        ha="left",
        va="bottom",
        fontsize=PLOT_TICK_FONT_PT,
    )


def _tangent_segment(
    fit: GeneFit, x_left: float, x_right: float, y_top: float, y_bottom: float
) -> np.ndarray:
    """Clip the tangent line to the axes box, returning its two x endpoints."""
    crossing_top = fit.lag + y_top / fit.rate
    crossing_bottom = fit.lag + y_bottom / fit.rate
    start = max(min(crossing_top, crossing_bottom), x_left)
    end = min(max(crossing_top, crossing_bottom), x_right)
    return np.array([start, end])


def draw_delay_guide(
    ax: Axes,
    fit: GeneFit,
    y_bottom: float,
    *,
    with_label: bool = True,
    dot_size: float = GUIDE_DOT_SIZE,
    line_width: float = GUIDE_LINE_WIDTH_PT,
) -> None:
    """Draw the delay line, its two dots and the intercept label."""
    line_bottom = y_bottom + DELAY_BOTTOM_MARGIN
    ax.plot(
        [fit.lag, fit.lag],
        [0, line_bottom],
        color=LAG_COLOR,
        linestyle=(0, (1, 1.6)),
        linewidth=line_width,
        zorder=2,
    )
    ax.scatter([fit.lag, fit.lag], [0, line_bottom], s=dot_size, color=LAG_COLOR, zorder=5)
    if not with_label:
        return
    ax.text(
        fit.lag + 0.25,
        0.12,
        LAG_LABEL,
        color=LAG_COLOR,
        ha="left",
        va="bottom",
        fontsize=PLOT_TICK_FONT_PT,
    )


# =============================================================================
# 6. ASSEMBLY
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
    overlays: tuple[tuple[Path, tuple[float, float, float, float]], ...],
    output_pdf: Path,
) -> None:
    """Overlay each schematic on the canvas, then mount the content atop an A4 page."""
    # The boxes are in PDF points already: bbox_inches=None keeps the page equal
    # to the figure, so the figure fractions flip straight into the page's origin.
    # The canvas page must belong to a writer before its content can grow: pypdf
    # 7 refuses content replacements on reader-owned pages.
    writer = PdfWriter(clone_from=str(canvas_pdf))
    canvas_page = writer.pages[0]
    for schematic_pdf, box_pt in overlays:
        x_pt, y_pt, box_width_pt, box_height_pt = box_pt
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
def read_tsv_columns(path: Path, required: tuple[str, ...]) -> pd.DataFrame:
    """Read only the required TSV columns and fail once if any is missing."""
    table = pd.read_csv(path, sep="\t", usecols=lambda column: column in required)
    missing_columns = set(required) - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table


def read_parquet_columns(path: Path, required: tuple[str, ...]) -> pd.DataFrame:
    """Read the parquet table and keep the required columns, failing once if any is missing."""
    table = pd.read_parquet(path)
    missing_columns = set(required) - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table.loc[:, list(required)]


def run(config: Figure2Config) -> tuple[float, float]:
    """Build Figure 2 end to end and return the page's (width, height) in points."""
    config.validate()
    figures.apply_final_figure_style()

    fitting = read_tsv_columns(config.gene_fitting, GENE_FIT_COLUMNS)
    distributions = build_parameter_distributions(
        read_tsv_columns(config.gene_fitting, DISTRIBUTION_COLUMNS)
    )
    fits = {gene: build_gene_fit(fitting, gene) for gene in (PANEL_A_GENE, *PANEL_B_GENES)}
    categories = build_category_dr(
        read_parquet_columns(config.verification_merged, CATEGORY_DR_COLUMNS)
    )
    critical_tables = {
        "WT2E": read_tsv_columns(config.critical_genes, CRITICAL_GROUP_COLUMNS),
        "E2WT": read_tsv_columns(config.critical_genes_e2v, CRITICAL_GROUP_COLUMNS),
    }
    bucket_groups = (
        ("WT2nonWT", critical_tables["WT2E"]),
        ("E2V", critical_tables["E2WT"]),
    )
    critical_schematics = {
        "WT2E": config.schematic_wt2e,
        "E2WT": config.schematic_e2wt,
    }
    critical_panels = tuple(
        (group, critical_tables[group], page_size_pt(critical_schematics[group]))
        for group in CRITICAL_PANEL_GROUPS
    )
    present_buckets = {
        bucket for _, table, _ in critical_panels for bucket in table[VERIFICATION_BUCKET_COLUMN]
    }
    uncoloured = present_buckets - set(BUCKET_COLORS)
    if uncoloured:
        raise ValueError(f"Uncoloured verification buckets: {uncoloured}")
    bucket_order = tuple(bucket for bucket in BUCKET_ORDER if bucket in present_buckets)

    # Each schematic's box is fixed by its column; the page's aspect ratio sets
    # its panel's height.
    schematic_size = page_size_pt(config.schematic)
    schematic_f_size = page_size_pt(config.schematic_f)

    mp, schematic_d_ax, schematic_f_ax, plate_axes = draw_figure(
        fits[PANEL_A_GENE],
        tuple(fits[gene] for gene in PANEL_B_GENES),
        distributions,
        categories,
        bucket_groups,
        bucket_order,
        critical_panels,
        schematic_size,
        schematic_f_size,
    )
    assert mp.fig is not None
    # cnsplots sets savefig.bbox to "tight", which would crop the page to the
    # drawn artists and shift the schematic boxes away from the overlays below;
    # keep the designed canvas. The save draws the figure, which is also what
    # settles multipanel's measured layout before the boxes are read back.
    cns.savefig(config.canvas_pdf, fig=mp.fig, bbox_inches=None)
    overlays = [
        (config.schematic, axes_box_pt(schematic_d_ax, mp.fig)),
        (config.schematic_f, axes_box_pt(schematic_f_ax, mp.fig)),
        *(
            (path, axes_box_pt(axis, mp.fig))
            for path, axis in zip(
                (config.schematic_wt2e, config.schematic_e2wt),
                plate_axes,
                strict=True,
            )
        ),
    ]
    assemble_page(config.canvas_pdf, tuple(overlays), config.output_pdf)
    rasterize_review(config.output_pdf, config.output_review)

    logger.success(
        f"Wrote {config.output_pdf} (A4 {A4_WIDTH_PT:.2f} x {A4_HEIGHT_PT:.2f} pt) "
        f"and {config.output_review}"
    )
    return A4_WIDTH_PT, A4_HEIGHT_PT


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Build the composite Figure 2")
    parser.add_argument(
        "--gene-fitting", type=Path, required=True, help="Release gene-level fitting TSV"
    )
    parser.add_argument("--schematic", type=Path, required=True, help="Panel D schematic PDF")
    parser.add_argument("--schematic-f", type=Path, required=True, help="Panel F plate strip PDF")
    parser.add_argument(
        "--schematic-wt2e", type=Path, required=True, help="Panel H tetrad example plate PDF"
    )
    parser.add_argument(
        "--schematic-e2wt", type=Path, required=True, help="Panel J tetrad example plate PDF"
    )
    parser.add_argument(
        "--verification-merged",
        type=Path,
        required=True,
        help="Verification stage merged parquet (Category + DR per gene)",
    )
    parser.add_argument(
        "--critical-genes",
        type=Path,
        required=True,
        help="WT2nonWT critical-group TSV (Verification result bucket + DR per gene)",
    )
    parser.add_argument(
        "--critical-genes-e2v",
        type=Path,
        required=True,
        help="E2V critical-group TSV (Verification result bucket + DR per gene)",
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
    config = Figure2Config(
        gene_fitting=args.gene_fitting,
        schematic=args.schematic,
        schematic_f=args.schematic_f,
        schematic_wt2e=args.schematic_wt2e,
        schematic_e2wt=args.schematic_e2wt,
        verification_merged=args.verification_merged,
        critical_genes=args.critical_genes,
        critical_genes_e2v=args.critical_genes_e2v,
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
