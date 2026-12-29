#!/usr/bin/env python3

"""
Figure 3 — Coherence of annotated gene groups in the DR-DL fitness space
========================================================================

Panel A is the coherence method schematic, drawn outside the pipeline and
supplied as a one-page vector PDF: the observed median pairwise distance in
(DR, DL) space, the permutation null, and the resulting coherence z-score.

Panel B sits to the right of A and asks how significance relates to that
z-score across every annotated term: one point per term in the plane of
coherence z (more negative = tighter than random) against the BH-adjusted
p (FDR) on a linear scale. The same two axes carry marginal histograms along
the top and the right, split into all terms (grey) and the coherent cohort
(blue), so the shape of each marginal can be read without leaving the panel.
Dashed guides mark the cohort cut (z < -2, FDR <= 0.05); the coherent cohort
hugs the bottom left.

Panel C sits to the right of B and drops the coherent terms onto the fitness
axes themselves: one point per term at the mean DR and mean DL of the genes
that were scored for its coherence test. To align redundancy reduction with
panel G, panel B's 143 coherent L1 representatives (pooled Jaccard >= 0.65,
complete linkage) are further collapsed by panel G's exact Layer 2 directed
containment rule (overlap/min >= 1.0, size ratio >= 0.2 on both scored and
annotated member sizes, balanced representative selection), yielding 86 L2
coherent representatives. Marker area encodes the term's scored size on a log10
scale, so a small term and a 200-gene complex can be told apart. The means are
computed here from the release's per-gene DR/DL table over exactly the members
listed in the term's ``scored_member_names`` cell; this is the term-level
centre of the same gene set whose median pairwise distance panel B scores, not
the geometric median the coherence stage publishes (that statistic weights
genes differently, and the panel asks for a plain mean). Because term-level
means span a much narrower window than single genes, panel C uses data-adaptive
DR/DL limits with balanced halo margins and distributes non-redundant verbatim
term callouts evenly around the 360-degree perimeter of the cloud
(collision-free across dots, labels and leaders, with two-line wrapping where
needed and the marker-size legend tucked into the open top-right corner).

Panel D makes the cohort concrete with eight examples: four coherent and four
incoherent terms, each mini panel scattering the term's scored members over the
same grey all-gene cloud on the shared DR/DL limits. Coherent examples are the
tightest GO terms with at least 20 scored genes, taken greedily by ascending z
while skipping a term whose member set is at least half contained in an
already-picked example (the top GO hits are near-duplicate ribosome-biogenesis
terms); incoherent examples are the highest-z terms. Each mini panel carries
the group name and its z, so "tight cluster" and "spread across the cloud" sit
side by side on one scale.

Panel E returns to the gene level and makes the grid partition visible: every
fitted gene is scattered in raw DR-DL space, two DR cuts and two DL cuts divide
the plane into nine cells, and each cell is labelled with its grid name (row
letter from DL, bottom row first; column digit from DR, left to right) and gene
count. The cuts are the grid9 variant's (config/analysis.yaml) translated
back to raw coordinates: DR is not rescaled before clustering (it is only
clamped below -1.3, which cannot move a gene across a cut), while DL is divided
by 10, so the scaled 0.05 / 0.3 cuts are drawn at DL 0.5 / 3.0. Cell membership
is checked against the table's ``cluster`` column, so a table from any other
partition fails instead of drawing a grid that does not describe it.

Panel F sits to E's right, in the rest of the 301 pt lower row, and turns each
of those nine grid cells into depletion curves: one mini panel per cell, laid
out like panel E (A row at the bottom, C at the top) and titled with the cell's
name and gene count; every gene's fitted LFC trajectory is drawn in grey and
the cell mean in red, both evaluated from the release's Gompertz parameters
(A, DR, DL) on a dense generation grid. Dashed guides mark LFC = 0 and the
first non-zero sampling point, and the nine panels share both axes so the cell
shapes compare directly.

Panel G shows the same nine cells' merged all-source, L2-deduplicated
enrichment (GO BP/CC + KEGG pathway/BRITE) as a term-by-cluster dot matrix.
Rows are a curated, biologically comprehensive set of 34 L2 representative
terms ordered by grid cell (A1..C3) to narrate the DL lag gradient, DR
essentiality gradient, and WT control anchor; every significant (term, cluster)
hit for each selected (source, term_id) is drawn so cross-cluster enrichments
remain visible. Dot colour encodes -log10(BH-adjusted p) and dot area encodes
query fraction. Columns follow panel E's spatial order (A1, A2, A3, B1, ... C3),
separated into A/B/C lag bands by subtle dashed guides, with a query-fraction
size key and a compact colour bar to the right of the matrix.

The figure has three rows. Row 1 is A (135 x 135 pt square), B (150 x 135 pt)
and C (190 x 135 pt). Row 2 starts with D (301 x 135 pt), an examples panel
that spans the A+B columns, with G (190 x 277.2 pt) at its right spanning rows
2-3; the 301 pt row below D is split between E (135 x 135 pt, in A's column)
and F (166 x 130 pt, top-aligned with E). D is the row's root panel and the
E+F row its `below=` child, which makes the row 2 x (7.2 + 135) pt tall,
exactly G's 7.2 + 277.2 pt, so G's top and bottom align with D and E, while C
and G share the 190 pt right column. A is
embedded as vector content, scaled from its 184.56 pt page box to its 135 pt
square, the same pypdf overlay Figure 1 uses for its schematic: matplotlib
cannot embed a PDF without rasterizing it. The review PNG is rasterized from
the merged PDF rather than from the canvas.

Panels B, C and D come from the de-duplicated representative set (the stage's
paper-facing display layer), so one term contributes one point and the coherent
highlight in B is exactly the set drawn in C and sampled in D. Panels E, F and G
instead read the grid9 variant's final clusters and that variant's merged
all-source deduplicated enrichment, because their subject is the grid partition,
not the coherence cohorts.

Every drawing decision lives in this file. The script imports no stage module
from ``workflow/src`` and calls no upstream renderer, so changing Figure 3
cannot change another stage's output.

Input
-----
- results/3a_coherence/<dataset>/dedup/coherence_terms_representatives.tsv
  Columns: source, group_id, group_name, n_annotated_members, n_scored_members,
  scored_member_names, median_pairwise_distance_z, q_value_coherent, dag_depth,
  redundancy_cluster.
- <HD_DIT_HAP release>/gene_level/fitting_results.tsv
  Columns: Name, DR, DL (one row per fitted gene).
- results/3b_clustering/<dataset>/grid9/final_clusters.tsv
  Columns: A, DR, DL, cluster (one row per fitted gene; raw DR/DL plus the
  grid-applied, DR-ascending 1..9 cluster id).
- results/3c_enrichment/<dataset>/grid9/<pombase_version>/merged_enrichment_deduplicated.tsv
  Columns: Cluster, source, term_id, term, p_fdr, query_fraction,
  is_representative.
- resources/figures/figure3a.pdf
  One page whose page box is its content box (184.56 x 184.56 pt); it is
  scaled to the 135 x 135 pt panel square at assembly time.

Output
------
- results/7a_figures/figure3.pdf                content mounted on an A4 page
- results/7a_figures/figure3.review.png         360 dpi review raster
- results/7a_figures/_work/figure3_canvas.pdf   canvas before the A4 mount (debug)

Usage
-----
    python workflow/scripts/figures/figure3.py \\
        --representatives \\
            results/3a_coherence/HD_DIT_HAP/dedup/coherence_terms_representatives.tsv \\
        --fitting-results <HD_DIT_HAP release>/gene_level/fitting_results.tsv \\
        --grid-clusters results/3b_clustering/HD_DIT_HAP/grid9/final_clusters.tsv \\
        --merged-enrichment \\
            results/3c_enrichment/HD_DIT_HAP/grid9/2026-06-01/merged_enrichment_deduplicated.tsv \\
        --schematic resources/figures/figure3a.pdf \\
        --output-pdf results/7a_figures/figure3.pdf \\
        --output-review results/7a_figures/figure3.review.png \\
        --canvas results/7a_figures/_work/figure3_canvas.pdf

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-12-25
Version:  2.0.0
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
from matplotlib.colorbar import ColorbarBase
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
from matplotlib.textpath import TextToPath
import numpy as np
import pandas as pd
from pypdf import PdfReader, PdfWriter, Transformation

# Local imports: the shared house style lives in workflow/src; the DR/DL axis
# ranges live beside this script (direct execution and package import differ in
# what they put on sys.path, so add this directory explicitly).
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))
sys.path.append(str(SCRIPT_DIR))
from figure_limits import DL_AXIS_LIMITS, DR_AXIS_LIMITS, inside_limits

import figures

# =============================================================================
# 2. CONSTANTS (house style, layout, data vocabulary)
# =============================================================================
# --- House style values this figure draws with (the style itself: workflow/src/figures.py)
HOUSE_PALETTE = "Cell"
FONT_SANS_SERIF = (
    "Arial",
    "Helvetica",
    "Nimbus Sans",
    "Liberation Sans",
    "DejaVu Sans",
)
HOUSE_FIGURE_DPI = 360
FURNITURE_COLOR = cns.GRAY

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

# All panels are 135 pt tall. Row 1 is A (schematic, 135 square), B (150 wide)
# and C (150 wide, right of B). Row 2 starts with D, an examples panel that
# spans the A+B columns (317 pt of columns = 6 label + 301 axes + 10 margin);
# the 301 pt row below D is split between E (135 square, A's column) and the
# new F (166 wide), and G keeps the tall slim-matrix geometry (150 x 277.2) at
# D's right, spanning rows 2-3. D+E/F and G are built as one multipanel row: D
# is a root with the E+F container as its `below=` child, so the row's height is
# 2 x (7.2 letter + 135) and G's 7.2 + 277.2 matches it exactly.
PANEL_A_SIZE_PT = 135.0
# B = 28 left decoration + 102 plot + 16 right histogram + 4 right margin.
PANEL_B_WIDTH_PT = 150.0
PANEL_B_HEIGHT_PT = 135.0
PANEL_B_LEFT_DECORATION_PT = 28.0  # y tick labels + y label
PANEL_B_BOTTOM_DECORATION_PT = 22.0  # x tick labels + x label
PANEL_B_TOP_HISTOGRAM_HEIGHT_PT = 15.0
PANEL_B_RIGHT_HISTOGRAM_WIDTH_PT = 16.0
PANEL_B_RIGHT_MARGIN_PT = 4.0
# The legend block hangs from the histogram's top edge with its left edge at
# this z, where the top histogram's bars stay below the two text lines.
PANEL_B_LEGEND_Z = 1.0
# The marginals sit flush on the plot's top/right spines, which are drawn.
PANEL_B_PLOT_WIDTH_PT = (
    PANEL_B_WIDTH_PT
    - PANEL_B_LEFT_DECORATION_PT
    - PANEL_B_RIGHT_HISTOGRAM_WIDTH_PT
    - PANEL_B_RIGHT_MARGIN_PT
)  # 102

# Panel C is 190 x 135 pt (aligned with G's 190 pt right column): data-adaptive
# Mean DR / Mean DL scatter with evenly distributed 360-degree collision-free
# verbatim term callouts around the cloud and the size legend at top-right.
PANEL_C_WIDTH_PT = 190.0
PANEL_C_HEIGHT_PT = 135.0
PANEL_C_LEFT_DECORATION_PT = 22.0
PANEL_C_BOTTOM_DECORATION_PT = 22.0
PANEL_C_TOP_MARGIN_PT = 4.0
PANEL_C_RIGHT_MARGIN_PT = 2.0
PANEL_C_PLOT_WIDTH_PT = PANEL_C_WIDTH_PT - PANEL_C_LEFT_DECORATION_PT - PANEL_C_RIGHT_MARGIN_PT
PANEL_C_PLOT_HEIGHT_PT = PANEL_C_HEIGHT_PT - PANEL_C_BOTTOM_DECORATION_PT - PANEL_C_TOP_MARGIN_PT
PANEL_C_DR_LEFT_PAD = 0.16
PANEL_C_DR_RIGHT_PAD = 0.14
PANEL_C_DL_BOTTOM_PAD = 0.36
PANEL_C_DL_TOP_PAD = 0.35
PANEL_C_DR_TICK_STEP = 0.2
PANEL_C_DL_TICK_STEP = 1.0
PANEL_C_MIN_POINT_SEP_PT = 2.8
PANEL_C_MAX_LABELS = 24
PANEL_C_OUTLIER_DL_CUT = 3.0
PANEL_C_OUTLIER_DR_CUT = -0.55
PANEL_C_STRONG_Z_CUT = -4.7
PANEL_C_WRAP_WIDTH_PT = 28.0
PANEL_C_LABEL_PAD_X_PT = 2.5
PANEL_C_LABEL_PAD_Y_PT = 2.1
PANEL_C_MAX_CROSS_DOTS_STD = 2
PANEL_C_MAX_CROSS_DOTS_STRONG = 4
PANEL_C_HALO_ANGLES = 36
PANEL_C_HALO_RADII_STD = (6.5, 9.5, 13.0, 17.5, 22.5, 28.0, 34.0, 41.0)
PANEL_C_HALO_RADII_STRONG = (6.5, 9.5, 13.0, 17.5, 22.5, 28.0, 34.0, 41.0, 48.0)
PANEL_C_LEGEND_RESERVE_PT = (28.0, 27.0)  # (width, height) reserved at top-right

# Panel C Layer 2 deduplication thresholds, aligned with config/analysis.yaml's
# enrichment.dedup (overlap_min = 1.0, ratio_min = 0.2, rep_mode = balanced).
PANEL_C_L2_OVERLAP_MIN = 1.0
PANEL_C_L2_RATIO_MIN = 0.2
PANEL_C_L2_FDR_FLOOR = 1e-300
PANEL_C_L2_SIG_WEIGHT = 0.50
PANEL_C_L2_SIZE_WEIGHT = 0.15
PANEL_C_L2_EFFECT_WEIGHT = 0.20
PANEL_C_L2_BREVITY_WEIGHT = 0.15
PANEL_C_L2_TARGET_POP_LOG10 = float(np.log10(70.0))
PANEL_C_L2_SIZE_SPREAD_LOG10 = 0.75
PANEL_C_L2_BREVITY_FREE_CHARS = 40.0
PANEL_C_L2_BREVITY_PENALTY_SPAN = 80.0
PANEL_C_L2_BREVITY_MIN = 0.25

# Panel D examples: 4 coherent + 4 incoherent terms, picked deterministically
# from terms with at least EXAMPLE_MIN_MEMBERS scored genes. Coherent picks are
# GO terms by ascending z, skipping a term whose member set is at least
# EXAMPLE_OVERLAP_MAX contained in an already-picked example (the top GO hits
# are all ribosome-biogenesis variants); incoherent picks are the highest-z
# terms, which spread out wider than a random gene set.
EXAMPLE_GROUPS_PER_ROW = 4
EXAMPLE_MIN_MEMBERS = 20
EXAMPLE_OVERLAP_MAX = 0.5
EXAMPLE_SOURCE_PREFIX = "go_"

# Panel D is the examples panel: 2 x 4 mini scatters (coherent on top,
# incoherent below) over the figure-wide DR/DL limits (figure_limits.py). The
# left strip carries DL, the two coloured row labels and the first column's y
# tick labels; the bottom strip carries the x ticks and DR.
PANEL_D_WIDTH_PT = 301.0  # = A+B columns (317) - label - right margin
PANEL_D_HEIGHT_PT = 135.0
PANEL_D_Y_LABEL_PT = 9.0
PANEL_D_ROW_LABEL_PT = 30.0
PANEL_D_Y_TICK_PT = 9.0
PANEL_D_BOTTOM_DECORATION_PT = 16.0
PANEL_D_TOP_MARGIN_PT = 4.0
PANEL_D_GAP_PT = 3.0
PANEL_D_TITLE_PT = 11.0
PANEL_D_ROW_HEIGHT_PT = (
    PANEL_D_HEIGHT_PT - PANEL_D_TOP_MARGIN_PT - PANEL_D_BOTTOM_DECORATION_PT - PANEL_D_GAP_PT
) / 2  # 56
PANEL_D_PLOT_HEIGHT_PT = PANEL_D_ROW_HEIGHT_PT - PANEL_D_TITLE_PT  # 45
PANEL_D_PLOT_WIDTH_PT = (
    PANEL_D_WIDTH_PT
    - PANEL_D_Y_LABEL_PT
    - PANEL_D_ROW_LABEL_PT
    - PANEL_D_Y_TICK_PT
    - (EXAMPLE_GROUPS_PER_ROW - 1) * PANEL_D_GAP_PT
) / EXAMPLE_GROUPS_PER_ROW  # 61
PANEL_D_PLOT_LEFT_PT = PANEL_D_Y_LABEL_PT + PANEL_D_ROW_LABEL_PT + PANEL_D_Y_TICK_PT  # 48
PANEL_E_WIDTH_PT = 135.0
PANEL_E_HEIGHT_PT = 135.0
PANEL_E_LEFT_DECORATION_PT = 28.0
PANEL_E_BOTTOM_DECORATION_PT = 22.0
PANEL_E_TOP_MARGIN_PT = 8.0
PANEL_E_PLOT_WIDTH_PT = 107.0
PANEL_E_PLOT_HEIGHT_PT = PANEL_E_HEIGHT_PT - PANEL_E_BOTTOM_DECORATION_PT - PANEL_E_TOP_MARGIN_PT

# The row below D is 301 pt wide: E takes the left 135 pt, F the right 166 pt.
PANEL_BOTTOM_ROW_WIDTH_PT = PANEL_D_WIDTH_PT
PANEL_F_WIDTH_PT = PANEL_BOTTOM_ROW_WIDTH_PT - PANEL_E_WIDTH_PT  # 166
PANEL_F_HEIGHT_PT = 130.0  # top-aligned inside E's 135 pt row
# F is a 3 x 3 grid of mini panels; each row carries a title band above its plot.
PANEL_F_GRID_COLUMNS = 3
PANEL_F_GRID_ROWS = 3
PANEL_F_LEFT_DECORATION_PT = 14.0  # LFC label + y tick labels
PANEL_F_BOTTOM_DECORATION_PT = 11.0  # Generations label + x tick labels
PANEL_F_TITLE_PT = 6.0
PANEL_F_COLUMN_GAP_PT = 3.0
PANEL_F_ROW_GAP_PT = 2.0
PANEL_F_PLOT_WIDTH_PT = (
    PANEL_F_WIDTH_PT
    - PANEL_F_LEFT_DECORATION_PT
    - (PANEL_F_GRID_COLUMNS - 1) * PANEL_F_COLUMN_GAP_PT
) / PANEL_F_GRID_COLUMNS  # 48.67
PANEL_F_PLOT_HEIGHT_PT = (
    PANEL_F_HEIGHT_PT
    - PANEL_F_BOTTOM_DECORATION_PT
    - PANEL_F_GRID_ROWS * PANEL_F_TITLE_PT
    - (PANEL_F_GRID_ROWS - 1) * PANEL_F_ROW_GAP_PT
) / PANEL_F_GRID_ROWS  # 32.33

PANEL_G_WIDTH_PT = 190.0
PANEL_G_HEIGHT_PT = 277.2
PANEL_G_LEFT_LABEL_PT = 96.0
PANEL_G_BOTTOM_DECORATION_PT = 22.0
PANEL_G_TOP_TITLE_PT = 9.0
PANEL_G_PLOT_WIDTH_PT = 73.0
PANEL_G_LEGEND_GAP_PT = 3.0
PANEL_G_LEGEND_WIDTH_PT = 18.0
PANEL_G_LEGEND_LEFT_PT = PANEL_G_LEFT_LABEL_PT + PANEL_G_PLOT_WIDTH_PT + PANEL_G_LEGEND_GAP_PT
PANEL_G_PLOT_HEIGHT_PT = PANEL_G_HEIGHT_PT - PANEL_G_BOTTOM_DECORATION_PT - PANEL_G_TOP_TITLE_PT
PANEL_G_COLORBAR_WIDTH_PT = 4.5
PANEL_G_COLORBAR_HEIGHT_PT = 42.0
PANEL_G_COLORBAR_TOP_PT = 212.0
PANEL_G_SIZE_LEGEND_TOP_PT = 266.0
PANEL_G_SIZE_LEGEND_HEIGHT_PT = 44.0

# Panel B draws the marginal histograms on the same bin grid as the main plot;
# 40 bins keep the count profile smooth at this size without inventing detail.
PANEL_B_BINS = 40

# --- Data vocabulary --------------------------------------------------------
# The de-duplicated representative table is the stage's display layer: one row
# per non-redundant term, with the pooled BH q carried through from combined/.
REPRESENTATIVE_COLUMNS = (
    "source",
    "group_id",
    "group_name",
    "n_annotated_members",
    "n_scored_members",
    "scored_member_names",
    "median_pairwise_distance_z",
    "q_value_coherent",
    "dag_depth",
    "redundancy_cluster",
)
FITTING_RESULT_COLUMNS = ("Name", "DR", "DL")
SOURCE_COLUMN = "source"
GROUP_ID_COLUMN = "group_id"
GROUP_NAME_COLUMN = "group_name"
ANNOTATED_SIZE_COLUMN = "n_annotated_members"
SCORED_SIZE_COLUMN = "n_scored_members"
MEMBER_COLUMN = "scored_member_names"
Z_COLUMN = "median_pairwise_distance_z"
Q_COLUMN = "q_value_coherent"
DAG_DEPTH_COLUMN = "dag_depth"
REDUNDANCY_CLUSTER_COLUMN = "redundancy_cluster"
GENE_COLUMN = "Name"
DR_COLUMN = "DR"
DL_COLUMN = "DL"
AMPLITUDE_COLUMN = "A"
MEMBER_SEPARATOR = ","

# Panels E and F read the grid variant's final clusters; panel G reads the
# merged all-source L2-deduplicated enrichment table for that same variant.
CLUSTER_COLUMN = "cluster"
ENRICHMENT_CLUSTER_COLUMN = "Cluster"
ENRICHMENT_SOURCE_COLUMN = "source"
TERM_ID_COLUMN = "term_id"
TERM_COLUMN = "term"
FDR_COLUMN = "p_fdr"
QUERY_FRACTION_COLUMN = "query_fraction"
IS_L2_REP_COLUMN = "is_representative"
GRID_CLUSTER_COLUMNS = (AMPLITUDE_COLUMN, DR_COLUMN, DL_COLUMN, CLUSTER_COLUMN)
ENRICHMENT_COLUMNS = (
    ENRICHMENT_CLUSTER_COLUMN,
    ENRICHMENT_SOURCE_COLUMN,
    TERM_ID_COLUMN,
    TERM_COLUMN,
    FDR_COLUMN,
    QUERY_FRACTION_COLUMN,
    IS_L2_REP_COLUMN,
)

# The grid9 cuts in RAW DR/DL space. config/analysis.yaml holds them in scaled
# space: DR is not rescaled (only clamped below -1.3, which cannot move a gene
# across a cut), while DL is divided by 10 before clustering, so the scaled
# 0.05 / 0.3 cuts become DL 0.5 / 3.0 here.
GRID_DR_CUTS = (-0.8, -0.4)
GRID_DL_CUTS = (0.5, 3.0)
# Cells are named by row letter (DL, bottom row first) and column digit (DR,
# left to right): A1 is the bottom-left cell, C3 the top-right.
GRID_ROW_LETTERS = "ABC"

# Curated 34 L2 representative terms from the merged all-source deduplication
# (GO BP/CC + KEGG pathway/BRITE), ordered by grid cell A1..C3 to narrate:
#   - DL axis (A -> B -> C): buffering lag from immediate core engines (A1/A2)
#     through 1-2 gen mitotic/trafficking/repair machinery (B1/B2/B3) to 4-5 gen
#     mitochondrial/kinetochore/chromatin dilution (C1/C2/C3);
#   - DR axis (1 -> 2 -> 3): essentiality & metabolic context (e.g. lethal
#     mitochondrial translation in C1/C2 vs viable OXPHOS in B3; single-copy
#     RiBi in A1 vs paralog-buffered cytosolic ribosome in A2; inner Mis6-Sim4
#     kinetochore in C1/C2 vs outer DASH complex in C3);
#   - A3 WT control anchor (transmembrane transport, detoxification, mitophagy).
CURATED_L2_TERMS: tuple[tuple[str, str], ...] = (
    # A1 (Cluster 1): immediate rapid depletion
    ("go", "GO:0042254"),  # ribosome biogenesis
    ("go", "GO:0002181"),  # cytoplasmic translation
    ("kegg_pathway", "spo00970"),  # Aminoacyl-tRNA biosynthesis
    ("go", "GO:0048193"),  # Golgi vesicle transport
    ("go", "GO:0006270"),  # DNA replication initiation
    ("go", "GO:0005832"),  # chaperonin-containing T-complex
    ("kegg_pathway", "spo03050"),  # Proteasome
    # A2 (Cluster 5): immediate intermediate depletion (paralog-buffered)
    ("go", "GO:0022626"),  # cytosolic ribosome
    ("go", "GO:0033179"),  # proton-transporting V-type ATPase, V0 domain
    # A3 (Cluster 9): WT-like dispensable pathways in rich YES medium
    ("go", "GO:0055085"),  # transmembrane transport
    ("go", "GO:0009636"),  # response to toxic substance
    ("go", "GO:0000423"),  # mitophagy
    # B1 (Cluster 3): moderate lag, rapid depletion
    ("kegg_pathway", "spo04111"),  # Cell cycle - yeast
    ("go", "GO:0180046"),  # GPI anchored protein biosynthesis
    ("go", "GO:0099023"),  # vesicle tethering complex
    ("go", "GO:0000428"),  # DNA-directed RNA polymerase complex
    ("go", "GO:0031028"),  # septation initiation signaling
    # B2 (Cluster 4): moderate lag, intermediate depletion
    ("go", "GO:0033588"),  # elongator holoenzyme complex
    ("kegg_pathway", "spo03440"),  # Homologous recombination
    ("kegg_brite", "spo03021"),  # Transcription machinery
    ("kegg_pathway", "spo03040"),  # Spliceosome
    # B3 (Cluster 8): moderate lag, mild / viable
    ("go", "GO:0031468"),  # nuclear membrane reassembly
    ("go", "GO:0006119"),  # oxidative phosphorylation
    ("go", "GO:0000932"),  # P-body
    # C1 (Cluster 2): long lag, rapid depletion
    ("go", "GO:0005761"),  # mitochondrial ribosome
    (
        "kegg_brite",
        "spo03032:Eukaryotic type > DNA Replication Termination Factors"
        " > ELG1-RFC complex > ELG1-RFC complex",
    ),  # ELG1-RFC complex
    ("go", "GO:0031511"),  # Mis6-Sim4 complex
    # C2 (Cluster 6): long lag, intermediate depletion
    ("go", "GO:0032543"),  # mitochondrial translation
    ("go", "GO:0051382"),  # kinetochore assembly
    ("go", "GO:1902500"),  # vacuolar HOPS complex
    ("kegg_pathway", "spo03082"),  # ATP-dependent chromatin remodeling
    # C3 (Cluster 7): long lag, mild / viable
    ("go", "GO:0035097"),  # histone methyltransferase complex
    ("go", "GO:1901663"),  # quinone biosynthetic process
    ("go", "GO:0042729"),  # DASH complex
)

# The cohort definition is config.coherence's; the values are fixed here so the
# figure draws the cut the table was thresholded on.
COHERENT_Q_MAX = 0.05
COHERENT_Z_CUT = -2.0

# --- Panel vocabulary -------------------------------------------------------
COHERENT_COLOR = cns.get_hexcolors_from_apalette([3], HOUSE_PALETTE)[0]  # blue-grey
INCOHERENT_COLOR = cns.get_hexcolors_from_apalette([1], HOUSE_PALETTE)[0]  # warm orange
BACKGROUND_COLOR = "#A3A3A3"  # house grey, the non-coherent cloud
PLOT_TICK_FONT_PT = 6.0
PLOT_LABEL_FONT_PT = 6.5
LEGEND_FONT_PT = 5.0
LEGEND_TITLE_FONT_PT = 5.5
PANEL_B_POINT_SIZE = 10.0
PANEL_B_POINT_ALPHA = 0.50
PANEL_B_COHERENT_ALPHA = 0.80
CUTOFF_LINE_WIDTH_PT = 0.5
CUTOFF_LABEL_FONT_PT = 4.5
CUTOFF_LABEL_PAD_PT = 1.5  # gap from the z cut line on its left and the top spine above
X_PADDING = 0.03
FDR_HEADROOM = 1.03
COHERENCE_TICK_STEP = 2.0
FDR_TICK_STEP = 0.2
PANEL_B_X_LABEL = "Coherence z-score"
PANEL_B_Y_LABEL = r"FDR (BH-adjusted $p$)"
PANEL_C_X_LABEL = "Mean DR"
PANEL_C_Y_LABEL = "Mean DL"
TERM_SIZE_LEGEND_TITLE = "Genes (n)"
TERM_SIZE_LEGEND_VALUES = (5, 20, 50, 200)
TERM_SIZE_SCALE = 22.0  # marker area in pt^2 per log10(scored gene)
TERM_POINT_ALPHA = 0.78
TERM_POINT_EDGE_PT = 0.35
TERM_POINT_EDGE_COLOR = "white"
PANEL_C_LABEL_FONT_PT = 3.15
PANEL_C_LEADER_COLOR = "#8C8C8C"
PANEL_C_LEADER_WIDTH_PT = 0.35
PANEL_C_LABEL_COLOR = "#222222"
PANEL_C_LABEL_EXCLUDE_PATTERNS = (
    "Exosomal proteins",
    "Exosome",
    "Bacterial invasion",
    "Cilium and associated",
    "Methane metabolism",
    "IgSF CAM",
    "anatomical structure development",
    "Biosynthesis of secondary metabolites",
)
PANEL_C_LABEL_EXCLUDE_EXACT = frozenset(
    {
        "Small subunit",
        "Large subunit",
        "non-ATPase subunits",
        "Other 90S particles",
        "Other pre-60S particles",
        "Ribonucrease P",
        "Mis6 complex",
        "Ribosome biogenesis",
        "Ribosome biogenesis in eukaryotes",
        "spliceosomal complex",
        "Meiosis - yeast",
        "meiotic spindle pole body",
        "meiotic metaphase I homologous chromosome alignment",
        "premeiotic DNA replication",
        "Pwp2p-containing subcomplex of 90S preribosome",
        "maturation of SSU-rRNA from tricistronic rRNA transcript (SSU-rRNA, 5.8S rRNA, LSU-rRNA)",
        "endonucleolytic cleavage of tricistronic rRNA transcript (SSU-rRNA, 5.8S rRNA, LSU-rRNA)",
        "proteasome-mediated ubiquitin-dependent protein catabolic process",
        "nuclear cell cycle DNA replication initiation",
        "organophosphate metabolic process",
        "carbohydrate derivative metabolic process",
        "small molecule biosynthetic process",
        "endoplasmic reticulum protein-containing complex",
    }
)

# --- Panel D: coherent / incoherent example terms over the all-gene cloud ----
EXAMPLE_CLOUD_SIZE = 0.8
EXAMPLE_CLOUD_ALPHA = 0.14
EXAMPLE_MEMBER_SIZE = 4.0
EXAMPLE_MEMBER_ALPHA = 0.90
EXAMPLE_TITLE_FONT_PT = 4.6
EXAMPLE_Z_FONT_PT = 3.6
EXAMPLE_ROW_LABEL_FONT_PT = 5.5
EXAMPLE_DR_TICK_STEP = 1.0
EXAMPLE_DL_TICK_STEP = 5.0
PANEL_D_X_LABEL = "DR"
PANEL_D_Y_LABEL = "DL"

# --- Panel E: every gene in the DR-DL plane, cut by the grid9 partition ------
GENE_POINT_SIZE = 2.0
GENE_POINT_ALPHA = 0.45
GRID_LINE_WIDTH_PT = 0.6
GRID_CELL_FONT_PT = 4.2
GRID_CUT_FONT_PT = 4.0
GRID_LABEL_COLOR = "#4D4D4D"
GRID_LABEL_X_INSET_PT = 1.5
GRID_LABEL_Y_INSET_PT = 0.6
GRID_LABEL_STROKE_PT = 1.2
GENE_DR_TICK_STEP = 0.5
GENE_DL_TICK_STEP = 2.0
PANEL_E_X_LABEL = "DR"
PANEL_E_Y_LABEL = "DL"

# --- Panel F: per-cluster depletion curves ----------------------------------
# The release's five sampling generations (upstream config's time_points), the
# same points Figure 1's trajectory panel draws.
GENERATIONS = (0.0, 2.352, 5.588, 9.104, 12.48)
CURVE_SAMPLES = 120
CURVE_Y_PADDING = 0.03
CURVE_X_TICK_STEP = 5.0
CURVE_Y_TICK_STEP = 2.5
# Thousands of gene curves share one 48 x 34 pt mini axes: hairlines, so dense
# regions darken by overplotting while single genes stay visible.
CLUSTER_CURVE_LINE_WIDTH_PT = 0.3
CLUSTER_CURVE_ALPHA = 0.10
CLUSTER_MEAN_LINE_WIDTH_PT = 0.9
CLUSTER_GUIDE_LINE_WIDTH_PT = 0.3
CLUSTER_TITLE_FONT_PT = 4.2
CLUSTER_TICK_FONT_PT = 3.4
CLUSTER_LABEL_FONT_PT = 4.5
CLUSTER_MEAN_COLOR = cns.get_hexcolors_from_apalette([0], HOUSE_PALETTE)[0]  # house red
CURVE_X_LABEL = "Generations"
CURVE_Y_LABEL = "LFC"

# --- Panel G: merged L2 enrichment term x cluster dot matrix ----------------
ENRICHMENT_COLOR_MAP = "viridis"
ENRICHMENT_DOT_EDGE_COLOR = "white"
ENRICHMENT_DOT_EDGE_PT = 0.35
ENRICHMENT_SIZE_BASE = 6.0
ENRICHMENT_SIZE_SCALE = 120.0
ENRICHMENT_SIZE_LEGEND_VALUES = (0.02, 0.1, 0.2, 0.3)
ENRICHMENT_SIZE_LEGEND_TITLE = "Query\nfraction"
ENRICHMENT_TITLE = "Merged L2 enrichment"
ENRICHMENT_X_LABEL = "Cluster  (dot size = query fraction)"
ENRICHMENT_CBAR_LABEL = r"$-\log_{10}$(FDR)"
ENRICHMENT_LABEL_LINE_PT = 94.0
ENRICHMENT_TITLE_FONT_PT = 5.5
ENRICHMENT_ROW_FONT_PT = 4.5
ENRICHMENT_TICK_FONT_PT = 5.0
ENRICHMENT_X_TICK_PAD_PT = 2.0
ENRICHMENT_X_LABEL_FONT_PT = 5.5
ENRICHMENT_CBAR_FONT_PT = 3.6
ENRICHMENT_CBAR_LABEL_FONT_PT = 3.8
ENRICHMENT_SIZE_LEGEND_FONT_PT = 3.6
ENRICHMENT_SIZE_LEGEND_TITLE_FONT_PT = 3.8
ENRICHMENT_ROW_GUIDE_COLOR = "#F0F0F0"
ENRICHMENT_GROUP_DIVIDER_COLOR = "#DCDCDC"
ENRICHMENT_GROUP_DIVIDER_POSITIONS = (2.5, 5.5)
ENRICHMENT_CBAR_STEP_LARGE = 10.0
ENRICHMENT_CBAR_STEP_SMALL = 5.0
ENRICHMENT_CBAR_LARGE_CUT = 20.0
ENRICHMENT_CBAR_SMALL_CUT = 5.0


# =============================================================================
# 3. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, slots=True, frozen=True)
class Figure3Config:
    """Resolved input/output paths for Figure 3."""

    representatives: Path
    fitting_results: Path
    grid_clusters: Path
    merged_enrichment: Path
    schematic: Path
    output_pdf: Path
    output_review: Path
    canvas_pdf: Path

    def validate(self) -> None:
        """Raise if a required input is missing, then create the output dirs."""
        for required in [
            self.representatives,
            self.fitting_results,
            self.grid_clusters,
            self.merged_enrichment,
            self.schematic,
        ]:
            if not required.exists():
                raise ValueError(f"Required input not found: {required}")
        for output in [self.output_pdf, self.output_review, self.canvas_pdf]:
            output.parent.mkdir(parents=True, exist_ok=True)


@dataclass(kw_only=True, slots=True, frozen=True)
class TermCloud:
    """Every representative term's z-score and FDR (q), plus the cohort mask."""

    z: np.ndarray
    fdr: np.ndarray
    coherent: np.ndarray


@dataclass(kw_only=True, slots=True, frozen=True)
class CoherentTerm:
    """One coherent term's mean fitness coordinates, scored size and z-score."""

    source: str
    group_name: str
    n_scored: int
    z: float
    mean_dr: float
    mean_dl: float


Point2D = tuple[float, float]
Rect2D = tuple[float, float, float, float]
Segment2D = tuple[Point2D, Point2D]


@dataclass(kw_only=True, slots=True, frozen=True)
class PlacedCallout:
    """One collision-free callout label and its leader segment in local axes points."""

    text: str
    ha: str
    tx: float
    ty: float
    rect: Rect2D
    segment: Segment2D
    cost: float


@dataclass(kw_only=True, slots=True, frozen=True)
class CalloutBox:
    """Axes-point coordinate transform for one panel or zoomed inset."""

    x_limits: tuple[float, float]
    y_limits: tuple[float, float]
    width_pt: float
    height_pt: float

    def to_pt(self, x: float, y: float) -> tuple[float, float]:
        """Project data coordinates into local axes points."""
        px = (x - self.x_limits[0]) / (self.x_limits[1] - self.x_limits[0]) * self.width_pt
        py = (y - self.y_limits[0]) / (self.y_limits[1] - self.y_limits[0]) * self.height_pt
        return px, py

    def to_data(self, px: float, py: float) -> tuple[float, float]:
        """Map local axes points back into data coordinates."""
        x = self.x_limits[0] + px / self.width_pt * (self.x_limits[1] - self.x_limits[0])
        y = self.y_limits[0] + py / self.height_pt * (self.y_limits[1] - self.y_limits[0])
        return x, y


@dataclass(kw_only=True, slots=True, frozen=True)
class ExampleGroup:
    """One illustrative term's label, cohort side, z-score and member genes."""

    label: str
    coherent: bool
    z: float
    member_dr: np.ndarray
    member_dl: np.ndarray


@dataclass(kw_only=True, slots=True, frozen=True)
class GeneCloud:
    """Every fitted gene's raw DR/DL and its grid-applied cluster id."""

    dr: np.ndarray
    dl: np.ndarray
    cluster: np.ndarray


@dataclass(kw_only=True, slots=True, frozen=True)
class GridCell:
    """One cluster's grid cell: bin indices on each axis and its gene count."""

    cluster: int
    dr_bin: int
    dl_bin: int
    n_genes: int


@dataclass(kw_only=True, slots=True, frozen=True)
class ClusterCurves:
    """Every fitted gene's dense LFC curve on the shared generation grid."""

    generations: np.ndarray
    curves: np.ndarray
    cluster: np.ndarray


@dataclass(kw_only=True, slots=True, frozen=True)
class EnrichmentDot:
    """One significant (source, term_id, cluster) cell of the merged L2 matrix."""

    key: tuple[str, str]
    cluster: int
    significance: float
    query_fraction: float


@dataclass(kw_only=True, slots=True, frozen=True)
class EnrichmentPanel:
    """The merged L2 dot matrix: row order, cell order and names, dots and colour ceiling."""

    term_keys: tuple[tuple[str, str], ...]
    terms: tuple[str, ...]
    clusters: tuple[int, ...]
    labels: tuple[str, ...]
    dots: tuple[EnrichmentDot, ...]
    color_max: float


# =============================================================================
# 4. DATA PREPARATION (pure; schemas are validated at the I/O boundary)
# =============================================================================
def coherent_mask(table: pd.DataFrame) -> np.ndarray:
    """Return the cohort mask defined on the table's q and z columns."""
    is_significant = table[Q_COLUMN].to_numpy(dtype=float) <= COHERENT_Q_MAX
    is_tight = table[Z_COLUMN].to_numpy(dtype=float) < COHERENT_Z_CUT
    return is_significant & is_tight


def build_term_cloud(table: pd.DataFrame) -> TermCloud:
    """Return the panel B arrays for every representative term."""
    z = table[Z_COLUMN].to_numpy(dtype=float)
    q = table[Q_COLUMN].to_numpy(dtype=float)
    if not np.isfinite(z).all() or not np.isfinite(q).all():
        raise ValueError("coherence metrics carry non-finite z or q values")
    if not ((q >= 0) & (q <= 1)).all():
        raise ValueError("q_value_coherent must lie in [0, 1]")
    return TermCloud(
        z=z,
        fdr=q,
        coherent=coherent_mask(table),
    )


def parse_member_names(cell: str) -> tuple[str, ...]:
    """Split a flattened scored-member cell into gene names."""
    return tuple(name.strip() for name in cell.split(MEMBER_SEPARATOR) if name.strip())


def _l2_qualifying_edge(
    left_id: str,
    right_id: str,
    left_set: frozenset[str],
    right_set: frozenset[str],
    pop_sizes: dict[str, int],
) -> tuple[str, str, float, int] | None:
    """Return (child, parent, overlap, parent_size) if pair clears panel G's L2 cuts."""
    size_left, size_right = len(left_set), len(right_set)
    ov_count = len(left_set & right_set)
    if size_left == 0 or size_right == 0 or size_left == size_right or ov_count == 0:
        return None

    child, parent = (left_id, right_id) if size_left < size_right else (right_id, left_id)
    small, large = min(size_left, size_right), max(size_left, size_right)
    overlap = ov_count / small
    pop_a, pop_b = pop_sizes[left_id], pop_sizes[right_id]
    pop_max = max(pop_a, pop_b)
    pop_ratio = min(pop_a, pop_b) / pop_max if pop_max > 0 else 1.0

    if (
        overlap < PANEL_C_L2_OVERLAP_MIN
        or (small / large) < PANEL_C_L2_RATIO_MIN
        or pop_ratio < PANEL_C_L2_RATIO_MIN
    ):
        return None
    return child, parent, overlap, large


def _l2_find_root(parent: dict[str, str], node: str) -> str:
    """Union-find root lookup with path halving."""
    while parent[node] != node:
        parent[node] = parent[parent[node]]
        node = parent[node]
    return node


def _assign_coherence_l2_families(
    cluster_ids: list[str],
    member_sets: dict[str, frozenset[str]],
    pop_sizes: dict[str, int],
) -> dict[str, str]:
    """Group coherent L1 clusters into panel G-aligned directed containment families."""
    best: dict[str, tuple[str, float, int]] = {}
    for idx_i, cid_i in enumerate(cluster_ids):
        for cid_j in cluster_ids[idx_i + 1 :]:
            edge = _l2_qualifying_edge(
                cid_i, cid_j, member_sets[cid_i], member_sets[cid_j], pop_sizes
            )
            if edge is None:
                continue
            child, parent, overlap, parent_size = edge
            current = best.get(child)
            if current is None or (parent_size, -overlap, parent) < (
                current[2],
                -current[1],
                current[0],
            ):
                best[child] = (parent, overlap, parent_size)

    uf = {cid: cid for cid in cluster_ids}
    for child, (parent, _, _) in best.items():
        root_child, root_parent = _l2_find_root(uf, child), _l2_find_root(uf, parent)
        if root_child != root_parent:
            uf[root_child] = root_parent
    return {cid: _l2_find_root(uf, cid) for cid in cluster_ids}


def _pick_coherence_l2_representative(group: pd.DataFrame) -> int:
    """Pick one L2 family representative using panel G's balanced scoring formula."""
    p_values = group[Q_COLUMN].astype(float).clip(lower=PANEL_C_L2_FDR_FLOOR)
    neg_log10_p = -np.log10(p_values)
    best_p = float(neg_log10_p.max())
    sig_rel = neg_log10_p / best_p if best_p > 0 else pd.Series(1.0, index=group.index)

    pop = group[ANNOTATED_SIZE_COLUMN].astype(float).clip(lower=1.0)
    size_bonus = np.exp(
        -0.5 * ((np.log10(pop) - PANEL_C_L2_TARGET_POP_LOG10) / PANEL_C_L2_SIZE_SPREAD_LOG10) ** 2
    )

    effect_raw = -group[Z_COLUMN].astype(float)
    effect_span = float(effect_raw.max() - effect_raw.min())
    effect = (
        (effect_raw - effect_raw.min()) / effect_span
        if effect_span > 0
        else pd.Series(1.0, index=group.index)
    )

    name_len = (group[GROUP_NAME_COLUMN].astype(str) + group[GROUP_ID_COLUMN].astype(str)).str.len()
    brevity = np.clip(
        1.0
        - np.maximum(0.0, name_len.astype(float) - PANEL_C_L2_BREVITY_FREE_CHARS)
        / PANEL_C_L2_BREVITY_PENALTY_SPAN,
        PANEL_C_L2_BREVITY_MIN,
        1.0,
    )
    score = (
        PANEL_C_L2_SIG_WEIGHT * sig_rel
        + PANEL_C_L2_SIZE_WEIGHT * size_bonus
        + PANEL_C_L2_EFFECT_WEIGHT * effect
        + PANEL_C_L2_BREVITY_WEIGHT * brevity
    ).round(4)

    ordered = group.assign(_score=score, _len=name_len.astype(int)).sort_values(
        by=["_score", DAG_DEPTH_COLUMN, Q_COLUMN, "_len", GROUP_ID_COLUMN],
        ascending=[False, False, True, True, True],
        kind="stable",
    )
    return int(ordered.index.to_numpy()[0])


def deduplicate_coherent_l2(coherent: pd.DataFrame) -> pd.DataFrame:
    """Collapse coherent L1 representatives via panel G's Layer 2 containment families."""
    cids = coherent[REDUNDANCY_CLUSTER_COLUMN].astype(str).tolist()
    member_sets = {
        str(cid): frozenset(parse_member_names(cell))
        for cid, cell in zip(
            coherent[REDUNDANCY_CLUSTER_COLUMN], coherent[MEMBER_COLUMN], strict=True
        )
    }
    pop_sizes = {
        str(cid): int(size)
        for cid, size in zip(
            coherent[REDUNDANCY_CLUSTER_COLUMN], coherent[ANNOTATED_SIZE_COLUMN], strict=True
        )
    }
    roots = _assign_coherence_l2_families(cids, member_sets, pop_sizes)
    tagged = coherent.assign(
        _signal_family=coherent[REDUNDANCY_CLUSTER_COLUMN].astype(str).map(roots)
    )
    rep_indices = [
        _pick_coherence_l2_representative(group)
        for _, group in tagged.groupby("_signal_family", sort=False)
    ]
    return coherent.loc[rep_indices].reset_index(drop=True)


def member_frame(coherent: pd.DataFrame) -> pd.DataFrame:
    """Explode coherent rows into one (term, member) row per scored gene."""
    if coherent.empty:
        raise ValueError("the representative table has no coherent terms")
    exploded = coherent[
        [SOURCE_COLUMN, GROUP_ID_COLUMN, GROUP_NAME_COLUMN, SCORED_SIZE_COLUMN]
    ].copy()
    exploded[MEMBER_COLUMN] = coherent[MEMBER_COLUMN].map(parse_member_names)
    return exploded.explode(MEMBER_COLUMN).reset_index(drop=True)


def fitting_scores(fitting: pd.DataFrame) -> pd.DataFrame:
    """Return the fitting table indexed by gene name, failing on duplicates."""
    scores = fitting.set_index(GENE_COLUMN)[[DR_COLUMN, DL_COLUMN]]
    if scores.index.duplicated().any():
        raise ValueError("fitting_results.tsv has duplicate gene names")
    return scores


def build_coherent_terms(table: pd.DataFrame, fitting: pd.DataFrame) -> tuple[CoherentTerm, ...]:
    """Collapse coherent L1 terms to L2 families and aggregate scored members to mean DR/DL."""
    coherent_l1 = table.loc[coherent_mask(table)].copy()
    if coherent_l1.empty:
        raise ValueError("the representative table has no coherent terms")
    coherent = deduplicate_coherent_l2(coherent_l1)
    members = member_frame(coherent)
    term_keys = [SOURCE_COLUMN, GROUP_ID_COLUMN]

    # The parsed member list must reproduce the size the coherence test used;
    # a mismatch means the flattened cell was truncated or re-formatted.
    expected = coherent.set_index(term_keys, verify_integrity=True)[SCORED_SIZE_COLUMN]
    parsed_counts = members.groupby(term_keys, sort=False).size()
    mismatch = parsed_counts.reindex(expected.index) != expected
    if mismatch.any():
        raise ValueError(
            f"{int(mismatch.sum())} coherent terms list a member count that differs from "
            f"n_scored_members"
        )

    scores = fitting_scores(fitting)

    joined = members.join(scores, on=MEMBER_COLUMN, how="left")
    missing = joined[DR_COLUMN].isna()
    if missing.any():
        examples = sorted(joined.loc[missing, MEMBER_COLUMN].unique())[:5]
        raise ValueError(f"scored members without a fitted DR/DL: {examples}")

    means = joined.groupby(term_keys, sort=False)[[DR_COLUMN, DL_COLUMN]].mean()
    term_rows = means.reset_index().rename(columns={DR_COLUMN: "mean_dr", DL_COLUMN: "mean_dl"})
    term_rows = term_rows.merge(
        coherent[[SOURCE_COLUMN, GROUP_ID_COLUMN, GROUP_NAME_COLUMN, SCORED_SIZE_COLUMN, Z_COLUMN]],
        on=term_keys,
        how="inner",
        validate="one_to_one",
    )
    return tuple(
        CoherentTerm(
            source=str(row[SOURCE_COLUMN]),
            group_name=str(row[GROUP_NAME_COLUMN]),
            n_scored=int(row[SCORED_SIZE_COLUMN]),
            z=float(row[Z_COLUMN]),
            mean_dr=float(row["mean_dr"]),
            mean_dl=float(row["mean_dl"]),
        )
        for _, row in term_rows.iterrows()
    )


def member_overlap(left: frozenset[str], right: frozenset[str]) -> float:
    """Return the overlap coefficient: shared members over the smaller set."""
    return len(left & right) / min(len(left), len(right))


def select_example_terms(table: pd.DataFrame, per_row: int) -> list[tuple[int, bool]]:
    """Return (row index, coherent flag) for the two example rows of panel D."""
    z = table[Z_COLUMN].to_numpy(dtype=float)
    coherent = coherent_mask(table)
    eligible = table[SCORED_SIZE_COLUMN].to_numpy(dtype=int) >= EXAMPLE_MIN_MEMBERS
    is_go = table[SOURCE_COLUMN].str.startswith(EXAMPLE_SOURCE_PREFIX).to_numpy()

    coherent_index = np.flatnonzero(coherent & eligible & is_go)
    coherent_index = coherent_index[np.argsort(z[coherent_index], kind="stable")]
    member_sets = {
        int(index): frozenset(parse_member_names(table.iloc[index][MEMBER_COLUMN]))
        for index in coherent_index
    }
    picked: list[int] = []
    for index in coherent_index:
        distinct = all(
            member_overlap(member_sets[int(index)], member_sets[other]) < EXAMPLE_OVERLAP_MAX
            for other in picked
        )
        if distinct:
            picked.append(int(index))
        if len(picked) == per_row:
            break
    if len(picked) < per_row:
        raise ValueError(f"only {len(picked)} coherent examples satisfy the overlap rule")

    incoherent_index = np.flatnonzero(~coherent & eligible)
    if len(incoherent_index) < per_row:
        raise ValueError("not enough incoherent example terms")
    incoherent_order = np.argsort(-z[incoherent_index], kind="stable")[:per_row]
    return [(index, True) for index in picked] + [
        (int(incoherent_index[position]), False) for position in incoherent_order
    ]


def build_example_groups(
    table: pd.DataFrame, fitting: pd.DataFrame, per_row: int
) -> tuple[ExampleGroup, ...]:
    """Return panel D's example terms with their members' DR/DL, failing on gaps."""
    scores = fitting_scores(fitting)
    examples = []
    for index, is_coherent in select_example_terms(table, per_row):
        row = table.iloc[index]
        members = sorted(parse_member_names(row[MEMBER_COLUMN]))
        if len(members) != int(row[SCORED_SIZE_COLUMN]):
            raise ValueError("an example term's parsed members differ from n_scored_members")
        missing = [member for member in members if member not in scores.index]
        if missing:
            raise ValueError(f"example members without a fitted DR/DL: {missing[:5]}")
        member_scores = scores.loc[members]
        examples.append(
            ExampleGroup(
                label=str(row[GROUP_NAME_COLUMN]),
                coherent=is_coherent,
                z=float(row[Z_COLUMN]),
                member_dr=member_scores[DR_COLUMN].to_numpy(dtype=float),
                member_dl=member_scores[DL_COLUMN].to_numpy(dtype=float),
            )
        )
    return tuple(examples)


def build_gene_cloud(table: pd.DataFrame) -> GeneCloud:
    """Return every fitted gene's raw DR/DL and validated 1-based cluster id."""
    dr = table[DR_COLUMN].to_numpy(dtype=float)
    dl = table[DL_COLUMN].to_numpy(dtype=float)
    raw_cluster = table[CLUSTER_COLUMN].to_numpy(dtype=float)
    if not np.isfinite(dr).all() or not np.isfinite(dl).all():
        raise ValueError("the grid cluster table carries non-finite DR or DL")
    if not np.equal(raw_cluster, np.floor(raw_cluster)).all():
        raise ValueError("grid cluster ids must be whole numbers")
    cluster = raw_cluster.astype(int)
    if cluster.min() < 1:
        raise ValueError("grid cluster ids must be 1-based")
    return GeneCloud(dr=dr, dl=dl, cluster=cluster)


def build_grid_cells(cloud: GeneCloud) -> tuple[GridCell, ...]:
    """Return each cluster's grid cell and count, bottom row left-to-right first."""
    frame = pd.DataFrame(
        {
            CLUSTER_COLUMN: cloud.cluster,
            "dr_bin": np.digitize(cloud.dr, GRID_DR_CUTS),
            "dl_bin": np.digitize(cloud.dl, GRID_DL_CUTS),
        }
    )
    grouped = frame.groupby(CLUSTER_COLUMN, sort=True)
    unique_bins = grouped[["dr_bin", "dl_bin"]].nunique()
    if (unique_bins > 1).any(axis=None):
        raise ValueError(
            "a cluster's genes straddle a grid cut; the table is not the grid9 partition"
        )
    cells = grouped[["dr_bin", "dl_bin"]].first().assign(n_genes=grouped.size())
    cells = cells.sort_values(["dl_bin", "dr_bin"])
    return tuple(
        GridCell(
            cluster=int(cluster),
            dr_bin=int(cells.loc[cluster, "dr_bin"]),
            dl_bin=int(cells.loc[cluster, "dl_bin"]),
            n_genes=int(cells.loc[cluster, "n_genes"]),
        )
        for cluster in cells.index
    )


def grid_cell_name(cell: GridCell) -> str:
    """Return the cell's name: DL row letter (bottom up) + DR column digit (left to right)."""
    return f"{GRID_ROW_LETTERS[cell.dl_bin]}{cell.dr_bin + 1}"


def build_cluster_curves(table: pd.DataFrame) -> ClusterCurves:
    """Return every fitted gene's dense Gompertz curve and its grid cluster."""
    amplitude = table[AMPLITUDE_COLUMN].to_numpy(dtype=float)
    if not np.isfinite(amplitude).all():
        raise ValueError("the grid cluster table carries a non-finite amplitude")
    rate = table[DR_COLUMN].to_numpy(dtype=float)
    lag = table[DL_COLUMN].to_numpy(dtype=float)
    generations = np.linspace(GENERATIONS[0], GENERATIONS[-1], CURVE_SAMPLES)
    with np.errstate(divide="ignore", invalid="ignore"):  # A == 0 is masked below
        alpha = (rate * np.e) / amplitude
    exponent = alpha[:, None] * (lag[:, None] - generations[None, :]) + 1.0
    curves = amplitude[:, None] * np.exp(-np.exp(np.clip(exponent, -700.0, 700.0)))
    return ClusterCurves(
        generations=generations,
        curves=np.where(amplitude[:, None] == 0, 0.0, curves),
        cluster=table[CLUSTER_COLUMN].to_numpy(dtype=int),
    )


def build_enrichment_panel(
    table: pd.DataFrame,
    cells: tuple[GridCell, ...],
    curated_keys: tuple[tuple[str, str], ...],
) -> EnrichmentPanel:
    """Return the merged L2 dot matrix in panel E's cell order and names."""
    clusters = tuple(cell.cluster for cell in cells)
    l2_rows = table.loc[table[IS_L2_REP_COLUMN].astype(bool)]
    l2_keys = set(
        zip(
            l2_rows[ENRICHMENT_SOURCE_COLUMN].astype(str),
            l2_rows[TERM_ID_COLUMN].astype(str),
            strict=True,
        )
    )
    missing_l2 = [key for key in curated_keys if key not in l2_keys]
    if missing_l2:
        raise ValueError(f"curated terms absent from L2 representatives: {missing_l2}")

    curated_set = set(curated_keys)
    row_keys = pd.Series(
        list(
            zip(
                table[ENRICHMENT_SOURCE_COLUMN].astype(str),
                table[TERM_ID_COLUMN].astype(str),
                strict=True,
            )
        ),
        index=table.index,
    )
    selected = table.loc[row_keys.isin(curated_set)].copy()
    if not ((selected[FDR_COLUMN] > 0) & (selected[FDR_COLUMN] <= 1)).all():
        raise ValueError("p_fdr must lie in (0, 1] for the -log10 colour scale")

    if selected.duplicated(
        subset=[ENRICHMENT_SOURCE_COLUMN, TERM_ID_COLUMN, ENRICHMENT_CLUSTER_COLUMN]
    ).any():
        raise ValueError("merged enrichment has duplicate (source, term_id, Cluster) rows")

    unknown = set(selected[ENRICHMENT_CLUSTER_COLUMN].astype(int)) - set(clusters)
    if unknown:
        raise ValueError(
            f"enrichment terms carry clusters absent from the grid table: {sorted(unknown)}"
        )

    name_by_key = {
        (str(source), str(term_id)): str(term)
        for source, term_id, term in selected[
            [ENRICHMENT_SOURCE_COLUMN, TERM_ID_COLUMN, TERM_COLUMN]
        ].itertuples(index=False, name=None)
    }
    dots = tuple(
        EnrichmentDot(
            key=(str(source), str(term_id)),
            cluster=int(cluster),
            significance=float(-np.log10(fdr)),
            query_fraction=float(query_fraction),
        )
        for source, term_id, cluster, fdr, query_fraction in selected[
            [
                ENRICHMENT_SOURCE_COLUMN,
                TERM_ID_COLUMN,
                ENRICHMENT_CLUSTER_COLUMN,
                FDR_COLUMN,
                QUERY_FRACTION_COLUMN,
            ]
        ].itertuples(index=False, name=None)
    )
    return EnrichmentPanel(
        term_keys=curated_keys,
        terms=tuple(name_by_key[key] for key in curated_keys),
        clusters=clusters,
        labels=tuple(grid_cell_name(cell) for cell in cells),
        dots=dots,
        color_max=float(np.ceil(max(dot.significance for dot in dots))),
    )


def padded_limits(low: float, high: float, padding: float) -> tuple[float, float]:
    """Pad a data range by a fraction of its span."""
    span = high - low
    return low - padding * span, high + padding * span


def tick_values(low: float, high: float, step: float) -> np.ndarray:
    """Tick the fixed grid that falls inside the plotted range."""
    first = np.ceil(low / step) * step
    last = np.floor(high / step) * step
    return np.arange(first, last + step / 2, step)


def histogram_edges(low: float, high: float, bins: int) -> np.ndarray:
    """Return bin edges over [low, high]."""
    return np.linspace(low, high, bins + 1)


def stacked_counts(
    values: np.ndarray, mask: np.ndarray, edges: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return the background and highlighted counts per bin."""
    all_counts, _ = np.histogram(values, bins=edges)
    coherent_counts, _ = np.histogram(values[mask], bins=edges)
    return all_counts - coherent_counts, coherent_counts


# =============================================================================
# 5. RENDERING
# =============================================================================
def draw_figure(
    cloud: TermCloud,
    terms: tuple[CoherentTerm, ...],
    examples: tuple[ExampleGroup, ...],
    genes: GeneCloud,
    cells: tuple[GridCell, ...],
    curves: ClusterCurves,
    enrichment: EnrichmentPanel,
) -> tuple[cns.multipanel, Axes]:
    """Draw row 1 (A, B, C) and row 2 (D above E+F, with G at its right).

    D spans the A+B columns; the E+F container hangs below D, so E lands in A's
    column and F in the rest of the row; G is a tall root to D's right, spanning
    both lower rows. Returns the multipanel itself, not just its figure:
    cnsplots keeps the measured-layout draw callback as a weak reference, so
    the caller must hold the object until the file is written or the panels
    stay unmeasured. Panel A's axes is returned so the caller can read its
    settled box for the pypdf overlay.
    """
    mp = cns.multipanel(max_width=CANVAS_WIDTH_PT, unit="pt")

    schematic_ax = mp.panel(
        "A",
        width=PANEL_A_SIZE_PT,
        height=PANEL_A_SIZE_PT,
        margin_bottom=0,
    )
    blank_container(schematic_ax)

    container_b = mp.panel(
        "B",
        width=PANEL_B_WIDTH_PT,
        height=PANEL_B_HEIGHT_PT,
        margin_bottom=0,
    )
    blank_container(container_b)
    render_panel_b(container_b, cloud, PANEL_B_HEIGHT_PT)

    container_c = mp.panel(
        "C",
        width=PANEL_C_WIDTH_PT,
        height=PANEL_C_HEIGHT_PT,
        margin_right=0,
        margin_bottom=0,
    )
    blank_container(container_c)
    render_panel_c(container_c, terms, PANEL_C_HEIGHT_PT)

    mp.newline()

    container_d = mp.panel(
        "D",
        width=PANEL_D_WIDTH_PT,
        height=PANEL_D_HEIGHT_PT,
        margin_bottom=0,
    )
    blank_container(container_d)
    render_panel_d(container_d, examples, genes)

    container_g = mp.panel(
        "G",
        width=PANEL_G_WIDTH_PT,
        height=PANEL_G_HEIGHT_PT,
        margin_right=0,
        margin_bottom=0,
    )
    blank_container(container_g)
    render_panel_g(container_g, enrichment)

    container_ef = mp.panel(
        "E",
        width=PANEL_BOTTOM_ROW_WIDTH_PT,
        height=PANEL_E_HEIGHT_PT,
        below="D",
        margin_bottom=0,
    )
    blank_container(container_ef)
    render_bottom_row(container_ef, genes, cells, curves)
    return mp, schematic_ax


def render_bottom_row(
    container: Axes, genes: GeneCloud, cells: tuple[GridCell, ...], curves: ClusterCurves
) -> None:
    """Draw E in the left 135 pt and F in the right 166 pt of the bottom row."""
    e_ax = container.inset_axes((0, 0, PANEL_E_WIDTH_PT / PANEL_BOTTOM_ROW_WIDTH_PT, 1))
    blank_container(e_ax)
    render_panel_e(e_ax, genes, cells)
    f_ax = container.inset_axes(
        (
            PANEL_E_WIDTH_PT / PANEL_BOTTOM_ROW_WIDTH_PT,
            (PANEL_E_HEIGHT_PT - PANEL_F_HEIGHT_PT) / PANEL_E_HEIGHT_PT,
            PANEL_F_WIDTH_PT / PANEL_BOTTOM_ROW_WIDTH_PT,
            PANEL_F_HEIGHT_PT / PANEL_E_HEIGHT_PT,
        )
    )
    blank_container(f_ax)
    render_panel_f(f_ax, curves, cells)
    # multipanel would put a panel's letter just left of its axes' top-left
    # corner; F is not a panel of its own, so its letter is drawn the same way.
    # It hangs off the F inset rather than the shared container: multipanel
    # measures a container's texts as top decoration, which would stretch the
    # row by the letter's height and pull G's bottom off E/F's.
    f_ax.text(
        0.0,
        1.0,
        "F",
        transform=f_ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=cns.settings.title_fontsize,
        fontweight=cns.settings.panel_label_fontweight,
    )


def blank_container(container: Axes) -> None:
    """Clear the ticks, turn the axis off and give the container a pt coordinate system."""
    # Clear the ticks before turning the axis off: multipanel measures y-axis
    # decoration even on an axis-off axes, and placeholder ticks would widen
    # the panel's left reserve.
    container.set_xticks([])
    container.set_yticks([])
    container.set_axis_off()


def render_panel_b(container: Axes, cloud: TermCloud, height_pt: float) -> None:
    """Draw the z-vs-FDR cloud and its two marginal histograms."""
    container.set_xlim(0, PANEL_B_WIDTH_PT)
    container.set_ylim(0, height_pt)
    plot_height_pt = height_pt - PANEL_B_BOTTOM_DECORATION_PT - PANEL_B_TOP_HISTOGRAM_HEIGHT_PT
    x_limits = padded_limits(float(cloud.z.min()), float(cloud.z.max()), X_PADDING)
    y_limits = (0.0, float(cloud.fdr.max()) * FDR_HEADROOM)

    plot_ax = container.inset_axes(
        (
            PANEL_B_LEFT_DECORATION_PT / PANEL_B_WIDTH_PT,
            PANEL_B_BOTTOM_DECORATION_PT / height_pt,
            PANEL_B_PLOT_WIDTH_PT / PANEL_B_WIDTH_PT,
            plot_height_pt / height_pt,
        )
    )
    top_ax = container.inset_axes(
        (
            PANEL_B_LEFT_DECORATION_PT / PANEL_B_WIDTH_PT,
            (PANEL_B_BOTTOM_DECORATION_PT + plot_height_pt) / height_pt,
            PANEL_B_PLOT_WIDTH_PT / PANEL_B_WIDTH_PT,
            PANEL_B_TOP_HISTOGRAM_HEIGHT_PT / height_pt,
        )
    )
    right_ax = container.inset_axes(
        (
            (PANEL_B_LEFT_DECORATION_PT + PANEL_B_PLOT_WIDTH_PT) / PANEL_B_WIDTH_PT,
            PANEL_B_BOTTOM_DECORATION_PT / height_pt,
            PANEL_B_RIGHT_HISTOGRAM_WIDTH_PT / PANEL_B_WIDTH_PT,
            plot_height_pt / height_pt,
        )
    )
    render_panel_b_plot(plot_ax, cloud, x_limits, y_limits)
    render_panel_b_marginals(top_ax, right_ax, plot_ax, cloud, x_limits, y_limits)
    add_panel_b_legend(container, cloud, x_limits)


def render_panel_b_plot(
    ax: Axes,
    cloud: TermCloud,
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
) -> None:
    """Scatter every term and mark the cohort cut on both axes."""
    is_background = ~cloud.coherent
    ax.scatter(
        cloud.z[is_background],
        cloud.fdr[is_background],
        s=PANEL_B_POINT_SIZE,
        color=BACKGROUND_COLOR,
        alpha=PANEL_B_POINT_ALPHA,
        linewidths=0,
    )
    ax.scatter(
        cloud.z[cloud.coherent],
        cloud.fdr[cloud.coherent],
        s=PANEL_B_POINT_SIZE,
        color=COHERENT_COLOR,
        alpha=PANEL_B_COHERENT_ALPHA,
        linewidths=0,
    )
    ax.axvline(
        COHERENT_Z_CUT,
        color=FURNITURE_COLOR,
        linestyle="--",
        linewidth=CUTOFF_LINE_WIDTH_PT,
        zorder=0,
    )
    ax.axhline(
        COHERENT_Q_MAX,
        color=FURNITURE_COLOR,
        linestyle="--",
        linewidth=CUTOFF_LINE_WIDTH_PT,
        zorder=0,
    )
    ax.annotate(
        f"FDR = {COHERENT_Q_MAX:g}",
        xy=(x_limits[1], COHERENT_Q_MAX),
        xytext=(-CUTOFF_LABEL_PAD_PT, CUTOFF_LABEL_PAD_PT),
        textcoords="offset points",
        ha="right",
        va="bottom",
        fontsize=CUTOFF_LABEL_FONT_PT,
        color=FURNITURE_COLOR,
    )
    ax.annotate(
        f"$z = {COHERENT_Z_CUT:g}$",
        xy=(COHERENT_Z_CUT, y_limits[1]),
        xytext=(-CUTOFF_LABEL_PAD_PT, -CUTOFF_LABEL_PAD_PT),
        textcoords="offset points",
        ha="right",
        va="top",
        fontsize=CUTOFF_LABEL_FONT_PT,
        color=FURNITURE_COLOR,
    )
    ax.set_xlim(*x_limits)
    ax.set_ylim(*y_limits)
    ax.set_xticks(tick_values(*x_limits, COHERENCE_TICK_STEP))
    ax.set_yticks(tick_values(y_limits[0], y_limits[1], FDR_TICK_STEP))
    ax.set_xlabel(PANEL_B_X_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.set_ylabel(PANEL_B_Y_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.tick_params(axis="both", labelsize=PLOT_TICK_FONT_PT)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)


def add_panel_b_legend(
    container: Axes,
    cloud: TermCloud,
    x_limits: tuple[float, float],
) -> None:
    """Name the two point styles above the top histogram, starting at z = 1."""
    handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markersize=float(np.sqrt(PANEL_B_POINT_SIZE)),
            color=BACKGROUND_COLOR,
        ),
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markersize=float(np.sqrt(PANEL_B_POINT_SIZE)),
            color=COHERENT_COLOR,
        ),
    ]
    labels = [
        f"All terms (n = {len(cloud.z):,})",
        f"Coherent (n = {int(cloud.coherent.sum()):,})",
    ]
    # The legend block's top sits on the histogram's top edge and its left edge
    # on the z = PANEL_B_LEGEND_Z grid line.
    z_fraction = (PANEL_B_LEGEND_Z - x_limits[0]) / (x_limits[1] - x_limits[0])
    anchor = (
        (PANEL_B_LEFT_DECORATION_PT + z_fraction * PANEL_B_PLOT_WIDTH_PT) / PANEL_B_WIDTH_PT,
        1.0,
    )
    container.legend(
        handles,
        labels,
        loc="upper left",
        bbox_to_anchor=anchor,
        frameon=False,
        fontsize=LEGEND_FONT_PT,
        handlelength=0.8,
        handletextpad=0.4,
        labelspacing=0.3,
        borderaxespad=0.0,
        borderpad=0.0,
    )


def render_panel_b_marginals(
    top_ax: Axes,
    right_ax: Axes,
    plot_ax: Axes,
    cloud: TermCloud,
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
) -> None:
    """Draw the z and FDR distributions along their own axes."""
    z_edges = histogram_edges(x_limits[0], x_limits[1], PANEL_B_BINS)
    fdr_edges = histogram_edges(y_limits[0], y_limits[1], PANEL_B_BINS)
    z_background, z_coherent = stacked_counts(cloud.z, cloud.coherent, z_edges)
    q_background, q_coherent = stacked_counts(cloud.fdr, cloud.coherent, fdr_edges)

    # Empty bins are skipped: a zero-height bar still renders as a hairline at
    # its baseline, which would draw a false rule across the histogram.
    z_highlighted = z_coherent > 0
    z_shaded = z_background > 0
    top_ax.bar(
        z_edges[:-1][z_highlighted],
        z_coherent[z_highlighted],
        width=np.diff(z_edges)[z_highlighted],
        align="edge",
        color=COHERENT_COLOR,
        linewidth=0,
    )
    top_ax.bar(
        z_edges[:-1][z_shaded],
        z_background[z_shaded],
        bottom=z_coherent[z_shaded],
        width=np.diff(z_edges)[z_shaded],
        align="edge",
        color=BACKGROUND_COLOR,
        linewidth=0,
    )
    q_highlighted = q_coherent > 0
    q_shaded = q_background > 0
    right_ax.barh(
        fdr_edges[:-1][q_shaded],
        q_background[q_shaded],
        left=q_coherent[q_shaded],
        height=np.diff(fdr_edges)[q_shaded],
        align="edge",
        color=BACKGROUND_COLOR,
        linewidth=0,
    )
    right_ax.barh(
        fdr_edges[:-1][q_highlighted],
        q_coherent[q_highlighted],
        height=np.diff(fdr_edges)[q_highlighted],
        align="edge",
        color=COHERENT_COLOR,
        linewidth=0,
    )

    top_ax.axvline(
        COHERENT_Z_CUT,
        color=FURNITURE_COLOR,
        linestyle="--",
        linewidth=CUTOFF_LINE_WIDTH_PT,
    )
    right_ax.axhline(
        COHERENT_Q_MAX,
        color=FURNITURE_COLOR,
        linestyle="--",
        linewidth=CUTOFF_LINE_WIDTH_PT,
    )
    top_ax.sharex(plot_ax)
    right_ax.sharey(plot_ax)
    top_ax.set_ylim(0, float((z_background + z_coherent).max() * 1.08))
    right_ax.set_xlim(0, float((q_background + q_coherent).max() * 1.08))
    hide_frame(top_ax)
    hide_frame(right_ax)


def hide_frame(ax: Axes) -> None:
    """Remove every frame element from a marginal axes, sharing axes included."""
    ax.set_axis_off()
    ax.set_frame_on(False)
    ax.patch.set_visible(False)
    for spine in ax.spines.values():
        spine.set_visible(False)


def panel_c_adaptive_limits(
    mean_dr: np.ndarray, mean_dl: np.ndarray
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Return data-adaptive DR/DL limits with symmetric halo margins around the terms."""
    dr_low = float(np.floor((mean_dr.min() - PANEL_C_DR_LEFT_PAD) * 50.0) / 50.0)
    dr_high = float(np.ceil((mean_dr.max() + PANEL_C_DR_RIGHT_PAD) * 50.0) / 50.0)
    dl_low = float(np.floor((min(0.0, float(mean_dl.min())) - PANEL_C_DL_BOTTOM_PAD) * 50.0) / 50.0)
    dl_high = float(np.ceil((mean_dl.max() + PANEL_C_DL_TOP_PAD) * 20.0) / 20.0)
    return (dr_low, dr_high), (dl_low, dl_high)


def render_panel_c(container: Axes, terms: tuple[CoherentTerm, ...], height_pt: float) -> None:
    """Draw coherent term bubbles on data-adaptive DR/DL limits with evenly spread callouts."""
    container.set_xlim(0, PANEL_C_WIDTH_PT)
    container.set_ylim(0, height_pt)
    ax = container.inset_axes(
        (
            PANEL_C_LEFT_DECORATION_PT / PANEL_C_WIDTH_PT,
            PANEL_C_BOTTOM_DECORATION_PT / height_pt,
            PANEL_C_PLOT_WIDTH_PT / PANEL_C_WIDTH_PT,
            PANEL_C_PLOT_HEIGHT_PT / height_pt,
        )
    )
    mean_dr = np.array([term.mean_dr for term in terms])
    mean_dl = np.array([term.mean_dl for term in terms])
    sizes = np.array([term.n_scored for term in terms], dtype=float)
    x_limits, y_limits = panel_c_adaptive_limits(mean_dr, mean_dl)

    ax.scatter(
        mean_dr,
        mean_dl,
        s=TERM_SIZE_SCALE * np.log10(sizes),
        color=COHERENT_COLOR,
        alpha=TERM_POINT_ALPHA,
        edgecolors=TERM_POINT_EDGE_COLOR,
        linewidths=TERM_POINT_EDGE_PT,
        zorder=2,
    )
    ax.set_xlim(*x_limits)
    ax.set_ylim(*y_limits)
    ax.set_xticks(tick_values(*x_limits, PANEL_C_DR_TICK_STEP))
    ax.set_yticks(tick_values(0.0, y_limits[1], PANEL_C_DL_TICK_STEP))
    ax.set_xlabel(PANEL_C_X_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.set_ylabel(PANEL_C_Y_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.tick_params(axis="both", labelsize=PLOT_TICK_FONT_PT)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    clean_terms = filter_panel_c_label_candidates(terms)
    add_panel_c_callouts(ax, terms, clean_terms, x_limits, y_limits)
    add_panel_c_size_legend(ax)


def is_clean_panel_c_label(name: str) -> bool:
    """Return True if a coherent term name is informative and free of non-yeast artifacts."""
    if name in PANEL_C_LABEL_EXCLUDE_EXACT:
        return False
    return not any(pattern in name for pattern in PANEL_C_LABEL_EXCLUDE_PATTERNS)


def filter_panel_c_label_candidates(terms: tuple[CoherentTerm, ...]) -> tuple[CoherentTerm, ...]:
    """Keep clean coherent terms, deduplicated by exact display name (largest n first)."""
    clean = [term for term in terms if is_clean_panel_c_label(term.group_name)]
    clean.sort(key=lambda term: (-term.n_scored, term.z, term.group_name))
    seen: set[str] = set()
    unique: list[CoherentTerm] = []
    for term in clean:
        if term.group_name not in seen:
            seen.add(term.group_name)
            unique.append(term)
    return tuple(unique)


def _text_width_pt(text: str, font_pt: float) -> float:
    """Measure one label's rendered width in points using the house sans-serif font."""
    font_path = findfont(FontProperties(family=list(FONT_SANS_SERIF)))
    font = FontProperties(fname=font_path, size=font_pt)
    return float(TextToPath().get_text_width_height_descent(text, font, False)[0])


def _wrap_two_lines(label: str, font_pt: float) -> tuple[str, float] | None:
    """Return the narrowest two-line word split (text, max_line_width_pt) if shorter."""
    words = label.split()
    if len(words) < 2:
        return None
    best_maxw = _text_width_pt(label, font_pt)
    best_split: tuple[str, float] | None = None
    for split_idx in range(1, len(words)):
        line_one = " ".join(words[:split_idx])
        line_two = " ".join(words[split_idx:])
        max_width = max(_text_width_pt(line_one, font_pt), _text_width_pt(line_two, font_pt))
        if max_width < best_maxw:
            best_maxw = max_width
            best_split = (f"{line_one}\n{line_two}", best_maxw)
    return best_split


def _segments_intersect(a1: Point2D, a2: Point2D, b1: Point2D, b2: Point2D) -> bool:
    """Return True if open line segments a1-a2 and b1-b2 cross strictly."""

    def ccw(p: Point2D, q: Point2D, r: Point2D) -> float:
        return (r[1] - p[1]) * (q[0] - p[0]) - (q[1] - p[1]) * (r[0] - p[0])

    return (ccw(a1, b1, b2) * ccw(a2, b1, b2) < 0) and (ccw(a1, a2, b1) * ccw(a1, a2, b2) < 0)


def _rects_overlap(first: Rect2D, second: Rect2D, pad_x: float, pad_y: float) -> bool:
    """Return True if two axis-aligned rectangles overlap within (pad_x, pad_y)."""
    return not (
        first[2] + pad_x <= second[0]
        or second[2] + pad_x <= first[0]
        or first[3] + pad_y <= second[1]
        or second[3] + pad_y <= first[1]
    )


def _segment_hits_rect(p1: Point2D, p2: Point2D, rect: Rect2D) -> bool:
    """Return True if segment p1-p2 enters or crosses rectangle rect."""
    x0, y0, x1, y1 = rect
    if (
        max(p1[0], p2[0]) < x0
        or min(p1[0], p2[0]) > x1
        or max(p1[1], p2[1]) < y0
        or min(p1[1], p2[1]) > y1
    ):
        return False
    inside = any(x0 <= px <= x1 and y0 <= py <= y1 for px, py in (p1, p2))
    edges = (
        ((x0, y0), (x1, y0)),
        ((x1, y0), (x1, y1)),
        ((x1, y1), (x0, y1)),
        ((x0, y1), (x0, y0)),
    )
    return inside or any(_segments_intersect(p1, p2, e1, e2) for e1, e2 in edges)


def _segment_point_distance(p1: Point2D, p2: Point2D, point: Point2D) -> float:
    """Return the Euclidean distance in points from point to segment p1-p2."""
    vx, vy = p2[0] - p1[0], p2[1] - p1[1]
    wx, wy = point[0] - p1[0], point[1] - p1[1]
    seg_len_sq = vx * vx + vy * vy
    if seg_len_sq <= 1e-9:
        return float(np.hypot(wx, wy))
    proj = max(0.0, min(1.0, (wx * vx + wy * vy) / seg_len_sq))
    return float(np.hypot(point[0] - (p1[0] + proj * vx), point[1] - (p1[1] + proj * vy)))


def _candidate_label_geometry(
    origin: Point2D,
    radius: float,
    ux: float,
    uy: float,
    width: float,
    height: float,
) -> tuple[str, float, float, Rect2D, Segment2D]:
    """Build (ha, tx, ty, rect, segment) for one outward radial callout candidate."""
    ax_pt = origin[0] + radius * ux
    ay_pt = origin[1] + radius * uy
    if ux >= 0.25:
        ha, tx = "left", ax_pt + 0.8
        rect = (tx, ay_pt - height / 2.0, tx + width, ay_pt + height / 2.0)
    elif ux <= -0.25:
        ha, tx = "right", ax_pt - 0.8
        rect = (tx - width, ay_pt - height / 2.0, tx, ay_pt + height / 2.0)
    else:
        ha, tx = "center", ax_pt
        y0 = ay_pt + 0.7 if uy >= 0.0 else ay_pt - 0.7 - height
        rect = (tx - width / 2.0, y0, tx + width / 2.0, y0 + height)
    return ha, tx, (rect[1] + rect[3]) / 2.0, rect, (origin, (ax_pt, ay_pt))


def _is_valid_callout_geometry(
    rect: Rect2D,
    segment: Segment2D,
    all_pts: np.ndarray,
    all_r: np.ndarray,
    placed_rects: list[Rect2D],
    placed_segs: list[Segment2D],
) -> bool:
    """Return True if candidate rect and leader stay in-bounds and collision-free."""
    in_bounds = (
        rect[0] >= 1.5
        and rect[2] <= PANEL_C_PLOT_WIDTH_PT - 1.5
        and rect[1] >= 1.2
        and rect[3] <= PANEL_C_PLOT_HEIGHT_PT - 1.2
    )
    pad = all_r + 1.3
    hits_dot = bool(
        np.any(
            (all_pts[:, 0] >= rect[0] - pad)
            & (all_pts[:, 0] <= rect[2] + pad)
            & (all_pts[:, 1] >= rect[1] - pad)
            & (all_pts[:, 1] <= rect[3] + pad)
        )
    )
    if not in_bounds or hits_dot:
        return False
    hits_label = any(
        _rects_overlap(rect, existing, PANEL_C_LABEL_PAD_X_PT, PANEL_C_LABEL_PAD_Y_PT)
        for existing in placed_rects
    )
    crosses_leader = any(
        _segments_intersect(segment[0], segment[1], seg[0], seg[1]) for seg in placed_segs
    )
    if hits_label or crosses_leader:
        return False
    padded_rect = (rect[0] - 0.6, rect[1] - 0.5, rect[2] + 0.6, rect[3] + 0.5)
    seg_hits_existing = any(
        _segment_hits_rect(
            segment[0],
            segment[1],
            (er[0] - 0.6, er[1] - 0.5, er[2] + 0.6, er[3] + 0.5),
        )
        for er in placed_rects
    )
    existing_hits_new = any(_segment_hits_rect(s[0], s[1], padded_rect) for s in placed_segs)
    return not (seg_hits_existing or existing_hits_new)


def _count_crossed_dots(
    segment: Segment2D,
    origin: Point2D,
    all_pts: np.ndarray,
    all_r: np.ndarray,
) -> int:
    """Count unrelated scatter dots intersected by one candidate leader segment."""
    crossed = 0
    for index in range(len(all_pts)):
        dot_x, dot_y = float(all_pts[index, 0]), float(all_pts[index, 1])
        if np.hypot(dot_x - origin[0], dot_y - origin[1]) < 0.1:
            continue
        if (
            _segment_point_distance(segment[0], segment[1], (dot_x, dot_y))
            < float(all_r[index]) + 0.7
        ):
            crossed += 1
    return crossed


def _rank_halo_candidates(
    clean_terms: tuple[CoherentTerm, ...],
    box: CalloutBox,
    center: Point2D,
) -> list[tuple[CoherentTerm, Point2D]]:
    """Order clean coherent terms by biological prominence and thin dense interior points."""
    if not clean_terms:
        return []
    coords = np.array([box.to_pt(term.mean_dr, term.mean_dl) for term in clean_terms])
    distances = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
    np.fill_diagonal(distances, np.inf)
    nn_dist = distances.min(axis=1) if len(clean_terms) > 1 else np.full(len(clean_terms), 10.0)

    scored: list[tuple[float, CoherentTerm, Point2D]] = []
    for index, term in enumerate(clean_terms):
        px, py = float(coords[index, 0]), float(coords[index, 1])
        is_outlier = (term.mean_dl >= PANEL_C_OUTLIER_DL_CUT) or (
            term.mean_dr >= PANEL_C_OUTLIER_DR_CUT
        )
        is_strong = term.z <= PANEL_C_STRONG_Z_CUT
        score = (
            (80.0 if is_outlier else 0.0)
            + (25.0 if is_strong else 0.0)
            + (-term.z) * 2.2
            + float(np.log10(term.n_scored)) * 2.5
            + min(float(nn_dist[index]), 10.0) * 1.1
            + 0.14 * float(np.hypot(px - center[0], py - center[1]))
        )
        scored.append((score, term, (px, py)))
    scored.sort(key=lambda item: item[0], reverse=True)

    selected: list[tuple[CoherentTerm, Point2D]] = []
    for _, term, origin in scored:
        is_exempt = (
            term.mean_dl >= PANEL_C_OUTLIER_DL_CUT
            or term.mean_dr >= PANEL_C_OUTLIER_DR_CUT
            or term.z <= PANEL_C_STRONG_Z_CUT
        )
        too_close = any(
            np.hypot(origin[0] - other[0], origin[1] - other[1]) < PANEL_C_MIN_POINT_SEP_PT
            for _, other in selected
        )
        if is_exempt or not too_close:
            selected.append((term, origin))
    return selected


def _evaluate_callout_variant(
    text: str,
    width: float,
    height: float,
    origin: Point2D,
    out_unit: Point2D,
    radii: tuple[float, ...],
    unit_dirs: tuple[Point2D, ...],
    dot_cap: int,
    wrap_pen: float,
    all_pts: np.ndarray,
    all_r: np.ndarray,
    placed_rects: list[Rect2D],
    placed_segs: list[Segment2D],
) -> PlacedCallout | None:
    """Return the lowest-cost collision-free placement for one single/two-line text variant."""
    best: PlacedCallout | None = None
    for radius in radii:
        for ux, uy in unit_dirs:
            ha, tx, ty, rect, seg = _candidate_label_geometry(origin, radius, ux, uy, width, height)
            if not _is_valid_callout_geometry(rect, seg, all_pts, all_r, placed_rects, placed_segs):
                continue
            dots_crossed = _count_crossed_dots(seg, origin, all_pts, all_r)
            if dots_crossed > dot_cap:
                continue
            rcx, rcy = (rect[0] + rect[2]) / 2.0, (rect[1] + rect[3]) / 2.0
            min_label_dist = min(
                (
                    float(np.hypot(rcx - (er[0] + er[2]) / 2.0, rcy - (er[1] + er[3]) / 2.0))
                    for er in placed_rects[1:]
                ),
                default=40.0,
            )
            out_align = ux * out_unit[0] + uy * out_unit[1]
            cost = (
                radius
                + dots_crossed * 10.0
                - out_align * 5.0
                - min(min_label_dist, 26.0) * 0.65
                + wrap_pen
            )
            if best is None or cost < best.cost:
                best = PlacedCallout(
                    text=text, ha=ha, tx=tx, ty=ty, rect=rect, segment=seg, cost=cost
                )
        if best is not None and best.cost < 8.0:
            break
    return best


def _best_callout_placement(
    term: CoherentTerm,
    origin: Point2D,
    center: Point2D,
    unit_dirs: tuple[Point2D, ...],
    all_pts: np.ndarray,
    all_r: np.ndarray,
    placed_rects: list[Rect2D],
    placed_segs: list[Segment2D],
) -> PlacedCallout | None:
    """Search single-line and two-line radial halo slots and pick the cleanest fit."""
    line_height = PANEL_C_LABEL_FONT_PT * 1.15
    width = _text_width_pt(term.group_name, PANEL_C_LABEL_FONT_PT)
    variants: list[tuple[str, float, float, float]] = [(term.group_name, width, line_height, 0.0)]
    if width > PANEL_C_WRAP_WIDTH_PT:
        wrapped = _wrap_two_lines(term.group_name, PANEL_C_LABEL_FONT_PT)
        if wrapped is not None:
            variants.append((wrapped[0], wrapped[1], line_height * 2.15, 1.5))

    is_strong = term.z <= PANEL_C_STRONG_Z_CUT
    dot_cap = PANEL_C_MAX_CROSS_DOTS_STRONG if is_strong else PANEL_C_MAX_CROSS_DOTS_STD
    radii = PANEL_C_HALO_RADII_STRONG if is_strong else PANEL_C_HALO_RADII_STD
    out_norm = float(np.hypot(origin[0] - center[0], origin[1] - center[1])) + 1e-6
    out_unit = ((origin[0] - center[0]) / out_norm, (origin[1] - center[1]) / out_norm)

    best: PlacedCallout | None = None
    for v_text, v_w, v_h, wrap_pen in variants:
        cand = _evaluate_callout_variant(
            v_text,
            v_w,
            v_h,
            origin,
            out_unit,
            radii,
            unit_dirs,
            dot_cap,
            wrap_pen,
            all_pts,
            all_r,
            placed_rects,
            placed_segs,
        )
        if cand is not None and (best is None or cand.cost < best.cost):
            best = cand
    return best


def add_panel_c_callouts(
    ax: Axes,
    all_terms: tuple[CoherentTerm, ...],
    clean_terms: tuple[CoherentTerm, ...],
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
) -> None:
    """Distribute collision-free verbatim term callouts evenly around the 360-degree halo."""
    box = CalloutBox(
        x_limits=x_limits,
        y_limits=y_limits,
        width_pt=PANEL_C_PLOT_WIDTH_PT,
        height_pt=PANEL_C_PLOT_HEIGHT_PT,
    )
    all_pts = np.array([box.to_pt(term.mean_dr, term.mean_dl) for term in all_terms])
    all_sizes = np.array([term.n_scored for term in all_terms], dtype=float)
    all_r = np.sqrt(TERM_SIZE_SCALE * np.log10(all_sizes) / np.pi)
    center = (float(np.median(all_pts[:, 0])), float(np.median(all_pts[:, 1])))
    angles = np.linspace(0.0, 2.0 * np.pi, PANEL_C_HALO_ANGLES, endpoint=False)
    unit_dirs = tuple((float(np.cos(angle)), float(np.sin(angle))) for angle in angles)

    legend_rect: Rect2D = (
        PANEL_C_PLOT_WIDTH_PT - PANEL_C_LEGEND_RESERVE_PT[0],
        PANEL_C_PLOT_HEIGHT_PT - PANEL_C_LEGEND_RESERVE_PT[1],
        PANEL_C_PLOT_WIDTH_PT,
        PANEL_C_PLOT_HEIGHT_PT,
    )
    placed_rects: list[Rect2D] = [legend_rect]
    placed_segs: list[Segment2D] = []
    placed: list[PlacedCallout] = []

    for term, origin in _rank_halo_candidates(clean_terms, box, center):
        if len(placed) >= PANEL_C_MAX_LABELS:
            break
        fit = _best_callout_placement(
            term, origin, center, unit_dirs, all_pts, all_r, placed_rects, placed_segs
        )
        if fit is not None:
            placed_rects.append(fit.rect)
            placed_segs.append(fit.segment)
            placed.append(fit)

    for callout in placed:
        dx_p, dy_p = box.to_data(*callout.segment[0])
        dx_e, dy_e = box.to_data(*callout.segment[1])
        dx_t, dy_t = box.to_data(callout.tx, callout.ty)
        ax.plot(
            [dx_p, dx_e],
            [dy_p, dy_e],
            color=PANEL_C_LEADER_COLOR,
            linewidth=PANEL_C_LEADER_WIDTH_PT,
            zorder=1.5,
        )
        ax.text(
            dx_t,
            dy_t,
            callout.text,
            ha=callout.ha,
            va="center",
            fontsize=PANEL_C_LABEL_FONT_PT,
            color=PANEL_C_LABEL_COLOR,
            linespacing=1.05,
            zorder=4,
        )


def add_panel_c_size_legend(ax: Axes) -> None:
    """Draw a compact marker-area key in panel C's open top-right corner."""
    handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markerfacecolor=COHERENT_COLOR,
            markeredgecolor=TERM_POINT_EDGE_COLOR,
            markeredgewidth=TERM_POINT_EDGE_PT,
            markersize=np.sqrt(TERM_SIZE_SCALE * np.log10(size)),
        )
        for size in TERM_SIZE_LEGEND_VALUES
    ]
    labels = [f"{size:,}" for size in TERM_SIZE_LEGEND_VALUES]
    ax.legend(
        handles,
        labels,
        loc="upper right",
        bbox_to_anchor=(0.99, 0.99),
        frameon=False,
        fontsize=4.0,
        title=TERM_SIZE_LEGEND_TITLE,
        title_fontsize=4.2,
        handlelength=0.8,
        handletextpad=0.3,
        labelspacing=0.25,
        borderaxespad=0.0,
        borderpad=0.0,
    )


def render_panel_d(container: Axes, examples: tuple[ExampleGroup, ...], genes: GeneCloud) -> None:
    """Draw the coherent/incoherent examples as 2 x 4 mini scatters."""
    container.set_xlim(0, PANEL_D_WIDTH_PT)
    container.set_ylim(0, PANEL_D_HEIGHT_PT)
    x_limits, y_limits = DR_AXIS_LIMITS, DL_AXIS_LIMITS
    rows = (
        ("Coherent", COHERENT_COLOR, tuple(group for group in examples if group.coherent)),
        ("Incoherent", INCOHERENT_COLOR, tuple(group for group in examples if not group.coherent)),
    )
    titles = wrap_example_titles(tuple(group.label for _, _, groups in rows for group in groups))
    for row, (label, color, groups) in enumerate(rows):
        bottom_pt = PANEL_D_BOTTOM_DECORATION_PT + (1 - row) * (
            PANEL_D_ROW_HEIGHT_PT + PANEL_D_GAP_PT
        )
        container.text(
            PANEL_D_Y_LABEL_PT + PANEL_D_ROW_LABEL_PT / 2,
            bottom_pt + PANEL_D_PLOT_HEIGHT_PT / 2,
            label,
            ha="center",
            va="center",
            fontsize=EXAMPLE_ROW_LABEL_FONT_PT,
            color=color,
        )
        for column, group in enumerate(groups):
            left_pt = PANEL_D_PLOT_LEFT_PT + column * (PANEL_D_PLOT_WIDTH_PT + PANEL_D_GAP_PT)
            ax = container.inset_axes(
                (
                    left_pt / PANEL_D_WIDTH_PT,
                    bottom_pt / PANEL_D_HEIGHT_PT,
                    PANEL_D_PLOT_WIDTH_PT / PANEL_D_WIDTH_PT,
                    PANEL_D_PLOT_HEIGHT_PT / PANEL_D_HEIGHT_PT,
                )
            )
            draw_example_scatter(ax, group, genes, color, x_limits, y_limits, row, column)
            ax.set_title(
                titles[row * EXAMPLE_GROUPS_PER_ROW + column],
                fontsize=EXAMPLE_TITLE_FONT_PT,
                pad=1.0,
                linespacing=0.95,
            )

    container.text(
        PANEL_D_PLOT_LEFT_PT + (PANEL_D_WIDTH_PT - PANEL_D_PLOT_LEFT_PT) / 2,
        2.0,
        PANEL_D_X_LABEL,
        ha="center",
        va="bottom",
        fontsize=PLOT_LABEL_FONT_PT,
    )
    container.text(
        PANEL_D_Y_LABEL_PT / 2,
        PANEL_D_BOTTOM_DECORATION_PT
        + (PANEL_D_ROW_HEIGHT_PT + PANEL_D_GAP_PT + PANEL_D_PLOT_HEIGHT_PT) / 2,
        PANEL_D_Y_LABEL,
        ha="center",
        va="center",
        rotation=90,
        fontsize=PLOT_LABEL_FONT_PT,
    )


def draw_example_scatter(
    ax: Axes,
    group: ExampleGroup,
    genes: GeneCloud,
    color: str,
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
    row: int,
    column: int,
) -> None:
    """Scatter one example's members over the shared grey all-gene cloud."""
    inside = inside_limits(genes.dr, genes.dl)
    ax.scatter(
        genes.dr[inside],
        genes.dl[inside],
        s=EXAMPLE_CLOUD_SIZE,
        color=BACKGROUND_COLOR,
        alpha=EXAMPLE_CLOUD_ALPHA,
        linewidths=0,
        zorder=1,
        # 8 x 4,521 vector markers would add ~3 MB of decorative paths.
        rasterized=True,
    )
    member_inside = inside_limits(group.member_dr, group.member_dl)
    ax.scatter(
        group.member_dr[member_inside],
        group.member_dl[member_inside],
        s=EXAMPLE_MEMBER_SIZE,
        color=color,
        alpha=EXAMPLE_MEMBER_ALPHA,
        linewidths=0,
        zorder=2,
    )
    ax.set_xlim(*x_limits)
    ax.set_ylim(*y_limits)
    ax.set_xticks(tick_values(*x_limits, EXAMPLE_DR_TICK_STEP))
    ax.set_yticks(tick_values(*y_limits, EXAMPLE_DL_TICK_STEP))
    ax.tick_params(axis="both", labelsize=PLOT_TICK_FONT_PT, length=1.5, width=0.4, pad=1.0)
    ax.tick_params(axis="x", labelbottom=row == 1)
    ax.tick_params(axis="y", labelleft=column == 0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.4)
    ax.text(
        0.97,
        0.93,
        f"z={group.z:.2f}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=EXAMPLE_Z_FONT_PT,
        color=FURNITURE_COLOR,
        path_effects=label_path_effects(),
        zorder=3,
    )


def wrap_example_titles(labels: tuple[str, ...]) -> list[str]:
    """Wrap each example's group name to its mini-panel width."""
    return _wrap_labels(labels, EXAMPLE_TITLE_FONT_PT, PANEL_D_PLOT_WIDTH_PT)


def render_panel_e(container: Axes, genes: GeneCloud, cells: tuple[GridCell, ...]) -> None:
    """Scatter every gene in DR-DL space and draw the nine-cell grid with its counts."""
    container.set_xlim(0, PANEL_E_WIDTH_PT)
    container.set_ylim(0, PANEL_E_HEIGHT_PT)
    ax = container.inset_axes(
        (
            PANEL_E_LEFT_DECORATION_PT / PANEL_E_WIDTH_PT,
            PANEL_E_BOTTOM_DECORATION_PT / PANEL_E_HEIGHT_PT,
            PANEL_E_PLOT_WIDTH_PT / PANEL_E_WIDTH_PT,
            PANEL_E_PLOT_HEIGHT_PT / PANEL_E_HEIGHT_PT,
        )
    )
    x_limits, y_limits = DR_AXIS_LIMITS, DL_AXIS_LIMITS

    inside = inside_limits(genes.dr, genes.dl)
    ax.scatter(
        genes.dr[inside],
        genes.dl[inside],
        s=GENE_POINT_SIZE,
        color=BACKGROUND_COLOR,
        alpha=GENE_POINT_ALPHA,
        linewidths=0,
    )
    draw_grid_cuts(ax, x_limits, y_limits)
    add_grid_cell_labels(ax, cells, x_limits, y_limits)
    ax.set_xlim(*x_limits)
    ax.set_ylim(*y_limits)
    ax.set_xticks(tick_values(*x_limits, GENE_DR_TICK_STEP))
    ax.set_yticks(tick_values(*y_limits, GENE_DL_TICK_STEP))
    ax.set_xlabel(PANEL_E_X_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.set_ylabel(PANEL_E_Y_LABEL, fontsize=PLOT_LABEL_FONT_PT)
    ax.tick_params(axis="both", labelsize=PLOT_TICK_FONT_PT)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def draw_grid_cuts(ax: Axes, x_limits: tuple[float, float], y_limits: tuple[float, float]) -> None:
    """Draw the two DR and two DL cuts, with their values at the top and right edges."""
    for cut in GRID_DR_CUTS:
        ax.axvline(cut, color=FURNITURE_COLOR, linewidth=GRID_LINE_WIDTH_PT, zorder=2)
        ax.text(
            cut,
            y_limits[1],
            f"{cut:g}",
            ha="right",
            va="top",
            fontsize=GRID_CUT_FONT_PT,
            color=FURNITURE_COLOR,
            zorder=4,
            path_effects=label_path_effects(),
        )
    for cut in GRID_DL_CUTS:
        ax.axhline(cut, color=FURNITURE_COLOR, linewidth=GRID_LINE_WIDTH_PT, zorder=2)
        ax.text(
            x_limits[1],
            cut,
            f"{cut:g}",
            ha="right",
            va="bottom",
            fontsize=GRID_CUT_FONT_PT,
            color=FURNITURE_COLOR,
            zorder=4,
            path_effects=label_path_effects(),
        )


def add_grid_cell_labels(
    ax: Axes,
    cells: tuple[GridCell, ...],
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
) -> None:
    """Write each cell's grid name and gene count on the cell's left edge."""
    dr_edges = (x_limits[0], *GRID_DR_CUTS, x_limits[1])
    dl_edges = (y_limits[0], *GRID_DL_CUTS, y_limits[1])
    x_offset = (x_limits[1] - x_limits[0]) * GRID_LABEL_X_INSET_PT / PANEL_E_PLOT_WIDTH_PT
    y_offset = (y_limits[1] - y_limits[0]) * GRID_LABEL_Y_INSET_PT / PANEL_E_PLOT_HEIGHT_PT

    for cell in cells:
        x = dr_edges[cell.dr_bin] + x_offset
        # The bottom strip holds the DL = 0 pile-up: anchor its label at the
        # strip's top so the text stays above the piled-up genes; the taller
        # cells are labelled at mid-height where their cloud is thin.
        y = (
            dl_edges[1] - y_offset
            if cell.dl_bin == 0
            else (dl_edges[cell.dl_bin] + dl_edges[cell.dl_bin + 1]) / 2
        )
        vertical = "top" if cell.dl_bin == 0 else "center"
        ax.text(
            x,
            y,
            f"{grid_cell_name(cell)}: {cell.n_genes:,}",
            ha="left",
            va=vertical,
            fontsize=GRID_CELL_FONT_PT,
            color=GRID_LABEL_COLOR,
            zorder=4,
            path_effects=label_path_effects(),
        )


def label_path_effects() -> list[pe.AbstractPathEffect]:
    """Return the white halo that keeps panel E's grid labels legible over the cloud."""
    return [pe.withStroke(linewidth=GRID_LABEL_STROKE_PT, foreground="white")]


def render_panel_f(container: Axes, panel: ClusterCurves, cells: tuple[GridCell, ...]) -> None:
    """Draw one mini panel per grid cell: grey gene curves and the red cell mean."""
    container.set_xlim(0, PANEL_F_WIDTH_PT)
    container.set_ylim(0, PANEL_F_HEIGHT_PT)
    if len(cells) != PANEL_F_GRID_COLUMNS * PANEL_F_GRID_ROWS:
        raise ValueError(
            f"panel F expects {PANEL_F_GRID_COLUMNS * PANEL_F_GRID_ROWS} grid cells, "
            f"found {len(cells)}"
        )
    x_limits = (float(panel.generations[0]), float(panel.generations[-1]))
    y_limits = padded_limits(float(panel.curves.min()), float(panel.curves.max()), CURVE_Y_PADDING)

    for cell in cells:
        # The mini grid mirrors panel E: A (dl_bin 0) at the bottom, C at the top.
        row = PANEL_F_GRID_ROWS - 1 - cell.dl_bin
        column = cell.dr_bin
        left_pt = PANEL_F_LEFT_DECORATION_PT + column * (
            PANEL_F_PLOT_WIDTH_PT + PANEL_F_COLUMN_GAP_PT
        )
        bottom_pt = PANEL_F_BOTTOM_DECORATION_PT + (PANEL_F_GRID_ROWS - 1 - row) * (
            PANEL_F_PLOT_HEIGHT_PT + PANEL_F_TITLE_PT + PANEL_F_ROW_GAP_PT
        )
        ax = container.inset_axes(
            (
                left_pt / PANEL_F_WIDTH_PT,
                bottom_pt / PANEL_F_HEIGHT_PT,
                PANEL_F_PLOT_WIDTH_PT / PANEL_F_WIDTH_PT,
                PANEL_F_PLOT_HEIGHT_PT / PANEL_F_HEIGHT_PT,
            )
        )
        is_member = panel.cluster == cell.cluster
        draw_cluster_curves(ax, panel, is_member, x_limits, y_limits, row, column)
        container.text(
            left_pt + PANEL_F_PLOT_WIDTH_PT / 2,
            bottom_pt + PANEL_F_PLOT_HEIGHT_PT + 0.6,
            f"{grid_cell_name(cell)} (n={cell.n_genes:,})",
            ha="center",
            va="bottom",
            fontsize=CLUSTER_TITLE_FONT_PT,
            fontweight="bold",
        )

    container.text(
        3.0,
        PANEL_F_BOTTOM_DECORATION_PT + (PANEL_F_HEIGHT_PT - PANEL_F_BOTTOM_DECORATION_PT) / 2,
        CURVE_Y_LABEL,
        ha="center",
        va="center",
        rotation=90,
        fontsize=CLUSTER_LABEL_FONT_PT,
    )
    container.text(
        (PANEL_F_LEFT_DECORATION_PT + PANEL_F_WIDTH_PT) / 2,
        1.0,
        CURVE_X_LABEL,
        ha="center",
        va="bottom",
        fontsize=CLUSTER_LABEL_FONT_PT,
    )


def draw_cluster_curves(
    ax: Axes,
    panel: ClusterCurves,
    is_member: np.ndarray,
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
    row: int,
    column: int,
) -> None:
    """Draw one cluster's gene curves and mean over the shared generation grid."""
    ax.plot(
        panel.generations,
        panel.curves[is_member].T,
        color=BACKGROUND_COLOR,
        linewidth=CLUSTER_CURVE_LINE_WIDTH_PT,
        alpha=CLUSTER_CURVE_ALPHA,
        rasterized=True,
        zorder=1,
    )
    ax.plot(
        panel.generations,
        panel.curves[is_member].mean(axis=0),
        color=CLUSTER_MEAN_COLOR,
        linewidth=CLUSTER_MEAN_LINE_WIDTH_PT,
        zorder=3,
    )
    ax.axhline(
        0.0, color=FURNITURE_COLOR, linestyle="--", linewidth=CLUSTER_GUIDE_LINE_WIDTH_PT, zorder=2
    )
    ax.axvline(
        GENERATIONS[1],
        color=FURNITURE_COLOR,
        linestyle="--",
        linewidth=CLUSTER_GUIDE_LINE_WIDTH_PT,
        zorder=2,
    )
    ax.set_xlim(*x_limits)
    ax.set_ylim(*y_limits)
    ax.set_xticks(tick_values(*x_limits, CURVE_X_TICK_STEP))
    ax.set_yticks(tick_values(*y_limits, CURVE_Y_TICK_STEP))
    ax.tick_params(axis="both", labelsize=CLUSTER_TICK_FONT_PT, length=1.2, width=0.3, pad=0.8)
    ax.tick_params(axis="x", labelbottom=row == PANEL_F_GRID_ROWS - 1)
    ax.tick_params(axis="y", labelleft=column == 0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.4)


def wrap_enrichment_terms(terms: tuple[str, ...]) -> list[str]:
    """Wrap every term label to the label column at the row font size."""
    return _wrap_labels(terms, ENRICHMENT_ROW_FONT_PT, ENRICHMENT_LABEL_LINE_PT)


def _wrap_words(text: str, font: FontProperties, engine: TextToPath, line_pt: float) -> str:
    """Greedy word-wrap one label to line_pt."""
    lines: list[str] = []
    current = ""
    for word in text.split():
        candidate = f"{current} {word}".strip()
        width = engine.get_text_width_height_descent(candidate, font, False)[0]
        if current and width > line_pt:
            lines.append(current)
            current = word
        else:
            current = candidate
    lines.append(current)
    return "\n".join(lines)


def _wrap_labels(labels: tuple[str, ...], font_pt: float, line_pt: float) -> list[str]:
    """Wrap labels at font_pt to a measured line_pt budget."""
    font_path = findfont(FontProperties(family=list(FONT_SANS_SERIF)))
    font = FontProperties(fname=font_path, size=font_pt)
    engine = TextToPath()
    return [_wrap_words(label, font, engine, line_pt) for label in labels]


def render_panel_g(container: Axes, panel: EnrichmentPanel) -> None:
    """Draw the merged L2 term x cluster matrix with larger dots and a compact colour bar."""
    container.set_xlim(0, PANEL_G_WIDTH_PT)
    container.set_ylim(0, PANEL_G_HEIGHT_PT)
    ax = container.inset_axes(
        (
            PANEL_G_LEFT_LABEL_PT / PANEL_G_WIDTH_PT,
            PANEL_G_BOTTOM_DECORATION_PT / PANEL_G_HEIGHT_PT,
            PANEL_G_PLOT_WIDTH_PT / PANEL_G_WIDTH_PT,
            PANEL_G_PLOT_HEIGHT_PT / PANEL_G_HEIGHT_PT,
        )
    )
    x_of = {cluster: index for index, cluster in enumerate(panel.clusters)}
    row_of = {key: index for index, key in enumerate(panel.term_keys)}
    x = np.array([x_of[dot.cluster] for dot in panel.dots])
    y = np.array([len(panel.term_keys) - 1 - row_of[dot.key] for dot in panel.dots])
    significance = np.array([dot.significance for dot in panel.dots])
    query_fraction = np.array([dot.query_fraction for dot in panel.dots])
    normalizer = Normalize(vmin=0.0, vmax=panel.color_max)

    for row_index in range(len(panel.term_keys)):
        ax.axhline(row_index, color=ENRICHMENT_ROW_GUIDE_COLOR, linewidth=0.3, zorder=0)
    for divider_x in ENRICHMENT_GROUP_DIVIDER_POSITIONS:
        ax.axvline(
            divider_x,
            color=ENRICHMENT_GROUP_DIVIDER_COLOR,
            linewidth=0.4,
            linestyle="--",
            zorder=1,
        )

    ax.scatter(
        x,
        y,
        s=ENRICHMENT_SIZE_BASE + query_fraction * ENRICHMENT_SIZE_SCALE,
        c=significance,
        cmap=ENRICHMENT_COLOR_MAP,
        norm=normalizer,
        edgecolors=ENRICHMENT_DOT_EDGE_COLOR,
        linewidths=ENRICHMENT_DOT_EDGE_PT,
        zorder=3,
    )
    ax.set_xlim(-0.5, len(panel.clusters) - 0.5)
    ax.set_ylim(-0.5, len(panel.term_keys) - 0.5)
    ax.set_xticks(range(len(panel.clusters)))
    ax.set_xticklabels(list(panel.labels))
    ax.set_yticks(range(len(panel.term_keys)))
    ax.set_yticklabels(list(reversed(wrap_enrichment_terms(panel.terms))))
    ax.set_xlabel(ENRICHMENT_X_LABEL, fontsize=ENRICHMENT_X_LABEL_FONT_PT, labelpad=2.0)
    ax.tick_params(
        axis="x",
        labelsize=ENRICHMENT_TICK_FONT_PT,
        length=2.0,
        width=0.4,
        pad=ENRICHMENT_X_TICK_PAD_PT,
    )
    ax.tick_params(axis="y", labelsize=ENRICHMENT_ROW_FONT_PT, length=1.5, width=0.4, pad=1.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.5)

    container.text(
        0,
        PANEL_G_HEIGHT_PT - 1,
        ENRICHMENT_TITLE,
        ha="left",
        va="top",
        fontsize=ENRICHMENT_TITLE_FONT_PT,
    )
    add_enrichment_size_legend(container)
    add_enrichment_colorbar(container, normalizer, panel.color_max)


def add_enrichment_size_legend(container: Axes) -> None:
    """Draw the query-fraction dot-size key above the colour bar."""
    height = PANEL_G_SIZE_LEGEND_HEIGHT_PT
    legend_ax = container.inset_axes(
        (
            PANEL_G_LEGEND_LEFT_PT / PANEL_G_WIDTH_PT,
            (PANEL_G_SIZE_LEGEND_TOP_PT - height) / PANEL_G_HEIGHT_PT,
            PANEL_G_LEGEND_WIDTH_PT / PANEL_G_WIDTH_PT,
            height / PANEL_G_HEIGHT_PT,
        )
    )
    legend_ax.set_xlim(0, PANEL_G_LEGEND_WIDTH_PT)
    legend_ax.set_ylim(0, height)
    legend_ax.set_axis_off()
    legend_ax.text(
        0,
        height - 1,
        ENRICHMENT_SIZE_LEGEND_TITLE,
        ha="left",
        va="top",
        fontsize=ENRICHMENT_SIZE_LEGEND_TITLE_FONT_PT,
        linespacing=1.05,
    )
    for index, value in enumerate(ENRICHMENT_SIZE_LEGEND_VALUES):
        y = height - 13.0 - index * 9.0
        legend_ax.scatter(
            [4.0],
            [y],
            s=ENRICHMENT_SIZE_BASE + value * ENRICHMENT_SIZE_SCALE,
            color=GRID_LABEL_COLOR,
            linewidths=0,
        )
        legend_ax.text(
            9.0,
            y,
            f"{value:g}",
            ha="left",
            va="center",
            fontsize=ENRICHMENT_SIZE_LEGEND_FONT_PT,
        )


def add_enrichment_colorbar(container: Axes, normalizer: Normalize, color_max: float) -> None:
    """Draw a compact -log10(FDR) colour bar below the size key."""
    cax = container.inset_axes(
        (
            PANEL_G_LEGEND_LEFT_PT / PANEL_G_WIDTH_PT,
            (PANEL_G_COLORBAR_TOP_PT - PANEL_G_COLORBAR_HEIGHT_PT) / PANEL_G_HEIGHT_PT,
            PANEL_G_COLORBAR_WIDTH_PT / PANEL_G_WIDTH_PT,
            PANEL_G_COLORBAR_HEIGHT_PT / PANEL_G_HEIGHT_PT,
        )
    )
    ColorbarBase(
        cax, cmap=ENRICHMENT_COLOR_MAP, norm=normalizer, orientation="vertical", extend="neither"
    )
    ticks = significance_ticks(color_max)
    cax.set_yticks(ticks)
    cax.set_yticklabels([f"{tick:g}" for tick in ticks])
    cax.tick_params(labelsize=ENRICHMENT_CBAR_FONT_PT, length=1.0, width=0.3, pad=1.0)
    cax.yaxis.set_label_position("right")
    cax.set_ylabel(
        ENRICHMENT_CBAR_LABEL,
        fontsize=ENRICHMENT_CBAR_LABEL_FONT_PT,
        rotation=270,
        labelpad=5,
    )


def significance_ticks(color_max: float) -> np.ndarray:
    """Tick the colour scale at 10, 5 or 1 unit intervals, depending on its ceiling."""
    if color_max >= ENRICHMENT_CBAR_LARGE_CUT:
        step = ENRICHMENT_CBAR_STEP_LARGE
    elif color_max >= ENRICHMENT_CBAR_SMALL_CUT:
        step = ENRICHMENT_CBAR_STEP_SMALL
    else:
        step = 1.0
    return tick_values(0.0, color_max, step)


# =============================================================================
# 6. ASSEMBLY
# =============================================================================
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
def read_tsv_columns(path: Path, required: tuple[str, ...]) -> pd.DataFrame:
    """Read only the required TSV columns and fail once if any is missing."""
    table = pd.read_csv(path, sep="\t", usecols=lambda column: column in required)
    missing_columns = set(required) - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table


def run(config: Figure3Config) -> tuple[float, float]:
    """Build Figure 3 end to end and return the page's (width, height) in points."""
    config.validate()
    figures.apply_final_figure_style()

    representatives = read_tsv_columns(config.representatives, REPRESENTATIVE_COLUMNS)
    fitting = read_tsv_columns(config.fitting_results, FITTING_RESULT_COLUMNS)
    grid_clusters = read_tsv_columns(config.grid_clusters, GRID_CLUSTER_COLUMNS)
    merged_enrichment = read_tsv_columns(config.merged_enrichment, ENRICHMENT_COLUMNS)
    cloud = build_term_cloud(representatives)
    terms = build_coherent_terms(representatives, fitting)
    examples = build_example_groups(representatives, fitting, EXAMPLE_GROUPS_PER_ROW)
    genes = build_gene_cloud(grid_clusters)
    cells = build_grid_cells(genes)
    curves = build_cluster_curves(grid_clusters)
    enrichment = build_enrichment_panel(merged_enrichment, cells, CURATED_L2_TERMS)
    logger.info(
        f"Panel B: {len(cloud.z):,} terms ({int(cloud.coherent.sum()):,} L1 coherent); "
        f"panel C: {len(terms):,} L2 coherent terms"
    )
    logger.info("Panel D: " + "; ".join(f"{group.label} (z={group.z:.2f})" for group in examples))
    logger.info(
        f"Panel E: {len(genes.dr):,} genes over {len(cells)} grid cells; "
        f"panel F: {len(cells)} cell curve panels; "
        f"panel G: {len(enrichment.term_keys)} curated L2 terms, {len(enrichment.dots)} dots"
    )

    mp, schematic_ax = draw_figure(cloud, terms, examples, genes, cells, curves, enrichment)
    assert mp.fig is not None
    # cnsplots sets savefig.bbox to "tight", which would crop the page to the
    # drawn artists and shift panel A's box away from the overlay below; keep
    # the designed canvas. The save draws the figure, which is also what
    # settles multipanel's measured layout before the box is read back.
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
    parser = argparse.ArgumentParser(description="Build the composite Figure 3")
    parser.add_argument(
        "--representatives",
        type=Path,
        required=True,
        help="De-duplicated representative terms TSV",
    )
    parser.add_argument(
        "--fitting-results",
        type=Path,
        required=True,
        help="Release per-gene fitting results (Name + DR + DL)",
    )
    parser.add_argument(
        "--grid-clusters",
        type=Path,
        required=True,
        help="grid9 final_clusters.tsv (A + DR + DL + cluster)",
    )
    parser.add_argument(
        "--merged-enrichment",
        type=Path,
        required=True,
        help="Merged all-source deduplicated enrichment TSV (L2 representatives)",
    )
    parser.add_argument("--schematic", type=Path, required=True, help="Panel A schematic PDF")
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
    config = Figure3Config(
        representatives=args.representatives,
        fitting_results=args.fitting_results,
        grid_clusters=args.grid_clusters,
        merged_enrichment=args.merged_enrichment,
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
