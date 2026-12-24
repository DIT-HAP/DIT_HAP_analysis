#!/usr/bin/env python3

"""
Figure 5 — Intra-gene DR profiles
=================================

The final figure's first panel: one gene's insertion-level fitness profile
along its protein, with the gene's protein domains drawn over the points like a
CDS/intron track.

Panel A pins the worked gene to eso1 (SPBC16A3.11): every in-gene insertions's
DR is scattered at the residue it affects, split by insertion direction. Above
the points, across the panel's top band, a gene-model-style bar carries eso1's
Pfam domains as boxes on a baseline, so a domain and the insertions that fall
in it read on one shared amino-acid axis.

The insertion table is the 4a_domain_differences stage's prepared per-insertion
frame (same columns that stage segments on: the in-gene CDS position and the
release's DR). The domain table is PomBase's protein-feature annotation,
filtered to Pfam; the protein length comes from PomBase's peptide stats, so the
x axis always spans the full protein even where no insertion exists.

Input
-----
- results/4a_domain_differences/HD_DIT_HAP/_work/insertions.parquet
  Columns: Systematic ID, Insertion_direction, Residue_affected, DR.
- resources/external/pombase/{version}/Protein_features/protein_families_and_domains.tsv
  Columns: systematic_id, database, domain_id, seq_start, seq_end.
- resources/external/pombase/{version}/Protein_features/peptide_stats.tsv
  Columns: Systematic_ID, Residues.

Output
------
- results/7a_figures/figure5.pdf                 content mounted on an A4 page
- results/7a_figures/figure5.review.png          360 dpi review raster
- results/7a_figures/_work/figure5_canvas.pdf    canvas before the A4 mount (debug)

Usage
-----
    python workflow/scripts/figures/figure5.py \\
        --insertions results/4a_domain_differences/HD_DIT_HAP/_work/insertions.parquet \\
        --protein-domains <pombase>/Protein_features/protein_families_and_domains.tsv \\
        --peptide-stats <pombase>/Protein_features/peptide_stats.tsv \\
        --output-pdf results/7a_figures/figure5.pdf \\
        --output-review results/7a_figures/figure5.review.png \\
        --canvas results/7a_figures/_work/figure5_canvas.pdf

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-11-30
Version:  1.0.0
"""

# =============================================================================
# 1. IMPORTS (Standard Library -> Third-Party)
# =============================================================================
import argparse
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
import subprocess
import sys

import matplotlib as mpl

mpl.use("Agg")  # headless: set the backend before cnsplots imports pyplot
import cnsplots as cns
from loguru import logger
from matplotlib.axes import Axes
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from pypdf import PdfReader, PdfWriter, Transformation

# Shared DR/DL axis ranges live beside this script; direct execution puts this
# directory on sys.path, the tests' package import does not.
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str(SCRIPT_DIR))
from figure_limits import DR_AXIS_LIMITS

# =============================================================================
# 2. CONSTANTS (house style, gene vocabulary, layout, draw vocabulary)
# =============================================================================
# --- House style (self-contained copy; see docs/figures.md) -----------------
HOUSE_PALETTE = "Cell"
FONT_SANS_SERIF = (
    "Arial",
    "Helvetica",
    "Nimbus Sans",
    "Liberation Sans",
    "DejaVu Sans",
)
HOUSE_FIGURE_DPI = 360

# --- Canvas and panel geometry, in points -----------------------------------
# Same A4 mount as the other final figures: the content canvas is A4 wide minus
# 40 pt either side, mounted 40 pt in from the page's top-left corner.
MM_PER_INCH = 25.4
A4_WIDTH_PT = 210.0 / MM_PER_INCH * 72.0  # 595.28
A4_HEIGHT_PT = 297.0 / MM_PER_INCH * 72.0  # 841.89
PAGE_MARGIN_PT = 40.0
CANVAS_WIDTH_PT = A4_WIDTH_PT - 2 * PAGE_MARGIN_PT  # 515.28

PANEL_LETTER = "A"
PANEL_WIDTH_PT = 120.0
PANEL_HEIGHT_PT = 80.0
BELOW_DECORATION_PT = 22.0  # x tick labels + xlabel

# --- Worked gene ------------------------------------------------------------
GENE_ID = "SPBC16A3.11"
GENE_NAME = "eso1"


class InsertionCol(StrEnum):
    """Insertion-table columns this panel reads."""

    GENE_ID = "Systematic ID"
    DIRECTION = "Insertion_direction"
    RESIDUE = "Residue_affected"
    DR = "DR"


class DomainCol(StrEnum):
    """PomBase protein-feature columns this panel reads."""

    GENE_ID = "systematic_id"
    DATABASE = "database"
    DOMAIN_ID = "domain_id"
    START = "seq_start"
    END = "seq_end"


class PeptideCol(StrEnum):
    """Peptide-stats columns this panel reads."""

    GENE_ID = "Systematic_ID"
    RESIDUES = "Residues"


INSERTION_COLUMNS = tuple(InsertionCol)
DOMAIN_COLUMNS = tuple(DomainCol)
PEPTIDE_COLUMNS = tuple(PeptideCol)

DIRECTIONS = ("Forward", "Reverse")
DIRECTION_LABELS = {"Forward": "Sense", "Reverse": "Antisense"}
DIRECTION_COLORS = dict(
    zip(DIRECTIONS, cns.get_hexcolors_from_apalette([1, 2], HOUSE_PALETTE), strict=True)
)
# Both directions of one TTAA site share a residue; a few aa of dodge keep the
# two markers legible without misplacing either by more than a marker width.
DIRECTION_DODGE_AA = {"Forward": -3.0, "Reverse": 3.0}

DOMAIN_DATABASE = "PFAM"
DOMAIN_LABEL_COLUMN = "label"
# Short display names sized to the 150 pt panel; the Pfam family names are
# DNA-polymerase eta (IMS), HhH, ubiquitin-binding zinc finger, ESCO zinc
# finger and ESCO1/2 acetyltransferase.
DOMAIN_LABELS = {
    "PF00817": "Pol η",
    "PF21704": "HhH",
    "PF18439": "UBZ",
    "PF13878": "zf-C2H2",
    "PF13880": "AcTase",
}

# --- Draw vocabulary --------------------------------------------------------
POINT_SIZE = 16.0
POINT_ALPHA = 0.60  # low enough that overlapping directions show through each other
GENE_TITLE_FONT_PT = 7.0
TITLE_PAD_PT = 14.0  # title baseline sits above the one-row legend over the axes
LEGEND_FONT_PT = 6.5
DOMAIN_LABEL_FONT_PT = 4.2

# The figure-wide DR window (figure_limits.py); the domain labels ride the axis
# top, and the data sit well inside the floor.
Y_LIMITS = DR_AXIS_LIMITS
Y_TICKS = (-1.50, -1.00, -0.50, 0.00)
X_TICK_STEP = 200
X_LABEL = "Amino acid position"
Y_LABEL = "DR"

# Domain track: a baseline with boxes, the same vocabulary as the cdc7 gene
# model in Figure 1 panel F, drawn in the band above the data so the track
# reads as the top row of the panel.
DOMAIN_TRACK_Y = 0.15
DOMAIN_BOX_HEIGHT = 0.06
DOMAIN_LABEL_GAP = 0.01
DOMAIN_BASELINE_COLOR = cns.GRAY
DOMAIN_BASELINE_LINE_PT = 0.8
DOMAIN_COLOR = cns.get_hexcolors_from_apalette([3], HOUSE_PALETTE)[0]
DOMAIN_LABEL_COLOR = "black"


# =============================================================================
# 3. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class Figure5Config:
    """Resolved input/output paths for Figure 5."""

    insertions: Path
    protein_domains: Path
    peptide_stats: Path
    output_pdf: Path
    output_review: Path
    canvas_pdf: Path

    def validate(self) -> None:
        """Raise if a required input is missing, then create the output dirs."""
        for input_path in [self.insertions, self.protein_domains, self.peptide_stats]:
            if not input_path.exists():
                raise ValueError(f"Required input not found: {input_path}")
        for output in [self.output_pdf, self.output_review, self.canvas_pdf]:
            output.parent.mkdir(parents=True, exist_ok=True)


@dataclass(kw_only=True, frozen=True)
class Eso1Profile:
    """Panel A's resolved data: one gene's insertions, domains and protein length."""

    insertions: pd.DataFrame
    domains: pd.DataFrame
    protein_length: int


# =============================================================================
# 4. FUNCTIONAL CORE (pure; schemas are validated at the I/O boundary)
# =============================================================================
def build_insertions(table: pd.DataFrame) -> pd.DataFrame:
    """Return one gene's in-gene insertions as residue, direction and DR."""
    rows = table.loc[table[InsertionCol.GENE_ID] == GENE_ID]
    if rows.empty:
        raise ValueError(f"insertion table has no rows for {GENE_ID}")
    unknown = set(rows[InsertionCol.DIRECTION]) - set(DIRECTIONS)
    if unknown:
        raise ValueError(f"{GENE_ID} carries unknown insertion directions: {sorted(unknown)}")
    return rows[[InsertionCol.RESIDUE, InsertionCol.DIRECTION, InsertionCol.DR]].reset_index(
        drop=True
    )


def build_domains(table: pd.DataFrame) -> pd.DataFrame:
    """Return one gene's Pfam domains as residue intervals with display labels."""
    rows = table.loc[
        (table[DomainCol.GENE_ID] == GENE_ID) & (table[DomainCol.DATABASE] == DOMAIN_DATABASE)
    ]
    if rows.empty:
        raise ValueError(f"domain table has no {DOMAIN_DATABASE} rows for {GENE_ID}")
    unknown = set(rows[DomainCol.DOMAIN_ID]) - set(DOMAIN_LABELS)
    if unknown:
        raise ValueError(f"{GENE_ID} carries unlabelled Pfam domains: {sorted(unknown)}")
    return (
        rows[[DomainCol.DOMAIN_ID, DomainCol.START, DomainCol.END]]
        .assign(label=rows[DomainCol.DOMAIN_ID].map(DOMAIN_LABELS))
        .reset_index(drop=True)
    )


def build_profile(
    insertions: pd.DataFrame,
    domains: pd.DataFrame,
    peptide_stats: pd.DataFrame,
) -> Eso1Profile:
    """Assemble panel A's data from the validated tables."""
    lengths = peptide_stats.loc[peptide_stats[PeptideCol.GENE_ID] == GENE_ID, PeptideCol.RESIDUES]
    if len(lengths) != 1:
        raise ValueError(f"peptide stats must hold exactly one {GENE_ID} row")
    return Eso1Profile(
        insertions=build_insertions(insertions),
        domains=build_domains(domains),
        protein_length=int(lengths.iloc[0]),
    )


# =============================================================================
# 5. RENDERING
# =============================================================================
def apply_house_style() -> None:
    """Configure cnsplots with the project house style (Cell palette, Arial first)."""
    cns.settings.font_sans_serif = FONT_SANS_SERIF
    cns.settings.panel_label_fontname = None
    cns.settings.pdf_fonttype = 42  # TrueType embedding, editable in Illustrator
    cns.settings.svg_fonttype = "none"
    cns.settings.figure_dpi = HOUSE_FIGURE_DPI
    cns.settings.savefig_dpi = HOUSE_FIGURE_DPI
    cns.settings.savefig_transparent = False
    cns.settings.palette_qual = HOUSE_PALETTE
    cns.settings.palette_seq = "viridis"
    cns.setup_matplotlib(color_cycle=HOUSE_PALETTE, color_map="viridis")


def draw_figure(profile: Eso1Profile) -> cns.multipanel:
    """Draw panel A on the A4-content canvas.

    Returns the multipanel itself, not just its figure: cnsplots keeps the
    measured-layout draw callback as a weak reference, so the caller must hold
    the object until the file is written or the panel stays unmeasured.
    """
    mp = cns.multipanel(max_width=CANVAS_WIDTH_PT, unit="pt")
    ax = mp.panel(
        PANEL_LETTER,
        width=PANEL_WIDTH_PT,
        height=PANEL_HEIGHT_PT,
        margin_right=0,
        margin_bottom=BELOW_DECORATION_PT,
    )
    render_panel(ax, profile)
    return mp


def render_panel(ax: Axes, profile: Eso1Profile) -> None:
    """Scatter the insertions by direction and draw the domain track above them."""
    for direction in DIRECTIONS:
        rows = profile.insertions.loc[profile.insertions[InsertionCol.DIRECTION] == direction]
        ax.scatter(
            rows[InsertionCol.RESIDUE] + DIRECTION_DODGE_AA[direction],
            rows[InsertionCol.DR],
            s=POINT_SIZE,
            marker="o",
            color=DIRECTION_COLORS[direction],
            alpha=POINT_ALPHA,
            linewidths=0,
            zorder=3,
        )
    draw_domain_track(ax, profile.domains, profile.protein_length)

    ax.set_xlim(1, profile.protein_length)
    ax.set_ylim(*Y_LIMITS)
    ax.set_xticks(
        np.concatenate(([1], np.arange(X_TICK_STEP, profile.protein_length, X_TICK_STEP)))
    )
    ax.set_yticks(Y_TICKS)
    ax.set_xlabel(X_LABEL)
    ax.set_ylabel(Y_LABEL)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_title(
        GENE_NAME,
        fontsize=GENE_TITLE_FONT_PT,
        fontstyle="italic",
        fontweight="bold",
        pad=TITLE_PAD_PT,  # clears the legend row, which sits just above the axes
    )
    add_direction_legend(ax)


def draw_domain_track(ax: Axes, domains: pd.DataFrame, protein_length: int) -> None:
    """Draw the domain bar: boxes on a baseline, like a gene model."""
    ax.hlines(
        DOMAIN_TRACK_Y,
        1,
        protein_length,
        color=DOMAIN_BASELINE_COLOR,
        linewidth=DOMAIN_BASELINE_LINE_PT,
        zorder=1,
    )
    ax.barh(
        DOMAIN_TRACK_Y,
        domains[DomainCol.END] - domains[DomainCol.START] + 1,
        left=domains[DomainCol.START],
        height=DOMAIN_BOX_HEIGHT,
        color=DOMAIN_COLOR,
        edgecolor="none",
        zorder=2,
    )
    for start, end, label in zip(
        domains[DomainCol.START], domains[DomainCol.END], domains[DOMAIN_LABEL_COLUMN], strict=True
    ):
        ax.text(
            (start + end) / 2,
            DOMAIN_TRACK_Y + DOMAIN_BOX_HEIGHT / 2 + DOMAIN_LABEL_GAP,
            label,
            ha="center",
            va="bottom",
            fontsize=DOMAIN_LABEL_FONT_PT,
            color=DOMAIN_LABEL_COLOR,
            clip_on=True,
            zorder=4,
        )


def add_direction_legend(ax: Axes) -> None:
    """Draw the Sense / Antisense key as one row above the axes, under the title."""
    handles = [
        Line2D(
            [],
            [],
            linestyle="none",
            marker="o",
            markersize=float(np.sqrt(POINT_SIZE)),
            markerfacecolor=DIRECTION_COLORS[direction],
            markeredgecolor="none",
            alpha=POINT_ALPHA,
        )
        for direction in DIRECTIONS
    ]
    ax.legend(
        handles,
        [DIRECTION_LABELS[direction] for direction in DIRECTIONS],
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=len(DIRECTIONS),
        frameon=False,
        borderaxespad=0.25,
        borderpad=0.25,
        handlelength=0.8,
        handletextpad=0.3,
        columnspacing=1.0,
        labelspacing=0.25,
        fontsize=LEGEND_FONT_PT,
        markerscale=1.0,  # cnsplots shrinks legend keys to 0.5; keep them at the plotted size
    )


# =============================================================================
# 6. ASSEMBLY
# =============================================================================
def mount_on_a4(canvas_pdf: Path, output_pdf: Path) -> None:
    """Inset the content canvas from the A4 page's top-left corner; the rest stays blank."""
    canvas_page = PdfReader(str(canvas_pdf)).pages[0]
    content_height_pt = float(canvas_page.mediabox.height)
    bottom_pt = A4_HEIGHT_PT - PAGE_MARGIN_PT - content_height_pt
    writer = PdfWriter()
    page = writer.add_blank_page(width=A4_WIDTH_PT, height=A4_HEIGHT_PT)
    page.merge_transformed_page(canvas_page, Transformation().translate(PAGE_MARGIN_PT, bottom_pt))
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
def read_parquet_columns(path: Path, required: tuple[str, ...]) -> pd.DataFrame:
    """Read only the required parquet columns."""
    return pd.read_parquet(path, columns=list(required))


def read_tsv_columns(path: Path, required: tuple[str, ...]) -> pd.DataFrame:
    """Read only the required TSV columns and fail once if any is missing."""
    table = pd.read_csv(path, sep="\t", usecols=lambda column: column in required)
    missing_columns = set(required) - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table


def run(config: Figure5Config) -> tuple[float, float]:
    """Build Figure 5 end to end and return the page's (width, height) in points."""
    config.validate()
    apply_house_style()

    profile = build_profile(
        read_parquet_columns(config.insertions, INSERTION_COLUMNS),
        read_tsv_columns(config.protein_domains, DOMAIN_COLUMNS),
        read_tsv_columns(config.peptide_stats, PEPTIDE_COLUMNS),
    )
    logger.info(
        f"{GENE_NAME}: {len(profile.insertions)} insertions, "
        f"{len(profile.domains)} Pfam domains, {profile.protein_length} aa"
    )

    mp = draw_figure(profile)
    assert mp.fig is not None
    # cnsplots sets savefig.bbox to "tight"; pass bbox_inches=None so the page
    # keeps the multipanel canvas instead of cropping to the drawn artists.
    cns.savefig(config.canvas_pdf, fig=mp.fig, bbox_inches=None)
    mount_on_a4(config.canvas_pdf, config.output_pdf)
    rasterize_review(config.output_pdf, config.output_review)

    logger.success(
        f"Wrote {config.output_pdf} (A4 {A4_WIDTH_PT:.2f} x {A4_HEIGHT_PT:.2f} pt) "
        f"and {config.output_review}"
    )
    return A4_WIDTH_PT, A4_HEIGHT_PT


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Build Figure 5")
    parser.add_argument(
        "--insertions",
        type=Path,
        required=True,
        help="4a_domain_differences prepared per-insertion parquet",
    )
    parser.add_argument(
        "--protein-domains",
        type=Path,
        required=True,
        help="PomBase protein families and domains TSV",
    )
    parser.add_argument(
        "--peptide-stats",
        type=Path,
        required=True,
        help="PomBase peptide stats TSV (protein lengths)",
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
    config = Figure5Config(
        insertions=args.insertions,
        protein_domains=args.protein_domains,
        peptide_stats=args.peptide_stats,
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
