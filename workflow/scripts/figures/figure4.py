#!/usr/bin/env python3

"""
Figure 4 — Curated modules in the DR-DL fitness space
=====================================================

Three panels, one per module, each scattering a module's genes over the
genome-wide cloud of fitted genes: kinetochore (inner and outer subcomplexes),
vesicle trafficking (SNARE, exocyst, TRAPP) and mitochondrion (Fe-S assembly,
protein import, mitochondrial translation, oxidative phosphorylation).

The gene sets are the thesis-era curated lists from
``DIT_HAP_pipeline/workflow/notebooks/complex_analysis.ipynb`` (the three
``plot_complexes`` calls), ported verbatim into this file. They are curated
judgement, not derivable from an annotation table, so the figure keeps them
legible and editable here rather than behind a config knob. A listed gene is
matched by symbol or systematic ID against the release's fitted-gene table;
a gene the release did not fit is logged and simply absent from the panel (the
legend's n reports the genes actually drawn, and the full lists stay in the log).

The input is the release's per-gene fitting table — the same table Figure 3
panel C uses — so every panel shows raw DR and DL as the upstream pipeline
publishes them. The three panels share one pair of axis limits: a module whose
genes sit in a tight corner and one that sprawls must be compared on the same
space, or the panels would hide exactly the difference they exist to show.

Each panel is a 120 x 120 pt square with its legend above the axes. Legends
are padded to the longest module's entry count, because cnsplots aligns panel
tops by their measured top decoration: equal-height legends keep the three
axes — and their shared scale — on one line. The canvas is mounted on an A4
manuscript page like the other final figures, with the rest of the page blank.

Input
-----
- <HD_DIT_HAP release>/gene_level/fitting_results.tsv
  Columns: Name, Systematic ID, DR, DL (one row per fitted gene).

Output
------
- results/7a_figures/figure4.pdf                 content mounted on an A4 page
- results/7a_figures/figure4.review.png          360 dpi review raster
- results/7a_figures/_work/figure4_canvas.pdf    canvas before the A4 mount (debug)

Usage
-----
    python workflow/scripts/figures/figure4.py \\
        --fitting-results <HD_DIT_HAP release>/gene_level/fitting_results.tsv \\
        --output-pdf results/7a_figures/figure4.pdf \\
        --output-review results/7a_figures/figure4.review.png \\
        --canvas results/7a_figures/_work/figure4_canvas.pdf

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-11-30
Version:  1.0.0
"""

# =============================================================================
# 1. IMPORTS (Standard Library -> Third-Party)
# =============================================================================
import argparse
from dataclasses import dataclass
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

# =============================================================================
# 2. CONSTANTS (house style, curated modules, layout, draw vocabulary)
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

# Three 120 pt panels plus multipanel's measured left reserves (letter +
# y-axis decoration, ~26 pt each) come to ~438 pt of the 515.28 pt canvas.
PANEL_LETTERS = ("A", "B", "C")
PANEL_SIZE_PT = 120.0
BELOW_DECORATION_PT = 26.0  # x tick labels + xlabel

# --- Data vocabulary --------------------------------------------------------
GENE_NAME_COLUMN = "Name"
GENE_ID_COLUMN = "Systematic ID"
DR_COLUMN = "DR"
DL_COLUMN = "DL"
FITTING_RESULT_COLUMNS = (GENE_NAME_COLUMN, GENE_ID_COLUMN, DR_COLUMN, DL_COLUMN)
X_LABEL = "DR"
Y_LABEL = "DL"

# --- Draw vocabulary --------------------------------------------------------
POINT_SIZE = 7.0  # cnsplots scatterplot default, shared by the cloud and the subgroups
BACKGROUND_POINT_ALPHA = 0.45
SUBGROUP_POINT_ALPHA = 0.90
X_PADDING = 0.03
DR_TICK_STEP = 0.5
DL_TICK_STEP = 2.0
LEGEND_HANDLE_LENGTH = 0.8
LEGEND_HANDLE_TEXT_PAD = 0.3
LEGEND_LABEL_SPACING = 0.25
LEGEND_FONT_PT = 6.5  # one-line entries are 0.5 pt under the house 7 pt to fit 120 pt
LEGEND_TITLE_FONT_PT = 8.0  # the module title keeps the house legend-title size
LEGEND_LEFT_SHIFT = -0.12  # axes fraction: let the legend start left of the y axis
LEGEND_TOP_SHIFT = 0.05  # axes fraction: clear the top y tick label below the legend


# --- Curated modules (ported from the thesis-era complex_analysis.ipynb) -----
@dataclass(kw_only=True, frozen=True)
class SubgroupSpec:
    """One coloured subcomplex inside a module."""

    label: str
    genes: tuple[str, ...]


@dataclass(kw_only=True, frozen=True)
class ModuleSpec:
    """One panel: a titled module made of coloured subgroups."""

    title: str
    subgroups: tuple[SubgroupSpec, ...]


MODULES = (
    ModuleSpec(
        title="Kinetochore",
        subgroups=(
            SubgroupSpec(label="CENP-A", genes=("cnp1",)),
            SubgroupSpec(
                label="mis6-sim4 (inner)",
                genes=(
                    "cnl2",
                    "fta1",
                    "fta2",
                    "fta3",
                    "fta4",
                    "fta6",
                    "fta7",
                    "mal2",
                    "mis15",
                    "mis17",
                    "mis6",
                    "sim4",
                ),
            ),
            SubgroupSpec(
                label="CENP-T-W-S-X (inner)",
                genes=("cnp20", "wip1", "mhf1", "mhf2"),
            ),
            SubgroupSpec(
                label="KMN (outer)",
                genes=(
                    "spc7",
                    "sos7",
                    "mis12",
                    "mis13",
                    "mis14",
                    "nnf1",
                    "ndc80",
                    "spc25",
                    "spc24",
                    "nuf2",
                ),
            ),
            SubgroupSpec(
                label="DASH (outer)",
                genes=(
                    "ask1",
                    "dad1",
                    "dad2",
                    "dad3",
                    "dad4",
                    "dad5",
                    "dam1",
                    "duo1",
                    "spc19",
                    "spc34",
                ),
            ),
        ),
    ),
    ModuleSpec(
        title="Vesicle trafficking",
        subgroups=(
            SubgroupSpec(
                label="SNARE",
                genes=(
                    "bet1",
                    "bos1",
                    "fsv1",
                    "gos1",
                    "pep12",
                    "psy1",
                    "sec20",
                    "sec22",
                    "sec9",
                    "sed5",
                    "sft1",
                    "syb1",
                    "tlg1",
                    "tlg2",
                    "ufe1",
                    "use1",
                    "vsl1",
                    "vti1",
                    "ykt6",
                ),
            ),
            SubgroupSpec(
                label="exocyst",
                genes=("exo70", "exo8", "sec3", "sec5", "sec6", "sec8", "sec10", "sec15"),
            ),
            SubgroupSpec(
                label="TRAPP",
                genes=(
                    "bet3",
                    "bet5",
                    "trs23",
                    "trs31",
                    "trs33",
                    "trs65",
                    "trs120",
                    "trs130",
                    "trs8501",
                    "trs8502",
                    "tca17",
                ),
            ),
        ),
    ),
    ModuleSpec(
        title="Mitochondrion",
        subgroups=(
            SubgroupSpec(
                label="Fe-S assembly (cytosolic/nuclear)",
                genes=("tah18", "dre2", "SPAC806.02c", "nar1", "mms19", "rli1"),
            ),
            SubgroupSpec(
                label="PAM-TIM23-TOM import",
                genes=(
                    "mcp60",
                    "mge1",
                    "mgr2",
                    "mom14",
                    "pam16",
                    "pam17",
                    "pam18",
                    "ssc1",
                    "tim17",
                    "tim21",
                    "tim23",
                    "tim44",
                    "tim50",
                    "tom20",
                    "tom22",
                    "tom5",
                    "tom6",
                    "tom7",
                    "xdj1",
                    "zim17",
                ),
            ),
            SubgroupSpec(
                label="mitochondrial translation",
                genes=(
                    "cbp7",
                    "cox1101",
                    "cox1102",
                    "msr1",
                    "SPAC29E6.06c",
                    "grs1",
                    "hrs1",
                    "tac1",
                    "gfm1",
                    "ppr10",
                    "gta1",
                    "gta2",
                    "gta3",
                    "mse1",
                    "ism1",
                    "SPAC4G8.09",
                    "msk1",
                    "mdm38",
                    "msm1",
                    "fmt1",
                    "mtq1",
                    "pth4",
                    "pth1",
                    "pth3",
                    "msf1",
                    "ppr4",
                    "SPBC24C6.03",
                    "mrpl1",
                    "mrp11",
                    "mrpl19",
                    "mrpl12",
                    "mrpl23",
                    "mrpl38",
                    "mrpl10",
                    "mrpl16",
                    "mrpl8",
                    "img1",
                    "rml2",
                    "aco2",
                    "mrpl22",
                    "mrp20",
                    "mrpl40",
                    "mrp7",
                    "mrpl24",
                    "mrpl4",
                    "mrpl9",
                    "mrpl33",
                    "tam9",
                    "mrpl32",
                    "mrpl39",
                    "mrx14",
                    "new15",
                    "rtc6",
                    "mrpl35",
                    "yml6",
                    "mrpl28",
                    "mrpl27",
                    "mrpl51",
                    "mrpl3",
                    "mrpl17",
                    "img2",
                    "mrpl7",
                    "mrpl50",
                    "mug178",
                    "mrp51",
                    "mrpl44",
                    "mrpl37",
                    "mrpl15",
                    "mrpl20",
                    "mrpl25",
                    "mrpl6",
                    "mrpl31",
                    "mhr1",
                    "SPCC777.17c",
                    "mrp49",
                    "rsm10",
                    "mrps18",
                    "mrps12",
                    "sws2",
                    "mrp2",
                    "mrps28",
                    "mrps16",
                    "mrps17",
                    "rsm18",
                    "rsm19",
                    "mrp4",
                    "mrp21",
                    "rsm25",
                    "mrps26",
                    "rsm23",
                    "var1",
                    "rsm27",
                    "rsm24",
                    "mrp10",
                    "cox24",
                    "nam9",
                    "fyv4",
                    "SPBC3H7.04",
                    "SPBC16A3.14",
                    "bot1",
                    "snr1",
                    "mrp5",
                    "mrp17",
                    "rsm7",
                    "mrps8",
                    "mrps9",
                    "rrf1",
                    "gfm2",
                    "dia4",
                    "SPAC24C9.09",
                    "mrh5",
                    "tsf1",
                    "tuf1",
                    "guf1",
                    "mti2",
                    "mti3",
                    "mrf1",
                    "cbp8",
                    "mtf2",
                    "sls1",
                    "mpa1",
                    "SPCC576.06c",
                    "vrs2",
                ),
            ),
            SubgroupSpec(
                label="oxidative phosphorylation",
                genes=(
                    "cob1",
                    "cyc1",
                    "cox12",
                    "cox1",
                    "cox2",
                    "cox3",
                    "cox4",
                    "cox5",
                    "cox6",
                    "cox13",
                    "cox7",
                    "cox9",
                    "cox8",
                    "cyt1",
                    "nde1",
                    "atp1",
                    "atp2",
                    "atp16",
                    "atp15",
                    "tim11",
                    "atp17",
                    "atp20",
                    "atp14",
                    "atp18",
                    "atp19",
                    "atp3",
                    "atp6",
                    "atp8",
                    "atp9",
                    "atp7",
                    "atp5",
                    "atp4",
                    "ndi1",
                    "inh1",
                    "sdh3",
                    "sdh2",
                    "sdh1",
                    "qcr2",
                    "rip1",
                    "qcr7",
                    "qcr8",
                    "qcr6",
                    "qcr9",
                    "qcr10",
                ),
            ),
        ),
    ),
)

# The longest module has five subgroups; padding every legend to five rows
# gives all three panels the same measured top decoration, so multipanel's
# top alignment leaves the axes (and the shared scale) on one line.
MAX_LEGEND_ENTRIES = max(len(module.subgroups) for module in MODULES)


# =============================================================================
# 3. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class Figure4Config:
    """Resolved input/output paths for Figure 4."""

    fitting_results: Path
    output_pdf: Path
    output_review: Path
    canvas_pdf: Path

    def validate(self) -> None:
        """Raise if the required input is missing, then create the output dirs."""
        if not self.fitting_results.exists():
            raise ValueError(f"Required input not found: {self.fitting_results}")
        for output in [self.output_pdf, self.output_review, self.canvas_pdf]:
            output.parent.mkdir(parents=True, exist_ok=True)


@dataclass(kw_only=True, frozen=True)
class GeneCloud:
    """Every fitted gene's raw DR and DL."""

    dr: np.ndarray
    dl: np.ndarray


@dataclass(kw_only=True, frozen=True)
class SubgroupPoints:
    """One subcomplex's resolved DR/DL points and the listed genes that were absent."""

    label: str
    dr: np.ndarray
    dl: np.ndarray
    missing: tuple[str, ...]


@dataclass(kw_only=True, frozen=True)
class ModulePoints:
    """One module's resolved subgroups."""

    title: str
    subgroups: tuple[SubgroupPoints, ...]


# =============================================================================
# 4. FUNCTIONAL CORE (pure; schemas are validated at the I/O boundary)
# =============================================================================
def build_gene_lookup(fitting: pd.DataFrame) -> dict[str, int]:
    """Map every row's lowercase symbol and systematic ID to its row position."""
    lookup = {str(name).lower(): index for index, name in enumerate(fitting[GENE_NAME_COLUMN])}
    lookup.update(
        {
            str(systematic_id).lower(): index
            for index, systematic_id in enumerate(fitting[GENE_ID_COLUMN])
        }
    )
    return lookup


def resolve_subgroup(
    fitting: pd.DataFrame, lookup: dict[str, int], spec: SubgroupSpec
) -> SubgroupPoints:
    """Resolve one curated gene list to the fitted rows it names."""
    tokens = [gene.lower() for gene in spec.genes]
    matched = sorted({lookup[token] for token in tokens if token in lookup})
    if not matched:
        raise ValueError(
            f"{spec.label!r} resolved no genes in the fitted table; "
            "the curated list and the release no longer agree"
        )
    missing = tuple(gene for gene in spec.genes if gene.lower() not in lookup)
    rows = fitting.iloc[matched]
    return SubgroupPoints(
        label=spec.label,
        dr=rows[DR_COLUMN].to_numpy(dtype=float),
        dl=rows[DL_COLUMN].to_numpy(dtype=float),
        missing=missing,
    )


def build_module_points(
    fitting: pd.DataFrame, modules: tuple[ModuleSpec, ...] = MODULES
) -> tuple[ModulePoints, ...]:
    """Resolve every module's curated subgroups against the fitted-gene table."""
    lookup = build_gene_lookup(fitting)
    return tuple(
        ModulePoints(
            title=module.title,
            subgroups=tuple(resolve_subgroup(fitting, lookup, spec) for spec in module.subgroups),
        )
        for module in modules
    )


def build_gene_cloud(fitting: pd.DataFrame) -> GeneCloud:
    """Return the genome-wide DR/DL cloud every panel draws underneath its module."""
    if fitting.empty:
        raise ValueError("the fitted table is empty")
    dr = fitting[DR_COLUMN].to_numpy(dtype=float)
    dl = fitting[DL_COLUMN].to_numpy(dtype=float)
    if not np.isfinite(dr).all() or not np.isfinite(dl).all():
        raise ValueError("the fitted table carries non-finite DR or DL")
    if dl.max() <= 0:
        raise ValueError("DL has no positive range; the panels cannot be drawn")
    return GeneCloud(dr=dr, dl=dl)


def padded_limits(low: float, high: float, padding: float) -> tuple[float, float]:
    """Pad a data range by a fraction of its span."""
    span = high - low
    return low - padding * span, high + padding * span


def tick_values(low: float, high: float, step: float) -> np.ndarray:
    """Tick the fixed grid that falls inside the plotted range."""
    first = np.ceil(low / step) * step
    last = np.floor(high / step) * step
    return np.arange(first, last + step / 2, step)


def axes_limits(cloud: GeneCloud) -> tuple[tuple[float, float], tuple[float, float]]:
    """Return the shared x and y limits every panel draws on."""
    x_limits = padded_limits(float(cloud.dr.min()), float(cloud.dr.max()), X_PADDING)
    y_top = np.ceil(float(cloud.dl.max()) / DL_TICK_STEP) * DL_TICK_STEP
    return x_limits, (0.0, float(y_top))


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


def draw_figure(cloud: GeneCloud, modules: tuple[ModulePoints, ...]) -> cns.multipanel:
    """Draw one panel per module, all on one shared DR-DL scale.

    Returns the multipanel itself, not just its figure: cnsplots keeps the
    measured-layout draw callback as a weak reference, so the caller must hold
    the object until the file is written or the panels stay unmeasured.
    """
    x_limits, y_limits = axes_limits(cloud)
    colors = cns.get_hexcolors_from_apalette(list(range(MAX_LEGEND_ENTRIES)), HOUSE_PALETTE)
    mp = cns.multipanel(max_width=CANVAS_WIDTH_PT, unit="pt")
    for letter, module in zip(PANEL_LETTERS, modules, strict=True):
        ax = mp.panel(
            letter,
            width=PANEL_SIZE_PT,
            height=PANEL_SIZE_PT,
            margin_right=0,
            margin_bottom=BELOW_DECORATION_PT,
        )
        render_module_panel(ax, cloud, module, colors, x_limits, y_limits)
    return mp


def render_module_panel(
    ax: Axes,
    cloud: GeneCloud,
    module: ModulePoints,
    colors: list[str],
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
) -> None:
    """Draw the genome cloud, one colour per subgroup, and the legend above the axes."""
    ax.scatter(
        cloud.dr,
        cloud.dl,
        s=POINT_SIZE,
        color=FURNITURE_COLOR,
        alpha=BACKGROUND_POINT_ALPHA,
        linewidths=0,
        zorder=1,
    )
    for color, subgroup in zip(colors, module.subgroups, strict=False):
        ax.scatter(
            subgroup.dr,
            subgroup.dl,
            s=POINT_SIZE,
            color=color,
            alpha=SUBGROUP_POINT_ALPHA,
            linewidths=0,
            zorder=3,
        )

    ax.set_xlim(*x_limits)
    ax.set_ylim(*y_limits)
    ax.set_xticks(tick_values(*x_limits, DR_TICK_STEP))
    ax.set_yticks(tick_values(*y_limits, DL_TICK_STEP))
    ax.set_xlabel(X_LABEL)
    ax.set_ylabel(Y_LABEL)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    add_module_legend(ax, module, colors)


def add_module_legend(ax: Axes, module: ModulePoints, colors: list[str]) -> None:
    """Draw the module title and its subgroup entries above the axes, padded to equal height."""
    # Explicit Line2D keys take a marker *diameter* in points, so sqrt(s) is the
    # size that matches the plotted s=7 pt² scatter markers; a PathCollection
    # handle does not reproduce the scatter size reliably.
    handles = [
        Line2D(
            [],
            [],
            linestyle="none",
            marker="o",
            markersize=float(np.sqrt(POINT_SIZE)),
            markerfacecolor=color,
            markeredgecolor="none",
        )
        for color in colors[: len(module.subgroups)]
    ]
    labels = [f"{subgroup.label}, n = {len(subgroup.dr):,}" for subgroup in module.subgroups]
    while len(handles) < MAX_LEGEND_ENTRIES:
        handles.append(Line2D([], [], linestyle="none", marker="", color="none"))
        labels.append("")
    legend = ax.legend(
        handles,
        labels,
        title=module.title,
        loc="lower left",
        bbox_to_anchor=(LEGEND_LEFT_SHIFT, 1.0 + LEGEND_TOP_SHIFT),
        frameon=False,
        borderaxespad=0,
        borderpad=0,
        handlelength=LEGEND_HANDLE_LENGTH,
        handletextpad=LEGEND_HANDLE_TEXT_PAD,
        labelspacing=LEGEND_LABEL_SPACING,
        fontsize=LEGEND_FONT_PT,
        title_fontsize=LEGEND_TITLE_FONT_PT,
        markerscale=1.0,  # keep legend keys at the plotted s=7 pt²
        alignment="left",
    )
    legend.get_title().set_horizontalalignment("left")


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
def read_tsv_columns(path: Path, required: tuple[str, ...]) -> pd.DataFrame:
    """Read only the required TSV columns and fail once if any is missing."""
    table = pd.read_csv(path, sep="\t", usecols=lambda column: column in required)
    missing_columns = set(required) - set(table.columns)
    if missing_columns:
        raise ValueError(f"{path} is missing required columns: {sorted(missing_columns)}")
    return table


def log_missing_genes(modules: tuple[ModulePoints, ...]) -> None:
    """Report every curated gene the release did not fit, once per subgroup."""
    for module in modules:
        for subgroup in module.subgroups:
            if subgroup.missing:
                logger.warning(
                    f"{module.title} / {subgroup.label}: {len(subgroup.missing)} listed "
                    f"genes absent from the fitted table: {', '.join(subgroup.missing)}"
                )


def run(config: Figure4Config) -> tuple[float, float]:
    """Build Figure 4 end to end and return the page's (width, height) in points."""
    config.validate()
    apply_house_style()

    fitting = read_tsv_columns(config.fitting_results, FITTING_RESULT_COLUMNS)
    cloud = build_gene_cloud(fitting)
    modules = build_module_points(fitting)
    log_missing_genes(modules)
    logger.info(
        f"{len(cloud.dr):,} fitted genes; "
        + "; ".join(
            f"{module.title}: {sum(len(sub.dr) for sub in module.subgroups)} genes"
            for module in modules
        )
    )

    mp = draw_figure(cloud, modules)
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
    parser = argparse.ArgumentParser(description="Build the composite Figure 4")
    parser.add_argument(
        "--fitting-results",
        type=Path,
        required=True,
        help="Release per-gene fitting results (Name + Systematic ID + DR + DL)",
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
    config = Figure4Config(
        fitting_results=args.fitting_results,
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
