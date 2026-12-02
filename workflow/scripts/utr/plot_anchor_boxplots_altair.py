#!/usr/bin/env python3

"""
Anchor Boxplots — Altair explorer
=================================

An interactive version of the static anchor-boxplot grid: seven 5' UTR-length
strata x five panels (TSS - 30 bp, TSS, start codon, stop-codon downstream,
in-gene control), one box per 25 bp bin with every box point drawn on top, plus
a detail card.

What the page adds over the static figure:

- a dropdown switches the point definition between per insertion, gene mean and
  gene median without reloading;
- hovering a point shows the gene, its ratio, and how many insertions the point
  represents;
- clicking a point pins it: the card names the gene, gives the gene record
  (Chr, strand, TSS, ATG, 5' UTR length, gene DR), and lists the underlying
  insertion sites. Every point of the same gene is highlighted across all
  panels, so a gene can be followed from the TSS to the ATG.

The data are not recomputed here: the page reads the per-site and value tables
written by ``compute_anchor_tables.py`` and rebuilds the same left-closed,
right-open bins the compute step uses.

Input
-----
- anchor_points.tsv — windowed per-site table.
- anchor_control.tsv — in-gene control sites.
- anchor_stop_points.tsv — sites 1-100 bp downstream of each gene's stop codon.
- anchor_stratum_counts.tsv — genes with a site per stratum.
- anchor_bin_values[_gene_mean|_gene_median].tsv — box points.
- anchor_stop_bin_values[_gene_mean|_gene_median].tsv — stop-downstream box points.
- anchor_control_values[_gene_mean|_gene_median].tsv — control box points.

Output
------
- {output}: one self-contained HTML page. It loads vega-embed from a CDN, so
  the first open needs a network connection.

Usage
-----
    python workflow/scripts/utr/plot_anchor_boxplots_altair.py \\
        --input-dir results/4b_utr/HD_DIT_HAP/anchor \\
        --output results/4b_utr/HD_DIT_HAP/anchor/anchor_interactive.html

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
import textwrap

# 2. Data Processing Imports
import altair as alt

# 3. Third-party Imports
from loguru import logger
import numpy as np
import pandas as pd

# 4. Local Imports
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))

from logging_setup import setup_logger
from utr.anchor import (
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
ANCHORS = (
    ("TSS-30", "x_tata", "TSS - 30 bp"),
    ("TSS", "x_tss", "TSS"),
    ("ATG", "x_atg", "Start codon"),
)
STOP_KEY = "Stop"
STOP_LABEL = "Stop codon"
STOP_ANCHORS = ((STOP_KEY, "x_stop", STOP_LABEL),)
PANEL_LABELS = {**{anchor: label for anchor, _, label in ANCHORS}, STOP_KEY: STOP_LABEL}
CONTROL_KEY = "control"
CONTROL_LABEL = "In-gene control"
MODES = ("none", "gene_mean", "gene_median")
MODE_LABELS = {
    "none": "per insertion",
    "gene_mean": "gene mean",
    "gene_median": "gene median",
}
MODE_COLORS = {"none": "#4e79a7", "gene_mean": "#f28e2b", "gene_median": "#59a14f"}
MODE_COLOR_DOMAIN = [MODE_LABELS[mode] for mode in MODES]
MODE_COLOR_RANGE = [MODE_COLORS[mode] for mode in MODES]
STRATUM_BY_LOW = {low: STRATUM_LABELS[(low, high)] for low, high in STRATA}
HIGHLIGHT = "#d62728"
Y_TITLE = "Insertion DR / gene DR"
# clip=True on every mark keeps out-of-domain points from expanding a panel's
# bounds. A non-null y title on every panel is belt-and-braces: vega-lite
# reserves extra space when some titles are null.
Y_TITLE_BLANK = " "
PANEL_W = 170
PANEL_H = 170
ROW_LABEL_W = 74
DETAIL_W = 350
DETAIL_H = len(STRATA) * PANEL_H + 40
ANCHOR_X_DOMAIN = [-105.0, 105.0]
STOP_X_DOMAIN = [0.0, 100.0]
STOP_AXIS_VALUES = [0, 25, 50, 75, 100]
CONTROL_X_DOMAIN = [-0.6, 0.6]
DEFAULT_ANCHOR_JITTER = 5.0
DEFAULT_CONTROL_JITTER = 0.10
MAX_SITES_IN_DETAIL = 8
DETAIL_WRAP = 48
RNG_SEED = 20261028

# Only these columns reach the browser, under short names. The detail-card text
# lives in a separate one-row-per-selection key table, which keeps a click on a
# multi-site gene from drawing several overlapping cards.
CHART_COLUMNS = {
    "mode_label": "mode",
    "stratum_low": "stratum",
    "stratum_label": "stratumlab",
    "panel_key": "panel",
    "point_key": "point",
    "point_x": "x",
    "bin_mid": "bin",
    "ratio": "ratio",
    "gene": "gene",
    "gene_name": "name",
    "n_insertions": "n",
    "bin_label": "binlab",
    "panel_label": "panellab",
}
DETAIL_COLUMNS = {
    "mode_label": "mode",
    "gene": "gene",
    "point_key": "point",
    "stratum_low": "stratum",
    "detail_text": "detail",
}

# vega-embed puts the dropdown at the end of its container; these rules move it
# above the chart. The class names are vega-embed's, so a rename degrades to the
# default widget rather than breaking the page.
_PAGE_CSS = """
<style>
  body { margin: 0; padding: 16px; background: #ffffff; }
  #vis > .chart-wrapper {
    display: flex;
    flex-direction: column;
    align-items: center;
  }
  #vis > .chart-wrapper > .vega-bindings { order: -1; }
  .vega-bindings {
    display: flex;
    justify-content: center;
    align-items: center;
    gap: 10px;
    width: fit-content;
    margin: 0 auto 10px auto;
    padding: 7px 14px;
    background: #f6f7f9;
    border: 1px solid #e3e5e9;
    border-radius: 9px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
    font-size: 13px;
  }
  .vega-bind { display: flex; align-items: center; gap: 8px; margin: 0; }
  .vega-bind-name { font-weight: 600; color: #2b2f36; }
  .vega-bindings select {
    font: inherit;
    color: #22262c;
    background: #ffffff;
    padding: 4px 9px;
    border: 1px solid #c9cdd6;
    border-radius: 6px;
    width: auto;
    max-width: 420px;
    cursor: pointer;
  }
  .vega-bindings select:focus {
    outline: 2px solid #4c78a8;
    outline-offset: 1px;
    border-color: #4c78a8;
  }
</style>
"""


# =============================================================================
# CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class AnchorPageConfig:
    """Input directory, output page, and the page's defaults."""

    input_dir: Path
    output: Path
    default_mode: str = "gene_mean"
    anchor_jitter: float = DEFAULT_ANCHOR_JITTER
    control_jitter: float = DEFAULT_CONTROL_JITTER

    def validate(self) -> None:
        """Raise ValueError if an input is missing or a value is invalid."""
        for path in [
            self.points_path,
            self.control_path,
            self.stop_points_path,
            self.stratum_counts_path,
            *[self.bin_values_path(mode) for mode in MODES],
            *[self.stop_values_path(mode) for mode in MODES],
            *[self.control_values_path(mode) for mode in MODES],
        ]:
            if not path.exists():
                raise ValueError(f"Required input not found: {path}")
        if self.default_mode not in MODES:
            raise ValueError(f"Unknown mode: {self.default_mode!r}")
        if self.anchor_jitter <= 0 or self.control_jitter <= 0:
            raise ValueError("Jitter half-widths must be positive")

    @property
    def points_path(self) -> Path:
        """Per-site table written by the compute script."""
        return self.input_dir / "anchor_points.tsv"

    @property
    def control_path(self) -> Path:
        """Per-site in-gene control table."""
        return self.input_dir / "anchor_control.tsv"

    @property
    def stop_points_path(self) -> Path:
        """Sites 1-100 bp downstream of each gene's stop codon."""
        return self.input_dir / "anchor_stop_points.tsv"

    @property
    def stratum_counts_path(self) -> Path:
        """Genes with at least one assigned site per stratum."""
        return self.input_dir / "anchor_stratum_counts.tsv"

    def bin_values_path(self, mode: str) -> Path:
        """Box-point values for one aggregation mode."""
        return self.input_dir / f"anchor_bin_values{aggregation_suffix(mode)}.tsv"

    def stop_values_path(self, mode: str) -> Path:
        """Stop-downstream box-point values for one aggregation mode."""
        return self.input_dir / f"anchor_stop_bin_values{aggregation_suffix(mode)}.tsv"

    def control_values_path(self, mode: str) -> Path:
        """In-gene control box-point values for one aggregation mode."""
        return self.input_dir / f"anchor_control_values{aggregation_suffix(mode)}.tsv"


# =============================================================================
# CORE LOGIC
# =============================================================================
def assign_stratum(frame: pd.DataFrame) -> pd.DataFrame:
    """Add stratum_low and stratum_high from the 5' UTR length L."""
    out = frame.copy()
    lengths = pd.to_numeric(out["L"], errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(lengths) & (lengths > 0) & (lengths < STRATA[-1][1])
    if not valid.all():
        logger.warning(f"Dropping {int((~valid).sum())} row(s) with L outside (0, {STRATA[-1][1]})")
        out = out.loc[valid].copy()
        lengths = lengths[valid]
    lows = np.array([low for low, _ in STRATA])
    index = np.searchsorted(lows, lengths, side="right") - 1
    out["stratum_low"] = lows[index]
    out["stratum_high"] = [STRATA[i][1] for i in index]
    return out


def site_bin_long(
    points: pd.DataFrame, anchors: tuple[tuple[str, str, str], ...] = ANCHORS
) -> pd.DataFrame:
    """One row per site x anchor inside [-WINDOW, WINDOW), with the left-closed bin."""
    frames: list[pd.DataFrame] = []
    for anchor, column, anchor_label in anchors:
        x = points[column].to_numpy()
        inside = (x >= -WINDOW) & (x < WINDOW)
        block = points[inside].copy()
        block["anchor"] = anchor
        block["panel_key"] = anchor
        block["panel_label"] = anchor_label
        block["bin_left"] = ((x[inside].astype(int) + WINDOW) // BIN_WIDTH) * BIN_WIDTH - WINDOW
        block["bin_right"] = block["bin_left"] + BIN_WIDTH
        block["bin_mid"] = block["bin_left"] + BIN_WIDTH / 2
        block["point_key"] = anchor + "|" + block["bin_left"].astype(int).astype(str)
        block["bin_label"] = (
            "["
            + block["bin_left"].astype(int).astype(str)
            + ", "
            + block["bin_right"].astype(int).astype(str)
            + ")"
        )
        frames.append(block)
    return pd.concat(frames, ignore_index=True)


def site_text(frame: pd.DataFrame) -> pd.Series:
    """Format each insertion as Chr:Coordinate."""
    return frame["Chr"].astype(str) + ":" + frame["Coordinate"].astype(int).astype(str)


def site_group_lists(frame: pd.DataFrame, keys: list[str]) -> dict[tuple, list[str]]:
    """Map each group key to the Chr:Coordinate text of its insertions."""
    grouped = frame.assign(site_text=site_text(frame)).groupby(keys, observed=True)
    return grouped["site_text"].agg(list).to_dict()


def gene_meta(points: pd.DataFrame) -> pd.DataFrame:
    """One row per gene with the record shown in the detail card."""
    columns = ["gene", "gene_name", "Chr", "strand", "TSS", "ATG", "L", "DR_gene"]
    return points[columns].drop_duplicates(subset=["gene"]).reset_index(drop=True)


def format_site_line(sites: list[str] | None) -> str:
    """One wrapped insertion list for the card, or an empty string."""
    if not sites:
        return ""
    shown = sites[:MAX_SITES_IN_DETAIL]
    suffix = f" … +{len(sites) - len(shown)} more" if len(sites) > len(shown) else ""
    wrapped = textwrap.fill(
        f"insertions ({len(sites)}): " + ", ".join(shown) + suffix,
        width=DETAIL_WRAP,
        subsequent_indent="  ",
    )
    return "\n" + wrapped


def detail_texts(
    frame: pd.DataFrame, lists: dict[tuple, list[str]], *, control: bool, mode: str
) -> pd.Series:
    """Compose the multi-line card text for every point row."""
    names = frame["gene_name"]
    has_name = names.notna() & names.ne(frame["gene"])
    header = "Gene: " + frame["gene"].astype(str)
    header = header + np.where(has_name, "\nName: " + names.fillna("").astype(str), "")

    context = (
        MODE_LABELS[mode]
        + " · "
        + frame["panel_label"].astype(str)
        + " · "
        + frame["bin_label"].astype(str)
        + " · "
        + frame["stratum_low"].map(STRATUM_BY_LOW)
    )
    ratio_line = (
        "ratio "
        + frame["ratio"].map("{:.3f}".format)
        + " · gene DR "
        + frame["DR_gene"].map("{:.3f}".format)
        + " · "
        + frame["n_insertions"].astype(int).astype(str)
        + " insertion(s)"
    )
    record = (
        "Chr "
        + frame["Chr"].astype(str)
        + " ("
        + frame["strand"].astype(str)
        + ") · TSS "
        + frame["TSS"].astype(int).astype(str)
        + " · ATG "
        + frame["ATG"].astype(int).astype(str)
        + " · 5'UTR "
        + frame["L"].astype(int).astype(str)
        + " bp"
    )
    ambiguous = np.where(
        frame["ambiguous_tss"].to_numpy(),
        "\nambiguous TSS: second-nearest TSS within 100 bp",
        "",
    )

    key_columns = ["gene", "stratum_low"] if control else ["gene", "stratum_low", "point_key"]
    keys = pd.MultiIndex.from_frame(frame[key_columns])
    site_lines = pd.Series(
        [format_site_line(lists.get(key)) for key in keys], index=frame.index, dtype=str
    )
    return header + "\n" + context + "\n" + ratio_line + "\n" + record + ambiguous + site_lines


def raw_group_text(
    block: pd.DataFrame,
    *,
    panel_label: str,
    bin_label: str,
    stratum_label: str,
) -> str:
    """Card text for one gene x bin x stratum group in the per-insertion mode."""
    first = block.iloc[0]
    lines = [f"Gene: {first['gene']}"]
    name = first["gene_name"]
    if pd.notna(name) and name != first["gene"]:
        lines.append(f"Name: {name}")
    lines.append(f"per insertion · {panel_label} · {bin_label} · {stratum_label}")
    if len(block) == 1:
        ratio_line = f"ratio {first['ratio']:.3f} · gene DR {first['DR_gene']:.3f} · 1 insertion"
    else:
        ratio_line = (
            f"ratio {block['ratio'].min():.3f}-{block['ratio'].max():.3f} · "
            f"gene DR {first['DR_gene']:.3f} · {len(block)} insertions"
        )
    lines.append(ratio_line)
    lines.append(
        f"Chr {first['Chr']} ({first['strand']}) · TSS {int(first['TSS'])} · "
        f"ATG {int(first['ATG'])} · 5'UTR {int(first['L'])} bp"
    )
    if pd.notna(first["ambiguous_tss"]) and bool(first["ambiguous_tss"]):
        lines.append("ambiguous TSS: second-nearest TSS within 100 bp")
    shown = block.head(MAX_SITES_IN_DETAIL)
    site_lines = (
        "site "
        + shown["Chr"].astype(str)
        + ":"
        + shown["Coordinate"].astype(int).astype(str)
        + " · DR "
        + shown["DR"].map("{:.3f}".format)
        + " · "
        + shown["assign_source"].astype(str)
        + " · "
        + shown["annot_type"].astype(str)
    )
    lines.extend(site_lines.tolist())
    if len(block) > len(shown):
        lines.append(f"… +{len(block) - len(shown)} more")
    return "\n".join(lines)


def raw_points(site_long: pd.DataFrame) -> pd.DataFrame:
    """Per-insertion points: the site table itself, one row per site x anchor."""
    frame = site_long.copy()
    frame["mode"] = "none"
    frame["mode_label"] = MODE_LABELS["none"]
    frame["n_insertions"] = 1
    frame["jitter_key"] = (
        frame["gene"].astype(str)
        + "|"
        + frame["point_key"].astype(str)
        + "|"
        + frame["stratum_low"].astype(str)
        + "|"
        + site_text(frame)
    )
    return frame


def anchor_detail_frame(site_long: pd.DataFrame) -> pd.DataFrame:
    """One card per gene x anchor-bin x stratum in the per-insertion mode."""
    rows: list[dict] = []
    for _, block in site_long.groupby(["gene", "stratum_low", "point_key"], observed=True):
        first = block.iloc[0]
        rows.append(
            {
                "mode_label": MODE_LABELS["none"],
                "gene": first["gene"],
                "point_key": first["point_key"],
                "stratum_low": int(first["stratum_low"]),
                "detail_text": raw_group_text(
                    block,
                    panel_label=first["panel_label"],
                    bin_label=first["bin_label"],
                    stratum_label=STRATUM_LABELS[
                        (int(first["stratum_low"]), int(first["stratum_high"]))
                    ],
                ),
            }
        )
    return pd.DataFrame(rows, columns=pd.Index(list(DETAIL_COLUMNS)))


def control_detail_frame(control: pd.DataFrame) -> pd.DataFrame:
    """One card per gene x stratum for the per-insertion in-gene control."""
    rows: list[dict] = []
    for _, block in control.groupby(["gene", "stratum_low"], observed=True):
        first = block.iloc[0]
        rows.append(
            {
                "mode_label": MODE_LABELS["none"],
                "gene": first["gene"],
                "point_key": CONTROL_KEY,
                "stratum_low": int(first["stratum_low"]),
                "detail_text": raw_group_text(
                    block,
                    panel_label=CONTROL_LABEL,
                    bin_label="whole stratum",
                    stratum_label=STRATUM_LABELS[
                        (int(first["stratum_low"]), int(first["stratum_high"]))
                    ],
                ),
            }
        )
    return pd.DataFrame(rows, columns=pd.Index(list(DETAIL_COLUMNS)))


def aggregated_points(
    values: pd.DataFrame,
    meta: pd.DataFrame,
    lists: dict[tuple, list[str]],
    mode: str,
    *,
    control: bool,
) -> pd.DataFrame:
    """Gene-level points: one row per gene x stratum x bin (or the control)."""
    frame = values.merge(meta, on="gene", how="left", validate="many_to_one")
    frame["mode"] = mode
    frame["mode_label"] = MODE_LABELS[mode]
    # The bin values are already gene-level; the TSS-ambiguity flag is a per-site
    # property and is only shown on the per-insertion cards.
    frame["ambiguous_tss"] = False
    if control:
        frame["anchor"] = CONTROL_KEY
        frame["panel_key"] = CONTROL_KEY
        frame["panel_label"] = CONTROL_LABEL
        frame["point_key"] = CONTROL_KEY
        frame["bin_left"] = 0
        frame["bin_right"] = 0
        frame["bin_mid"] = 0.0
        frame["bin_label"] = "whole stratum"
    else:
        frame["panel_key"] = frame["anchor"]
        frame["panel_label"] = frame["anchor"].map(PANEL_LABELS)
        frame["point_key"] = frame["anchor"] + "|" + frame["bin_left"].astype(int).astype(str)
        frame["bin_label"] = (
            "["
            + frame["bin_left"].astype(int).astype(str)
            + ", "
            + frame["bin_right"].astype(int).astype(str)
            + ")"
        )
    frame["jitter_key"] = (
        frame["gene"].astype(str)
        + "|"
        + frame["point_key"].astype(str)
        + "|"
        + frame["stratum_low"].astype(str)
    )
    frame["detail_text"] = detail_texts(frame, lists, control=control, mode=mode)
    return frame


def add_point_x(
    frame: pd.DataFrame, *, anchor_jitter: float, control_jitter: float
) -> pd.DataFrame:
    """Give every box point a deterministic jitter and its plotting x."""
    out = frame.copy()
    unique = out[["jitter_key"]].drop_duplicates().reset_index(drop=True)
    rng = np.random.default_rng(RNG_SEED)
    unique["jitter"] = rng.uniform(-1.0, 1.0, len(unique))
    out = out.merge(unique, on="jitter_key", how="left")
    is_control = out["point_key"].eq(CONTROL_KEY)
    out["point_x"] = np.where(
        is_control,
        out["bin_mid"] + out["jitter"] * control_jitter,
        out["bin_mid"] + out["jitter"] * anchor_jitter,
    )
    return out


def control_rows(control: pd.DataFrame) -> pd.DataFrame:
    """Per-insertion rows for the in-gene control panel."""
    frame = control.copy()
    frame["mode"] = "none"
    frame["mode_label"] = MODE_LABELS["none"]
    frame["n_insertions"] = 1
    frame["anchor"] = CONTROL_KEY
    frame["panel_key"] = CONTROL_KEY
    frame["panel_label"] = CONTROL_LABEL
    frame["point_key"] = CONTROL_KEY
    frame["bin_left"] = 0
    frame["bin_right"] = 0
    frame["bin_mid"] = 0.0
    frame["bin_label"] = "whole stratum"
    frame["jitter_key"] = (
        frame["gene"].astype(str)
        + "|"
        + CONTROL_KEY
        + "|"
        + frame["stratum_low"].astype(str)
        + "|"
        + site_text(frame)
    )
    return frame


def build_mode_frames(
    config: AnchorPageConfig,
    meta: pd.DataFrame,
    anchor_lists: dict[tuple, list[str]],
    control_lists: dict[tuple, list[str]],
) -> tuple[list[pd.DataFrame], list[pd.DataFrame]]:
    """Chart and card frames for the two gene-level point definitions."""
    chart_frames: list[pd.DataFrame] = []
    detail_frames: list[pd.DataFrame] = []
    for mode in ("gene_mean", "gene_median"):
        for values_path, lists, control in (
            (config.bin_values_path(mode), anchor_lists, False),
            (config.stop_values_path(mode), anchor_lists, False),
            (config.control_values_path(mode), control_lists, True),
        ):
            values = pd.read_csv(values_path, sep="\t")
            frame = aggregated_points(values, meta, lists, mode, control=control)
            detail_frames.append(frame[list(DETAIL_COLUMNS)].copy())
            chart_frames.append(frame.drop(columns=["detail_text"]))
    return chart_frames, detail_frames


def load_points(
    config: AnchorPageConfig,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[tuple[int, int], int], float, float]:
    """Load the per-site and value tables and build the chart and card tables."""
    points = assign_stratum(pd.read_csv(config.points_path, sep="\t"))
    control = assign_stratum(pd.read_csv(config.control_path, sep="\t"))
    stop = assign_stratum(pd.read_csv(config.stop_points_path, sep="\t"))
    if points.empty:
        raise ValueError(f"No plotted sites in {config.points_path}")
    # The plotted per-site table only carries genes with a site in some window;
    # the in-gene control and stop tables also carry genes with no windowed site,
    # so the union supplies the record for every card.
    meta = gene_meta(pd.concat([points, control, stop], ignore_index=True))
    site_long = site_bin_long(points)
    stop_long = site_bin_long(stop, STOP_ANCHORS)
    # The per-site TSS-ambiguity flag only exists on the assignment-based tables.
    stop_long["ambiguous_tss"] = False
    group_keys = ["gene", "stratum_low", "point_key"]
    anchor_lists = site_group_lists(site_long, group_keys)
    anchor_lists.update(site_group_lists(stop_long, group_keys))
    control_lists = site_group_lists(control, ["gene", "stratum_low"])

    chart_frames = [raw_points(site_long), raw_points(stop_long)]
    detail_frames = [anchor_detail_frame(site_long), anchor_detail_frame(stop_long)]
    mode_chart, mode_detail = build_mode_frames(config, meta, anchor_lists, control_lists)
    chart_frames.extend(mode_chart)
    detail_frames.extend(mode_detail)
    chart_frames.append(control_rows(control))
    detail_frames.append(control_detail_frame(control))

    all_points = pd.concat(chart_frames, ignore_index=True, sort=False)
    all_points = add_point_x(
        all_points,
        anchor_jitter=config.anchor_jitter,
        control_jitter=config.control_jitter,
    )
    all_details = pd.concat(detail_frames, ignore_index=True)
    duplicated = all_details.duplicated(["mode_label", "gene", "point_key", "stratum_low"])
    if duplicated.any():
        raise ValueError(
            f"{int(duplicated.sum())} duplicate detail key(s): the card would overprint"
        )

    counts = pd.read_csv(config.stratum_counts_path, sep="\t")
    rows = counts[["stratum_low", "stratum_high", "n_genes"]].itertuples(index=False, name=None)
    stratum_counts = {(int(row[0]), int(row[1])): int(row[2]) for row in rows}
    all_points["stratum_label"] = all_points["stratum_low"].map(STRATUM_BY_LOW)

    # Same fixed limits as the static renderer: the 1st-99th percentile of the
    # windowed per-site ratios, not the per-panel expansion and not the control.
    ratios = points["ratio"].dropna()
    if ratios.empty:
        logger.warning("No windowed anchor ratios; falling back to y = -0.1 to 1.2")
        y_low, y_high = -0.1, 1.2
    else:
        y_low, y_high = np.nanpercentile(ratios, [1, 99])
    y_limits = (min(float(y_low), -0.1), max(float(y_high), 1.2))
    chart_points = all_points[list(CHART_COLUMNS)].rename(columns=CHART_COLUMNS)
    details = all_details[list(DETAIL_COLUMNS)].rename(columns=DETAIL_COLUMNS)
    return chart_points, details, stratum_counts, y_limits[0], y_limits[1]


# =============================================================================
# CHART BUILDERS
# =============================================================================
def mode_filter() -> str:
    """Vega expression that keeps the dropdown's point definition."""
    return "datum.mode === mode_pick"


def panel_base(points: pd.DataFrame, stratum_low: int, panel_expression: str) -> alt.Chart:
    """The filtered data source shared by all layers of one panel."""
    return (
        alt.Chart(points)
        .transform_filter(mode_filter())
        .transform_filter(f"datum.stratum === {stratum_low}")
        .transform_filter(panel_expression)
    )


def build_panel(
    points: pd.DataFrame,
    stratum_low: int,
    anchor: str,
    anchor_label: str,
    x_domain: list[float],
    y_domain: list[float],
    y_title: str,
    *,
    control: bool,
    top_row: bool,
    bottom_row: bool,
    selections: tuple[alt.Parameter, alt.Parameter],
) -> alt.Chart:
    """One box + point panel for a stratum x anchor (or the control)."""
    gene_pick, exact_pick = selections
    point_size = 10 if control else 20
    if control:
        panel_expression = f"datum.point === '{CONTROL_KEY}'"
        axis = alt.Axis(values=[0], labelExpr="'In-gene'", title=None, labelFontSize=10)
        title = CONTROL_LABEL if top_row else None
        size = 44
    else:
        panel_expression = f"datum.panel === '{anchor}'"
        axis_values = STOP_AXIS_VALUES if anchor == STOP_KEY else [-100, -50, 0, 50, 100]
        axis_title = (
            "Distance downstream (bp)" if anchor == STOP_KEY else "Distance to landmark (bp)"
        )
        axis = alt.Axis(
            values=axis_values,
            title=axis_title if bottom_row else None,
            labelFontSize=10,
        )
        title = anchor_label if top_row else None
        size = 18

    tooltip = [
        alt.Tooltip("gene:N", title="Gene"),
        alt.Tooltip("name:N", title="Name"),
        alt.Tooltip("ratio:Q", title="DR / gene DR", format=".3f"),
        alt.Tooltip("n:Q", title="n", format="d"),
        alt.Tooltip("binlab:N", title="Bin"),
        alt.Tooltip("panellab:N", title="Panel"),
        alt.Tooltip("stratumlab:N", title="5'UTR"),
    ]
    base = panel_base(points, stratum_low, panel_expression)
    x_encoding = alt.X(
        "x:Q",
        scale=alt.Scale(domain=x_domain),
        axis=axis,
        title=None,
    )
    y_encoding = alt.Y(
        "ratio:Q",
        scale=alt.Scale(domain=y_domain),
        axis=alt.Axis(title=y_title, labelFontSize=10),
    )
    box = base.mark_boxplot(
        extent=1.5,
        size=size,
        outliers=False,
        opacity=0.35,
        clip=True,
    ).encode(
        x=alt.X("bin:Q", scale=alt.Scale(domain=x_domain), axis=axis, title=None),
        y=y_encoding,
        color=alt.Color(
            "mode:N",
            scale=alt.Scale(domain=MODE_COLOR_DOMAIN, range=MODE_COLOR_RANGE),
            legend=None,
        ),
    )
    pts = (
        base.mark_circle(stroke="#ffffff", strokeWidth=0.3, clip=True)
        .encode(
            x=x_encoding,
            y=y_encoding,
            color=alt.condition(
                gene_pick,
                alt.value(HIGHLIGHT),
                alt.Color(
                    "mode:N",
                    scale=alt.Scale(domain=MODE_COLOR_DOMAIN, range=MODE_COLOR_RANGE),
                    legend=None,
                ),
            ),
            size=alt.condition(gene_pick, alt.value(72), alt.value(point_size)),
            opacity=alt.condition(gene_pick, alt.value(0.95), alt.value(0.45)),
            tooltip=tooltip,
        )
        .add_params(gene_pick, exact_pick)
    )
    rules = [
        alt.Chart(pd.DataFrame({"y": [0.0, 1.0]}))
        .mark_rule(color="#888888", strokeDash=[3, 3], strokeWidth=0.6, clip=True)
        .encode(y="y:Q"),
    ]
    if not control:
        rules.append(
            alt.Chart(pd.DataFrame({"x": [0.0]}))
            .mark_rule(color="#555555", strokeDash=[4, 3], strokeWidth=0.7, clip=True)
            .encode(x=alt.X("x:Q", scale=alt.Scale(domain=x_domain)))
        )
    # Redraw the pinned gene on its own top layer: inside one circle mark, a
    # later-drawn point could cover the selected one. The overlay repeats the
    # tooltip but not the selection params — Altair compiles the same param on
    # two marks into duplicate tuple signals — so clicks pass through to the
    # base layer underneath.
    highlight = (
        base.transform_filter(gene_pick)
        .mark_circle(
            color=HIGHLIGHT,
            size=92,
            stroke="#ffffff",
            strokeWidth=0.8,
            opacity=1.0,
            clip=True,
        )
        .encode(
            x=x_encoding,
            y=y_encoding,
            tooltip=tooltip,
        )
    )
    layers = [*rules, box, pts, highlight]
    chart = layers[0]
    for layer in layers[1:]:
        chart = chart + layer
    if title is None:
        return chart.properties(width=PANEL_W, height=PANEL_H)
    return chart.properties(width=PANEL_W, height=PANEL_H, title=title)


def build_row_label(label: str, genes: int) -> alt.Chart:
    """The rotated stratum name in the left margin."""
    frame = pd.DataFrame({"label": [f"{label}\n{genes} genes"]})
    return (
        alt.Chart(frame)
        .mark_text(angle=270, align="center", baseline="middle", fontSize=11, lineBreak="\n")
        .encode(text="label:N")
        .properties(width=ROW_LABEL_W, height=PANEL_H)
    )


def build_detail_card(
    details: pd.DataFrame,
    selections: tuple[alt.Parameter, alt.Parameter],
    title: str,
) -> alt.Chart:
    """The right-hand card: one row per (gene, point, stratum) selection key."""
    _, exact_pick = selections
    detail = (
        alt.Chart(details)
        .transform_filter(mode_filter())
        .transform_filter(exact_pick)
        .mark_text(align="left", baseline="top", fontSize=11, lineBreak="\n")
        .encode(text="detail:N", x=alt.value(6), y=alt.value(8))
    )
    return detail.properties(
        width=DETAIL_W,
        height=DETAIL_H,
        title=alt.TitleParams(
            text=title,
            subtitle="Dropdown switches the point definition · click a dot to pin it",
            anchor="start",
            fontSize=13,
            subtitleFontSize=10,
            subtitleColor="#666666",
        ),
    )


def build_page(
    points: pd.DataFrame,
    details: pd.DataFrame,
    stratum_counts: dict[tuple[int, int], int],
    y_limits: tuple[float, float],
    default_mode: str,
) -> alt.Chart:
    """Assemble the stratum x 4 grid and the detail card."""
    gene_pick = alt.selection_point(
        fields=["gene"], on="click", clear=True, empty=False, name="gene_pick"
    )
    exact_pick = alt.selection_point(
        fields=["gene", "point", "stratum"],
        on="click",
        clear=True,
        empty=False,
        name="exact_pick",
    )
    selections = (gene_pick, exact_pick)
    mode_pick = alt.param(
        bind=alt.binding_select(
            options=[MODE_LABELS[mode] for mode in MODES], name="Point definition  "
        ),
        value=MODE_LABELS[default_mode],
        name="mode_pick",
    )
    y_domain = list(y_limits)

    rows = []
    for row, (low, high) in enumerate(STRATA):
        top = row == 0
        bottom = row == len(STRATA) - 1
        panels = [
            build_row_label(STRATUM_LABELS[(low, high)], stratum_counts[(low, high)]),
            *[
                build_panel(
                    points,
                    low,
                    anchor,
                    anchor_label,
                    ANCHOR_X_DOMAIN,
                    y_domain,
                    Y_TITLE if anchor == "TSS-30" else Y_TITLE_BLANK,
                    control=False,
                    top_row=top,
                    bottom_row=bottom,
                    selections=selections,
                )
                for anchor, _, anchor_label in ANCHORS
            ],
            build_panel(
                points,
                low,
                STOP_KEY,
                STOP_LABEL,
                STOP_X_DOMAIN,
                y_domain,
                Y_TITLE_BLANK,
                control=False,
                top_row=top,
                bottom_row=bottom,
                selections=selections,
            ),
            build_panel(
                points,
                low,
                CONTROL_KEY,
                CONTROL_LABEL,
                CONTROL_X_DOMAIN,
                y_domain,
                Y_TITLE_BLANK,
                control=True,
                top_row=top,
                bottom_row=bottom,
                selections=selections,
            ),
        ]
        # clip=True on the marks removes the phantom band between rows:
        # unclipped points outside the y domain expanded each row's bounds.
        rows.append(alt.hconcat(*panels, spacing=4))

    grid = alt.vconcat(*rows, spacing=8)
    detail = build_detail_card(details, selections, "Selected point")
    return (
        alt.hconcat(grid, detail, spacing=18)
        .add_params(mode_pick)
        .properties(
            title=alt.TitleParams(
                text="Interactive promoter-landmark severity — GFF3 TSS",
                subtitle=(
                    f"Insertion DR / gene DR · {BIN_WIDTH} bp bins · "
                    f"genes with DR < {GENE_DR_CUTOFF:g} · click a dot to follow its gene "
                    "across panels"
                ),
                fontSize=16,
                subtitleFontSize=11,
                subtitleColor="#555555",
            )
        )
        .configure_view(stroke=None)
        .configure_axis(gridColor="#ececec", domainColor="#cccccc", tickColor="#cccccc")
    )


def embed_page_css(path: Path) -> None:
    """Splice the binding-bar styling into the page Altair just wrote."""
    html = path.read_text(encoding="utf-8")
    path.write_text(html.replace("</head>", _PAGE_CSS + "</head>", 1), encoding="utf-8")


@logger.catch(reraise=True)
def run(config: AnchorPageConfig) -> None:
    """Load the computed tables, build the page, and write the HTML."""
    config.validate()
    # The page carries every mode at once, so the default 5,000-row embed limit
    # would refuse the frame. The data are already a local table, not a URL.
    alt.data_transformers.enable("default", max_rows=None)
    points, details, stratum_counts, y_low, y_high = load_points(config)
    logger.info(
        f"{len(points):,} point rows across {points['mode'].nunique()} point definitions, "
        f"{len(details):,} detail cards; y = {y_low:.2f} to {y_high:.2f}"
    )
    chart = build_page(points, details, stratum_counts, (y_low, y_high), config.default_mode)
    config.output.parent.mkdir(parents=True, exist_ok=True)
    chart.save(config.output)
    embed_page_css(config.output)
    logger.success(f"Wrote {config.output}")


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments and return the populated namespace."""
    parser = argparse.ArgumentParser(description="Build the interactive anchor page")
    parser.add_argument("--input-dir", type=Path, required=True, help="Anchor table directory")
    parser.add_argument("--output", type=Path, required=True, help="Output HTML path")
    parser.add_argument(
        "--mode", choices=list(MODES), default="gene_mean", help="Initial point definition"
    )
    parser.add_argument(
        "--jitter",
        type=float,
        default=DEFAULT_ANCHOR_JITTER,
        help=f"Anchor strip half-width in bp (default: {DEFAULT_ANCHOR_JITTER})",
    )
    parser.add_argument(
        "--control-jitter",
        type=float,
        default=DEFAULT_CONTROL_JITTER,
        help=f"Control strip half-width in category units (default: {DEFAULT_CONTROL_JITTER})",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable DEBUG logging")
    return parser.parse_args()


def main() -> int:
    """Build the interactive page and return an exit code."""
    args = parse_args()
    setup_logger(log_level="DEBUG" if args.verbose else "INFO")
    try:
        config = AnchorPageConfig(
            input_dir=args.input_dir,
            output=args.output,
            default_mode=args.mode,
            anchor_jitter=args.jitter,
            control_jitter=args.control_jitter,
        )
        run(config)
    except (ValueError, OSError) as exc:
        logger.error(f"Error: {exc}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
