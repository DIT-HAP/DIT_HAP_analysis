"""Tests for the pure data preparation behind the enrichment figures."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from matplotlib.legend import Legend
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import pandas as pd
import pytest
from workflow.src.enrichment.plotting import (
    DOTPLOT_COLOR_COLUMN,
    DOTPLOT_ROW_GUTTER_PT,
    DOTPLOT_SIZE_COLUMN,
    _dotplot_row_pitch_pt,
    _render_dotplot_figure,
    _row_pitch_pt,
    _tick_font_pt,
    disambiguate_term_labels,
    dotplot_matrix,
    dotplot_plot_frame,
    dotplot_terms,
    label_width_pt,
    plot_multipage_dotplot,
    rotated_label_height_pt,
    significant_term_counts,
    term_display_names,
    variant_heatmap_matrix,
    wrap_term_labels,
)

COLUMNS = ["Cluster", "namespace", "term_id", "term", "p_fdr", "query_fraction"]


def _enrichment(rows: list[list]) -> pd.DataFrame:
    """Build a filtered-GO frame with the columns the plotting helpers read."""
    return pd.DataFrame(rows, columns=pd.Index(COLUMNS))


def _two_cluster_frame() -> pd.DataFrame:
    return _enrichment(
        [
            [1, "BP", "GO:1", "process A", 1e-5, 0.10],
            [1, "BP", "GO:2", "process B", 1e-3, 0.20],
            [1, "CC", "GO:3", "component C", 1e-2, 0.30],
            [2, "BP", "GO:2", "process B", 1e-6, 0.25],
            [2, "CC", "GO:4", "component D", 1e-4, 0.15],
        ]
    )


def test_dotplot_terms_takes_the_union_of_per_cluster_tops():
    """Two terms per cluster -> the union of both clusters' top two."""
    terms = dotplot_terms(_two_cluster_frame(), top_terms_per_cluster=2)
    assert set(terms["term_id"]) == {"GO:1", "GO:2", "GO:4"}


def test_dotplot_terms_orders_by_home_cluster_then_namespace():
    """Rows group by the cluster where each term is strongest; namespace breaks ties."""
    terms = dotplot_terms(_two_cluster_frame(), top_terms_per_cluster=2)
    assert list(terms["term_id"]) == ["GO:1", "GO:2", "GO:4"]
    assert list(terms["home_cluster"]) == [1, 2, 2]


def test_dotplot_matrix_maps_rows_and_colours():
    """Every selected row carries its term row index and a -log10(FDR) value."""
    enrichment = _two_cluster_frame()
    terms = dotplot_terms(enrichment, top_terms_per_cluster=2)
    matrix = dotplot_matrix(enrichment, terms)

    assert len(matrix) == 4  # (cluster, term) pairs kept from the selected terms
    assert matrix["row"].max() == len(terms) - 1
    strongest = matrix.loc[matrix["term_id"] == "GO:2", "neg_log10_fdr"].max()
    assert strongest == pytest.approx(6.0)


def test_dotplot_plot_frame_is_sparse_and_keeps_term_order():
    """cns.dotplot gets one row per tested cell, with the term axis in home-cluster order."""
    enrichment = _two_cluster_frame()
    terms = dotplot_terms(enrichment, top_terms_per_cluster=2)
    frame = dotplot_plot_frame(enrichment, terms)

    assert list(frame.columns) == [
        "Cluster",
        "term",
        DOTPLOT_COLOR_COLUMN,
        DOTPLOT_SIZE_COLUMN,
    ]
    assert len(frame) == 4  # 3 terms x 2 clusters = 6 cells, only the 4 tested ones
    assert list(frame["term"].cat.categories) == [
        "process A",
        "process B",
        "component D",
    ]
    assert set(frame["Cluster"]) == {"1", "2"}


def test_dotplot_plot_frame_orders_clusters_numerically():
    """Cluster order is numeric, so cluster 10 follows cluster 9 instead of cluster 1."""
    enrichment = _enrichment(
        [
            [cluster, "BP", f"GO:{cluster}", f"process {cluster}", 1e-3, 0.1]
            for cluster in range(1, 11)
        ]
    )
    terms = dotplot_terms(enrichment, top_terms_per_cluster=1)
    frame = dotplot_plot_frame(enrichment, terms)

    assert list(frame["Cluster"].cat.categories) == [str(cluster) for cluster in range(1, 11)]


def test_variant_heatmap_leaves_unseen_cells_empty():
    """A term absent from a variant stays NaN rather than becoming a zero."""
    first = _two_cluster_frame()
    second = _enrichment([[1, "BP", "GO:1", "process A", 1e-8, 0.10]])
    matrix = variant_heatmap_matrix({"first": first, "second": second}, top_terms=2)

    assert pd.isna(matrix.loc["GO:2", "second"])
    assert matrix.loc["GO:1", "second"] == pytest.approx(8.0)


def test_significant_term_counts_counts_per_cluster_and_variant():
    """Counts are per (variant, cluster) and zero-filled where a cluster has none."""
    counts = significant_term_counts(
        {
            "first": _two_cluster_frame(),
            "second": _enrichment([[1, "BP", "GO:1", "a", 0.5, 0.1]]),
        },
        fdr_threshold=1e-2,
    )
    assert counts.loc[1, "first"] == 2
    assert counts.loc[2, "first"] == 2
    assert counts.loc[1, "second"] == 0


def test_term_display_names_maps_every_seen_term():
    """The name map covers terms from both variants."""
    names = term_display_names({"first": _two_cluster_frame(), "second": _two_cluster_frame()})
    assert names["GO:4"] == "component D"


def test_label_width_pt_measures_the_longest_name():
    """The canvas reserves room for the widest label, so the longest name must win."""
    short = label_width_pt(pd.Series(["protein transport", "ribosome"]))
    long = label_width_pt(
        pd.Series(["protein transport", "positive regulation of gene expression"])
    )
    assert long > short > 0


def test_rotated_label_height_pt_collapses_to_one_line_at_zero_degrees():
    """Unrotated, a label band is one tick line tall; the sine/cosine terms must not swap."""
    names = pd.Series(["kmeans_merge9_manual"])
    assert rotated_label_height_pt(names, 0) == pytest.approx(
        rotated_label_height_pt(pd.Series(["x"]), 0)
    )
    assert rotated_label_height_pt(names, 90) == pytest.approx(label_width_pt(names))


def test_dotplot_terms_without_cap_keeps_every_term():
    """Omitting top_terms_per_cluster keeps every unique term across all clusters."""
    terms = dotplot_terms(_two_cluster_frame(), top_terms_per_cluster=None)
    assert set(terms["term_id"]) == {"GO:1", "GO:2", "GO:3", "GO:4"}


def test_disambiguate_and_wrap_term_labels_avoid_collisions():
    """Duplicate term names get unique tags and long names wrap cleanly per line."""
    frame = _enrichment(
        [
            [1, "kegg_brite", "spo1:A > Eukaryotes > Large subunit", "Large subunit", 1e-4, 0.2],
            [1, "kegg_brite", "spo1:A > Mitochondria > Large subunit", "Large subunit", 1e-3, 0.1],
            [1, "kegg_brite", "spo2", "Ribosome", 1e-5, 0.3],
        ]
    )
    labels = disambiguate_term_labels(frame)
    assert labels["spo2"] == "Ribosome"
    assert labels["spo1:A > Eukaryotes > Large subunit"] == "Large subunit [Eukaryotes]"
    assert labels["spo1:A > Mitochondria > Large subunit"] == "Large subunit [Mitochondria]"

    long_name = "alpha beta gamma delta epsilon zeta eta theta iota kappa lambda mu"
    wrapped = wrap_term_labels([long_name], width=30)
    assert "\n" in wrapped[0]
    assert label_width_pt(wrapped) < label_width_pt([long_name])


def test_plot_multipage_dotplot_writes_one_page_per_namespace(tmp_path):
    """plot_multipage_dotplot emits a multi-page PDF separated by namespace + page-1 PNG."""
    stem = tmp_path / "multi_dotplot"
    pages = plot_multipage_dotplot(_two_cluster_frame(), stem, title_prefix="grid9")
    assert pages == 2
    assert (tmp_path / "multi_dotplot.pdf").exists()
    assert (tmp_path / "multi_dotplot.review.png").exists()


def test_render_dotplot_figure_caps_dot_size_on_sparse_namespaces():
    """Sparse-cluster namespaces must not inflate dots past one row pitch."""
    frame = _two_cluster_frame()
    ns_df = frame[frame["namespace"] == "BP"]
    terms = dotplot_terms(ns_df)
    figure = _render_dotplot_figure(ns_df, terms, title="sparse")
    try:
        legends = [legend for ax in figure.axes for legend in ax.findobj(match=Legend)]
        max_handle_size = max(
            float(handle.get_markersize())
            for legend in legends
            for handle in legend.legend_handles
            if isinstance(handle, Line2D)
        )
        assert max_handle_size <= _tick_font_pt() + DOTPLOT_ROW_GUTTER_PT + 1e-6
    finally:
        plt.close(figure)


def test_dotplot_row_pitch_stays_compact_for_single_and_isolated_wrapped_rows():
    """Single-line dotplots use compact 30% gutter and avoid full 2x inflation for rare wraps."""
    compact_pitch = _dotplot_row_pitch_pt(["short term A", "short term B"])
    assert compact_pitch == pytest.approx(_tick_font_pt() + DOTPLOT_ROW_GUTTER_PT)
    assert compact_pitch < _row_pitch_pt()

    isolated_wrap = _dotplot_row_pitch_pt(["line 1", "line 1\nline 2", "line 1"])
    adjacent_wraps = _dotplot_row_pitch_pt(["line 1\nline 2", "line 1\nline 2"])
    assert isolated_wrap < adjacent_wraps


def test_dotplot_terms_keeps_input_order_within_home_cluster():
    """Dedup writes HC order; dotplot_terms must not re-sort within a home cluster."""
    frame = _enrichment(
        [
            [1, "CC", "GO:3", "component C", 1e-4, 0.2],
            [1, "BP", "GO:1", "process A", 1e-5, 0.1],
        ]
    )
    terms = dotplot_terms(frame, top_terms_per_cluster=None)
    assert list(terms["term_id"]) == ["GO:3", "GO:1"]
