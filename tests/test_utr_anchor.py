"""Tests for the GFF3-TSS anchor analysis logic."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from workflow.src.utr.anchor import (
    STOP_ANCHORS,
    aggregate_bins,
    assign_sites,
    build_control_values,
    build_genes,
    build_points,
    filter_points,
    gene_dr_table,
    make_bin_table,
    select_control,
    select_genes,
    select_stratum,
    stop_points,
    summarise_bins,
    window_points,
)


def _tss_frame() -> pd.DataFrame:
    """Two plus-strand UTR genes, two plus-strand TSS-only genes, one minus-strand UTR gene."""
    return pd.DataFrame(
        {
            "Systematic ID": ["SPAC1.01", "SPAC1.02", "SPAC1.03", "SPAC1.04", "SPAC2.01"],
            "Gene": ["alpha", "beta", "gamma", "delta", None],
            "Chr": ["I", "I", "II", "I", "II"],
            "Strand": ["+", "+", "-", "+", "+"],
            "TSS_coordinate": [1000, 3000, 9000, 3060, 5000],
            "Start_codon_coordinate": [1200, 3000, 8800, 3060, 5000],
            "Stop_codon_coordinate": [1500, 3300, 8500, 3360, np.nan],
            "Gene_type": ["protein_coding"] * 4 + ["lncRNA"],
        }
    )


def _gene_dr() -> pd.DataFrame:
    return gene_dr_table(
        pd.DataFrame(
            {
                "Systematic ID": ["SPAC1.01", "SPAC1.02", "SPAC1.03", "SPAC1.04"],
                "DR": [-1.0, -0.8, -0.6, 0.1],
            }
        )
    )


def _sites_and_annotations() -> tuple[pd.DataFrame, pd.DataFrame]:
    sites = pd.DataFrame(
        {
            "Chr": ["I", "I", "I", "I", "II", "I"],
            "Coordinate": [1100, 1050, 1300, 3010, 8900, 5000],
            "DR": [0.8, 0.5, 0.6, 0.4, 0.7, 0.9],
        }
    )
    annotations = pd.DataFrame(
        {
            "Chr": ["I", "I", "I", "I", "II", "I"],
            "Coordinate": [1100, 1050, 1300, 3010, 8900, 5000],
            "annot_type": [
                "Coding gene",
                "Intergenic region",
                "Intergenic region",
                "Intergenic region",
                "Intergenic region",
                "Intergenic region",
            ],
            "annot_id": ["SPAC1.02", np.nan, np.nan, np.nan, np.nan, np.nan],
            "dist_stop": [10.0, np.nan, np.nan, np.nan, np.nan, np.nan],
        }
    )
    return sites, annotations


def test_build_genes_keeps_protein_coding_and_signs_utr() -> None:
    genes = build_genes(_tss_frame())

    assert list(genes["gene"]) == ["SPAC1.01", "SPAC1.02", "SPAC1.03", "SPAC1.04"]
    assert list(genes["L"]) == [200, 0, 200, 0]
    assert list(genes["sign"]) == [1, 1, -1, 1]
    assert genes.loc[genes["gene"] == "SPAC1.03", "utr_lo"].iloc[0] == 8800
    assert genes.loc[genes["gene"] == "SPAC1.03", "utr_hi"].iloc[0] == 9000
    assert genes.loc[genes["gene"] == "SPAC1.03", "STOP"].iloc[0] == 8500


def test_assign_sites_priority_and_ambiguity() -> None:
    genes = build_genes(_tss_frame())
    sites, annotations = _sites_and_annotations()

    assigned = assign_sites(sites, genes, annotations).set_index("Coordinate")

    assert assigned.loc[1100, "gene"] == "SPAC1.02"
    assert assigned.loc[1100, "assign_source"] == "coding_annotation"
    assert assigned.loc[1050, "gene"] == "SPAC1.01"
    assert assigned.loc[1050, "assign_source"] == "utr_interval"
    assert assigned.loc[1300, "gene"] == "SPAC1.01"
    assert assigned.loc[1300, "assign_source"] == "nearest_tss"
    assert assigned.loc[8900, "gene"] == "SPAC1.03"
    assert assigned.loc[3010, "ambiguous_tss"]
    # The site 2 kb from the nearest TSS falls outside the 500 bp assignment window.
    assert 5000 not in assigned.index


def test_build_points_adds_signed_landmark_distances() -> None:
    genes = build_genes(_tss_frame())
    sites, annotations = _sites_and_annotations()
    assigned = assign_sites(sites, genes, annotations)

    points = build_points(assigned, genes, _gene_dr()).set_index("Coordinate")

    assert points.loc[1050, "x_tss"] == 50
    assert points.loc[1050, "x_tata"] == 80
    assert points.loc[1050, "x_atg"] == -150
    assert points.loc[1050, "ratio"] == -0.5


def test_filter_points_drops_high_gene_dr_and_zero_utr() -> None:
    points = pd.DataFrame(
        {
            "gene": ["A", "B", "C"],
            "DR": [0.5, 0.5, 0.5],
            "DR_gene": [-1.0, -0.2, -1.0],
            "L": [200, 200, 0],
            "ratio": [-0.5, -2.5, -0.5],
        }
    )

    kept = filter_points(points)

    assert list(kept["gene"]) == ["A"]


def test_select_control_requires_same_gene_coding_annotation() -> None:
    points = pd.DataFrame(
        {
            "gene": ["A", "A", "A", "B"],
            "annot_type": ["Coding gene", "Coding gene", "Intergenic region", "Coding gene"],
            "annot_id": ["A", "B", "A", "B"],
            "dist_stop": [10.0, 10.0, 10.0, 4.0],
        }
    )

    control = select_control(points)

    assert len(control) == 1
    assert control["gene"].iloc[0] == "A"


def test_select_genes_applies_dr_and_utr_filters() -> None:
    selected = select_genes(build_genes(_tss_frame()), _gene_dr())

    assert list(selected["gene"]) == ["SPAC1.01", "SPAC1.03"]
    assert list(selected["DR_gene"]) == [-1.0, -0.6]


def test_stop_points_uses_the_downstream_window_on_both_strands() -> None:
    analysed = select_genes(build_genes(_tss_frame()), _gene_dr())
    sites = pd.DataFrame(
        {
            "Chr": ["I", "I", "I", "II", "II", "II"],
            "Coordinate": [1501, 1400, 1599, 8401, 8499, 8501],
            "DR": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        }
    )
    annotations = pd.DataFrame(
        {
            "Chr": ["I", "I", "I", "II", "II", "II"],
            "Coordinate": [1501, 1400, 1599, 8401, 8499, 8501],
            "annot_type": ["Intergenic region"] * 6,
            "annot_id": [np.nan] * 6,
            "dist_stop": [np.nan] * 6,
        }
    )

    stop = stop_points(sites, analysed, annotations).set_index("Coordinate")

    # SPAC1.01 stops at 1500 on +; SPAC1.03 stops at 8500 on -.
    assert stop.loc[1501, "x_stop"] == 1
    assert stop.loc[1599, "x_stop"] == 99
    assert stop.loc[8401, "x_stop"] == 99
    assert stop.loc[8499, "x_stop"] == 1
    assert stop.loc[8401, "gene"] == "SPAC1.03"
    assert stop.loc[1501, "ratio"] == -0.1
    assert stop["assign_source"].unique().tolist() == ["stop_downstream"]
    # 1400 is upstream of the stop; 8501 is beyond the 100 bp window.
    assert 1400 not in stop.index
    assert 8501 not in stop.index


def _points_for_bins() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Chr": ["I"] * 6,
            "Coordinate": range(6),
            "gene": ["A"] * 6,
            "L": [10.0] * 6,
            "x_tss": [-100.0, -1.0, 0.0, 24.9, 25.0, 100.0],
            "x_tata": [0.0] * 6,
            "x_atg": [0.0] * 6,
            "ratio": [1.0] * 6,
        }
    )


def test_make_bin_table_uses_left_closed_25bp_bins() -> None:
    bins = make_bin_table(_points_for_bins(), 0, 25)

    # The table has one row per (site, anchor); keep the TSS anchor's bin edges.
    tss = bins[bins["anchor"] == "TSS"].reset_index(drop=True)

    assert tss["bin_left"].tolist() == [-100, -25, 0, 0, 25]
    assert len(tss) == 5  # x_tss == 100 is outside [-100, 100)


def test_make_bin_table_accepts_a_single_anchor() -> None:
    points = _points_for_bins().assign(x_stop=[10.0, 30.0, 50.0, 74.0, 90.0, 99.0])

    bins = make_bin_table(points, 0, 25, STOP_ANCHORS)

    assert bins["anchor"].unique().tolist() == ["Stop"]
    assert bins["bin_left"].tolist() == [0, 25, 50, 50, 75, 75]


def test_select_stratum_is_left_closed() -> None:
    frame = pd.DataFrame({"L": [0.0, 24.9, 25.0], "gene": ["a", "b", "c"]})

    assert list(select_stratum(frame, 0, 25)["gene"]) == ["a", "b"]
    assert list(select_stratum(frame, 25, 50)["gene"]) == ["c"]


def test_window_points_keeps_any_landmark_window() -> None:
    points = pd.DataFrame(
        {
            "x_tss": [50.0, 150.0],
            "x_tata": [150.0, 150.0],
            "x_atg": [-50.0, -150.0],
        }
    )

    windowed = window_points(points)

    assert windowed["x_tss"].tolist() == [50.0]


def _raw_bins() -> pd.DataFrame:
    interval = pd.Interval(-25, 0, closed="left")
    return pd.DataFrame(
        {
            "stratum_low": [0, 0, 0],
            "stratum_high": [25, 25, 25],
            "anchor": ["TSS", "TSS", "TSS"],
            "bin": pd.Categorical([interval] * 3, categories=[interval]),
            "bin_left": [-25, -25, -25],
            "bin_right": [0, 0, 0],
            "bin_mid": [-12.5, -12.5, -12.5],
            "ratio": [1.0, 3.0, 5.0],
            "gene": ["A", "A", "B"],
            "n_insertions": [1, 1, 1],
        }
    )


def test_aggregate_bins_gene_mean_and_median() -> None:
    mean = aggregate_bins(_raw_bins(), "gene_mean").set_index("gene")
    median = aggregate_bins(_raw_bins(), "gene_median").set_index("gene")

    assert mean.loc["A", "ratio"] == 2.0
    assert mean.loc["A", "n_insertions"] == 2
    assert mean.loc["B", "ratio"] == 5.0
    assert median.loc["A", "ratio"] == 2.0


def test_build_control_values_adds_stratum_columns() -> None:
    control = pd.DataFrame(
        {"L": [10.0, 10.0, 300.0], "gene": ["A", "A", "B"], "ratio": [1.0, 3.0, 2.0]}
    )

    values = build_control_values(control, "gene_mean").set_index("gene")

    assert values.loc["A", "stratum_low"] == 0
    assert values.loc["A", "ratio"] == 2.0
    assert values.loc["B", "stratum_high"] == 5000


def test_summarise_bins_reports_sample_size_and_density() -> None:
    summary = summarise_bins(_raw_bins()).iloc[0]

    assert summary["n"] == 3
    assert summary["n_genes"] == 2
    assert summary["n_insertions"] == 3
    assert summary["max_insertions_per_gene"] == 2
    assert summary["median"] == 3.0
