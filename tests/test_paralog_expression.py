"""Tests for the paralog-expression classification core."""

import pandas as pd
from workflow.src.paralog_expression.core import (
    NO_PARALOG,
    PARALOG_HIGH_EXPRESSION,
    PARALOG_LOW_EXPRESSION,
    build_paralog_groups,
    classify_paralog_members,
    genes_in_paralog_go_terms,
    term_class_frames,
)


def _expression(values: dict[str, float]) -> pd.Series:
    series = pd.Series(values, name="abundance")
    series.index.name = "gene_systematic_id"
    return series


def test_build_paralog_groups_collapses_chains_into_one_group():
    """A-B and B-C are one component, not two pairs."""
    pairs = pd.DataFrame(
        {
            "gene_systematic_id": ["A", "B"],
            "paralog_systematic_id": ["B", "C"],
        }
    )
    groups = build_paralog_groups(pairs)
    assert groups["paralog_group"].eq(0).all()
    assert sorted(groups["gene_systematic_id"]) == ["A", "B", "C"]


def test_classify_keeps_only_the_two_ends_of_a_multi_member_group():
    """The middle member of a 3-gene group stays unclassified."""
    pairs = pd.DataFrame({"gene_systematic_id": ["A", "B"], "paralog_systematic_id": ["B", "C"]})
    groups = build_paralog_groups(pairs)
    expression = _expression({"A": 5.0, "B": 3.0, "C": 1.0})

    classes = classify_paralog_members(groups, expression, {"A", "B", "C"})

    labelled = dict(zip(classes["gene_systematic_id"], classes["paralog_class"], strict=True))
    assert labelled == {"A": PARALOG_HIGH_EXPRESSION, "C": PARALOG_LOW_EXPRESSION}


def test_classify_calls_genes_absent_from_the_edge_list_no_paralog():
    """A universe gene with no Kim_Paralog edge is the no-paralog class."""
    pairs = pd.DataFrame({"gene_systematic_id": ["A"], "paralog_systematic_id": ["B"]})
    groups = build_paralog_groups(pairs)
    expression = _expression({"A": 5.0, "B": 1.0})

    classes = classify_paralog_members(groups, expression, {"A", "B", "SINGLETON"})

    labelled = dict(zip(classes["gene_systematic_id"], classes["paralog_class"], strict=True))
    assert labelled == {
        "A": PARALOG_HIGH_EXPRESSION,
        "B": PARALOG_LOW_EXPRESSION,
        "SINGLETON": NO_PARALOG,
    }
    assert classes.loc[classes["gene_systematic_id"] == "SINGLETON", "paralog_group"].isna().all()


def test_classify_drops_groups_with_only_one_measured_member():
    """One abundance measurement cannot define both ends of a pair."""
    pairs = pd.DataFrame({"gene_systematic_id": ["A"], "paralog_systematic_id": ["B"]})
    groups = build_paralog_groups(pairs)
    expression = _expression({"A": 5.0})

    classes = classify_paralog_members(groups, expression, {"A", "B"})

    assert classes.empty


def test_genes_in_paralog_go_terms_expands_every_hit_term():
    """Terms holding a paralog gene contribute all their members; others do not."""
    go_bp = pd.DataFrame(
        {
            "group_id": ["GO:1", "GO:1", "GO:2"],
            "Systematic ID": ["A", "SINGLETON", "UNRELATED"],
        }
    )
    universe = genes_in_paralog_go_terms([go_bp], {"A"})
    assert universe == {"A", "SINGLETON"}


def test_term_class_frames_keeps_only_complete_group_terms_with_both_ends():
    """A page needs a full paralog group and >=min genes in each paralog class."""
    group_members = pd.DataFrame(
        {
            "gene_systematic_id": ["A1", "B1", "A2", "B2", "A3", "B3"],
            "paralog_group": [0, 0, 1, 1, 2, 2],
        }
    )
    analysis = pd.DataFrame(
        {
            "gene_systematic_id": ["A1", "A2", "A3", "B1", "B2", "B3", "N1", "N2", "N3", "N4"],
            "paralog_class": [
                PARALOG_HIGH_EXPRESSION,
                PARALOG_HIGH_EXPRESSION,
                PARALOG_HIGH_EXPRESSION,
                PARALOG_LOW_EXPRESSION,
                PARALOG_LOW_EXPRESSION,
                PARALOG_LOW_EXPRESSION,
                NO_PARALOG,
                NO_PARALOG,
                NO_PARALOG,
                NO_PARALOG,
            ],
            "DR": [-0.1, -0.2, -0.3, -0.4, -0.5, -0.6, 0.0, 0.0, 0.0, 0.0],
        }
    )
    go_bp = pd.DataFrame(
        {
            "source": "go_bp",
            "group_id": ["GO:1"] * 7 + ["GO:2"] * 3 + ["GO:3"] * 4,
            "group_name": ["qualifies"] * 7 + ["too few lows"] * 3 + ["no full group"] * 4,
            "Systematic ID": [
                "A1",
                "A2",
                "A3",
                "B1",
                "B2",
                "B3",
                "N1",
                "A1",
                "B1",
                "B2",
                "A1",
                "A2",
                "A3",
                "N1",
            ],
        }
    )

    frames = term_class_frames([go_bp], group_members, analysis, min_paralog_per_class=3)

    assert [frame.group_id for frame in frames] == ["GO:1"]
    assert frames[0].group_name == "qualifies"
    assert len(frames[0].genes) == 7
