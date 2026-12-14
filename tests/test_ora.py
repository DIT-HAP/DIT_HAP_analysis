"""Tests for the source-agnostic full-universe over-representation core."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import pytest
from workflow.src.enrichment.ora import GeneTermCol, OraCol, over_representation


def _gene_terms(rows: list[tuple[str, str, str]]) -> pd.DataFrame:
    """Build a gene-term long table from (gene, term_id, term) triples."""
    return pd.DataFrame(rows, columns=list(GeneTermCol))


def _term_rows(gene_prefix: str, gene_count: int, term_id: str, term: str) -> list[tuple]:
    """One row per gene of a single term, named ``{gene_prefix}{i}``."""
    return [(f"{gene_prefix}{i}", term_id, term) for i in range(gene_count)]


def test_hand_computed_two_by_two_table():
    """N=100, K=10, n=20, k=4 reproduces exact one-sided p and unified effect metrics."""
    gene_terms = _gene_terms(
        [*_term_rows("G", 10, "T1", "Term one"), *_term_rows("H", 90, "T2", "Term two")]
    )
    background = [f"G{i}" for i in range(10)] + [f"H{i}" for i in range(90)]
    query = [f"G{i}" for i in range(4)] + [f"H{i}" for i in range(16)]
    result = over_representation(gene_terms, query, background)

    row = result.loc[result[OraCol.TERM_ID] == "T1"].iloc[0]
    assert row[OraCol.P_UNCORRECTED] == pytest.approx(0.10957185)
    assert row[OraCol.P_FDR] == pytest.approx(2 * 0.10957185)  # BH over 2 tested terms
    assert row[OraCol.QUERY_FRACTION] == pytest.approx(4 / 20)
    assert row[OraCol.TERM_COVERAGE] == pytest.approx(0.4)
    assert row[OraCol.FOLD_ENRICHMENT] == pytest.approx(2.0)
    assert row[OraCol.ODDS_RATIO] == pytest.approx(4 * 74 / (16 * 6))
    assert (row[OraCol.STUDY_COUNT], row[OraCol.STUDY_N]) == (4, 20)
    assert (row[OraCol.POP_COUNT], row[OraCol.POP_N]) == (10, 100)
    assert (row[OraCol.RATIO_IN_STUDY], row[OraCol.RATIO_IN_POP]) == ("4/20", "10/100")
    assert row[OraCol.STUDY_ITEMS] == "G0,G1,G2,G3"
    assert row[OraCol.POP_ITEMS] == ",".join(f"G{i}" for i in range(10))


def test_full_background_universe_includes_unannotated_genes_and_maps_names():
    """pop_n and study_n use all background genes, while study_items/pop_items map to gene names."""
    gene_terms = _gene_terms([("SPAC1", "T1", "Term one"), ("SPBC1", "T1", "Term one")])
    background = ["SPAC1", "SPBC1", "SPCC_UNANNOTATED_1", "SPCC_UNANNOTATED_2"]
    query = ["SPAC1", "SPCC_UNANNOTATED_1", "OUTSIDE_BG"]
    gene_names = {"SPAC1": "rad21", "SPBC1": "cdc2"}

    result = over_representation(gene_terms, query, background, gene_names=gene_names)
    row = result.iloc[0]
    assert (row[OraCol.STUDY_COUNT], row[OraCol.STUDY_N]) == (1, 2)
    assert (row[OraCol.POP_COUNT], row[OraCol.POP_N]) == (2, 4)
    assert row[OraCol.STUDY_ITEMS] == "rad21"
    assert row[OraCol.POP_ITEMS] == "cdc2,rad21"


def test_duplicate_rows_do_not_inflate_the_overlap():
    """A gene listed twice under one term is counted once."""
    gene_terms = _gene_terms(
        [("A", "T1", "Term one"), ("A", "T1", "Term one"), ("B", "T1", "Term one")]
    )
    row = over_representation(gene_terms, ["A"], ["A", "B"]).iloc[0]
    assert (row[OraCol.STUDY_COUNT], row[OraCol.POP_COUNT]) == (1, 2)


def test_terms_without_query_genes_are_not_tested():
    """A term no query gene belongs to has no p-value, and BH sees only the tested terms."""
    gene_terms = _gene_terms(
        [("A", "T1", "Term one"), ("B", "T2", "Term two"), ("C", "T2", "Term two")]
    )
    result = over_representation(gene_terms, ["A"], ["A", "B", "C"])
    assert list(result[OraCol.TERM_ID]) == ["T1"]
    assert result[OraCol.P_FDR].iloc[0] == result[OraCol.P_UNCORRECTED].iloc[0]


def test_zero_cell_uses_haldane_anscombe_instead_of_inf():
    """When every term gene is in query (c=0), Haldane-Anscombe +0.5 returns a finite OR."""
    gene_terms = _gene_terms(
        [*_term_rows("T", 5, "T1", "Term one"), *_term_rows("U", 10, "T2", "Term two")]
    )
    query = [f"T{i}" for i in range(5)] + [f"U{i}" for i in range(5)]
    background = [f"T{i}" for i in range(5)] + [f"U{i}" for i in range(10)]
    result = over_representation(gene_terms, query, background)
    row = result.loc[result[OraCol.TERM_ID] == "T1"].iloc[0]
    expected_or = (5.5 * 5.5) / (5.5 * 0.5)  # a=5, b=5, c=0, d=5 + 0.5 shift
    assert row[OraCol.ODDS_RATIO] == pytest.approx(expected_or)
    assert pd.notna(row[OraCol.ODDS_RATIO])


def test_empty_query_returns_the_result_schema():
    """A query with no background genes tests nothing but preserves RESULT_COLUMNS."""
    gene_terms = _gene_terms(_term_rows("G", 3, "T1", "Term one"))
    empty = over_representation(gene_terms, [], [f"G{i}" for i in range(3)])
    assert empty.empty
    assert list(empty.columns) == list(OraCol)
