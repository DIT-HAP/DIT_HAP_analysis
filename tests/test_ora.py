"""Tests for the source-agnostic over-representation core."""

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
    """N=100, K=10, n=20, k=4 reproduces the closed-form one-sided p and effect sizes."""
    # Every background gene is annotated (T1 = G0..G9, T2 = the other 90), so the
    # universe is all 100 and the table is the textbook N=100, K=10, n=20, k=4.
    gene_terms = _gene_terms(
        [*_term_rows("G", 10, "T1", "Term one"), *_term_rows("H", 90, "T2", "Term two")]
    )
    background = [f"G{i}" for i in range(10)] + [f"H{i}" for i in range(90)]
    query = [f"G{i}" for i in range(4)] + [f"H{i}" for i in range(16)]
    result = over_representation(gene_terms, query, background)

    row = result.loc[result[OraCol.TERM_ID] == "T1"].iloc[0]
    assert row[OraCol.P_UNCORRECTED] == pytest.approx(0.10957185)
    assert row[OraCol.P_FDR] == pytest.approx(2 * 0.10957185)  # BH over the 2 tested terms
    assert row[OraCol.FOLD_ENRICHMENT] == pytest.approx(2.0)
    assert row[OraCol.RICH_FACTOR] == pytest.approx(0.4)
    assert row[OraCol.ODDS_RATIO] == pytest.approx(4 * 74 / (16 * 6))
    assert (row[OraCol.STUDY_COUNT], row[OraCol.STUDY_N]) == (4, 20)
    assert (row[OraCol.POP_COUNT], row[OraCol.POP_N]) == (10, 100)
    assert row[OraCol.STUDY_ITEMS] == "G0,G1,G2,G3"


def test_universe_is_restricted_to_annotated_background_genes():
    """Unannotated background genes leave pop_n, and query genes outside the universe drop out."""
    gene_terms = _gene_terms(_term_rows("G", 10, "T1", "Term one"))
    result = over_representation(gene_terms, ["G0", "G1", "OUTSIDE"], ["G0", "G1"])

    row = result.iloc[0]
    assert (row[OraCol.STUDY_N], row[OraCol.POP_N]) == (2, 2)
    assert row[OraCol.STUDY_COUNT] == 2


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


def test_zero_cell_gives_infinite_odds_ratio():
    """Every term gene in the query leaves no term-only cell, so the 2x2 odds ratio is inf."""
    gene_terms = _gene_terms(
        [*_term_rows("T", 5, "T1", "Term one"), *_term_rows("U", 10, "T2", "Term two")]
    )
    query = [f"T{i}" for i in range(5)] + [f"U{i}" for i in range(5)]
    background = [f"T{i}" for i in range(5)] + [f"U{i}" for i in range(10)]
    result = over_representation(gene_terms, query, background)
    assert result[OraCol.ODDS_RATIO].iloc[0] == float("inf")


def test_empty_query_returns_the_result_schema():
    """A query with no annotated gene tests nothing but still returns every result column."""
    gene_terms = _gene_terms(_term_rows("G", 3, "T1", "Term one"))
    empty = over_representation(gene_terms, [], [f"G{i}" for i in range(3)])
    assert empty.empty
    assert list(empty.columns) == list(OraCol)


def test_all_universe_draws_from_the_full_background_pool():
    """universe='all' counts every background gene toward N and n; K and k stay put."""
    gene_terms = _gene_terms(
        [("A", "T1", "Term one"), ("B", "T1", "Term one"), ("C", "T2", "Term two")]
    )
    background = [f"G{i}" for i in range(7)] + ["A", "B", "C"]  # 10 genes, 3 annotated
    query = ["A", "B", "G0"]

    annotated = over_representation(gene_terms, query, background).iloc[0]
    wide = over_representation(gene_terms, query, background, universe="all").iloc[0]

    assert (annotated[OraCol.POP_N], annotated[OraCol.STUDY_N]) == (3, 2)
    assert (wide[OraCol.POP_N], wide[OraCol.STUDY_N]) == (10, 3)
    # Term genes are annotated by construction, so K and k are universe-invariant.
    assert (annotated[OraCol.POP_COUNT], annotated[OraCol.STUDY_COUNT]) == (2, 2)
    assert (wide[OraCol.POP_COUNT], wide[OraCol.STUDY_COUNT]) == (2, 2)
    assert annotated[OraCol.P_UNCORRECTED] == pytest.approx(1 / 3)  # P(X>=2), N=3
    assert wide[OraCol.P_UNCORRECTED] == pytest.approx(8 / 120)  # P(X=2), N=10
    assert wide[OraCol.FOLD_ENRICHMENT] == pytest.approx((2 / 3) / (2 / 10))


def test_unknown_universe_is_rejected():
    """A universe outside ORA_UNIVERSES fails loudly instead of falling back."""
    gene_terms = _gene_terms([("A", "T1", "Term one")])
    with pytest.raises(ValueError, match="universe"):
        over_representation(gene_terms, ["A"], ["A"], universe="genome")
