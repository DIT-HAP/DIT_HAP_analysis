"""
Generic Over-Representation Analysis
====================================

Source-agnostic one-sided over-representation for any gene-term long table.
The GO/FYPO/MONDO path goes through goatools (a DAG, count propagation, a
per-namespace FDR family); this module is the flat analogue for sources with no
hierarchy, such as the KEGG pathway and BRITE tables. It knows nothing about
ontology structure, so it never propagates counts and never tests the depleted
tail: one-sided Fisher is exactly the hypergeometric upper tail.

All tests evaluate against the full background gene set (matching GO, FYPO,
MONDO, and STRING): with k = query genes in the term, n = query size in the
background, M = term genes in the background, N = background size:

- ``p_uncorrected`` = P(X >= k) under X ~ Hypergeometric(N, M, n)
- ``p_fdr`` = Benjamini-Hochberg across the tested terms of this one query
- ``query_fraction``, ``term_coverage``, ``fold_enrichment``, ``odds_ratio``
  (Haldane-Anscombe corrected when any 2x2 cell is zero), ``ratio_in_study``,
  and ``ratio_in_pop`` are shared through ``enrichment.standardize``.

Input
-----
- A gene-term long table (one row per gene-term pair; duplicate pairs are
  dropped so they cannot inflate the overlap) with ``GENE_TERM_COLUMNS``.
- A query gene set, full background gene set, and optional ``gene_names`` map.

Output
------
- One row per tested term, sorted by p-value, with ``RESULT_COLUMNS`` including
  sorted comma-separated gene names in ``study_items`` and ``pop_items``.

Usage
-----
    from enrichment.ora import over_representation

    result = over_representation(gene_terms, cluster_genes, background_genes, gene_names=id2name)
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
from collections.abc import Mapping
from enum import StrEnum

import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

from enrichment.standardize import compute_enrichment_statistics

# =============================================================================
# 2. CONSTANTS & ENUMS
# =============================================================================


class GeneTermCol(StrEnum):
    """Columns of the input gene-term long table."""

    GENE_ID = "Systematic ID"
    TERM_ID = "term_id"
    TERM = "term"


class OraCol(StrEnum):
    """Columns of the flat over-representation result frame."""

    TERM_ID = "term_id"
    TERM = "term"
    P_UNCORRECTED = "p_uncorrected"
    P_FDR = "p_fdr"
    QUERY_FRACTION = "query_fraction"
    TERM_COVERAGE = "term_coverage"
    FOLD_ENRICHMENT = "fold_enrichment"
    ODDS_RATIO = "odds_ratio"
    STUDY_COUNT = "study_count"
    STUDY_N = "study_n"
    POP_COUNT = "pop_count"
    POP_N = "pop_n"
    RATIO_IN_STUDY = "ratio_in_study"
    RATIO_IN_POP = "ratio_in_pop"
    STUDY_ITEMS = "study_items"
    POP_ITEMS = "pop_items"


GENE_TERM_COLUMNS = list(GeneTermCol)
RESULT_COLUMNS = list(OraCol)


# =============================================================================
# 3. FUNCTIONAL CORE
# =============================================================================
def _join_gene_names(genes: pd.Series) -> str:
    """Join sorted unique gene display names for one term."""
    return ",".join(sorted({str(gene) for gene in genes}))


def over_representation(
    gene_terms: pd.DataFrame,
    query_genes: list[str],
    background_genes: list[str],
    gene_names: Mapping[str, str] | None = None,
) -> pd.DataFrame:
    """Test each term for one-sided enrichment against the full background gene set."""
    background_set = set(background_genes)
    query_set = set(query_genes) & background_set
    study_n = len(query_set)
    pop_n = len(background_set)

    annotations = gene_terms[GENE_TERM_COLUMNS].drop_duplicates(
        [GeneTermCol.GENE_ID, GeneTermCol.TERM_ID]
    )
    annotations = annotations.loc[annotations[GeneTermCol.GENE_ID].isin(background_set)].copy()
    if annotations.empty or study_n == 0:
        return pd.DataFrame(columns=RESULT_COLUMNS)

    gene_ids = annotations[GeneTermCol.GENE_ID].astype(str)
    annotations["_gene_label"] = (
        gene_ids.map(gene_names).fillna(gene_ids) if gene_names else gene_ids
    )

    population = annotations.groupby(GeneTermCol.TERM_ID).agg(
        term=(GeneTermCol.TERM, "first"),
        pop_count=(GeneTermCol.GENE_ID, "size"),
        pop_items=("_gene_label", _join_gene_names),
    )
    in_query = annotations[GeneTermCol.GENE_ID].isin(query_set)
    study = (
        annotations.loc[in_query]
        .groupby(GeneTermCol.TERM_ID)
        .agg(
            study_count=(GeneTermCol.GENE_ID, "size"),
            study_items=("_gene_label", _join_gene_names),
        )
    )
    counts = population.join(study, how="inner")

    if counts.empty:
        return pd.DataFrame(columns=RESULT_COLUMNS)

    p_values = hypergeom.sf(counts["study_count"] - 1, pop_n, counts["pop_count"], study_n)
    scored = counts.assign(
        **{
            OraCol.P_UNCORRECTED: p_values,
            OraCol.P_FDR: false_discovery_control(p_values, method="bh"),
            OraCol.STUDY_N: study_n,
            OraCol.POP_N: pop_n,
        }
    ).reset_index()

    with_stats = compute_enrichment_statistics(scored)
    return (
        with_stats[RESULT_COLUMNS]
        .sort_values(OraCol.P_UNCORRECTED, kind="stable")
        .reset_index(drop=True)
    )
