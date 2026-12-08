"""
Generic Over-Representation Analysis
====================================

Source-agnostic one-sided over-representation for any gene-term long table.
The GO/FYPO/MONDO path goes through goatools (a DAG, count propagation, a
per-namespace FDR family); this module is the flat analogue for sources with no
hierarchy, such as the KEGG pathway and BRITE tables. It knows nothing about
ontology structure, so it never propagates counts and never tests the depleted
tail: one-sided Fisher is exactly the hypergeometric upper tail.

With k = query genes in the term, n = query size, K = term size, N = universe
size, all counted within the annotated background:

- ``p_uncorrected`` = P(X >= k) under X ~ Hypergeometric(N, K, n)
- ``p_fdr`` = Benjamini-Hochberg across the tested terms of this one query
- ``fold_enrichment`` = (k/n) / (K/N)
- ``rich_factor`` = k/K, the share of the term the query covers
- ``odds_ratio`` = ad/(bc) of the 2x2 table with no continuity correction, so a
  zero denominator cell gives ``inf`` and a 0/0 table gives ``NaN``

The ``universe`` argument picks the pool the random draw comes from:
``annotated`` (default) restricts N and n to background genes the annotation
table covers, while ``all`` draws from every background gene — the STRING-style
pool in which a cluster covering most of the background caps every fold
enrichment at N/n.

Input
-----
- A gene-term long table (one row per gene-term pair; duplicate pairs are
  dropped so they cannot inflate the overlap) with the columns in
  ``GENE_TERM_COLUMNS``.
- A query gene set and its background gene set.

Output
------
- One row per tested term, sorted by p-value, with the columns in
  ``RESULT_COLUMNS``. A term no query gene belongs to is not tested, so it
  carries no p-value.

Usage
-----
    from enrichment.ora import over_representation

    result = over_representation(gene_terms, cluster_genes, background_genes)
"""

# =============================================================================
# IMPORTS
# =============================================================================
# Standard library
from enum import StrEnum

# Third-party
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

# =============================================================================
# CONSTANTS & ENUMS
# =============================================================================


class GeneTermCol(StrEnum):
    """Columns of the input gene-term long table."""

    GENE_ID = "Systematic ID"
    TERM_ID = "term_id"
    TERM = "term"


class OraCol(StrEnum):
    """Columns of the enrichment result frame."""

    TERM_ID = "term_id"
    TERM = "term"
    P_UNCORRECTED = "p_uncorrected"
    P_FDR = "p_fdr"
    FOLD_ENRICHMENT = "fold_enrichment"
    RICH_FACTOR = "rich_factor"
    ODDS_RATIO = "odds_ratio"
    STUDY_COUNT = "study_count"
    STUDY_N = "study_n"
    POP_COUNT = "pop_count"
    POP_N = "pop_n"
    STUDY_ITEMS = "study_items"


GENE_TERM_COLUMNS = list(GeneTermCol)
RESULT_COLUMNS = list(OraCol)
ORA_UNIVERSES = ("annotated", "all")


# =============================================================================
# FUNCTIONAL CORE
# =============================================================================
def over_representation(
    gene_terms: pd.DataFrame,
    query_genes: list[str],
    background_genes: list[str],
    universe: str = "annotated",
) -> pd.DataFrame:
    """Test each term for one-sided enrichment of the query set against the chosen universe."""
    if universe not in ORA_UNIVERSES:
        raise ValueError(f"universe must be one of {ORA_UNIVERSES}, got {universe!r}")
    query_set = set(query_genes)
    background_set = set(background_genes)
    annotations = gene_terms[GENE_TERM_COLUMNS].drop_duplicates(
        [GeneTermCol.GENE_ID, GeneTermCol.TERM_ID]
    )
    annotations = annotations.loc[annotations[GeneTermCol.GENE_ID].isin(background_set)]
    # Term membership only exists where the annotation table has the gene, so K and k
    # are identical under both universes; only the pool sizes N and n move.
    annotated_genes = set(annotations[GeneTermCol.GENE_ID])
    pool_genes = background_set if universe == "all" else annotated_genes
    study_n = len(query_set & pool_genes)
    pop_n = len(pool_genes)

    population = annotations.groupby(GeneTermCol.TERM_ID).agg(
        term=(GeneTermCol.TERM, "first"), pop_count=(GeneTermCol.GENE_ID, "size")
    )
    study = (
        annotations.loc[annotations[GeneTermCol.GENE_ID].isin(query_set)]
        .groupby(GeneTermCol.TERM_ID)[GeneTermCol.GENE_ID]
        .agg(study_count="size", study_items=lambda genes: ",".join(sorted(genes)))
    )
    counts = population.join(study, how="inner")

    if counts.empty:
        return pd.DataFrame(columns=RESULT_COLUMNS)

    study_count = counts["study_count"]
    pop_count = counts["pop_count"]
    # The other three cells of the 2x2 table: query genes outside the term,
    # term genes outside the query, and annotated genes in neither.
    query_only = study_n - study_count
    term_only = pop_count - study_count
    neither = pop_n - pop_count - query_only
    p_values = hypergeom.sf(study_count - 1, pop_n, pop_count, study_n)

    result = counts.assign(
        **{
            OraCol.P_UNCORRECTED: p_values,
            OraCol.P_FDR: false_discovery_control(p_values, method="bh"),
            OraCol.FOLD_ENRICHMENT: (study_count / study_n) / (pop_count / pop_n),
            OraCol.RICH_FACTOR: study_count / pop_count,
            OraCol.ODDS_RATIO: study_count * neither / (query_only * term_only),
            OraCol.STUDY_N: study_n,
            OraCol.POP_N: pop_n,
        }
    )
    return (
        result.reset_index()[RESULT_COLUMNS]
        .sort_values(OraCol.P_UNCORRECTED)
        .reset_index(drop=True)
    )
