"""
Enrichment Table Schema
=======================

Column names and required-column sets for the two tables the enrichment stage
reads and writes. Kept dependency-free (standard library only) so the plotting
scripts can import it in the cnsplots environment without pulling goatools in
through ``cluster_enrichment``.

Two spellings cross the boundary and both live here: ``final_clusters.tsv``
carries the lower-case ``cluster`` id, while every enrichment result frame
carries the capitalised ``Cluster`` column that the concat helpers add.
"""

# =============================================================================
# IMPORTS
# =============================================================================
from enum import StrEnum

# =============================================================================
# COLUMN CONTRACTS
# =============================================================================


class ClusterCol(StrEnum):
    """Columns read from the curated ``final_clusters.tsv``."""

    GENE_ID = "Systematic ID"
    CLUSTER = "cluster"


class EnrichmentCol(StrEnum):
    """Unified column names across GO/FYPO/MONDO, KEGG, and STRING enrichment frames."""

    CLUSTER = "Cluster"
    SOURCE = "source"
    NAMESPACE = "namespace"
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
    LEVEL = "level"
    DEPTH = "depth"
    DEFN = "defn"


# Validated once at each script's I/O boundary.
FINAL_CLUSTER_COLUMNS = [ClusterCol.GENE_ID, ClusterCol.CLUSTER]

ENRICHMENT_COLUMNS = [
    EnrichmentCol.CLUSTER,
    EnrichmentCol.NAMESPACE,
    EnrichmentCol.TERM_ID,
    EnrichmentCol.TERM,
    EnrichmentCol.P_FDR,
    EnrichmentCol.QUERY_FRACTION,
]

GO_FILTER_COLUMNS = [
    EnrichmentCol.CLUSTER,
    EnrichmentCol.NAMESPACE,
    EnrichmentCol.TERM_ID,
    EnrichmentCol.POP_COUNT,
]

# Minimal input contract required by finalize_enrichment to standardize any enrichment source.
FINALIZE_INPUT_COLUMNS = [
    EnrichmentCol.CLUSTER,
    EnrichmentCol.NAMESPACE,
    EnrichmentCol.TERM_ID,
    EnrichmentCol.TERM,
    EnrichmentCol.P_UNCORRECTED,
    EnrichmentCol.P_FDR,
    EnrichmentCol.STUDY_COUNT,
    EnrichmentCol.STUDY_N,
    EnrichmentCol.POP_COUNT,
    EnrichmentCol.POP_N,
    EnrichmentCol.STUDY_ITEMS,
]

# Canonical leading columns emitted by finalize_enrichment across every source.
STANDARD_COLUMNS = [
    EnrichmentCol.CLUSTER,
    EnrichmentCol.SOURCE,
    EnrichmentCol.NAMESPACE,
    EnrichmentCol.TERM_ID,
    EnrichmentCol.TERM,
    EnrichmentCol.P_UNCORRECTED,
    EnrichmentCol.P_FDR,
    EnrichmentCol.QUERY_FRACTION,
    EnrichmentCol.TERM_COVERAGE,
    EnrichmentCol.FOLD_ENRICHMENT,
    EnrichmentCol.ODDS_RATIO,
    EnrichmentCol.STUDY_COUNT,
    EnrichmentCol.STUDY_N,
    EnrichmentCol.POP_COUNT,
    EnrichmentCol.POP_N,
    EnrichmentCol.RATIO_IN_STUDY,
    EnrichmentCol.RATIO_IN_POP,
    EnrichmentCol.STUDY_ITEMS,
]

# Optional source-specific trailing columns kept when present (pop_items in GO/FYPO/MONDO/KEGG;
# level/depth/defn in goatools outputs; absent in STRING without emitting blank columns).
OPTIONAL_SOURCE_COLUMNS = [
    EnrichmentCol.POP_ITEMS,
    EnrichmentCol.LEVEL,
    EnrichmentCol.DEPTH,
    EnrichmentCol.DEFN,
]

# Minimal contract for deduplicate_enrichment: works for GO, FYPO, MONDO, KEGG, and STRING
# (pop_items and depth are optional and fall back to pop_count and 0 when absent).
DEDUP_REQUIRED_COLUMNS = [
    EnrichmentCol.CLUSTER,
    EnrichmentCol.NAMESPACE,
    EnrichmentCol.TERM_ID,
    EnrichmentCol.TERM,
    EnrichmentCol.P_FDR,
    EnrichmentCol.FOLD_ENRICHMENT,
    EnrichmentCol.STUDY_ITEMS,
    EnrichmentCol.POP_COUNT,
]
