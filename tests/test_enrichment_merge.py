"""Tests for merging enrichment sources before a cross-source dedup pass."""

import pandas as pd

from enrichment.deduplication import DedupParams, deduplicate_enrichment
from enrichment.merge import merge_enrichment_tables
from enrichment.schema import STANDARD_COLUMNS
from enrichment.standardize import standardize_enrichment_table


def _standardized(
    source: str,
    namespace: str,
    term_ids: list[str],
    genes: list[str],
    depth: list[int] | None = None,
) -> pd.DataFrame:
    raw = pd.DataFrame(
        {
            "Cluster": [1, 1],
            "namespace": [namespace, namespace],
            "term_id": term_ids,
            "term": [f"{term_id} name" for term_id in term_ids],
            "p_uncorrected": [0.005, 0.01],
            "p_fdr": [0.01, 0.02],
            "study_count": [3, 2],
            "study_n": [10, 10],
            "pop_count": [50, 40],
            "pop_n": [5000, 5000],
            "study_items": genes,
        }
    )
    if depth is not None:
        raw["depth"] = depth
    return standardize_enrichment_table(raw, source=source)


def test_merge_keeps_every_row_and_fills_missing_depth():
    """Sources without a depth column join safely; rows and provenance survive."""
    go = _standardized("go", "BP", ["GO:1", "GO:2"], ["a,b,c", "a,b"], depth=[2, 3])
    kegg = _standardized("kegg_pathway", "kegg_pathway", ["sce1", "sce2"], ["d,e", "d"])
    merged = merge_enrichment_tables([go, kegg])

    assert len(merged) == 4
    assert set(merged["source"]) == {"go", "kegg_pathway"}
    assert merged.loc[merged["source"] == "kegg_pathway", "depth"].eq(0).all()
    assert list(merged.columns[: len(STANDARD_COLUMNS)]) == list(STANDARD_COLUMNS)


def test_pooled_dedup_collapses_identical_gene_sets_across_sources():
    """Two sources reporting the same gene set collapse into one representative family."""
    go = _standardized("go", "BP", ["GO:1", "GO:2"], ["a,b,c", "x,y"])
    fypo = _standardized("fypo", "fission_yeast_phenotype", ["FYPO:1", "FYPO:2"], ["a,b,c", "x,y"])
    params = DedupParams(
        jaccard_threshold=0.65,
        linkage="complete",
        overlap_min=0.8,
        ratio_min=0.2,
        scope="pooled",
        rep_mode="balanced",
    )

    annotated = deduplicate_enrichment(merge_enrichment_tables([go, fypo]), params)
    representatives = annotated.loc[annotated["is_representative"]]

    assert len(representatives) == 2
    for _, family in annotated.groupby("signal_family"):
        assert set(family["source"]) == {"go", "fypo"}
