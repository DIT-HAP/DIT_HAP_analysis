"""Tests for STRING network enrichment: cache logic, namespace recovery, and schema."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import pytest
from workflow.src.enrichment.network import (
    _cache_key,
    _cache_load,
    _cache_store,
    backfill_string_namespaces,
    format_string_enrichment_results,
    stringdb_enrichment,
)


def test_cache_key_is_deterministic_and_order_independent_per_arg():
    """Same parts -> same key; different parts -> different key."""
    assert _cache_key("string", "a,b", "c") == _cache_key("string", "a,b", "c")
    assert _cache_key("string", "a,b", "c") != _cache_key("string", "b,a", "c")


def test_cache_store_and_load_roundtrip(tmp_path):
    """A stored DataFrame is returned verbatim on the next load."""
    df = pd.DataFrame({"term_id": ["GO:1"], "p_fdr": [0.01]})
    _cache_store(tmp_path, "k1", df)
    loaded = _cache_load(tmp_path, "k1")
    pd.testing.assert_frame_equal(loaded, df)


def test_cache_load_miss_returns_none(tmp_path):
    """A missing key or disabled cache returns None."""
    assert _cache_load(tmp_path, "absent") is None
    assert _cache_load(None, "any") is None


def test_stringdb_enrichment_uses_cache_without_network(tmp_path):
    """A pre-seeded cache entry short-circuits the API call entirely."""
    query = ["SPAC1", "SPAC2"]
    bg = ["SPAC1", "SPAC2", "SPBC1"]
    key = _cache_key("string", ",".join(sorted(query)), ",".join(sorted(bg)))
    seeded = pd.DataFrame({"term_id": ["GO:X"], "namespace": ["KEGG Pathways"], "p_fdr": [0.001]})
    _cache_store(tmp_path, key, seeded)

    result = stringdb_enrichment(query, bg, cache_dir=tmp_path)
    pd.testing.assert_frame_equal(result, seeded)


def test_format_string_enrichment_maps_namespaces_and_unified_metrics():
    """STRING results map categories (including FYPO/Pfam/unknown) and emit unified metrics."""
    raw = pd.DataFrame(
        {
            "term": ["KEGG:1", "FYPO:0001", "PF00118", "CUSTOM:9"],
            "category": ["KEGG", "FYPO", "Pfam", "NewSource"],
            "description": ["Ribosome", "Inviable", "Chaperonin", "Custom"],
            "p_value": [0.001, 0.002, 0.003, 0.004],
            "fdr": [0.01, 0.02, 0.03, 0.04],
            "number_of_genes": [5, 4, 2, 1],
            "number_of_genes_in_background": [50, 20, 5, 10],
            "preferredNames": ["e,d,c,b,a", "a,b,c,d", "a,b", "a"],
        }
    )
    query = [f"g{i}" for i in range(10)]
    bg = [f"g{i}" for i in range(100)]
    out = format_string_enrichment_results(raw, query, bg)

    assert list(out["namespace"]) == [
        "KEGG Pathways",
        "Fission Yeast Phenotype Ontology (FYPO)",
        "Protein Domains (Pfam)",
        "NewSource",
    ]
    assert out["study_n"].iloc[0] == 10
    assert out["pop_n"].iloc[0] == 100
    assert out["query_fraction"].iloc[0] == pytest.approx(0.5)
    assert out["term_coverage"].iloc[0] == pytest.approx(0.1)
    assert out["fold_enrichment"].iloc[0] == pytest.approx((5 / 10) / (50 / 100))
    assert out["study_items"].iloc[0] == "a,b,c,d,e"
    assert "gene_ratio" not in out.columns
    assert "odds_ratio" in out.columns


def test_backfill_string_namespaces_recovers_fypo_and_pfam():
    """Legacy cached STRING frames with NaN namespaces are deterministically recovered."""
    df = pd.DataFrame(
        {
            "Cluster": [1, 1, 1, 1],
            "term_id": ["GO:0001", "FYPO:0002061", "PF00118", "UNKNOWN:1"],
            "namespace": ["Biological Process (Gene Ontology)", None, None, None],
        }
    )
    repaired = backfill_string_namespaces(df)
    assert list(repaired["namespace"]) == [
        "Biological Process (Gene Ontology)",
        "Fission Yeast Phenotype Ontology (FYPO)",
        "Protein Domains (Pfam)",
        "STRING Other",
    ]
