"""Tests for enrichment term redundancy reduction and unified 350 config contract."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "enrichment"))

from deduplicate_enrichment import DedupEnrichmentConfig, run
import pandas as pd
import pytest
import yaml

from enrichment.deduplication import (
    DedupParams,
    assign_family_parents,
    cluster_by_jaccard,
    deduplicate_enrichment,
    filter_by_pop_count,
    order_by_hierarchical_clustering,
    parse_gene_items,
    pick_representative,
)
from enrichment.schema import STANDARD_COLUMNS
from enrichment.standardize import standardize_enrichment_table


def _default_params(
    *,
    scope: str = "per_namespace",
    rep_mode: str = "balanced",
    force_representatives: tuple[str, ...] = (),
) -> DedupParams:
    return DedupParams(
        jaccard_threshold=0.65,
        linkage="complete",
        overlap_min=0.8,
        ratio_min=0.2,
        scope=scope,
        rep_mode=rep_mode,
        force_representatives=force_representatives,
    )


def test_config_analysis_yaml_unifies_350_and_dedup_params():
    """enrichment.pop_count_max and dedup params stay aligned with coherence in analysis.yaml."""
    cfg = yaml.safe_load(Path("config/analysis.yaml").read_text())
    assert cfg["enrichment"]["pop_count_max"] == 350
    assert cfg["coherence"]["max_term_genes"] == 350
    assert (
        cfg["enrichment"]["dedup"]["jaccard_threshold"]
        == cfg["coherence"]["dedup_jaccard_threshold"]
    )
    assert cfg["enrichment"]["dedup"]["linkage"] == cfg["coherence"]["dedup_linkage"]


def test_filter_by_pop_count_filters_only_when_requested():
    """GO/KEGG cap drops pop_count >= max and excluded namespaces; None leaves FYPO/MONDO intact."""
    df = pd.DataFrame(
        {
            "Cluster": [1, 1, 1],
            "namespace": ["BP", "MF", "BP"],
            "term_id": ["GO:1", "GO:2", "GO:3"],
            "pop_count": [100, 50, 350],
        }
    )
    filtered = filter_by_pop_count(df, pop_count_max=350, drop_namespaces=("MF",))
    assert list(filtered["term_id"]) == ["GO:1"]

    unfiltered = filter_by_pop_count(df, pop_count_max=None, drop_namespaces=())
    # Sorted deterministically by Cluster, namespace, term_id (BP before MF).
    assert list(unfiltered["term_id"]) == ["GO:1", "GO:3", "GO:2"]
    assert filter_by_pop_count(df.head(0), pop_count_max=350).empty


def test_parse_gene_items_handles_strings_and_missing():
    """Comma-separated gene lists parse cleanly; None/NaN/empty return empty sets."""
    assert parse_gene_items("rpl1, rpl2 , ") == {"rpl1", "rpl2"}
    assert parse_gene_items("") == set()
    assert parse_gene_items(None) == set()
    assert parse_gene_items(float("nan")) == set()


def test_cluster_by_jaccard_complete_prevents_single_linkage_chaining():
    """A~B >= thr and B~C >= thr with A~C < thr: single chains all three, complete separates C."""
    sets = [
        {"g1", "g2", "g3", "g4"},  # A
        {"g2", "g3", "g4", "g5"},  # B: Jaccard(A,B) = 3/5 = 0.60
        {"g3", "g4", "g5", "g6"},  # C: Jaccard(B,C) = 3/5 = 0.60, Jaccard(A,C) = 2/6 = 0.33
    ]
    single_labels = cluster_by_jaccard(sets, threshold=0.55, linkage_method="single")
    complete_labels = cluster_by_jaccard(sets, threshold=0.55, linkage_method="complete")
    assert len(set(single_labels)) == 1
    assert len(set(complete_labels)) == 2


def test_assign_family_parents_pop_ratio_guard_protects_specific_terms():
    """Specific terms do not collapse into huge unfiltered FYPO/MONDO umbrellas."""
    cluster_ids = ["c_small", "c_mid", "c_giant"]
    study_sets = {
        "c_small": {"g1", "g2", "g3", "g4"},
        "c_mid": {"g1", "g2", "g3", "g4", "g5"},
        "c_giant": {"g1", "g2", "g3", "g4", "g5", "g6"},
    }
    pop_sizes = {"c_small": 40, "c_mid": 80, "c_giant": 1500}
    roots = assign_family_parents(
        cluster_ids, study_sets, pop_sizes, overlap_min=0.8, ratio_min=0.2
    )
    assert roots["c_small"] == roots["c_mid"]  # 40/80 = 0.5 >= 0.2
    assert roots["c_giant"] != roots["c_small"]  # 80/1500 = 0.053 < 0.2


def test_deduplicate_enrichment_collapses_l1_and_l2_and_honors_forced():
    """Two-layer dedup collapses duplicates + parent containment while keeping disjoint signals."""
    df = pd.DataFrame(
        {
            "Cluster": [1, 1, 1, 1],
            "namespace": ["BP", "BP", "BP", "BP"],
            "term_id": ["GO:1", "GO:2", "GO:3", "GO:4"],
            "term": [
                "rRNA processing",
                "rRNA metabolic process",
                "ribosome biogenesis",
                "mitotic spindle assembly",
            ],
            "depth": [8, 7, 5, 6],
            "p_fdr": [1e-10, 1e-9, 1e-12, 1e-5],
            "fold_enrichment": [4.0, 4.5, 5.0, 2.0],
            "query_fraction": [0.20, 0.20, 0.30, 0.10],
            "study_count": [4, 4, 6, 3],
            "pop_count": [60, 65, 120, 40],
            "study_items": [
                "g1,g2,g3,g4",
                "g1,g2,g3,g4,g5",
                "g1,g2,g3,g4,g5,g6",
                "h1,h2,h3",
            ],
            "pop_items": [
                ",".join(f"p{i}" for i in range(60)),
                ",".join(f"p{i}" for i in range(65)),
                ",".join(f"p{i}" for i in range(120)),
                ",".join(f"q{i}" for i in range(40)),
            ],
        }
    )
    out = deduplicate_enrichment(df, _default_params())
    reps = out.loc[out["is_representative"]]
    assert len(reps) == 2
    assert set(reps["term_id"]) == {"GO:3", "GO:4"}
    assert set(reps["representative_source"]) == {"auto"}

    forced = deduplicate_enrichment(df, _default_params(force_representatives=("GO:2",)))
    forced_reps = forced.loc[forced["is_representative"]]
    assert set(forced_reps["term_id"]) == {"GO:2", "GO:4"}
    row_g2 = forced_reps.loc[forced_reps["term_id"] == "GO:2"].iloc[0]
    assert row_g2["representative_source"] == "forced"
    assert "ribosome biogenesis" in row_g2["collapsed_terms"]


def test_deduplicate_enrichment_works_without_pop_items_or_depth_for_kegg_string():
    """KEGG/STRING tables without pop_items or depth deduplicate cleanly via pop_count."""
    df = pd.DataFrame(
        {
            "Cluster": [1, 1, 1],
            "namespace": ["KEGG Pathways", "KEGG Pathways", "KEGG Pathways"],
            "term_id": ["sce03010", "sce03008", "sce00190"],
            "term": ["Ribosome", "Ribosome biogenesis in eukaryotes", "Oxidative phosphorylation"],
            "p_fdr": [1e-12, 1e-8, 1e-6],
            "fold_enrichment": [5.0, 4.0, 2.0],
            "query_fraction": [0.25, 0.20, 0.15],
            "study_count": [6, 5, 4],
            "pop_count": [120, 90, 50],
            "study_items": ["g1,g2,g3,g4,g5,g6", "g1,g2,g3,g4,g5", "x1,x2,x3,x4"],
        }
    )
    out = deduplicate_enrichment(df, _default_params())
    reps = out.loc[out["is_representative"]]
    assert set(reps["term_id"]) == {"sce03010", "sce00190"}


def test_pick_representative_balanced_prefers_concise_midsize_over_long_leaf():
    """On a close FDR near-tie, balanced breaks away from ultra-long hyper-narrow leaves."""
    pool = pd.DataFrame(
        {
            "term_id": ["GO:leaf", "GO:mid"],
            "term": [
                "mitotic recombination-dependent replication fork processing",
                "replication fork processing",
            ],
            "p_fdr": [1.4e-3, 2.8e-3],
            "fold_enrichment": [5.0, 5.0],
            "pop_count": [14, 33],
            "depth": [10, 8],
        }
    )
    assert pick_representative(pool, "p_fdr") == 0
    assert pick_representative(pool, "balanced") == 1


def test_dedup_enrichment_config_validate_and_cli_run(tmp_path):
    """DedupEnrichmentConfig validates inputs and run() writes both all and representative TSVs."""
    inp = tmp_path / "in.tsv"
    out_all = tmp_path / "all.tsv"
    out_reps = tmp_path / "reps.tsv"

    cfg_missing = DedupEnrichmentConfig(
        input_path=inp,
        output_all=out_all,
        output_representatives=out_reps,
        pop_count_max=350,
        drop_namespaces=(),
        params=_default_params(),
    )
    with pytest.raises(ValueError, match="Required input not found"):
        cfg_missing.validate()

    df = pd.DataFrame(
        {
            "Cluster": [1, 1, 1],
            "namespace": ["KEGG Pathways", "KEGG Pathways", "KEGG Pathways"],
            "term_id": ["k1", "k2", "k3"],
            "term": ["Pathway A", "Pathway A child", "Huge Metabolic Pathways"],
            "p_fdr": [1e-6, 1e-4, 1e-3],
            "fold_enrichment": [5.0, 4.0, 2.0],
            "query_fraction": [0.2, 0.15, 0.4],
            "study_count": [5, 4, 20],
            "pop_count": [80, 60, 580],
            "study_items": ["g1,g2,g3,g4,g5", "g1,g2,g3,g4", "g1,g2,x1,x2"],
        }
    )
    df.to_csv(inp, sep="\t", index=False)

    cfg_missing.validate()
    run(cfg_missing, df)
    written_all = pd.read_csv(out_all, sep="\t")
    written_reps = pd.read_csv(out_reps, sep="\t")
    assert len(written_all) == 2  # Huge Metabolic Pathways (580 >= 350) dropped
    assert list(written_reps["term_id"]) == ["k1"]


def test_standardize_enrichment_table_computes_metrics_and_preserves_optional_columns():
    """Standardized tables carry unified ratios, Haldane OR, and optional source columns."""
    raw_with_opt = pd.DataFrame(
        {
            "Cluster": [1, 1],
            "namespace": ["BP", "MF"],
            "term_id": ["GO:1", "GO:2"],
            "term": ["process A", "function B"],
            "p_uncorrected": [1e-6, 1e-4],
            "p_fdr": [1e-5, 0.20],
            "study_count": [5, 4],
            "study_n": [10, 10],
            "pop_count": [5, 400],  # row 1 has c=0 (zero term-only cell) -> finite Haldane OR
            "pop_n": [100, 1000],
            "study_items": ["g1,g2,g3,g4,g5", "x1,x2,x3,x4"],
            "pop_items": ["g1,g2,g3,g4,g5", "p1,p2"],
            "depth": [6, 3],
            "gene_ratio": [0.5, 0.4],
        }
    )
    full = standardize_enrichment_table(raw_with_opt, source="go", fdr_max=0.05)
    assert len(full) == 1
    assert list(full.columns) == [*STANDARD_COLUMNS, "pop_items", "depth"]
    assert "gene_ratio" not in full.columns
    assert full["query_fraction"].iloc[0] == pytest.approx(0.5)
    assert full["term_coverage"].iloc[0] == pytest.approx(1.0)
    assert full["fold_enrichment"].iloc[0] == pytest.approx((5 / 10) / (5 / 100))
    assert full["odds_ratio"].iloc[0] == pytest.approx((5.5 * 90.5) / (5.5 * 0.5))

    # When optional columns are absent (e.g. STRING), no dummy columns are synthesized.
    raw_string = raw_with_opt.drop(columns=["pop_items", "depth", "gene_ratio"])
    string_std = standardize_enrichment_table(raw_string, source="string")
    assert list(string_std.columns) == list(STANDARD_COLUMNS)
    assert len(string_std) == 2  # unfiltered when fdr_max/pop_count_max omitted


def test_deduplicate_enrichment_orders_each_cluster_by_study_item_hc():
    """Within a cluster, rows follow hierarchical clustering of representative study_items."""
    df = pd.DataFrame(
        {
            "Cluster": [1, 1, 1, 1],
            "namespace": ["BP"] * 4,
            "term_id": ["GO:1", "GO:2", "GO:3", "GO:4"],
            "term": ["alpha set", "alpha extension", "omega set", "omega extension"],
            "p_fdr": [1e-6, 1e-5, 1e-7, 1e-4],
            "fold_enrichment": [5.0, 5.0, 4.0, 4.0],
            "query_fraction": [0.2, 0.2, 0.2, 0.2],
            "study_count": [4, 4, 4, 4],
            "pop_count": [50, 50, 50, 50],
            "study_items": ["a,b,c,d", "a,b,c,e", "w,x,y,z", "w,x,y,q"],
        }
    )
    out = deduplicate_enrichment(df, _default_params(scope="pooled"))
    reps = out.loc[out["is_representative"]]
    ids = list(reps["term_id"])

    assert len(ids) == 4
    assert abs(ids.index("GO:1") - ids.index("GO:2")) == 1
    assert abs(ids.index("GO:3") - ids.index("GO:4")) == 1


def test_standardize_enrichment_table_drops_single_gene_study_sets():
    """Rows whose study set has only one gene (study_n <= 1) are dropped."""
    raw = pd.DataFrame(
        {
            "Cluster": [1, 1],
            "namespace": ["BP", "BP"],
            "term_id": ["GO:1", "GO:2"],
            "term": ["process A", "process B"],
            "p_uncorrected": [1e-6, 1e-6],
            "p_fdr": [1e-5, 1e-5],
            "study_count": [1, 2],
            "study_n": [1, 5],
            "pop_count": [10, 10],
            "pop_n": [100, 100],
            "study_items": ["g1", "g2,g3"],
        }
    )
    full = standardize_enrichment_table(raw, source="go")
    assert list(full["term_id"]) == ["GO:2"]


def test_deduplicate_enrichment_applies_leaf_order_in_the_right_direction():
    """Output order equals the HC leaf order (leaf index -> position, not its inverse)."""
    genes = ["g1,g2,g3,g4", "g1,g2,g3,g5", "g1,g2,g5,g6", "h1,h2,h3,h4", "h1,h2,h3,h5"]
    df = pd.DataFrame(
        {
            "Cluster": [1] * 5,
            "namespace": ["BP"] * 5,
            "term_id": ["GO:1", "GO:2", "GO:3", "GO:4", "GO:5"],
            "term": ["t1", "t2", "t3", "t4", "t5"],
            "p_fdr": [1e-6, 1e-5, 1e-4, 1e-7, 1e-8],
            "fold_enrichment": [5.0] * 5,
            "query_fraction": [0.2] * 5,
            "study_count": [4] * 5,
            "pop_count": [50] * 5,
            "study_items": genes,
        }
    )
    out = deduplicate_enrichment(df, _default_params(scope="pooled"))
    reps = out.loc[out["is_representative"]]
    leaf_order = order_by_hierarchical_clustering([parse_gene_items(g) for g in genes])
    expected = list(df["term_id"].iloc[leaf_order])
    assert list(reps["term_id"]) == expected


def test_pick_representative_balanced_prefers_higher_fold_enrichment():
    """With significance, size, and name length tied, the larger fold enrichment wins."""
    pool = pd.DataFrame(
        {
            "term_id": ["GO:a", "GO:b"],
            "term": ["process A", "process B"],
            "p_fdr": [1e-5, 1e-5],
            "pop_count": [50, 50],
            "fold_enrichment": [2.0, 8.0],
        }
    )
    assert pick_representative(pool, "balanced") == 1


def test_pick_representative_balanced_counts_term_id_in_brevity():
    """KEGG BRITE hierarchy can live in term_id, so brevity measures term + term_id."""
    pool = pd.DataFrame(
        {
            "term_id": [
                "short",
                "spo03009:A > B > C > D > E > F > G > H > I > J > K > L > M > N > O > P",
            ],
            "term": ["same name", "same name"],
            "p_fdr": [1e-5, 1e-5],
            "pop_count": [50, 50],
            "fold_enrichment": [5.0, 5.0],
        }
    )
    assert pick_representative(pool, "balanced") == 0
