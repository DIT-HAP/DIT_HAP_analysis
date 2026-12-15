"""
Enrichment Term Redundancy Reduction
====================================

Two-layer display-level deduplication for cluster enrichment tables (GO, FYPO,
MONDO, KEGG, STRING), aligned with ``coherence/deduplicate_terms.py`` and
``coherence/build_signal_families.py``:

- Layer 1 (near-duplicate gene sets): within each ``(Cluster, namespace)`` slice
  (or ``Cluster`` when pooled), terms are clustered by ``study_items`` Jaccard
  similarity with complete-linkage hierarchical clustering (no single-linkage
  chaining).
- Layer 2 (nested parent-child containment): Layer 1 clusters are grouped into
  directed containment trees (``child -> smallest qualifying parent``) requiring
  both ``overlap / min >= overlap_min`` and ``size_ratio >= ratio_min`` guarded
  on both cluster hit counts and background population sizes (``pop_items`` when
  present, else ``pop_count``).

Input
-----
- Any enrichment DataFrame matching ``DEDUP_REQUIRED_COLUMNS`` (e.g. from
  ``finalize_enrichment.py``, KEGG ORA, or ``run_string_enrichment.py``)

Output
------
- Annotated DataFrame retaining every input row plus redundancy-cluster,
  signal-family, representative flag, and collapsed-member summary columns
"""

# =============================================================================
# IMPORTS
# =============================================================================
from __future__ import annotations

# Standard library
from collections.abc import Sequence
from dataclasses import dataclass

# Data processing
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage, optimal_leaf_ordering
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

# Local project
from enrichment.schema import EnrichmentCol

# =============================================================================
# CONSTANTS
# =============================================================================
LINKAGE_METHODS = ("complete", "average", "single")
DEDUP_SCOPES = ("per_namespace", "pooled")
REP_MODES = ("balanced", "p_fdr")

# Balanced representative-selection defaults: significance dominates while breaking
# near-ties toward mid-sized (~70 background genes), high fold enrichment, and
# concise term names.
_FDR_FLOOR = 1e-300
_SIG_WEIGHT = 0.50
_SIZE_WEIGHT = 0.15
_EFFECT_WEIGHT = 0.20
_BREVITY_WEIGHT = 0.15
_TARGET_POP_LOG10 = float(np.log10(70.0))
_SIZE_SPREAD_LOG10 = 0.75
_BREVITY_FREE_CHARS = 40.0
_BREVITY_PENALTY_SPAN = 80.0
_BREVITY_MIN = 0.25

DEDUP_ANNOTATION_COLUMNS = [
    "redundancy_cluster",
    "l1_cluster_size",
    "is_l1_representative",
    "signal_family",
    "family_size",
    "is_representative",
    "representative_term_id",
    "representative_term",
    "representative_source",
    "collapsed_terms",
]


# =============================================================================
# CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class DedupParams:
    """Parameters governing two-layer enrichment term deduplication."""

    jaccard_threshold: float
    linkage: str
    overlap_min: float
    ratio_min: float
    scope: str
    rep_mode: str
    force_representatives: tuple[str, ...] = ()

    def validate(self) -> None:
        """Raise ValueError when any deduplication parameter is out of range."""
        if not 0.0 < self.jaccard_threshold <= 1.0:
            raise ValueError(f"jaccard_threshold must be in (0, 1]: {self.jaccard_threshold}")
        if not 0.0 < self.overlap_min <= 1.0:
            raise ValueError(f"overlap_min must be in (0, 1]: {self.overlap_min}")
        if not 0.0 < self.ratio_min <= 1.0:
            raise ValueError(f"ratio_min must be in (0, 1]: {self.ratio_min}")
        if self.linkage not in LINKAGE_METHODS:
            raise ValueError(f"linkage must be one of {LINKAGE_METHODS}: {self.linkage!r}")
        if self.scope not in DEDUP_SCOPES:
            raise ValueError(f"scope must be one of {DEDUP_SCOPES}: {self.scope!r}")
        if self.rep_mode not in REP_MODES:
            raise ValueError(f"rep_mode must be one of {REP_MODES}: {self.rep_mode!r}")


# =============================================================================
# FILTERING & PRIMITIVES
# =============================================================================
def filter_by_pop_count(
    enrichment: pd.DataFrame,
    pop_count_max: int | None = None,
    drop_namespaces: Sequence[str] = (),
) -> pd.DataFrame:
    """Apply optional pop_count ceiling and namespace exclusion (e.g. for GO/KEGG)."""
    if enrichment.empty:
        return enrichment.head(0).copy()

    mask = pd.Series(True, index=enrichment.index)
    if pop_count_max is not None:
        mask &= enrichment[EnrichmentCol.POP_COUNT] < pop_count_max
    if drop_namespaces:
        mask &= ~enrichment[EnrichmentCol.NAMESPACE].isin(list(drop_namespaces))

    kept = enrichment.loc[mask].copy()
    return kept.sort_values(
        [EnrichmentCol.CLUSTER, EnrichmentCol.NAMESPACE, EnrichmentCol.TERM_ID]
    ).reset_index(drop=True)


def parse_gene_items(value: object) -> set[str]:
    """Parse a comma-separated gene string into a set of stripped gene symbols."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return set()
    text = str(value).strip()
    if not text:
        return set()
    return {gene.strip() for gene in text.split(",") if gene.strip()}


def pairwise_intersections(sets: list[set[str]]) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact pairwise set intersection sizes via sparse binary matrix multiplication."""
    n = len(sets)
    sizes = np.array([len(items) for items in sets], dtype=np.int32)
    if n < 2:
        return np.zeros((n, n), dtype=np.int32), sizes

    gene_index: dict[str, int] = {}
    rows: list[int] = []
    cols: list[int] = []
    for row_idx, items in enumerate(sets):
        for gene in items:
            col_idx = gene_index.setdefault(gene, len(gene_index))
            rows.append(row_idx)
            cols.append(col_idx)

    if not rows:
        return np.zeros((n, n), dtype=np.int32), sizes

    data = np.ones(len(rows), dtype=np.int32)
    matrix = csr_matrix((data, (rows, cols)), shape=(n, len(gene_index)))
    inter = (matrix @ matrix.T).toarray()
    return inter, sizes


def _relabel_by_first_appearance(labels: Sequence[int]) -> list[int]:
    """Renumber arbitrary cluster ids to dense 0..k-1 labels by first appearance."""
    remap: dict[int, int] = {}
    return [remap.setdefault(int(label), len(remap)) for label in labels]


def _single_linkage_clusters(sets: list[set[str]], threshold: float) -> list[int]:
    """Connected-component clustering for Jaccard similarity >= threshold."""
    n = len(sets)
    inter, sizes = pairwise_intersections(sets)
    union = sizes[:, None] + sizes[None, :] - inter
    with np.errstate(divide="ignore", invalid="ignore"):
        jaccard = np.where(union > 0, inter / union, 0.0)
    upper_i, upper_j = np.triu_indices(n, k=1)
    keep = jaccard[upper_i, upper_j] >= threshold
    if not np.any(keep):
        return list(range(n))

    rows = upper_i[keep]
    cols = upper_j[keep]
    graph = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, n))
    _, labels = connected_components(graph, directed=False)
    return _relabel_by_first_appearance(labels.tolist())


def _jaccard_linkage(sets: list[set[str]], linkage_method: str) -> np.ndarray:
    """SciPy linkage tree over 1 - Jaccard distance between gene sets."""
    n = len(sets)
    inter, sizes = pairwise_intersections(sets)
    union = sizes[:, None] + sizes[None, :] - inter
    with np.errstate(divide="ignore", invalid="ignore"):
        jaccard = np.where(union > 0, inter / union, 0.0)
    distance = 1.0 - jaccard
    np.fill_diagonal(distance, 0.0)
    upper_i, upper_j = np.triu_indices(n, k=1)
    return linkage(distance[upper_i, upper_j], method=linkage_method)


def cluster_by_jaccard(sets: list[set[str]], threshold: float, linkage_method: str) -> list[int]:
    """Cluster gene sets by Jaccard similarity >= threshold under the chosen linkage."""
    n = len(sets)
    if n < 2:
        return list(range(n))
    if linkage_method == "single":
        return _single_linkage_clusters(sets, threshold)

    tree = _jaccard_linkage(sets, linkage_method)
    labels = fcluster(tree, t=1.0 - threshold, criterion="distance")
    return _relabel_by_first_appearance(labels.tolist())


def _overlap_distance(sets: list[set[str]]) -> np.ndarray:
    """Condensed 1 - overlap-coefficient distances: |A∩B| / min(|A|, |B|)."""
    n = len(sets)
    inter, sizes = pairwise_intersections(sets)
    smaller = np.minimum(sizes[:, None], sizes[None, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        overlap = np.where(smaller > 0, inter / smaller, 0.0)
    distance = 1.0 - overlap
    np.fill_diagonal(distance, 0.0)
    upper_i, upper_j = np.triu_indices(n, k=1)
    return distance[upper_i, upper_j]


def order_by_hierarchical_clustering(sets: list[set[str]]) -> list[int]:
    """Leaf order of an overlap-distance, average-linkage HC refined by optimal leaf ordering."""
    if len(sets) < 3:
        return list(range(len(sets)))
    distances = _overlap_distance(sets)
    tree = linkage(distances, method="average")
    ordered_tree = optimal_leaf_ordering(tree, distances)
    return leaves_list(ordered_tree).tolist()


# =============================================================================
# LAYER 2 — DIRECTED SIGNAL FAMILIES
# =============================================================================
def _qualifying_edge(
    i: int,
    j: int,
    ov_count: int,
    sizes: np.ndarray,
    pop_sizes: dict[str, int],
    cluster_ids: list[str],
    overlap_min: float,
    ratio_min: float,
) -> tuple[str, str, float, int] | None:
    """Return (child, parent, overlap, parent_size) if pair clears containment & ratio cuts."""
    size_i, size_j = int(sizes[i]), int(sizes[j])
    if ov_count == 0 or size_i == size_j:
        return None

    child_idx, parent_idx = (i, j) if size_i < size_j else (j, i)
    small, large = min(size_i, size_j), max(size_i, size_j)
    overlap = ov_count / small
    study_ratio = small / large
    if overlap < overlap_min or study_ratio < ratio_min:
        return None

    pop_a = pop_sizes[cluster_ids[i]]
    pop_b = pop_sizes[cluster_ids[j]]
    pop_ratio = min(pop_a, pop_b) / max(pop_a, pop_b) if max(pop_a, pop_b) > 0 else 1.0
    if pop_ratio < ratio_min:
        return None

    return cluster_ids[child_idx], cluster_ids[parent_idx], overlap, large


def _find_root(parent: dict[str, str], node: str) -> str:
    """Union-find root with path halving."""
    while parent[node] != node:
        parent[node] = parent[parent[node]]
        node = parent[node]
    return node


def assign_family_parents(
    cluster_ids: list[str],
    study_sets: dict[str, set[str]],
    pop_sizes: dict[str, int],
    overlap_min: float,
    ratio_min: float,
) -> dict[str, str]:
    """Group L1 clusters into directed containment forests -> {cluster_id: root_id}."""
    n = len(cluster_ids)
    if n < 2:
        return {cid: cid for cid in cluster_ids}

    inter, sizes = pairwise_intersections([study_sets[cid] for cid in cluster_ids])
    best: dict[str, tuple[str, float, int]] = {}
    upper_i, upper_j = np.triu_indices(n, k=1)
    for idx_i, idx_j in zip(upper_i.tolist(), upper_j.tolist(), strict=True):
        edge = _qualifying_edge(
            idx_i,
            idx_j,
            int(inter[idx_i, idx_j]),
            sizes,
            pop_sizes,
            cluster_ids,
            overlap_min,
            ratio_min,
        )
        if edge is None:
            continue
        child, parent, overlap, parent_size = edge
        current = best.get(child)
        if current is None or (parent_size, -overlap, parent) < (
            current[2],
            -current[1],
            current[0],
        ):
            best[child] = (parent, overlap, parent_size)

    uf = {cid: cid for cid in cluster_ids}
    for child, (parent, _, _) in best.items():
        root_child, root_parent = _find_root(uf, child), _find_root(uf, parent)
        if root_child != root_parent:
            uf[root_child] = root_parent
    return {cid: _find_root(uf, cid) for cid in cluster_ids}


# =============================================================================
# REPRESENTATIVE SELECTION & ORCHESTRATION
# =============================================================================
def _display_name_length(pool: pd.DataFrame) -> pd.Series:
    """Combined term + term_id length; KEGG BRITE carries hierarchy in term_id."""
    return (
        pool[EnrichmentCol.TERM].astype(str) + pool[EnrichmentCol.TERM_ID].astype(str)
    ).str.len()


def _balanced_scores(pool: pd.DataFrame) -> pd.Series:
    """Combine significance, mid-size sweet spot, fold enrichment, and brevity."""
    p_values = pool[EnrichmentCol.P_FDR].astype(float).clip(lower=_FDR_FLOOR)
    neg_log10_p = -np.log10(p_values)
    best_p = float(neg_log10_p.max())
    sig_rel = neg_log10_p / best_p if best_p > 0 else pd.Series(1.0, index=pool.index)

    pop = pool[EnrichmentCol.POP_COUNT].astype(float).clip(lower=1.0)
    size_bonus = np.exp(-0.5 * ((np.log10(pop) - _TARGET_POP_LOG10) / _SIZE_SPREAD_LOG10) ** 2)

    log_fold = np.log10(pool[EnrichmentCol.FOLD_ENRICHMENT].astype(float).clip(lower=1e-9))
    fold_span = float(log_fold.max() - log_fold.min())
    effect = (
        (log_fold - log_fold.min()) / fold_span
        if fold_span > 0
        else pd.Series(1.0, index=pool.index)
    )

    name_len = _display_name_length(pool).astype(float)
    brevity = np.clip(
        1.0 - np.maximum(0.0, name_len - _BREVITY_FREE_CHARS) / _BREVITY_PENALTY_SPAN,
        _BREVITY_MIN,
        1.0,
    )
    score = (
        _SIG_WEIGHT * sig_rel
        + _SIZE_WEIGHT * size_bonus
        + _EFFECT_WEIGHT * effect
        + _BREVITY_WEIGHT * brevity
    )
    return pd.Series(score, index=pool.index).round(4)


def pick_representative(pool: pd.DataFrame, rep_mode: str) -> int:
    """Return the index label of the representative row inside ``pool``."""
    depth = (
        pool[EnrichmentCol.DEPTH].astype(int)
        if EnrichmentCol.DEPTH in pool.columns
        else pd.Series(0, index=pool.index, dtype=int)
    )
    if rep_mode == "p_fdr":
        ordered = pool.assign(_depth=depth).sort_values(
            by=[
                EnrichmentCol.P_FDR,
                "_depth",
                EnrichmentCol.POP_COUNT,
                EnrichmentCol.TERM_ID,
            ],
            ascending=[True, False, True, True],
            kind="stable",
        )
        return int(ordered.index.to_numpy()[0])

    name_len = _display_name_length(pool).astype(int)
    ordered = pool.assign(
        _score=_balanced_scores(pool),
        _depth=depth,
        _len=name_len,
    ).sort_values(
        by=["_score", "_depth", EnrichmentCol.P_FDR, "_len", EnrichmentCol.TERM_ID],
        ascending=[False, False, True, True, True],
        kind="stable",
    )
    return int(ordered.index.to_numpy()[0])


def _select_pool(group: pd.DataFrame, forced: set[str], l1_only: bool) -> tuple[pd.DataFrame, str]:
    """Select forced candidates if present in ``group``, else auto candidates."""
    forced_here = group.loc[group[EnrichmentCol.TERM_ID].isin(forced)]
    if not forced_here.empty:
        return forced_here, "forced"
    if l1_only:
        return group.loc[group["is_l1_representative"]], "auto"
    return group, "auto"


def _assign_l1_clusters(
    sub: pd.DataFrame, params: DedupParams, prefix: str, forced: set[str]
) -> tuple[pd.DataFrame, list[str], dict[str, set[str]], dict[str, int]]:
    """Run Layer 1 Jaccard clustering and pick Layer 1 representatives for one slice."""
    sets = [parse_gene_items(cell) for cell in sub[EnrichmentCol.STUDY_ITEMS]]
    labels = cluster_by_jaccard(sets, params.jaccard_threshold, params.linkage)
    sub["redundancy_cluster"] = [f"{prefix}:{label}" for label in labels]
    sub["l1_cluster_size"] = sub.groupby("redundancy_cluster")[EnrichmentCol.TERM_ID].transform(
        "size"
    )
    sub["is_l1_representative"] = False

    has_pop_items = EnrichmentCol.POP_ITEMS in sub.columns
    cluster_ids: list[str] = []
    study_sets: dict[str, set[str]] = {}
    pop_sizes: dict[str, int] = {}

    for cluster_id, grp in sub.groupby("redundancy_cluster", sort=False):
        cid = str(cluster_id)
        pool, _ = _select_pool(grp, forced, l1_only=False)
        rep_idx = pick_representative(pool, params.rep_mode)
        sub.loc[rep_idx, "is_l1_representative"] = True
        cluster_ids.append(cid)

        union_study: set[str] = set()
        for cell in grp[EnrichmentCol.STUDY_ITEMS]:
            union_study |= parse_gene_items(cell)
        study_sets[cid] = union_study

        if has_pop_items:
            union_pop: set[str] = set()
            for cell in grp[EnrichmentCol.POP_ITEMS]:
                union_pop |= parse_gene_items(cell)
            pop_sizes[cid] = len(union_pop)
        else:
            pop_sizes[cid] = int(grp[EnrichmentCol.POP_COUNT].max())

    return sub, cluster_ids, study_sets, pop_sizes


def _annotate_l2_families(
    sub: pd.DataFrame,
    cluster_ids: list[str],
    study_sets: dict[str, set[str]],
    pop_sizes: dict[str, int],
    params: DedupParams,
    forced: set[str],
) -> pd.DataFrame:
    """Group Layer 1 clusters into Layer 2 signal families and pick final representatives."""
    roots = assign_family_parents(
        cluster_ids, study_sets, pop_sizes, params.overlap_min, params.ratio_min
    )
    sub["signal_family"] = sub["redundancy_cluster"].map(roots)
    sub["family_size"] = sub.groupby("signal_family")[EnrichmentCol.TERM_ID].transform("size")
    sub["is_representative"] = False
    sub["representative_term_id"] = ""
    sub["representative_term"] = ""
    sub["representative_source"] = ""
    sub["collapsed_terms"] = ""

    for _, grp in sub.groupby("signal_family", sort=False):
        pool, rep_source = _select_pool(grp, forced, l1_only=True)
        rep_idx = pick_representative(pool, params.rep_mode)
        sub.loc[rep_idx, "is_representative"] = True
        sub.loc[grp.index, "representative_term_id"] = str(sub.loc[rep_idx, EnrichmentCol.TERM_ID])
        sub.loc[grp.index, "representative_term"] = str(sub.loc[rep_idx, EnrichmentCol.TERM])
        sub.loc[grp.index, "representative_source"] = rep_source

        others = grp.loc[grp.index != rep_idx].sort_values(EnrichmentCol.P_FDR)
        collapsed = " | ".join(
            f"{term} ({tid}, p={p_fdr:.1e})"
            for term, tid, p_fdr in zip(
                others[EnrichmentCol.TERM],
                others[EnrichmentCol.TERM_ID],
                others[EnrichmentCol.P_FDR],
                strict=True,
            )
        )
        sub.loc[grp.index, "collapsed_terms"] = collapsed
    return sub


def _order_clusters_by_hc(result: pd.DataFrame) -> pd.DataFrame:
    """Order each cluster's families by hierarchical clustering of representative gene sets."""
    ordered_parts: list[pd.DataFrame] = []
    for _, cluster_df in result.groupby(EnrichmentCol.CLUSTER, sort=True):
        reps = cluster_df.loc[cluster_df["is_representative"]]
        sets = [parse_gene_items(cell) for cell in reps[EnrichmentCol.STUDY_ITEMS]]
        leaf_order = order_by_hierarchical_clustering(sets)
        term_ids = reps[EnrichmentCol.TERM_ID].to_numpy()
        ranks = {term_ids[leaf_index]: position for position, leaf_index in enumerate(leaf_order)}
        cluster_df = cluster_df.assign(_hc_rank=cluster_df["representative_term_id"].map(ranks))
        ordered_parts.append(
            cluster_df.sort_values(
                by=[
                    "_hc_rank",
                    "is_representative",
                    EnrichmentCol.P_FDR,
                    EnrichmentCol.TERM_ID,
                ],
                ascending=[True, False, True, True],
                kind="stable",
            )
        )
    return pd.concat(ordered_parts, ignore_index=True).drop(columns="_hc_rank")


def deduplicate_enrichment(enrichment: pd.DataFrame, params: DedupParams) -> pd.DataFrame:
    """Run two-layer redundancy reduction over an enrichment table (no rows dropped)."""
    if enrichment.empty:
        out = enrichment.copy()
        for col in DEDUP_ANNOTATION_COLUMNS:
            out[col] = pd.Series(dtype=object)
        return out

    forced = set(params.force_representatives)
    group_cols = (
        [EnrichmentCol.CLUSTER, EnrichmentCol.NAMESPACE]
        if params.scope == "per_namespace"
        else [EnrichmentCol.CLUSTER]
    )

    parts: list[pd.DataFrame] = []
    for keys, slice_df in enrichment.groupby(group_cols, sort=True):
        prefix = "_".join(str(key) for key in (keys if isinstance(keys, tuple) else (keys,)))
        sub = slice_df.copy().reset_index(drop=True)
        sub, cluster_ids, study_sets, pop_sizes = _assign_l1_clusters(sub, params, prefix, forced)
        sub = _annotate_l2_families(sub, cluster_ids, study_sets, pop_sizes, params, forced)
        parts.append(sub)

    result = pd.concat(parts, ignore_index=True)
    return _order_clusters_by_hc(result)
