"""
Paralog Expression vs DR — Core Logic
=====================================

Classifies coding genes into three paralog-expression classes for the 4d stage:

- ``no_paralog``: genes absent from the deletion library's ``Kim_Paralog`` table;
- ``paralog_high_expression``: the highest-expressed member of a paralog group;
- ``paralog_low_expression``: the lowest-expressed member of a paralog group.

Groups are the connected components of the (gene, paralog) edge list, so a chain
A-B, B-C is one group. Multi-member groups (3-14 genes) contribute only their two
ends; middle members and members without an mRNA abundance stay unclassified.

The analysis universe is the union of genes annotated to a GO BP or CC term that
contains at least one paralog-group gene. The GO tables are 3a_coherence's
propagated long tables (PomBase GAF + is_a/part_of propagation), so the universe
is close to the whole coding genome: the terms are functional context, not a
filter that removes many genes.

The figure is one page per qualifying GO term: the term must contain every member
of at least one paralog group and have enough genes in each paralog class to draw
comparable violins. ``term_class_frames`` applies the same three-class split to
each term's own gene set.

The ``Kim_Paralog`` column covers only the 4,843 deletion-library genes, so the
~283 coding genes outside that library read as ``no_paralog`` here — the same
convention as the feature matrix's ``paralog_count`` (see
config/analysis.yaml's ``features.paralog_source``).

Usage
-----
    from paralog_expression.core import (
        build_paralog_groups,
        genes_in_paralog_go_terms,
        classify_paralog_members,
        term_class_frames,
    )
"""

# =============================================================================
# IMPORTS
# =============================================================================
# 1. Standard Library Imports
from collections.abc import Sequence
from dataclasses import dataclass

# 2. Data Processing Imports
import networkx as nx
import pandas as pd

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
NO_PARALOG = "no_paralog"
PARALOG_HIGH_EXPRESSION = "paralog_high_expression"
PARALOG_LOW_EXPRESSION = "paralog_low_expression"

# Display order of the three classes; the violin plot reads it directly.
PARALOG_CLASS_ORDER = (NO_PARALOG, PARALOG_HIGH_EXPRESSION, PARALOG_LOW_EXPRESSION)

PARALOG_CLASS_LABELS = {
    NO_PARALOG: "No paralog",
    PARALOG_HIGH_EXPRESSION: "Higher-expressed paralog",
    PARALOG_LOW_EXPRESSION: "Lower-expressed paralog",
}

GENE_COLUMN = "gene_systematic_id"
GROUP_COLUMN = "paralog_group"
CLASS_COLUMN = "paralog_class"


# =============================================================================
# CORE LOGIC
# =============================================================================
def build_paralog_groups(pairs: pd.DataFrame) -> pd.DataFrame:
    """Collapse the (gene, paralog) edge list into one row per gene and its group.

    Group ids are 0-based positions in a lexicographic sort of the components, so
    the same edge list always yields the same ids.
    """
    graph = nx.Graph()
    edges = zip(pairs["gene_systematic_id"], pairs["paralog_systematic_id"], strict=True)
    graph.add_edges_from(edges)
    components = sorted(sorted(component) for component in nx.connected_components(graph))
    genes = [gene for members in components for gene in members]
    group_ids = [group for group, members in enumerate(components) for _ in members]
    return pd.DataFrame({GENE_COLUMN: genes, GROUP_COLUMN: group_ids})


def genes_in_paralog_go_terms(
    go_tables: Sequence[pd.DataFrame], paralog_genes: set[str]
) -> set[str]:
    """Return every gene annotated to a GO term that contains a paralog-group gene.

    Each table is one namespace's long (group_id, Systematic ID) annotation; the
    namespace is irrelevant here because a GO id belongs to exactly one namespace.
    """
    universe: set[str] = set()
    for table in go_tables:
        paralog_terms = table.loc[table["Systematic ID"].isin(paralog_genes), "group_id"].unique()
        universe.update(table.loc[table["group_id"].isin(paralog_terms), "Systematic ID"])
    return universe


def classify_paralog_members(
    group_members: pd.DataFrame, expression: pd.Series, universe: set[str]
) -> pd.DataFrame:
    """Label each universe gene as no-paralog, high-expression or low-expression member.

    ``expression`` is indexed by gene id; the ranking runs over the members with a
    measured abundance, so a group whose top member has no abundance measurement
    still contributes its measured highest/lowest members. A group needs at least
    two measured members to have two ends; otherwise none of its genes is labelled.
    """
    ranked = group_members.merge(
        expression.rename("expression"),
        left_on=GENE_COLUMN,
        right_index=True,
        how="left",
    )
    ranked = ranked.sort_values([GROUP_COLUMN, GENE_COLUMN]).reset_index(drop=True)

    grouped = ranked.groupby(GROUP_COLUMN)["expression"]
    ranked["expression_rank"] = grouped.rank(method="first", ascending=False)
    n_measured = grouped.transform("count")
    has_two_ends = n_measured >= 2

    ranked[CLASS_COLUMN] = pd.NA
    ranked.loc[has_two_ends & (ranked["expression_rank"] == 1), CLASS_COLUMN] = (
        PARALOG_HIGH_EXPRESSION
    )
    ranked.loc[has_two_ends & (ranked["expression_rank"] == n_measured), CLASS_COLUMN] = (
        PARALOG_LOW_EXPRESSION
    )

    in_universe = ranked[GENE_COLUMN].isin(universe)
    members = ranked.loc[
        in_universe & ranked[CLASS_COLUMN].notna(), [GENE_COLUMN, GROUP_COLUMN, CLASS_COLUMN]
    ]

    # "No paralog" means absent from the Kim_Paralog table, not just unclassified:
    # middle members and unmeasured members do have paralogs and are left out.
    no_paralog = sorted(universe - set(group_members[GENE_COLUMN]))
    singletons = pd.DataFrame(
        {
            GENE_COLUMN: no_paralog,
            GROUP_COLUMN: pd.NA,
            CLASS_COLUMN: NO_PARALOG,
        }
    )
    return pd.concat([members, singletons], ignore_index=True)


@dataclass(kw_only=True, slots=True, frozen=True)
class TermFrame:
    """One GO term that qualifies for a page, with its classified gene rows."""

    source: str
    group_id: str
    group_name: str
    genes: pd.DataFrame


def term_class_frames(
    go_tables: Sequence[pd.DataFrame],
    group_members: pd.DataFrame,
    analysis: pd.DataFrame,
    min_paralog_per_class: int,
) -> list[TermFrame]:
    """Return the GO terms that get a page, each with its own three-class gene rows.

    A term qualifies when it contains every member of at least one paralog group
    (so a page is about a group actually annotated together, not a single stray
    paralog) and, among its genes with a DR, has at least
    ``min_paralog_per_class`` genes in each of the two paralog classes. Terms are
    returned in table order (go_bp then go_cc, each sorted by GO id).
    """
    group_sets = list(group_members.groupby(GROUP_COLUMN)[GENE_COLUMN].apply(set))

    frames: list[TermFrame] = []
    for table in go_tables:
        members_by_term = table.groupby("group_id")["Systematic ID"].apply(set)
        names_by_term = table.drop_duplicates("group_id").set_index("group_id")["group_name"]
        source = table["source"].iloc[0]
        for key, members in members_by_term.items():
            group_id = str(key)
            if not any(group <= members for group in group_sets):
                continue
            term_analysis = analysis[analysis[GENE_COLUMN].isin(members)]
            counts = term_analysis[CLASS_COLUMN].value_counts()
            has_both_ends = (
                counts.get(PARALOG_HIGH_EXPRESSION, 0) >= min_paralog_per_class
                and counts.get(PARALOG_LOW_EXPRESSION, 0) >= min_paralog_per_class
            )
            if not has_both_ends:
                continue
            frames.append(
                TermFrame(
                    source=source,
                    group_id=group_id,
                    group_name=names_by_term[group_id],
                    genes=term_analysis,
                )
            )
    return frames
