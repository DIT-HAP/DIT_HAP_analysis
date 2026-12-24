"""Tests for gene coverage computation logic."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import pandas as pd
import pytest
from workflow.src.coverage.core import (
    DETAIL_COLUMNS,
    DIMENSION_LABELS,
    FYPO_COVERAGE_CLASSES,
    IN_GENE_FILTER,
    LFC_TOTAL_LABEL,
    build_detailed_gene_table,
    build_fypo_unknown_table,
    build_lfc_gene_table,
    build_stats_table,
    build_undetermined_essentiality_table,
    combine_lfc_coverage_stats,
    compute_category_coverage,
    compute_gene_coverage,
    compute_insertion_coverage,
    coverage_dicts_from_stats_table,
    dr_dl_histogram_frame,
    genomewide_insertion_distribution_frame,
    read_chromosome_lengths,
    read_genome_landmarks,
    resolve_duplicate_annotations,
    summarize_lfc_coverage,
    write_detailed_gene_excel,
)
from workflow.src.figure_render.genomewide import (
    ChromosomeLandmarks,
    build_genomewide_distribution_figure,
    render_genomewide_distribution_figure,
)
from workflow.src.release_schema import read_gene_level

# Real S. pombe systematic IDs (from results/2a_coverage/HD_DIT_HAP/_work/gene_result.parquet),
# used in place of fabricated placeholder gene IDs across this file's fixtures.
_REAL_GENE_IDS = [
    "SPAC1002.01",
    "SPAC1002.02",
    "SPAC1002.03c",
    "SPAC1002.04c",
    "SPAC1002.05c",
    "SPAC1002.06c",
    "SPAC1002.07c",
    "SPAC1002.08c",
    "SPAC1002.09c",
    "SPAC1002.10c",
    "SPAC1002.11",
    "SPAC1002.12c",
    "SPAC1002.13c",
    "SPAC1002.14",
    "SPAC1002.15c",
    "SPAC1002.16c",
    "SPAC1002.17c",
    "SPAC1002.18",
    "SPAC1002.19",
    "SPAC1002.20",
    "SPAC1006.01",
    "SPAC1006.02",
    "SPAC1006.03c",
    "SPAC1006.04c",
    "SPAC1006.05c",
    "SPAC1006.06",
    "SPAC1006.07",
    "SPAC1006.08",
    "SPAC1006.09",
    "SPAC1039.01",
    "SPAC1039.02",
    "SPAC1039.03",
    "SPAC1039.04",
    "SPAC1039.05c",
    "SPAC1039.06",
    "SPAC1039.07c",
    "SPAC1039.08",
    "SPAC1039.09",
    "SPAC1039.10",
    "SPAC1039.11c",
    "SPAC105.01c",
]


def _make_insertion_annotation(n_in_gene=30, n_intergenic=10):
    """Synthetic insertion annotation table with required columns."""
    rows = []
    rows.extend({"Type": "Coding exon", "Distance_to_stop_codon": 10} for _ in range(n_in_gene))
    rows.extend(
        {"Type": "Intergenic region", "Distance_to_stop_codon": 0} for _ in range(n_intergenic)
    )
    # Edge: in-gene but too close to stop codon
    rows.append({"Type": "Coding exon", "Distance_to_stop_codon": 3})
    idx = pd.MultiIndex.from_tuples(
        [("I", i * 100, "+", _REAL_GENE_IDS[i]) for i in range(len(rows))],
        names=["Chr", "Coordinate", "Strand", "Gene"],
    )
    return pd.DataFrame(rows, index=idx)


def test_in_gene_filter_constant():
    """Exact filter string is preserved from source notebook (quirk)."""
    assert IN_GENE_FILTER == "Type != 'Intergenic region' and Distance_to_stop_codon > 4"


def test_compute_insertion_coverage_counts():
    """In-gene count = rows passing filter; intergenic = complement."""
    annotation = _make_insertion_annotation(n_in_gene=30, n_intergenic=10)
    # 30 in-gene with Distance_to_stop_codon=10, 1 edge with Distance=3 (fails), 10 intergenic
    result = compute_insertion_coverage(annotation)
    assert result["total"] == 41
    assert result["in_gene"] == 30  # edge case excluded
    assert result["intergenic"] == 11


def test_compute_gene_coverage_counts():
    """covered = DR not NaN; not_covered = DR is NaN."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": ["SPAC1002.04c", "SPAC1006.02", "SPAC1002.11", "SPAC1002.01"],
            "DR": [0.733, None, 0.801, None],
            "essentiality": ["E", "E", "E", "V"],
        }
    )
    result = compute_gene_coverage(gene_result)
    assert result["total"] == 4
    assert result["covered"] == 2
    assert result["not_covered"] == 2


def test_read_gene_level_renames_legacy_um_lam(tmp_path):
    """Legacy um/lam headers are renamed to DR/DL."""
    legacy_tsv = tmp_path / "fitting_results.tsv"
    pd.DataFrame(
        {
            "Systematic ID": ["SPAC1002.04c", "SPAC1002.02"],
            "um": [0.5, 0.6],
            "lam": [1.0, 2.0],
            "essentiality": ["E", "V"],
        }
    ).to_csv(legacy_tsv, sep="\t", index=False)

    result = read_gene_level(legacy_tsv)
    assert "DR" in result.columns
    assert "DL" in result.columns
    assert "um" not in result.columns
    assert "lam" not in result.columns
    assert list(result["DR"]) == [0.5, 0.6]
    assert list(result["DL"]) == [1.0, 2.0]


def test_read_gene_level_is_idempotent_when_dr_dl_already_present(tmp_path):
    """Rename only triggers when DR/DL aren't already present — a no-op on current-schema files."""
    current_tsv = tmp_path / "fitting_results.tsv"
    pd.DataFrame(
        {
            "Systematic ID": ["SPAC1002.04c", "SPAC1002.02"],
            "DR": [0.5, 0.6],
            "DL": [1.0, 2.0],
            "essentiality": ["E", "V"],
        }
    ).to_csv(current_tsv, sep="\t", index=False)

    result = read_gene_level(current_tsv)
    assert list(result.columns) == ["Systematic ID", "DR", "DL", "essentiality"]
    assert list(result["DR"]) == [0.5, 0.6]
    assert list(result["DL"]) == [1.0, 2.0]


def test_resolve_duplicate_annotations_keeps_passing_duplicate():
    """When one duplicate passes IN_GENE_FILTER and one doesn't, the passing one is kept."""
    idx = pd.MultiIndex.from_tuples(
        [("I", 100, "+", "TTAA"), ("I", 100, "+", "TTAA")],
        names=["Chr", "Coordinate", "Strand", "Target"],
    )
    annotations = pd.DataFrame(
        {
            "Type": ["Intergenic region", "Coding gene"],
            "Distance_to_stop_codon": [0, 10],
        },
        index=idx,
    )
    result = resolve_duplicate_annotations(annotations)
    assert len(result) == 1
    # The row that passes IN_GENE_FILTER (Coding gene, Distance=10) is kept.
    assert result.iloc[0]["Type"] == "Coding gene"
    assert result.iloc[0]["Distance_to_stop_codon"] == 10


def test_resolve_duplicate_annotations_deterministic_when_neither_passes():
    """When neither duplicate passes IN_GENE_FILTER, the first row (original file order) is kept
    deterministically."""
    idx = pd.MultiIndex.from_tuples(
        [("I", 200, "+", "TTAA"), ("I", 200, "+", "TTAA")],
        names=["Chr", "Coordinate", "Strand", "Target"],
    )
    annotations = pd.DataFrame(
        {
            "Type": ["Intergenic region", "Intergenic region"],
            "Distance_to_stop_codon": [0, 0],
            "_marker": ["first", "second"],
        },
        index=idx,
    )
    result = resolve_duplicate_annotations(annotations)
    assert len(result) == 1
    # Neither passes IN_GENE_FILTER, so the stable sort preserves original
    # order and the first row ("first") is kept — deterministic, not
    # dependent on pandas' default (unstable) sort algorithm.
    assert result.iloc[0]["_marker"] == "first"


def test_resolve_duplicate_annotations_no_duplicates_is_noop():
    """No duplicate index values -> annotations pass through unchanged."""
    idx = pd.MultiIndex.from_tuples(
        [("I", 100, "+", "TTAA"), ("I", 200, "+", "TTAA")],
        names=["Chr", "Coordinate", "Strand", "Target"],
    )
    annotations = pd.DataFrame(
        {"Type": ["Coding gene", "Intergenic region"], "Distance_to_stop_codon": [10, 0]},
        index=idx,
    )
    result = resolve_duplicate_annotations(annotations)
    pd.testing.assert_frame_equal(result, annotations)


def test_compute_category_coverage_splits_by_every_value():
    """Coverage is computed separately for each characterisation_status value."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": [
                "SPAC1002.04c",
                "SPAC105.02c",
                "SPAC1002.11",
                "SPAC1002.18",
                "SPBC1348.06c",
                "SPAC1002.20",
            ],
            "DR": [0.733, None, 0.801, -0.005, None, 0.0],
            "characterisation_status": [
                "biological role published",
                "biological role published",
                "biological role inferred",
                "conserved unknown",
                "conserved unknown",
                "dubious",
            ],
        }
    )
    result = compute_category_coverage(gene_result, "characterisation_status")

    # 2 genes with "biological role published": 1 covered, 1 not covered
    assert result["biological role published"]["total"] == 2
    assert result["biological role published"]["covered"] == 1
    assert result["biological role published"]["not_covered"] == 1

    # 1 gene with "biological role inferred": covered
    assert result["biological role inferred"]["total"] == 1
    assert result["biological role inferred"]["covered"] == 1

    # 2 genes with "conserved unknown": 1 covered, 1 not covered
    assert result["conserved unknown"]["total"] == 2
    assert result["conserved unknown"]["covered"] == 1

    # 1 gene with "dubious": covered
    assert result["dubious"]["total"] == 1
    assert result["dubious"]["covered"] == 1


def test_compute_category_coverage_handles_missing_column():
    """Returns empty dict when the dimension column is missing."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": ["SPAC1002.04c", "SPAC1002.02"],
            "DR": [0.5, 0.6],
        }
    )
    result = compute_category_coverage(gene_result, "characterisation_status")
    assert result == {}


def test_compute_category_coverage_skips_null_values():
    """Genes with a null value are excluded from all categories."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": ["SPAC1002.04c", "SPAC1002.02", "SPAC1002.18"],
            "DR": [0.5, 0.6, 0.7],
            "characterisation_status": ["biological role published", None, "conserved unknown"],
        }
    )
    result = compute_category_coverage(gene_result, "characterisation_status")

    # Only 2 categories (the gene with null status is excluded)
    assert len(result) == 2
    assert "biological role published" in result
    assert "conserved unknown" in result
    assert result["biological role published"]["total"] == 1
    assert result["conserved unknown"]["total"] == 1


def test_compute_category_coverage_splits_by_fypoviability():
    """The same generic split covers FYPOviability's four values."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": [
                "SPAC1002.02",
                "SPAC1002.01",
                "SPAC1002.04c",
                "SPAC1006.08",
                "SPAC1071.11",
                "SPAC1071.13",
            ],
            "DR": [-0.007, None, 0.733, 1.082, None, 0.001],
            "FYPOviability": [
                "viable",
                "viable",
                "inviable",
                "depends_on_conditions",
                "depends_on_conditions",
                "unknown",
            ],
        }
    )
    result = compute_category_coverage(gene_result, "FYPOviability")

    assert result["viable"]["total"] == 2
    assert result["viable"]["covered"] == 1
    assert result["viable"]["not_covered"] == 1

    assert result["inviable"]["total"] == 1
    assert result["inviable"]["covered"] == 1

    assert result["depends_on_conditions"]["total"] == 2
    assert result["depends_on_conditions"]["covered"] == 1

    assert result["unknown"]["total"] == 1
    assert result["unknown"]["covered"] == 1


def test_compute_category_coverage_includes_not_determined():
    """Every deletion_essentiality value gets its own bucket, Not_determined included."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": [
                "SPAC1002.04c",
                "SPAC1002.02",
                "SPAC1071.13",
                "SPAC1093.07",
                "SPAC1002.08c",
            ],
            "DR": [0.733, -0.007, 0.001, None, 0.656],
            "deletion_essentiality": ["E", "V", "Not_determined", "Not_determined", "E"],
        }
    )
    result = compute_category_coverage(gene_result, "deletion_essentiality")

    assert set(result) == {"E", "V", "Not_determined"}
    assert result["E"]["total"] == 2
    assert result["E"]["covered"] == 2
    assert result["V"]["total"] == 1
    assert result["V"]["covered"] == 1
    assert result["Not_determined"]["total"] == 2
    assert result["Not_determined"]["covered"] == 1
    # Every gene lands in exactly one bucket. There is no separate E/V-only summary:
    # these two buckets ARE that summary, plus Not_determined.
    assert sum(v["total"] for v in result.values()) == len(gene_result)


# =============================================================================
# STATS-TABLE READBACK (figures read the same numbers the stats rule wrote)
# =============================================================================
def test_dr_dl_histogram_frame_stratifies_by_dimension():
    """One "All genes" stratum plus one per value, most common first; a gene repeats across
    strata."""
    gene_result = pd.DataFrame(
        {
            "DR": [0.1, 0.2, 0.3, None],
            "FYPOviability": ["viable", "viable", "inviable", "unknown"],
        }
    )

    frame = dr_dl_histogram_frame(gene_result, "DR", "FYPOviability", {"viable": "Viable"})

    assert set(frame["stratum"]) == {"All genes", "Viable", "inviable", "unknown"}
    # "All genes" first, then values most-common-first — the same order the
    # dimension's composition figure uses, so panels line up with its bars.
    assert list(frame["stratum"].drop_duplicates())[:2] == ["All genes", "Viable"]
    assert list(frame[frame["stratum"] == "Viable"]["DR"]) == [0.1, 0.2]
    assert len(frame[frame["stratum"] == "All genes"]) == len(gene_result)


def _make_per_chromosome():
    """Minimal per-chromosome insertion table for build_stats_table."""
    return pd.DataFrame(
        [
            {"Chr": "I", "total": 100, "in_gene": 40, "intergenic": 60},
            {"Chr": "II", "total": 80, "in_gene": 30, "intergenic": 50},
        ]
    )


def test_coverage_dicts_from_stats_table_roundtrips_build_stats_table():
    """coverage_dicts_from_stats_table is the inverse of build_stats_table."""
    insertion_coverage = {"total": 180, "in_gene": 70, "intergenic": 110}
    gene_coverage = {"total": 50, "covered": 40, "not_covered": 10}
    per_chromosome = _make_per_chromosome()
    dimension_coverage = {
        "characterisation_status": {
            "biological role published": {"total": 30, "covered": 25, "not_covered": 5},
            "conserved unknown": {"total": 12, "covered": 8, "not_covered": 4},
        },
        "FYPOviability": {
            "viable": {"total": 28, "covered": 24, "not_covered": 4},
            "inviable": {"total": 10, "covered": 9, "not_covered": 1},
        },
        "deletion_essentiality": {
            "E": {"total": 20, "covered": 15, "not_covered": 5},
            "V": {"total": 25, "covered": 20, "not_covered": 5},
            "Not_determined": {"total": 5, "covered": 3, "not_covered": 2},
        },
    }

    stats = build_stats_table(
        insertion_coverage,
        gene_coverage,
        per_chromosome,
        dimension_coverage=dimension_coverage,
    )
    gene, per_chr, recovered = coverage_dicts_from_stats_table(stats)

    assert gene == gene_coverage
    assert recovered == dimension_coverage
    # Per-chromosome: Chr labels recovered without the chr_ prefix build_stats_table added.
    assert list(per_chr["Chr"]) == ["I", "II"]
    assert list(per_chr["in_gene"]) == [40, 30]
    assert list(per_chr["intergenic"]) == [60, 50]
    # The rows are labeled "<column>_<value>", so a value reused across dimensions
    # (e.g. a category literally named "all") could never be read back as the wrong one.
    assert set(stats["category"]) >= {
        "characterisation_status_conserved unknown",
        "FYPOviability_viable",
        "deletion_essentiality_E",
    }


def test_coverage_dicts_from_stats_table_missing_row_raises():
    """A stats table without the gene|all summary row raises a clear error."""
    # Only an insertion row — gene|all is absent.
    stats = pd.DataFrame(
        [
            {"metric": "insertion", "category": "all", "total": 10, "covered": 4, "not_covered": 6},
        ]
    )
    with pytest.raises(ValueError, match="missing required row"):
        coverage_dicts_from_stats_table(stats)


def test_coverage_dicts_from_stats_table_no_dimension_rows():
    """Stats table without any per-category rows yields one empty dict per dimension."""
    insertion_coverage = {"total": 10, "in_gene": 4, "intergenic": 6}
    gene_coverage = {"total": 5, "covered": 3, "not_covered": 2}
    stats = build_stats_table(insertion_coverage, gene_coverage, _make_per_chromosome())
    _gene, _per_chr, dimension_coverage = coverage_dicts_from_stats_table(stats)
    assert set(dimension_coverage) == set(DIMENSION_LABELS)
    assert all(coverage == {} for coverage in dimension_coverage.values())


def test_build_stats_table_percent_columns():
    """covered_pct / not_covered_pct are covered/not_covered over total, rounded to 1 decimal."""
    insertion_coverage = {"total": 200, "in_gene": 70, "intergenic": 130}
    gene_coverage = {"total": 50, "covered": 40, "not_covered": 10}
    dimension_coverage = {
        "deletion_essentiality": {"E": {"total": 3, "covered": 1, "not_covered": 2}},
    }
    stats = build_stats_table(
        insertion_coverage,
        gene_coverage,
        _make_per_chromosome(),
        dimension_coverage=dimension_coverage,
    )
    assert "covered_pct" in stats.columns
    assert "not_covered_pct" in stats.columns

    gene_all = stats[(stats["metric"] == "gene") & (stats["category"] == "all")].iloc[0]
    assert gene_all["covered_pct"] == 80.0
    assert gene_all["not_covered_pct"] == 20.0

    ins_all = stats[(stats["metric"] == "insertion") & (stats["category"] == "all")].iloc[0]
    assert ins_all["covered_pct"] == 35.0
    assert ins_all["not_covered_pct"] == 65.0

    # 1/3 -> 33.3, 2/3 -> 66.7 (rounding check)
    essential = stats[
        (stats["metric"] == "gene") & (stats["category"] == "deletion_essentiality_E")
    ].iloc[0]
    assert essential["covered_pct"] == 33.3
    assert essential["not_covered_pct"] == 66.7


def test_build_stats_table_percent_handles_zero_total():
    """A category with total == 0 yields NaN percents, not a divide-by-zero error."""
    import numpy as np

    insertion_coverage = {"total": 10, "in_gene": 4, "intergenic": 6}
    gene_coverage = {"total": 5, "covered": 3, "not_covered": 2}
    dimension_coverage = {
        "deletion_essentiality": {"E": {"total": 0, "covered": 0, "not_covered": 0}},
    }
    stats = build_stats_table(
        insertion_coverage,
        gene_coverage,
        _make_per_chromosome(),
        dimension_coverage=dimension_coverage,
    )
    essential = stats[
        (stats["metric"] == "gene") & (stats["category"] == "deletion_essentiality_E")
    ].iloc[0]
    assert np.isnan(essential["covered_pct"])
    assert np.isnan(essential["not_covered_pct"])


# =============================================================================
# DETAILED GENE EXCEL (one sheet per characterisation_status / deletion_essentiality /
# FYPOviability value)
# =============================================================================
def _make_detailed_table():
    return pd.DataFrame(
        {
            "Systematic ID": [
                "SPAC1F3.01",
                "SPAC1006.02",
                "SPAC1002.07c",
                "SPAC12G12.17",
                "SPAC23H3.15c",
                "SPAC1142.09",
            ],
            "Name": ["rrp6", "asa1", "sat1", "nce101", "ddr48", "SPAC1142.09"],
            "characterisation_status": [
                "biological role published",
                "biological role published",
                "biological role inferred",
                "conserved unknown",
                "conserved unknown",
                "dubious",
            ],
            "FYPOviability": [
                "viable",
                "inviable",
                "viable",
                "unknown",
                "depends_on_conditions",
                "unknown",
            ],
            "DR": [0.653, None, 0.038, 0.007, None, 0.056],
            "DL": [1.645, None, 0.0, 0.0, None, -0.0],
            "deletion_essentiality": ["E", "E", "V", "Not_determined", "V", "Not_determined"],
            "coverage_status": [
                "covered",
                "not_covered",
                "covered",
                "covered",
                "not_covered",
                "covered",
            ],
        }
    )


def test_build_detailed_gene_table_reads_annotation_from_gene_result():
    """Detailed table = gene_result's annotation columns + coverage_status, sorted DR-ascending
    within
    a status."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": ["SPAC1002.02", "SPAC1002.01", "SPAC1002.04c"],
            "Name": ["pom34", "SPAC1002.01", "asa1"],
            "product": ["nucleoporin Pom34", "hypothetical protein", "DASH complex subunit Asa1"],
            "characterisation_status": ["biological role published"] * 3,
            "FYPOviability": ["viable"] * 3,
            "deletion_essentiality": ["V", "Not_determined", "E"],
            "DR": [-0.007, None, 0.733],
            "DL": [0.0, None, 1.645],
            "R2": [0.9, 0.8, 0.7],  # extra fitting column — not carried into the detailed table
        }
    )

    result = build_detailed_gene_table(gene_result)

    assert list(result.columns) == [
        "Systematic ID",
        "Name",
        "product",
        "characterisation_status",
        "FYPOviability",
        "DR",
        "DL",
        "deletion_essentiality",
        "coverage_status",
    ]
    # covered first, then DR ascending (most depleted first — negative DR is the depleted end)
    assert list(result["Systematic ID"]) == ["SPAC1002.02", "SPAC1002.04c", "SPAC1002.01"]
    assert list(result["coverage_status"]) == ["covered", "covered", "not_covered"]


def test_build_undetermined_essentiality_table_keeps_every_uncalled_gene():
    """Every gene with no deletion-library call, whatever PomBase says about its viability."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": [
                "SPAC1002.02",
                "SPAC1002.01",
                "SPAC1002.04c",
                "SPAC1002.03c",
                "SPAC1002.05c",
            ],
            "Name": ["pom34", "SPAC1002.01", "asa1", "gen1", "gen2"],
            "product": ["p"] * 5,
            "characterisation_status": ["biological role published"] * 5,
            "FYPOviability": ["unknown", "unknown", "viable", "unknown", "unknown"],
            "DR": [0.056, -0.996, 0.100, -0.500, None],
            "DL": [0.0, 1.099, 0.0, 0.5, None],
            "gRNA_DR": [-0.1, -1.044, 0.2, -0.3, None],
            "gRNA_DL": [1.0, 2.318, 0.5, 1.5, None],
            # uncalled | uncalled | uncalled (viability called) | called | uncalled, unmeasured
            "deletion_essentiality": [
                "Not_determined",
                "Not_determined",
                "Not_determined",
                "E",
                "Not_determined",
            ],
        }
    )

    result = build_undetermined_essentiality_table(gene_result)

    # SPAC1002.04c is in: this axis ignores FYPO, so the two gap tables are not nested
    assert list(result["Systematic ID"]) == [
        "SPAC1002.01",
        "SPAC1002.02",
        "SPAC1002.04c",
        "SPAC1002.05c",
    ]
    assert list(result["DR"].dropna()) == [-0.996, 0.056, 0.100]  # unmeasured last
    assert list(result.columns) == [c for c in DETAIL_COLUMNS if c in gene_result.columns]


def test_build_fypo_unknown_table_keeps_uncovered_genes_and_sorts_them_last():
    """The wider FYPO-unknown set: no deletion-library condition, unmeasured genes kept."""
    gene_result = pd.DataFrame(
        {
            "Systematic ID": ["SPAC1002.01", "SPAC1002.02", "SPAC1002.03c", "SPAC1002.04c"],
            "Name": ["a", "b", "c", "d"],
            "product": ["p"] * 4,
            "characterisation_status": ["x"] * 4,
            "FYPOviability": ["unknown", "unknown", "unknown", "viable"],
            "DR": [0.056, None, -0.996, -0.500],
            "DL": [0.0, None, 1.099, 0.5],
            "deletion_essentiality": ["Not_determined"] * 4,
        }
    )

    result = build_fypo_unknown_table(gene_result)

    # the viability-called gene is excluded; the unmeasured one sorts last rather than dropping
    assert list(result["Systematic ID"]) == ["SPAC1002.03c", "SPAC1002.01", "SPAC1002.02"]
    assert list(result.columns) == [c for c in DETAIL_COLUMNS if c in gene_result.columns]


def test_write_detailed_gene_excel_sheets_cover_every_category(tmp_path):
    """Every characterisation_status, deletion_essentiality, and FYPOviability value gets its own
    sheet."""
    import openpyxl

    detailed_table = _make_detailed_table()
    out_path = tmp_path / "detailed_genes.xlsx"
    write_detailed_gene_excel(detailed_table, out_path)

    wb = openpyxl.load_workbook(out_path, read_only=True)
    assert set(wb.sheetnames) == {
        "All genes",
        "biological role published",
        "biological role inferred",
        "conserved unknown",
        "dubious",
        "essential",
        "non_essential",
        "essentiality_not_determined",
        "viable",
        "inviable",
        "unknown",
        "depends_on_conditions",
    }
    assert len(wb.sheetnames) == 12


def test_write_detailed_gene_excel_sheet_row_counts_match_value_counts(tmp_path):
    """Each category sheet contains exactly the genes with that category value."""
    import openpyxl

    detailed_table = _make_detailed_table()
    out_path = tmp_path / "detailed_genes.xlsx"
    write_detailed_gene_excel(detailed_table, out_path)

    wb = openpyxl.load_workbook(out_path, read_only=True)

    def _row_count(sheet_name):
        return wb[sheet_name].max_row - 1  # exclude header

    assert _row_count("All genes") == 6
    assert _row_count("biological role published") == 2
    assert _row_count("essential") == 2
    assert _row_count("non_essential") == 2
    assert _row_count("essentiality_not_determined") == 2
    assert _row_count("viable") == 2
    assert _row_count("inviable") == 1
    assert _row_count("unknown") == 2
    assert _row_count("depends_on_conditions") == 1


def test_write_detailed_gene_excel_skips_missing_columns(tmp_path):
    """When deletion_essentiality/FYPOviability columns are absent, only the characterisation_status
    sheets are written."""
    import openpyxl

    detailed_table = _make_detailed_table().drop(columns=["deletion_essentiality", "FYPOviability"])
    out_path = tmp_path / "detailed_genes.xlsx"
    write_detailed_gene_excel(detailed_table, out_path)

    wb = openpyxl.load_workbook(out_path, read_only=True)
    assert set(wb.sheetnames) == {
        "All genes",
        "biological role published",
        "biological role inferred",
        "conserved unknown",
        "dubious",
    }
    assert len(wb.sheetnames) == 5


# =============================================================================
# LFC COVERAGE (cross-dataset coverage by FYPO viability class)
# =============================================================================
def _write_lfc_fixture(tmp_path):
    """Write a tiny LFC + annotations pair and return their paths."""
    lfc = pd.DataFrame(
        {
            "Chr": ["I", "I", "I"],
            "Coordinate": [100, 200, 300],
            "Strand": ["+", "+", "+"],
            "Target": ["TTAA", "TTAA", "TTAA"],
            "YES0": [1.0, 1.0, 1.0],
        }
    )
    lfc_path = tmp_path / "LFC.tsv"
    lfc.to_csv(lfc_path, sep="\t", index=False)

    annotations = pd.DataFrame(
        {
            "Chr": ["I", "I", "I", "I", "I"],
            "Coordinate": [100, 200, 300, 300, 400],
            "Strand": ["+", "+", "+", "+", "+"],
            "Target": ["TTAA", "TTAA", "TTAA", "TTAA", "TTAA"],
            "Systematic ID": ["A", "", "B", "C", "D"],
            "Type": [
                "Coding gene",
                "Intergenic region",
                "Coding gene",
                "Coding gene",
                "Coding gene",
            ],
            "Distance_to_stop_codon": [10, 0, 3, 10, 10],
        }
    )
    annotations_path = tmp_path / "annotations.tsv"
    annotations.to_csv(annotations_path, sep="\t", index=False)
    return lfc_path, annotations_path


def test_build_lfc_gene_table_flags_lfc_and_dr_coverage(tmp_path):
    """LFC coverage needs a passing in-gene insertion in LFC; DR coverage is DR not NaN."""
    lfc_path, annotations_path = _write_lfc_fixture(tmp_path)
    gene_result = pd.DataFrame(
        {
            "Systematic ID": ["A", "B", "C", "D", "E"],
            "FYPOviability": ["inviable", "viable", "viable", "unknown", "viable"],
            "DR": [-0.5, None, 0.1, 0.2, None],
        }
    )

    result = build_lfc_gene_table(lfc_path, annotations_path, gene_result)

    assert list(result.columns) == ["Systematic ID", "FYPOviability", "lfc_covered", "dr_covered"]
    assert list(result["lfc_covered"]) == [True, False, True, False, False]
    assert list(result["dr_covered"]) == [True, False, True, True, False]


def _make_lfc_gene_table():
    """Per-gene coverage flags across every FYPO class plus one unannotated gene."""
    return pd.DataFrame(
        {
            "Systematic ID": ["A", "B", "C", "D", "E", "F", "G", "H"],
            "FYPOviability": [
                "inviable",
                "inviable",
                "viable",
                "viable",
                "viable",
                "depends_on_conditions",
                "unknown",
                None,
            ],
            "lfc_covered": [True, False, True, True, False, True, False, True],
            "dr_covered": [True, True, True, False, False, True, False, True],
        }
    )


def test_summarize_lfc_coverage_rows_columns_and_total():
    """Five fixed rows; a total row over the FYPO-annotated genes only."""
    stats = summarize_lfc_coverage(_make_lfc_gene_table())

    assert list(stats.columns) == [
        "fypo_class",
        "n_total",
        "n_dr",
        "n_lfc",
        "pct_dr",
        "pct_lfc",
    ]
    assert list(stats["fypo_class"]) == [*FYPO_COVERAGE_CLASSES, LFC_TOTAL_LABEL]

    total = stats[stats["fypo_class"] == LFC_TOTAL_LABEL].iloc[0]
    assert total["n_total"] == 7  # the unannotated gene is outside every denominator
    assert total["n_total"] == stats.loc[stats["fypo_class"] != LFC_TOTAL_LABEL, "n_total"].sum()
    assert total["n_lfc"] == 4
    assert total["n_dr"] == 4
    assert total["pct_lfc"] == pytest.approx(4 / 7)


def _make_stats_table(dataset):
    """Five-row stats table shaped like one dataset's lfc_coverage_stats.tsv."""
    return pd.DataFrame(
        {
            "dataset": [dataset] * 5,
            "fypo_class": [*FYPO_COVERAGE_CLASSES, LFC_TOTAL_LABEL],
            "n_total": [10, 20, 5, 5, 40],
            "n_dr": [8, 15, 4, 3, 30],
            "n_lfc": [7, 14, 4, 2, 27],
            "pct_dr": [0.8, 0.75, 0.8, 0.6, 0.75],
            "pct_lfc": [0.7, 0.7, 0.8, 0.4, 0.675],
        }
    )


def test_combine_lfc_coverage_stats_preserves_order_and_columns():
    """Three tables stack to 15 rows in the given dataset order."""
    combined = combine_lfc_coverage_stats(
        [_make_stats_table("A"), _make_stats_table("B"), _make_stats_table("C")]
    )

    assert len(combined) == 15
    assert list(combined["dataset"].drop_duplicates()) == ["A", "B", "C"]
    assert list(combined.columns) == list(_make_stats_table("A").columns)


# =============================================================================
# Genome-wide proportional-width chromosome insertion distribution
# =============================================================================
def _write_fai(path: Path) -> Path:
    """Write a synthetic FASTA index covering main and minor contigs."""
    lines = [
        "chr_II_telomeric_gap\t20000\t0\t60\t61",
        "I\t500000\t0\t60\t61",
        "II\t300000\t0\t60\t61",
        "III\t200000\t0\t60\t61",
        "mitochondrial\t19433\t0\t60\t61",
    ]
    path.write_text("\n".join(lines) + "\n")
    return path


def _make_genomewide_annotations() -> pd.DataFrame:
    """MultiIndex annotations across main chromosomes plus two minor contigs."""
    idx = pd.MultiIndex.from_tuples(
        [
            ("I", 5_000, "+", "TTAA"),
            ("I", 15_000, "+", "TTAA"),
            ("I", 15_000, "-", "TTAA"),
            ("II", 25_000, "-", "TTAA"),
            ("III", 195_000, "+", "TTAA"),
            ("chr_II_telomeric_gap", 1_500, "+", "TTAA"),
            ("mitochondrial", 2_000, "-", "TTAA"),
        ],
        names=["Chr", "Coordinate", "Strand", "Target"],
    )
    return pd.DataFrame({"Type": ["Coding gene"] * len(idx)}, index=idx)


def test_read_chromosome_lengths_reads_fai_in_requested_order(tmp_path: Path):
    """Parses requested contigs in order and fails fast on missing chromosomes."""
    fai = _write_fai(tmp_path / "genome.fa.fai")
    lengths = read_chromosome_lengths(fai, ("I", "II", "III"))
    assert list(lengths.items()) == [("I", 500_000), ("II", 300_000), ("III", 200_000)]

    with pytest.raises(ValueError, match="missing chromosomes"):
        read_chromosome_lengths(fai, ("I", "IV"))


def test_genomewide_insertion_distribution_bins_strands_and_drops_minor_contigs():
    """Bins + and - insertions across main chromosomes and drops minor contigs."""
    chrom_lengths = {"I": 50_000, "II": 30_000, "III": 200_000}
    binned = genomewide_insertion_distribution_frame(
        _make_genomewide_annotations(), chrom_lengths, bin_size_bp=10_000
    )

    assert set(binned["Chr"]) == {"I", "II", "III"}
    totals = binned.groupby("Chr")[["plus_count", "minus_count"]].sum()
    assert totals.loc["I", "plus_count"] == 2
    assert totals.loc["I", "minus_count"] == 1
    assert totals.loc["II", "plus_count"] == 0
    assert totals.loc["II", "minus_count"] == 1
    assert totals.loc["III", "plus_count"] == 1
    assert totals.loc["III", "minus_count"] == 0

    with pytest.raises(ValueError, match="missing required columns/index levels"):
        genomewide_insertion_distribution_frame(pd.DataFrame({"foo": [1]}), chrom_lengths)


def test_genomewide_distribution_figure_has_proportional_widths_and_writes_dual_outputs(
    tmp_path: Path,
):
    """Axes widths scale with chromosome length, left spines align, and both files save."""
    chrom_lengths = {"I": 5_579_133, "II": 4_539_804, "III": 2_452_883}
    binned = genomewide_insertion_distribution_frame(
        _make_genomewide_annotations(), chrom_lengths, bin_size_bp=10_000
    )

    fig, axes = build_genomewide_distribution_figure(binned, chrom_lengths, bin_size_bp=10_000)
    assert len(axes) == 3

    positions = [ax.get_position() for ax in axes]
    assert positions[0].x0 == pytest.approx(positions[1].x0)
    assert positions[0].x0 == pytest.approx(positions[2].x0)
    assert positions[0].width / positions[1].width == pytest.approx(
        chrom_lengths["I"] / chrom_lengths["II"], rel=1e-4
    )
    assert positions[0].width / positions[2].width == pytest.approx(
        chrom_lengths["I"] / chrom_lengths["III"], rel=1e-4
    )
    for ax in axes:
        low, high = ax.get_ylim()
        assert low == pytest.approx(-high)
    plt.close(fig)

    stem = tmp_path / "coverage_insertion_distribution_genomewide"
    render_genomewide_distribution_figure(binned, chrom_lengths, stem, bin_size_bp=10_000)
    assert stem.parent.joinpath(f"{stem.name}.pdf").exists()
    assert stem.parent.joinpath(f"{stem.name}.review.png").exists()


def test_read_genome_landmarks_parses_yaml_and_validates_schema(tmp_path: Path):
    """Loads real genome_landmarks.yaml and fails fast on missing keys or invalid spans."""
    centromeres, left_ends, right_starts = read_genome_landmarks(
        Path("config/genome_landmarks.yaml"), ("I", "II", "III")
    )
    assert list(centromeres) == ["I", "II", "III"]
    assert list(left_ends) == ["I", "II", "III"]
    assert list(right_starts) == ["I", "II", "III"]
    for chrom in ("I", "II", "III"):
        start, end = centromeres[chrom]
        assert start < end
        assert left_ends[chrom] < right_starts[chrom]

    missing_keys = tmp_path / "missing_keys.yaml"
    missing_keys.write_text("centromere_positions: {}\n")
    with pytest.raises(ValueError, match="chromosome_end"):
        read_genome_landmarks(missing_keys)

    missing_chrom = tmp_path / "missing_chrom.yaml"
    missing_chrom.write_text(
        "centromere_positions:\n  I: [10, 20]\n"
        "chromosome_end:\n  left:\n    I: 5\n  right:\n    I: 30\n"
    )
    with pytest.raises(ValueError, match="missing chromosomes"):
        read_genome_landmarks(missing_chrom, ("I", "II"))

    bad_span = tmp_path / "bad_span.yaml"
    bad_span.write_text(
        "centromere_positions:\n  I: [20, 20]\n"
        "chromosome_end:\n  left:\n    I: 5\n  right:\n    I: 30\n"
    )
    with pytest.raises(ValueError, match="Invalid centromere span"):
        read_genome_landmarks(bad_span, ("I",))


def test_genomewide_distribution_figure_with_landmarks_draws_true_width_caps_and_legend(
    tmp_path: Path,
):
    """Option 1+B renders 5-item legend, padded xlim, cen labels, and exact true-width caps."""
    chrom_lengths = {"I": 5_579_133, "II": 4_539_804, "III": 2_452_883}
    centromeres, left_ends, right_starts = read_genome_landmarks(
        Path("config/genome_landmarks.yaml"), ("I", "II", "III")
    )
    landmarks = ChromosomeLandmarks(
        centromeres=centromeres, left_ends=left_ends, right_starts=right_starts
    )
    binned = genomewide_insertion_distribution_frame(
        _make_genomewide_annotations(), chrom_lengths, bin_size_bp=10_000
    )

    fig, axes = build_genomewide_distribution_figure(
        binned, chrom_lengths, bin_size_bp=10_000, landmarks=landmarks
    )
    assert len(fig.legends) == 1
    assert [text.get_text() for text in fig.legends[0].get_texts()] == [
        "Plus (+) strand",
        "Minus (\u2212) strand",
        "Centromere",
        "Telomere",
        "rDNA (rRNA)",
    ]
    for ax, expected_cen in zip(axes, ("cen1", "cen2", "cen3"), strict=True):
        assert ax.get_xlim()[0] < 0.0
        assert expected_cen in [text.get_text() for text in ax.texts]

    chr3_caps = sorted(
        (patch for patch in axes[2].patches if isinstance(patch, Rectangle) and patch.get_y() > 0),
        key=lambda patch: patch.get_x(),
    )
    assert len(chr3_caps) == 2
    assert chr3_caps[0].get_width() == pytest.approx(left_ends["III"] / 1e6)
    assert chr3_caps[1].get_width() == pytest.approx(
        (chrom_lengths["III"] - right_starts["III"]) / 1e6
    )
    plt.close(fig)

    stem = tmp_path / "coverage_insertion_distribution_genomewide"
    render_genomewide_distribution_figure(
        binned, chrom_lengths, stem, bin_size_bp=10_000, landmarks=landmarks
    )
    assert stem.parent.joinpath(f"{stem.name}.pdf").exists()
    assert stem.parent.joinpath(f"{stem.name}.review.png").exists()
