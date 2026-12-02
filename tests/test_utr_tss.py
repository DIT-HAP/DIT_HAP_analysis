"""Tests for workflow/src/utr/tss.py — GFF3 gene/transcript TSS extraction."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import pytest
from workflow.src.utr.tss import (
    TRANSCRIPT_TSS_COLUMNS,
    TSS_COLUMNS,
    build_gene_table,
    build_transcript_table,
    parse_gff,
)

POMBASE_GFF3 = (
    Path(__file__).resolve().parents[1]
    / "resources/external/pombase/2026-06-01/genome_sequence_and_features"
    / "Schizosaccharomyces_pombe_all_chromosomes.gff3"
)

SYNTHETIC_GFF = """##gff-version 3
I\tPomBase\tgene\t100\t500\t.\t+\t.\tID=SPAC001.01;Name=abc;so_term_name=protein_coding_gene
I\tPomBase\tmRNA\t100\t500\t.\t+\t.\tID=SPAC001.01.1;Parent=SPAC001.01
I\tPomBase\tfive_prime_UTR\t100\t149\t.\t+\t.\tID=SPAC001.01.1:five_prime_UTR:1;Parent=SPAC001.01.1
I\tPomBase\tCDS\t150\t500\t.\t+\t0\tID=SPAC001.01.1:exon:1;Parent=SPAC001.01.1
I\tPomBase\tgene\t2000\t2500\t.\t-\t.\tID=SPAC002.02c;so_term_name=lncRNA_gene
I\tPomBase\tlncRNA\t2000\t2500\t.\t-\t.\tID=SPAC002.02c.1;Parent=SPAC002.02c
I\tPomBase\tgene\t3000\t3600\t.\t+\t.\tID=SPAC003.03;Name=multi;so_term_name=protein_coding_gene
I\tPomBase\tmRNA\t3000\t3600\t.\t+\t.\tID=SPAC003.03.1;Parent=SPAC003.03
I\tPomBase\tCDS\t3000\t3600\t.\t+\t0\tID=SPAC003.03.1:CDS:1;Parent=SPAC003.03.1
I\tPomBase\tmRNA\t3100\t3600\t.\t+\t.\tID=SPAC003.03.2;Parent=SPAC003.03
I\tPomBase\tCDS\t3100\t3600\t.\t+\t0\tID=SPAC003.03.2:CDS:1;Parent=SPAC003.03.2
II\tPomBase\tgene\t10\t100\t.\t+\t.\tID=SPB004.04;Name=pg;so_term_name=pseudogene
II\tPomBase\tpseudogenic_transcript\t10\t100\t.\t+\t.\tID=SPB004.04.1;Parent=SPB004.04
II\tPomBase\tCDS\t20\t100\t.\t+\t0\tID=SPB004.04.1:CDS:1;Parent=SPB004.04.1
II\tPomBase\tgene\t200\t300\t.\t-\t.\tID=SPB005.05c;Name=old;gene_type=snRNA_gene
II\tPomBase\tsnRNA\t200\t300\t.\t-\t.\tID=SPB005.05c.1;Parent=SPB005.05c
"""


def _parse(tmp_path: Path):
    gff3_path = tmp_path / "synthetic.gff3"
    gff3_path.write_text(SYNTHETIC_GFF)
    return parse_gff(gff3_path)


def test_parse_gff_has_systematic_id(tmp_path):
    """The parsed feature table carries a Systematic ID for every row."""
    gff = _parse(tmp_path)
    assert len(gff) == 16
    assert gff["Systematic ID"].notna().all()
    assert gff.loc[gff["Feature"] == "gene", "Systematic ID"].tolist() == [
        "SPAC001.01",
        "SPAC002.02c",
        "SPAC003.03",
        "SPB004.04",
        "SPB005.05c",
    ]


def test_gene_table_columns_and_rows(tmp_path):
    """Exactly the expected columns, one row per gene."""
    table = build_gene_table(_parse(tmp_path))
    assert list(table.columns) == TSS_COLUMNS
    assert len(table) == 5


def test_gene_strand_aware_tss(tmp_path):
    """TSS is start on + and end on -."""
    table = build_gene_table(_parse(tmp_path)).set_index("Systematic ID")
    assert table.loc["SPAC001.01", "TSS_coordinate"] == 100
    assert table.loc["SPAC002.02c", "TSS_coordinate"] == 2500
    assert table.loc["SPB005.05c", "TSS_coordinate"] == 300


def test_gene_missing_name_is_blank(tmp_path):
    """A gene without a Name attribute gets an empty Gene value."""
    table = build_gene_table(_parse(tmp_path)).set_index("Systematic ID")
    assert table.loc["SPAC002.02c", "Gene"] == ""


def test_gene_type_normalization_and_legacy_fallback(tmp_path):
    """so_term_name loses `_gene`; older GFF3s fall back to `gene_type`."""
    table = build_gene_table(_parse(tmp_path)).set_index("Systematic ID")
    assert table.loc["SPAC001.01", "Gene_type"] == "protein_coding"
    assert table.loc["SPAC002.02c", "Gene_type"] == "lncRNA"
    assert table.loc["SPB004.04", "Gene_type"] == "pseudogene"
    assert table.loc["SPB005.05c", "Gene_type"] == "snRNA"


def test_multi_transcript_gene_keeps_outer_tss_once(tmp_path):
    """A two-transcript gene yields one gene row with the gene feature's outer TSS."""
    table = build_gene_table(_parse(tmp_path))
    rows = table[table["Systematic ID"] == "SPAC003.03"]
    assert len(rows) == 1
    assert rows["TSS_coordinate"].item() == 3000


def test_gene_start_codon(tmp_path):
    """Start codon is the first CDS base; non-coding genes and pseudogenes stay blank."""
    table = build_gene_table(_parse(tmp_path)).set_index("Systematic ID")
    assert table.loc["SPAC001.01", "Start_codon_coordinate"] == 150
    assert table.loc["SPAC003.03", "Start_codon_coordinate"] == 3000
    assert pd.isna(table.loc["SPAC002.02c", "Start_codon_coordinate"])
    assert pd.isna(table.loc["SPB004.04", "Start_codon_coordinate"])


def test_gene_stop_codon(tmp_path):
    """Stop codon is the last CDS base; non-coding genes and pseudogenes stay blank."""
    table = build_gene_table(_parse(tmp_path)).set_index("Systematic ID")
    assert table.loc["SPAC001.01", "Stop_codon_coordinate"] == 500
    assert table.loc["SPAC003.03", "Stop_codon_coordinate"] == 3600
    assert pd.isna(table.loc["SPAC002.02c", "Stop_codon_coordinate"])
    assert pd.isna(table.loc["SPB004.04", "Stop_codon_coordinate"])


def test_gene_sort_order(tmp_path):
    """Chromosomes follow CHR_ORDER, then TSS, then systematic ID."""
    table = build_gene_table(_parse(tmp_path))
    assert table["Chr"].tolist() == ["I", "I", "I", "II", "II"]
    assert table["TSS_coordinate"].tolist() == [100, 2500, 3000, 10, 300]


def test_transcript_table_columns_and_rows(tmp_path):
    """The transcript table adds the three transcript columns and has one row per transcript."""
    table = build_transcript_table(_parse(tmp_path))
    assert list(table.columns) == TRANSCRIPT_TSS_COLUMNS
    assert len(table) == 6


def test_transcript_strand_aware_tss(tmp_path):
    """Transcript TSS is start on + and end on -."""
    table = build_transcript_table(_parse(tmp_path)).set_index("Transcript_ID")
    assert table.loc["SPAC001.01.1", "TSS_coordinate"] == 100
    assert table.loc["SPAC002.02c.1", "TSS_coordinate"] == 2500
    assert table.loc["SPB005.05c.1", "TSS_coordinate"] == 300


def test_transcript_alternative_tss(tmp_path):
    """A two-transcript gene keeps both transcript TSSs."""
    table = build_transcript_table(_parse(tmp_path))
    rows = table[table["Systematic ID"] == "SPAC003.03"]
    assert rows["Transcript_ID"].tolist() == ["SPAC003.03.1", "SPAC003.03.2"]
    assert rows["TSS_coordinate"].tolist() == [3000, 3100]


def test_transcript_start_codon(tmp_path):
    """Each mRNA gets its own CDS start; non-coding transcripts stay blank."""
    table = build_transcript_table(_parse(tmp_path)).set_index("Transcript_ID")
    assert table.loc["SPAC001.01.1", "Start_codon_coordinate"] == 150
    assert table.loc["SPAC003.03.1", "Start_codon_coordinate"] == 3000
    assert table.loc["SPAC003.03.2", "Start_codon_coordinate"] == 3100
    assert pd.isna(table.loc["SPAC002.02c.1", "Start_codon_coordinate"])
    assert pd.isna(table.loc["SPB004.04.1", "Start_codon_coordinate"])


def test_transcript_stop_codon(tmp_path):
    """Each mRNA gets its own CDS end; non-coding transcripts stay blank."""
    table = build_transcript_table(_parse(tmp_path)).set_index("Transcript_ID")
    assert table.loc["SPAC001.01.1", "Stop_codon_coordinate"] == 500
    assert table.loc["SPAC003.03.1", "Stop_codon_coordinate"] == 3600
    assert table.loc["SPAC003.03.2", "Stop_codon_coordinate"] == 3600
    assert pd.isna(table.loc["SPAC002.02c.1", "Stop_codon_coordinate"])
    assert pd.isna(table.loc["SPB004.04.1", "Stop_codon_coordinate"])


def test_transcript_has_five_prime_utr(tmp_path):
    """Only transcripts named by a five_prime_UTR feature are flagged True."""
    table = build_transcript_table(_parse(tmp_path)).set_index("Transcript_ID")
    assert bool(table.loc["SPAC001.01.1", "Has_five_prime_UTR"]) is True
    assert bool(table.loc["SPAC003.03.1", "Has_five_prime_UTR"]) is False


def test_transcript_gene_metadata(tmp_path):
    """Transcript rows carry the parent gene's name and normalized type."""
    table = build_transcript_table(_parse(tmp_path)).set_index("Transcript_ID")
    assert table.loc["SPAC001.01.1", "Gene"] == "abc"
    assert table.loc["SPAC001.01.1", "Gene_type"] == "protein_coding"
    assert table.loc["SPAC002.02c.1", "Gene"] == ""
    assert table.loc["SPAC002.02c.1", "Gene_type"] == "lncRNA"


@pytest.mark.skipif(not POMBASE_GFF3.exists(), reason="requires PomBase 2026-06-01 GFF3")
def test_real_pombase_release_counts():
    """Regression guard for the pinned 2026-06-01 release."""
    gff = parse_gff(POMBASE_GFF3)
    gene_table = build_gene_table(gff)
    transcript_table = build_transcript_table(gff)

    assert len(gene_table) == 12_685
    assert len(transcript_table) == 12_698
    assert transcript_table["Has_five_prime_UTR"].sum() == 4_531
    assert (transcript_table.groupby("Systematic ID").size() > 1).sum() == 13
    tss_min = transcript_table.groupby("Systematic ID")["TSS_coordinate"].min()
    tss_max = transcript_table.groupby("Systematic ID")["TSS_coordinate"].max()
    assert (tss_min != tss_max).sum() == 8

    assert gene_table["Start_codon_coordinate"].notna().sum() == 5_126
    assert gene_table["Stop_codon_coordinate"].notna().sum() == 5_126
    assert transcript_table["Start_codon_coordinate"].notna().sum() == 5_137
    assert transcript_table["Stop_codon_coordinate"].notna().sum() == 5_137

    genes = gene_table.set_index("Systematic ID")
    assert genes.loc["SPAC1002.01", "TSS_coordinate"] == 1_798_347
    assert genes.loc["SPAC1002.03c", "TSS_coordinate"] == 1_803_070
    assert genes.loc["SPAC1002.02", "Start_codon_coordinate"] == 1_799_128
    assert genes.loc["SPAC1002.03c", "Start_codon_coordinate"] == 1_802_983
