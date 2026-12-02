"""
TSS Extraction from PomBase GFF3
================================

Read a PomBase GFF3 with pandas and derive the TSS of every gene and
transcript: the 5' end of the feature on its strand (``start`` on ``+``,
``end`` on ``-``), in the GFF3's 1-based, inclusive coordinates.

Gene-level rows come from ``gene`` features; transcript-level rows come from the
eight transcript feature types PomBase emits. ``Gene_type`` is the gene's
``so_term_name`` with the trailing ``_gene`` stripped (``protein_coding``,
``lncRNA``, ``pseudogene``, ...), falling back to the legacy ``gene_type``
attribute. ``Gene`` is ``Name``, blank when absent.

``Start_codon_coordinate`` follows DIT_HAP_snakemake's CDS-boundary method: the
first CDS base in transcript orientation (``min`` CDS start on ``+``, ``max``
CDS end on ``-``). ``Stop_codon_coordinate`` is the last CDS base (``max`` CDS
end on ``+``, ``min`` CDS start on ``-``). Both are filled only for coding
genes/transcripts (protein-coding genes / ``mRNA``); non-coding rows and
pseudogenes stay blank.

Input
-----
- A PomBase ``Schizosaccharomyces_pombe_all_chromosomes.gff3``.

Output
------
- A gene-level frame with eight columns: Systematic ID, Gene, Chr, Strand,
  TSS_coordinate, Start_codon_coordinate, Stop_codon_coordinate, Gene_type.
- A transcript-level frame with those eight plus Transcript_ID,
  Transcript_type, and Has_five_prime_UTR.

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-10-22
Version:  3.1.0
"""

# =============================================================================
# IMPORTS
# =============================================================================
# 1. Standard Library Imports
from pathlib import Path
import re

# 2. Data Processing Imports
import pandas as pd

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
GFF_COLUMNS = ["Chr", "Source", "Feature", "Start", "End", "Score", "Strand", "Frame", "Attribute"]
CHR_ORDER = ["chr_II_telomeric_gap", "I", "II", "III", "mating_type_region", "mitochondrial"]
TSS_COLUMNS = [
    "Systematic ID",
    "Gene",
    "Chr",
    "Strand",
    "TSS_coordinate",
    "Start_codon_coordinate",
    "Stop_codon_coordinate",
    "Gene_type",
]
TRANSCRIPT_TSS_COLUMNS = [*TSS_COLUMNS, "Transcript_ID", "Transcript_type", "Has_five_prime_UTR"]

TRANSCRIPT_FEATURE_TYPES = frozenset(
    {
        "mRNA",
        "lncRNA",
        "tRNA",
        "snoRNA",
        "rRNA",
        "sncRNA",
        "snRNA",
        "pseudogenic_transcript",
    }
)

SYSTEMATIC_ID_PATTERN = re.compile(r"ID=(\S+?)(?:$|(?:|\.\d(?::\S+|));)")
TRANSCRIPT_ID_PATTERN = re.compile(r"ID=([^:;]+)")
NAME_PATTERN = re.compile(r"Name=([^;]+)")
GENE_TYPE_PATTERN = re.compile(r"so_term_name=([^;]+)")
LEGACY_GENE_TYPE_PATTERN = re.compile(r"gene_type=([^;]+)")
PARENT_PATTERN = re.compile(r"Parent=([^;]+)")


# =============================================================================
# CORE LOGIC
# =============================================================================
def parse_gff(gff_path: Path) -> pd.DataFrame:
    """Read a PomBase GFF3 and add its Systematic ID and Transcript columns."""
    gff = pd.read_csv(
        gff_path,
        sep="\t",
        comment="#",
        names=GFF_COLUMNS,
        dtype={"Chr": str, "Start": pd.Int64Dtype(), "End": pd.Int64Dtype()},
    )
    gff["Systematic ID"] = gff["Attribute"].str.extract(SYSTEMATIC_ID_PATTERN, expand=False)
    gff["Transcript"] = _transcript_ids(gff)
    gff["Chr"] = pd.Categorical(gff["Chr"], categories=CHR_ORDER, ordered=True)
    return gff


def build_gene_table(gff: pd.DataFrame) -> pd.DataFrame:
    """One row per gene with its strand-aware TSS and start codon."""
    genes = gff[gff["Feature"] == "gene"].copy()
    genes["Gene"] = genes["Attribute"].str.extract(NAME_PATTERN, expand=False).fillna("")
    genes["Gene_type"] = genes["Attribute"].str.extract(GENE_TYPE_PATTERN, expand=False)
    genes["Gene_type"] = genes["Gene_type"].fillna(
        genes["Attribute"].str.extract(LEGACY_GENE_TYPE_PATTERN, expand=False)
    )
    genes["Gene_type"] = genes["Gene_type"].str.replace(r"_gene$", "", regex=True)
    genes["TSS_coordinate"] = genes["Start"].where(genes["Strand"] == "+", genes["End"])
    genes["Start_codon_coordinate"] = (
        genes["Systematic ID"]
        .map(_start_codons(gff, "Systematic ID"))
        .where(genes["Gene_type"] == "protein_coding")
    )
    genes["Stop_codon_coordinate"] = (
        genes["Systematic ID"]
        .map(_stop_codons(gff, "Systematic ID"))
        .where(genes["Gene_type"] == "protein_coding")
    )
    return (
        genes[TSS_COLUMNS]
        .sort_values(["Chr", "TSS_coordinate", "Systematic ID"], kind="stable")
        .reset_index(drop=True)
    )


def _transcript_ids(gff: pd.DataFrame) -> pd.Series:
    """Transcript ID for transcript rows (ID) and their child features (Parent)."""
    is_transcript = gff["Feature"].isin(TRANSCRIPT_FEATURE_TYPES)
    transcript_ids = gff["Attribute"].str.extract(TRANSCRIPT_ID_PATTERN, expand=False)
    parent_ids = gff["Attribute"].str.extract(PARENT_PATTERN, expand=False)
    return transcript_ids.where(is_transcript, parent_ids)


def _start_codons(gff: pd.DataFrame, group_key: str) -> pd.Series:
    """First CDS base per gene/transcript: min CDS start on +, max CDS end on -."""
    cds = gff[gff["Feature"] == "CDS"].copy()
    cds["Start_codon"] = cds["Start"].where(cds["Strand"] == "+", cds["End"])
    plus = cds.loc[cds["Strand"] == "+"].groupby(group_key)["Start_codon"].min()
    minus = cds.loc[cds["Strand"] == "-"].groupby(group_key)["Start_codon"].max()
    combined = pd.concat([plus, minus])
    return combined.groupby(level=0).first() if not combined.empty else combined


def _stop_codons(gff: pd.DataFrame, group_key: str) -> pd.Series:
    """Last CDS base per gene/transcript: max CDS end on +, min CDS start on -."""
    cds = gff[gff["Feature"] == "CDS"].copy()
    cds["Stop_codon"] = cds["End"].where(cds["Strand"] == "+", cds["Start"])
    plus = cds.loc[cds["Strand"] == "+"].groupby(group_key)["Stop_codon"].max()
    minus = cds.loc[cds["Strand"] == "-"].groupby(group_key)["Stop_codon"].min()
    combined = pd.concat([plus, minus])
    return combined.groupby(level=0).first() if not combined.empty else combined


def _five_prime_utr_parents(gff: pd.DataFrame) -> set[str]:
    """Transcript IDs named as a Parent by at least one five_prime_UTR feature."""
    parents: set[str] = set()
    for attribute in gff.loc[gff["Feature"] == "five_prime_UTR", "Attribute"]:
        match = PARENT_PATTERN.search(attribute)
        if match:
            parents.update(match.group(1).split(","))
    return parents


def build_transcript_table(gff: pd.DataFrame) -> pd.DataFrame:
    """One row per transcript-level feature, with its gene metadata and start codon."""
    gene_metadata = build_gene_table(gff)[["Systematic ID", "Gene", "Gene_type"]]
    transcripts = gff[gff["Feature"].isin(TRANSCRIPT_FEATURE_TYPES)].copy()
    transcripts["Transcript_ID"] = transcripts["Transcript"]
    transcripts["Transcript_type"] = transcripts["Feature"]
    transcripts["Has_five_prime_UTR"] = transcripts["Transcript_ID"].isin(
        _five_prime_utr_parents(gff)
    )
    transcripts["TSS_coordinate"] = transcripts["Start"].where(
        transcripts["Strand"] == "+", transcripts["End"]
    )
    transcripts["Start_codon_coordinate"] = (
        transcripts["Transcript_ID"]
        .map(_start_codons(gff, "Transcript"))
        .where(transcripts["Transcript_type"] == "mRNA")
    )
    transcripts["Stop_codon_coordinate"] = (
        transcripts["Transcript_ID"]
        .map(_stop_codons(gff, "Transcript"))
        .where(transcripts["Transcript_type"] == "mRNA")
    )
    table = transcripts.merge(gene_metadata, on="Systematic ID", how="left")
    return (
        table[TRANSCRIPT_TSS_COLUMNS]
        .sort_values(["Chr", "TSS_coordinate", "Systematic ID", "Transcript_ID"], kind="stable")
        .reset_index(drop=True)
    )
