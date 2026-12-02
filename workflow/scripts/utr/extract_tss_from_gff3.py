#!/usr/bin/env python3

"""
Extract TSS Coordinates from a PomBase GFF3
===========================================

Stage 0 of the UTR split: read a PomBase GFF3 and write the gene- and
transcript-level TSS tables. The TSS is the 5' end of the feature on its
strand (``start`` on ``+``, ``end`` on ``-``), in 1-based, inclusive GFF3
coordinates.

The gene table has: Systematic ID, Gene, Chr, Strand, TSS_coordinate,
Start_codon_coordinate, Stop_codon_coordinate, Gene_type. The transcript table
adds Transcript_ID, Transcript_type, and Has_five_prime_UTR. Both codon columns
follow DIT_HAP_snakemake's CDS-boundary method (start: min CDS start on ``+``,
max CDS end on ``-``; stop: max CDS end on ``+``, min CDS start on ``-``) and
are filled only for protein-coding genes / mRNA transcripts.

Input
-----
- ``Schizosaccharomyces_pombe_all_chromosomes.gff3`` (PomBase release).

Output
------
- ``tss_gene.tsv``: one row per gene.
- ``tss_transcript.tsv``: one row per transcript-level feature.

Usage
-----
    python workflow/scripts/utr/extract_tss_from_gff3.py \\
        --gff3 resources/external/pombase/2026-06-01/genome_sequence_and_features/\\
        Schizosaccharomyces_pombe_all_chromosomes.gff3 \\
        --output-gene results/4b_utr/reference/2026-06-01/tss_gene.tsv \\
        --output-transcript results/4b_utr/reference/2026-06-01/tss_transcript.tsv

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-10-22
Version:  3.1.0
"""

# =============================================================================
# IMPORTS
# =============================================================================
# 1. Standard Library Imports
import argparse
from dataclasses import dataclass
from pathlib import Path
import sys

# 2. Project Path Setup & Imports
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.append(str((SCRIPT_DIR / "../../src").resolve()))

# 3. Third-party Imports
from loguru import logger

from logging_setup import setup_logger
from utr.tss import build_gene_table, build_transcript_table, parse_gff


# =============================================================================
# CONFIGURATION & DATACLASSES
# =============================================================================
@dataclass(kw_only=True, slots=True, frozen=True)
class ExtractTSSConfig:
    """Input GFF3 and the gene- and transcript-level output tables."""

    gff3: Path
    output_gene: Path
    output_transcript: Path

    def validate(self) -> None:
        """Raise ValueError if the GFF3 is missing, then ensure output directories exist."""
        if not self.gff3.exists():
            raise ValueError(f"Required input not found: {self.gff3}")
        for output in [self.output_gene, self.output_transcript]:
            output.parent.mkdir(parents=True, exist_ok=True)


# =============================================================================
# CORE LOGIC
# =============================================================================
@logger.catch(reraise=True)
def run(config: ExtractTSSConfig) -> None:
    """Parse the GFF3, build both TSS tables, and write them as TSV."""
    config.validate()
    gff = parse_gff(config.gff3)

    gene_table = build_gene_table(gff)
    transcript_table = build_transcript_table(gff)

    gene_table.to_csv(config.output_gene, sep="\t", index=False)
    transcript_table.to_csv(config.output_transcript, sep="\t", index=False)
    logger.success(
        f"TSS extracted for {len(gene_table):,} genes / {len(transcript_table):,} transcripts "
        f"-> {config.output_gene.parent}"
    )


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments and return the populated namespace."""
    parser = argparse.ArgumentParser(
        description="Extract gene/transcript TSS coordinates from a PomBase GFF3"
    )
    parser.add_argument(
        "--gff3",
        type=Path,
        required=True,
        help="PomBase Schizosaccharomyces_pombe_all_chromosomes.gff3",
    )
    parser.add_argument("--output-gene", type=Path, required=True, help="Output gene-level TSS TSV")
    parser.add_argument(
        "--output-transcript", type=Path, required=True, help="Output transcript-level TSS TSV"
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable verbose (DEBUG) logging"
    )
    return parser.parse_args()


def main() -> int:
    """Main orchestrator: build config, run the extraction, report results."""
    args = parse_args()
    setup_logger(log_level="DEBUG" if args.verbose else "INFO")
    try:
        run(
            ExtractTSSConfig(
                gff3=args.gff3,
                output_gene=args.output_gene,
                output_transcript=args.output_transcript,
            )
        )
    except ValueError as e:
        logger.error(f"Error: {e}")
        return 1
    return 0


if __name__ == "__main__":
    setup_logger()
    sys.exit(main())
