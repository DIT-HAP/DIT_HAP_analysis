# =============================================================================
# 4b_utr.smk — UTR insertion classification (deterministic part of Batch C)
# =============================================================================
#
# Per-dataset: classifies intergenic insertions near gene boundaries as 5UTR or
# 3UTR (strand-aware, distance_threshold=400bp). The release/ annotations model
# each intergenic interval by its two flanking genes (pipe-separated
# Name/Systematic ID/Strand_Interval), so the script resolves each interval to a
# parental gene before the strand-aware call. Merges with insertion- + gene-level
# fitting stats, computes um_ratio (insertion DR / gene DR) and A_ratio.
#
# Split into 2 rules so the loading/normalizing step and the core classification
# step are independently re-runnable (same shape as 2b_verification.smk's
# prepare -> analysis split; this module only produces a stats TSV, no figure,
# so there's no separate "figure" rule):
#   prepare_utr_data        -> fitting_results / annotations / gene_result
#                               parquet intermediates
#   classify_utr_insertions -> utr_insertion_stats.tsv
# The human-review notebook is notebooks/domain_analysis/review_utr_insertions.ipynb
# (Task 9), which reads the classify_utr_insertions rule's utr_insertion_stats.tsv.
#
# Stage 0 is the dataset-independent reference layer: extract_tss_reference
# parses the pinned PomBase GFF3 once into the gene- and transcript-level TSS
# tables that the 5'UTR interval construction consumes. Like 1c_annotate.smk's
# reference, it depends only on config/datasets.yaml's reference.pombase_version
# (DATASETS["reference"]["pombase_version"]), not on any DIT-HAP project.

# Parquet intermediates shared by the classification rule.
_UWORK = "results/4b_utr/{dataset}/_work"

# Reference TSS tables (dataset-independent; version pinned by config/datasets.yaml).
_POMBASE_VERSION = DATASETS["reference"]["pombase_version"]
_POMBASE_GENOME_DIR = (
    f"resources/external/pombase/{_POMBASE_VERSION}/genome_sequence_and_features"
)
_TSS_REF = f"results/4b_utr/reference/{_POMBASE_VERSION}"


rule extract_tss_reference:
    input:
        gff3=f"{_POMBASE_GENOME_DIR}/Schizosaccharomyces_pombe_all_chromosomes.gff3",
        # Track the code too: shell rules hash only the command string, so
        # without these inputs an edited parser would not trigger a re-run.
        script="workflow/scripts/utr/extract_tss_from_gff3.py",
        library="workflow/src/utr/tss.py",
    output:
        gene=f"{_TSS_REF}/tss_gene.tsv",
        transcript=f"{_TSS_REF}/tss_transcript.tsv",
    log:
        "logs/4b_utr/extract_tss_reference.log",
    conda:
        "../envs/statistics_and_figure_plotting.yml",
    message:
        f"*** [utr] Extracting TSS coordinates from PomBase {_POMBASE_VERSION}..."
    shell:
        """
        python workflow/scripts/utr/extract_tss_from_gff3.py \
            --gff3 {input.gff3} \
            --output-gene {output.gene} \
            --output-transcript {output.transcript} &> {log}
        """


rule prepare_utr_data:
    input:
        fitting_results=lambda wc: (
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets'][wc.dataset]['release_dir']}/insertion_level/fitting_results.tsv"
        ),
        annotations=lambda wc: (
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets'][wc.dataset]['release_dir']}/insertion_level/annotations.tsv.gz"
        ),
        gene_level=lambda wc: (
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets'][wc.dataset]['release_dir']}/gene_level/fitting_results.tsv"
        ),
    output:
        fitting_results=f"{_UWORK}/fitting_results.parquet",
        annotations=f"{_UWORK}/annotations.parquet",
        gene_result=f"{_UWORK}/gene_result.parquet",
    log:
        "logs/4b_utr/prepare_utr_data_{dataset}.log",
    conda:
        "../envs/statistics_and_figure_plotting.yml"
    message:
        "*** [utr] Preparing UTR data for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/utr/prepare_utr_data.py \
            --fitting-results {input.fitting_results} \
            --annotations {input.annotations} \
            --gene-level {input.gene_level} \
            --output-fitting-results {output.fitting_results} \
            --output-annotations {output.annotations} \
            --output-gene-result {output.gene_result} &> {log}
        """


rule classify_utr_insertions:
    input:
        fitting_results=f"{_UWORK}/fitting_results.parquet",
        annotations=f"{_UWORK}/annotations.parquet",
        gene_result=f"{_UWORK}/gene_result.parquet",
    output:
        stats="results/4b_utr/{dataset}/utr_insertion_stats.tsv",
    params:
        distance_threshold=400,
    log:
        "logs/4b_utr/classify_utr_insertions_{dataset}.log",
    conda:
        "../envs/statistics_and_figure_plotting.yml"
    message:
        "*** [utr] Classifying UTR insertions for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/utr/classify_utr_insertions.py \
            --fitting-results {input.fitting_results} \
            --annotations {input.annotations} \
            --gene-result {input.gene_result} \
            --distance-threshold {params.distance_threshold} \
            --output-stats {output.stats} &> {log}
        """
