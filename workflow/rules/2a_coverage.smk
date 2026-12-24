# =============================================================================
# 2a_coverage.smk — Gene insertion coverage statistics
# =============================================================================
#
# Per-dataset: computes insertion coverage fractions (in-gene vs intergenic)
# and gene coverage (covered vs not covered) broken down by each of the three
# annotation dimensions every table now carries — characterisation_status,
# FYPOviability and deletion_essentiality (the names are the annotation
# reference's own; see coverage/core.py's DIMENSION_LABELS). Uses the exact
# IN_GENE_FILTER string from the source notebook (quirk).
#
# Split into 3 rules:
#   prepare_coverage_data   -> annotations / gene_result parquet intermediates
#                              (the single fan-out point). gene_result is built
#                              from the FULL protein-coding gene universe + its
#                              annotation columns, both taken from the gene
#                              annotation reference (1c_annotate.smk), left-joined to
#                              the fitting results so uncovered genes survive as
#                              DR=NaN rows. Only the reference's annotation columns
#                              are read — its baked-in HD_DIT_HAP DR/DL and the
#                              SGD-derived blocks are deliberately not (a dataset's
#                              DR/DL must come from that dataset's own release).
#   compute_coverage_stats  -> coverage_stats.tsv + detailed_genes.xlsx
#   plot_coverage_figures   -> eleven single-figure PDFs (cnsplots style): for
#                              EACH dimension a coverage composition plus a DR
#                              and a DL histogram, insertion placement per
#                              chromosome, and genome-wide strand-resolved
#                              insertion distribution.
# plot_coverage_figures reads coverage_stats.tsv (the composition figures) +
# gene_result parquet (per-gene DR/DL histograms), so the figures always match
# the numbers in the stats table. Editing the stats rule therefore rebuilds the
# figures too — a deliberate coupling for figure/table agreement.

_COVWORK = "results/2a_coverage/{dataset}/_work"


rule prepare_coverage_data:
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
        annotation_reference=_ANNOT_REF,
    output:
        annotations=f"{_COVWORK}/annotations.parquet",
        gene_result=f"{_COVWORK}/gene_result.parquet",
    log:
        "logs/2a_coverage/prepare_coverage_data_{dataset}.log",
    conda:
        "../envs/statistics_and_figure_plotting.yml"
    message:
        "*** [coverage] Preparing annotations + gene-result tables for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/coverage/prepare_coverage_data.py \
            --fitting-results {input.fitting_results} \
            --annotations {input.annotations} \
            --gene-level {input.gene_level} \
            --annotation-reference {input.annotation_reference} \
            --output-annotations {output.annotations} \
            --output-gene-result {output.gene_result} &> {log}
        """


rule compute_coverage_stats:
    input:
        annotations=f"{_COVWORK}/annotations.parquet",
        gene_result=f"{_COVWORK}/gene_result.parquet",
    output:
        stats="results/2a_coverage/{dataset}/coverage_stats.tsv",
        detailed_genes_xlsx="results/2a_coverage/{dataset}/detailed_genes.xlsx",
        # The two annotation-gap populations, one sheet each, from the two independent
        # essentiality sources: genes no deletion-library call was ever made for
        # (deletion_essentiality "Not_determined"), and genes PomBase records as
        # viability-unknown (FYPOviability "unknown"). Both DR ascending.
        unknown_annotation_xlsx="results/2a_coverage/{dataset}/unknown_annotation_genes.xlsx",
    log:
        "logs/2a_coverage/compute_coverage_stats_{dataset}.log",
    conda:
        "../envs/statistics_and_figure_plotting.yml"
    message:
        "*** [coverage] Computing insertion + gene coverage stats for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/coverage/compute_coverage_stats.py \
            --annotations {input.annotations} \
            --gene-result {input.gene_result} \
            --output-stats {output.stats} \
            --output-detailed-genes-xlsx {output.detailed_genes_xlsx} \
            --output-unknown-annotation-xlsx {output.unknown_annotation_xlsx} &> {log}
        """



# -----------------------------------------------------------------------------
# Plot figures (the second half of this stage)
# -----------------------------------------------------------------------------
# Reads coverage_stats.tsv + gene_result.parquet + annotations.parquet + .fai +
# genome_landmarks.yaml -> eleven cnsplots figures: one coverage composition + a DR and a DL distribution
# figure for EACH annotation dimension in config-visible DIMENSION_LABELS
# (characterisation_status, FYPOviability, deletion_essentiality), insertion
# placement per chromosome, and genome-wide proportional-width insertion
# distribution across the three main chromosomes.
# The file names are derived from the column names in the script, so the set
# below is just that derivation spelled out for Snakemake.
#
# ponytail: 11 paths here + 11 derived in the script is the one duplication; they
# cannot drift silently (Snakemake fails on a missing declared output).


rule plot_coverage_figures:
    input:
        stats="results/2a_coverage/{dataset}/coverage_stats.tsv",
        gene_result=f"{_COVWORK}/gene_result.parquet",
        annotations=f"{_COVWORK}/annotations.parquet",
        chrom_fai=(
            f"resources/external/pombase/{DATASETS['reference']['pombase_version']}/"
            "genome_sequence_and_features/Schizosaccharomyces_pombe_all_chromosomes.fa.fai"
        ),
        genome_landmarks="config/genome_landmarks.yaml",
    output:
        composition_characterisation="results/2a_coverage/{dataset}/coverage_by_characterisation_status.pdf",
        composition_fypoviability="results/2a_coverage/{dataset}/coverage_by_FYPOviability.pdf",
        composition_essentiality="results/2a_coverage/{dataset}/coverage_by_deletion_essentiality.pdf",
        insertion_placement="results/2a_coverage/{dataset}/coverage_insertion_placement.pdf",
        insertion_distribution_genomewide="results/2a_coverage/{dataset}/coverage_insertion_distribution_genomewide.pdf",
        dr_characterisation="results/2a_coverage/{dataset}/coverage_dr_by_characterisation_status.pdf",
        dl_characterisation="results/2a_coverage/{dataset}/coverage_dl_by_characterisation_status.pdf",
        dr_fypoviability="results/2a_coverage/{dataset}/coverage_dr_by_FYPOviability.pdf",
        dl_fypoviability="results/2a_coverage/{dataset}/coverage_dl_by_FYPOviability.pdf",
        dr_essentiality="results/2a_coverage/{dataset}/coverage_dr_by_deletion_essentiality.pdf",
        dl_essentiality="results/2a_coverage/{dataset}/coverage_dl_by_deletion_essentiality.pdf",
    log:
        "logs/2a_coverage/plot_coverage_figures_{dataset}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [coverage] Plotting coverage figures for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/coverage/plot_coverage_figures.py \
            --stats {input.stats} \
            --gene-result {input.gene_result} \
            --annotations {input.annotations} \
            --chrom-fai {input.chrom_fai} \
            --genome-landmarks {input.genome_landmarks} \
            --output-dir results/2a_coverage/{wildcards.dataset} &> {log}
        """


# -----------------------------------------------------------------------------
# LFC coverage across datasets (design doc 2026-11-07-lfc-coverage-comparison)
# -----------------------------------------------------------------------------
# A second, upstream coverage definition: a gene counts as covered when an
# insertion inside it has a row in the release's insertion_level/LFC.tsv (i.e.
# it survived the hard filter and replicate merge) and passes IN_GENE_FILTER.
# compute_lfc_coverage fans out per dataset and reuses gene_result's 5,126-gene
# universe + FYPOviability + DR for the reference statistic; compare_lfc_coverage
# then stacks the per-dataset stats in config.coverage.lfc_comparison_datasets
# order and draws the grouped figure from that same table.

rule compute_lfc_coverage:
    input:
        lfc=lambda wc: (
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets'][wc.dataset]['release_dir']}/insertion_level/LFC.tsv"
        ),
        annotations=lambda wc: (
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets'][wc.dataset]['release_dir']}/insertion_level/annotations.tsv.gz"
        ),
        gene_result=f"{_COVWORK}/gene_result.parquet",
    output:
        stats="results/2a_coverage/{dataset}/lfc_coverage_stats.tsv",
        gene_table=f"{_COVWORK}/lfc_gene_coverage.parquet",
    log:
        "logs/2a_coverage/compute_lfc_coverage_{dataset}.log",
    conda:
        "../envs/statistics_and_figure_plotting.yml"
    message:
        "*** [coverage] Computing LFC gene coverage for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/coverage/compute_lfc_coverage.py \
            --lfc {input.lfc} \
            --annotations {input.annotations} \
            --gene-result {input.gene_result} \
            --dataset {wildcards.dataset} \
            --output-stats {output.stats} \
            --output-gene-table {output.gene_table} &> {log}
        """


rule compare_lfc_coverage:
    input:
        stats=lambda wc: [
            f"results/2a_coverage/{dataset}/lfc_coverage_stats.tsv"
            for dataset in config["coverage"]["lfc_comparison_datasets"]
        ],
    output:
        comparison_tsv="results/2a_coverage/cross_dataset/lfc_coverage_comparison.tsv",
        figure_pdf="results/2a_coverage/cross_dataset/lfc_coverage_by_fypo.pdf",
        figure_review="results/2a_coverage/cross_dataset/lfc_coverage_by_fypo.review.png",
        figure_horizontal_pdf="results/2a_coverage/cross_dataset/lfc_coverage_by_fypo_horizontal.pdf",
        figure_horizontal_review="results/2a_coverage/cross_dataset/lfc_coverage_by_fypo_horizontal.review.png",
        figure_two_libraries_pdf="results/2a_coverage/cross_dataset/lfc_coverage_by_fypo_two_libraries.pdf",
        figure_two_libraries_review="results/2a_coverage/cross_dataset/lfc_coverage_by_fypo_two_libraries.review.png",
    log:
        "logs/2a_coverage/compare_lfc_coverage.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [coverage] Comparing LFC coverage across datasets..."
    shell:
        """
        python workflow/scripts/coverage/compare_lfc_coverage.py \
            --stats {input.stats} \
            --output-tsv {output.comparison_tsv} \
            --output-figure {output.figure_pdf} \
            --output-figure-horizontal {output.figure_horizontal_pdf} \
            --output-figure-two-libraries {output.figure_two_libraries_pdf} &> {log}
        """
