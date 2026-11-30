# =============================================================================
# 4d_paralog_expression.smk — Paralog expression vs DR
# =============================================================================
#
# `4d` is the <chapter><section> prefix convention (see the Includes block in
# Snakefile). It carries into results/4d_paralog_expression/ and
# logs/4d_paralog_expression/; the script and library directories keep the
# unprefixed name (workflow/scripts/paralog_expression/,
# workflow/src/paralog_expression/).
#
# Per dataset: classify the genes of the paralog-bearing GO terms into three
# classes and render ONE VIOLIN PAGE PER GO TERM.
#
#   no_paralog              genes absent from the deletion library's Kim_Paralog
#                           table (~4,400 genes; the table covers 4,843 library
#                           genes only, same convention as features.paralog_source);
#   paralog_high_expression the highest-expressed member of a paralog group;
#   paralog_low_expression  the lowest-expressed member of a paralog group.
#
# Paralog groups are the connected components of the Kim_Paralog (gene, paralog)
# edge list (438 groups, 1,040 genes; 350 are pairs). Groups with 3+ members
# contribute only their two ends — middle members stay unclassified, as do
# members without an mRNA abundance.
#
# A GO term gets a page when it contains EVERY member of at least one paralog
# group and, over its genes with a DR, has at least config's
# paralog_expression.min_paralog_per_class genes in each paralog class (default 3;
# with the current HD_DIT_HAP data this selects 608 of the 1,624 candidate terms).
# The GO inputs are 3a_coherence's propagated long tables, so parent terms repeat
# their children's genes; the filter keeps the redundant pages out of the atlas.
#
# Inputs: 1b's Kim_Paralog long table and feature matrix (mRNA abundance), the
# upstream gene-level release table (DR), and 3a's two GO long tables.
#
# Outputs: the per-gene class table (one row per analyzed gene, no term column),
# a plot-ready (term, gene) long table for the terms that get a page, and the
# multi-page atlas (save_pdf_pages adds the page-1 .review.png).

_PARALOG = "results/4d_paralog_expression/{dataset}"
_PARALOG_CFG = config.get("paralog_expression", {})
# Marguerat proliferating-cell mRNA abundance matches the DIT-HAP growth
# condition; see config/analysis.yaml. Read once so a config flip rebuilds the
# rule (Snakemake's default rerun-triggers include `params`).
_PARALOG_EXPRESSION_COLUMN = _PARALOG_CFG.get(
    "expression_column", "mean_EMM_Proliferating_Cell_RNA_Abundance"
)
_PARALOG_MIN_PER_CLASS = _PARALOG_CFG.get("min_paralog_per_class", 3)


rule analyze_paralog_expression:
    input:
        paralogs=lambda wc: (
            f"results/1b_features/{DATASETS['reference']['pombase_version']}"
            f"/deletion_library_paralogs.parquet"
        ),
        features=lambda wc: (
            f"results/1b_features/{DATASETS['reference']['pombase_version']}"
            f"/pombe_coding_gene_protein_features.tsv"
        ),
        gene_level=lambda wc: (
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets'][wc.dataset]['release_dir']}/gene_level/fitting_results.tsv"
        ),
        go_bp=f"results/3a_coherence/{{dataset}}/go_bp/group_annotation_long.tsv",
        go_cc=f"results/3a_coherence/{{dataset}}/go_cc/group_annotation_long.tsv",
    output:
        table=f"{_PARALOG}/paralog_expression_dr.tsv",
        by_term_table=f"{_PARALOG}/paralog_expression_dr_by_term.tsv",
        figure=f"{_PARALOG}/paralog_expression_dr_by_term.pdf",
        review=f"{_PARALOG}/paralog_expression_dr_by_term.review.png",
    params:
        expression_column=_PARALOG_EXPRESSION_COLUMN,
        min_paralog_per_class=_PARALOG_MIN_PER_CLASS,
    log:
        "logs/4d_paralog_expression/analyze_paralog_expression_{dataset}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [paralog_expression] Classifying paralog expression for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/paralog_expression/analyze_paralog_expression.py \
            --paralogs {input.paralogs} \
            --features {input.features} \
            --gene-level {input.gene_level} \
            --go-bp {input.go_bp} \
            --go-cc {input.go_cc} \
            --expression-column {params.expression_column} \
            --min-paralog-per-class {params.min_paralog_per_class} \
            --output-table {output.table} \
            --output-by-term-table {output.by_term_table} \
            --output-figure {output.figure} &> {log}
        """
