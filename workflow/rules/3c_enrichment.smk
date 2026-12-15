# =============================================================================
# 3c_enrichment.smk — Unified GO/FYPO/MONDO, KEGG & STRING cluster enrichment
# =============================================================================
#
# Pipeline order (fanned out over clustering finalize VARIANTS):
#   1. prepare_genesets               gene sets + id->name + cluster gene lists
#   2a. enrich_one_ontology           GO / FYPO / MONDO parallel (goatools)
#   2b. run_kegg_enrichment           kegg_pathway + kegg_brite (full-universe ORA)
#   2c. run_string_enrichment         STRING API (opt-in, cached offline re-runs)
#   3. finalize_enrichment            unified columns + full-precision stats + per-source cuts
#   4. deduplicate_enrichment         two-layer redundancy reduction across all sources
#   5. plot_enrichment (+ interactive) per-variant GO representatives dotplot
#   6. plot_variant_enrichment_comparison heatmap + counts across every variant
#
# Size filtering contract:
#   - GO (MF dropped) and KEGG pathway/BRITE filter pop_count < 350 (unified with
#     coherence.max_term_genes) and FDR < fdr_threshold.
#   - Every source drops study_n <= 1 (a one-gene query has no ORA signal).
#   - FYPO, MONDO, and STRING stay unfiltered by pop_count/namespace.

_ENRICH = config["enrichment"]
_ENRICH_DEDUP = _ENRICH["dedup"]
_ENRICH_VARIANTS = list(config["clustering"]["variants"])
_ENRICH_ONTOLOGIES = ["GO", "FYPO", "MONDO"]
_ENRICH_KEGG_DIR = _ENRICH.get("kegg_dir", config["coherence"]["kegg_dir"])
_KEGG_SOURCES = ["kegg_pathway", "kegg_brite"]

_ERAW = "results/3c_enrichment/{dataset}/{variant}/{pombase_version}"
_EWORK = f"{_ERAW}/_work"
_ENETWORK = f"{_ERAW}/network"
_ERAW_PARTIAL = "results/3c_enrichment/{{dataset}}/{variant}/{{pombase_version}}"

_UNFILTERED_FINALIZE_INPUTS = {
    "fypo": f"{_EWORK}/FYPO_frames.pkl",
    "mondo": f"{_EWORK}/MONDO_frames.pkl",
    "string": f"{_EWORK}/string_raw.tsv",
}

_DEDUP_INPUTS = {
    "go": f"{_ERAW}/go_enrichment_full_filtered.tsv",
    "fypo": f"{_ERAW}/fypo_enrichment_full.tsv",
    "mondo": f"{_ERAW}/mondo_enrichment_full.tsv",
    "kegg_pathway": f"{_ERAW}/kegg_pathway_enrichment_full_filtered.tsv",
    "kegg_brite": f"{_ERAW}/kegg_brite_enrichment_full_filtered.tsv",
    "string": f"{_ERAW}/string_enrichment_full.tsv",
}

# Cross-source merge picks a subset of the dedup inputs by name.
_ENRICH_MERGE = _ENRICH.get("merge", {})
_MERGE_SOURCES = list(_ENRICH_MERGE.get("sources", []))
_MERGE_SCOPE = _ENRICH_MERGE.get("scope", "pooled")
_unknown_merge_sources = set(_MERGE_SOURCES) - set(_DEDUP_INPUTS)
if _unknown_merge_sources:
    raise ValueError(
        f"enrichment.merge.sources has unknown entries: {sorted(_unknown_merge_sources)}"
    )

wildcard_constraints:
    ontology="|".join(_ENRICH_ONTOLOGIES),
    kegg_source="|".join(_KEGG_SOURCES),
    unfiltered_source="|".join(_UNFILTERED_FINALIZE_INPUTS),
    dedup_source="|".join(_DEDUP_INPUTS),


# --- 1. Preprocessing spine (gene sets + id->name + gene lists) ---
rule prepare_genesets:
    input:
        final_clusters=lambda wc: final_clusters_path(wc.dataset, wc.variant),
        pombase_dir="resources/external/pombase/{pombase_version}",
        deletion_library_xlsx="resources/curated/deletion_library_categories.xlsx",
    output:
        genesets=f"{_EWORK}/genesets.pkl",
        id2name=f"{_EWORK}/id2name.pkl",
        all_genes=f"{_ERAW}/DIT_HAP_all_genes.txt",
    params:
        output_dir=_ERAW,
        work_dir=_EWORK,
        wt_cluster=_ENRICH["wt_cluster"],
    log:
        "logs/3c_enrichment/prepare_genesets_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Preparing gene sets for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/prepare_genesets.py \
            --final-clusters {input.final_clusters} \
            --pombase-dir {input.pombase_dir} \
            --deletion-library-xlsx {input.deletion_library_xlsx} \
            --output-dir {params.output_dir} \
            --work-dir {params.work_dir} \
            --wt-cluster {params.wt_cluster} &> {log}
        """


# --- 2a. Ontologies (GO / FYPO / MONDO fanned out in parallel) ---
rule enrich_one_ontology:
    input:
        genesets=f"{_EWORK}/genesets.pkl",
        id2name=f"{_EWORK}/id2name.pkl",
        pombase_dir="resources/external/pombase/{pombase_version}",
    output:
        frames=f"{_EWORK}/{{ontology}}_frames.pkl",
    params:
        output_dir=_ERAW,
        work_dir=_EWORK,
        wt_cluster=_ENRICH["wt_cluster"],
        fdr_threshold=_ENRICH["fdr_threshold"],
    log:
        "logs/3c_enrichment/enrich_{ontology}_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Running {wildcards.ontology} enrichment for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/enrich_one_ontology.py \
            --ontology {wildcards.ontology} \
            --genesets {input.genesets} \
            --id2name {input.id2name} \
            --pombase-dir {input.pombase_dir} \
            --output-dir {params.output_dir} \
            --work-dir {params.work_dir} \
            --wt-cluster {params.wt_cluster} \
            --fdr-threshold {params.fdr_threshold} &> {log}
        """


# --- 2b. KEGG Pathway + BRITE full-universe ORA ---
rule run_kegg_enrichment:
    input:
        genesets=f"{_EWORK}/genesets.pkl",
        id2name=f"{_EWORK}/id2name.pkl",
        pombase_dir="resources/external/pombase/{pombase_version}",
        kegg_dir=_ENRICH_KEGG_DIR,
    output:
        pathway_raw=f"{_EWORK}/kegg_pathway_raw.tsv",
        brite_raw=f"{_EWORK}/kegg_brite_raw.tsv",
        workbook=f"{_ERAW}/kegg_enrichment_results.xlsx",
    params:
        output_dir=_ERAW,
        work_dir=_EWORK,
    log:
        "logs/3c_enrichment/run_kegg_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Running KEGG pathway & BRITE ORA for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/run_kegg_enrichment.py \
            --genesets {input.genesets} \
            --id2name {input.id2name} \
            --pombase-dir {input.pombase_dir} \
            --kegg-dir {input.kegg_dir} \
            --output-dir {params.output_dir} \
            --work-dir {params.work_dir} &> {log}
        """


# --- 2c. STRING-db enrichment (opt-in, API-cached) ---
rule run_string_enrichment:
    input:
        all_genes=f"{_ERAW}/DIT_HAP_all_genes.txt",
    output:
        raw=f"{_EWORK}/string_raw.tsv",
        string_workbook=f"{_ENETWORK}/string_enrichment_results.xlsx",
    params:
        enrichment_dir=_ERAW,
        output_dir=_ENETWORK,
        cache_dir="resources/external/enrichment_cache/{dataset}",
    log:
        "logs/3c_enrichment/run_string_enrichment_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Running STRING enrichment for {wildcards.dataset}/{wildcards.variant} (needs network on first run)..."
    shell:
        """
        python workflow/scripts/enrichment/run_string_enrichment.py \
            --enrichment-dir {params.enrichment_dir} \
            --output-dir {params.output_dir} \
            --cache-dir {params.cache_dir} \
            --raw-output {output.raw} &> {log}
        """


# --- 3. Finalize (unified schema + metrics + per-source filters) ---
rule finalize_go_enrichment:
    input:
        frames=f"{_EWORK}/GO_frames.pkl",
    output:
        go_full=f"{_ERAW}/go_enrichment_full.tsv",
        go_filtered=f"{_ERAW}/go_enrichment_full_filtered.tsv",
        go_slim=f"{_ERAW}/go_enrichment_slim.tsv",
    params:
        pop_count_max=_ENRICH["pop_count_max"],
    log:
        "logs/3c_enrichment/finalize_go_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Finalizing GO enrichment TSVs for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/finalize_enrichment.py \
            --source go \
            --input {input.frames} \
            --output-full {output.go_full} \
            --output-filtered {output.go_filtered} \
            --output-slim {output.go_slim} \
            --pop-count-max {params.pop_count_max} \
            --drop-namespaces MF &> {log}
        """


rule finalize_kegg_enrichment:
    input:
        raw=f"{_EWORK}/{{kegg_source}}_raw.tsv",
    output:
        full=f"{_ERAW}/{{kegg_source}}_enrichment_full.tsv",
        filtered=f"{_ERAW}/{{kegg_source}}_enrichment_full_filtered.tsv",
    params:
        fdr_max=_ENRICH["fdr_threshold"],
        pop_count_max=_ENRICH["pop_count_max"],
    log:
        "logs/3c_enrichment/finalize_{kegg_source}_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Finalizing {wildcards.kegg_source} TSVs for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/finalize_enrichment.py \
            --source {wildcards.kegg_source} \
            --input {input.raw} \
            --output-full {output.full} \
            --output-filtered {output.filtered} \
            --fdr-max {params.fdr_max} \
            --pop-count-max {params.pop_count_max} &> {log}
        """


rule finalize_unfiltered_enrichment:
    input:
        raw=lambda wc: _UNFILTERED_FINALIZE_INPUTS[wc.unfiltered_source],
    output:
        full=f"{_ERAW}/{{unfiltered_source}}_enrichment_full.tsv",
    log:
        "logs/3c_enrichment/finalize_{unfiltered_source}_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Finalizing {wildcards.unfiltered_source} TSV for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/finalize_enrichment.py \
            --source {wildcards.unfiltered_source} \
            --input {input.raw} \
            --output-full {output.full} &> {log}
        """


# --- 4. Two-layer redundancy reduction (GO & KEGG <350; FYPO/MONDO/STRING unfiltered) ---
rule deduplicate_enrichment:
    input:
        table=lambda wc: _DEDUP_INPUTS[wc.dedup_source],
    output:
        all_terms=f"{_ERAW}/{{dedup_source}}_enrichment_deduplicated.tsv",
        representatives=f"{_ERAW}/{{dedup_source}}_enrichment_representatives.tsv",
    params:
        jaccard_threshold=_ENRICH_DEDUP["jaccard_threshold"],
        linkage=_ENRICH_DEDUP["linkage"],
        overlap_min=_ENRICH_DEDUP["overlap_min"],
        ratio_min=_ENRICH_DEDUP["ratio_min"],
        scope=_ENRICH_DEDUP["scope"],
        rep_mode=_ENRICH_DEDUP["rep_mode"],
        force=lambda wc: " ".join(_ENRICH_DEDUP.get("force_representatives", []) or []),
    log:
        "logs/3c_enrichment/deduplicate_{dedup_source}_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Deduplicating {wildcards.dedup_source} enrichment for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/deduplicate_enrichment.py \
            --input {input.table} \
            --output-all {output.all_terms} \
            --output-representatives {output.representatives} \
            --jaccard-threshold {params.jaccard_threshold} \
            --linkage {params.linkage} \
            --overlap-min {params.overlap_min} \
            --ratio-min {params.ratio_min} \
            --scope {params.scope} \
            --rep-mode {params.rep_mode} \
            --force-representatives {params.force} &> {log}
        """


# --- 5. Per-variant multi-page dotplot (static + interactive, by namespace, all reps) ---
rule plot_enrichment:
    input:
        enrichment=f"{_ERAW}/{{dedup_source}}_enrichment_representatives.tsv",
    output:
        dotplot=f"{_ERAW}/{{dedup_source}}_enrichment_dotplot.pdf",
        preview=f"{_ERAW}/{{dedup_source}}_enrichment_dotplot.review.png",
    params:
        wrap_width=_ENRICH["dotplot_wrap_width"],
    log:
        "logs/3c_enrichment/plot_{dedup_source}_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [enrichment] Plotting {wildcards.dedup_source} dotplot for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/plot_enrichment.py \
            --enrichment {input.enrichment} \
            --output {output.dotplot} \
            --variant-label "{wildcards.variant} ({wildcards.dedup_source})" \
            --wrap-width {params.wrap_width} &> {log}
        """


rule plot_enrichment_interactive:
    input:
        enrichment=f"{_ERAW}/{{dedup_source}}_enrichment_representatives.tsv",
    output:
        page=f"{_ERAW}/{{dedup_source}}_enrichment_dotplot.html",
    params:
        wrap_width=_ENRICH["dotplot_wrap_width"],
    log:
        "logs/3c_enrichment/plot_interactive_{dedup_source}_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [enrichment] Writing interactive {wildcards.dedup_source} page for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/plot_enrichment_interactive.py \
            --enrichment {input.enrichment} \
            --output {output.page} \
            --variant-label "{wildcards.variant} ({wildcards.dedup_source})" \
            --wrap-width {params.wrap_width} &> {log}
        """


# --- 6. Cross-variant comparison (heatmap + counts across filtered GO; opt-in) ---
rule plot_variant_enrichment_comparison:
    input:
        filtered=expand(
            f"{_ERAW_PARTIAL}/go_enrichment_full_filtered.tsv",
            variant=_ENRICH_VARIANTS,
        ),
    output:
        heatmap="results/3c_enrichment/{dataset}/{pombase_version}/variant_enrichment_heatmap.pdf",
        heatmap_preview="results/3c_enrichment/{dataset}/{pombase_version}/variant_enrichment_heatmap.review.png",
        counts="results/3c_enrichment/{dataset}/{pombase_version}/variant_enrichment_counts.pdf",
        counts_preview="results/3c_enrichment/{dataset}/{pombase_version}/variant_enrichment_counts.review.png",
    params:
        output_dir="results/3c_enrichment/{dataset}/{pombase_version}",
        labels=" ".join(_ENRICH_VARIANTS),
        top_terms=_ENRICH["variant_heatmap_top_terms"],
        fdr_threshold=_ENRICH["fdr_threshold"],
    log:
        "logs/3c_enrichment/plot_variant_enrichment_comparison_{dataset}_{pombase_version}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [enrichment] Plotting the cross-variant enrichment comparison for {wildcards.dataset}..."
    shell:
        """
        python workflow/scripts/enrichment/plot_variant_enrichment_comparison.py \
            --input {input.filtered} \
            --label {params.labels} \
            --output-dir {params.output_dir} \
            --top-terms {params.top_terms} \
            --fdr-threshold {params.fdr_threshold} &> {log}
        """


# --- 7. Cross-source merge (config.enrichment.merge.sources) ---
# Concatenate the selected source tables, then dedup once over the union. With
# `scope: pooled` (the merge default) redundancy collapses across sources, not
# merely inside each source's namespace.
rule merge_enrichment_sources:
    input:
        tables=lambda wc: [_DEDUP_INPUTS[source] for source in _MERGE_SOURCES],
    output:
        merged=f"{_ERAW}/merged_enrichment_full.tsv",
    params:
        sources=" ".join(_MERGE_SOURCES),
    log:
        "logs/3c_enrichment/merge_sources_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Merging sources ({params.sources}) for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/merge_enrichment_sources.py \
            --input {input.tables} \
            --output {output.merged} &> {log}
        """


rule deduplicate_merged_enrichment:
    input:
        merged=f"{_ERAW}/merged_enrichment_full.tsv",
    output:
        all_terms=f"{_ERAW}/merged_enrichment_deduplicated.tsv",
        representatives=f"{_ERAW}/merged_enrichment_representatives.tsv",
    params:
        jaccard_threshold=_ENRICH_DEDUP["jaccard_threshold"],
        linkage=_ENRICH_DEDUP["linkage"],
        overlap_min=_ENRICH_DEDUP["overlap_min"],
        ratio_min=_ENRICH_DEDUP["ratio_min"],
        scope=_MERGE_SCOPE,
        rep_mode=_ENRICH_DEDUP["rep_mode"],
        force=lambda wc: " ".join(_ENRICH_DEDUP.get("force_representatives", []) or []),
    log:
        "logs/3c_enrichment/deduplicate_merged_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [enrichment] Deduplicating merged sources for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/deduplicate_enrichment.py \
            --input {input.merged} \
            --output-all {output.all_terms} \
            --output-representatives {output.representatives} \
            --jaccard-threshold {params.jaccard_threshold} \
            --linkage {params.linkage} \
            --overlap-min {params.overlap_min} \
            --ratio-min {params.ratio_min} \
            --scope {params.scope} \
            --rep-mode {params.rep_mode} \
            --force-representatives {params.force} &> {log}
        """


rule plot_merged_enrichment:
    input:
        enrichment=f"{_ERAW}/merged_enrichment_representatives.tsv",
    output:
        dotplot=f"{_ERAW}/merged_enrichment_dotplot.pdf",
        preview=f"{_ERAW}/merged_enrichment_dotplot.review.png",
    params:
        wrap_width=_ENRICH["dotplot_wrap_width"],
    log:
        "logs/3c_enrichment/plot_merged_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [enrichment] Plotting merged dotplot for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/plot_enrichment.py \
            --enrichment {input.enrichment} \
            --output {output.dotplot} \
            --variant-label "{wildcards.variant} (merged)" \
            --wrap-width {params.wrap_width} &> {log}
        """


rule plot_merged_enrichment_interactive:
    input:
        enrichment=f"{_ERAW}/merged_enrichment_representatives.tsv",
    output:
        page=f"{_ERAW}/merged_enrichment_dotplot.html",
    params:
        wrap_width=_ENRICH["dotplot_wrap_width"],
    log:
        "logs/3c_enrichment/plot_interactive_merged_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [enrichment] Writing interactive merged page for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/plot_enrichment_interactive.py \
            --enrichment {input.enrichment} \
            --output {output.page} \
            --variant-label "{wildcards.variant} (merged)" \
            --wrap-width {params.wrap_width} &> {log}
        """


# One chart for the whole merged table: all sources in the same cluster column,
# y labels tagged with their source (e.g. "(go bp)").
rule plot_merged_enrichment_combined:
    input:
        enrichment=f"{_ERAW}/merged_enrichment_representatives.tsv",
    output:
        page=f"{_ERAW}/merged_enrichment_combined_dotplot.html",
    params:
        wrap_width=_ENRICH["dotplot_wrap_width"],
    log:
        "logs/3c_enrichment/plot_combined_merged_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [enrichment] Writing combined all-source page for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/plot_enrichment_interactive.py \
            --enrichment {input.enrichment} \
            --output {output.page} \
            --variant-label "{wildcards.variant} (merged, all sources)" \
            --wrap-width {params.wrap_width} \
            --combined &> {log}
        """


# Static twin of the combined page: one tall PDF page, same source-tagged labels.
rule plot_merged_enrichment_combined_pdf:
    input:
        enrichment=f"{_ERAW}/merged_enrichment_representatives.tsv",
    output:
        dotplot=f"{_ERAW}/merged_enrichment_combined_dotplot.pdf",
        preview=f"{_ERAW}/merged_enrichment_combined_dotplot.review.png",
    params:
        wrap_width=_ENRICH["dotplot_wrap_width"],
    log:
        "logs/3c_enrichment/plot_combined_pdf_merged_{dataset}_{variant}_{pombase_version}.log",
    conda:
        "../envs/cnsplots.yml"
    message:
        "*** [enrichment] Plotting combined all-source dotplot for {wildcards.dataset}/{wildcards.variant}..."
    shell:
        """
        python workflow/scripts/enrichment/plot_enrichment.py \
            --enrichment {input.enrichment} \
            --output {output.dotplot} \
            --variant-label "{wildcards.variant} (merged, all sources)" \
            --wrap-width {params.wrap_width} \
            --combined &> {log}
        """
