# =============================================================================
# 7a_figures.smk — Final publication figures
# =============================================================================
#
# One rule per figure. Each rule reads finalized upstream tables and renders a
# complete multi-panel figure; every drawing decision (data columns, filters,
# labels, colours, panel sizes, canvas) lives in that figure's own script under
# workflow/scripts/figures/ and nowhere else. Nothing here imports
# workflow/src, so changing a figure cannot change another stage's output, and
# nothing here recomputes an upstream number: the inputs are the tables the
# analysis stages already produced.
#
# docs/figures.md describes each panel of each figure — inputs, transforms,
# drawing calls and layout constants — so the figure can be reproduced or
# retuned from that document alone.
#
# Figure 1: a (schematic, external vector PDF) + b (LFC coverage by FYPO class,
# Traditional Tn-Seq vs DIT-HAP) + c (spike-in dilution linearity) + d (gene-level
# LFC trajectories by viability class) + e (FACS-validated genes against DIT-HAP)
# + f (the weighted aggregation from insertion level to the gene-level curve,
# worked on cdc7).
# Figure 2: a the model-definition panel: the data-to-parameters flow on the
# left (with the Gompertz equation and its colour-coded parameters) and an mtf1
# example fit on the right, with A/DR/DL written onto the geometry that defines
# them; b four example fits (tna1, pst2, rpl3801, nrs1) in a 2 x 2 grid below
# A, same width, each mini axes at A's plot footprint, with the same guides and
# one shared table of the four genes' A/DR/DL/R2 values underneath; c the
# distributions of DR and DL across every successful fit (two histograms to the
# right of A on the same row, each on its own count scale), with a small
# tick-free inset in each panel's empty corner splitting that parameter by FYPO
# viability (viable above, inviable below).
# Figure 3: a the coherence method schematic (observed median pairwise distance,
# permutation null, z-score), embedded as an external vector PDF; b every
# de-duplicated representative term in coherence z versus FDR (BH-adjusted p),
# with stacked all-term / coherent histograms along the top and right axes and
# dashed cohort cuts; c the coherent terms further collapsed by panel G's
# Layer 2 containment rule, plotted at their mean DR and mean DL on
# data-adaptive axes with evenly distributed 360-degree verbatim term callouts; d four coherent and four incoherent example terms over
# the genome-wide cloud; e every fitted gene in raw DR-DL space under the grid9
# partition, each of the nine cells labelled with its grid name and gene count;
# f the nine cells' Gompertz depletion curves; g the same cells' merged
# all-source L2-deduplicated enrichment as a curated term x cluster dot matrix
# (colour = -log10 FDR, area = query fraction).
# Figure 4: a-c three curated modules in raw DR-DL space (kinetochore, vesicle
# trafficking, mitochondrion), each drawing its genes over the genome-wide fitted
# cloud, one colour per subcomplex (inner/outer kinetochore; SNARE/exocyst/TRAPP;
# Fe-S assembly/protein import/mitochondrial translation/oxidative
# phosphorylation), all panels on one shared scale.
# Figure 5: one gene's insertion-level DR profile along the amino-acid axis
# (eso1), split by insertion direction, with the gene's Pfam domains drawn as a
# gene-model-style track above the data.
# Figure S1: a the DIT-HAP workflow schematic (external vector PDF); b the
# two-context PB[ura4+] insertion orientation definition (intergenic genomic
# strand vs coding-gene Sense/Antisense); c PBL vs PBR + d technical replicate +
# e biological replicate, the first three panels of the 1a_pcr_qc QC figure
# re-rendered for print; f the per-gene insertion count distribution of DIT-HAP
# (all genes); g that distribution split by deletion essentiality (non-essential
# above, essential below); h the split for LD_haploid (Traditional Tn-Seq);
# i the split for Spore2YES6_1328, stacked under h for a vertical comparison of
# the two libraries; j the HD_DIT_HAP incubation-time versus
# cumulative-generations growth curve, stacked under f.

_FIGURES = "results/7a_figures"


rule plot_figure1:
    input:
        # Cross-dataset LFC coverage table, built by 2a_coverage.smk's
        # compare_lfc_coverage from the three released libraries.
        lfc_comparison="results/2a_coverage/cross_dataset/lfc_coverage_comparison.tsv",
        # Spike-in dilution series, built by 1a_pcr_qc.smk.
        spikein="results/1a_pcr_qc/spike_in_stats.tsv",
        # Panel D: the release's gene-level LFC table, one row per gene and one
        # column per generation (YES0..YES4).
        gene_lfc=(
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets']['HD_DIT_HAP']['release_dir']}/gene_level/LFC.tsv"
        ),
        # Panel E: FACS depletion curves measured outside the pipeline, one row
        # per gene x strain x timepoint.
        facs="resources/curated/FACS_depletion_curves_from_XH.xlsx",
        # Panel F: the release's insertion-level tables provide the per-site LFCs
        # and gene-timepoint weights; the PomBase primary-transcript BED
        # provides cdc7's CDS/intron model.
        insertion_lfc=(
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets']['HD_DIT_HAP']['release_dir']}/insertion_level/LFC.tsv"
        ),
        insertion_weights=(
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets']['HD_DIT_HAP']['release_dir']}/insertion_level/"
            "insertion_weights.tsv"
        ),
        gene_intervals=(
            f"resources/external/pombase/{DATASETS['reference']['pombase_version']}/"
            "genome_region/coding_gene_primary_transcripts.bed"
        ),
        # Panel A is drawn outside the pipeline; the page box is the content box.
        schematic="resources/figures/figure1a.pdf",
    output:
        pdf=f"{_FIGURES}/figure1.pdf",
        review=f"{_FIGURES}/figure1.review.png",
        # The canvas before the vector overlay, kept for layout debugging: it is
        # the file to open when a panel looks misplaced, since it shows the
        # reserved panel-A box instead of the schematic.
        canvas=f"{_FIGURES}/_work/figure1_canvas.pdf",
    log:
        "logs/7a_figures/plot_figure1.log",
    conda:
        "../envs/final_figures.yml"
    message:
        "*** [figures] Assembling Figure 1..."
    shell:
        """
        python workflow/scripts/figures/figure1.py \
            --lfc-comparison {input.lfc_comparison} \
            --spikein {input.spikein} \
            --gene-lfc {input.gene_lfc} \
            --facs {input.facs} \
            --insertion-lfc {input.insertion_lfc} \
            --insertion-weights {input.insertion_weights} \
            --gene-intervals {input.gene_intervals} \
            --schematic {input.schematic} \
            --output-pdf {output.pdf} \
            --output-review {output.review} \
            --canvas {output.canvas} &> {log}
        """


rule plot_figure2:
    input:
        # Panels A and B: the release's gene-level curve fits, one row per gene.
        # The fitted curve is drawn from the row's A/DR/DL; its *_fitted columns
        # are the cross-check that this script uses the same model. Panel C
        # reuses the same table, filtering on Status and splitting DR/DL by
        # FYPOviability.
        gene_fitting=(
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets']['HD_DIT_HAP']['release_dir']}/gene_level/"
            "gene_level_fitting_statistics.tsv"
        ),
        # Panel D: the externally drawn schematic, embedded as vector content at
        # its own page size (same mechanism as Figure 1's panel A).
        schematic="resources/figures/figure2d.pdf",
        # Panels F/G: the tetrad-dissection example plates, one two-plate PDF
        # per discordant group, overlaid beside that group's donut.
        schematic_wt2e="resources/figures/figure2WT2E.pdf",
        schematic_e2wt="resources/figures/figure2E2WT.pdf",
        # Panel E: the verification stage publishes only summaries, so the
        # per-gene DR + curated Category pair comes from its parquet
        # intermediate (same pattern as figure_s1's _work inputs).
        verification_merged="results/2b_verification/HD_DIT_HAP/_work/merged.parquet",
        # Panels F, G: the published critical-group tables, one row per gene
        # with the wet-lab verification bucket and DR the donuts and violins
        # read.
        critical_genes=(
            "results/2b_verification/HD_DIT_HAP/critical_genes/critical_genes_WT2nonWT.tsv"
        ),
        critical_genes_e2v=(
            "results/2b_verification/HD_DIT_HAP/critical_genes/critical_genes_E2V.tsv"
        ),
    output:
        pdf=f"{_FIGURES}/figure2.pdf",
        review=f"{_FIGURES}/figure2.review.png",
        # The canvas before the A4 mount, kept for layout debugging.
        canvas=f"{_FIGURES}/_work/figure2_canvas.pdf",
    log:
        "logs/7a_figures/plot_figure2.log",
    conda:
        "../envs/final_figures.yml"
    message:
        "*** [figures] Assembling Figure 2..."
    shell:
        """
        python workflow/scripts/figures/figure2.py \
            --gene-fitting {input.gene_fitting} \
            --schematic {input.schematic} \
            --schematic-wt2e {input.schematic_wt2e} \
            --schematic-e2wt {input.schematic_e2wt} \
            --verification-merged {input.verification_merged} \
            --critical-genes {input.critical_genes} \
            --critical-genes-e2v {input.critical_genes_e2v} \
            --output-pdf {output.pdf} \
            --output-review {output.review} \
            --canvas {output.canvas} &> {log}
        """


rule plot_figure3:
    input:
        # Panels B and C: the de-duplicated representative terms are the stage's
        # paper-facing display layer (one row per non-redundant term, pooled BH q
        # carried through from combined/), so one term contributes one point and
        # B's coherent highlight is exactly the set C plots.
        representatives="results/3a_coherence/HD_DIT_HAP/dedup/coherence_terms_representatives.tsv",
        # Panel C: the release's per-gene DR/DL table, joined through the terms'
        # scored_member_names to build the term-level means.
        fitting_results=(
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets']['HD_DIT_HAP']['release_dir']}/gene_level/"
            "fitting_results.tsv"
        ),
        # Panels D-F: the grid variant's final clusters (A/DR/DL + the 9-cell
        # id): D's grey all-gene cloud, E's nine-cell grid, and F's per-cluster
        # Gompertz curves.
        grid_clusters=final_clusters_path("HD_DIT_HAP", "grid9"),
        # Panel G: that same partition's merged all-source L2-deduplicated
        # enrichment (GO BP/CC + KEGG pathway/BRITE; the script validates and
        # plots its curated L2 representative terms across all nine grid cells).
        merged_enrichment=(
            f"results/3c_enrichment/HD_DIT_HAP/grid9/"
            f"{DATASETS['reference']['pombase_version']}/merged_enrichment_deduplicated.tsv"
        ),
        # Panel A is drawn outside the pipeline, embedded at its own page size.
        schematic="resources/figures/figure3a.pdf",
    output:
        pdf=f"{_FIGURES}/figure3.pdf",
        review=f"{_FIGURES}/figure3.review.png",
        # The canvas before the vector overlay, kept for layout debugging.
        canvas=f"{_FIGURES}/_work/figure3_canvas.pdf",
    log:
        "logs/7a_figures/plot_figure3.log",
    conda:
        "../envs/final_figures.yml"
    message:
        "*** [figures] Assembling Figure 3..."
    shell:
        """
        python workflow/scripts/figures/figure3.py \
            --representatives {input.representatives} \
            --fitting-results {input.fitting_results} \
            --grid-clusters {input.grid_clusters} \
            --merged-enrichment {input.merged_enrichment} \
            --schematic {input.schematic} \
            --output-pdf {output.pdf} \
            --output-review {output.review} \
            --canvas {output.canvas} &> {log}
        """


rule plot_figure4:
    input:
        # The release's per-gene table, the same one Figure 3 panel C reads:
        # panels A-C draw raw DR/DL and resolve each module's curated gene lists
        # by Name or Systematic ID.
        fitting_results=(
            f"{DATASETS['snakemake_repo']}/"
            f"{DATASETS['datasets']['HD_DIT_HAP']['release_dir']}/gene_level/"
            "fitting_results.tsv"
        ),
    output:
        pdf=f"{_FIGURES}/figure4.pdf",
        review=f"{_FIGURES}/figure4.review.png",
        # The canvas before the A4 mount, kept for layout debugging.
        canvas=f"{_FIGURES}/_work/figure4_canvas.pdf",
    log:
        "logs/7a_figures/plot_figure4.log",
    conda:
        "../envs/final_figures.yml"
    message:
        "*** [figures] Assembling Figure 4..."
    shell:
        """
        python workflow/scripts/figures/figure4.py \
            --fitting-results {input.fitting_results} \
            --output-pdf {output.pdf} \
            --output-review {output.review} \
            --canvas {output.canvas} &> {log}
        """


rule plot_figure5:
    input:
        # Panel A: the 4a stage's prepared per-insertion frame (in-gene CDS
        # positions + the release's DR, one row per insertion direction).
        insertions="results/4a_domain_differences/HD_DIT_HAP/_work/insertions.parquet",
        # Panel A's domain track: PomBase's protein-family annotation (the
        # script keeps the Pfam rows) and the peptide stats that fix the full
        # protein length the x axis spans.
        protein_domains=(
            f"resources/external/pombase/{DATASETS['reference']['pombase_version']}/"
            "Protein_features/protein_families_and_domains.tsv"
        ),
        peptide_stats=(
            f"resources/external/pombase/{DATASETS['reference']['pombase_version']}/"
            "Protein_features/peptide_stats.tsv"
        ),
    output:
        pdf=f"{_FIGURES}/figure5.pdf",
        review=f"{_FIGURES}/figure5.review.png",
        # The canvas before the A4 mount, kept for layout debugging.
        canvas=f"{_FIGURES}/_work/figure5_canvas.pdf",
    log:
        "logs/7a_figures/plot_figure5.log",
    conda:
        "../envs/final_figures.yml"
    message:
        "*** [figures] Assembling Figure 5..."
    shell:
        """
        python workflow/scripts/figures/figure5.py \
            --insertions {input.insertions} \
            --protein-domains {input.protein_domains} \
            --peptide-stats {input.peptide_stats} \
            --output-pdf {output.pdf} \
            --output-review {output.review} \
            --canvas {output.canvas} &> {log}
        """


def _density_report(name: str) -> str:
    """Upstream per-gene insertion-density report; its total_insertions column is plotted."""
    project_dir = DATASETS["datasets"][name]["release_dir"].removesuffix("/release")
    return (
        f"{DATASETS['snakemake_repo']}/{project_dir}/reports/"
        "insertion_density_analysis/insertion_density_analysis.tsv"
    )


rule plot_figure_s1:
    input:
        # Panel A is drawn outside the pipeline, embedded at its own page size
        # (fitted to the content width when it is wider than the canvas).
        schematic="resources/figures/figureS1a.pdf",
        # The 1a_pcr_qc stage publishes no table for panels b-d, only its 2x2
        # figure; these parquet intermediates are its prepared tables, so they
        # are the stable inputs here too.
        pbl_pbr="results/1a_pcr_qc/_work/pbl_pbr.parquet",
        tech="results/1a_pcr_qc/_work/tech.parquet",
        bio="results/1a_pcr_qc/_work/bio.parquet",
        # Panels E-H: each library's upstream insertion-density report, whose
        # total_insertions column is the per-gene count the figure plots.
        density=_density_report("HD_DIT_HAP"),
        density_traditional=_density_report("LD_haploid"),
        density_spore=_density_report("Spore2YES6_1328"),
        # Panels F-H: the deletion library's essential/non-essential calls,
        # one column of the 1c annotation reference indexed by systematic gene id.
        annotation_reference=_ANNOT_REF,
        # Panel J: curated HD_DIT_HAP growth curve (time vs cumulative generations).
        growth_curve="resources/curated/HD_DIT_HAP_growth_curve.tsv",
    output:
        pdf=f"{_FIGURES}/figure_s1.pdf",
        review=f"{_FIGURES}/figure_s1.review.png",
        # The canvas before the A4 mount, kept for layout debugging.
        canvas=f"{_FIGURES}/_work/figure_s1_canvas.pdf",
    log:
        "logs/7a_figures/plot_figure_s1.log",
    conda:
        "../envs/final_figures.yml"
    message:
        "*** [figures] Assembling Figure S1..."
    shell:
        """
        python workflow/scripts/figures/figure_s1.py \
            --schematic {input.schematic} \
            --pbl-pbr {input.pbl_pbr} \
            --tech {input.tech} \
            --bio {input.bio} \
            --density {input.density} \
            --density-traditional {input.density_traditional} \
            --density-spore {input.density_spore} \
            --annotation-reference {input.annotation_reference} \
            --growth-curve {input.growth_curve} \
            --output-pdf {output.pdf} \
            --output-review {output.review} \
            --canvas {output.canvas} &> {log}
        """
