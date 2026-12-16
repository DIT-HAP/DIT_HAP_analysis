# =============================================================================
# 1b_features.smk — Pombe coding gene feature collection (dataset-independent)
# =============================================================================
#
# Split by biological level: the DNA level is the "spine" (it builds the
# gffutils DB and enumerates the coding-gene set), and the other five levels
# read the DNA-level parquet to recover that set before assembling independently. A
# final merge rule joins the six per-level parquets into the feature matrix.
#
# Depends only on the reference PomBase version, not on any DIT-HAP sequencing
# project — no `dataset` wildcard (design doc §8). Per-level intermediates are
# parquets (not TSV) so bool/int dtypes and the intentional duplicate
# DeletionLibrary_essentiality column survive round-trip; only the final matrix
# is a TSV.

_LEVELS = "results/1b_features/{pombase_version}/_levels"


# --- DNA level (the spine: builds the DB, enumerates coding genes, codon usage) ---
rule collect_dna_features:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        genome_landmarks="config/genome_landmarks.yaml",
    output:
        dna=f"{_LEVELS}/dna_features.parquet",
        codon_usage="results/1b_features/{pombase_version}/codon_usage_matrix.tsv",
    log:
        "logs/1b_features/collect_dna_features_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [DNA] Collecting DNA-level features for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/collect_dna_features.py \
            --pombase-dir {input.pombase_dir} \
            --genome-landmarks {input.genome_landmarks} \
            --output {output.dna} \
            --codon-usage-output {output.codon_usage} &> {log}
        """


# --- RNA level ---
rule collect_rna_features:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        literature_dir="resources/literature",
        dna=f"{_LEVELS}/dna_features.parquet",
    output:
        rna=f"{_LEVELS}/rna_features.parquet",
    log:
        "logs/1b_features/collect_rna_features_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [RNA] Collecting RNA-level features for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/collect_rna_features.py \
            --pombase-dir {input.pombase_dir} \
            --literature-dir {input.literature_dir} \
            --dna-features {input.dna} \
            --output {output.rna} &> {log}
        """


# --- Protein level (slowest: walks the AlphaFold structure directory) ---
rule collect_protein_features:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        alphafold_dir=DATASETS["reference"]["alphafold_dir"],
        literature_dir="resources/literature",
        dna=f"{_LEVELS}/dna_features.parquet",
    output:
        protein=f"{_LEVELS}/protein_features.parquet",
    log:
        "logs/1b_features/collect_protein_features_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [protein] Collecting protein-level features for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/collect_protein_features.py \
            --pombase-dir {input.pombase_dir} \
            --alphafold-dir {input.alphafold_dir} \
            --literature-dir {input.literature_dir} \
            --dna-features {input.dna} \
            --output {output.protein} &> {log}
        """


# --- Deletion-library paralogues (long table) ---
# Not a feature level: nothing merges this into `merge_pombe_features`. It is its
# own rule because the parse is the awkward half — one `|`-joined cell per gene, the
# literal `NONE` for "none", and 2013-era ids that need PomBase-version-dependent
# resolution — and because the PAIRS are reusable while only the count is needed
# here. The xlsx is already a 1b input (collect_phenotype_features reads it).
rule build_deletion_library_paralogs:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        deletion_library_xlsx="resources/curated/deletion_library_categories.xlsx",
    output:
        paralogs="results/1b_features/{pombase_version}/deletion_library_paralogs.parquet",
    log:
        "logs/1b_features/build_deletion_library_paralogs_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [paralogs] Exploding the deletion-library Kim_Paralog column for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/build_deletion_library_paralogs.py \
            --deletion-library-xlsx {input.deletion_library_xlsx} \
            --gene-meta {input.pombase_dir}/Gene_metadata/gene_IDs_names_products.tsv \
            --output {output.paralogs} &> {log}
        """


# --- Evolutionary level ---
# Both paralog sources are declared as inputs and both paths are passed to the
# script, which reads only the one `features.paralog_source` selects; putting the
# source in the shell command is what makes Snakemake rerun on a config flip.
# `deletion_library` reads the long table above, never the xlsx.
rule collect_evolutionary_features:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        literature_dir="resources/literature",
        ensembl_paralogs_tsv="resources/external/ensembl/pombe_paralog_from_ensemble_biomart_export.tsv",
        deletion_library_paralogs="results/1b_features/{pombase_version}/deletion_library_paralogs.parquet",
        dna=f"{_LEVELS}/dna_features.parquet",
    output:
        evolutionary=f"{_LEVELS}/evolutionary_features.parquet",
    log:
        "logs/1b_features/collect_evolutionary_features_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [evolutionary] Collecting evolutionary-level features for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/collect_evolutionary_features.py \
            --pombase-dir {input.pombase_dir} \
            --literature-dir {input.literature_dir} \
            --paralog-source {config[features][paralog_source]} \
            --ensembl-paralogs-tsv {input.ensembl_paralogs_tsv} \
            --deletion-library-paralogs {input.deletion_library_paralogs} \
            --dna-features {input.dna} \
            --output {output.evolutionary} &> {log}
        """


# --- Network level (loads GO DAG/GAF for term richness) ---
rule collect_network_features:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        biogrid_tsv="resources/external/biogrid/BIOGRID-ORGANISM-Schizosaccharomyces_pombe_972h-5.0.251.tab3.txt",
        dna=f"{_LEVELS}/dna_features.parquet",
    output:
        network=f"{_LEVELS}/network_features.parquet",
    log:
        "logs/1b_features/collect_network_features_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [network] Collecting network-level features for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/collect_network_features.py \
            --pombase-dir {input.pombase_dir} \
            --biogrid-tsv {input.biogrid_tsv} \
            --dna-features {input.dna} \
            --output {output.network} &> {log}
        """


# --- Phenotype level ---
rule collect_phenotype_features:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        literature_dir="resources/literature",
        deletion_library_xlsx="resources/curated/deletion_library_categories.xlsx",
        essentiality_verification_csv="resources/curated/reviewed_essentiality_verification_20261216.xlsx",
        dna=f"{_LEVELS}/dna_features.parquet",
    output:
        phenotype=f"{_LEVELS}/phenotype_features.parquet",
    log:
        "logs/1b_features/collect_phenotype_features_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [phenotype] Collecting phenotype-level features for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/collect_phenotype_features.py \
            --pombase-dir {input.pombase_dir} \
            --literature-dir {input.literature_dir} \
            --deletion-library-xlsx {input.deletion_library_xlsx} \
            --essentiality-verification-csv {input.essentiality_verification_csv} \
            --dna-features {input.dna} \
            --output {output.phenotype} &> {log}
        """


# --- Merge (outer-join the six per-level parquets into the final matrix) ---
rule merge_pombe_features:
    input:
        pombase_dir="resources/external/pombase/{pombase_version}",
        dna=f"{_LEVELS}/dna_features.parquet",
        rna=f"{_LEVELS}/rna_features.parquet",
        protein=f"{_LEVELS}/protein_features.parquet",
        evolutionary=f"{_LEVELS}/evolutionary_features.parquet",
        network=f"{_LEVELS}/network_features.parquet",
        phenotype=f"{_LEVELS}/phenotype_features.parquet",
    output:
        features="results/1b_features/{pombase_version}/pombe_coding_gene_protein_features.tsv",
    log:
        "logs/1b_features/merge_pombe_features_{pombase_version}.log",
    conda:
        "../envs/biopython.yml"
    message:
        "*** [merge] Merging per-level features for PomBase {wildcards.pombase_version}..."
    shell:
        """
        python workflow/scripts/features/merge_features.py \
            --pombase-dir {input.pombase_dir} \
            --dna-features {input.dna} \
            --rna-features {input.rna} \
            --protein-features {input.protein} \
            --evolutionary-features {input.evolutionary} \
            --network-features {input.network} \
            --phenotype-features {input.phenotype} \
            --output {output.features} &> {log}
        """
