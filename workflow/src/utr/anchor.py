"""
UTR Anchor Analysis — Core Logic
================================

Pure transformations behind the GFF3-TSS promoter-landmark analysis: prepare the
protein-coding genes, collapse insertions to one DR per genomic site, assign
each site to a gene (coding annotation > 5' UTR interval > nearest TSS), and
bin the insertion/gene DR ratio around the three landmarks under each 5' UTR
length stratum.

The three landmarks are TSS - 30 bp (a TATA-box proxy; DeepCAGE puts the
TATA-enriched region at -25 to -37 bp from the TSS), the TSS, and the start
codon. Within a narrow UTR-length stratum their offsets are fixed, so the three
alignments of the same sites show which landmark organises the severity profile.
In-gene coding insertions from the same genes form the control. A fourth,
gene-centred panel bins the sites 1-100 bp downstream of each gene's stop codon;
those sites are assigned by position, not by the three-rule assignment above.

Input frames carry the columns referenced by each function; this module performs
no file I/O. The shell scripts are ``workflow/scripts/utr/compute_anchor_tables.py``
(tables), ``plot_anchor_boxplots_cns.py`` (static figure) and
``plot_anchor_boxplots_altair.py`` (interactive page).

Usage
-----
    from utr.anchor import assign_sites, build_points, filter_points
"""

# =============================================================================
# IMPORTS
# =============================================================================
# 1. Standard Library Imports
import numpy as np
import pandas as pd

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
TATA_OFFSET = 30
WINDOW = 100
BIN_WIDTH = 25
GENE_DR_CUTOFF = -0.5
MAX_UTR_LENGTH = 5000
ASSIGN_WINDOW = 500
AMBIGUITY_BP = 100

STRATA = [
    (0, 25),
    (25, 50),
    (50, 75),
    (75, 100),
    (100, 150),
    (150, 300),
    (300, 5000),
]
STRATUM_LABELS = {
    (0, 25): "5'UTR 0-25 bp",
    (25, 50): "5'UTR 25-50 bp",
    (50, 75): "5'UTR 50-75 bp",
    (75, 100): "5'UTR 75-100 bp",
    (100, 150): "5'UTR 100-150 bp",
    (150, 300): "5'UTR 150-300 bp",
    (300, 5000): "5'UTR >300 bp",
}

# Landmark name -> signed-distance column; the same sites are re-indexed three times.
ANCHOR_COLUMNS = (("TSS-30", "x_tata"), ("TSS", "x_tss"), ("ATG", "x_atg"))

# The stop-codon panel is gene-centred: sites 1-100 bp past each gene's stop.
STOP_ANCHORS = (("Stop", "x_stop"),)

AGGREGATIONS = ("none", "gene_mean", "gene_median")
AGGREGATION_UNITS = {"none": "insertions", "gene_mean": "genes", "gene_median": "genes"}
AGGREGATION_LABELS = {
    "none": "one point per insertion",
    "gene_mean": "one point per gene — mean of its insertions in the bin",
    "gene_median": "one point per gene — median of its insertions in the bin",
}

# Per-site columns written for the figure inputs.
POINT_COLUMNS = [
    "Chr",
    "Coordinate",
    "gene",
    "gene_name",
    "strand",
    "TSS",
    "ATG",
    "L",
    "assign_source",
    "x_tss",
    "x_tata",
    "x_atg",
    "DR",
    "DR_gene",
    "ratio",
    "annot_type",
    "annot_id",
    "dist_stop",
    "ambiguous_tss",
]

# Per-site columns of the gene-centred stop-downstream table.
STOP_COLUMNS = [
    "gene",
    "gene_name",
    "Chr",
    "strand",
    "sign",
    "TSS",
    "ATG",
    "STOP",
    "L",
    "Coordinate",
    "x_stop",
    "DR",
    "DR_gene",
    "ratio",
    "annot_type",
    "assign_source",
]


# =============================================================================
# CORE LOGIC — input frames
# =============================================================================
def build_genes(tss: pd.DataFrame) -> pd.DataFrame:
    """Protein-coding genes with signed TSS/ATG coordinates, 5' UTR length, and interval."""
    genes = tss[tss["Gene_type"] == "protein_coding"].copy()
    genes = genes.rename(
        columns={
            "Systematic ID": "gene",
            "Gene": "gene_name",
            "Strand": "strand",
            "TSS_coordinate": "TSS",
            "Start_codon_coordinate": "ATG",
            "Stop_codon_coordinate": "STOP",
        }
    )
    genes = genes.dropna(subset=["TSS", "ATG"]).copy()
    genes["TSS"] = genes["TSS"].astype(int)
    genes["ATG"] = genes["ATG"].astype(int)
    genes["strand"] = genes["strand"].astype(str).str.strip()
    genes["gene_name"] = genes["gene_name"].fillna(genes["gene"])
    genes = genes[genes["strand"].isin(["+", "-"])].copy()

    genes["sign"] = np.where(genes["strand"] == "+", 1, -1)
    genes["L"] = (genes["ATG"] - genes["TSS"]) * genes["sign"]
    genes["utr_lo"] = np.minimum(genes["TSS"], genes["ATG"])
    genes["utr_hi"] = np.maximum(genes["TSS"], genes["ATG"])
    return genes[
        [
            "gene",
            "gene_name",
            "Chr",
            "strand",
            "TSS",
            "ATG",
            "STOP",
            "sign",
            "L",
            "utr_lo",
            "utr_hi",
        ]
    ].reset_index(drop=True)


def gene_dr_table(gene_result: pd.DataFrame) -> pd.DataFrame:
    """Gene-level DR keyed by systematic ID."""
    frame = gene_result[["Systematic ID", "DR"]].dropna(subset=["DR"])
    frame = frame.rename(columns={"Systematic ID": "gene", "DR": "DR_gene"})
    return frame.drop_duplicates(subset=["gene"]).reset_index(drop=True)


def collapse_sites(fitting_results: pd.DataFrame) -> pd.DataFrame:
    """One DR value per genomic site (mean of the Forward/Reverse orientations)."""
    sites = fitting_results[["Chr", "Coordinate", "DR"]].dropna(subset=["DR"]).copy()
    sites["Coordinate"] = sites["Coordinate"].astype(int)
    return (
        sites.groupby(["Chr", "Coordinate"], as_index=False)
        .agg(DR=("DR", "mean"))
        .reset_index(drop=True)
    )


def prepare_annotations(annotations: pd.DataFrame) -> pd.DataFrame:
    """One release annotation row per genomic site, renamed for the assignment."""
    frame = annotations[
        ["Chr", "Coordinate", "Type", "Systematic ID", "Distance_to_stop_codon"]
    ].drop_duplicates(subset=["Chr", "Coordinate"])
    return frame.rename(
        columns={
            "Type": "annot_type",
            "Systematic ID": "annot_id",
            "Distance_to_stop_codon": "dist_stop",
        }
    ).reset_index(drop=True)


# =============================================================================
# CORE LOGIC — site assignment
# =============================================================================
def _nearest_tss(
    candidates: pd.DataFrame, positions: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Nearest and second-nearest TSS gene and distances for each genomic position."""
    tss_sorted = candidates.sort_values("TSS").reset_index(drop=True)
    tss_coords = tss_sorted["TSS"].to_numpy(dtype=np.int64)
    right = np.searchsorted(tss_coords, positions, side="left")
    candidate_idx = np.stack([right - 2, right - 1, right, right + 1], axis=1)
    valid = (candidate_idx >= 0) & (candidate_idx < len(tss_coords))
    clipped = np.clip(candidate_idx, 0, len(tss_coords) - 1)
    distance = np.abs(positions[:, None] - tss_coords[clipped])
    distance = np.where(valid, distance, np.inf)
    order = np.argsort(distance, axis=1)
    rows = np.arange(len(positions))
    nearest_gene = tss_sorted["gene"].to_numpy()[clipped[rows, order[:, 0]]]
    return nearest_gene, distance[rows, order[:, 0]], distance[rows, order[:, 1]]


def _utr_interval_gene(valid_utr: pd.DataFrame, positions: np.ndarray) -> np.ndarray:
    """Gene whose 5' UTR interval contains each position, choosing the narrowest when nested."""
    if valid_utr.empty:
        return np.full(len(positions), None, dtype=object)
    interval_sorted = valid_utr.sort_values("utr_lo").reset_index(drop=True)
    starts = interval_sorted["utr_lo"].to_numpy(dtype=np.int64)
    ends = interval_sorted["utr_hi"].to_numpy(dtype=np.int64)
    lengths = interval_sorted["L"].to_numpy(dtype=float)
    right_interval = np.searchsorted(starts, positions, side="right") - 1

    best_idx = np.full(len(positions), -1, dtype=int)
    best_length = np.full(len(positions), np.inf)
    # Only a few intervals can start left of a position and still contain it.
    for offset in range(4):
        idx = right_interval - offset
        clipped_idx = np.clip(idx, 0, len(starts) - 1)
        contains = (idx >= 0) & (starts[clipped_idx] <= positions) & (positions < ends[clipped_idx])
        better = contains & (lengths[clipped_idx] < best_length)
        best_idx[better] = clipped_idx[better]
        best_length[better] = lengths[clipped_idx][better]

    gene_values = interval_sorted["gene"].to_numpy()
    assigned = np.full(len(positions), None, dtype=object)
    assigned[best_idx >= 0] = gene_values[best_idx[best_idx >= 0]]
    return assigned


def assign_sites(
    sites: pd.DataFrame, genes: pd.DataFrame, annotations: pd.DataFrame
) -> pd.DataFrame:
    """Assign each site by coding annotation, 5' UTR interval, or nearest TSS, in that order."""
    frames: list[pd.DataFrame] = []
    for chrom, block in sites.groupby("Chr", sort=False):
        candidates = genes[genes["Chr"] == chrom].copy()
        if candidates.empty:
            continue
        block = block.merge(
            annotations[annotations["Chr"] == chrom], on=["Chr", "Coordinate"], how="left"
        )
        positions = block["Coordinate"].to_numpy(dtype=np.int64)

        nearest_gene, dist_nearest, dist_second = _nearest_tss(candidates, positions)
        valid_utr = candidates[(candidates["L"] > 0) & (candidates["L"] < MAX_UTR_LENGTH)]
        interval_values = pd.Series(_utr_interval_gene(valid_utr, positions), index=block.index)
        interval_mask = interval_values.notna()

        coding_gene = block["annot_id"].where(block["annot_type"] == "Coding gene")
        coding_ok = coding_gene.isin(candidates["gene"]).to_numpy()

        assigned = pd.Series([None] * len(block), index=block.index, dtype=object)
        assigned[interval_mask] = interval_values[interval_mask]
        assigned[coding_ok] = coding_gene.to_numpy()[coding_ok]
        nearest_ok = pd.Series(dist_nearest <= ASSIGN_WINDOW, index=block.index)
        nearest_mask = assigned.isna() & nearest_ok
        assigned[nearest_mask] = nearest_gene[nearest_mask.to_numpy()]

        source = pd.Series("nearest_tss", index=block.index, dtype=object)
        source[interval_mask] = "utr_interval"
        source[coding_ok] = "coding_annotation"
        source[assigned.isna()] = "unassigned"

        out = block.copy()
        out["gene"] = assigned
        out["assign_source"] = source
        out["dist_tss"] = dist_nearest
        out["dist_tss_2"] = dist_second
        out["ambiguous_tss"] = (dist_second - dist_nearest) < AMBIGUITY_BP
        frames.append(out[out["gene"].notna()])

    return pd.concat(frames, ignore_index=True)


def build_points(
    assigned: pd.DataFrame, genes: pd.DataFrame, gene_dr: pd.DataFrame
) -> pd.DataFrame:
    """Add gene coordinates, signed landmark distances, and the insertion/gene DR ratio."""
    points = assigned.merge(
        genes[["gene", "gene_name", "Chr", "strand", "TSS", "ATG", "sign", "L"]],
        on="gene",
        how="left",
        suffixes=("", "_gene"),
    )
    points = points.merge(gene_dr, on="gene", how="left")
    points["x_tss"] = (points["Coordinate"] - points["TSS"]) * points["sign"]
    points["x_tata"] = points["x_tss"] + TATA_OFFSET
    points["x_atg"] = (points["Coordinate"] - points["ATG"]) * points["sign"]
    points["ratio"] = points["DR"] / points["DR_gene"]
    return points.reset_index(drop=True)


def filter_points(points: pd.DataFrame) -> pd.DataFrame:
    """Keep assigned sites in DR-passing genes with a 0 < 5' UTR < cap."""
    kept = points.dropna(subset=["DR_gene", "ratio"])
    is_depleted = kept["DR_gene"] < GENE_DR_CUTOFF
    has_utr = (kept["L"] > 0) & (kept["L"] < MAX_UTR_LENGTH)
    return kept[is_depleted & has_utr].copy()


def select_control(points: pd.DataFrame) -> pd.DataFrame:
    """Coding-annotation insertions of the same gene, excluding the last 4 bp before the stop."""
    is_coding = points["annot_type"].eq("Coding gene")
    same_gene = points["annot_id"].eq(points["gene"])
    past_stop = points["dist_stop"].gt(4)
    return points[is_coding & same_gene & past_stop].copy()


def select_genes(genes: pd.DataFrame, gene_dr: pd.DataFrame) -> pd.DataFrame:
    """Genes passing the gene-DR and 5' UTR filters, with their gene DR."""
    frame = genes.merge(gene_dr, on="gene", how="inner")
    is_depleted = frame["DR_gene"] < GENE_DR_CUTOFF
    has_utr = (frame["L"] > 0) & (frame["L"] < MAX_UTR_LENGTH)
    return frame[is_depleted & has_utr].copy()


def stop_points(
    sites: pd.DataFrame, genes: pd.DataFrame, annotations: pd.DataFrame, *, window: int = WINDOW
) -> pd.DataFrame:
    """Sites 1..window bp downstream of each gene's stop codon, with its DR ratio."""
    frames: list[pd.DataFrame] = []
    for chrom, block in sites.groupby("Chr", sort=False):
        block = block.sort_values("Coordinate").reset_index(drop=True)
        positions = block["Coordinate"].to_numpy(dtype=np.int64)
        for row in genes[genes["Chr"] == chrom].itertuples(index=False):
            stop = int(row.STOP)
            if row.sign == 1:
                low, high = stop + 1, stop + window - 1
            else:
                low, high = stop - window + 1, stop - 1
            start = np.searchsorted(positions, low, side="left")
            end = np.searchsorted(positions, high, side="right")
            if start == end:
                continue
            hits = block.iloc[start:end].copy()
            hits["gene"] = row.gene
            hits["gene_name"] = row.gene_name
            hits["strand"] = row.strand
            hits["sign"] = row.sign
            hits["TSS"] = row.TSS
            hits["ATG"] = row.ATG
            hits["STOP"] = stop
            hits["L"] = row.L
            hits["DR_gene"] = row.DR_gene
            frames.append(hits)
    points = pd.concat(frames, ignore_index=True)
    points = points.merge(annotations, on=["Chr", "Coordinate"], how="left")
    points["x_stop"] = (points["Coordinate"] - points["STOP"]) * points["sign"]
    points["ratio"] = points["DR"] / points["DR_gene"]
    points["assign_source"] = "stop_downstream"
    return points[STOP_COLUMNS]


def window_points(points: pd.DataFrame) -> pd.DataFrame:
    """Rows with a site inside at least one landmark's +/-WINDOW."""
    in_tss = (points["x_tss"] >= -WINDOW) & (points["x_tss"] < WINDOW)
    in_tata = (points["x_tata"] >= -WINDOW) & (points["x_tata"] < WINDOW)
    in_atg = (points["x_atg"] >= -WINDOW) & (points["x_atg"] < WINDOW)
    return points[in_tss | in_tata | in_atg].copy()


# =============================================================================
# CORE LOGIC — strata and bins
# =============================================================================
def select_stratum(df: pd.DataFrame, low: int, high: int) -> pd.DataFrame:
    """Rows whose 5' UTR length falls in [low, high)."""
    return df[(df["L"] >= low) & (df["L"] < high)].copy()


def stratum_gene_counts(points: pd.DataFrame) -> dict[tuple[int, int], int]:
    """Genes with at least one assigned site per 5' UTR stratum."""
    return {
        (low, high): int(select_stratum(points, low, high)["gene"].nunique())
        for low, high in STRATA
    }


def make_bin_table(
    points: pd.DataFrame,
    low: int,
    high: int,
    anchors: tuple[tuple[str, str], ...] = ANCHOR_COLUMNS,
) -> pd.DataFrame:
    """One row per site x anchor with its left-closed 25 bp bin inside one stratum."""
    edges = np.arange(-WINDOW, WINDOW + BIN_WIDTH, BIN_WIDTH)
    stratum = select_stratum(points, low, high)
    frames: list[pd.DataFrame] = []
    for anchor, column in anchors:
        block = stratum[(stratum[column] >= -WINDOW) & (stratum[column] < WINDOW)].copy()
        block["bin"] = pd.cut(block[column], bins=edges, right=False)
        block["bin_left"] = edges[block["bin"].cat.codes.to_numpy()]
        block["bin_right"] = block["bin_left"] + BIN_WIDTH
        block["bin_mid"] = block["bin_left"] + BIN_WIDTH / 2
        block["anchor"] = anchor
        block["stratum_low"] = low
        block["stratum_high"] = high
        block["n_insertions"] = 1
        frames.append(
            block[
                [
                    "anchor",
                    "stratum_low",
                    "stratum_high",
                    "bin",
                    "bin_left",
                    "bin_right",
                    "bin_mid",
                    "ratio",
                    "gene",
                    "n_insertions",
                ]
            ]
        )
    return pd.concat(frames, ignore_index=True)


def aggregate_bins(bins: pd.DataFrame, aggregation: str) -> pd.DataFrame:
    """Collapse insertions to one box point per gene within each stratum x anchor x bin."""
    if aggregation == "none":
        return bins.copy()
    func = {"gene_mean": "mean", "gene_median": "median"}[aggregation]
    keys = [
        "stratum_low",
        "stratum_high",
        "anchor",
        "bin",
        "bin_left",
        "bin_right",
        "bin_mid",
        "gene",
    ]
    return (
        bins.groupby(keys, observed=True)
        .agg(ratio=("ratio", func), n_insertions=("ratio", "size"))
        .reset_index()
    )


def build_control_values(control: pd.DataFrame, aggregation: str) -> pd.DataFrame:
    """Collapse in-gene control insertions to box points within each stratum."""
    if aggregation == "none":
        frame = control[["L", "gene", "ratio"]].copy()
        frame["n_insertions"] = 1
    else:
        func = {"gene_mean": "mean", "gene_median": "median"}[aggregation]
        frame = (
            control.groupby(["L", "gene"], observed=True)
            .agg(ratio=("ratio", func), n_insertions=("ratio", "size"))
            .reset_index()
        )
    frames: list[pd.DataFrame] = []
    for low, high in STRATA:
        block = select_stratum(frame, low, high)
        block["stratum_low"] = low
        block["stratum_high"] = high
        frames.append(block[["stratum_low", "stratum_high", "gene", "ratio", "n_insertions"]])
    return pd.concat(frames, ignore_index=True)


def _insertion_density(values: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """Per key: total/maximum insertions per gene and the top-1/top-10 insertion share."""
    per_gene = values.groupby([*keys, "gene"], observed=True)["n_insertions"].sum().reset_index()
    return per_gene.groupby(keys, observed=True)["n_insertions"].agg(
        n_insertions="sum",
        max_insertions_per_gene="max",
        top1_share=lambda counts: counts.max() / counts.sum(),
        top10_share=lambda counts: counts.nlargest(10).sum() / counts.sum(),
    )


def summarise_bins(bins: pd.DataFrame) -> pd.DataFrame:
    """Per stratum x anchor x bin counts, insertion density, and ratio quantiles."""
    keys = ["stratum_low", "stratum_high", "anchor", "bin"]
    values = bins.dropna(subset=["ratio"])
    stats = values.groupby(keys, observed=True).agg(
        n=("ratio", "size"),
        n_genes=("gene", "nunique"),
        median=("ratio", "median"),
        q25=("ratio", lambda series: series.quantile(0.25)),
        q75=("ratio", lambda series: series.quantile(0.75)),
    )
    summary = stats.join(_insertion_density(bins, keys), how="left").reset_index()
    summary["bin_left"] = summary["bin"].map(lambda interval: interval.left).astype(int)
    summary["bin_right"] = summary["bin"].map(lambda interval: interval.right).astype(int)
    summary["bin_mid"] = summary["bin"].map(lambda interval: interval.mid).astype(float)
    return summary[
        [
            "stratum_low",
            "stratum_high",
            "anchor",
            "bin_left",
            "bin_right",
            "bin_mid",
            "n",
            "n_genes",
            "n_insertions",
            "max_insertions_per_gene",
            "top1_share",
            "top10_share",
            "median",
            "q25",
            "q75",
        ]
    ]


def summarise_control(values: pd.DataFrame) -> pd.DataFrame:
    """Per stratum in-gene control counts, insertion density, and ratio quantiles."""
    keys = ["stratum_low", "stratum_high"]
    ratios = values.dropna(subset=["ratio"])
    stats = ratios.groupby(keys, observed=True).agg(
        n=("ratio", "size"),
        n_genes=("gene", "nunique"),
        median=("ratio", "median"),
        q25=("ratio", lambda series: series.quantile(0.25)),
        q75=("ratio", lambda series: series.quantile(0.75)),
    )
    summary = stats.join(_insertion_density(values, keys), how="left").reset_index()
    return summary[
        [
            "stratum_low",
            "stratum_high",
            "n",
            "n_genes",
            "n_insertions",
            "max_insertions_per_gene",
            "top1_share",
            "top10_share",
            "median",
            "q25",
            "q75",
        ]
    ]


def aggregation_suffix(aggregation: str) -> str:
    """Return the filename suffix for an aggregation mode."""
    return "" if aggregation == "none" else f"_{aggregation}"
