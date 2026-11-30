"""
Gene-Level Clustering — Feature Similarity
===========================================

Pure core of the 3b feature-selection diagnostic: the pairwise coefficient
matrices over the curve-fit features and the similarity tree the clustermaps are
drawn in. Kept out of the plotting script so the maths is importable (and
testable) without a plotting stack.

The clustering itself still uses only SELECTED_FEATURES (DR, DL); this module
exists to show, before that pair is fixed, which other curve-fit features carry
independent information and which repeat one already used.

Input
-----
- Gene-level curve-fitting statistics (release/gene_level/fitting_results.tsv)

Output
------
- Functions returning DataFrames / linkage arrays; the driver script persists them.

Usage
-----
    from clustering.similarity import correlation_matrix, feature_linkage
    matrix = correlation_matrix(frame, "spearman")
    tree = feature_linkage(matrix)

Author:   Yusheng Yang (guidance) + Claude (implementation)
Date:     2026-11-30
Version:  1.0.0
"""

# =============================================================================
# IMPORTS
# =============================================================================
# 1. Standard Library Imports
from pathlib import Path
from typing import Literal

# 2. Data Processing Imports
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

# 3. Local Imports
from clustering.candidates import ALL_FEATURES
from io_table import read_file
from release_schema import normalize_legacy_metrics

# =============================================================================
# GLOBAL CONSTANTS
# =============================================================================
# The two coefficients, in panel order: (pandas .corr method, panel title).
CorrelationMethod = Literal["pearson", "spearman"]
CORRELATION_METHODS: tuple[tuple[CorrelationMethod, str], ...] = (
    ("pearson", "Pearson"),
    ("spearman", "Spearman"),
)
# The tree is built on 1 - coefficient with average linkage: the distance a
# clustermap of correlations is conventionally read on, and the plotter's own
# default method, so the drawn tree matches what a reader assumes.
LINKAGE_METHOD = "average"


# =============================================================================
# CORE LOGIC
# =============================================================================
def load_feature_frame(fitting_results: Path) -> pd.DataFrame:
    """Read the fitting table, normalise legacy um/lam headers, and select ALL_FEATURES."""
    data = normalize_legacy_metrics(read_file(fitting_results, index_col=[0]))
    missing = set(ALL_FEATURES) - set(data.columns)
    if missing:
        raise ValueError(f"Fitting table is missing feature columns: {sorted(missing)}")
    return data[list(ALL_FEATURES)]


def correlation_matrix(frame: pd.DataFrame, method: CorrelationMethod) -> pd.DataFrame:
    """Symmetric feature x feature coefficient matrix (pairwise-complete observations)."""
    return frame.corr(method=method)


def feature_linkage(matrix: pd.DataFrame, method: str = LINKAGE_METHOD) -> np.ndarray:
    """Tree over the features on the distance 1 - coefficient.

    Float error can push 1 - r a hair below 0; squareform rejects a negative
    distance, so the matrix is clipped before the diagonal is zeroed.
    """
    distance = np.clip(1.0 - matrix.to_numpy(dtype=float), 0.0, None)
    np.fill_diagonal(distance, 0.0)
    return linkage(squareform(distance, checks=False), method=method)
