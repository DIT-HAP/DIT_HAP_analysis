"""
Cross-Source Enrichment Merge
=============================

Concatenate several standardized enrichment tables (GO, FYPO, MONDO, KEGG,
STRING) into one table whose rows keep their own ``source`` / ``namespace``
values. Only the shared ``STANDARD_COLUMNS`` contract is required; optional
source-specific columns survive as a union.

``depth`` is filled with 0 for sources that do not emit it (KEGG, STRING), so the
dedup step's documented optional-depth fallback stays valid after the merge
instead of tripping over NaN.

Input
-----
- Two or more standardized enrichment DataFrames

Output
------
- One concatenated DataFrame in canonical column order
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
from __future__ import annotations

from collections.abc import Sequence

import pandas as pd

from enrichment.schema import EnrichmentCol
from enrichment.standardize import order_standard_columns

# =============================================================================
# 2. FUNCTIONAL CORE
# =============================================================================


def merge_enrichment_tables(frames: Sequence[pd.DataFrame]) -> pd.DataFrame:
    """Concatenate standardized enrichment tables into one canonical-column table."""
    merged = pd.concat(list(frames), ignore_index=True, sort=False)
    if EnrichmentCol.DEPTH in merged.columns:
        merged[EnrichmentCol.DEPTH] = merged[EnrichmentCol.DEPTH].fillna(0).astype(int)
    return order_standard_columns(merged)
