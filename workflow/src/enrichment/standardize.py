"""
Enrichment Statistics & Schema Standardization
==============================================

Shared Functional Core helpers that compute unified enrichment ratios and
2x2 contingency metrics across GO, FYPO, MONDO, KEGG, and STRING tables:

- ``query_fraction`` = k / n  (cluster hit share)
- ``term_coverage``  = k / M  (term background capture share)
- ``fold_enrichment`` = (k / n) / (M / N)
- ``odds_ratio`` = a*d / (b*c), using Haldane-Anscombe (+0.5 to every cell)
  whenever any cell of the 2x2 table is zero so finite positive ORs stay well
  defined without ``inf`` or ``NaN``
- ``ratio_in_study`` = "k/n", ``ratio_in_pop`` = "M/N"

Input
-----
- Any enrichment DataFrame carrying ``study_count``, ``study_n``, ``pop_count``,
  ``pop_n`` (plus ``FINALIZE_INPUT_COLUMNS`` when finalizing).

Output
------
- Standardized DataFrame carrying ``STANDARD_COLUMNS`` plus any optional
  source-specific columns that were present (e.g. ``pop_items``, ``level``,
  ``depth``, ``defn``).
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

from enrichment.deduplication import filter_by_pop_count
from enrichment.schema import OPTIONAL_SOURCE_COLUMNS, STANDARD_COLUMNS, EnrichmentCol

# =============================================================================
# 2. CONSTANTS
# =============================================================================
_HALDANE_SHIFT = 0.5
_LEGACY_ALIAS_COLUMNS = ["gene_ratio", "rich_factor"]


# =============================================================================
# 3. FUNCTIONAL CORE
# =============================================================================
def _compute_odds_ratio(
    k: np.ndarray, n: np.ndarray, pop_m: np.ndarray, pop_n: np.ndarray
) -> np.ndarray:
    """Compute exact 2x2 odds ratio, applying Haldane-Anscombe (+0.5) if any cell is zero."""
    b = n - k
    c = pop_m - k
    d = pop_n - pop_m - b
    valid = (k >= 0) & (b >= 0) & (c >= 0) & (d >= 0)
    has_zero = (k == 0) | (b == 0) | (c == 0) | (d == 0)

    exact = np.divide(k * d, b * c, out=np.full_like(k, np.nan, dtype=float), where=(b * c) > 0)
    haldane = ((k + _HALDANE_SHIFT) * (d + _HALDANE_SHIFT)) / (
        (b + _HALDANE_SHIFT) * (c + _HALDANE_SHIFT)
    )
    adjusted = np.where(has_zero, haldane, exact)
    return np.where(valid, adjusted, np.nan)


def compute_enrichment_statistics(frame: pd.DataFrame) -> pd.DataFrame:
    """Compute full-precision ratios, fold enrichment, Haldane-Anscombe OR, and ratio strings."""
    if frame.empty:
        return frame.assign(
            **{
                EnrichmentCol.QUERY_FRACTION: pd.Series(dtype=float),
                EnrichmentCol.TERM_COVERAGE: pd.Series(dtype=float),
                EnrichmentCol.FOLD_ENRICHMENT: pd.Series(dtype=float),
                EnrichmentCol.ODDS_RATIO: pd.Series(dtype=float),
                EnrichmentCol.RATIO_IN_STUDY: pd.Series(dtype=object),
                EnrichmentCol.RATIO_IN_POP: pd.Series(dtype=object),
            }
        )

    k = frame[EnrichmentCol.STUDY_COUNT].to_numpy(dtype=float)
    n = frame[EnrichmentCol.STUDY_N].to_numpy(dtype=float)
    pop_m = frame[EnrichmentCol.POP_COUNT].to_numpy(dtype=float)
    pop_n = frame[EnrichmentCol.POP_N].to_numpy(dtype=float)

    query_fraction = np.divide(k, n, out=np.full_like(k, np.nan), where=n > 0)
    term_coverage = np.divide(k, pop_m, out=np.full_like(k, np.nan), where=pop_m > 0)
    bg_fraction = np.divide(pop_m, pop_n, out=np.full_like(k, np.nan), where=pop_n > 0)
    fold_enrichment = np.divide(
        query_fraction,
        bg_fraction,
        out=np.full_like(k, np.nan),
        where=np.isfinite(query_fraction) & (bg_fraction > 0),
    )
    odds_ratio = _compute_odds_ratio(k, n, pop_m, pop_n)

    k_int = frame[EnrichmentCol.STUDY_COUNT].astype(int).astype(str)
    n_int = frame[EnrichmentCol.STUDY_N].astype(int).astype(str)
    m_int = frame[EnrichmentCol.POP_COUNT].astype(int).astype(str)
    pop_n_int = frame[EnrichmentCol.POP_N].astype(int).astype(str)

    return frame.assign(
        **{
            EnrichmentCol.QUERY_FRACTION: query_fraction,
            EnrichmentCol.TERM_COVERAGE: term_coverage,
            EnrichmentCol.FOLD_ENRICHMENT: fold_enrichment,
            EnrichmentCol.ODDS_RATIO: odds_ratio,
            EnrichmentCol.RATIO_IN_STUDY: k_int + "/" + n_int,
            EnrichmentCol.RATIO_IN_POP: m_int + "/" + pop_n_int,
        }
    )


def order_standard_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Order columns cleanly: ``STANDARD_COLUMNS``, known optional columns, then extra columns."""
    known = set(STANDARD_COLUMNS)
    optional = [col for col in OPTIONAL_SOURCE_COLUMNS if col in frame.columns]
    taken = known | set(optional) | set(_LEGACY_ALIAS_COLUMNS)
    extras = [col for col in frame.columns if col not in taken]
    return frame[[*STANDARD_COLUMNS, *optional, *extras]]


def standardize_enrichment_table(
    frame: pd.DataFrame,
    source: str,
    fdr_max: float | None = None,
    pop_count_max: int | None = None,
    drop_namespaces: Sequence[str] = (),
) -> pd.DataFrame:
    """Add unified stats and ``source``, apply optional filters, and return canonical columns."""
    out = compute_enrichment_statistics(frame.copy())
    out[EnrichmentCol.SOURCE] = source
    out = out.drop(columns=_LEGACY_ALIAS_COLUMNS, errors="ignore")

    # A single-gene study set carries no meaningful ORA signal; require study_n > 1.
    if not out.empty:
        out = out.loc[out[EnrichmentCol.STUDY_N] > 1].copy()

    if fdr_max is not None and not out.empty:
        out = out.loc[out[EnrichmentCol.P_FDR] < fdr_max].copy()

    if (pop_count_max is not None or drop_namespaces) and not out.empty:
        out = filter_by_pop_count(
            out,
            pop_count_max=pop_count_max,
            drop_namespaces=drop_namespaces,
        )

    out = order_standard_columns(out)
    if out.empty:
        return out.reset_index(drop=True)
    return out.sort_values(
        [
            EnrichmentCol.CLUSTER,
            EnrichmentCol.NAMESPACE,
            EnrichmentCol.P_FDR,
            EnrichmentCol.TERM_ID,
        ],
        kind="stable",
    ).reset_index(drop=True)
