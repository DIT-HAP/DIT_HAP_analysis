"""
STRING Network Enrichment Core
==============================

The STRING-db functional enrichment module and its local response cache so a
second run is offline and deterministic. Hits external web APIs on a cache
miss, so its Snakemake rule stays opt-in (outside ``rule all``).

Input
-----
- Per-cluster gene lists (``DIT_HAP_all_genes.txt`` and
  ``DIT_HAP_cluster_{n}_genes.txt``) from ``prepare_genesets.py``.

Output
------
- STRING enrichment frame formatted to the shared enrichment schema (with
  backfilled namespaces so Pfam/FYPO and newer categories never become ``NaN``).

Usage
-----
    from enrichment.network import StringNetworkConfig, run_string_enrichment

    config = StringNetworkConfig(enrichment_dir=..., output_dir=..., cache_dir=...)
"""

# =============================================================================
# 1. IMPORTS
# =============================================================================
from dataclasses import dataclass
import hashlib
from io import StringIO
from pathlib import Path
import time
from typing import Literal

from loguru import logger
import numpy as np
import pandas as pd
import requests
from requests.exceptions import RequestException

from enrichment.schema import STANDARD_COLUMNS, EnrichmentCol
from enrichment.standardize import compute_enrichment_statistics, order_standard_columns

# =============================================================================
# 2. CONSTANTS
# =============================================================================
STRING_API_URL = "https://string-db.org/api"
STRING_SPECIES_ID = "4896"
STRING_CALLER_IDENTITY = "dit-hap.analysis"
STRING_SEPARATOR = "%0d"
STRING_MAX_RETRIES = 5
STRING_RETRY_DELAY = 10

_STRING_NAMESPACE_LABELS = {
    "Process": "Biological Process (Gene Ontology)",
    "Component": "Cellular Component (Gene Ontology)",
    "Function": "Molecular Function (Gene Ontology)",
    "PMID": "Reference Publications (PubMed)",
    "NetworkNeighborAL": "Local Network Cluster (STRING)",
    "KEGG": "KEGG Pathways",
    "RCTM": "Reactome Pathways",
    "COMPARTMENTS": "Subcellular Localization (COMPARTMENTS)",
    "Keyword": "Annotated Keywords (UniProt)",
    "InterPro": "Protein Domains and Features (InterPro)",
    "SMART": "Protein Domains and Features (SMART)",
    "FYPO": "Fission Yeast Phenotype Ontology (FYPO)",
    "Pfam": "Protein Domains (Pfam)",
}

_STRING_RENAME = {
    "term": "term_id",
    "category": "namespace",
    "description": "term",
    "p_value": "p_uncorrected",
    "fdr": "p_fdr",
    "number_of_genes": "study_count",
    "number_of_genes_in_background": "pop_count",
    "preferredNames": "study_items",
}

_STRING_OUTPUT_COLUMNS = [
    "term_id",
    "namespace",
    "term",
    "p_uncorrected",
    "p_fdr",
    "query_fraction",
    "term_coverage",
    "fold_enrichment",
    "odds_ratio",
    "study_count",
    "study_n",
    "pop_count",
    "pop_n",
    "ratio_in_study",
    "ratio_in_pop",
    "study_items",
]


# =============================================================================
# 3. CONFIGURATION
# =============================================================================
@dataclass(kw_only=True, frozen=True)
class StringNetworkConfig:
    """Inputs, output, cache location, and optional raw TSV destination for STRING enrichment."""

    enrichment_dir: Path
    output_dir: Path
    cache_dir: Path
    raw_output: Path | None = None

    def validate(self) -> None:
        """Raise if the upstream enrichment directory is missing."""
        if not self.enrichment_dir.exists():
            raise ValueError(f"Enrichment input dir not found: {self.enrichment_dir}")


# =============================================================================
# 4. CACHE & HTTP HELPERS
# =============================================================================
def _read_gene_list(path: Path) -> list[str]:
    """Read a newline-delimited gene list into a list of non-empty ids."""
    return [line for line in path.read_text().splitlines() if line.strip()]


def _cache_key(*parts: str) -> str:
    """Deterministic short hash of the request-defining parts, for cache filenames."""
    return hashlib.sha1("||".join(parts).encode()).hexdigest()[:16]


def _cache_load(cache_dir: Path | None, key: str) -> pd.DataFrame | None:
    """Return a cached frame for ``key``, or None on a miss or when caching is off."""
    if cache_dir is None:
        return None
    path = cache_dir / f"{key}.tsv"
    if path.exists():
        return pd.read_csv(path, sep="\t")
    return None


def _cache_store(cache_dir: Path | None, key: str, frame: pd.DataFrame) -> None:
    """Persist a frame under ``key`` so a later run needs no network."""
    if cache_dir is None:
        return
    cache_dir.mkdir(parents=True, exist_ok=True)
    frame.to_csv(cache_dir / f"{key}.tsv", sep="\t", index=False)


def _post_string(request_url: str, params: dict) -> requests.Response:
    """POST once to STRING and raise on a transport or STRING-side error."""
    response = requests.post(request_url, data=params)
    response.raise_for_status()
    if "Something went wrong!" in response.text:
        raise RequestException("STRING communication_error: Something went wrong!")
    return response


def _post_string_with_retries(request_url: str, params: dict) -> requests.Response:
    """Retry the STRING POST until it succeeds or the attempt budget runs out."""
    for attempt in range(STRING_MAX_RETRIES):
        try:
            return _post_string(request_url, params)
        except RequestException as error:
            if attempt == STRING_MAX_RETRIES - 1:
                raise ValueError(
                    f"STRING API failed after {STRING_MAX_RETRIES} retries: {error}"
                ) from error
            time.sleep(STRING_RETRY_DELAY)
    raise ValueError(f"STRING API failed after {STRING_MAX_RETRIES} retries")


def stringdb_api_functions(
    output_format: Literal["tsv", "tsv-no-header", "json", "xml"] = "xml",
    method: Literal["get_string_ids", "enrichment"] = "get_string_ids",
    params: dict | None = None,
) -> pd.DataFrame:
    """POST to the STRING API with retries and parse the response into a frame."""
    params = params or {}
    request_url = "/".join([STRING_API_URL, output_format, method])
    response = _post_string_with_retries(request_url, params)

    match output_format:
        case "xml":
            return pd.read_xml(StringIO(response.text))
        case "tsv":
            return pd.read_csv(StringIO(response.text), sep="\t")
        case "tsv-no-header":
            return pd.read_csv(StringIO(response.text), sep="\t", header=None)
        case "json":
            return pd.read_json(StringIO(response.text))
        case _:
            raise ValueError(f"Invalid output format: {output_format}")


# =============================================================================
# 5. FORMATTING & DRIVERS
# =============================================================================
def backfill_string_namespaces(frame: pd.DataFrame) -> pd.DataFrame:
    """Fill null STRING namespaces (e.g. from older caches) using ``term_id`` prefixes."""
    if frame.empty:
        return frame
    is_missing = frame[EnrichmentCol.NAMESPACE].isna()
    if not is_missing.any():
        return frame

    out = frame.copy()
    term_ids = out[EnrichmentCol.TERM_ID].astype(str)
    inferred = np.select(
        [
            term_ids.str.startswith("FYPO:"),
            term_ids.str.match(r"^PF\d+$"),
        ],
        [
            _STRING_NAMESPACE_LABELS["FYPO"],
            _STRING_NAMESPACE_LABELS["Pfam"],
        ],
        default="STRING Other",
    )
    out[EnrichmentCol.NAMESPACE] = out[EnrichmentCol.NAMESPACE].where(~is_missing, inferred)
    return out


def format_string_enrichment_results(
    enrichment_df: pd.DataFrame, query_genes: list[str], background_genes: list[str]
) -> pd.DataFrame:
    """Rename STRING columns to the unified schema, compute metrics, and order namespaces."""
    formatted = enrichment_df.rename(columns=_STRING_RENAME).copy()
    formatted[EnrichmentCol.STUDY_N] = len(query_genes)
    formatted[EnrichmentCol.POP_N] = len(background_genes)
    formatted[EnrichmentCol.STUDY_ITEMS] = (
        formatted[EnrichmentCol.STUDY_ITEMS].astype(str).str.split(",").map(sorted).str.join(",")
    )

    raw_ns = formatted[EnrichmentCol.NAMESPACE].astype(str)
    formatted[EnrichmentCol.NAMESPACE] = raw_ns.map(_STRING_NAMESPACE_LABELS).fillna(raw_ns)

    formatted = compute_enrichment_statistics(formatted)[_STRING_OUTPUT_COLUMNS]
    namespace_order = {
        value: index for index, value in enumerate(_STRING_NAMESPACE_LABELS.values())
    }
    return (
        formatted.assign(_ns_order=formatted[EnrichmentCol.NAMESPACE].map(namespace_order))
        .sort_values(by=["_ns_order", EnrichmentCol.P_FDR], kind="stable")
        .drop(columns=["_ns_order"])
        .reset_index(drop=True)
    )


def _resolve_string_ids(bg_genes: list[str]) -> list[str]:
    """Map PomBase systematic ids to STRING ids for the background gene set."""
    id_params = {
        "identifiers": STRING_SEPARATOR.join(bg_genes),
        "species": STRING_SPECIES_ID,
        "limit": 1,
        "echo_query": 1,
        "caller_identity": STRING_CALLER_IDENTITY,
    }
    return stringdb_api_functions(output_format="xml", method="get_string_ids", params=id_params)[
        "stringId"
    ].tolist()


def stringdb_enrichment(
    query_genes: list[str], bg_genes: list[str], cache_dir: Path | None = None
) -> pd.DataFrame:
    """STRING enrichment for query vs background genes; cache-first, empty on failure."""
    key = _cache_key("string", ",".join(sorted(query_genes)), ",".join(sorted(bg_genes)))
    cached = _cache_load(cache_dir, key)
    if cached is not None:
        return cached

    string_ids = _resolve_string_ids(bg_genes)
    enrichment_params = {
        "identifiers": STRING_SEPARATOR.join(query_genes),
        "species": STRING_SPECIES_ID,
        "background_string_identifiers": STRING_SEPARATOR.join(string_ids),
        "caller_identity": STRING_CALLER_IDENTITY,
    }
    try:
        enrichment_df = stringdb_api_functions(
            output_format="xml", method="enrichment", params=enrichment_params
        )
    except (RequestException, ValueError, KeyError, pd.errors.ParserError) as error:
        logger.warning(f"STRING enrichment failed: {error}")
        return pd.DataFrame()

    formatted = format_string_enrichment_results(enrichment_df, query_genes, bg_genes)
    _cache_store(cache_dir, key, formatted)
    return formatted


def run_string_enrichment(config: StringNetworkConfig) -> pd.DataFrame:
    """STRING enrichment for every cluster, concatenated with repaired namespaces + metrics."""
    bg_genes = _read_gene_list(config.enrichment_dir / "DIT_HAP_all_genes.txt")
    cluster_files = sorted(config.enrichment_dir.glob("DIT_HAP_cluster_*_genes.txt"))

    per_cluster: dict[int, pd.DataFrame] = {}
    for cluster_file in cluster_files:
        cluster = int(cluster_file.stem.replace("DIT_HAP_cluster_", "").replace("_genes", ""))
        genes = _read_gene_list(cluster_file)
        logger.info(f"  STRING cluster {cluster}: {len(genes)} genes")
        frame = stringdb_enrichment(genes, bg_genes, cache_dir=config.cache_dir)
        per_cluster[cluster] = backfill_string_namespaces(frame)

    non_empty = {cluster: frame for cluster, frame in per_cluster.items() if not frame.empty}
    if not non_empty:
        return pd.DataFrame(columns=STANDARD_COLUMNS)
    combined = pd.concat(non_empty, axis=0).droplevel(1).rename_axis("Cluster").reset_index()
    combined = compute_enrichment_statistics(combined)
    combined[EnrichmentCol.SOURCE] = "string"
    return order_standard_columns(combined.drop(columns=["gene_ratio"], errors="ignore"))
