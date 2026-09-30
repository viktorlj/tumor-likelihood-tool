"""Polars query functions for tumor-type and gene profile browsing views.

Uses lazy parquet scans so evidence DataFrames are never held in memory.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

VALID_EVIDENCE_TYPES = {"mutation_allele", "mutation_gene", "cna"}
VALID_SORT_OPTIONS = {"fold_enrichment", "frequency", "q_value"}

SIG_Q_THRESHOLD = 0.05
SIG_FE_THRESHOLD = 1.0


def query_detailed_event_profiles(
    parquet_path: Path,
    tumor_types: list[str],
    event_ids: list[str],
) -> list[dict]:
    """Return descriptive detailed-type rows for requested single events.

    The result includes sub-threshold rows because this drill-down reports
    observed frequency and within-parent enrichment rather than selecting or
    predicting a detailed tumor type.
    """
    if not tumor_types or not event_ids:
        return []

    result = (
        pl.scan_parquet(parquet_path)
        .filter(
            pl.col("class_name").is_in(tumor_types)
            & pl.col("event_id").is_in(event_ids)
        )
        .collect()
    )
    if result.is_empty():
        return []

    eligibility = (
        pl.col("display_eligible").fill_null(False)
        if "display_eligible" in result.columns
        else ((pl.col("q_value") < SIG_Q_THRESHOLD) & (pl.col("fold_enrichment") > SIG_FE_THRESHOLD))
    )
    result = result.with_columns(
        (pl.col("affected_count") / pl.col("group_total") * 100)
        .round(2)
        .alias("frequency_pct"),
        eligibility.alias("is_significant"),
    )

    class_order = {name: index for index, name in enumerate(tumor_types)}
    event_order = {name: index for index, name in enumerate(event_ids)}
    rows = result.select(
        "event_id",
        "event_label",
        "evidence_type",
        "class_name",
        "fold_enrichment",
        "q_value",
        "affected_count",
        "group_total",
        "frequency_pct",
        "is_significant",
    ).to_dicts()
    rows.sort(
        key=lambda row: (
            class_order[str(row["class_name"])],
            event_order[str(row["event_id"])],
        )
    )
    return rows


def query_tumor_profile(
    parquet_path: Path,
    tumor_type: str,
    evidence_type: str = "mutation_allele",
    sort_by: str = "fold_enrichment",
    limit: int = 50,
    include_subthreshold: bool = False,
) -> tuple[list[dict], int]:
    """Return top enrichment events for a specific tumor type.

    Returns (items, total_significant) where items is a list of dicts
    and total_significant is the count of significant events before limiting.
    """
    base_filter = (
        (pl.col("class_name") == tumor_type)
        & (pl.col("evidence_type") == evidence_type)
    )
    result = pl.scan_parquet(parquet_path).filter(base_filter).collect()

    eligibility = (
        pl.col("display_eligible").fill_null(False)
        if "display_eligible" in result.columns
        else ((pl.col("q_value") < SIG_Q_THRESHOLD) & (pl.col("fold_enrichment") > SIG_FE_THRESHOLD))
    )

    result = result.with_columns(
        (pl.col("affected_count") / pl.col("group_total") * 100)
        .round(2)
        .alias("frequency_pct"),
        eligibility.alias("is_significant"),
    )

    total_significant = result.filter(pl.col("is_significant")).height

    if not include_subthreshold:
        result = result.filter(pl.col("is_significant"))

    if sort_by == "frequency":
        result = result.sort("frequency_pct", descending=True)
    elif sort_by == "q_value":
        result = result.sort("q_value", descending=False)
    else:
        result = result.sort("fold_enrichment", descending=True)

    result = result.head(limit)

    columns = [
        "event_label", "gene", "protein_key", "cna_state",
        "fold_enrichment", "q_value", "affected_count", "group_total",
        "frequency_pct", "log_bf", "is_significant",
    ]
    return result.select(columns).to_dicts(), total_significant


def query_gene_profile(
    parquet_path: Path,
    gene: str,
    evidence_type: str = "mutation_gene",
    sort_by: str = "fold_enrichment",
    limit: int = 50,
    include_subthreshold: bool = False,
) -> tuple[list[dict], int]:
    """Return enrichment data for a specific gene across all tumor types.

    Returns (items, total_results) where items is a list of dicts
    and total_results is the count of significant results before limiting.
    """
    base_filter = (
        (pl.col("gene") == gene)
        & (pl.col("evidence_type") == evidence_type)
    )
    result = pl.scan_parquet(parquet_path).filter(base_filter).collect()

    eligibility = (
        pl.col("display_eligible").fill_null(False)
        if "display_eligible" in result.columns
        else ((pl.col("q_value") < SIG_Q_THRESHOLD) & (pl.col("fold_enrichment") > SIG_FE_THRESHOLD))
    )

    result = result.with_columns(
        (pl.col("affected_count") / pl.col("group_total") * 100)
        .round(2)
        .alias("frequency_pct"),
        eligibility.alias("is_significant"),
    )

    total_significant = result.filter(pl.col("is_significant")).height

    if not include_subthreshold:
        result = result.filter(pl.col("is_significant"))

    if sort_by == "frequency":
        result = result.sort("frequency_pct", descending=True)
    elif sort_by == "q_value":
        result = result.sort("q_value", descending=False)
    else:
        result = result.sort("fold_enrichment", descending=True)

    result = result.head(limit)

    columns = [
        "class_name", "event_label", "protein_key", "cna_state",
        "fold_enrichment", "q_value", "affected_count", "group_total",
        "frequency_pct", "log_bf", "is_significant",
    ]
    return result.select(columns).to_dicts(), total_significant


def get_gene_list(parquet_path: Path) -> list[str]:
    """Return sorted list of unique gene symbols in the evidence data."""
    return sorted(
        pl.scan_parquet(parquet_path)
        .filter(
            pl.col("evidence_type").is_in(["mutation_allele", "mutation_gene", "cna"])
        )
        .select("gene")
        .drop_nulls()
        .unique()
        .collect()
        .to_series()
        .to_list()
    )
