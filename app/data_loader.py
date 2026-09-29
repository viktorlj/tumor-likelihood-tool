"""Load and structure model artifacts produced by the webapp build script."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl


@dataclass(frozen=True)
class EventContribution:
    """Sparse event contribution values for class scores."""

    event_id: str
    event_label: str
    evidence_type: str
    metadata: dict[str, str | None]
    class_indices: tuple[int, ...]
    class_log_bfs: tuple[float, ...]
    class_fold_enrichments: tuple[float, ...]
    class_affected_counts: tuple[int, ...]
    class_group_totals: tuple[int, ...]


@dataclass(frozen=True)
class LevelArtifacts:
    """All scoring artifacts for one classification level."""

    level: str
    classes: list[str]
    prior_probabilities: list[float]
    prior_log_probabilities: list[float]
    sample_counts: list[int]
    events: dict[str, EventContribution]

    @property
    def class_to_index(self) -> dict[str, int]:
        """Map class names to their array index."""
        return {name: idx for idx, name in enumerate(self.classes)}


@dataclass(frozen=True)
class ModelArtifacts:
    """In-memory model object shared by API handlers."""

    model_version: str
    ball: "BallArtifacts"
    levels: dict[str, LevelArtifacts]
    tumor_to_detailed: dict[str, list[str]]
    evidence_tumor_path: Path | None = None
    evidence_detailed_path: Path | None = None


@dataclass(frozen=True)
class BallArtifacts:
    """Frozen BALL posterior draws and feature vocabulary used for inference."""

    classes: tuple[str, ...]
    priors: np.ndarray
    class_counts: np.ndarray
    mean: np.ndarray
    draws: np.ndarray
    feature_names: tuple[str, ...]
    feature_to_index: dict[str, int]
    casefold_feature_lookup: dict[str, str]
    pair_requirements: dict[int, tuple[str, str]]
    temperature: float
    probability_threshold: float


def _load_prior_file(path: Path) -> LevelArtifacts:
    payload = json.loads(path.read_text())
    classes: list[str] = []
    priors: list[float] = []
    prior_logs: list[float] = []
    sample_counts: list[int] = []

    for item in payload["classes"]:
        class_name = str(item["class_name"])
        prior = float(item["prior_probability"])
        sample_count = int(item["sample_count"])

        classes.append(class_name)
        priors.append(prior)
        prior_logs.append(math.log(prior))
        sample_counts.append(sample_count)

    return LevelArtifacts(
        level=payload["level"],
        classes=classes,
        prior_probabilities=priors,
        prior_log_probabilities=prior_logs,
        sample_counts=sample_counts,
        events={},
    )


def _load_event_file(df: pl.DataFrame, level_artifacts: LevelArtifacts) -> dict[str, EventContribution]:
    class_to_index = level_artifacts.class_to_index

    bucket: dict[str, dict[str, object]] = {}
    for row in df.iter_rows(named=True):
        class_name = str(row["class_name"])
        class_idx = class_to_index.get(class_name)
        if class_idx is None:
            continue

        event_id = str(row["event_id"])
        entry = bucket.get(event_id)
        if entry is None:
            entry = {
                "event_id": event_id,
                "event_label": str(row["event_label"]),
                "evidence_type": str(row["evidence_type"]),
                "metadata": {
                    "gene": row.get("gene"),
                    "protein_key": row.get("protein_key"),
                    "cna_state": row.get("cna_state"),
                    "pair_type": row.get("pair_type"),
                    "gene1": row.get("gene1"),
                    "gene2": row.get("gene2"),
                },
                "indices": [],
                "log_bfs": [],
                "fold_enrichments": [],
                "affected_counts": [],
                "group_totals": [],
            }
            bucket[event_id] = entry

        entry["indices"].append(class_idx)
        entry["log_bfs"].append(float(row["log_bf"]))
        entry["fold_enrichments"].append(float(row.get("fold_enrichment", 0.0)))
        raw_ac = row.get("affected_count")
        raw_gt = row.get("group_total")
        entry["affected_counts"].append(int(raw_ac) if raw_ac is not None else 0)
        entry["group_totals"].append(int(raw_gt) if raw_gt is not None else 0)

    events: dict[str, EventContribution] = {}
    for event_id, entry in bucket.items():
        events[event_id] = EventContribution(
            event_id=event_id,
            event_label=entry["event_label"],
            evidence_type=entry["evidence_type"],
            metadata=entry["metadata"],
            class_indices=tuple(entry["indices"]),
            class_log_bfs=tuple(entry["log_bfs"]),
            class_fold_enrichments=tuple(entry["fold_enrichments"]),
            class_affected_counts=tuple(entry["affected_counts"]),
            class_group_totals=tuple(entry["group_totals"]),
        )

    return events


def load_model_artifacts(data_dir: Path) -> ModelArtifacts:
    """Load model priors/evidence from the build output directory."""
    manifest_path = data_dir / "build_manifest.json"
    prior_detailed_path = data_dir / "priors_detailed.json"
    prior_tumor_path = data_dir / "priors_tumor.json"
    evidence_detailed_path = data_dir / "evidence_detailed.parquet"
    evidence_tumor_path = data_dir / "evidence_tumor.parquet"
    tumor_mapping_path = data_dir / "tumor_mapping.json"
    ball_model_path = data_dir / "ball_model.npz"

    required = [
        manifest_path,
        prior_detailed_path,
        prior_tumor_path,
        evidence_detailed_path,
        evidence_tumor_path,
        tumor_mapping_path,
        ball_model_path,
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Missing webapp model artifacts. Run `python webapp/scripts/build_indices.py` first. "
            f"Missing: {', '.join(missing)}"
        )

    manifest = json.loads(manifest_path.read_text())
    tumor_to_detailed: dict[str, list[str]] = json.loads(tumor_mapping_path.read_text())

    detailed_level = _load_prior_file(prior_detailed_path)
    tumor_level = _load_prior_file(prior_tumor_path)

    with np.load(ball_model_path) as payload:
        classes = tuple(str(value) for value in payload["classes"])
        priors = np.asarray(payload["priors"], dtype=np.float64)
        class_counts = np.asarray(payload["class_counts"], dtype=np.int64)
        mean = np.asarray(payload["mean"], dtype=np.float32)
        draws = np.asarray(payload["draws"], dtype=np.float32)
        feature_names = tuple(str(value) for value in payload["feature_names"])

    if classes != tuple(tumor_level.classes):
        raise ValueError("BALL class order does not match the tumor profile priors")
    expected_shape = (len(classes), len(feature_names) + 1)
    if mean.shape != expected_shape or draws.ndim != 3 or draws.shape[1:] != expected_shape:
        raise ValueError("Invalid BALL coefficient array shape")
    if not np.isfinite(draws).all() or not np.isfinite(mean).all():
        raise ValueError("BALL coefficient arrays contain non-finite values")
    if priors.shape != (len(classes),) or not np.isclose(priors.sum(), 1.0):
        raise ValueError("Invalid BALL class priors")

    feature_to_index = {name: index for index, name in enumerate(feature_names)}
    if len(feature_to_index) != len(feature_names):
        raise ValueError("Duplicate BALL feature identity")
    pair_requirements: dict[int, tuple[str, str]] = {}
    for index, name in enumerate(feature_names):
        if not name.startswith("PAIR|"):
            continue
        constituents = name.removeprefix("PAIR|").split("&")
        if len(constituents) != 2:
            raise ValueError(f"Invalid BALL pair identity: {name}")
        pair_requirements[index] = (constituents[0], constituents[1])

    calibration = manifest.get("calibration", {})
    ball = BallArtifacts(
        classes=classes,
        priors=priors,
        class_counts=class_counts,
        mean=mean,
        draws=draws,
        feature_names=feature_names,
        feature_to_index=feature_to_index,
        casefold_feature_lookup={name.casefold(): name for name in feature_names},
        pair_requirements=pair_requirements,
        temperature=float(calibration.get("temperature", 1.0)),
        probability_threshold=float(calibration.get("probability_threshold", 0.5)),
    )

    evidence_detailed_df = pl.read_parquet(evidence_detailed_path)
    evidence_tumor_df = pl.read_parquet(evidence_tumor_path)

    detailed_events = _load_event_file(evidence_detailed_df, detailed_level)
    tumor_events = _load_event_file(evidence_tumor_df, tumor_level)

    detailed_level = LevelArtifacts(
        level=detailed_level.level,
        classes=detailed_level.classes,
        prior_probabilities=detailed_level.prior_probabilities,
        prior_log_probabilities=detailed_level.prior_log_probabilities,
        sample_counts=detailed_level.sample_counts,
        events=detailed_events,
    )
    tumor_level = LevelArtifacts(
        level=tumor_level.level,
        classes=tumor_level.classes,
        prior_probabilities=tumor_level.prior_probabilities,
        prior_log_probabilities=tumor_level.prior_log_probabilities,
        sample_counts=tumor_level.sample_counts,
        events=tumor_events,
    )

    return ModelArtifacts(
        model_version=str(manifest.get("model_version", "unknown")),
        ball=ball,
        levels={
            "detailed": detailed_level,
            "tumor": tumor_level,
        },
        tumor_to_detailed=tumor_to_detailed,
        evidence_tumor_path=evidence_tumor_path,
        evidence_detailed_path=evidence_detailed_path,
    )
