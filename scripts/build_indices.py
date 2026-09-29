#!/usr/bin/env python3
"""Export the validated BALL model and shared-core profile tables for the web app."""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import polars as pl

MODEL_RUN = "shared_core_sv_current_pairs_retro_heldout_20260921_b"
PROFILE_RUN = "shared_core_web_profiles_20260910_a"
EXPECTED_MODEL_SHA256 = "98f114e7c6bc2be84660a827c66efc2616f21e63a346e8c27eb7be445af729bb"
EXPECTED_PROFILE_MANIFEST_SHA256 = "5cc528044ee1736ee677e52b7eb1d7ff96bccbf3868e6ad378ecbf4e9fa15a92"


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _profile_frame(path: Path) -> pl.DataFrame:
    frame = pl.read_csv(path, infer_schema_length=10000, null_values=[""])
    if frame.schema.get("display_eligible") != pl.Boolean:
        frame = frame.with_columns(
            pl.col("display_eligible")
            .cast(pl.String)
            .str.to_lowercase()
            .eq("true")
            .alias("display_eligible")
        )
    return frame


def build(output_dir: Path, analysis_root: Path) -> dict[str, object]:
    model_source = analysis_root / "data/derived" / MODEL_RUN / "final_model.npz"
    model_report = analysis_root / "reports/generated" / MODEL_RUN
    profile_source = analysis_root / "reports/generated" / PROFILE_RUN
    profile_validation = profile_source.parent / f"{PROFILE_RUN}_validation.json"

    required = [
        model_source,
        model_report / "deployment_calibration.json",
        model_report / "heldout_summary.json",
        model_report / "fit_diagnostics.json",
        profile_source / "manifest.json",
        profile_validation,
        profile_source / "evidence_tumor_compat.csv",
        profile_source / "evidence_subtype_compat.csv",
        profile_source / "event_catalog.json",
        profile_source / "priors_tumor.json",
        profile_source / "subtype_proportions.json",
        profile_source / "tumor_mapping.json",
    ]
    missing = [str(path) for path in required if not path.exists()]
    require(not missing, f"Missing source artifacts: {', '.join(missing)}")
    require(file_sha256(model_source) == EXPECTED_MODEL_SHA256, "Final BALL model hash changed")
    require(
        file_sha256(profile_source / "manifest.json") == EXPECTED_PROFILE_MANIFEST_SHA256,
        "Shared-core web profile manifest hash changed",
    )
    require(json.loads(profile_validation.read_text())["status"] == "passed",
            "Shared-core web profile validation did not pass")

    output_dir.mkdir(parents=True, exist_ok=True)
    public_model = output_dir / "ball_model.npz"
    with np.load(model_source) as source:
        classes = np.asarray(source["classes"])
        priors = np.asarray(source["priors"], dtype=np.float64)
        class_counts = np.asarray(source["class_counts"], dtype=np.int64)
        feature_names = np.asarray(source["feature_names"])
        mean64 = np.asarray(source["mean"], dtype=np.float64)
        draws64 = np.asarray(source["draws"], dtype=np.float64)
        mean32 = mean64.astype(np.float32)
        draws32 = draws64.astype(np.float32)
        max_abs_error = max(
            float(np.max(np.abs(mean64 - mean32))),
            float(np.max(np.abs(draws64 - draws32))),
        )
        np.savez_compressed(
            public_model,
            mean=mean32,
            draws=draws32,
            priors=priors,
            class_counts=class_counts,
            feature_names=feature_names,
            classes=classes,
        )

    broad = _profile_frame(profile_source / "evidence_tumor_compat.csv")
    subtype = _profile_frame(profile_source / "evidence_subtype_compat.csv")
    broad.write_parquet(output_dir / "evidence_tumor.parquet", compression="zstd")
    subtype.write_parquet(output_dir / "evidence_detailed.parquet", compression="zstd")

    profile_priors = json.loads((profile_source / "priors_tumor.json").read_text())
    profile_counts = {row["class_name"]: int(row["sample_count"])
                      for row in profile_priors["classes"]}
    require(tuple(profile_counts) == tuple(str(value) for value in classes),
            "Profile and BALL class order differ")
    require(np.array_equal(class_counts, [profile_counts[str(value)] for value in classes]),
            "Profile and BALL class counts differ")
    tumor_priors = {
        "level": "tumor",
        "class_column": "tumor_type",
        "total_samples": int(class_counts.sum()),
        "prior_definition": "Jeffreys-smoothed development class frequencies frozen with BALL",
        "classes": [
            {
                "class_name": str(name),
                "sample_count": int(count),
                "prior_probability": float(prior),
            }
            for name, count, prior in zip(classes, class_counts, priors)
        ],
    }
    write_json(output_dir / "priors_tumor.json", tumor_priors)

    subtype_source = json.loads((profile_source / "subtype_proportions.json").read_text())
    eligible_subtypes = [row for row in subtype_source["classes"] if row["target_eligible"]]
    detailed_priors = {
        "level": "detailed",
        "class_column": "cancer_type_detailed",
        "total_samples": sum(int(row["sample_count"]) for row in eligible_subtypes),
        "descriptive_only": True,
        "classes": [
            {
                "class_name": row["class_name"],
                "sample_count": int(row["sample_count"]),
                "prior_probability": float(row["within_parent_proportion"]),
                "parent_tissue": row["parent_tissue"],
            }
            for row in eligible_subtypes
        ],
    }
    write_json(output_dir / "priors_detailed.json", detailed_priors)

    tumor_mapping = json.loads((profile_source / "tumor_mapping.json").read_text())
    write_json(output_dir / "tumor_mapping.json", tumor_mapping)

    feature_ids = [str(value) for value in feature_names]
    profile_catalog = json.loads((profile_source / "event_catalog.json").read_text())
    mutation_genes = sorted({
        feature.split("|")[1] for feature in profile_catalog
        if feature.startswith("MUT_GENE|")
    })
    cna_genes = sorted({
        feature.split("|")[1] for feature in profile_catalog
        if feature.startswith("CNA|")
    })
    require(len(mutation_genes) == len(cna_genes) == 278,
            "Profile source does not contain the fixed 278-gene shared core")
    sv_anchors = [feature.split("|")[1] for feature in feature_ids if feature.startswith("SV|")]
    event_catalog = {
        "model": "BALL",
        "shared_gene_set_size": len(set(mutation_genes) | set(cna_genes)),
        "mutation_genes": mutation_genes,
        "cna_genes": cna_genes,
        "sv_anchors": sv_anchors,
        "supported_cna_states": ["Amplification", "DeepDeletion"],
        "model_feature_counts": {
            "total": len(feature_ids),
            "pairs": sum(feature.startswith("PAIR|") for feature in feature_ids),
            "sv_anchor_singles": len(sv_anchors),
        },
        "profile_rows": {"tumor": broad.height, "within_parent_subtype": subtype.height},
    }
    write_json(output_dir / "event_catalog.json", event_catalog)

    calibration = json.loads((model_report / "deployment_calibration.json").read_text())
    calibration = next(iter(calibration.values()))
    heldout = json.loads((model_report / "heldout_summary.json").read_text())
    diagnostics = json.loads((model_report / "fit_diagnostics.json").read_text())
    manifest = {
        "model_version": "BALL-20260921",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "reader_facing_model_name": "BALL",
        "model_source_run": MODEL_RUN,
        "profile_source_run": PROFILE_RUN,
        "source_hashes": {
            "final_model_npz": EXPECTED_MODEL_SHA256,
            "profile_manifest_json": EXPECTED_PROFILE_MANIFEST_SHA256,
        },
        "public_artifact": {
            "ball_model_sha256": file_sha256(public_model),
            "storage_dtype": "float32",
            "source_dtype": "float64",
            "maximum_absolute_coefficient_rounding_error": max_abs_error,
        },
        "model": {
            "classes": len(classes),
            "training_patients": int(class_counts.sum()),
            "features": len(feature_ids),
            "pairs": sum(feature.startswith("PAIR|") for feature in feature_ids),
            "sv_anchor_singles": len(sv_anchors),
            "posterior_draws": int(draws32.shape[0]),
            "inference": diagnostics["posterior_approximation"],
        },
        "calibration": {
            "temperature": float(calibration["temperature"]),
            "probability_threshold": float(calibration["probability_threshold"]),
        },
        "heldout_internal_test": heldout["metrics"],
        "profiles": {
            "shared_gene_set": 278,
            "development_patients": 70675,
            "tumor_rows": broad.height,
            "subtype_rows": subtype.height,
            "subtype_classifier_enabled": False,
        },
        "research_use_only": True,
    }
    write_json(output_dir / "build_manifest.json", manifest)
    return manifest


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--analysis-root", type=Path,
                        default=Path("/Volumes/Vault/Projects/allele_enrichment/codex_0.2"))
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    result = build(args.output_dir.resolve(), args.analysis_root.resolve())
    print(json.dumps(result, indent=2))
