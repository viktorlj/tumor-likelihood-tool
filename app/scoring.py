"""Runtime inference for the frozen BETO tumor classifier."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

from .data_loader import EventContribution, ModelArtifacts, load_model_artifacts
from .parser import (
    NormalizedAlteration,
    normalize_cna_input,
    normalize_mutation_input,
    normalize_sv_input,
)
from .schemas import CnaInput, MutationInput, StructuralVariantInput

CNA_STATE_TOKEN = {"Amplification": "AMP", "DeepDeletion": "DEL"}

# Accuracy within frozen top-probability bands in the 7,853-patient held-out
# internal test set. These are descriptive research metrics, not clinical PPV.
CONFIDENCE_TIERS = [
    (0.90, 1.01, "Very High", 0.9821693907875185,
     "Held-out internal-test accuracy was 98.2% in this probability band."),
    (0.60, 0.90, "High", 0.8447837150127226,
     "Held-out internal-test accuracy was 84.5% in this probability band."),
    (0.30, 0.60, "Moderate", 0.5066607460035524,
     "Held-out internal-test accuracy was 50.7% in this probability band."),
    (0.00, 0.30, "Low", 0.2300556586270872,
     "Held-out internal-test accuracy was 23.0% in this probability band."),
]


@dataclass(frozen=True)
class SelectedFeature:
    """One positive BETO feature activated by the submitted profile."""

    index: int
    feature_id: str
    event_label: str
    evidence_type: str


def _softmax_rows(values: np.ndarray) -> np.ndarray:
    shifted = values - values.max(axis=1, keepdims=True)
    exponentials = np.exp(shifted)
    return exponentials / exponentials.sum(axis=1, keepdims=True)


def _normalize_inputs(
    alterations: Iterable[MutationInput | CnaInput | StructuralVariantInput],
) -> list[NormalizedAlteration]:
    normalized: list[NormalizedAlteration] = []
    for alteration in alterations:
        if isinstance(alteration, MutationInput):
            normalized.append(normalize_mutation_input(alteration))
        elif isinstance(alteration, CnaInput):
            normalized.append(normalize_cna_input(alteration))
        elif isinstance(alteration, StructuralVariantInput):
            normalized.append(normalize_sv_input(alteration))
        else:
            raise ValueError(f"Unsupported alteration type: {type(alteration).__name__}")
    return normalized


def _feature_label(feature_id: str) -> tuple[str, str]:
    """Return a reader-facing label and evidence type for a BETO feature."""
    if feature_id.startswith("MUT_GENE|"):
        return f"{feature_id.split('|')[1]} mutation", "mutation_gene"
    if feature_id.startswith("MUT_ALLELE|"):
        _, gene, protein = feature_id.split("|", 2)
        return f"{gene} {protein}", "mutation_allele"
    if feature_id.startswith("CNA|"):
        _, gene, token = feature_id.split("|", 2)
        state = "Amplification" if token == "AMP" else "DeepDeletion"
        return f"{gene} {state}", "cna"
    if feature_id.startswith("SV|"):
        return f"{feature_id.split('|')[1]} structural variant", "structural_variant"
    if feature_id.startswith("PAIR|"):
        left, right = feature_id.removeprefix("PAIR|").split("&", 1)
        left_label, _ = _feature_label(left)
        right_label, _ = _feature_label(right)
        return f"{left_label} + {right_label}", "pair"
    return feature_id, "model_feature"


def _metadata(feature_id: str) -> dict[str, str | None]:
    empty = {"protein_key": None, "cna_state": None, "pair_type": None,
             "gene1": None, "gene2": None}
    if feature_id.startswith("MUT_GENE|"):
        return {"gene": feature_id.split("|")[1], **empty}
    if feature_id.startswith("MUT_ALLELE|"):
        _, gene, protein = feature_id.split("|", 2)
        return {"gene": gene, **empty, "protein_key": protein.removeprefix("p.")}
    if feature_id.startswith("CNA|"):
        _, gene, token = feature_id.split("|", 2)
        return {"gene": gene, **empty,
                "cna_state": "Amplification" if token == "AMP" else "DeepDeletion"}
    if feature_id.startswith("SV|"):
        return {"gene": feature_id.split("|")[1], **empty}
    if feature_id.startswith("PAIR|"):
        left, right = feature_id.removeprefix("PAIR|").split("&", 1)
        left_gene = left.split("|")[1] if "|" in left else left
        right_gene = right.split("|")[1] if "|" in right else right
        return {"gene": None, **empty, "pair_type": "BETO interaction",
                "gene1": left_gene, "gene2": right_gene}
    return {"gene": None, **empty}


def _profile_values(
    event: EventContribution | None,
    class_index: int,
) -> tuple[float | None, int | None, int | None]:
    if event is None:
        return None, None, None
    try:
        position = event.class_indices.index(class_index)
    except ValueError:
        return None, None, None
    return (
        event.class_fold_enrichments[position],
        event.class_affected_counts[position],
        event.class_group_totals[position],
    )


class TumorLikelihoodModel:
    """Frozen normal-prior BETO posterior-predictive tumor classifier."""

    def __init__(self, artifacts: ModelArtifacts) -> None:
        self.artifacts = artifacts

    @classmethod
    def from_data_dir(cls, data_dir: Path) -> "TumorLikelihoodModel":
        return cls(load_model_artifacts(data_dir))

    def model_version(self) -> str:
        return self.artifacts.model_version

    def metadata(self) -> dict[str, object]:
        beto = self.artifacts.beto
        priors_meta: dict[str, dict[str, int]] = {}
        for level_name, level in self.artifacts.levels.items():
            priors_meta[level_name] = {
                "n_classes": len(level.classes),
                "n_samples": sum(level.sample_counts),
                "n_events": len(level.events),
            }
        return {
            "model_version": self.artifacts.model_version,
            "priors": priors_meta,
            "settings": {
                "posterior_draws": int(beto.draws.shape[0]),
                "model_features": len(beto.feature_names),
                "model_pairs": len(beto.pair_requirements),
                "sv_anchor_singles": sum(name.startswith("SV|") for name in beto.feature_names),
                "temperature": beto.temperature,
                "probability_threshold": beto.probability_threshold,
                "positive_evidence_only": True,
                "subtype_prediction_enabled": False,
            },
            "supported_cna_states": ["Amplification", "DeepDeletion"],
            "supported_sv_anchors": [
                name.split("|", 1)[1]
                for name in beto.feature_names if name.startswith("SV|")
            ],
        }

    def _canonical_feature(self, proposed: str) -> str | None:
        return self.artifacts.beto.casefold_feature_lookup.get(proposed.casefold())

    def _select_features(
        self, normalized: list[NormalizedAlteration]
    ) -> tuple[list[SelectedFeature], list[str]]:
        beto = self.artifacts.beto
        active_ids: set[str] = set()
        notes: list[str] = []

        for item in normalized:
            if item.kind == "mutation":
                gene_feature = self._canonical_feature(f"MUT_GENE|{item.gene}")
                if gene_feature:
                    active_ids.add(gene_feature)
                if item.protein:
                    allele_feature = self._canonical_feature(
                        f"MUT_ALLELE|{item.gene}|{item.protein}"
                    )
                    if allele_feature:
                        active_ids.add(allele_feature)
                    elif gene_feature:
                        notes.append(
                            f"No selected BETO allele feature for {item.gene} {item.protein}; "
                            "used gene-level evidence and retained the gene mutation feature."
                        )
                if not gene_feature:
                    notes.append(f"{item.gene} is not a selected BETO mutation feature.")
            elif item.kind == "cna":
                token = CNA_STATE_TOKEN[item.cna_state or ""]
                feature = self._canonical_feature(f"CNA|{item.gene}|{token}")
                if feature:
                    active_ids.add(feature)
                else:
                    notes.append(
                        f"{item.gene} {item.cna_state} is not a selected BETO feature."
                    )
            elif item.kind == "sv":
                feature = self._canonical_feature(f"SV|{item.gene}")
                if feature:
                    active_ids.add(feature)
                else:
                    notes.append(
                        f"{item.gene} is not one of BETO's 12 positive-only structural-variant anchors."
                    )

        active_indices = {beto.feature_to_index[feature_id] for feature_id in active_ids}
        for index, (left, right) in beto.pair_requirements.items():
            if left in active_ids and right in active_ids:
                active_indices.add(index)

        selected = []
        for index in sorted(active_indices):
            feature_id = beto.feature_names[index]
            label, evidence_type = _feature_label(feature_id)
            selected.append(SelectedFeature(index, feature_id, label, evidence_type))
        return selected, notes

    def _probabilities(self, selected: list[SelectedFeature]) -> np.ndarray:
        beto = self.artifacts.beto
        if not selected:
            return beto.priors.copy()
        # BETO was fitted with ``add_intercept()``, which appends the intercept
        # after every molecular feature.  Keep this ordering aligned with the
        # frozen training artifact: [feature_0, ..., feature_n, intercept].
        columns = np.asarray([feature.index for feature in selected], dtype=np.int64)
        logits = beto.draws[:, :, -1] + beto.draws[:, :, columns].sum(axis=2)
        raw = _softmax_rows(logits).mean(axis=0, dtype=np.float64)
        if beto.temperature != 1.0:
            calibrated_logits = np.log(np.clip(raw, 1e-300, 1.0)) / beto.temperature
            raw = _softmax_rows(calibrated_logits[None, :])[0]
        return raw

    def _evidence_terms(
        self,
        selected: list[SelectedFeature],
        class_index: int,
    ) -> list[dict[str, object]]:
        tumor_events = self.artifacts.levels["tumor"].events
        mean = self.artifacts.beto.mean
        terms: list[dict[str, object]] = []
        for feature in selected:
            coefficient = float(mean[class_index, feature.index])
            fold_enrichment, affected_count, group_total = _profile_values(
                tumor_events.get(feature.feature_id), class_index
            )
            terms.append({
                "event_id": feature.feature_id,
                "event_label": feature.event_label,
                "evidence_type": feature.evidence_type,
                "weight": 1.0,
                "raw_log_bf": coefficient,
                "weighted_log_bf": coefficient,
                "fold_enrichment": fold_enrichment,
                "affected_count": affected_count,
                "group_total": group_total,
                "metadata": _metadata(feature.feature_id),
            })
        terms.sort(key=lambda term: abs(float(term["weighted_log_bf"])), reverse=True)
        return terms

    def predict(
        self,
        alterations: list[MutationInput | CnaInput | StructuralVariantInput],
        top_k: int,
        include_evidence: bool,
    ) -> dict[str, object]:
        normalized = _normalize_inputs(alterations)
        selected, notes = self._select_features(normalized)
        probabilities = self._probabilities(selected)
        beto = self.artifacts.beto

        order = np.argsort(-probabilities, kind="stable")[:top_k]
        rankings = []
        for class_index in order:
            probability = float(probabilities[class_index])
            rankings.append({
                "class_name": beto.classes[class_index],
                "posterior": probability,
                "log_score": math.log(max(probability, 1e-300)),
                "prior_probability": float(beto.priors[class_index]),
                "prior_log_probability": math.log(float(beto.priors[class_index])),
                "evidence_terms": (
                    self._evidence_terms(selected, int(class_index)) if include_evidence else []
                ),
            })

        single_count = sum(not item.feature_id.startswith("PAIR|") for item in selected)
        pair_count = len(selected) - single_count
        if selected:
            notes.append(
                f"BETO used {single_count} selected single alteration"
                f"{'s' if single_count != 1 else ''} and {pair_count} selected pair"
                f"{'s' if pair_count != 1 else ''}."
            )
        else:
            notes.append(
                "No submitted alteration matched a selected BETO feature; rankings use "
                "the frozen development class priors and should be treated as abstained."
            )
        notes.append("Omitted measurements were not encoded as observed negative evidence.")
        notes.append(
            "BETO predicts 23 broad tumor classes; the Detailed Tumor Type drill-down "
            "provides descriptive within-parent frequencies and does not produce detailed "
            "tumor-type probabilities."
        )

        top_probability = float(probabilities[order[0]])
        confidence = {
            "tier": "Low",
            "top_posterior": top_probability,
            "historical_ppv": 0.12144702842377261 if not selected else CONFIDENCE_TIERS[-1][3],
            "description": (
                "No selected BETO evidence was present; the held-out internal-test no-evidence "
                "accuracy was 12.1%."
                if not selected else CONFIDENCE_TIERS[-1][4]
            ),
        }
        if selected:
            for lower, upper, tier, accuracy, description in CONFIDENCE_TIERS:
                if lower <= top_probability < upper:
                    confidence = {
                        "tier": tier,
                        "top_posterior": top_probability,
                        "historical_ppv": accuracy,
                        "description": description,
                    }
                    break

        return {
            "input_normalized": [item.to_dict() for item in normalized],
            "results": {
                "detailed": {"level": "detailed", "top_k": 0, "rankings": []},
                "tumor": {"level": "tumor", "top_k": top_k, "rankings": rankings},
            },
            "confidence": confidence,
            "tumor_to_detailed": self.artifacts.tumor_to_detailed,
            "notes": notes,
        }
