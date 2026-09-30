from __future__ import annotations

import numpy as np

from app.schemas import CnaInput, MutationInput, StructuralVariantInput
from app.scoring import TumorLikelihoodModel


def test_allele_event_prefers_allele_level(synthetic_data_dir) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    response = model.predict(
        alterations=[MutationInput(gene="BRAF", protein="p.V600E")],
        top_k=2,
        include_evidence=True,
    )

    tumor_top = response["results"]["tumor"]["rankings"][0]
    assert tumor_top["class_name"] == "T1"
    assert tumor_top["posterior"] > 0.75
    assert response["results"]["detailed"]["rankings"] == []
    assert any("Detailed Tumor Type drill-down" in note for note in response["notes"])
    assert all("subtype pages" not in note for note in response["notes"])


def test_gene_fallback_when_allele_missing(synthetic_data_dir) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    response = model.predict(
        alterations=[MutationInput(gene="BRAF", protein="p.K601E")],
        top_k=2,
        include_evidence=True,
    )

    assert any("used gene-level evidence" in note for note in response["notes"])
    tumor_top = response["results"]["tumor"]["rankings"][0]
    assert tumor_top["class_name"] == "T2"


def test_pair_evidence_uses_frozen_ball_pair_identity(synthetic_data_dir) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    response = model.predict(
        alterations=[
            MutationInput(gene="BRAF", protein="p.K601E"),
            CnaInput(gene="CDKN2A", cna_state="DeepDeletion"),
        ],
        top_k=2,
        include_evidence=True,
    )

    tumor_terms = response["results"]["tumor"]["rankings"][0]["evidence_terms"]
    assert any(term["evidence_type"] == "pair" for term in tumor_terms)


def test_positive_sv_anchor_is_supported(synthetic_data_dir) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    response = model.predict(
        alterations=[StructuralVariantInput(gene="ALK")],
        top_k=2,
        include_evidence=True,
    )

    assert response["results"]["tumor"]["rankings"][0]["class_name"] == "T1"
    assert response["input_normalized"][0]["kind"] == "sv"


def test_frozen_ball_layout_has_features_before_intercept(synthetic_data_dir) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    response = model.predict(
        alterations=[MutationInput(gene="BRAF", protein="p.V600E")],
        top_k=2,
        include_evidence=True,
    )

    ball = model.artifacts.ball
    gene_index = ball.feature_to_index["MUT_GENE|BRAF"]
    allele_index = ball.feature_to_index["MUT_ALLELE|BRAF|p.V600E"]
    expected_logits = (
        ball.draws[:, :, -1]
        + ball.draws[:, :, gene_index]
        + ball.draws[:, :, allele_index]
    )
    expected = np.exp(expected_logits - expected_logits.max(axis=1, keepdims=True))
    expected = (expected / expected.sum(axis=1, keepdims=True)).mean(axis=0)

    observed = np.asarray([
        item["posterior"]
        for item in sorted(
            response["results"]["tumor"]["rankings"],
            key=lambda item: ball.classes.index(item["class_name"]),
        )
    ])
    np.testing.assert_allclose(observed, expected)
