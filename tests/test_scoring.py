from __future__ import annotations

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
