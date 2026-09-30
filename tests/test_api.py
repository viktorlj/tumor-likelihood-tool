from __future__ import annotations

from fastapi.testclient import TestClient

from app.main import create_app
from app.scoring import TumorLikelihoodModel


def test_meta_and_prediction_endpoints(synthetic_data_dir) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    app = create_app(data_dir=synthetic_data_dir, model=model)
    client = TestClient(app)

    meta = client.get("/api/v1/meta")
    assert meta.status_code == 200
    assert meta.json()["model_version"] == "test-model"

    payload = {
        "alterations": [
            {"kind": "mutation", "gene": "BRAF", "protein": "p.K601E"},
            {"kind": "cna", "gene": "CDKN2A", "cna_state": "DeepDeletion"},
        ],
        "options": {"return_top_k": 2, "include_evidence": True},
    }
    response = client.post("/api/v1/predict", json=payload)
    assert response.status_code == 200

    body = response.json()
    assert "detailed" in body["results"]
    assert "tumor" in body["results"]
    assert body["results"]["tumor"]["rankings"][0]["class_name"] == "T2"


def test_detailed_profile_is_descriptive_and_uses_submitted_singles(
    synthetic_data_dir,
) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    app = create_app(data_dir=synthetic_data_dir, model=model)
    client = TestClient(app)
    payload = {
        "alterations": [
            {"kind": "mutation", "gene": "BRAF", "protein": "p.K601E"},
            {"kind": "cna", "gene": "CDKN2A", "cna_state": "DeepDeletion"},
            {"kind": "sv", "gene": "ALK"},
        ]
    }

    response = client.post("/api/v1/detailed-profile/T2", json=payload)
    assert response.status_code == 200
    body = response.json()
    assert body["broad_tumor_type"] == "T2"
    assert [profile["tumor_type"] for profile in body["profiles"]] == ["B"]
    assert {item["event_id"] for item in body["profiles"][0]["evidence"]} == {
        "MUT_GENE|BRAF",
        "CNA|CDKN2A|DEL",
    }
    assert all("posterior" not in profile for profile in body["profiles"])
    assert any("does not produce detailed" in note for note in body["notes"])
    assert any("structural-variant frequencies are unavailable" in note for note in body["notes"])
    assert any("BRAF p.K601E" in note for note in body["notes"])


def test_detailed_profile_rejects_unknown_broad_type(synthetic_data_dir) -> None:
    model = TumorLikelihoodModel.from_data_dir(synthetic_data_dir)
    app = create_app(data_dir=synthetic_data_dir, model=model)
    client = TestClient(app)
    response = client.post(
        "/api/v1/detailed-profile/UNKNOWN",
        json={"alterations": [{"kind": "mutation", "gene": "BRAF"}]},
    )
    assert response.status_code == 404
