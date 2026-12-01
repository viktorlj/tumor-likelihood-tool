"""Tests for tumor-type and gene profile API endpoints."""

from __future__ import annotations

from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from app.main import create_app


@pytest.fixture(scope="module")
def client() -> TestClient:
    """Create test client using real data artifacts."""
    data_dir = Path(__file__).resolve().parents[1] / "data"
    if not (data_dir / "evidence_tumor.parquet").exists():
        pytest.skip("Data artifacts not found; run build first")
    app = create_app(data_dir=data_dir)
    return TestClient(app)


class TestTumorProfileAPI:
    def test_valid_tumor_type(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_allele&limit=5")
        assert resp.status_code == 200
        data = resp.json()
        assert data["tumor_type"] == "LUNG"
        assert data["sample_count"] > 0
        assert data["evidence_type"] == "mutation_allele"
        assert len(data["items"]) <= 5
        assert data["total_significant"] > 0

    def test_items_have_required_fields(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_allele&limit=1")
        item = resp.json()["items"][0]
        assert "event_label" in item
        assert "gene" in item
        assert "fold_enrichment" in item
        assert "q_value" in item
        assert "affected_count" in item
        assert "group_total" in item
        assert "frequency_pct" in item
        assert "is_significant" in item

    def test_sort_by_frequency(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_allele&sort_by=frequency&limit=10")
        data = resp.json()
        assert data["sort_by"] == "frequency"
        freqs = [item["frequency_pct"] for item in data["items"]]
        assert freqs == sorted(freqs, reverse=True)

    def test_sort_by_qvalue(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_allele&sort_by=q_value&limit=10")
        data = resp.json()
        qvals = [item["q_value"] for item in data["items"]]
        assert qvals == sorted(qvals)

    def test_cna_evidence_type(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=cna&limit=5")
        assert resp.status_code == 200
        data = resp.json()
        assert data["evidence_type"] == "cna"
        for item in data["items"]:
            assert item["cna_state"] in ("Amplification", "DeepDeletion")

    def test_gene_mutation_evidence_type(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_gene&limit=5")
        assert resp.status_code == 200
        data = resp.json()
        assert data["evidence_type"] == "mutation_gene"

    def test_invalid_tumor_type(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/NONEXISTENT")
        assert resp.status_code == 404

    def test_invalid_evidence_type(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=invalid")
        assert resp.status_code == 422

    def test_invalid_sort_by(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?sort_by=invalid")
        assert resp.status_code == 422

    def test_subthreshold_toggle(self, client: TestClient) -> None:
        resp_sig = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_gene&limit=500")
        resp_all = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_gene&limit=500&include_subthreshold=true")
        # Including sub-threshold should return at least as many results
        assert len(resp_all.json()["items"]) >= len(resp_sig.json()["items"])

    def test_significance_filter(self, client: TestClient) -> None:
        resp = client.get("/api/v1/tumor-profile/LUNG?evidence_type=mutation_allele&limit=50")
        for item in resp.json()["items"]:
            assert item["is_significant"] is True
            assert item["q_value"] < 0.05
            assert item["fold_enrichment"] > 1.0

    def test_detailed_drilldown_reports_skin_frequencies_without_predictions(
        self, client: TestClient
    ) -> None:
        response = client.post(
            "/api/v1/detailed-profile/SKIN_AND_MELANOMA",
            json={
                "alterations": [
                    {"kind": "mutation", "gene": "BRAF", "protein": "p.V600E"},
                    {"kind": "cna", "gene": "CDKN2A", "cna_state": "DeepDeletion"},
                ]
            },
        )
        assert response.status_code == 200
        body = response.json()
        assert len(body["profiles"]) == 4
        cutaneous = next(
            profile
            for profile in body["profiles"]
            if profile["tumor_type"] == "Cutaneous Melanoma"
        )
        evidence = {item["event_id"]: item for item in cutaneous["evidence"]}
        assert evidence["MUT_ALLELE|BRAF|p.V600E"]["affected_count"] == 241
        assert evidence["MUT_ALLELE|BRAF|p.V600E"]["group_total"] == 1025
        assert evidence["MUT_ALLELE|BRAF|p.V600E"]["fold_enrichment"] > 1
        assert "posterior" not in cutaneous


class TestGeneProfileAPI:
    def test_valid_gene(self, client: TestClient) -> None:
        resp = client.get("/api/v1/gene-profile/BRAF?evidence_type=mutation_gene&limit=5")
        assert resp.status_code == 200
        data = resp.json()
        assert data["gene"] == "BRAF"
        assert data["evidence_type"] == "mutation_gene"
        assert len(data["items"]) <= 5
        assert data["total_significant"] > 0

    def test_items_have_required_fields(self, client: TestClient) -> None:
        resp = client.get("/api/v1/gene-profile/BRAF?evidence_type=mutation_gene&limit=1")
        item = resp.json()["items"][0]
        assert "class_name" in item
        assert "sample_count" in item
        assert "fold_enrichment" in item
        assert "q_value" in item
        assert "affected_count" in item
        assert "group_total" in item
        assert "frequency_pct" in item
        assert "is_significant" in item

    def test_case_insensitive_gene(self, client: TestClient) -> None:
        resp = client.get("/api/v1/gene-profile/braf?evidence_type=mutation_gene")
        assert resp.status_code == 200
        assert resp.json()["gene"] == "BRAF"

    def test_allele_evidence_type(self, client: TestClient) -> None:
        resp = client.get("/api/v1/gene-profile/BRAF?evidence_type=mutation_allele&limit=5")
        assert resp.status_code == 200
        data = resp.json()
        assert data["evidence_type"] == "mutation_allele"

    def test_cna_evidence_type(self, client: TestClient) -> None:
        resp = client.get("/api/v1/gene-profile/CDKN2A?evidence_type=cna&limit=5")
        assert resp.status_code == 200
        data = resp.json()
        assert data["evidence_type"] == "cna"

    def test_nonexistent_gene(self, client: TestClient) -> None:
        resp = client.get("/api/v1/gene-profile/ZZZZNOTREAL")
        assert resp.status_code == 404

    def test_sort_by_fold_enrichment(self, client: TestClient) -> None:
        resp = client.get("/api/v1/gene-profile/TP53?evidence_type=mutation_gene&sort_by=fold_enrichment&limit=50")
        data = resp.json()
        fes = [item["fold_enrichment"] for item in data["items"]]
        assert fes == sorted(fes, reverse=True)

    def test_braf_thyroid_melanoma(self, client: TestClient) -> None:
        """BRAF should be highly enriched in thyroid and melanoma."""
        resp = client.get("/api/v1/gene-profile/BRAF?evidence_type=mutation_gene&sort_by=fold_enrichment")
        data = resp.json()
        top_types = [item["class_name"] for item in data["items"][:3]]
        assert "THYROID" in top_types
        assert "SKIN_AND_MELANOMA" in top_types


class TestPageRoutes:
    def test_tumor_profile_page(self, client: TestClient) -> None:
        resp = client.get("/tumor-profile")
        assert resp.status_code == 200
        assert "Tumor-Type Profile" in resp.text
        assert "Detailed Tumor Type" in resp.text
        assert '"name": "BLADDER"' in resp.text
        assert "Bladder Urothelial Carcinoma" in resp.text
        assert "mp-nav" in resp.text

    def test_gene_profile_page(self, client: TestClient) -> None:
        resp = client.get("/gene-profile")
        assert resp.status_code == 200
        assert "Gene Profile" in resp.text
        assert "Broad Tumor Type (23)" in resp.text
        assert "Detailed Tumor Type" in resp.text
        assert "Within-Parent Subtype" not in resp.text
        assert "mp-nav" in resp.text

    def test_index_has_navbar(self, client: TestClient) -> None:
        resp = client.get("/")
        assert resp.status_code == 200
        assert "mp-nav" in resp.text
        assert "BETO — Bayesian Estimation of Tissue-of-Origin" in resp.text
        assert "/static/beto_icon.svg" in resp.text
        assert "/static/beto_logo.svg" in resp.text
        assert "GENIE Tumor Likelihood" not in resp.text
        assert "BALL" not in resp.text

    def test_beto_logo_asset_is_served(self, client: TestClient) -> None:
        for asset in ("/static/beto_logo.svg", "/static/beto_icon.svg"):
            resp = client.get(asset)
            assert resp.status_code == 200
            assert resp.headers["content-type"].startswith("image/svg+xml")

    def test_tutorial_has_navbar(self, client: TestClient) -> None:
        resp = client.get("/tutorial")
        assert resp.status_code == 200
        assert "mp-nav" in resp.text
        assert "/static/beto_icon.svg" in resp.text
        assert "GENIE Tumor Likelihood" not in resp.text
        assert "BETO-20260921" in resp.text
        assert "BALL" not in resp.text
        assert "3,558 selected input features" in resp.text
        assert "Confidence Tier" in resp.text
        assert "held-out internal test set" in resp.text
        assert "FDR-significant" in resp.text
        assert "not clinical probabilities" in resp.text
        assert "View the full 278-gene mutation/CNA core" in resp.text
        assert resp.text.count('class="core-gene"') == 278
        assert ">ABL1</li>" in resp.text
        assert ">ZRSR2</li>" in resp.text
        assert "/static/app.css?v=5" in resp.text
        assert "var(--accent)" not in resp.text
