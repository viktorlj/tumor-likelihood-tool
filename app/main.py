"""FastAPI application for tumor likelihood predictions."""

from __future__ import annotations

import asyncio
import ctypes
import gc
import json
import sys
import time
from contextlib import asynccontextmanager
from pathlib import Path

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.responses import HTMLResponse
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates

from .profile_queries import (
    VALID_EVIDENCE_TYPES,
    VALID_SORT_OPTIONS,
    get_gene_list,
    query_detailed_event_profiles,
    query_gene_profile,
    query_tumor_profile,
)
from .schemas import (
    ConfidenceAssessment,
    CnaInput,
    DetailedEvidenceItem,
    DetailedProfileRequest,
    DetailedProfileResponse,
    DetailedTumorTypeProfile,
    GeneProfileItem,
    GeneProfileResponse,
    MetaResponse,
    PredictRequest,
    PredictResponse,
    PredictionLevelResult,
    ProfileItem,
    MutationInput,
    StructuralVariantInput,
    TumorProfileResponse,
)
from .parser import normalize_cna_input, normalize_mutation_input, normalize_sv_input
from .scoring import CNA_STATE_TOKEN, CONFIDENCE_TIERS, TumorLikelihoodModel


def create_app(
    data_dir: Path | None = None,
    model: TumorLikelihoodModel | None = None,
) -> FastAPI:
    """Application factory used by uvicorn and tests."""
    root_dir = Path(__file__).resolve().parents[1]
    resolved_data_dir = data_dir or (root_dir / "data")

    MODEL_IDLE_TIMEOUT = 30 * 60  # seconds
    IDLE_CHECK_INTERVAL = 5 * 60  # check every 5 minutes

    @asynccontextmanager
    async def lifespan(_app: FastAPI):
        """Start background idle-eviction task; cancel on shutdown."""
        async def _evict_idle_model() -> None:
            while True:
                await asyncio.sleep(IDLE_CHECK_INTERVAL)
                if (
                    _app.state.model is not None
                    and _app.state.last_model_access
                    and time.monotonic() - _app.state.last_model_access > MODEL_IDLE_TIMEOUT
                ):
                    _app.state.model = None
                    gc.collect()
                    # Force glibc to release free memory back to the OS
                    if sys.platform == "linux":
                        try:
                            ctypes.CDLL("libc.so.6").malloc_trim(0)
                        except OSError:
                            pass

        task = asyncio.create_task(_evict_idle_model())
        yield
        task.cancel()

    app = FastAPI(
        title="BETO — Bayesian Estimation of Tissue-of-Origin",
        version="0.1.0",
        summary="BETO tumor-type likelihood ranking from positive molecular evidence.",
        lifespan=lifespan,
    )

    app.mount("/static", StaticFiles(directory=root_dir / "static"), name="static")
    templates = Jinja2Templates(directory=str(root_dir / "templates"))

    app.state.model = model
    app.state.data_dir = resolved_data_dir
    app.state.last_model_access = 0.0

    def get_model() -> TumorLikelihoodModel:
        if app.state.model is None:
            try:
                app.state.model = TumorLikelihoodModel.from_data_dir(app.state.data_dir)
            except FileNotFoundError as exc:
                raise HTTPException(status_code=503, detail=str(exc)) from exc
        app.state.last_model_access = time.monotonic()
        return app.state.model

    def tutorial_context() -> dict[str, object]:
        """Read current release metadata without loading the full BETO model."""
        manifest_path = app.state.data_dir / "build_manifest.json"
        catalog_path = app.state.data_dir / "event_catalog.json"
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (FileNotFoundError, json.JSONDecodeError, OSError):
            manifest = {}
        try:
            catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        except (FileNotFoundError, json.JSONDecodeError, OSError):
            catalog = {}

        model_info = manifest.get("model", {})
        profile_info = manifest.get("profiles", {})
        heldout_info = manifest.get("heldout_internal_test", {})
        calibration = manifest.get("calibration", {})
        mutation_genes = catalog.get("mutation_genes", [])
        cna_genes = catalog.get("cna_genes", [])
        core_genes = (
            sorted(set(map(str, mutation_genes)) & set(map(str, cna_genes)))
            if isinstance(mutation_genes, list) and isinstance(cna_genes, list)
            else []
        )

        def format_count(value: object) -> str | None:
            try:
                return f"{int(value):,}"
            except (TypeError, ValueError):
                return None

        def format_percent(value: object, digits: int = 2) -> str | None:
            try:
                return f"{100 * float(value):.{digits}f}%"
            except (TypeError, ValueError):
                return None

        confidence_tiers = []
        for lower, upper, name, accuracy, _description in CONFIDENCE_TIERS:
            if upper > 1:
                probability_range = f"{lower * 100:.0f}% or above"
            elif lower == 0:
                probability_range = f"below {upper * 100:.0f}%"
            else:
                probability_range = f"{lower * 100:.0f}% to below {upper * 100:.0f}%"
            confidence_tiers.append(
                {
                    "name": name,
                    "probability_range": probability_range,
                    "heldout_accuracy": f"{accuracy * 100:.1f}%",
                }
            )

        return {
            "model_version": manifest.get("model_version"),
            "model_features": format_count(model_info.get("features")),
            "model_pairs": format_count(model_info.get("pairs")),
            "sv_anchor_singles": format_count(model_info.get("sv_anchor_singles")),
            "training_patients": format_count(model_info.get("training_patients")),
            "shared_gene_set": format_count(
                len(core_genes) if core_genes else profile_info.get("shared_gene_set")
            ),
            "core_genes": core_genes,
            "probability_threshold": format_percent(
                calibration.get("probability_threshold"), digits=0
            ),
            "heldout_patients": format_count(heldout_info.get("patients")),
            "heldout_top1": format_percent(heldout_info.get("top1_accuracy")),
            "heldout_top3": format_percent(heldout_info.get("top3_accuracy")),
            "heldout_log_loss": (
                f"{float(heldout_info['log_loss']):.4f}"
                if heldout_info.get("log_loss") is not None
                else None
            ),
            "heldout_coverage": format_percent(heldout_info.get("coverage")),
            "heldout_selective_accuracy": format_percent(
                heldout_info.get("selective_accuracy")
            ),
            "confidence_tiers": confidence_tiers,
        }

    @app.get("/", response_class=HTMLResponse)
    async def index(request: Request) -> HTMLResponse:
        """Serve main web interface."""
        return templates.TemplateResponse(
            request=request,
            name="index.html",
            context={"title": "BETO — Bayesian Estimation of Tissue-of-Origin", "active_page": "home"},
        )

    @app.get("/tutorial", response_class=HTMLResponse)
    async def tutorial(request: Request) -> HTMLResponse:
        """Serve tutorial / reference guide page."""
        return templates.TemplateResponse(
            request=request,
            name="tutorial.html",
            context={
                "title": "How to Read the Results",
                "active_page": "tutorial",
                "release": tutorial_context(),
            },
        )

    def _level_info(model: TumorLikelihoodModel, level: str):
        """Return (LevelArtifacts, parquet_path) for the given level."""
        if level == "detailed":
            return model.artifacts.levels["detailed"], model.artifacts.evidence_detailed_path
        return model.artifacts.levels["tumor"], model.artifacts.evidence_tumor_path

    def _class_list(level_artifacts):
        """Build sorted list of {name, sample_count, prior_probability}."""
        items = [
            {
                "name": cls,
                "sample_count": level_artifacts.sample_counts[i],
                "prior_probability": round(level_artifacts.prior_probabilities[i], 4),
            }
            for i, cls in enumerate(level_artifacts.classes)
        ]
        items.sort(key=lambda t: t["name"])
        return items

    def _requested_profile_events(
        alterations: list[MutationInput | CnaInput | StructuralVariantInput],
    ) -> tuple[list[tuple[str, str]], list[str]]:
        """Map submitted inputs to descriptive single-event profile identities."""
        requested: dict[str, str] = {}
        notes: list[str] = []
        sv_genes: list[str] = []

        for alteration in alterations:
            if isinstance(alteration, MutationInput):
                normalized = normalize_mutation_input(alteration)
                if normalized.protein:
                    requested[
                        f"MUT_ALLELE|{normalized.gene}|{normalized.protein}"
                    ] = f"{normalized.gene} {normalized.protein}"
                requested[f"MUT_GENE|{normalized.gene}"] = f"{normalized.gene} mutation"
            elif isinstance(alteration, CnaInput):
                normalized = normalize_cna_input(alteration)
                token = CNA_STATE_TOKEN[normalized.cna_state or ""]
                requested[
                    f"CNA|{normalized.gene}|{token}"
                ] = f"{normalized.gene} {normalized.cna_state}"
            elif isinstance(alteration, StructuralVariantInput):
                normalized = normalize_sv_input(alteration)
                sv_genes.append(normalized.gene)

        if sv_genes:
            notes.append(
                "Detailed structural-variant frequencies are unavailable for: "
                + ", ".join(sorted(set(sv_genes)))
                + "."
            )
        return list(requested.items()), notes

    @app.get("/tumor-profile", response_class=HTMLResponse)
    async def tumor_profile_page(request: Request) -> HTMLResponse:
        """Serve tumor-type profile browsing page."""
        loaded_model = get_model()
        tumor_types = _class_list(loaded_model.artifacts.levels["tumor"])
        detailed_types = _class_list(loaded_model.artifacts.levels["detailed"])
        detailed_by_name = {item["name"]: item for item in detailed_types}
        detailed_groups = [
            {
                "name": broad_type,
                "types": [
                    detailed_by_name[name]
                    for name in detailed_names
                    if name in detailed_by_name
                ],
            }
            for broad_type, detailed_names in sorted(
                loaded_model.artifacts.tumor_to_detailed.items()
            )
        ]
        detailed_groups = [group for group in detailed_groups if group["types"]]
        return templates.TemplateResponse(
            request=request,
            name="tumor_profile.html",
            context={
                "title": "Tumor-Type Profile",
                "active_page": "tumor-profile",
                "tumor_types": tumor_types,
                "detailed_types": detailed_types,
                "detailed_groups": detailed_groups,
            },
        )

    @app.get("/gene-profile", response_class=HTMLResponse)
    async def gene_profile_page(request: Request) -> HTMLResponse:
        """Serve gene profile browsing page."""
        loaded_model = get_model()
        genes = get_gene_list(loaded_model.artifacts.evidence_tumor_path)
        return templates.TemplateResponse(
            request=request,
            name="gene_profile.html",
            context={
                "title": "Gene Profile",
                "active_page": "gene-profile",
                "genes": genes,
            },
        )

    @app.get("/api/v1/tumor-profile/{tumor_type}", response_model=TumorProfileResponse)
    async def tumor_profile_api(
        tumor_type: str,
        evidence_type: str = Query(default="mutation_allele"),
        sort_by: str = Query(default="fold_enrichment"),
        limit: int = Query(default=50, ge=1, le=500),
        include_subthreshold: bool = Query(default=False),
        level: str = Query(default="tumor"),
    ) -> TumorProfileResponse:
        """Return enrichment data for a specific tumor type."""
        loaded_model = get_model()
        if level not in ("tumor", "detailed"):
            raise HTTPException(status_code=422, detail="level must be 'tumor' or 'detailed'")
        level_artifacts, evidence_path = _level_info(loaded_model, level)

        if tumor_type not in level_artifacts.class_to_index:
            raise HTTPException(status_code=404, detail=f"Unknown type: {tumor_type}")
        if evidence_type not in VALID_EVIDENCE_TYPES:
            raise HTTPException(status_code=422, detail=f"Invalid evidence_type. Must be one of: {VALID_EVIDENCE_TYPES}")
        if sort_by not in VALID_SORT_OPTIONS:
            raise HTTPException(status_code=422, detail=f"Invalid sort_by. Must be one of: {VALID_SORT_OPTIONS}")

        idx = level_artifacts.class_to_index[tumor_type]
        items, total_sig = query_tumor_profile(
            evidence_path,
            tumor_type=tumor_type,
            evidence_type=evidence_type,
            sort_by=sort_by,
            limit=limit,
            include_subthreshold=include_subthreshold,
        )

        return TumorProfileResponse(
            tumor_type=tumor_type,
            sample_count=level_artifacts.sample_counts[idx],
            prior_probability=round(level_artifacts.prior_probabilities[idx], 4),
            evidence_type=evidence_type,
            sort_by=sort_by,
            total_significant=total_sig,
            items=[ProfileItem(**item) for item in items],
        )

    @app.get("/api/v1/gene-profile/{gene}", response_model=GeneProfileResponse)
    async def gene_profile_api(
        gene: str,
        evidence_type: str = Query(default="mutation_gene"),
        sort_by: str = Query(default="fold_enrichment"),
        limit: int = Query(default=50, ge=1, le=500),
        include_subthreshold: bool = Query(default=False),
        level: str = Query(default="tumor"),
    ) -> GeneProfileResponse:
        """Return enrichment data for a specific gene across tumor types."""
        loaded_model = get_model()
        gene_upper = gene.upper()

        if level not in ("tumor", "detailed"):
            raise HTTPException(status_code=422, detail="level must be 'tumor' or 'detailed'")
        if evidence_type not in VALID_EVIDENCE_TYPES:
            raise HTTPException(status_code=422, detail=f"Invalid evidence_type. Must be one of: {VALID_EVIDENCE_TYPES}")
        if sort_by not in VALID_SORT_OPTIONS:
            raise HTTPException(status_code=422, detail=f"Invalid sort_by. Must be one of: {VALID_SORT_OPTIONS}")

        level_artifacts, evidence_path = _level_info(loaded_model, level)

        items, total_sig = query_gene_profile(
            evidence_path,
            gene=gene_upper,
            evidence_type=evidence_type,
            sort_by=sort_by,
            limit=limit,
            include_subthreshold=include_subthreshold,
        )

        if not items and total_sig == 0:
            import polars as pl
            has_gene = (
                pl.scan_parquet(evidence_path)
                .filter(pl.col("gene") == gene_upper)
                .head(1)
                .collect()
                .height > 0
            )
            if not has_gene:
                raise HTTPException(status_code=404, detail=f"Gene not found: {gene_upper}")

        sample_count_map = {
            cls: level_artifacts.sample_counts[i]
            for i, cls in enumerate(level_artifacts.classes)
        }

        return GeneProfileResponse(
            gene=gene_upper,
            evidence_type=evidence_type,
            sort_by=sort_by,
            total_significant=total_sig,
            items=[
                GeneProfileItem(
                    sample_count=sample_count_map.get(item["class_name"], 0),
                    **item,
                )
                for item in items
            ],
        )

    @app.post(
        "/api/v1/detailed-profile/{broad_tumor_type}",
        response_model=DetailedProfileResponse,
    )
    async def detailed_profile_api(
        broad_tumor_type: str,
        payload: DetailedProfileRequest,
    ) -> DetailedProfileResponse:
        """Return non-predictive submitted-event evidence for detailed tumor types."""
        loaded_model = get_model()
        broad_level = loaded_model.artifacts.levels["tumor"]
        if broad_tumor_type not in broad_level.class_to_index:
            raise HTTPException(
                status_code=404,
                detail=f"Unknown broad tumor type: {broad_tumor_type}",
            )

        detailed_names = loaded_model.artifacts.tumor_to_detailed.get(
            broad_tumor_type, []
        )
        try:
            requested, notes = _requested_profile_events(list(payload.alterations))
        except ValueError as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc
        event_ids = [event_id for event_id, _ in requested]
        rows = query_detailed_event_profiles(
            loaded_model.artifacts.evidence_detailed_path,
            detailed_names,
            event_ids,
        )

        rows_by_type: dict[str, list[dict]] = {name: [] for name in detailed_names}
        for row in rows:
            rows_by_type[str(row["class_name"])].append(row)

        found_event_ids = {str(row["event_id"]) for row in rows}
        for event_id, event_label in requested:
            if event_id not in found_event_ids:
                notes.append(
                    f"No detailed tumor-type frequency row is available for {event_label}."
                )

        notes.insert(
            0,
            "These are descriptive frequencies and within-parent fold enrichments; "
            "BETO does not produce detailed tumor-type predictions or likelihoods.",
        )
        notes.append(
            "Only submitted mutation/CNA single alterations are shown; combination "
            "terms are not available in the detailed profile tables."
        )

        detailed_level = loaded_model.artifacts.levels["detailed"]
        profiles = []
        for name in detailed_names:
            class_index = detailed_level.class_to_index.get(name)
            if class_index is None:
                continue
            evidence = []
            for row in rows_by_type[name]:
                row = dict(row)
                row.pop("class_name", None)
                evidence.append(DetailedEvidenceItem(**row))
            profiles.append(
                DetailedTumorTypeProfile(
                    tumor_type=name,
                    sample_count=detailed_level.sample_counts[class_index],
                    evidence=evidence,
                )
            )

        return DetailedProfileResponse(
            broad_tumor_type=broad_tumor_type,
            profiles=profiles,
            notes=notes,
        )

    @app.get("/health")
    async def health() -> dict[str, str | bool]:
        """Health endpoint with readiness check."""
        try:
            loaded_model = get_model()
            return {
                "status": "ok",
                "ready": True,
                "model_version": loaded_model.model_version(),
            }
        except HTTPException:
            return {
                "status": "degraded",
                "ready": False,
                "model_version": "unavailable",
            }

    @app.get("/api/v1/meta", response_model=MetaResponse)
    async def meta() -> MetaResponse:
        """Return model metadata and supported options."""
        loaded_model = get_model()
        return MetaResponse(**loaded_model.metadata())

    @app.post("/api/v1/predict", response_model=PredictResponse)
    async def predict(payload: PredictRequest) -> PredictResponse:
        """Score positive molecular evidence with BETO at the broad-tumor level."""
        loaded_model = get_model()

        try:
            raw = loaded_model.predict(
                alterations=list(payload.alterations),
                top_k=payload.options.return_top_k,
                include_evidence=payload.options.include_evidence,
            )
        except ValueError as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc

        results = {
            level_name: PredictionLevelResult(**level_payload)
            for level_name, level_payload in raw["results"].items()
        }

        return PredictResponse(
            input_normalized=raw["input_normalized"],
            results=results,
            confidence=ConfidenceAssessment(**raw["confidence"]),
            tumor_to_detailed=raw["tumor_to_detailed"],
            notes=raw["notes"],
        )

    return app


app = create_app()
