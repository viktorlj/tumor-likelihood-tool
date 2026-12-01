<picture>
  <source media="(prefers-color-scheme: dark)" srcset="static/beto_logo_dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="static/beto_logo.svg">
  <img alt="BETO — Bayesian Estimation of Tissue-of-Origin" src="static/beto_logo.svg" width="460">
</picture>

# Tumor Likelihood Tool

A research tumor-type likelihood ranking tool powered by BETO, a normal-prior Bayesian multinomial regression fitted to positive molecular evidence from targeted panel sequencing.

BETO was trained on the **70,675-patient** development partition and ranks **23 broad tumor classes**. Its 3,558 inputs comprise selected mutation/CNA singles, exactly 12 positive-only structural-variant anchor singles, and mutation–mutation, mutation–CNA, and CNA–CNA pairs. The shared-core profile views use the same development partition and fixed 278-gene set.

## How It Works

Enter mutations (e.g., `BRAF p.V600E`) and/or copy number alterations (e.g., `CDKN2A DeepDeletion`). The tool:

1. Maps submitted positive events to the frozen BETO feature vocabulary
2. Activates selected pair terms when both constituent events are present
3. Averages class probabilities across 256 diagonal-Laplace posterior draws
4. Returns ranked broad tumor classes with descriptive shared-core frequencies

BETO predicts only the 23 broad tumor classes. Eligible Detailed Tumor Type views are descriptive and do not produce detailed tumor-type probabilities.

## Caveats

1. **For research use only.** Not for diagnosis, treatment selection, external validation, or clinical use.
2. The 7,853-patient evaluation is a same-source held-out internal test set. BETO was evaluated without test-set tuning or recalibration; it is not prospective or external validation.
3. Omitted measurements are not encoded as observed negative evidence. Structural variants are positive-only anchors, and no SV-containing pair is a model input.

## Quick Start

```bash
# Install dependencies
pip install -e .

# Run the server
uvicorn app.main:app --host 0.0.0.0 --port 8000
```

Then open http://localhost:8000.

## API

### `POST /api/v1/predict`

```json
{
  "alterations": [
    {"kind": "mutation", "gene": "BRAF", "protein": "p.V600E"},
    {"kind": "cna", "gene": "CDKN2A", "cna_state": "DeepDeletion"},
    {"kind": "sv", "gene": "ALK"}
  ],
  "options": {"return_top_k": 10, "include_evidence": true}
}
```

### `POST /api/v1/detailed-profile/{broad_tumor_type}`

Returns descriptive event/callable counts, frequencies, within-parent fold enrichments,
and q-values for submitted mutation/CNA singles across the eligible detailed tumor types
under a broad class. It does not return BETO predictions, posteriors, or likelihoods.

### `GET /api/v1/meta`

Returns model metadata, supported CNA states, and class priors.

### `GET /health`

Health check with model readiness status.

## Data Artifacts

Pre-built data files in `data/` contain the enrichment evidence:

| File | Description |
|------|-------------|
| `beto_model.npz` | Compact float32 deployment copy of the frozen BETO posterior draws |
| `evidence_tumor.parquet` | Shared-core broad-tumor frequency and enrichment rows |
| `evidence_detailed.parquet` | Descriptive Detailed Tumor Type rows |
| `priors_tumor.json` | Frozen Jeffreys-smoothed BETO class priors |
| `priors_detailed.json` | Descriptive eligible detailed-type proportions |
| `event_catalog.json` | Supported shared-core and model feature inventory |
| `tumor_mapping.json` | Broad tumor to eligible descriptive detailed-type mapping |

These are exported from hash-verified analysis artifacts using `scripts/build_indices.py`; raw GENIE data are never copied into this repository.

## Testing

```bash
pip install -e ".[test]"
pytest
```

## Deployment

### Docker (local)

```bash
docker build -t tumor-likelihood-tool .
docker run -p 8000:8000 tumor-likelihood-tool
```

### Google Cloud Run

```bash
# Set your project
export PROJECT_ID=your-gcp-project-id
export REGION=europe-west1

# Build and push to Artifact Registry
gcloud artifacts repositories create tumor-tool --repository-format=docker --location=${REGION} 2>/dev/null
gcloud builds submit --tag ${REGION}-docker.pkg.dev/${PROJECT_ID}/tumor-tool/tumor-likelihood-tool

# Deploy to Cloud Run
gcloud run deploy tumor-likelihood-tool \
  --image ${REGION}-docker.pkg.dev/${PROJECT_ID}/tumor-tool/tumor-likelihood-tool \
  --region ${REGION} \
  --platform managed \
  --allow-unauthenticated \
  --memory 512Mi \
  --cpu 1 \
  --min-instances 0 \
  --max-instances 3
```

The app reads `$PORT` from the environment (set automatically by Cloud Run). The model is loaded lazily and evicted after an idle period.

## Citation

If you use this tool, please cite:

> [Publication details TBD]

## License

MIT
