const mutationRows = document.getElementById("mutation-rows");
const cnaRows = document.getElementById("cna-rows");
const svRows = document.getElementById("sv-rows");
const mutationTemplate = document.getElementById("mutation-row-template");
const cnaTemplate = document.getElementById("cna-row-template");
const svTemplate = document.getElementById("sv-row-template");
const form = document.getElementById("predict-form");
const errorBox = document.getElementById("error-box");
const notesBox = document.getElementById("notes");
const resultTumor = document.getElementById("results-tumor");
const resultsPanel = document.getElementById("results-panel");

// Cached from last prediction
let lastData = null;
let lastPayload = null;
let detailRequestSerial = 0;

function addMutationRow(defaults = { gene: "", protein: "" }) {
  const row = mutationTemplate.content.firstElementChild.cloneNode(true);
  row.querySelector(".mutation-gene").value = defaults.gene;
  row.querySelector(".mutation-protein").value = defaults.protein;
  row.querySelector(".remove-row").addEventListener("click", () => row.remove());
  mutationRows.appendChild(row);
}

function addCnaRow(defaults = { gene: "", cnaState: "Amplification" }) {
  const row = cnaTemplate.content.firstElementChild.cloneNode(true);
  row.querySelector(".cna-gene").value = defaults.gene;
  row.querySelector(".cna-state").value = defaults.cnaState;
  row.querySelector(".remove-row").addEventListener("click", () => row.remove());
  cnaRows.appendChild(row);
}

function addSvRow(defaults = { gene: "" }) {
  const row = svTemplate.content.firstElementChild.cloneNode(true);
  row.querySelector(".sv-gene").value = defaults.gene;
  row.querySelector(".remove-row").addEventListener("click", () => row.remove());
  svRows.appendChild(row);
}

function parseResponseError(payload) {
  if (!payload) return "Unknown error";
  if (typeof payload.detail === "string") return payload.detail;
  return JSON.stringify(payload, null, 2);
}

function formatFreq(affected, total) {
  if (!total || total === 0) return "";
  const pct = (affected / total) * 100;
  const pctStr = pct >= 1 ? pct.toFixed(1) : pct < 0.1 ? pct.toFixed(2) : pct.toFixed(1);
  return `${affected.toLocaleString()} / ${total.toLocaleString()} (${pctStr}%)`;
}

function escapeHtml(value) {
  const el = document.createElement("span");
  el.textContent = String(value ?? "");
  return el.innerHTML;
}

function formatFoldEnrichment(value) {
  const fe = Number(value);
  if (fe >= 100) return `${fe.toFixed(0)}x`;
  if (fe >= 10) return `${fe.toFixed(1)}x`;
  return `${fe.toFixed(2)}x`;
}

function formatQValue(value) {
  const q = Number(value);
  if (q === 0) return "<1e-300";
  if (q < 0.001) return q.toExponential(1);
  return q.toFixed(4);
}

function renderFreqBar(term) {
  const fe = Number(term.fold_enrichment);
  const hasFreq = term.affected_count != null && term.group_total != null && term.group_total > 0;
  const cappedWidth = Math.min(fe / 10, 1) * 100;
  const depleted = fe < 1.0;
  const feLabel = formatFoldEnrichment(fe);
  const freqStr = hasFreq ? formatFreq(term.affected_count, term.group_total) : "";

  return `
    <div class="freq-bar-container">
      <div class="freq-bar-label mp-soft">
        <span>${escapeHtml(term.event_label)}</span>
        <span>${feLabel} enriched${freqStr ? " \u00b7 " + freqStr : ""}</span>
      </div>
      <div class="mp-bar-track">
        <div class="mp-bar-fill${depleted ? " depleted" : ""}" style="width: ${cappedWidth}%"></div>
      </div>
    </div>
  `;
}

function renderDetailedEvidence(item) {
  const fe = Number(item.fold_enrichment);
  const depleted = fe < 1.0;
  const width = Math.min(fe / 10, 1) * 100;
  const status = item.is_significant ? "FDR-significant" : "Descriptive";
  const statusClass = item.is_significant ? "detail-status significant" : "detail-status";

  return `
    <div class="detail-evidence-row">
      <div class="detail-evidence-head">
        <span class="detail-evidence-name">${escapeHtml(item.event_label)}</span>
        <span class="detail-evidence-frequency">${formatFreq(item.affected_count, item.group_total)}</span>
      </div>
      <div class="detail-evidence-meta mp-soft">
        <span>Fold enrichment ${formatFoldEnrichment(fe)}</span>
        <span>q=${formatQValue(item.q_value)}</span>
        <span class="${statusClass}">${status}</span>
      </div>
      <div class="mp-bar-track">
        <div class="mp-bar-fill${depleted ? " depleted" : ""}" style="width: ${width}%"></div>
      </div>
    </div>
  `;
}

function renderDetailPanel(data) {
  const profiles = data.profiles || [];
  const mainNote = data.notes?.[0] ||
    "Descriptive evidence only; BETO does not produce detailed tumor-type predictions.";
  const additionalNotes = (data.notes || []).slice(1);

  const profilesHtml = profiles.length
    ? profiles.map((profile) => {
      const evidenceHtml = profile.evidence.length
        ? profile.evidence.map(renderDetailedEvidence).join("")
        : '<div class="detail-no-evidence mp-soft">No submitted mutation/CNA frequency rows are available for this detailed tumor type.</div>';
      return `
        <section class="detail-subtype">
          <div class="detail-subtype-header mp-flex mp-between">
            <span class="detail-subtype-name">${escapeHtml(profile.tumor_type)}</span>
            <span class="detail-subtype-meta">n=${Number(profile.sample_count).toLocaleString()}</span>
          </div>
          ${evidenceHtml}
        </section>
      `;
    }).join("")
    : '<div class="detail-no-evidence mp-soft">No eligible detailed tumor types are defined for this broad class.</div>';

  const notesHtml = additionalNotes.length
    ? `<div class="detail-notes mp-soft">${additionalNotes.map((note) => `<div>\u2022 ${escapeHtml(note)}</div>`).join("")}</div>`
    : "";

  return `
    <div class="mp-section-title">Detailed Tumor Types within ${escapeHtml(data.broad_tumor_type.replace(/_/g, " "))}</div>
    <div class="detail-boundary"><strong>Descriptive only.</strong> ${escapeHtml(mainNote)}</div>
    ${profilesHtml}
    ${notesHtml}
  `;
}

async function loadDetailedProfiles(tumorType, card, requestSerial) {
  const panel = card.querySelector(".detail-panel");
  try {
    const response = await fetch(`/api/v1/detailed-profile/${encodeURIComponent(tumorType)}`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ alterations: lastPayload.alterations }),
    });
    if (!response.ok) {
      const payload = await response.json().catch(() => null);
      throw new Error(parseResponseError(payload));
    }
    const data = await response.json();
    if (requestSerial !== detailRequestSerial || !card.classList.contains("active")) return;
    panel.innerHTML = renderDetailPanel(data);
  } catch (error) {
    if (requestSerial !== detailRequestSerial || !card.classList.contains("active")) return;
    panel.innerHTML = `<div class="detail-error">Unable to load detailed tumor-type frequencies: ${escapeHtml(error.message || error)}</div>`;
  }
}

function renderConfidence(confidence) {
  const banner = document.getElementById("confidence-banner");
  if (!confidence) {
    banner.classList.add("mp-hidden");
    return;
  }

  const tierMap = {
    "Very High": "mp-alert-success",
    "High": "mp-alert-info",
    "Moderate": "mp-alert-warning",
    "Low": "mp-alert-error",
  };

  const ppvPct = (confidence.historical_ppv * 100).toFixed(0);
  const postPct = (confidence.top_posterior * 100).toFixed(1);
  const alertClass = tierMap[confidence.tier] || "mp-alert-warning";

  banner.className = `mp-alert ${alertClass}`;
  banner.innerHTML = `
    <div class="confidence-tier">${confidence.tier} Confidence</div>
    <div class="confidence-detail mp-mono">
      Top posterior: ${postPct}% &mdash;
      Held-out internal-test accuracy in this band: ${ppvPct}%
    </div>
    <div class="confidence-desc">${confidence.description}</div>
  `;
  banner.classList.remove("mp-hidden");
}

function renderRankings(target, rankings) {
  target.innerHTML = "";
  if (!rankings || rankings.length === 0) {
    target.innerHTML = "<p>No ranked classes available.</p>";
    return;
  }

  rankings.forEach((item) => {
    const posteriorPct = (Number(item.posterior) * 100).toFixed(2);
    const priorPct = (Number(item.prior_probability) * 100).toFixed(2);

    const terms = item.evidence_terms || [];
    const freqBarsHtml = terms
      .filter((t) => t.fold_enrichment != null)
      .slice(0, 6)
      .map((t) => renderFreqBar(t))
      .join("");

    const detailedTypes = lastData?.tumor_to_detailed?.[item.class_name] || [];
    const hasDetailedTypes = detailedTypes.length > 0;
    const card = document.createElement("article");
    card.className = `mp-card result-card ${hasDetailedTypes ? "has-details" : "no-details"}`;
    card.innerHTML = `
      <div class="result-header mp-flex mp-between">
        <span class="class-name">${escapeHtml(item.class_name)}</span>
        <span class="posterior">${posteriorPct}%</span>
      </div>
      <div class="score-meta mp-soft">Prior ${priorPct}% | log probability ${Number(item.log_score).toFixed(3)}</div>
      ${
        freqBarsHtml
          ? `<div class="mp-section-title" style="margin-top:10px">Aberration frequency in this type</div>${freqBarsHtml}`
          : ""
      }
      <div class="expand-hint mp-soft">${hasDetailedTypes ? "Click for detailed tumor type frequencies" : "No eligible detailed tumor types"}</div>
    `;

    if (hasDetailedTypes) {
      card.tabIndex = 0;
      card.setAttribute("role", "button");
      card.setAttribute("aria-expanded", "false");
    }

    const toggleDetails = () => {
      if (!hasDetailedTypes) return;
      const isExpanded = card.classList.contains("active");
      detailRequestSerial += 1;
      // Collapse all
      target.querySelectorAll(".result-card.has-details").forEach((c) => {
        c.classList.remove("active");
        c.setAttribute("aria-expanded", "false");
        const dp = c.querySelector(".detail-panel");
        if (dp) dp.remove();
        const hint = c.querySelector(".expand-hint");
        if (hint && c.classList.contains("has-details")) {
          hint.textContent = "Click for detailed tumor type frequencies";
        }
      });

      if (!isExpanded) {
        card.classList.add("active");
        card.setAttribute("aria-expanded", "true");
        const hint = card.querySelector(".expand-hint");
        if (hint) hint.textContent = "Click to collapse";
        card.insertAdjacentHTML(
          "beforeend",
          '<div class="detail-panel" aria-live="polite"><div class="detail-loading mp-soft">Loading detailed tumor-type frequencies…</div></div>',
        );
        loadDetailedProfiles(item.class_name, card, detailRequestSerial);
      }
    };

    if (hasDetailedTypes) {
      card.addEventListener("click", toggleDetails);
      card.addEventListener("keydown", (event) => {
        if (event.key === "Enter" || event.key === " ") {
          event.preventDefault();
          toggleDetails();
        }
      });
    }

    target.appendChild(card);
  });
}

function collectPayload() {
  const alterations = [];

  mutationRows.querySelectorAll(".mutation-row").forEach((row) => {
    const gene = row.querySelector(".mutation-gene").value.trim();
    const protein = row.querySelector(".mutation-protein").value.trim();
    if (!gene) return;
    const mutation = { kind: "mutation", gene };
    if (protein) mutation.protein = protein;
    alterations.push(mutation);
  });

  cnaRows.querySelectorAll(".cna-row").forEach((row) => {
    const gene = row.querySelector(".cna-gene").value.trim();
    const cnaState = row.querySelector(".cna-state").value;
    if (!gene) return;
    alterations.push({ kind: "cna", gene, cna_state: cnaState });
  });

  svRows.querySelectorAll(".sv-row").forEach((row) => {
    const gene = row.querySelector(".sv-gene").value.trim();
    if (!gene) return;
    alterations.push({ kind: "sv", gene });
  });

  if (alterations.length === 0) {
    throw new Error("Add at least one mutation, CNA, or structural-variant anchor before running prediction.");
  }

  const returnTopK = Number(document.getElementById("top-k").value || 10);
  return {
    alterations,
    options: { return_top_k: returnTopK, include_evidence: true },
  };
}

async function runPrediction(event) {
  event.preventDefault();
  errorBox.classList.add("mp-hidden");
  errorBox.textContent = "";

  let payload;
  try {
    payload = collectPayload();
  } catch (error) {
    errorBox.textContent = String(error.message || error);
    errorBox.classList.remove("mp-hidden");
    return;
  }

  const submitButton = document.getElementById("predict-button");
  submitButton.disabled = true;
  submitButton.textContent = "Predicting...";

  try {
    const response = await fetch("/api/v1/predict", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });

    if (!response.ok) {
      const errorPayload = await response.json().catch(() => null);
      throw new Error(parseResponseError(errorPayload));
    }

    lastData = await response.json();
    lastPayload = payload;
    notesBox.innerHTML = (lastData.notes || []).map((n) => `<div>\u2022 ${n}</div>`).join("");

    renderConfidence(lastData.confidence);
    renderRankings(resultTumor, lastData.results?.tumor?.rankings || []);

    resultsPanel.classList.remove("mp-hidden");
    resultsPanel.scrollIntoView({ behavior: "smooth", block: "start" });
  } catch (error) {
    errorBox.textContent = String(error.message || error);
    errorBox.classList.remove("mp-hidden");
  } finally {
    submitButton.disabled = false;
    submitButton.textContent = "Predict";
  }
}

function bootstrap() {
  document.getElementById("add-mutation").addEventListener("click", () => addMutationRow());
  document.getElementById("add-cna").addEventListener("click", () => addCnaRow());
  document.getElementById("add-sv").addEventListener("click", () => addSvRow());
  form.addEventListener("submit", runPrediction);
  addMutationRow({ gene: "BRAF", protein: "p.V600E" });
  addCnaRow({ gene: "CDKN2A", cnaState: "DeepDeletion" });
}

bootstrap();
