/* ===================================================================
   ProtInsight - app.js  (Step 2)
   The "conductor": reads the form, asks the server, then hands the reply to the
   drawing modules (graph.js, heatmap.js, tables.js) and switches between the two views.
   =================================================================== */

import { drawGraph } from "./graph.js";
import { drawContactMap } from "./heatmap.js";
import { renderLegend, renderInfoPanel } from "./tables.js";

// ---------- 1. Elements (found by their id in index.html) ----------
const homeView    = document.getElementById("home");
const resultsView = document.getElementById("results");
const form        = document.getElementById("analyze-form");
const seqInput    = document.getElementById("sequence");
const nameInput   = document.getElementById("demo-name");
const errorBox    = document.getElementById("form-error");
const submitBtn   = document.getElementById("submit-btn");
const exampleBtn  = document.getElementById("example-btn");
const backBtn     = document.getElementById("back-btn");
const seqStrip    = document.getElementById("seq-strip");
const demoLabel   = document.getElementById("demo-label");
const stubBanner  = document.getElementById("stub-banner");
const legendBox   = document.getElementById("legend");
const graphDiv    = document.getElementById("graph");
const resetBtn    = document.getElementById("reset-view-btn");
const infoPanel   = document.getElementById("info-panel");
const mapButtons  = document.querySelectorAll("#map-toggle button");
const mapNote     = document.getElementById("map-note");
const mapDiv      = document.getElementById("contact-map");

// ---------- 2. Settings you can change ----------
const AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY";
const MIN_LEN = 20;
const MAX_LEN = 500;     // keep in sync with MAX_LEN in web/pipeline.py
const EXAMPLE = {
  name: "Example protein (92 aa)",
  sequence: "MSASDFEERVVTIPLRDARAEPNHKRADKAMILIREHLAKHFSVDEDAVRLDPSINEAAWARGRANTPSKIRVRAARFEEEGEAIVEAETAE",
};

// State: the most recent reply and the graph's zoom controls.
let currentData = null;
let graphControls = null;

// ---------- 3. Input helpers (unchanged from Step 1) ----------
function cleanSequence(raw) {
  return raw
    .split("\n")
    .filter((line) => !line.trim().startsWith(">"))   // FASTA files begin with a ">name" line
    .join("")
    .replace(/\s+/g, "")
    .toUpperCase();
}

function validate(sequence) {   // returns a message, or "" when the sequence is fine
  if (!sequence) return "Please paste an amino-acid sequence.";
  const bad = [...new Set(sequence)].filter((letter) => !AMINO_ACIDS.includes(letter));
  if (bad.length > 0) {
    return `Unsupported characters: ${bad.join(", ")}. Use only the 20 standard amino-acid letters.`;
  }
  if (sequence.length < MIN_LEN || sequence.length > MAX_LEN) {
    return `Length must be ${MIN_LEN}-${MAX_LEN} residues (you entered ${sequence.length}).`;
  }
  return "";
}

function setLoading(isLoading) {
  submitBtn.disabled = isLoading;
  submitBtn.textContent = isLoading ? "Analysing..." : "Analyse";
}

// ---------- 4. Talking to the server ----------
async function requestAnalysis(sequence, name) {
  const response = await fetch("/api/analyze", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ sequence, name }),
  });
  let body = null;
  try { body = await response.json(); } catch { /* the reply was not JSON */ }

  if (!response.ok) {
    const detail = body && typeof body.detail === "string" ? body.detail : null;
    throw new Error(detail || `The server could not process this request (status ${response.status}).`);
  }
  return body;
}

// ---------- 5. Switching views and drawing ----------
function showHome() {
  resultsView.hidden = true;
  homeView.hidden = false;
  window.scrollTo(0, 0);
}

function mapNoteText(mode, data) {
  if (mode === "binary") {
    const s = data.summary.settings;
    return `Shows only the pairs used as graph edges: the top ${s.top_fraction}\u00d7L predicted contacts ` +
           `(at least ${s.min_seq_sep} apart in sequence) plus backbone neighbours.`;
  }
  return "Predicted contact probability for every residue pair. Darker = more likely to touch.";
}

function setMapMode(mode) {
  mapButtons.forEach((button) => button.setAttribute("aria-pressed", String(button.dataset.mode === mode)));
  mapNote.textContent = mapNoteText(mode, currentData);
  drawContactMap(mapDiv, currentData, mode);
}

async function showResults(data) {
  if (typeof Plotly === "undefined") {
    throw new Error("The plotting library (Plotly) did not load. Check your internet connection and refresh.");
  }
  currentData = data;
  homeView.hidden = true;
  resultsView.hidden = false;          // show the view BEFORE drawing: Plotly measures the box when it draws

  seqStrip.textContent = data.sequence;
  demoLabel.textContent = data.name;   // textContent (not innerHTML) keeps user-typed names harmless
  stubBanner.hidden = data.pipeline !== "stub";

  renderLegend(legendBox);
  renderInfoPanel(infoPanel, data);
  graphControls = await drawGraph(graphDiv, data);
  setMapMode("continuous");
  window.scrollTo(0, 0);
}

// ---------- 6. Event handlers ----------
exampleBtn.addEventListener("click", () => {
  seqInput.value = EXAMPLE.sequence;
  nameInput.value = EXAMPLE.name;
  errorBox.textContent = "";
});

form.addEventListener("submit", async (event) => {
  event.preventDefault();
  errorBox.textContent = "";

  const sequence = cleanSequence(seqInput.value);
  const problem = validate(sequence);
  if (problem) {
    errorBox.textContent = problem;
    return;
  }

  setLoading(true);
  let data;
  try {
    data = await requestAnalysis(sequence, nameInput.value.trim() || "Untitled");
  } catch (error) {
    // A TypeError from fetch means the request never reached the server.
    errorBox.textContent =
      error instanceof TypeError ? "Could not reach the server. Is it running?" : error.message;
    setLoading(false);
    return;
  }

  try {
    await showResults(data);
  } catch (error) {
    // Drawing failed: go back to the form and say so (details are in the browser console, F12).
    showHome();
    errorBox.textContent = `The results could not be drawn: ${error.message}`;
    console.error(error);
  } finally {
    setLoading(false);
  }
});

backBtn.addEventListener("click", showHome);
resetBtn.addEventListener("click", () => { if (graphControls) graphControls.reset(); });

mapButtons.forEach((button) =>
  button.addEventListener("click", () => { if (currentData) setMapMode(button.dataset.mode); }));

// One listener for ALL "Show in graph" buttons and residue chips (event delegation):
// instead of attaching a handler to each button, we listen on the panel and look at what was clicked.
infoPanel.addEventListener("click", (event) => {
  const target = event.target.closest("[data-zoom]");
  if (!target || !graphControls) return;
  graphControls.zoomTo(target.dataset.zoom.split(",").map(Number));
  graphDiv.scrollIntoView({ behavior: "smooth", block: "center" });
});
