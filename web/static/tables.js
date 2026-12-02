// tables.js - builds the legend and the "analysis and info" panel from the server's JSON.
// We build HTML as text, so EVERY piece of text that is not a fixed constant goes through esc()
// (otherwise a name like <script> typed by a user could run inside the page).

import { CATEGORIES, FEATURE_INFO, esc, fmt } from "./config.js";

const colourOf = Object.fromEntries(CATEGORIES.map((c) => [c.key, c.colour]));
const labelOf = Object.fromEntries(CATEGORIES.map((c) => [c.key, c.label]));

// [[1,14],[40,52]] -> "1-14, 40-52" (long lists are shortened)
function formatSegments(segments, max = 4) {
  const shown = segments.slice(0, max).map(([a, b]) => (a === b ? `${a}` : `${a}\u2013${b}`)).join(", ");
  return segments.length > max ? `${shown}, \u2026 (+${segments.length - max} more)` : shown;
}

// A small clickable residue tag, e.g. "I32". Clicking it zooms the graph to that residue.
function chip(node) {
  const colour = colourOf[node.group] || "#c9bfc1";
  return `<button type="button" class="chip" style="border-left-color:${colour}" data-zoom="${node.pos}" ` +
         `title="Show in graph">${esc(node.aa)}${node.pos}</button>`;
}

function zText(z) {
  if (z === null || z === undefined) return "n/a";
  const word = z >= 0.5 ? "above library average" : z <= -0.5 ? "below library average" : "typical";
  return `${z >= 0 ? "+" : ""}${fmt(z, 1)} (${word})`;
}

function section(title, body) {
  return `<section class="subpanel"><h3>${esc(title)}</h3>${body}</section>`;
}

export function renderLegend(container) {
  container.innerHTML = "<h2>Legend</h2>" + CATEGORIES.map((c) => `
    <div class="legend-item">
      <span class="dot" style="background:${c.colour}"></span>
      <div><strong>${esc(c.label)}</strong><br><small>${esc(c.note)}</small></div>
    </div>`).join("");
}

export function renderInfoPanel(container, data) {
  const s = data.summary;
  const nodes = data.nodes;
  const top = [...nodes].sort((a, b) => b.binding_pct - a.binding_pct || b.degree - a.degree).slice(0, 15);
  const hubs = nodes.filter((n) => n.role === "hub").sort((a, b) => b.degree - a.degree);
  const bridges = nodes.filter((n) => n.role === "bridge").sort((a, b) => b.betweenness - a.betweenness);

  // 1. summary cards
  const stats = [["Residues", s.length], ["Contact edges", s.contact_edges],
                 ["Graph modules", s.n_modules], ["Binding regions", data.regions.length]];
  const summaryHtml =
    `<div class="stat-grid">${stats.map(([label, value]) =>
      `<div class="stat"><div class="value">${esc(value)}</div><div class="label">${esc(label)}</div></div>`).join("")}</div>` +
    `<p class="small-note">Contact source: ${esc(s.model)}. The graph = backbone edges + the top ` +
    `${esc(s.settings.top_fraction)}\u00d7L predicted contacts at least ${esc(s.settings.min_seq_sep)} positions apart in sequence.</p>`;

  // 2. packing profile (the fingerprint)
  const fpRows = data.fingerprint.map((row) => {
    const info = FEATURE_INFO[row.feature] || { label: row.feature, meaning: "" };
    return `<tr><td>${esc(info.label)}</td><td class="num">${fmt(row.value, 3)}</td>` +
           `<td>${esc(zText(row.z))}</td><td>${esc(info.meaning)}</td></tr>`;
  }).join("");
  const fingerprintHtml = `<div class="table-wrap"><table class="data-table">
    <thead><tr><th>Feature</th><th class="num">Value</th><th>Compared with reference library</th><th>What it measures</th></tr></thead>
    <tbody>${fpRows}</tbody></table></div>`;

  // 3. binding regions
  const regionRows = data.regions.map((r) =>
    `<tr><td><strong>${esc(r.label)}</strong></td><td>${r.start === r.end ? r.start : `${r.start}\u2013${r.end}`}</td>` +
    `<td class="num">${r.n_top}</td><td class="num">${fmt(r.mean_binding_pct * 100, 0)}</td>` +
    `<td><button type="button" class="link-btn small" data-zoom="${r.positions.join(",")}">Show in graph</button></td></tr>`).join("");
  const regionsHtml = data.regions.length === 0
    ? `<p class="small-note">No binding region found.</p>`
    : `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Region</th><th>Positions</th><th class="num">Top-scoring residues</th><th class="num">Mean score percentile</th><th></th></tr></thead>
        <tbody>${regionRows}</tbody></table></div>
       <p class="small-note">Neighbouring top-scoring residues are merged into one region. This is a modest signal
       (validated at about 0.6 AUC on known binding sites), so treat it as a hint, not a prediction.</p>`;

  // 4. graph modules
  const MAX_MODULES = 8;
  const moduleRows = data.modules.slice(0, MAX_MODULES).map((m) =>
    `<tr><td><strong>${m.module}</strong></td><td>${esc(formatSegments(m.segments))}</td>` +
    `<td class="num">${m.size}</td><td class="num">${fmt(m.mean_binding_pct * 100, 0)}</td></tr>`).join("");
  const moduleMore = data.modules.length > MAX_MODULES
    ? `<p class="small-note">+ ${data.modules.length - MAX_MODULES} smaller modules not shown.</p>` : "";
  const modulesHtml = `<div class="table-wrap"><table class="data-table">
    <thead><tr><th>Module</th><th>Positions</th><th class="num">Size</th><th class="num">Mean score percentile</th></tr></thead>
    <tbody>${moduleRows}</tbody></table></div>${moduleMore}
    <p class="small-note">Modules are groups of residues densely connected in the graph. They are not validated protein domains.</p>`;

  // 5. hubs and bridges
  const CHIP_MAX = 20;
  const chips = (list) => list.length === 0 ? `<span class="small-note">none</span>`
    : list.slice(0, CHIP_MAX).map(chip).join("") + (list.length > CHIP_MAX ? ` <span class="small-note">+${list.length - CHIP_MAX} more</span>` : "");
  const rolesHtml = `<p><strong>Hubs</strong> (${hubs.length})<br>${chips(hubs)}</p>
                     <p><strong>Bridges</strong> (${bridges.length})<br>${chips(bridges)}</p>
                     <p class="small-note">Click a residue to find it in the graph. A hub or bridge that is also in a binding region is coloured as a binding region in the graph (its tag here has a red edge).</p>`;

  // 6. top residues
  const topRows = top.map((n) =>
    `<tr><td>${chip(n)}</td><td>${esc(labelOf[n.group] || n.group)}</td><td class="num">${n.degree}</td>` +
    `<td class="num">${fmt(n.closeness, 3)}</td><td class="num">${fmt(n.betweenness, 3)}</td>` +
    `<td class="num">${fmt(n.binding_pct * 100, 0)}</td><td class="num">${n.module}</td></tr>`).join("");
  const topHtml = `<div class="table-wrap"><table class="data-table">
    <thead><tr><th>Residue</th><th>Group</th><th class="num">Contact degree</th><th class="num">Closeness</th>
    <th class="num">Betweenness</th><th class="num">Binding percentile</th><th class="num">Module</th></tr></thead>
    <tbody>${topRows}</tbody></table></div>`;

  // 7. similar proteins
  let similarHtml;
  if (data.similar.length > 0) {
    similarHtml = `<ol class="similar-list">${data.similar.map((p) =>
      `<li>${p.url ? `<a href="${esc(p.url)}" target="_blank" rel="noopener">${esc(p.label)}</a>` : esc(p.label)}` +
      ` <span class="small-note">distance ${fmt(p.distance, 2)}</span></li>`).join("")}</ol>
      <p class="small-note">Ranked by overall packing profile (the three features above) among a reference library of
      ${data.similar_library_size} proteins. The profile partly reflects protein size, so read matches as
      "similar overall packing and size", not as fold or family matches. Smaller distance = more similar.</p>`;
  } else {
    similarHtml = `<p class="small-note">${esc(data.similar_note || "No similar proteins to show.")}</p>`;
  }

  // 8. definitions
  const definitions = `<details class="definitions"><summary>How these labels are defined</summary><ul>
    <li><strong>Binding region</strong>: the top ${esc(s.settings.binding_top_percent)}% of residues by the combined binding score
        (average of the closeness rank and the polarity rank).</li>
    <li><strong>Hub</strong>: top 10% by contact degree. <strong>Bridge</strong>: top 10% by betweenness with lower-than-median clustering.
        (These two rules live in <code>graph_analysis.residue_roles</code>.)</li>
    <li>A residue that qualifies for several groups takes the first: binding region, then bridge, then hub.</li>
    <li>Everything is computed from predicted contacts and describes the graph. None of it is an experimental annotation.</li>
  </ul></details>`;

  container.innerHTML =
    section("Summary", summaryHtml) +
    section("Packing profile", fingerprintHtml) +
    section("Binding regions", regionsHtml) +
    section("Graph modules", modulesHtml) +
    section("Hubs and bridges", rolesHtml) +
    section("Top residues by binding score", topHtml) +
    section("Similar proteins", similarHtml) +
    definitions;
}
