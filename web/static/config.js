// config.js - settings you may want to tweak, all in one place.

// Colour-coded residue groups. `key` must match the "group" values sent by pipeline.py.
// Order = legend order. Nodes are drawn in REVERSE order, so the first group ends up on top.
export const CATEGORIES = [
  { key: "binding", label: "Binding region", colour: "#c8102e", size: 12,
    note: "Top-scoring residues on the combined binding score (closeness + polarity)" },
  { key: "hub", label: "Hub", colour: "#1f3a5f", size: 10,
    note: "Many long-range contacts: a candidate packed-core position" },
  { key: "bridge", label: "Bridge", colour: "#e08a00", size: 10,
    note: "Lies on many shortest paths between parts of the structure" },
  { key: "other", label: "Other residue", colour: "#c9bfc1", size: 8,
    note: "No special role detected" },
];

// How the lines in the graph look.
export const EDGE_STYLE = {
  backbone: { colour: "#b7abae", width: 1.2, opacity: 0.8 },
  contact:  { colour: "#c8102e", width: 1,   opacity: 0.35 },
};

// Letter labels appear on every node once roughly this many nodes are in view.
// (Small proteins therefore show labels almost immediately, big ones only after zooming in.)
export const MAX_LABELS_IN_VIEW = 60;

// Contact-map colours: white (0) to red (1).
export const HEATMAP_SCALE = [[0, "#ffffff"], [1, "#c8102e"]];

// Plain-language names for the fingerprint features.
export const FEATURE_INFO = {
  frac_long_range: {
    label: "Long-range contact share",
    meaning: "Share of contacts between residues 24 or more positions apart in the sequence",
  },
  modularity: {
    label: "Modularity",
    meaning: "How cleanly the residue graph splits into groups (graph modules)",
  },
  std_contact_degree: {
    label: "Contact spread",
    meaning: "How unevenly long-range contacts are spread over residues (higher = a few hubs)",
  },
};

// Small helpers used by several files.
export function esc(value) {            // makes text safe to put inside HTML (stops injected tags)
  return String(value).replace(/[&<>"']/g, (c) =>
    ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
}
export function fmt(number, digits = 2) {
  return Number(number).toFixed(digits);
}
