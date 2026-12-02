// heatmap.js - draws the contact map, either continuous (probabilities) or binary (graph edges).

import { HEATMAP_SCALE } from "./config.js";

// 1 where the graph has an edge (backbone or contact), 0 elsewhere. Built from the edge list.
function binaryMatrix(data) {
  const n = data.length;
  const z = Array.from({ length: n }, () => new Array(n).fill(0));
  for (const edge of data.edges) {
    z[edge.a - 1][edge.b - 1] = 1;
    z[edge.b - 1][edge.a - 1] = 1;
  }
  return z;
}

export function drawContactMap(div, data, mode) {
  const binary = mode === "binary";
  const positions = Array.from({ length: data.length }, (_, i) => i + 1);

  const trace = {
    type: "heatmap",
    x: positions,
    y: positions,
    z: binary ? binaryMatrix(data) : data.contact_map,
    colorscale: HEATMAP_SCALE,
    zmin: 0,
    zmax: 1,
    showscale: !binary,
    colorbar: { title: { text: "probability" }, thickness: 12 },
    hovertemplate: binary
      ? "residue %{y} / residue %{x}<br>graph edge: %{z}<extra></extra>"
      : "residue %{y} / residue %{x}<br>probability: %{z:.3f}<extra></extra>",
  };

  const layout = {
    margin: { l: 55, r: 20, t: 10, b: 50 },
    xaxis: { title: { text: "residue position" }, constrain: "domain" },
    yaxis: { title: { text: "residue position" }, autorange: "reversed", scaleanchor: "x" },  // row 1 at the top
    paper_bgcolor: "#ffffff",
    plot_bgcolor: "#ffffff",
  };

  // react = draw, or update in place if already drawn (smooth when toggling)
  return Plotly.react(div, [trace], layout, { displaylogo: false, responsive: true });
}
