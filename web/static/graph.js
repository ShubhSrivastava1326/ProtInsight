// graph.js - draws the residue graph with Plotly and gives back zoom controls.

import { CATEGORIES, EDGE_STYLE, MAX_LABELS_IN_VIEW, fmt } from "./config.js";

// One Plotly "trace" holding every edge of one kind. null entries break the line between edges.
function edgeTrace(edges, byPos, kind) {
  const x = [];
  const y = [];
  for (const edge of edges) {
    if (edge.kind !== kind) continue;
    const a = byPos.get(edge.a);
    const b = byPos.get(edge.b);
    x.push(a.x, b.x, null);
    y.push(a.y, b.y, null);
  }
  const style = EDGE_STYLE[kind];
  return {
    type: "scatter", mode: "lines", x, y,
    hoverinfo: "skip",                       // edges give no hover box
    line: { color: style.colour, width: style.width },
    opacity: style.opacity,
    showlegend: false,
  };
}

// The text shown when you hover over a node (Plotly allows <b> and <br>).
function tooltip(node, label) {
  return `<b>${node.aa}${node.pos}</b>  ${label}<br>` +
    `Contact degree: ${node.degree}<br>` +
    `Closeness: ${fmt(node.closeness, 3)}<br>` +
    `Betweenness: ${fmt(node.betweenness, 3)}<br>` +
    `Binding-score percentile: ${fmt(node.binding_pct * 100, 0)}<br>` +
    `Graph module: ${node.module}`;
}

export async function drawGraph(div, data) {
  const byPos = new Map(data.nodes.map((n) => [n.pos, n]));

  // Traces: backbone lines, contact lines, then one node trace per colour group.
  const traces = [edgeTrace(data.edges, byPos, "backbone"), edgeTrace(data.edges, byPos, "contact")];
  const nodeTraceIndex = {};                 // group key -> index of its trace
  for (const category of [...CATEGORIES].reverse()) {
    const nodes = data.nodes.filter((n) => n.group === category.key);
    nodeTraceIndex[category.key] = traces.length;
    traces.push({
      type: "scatter",
      // Binding-region residues are always labelled; the others get labels when you zoom in.
      mode: category.key === "binding" ? "markers+text" : "markers",
      x: nodes.map((n) => n.x),
      y: nodes.map((n) => n.y),
      text: nodes.map((n) => `${n.aa}${n.pos}`),                       // the label drawn on the graph
      hovertext: nodes.map((n) => tooltip(n, category.label)),         // the hover box
      hoverinfo: "text",
      textposition: "top center",
      textfont: { size: 10, color: "#22181a" },
      marker: { size: category.size, color: category.colour, line: { width: 1, color: "#ffffff" } },
      showlegend: false,                                               // we draw our own legend
    });
  }

  const layout = {
    margin: { l: 10, r: 10, t: 10, b: 10 },
    xaxis: { visible: false },
    yaxis: { visible: false, scaleanchor: "x" },                       // equal scaling: no stretched picture
    hovermode: "closest",
    dragmode: "pan",
    showlegend: false,
    paper_bgcolor: "#ffffff",
    plot_bgcolor: "#ffffff",
  };
  const config = { scrollZoom: true, displaylogo: false, responsive: true,
                   modeBarButtonsToRemove: ["select2d", "lasso2d"] };

  await Plotly.newPlot(div, traces, layout, config);

  // Show every letter label only when zoomed in (otherwise hundreds of labels overlap).
  const xs = data.nodes.map((n) => n.x);
  const fullWidth = Math.max(...xs) - Math.min(...xs) || 1;
  // Nodes in view ~ (visible share of the width)^2 x all nodes, so labels switch on at this share:
  const labelFraction = Math.min(0.8, Math.sqrt(MAX_LABELS_IN_VIEW / data.nodes.length));
  const otherTraces = Object.entries(nodeTraceIndex).filter(([key]) => key !== "binding").map(([, i]) => i);

  if (div.removeAllListeners) div.removeAllListeners("plotly_relayout");
  div.on("plotly_relayout", (event) => {
    const lo = event["xaxis.range[0]"] ?? (event["xaxis.range"] && event["xaxis.range"][0]);
    const hi = event["xaxis.range[1]"] ?? (event["xaxis.range"] && event["xaxis.range"][1]);
    let zoomedIn;
    if (lo !== undefined && hi !== undefined) zoomedIn = (hi - lo) < fullWidth * labelFraction;
    else if (event["xaxis.autorange"]) zoomedIn = false;
    else return;                                                       // some other kind of change
    Plotly.restyle(div, { mode: zoomedIn ? "markers+text" : "markers" }, otherTraces);
  });

  return {
    // Jump the view to a set of residues (1-based positions), keeping some surroundings in view.
    zoomTo(positions) {
      const points = positions.map((p) => byPos.get(p)).filter(Boolean);
      if (points.length === 0) return;
      const px = points.map((p) => p.x);
      const py = points.map((p) => p.y);
      const centreX = (Math.min(...px) + Math.max(...px)) / 2;
      const centreY = (Math.min(...py) + Math.max(...py)) / 2;
      const extent = Math.max(Math.max(...px) - Math.min(...px), Math.max(...py) - Math.min(...py));
      const half = Math.max(extent * 0.75, 0.25);       // window = at least 1.5x the region, never narrower than 0.5
      Plotly.relayout(div, {
        "xaxis.range": [centreX - half, centreX + half],
        "yaxis.range": [centreY - half, centreY + half],
      });
    },
    reset() {
      Plotly.relayout(div, { "xaxis.autorange": true, "yaxis.autorange": true });
    },
  };
}
