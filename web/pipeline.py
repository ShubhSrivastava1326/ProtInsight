"""
pipeline.py - the bridge between the website and your science code in src/.

What changed since Step 1
-------------------------
Only ONE step is still a stub: predict_probs() (the contact predictor), which returns
simulated contact probabilities. EVERYTHING after it is real: it calls your own modules
(graph_builder, graph_analysis) and reshapes their results into JSON for the browser.

In Step 4 you replace predict_probs() with the real ESM-2 call. Nothing else changes.
"""

import json
import re
import sys
import zlib
from pathlib import Path

import numpy as np
import networkx as nx
import torch
from scipy.stats import rankdata

# web/ and src/ are sibling folders, so make src/ importable.
WEB_DIR = Path(__file__).resolve().parent
sys.path.append(str(WEB_DIR.parent / "src"))
import graph_builder     # build_contact_graph
import graph_analysis    # residue_properties, residue_roles, communities, fingerprint, ...

# ---------------------------------------------------------------- settings you can change
PIPELINE_NAME = "stub"                         # becomes "esm2" in Step 4
MODEL_LABEL = "Simulated contacts (demo mode)"  # becomes "ESM-2 150M" in Step 4

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"           # the 20 standard amino acids
MIN_LEN, MAX_LEN = 20, 500                     # keep in sync with app.js

TOP_FRACTION = 1.5     # contact edges = round(1.5 * L)  (chosen from the precision/recall sweep)
MIN_SEQ_SEP = 6        # graph_builder's default; recorded here only so the page can display it
BINDING_TOP = 0.90     # residues at/above this percentile of the binding score are shown as "binding region"
REGION_GAP = 2         # binding residues up to 2 positions apart are merged into one region
SAMPLE_ABOVE = 200     # above this length, betweenness is estimated from a sample (it is the slow measure)
BETWEENNESS_K = 100    # sample size for that estimate
SIMILAR_K = 5          # how many similar proteins to list

DATA_DIR = WEB_DIR / "data"    # copy fingerprint_reference.json + reference_fingerprints.json here

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2,
      "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}   # Kyte-Doolittle hydrophobicity


# ---------------------------------------------------------------- 1. input checking
def validate_sequence(raw):
    """Clean and check a sequence; raise ValueError with a readable message if it is bad.
    The browser checks the same rules for instant feedback, but the server must check again."""
    seq = "".join(raw.split()).upper()
    if not seq:
        raise ValueError("Sequence is empty.")
    bad = sorted(set(seq) - set(AMINO_ACIDS))
    if bad:
        raise ValueError("Unsupported characters: " + ", ".join(bad)
                         + ". Only the 20 standard amino-acid letters are accepted.")
    if not MIN_LEN <= len(seq) <= MAX_LEN:
        raise ValueError(f"Sequence length must be {MIN_LEN}-{MAX_LEN} residues (got {len(seq)}).")
    return seq


# ---------------------------------------------------------------- 2. the ONLY stub: contact probabilities
def predict_probs(seq):
    """STUB. Returns an (L x L) torch tensor of SIMULATED contact probabilities.
    It is deterministic (same sequence -> same map) and looks protein-like: a strong band along
    the diagonal plus a few short stripes pairing distant segments. It says NOTHING about real
    biology. Step 4 replaces this with the real ESM-2 call, which returns the same kind of tensor."""
    L = len(seq)
    rng = np.random.default_rng(zlib.crc32(seq.encode()))   # crc32, not hash(): hash() changes every run
    idx = np.arange(L)
    sep = np.abs(idx[:, None] - idx[None, :])

    P = rng.random((L, L)) * 0.03                           # faint background noise
    for s, strength in ((1, 0.95), (2, 0.85), (3, 0.7), (4, 0.5)):   # local backbone band
        band = sep == s
        P[band] = np.maximum(P[band], strength)

    for _ in range(max(3, L // 18)):                        # stripes pairing distant segments
        w = int(rng.integers(4, 9))
        a = int(rng.integers(0, max(1, L - w)))
        b = int(rng.integers(0, max(1, L - w)))
        if abs(a - b) < w + 8:
            continue
        anti = bool(rng.integers(0, 2))                     # antiparallel or parallel pairing
        for k in range(w):
            i = a + k
            j = (b + w - 1 - k) if anti else (b + k)
            strength = float(rng.uniform(0.55, 0.95))
            for d in (-1, 0, 1):                            # thicken the stripe a little
                if 0 <= j + d < L:
                    P[i, j + d] = max(P[i, j + d], strength * (0.6 if d else 1.0))

    P = np.maximum(P, P.T)
    np.fill_diagonal(P, 1.0)
    return torch.from_numpy(P.astype(np.float32))


# ---------------------------------------------------------------- 3. helpers
def binding_percentiles(closeness, seq):
    """Combined binding score = average of two ranks: closeness (centrality) and -KD (polarity).
    Returns an array (index = 0-based residue) where 1.0 means 'top of the ranking'."""
    L = len(seq)
    r_close = rankdata([closeness[i] for i in range(L)])
    r_polar = rankdata([-KD[a] for a in seq])
    return rankdata((r_close + r_polar) / 2) / L


def segments(positions, gap=1):
    """Group 0-based positions into runs: [3,4,5,9,10] -> [(3,5),(9,10)] when gap=1.
    A run continues while neighbours differ by at most `gap`."""
    runs = []
    for p in sorted(positions):
        if runs and p - runs[-1][1] <= gap:
            runs[-1][1] = p
        else:
            runs.append([p, p])
    return [(a, b) for a, b in runs]


def layout_positions(G):
    """2D positions for the graph picture (a force-directed layout), scaled into [-1, 1].
    Stronger edges pull their ends closer. seed=0 makes the picture reproducible."""
    pos = nx.spring_layout(G, weight="weight", seed=0, iterations=200)
    xy = np.array([pos[i] for i in range(G.number_of_nodes())])
    xy -= xy.mean(axis=0)
    return xy / max(np.abs(xy).max(), 1e-9)


_PDB_ID = re.compile(r"^\d+#(\w{4})_(\d+)_(\w+)$")
_reference_cache = {}


def load_reference():
    """Reads the 40-protein fingerprint library once. Returns (library, reference) or (None, None)."""
    if "value" not in _reference_cache:
        try:
            with open(DATA_DIR / "reference_fingerprints.json") as f:
                library = json.load(f)
            with open(DATA_DIR / "fingerprint_reference.json") as f:
                reference = json.load(f)
            _reference_cache["value"] = (library, reference)
        except FileNotFoundError:
            _reference_cache["value"] = (None, None)
    return _reference_cache["value"]


def describe_reference(pid):
    m = _PDB_ID.match(pid)
    if m:
        code = m.group(1).upper()
        return {"id": pid, "label": f"{code} chain {m.group(3)}", "url": f"https://www.rcsb.org/structure/{code}"}
    return {"id": pid, "label": pid, "url": None}


# ---------------------------------------------------------------- 4. the main function
def run_analysis(sequence, name):
    """Everything the results page needs for one protein, as a plain dict (it becomes JSON).
    Positions sent to the browser are 1-based (what a biologist expects); inside Python they are 0-based."""
    seq = validate_sequence(sequence)
    name = (name or "").strip()[:60] or "Untitled"
    L = len(seq)

    # --- contacts -> graph -> measures (your code, from src/)
    P = predict_probs(seq)
    G = graph_builder.build_contact_graph(P, seq, top_fraction=TOP_FRACTION)
    props = graph_analysis.residue_properties(G, betweenness_k=BETWEENNESS_K if L > SAMPLE_ABOVE else None)
    roles = graph_analysis.residue_roles(props)
    module_of, comms, modularity = graph_analysis.communities(G)
    binding = binding_percentiles(props["closeness"], seq)
    xy = layout_positions(G)

    # --- one record per residue
    nodes = []
    for i in range(L):
        role = roles[i] if roles[i] in ("hub", "bridge") else "other"   # "packed core" is not shown (not validated)
        nodes.append({
            "pos": i + 1, "aa": seq[i],
            "x": round(float(xy[i, 0]), 4), "y": round(float(xy[i, 1]), 4),
            "degree": int(props["degree"][i]),
            "closeness": round(float(props["closeness"][i]), 4),
            "betweenness": round(float(props["betweenness"][i]), 4),
            "binding_pct": round(float(binding[i]), 3),
            "role": role,
            "module": int(module_of[i]) + 1,
            # one colour group per residue; priority: binding region > hub > bridge > other
            "group": "binding" if binding[i] >= BINDING_TOP else role,
        })

    edges = [{"a": u + 1, "b": v + 1, "kind": d["kind"], "p": round(float(d["weight"]), 3)}
             for u, v, d in G.edges(data=True)]

    # --- binding regions: runs of top-scoring residues
    selected = [i for i in range(L) if binding[i] >= BINDING_TOP]
    regions = []
    for k, (a, b) in enumerate(segments(selected, gap=REGION_GAP), start=1):
        inside = [i for i in selected if a <= i <= b]
        regions.append({
            "label": f"B{k}", "start": a + 1, "end": b + 1,
            "n_top": len(inside),
            "mean_binding_pct": round(float(np.mean(binding[inside])), 3),
            "positions": list(range(a + 1, b + 2)),
        })

    # --- graph modules (communities are already sorted largest first)
    modules = []
    for k, members in enumerate(comms, start=1):
        members = sorted(members)
        modules.append({
            "module": k, "size": len(members),
            "segments": [[a + 1, b + 1] for a, b in segments(members, gap=1)],
            "mean_binding_pct": round(float(np.mean(binding[members])), 3),
        })

    # --- whole-protein fingerprint, compared with the reference library
    fp = graph_analysis.fingerprint(G, L=L)
    library, reference = load_reference()
    fingerprint_rows = []
    for f in graph_analysis.FEATURES:
        z = None
        if reference and f in reference:
            z = round((fp[f] - reference[f][0]) / (reference[f][1] + 1e-9), 2)
        fingerprint_rows.append({"feature": f, "value": round(float(fp[f]), 3), "z": z})

    similar, similar_note = [], ""
    if library is None:
        similar_note = "Reference library not found. Copy the two fingerprint JSON files into web/data/."
    else:
        try:
            query = "__query__"
            ids, D = graph_analysis.similarity_matrix({**library, query: fp}, ref=reference)
            for pid, dist in graph_analysis.nearest(ids, D, query, k=SIMILAR_K):
                similar.append({**describe_reference(pid), "distance": dist})
        except (KeyError, ValueError) as error:
            similar_note = f"Could not compute similarity: {error}"

    return {
        "pipeline": PIPELINE_NAME,
        "name": name,
        "sequence": seq,
        "length": L,
        "summary": {
            "length": L,
            "backbone_edges": L - 1,
            "contact_edges": sum(1 for e in edges if e["kind"] == "contact"),
            "n_modules": len(comms),
            "modularity": round(float(modularity), 3),
            "model": MODEL_LABEL,
            "settings": {"top_fraction": TOP_FRACTION, "min_seq_sep": MIN_SEQ_SEP,
                         "binding_top_percent": round((1 - BINDING_TOP) * 100)},
        },
        "fingerprint": fingerprint_rows,
        "nodes": nodes,
        "edges": edges,
        "contact_map": np.round(np.asarray(P, dtype=np.float32), 3).tolist(),
        "regions": regions,
        "modules": modules,
        "similar": similar,
        "similar_note": similar_note,
        "similar_library_size": len(library) if library else 0,
    }
