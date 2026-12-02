import numpy as np
import networkx as nx
from scipy.stats import rankdata
import random

def residue_metrics(G):
    contact_degree = {n: sum(1 for _, _, d in G.edges(n, data=True) if d['kind'] == 'contact') for n in G.nodes}
    betweenness = nx.betweenness_centrality(G, weight='distance')
    clustering = nx.clustering(G)
    return contact_degree, betweenness, clustering

def top_residues(G, metric, k=10):
    ranked = sorted(metric.items(), key=lambda kv: kv[1], reverse=True)[:k]
    return [(i, G.nodes[i]['aa'], round(v, 3)) for i, v in ranked]

def build_true_graph(contact_map, contact_mask, seq, min_seq_sep=6):
    L = len(seq)
    resolved = contact_mask.diagonal()
    G = nx.Graph()
    for i in range(L):
        if resolved[i]: G.add_node(i, aa=seq[i])
    for i in range(L - 1):
        if resolved[i] and resolved[i + 1]: G.add_edge(i, i + 1, weight=1.0, distance=1.0, kind='backbone')
    for i in range(L):
        for j in range(i + min_seq_sep, L):
            if contact_mask[i, j] and contact_map[i, j] == 1: G.add_edge(i, j, weight=1.0, distance=1.0, kind='contact')
    return G

def build_random_graph(seq, n_contacts, min_seq_sep=6, seed=0):
    rng = random.Random(seed)
    L = len(seq)
    G = nx.Graph()
    for i, aa in enumerate(seq): G.add_node(i, aa=aa)
    for i in range(L - 1): G.add_edge(i, i + 1, weight=1.0, distance=1.0, kind='backbone')
    pairs = [(i, j) for i in range(L) for j in range(i + min_seq_sep, L)]
    for i, j in rng.sample(pairs, min(n_contacts, len(pairs))): G.add_edge(i, j, weight=1.0, distance=1.0, kind='contact')
    return G

# Rank percentile within one protein: 1.0 = highest score
def pct(scores):
    nodes = list(scores)
    return dict(zip(nodes, rankdata([scores[n] for n in nodes]) / len(nodes)))

def contact_degree(G):
    return {n: sum(1 for _, _, d in G.edges(n, data=True) if d['kind'] == 'contact') for n in G.nodes}

def residue_properties(G, betweenness_k=None):
    # betweenness_k=100 samples 100 source nodes: much faster on long proteins, slightly approximate
    k = None if betweenness_k is None else min(betweenness_k, len(G))
    return {
        'degree': contact_degree(G),
        'clustering': nx.clustering(G),                       # unweighted
        'closeness': nx.closeness_centrality(G, distance='distance'),
        'betweenness': nx.betweenness_centrality(G, k=k, weight='distance', seed=0),
    }

# Descriptive labels for the UI. The thresholds are display choices, not validated predictions
def residue_roles(props):
    d, c, b = pct(props['degree']), pct(props['clustering']), pct(props['betweenness'])
    roles = {}
    for i in d:
        if b[i] >= 0.9 and c[i] <= 0.5: roles[i] = 'bridge'          # on many shortest paths, low local packing
        elif d[i] >= 0.9:               roles[i] = 'hub'             # many long-range contacts
        elif c[i] >= 0.9 and d[i] >= 0.5: roles[i] = 'packed core'   # neighbours contact each other
        else:                           roles[i] = 'other'
    return roles

def communities(G, seed=0):
    comms = sorted(nx.community.louvain_communities(G, weight='weight', seed=seed), key=len, reverse=True)
    module_of = {n: k for k, c in enumerate(comms) for n in c}
    return module_of, comms, nx.community.modularity(G, comms, weight='weight')

# binding_pct: per-residue percentile of the combined binding score, e.g. mutation._binding_percentiles(...)
def module_summary(comms, binding_pct, mutated_positions=()):
    return [{'module': k, 'size': len(c),
             'span': (min(c) + 1, max(c) + 1),                       # 1-based residue range
             'mean_binding_percentile': round(float(np.mean([binding_pct[i] for i in c])), 2),
             'contains_mutation': any(p in c for p in mutated_positions)}
            for k, c in enumerate(comms)]

# modules_per_100_residues was dropped: it gave the same value for predicted and random graphs
FEATURES = ['std_contact_degree', 'mean_clustering', 'relative_contact_order',
            'frac_long_range', 'modularity']

def fingerprint(G, L=None):
    """Whole-protein descriptors of a residue graph. Pass L = the full sequence length
    (needed for the true-structure graph, which only contains resolved residues)."""
    L = L if L is not None else G.number_of_nodes()
    seps = np.array([abs(u - v) for u, v, d in G.edges(data=True) if d['kind'] == 'contact'])
    _, comms, mod = communities(G)
    return {
        'std_contact_degree': float(np.std(list(contact_degree(G).values()))),
        'mean_clustering': float(np.mean(list(nx.clustering(G).values()))),
        'relative_contact_order': float((seps / L).mean()) if len(seps) else 0.0,   # mean sequence separation / length
        'frac_long_range': float((seps >= 24).mean()) if len(seps) else 0.0,
        'modularity': float(mod),
        'modules_per_100_residues': 100 * len(comms) / L,       # kept in the output, not used in FEATURES
    }

FEATURES = ['frac_long_range', 'modularity', 'std_contact_degree']

def similarity_matrix(fps, ref=None):
    """ref: {feature: [mean, std]} saved from the reference set, so a new protein is
    scored against the dataset and not against itself."""
    ids = list(fps)
    X = np.array([[fps[i][f] for f in FEATURES] for i in ids])
    if ref is None:
        mu, sd = X.mean(0), X.std(0)
    else:
        mu = np.array([ref[f][0] for f in FEATURES])
        sd = np.array([ref[f][1] for f in FEATURES])
    Z = (X - mu) / (sd + 1e-9)
    return ids, np.linalg.norm(Z[:, None] - Z[None], axis=2)

def nearest(ids, D, query_id, k=5):
    q = ids.index(query_id)
    order = np.argsort(D[q])
    return [(ids[j], round(float(D[q, j]), 2)) for j in order if j != q][:k]