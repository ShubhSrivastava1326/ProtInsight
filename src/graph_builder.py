# This module builds a protein's contact graph based on ESM's contact probabilities

import networkx as nx
import torch

def build_contact_graph(probs, seq, top_fraction=1.5, min_seq_sep=6):
    L = len(seq)
    G = nx.Graph()
    for i, aa in enumerate(seq):
        G.add_node(i, aa=aa)

    # backbone edges: consecutive residues are always bonded
    for i in range(L - 1):
        G.add_edge(i, i + 1, weight=1.0, distance=1.0, kind='backbone')

    # contact edges: top-L most confident far-apart pairs
    i_idx, j_idx = torch.triu_indices(L, L, offset=min_seq_sep)
    pair_probs = probs[:L, :L][i_idx, j_idx]
    k = min(max(1, round(top_fraction * L)), pair_probs.numel())
    top = torch.topk(pair_probs, k).indices
    for t in top:
        i, j = i_idx[t].item(), j_idx[t].item()
        p = pair_probs[t].item()
        G.add_edge(i, j, weight=p, distance=1.0 / max(p, 1e-6), kind='contact')
    return G