# This module evaluates ESM-2's predicted contact probabilities against ProteinNet's ground-truth contact maps, correctly ignoring padded and uncontact positions

import torch

# For each protein in the batch, look only at its top (l_fraction * length) most confidently
# predicted contacts (excluding pairs close in sequence position, and pairs touching unresolved
# residues), and report what fraction of those top predictions are real contacts.
def top_l_precision(predicted_probs, true_contact_maps, lens, contact_mask, min_seq_sep=6, l_fraction=1.0):
  batch_size = predicted_probs.shape[0]
  precisions = []

  for b in range(batch_size):
    L = lens[b].item()
    probs = predicted_probs[b, :L, :L]
    true_map = true_contact_maps[b, :L, :L]
    valid_2d = contact_mask[b, :L, :L]  # already (i AND j resolved), precomputed

    i_idx, j_idx = torch.triu_indices(L, L, offset=min_seq_sep)
    valid_pair = valid_2d[i_idx, j_idx]
    i_idx = i_idx[valid_pair]
    j_idx = j_idx[valid_pair]

    if i_idx.numel() == 0: continue

    pair_probs = probs[i_idx, j_idx]
    pair_true = true_map[i_idx, j_idx]

    k = max(1, round(l_fraction * L))
    k = min(k, pair_probs.numel())

    top_k_indices = torch.topk(pair_probs, k).indices
    top_k_true = pair_true[top_k_indices]
    precision = top_k_true.sum() / k
    precisions.append(precision.item())

  return sum(precisions) / len(precisions) if precisions else 0.0

def top_k_precision_recall(predicted_probs, true_contact_maps, lens, contact_mask, min_seq_sep=6, l_fraction=1.0):
  precisions, recalls = [], []
  for b in range(predicted_probs.shape[0]):
    L = lens[b].item()
    i_idx, j_idx = torch.triu_indices(L, L, offset=min_seq_sep)
    valid = contact_mask[b, :L, :L][i_idx, j_idx]
    i_idx, j_idx = i_idx[valid], j_idx[valid]
    if i_idx.numel() == 0: continue

    pair_probs = predicted_probs[b, :L, :L][i_idx, j_idx]
    pair_true = true_contact_maps[b, :L, :L][i_idx, j_idx]
    total_true = pair_true.sum()
    if total_true == 0: continue

    k = min(max(1, round(l_fraction * L)), pair_probs.numel())
    hits = pair_true[torch.topk(pair_probs, k).indices].sum()
    precisions.append((hits / k).item())
    recalls.append((hits / total_true).item())

  return sum(precisions) / len(precisions), sum(recalls) / len(recalls)