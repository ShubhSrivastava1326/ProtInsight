# Mutation-impact module for ProtInsight.
# Primary signal: ESM-2 masked log-likelihood ratio (LLR) of mutant vs wild-type residue.
# Secondary signals: change in predicted contacts and in residue-graph properties.

import re
import numpy as np
import networkx as nx
import torch
from scipy.stats import rankdata
from transformers import EsmForMaskedLM

import esm_model, esm_tokenizer, graph_builder

AAS = 'ACDEFGHIKLMNPQRSTVWY'
KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,
      'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}  # Kyte-Doolittle

MIN_LEN = 20          # practical lower bound: contact maps on tiny sequences aren't meaningful
MAX_LEN = 500         # CPU memory limit for contact prediction; raise on a GPU machine
MIN_SEP = 6           # same sequence-separation cutoff as the rest of the project
TOP_FRACTION = 1.5    # same graph density as the rest of the project
_MUT = re.compile(r'^([A-Z])(\d+)([A-Z])$')

_tok = esm_tokenizer.tokenizer
_mlm = None


def _get_mlm():
    # loaded on first use, so importing this module is fast and the web app starts quickly
    global _mlm
    if _mlm is None:
        _mlm = EsmForMaskedLM.from_pretrained(esm_model.MODEL_NAME)
        _mlm.eval()
    return _mlm


# ---------- input handling ----------

def validate_sequence(seq):
    seq = ''.join(seq.split()).upper()
    if not seq:
        raise ValueError("Sequence is empty")
    bad = sorted(set(seq) - set(AAS))
    if bad:
        raise ValueError(f"Unsupported characters: {', '.join(bad)} (only the 20 standard amino acids are accepted)")
    if not MIN_LEN <= len(seq) <= MAX_LEN:
        raise ValueError(f"Sequence length must be between {MIN_LEN} and {MAX_LEN} (got {len(seq)})")
    return seq


def parse_mutations(wt_seq, mutations):
    """mutations like ['A45G', 'L60D'] (1-based positions). Returns [(0-based pos, wt, mut)]."""
    if not mutations:
        raise ValueError("Give at least one mutation, e.g. A45G")
    parsed, seen = [], set()
    for m in mutations:
        hit = _MUT.match(m.strip().upper())
        if not hit:
            raise ValueError(f"'{m}' is not in the form A45G")
        wt, pos1, mut = hit.group(1), int(hit.group(2)), hit.group(3)
        if not 1 <= pos1 <= len(wt_seq):
            raise ValueError(f"{m}: position {pos1} is outside the sequence (length {len(wt_seq)})")
        if wt_seq[pos1 - 1] != wt:
            raise ValueError(f"{m}: the sequence has {wt_seq[pos1 - 1]} at position {pos1}")
        if mut not in AAS:
            raise ValueError(f"{m}: '{mut}' is not a standard amino acid")
        if mut == wt:
            raise ValueError(f"{m}: the mutant residue equals the wild type")
        if pos1 in seen:
            raise ValueError(f"position {pos1} appears more than once")
        seen.add(pos1)
        parsed.append((pos1 - 1, wt, mut))
    return parsed


# ---------- model calls ----------

@torch.no_grad()
def masked_logprobs(seq, pos):
    """Log-probability of each amino acid at 0-based `pos`, with that position masked."""
    enc = _tok(seq, return_tensors='pt')
    ids = enc['input_ids'].clone()
    ids[0, pos + 1] = _tok.mask_token_id                     # +1 because of the <cls> token
    logits = _get_mlm()(input_ids=ids, attention_mask=enc['attention_mask']).logits[0, pos + 1]
    logp = torch.log_softmax(logits, dim=-1)
    return {aa: logp[_tok.convert_tokens_to_ids(aa)].item() for aa in AAS}


@torch.no_grad()
def predict_probs_batch(seqs, chunk=4):
    """Contact probabilities for same-length sequences, in small chunks to bound memory."""
    out = []
    for k in range(0, len(seqs), chunk):
        enc = esm_tokenizer.tokenize_batch(seqs[k:k + chunk])
        out.extend(esm_model.predict_contacts(enc['input_ids'], enc['attention_mask']))
    return out


def predict_probs(seq):
    return predict_probs_batch([seq])[0]


# ---------- graph helpers ----------

def _far_pair_changes(P_wt, P_mut):
    L = P_wt.shape[0]
    i, j = torch.triu_indices(L, L, offset=MIN_SEP)
    return i, j, (P_mut - P_wt)[i, j]


def _deg_close(G):
    deg = {n: sum(1 for _, _, d in G.edges(n, data=True) if d['kind'] == 'contact') for n in G.nodes}
    return deg, nx.closeness_centrality(G, distance='distance')


def binding_percentiles(close, seq):
    """Percentile (1.0 = top) of the combined binding score: closeness + polarity, rank-averaged."""
    r1 = rankdata([close[i] for i in range(len(seq))])
    r2 = rankdata([-KD[a] for a in seq])
    return rankdata((r1 + r2) / 2) / len(seq)


# ---------- main entry points ----------

def mutation_impact(wt_seq, mutations, P_wt=None, with_graph=True):
    wt_seq = validate_sequence(wt_seq)
    muts = parse_mutations(wt_seq, mutations)

    s = list(wt_seq)
    for pos, _, mut in muts:
        s[pos] = mut
    mut_seq = ''.join(s)

    details, llr_total = [], 0.0
    for pos, wt, mut in muts:
        lp = masked_logprobs(wt_seq, pos)
        llr = lp[mut] - lp[wt]
        others = [lp[a] - lp[wt] for a in AAS if a not in (wt, mut)]
        details.append({
            'position': pos + 1, 'wt': wt, 'mut': mut,
            'llr': round(llr, 3),
            'wt_rank': 1 + sum(v > lp[wt] for v in lp.values()),   # 1 = the model's top choice at this site
            # share of the other 18 substitutions at this site that the model finds MORE plausible
            'disruptiveness_percentile': round(float(np.mean([llr < o for o in others])), 2),
            'hydrophobicity_change': round(KD[mut] - KD[wt], 2),
        })
        llr_total += llr

    P_wt = predict_probs(wt_seq) if P_wt is None else P_wt
    P_mut = predict_probs(mut_seq)
    i, j, dP = _far_pair_changes(P_wt, P_mut)
    top = torch.topk(dP.abs(), min(5, dP.numel())).indices

    result = {
        'mutant_sequence': mut_seq,
        # for several mutations the per-site LLRs are summed: an approximation that ignores interactions
        'llr_total': round(llr_total, 3),
        'per_mutation': details,
        'contact_shift': round(dP.abs().mean().item(), 5),     # mean |change in contact probability|, far-apart pairs
        'most_changed_pairs': [(int(i[t]) + 1, int(j[t]) + 1, round(dP[t].item(), 3)) for t in top],
    }

    if with_graph:
        G_wt = graph_builder.build_contact_graph(P_wt, wt_seq, top_fraction=TOP_FRACTION)
        G_mut = graph_builder.build_contact_graph(P_mut, mut_seq, top_fraction=TOP_FRACTION)
        deg_w, clo_w = _deg_close(G_wt)
        deg_m, clo_m = _deg_close(G_mut)
        pct = binding_percentiles(clo_w, wt_seq)
        sites = [p for p, _, _ in muts]
        result.update({
            'site_degree_change': {p + 1: int(deg_m[p] - deg_w[p]) for p in sites},
            'site_closeness_change': {p + 1: round(clo_m[p] - clo_w[p], 4) for p in sites},
            'mean_abs_degree_change': round(float(np.mean([abs(deg_m[n] - deg_w[n]) for n in G_wt.nodes])), 3),
            'site_binding_percentile': {p + 1: round(float(pct[p]), 2) for p in sites},
        })
    return result


def scan_position(wt_seq, pos1):
    """All 19 substitutions at one 1-based position, as (aa, LLR, contact_shift), most disruptive first."""
    wt_seq = validate_sequence(wt_seq)
    if not 1 <= pos1 <= len(wt_seq):
        raise ValueError(f"position {pos1} is outside the sequence (length {len(wt_seq)})")
    pos = pos1 - 1
    wt = wt_seq[pos]

    lp = masked_logprobs(wt_seq, pos)               # one language-model pass serves all 19 substitutions
    alts = [a for a in AAS if a != wt]
    P_wt = predict_probs(wt_seq)
    P_muts = predict_probs_batch([wt_seq[:pos] + a + wt_seq[pos + 1:] for a in alts])

    rows = []
    for a, P in zip(alts, P_muts):
        _, _, dP = _far_pair_changes(P_wt, P)
        rows.append((a, round(lp[a] - lp[wt], 3), round(dP.abs().mean().item(), 5)))
    return sorted(rows, key=lambda r: r[1])