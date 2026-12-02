# This module takes the data batches from BucketSampler and pads the sequence and contact maps of every protein in the batch to match the max len of sequence and contact map in the batch.
# The padded data is sent to the neural network to train the AI model

import numpy as np
import torch
from torch.nn.functional import pad
import esm_tokenizer

def collate(batch: list):

  max_len = max(protein['len'] for protein in batch)
  padded_sequences = []
  padded_masks = []
  padded_contact_maps = []
  padded_contact_masks = []

  for protein in batch:

    padding_len = max_len - protein['len']
    unpadded_mask = torch.ones(protein['len'], dtype = torch.long)
    unpadded_mask = torch.tensor(np.outer(unpadded_mask, unpadded_mask), dtype=torch.long)

    padded_sequences.append(pad(protein['seq_int'], (0, padding_len)))
    padded_masks.append(pad(unpadded_mask, (0, padding_len, 0, padding_len)))
    padded_contact_maps.append(pad(protein['contact_map'], (0, padding_len, 0, padding_len)))
    padded_contact_masks.append(pad(protein['contact_mask'], (0, padding_len, 0, padding_len)))
  
  # ESM-2 tokenization: pass the raw strings straight to the tokenizer wrapper which handles its own padding internally.
  seqs = [protein['seq'] for protein in batch]
  esm_encoded = esm_tokenizer.tokenize_batch(seqs)

  collated_batch = {
    'ids' : [protein['id'] for protein in batch],
    'lens' : torch.tensor([protein['len'] for protein in batch], dtype = torch.long),
    'seqs_int' : torch.stack(padded_sequences),
    'contact_maps' : torch.stack(padded_contact_maps),
    'esm_input_ids' : esm_encoded['input_ids'],
    'esm_attention_masks' : esm_encoded['attention_mask'],
    'contact_masks' : torch.stack(padded_contact_masks),
    'padding_masks' : torch.stack(padded_masks)
  }
  return collated_batch