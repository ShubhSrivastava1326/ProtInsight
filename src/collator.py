# This module takes the data batches from BucketSampler and pads the sequence and contact maps of every protein in the batch to match the max length of sequence and contact map in the batch.
# The padded data is sent to the neural network to train the AI model

import torch
from torch.nn.functional import pad
from protein_dataset import ProteinDataset

def collate(batch: list):

  max_len = max(protein['length'] for protein in batch)
  padded_sequences = []
  padded_masks = []
  padded_contact_maps = []

  for protein in batch:

    padding_len = max_len - protein['length']
    unpadded_mask = torch.ones(protein['length'], dtype = torch.long)

    padded_sequences.append(pad(protein['sequence'], (0, padding_len)))
    padded_masks.append(pad(unpadded_mask, (0, padding_len)))
    padded_contact_maps.append(pad(protein['contact_map'], (0, padding_len, 0, padding_len)))
  
  collated_batch = {
    'ids' : [protein['id'] for protein in batch],
    'sequences' : torch.stack(padded_sequences),
    'contact_maps' : torch.stack(padded_contact_maps),
    'masks' : torch.stack(padded_masks),
    'lengths' : torch.tensor([protein['length'] for protein in batch], dtype = torch.long)
  }
  return collated_batch