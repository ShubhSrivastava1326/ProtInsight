# This module converts the list of protein dictionaries to ProteinDataset objects which inherit PyTorch's Dataset class.
# Each sample has attributes in PyTorch data types

import torch
from torch.utils.data import Dataset
class ProteinDataset(Dataset):

  def __init__(self, proteins: list):
    self.proteins = proteins

  def __len__(self):
    return len(self.proteins)

  def __getitem__(self, idx):
    protein = self.proteins[idx]
    sample = {
      'id' : protein['id'],
      'len' : protein['len'],
      'seq' : protein['seq'],
      'seq_int' : torch.tensor(protein['seq_int'], dtype = torch.long),
      'contact_map' : torch.tensor(protein['contact_map'], dtype = torch.float32),
      'contact_mask': torch.tensor(protein['contact_mask'], dtype=torch.bool),
    }
    return sample