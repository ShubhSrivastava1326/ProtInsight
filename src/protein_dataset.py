# This module converts the list of protein dictionaries to ProteinDataset objects which inherit PyTorch's Dataset class.
# Each sample has attributes in PyTorch data types

import torch
from torch.utils.data import Dataset
import aminoacid as aa

class ProteinDataset(Dataset):

  def __init__(self, proteins: list):
    self.proteins = proteins

  def __len__(self):
    return len(self.proteins)

  def __getitem__(self, idx):
    protein = self.proteins[idx]
    sample = {
      'id' : protein['id'],
      'sequence' : torch.tensor(protein['sequence'], dtype = torch.long),
      'contact_map' : torch.tensor(protein['contact_map'], dtype = torch.float32),
      'length' : len(protein['sequence'])
    }
    return sample