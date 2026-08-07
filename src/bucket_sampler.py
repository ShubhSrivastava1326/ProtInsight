# This module takes the dataset from ProteinDataset, splits it into various buckets of proteins having similar length and then returns these buckets.

from torch.utils.data import Sampler
from protein_dataset import ProteinDataset
import random

class BucketSampler(Sampler):

  def __init__(self, dataset: ProteinDataset, batch_size):
    self.dataset = dataset
    self.batch_size = batch_size

  def __iter__(self):
    index_lengths = [(i, self.dataset[i]['length']) for i in range(len(self.dataset))]
    index_lengths.sort(key = lambda x: x[1])
    indices = [i for i, _ in index_lengths]
    batches = [indices[i:i+self.batch_size] for i in range(0, len(indices), self.batch_size)]
    random.shuffle(batches)
    for batch in batches: yield batch

  def __len__(self):
    return -(len(self.dataset)//-self.batch_size)