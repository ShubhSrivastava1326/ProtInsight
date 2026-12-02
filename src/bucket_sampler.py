# This module takes the dataset from ProteinDataset, splits it into various buckets of proteins having similar length and then returns these buckets.

'''from torch.utils.data import Sampler
from protein_dataset import ProteinDataset
import random

class BucketSampler(Sampler):

  def __init__(self, dataset: ProteinDataset, batch_size):
    self.dataset = dataset
    self.batch_size = batch_size

  def __iter__(self):
    index_lengths = [(i, self.dataset[i]['len']) for i in range(len(self.dataset))]
    index_lengths.sort(key = lambda x: x[1])
    indices = [i for i, _ in index_lengths]
    batches = [indices[i:i+self.batch_size] for i in range(0, len(indices), self.batch_size)]
    random.shuffle(batches)
    for batch in batches: yield batch

  def __len__(self): return -(len(self.dataset)//-self.batch_size)'''

from torch.utils.data import Sampler
import random

class BucketSampler(Sampler):

  def __init__(self, dataset, batch_size, max_pairs=None):
    self.dataset = dataset
    # read lengths straight from the raw dicts (avoids building N×N tensors just to get a length)
    lengths = sorted((len(p['seq']), i) for i, p in enumerate(dataset.proteins))

    self.batches = []
    batch = []
    for length, i in lengths:
      # lengths ascend, so `length` is the longest protein in the batch once i is added
      too_many = len(batch) + 1 > batch_size
      too_big = max_pairs is not None and (len(batch) + 1) * length ** 2 > max_pairs
      if batch and (too_many or too_big):
        self.batches.append(batch)
        batch = []
      batch.append(i)
    if batch: self.batches.append(batch)

  def __iter__(self):
    batches = self.batches[:]
    random.shuffle(batches)
    yield from batches

  def __len__(self):
    return len(self.batches)