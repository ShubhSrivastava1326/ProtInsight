# This module loads the pretrained ESM-2 model once and exposes a function to get predicted residue-residue contact maps for a tokenized batch

from transformers import EsmModel
import torch

# attn_implementation="eager" is required here: predict_contacts() needs raw
# attention weights, which the newer fast attention backends (sdpa/flash) don't expose.
MODEL_NAME = 'facebook/esm2_t30_150M_UR50D'
model = EsmModel.from_pretrained(MODEL_NAME, attn_implementation="eager")
model.eval()

# Takes ESM-2 tokenized input_ids and attention_mask (from esm_tokenizer.tokenize_batch) and returns predicted contact probabilities, shape (batch_size, seq_len, seq_len), already aligned to the real sequence length (special tokens stripped internally).
def predict_contacts(input_ids, attention_mask):
  with torch.no_grad(): return model.predict_contacts(input_ids, attention_mask)