# This module wraps the ESM-2 tokenizer so other files can convert raw amino-acid sequences into ESM-2's token format without repeatedly reloading the tokenizer

''' Takes a list of raw amino-acid strings (e.g. ["MKTLAV", "GVAK"]) and returns a dictionary of padded PyTorch tensors ready for ESM-2:
    - input_ids: token ids, shape (batch_size, max_len_in_batch)
    - attention_mask: 1 for real tokens, 0 for padding, same shape
  Note: max_len_in_batch already includes the <cls> and <eos> tokens ESM-2 adds. '''

from transformers import AutoTokenizer
MODEL_NAME = 'facebook/esm2_t30_150M_UR50D'
tokenizer = AutoTokenizer.from_pretrained(MODEL_NAME)
def tokenize_batch(raw_sequences: list): return tokenizer(raw_sequences, padding=True, return_tensors='pt')