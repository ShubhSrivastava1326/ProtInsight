# This module will contain all functions to encode and decode amino acid sequences for the AI model

# 1 letter code for 20 amino acids, BJOUXZ don't correspond to any amino acid, 0 is the code for padding
AMINOACIDS = 'ACDEFGHIKLMNPQRSTVWY'

# Dictionaries for amino acid to integer code and vice versa
aa_to_index = { aa: i+1 for i, aa in enumerate(AMINOACIDS) }
index_to_aa = { i: aa for aa, i in aa_to_index.items() }

# Encodes amino acid sequence to a list of integer codes
def encode_sequence(sequence) : return [aa_to_index[aa] for aa in sequence]

# Decodes integer code list of an amino acid to its letter sequence
def decode_sequence(sequence) : return ''.join(index_to_aa[i] for i in sequence)