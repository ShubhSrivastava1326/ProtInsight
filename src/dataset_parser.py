''' ProteinNet data set parser: Extracts a protein's data from the data set and returns it as a dictionary.
ProteinNet data set has the following tags:
ID: Protein's name
Primary: Protein's amino acid sequence - string of letters
Evolutionary: Relevance of an amino acid in its sequential position after years of evolution. Float lies between [0,1]. (not parsed)
Tertiary: 3D co-ordinates of the protein's backbone atoms
Mask: Confirmation of an amino acid's location in the protein structure [+/-] (not parsed) '''

from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
import aminoacid as aa

# Parses n proteins
def get_proteins(file_path, n):

  with open(file_path, "r") as file:
    lines = [Line.strip() for Line in file.readlines()]

  proteins = []
  protein = {}
  for i, line in enumerate(lines):
    match line:
      case '[ID]': protein['id'] = lines[i+1]
      
      case '[PRIMARY]':
        protein['seq'] = lines[i+1]
        protein['seq_int'] = aa.encode_sequence(lines[i+1])
        protein['len'] = len(protein['seq'])
      
      case '[TERTIARY]':
        tertiary = lines[i+1:i+4]

        # 3D coordinates (in angstroms) of the alpha carbon atoms
        x_coords = np.array(list(map(float, tertiary[0].split())))
        y_coords = np.array(list(map(float, tertiary[1].split())))
        z_coords = np.array(list(map(float, tertiary[2].split())))
        ca_coords = np.column_stack((x_coords[1::3], y_coords[1::3], z_coords[1::3])) / 100  # Picometers to Angstroms

        # Distance matrix (in angstroms) between the alpha carbon atoms
        distance_matrix = cdist(ca_coords, ca_coords, metric='euclidean')

        # Contact map of using its distance matrix with a given distance threshold in angstroms
        # 0 for pair not in contact, 1 for in contact, standard threshold is 8 angstroms
        distance_threshold = 8
        protein['contact_map'] = (distance_matrix <= distance_threshold).astype(int)

      case '[MASK]':
        mask = [c == '+' for c in lines[i+1]]
        protein['contact_mask'] = np.outer(mask, mask)
      
      #case "[EVOLUTIONARY]":
        #protein["evolutionary"] = lines[i+1:i+22]
      
      case '':
        proteins.append(protein)
        protein = {}
        if n != 'all':
          if len(proteins) == n: return proteins

  return proteins