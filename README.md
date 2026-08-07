# ProtInsight: A Graph-based Protein Structural Reasoning System for AI-assisted Mutation Impact and Binding Region Analysis
## B.Tech. Mini Project

Dataset: ProteinNet

MiniProject flow:

Final goal: Sequence -> AI Model -> Predicted Contact Map -> Graph -> Mutation Impact / Binding Region Analysis / Structural Similarity

Phase 2: Generate Contact Maps
ProteinNet -> Tertiary Coordinates -> Distance Matrix -> Contact Map

Dataset exploration (1/8/26)
Made a jupyter notebook to understand and explore the ProteinNet dataset.
Made a parser to extract a protein out of the dataset

Protein structure backbone aka polypeptide chain: -(-N-RCa-CO-)n-
It is a chain of amino acids linked by peptide -CO-N- bonds
Structure of an amino acid:   NH2--RCaH--COOH

Important dataset facts and fields:

ID: Protein's name
Primary: Protein's amino acid sequence - string of letters
Evolutionary: Relevance of an amino acid in its sequential position after years of evolution. Float lies between [0,1].
Tertiary: 3D coordinates of protein's backbone atoms (in angstroms)
Mask: Confirmation of an amino acid's location in the protein structure [+/-]
These are extracted protein-wise as a dictionary using a parser

Tertiary field:
List of 3 strings having the 3D coordinates (in angstroms) of the backbone atoms in the protein. It contains 3 atoms per amino acid i.e- N, C(alpha), C(carbonyl), which form the polypeptide chain - (N-Ca-C)n. Since the 3 atoms are part of one amino acid, we wil use the coordinates of the central alpha carbon atom (which is connected to side chain also) for our project.
Tertiary field data is converted to alpha carbon 3D coordinates using a parser

Distance matrix was calculated by cdist() from scipy
Contact map was made with a standard distance threshold of 8 angstroms

Progress before training the AI model
ProteinNet -> protein dict -> Ca coordinates -> distance matrix -> contact map

Protein's primary structure i.e.- the amino acid sequence was integer encoded for the AI model (A-Y) -> (1-20), 0 for padding

Amino acid sequences differ in length so they need to padded before training the AI model. Similar sized proteins will be batched and padded accordingly to optimise computing speed and time. For this, a statistical analysis of the sequence lengths must be done on the different datasets.

Sequence statistical data for dataset: testing
total: 93
min: 68
max: 530
mean: 207
median: 173
95%ile: 416

training_30:
total: 10333
min: 20
max: 1733
mean: 200
median: 153
95%ile: 501

training_50:
total: 13024
min: 20
max: 1733
mean: 205
median: 159
95%ile: 495

training_100:
total: 34557
min: 20
max: 1733
mean: 204
median: 162
95%ile 486

validation:
total: 224
min: 20
max: 696
mean: 204
median: 174
95%ile: 490

The data loader for the neural network data_loader.py will have a:
Cleaned dataset - list of protein dictionaries
Bucket sampler - Buckets similar sized proteins
Collate function - Pads each protein in a bucket to match the length of the longest protein
Mask - Each protein will have its binary mask which will simply tell which positions have the actual amino acids and which positions are padded
This is called as dynamic padding.

ProteinDataset class inherits PyTorch's Dataset class. It converts the list of protein dictionaries as ProteinDataset objects which have attributes: id, sequence, contact_map, length (of sequence/protein) in PyTorch data types.
BucketSampler class inherits PyTorch's Sampler class. It splits the dataset into buckets of similar sized proteins' indices and returns them.
First it sorts the dataset with respect to sequence length, then groups similar sized proteins' indices together with a specified bucket size and finally shuffles the indices in each bucket.
Collate.py collates the proteins in a bucket by padding their sequences and contact maps to match the protein with the longest sequence. It adds a mask to tell which residues are actual amino acids or padding.

AI model
