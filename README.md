# ProtInsight: A Graph-based Protein Structural Reasoning System for AI-assisted Mutation Impact and Binding Region Analysis
## B.Tech. Mini Project

Dataset: ProteinNet

MiniProject flow:

Final goal: Sequence -> AI Model -> Predicted Contact Map -> Graph -> Mutation Impact / Binding Region Analysis / Structural Similarity

Phase 2: Generate Contact Maps
ProteinNet -> Tertiary Coordinates -> Distance Matrix -> Contact Map

Dataset exploration (1/8/26)
Made a jupyter notebook to understand and explore the ProteinNet dataset.
Made a parser to extract raw protein data out of a dataset.

Protein structure backbone aka polypeptide chain: -(-N-RCa-CO-)n-
It is a chain of amino acids linked by peptide -CO-N- bonds
Structure of an amino acid:   NH2--RCaH--COOH

Important dataset facts and fields:

ID: Protein's name
Primary: Protein's amino acid sequence - string of letters
Evolutionary: Relevance of an amino acid in its sequential position after years of evolution. Float lies between [0,1].
Tertiary: 3D coordinates of protein's backbone atoms (in picometres)
Mask: Confirmation of an amino acid's location in the protein structure [+/-]
These are extracted protein-wise as a dictionary using a parser

Tertiary field:
List of 3 strings having the 3D coordinates (in picometres) of the backbone atoms in the protein. It contains 3 atoms per amino acid i.e- N, C(alpha), C(carbonyl), which form the polypeptide chain - (N-Ca-C)n. Since the 3 atoms are part of one amino acid, we wil use the coordinates of the central alpha carbon atom (which is connected to side chain also) for our project.
Tertiary field data is converted to alpha carbon 3D coordinates using a parser.

Distance matrix was calculated by cdist() from scipy
Contact map was made with a standard distance threshold of 8 angstroms

Protein's primary structure i.e.- the amino acid sequence was integer encoded (A-Y) -> (1-20), 0 for padding
Protein Structure will be predicted by Meta's Evolutionary Scale Model (ESM). It has its own padding conventions.
ESM Models:
esm2_t12_35M_UR50D
esm2_t30_150M_UR50D
esm2_t33_650M_UR50D
esm2_t36_3B_UR50D

Amino acid sequences differ in length so they need to padded before giving it to ESM. Similar sized proteins will be batched and padded accordingly to optimise computing speed and time. For this, a statistical analysis of the sequence lengths must be done on the different datasets.

Sequence statistical data for dataset: (Name, Total proteins, Min, Max, Mean, Median, 95th %ile length)
testing,      93,    68, 530,  207, 173, 416
training_30,  10333, 20, 1733, 200, 153, 501
training_50,  13024, 20, 1733, 205, 159, 495
training_100, 34557, 20, 1733, 204, 162, 486
validation,   224,   20, 696,  204, 174, 490

Raw protein data dictionary will be converted to ProteinDataset object which will have PyTorch data types:
id, len, seq, seq_int, contact_map, contact_mask

Data preprocessing pipeline:
ProteinNet text data --dataset_parser--> raw_proteins dict --protein_dataset--> PyTorch ProteinDataset --bucket_sampler--> ProteinDataset bucketed into batches of similar sized proteins --collator--> Every protein is padded to match the longest protein in its batch (final)

Masks: Each protein will have 2 binary masks - contact_mask and padding_mask
contact_mask: 2D mask made by the cross product of the sequence mask in the dataset. It tells which amino acid contacts are not confirmed.
padding_mask: It tells that which amino acid positions/contacts are pads and not real.
mask: The product of contact_mask and padding_mask. It tells us the real contacts useful for analyses.

Avg. connections per residue at different separations:
2-5: 4.17
6-11: 0.52
12-23: 0.65
24+ : 2.3    6+ : 3.47

ESM2 35M Precision tests:
testing: 1 - 33.1%, 0.5 - 42.91%, 0.2 - 53.53%     (Top-L)
validation: 1 - 31.69%, 0.5 - 39.75%, 0.2 - 48.46%
top-1.0L: precision 0.331, recall 0.232
top-1.5L: precision 0.276, recall 0.288
top-2.0L: precision 0.240, recall 0.330
top-3.0L: precision 0.194, recall 0.396

ESM 150M Precision tests:
testing: 1 - 44.31%, 0.5 - 54.62%, 0.2 - 65.24% (Top-L)
top-1.0L: precision 0.443, recall 0.307
top-1.5L: precision 0.373, recall 0.382
top-2.0L: precision 0.326, recall 0.442
top-3.0L: precision 0.260, recall 0.524

Steps to run the website:
1. Open ProtInsight directory in terminal
2. python -m venv .venv
3. .venv/Scripts/Activate
4. python -m uvicorn main:app --reload --app-dir web
5. If WinError 10013:  Stop-Process -Id (Get-NetTCPConnection -LocalPort 8000).OwningProcess -Force
6. (Step 4) then website is ready to open at 127.0.0.1:8000