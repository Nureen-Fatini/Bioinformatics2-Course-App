# Bioinformatics Course App

A Streamlit app that collects my Bioinformatics II work: two labs, Assignment 1 and the sequence matching lab.

## Pages

| Tab | What it does |
|---|---|
| Lab 1: Protein Data | Retrieves a protein record by ID and shows its length, composition, molecular weight and isoelectric point |
| Lab 2: Alignment | Global and local pairwise alignment with my own code, showing the score matrix and the backtrace path |
| Assignment: Conservation & Connectivity | Are well-connected proteins well conserved? (seed protein: GSK3B) |
| Lab: Sequence Matching | Matches sequencing reads to a genome with the naive and Boyer-Moore algorithms |

## Assignment 1: Conservation vs. Connectivity

- Takes a seed protein, gets its STRING partners (score of at least 0.7), and keeps the first 20 with reviewed UniProt entries in at least 3 of 8 species (human sequence of at most 1,000 residues).
- Builds a multiple sequence alignment for each of the 21 proteins with my own centre-star aligner (Needleman-Wunsch, match +2, mismatch -1, gap -2).
- Conservation per column is log2(20) minus the entropy, averaged over columns with at most 50% gaps.
- Builds the interaction network with NetworkX and calculates five centralities: degree, betweenness, closeness, eigenvector and PageRank.
- Compares conservation with each centrality using the Spearman correlation, with a scatter plot and a written interpretation.

## Sequence Matching lab

- Genome tab: downloads a genome from NCBI by accession, and shows its description, length and GC content.
- Matching tab: matches reads from a FASTQ file against the genome, both as they are and as their reverse complement, with Naive, Boyer-Moore or both.
- Report tab: shows counts, percentages, strands and execution times, and gives the results as a CSV download.

## Project structure

```
app.py                Main app (tabs)
lab1.py               Lab 1
lab2.py               Lab 2 (pairwise alignment)
assignment.py         Assignment 1 (retrieval, alignment, network, page)
precompute.py         Builds the alignments and conservation scores once
sequence_matching.py  Sequence matching lab
data/                 Saved results from STRING and UniProt (with retrieval date)
```

## Technologies

Python 3, Streamlit, NetworkX, Pandas, SciPy, Matplotlib, Requests, Biopython.

## How to run

1. Clone the repository:
   ```bash
   git clone https://github.com/Nureen-Fatini/Bioinformatics2-Course-App.git
   cd Bioinformatics2-Course-App
   ```
2. Install the packages:
   ```bash
   pip install -r requirements.txt
   ```
3. Start the app:
   ```bash
   streamlit run app.py
   ```

Assignment 1 reads the saved files in `data/`, so it works without internet. To rebuild the alignments, run `python precompute.py`. Lab 1 and the Genome tab of the sequence matching lab need internet to reach NCBI, and the Matching tab needs the reads file `lambda_sim_reads.fastq` from eLearning.