# Conservation vs. Connectivity Analysis

## Overview
Are well-connected proteins well conserved? This web application explores the relationship between a protein's topological importance (connectivity) within a Protein-Protein Interaction (PPI) network and its evolutionary conservation across different species. 

The app retrieves PPI data for a seed protein, computes various centrality measures, analyzes multiple sequence alignments, and performs statistical correlations to determine if "hub" proteins are more conserved than poorly connected ones.

## Key Features
*   **PPI Data Retrieval:** Dynamically fetch interaction networks for a given seed protein (e.g., GSK3B).
*   **Network Visualization:** Interactive graph displaying nodes (proteins) and edges (interactions).
*   **Centrality Measures:** Calculates Degree, Betweenness, Closeness, Eigenvector, and PageRank to identify key hub proteins.
*   **Conservation Analysis:** Generates sequence alignments and position-specific conservation scores for selected proteins.
*   **Statistical Interpretation:** Uses Spearman correlation to statistically test the relationship between connectivity and conservation, complete with data visualization and automated limitations analysis.

## Technologies Used
*   **Python 3** 
*   **Streamlit** (Web framework for data apps)
*   **NetworkX** (Network analysis)
*   **Pandas & NumPy** (Data manipulation)
*   **SciPy** (Statistical analysis)
*   **Matplotlib / Plotly / Altair** (Data visualization)

## How to Run Locally

If you want to run this application on your own machine, follow these steps:

1. **Clone the repository:**
   ```bash
   git clone https://github.com/YOUR-USERNAME/YOUR-REPO-NAME.git
   cd YOUR-REPO-NAME