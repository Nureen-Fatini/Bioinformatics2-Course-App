import requests, os, json, time, datetime, re, math
import pandas as pd
import streamlit as st
import networkx as nx
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from lab2 import global_align   #Imports pairwise aligner

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
SPECIES_TAXIDS = [9606, 10090, 10116, 9913, 9031, 8355, 7955, 7227]
SEED_GENE = "GSK3B"   # matric ends in 9

#T1: Data Retrieval (Task 1)
def retrieve_ppi_string(target_protein):
    # Ask STRING for the partners of the seed (score >= 0.7, up to 200)
    url = f"https://string-db.org/api/json/interaction_partners?identifiers={target_protein}&species=9606&required_score=700&limit=200&caller_identity=UTM_Student_App"
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    time.sleep(1)   #asks for 1 second between requests
    return pd.DataFrame(response.json())

def fetch_family(gene):
    #Get the reviewed UniProt sequences of one gene in the 8 species -> {taxid: sequence}
    tax = " OR ".join(f"taxonomy_id:{t}" for t in SPECIES_TAXIDS)
    params = {"query": f"(gene_exact:{gene}) AND (reviewed:true) AND ({tax})", "format": "json", "size": 50}
    r = requests.get(UNIPROT_URL, params=params, timeout=30)
    r.raise_for_status()
    time.sleep(0.3)

    family = {}
    for entry in r.json().get("results", []):
        genes = entry.get("genes", [])
        name = genes[0].get("geneName", {}).get("value", "") if genes else ""
        name = re.sub(r"\.[LS]$", "", name.upper())   
        if name != gene.upper(): continue             #gene name must match
        taxid = entry["organism"]["taxonId"]
        seq = entry["sequence"]["value"]
        if taxid not in family or len(seq) > len(family[taxid]):   #if 2 hits in one species, keep the longer
            family[taxid] = seq
    return family

def filter_partners_and_fetch_sequences(partner_df, seed_gene):
    families = {seed_gene: fetch_family(seed_gene)}   #the seed is always included
    all_partners = pd.concat([partner_df['preferredName_A'], partner_df['preferredName_B']]).unique()
    all_partners = [p for p in all_partners if p != seed_gene]

    for gene in all_partners:
        if len(families) - 1 >= 20: break   #stop at 20 partners + seed = 21
        family = fetch_family(gene)
        human = family.get(9606)
        #keep only if: has human sequence, human <= 1000 residues, found in >= 3 species
        if human is not None and len(human) <= 1000 and len(family) >= 3:
            families[gene] = family
    return families

def retrieve_string_network(protein_list):
    #Ask STRING for the interactions among the 21 proteins
    identifiers = "%0d".join(protein_list)
    url = f"https://string-db.org/api/json/network?identifiers={identifiers}&species=9606&required_score=700&caller_identity=UTM_Student_App"
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    time.sleep(1)
    return pd.DataFrame(response.json())

def run_retrieval(seed_gene):
    #Runs all of Task 1 once and saves the files with the date
    ppi_df = retrieve_ppi_string(seed_gene)
    families = filter_partners_and_fetch_sequences(ppi_df, seed_gene)
    network_df = retrieve_string_network(list(families.keys()))

    os.makedirs("data", exist_ok=True)
    date_str = datetime.datetime.now().strftime("%Y-%m-%d")
    ppi_df.to_csv("data/ppi_partners.csv", index=False)
    network_df.to_csv("data/string_network.csv", index=False)
    with open("data/families.json", "w") as f: json.dump(families, f)
    with open("data/metadata.json", "w") as f:
        json.dump({"retrieved_on": date_str, "seed": seed_gene, "required_score": 0.7}, f)
    return date_str

def load_from_disk():
    #Read the saved files, so the app works without internet. None = nothing saved yet
    if not os.path.exists("data/metadata.json"): return None
    ppi_df = pd.read_csv("data/ppi_partners.csv")
    network_df = pd.read_csv("data/string_network.csv")
    with open("data/families.json") as f: families = json.load(f)
    with open("data/metadata.json") as f: meta = json.load(f)
    return ppi_df, network_df, families, meta

#T2: Alignment & Conservation (Task 2)

def split_alignment(al_center, al_seq, center_len):
    # Splits one pairwise alignment (centre vs a sequence) into two things:
    # inserts[k] = residues this sequence put BEFORE centre position k 
    # matched[k] = the residue (or '-') this sequence has AT centre position k
    inserts = [""] * (center_len + 1)
    matched = []
    k = 0
    for c, s in zip(al_center, al_seq):
        if c == '-':
            inserts[k] += s
        else:
            matched.append(s)
            k += 1
    return inserts, matched

def build_msa(sequences):
    #Centre-star
    if len(sequences) < 2: return sequences
    n = len(sequences)

    #1) The centre = sequence with the highest total score against all the others
    pair_score = {}
    for i in range(n):
        for j in range(i+1, n):
            s, _, _, _, _ = global_align(sequences[i], sequences[j], 2, -1, -2)
            pair_score[(i, j)] = s
            pair_score[(j, i)] = s   #same score both ways, so align each pair only once
    best_center = max(range(n), key=lambda i: sum(pair_score[(i, j)] for j in range(n) if j != i))
    center_seq = sequences[best_center]
    center_len = len(center_seq)

    # 2) Align every sequence to the centre, then split the result
    parts = []
    for i in range(n):
        if i == best_center:
            parts.append(([""] * (center_len + 1), list(center_seq)))   #the centre has no insertions
        else:
            _, al_center, al_seq, _, _ = global_align(center_seq, sequences[i], 2, -1, -2)
            parts.append(split_alignment(al_center, al_seq, center_len))

    # 3) At each centre position, every row must make room for the longest insertion
    width = [max(len(ins[k]) for ins, _ in parts) for k in range(center_len + 1)]
    final_msa = []
    for inserts, matched in parts:
        row = ""
        for k in range(center_len):
            row += inserts[k].ljust(width[k], '-') + matched[k]   #pad insertion with '-'
        row += inserts[center_len].ljust(width[center_len], '-')
        final_msa.append(row)

    #safety checks: same length, and no residue lost
    assert len({len(r) for r in final_msa}) == 1, "rows have different lengths"
    for row, original in zip(final_msa, sequences):
        assert row.replace('-', '') == original, "a row lost or changed residues"
    return final_msa

def sp_score(alignment):
    #sum-of-pairs: compare every pair of rows, column by column
    score = 0
    for i in range(len(alignment)):
        for j in range(i+1, len(alignment)):
            for c1, c2 in zip(alignment[i], alignment[j]):
                if c1 == '-' and c2 == '-': continue   # gap vs gap = 0
                elif c1 == '-' or c2 == '-': score -= 2
                elif c1 == c2: score += 2
                else: score -= 1
    return score

def column_entropy(column):
    #entropy of one column in bits: 0 = all same, higher = more variable
    valid_chars = [c for c in column if c != '-']   
    if not valid_chars: return 0
    entropy = 0
    for char in set(valid_chars):
        p = valid_chars.count(char) / len(valid_chars)
        entropy -= p * math.log2(p)
    return entropy

def column_conservation(alignment):
    #one value per column: log2(20) - entropy. Columns with > 50% gaps = nan (skipped)
    values = []
    for col_idx in range(len(alignment[0])):
        column = [seq[col_idx] for seq in alignment]
        if column.count('-') / len(alignment) <= 0.5:
            values.append(math.log2(20) - column_entropy(column))
        else:
            values.append(float("nan"))
    return values

def conservation_score(alignment):
    values = [v for v in column_conservation(alignment) if not math.isnan(v)]
    return sum(values) / len(values) if values else float("nan")   # nan, not a fake 0

# 3. Network Analysis (Task 3)
def generate_network(dataframe, nodes=None):
    G = nx.Graph()
    if nodes: G.add_nodes_from(nodes)   #add all 21 proteins, even one with no edge
    for _, row in dataframe.iterrows():
        #A-B and B-A rows become one edge, because the graph is undirected
        G.add_edge(row['preferredName_A'], row['preferredName_B'], weight=float(row['score']))
    return G

def get_centralities(network_graph):
    degree = nx.degree_centrality(network_graph)
    betweenness = nx.betweenness_centrality(network_graph)
    closeness = nx.closeness_centrality(network_graph)
    eigenvector = nx.eigenvector_centrality(network_graph, max_iter=1000)
    pagerank = nx.pagerank(network_graph)
    proteins = list(degree.keys())   #values are looked up by name, so rows never get mixed up
    return pd.DataFrame({
        "Protein": proteins,
        "Degree": [degree[p] for p in proteins],
        "Betweenness": [betweenness[p] for p in proteins],
        "Closeness": [closeness[p] for p in proteins],
        "Eigenvector": [eigenvector[p] for p in proteins],
        "PageRank": [pagerank[p] for p in proteins],
    })


# 4. The page (Task 5): app.py calls render_assignment()

MEASURES = ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]

#My interpretation:
INTERPRETATION = """
Using n = 21 proteins, conservation showed no meaningful relationship with connectivity.
The Spearman correlations were weakly positive but far from significant: degree ρ = 0.12
(p = 0.59), betweenness ρ = 0.13 (p = 0.57), closeness ρ = 0.12 (p = 0.59), eigenvector
ρ = 0.04 (p = 0.86) and PageRank ρ = 0.12 (p = 0.62). So in this network there is no
evidence that well-connected proteins are more conserved than poorly connected ones.

This result may not hold in general for two reasons. First, the data are limited: with
n = 21 the test has low power, and each family has only 3 to 7 species, so almost every
family scores close to the maximum (about 3.7 to 4.3 out of 4.32) and there is little
variation to correlate. Families with fewer species can also look more conserved by
chance. Second, the network is built around one seed, GSK3B, which is linked to all its
partners by design, and STRING scores include text mining and co-expression, so an edge
does not always mean physical binding. A different seed or species set could give a
different answer.
"""

def render_assignment():
    st.header("Conservation vs. Connectivity Analysis")
    st.write("*Are well-connected proteins well conserved?*")

    #seed and retrieve button
    seed = st.text_input("Seed protein", SEED_GENE)
    if st.button("Retrieve data"):
        with st.spinner("Retrieving from STRING and UniProt... this takes a few minutes"):
            date_str = run_retrieval(seed)
        st.success(f"Data saved on {date_str}. Now run precompute.py")

    #reads saved files (no internet)
    data = load_from_disk()
    if data is None:
        st.info("No data yet. Press 'Retrieve data' first.")
        return
    ppi_df, network_df, families, meta = data
    st.caption(f"Data retrieved on {meta['retrieved_on']} | seed: {meta['seed']}")

    # 1. PPI data
    st.subheader("1. PPI Data Information")
    G = generate_network(network_df, nodes=families.keys())
    c1, c2 = st.columns(2)
    c1.metric("Nodes", G.number_of_nodes())
    c2.metric("Edges", G.number_of_edges())
    st.dataframe(network_df[['preferredName_A', 'preferredName_B', 'score']])
    fig, ax = plt.subplots(figsize=(10, 8))
    nx.draw(G, nx.spring_layout(G, seed=42), with_labels=True, node_color='skyblue', node_size=1500, font_size=9, ax=ax)
    st.pyplot(fig)

    # 2. Centralities
    st.subheader("2. Centrality Measures")
    centrality_df = get_centralities(G)
    st.dataframe(centrality_df)
    measure = st.selectbox("Rank proteins by", MEASURES, key="rank_measure")
    st.bar_chart(centrality_df.set_index("Protein")[measure].sort_values(ascending=False))

    # 3. Conservation of one protein
    st.subheader("3. Conservation")
    if not os.path.exists("data/alignments.json"):
        st.info("Run:  python precompute.py")
        return
    with open("data/alignments.json") as f: alignments = json.load(f)
    protein = st.selectbox("Choose a protein", list(families.keys()))
    if protein in alignments:
        rows = list(alignments[protein].values())
        st.code("\n".join(rows))   # the alignment, one row per species
        st.line_chart(pd.DataFrame({"Conservation": column_conservation(rows)}))
        st.write(f"Family score: {conservation_score(rows):.3f}")

    # 4. Analysis
    st.subheader("4. Analysis and Interpretation")
    cons_df = pd.read_csv("data/conservation.csv")
    merged = centrality_df.merge(cons_df[["Protein", "Conservation"]], on="Protein").dropna()
    chosen = st.selectbox("Choose centrality measure", MEASURES, key="scatter_measure")
    st.scatter_chart(merged, x=chosen, y="Conservation")
    results = []
    for m in MEASURES:
        rho, p = spearmanr(merged[m], merged["Conservation"])   # rho = strength, p = significance
        results.append({"Measure": m, "Spearman rho": rho, "p-value": p})
    st.table(pd.DataFrame(results))
    st.write(INTERPRETATION)