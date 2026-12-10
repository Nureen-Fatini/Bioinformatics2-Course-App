import pandas as pd
import json
from assignment import load_from_disk, build_msa, conservation_score, sp_score

# check sp_score with the lecture example first
assert sp_score(["GA-TT", "GACTT", "GA-TA"]) == 14

data = load_from_disk()
if data is None:
    print("No data found. Open the app and press 'Retrieve data' first.")
    exit()

ppi_df, network_df, families, meta = data
print(f"Found {len(families)} families. Aligning... (this can take several minutes)")

results = []
alignments = {}
for gene, family_dict in families.items():
    print(f"Aligning {gene}...")
    taxids = list(family_dict.keys())
    sequences = list(family_dict.values())
    if len(sequences) > 1:
        msa = build_msa(sequences)
        alignments[gene] = dict(zip(taxids, msa))
        results.append({"Protein": gene,
                        "Conservation": conservation_score(msa),
                        "SP_Score": sp_score(msa)})
    else:
        results.append({"Protein": gene, "Conservation": float("nan"), "SP_Score": float("nan")})

pd.DataFrame(results).to_csv("data/conservation.csv", index=False)
with open("data/alignments.json", "w") as f:
    json.dump(alignments, f)
print("Done! Saved data/conservation.csv and data/alignments.json")