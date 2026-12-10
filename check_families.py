import json
fam = json.load(open("data/families.json"))
sizes = {g: len(f) for g, f in fam.items()}
print(sizes)
print("smallest:", min(sizes.values()), "largest:", max(sizes.values()))