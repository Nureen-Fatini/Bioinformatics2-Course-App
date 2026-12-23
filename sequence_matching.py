import time
import requests
import pandas as pd
import streamlit as st

SAMPLES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}

#Tab 1:
def fetch_genome(accession):
    # Download one genome from NCBI
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    try:
        r = requests.get(url, params=params, timeout=30)
    except requests.RequestException:
        raise ValueError("Could not reach NCBI. Check your internet connection.")
    if r.status_code != 200 or not r.text.startswith(">"):
        raise ValueError(f"Accession '{accession}' was not found at NCBI.")
    lines = r.text.strip().splitlines()
    return lines[0][1:], "".join(lines[1:]).upper()  

def gc_content(seq):
    return (seq.count("G") + seq.count("C")) / len(seq) * 100

#Tab 2:
def revcomp(seq):
    # reverse the read, then swap A<->T and C<->G
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))

def naive(p, t):
    # try every position of the text, compare letter by letter
    offsets = []
    for s in range(len(t) - len(p) + 1):
        j = 0
        while j < len(p) and t[s + j] == p[j]:
            j += 1
        if j == len(p):
            offsets.append(s)
    return offsets

def boyer_moore(p, t):
    # bad character rule: compare from the END of the pattern, and skip ahead on a mismatch
    offsets = []
    last = {}                        
    for i, c in enumerate(p):
        last[c] = i
    s = 0
    while s <= len(t) - len(p):
        j = len(p) - 1
        while j >= 0 and p[j] == t[s + j]:
            j -= 1
        if j < 0:                     
            offsets.append(s)
            s += 1
        else:                         #bad letter lines up with its last place in p
            s += max(1, j - last.get(t[s + j], -1))
    return offsets

def parse_fastq(data, n):
    # every read takes 4 lines: name, bases, +, quality
    lines = data.decode().splitlines()
    names = [x.split()[0][1:] for x in lines[0::4]]
    seqs = lines[1::4]
    return list(zip(names, seqs))[:n]

def match_reads(reads, genome, algo):
    rows = []
    start = time.perf_counter()
    for name, seq in reads:
        fwd = algo(seq, genome)
        rev = algo(revcomp(seq), genome)
        if fwd:
            strand, offs = "forward", fwd
        elif rev:
            strand, offs = "reverse", rev
        else:
            strand, offs = "none", []
        rows.append({"Read": name, "Strand": strand, "Offsets": ", ".join(map(str, offs))})
    return pd.DataFrame(rows), time.perf_counter() - start

def show_read(read_seq, strand, offset, genome):
    # draw the read under the part of the genome it matches
    seq = read_seq if strand == "forward" else revcomp(read_seq)
    part = genome[offset:offset + len(seq)]
    mid = "".join("|" if a == b else " " for a, b in zip(part, seq))
    st.write(f"Match at offset {offset} ({strand} strand)")
    st.code(f"Genome: {part}\n        {mid}\nRead:   {seq}")

ALGOS = {"Naive": naive, "Boyer-Moore": boyer_moore}

#The page
def render_sequence_matching():
    st.title("Sequence Matching")
    tab1, tab2, tab3 = st.tabs(["Genome", "Matching", "Report"])

    #Tab 1: Genome
    with tab1:
        choice = st.selectbox("Sample genome", list(SAMPLES.keys()) + ["Other accession"])
        accession = SAMPLES.get(choice) or st.text_input("NCBI accession")
        if st.button("Fetch genome"):
            try:
                description, seq = fetch_genome(accession.strip())
                st.session_state["genome"] = {"accession": accession.strip(),
                                              "description": description, "seq": seq}
                st.session_state.pop("results", None)   
            except ValueError as e:
                st.error(str(e))                        
        g = st.session_state.get("genome")
        if g:
            st.write(f"**Description:** {g['description']})")
            c1, c2 = st.columns(2)
            c1.metric("Length (bases)", f"{len(g['seq']):,}")
            c2.metric("GC content", f"{gc_content(g['seq']):.2f}%")

    #Tab 2: Matching
    with tab2:
        g = st.session_state.get("genome")
        if not g:
            st.info("Fetch a genome in the Genome tab first.")
        else:
            st.write(f"Genome: {g['description']}")
            upload = st.file_uploader("Reads file (.fastq)", type=["fastq", "fq"])
            n = st.number_input("How many reads to match", 1, 15000, 100)
            which = st.radio("Algorithm", ["Naive", "Boyer-Moore", "Both"], horizontal=True)
            if upload and st.button("Run matching"):
                reads = parse_fastq(upload.getvalue(), int(n))
                names = ["Naive", "Boyer-Moore"] if which == "Both" else [which]
                results = {}
                for name in names:
                    with st.spinner(f"Running {name}..."):
                        results[name] = match_reads(reads, g["seq"], ALGOS[name])
                st.session_state["results"] = {"reads": reads, "algos": results,
                                               "genome": g["description"], "n": len(reads)}

            res = st.session_state.get("results")
            if res:
                cols = st.columns(len(res["algos"]))
                for col, (name, (df, secs)) in zip(cols, res["algos"].items()):
                    col.subheader(name)
                    col.metric("Execution time", f"{secs:.2f} s")
                    col.dataframe(df)
                if len(res["algos"]) == 2:
                    a, b = list(res["algos"].values())
                    st.write("Same offsets from both algorithms:", a[0]["Offsets"].equals(b[0]["Offsets"]))

                # draw one read under the genome
                first_df = list(res["algos"].values())[0][0]
                matched = first_df[first_df["Strand"] != "none"]
                if len(matched):
                    pick = st.selectbox("Show one read", matched["Read"].tolist())
                    row = matched[matched["Read"] == pick].iloc[0]
                    seq = dict(res["reads"])[pick]
                    show_read(seq, row["Strand"], int(row["Offsets"].split(", ")[0]), g["seq"])

    #Tab 3: Report
    with tab3:
        res = st.session_state.get("results")
        if not res:
            st.info("Run the matching first.")
        else:
            df = list(res["algos"].values())[0][0]
            total = len(df)
            fwd = (df["Strand"] == "forward").sum()
            rev = (df["Strand"] == "reverse").sum()
            none = (df["Strand"] == "none").sum()
            st.write(f"**Genome:** {res['genome']}")
            st.write(f"**Reads:** {res['n']}  |  **Algorithm(s):** {', '.join(res['algos'])}")
            c1, c2 = st.columns(2)
            c1.metric("Matched", f"{total - none} ({(total - none) / total * 100:.1f}%)")
            c2.metric("Not matched", f"{none} ({none / total * 100:.1f}%)")
            c3, c4 = st.columns(2)
            c3.metric("Forward strand", int(fwd))
            c4.metric("Only as reverse complement", int(rev))
            for name, (_, secs) in res["algos"].items():
                st.write(f"Execution time, {name}: {secs:.2f} s")
            st.dataframe(df)
            st.download_button("Download CSV", df.to_csv(index=False), "matches.csv", "text/csv")