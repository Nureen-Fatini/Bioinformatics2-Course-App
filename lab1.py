import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

#Lab 1 Functions: 

def retrieve_data(id):
    Entrez.email = "nureenfatini@utm.edu.my"

    try:
        handle = Entrez.efetch(db="protein", id=id, rettype="gb", retmode="text")
        record = SeqIO.read(handle, "gb")
        handle.close()
        return record
    except Exception as e:
        st.error(f"Error retrieving data: {e}")
        return None

def get_basic_analysis(sequence):
    analysis = ProteinAnalysis(str(sequence))

    length = len(sequence)
    composition = analysis.count_amino_acids()
    mol_weight = analysis.molecular_weight()
    iso_point = analysis.isoelectric_point()

    return {
        "Length": length,
        "composition_counts" : composition,
        "molecular_weight" : mol_weight,
        "isoelectric_point" : iso_point,
    }


#Lab 1 tab code is wrapped in a function so app.py can call it
def render_lab1():
    st.title('Lab 1 - NUREEN FATINI BINTI ZULKEFLI')

    protein_id = st.text_input('Enter Uniprot ID')
    retrieve = st.button('Retrieve')

    if retrieve:
        if protein_id!="":
            record = retrieve_data(protein_id)
            if record is not None:
                col1, col2 = st.columns(2)
                analysis = get_basic_analysis(record.seq)

                with col1:
                    st.subheader("Retrieved Protein")
                    protein_name = record.description.split(" ")[0]

                    st.write(f"Name: {protein_name}")
                    st.write(f"Description: {record.description}")
                    st.write(f"Sequence: ")
                    st.write(str(record.seq))

                with col2:
                    st.subheader("Basic Protein Analysis")
                    
                    st.write(f"Sequence Length: {analysis['Length']}")
                    st.write(f"Amino Acid Composition: {analysis['composition_counts']}")
                    st.write(f"Molecular Weight: {analysis['molecular_weight']}")
                    st.write(f"Isoelectric Point: {analysis['isoelectric_point']}")
            
        else:
            st.warning('Please enter Uniprot ID')