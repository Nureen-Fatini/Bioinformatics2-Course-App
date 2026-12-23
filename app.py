import streamlit as st

from lab1 import render_lab1
from lab2 import render_lab2
from assignment import render_assignment
from sequence_matching import render_sequence_matching

st.set_page_config(page_title="Bioinformatics Course App", layout="wide")

tab1, tab2, tab3, tab4 = st.tabs([
    "Lab 1: Protein Data",
    "Lab 2: Alignment",
    "Assignment: Conservation & Connectivity",
    "Lab: Sequence Matching"
])

with tab1:
    render_lab1()

with tab2:
    render_lab2()

with tab3:
    render_assignment()

with tab4:
    render_sequence_matching()