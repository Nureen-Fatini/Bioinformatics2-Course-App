import streamlit as st

#Lab 2 Functions:

def global_align(s1, s2, match, mismatch, gap):
    m, n = len(s1), len(s2)
    score = [[0]*(n+1) for _ in range(m+1)]
    trace = [[""]*(n+1) for _ in range(m+1)]
    
    for i in range(1, m+1): 
        score[i][0] = i*gap
        trace[i][0] = "Up"
    for j in range(1, n+1): 
        score[0][j] = j*gap
        trace[0][j] = "Left"
    
    for i in range(1, m+1):
        for j in range(1, n+1):
            d = score[i-1][j-1] + (match if s1[i-1]==s2[j-1] else mismatch)
            u = score[i-1][j] + gap
            l = score[i][j-1] + gap
            
            score[i][j] = max(d, u, l)
            if score[i][j] == d: trace[i][j] = "Diag"
            elif score[i][j] == u: trace[i][j] = "Up"
            else: trace[i][j] = "Left"
            
    al1, al2, path = "", "", []
    i, j = m, n
    while i > 0 or j > 0:
        path.append((i, j))
        if trace[i][j] == "Diag":
            al1 = s1[i-1] + al1; al2 = s2[j-1] + al2; i -= 1; j -= 1
        elif trace[i][j] == "Up":
            al1 = s1[i-1] + al1; al2 = "-" + al2; i -= 1
        else:
            al1 = "-" + al1; al2 = s2[j-1] + al2; j -= 1
            
    return score[m][n], al1, al2, score, path

def local_align(s1, s2, match, mismatch, gap):
    m, n = len(s1), len(s2)
    score = [[0]*(n+1) for _ in range(m+1)]
    trace = [[""]*(n+1) for _ in range(m+1)]
    max_score, max_i, max_j = 0, 0, 0
    
    for i in range(1, m+1):
        for j in range(1, n+1):
            d = score[i-1][j-1] + (match if s1[i-1]==s2[j-1] else mismatch)
            u = score[i-1][j] + gap
            l = score[i][j-1] + gap
            
            score[i][j] = max(0, d, u, l)
            
            if score[i][j] == 0: trace[i][j] = "End"
            elif score[i][j] == d: trace[i][j] = "Diag"
            elif score[i][j] == u: trace[i][j] = "Up"
            else: trace[i][j] = "Left"
            
            if score[i][j] > max_score:
                max_score, max_i, max_j = score[i][j], i, j
                
    al1, al2, path = "", "", []
    i, j = max_i, max_j
    while i > 0 and j > 0 and trace[i][j] != "End":
        path.append((i, j))
        if trace[i][j] == "Diag":
            al1 = s1[i-1] + al1; al2 = s2[j-1] + al2; i -= 1; j -= 1
        elif trace[i][j] == "Up":
            al1 = s1[i-1] + al1; al2 = "-" + al2; i -= 1
        else:
            al1 = "-" + al1; al2 = s2[j-1] + al2; j -= 1
            
    return max_score, al1, al2, score, path


#Lab 2 tab code is wrapped in a function so app.py can call it
def render_lab2():
    st.title('Lab 2 - Pairwise Alignment')
    
    st.subheader("Input Sequences")
    seq1 = st.text_area("Sequence 1", "HEAGAWGHEE")
    seq2 = st.text_area("Sequence 2", "PAWHEAE")
    
    st.subheader("Scoring Settings")
    c1, c2, c3, c4 = st.columns(4)
    with c1: align_type = st.selectbox("Alignment Type", ["Global", "Local"])
    with c2: match = st.number_input("Match Score", value=1)
    with c3: mismatch = st.number_input("Mismatch Score", value=-1)
    with c4: gap = st.number_input("Gap Penalty", value=-2)
        
    if st.button("Align Sequences"):
        if seq1 and seq2:
            if align_type == "Global":
                final_score, al1, al2, matrix, path = global_align(seq1, seq2, match, mismatch, gap)
            else:
                final_score, al1, al2, matrix, path = local_align(seq1, seq2, match, mismatch, gap)
                
            st.success(f"**Alignment Score:** {final_score}")
            
            st.write("### Aligned Sequences")
            mid_line = ""
            for i in range(len(al1)):
                if al1[i] == al2[i] and al1[i] != '-':
                    mid_line += "|"
                else:
                    mid_line += " "
                    
            st.code(f"Seq1: {al1}\n      {mid_line}\nSeq2: {al2}")
            
            
            st.write("### Alignment Matrix (Yellow = Backtrace Path)")
            
            
            html = "<div style='overflow-x: auto; max-width: 100%; margin-bottom: 20px;'>"
            html += "<table style='border-collapse: collapse; text-align: center; font-family: monospace; font-size: 15px; box-shadow: 0 4px 6px rgba(0,0,0,0.1); border-radius: 8px; overflow: hidden;'>"
            
            # Header row (Sequence 2)
            html += "<tr>"
            html += "<th style='border: 1px solid #dee2e6; padding: 8px 12px; background-color: #f8f9fa; color: #495057;'></th>"
            html += "<th style='border: 1px solid #dee2e6; padding: 8px 12px; background-color: #f8f9fa; color: #495057;'>-</th>"
            for char in seq2: 
                html += f"<th style='border: 1px solid #dee2e6; padding: 8px 12px; background-color: #f8f9fa; color: #495057;'>{char}</th>"
            html += "</tr>"
            
            # Matrix rows
            for i in range(len(matrix)):
                html += "<tr>"
                
                # Header column (Sequence 1)
                if i == 0:
                    html += "<th style='border: 1px solid #dee2e6; padding: 8px 12px; background-color: #f8f9fa; color: #495057;'>-</th>"
                else:
                    html += f"<th style='border: 1px solid #dee2e6; padding: 8px 12px; background-color: #f8f9fa; color: #495057;'>{seq1[i-1]}</th>"
                
                # Score cells
                for j in range(len(matrix[i])):
                    val = matrix[i][j]
                    
                    if (i, j) in path:
                        # Highlighted Backtrace Path
                        html += f"<td style='border: 1px solid #dee2e6; padding: 8px 12px; background-color: #ffe082; color: #333; font-weight: bold;'>{val}</td>"
                    else:
                        # Normal Cell
                        html += f"<td style='border: 1px solid #dee2e6; padding: 8px 12px; color: #495057;'>{val}</td>"
                        
                html += "</tr>"
            html += "</table></div>"
            
            st.markdown(html, unsafe_allow_html=True)
        else:
            st.warning("Please enter both sequences.")