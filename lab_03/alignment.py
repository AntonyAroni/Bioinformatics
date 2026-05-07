def needleman_wunsch(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-2):
    n = len(seq1)
    m = len(seq2)
    
    cols = m + 1
    # Inicialización de la matriz
    F = [0] * ((n + 1) * cols)
    
    # Condiciones base (llenado de la primera fila y columna con gaps)
    for i in range(n + 1):
        F[i * cols + 0] = i * gap_penalty
    for j in range(m + 1):
        F[0 * cols + j] = j * gap_penalty
        
    # Llenado de la matriz
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            idx = i * cols + j
            
            match = F[(i-1) * cols + (j-1)] + (match_score if seq1[i-1] == seq2[j-1] else mismatch_score)
            delete = F[(i-1) * cols + j] + gap_penalty
            insert = F[i * cols + (j-1)] + gap_penalty
            
            F[idx] = max(match, delete, insert)
            
    # Backtracking (desde n, m hasta 0, 0)
    align1 = []
    align2 = []
    path = []
    
    i, j = n, m
    
    while i > 0 or j > 0:
        path.append((i, j))
        current_score = F[i * cols + j]
        
        # Verificar diagonal (match/mismatch)
        if i > 0 and j > 0:
            score_diag = F[(i-1) * cols + (j-1)] + (match_score if seq1[i-1] == seq2[j-1] else mismatch_score)
            if current_score == score_diag:
                align1.append(seq1[i-1])
                align2.append(seq2[j-1])
                i -= 1
                j -= 1
                continue
                
        # Verificar arriba (gap en seq2)
        if i > 0 and current_score == F[(i-1) * cols + j] + gap_penalty:
            align1.append(seq1[i-1])
            align2.append('-')
            i -= 1
            continue
            
        # Verificar izquierda (gap en seq1)
        if j > 0 and current_score == F[i * cols + (j-1)] + gap_penalty:
            align1.append('-')
            align2.append(seq2[j-1])
            j -= 1
            continue
            
    path.append((0, 0))
    
    # Invertir para obtener el alineamiento correcto
    align1 = "".join(align1[::-1])
    align2 = "".join(align2[::-1])
    
    return F[n * cols + m], align1, align2, F, path

def smith_waterman(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-2):
    n = len(seq1)
    m = len(seq2)
    
    cols = m + 1
    H = [0] * ((n + 1) * cols)
    
    max_score = 0
    max_pos = (0, 0)
    
    # Llenado de la matriz
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            idx = i * cols + j
            
            match = H[(i-1) * cols + (j-1)] + (match_score if seq1[i-1] == seq2[j-1] else mismatch_score)
            delete = H[(i-1) * cols + j] + gap_penalty
            insert = H[i * cols + (j-1)] + gap_penalty
            
            val = max(0, match, delete, insert)
            H[idx] = val
            
            if val > max_score:
                max_score = val
                max_pos = (i, j)
                
    # Traceback (desde max_pos hasta encontrar 0)
    align1 = []
    align2 = []
    path = []
    
    i, j = max_pos
    
    while H[i * cols + j] != 0:
        path.append((i, j))
        val = H[i * cols + j]
        
        diag_val = H[(i-1) * cols + (j-1)] + (match_score if seq1[i-1] == seq2[j-1] else mismatch_score)
        up_val = H[(i-1) * cols + j] + gap_penalty
        left_val = H[i * cols + (j-1)] + gap_penalty
        
        if val == diag_val:
            align1.append(seq1[i-1])
            align2.append(seq2[j-1])
            i -= 1
            j -= 1
        elif val == up_val:
            align1.append(seq1[i-1])
            align2.append('-')
            i -= 1
        elif val == left_val:
            align1.append('-')
            align2.append(seq2[j-1])
            j -= 1
            
    align1 = "".join(align1[::-1])
    align2 = "".join(align2[::-1])
    
    return max_score, align1, align2, H, path
