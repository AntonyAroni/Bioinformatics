import time
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

def read_fasta(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    sequences = []
    current_seq = []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_seq:
                sequences.append("".join(current_seq))
                current_seq = []
        else:
            current_seq.append(line)
    if current_seq:
        sequences.append("".join(current_seq))
    return sequences

def smith_waterman(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-2):
    n = len(seq1)
    m = len(seq2)
    
    cols = m + 1
    H = [0] * ((n + 1) * cols)
    
    max_score = 0
    max_pos = None
    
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
                
    if max_score == 0:
        return 0, "", "", H, []

    # Traceback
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

def plot_heatmap(H, seq1, seq2, path, filename="heatmap.png"):
    n = len(seq1)
    m = len(seq2)
    cols = m + 1
    
    # Transformar a numpy array para la grafica
    H_2d = np.array(H).reshape((n + 1, cols))
    
    plt.figure(figsize=(12, 8))
    
    if path:
        min_i = max(0, min(p[0] for p in path) - 10)
        max_i = min(n + 1, max(p[0] for p in path) + 10)
        min_j = max(0, min(p[1] for p in path) - 10)
        max_j = min(m + 1, max(p[1] for p in path) + 10)
    else:
        min_i, max_i = 0, n + 1
        min_j, max_j = 0, m + 1
        
    sub_H = H_2d[min_i:max_i, min_j:max_j]
    
    # Etiquetas de los ejes
    y_labels = ["-"] + list(seq1)
    x_labels = ["-"] + list(seq2)
    y_labels = y_labels[min_i:max_i]
    x_labels = x_labels[min_j:max_j]
    
    ax = sns.heatmap(sub_H, cmap="YlGnBu", cbar=True,
                     xticklabels=x_labels, yticklabels=y_labels)
    
    # Dibujar la linea del camino
    if path:
        # Extraer coordenadas relativas a la submatriz
        path_x = [p[1] - min_j + 0.5 for p in path]
        path_y = [p[0] - min_i + 0.5 for p in path]
        
        ax.plot(path_x, path_y, color='red', linewidth=3, marker='o', markersize=4, label="Camino Optimo")
        
    plt.title("Matriz Smith-Waterman (Vista Enfoque del Alineamiento)")
    plt.xlabel("Secuencia 2")
    plt.ylabel("Secuencia 1")
    plt.legend()
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    print(f"Heatmap guardado en {filename}")

def main():
    sequences = read_fasta("sequence.fasta")
    
    if len(sequences) < 2:
        print("Error: El archivo FASTA debe contener al menos 2 secuencias para compararlas.")
        return
        
    seq1 = sequences[0]
    seq2 = sequences[1]
    
    print(f"Longitud Seq1 (Ej. BRCA1): {len(seq1)}")
    print(f"Longitud Seq2 (Ej. Mitochondrion): {len(seq2)}")
    print("-" * 50)
    
    print("Prueba 1: Gap = -2")
    start_time = time.time()
    score1, al1_1, al2_1, H1, path1 = smith_waterman(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-2)
    end_time = time.time()
    print(f"Tiempo de ejecucion: {end_time - start_time:.4f} segundos")
    print(f"Puntuacion maxima: {score1}")
    print("-" * 50)
    
    print("Generando Heatmap para la Prueba 1...")
    plot_heatmap(H1, seq1, seq2, path1, filename="heatmap_gap_2.png")
    print("-" * 50)
    
    print("Prueba 2: Gap = -5 (Mayor penalizacion por espacios)")
    start_time = time.time()
    score2, al1_2, al2_2, H2, path2 = smith_waterman(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-5)
    end_time = time.time()
    print(f"Tiempo de ejecucion: {end_time - start_time:.4f} segundos")
    print(f"Puntuacion maxima: {score2}")
    print("-" * 50)

if __name__ == "__main__":
    main()
