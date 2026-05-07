import time
from alignment import needleman_wunsch, smith_waterman
from plot_utils import plot_heatmap, plot_dotplot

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

def print_alignment(align1, align2):
    # Crear la secuencia de match (pipes)
    match_line = []
    for a, b in zip(align1, align2):
        if a == b:
            match_line.append("|")
        elif a == '-' or b == '-':
            match_line.append(" ")
        else:
            match_line.append(".") # Mismatch
    match_line = "".join(match_line)
    
    print(align1)
    print(match_line)
    print(align2)

def main():
    sequences = read_fasta("sequences.fasta")
    if len(sequences) < 2:
        print("Se necesitan al menos 2 secuencias en sequences.fasta")
        return
        
    seq1 = sequences[0]
    seq2 = sequences[1]
    
    print(f"Secuencia 1 (Human) longitud: {len(seq1)}")
    print(f"Secuencia 2 (Mouse) longitud: {len(seq2)}")
    print("=" * 60)
    
    # Parámetros del laboratorio
    match = 2
    mismatch = -1
    gap = -2
    
    # ---------------- Needleman-Wunsch (Global) ----------------
    print("\n--- Alineamiento Global (Needleman-Wunsch) ---")
    start_nw = time.time()
    score_nw, al1_nw, al2_nw, matrix_nw, path_nw = needleman_wunsch(
        seq1, seq2, match, mismatch, gap
    )
    end_nw = time.time()
    time_nw = end_nw - start_nw
    
    print(f"Puntuación final óptima: {score_nw}")
    print(f"Tiempo de ejecución: {time_nw:.6f} segundos")
    print("Alineamiento reconstruido:")
    print_alignment(al1_nw, al2_nw)
    
    # Generar visualizaciones NW
    plot_heatmap(matrix_nw, seq1, seq2, path_nw, "nw_heatmap.png", "Matriz Needleman-Wunsch (Global)")
    
    print("=" * 60)
    
    # ---------------- Smith-Waterman (Local) ----------------
    print("\n--- Alineamiento Local (Smith-Waterman) ---")
    start_sw = time.time()
    score_sw, al1_sw, al2_sw, matrix_sw, path_sw = smith_waterman(
        seq1, seq2, match, mismatch, gap
    )
    end_sw = time.time()
    time_sw = end_sw - start_sw
    
    print(f"Puntuación final óptima: {score_sw}")
    print(f"Tiempo de ejecución: {time_sw:.6f} segundos")
    print("Alineamiento reconstruido:")
    print_alignment(al1_sw, al2_sw)
    
    # Generar visualizaciones SW
    plot_heatmap(matrix_sw, seq1, seq2, path_sw, "sw_heatmap.png", "Matriz Smith-Waterman (Local)")
    
    print("=" * 60)
    
    # ---------------- Dot Plot ----------------
    print("\n--- Generando Dot Plot ---")
    plot_dotplot(seq1, seq2, "dot_plot.png", "Dot Plot: Human vs Mouse Beta-Globin")
    
    print("\nResumen de Comparación:")
    print(f"{'Algoritmo':<20} | {'Tipo':<10} | {'Puntaje':<10} | {'Tiempo (s)':<10}")
    print("-" * 55)
    print(f"{'Needleman-Wunsch':<20} | {'Global':<10} | {score_nw:<10} | {time_nw:.6f}")
    print(f"{'Smith-Waterman':<20} | {'Local':<10} | {score_sw:<10} | {time_sw:.6f}")

if __name__ == "__main__":
    main()
