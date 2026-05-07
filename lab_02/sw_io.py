import os
import sys


def read_fasta(filename):
    if not os.path.isfile(filename):
        raise FileNotFoundError(f"No se encontró el archivo FASTA: '{filename}'")

    sequences = []
    current_seq = []
    headers = []

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_seq:
                    sequences.append("".join(current_seq))
                    current_seq = []
                headers.append(line[1:].strip())
            else:
                # Limpiar caracteres no válidos (espacios, números, etc.)
                clean = ''.join(c.upper() for c in line if c.isalpha())
                if clean:
                    current_seq.append(clean)

    if current_seq:
        sequences.append("".join(current_seq))

    if len(sequences) < 2:
        raise ValueError(
            f"El archivo FASTA debe contener al menos 2 secuencias. "
            f"Se encontraron: {len(sequences)}"
        )

    return sequences, headers


def format_alignment(align1, align2, line_width=60):

    lines = []
    length = len(align1)
    
    for start in range(0, length, line_width):
        end = min(start + line_width, length)
        chunk1 = align1[start:end]
        chunk2 = align2[start:end]
        
        # Línea de coincidencia: | para match, . para mismatch, espacio para gap
        mid = []
        for c1, c2 in zip(chunk1, chunk2):
            if c1 == c2 and c1 != '-':
                mid.append('|')
            elif c1 == '-' or c2 == '-':
                mid.append(' ')
            else:
                mid.append('.')
        midline = ''.join(mid)
        
        pos_label = f"{start + 1:>5}"
        lines.append(f"  Seq1 {pos_label}  {chunk1}")
        lines.append(f"              {midline}")
        lines.append(f"  Seq2 {pos_label}  {chunk2}")
        lines.append("")
    
    return '\n'.join(lines)


def print_results(score, align1, align2, elapsed, label, backend=""):
    """
    Imprime los resultados de un alineamiento Smith-Waterman.
    
    Args:
        score: Puntuación máxima del alineamiento.
        align1: Primera secuencia alineada.
        align2: Segunda secuencia alineada.
        elapsed: Tiempo de ejecución en segundos.
        label: Etiqueta descriptiva de la prueba.
        backend: String indicando el backend usado (GPU/CPU).
    """
    print(f"\n{'='*60}")
    print(f"  {label}")
    if backend:
        print(f"  Backend: {backend}")
    print(f"{'='*60}")
    print(f"  Puntuación máxima:    {score}")
    print(f"  Longitud alineamiento: {len(align1)}")
    print(f"  Tiempo de ejecución:  {elapsed:.4f} segundos")
    print(f"{'─'*60}")
    
    if len(align1) > 0:
        # Mostrar estadísticas del alineamiento
        matches = sum(1 for a, b in zip(align1, align2) if a == b and a != '-')
        mismatches = sum(1 for a, b in zip(align1, align2) if a != b and a != '-' and b != '-')
        gaps = sum(1 for a, b in zip(align1, align2) if a == '-' or b == '-')
        total = len(align1)
        
        print(f"  Matches:    {matches:>5} ({100*matches/total:.1f}%)")
        print(f"  Mismatches: {mismatches:>5} ({100*mismatches/total:.1f}%)")
        print(f"  Gaps:       {gaps:>5} ({100*gaps/total:.1f}%)")
        print(f"{'─'*60}")
        print(f"  Alineamiento:")
        print(format_alignment(align1, align2))
    else:
        print("  (Sin alineamiento encontrado)")
    
    print(f"{'='*60}\n")
