#!/usr/bin/env python3
import time
import os
import sys

from sw_io import read_fasta, print_results
from sw_core import smith_waterman, get_backend
from sw_plot import plot_heatmap


def print_header(seq1, seq2, headers):
    print("\n" + "╔" + "═" * 58 + "╗")
    print("║" + " Smith-Waterman — Alineamiento Local Optimizado".center(58) + "║")
    print("╚" + "═" * 58 + "╝")
    print()
    print(f"  Backend: {get_backend()}")
    print()
    
    if headers and len(headers) >= 2:
        # Truncar headers largos
        h1 = headers[0][:50] + "..." if len(headers[0]) > 50 else headers[0]
        h2 = headers[1][:50] + "..." if len(headers[1]) > 50 else headers[1]
        print(f"  Seq1: {h1}")
        print(f"        Longitud: {len(seq1):,} bp")
        print(f"  Seq2: {h2}")
        print(f"        Longitud: {len(seq2):,} bp")
    else:
        print(f"  Seq1: Longitud {len(seq1):,} bp")
        print(f"  Seq2: Longitud {len(seq2):,} bp")
    
    matrix_size = (len(seq1) + 1) * (len(seq2) + 1)
    mem_mb = matrix_size * 4 / (1024 * 1024)  # int32 = 4 bytes
    print(f"\n  Matriz: {len(seq1)+1:,} × {len(seq2)+1:,} = {matrix_size:,} celdas")
    print(f"  Memoria estimada: {mem_mb:.1f} MB")
    print()


def run_test(seq1, seq2, gap_penalty, label, heatmap_file):

    print(f"  ▶ {label}")
    print(f"    Parámetros: match=+2, mismatch=-1, gap={gap_penalty}")
    
    start_time = time.time()
    score, al1, al2, H, path = smith_waterman(
        seq1, seq2,
        match_score=2,
        mismatch_score=-1,
        gap_penalty=gap_penalty
    )
    elapsed = time.time() - start_time

    print_results(score, al1, al2, elapsed, label, backend=get_backend())

    # Generar heatmap
    print(f"  Generando heatmap...")
    plot_heatmap(H, seq1, seq2, path, filename=heatmap_file)

    return score, elapsed


def main():
    fasta_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sequence.fasta")
    
    try:
        sequences, headers = read_fasta(fasta_file)
    except (FileNotFoundError, ValueError) as e:
        print(f"\n  ✗ Error: {e}")
        sys.exit(1)

    seq1 = sequences[0]
    seq2 = sequences[1]

    print_header(seq1, seq2, headers)

    # ─── Ejecutar pruebas ─────────────────────────────────────────────────
    results = []

    score1, t1 = run_test(seq1, seq2, gap_penalty=-2,
                          label="Prueba 1: Gap = -2",
                          heatmap_file="heatmap_gap_2.png")
    results.append(("Gap = -2", score1, t1))

    score2, t2 = run_test(seq1, seq2, gap_penalty=-5,
                          label="Prueba 2: Gap = -5 (mayor penalización)",
                          heatmap_file="heatmap_gap_5.png")
    results.append(("Gap = -5", score2, t2))

    # ─── Tabla comparativa ────────────────────────────────────────────────
    print("\n" + "╔" + "═" * 58 + "╗")
    print("║" + " Resumen Comparativo".center(58) + "║")
    print("╠" + "═" * 58 + "╣")
    print("║" + f"  {'Prueba':<25} {'Score':>10} {'Tiempo':>15}   " + "║")
    print("║" + f"  {'─'*25} {'─'*10} {'─'*15}   " + "║")
    for label, score, elapsed in results:
        print("║" + f"  {label:<25} {score:>10} {elapsed:>13.4f} s   " + "║")
    print("╚" + "═" * 58 + "╝")
    print()


if __name__ == "__main__":
    main()

# source .venv/bin/activate
# python main.py