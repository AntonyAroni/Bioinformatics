"""
sw_plot.py — Visualización de la matriz Smith-Waterman.
Genera heatmaps enfocados en la región del alineamiento óptimo.
Optimizado para matrices grandes usando imshow en lugar de sns.heatmap.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors


def plot_heatmap(H, seq1, seq2, path, filename="heatmap.png", margin=15):
    """
    Genera un heatmap de la matriz Smith-Waterman enfocado en la región
    del alineamiento óptimo.
    
    Para matrices grandes (como 5711×16569), visualizar toda la matriz
    es impráctico. Se recorta automáticamente a la región del camino
    óptimo con un margen configurable.
    
    Args:
        H: Matriz de scoring como numpy array 2D.
        seq1: Primera secuencia (string).
        seq2: Segunda secuencia (string).
        path: Lista de tuplas (i, j) del camino óptimo.
        filename: Nombre del archivo de salida (default: "heatmap.png").
        margin: Celdas de margen alrededor del camino (default: 15).
    """
    n = len(seq1)
    m = len(seq2)

    # ─── Determinar región de recorte ─────────────────────────────────────
    if path:
        path_rows = [p[0] for p in path]
        path_cols = [p[1] for p in path]
        
        min_i = max(0, min(path_rows) - margin)
        max_i = min(n + 1, max(path_rows) + margin)
        min_j = max(0, min(path_cols) - margin)
        max_j = min(m + 1, max(path_cols) + margin)
    else:
        # Sin camino: mostrar esquina superior izquierda (hasta 100×100)
        min_i, max_i = 0, min(n + 1, 100)
        min_j, max_j = 0, min(m + 1, 100)

    sub_H = H[min_i:max_i, min_j:max_j]

    # ─── Crear figura ─────────────────────────────────────────────────────
    # Calcular tamaño de figura proporcional
    rows_shown = max_i - min_i
    cols_shown = max_j - min_j
    aspect = cols_shown / max(rows_shown, 1)
    fig_width = min(16, max(8, aspect * 8))
    fig_height = min(12, max(6, 8))

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    # ─── Heatmap con imshow (más eficiente que sns.heatmap) ───────────────
    # Colormap personalizado: blanco → azul claro → azul oscuro
    colors_list = ['#FFFFFF', '#E3F2FD', '#90CAF9', '#42A5F5', '#1565C0', '#0D47A1']
    cmap = mcolors.LinearSegmentedColormap.from_list('sw_blue', colors_list, N=256)

    im = ax.imshow(sub_H, cmap=cmap, aspect='auto', interpolation='nearest',
                   origin='upper')
    
    # Barra de color
    cbar = plt.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cbar.set_label('Score', fontsize=10)

    # ─── Dibujar camino óptimo ────────────────────────────────────────────
    if path:
        # Coordenadas relativas a la submatriz
        path_x = [p[1] - min_j for p in path]
        path_y = [p[0] - min_i for p in path]

        ax.plot(path_x, path_y, color='#FF1744', linewidth=2.5,
                marker='o', markersize=3, markerfacecolor='#FF1744',
                markeredgecolor='white', markeredgewidth=0.5,
                label='Camino Óptimo', zorder=5)
        ax.legend(loc='upper right', fontsize=9, framealpha=0.9)

    # ─── Etiquetas de ejes ────────────────────────────────────────────────
    # Solo mostrar ticks si la región es pequeña (< 80 celdas por eje)
    if cols_shown <= 80:
        x_labels = ["-"] + list(seq2)
        x_ticks = list(range(cols_shown))
        x_labels_sub = [x_labels[min_j + k] if (min_j + k) < len(x_labels) else ""
                        for k in range(cols_shown)]
        ax.set_xticks(x_ticks)
        ax.set_xticklabels(x_labels_sub, fontsize=6, rotation=90)
    else:
        # Para regiones grandes, solo mostrar posiciones numéricas
        tick_step = max(1, cols_shown // 10)
        ticks = list(range(0, cols_shown, tick_step))
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(min_j + t) for t in ticks], fontsize=8)

    if rows_shown <= 80:
        y_labels = ["-"] + list(seq1)
        y_ticks = list(range(rows_shown))
        y_labels_sub = [y_labels[min_i + k] if (min_i + k) < len(y_labels) else ""
                        for k in range(rows_shown)]
        ax.set_yticks(y_ticks)
        ax.set_yticklabels(y_labels_sub, fontsize=6)
    else:
        tick_step = max(1, rows_shown // 10)
        ticks = list(range(0, rows_shown, tick_step))
        ax.set_yticks(ticks)
        ax.set_yticklabels([str(min_i + t) for t in ticks], fontsize=8)

    # ─── Títulos y formato ────────────────────────────────────────────────
    ax.set_title(f"Matriz Smith-Waterman — Región [{min_i}:{max_i}, {min_j}:{max_j}]",
                 fontsize=12, fontweight='bold', pad=12)
    ax.set_xlabel("Secuencia 2 (posición)", fontsize=10)
    ax.set_ylabel("Secuencia 1 (posición)", fontsize=10)

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close(fig)  # Liberar memoria

    print(f"  ✓ Heatmap guardado: {filename}")
    print(f"    Región mostrada: filas [{min_i}-{max_i}], columnas [{min_j}-{max_j}]")
