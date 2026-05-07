import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

def plot_heatmap(matrix, seq1, seq2, path, filename, title):
    n = len(seq1)
    m = len(seq2)
    cols = m + 1
    
    # Convertir a numpy array
    M_2d = np.array(matrix).reshape((n + 1, cols))
    
    plt.figure(figsize=(16, 12))
    
    # Etiquetas de los ejes
    y_labels = ["-"] + list(seq1)
    x_labels = ["-"] + list(seq2)
    
    ax = sns.heatmap(M_2d, cmap="coolwarm", cbar=True,
                     xticklabels=x_labels, yticklabels=y_labels,
                     annot=False)
    
    # Dibujar la línea del camino
    if path:
        path_x = [p[1] + 0.5 for p in path]
        path_y = [p[0] + 0.5 for p in path]
        
        ax.plot(path_x, path_y, color='black', linewidth=2, marker='o', markersize=3, label="Camino Óptimo")
        
    plt.title(title)
    plt.xlabel("Secuencia 2 (Mouse)")
    plt.ylabel("Secuencia 1 (Human)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()
    print(f"Heatmap guardado en {filename}")

def plot_dotplot(seq1, seq2, filename, title="Dot Plot"):
    n = len(seq1)
    m = len(seq2)
    
    # Crear matriz de coincidencias
    dot_matrix = np.zeros((n, m))
    for i in range(n):
        for j in range(m):
            if seq1[i] == seq2[j]:
                dot_matrix[i, j] = 1
                
    plt.figure(figsize=(10, 10))
    plt.imshow(dot_matrix, cmap="Greys", interpolation="none")
    
    plt.title(title)
    plt.xlabel("Secuencia 2 (Mouse)")
    plt.ylabel("Secuencia 1 (Human)")
    
    # Ajustar ticks
    plt.xticks(range(m), list(seq2), fontsize=8, rotation=90)
    plt.yticks(range(n), list(seq1), fontsize=8)
    
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()
    print(f"Dot plot guardado en {filename}")
