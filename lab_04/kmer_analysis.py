import os
from collections import Counter
from Bio import Entrez, SeqIO
import matplotlib.pyplot as plt
from wordcloud import WordCloud
import time

# email de descarga de genomas 
Entrez.email = "student@example.com"

def fetch_genome(accession, filename):
    # Descarga el genoma
    if not os.path.exists(filename):
        print(f"Downloading {accession}...")
        try:
            with Entrez.efetch(db="nucleotide", id=accession, rettype="fasta", retmode="text") as net_handle:
                with open(filename, "w") as out_handle:
                    out_handle.write(net_handle.read())
            print(f"Saved to {filename}")
        except Exception as e:
            print(f"Error downloading {accession}: {e}")
    else:
        print(f"File {filename} already exists.")

def read_fasta(filename):
    # Lee un archivo FASTA y devuelve la secuencia como una cadena.
    record = SeqIO.read(filename, "fasta")
    return str(record.seq)

def get_kmers(sequence, k):
    # Genera k-mers de longitud k a partir de una secuencia.
    for i in range(len(sequence) - k + 1):
        yield sequence[i:i+k]

def count_kmers(sequence, k):
    # Cuenta eficientemente las frecuencias de todos los k-mers en una secuencia.
    return Counter(get_kmers(sequence, k))

def print_kmer_stats(kmer_counts, k):
    # Imprime datos estadísticos para los k-mers.
    total_kmers = sum(kmer_counts.values())
    unique_kmers = len(kmer_counts)
    
    if unique_kmers == 0:
        print(f"No k-mers found for k={k}")
        return

    most_common = kmer_counts.most_common(1)[0]
    least_common = kmer_counts.most_common()[-1]

    print(f"\n--- Estadísticas para k={k} ---")
    print(f"Número total de k-mers: {total_kmers}")
    print(f"Cantidad de k-mers únicos: {unique_kmers}")
    print(f"K-mer con mayor frecuencia: {most_common[0]} (Aparece {most_common[1]} veces)")
    print(f"K-mer con menor frecuencia: {least_common[0]} (Aparece {least_common[1]} veces)")

def plot_top_kmers(kmer_counts, k, top_n=20, title="Top K-mers"):
    # Grafica un gráfico de barras de los k-mers más frecuentes.
    top_kmers = kmer_counts.most_common(top_n)
    kmers, counts = zip(*top_kmers)

    plt.figure(figsize=(12, 6))
    plt.bar(kmers, counts, color='skyblue')
    plt.xlabel('K-mer')
    plt.ylabel('Frecuencia')
    plt.title(f'{title} (Top {top_n} para k={k})')
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig(f'top_{top_n}_kmers_k{k}.png')
    plt.close()
    print(f"Gráfico de barras guardado como top_{top_n}_kmers_k{k}.png")

def plot_frequency_histogram(kmer_counts, k):
    # Genera un histograma de la distribución de frecuencias de los k-mers.
    frequencies = list(kmer_counts.values())
    
    plt.figure(figsize=(10, 6))
    plt.hist(frequencies, bins=50, color='lightgreen', edgecolor='black', log=True)
    plt.xlabel('Frecuencia de aparición')
    plt.ylabel('Cantidad de K-mers únicos (escala log)')
    plt.title(f'Distribución de Frecuencias de K-mers (k={k})')
    plt.tight_layout()
    plt.savefig(f'histogram_k{k}.png')
    plt.close()
    print(f"Histograma guardado como histogram_k{k}.png")

def plot_wordcloud(kmer_counts, k):
    # Genera una nube de palabras para los k-mers basada en sus frecuencias.
    wordcloud = WordCloud(width=800, height=400, background_color='white').generate_from_frequencies(kmer_counts)
    
    plt.figure(figsize=(10, 5))
    plt.imshow(wordcloud, interpolation='bilinear')
    plt.axis('off')
    plt.title(f'Nube de Palabras de K-mers (k={k})')
    plt.tight_layout()
    plt.savefig(f'wordcloud_k{k}.png')
    plt.close()
    print(f"Nube de palabras guardada como wordcloud_k{k}.png")

def compare_sequences(counts1, counts2, name1, name2, k):
    # Compara dos conjuntos de k-mer counts.
    set1 = set(counts1.keys())
    set2 = set(counts2.keys())

    intersection = set1.intersection(set2)
    union = set1.union(set2)

    jaccard_similarity = len(intersection) / len(union) if len(union) > 0 else 0

    print(f"\n--- Comparación entre {name1} y {name2} para k={k} ---")
    print(f"K-mers únicos en {name1}: {len(set1)}")
    print(f"K-mers únicos en {name2}: {len(set2)}")
    print(f"K-mers compartidos: {len(intersection)}")
    print(f"Similitud de Jaccard: {jaccard_similarity:.4f}")

def main():
    # Accesión de los genomas sugeridos
    ecoli_accession = "NC_000913.3" # Escherichia coli str. K-12 substr. MG1655
    salmonella_accession = "NC_003197.2" # Salmonella enterica subsp. enterica serovar Typhimurium str. LT2
    
    ecoli_file = "ecoli.fasta"
    salmonella_file = "salmonella.fasta"

    print("--- 1. Descargando secuencias ---")
    fetch_genome(ecoli_accession, ecoli_file)
    fetch_genome(salmonella_accession, salmonella_file)

    print("\n--- Leyendo secuencias ---")
    seq_ecoli = read_fasta(ecoli_file)
    seq_salmonella = read_fasta(salmonella_file)
    print(f"Longitud de E. coli: {len(seq_ecoli)} bp")
    print(f"Longitud de Salmonella: {len(seq_salmonella)} bp")

    k_values = [6, 11, 21]
    
    # Analisis de E. coli para responder las preguntas 2, 3, 5
    print("\n" + "="*50)
    print("ANALIZANDO Escherichia coli")
    print("="*50)
    for k in k_values:
        print(f"\nCalculando k-mers para k={k} en E. coli...")
        start_time = time.time()
        counts_ecoli = count_kmers(seq_ecoli, k)
        print(f"Tiempo de cómputo: {time.time() - start_time:.2f} segundos")
        
        # 3. Estadísticas
        print_kmer_stats(counts_ecoli, k)
        
        # 5. Visualizaciones
        if k in [6, 11]:
            plot_top_kmers(counts_ecoli, k, top_n=20, title="E. coli")
            plot_frequency_histogram(counts_ecoli, k)
            # Wordcloud es interesante para k pequeños
            if k == 6:
                plot_wordcloud(counts_ecoli, k)
    
    # 4. Comparación de E. coli y Salmonella
    print("\n" + "="*50)
    print("COMPARANDO SECUENCIAS (E. coli vs Salmonella)")
    print("="*50)
    # Comparación para un tamaño de k-mer más pequeño ya que 21 podría ser muy intensivo en memoria para intersecar
    for k in [6, 11]:
        print(f"\nCalculando k-mers para Salmonella con k={k}...")
        counts_salmonella = count_kmers(seq_salmonella, k)
        counts_ecoli = count_kmers(seq_ecoli, k) # Recalcular o almacenar
        compare_sequences(counts_ecoli, counts_salmonella, "E. coli", "Salmonella", k)

if __name__ == "__main__":
    main()
