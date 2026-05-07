import numpy as np

try:
    import cupy as cp
    cp.array([1, 2, 3])
    GPU_AVAILABLE = True
    BACKEND = "GPU (CuPy — CUDA)"
except Exception:
    GPU_AVAILABLE = False
    BACKEND = "CPU (NumPy)"


def get_backend():
    """Retorna el nombre del backend activo."""
    return BACKEND


def _to_numeric(seq, xp):
    """Convierte una secuencia de caracteres a array numérico."""
    return xp.array([ord(c) for c in seq], dtype=xp.int8)


def _smith_waterman_antidiag(seq1, seq2, match_score=2, mismatch_score=-1,
                              gap_penalty=-2, use_gpu=True):
    if use_gpu and GPU_AVAILABLE:
        xp = cp
    else:
        xp = np

    n = len(seq1)
    m = len(seq2)

    # Convertir secuencias a arrays numéricos
    s1 = _to_numeric(seq1, xp)
    s2 = _to_numeric(seq2, xp)

    # Matriz de scoring — int32 para evitar overflow
    H = xp.zeros((n + 1, m + 1), dtype=xp.int32)

    max_score = 0
    max_i = 0
    max_j = 0

    # Anti-diagonal k va de 2 (primera celda) a n+m (última celda)
    for k in range(2, n + m + 1):
        # Rango de filas válidas para esta anti-diagonal
        i_min = max(1, k - m)
        i_max = min(n, k - 1)

        if i_min > i_max:
            continue

        # Índices vectorizados para toda la anti-diagonal
        i_vals = xp.arange(i_min, i_max + 1, dtype=xp.int64)
        j_vals = k - i_vals  # j = k - i

        # Comparación vectorizada: match o mismatch
        is_match = (s1[i_vals - 1] == s2[j_vals - 1])
        score_diag = xp.where(is_match, match_score, mismatch_score)

        # Tres opciones para cada celda (vectorizado)
        diag = H[i_vals - 1, j_vals - 1] + score_diag
        up = H[i_vals - 1, j_vals] + gap_penalty
        left = H[i_vals, j_vals - 1] + gap_penalty

        # Máximo de las tres opciones y cero (Smith-Waterman local)
        vals = xp.maximum(0, xp.maximum(diag, xp.maximum(up, left)))
        H[i_vals, j_vals] = vals

        # Actualizar máximo global
        if vals.size > 0:
            local_max_idx = int(xp.argmax(vals))
            local_max_val = int(vals[local_max_idx])
            if local_max_val > max_score:
                max_score = local_max_val
                max_i = int(i_vals[local_max_idx])
                max_j = int(j_vals[local_max_idx])

    #CPU
    if xp is not np:
        H_cpu = cp.asnumpy(H)
    else:
        H_cpu = H

    if max_score == 0:
        return 0, "", "", H_cpu, []

    # GPU
    align1, align2, path = _traceback(
        H_cpu, seq1, seq2, max_i, max_j,
        match_score, mismatch_score, gap_penalty
    )

    return max_score, align1, align2, H_cpu, path


def _traceback(H, seq1, seq2, start_i, start_j,
               match_score, mismatch_score, gap_penalty):
    """
    Traceback desde la posición del máximo score.
    Reconstruye el alineamiento óptimo local.
    
    Se ejecuta siempre en CPU (es inherentemente secuencial
    y toca pocas celdas, generalmente < 1000).
    """
    align1 = []
    align2 = []
    path = []

    i, j = start_i, start_j

    while H[i, j] != 0:
        path.append((i, j))
        val = H[i, j]

        # Calcular de dónde vino el valor
        diag_score = match_score if seq1[i - 1] == seq2[j - 1] else mismatch_score
        diag_val = H[i - 1, j - 1] + diag_score
        up_val = H[i - 1, j] + gap_penalty
        left_val = H[i, j - 1] + gap_penalty

        if val == diag_val:
            align1.append(seq1[i - 1])
            align2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif val == up_val:
            align1.append(seq1[i - 1])
            align2.append('-')
            i -= 1
        elif val == left_val:
            align1.append('-')
            align2.append(seq2[j - 1])
            j -= 1
        else:
            # Seguridad: si ninguna coincide (error numérico), salir
            break

    align1 = "".join(reversed(align1))
    align2 = "".join(reversed(align2))
    
    return align1, align2, path


def smith_waterman(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-2):
    try:
        return _smith_waterman_antidiag(
            seq1, seq2, match_score, mismatch_score, gap_penalty,
            use_gpu=True
        )
    except Exception as e:
        if GPU_AVAILABLE:
            print(f"  ⚠ Error en GPU: {e}")
            print(f"  → Reintentando con CPU...")
            return _smith_waterman_antidiag(
                seq1, seq2, match_score, mismatch_score, gap_penalty,
                use_gpu=False
            )
        raise
