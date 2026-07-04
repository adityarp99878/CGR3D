"""
3D Chaos Game Representation (CGR) for DNA Sequence Analysis
Core algorithm module
"""

import numpy as np
from itertools import product


# Tetrahedral vertices for A, T, G, C in 3D space
CGR_VERTICES = {
    'A': np.array([0.0, 0.0, 0.0]),
    'T': np.array([1.0, 0.0, 0.0]),
    'G': np.array([0.5, np.sqrt(3)/2, 0.0]),
    'C': np.array([0.5, np.sqrt(3)/6, np.sqrt(6)/3])
}

COMPLEMENT = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}


def generate_cgr3d(sequence: str) -> np.ndarray:
    """
    Generate 3D CGR points for a DNA sequence.
    Returns array of shape (N, 3).
    """
    sequence = sequence.upper().strip()
    valid = set('ATGC')
    sequence = ''.join(c for c in sequence if c in valid)

    if not sequence:
        return np.array([]).reshape(0, 3)

    points = []
    current = np.array([0.5, np.sqrt(3)/12, np.sqrt(6)/12])  # centroid start

    for base in sequence:
        if base in CGR_VERTICES:
            vertex = CGR_VERTICES[base]
            current = (current + vertex) / 2.0
            points.append(current.copy())

    return np.array(points)


def compute_fcgr3d(sequence: str, k: int = 6) -> np.ndarray:
    """
    Compute 3D Frequency CGR (FCGR) - frequency matrix in 3D CGR space.
    Returns normalized frequency vector over all k-mers.
    """
    sequence = sequence.upper().strip()
    valid = set('ATGC')
    sequence = ''.join(c for c in sequence if c in valid)

    if len(sequence) < k:
        return np.zeros(4**k)

    # Build k-mer index
    bases = ['A', 'T', 'G', 'C']
    kmers = [''.join(p) for p in product(bases, repeat=k)]
    kmer_index = {km: i for i, km in enumerate(kmers)}

    freq = np.zeros(4**k)
    n = len(sequence) - k + 1
    for i in range(n):
        kmer = sequence[i:i+k]
        if kmer in kmer_index:
            freq[kmer_index[kmer]] += 1

    total = freq.sum()
    if total > 0:
        freq /= total

    return freq


def euclidean_distance(seq1: str, seq2: str, k: int = 6) -> float:
    f1 = compute_fcgr3d(seq1, k)
    f2 = compute_fcgr3d(seq2, k)
    return float(np.linalg.norm(f1 - f2))


def cosine_similarity(seq1: str, seq2: str, k: int = 6) -> float:
    f1 = compute_fcgr3d(seq1, k)
    f2 = compute_fcgr3d(seq2, k)
    norm1 = np.linalg.norm(f1)
    norm2 = np.linalg.norm(f2)
    if norm1 == 0 or norm2 == 0:
        return 0.0
    return float(np.dot(f1, f2) / (norm1 * norm2))


def manhattan_distance(seq1: str, seq2: str, k: int = 6) -> float:
    f1 = compute_fcgr3d(seq1, k)
    f2 = compute_fcgr3d(seq2, k)
    return float(np.sum(np.abs(f1 - f2)))


def pearson_correlation(seq1: str, seq2: str, k: int = 6) -> float:
    f1 = compute_fcgr3d(seq1, k)
    f2 = compute_fcgr3d(seq2, k)
    if np.std(f1) == 0 or np.std(f2) == 0:
        return 0.0
    return float(np.corrcoef(f1, f2)[0, 1])


def compute_all_distances(seq1: str, seq2: str, k: int = 6) -> dict:
    return {
        'euclidean': euclidean_distance(seq1, seq2, k),
        'cosine_similarity': cosine_similarity(seq1, seq2, k),
        'manhattan': manhattan_distance(seq1, seq2, k),
        'pearson_correlation': pearson_correlation(seq1, seq2, k),
    }


def gc_content(sequence: str) -> float:
    seq = sequence.upper()
    gc = seq.count('G') + seq.count('C')
    total = sum(seq.count(b) for b in 'ATGC')
    return gc / total if total > 0 else 0.0


def base_composition(sequence: str) -> dict:
    seq = sequence.upper()
    total = sum(seq.count(b) for b in 'ATGC')
    if total == 0:
        return {b: 0.0 for b in 'ATGC'}
    return {b: seq.count(b) / total for b in 'ATGC'}


def pairwise_similarity_matrix(sequences: dict, k: int = 6, metric: str = 'euclidean') -> tuple:
    names = list(sequences.keys())
    n = len(names)
    matrix = np.zeros((n, n))

    metric_fn = {
        'euclidean': euclidean_distance,
        'manhattan': manhattan_distance,
        'cosine': cosine_similarity,
        'pearson': pearson_correlation,
    }.get(metric, euclidean_distance)

    for i in range(n):
        for j in range(n):
            if i == j:
                matrix[i][j] = 0.0 if metric in ['euclidean', 'manhattan'] else 1.0
            elif i < j:
                val = metric_fn(sequences[names[i]], sequences[names[j]], k)
                matrix[i][j] = val
                matrix[j][i] = val

    return names, matrix
