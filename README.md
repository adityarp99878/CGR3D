# 3D Chaos Game Representation (CGR) — DNA Sequence Similarity Analyzer

A Python application for quantifying DNA sequence similarity using 3D Chaos Game
Representation (CGR). Visualize, compare, and analyze genomic sequences through
the geometric lens of frequency CGR in three-dimensional tetrahedral space.

---

## What is 3D CGR?

The **Chaos Game Representation** maps DNA sequences into geometric space using an
iterative process:

1. Place the four DNA bases (A, T, G, C) at the four vertices of a regular tetrahedron
   in 3D space.
2. Start at the centroid.
3. For each nucleotide in the sequence, move halfway toward that base's vertex.
4. Record each intermediate point.

The resulting point cloud encodes the local composition and ordering of the sequence.
Similar sequences produce visually and numerically similar CGR patterns.

**Frequency CGR (FCGR)** extends this by computing the relative frequency of all
k-mers within each CGR region — creating a fixed-length feature vector that enables
quantitative comparison.

---

## Features

- **Interactive 3D CGR Visualization** — rotatable point clouds for each sequence
- **Pairwise Similarity Matrix** — heatmap of distances between all loaded sequences
- **Multiple Distance Metrics** — Euclidean, Manhattan, Cosine, Pearson Correlation
- **Nucleotide Composition Bars** — A/T/G/C breakdown per sequence
- **FASTA Import** — load standard `.fasta` / `.fa` files
- **Export** — save figures (PNG/SVG/PDF) and distance matrices (CSV)
- **CLI Interface** — headless analysis for batch processing
- **Sample Sequences** — 5 built-in sequences (Human BRCA1, Mouse Brca1, E. coli 16S, Yeast ACT1, Synthetic)

---

## Installation

```bash
# 1. Install dependencies
pip install -r requirements.txt

# 2. Launch GUI
python app.py

# 3. (Optional) Run CLI analysis
python analyze.py
python analyze.py -f data/sample_sequences.fasta --plot --output ./output
```

**Python 3.9+** is required. Tkinter must be available (included with most Python installs).

---

## GUI Usage

| Panel | Description |
|-------|-------------|
| **Sequences tab** | Add/remove sequences, import FASTA files, generate random sequences |
| **Settings tab** | Set k-mer size (3–8), distance metric, then click Run Analysis |
| **Results tab** | Pairwise distance table and per-sequence statistics |
| **Canvas** | Interactive 3D plots — use the toolbar to rotate, zoom, and save |

### Quick Start
1. Launch `python app.py`
2. 5 sample sequences are pre-loaded
3. Go to **Settings** → click **▶ Run Analysis**
4. Rotate the 3D views, inspect the distance matrix

---

## CLI Usage

```bash
# Run on sample sequences (default)
python analyze.py

# Load your own FASTA file
python analyze.py -f my_sequences.fasta

# Custom k-mer and metric with figure output
python analyze.py -f seqs.fa -k 7 -m cosine --plot --output ./results

# All options
python analyze.py --help
```

---

## Project Structure

```
cgr3d_project/
├── app.py                  # Main GUI application (Tkinter)
├── analyze.py              # CLI analysis tool
├── requirements.txt
├── README.md
├── src/
│   ├── cgr3d.py            # Core CGR algorithm (FCGR, distances, similarity matrix)
│   ├── sequence_utils.py   # FASTA parser, validators, sample sequences
│   └── visualization.py    # Matplotlib 3D plots, heatmaps, composition bars
└── data/
    └── sample_sequences.fasta
```

---

## Mathematics

### Tetrahedron Vertices
```
A = (0.0, 0.0, 0.0)
T = (1.0, 0.0, 0.0)
G = (0.5, √3/2, 0.0)
C = (0.5, √3/6, √6/3)
```

### CGR Iteration
```
P₀ = centroid(A, T, G, C)
Pᵢ = (Pᵢ₋₁ + vertex(sᵢ)) / 2
```

### FCGR Feature Vector
For k-mer length k, compute the normalized frequency of all 4^k k-mers.
This gives a 4^k dimensional vector used for distance computation.

### Distance Metrics
- **Euclidean**: `‖f₁ - f₂‖₂`
- **Manhattan**: `‖f₁ - f₂‖₁`
- **Cosine**: `(f₁ · f₂) / (‖f₁‖ ‖f₂‖)`
- **Pearson**: `corr(f₁, f₂)`

---

## References

- Jeffrey, H.J. (1990). *Chaos game representation of gene structure.* Nucleic Acids Research.
- Almeida, J.S. et al. (2001). *Analysis of genomic sequences by Chaos Game Representation.*
- Wang, Y. et al. (2014). *3D Chaos Game Representation for DNA sequences.*

---

## License

MIT License. Free to use, modify, and distribute.
