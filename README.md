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

- **Interactive 3D CGR Visualization** — rotatable and zoomable point clouds in a 3D tetrahedral space
- **Web Dashboard** — modern, responsive Flask web application with dynamic **Plotly.js** 3D plots and heatmaps
- **Desktop GUI** — lightweight Tkinter + Matplotlib interface for sequence editing and quick local analysis
- **Pairwise Similarity Matrix** — heatmap of distances between all loaded genomic sequences
- **Multiple Distance Metrics** — Euclidean, Manhattan, Cosine, Pearson Correlation
- **Nucleotide Composition Bars** — A/T/G/C frequency breakdown per sequence
- **FASTA Import** — load standard `.fasta` / `.fa` files or paste text
- **Sequence Editor** — select any loaded sequence to load its contents back into inputs for editing or re-adding
- **Export** — save interactive figures (Plotly HTML/PNG/SVG/PDF) and distance matrices (CSV)
- **CLI Interface** — headless analysis for batch processing
- **Sample Sequences** — 5 built-in sequences (Human BRCA1, Mouse Brca1, E. coli 16S, Yeast ACT1, Synthetic)

---

## Installation

```bash
# 1. Install dependencies
pip install -r requirements.txt
pip install flask  # (Optional: required for running the web application)

# 2. Launch Web Application
python web_app.py

# 3. Launch Desktop GUI
python app.py

# 4. (Optional) Run CLI analysis
python analyze.py
python analyze.py -f data/sample_sequences.fasta --plot --output ./output
```

**Python 3.9+** is required. Tkinter must be available (included with most Python installs).

---

## Web Application Usage

1. Launch the web server using `python web_app.py`.
2. Open your browser and navigate to **`http://127.0.0.1:5000`**.
3. Use the **Settings** card at the top of the sidebar to configure K-mer size and distance metrics (compact 2x2 grid layout).
4. Click **Load Samples** in the header or use the **Sequences** card to add custom DNA/FASTA sequences.
5. Click **▶ Run Analysis** to render the interactive Plotly 3D plot and distance matrices.
6. Hover, rotate, and zoom directly on the 3D canvas. Click on a loaded sequence in the list to reload its name and text back into the form fields for quick editing or re-adding.

---

## GUI Usage

| Panel | Description |
|-------|-------------|
| **Sequences tab** | Add/remove sequences, import FASTA files, generate random sequences, or click **Samples** to re-add the default sample data. Click any list entry to load it back into input fields for editing. |
| **Settings tab** | Set k-mer size (3–8), select distance metric, then click Run Analysis or view single sequence CGR. |
| **Results tab** | Pairwise distance table and per-sequence statistics. |
| **Canvas** | Interactive 3D plots — click and drag directly to rotate; use the toolbar to zoom and save. |

### Quick Start
1. Launch `python app.py`
2. 5 sample sequences are pre-loaded.
3. Go to **Settings** → click **▶ Run Analysis**
4. Rotate the 3D views, inspect the distance matrix.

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
├── app.py                  # Main Desktop GUI application (Tkinter)
├── web_app.py              # Flask Web application entry point
├── analyze.py              # CLI analysis tool
├── requirements.txt
├── README.md
├── templates/
│   └── index.html          # Web App front-end HTML layout
├── static/
│   ├── app.js              # Web App controller & Plotly plotting
│   └── style.css           # Custom styling (modern dark mode, HSL themes)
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
