"""
3D CGR DNA Sequence Similarity Analyzer — Flask Web Application
"""

import os
import sys
import json
import random

from flask import Flask, render_template, request, jsonify

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from src.cgr3d import (
    generate_cgr3d, CGR_VERTICES,
    base_composition, gc_content, pairwise_similarity_matrix
)
from src.sequence_utils import (
    parse_fasta, validate_sequence,
    generate_random_sequence, SAMPLE_SEQUENCES
)

app = Flask(__name__)


@app.route('/')
def index():
    return render_template('index.html')


@app.route('/api/samples', methods=['GET'])
def get_samples():
    """Return sample sequence names and lengths."""
    samples = {}
    for name, seq in SAMPLE_SEQUENCES.items():
        _, cleaned, _ = validate_sequence(seq)
        samples[name] = cleaned
    return jsonify(samples)


@app.route('/api/random', methods=['GET'])
def get_random():
    length = int(request.args.get('length', 600))
    gc_bias = float(request.args.get('gc_bias', 0.5))
    seq = generate_random_sequence(length, gc_bias)
    idx = random.randint(1000, 9999)
    return jsonify({'name': f'Random_{idx}', 'sequence': seq})


@app.route('/api/parse_fasta', methods=['POST'])
def parse_fasta_endpoint():
    """Parse FASTA text pasted by the user."""
    data = request.get_json()
    text = data.get('text', '')
    seqs = parse_fasta(text)
    result = {}
    for name, seq in seqs.items():
        ok, cleaned, warn = validate_sequence(seq)
        if ok and cleaned:
            result[name] = {'sequence': cleaned, 'warning': warn}
    return jsonify(result)


@app.route('/api/validate', methods=['POST'])
def validate_sequence_endpoint():
    data = request.get_json()
    seq = data.get('sequence', '')
    ok, cleaned, warn = validate_sequence(seq)
    return jsonify({'valid': ok, 'cleaned': cleaned, 'warning': warn})


@app.route('/api/analyze', methods=['POST'])
def analyze():
    """Run full analysis on submitted sequences."""
    data = request.get_json()
    sequences_raw = data.get('sequences', {})
    k = int(data.get('k', 6))
    metric = data.get('metric', 'euclidean')

    # Validate sequences
    sequences = {}
    for name, seq in sequences_raw.items():
        ok, cleaned, _ = validate_sequence(seq)
        if ok and cleaned:
            sequences[name] = cleaned

    if len(sequences) < 1:
        return jsonify({'error': 'No valid sequences provided.'}), 400

    # Per-sequence stats
    stats = {}
    cgr_traces = {}
    for name, seq in sequences.items():
        comp = base_composition(seq)
        gc = gc_content(seq)
        stats[name] = {
            'length': len(seq),
            'gc': round(gc * 100, 2),
            'A': round(comp['A'] * 100, 2),
            'T': round(comp['T'] * 100, 2),
            'G': round(comp['G'] * 100, 2),
            'C': round(comp['C'] * 100, 2),
        }
        # CGR 3D points (downsample if long)
        pts = generate_cgr3d(seq)
        if len(pts) > 2000:
            step = len(pts) // 2000
            pts = pts[::step]
        cgr_traces[name] = pts.tolist()

    # Pairwise similarity matrix
    distance_matrix = None
    names_list = list(sequences.keys())
    if len(sequences) >= 2:
        names_list, dist_matrix = pairwise_similarity_matrix(sequences, k=k, metric=metric)
        distance_matrix = {
            'names': list(names_list),
            'matrix': dist_matrix.tolist()
        }

    # Build tetrahedron edges for visualization
    verts = {b: v.tolist() for b, v in CGR_VERTICES.items()}

    return jsonify({
        'stats': stats,
        'cgr_traces': cgr_traces,
        'distance_matrix': distance_matrix,
        'vertices': verts,
        'k': k,
        'metric': metric,
    })


if __name__ == '__main__':
    print("Starting 3D CGR Web App at http://127.0.0.1:5000")
    app.run(debug=True, port=5000)
