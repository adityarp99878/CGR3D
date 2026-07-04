"""
CLI tool for 3D CGR DNA similarity analysis
Usage: python analyze.py [options]
"""

import argparse
import sys
import os
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from src.cgr3d import compute_all_distances, pairwise_similarity_matrix, gc_content, base_composition
from src.sequence_utils import parse_fasta_file, validate_sequence, SAMPLE_SEQUENCES
from src.visualization import plot_cgr3d_comparison, plot_cgr3d_single, save_figure


def print_banner():
    print('\n' + '═'*60)
    print('  3D CHAOS GAME REPRESENTATION — DNA SIMILARITY ANALYZER')
    print('═'*60 + '\n')


def run_pairwise(sequences, k, metric, output_dir):
    names, matrix = pairwise_similarity_matrix(sequences, k=k, metric=metric)
    print(f'\n  Pairwise {metric} (k={k})\n  ' + '─'*50)
    header = f"{'':24}" + ''.join(f'{n[:12]:>14}' for n in names)
    print('  ' + header)
    for i, name in enumerate(names):
        row = f'  {name[:22]:<24}' + ''.join(f'{matrix[i][j]:>14.6f}' for j in range(len(names)))
        print(row)
    print()

    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
        csv_path = os.path.join(output_dir, f'similarity_matrix_k{k}_{metric}.csv')
        with open(csv_path, 'w') as f:
            f.write(',' + ','.join(names) + '\n')
            for i, row in enumerate(matrix):
                f.write(names[i] + ',' + ','.join(f'{v:.6f}' for v in row) + '\n')
        print(f'  CSV saved: {csv_path}')


def run_stats(sequences):
    print(f'\n  Sequence Statistics\n  ' + '─'*50)
    for name, seq in sequences.items():
        gc = gc_content(seq)
        comp = base_composition(seq)
        print(f'  {name[:30]:<32}  len={len(seq):>7,} bp  '
              f'GC={gc*100:.1f}%  '
              f'A={comp["A"]*100:.1f}%  T={comp["T"]*100:.1f}%  '
              f'G={comp["G"]*100:.1f}%  C={comp["C"]*100:.1f}%')
    print()


def main():
    parser = argparse.ArgumentParser(
        description='3D CGR DNA Sequence Similarity Analysis',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python analyze.py                              # Run on built-in samples
  python analyze.py -f seqs.fasta              # Load FASTA file
  python analyze.py -k 7 -m cosine             # Custom k-mer and metric
  python analyze.py --plot --output ./results  # Save figure to directory
        """
    )
    parser.add_argument('-f', '--fasta', help='FASTA file path')
    parser.add_argument('-k', '--kmer', type=int, default=6, help='k-mer size (default: 6)')
    parser.add_argument('-m', '--metric', default='euclidean',
                        choices=['euclidean', 'manhattan', 'cosine', 'pearson'],
                        help='Distance metric (default: euclidean)')
    parser.add_argument('--plot', action='store_true', help='Generate and save plots')
    parser.add_argument('--output', default='./output', help='Output directory')
    parser.add_argument('--no-sample', action='store_true', help='Skip built-in sample sequences')
    args = parser.parse_args()

    print_banner()

    # Load sequences
    sequences = {}
    if args.fasta:
        print(f'  Loading: {args.fasta}')
        sequences = parse_fasta_file(args.fasta)
        print(f'  Loaded {len(sequences)} sequences.')
    
    if not args.no_sample and not sequences:
        print('  Using built-in sample sequences...')
        for name, seq in list(SAMPLE_SEQUENCES.items())[:4]:
            ok, cleaned, _ = validate_sequence(seq)
            if ok:
                sequences[name] = cleaned
        print(f'  Loaded {len(sequences)} sample sequences.')

    if not sequences:
        print('  No sequences loaded. Use -f <fasta_file> or remove --no-sample flag.')
        sys.exit(1)

    run_stats(sequences)
    run_pairwise(sequences, k=args.kmer, metric=args.metric, output_dir=args.output if args.plot else None)

    if args.plot:
        print('  Generating plots...')
        os.makedirs(args.output, exist_ok=True)
        fig = plot_cgr3d_comparison(sequences, k=args.kmer, metric=args.metric)
        out_path = os.path.join(args.output, f'cgr3d_comparison_k{args.kmer}_{args.metric}.png')
        save_figure(fig, out_path, dpi=150)
        print(f'  Figure saved: {out_path}')

    print('  Done.\n')


if __name__ == '__main__':
    main()
