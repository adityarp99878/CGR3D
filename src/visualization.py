"""
Visualization module for 3D CGR analysis
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from mpl_toolkits.mplot3d import Axes3D
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.patches as mpatches
from src.cgr3d import generate_cgr3d, CGR_VERTICES, pairwise_similarity_matrix, base_composition, gc_content
import io
import os


BIO_DARK = '#0D1117'
BIO_ACCENT = '#00FF88'
BIO_BLUE = '#00BFFF'
BIO_PURPLE = '#9B59FF'
BIO_ORANGE = '#FF6B35'
BIO_PINK = '#FF4D8C'
BASE_COLORS = {'A': '#00FF88', 'T': '#FF4D8C', 'G': '#FFD700', 'C': '#00BFFF'}

cgr_cmap = LinearSegmentedColormap.from_list(
    'cgr_bio', ['#0D1117', '#0a2a3a', '#00BFFF', '#00FF88', '#FFD700', '#FF6B35'], N=256
)


def style_3d_ax(ax):
    ax.set_facecolor(BIO_DARK)
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False
    ax.xaxis.pane.set_edgecolor('#1a2a3a')
    ax.yaxis.pane.set_edgecolor('#1a2a3a')
    ax.zaxis.pane.set_edgecolor('#1a2a3a')
    ax.tick_params(colors='#4a6a8a', labelsize=7)
    ax.xaxis.label.set_color('#4a6a8a')
    ax.yaxis.label.set_color('#4a6a8a')
    ax.zaxis.label.set_color('#4a6a8a')
    for spine in ax.spines.values():
        spine.set_visible(False)


def plot_cgr3d_single(sequence: str, name: str = "Sequence", ax=None, show_vertices=True):
    """Plot a single 3D CGR scatter."""
    points = generate_cgr3d(sequence)
    standalone = ax is None
    if standalone:
        fig = plt.figure(figsize=(8, 7), facecolor=BIO_DARK)
        ax = fig.add_subplot(111, projection='3d')
    
    style_3d_ax(ax)

    if len(points) > 0:
        n = len(points)
        colors = plt.cm.plasma(np.linspace(0.1, 0.9, n))
        ax.scatter(points[:, 0], points[:, 1], points[:, 2],
                   c=colors, s=1.2, alpha=0.55, linewidths=0)

    if show_vertices:
        for base, v in CGR_VERTICES.items():
            c = BASE_COLORS[base]
            ax.scatter(*v, s=120, color=c, zorder=10, edgecolors='white', linewidths=0.8)
            ax.text(v[0], v[1], v[2] + 0.06, base,
                    fontsize=11, color=c, fontweight='bold', ha='center')

    ax.set_title(name, color=BIO_ACCENT, fontsize=10, pad=8)
    ax.set_xlabel('X', labelpad=4, fontsize=7)
    ax.set_ylabel('Y', labelpad=4, fontsize=7)
    ax.set_zlabel('Z', labelpad=4, fontsize=7)

    if standalone:
        plt.tight_layout()
        return fig
    return ax


def plot_cgr3d_comparison(sequences: dict, k: int = 6, metric: str = 'euclidean'):
    """Full comparison dashboard: CGR plots + heatmap + stats."""
    names = list(sequences.keys())
    n = len(names)

    fig = plt.figure(figsize=(max(14, n * 3.5), 14), facecolor=BIO_DARK)
    fig.patch.set_facecolor(BIO_DARK)

    # Title
    fig.text(0.5, 0.97, '3D Chaos Game Representation — DNA Sequence Analysis',
             ha='center', va='top', color=BIO_ACCENT, fontsize=15, fontweight='bold',
             fontfamily='monospace')
    fig.text(0.5, 0.945, f'k-mer size: {k}  |  metric: {metric}',
             ha='center', va='top', color='#4a6a8a', fontsize=9, fontfamily='monospace')

    # Layout: row1 = CGR plots, row2 = heatmap + bar charts
    top_cols = n
    gs_top = gridspec.GridSpec(1, top_cols, top=0.92, bottom=0.5,
                               left=0.04, right=0.98, wspace=0.1)
    gs_bot = gridspec.GridSpec(1, 2, top=0.44, bottom=0.06,
                               left=0.04, right=0.98, wspace=0.3)

    # 3D CGR plots
    for i, (name, seq) in enumerate(sequences.items()):
        ax = fig.add_subplot(gs_top[0, i], projection='3d')
        short = name[:18] + '…' if len(name) > 18 else name
        plot_cgr3d_single(seq, short, ax=ax)

    # Pairwise distance heatmap
    ax_heat = fig.add_subplot(gs_bot[0, 0])
    ax_heat.set_facecolor(BIO_DARK)
    mat_names, dist_matrix = pairwise_similarity_matrix(sequences, k=k, metric=metric)
    labels = [n[:14] + '…' if len(n) > 14 else n for n in mat_names]
    im = ax_heat.imshow(dist_matrix, cmap=cgr_cmap, aspect='auto')
    ax_heat.set_xticks(range(len(labels)))
    ax_heat.set_yticks(range(len(labels)))
    ax_heat.set_xticklabels(labels, rotation=40, ha='right', fontsize=8, color='#aaccdd')
    ax_heat.set_yticklabels(labels, fontsize=8, color='#aaccdd')
    for i in range(len(labels)):
        for j in range(len(labels)):
            ax_heat.text(j, i, f'{dist_matrix[i, j]:.3f}',
                         ha='center', va='center', fontsize=7,
                         color='white' if dist_matrix[i, j] > dist_matrix.max() * 0.5 else '#aaccdd')
    cbar = plt.colorbar(im, ax=ax_heat, fraction=0.04, pad=0.02)
    cbar.ax.tick_params(colors='#4a6a8a', labelsize=7)
    ax_heat.set_title(f'Pairwise {metric.title()} Distance Matrix',
                      color=BIO_ACCENT, fontsize=10, pad=8)
    ax_heat.tick_params(colors='#4a6a8a')
    for sp in ax_heat.spines.values():
        sp.set_edgecolor('#1a3a5a')

    # Base composition bars
    ax_bar = fig.add_subplot(gs_bot[0, 1])
    ax_bar.set_facecolor(BIO_DARK)
    bar_w = 0.18
    x = np.arange(n)
    for bi, base in enumerate('ATGC'):
        vals = [base_composition(seq).get(base, 0) * 100 for seq in sequences.values()]
        bars = ax_bar.bar(x + bi * bar_w, vals, bar_w,
                          label=base, color=BASE_COLORS[base], alpha=0.85, edgecolor='none')
    ax_bar.set_xticks(x + bar_w * 1.5)
    ax_bar.set_xticklabels(labels, rotation=35, ha='right', fontsize=8, color='#aaccdd')
    ax_bar.set_ylabel('Base Frequency (%)', color='#4a6a8a', fontsize=8)
    ax_bar.set_title('Nucleotide Composition', color=BIO_ACCENT, fontsize=10, pad=8)
    ax_bar.tick_params(colors='#4a6a8a')
    ax_bar.set_facecolor('#0a1520')
    for sp in ax_bar.spines.values():
        sp.set_edgecolor('#1a3a5a')
    ax_bar.legend(loc='upper right', fontsize=8, facecolor='#0a1520', edgecolor='#1a3a5a',
                  labelcolor='white')
    ax_bar.yaxis.grid(True, color='#1a3a5a', linestyle='--', alpha=0.5)
    ax_bar.set_axisbelow(True)

    return fig


def save_figure(fig, path: str, dpi: int = 150):
    fig.savefig(path, dpi=dpi, bbox_inches='tight', facecolor=fig.get_facecolor())
    plt.close(fig)


def fig_to_bytes(fig, dpi: int = 120) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi, bbox_inches='tight',
                facecolor=fig.get_facecolor())
    buf.seek(0)
    plt.close(fig)
    return buf.read()
