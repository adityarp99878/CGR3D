"""
3D CGR DNA Sequence Similarity Analyzer
Main GUI Application (Tkinter + Matplotlib)
"""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import threading
import os
import sys
import numpy as np
import matplotlib
matplotlib.use('TkAgg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from mpl_toolkits.mplot3d import Axes3D

# Make sure src is importable
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from src.cgr3d import (generate_cgr3d, CGR_VERTICES, compute_all_distances,
                        base_composition, gc_content, pairwise_similarity_matrix)
from src.sequence_utils import (parse_fasta, parse_fasta_file, validate_sequence,
                                 generate_random_sequence, SAMPLE_SEQUENCES)
from src.visualization import (plot_cgr3d_single, plot_cgr3d_comparison, save_figure,
                                BIO_DARK, BIO_ACCENT, BIO_BLUE, BASE_COLORS, cgr_cmap)


# ─── Color Palette ───────────────────────────────────────────────────────────
C = {
    'bg':       '#0D1117',
    'panel':    '#0a1520',
    'card':     '#0f1e2e',
    'border':   '#1a3a5a',
    'accent':   '#00FF88',
    'blue':     '#00BFFF',
    'purple':   '#9B59FF',
    'orange':   '#FF6B35',
    'pink':     '#FF4D8C',
    'text':     '#c8d8e8',
    'muted':    '#4a6a8a',
    'white':    '#eaf4ff',
    'input_bg': '#071018',
}

FONT_MONO = ('Courier New', 10)
FONT_MONO_SM = ('Courier New', 9)
FONT_HEAD = ('Courier New', 13, 'bold')
FONT_TITLE = ('Courier New', 16, 'bold')
FONT_LABEL = ('Courier New', 10)


class CGR3DApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title('3D CGR — DNA Sequence Similarity Analyzer')
        self.geometry('1400x860')
        self.minsize(1100, 700)
        self.configure(bg=C['bg'])
        self.resizable(True, True)

        self.sequences = {}          # {name: sequence}
        self.current_fig = None
        self._build_styles()
        self._build_ui()
        self._load_sample_sequences()

    # ── Styles ──────────────────────────────────────────────────────────────
    def _build_styles(self):
        s = ttk.Style(self)
        s.theme_use('clam')
        s.configure('TFrame', background=C['bg'])
        s.configure('Card.TFrame', background=C['card'])
        s.configure('Panel.TFrame', background=C['panel'])
        s.configure('TLabel', background=C['bg'], foreground=C['text'],
                    font=FONT_LABEL)
        s.configure('Head.TLabel', background=C['bg'], foreground=C['accent'],
                    font=FONT_HEAD)
        s.configure('Muted.TLabel', background=C['bg'], foreground=C['muted'],
                    font=FONT_MONO_SM)
        s.configure('Card.TLabel', background=C['card'], foreground=C['text'],
                    font=FONT_LABEL)
        s.configure('TNotebook', background=C['bg'], borderwidth=0)
        s.configure('TNotebook.Tab', background=C['panel'], foreground=C['muted'],
                    font=FONT_MONO_SM, padding=[12, 5])
        s.map('TNotebook.Tab',
              background=[('selected', C['card'])],
              foreground=[('selected', C['accent'])])
        s.configure('TCombobox', fieldbackground=C['input_bg'], background=C['panel'],
                    foreground=C['text'], selectbackground=C['border'],
                    font=FONT_MONO_SM)
        s.configure('TScrollbar', background=C['panel'], troughcolor=C['bg'],
                    arrowcolor=C['muted'])
        s.configure('TSpinbox', background=C['input_bg'], foreground=C['text'],
                    fieldbackground=C['input_bg'], font=FONT_MONO_SM)

    # ── Main UI ─────────────────────────────────────────────────────────────
    def _build_ui(self):
        # Header
        hdr = tk.Frame(self, bg=C['bg'], bd=0)
        hdr.pack(fill='x', padx=16, pady=(12, 0))
        tk.Label(hdr, text='⬡  3D CHAOS GAME REPRESENTATION', bg=C['bg'],
                 fg=C['accent'], font=FONT_TITLE).pack(side='left')
        tk.Label(hdr, text='DNA Sequence Similarity Analyzer',
                 bg=C['bg'], fg=C['muted'], font=FONT_MONO_SM).pack(side='left', padx=12)

        # Separator
        tk.Frame(self, bg=C['border'], height=1).pack(fill='x', padx=16, pady=6)

        # Body: left panel + right viz
        body = tk.Frame(self, bg=C['bg'])
        body.pack(fill='both', expand=True, padx=12, pady=4)

        self._build_left_panel(body)
        self._build_right_panel(body)

        # Status bar
        self.status_var = tk.StringVar(value='Ready. Load sequences to begin analysis.')
        sb = tk.Label(self, textvariable=self.status_var, bg=C['panel'],
                      fg=C['muted'], font=FONT_MONO_SM, anchor='w', padx=10)
        sb.pack(fill='x', side='bottom', pady=(4, 0))

    def _build_left_panel(self, parent):
        lp = tk.Frame(parent, bg=C['bg'], width=340)
        lp.pack(side='left', fill='y', padx=(0, 8))
        lp.pack_propagate(False)

        notebook = ttk.Notebook(lp)
        notebook.pack(fill='both', expand=True)

        # ── Tab 1: Sequences ─────────────────────────────────────────────
        seq_tab = ttk.Frame(notebook, style='Panel.TFrame')
        notebook.add(seq_tab, text=' Sequences ')
        self._build_seq_tab(seq_tab)

        # ── Tab 2: Analysis Settings ─────────────────────────────────────
        cfg_tab = ttk.Frame(notebook, style='Panel.TFrame')
        notebook.add(cfg_tab, text=' Settings ')
        self._build_cfg_tab(cfg_tab)

        # ── Tab 3: Results ───────────────────────────────────────────────
        res_tab = ttk.Frame(notebook, style='Panel.TFrame')
        notebook.add(res_tab, text=' Results ')
        self._build_results_tab(res_tab)

    def _build_seq_tab(self, parent):
        pad = {'padx': 8, 'pady': 4}

        # Loaded sequences list
        tk.Label(parent, text='LOADED SEQUENCES', bg=C['panel'],
                 fg=C['accent'], font=FONT_MONO_SM).pack(anchor='w', **pad)

        list_frame = tk.Frame(parent, bg=C['border'], bd=1)
        list_frame.pack(fill='x', padx=8, pady=2)
        self.seq_listbox = tk.Listbox(list_frame, bg=C['input_bg'], fg=C['text'],
                                       font=FONT_MONO_SM, selectbackground=C['border'],
                                       selectforeground=C['accent'], height=8,
                                       activestyle='none', relief='flat', bd=0)
        self.seq_listbox.pack(fill='x')
        self.seq_listbox.bind('<<ListboxSelect>>', self._on_seq_select)

        # Buttons row
        btn_row = tk.Frame(parent, bg=C['panel'])
        btn_row.pack(fill='x', padx=8, pady=4)
        self._btn(btn_row, 'Remove', self._remove_seq, C['pink']).pack(side='left', padx=2)
        self._btn(btn_row, 'Samples', self._load_sample_sequences, C['blue']).pack(side='left', padx=2)
        self._btn(btn_row, 'Clear All', self._clear_seqs, C['muted']).pack(side='left', padx=2)

        # Input area
        tk.Label(parent, text='ADD SEQUENCE', bg=C['panel'],
                 fg=C['accent'], font=FONT_MONO_SM).pack(anchor='w', **pad)

        tk.Label(parent, text='Name:', bg=C['panel'], fg=C['muted'],
                 font=FONT_MONO_SM).pack(anchor='w', padx=8)
        self.name_var = tk.StringVar(value='Seq_1')
        tk.Entry(parent, textvariable=self.name_var, bg=C['input_bg'],
                 fg=C['text'], font=FONT_MONO_SM, insertbackground=C['accent'],
                 relief='flat', bd=4).pack(fill='x', padx=8, pady=2)

        tk.Label(parent, text='Sequence (A/T/G/C):', bg=C['panel'], fg=C['muted'],
                 font=FONT_MONO_SM).pack(anchor='w', padx=8)
        self.seq_text = scrolledtext.ScrolledText(parent, height=6, bg=C['input_bg'],
                                                   fg=C['text'], font=FONT_MONO_SM,
                                                   insertbackground=C['accent'],
                                                   wrap='word', relief='flat', bd=4)
        self.seq_text.pack(fill='x', padx=8, pady=2)

        # Add / import buttons
        add_row = tk.Frame(parent, bg=C['panel'])
        add_row.pack(fill='x', padx=8, pady=4)
        self._btn(add_row, '+ Add', self._add_sequence, C['accent']).pack(side='left', padx=2)
        self._btn(add_row, 'FASTA File', self._import_fasta, C['blue']).pack(side='left', padx=2)
        self._btn(add_row, 'Random', self._add_random, C['purple']).pack(side='left', padx=2)

        # Sequence info
        self.seq_info_var = tk.StringVar(value='No sequence selected.')
        tk.Label(parent, textvariable=self.seq_info_var, bg=C['panel'],
                 fg=C['muted'], font=FONT_MONO_SM, wraplength=310, justify='left',
                 anchor='w').pack(fill='x', padx=8, pady=4)

    def _build_cfg_tab(self, parent):
        pad = {'padx': 8, 'pady': 6}
        sec = lambda t: tk.Label(parent, text=t, bg=C['panel'], fg=C['accent'],
                                  font=FONT_MONO_SM).pack(anchor='w', padx=8, pady=(10,2))

        sec('K-MER SIZE')
        self.k_var = tk.IntVar(value=6)
        kf = tk.Frame(parent, bg=C['panel'])
        kf.pack(fill='x', padx=8)
        tk.Scale(kf, from_=3, to=8, orient='horizontal', variable=self.k_var,
                 bg=C['panel'], fg=C['text'], troughcolor=C['border'],
                 highlightbackground=C['panel'], activebackground=C['accent'],
                 font=FONT_MONO_SM).pack(fill='x', expand=True, side='left')
        tk.Label(kf, textvariable=self.k_var, bg=C['panel'], fg=C['accent'],
                 font=FONT_HEAD, width=2).pack(side='right')

        sec('DISTANCE METRIC')
        self.metric_var = tk.StringVar(value='euclidean')
        for m, label in [('euclidean','Euclidean'),('manhattan','Manhattan'),
                          ('cosine','Cosine Similarity'),('pearson','Pearson Correlation')]:
            tk.Radiobutton(parent, text=label, variable=self.metric_var, value=m,
                           bg=C['panel'], fg=C['text'], selectcolor=C['input_bg'],
                           activebackground=C['panel'], activeforeground=C['accent'],
                           font=FONT_MONO_SM).pack(anchor='w', padx=16)

        sec('VISUALIZATION')
        self.show_vert_var = tk.BooleanVar(value=True)
        tk.Checkbutton(parent, text='Show tetrahedron vertices',
                       variable=self.show_vert_var, bg=C['panel'], fg=C['text'],
                       selectcolor=C['input_bg'], activebackground=C['panel'],
                       font=FONT_MONO_SM).pack(anchor='w', padx=16)

        tk.Frame(parent, bg=C['border'], height=1).pack(fill='x', padx=8, pady=12)

        # Action buttons
        self._btn(parent, '▶  Run Analysis', self._run_analysis, C['accent'],
                  font=('Courier New', 11, 'bold')).pack(fill='x', padx=8, pady=4)
        self._btn(parent, '⬡  Single CGR View', self._run_single, C['blue']).pack(
            fill='x', padx=8, pady=2)
        self._btn(parent, '⤓  Export Figure', self._export_figure, C['purple']).pack(
            fill='x', padx=8, pady=2)
        self._btn(parent, '⤓  Export CSV Report', self._export_csv, C['orange']).pack(
            fill='x', padx=8, pady=2)

    def _build_results_tab(self, parent):
        tk.Label(parent, text='SIMILARITY RESULTS', bg=C['panel'],
                 fg=C['accent'], font=FONT_MONO_SM).pack(anchor='w', padx=8, pady=(10,2))
        self.results_text = scrolledtext.ScrolledText(parent, bg=C['input_bg'],
                                                       fg=C['text'], font=FONT_MONO_SM,
                                                       wrap='none', relief='flat', bd=4,
                                                       state='disabled')
        self.results_text.pack(fill='both', expand=True, padx=8, pady=4)

    def _build_right_panel(self, parent):
        rp = tk.Frame(parent, bg=C['card'], bd=1, relief='flat')
        rp.pack(side='left', fill='both', expand=True)

        # Plot header
        rh = tk.Frame(rp, bg=C['card'])
        rh.pack(fill='x', padx=8, pady=4)
        tk.Label(rh, text='VISUALIZATION CANVAS', bg=C['card'],
                 fg=C['accent'], font=FONT_MONO_SM).pack(side='left')
        self.plot_info_var = tk.StringVar(value='')
        tk.Label(rh, textvariable=self.plot_info_var, bg=C['card'],
                 fg=C['muted'], font=FONT_MONO_SM).pack(side='right')

        # Canvas area
        self.canvas_frame = tk.Frame(rp, bg=C['bg'])
        self.canvas_frame.pack(fill='both', expand=True, padx=4, pady=4)

        self._show_welcome()

    # ── Welcome screen ──────────────────────────────────────────────────────
    def _show_welcome(self):
        fig = Figure(figsize=(9, 6), facecolor=C['bg'])
        ax = fig.add_subplot(111, projection='3d')
        ax.set_facecolor(C['bg'])
        ax.xaxis.pane.fill = ax.yaxis.pane.fill = ax.zaxis.pane.fill = False

        # Draw tetrahedron wireframe
        verts = list(CGR_VERTICES.values())
        edges = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
        for i, j in edges:
            ax.plot3D(*zip(verts[i], verts[j]), color='#1a3a5a', lw=1.5, alpha=0.7)

        for base, v in CGR_VERTICES.items():
            c = BASE_COLORS[base]
            ax.scatter(*v, s=200, color=c, zorder=10, edgecolors='white', linewidths=1)
            ax.text(v[0], v[1], v[2]+0.09, base, fontsize=14, color=c, fontweight='bold', ha='center')

        ax.set_title('3D Chaos Game Representation\nLoad sequences and run analysis to begin',
                     color=C['accent'], fontsize=11, pad=12)
        ax.tick_params(colors=C['muted'], labelsize=7)
        for sp in [ax.xaxis, ax.yaxis, ax.zaxis]:
            sp.pane.set_edgecolor('#1a2a3a')
        fig.tight_layout()
        self._embed_figure(fig)

    # ── Figure embedding ────────────────────────────────────────────────────
    def _embed_figure(self, fig):
        for w in self.canvas_frame.winfo_children():
            w.destroy()
        self.current_fig = fig
        canvas = FigureCanvasTkAgg(fig, master=self.canvas_frame)
        canvas.draw()
        toolbar = NavigationToolbar2Tk(canvas, self.canvas_frame)
        toolbar.config(bg=C['panel'])
        toolbar.update()
        canvas.get_tk_widget().pack(fill='both', expand=True)

    # ── Sequence management ─────────────────────────────────────────────────
    def _add_sequence(self):
        name = self.name_var.get().strip()
        raw = self.seq_text.get('1.0', 'end').strip()
        if not name:
            messagebox.showwarning('Name Required', 'Please enter a sequence name.')
            return
        ok, cleaned, warn = validate_sequence(raw)
        if not ok:
            messagebox.showerror('Invalid Sequence', warn)
            return
        if warn:
            messagebox.showinfo('Sequence Cleaned', warn)
        self.sequences[name] = cleaned
        self._refresh_listbox()
        self.seq_text.delete('1.0', 'end')
        self.name_var.set(f'Seq_{len(self.sequences)+1}')
        self._status(f'Added: {name} ({len(cleaned):,} bp)')

    def _import_fasta(self):
        path = filedialog.askopenfilename(
            title='Open FASTA File',
            filetypes=[('FASTA files', '*.fa *.fasta *.fna *.ffn *.faa *.frn'),
                       ('All files', '*.*')])
        if not path:
            return
        try:
            seqs = parse_fasta_file(path)
            added = 0
            for n, s in seqs.items():
                ok, cleaned, _ = validate_sequence(s)
                if ok and cleaned:
                    self.sequences[n] = cleaned
                    added += 1
            self._refresh_listbox()
            self._status(f'Imported {added} sequence(s) from {os.path.basename(path)}')
        except Exception as e:
            messagebox.showerror('Import Error', str(e))

    def _add_random(self):
        name = f'Random_{len(self.sequences)+1}'
        seq = generate_random_sequence(600)
        self.sequences[name] = seq
        self._refresh_listbox()
        self._status(f'Generated random sequence: {name}')

    def _remove_seq(self):
        sel = self.seq_listbox.curselection()
        if not sel:
            return
        name = self.seq_listbox.get(sel[0]).split('  ')[0]
        if name in self.sequences:
            del self.sequences[name]
            self._refresh_listbox()
            self._status(f'Removed: {name}')

    def _clear_seqs(self):
        self.sequences.clear()
        self._refresh_listbox()
        self._status('All sequences cleared.')

    def _load_sample_sequences(self):
        for name, seq in SAMPLE_SEQUENCES.items():
            ok, cleaned, _ = validate_sequence(seq)
            if ok:
                self.sequences[name] = cleaned
        self._refresh_listbox()
        self._status(f'Loaded {len(self.sequences)} sample sequences.')

    def _refresh_listbox(self):
        self.seq_listbox.delete(0, 'end')
        for name, seq in self.sequences.items():
            short = name[:20] + '…' if len(name) > 20 else name
            self.seq_listbox.insert('end', f'{short}  [{len(seq):,} bp]')

    def _on_seq_select(self, event):
        sel = self.seq_listbox.curselection()
        if not sel:
            return
        idx = sel[0]
        names = list(self.sequences.keys())
        if idx >= len(names):
            return
        name = names[idx]
        seq = self.sequences[name]
        comp = base_composition(seq)
        gc = gc_content(seq)
        info = (f'{name}\n'
                f'Length: {len(seq):,} bp\n'
                f'GC: {gc*100:.1f}%  '
                f'A:{comp["A"]*100:.1f}%  T:{comp["T"]*100:.1f}%  '
                f'G:{comp["G"]*100:.1f}%  C:{comp["C"]*100:.1f}%')
        self.seq_info_var.set(info)

        # Load name and sequence text into input fields for editing/re-adding
        self.name_var.set(name)
        self.seq_text.delete('1.0', 'end')
        self.seq_text.insert('1.0', seq)

    # ── Analysis ────────────────────────────────────────────────────────────
    def _run_analysis(self):
        if len(self.sequences) < 2:
            messagebox.showwarning('Not Enough Sequences',
                                   'Please load at least 2 sequences for comparison.')
            return
        self._status('Running analysis…')
        self.after(50, self._do_analysis)

    def _do_analysis(self):
        k = self.k_var.get()
        metric = self.metric_var.get()
        try:
            fig = plot_cgr3d_comparison(self.sequences, k=k, metric=metric)
            self._embed_figure(fig)
            self.plot_info_var.set(f'k={k}  metric={metric}  seqs={len(self.sequences)}')
            self._compute_results_text(k, metric)
            self._status('Analysis complete.')
        except Exception as e:
            self._status(f'Error: {e}')
            messagebox.showerror('Analysis Error', str(e))

    def _run_single(self):
        sel = self.seq_listbox.curselection()
        names = list(self.sequences.keys())
        if not sel or not names:
            if names:
                name = names[0]
            else:
                messagebox.showwarning('No Sequence', 'Load at least one sequence first.')
                return
        else:
            idx = sel[0]
            name = names[idx] if idx < len(names) else names[0]

        seq = self.sequences[name]
        fig = plt.figure(figsize=(8, 7), facecolor=BIO_DARK)
        ax = fig.add_subplot(111, projection='3d')
        plot_cgr3d_single(seq, name, ax=ax, show_vertices=self.show_vert_var.get())
        fig.tight_layout()
        self._embed_figure(fig)
        self.plot_info_var.set(f'{name} — {len(seq):,} bp')
        self._status(f'Single CGR: {name}')

    def _compute_results_text(self, k, metric):
        names = list(self.sequences.keys())
        n = len(names)
        lines = [
            '═══ PAIRWISE DISTANCE RESULTS ═══',
            f'k-mer: {k}  |  Metric: {metric}  |  Sequences: {n}',
            '',
        ]
        _, dist_matrix = pairwise_similarity_matrix(self.sequences, k=k, metric=metric)
        for i in range(n):
            for j in range(i+1, n):
                d = dist_matrix[i][j]
                lines.append(f'{names[i][:20]:<22} ↔  {names[j][:20]:<22}  {metric}: {d:.6f}')
        lines += ['', '═══ SEQUENCE STATS ═══', '']
        for name, seq in self.sequences.items():
            comp = base_composition(seq)
            gc = gc_content(seq)
            lines.append(
                f'{name[:22]:<24}  len={len(seq):>6,}bp  GC={gc*100:.1f}%  '
                f'A={comp["A"]*100:.1f}%  T={comp["T"]*100:.1f}%  '
                f'G={comp["G"]*100:.1f}%  C={comp["C"]*100:.1f}%'
            )
        text = '\n'.join(lines)
        self.results_text.config(state='normal')
        self.results_text.delete('1.0', 'end')
        self.results_text.insert('end', text)
        self.results_text.config(state='disabled')

    # ── Export ──────────────────────────────────────────────────────────────
    def _export_figure(self):
        if self.current_fig is None:
            messagebox.showinfo('No Figure', 'Run analysis first.')
            return
        path = filedialog.asksaveasfilename(
            title='Save Figure', defaultextension='.png',
            filetypes=[('PNG', '*.png'), ('SVG', '*.svg'), ('PDF', '*.pdf')])
        if path:
            save_figure(self.current_fig, path, dpi=180)
            self._status(f'Figure saved: {path}')

    def _export_csv(self):
        if not self.sequences or len(self.sequences) < 2:
            messagebox.showinfo('No Data', 'Run analysis first.')
            return
        path = filedialog.asksaveasfilename(
            title='Save CSV', defaultextension='.csv',
            filetypes=[('CSV', '*.csv')])
        if not path:
            return
        k = self.k_var.get()
        metric = self.metric_var.get()
        names, dist_matrix = pairwise_similarity_matrix(self.sequences, k=k, metric=metric)
        with open(path, 'w') as f:
            f.write(',' + ','.join(names) + '\n')
            for i, row in enumerate(dist_matrix):
                f.write(names[i] + ',' + ','.join(f'{v:.6f}' for v in row) + '\n')
        self._status(f'CSV saved: {path}')

    # ── Helpers ─────────────────────────────────────────────────────────────
    def _btn(self, parent, text, cmd, color=None, font=None):
        c = color or C['blue']
        f = font or FONT_MONO_SM
        b = tk.Button(parent, text=text, command=cmd, bg=C['panel'],
                      fg=c, activebackground=C['border'], activeforeground=C['white'],
                      font=f, relief='flat', bd=0, padx=8, pady=4,
                      cursor='hand2')
        b.bind('<Enter>', lambda e, b=b, c=c: b.config(bg=C['border']))
        b.bind('<Leave>', lambda e, b=b: b.config(bg=C['panel']))
        return b

    def _status(self, msg):
        self.status_var.set(f'  {msg}')
        self.update_idletasks()


if __name__ == '__main__':
    app = CGR3DApp()
    app.mainloop()
