/* ── app.js — 3D CGR DNA Analyzer ─────────────────────────────────────────── */
'use strict';

// ── State ─────────────────────────────────────────────────────────────────────
const state = {
  sequences: {},       // { name: sequence }
  lastResult: null,    // last API response
  selectedName: null,
};

// Palette for sequence traces (mirrors CSS dot classes)
const TRACE_COLORS = [
  '#00e5a0', '#38b6ff', '#a78bfa', '#fb923c',
  '#f472b6', '#34d399', '#60a5fa', '#f59e0b',
];
const BASE_COLORS = { A: '#00e5a0', T: '#38b6ff', G: '#a78bfa', C: '#fb923c' };

// ── DOM refs ──────────────────────────────────────────────────────────────────
const $ = id => document.getElementById(id);
const seqList       = $('seq-list');
const seqCount      = $('seq-count');
const seqNameInput  = $('seq-name');
const seqTextarea   = $('seq-input');
const btnAdd        = $('btn-add');
const btnRandom     = $('btn-random');
const btnFasta      = $('btn-fasta');
const fastaArea     = $('fasta-area');
const fastaInput    = $('fasta-input');
const btnFastaImport= $('btn-fasta-import');
const btnFastaCancel= $('btn-fasta-cancel');
const btnRun        = $('btn-run');
const btnLoadSamples= $('btn-load-samples');
const btnExportCsv  = $('btn-export-csv');
const btnExportPlot = $('btn-export-plot');
const kSlider       = $('k-slider');
const kDisplay      = $('k-display');
const plotEl        = $('plot');
const plotOverlay   = $('plot-overlay');
const vizMeta       = $('viz-meta');
const resultsSection= $('results-section');
const statsTbody    = $('stats-tbody');
const matrixWrap    = $('matrix-wrap');
const matrixMeta    = $('matrix-meta');
const statusbar     = $('statusbar');

// ── Utilities ─────────────────────────────────────────────────────────────────
function setStatus(msg) { statusbar.textContent = msg; }

function toast(msg, type = 'info', duration = 3500) {
  const el = document.createElement('div');
  el.className = `toast toast-${type}`;
  const icon = type === 'success' ? '✓' : type === 'error' ? '✕' : 'ℹ';
  el.innerHTML = `<span>${icon}</span><span>${msg}</span>`;
  $('toast-container').appendChild(el);
  setTimeout(() => el.remove(), duration);
}

function getMetric() {
  return document.querySelector('input[name="metric"]:checked')?.value || 'euclidean';
}

function getK() { return parseInt(kSlider.value, 10); }

function colorForIndex(i) { return TRACE_COLORS[i % TRACE_COLORS.length]; }

function updateRunBtn() {
  btnRun.disabled = Object.keys(state.sequences).length < 1;
}

function refreshNameCounter() {
  const n = Object.keys(state.sequences).length;
  seqNameInput.value = `Seq_${n + 1}`;
}

// ── Sequence List Rendering ───────────────────────────────────────────────────
function renderSeqList() {
  const names = Object.keys(state.sequences);
  seqCount.textContent = names.length;

  if (names.length === 0) {
    seqList.innerHTML = '<div class="seq-empty">No sequences yet. Add one below.</div>';
    updateRunBtn();
    return;
  }

  seqList.innerHTML = names.map((name, i) => {
    const seq = state.sequences[name];
    const color = colorForIndex(i);
    const gc = calcGC(seq);
    const selected = name === state.selectedName ? ' selected' : '';
    return `
      <div class="seq-item${selected}" data-name="${escHtml(name)}" tabindex="0">
        <span class="seq-item-dot dot-${i % 8}" style="background:${color}"></span>
        <div class="seq-item-info">
          <div class="seq-item-name" title="${escHtml(name)}">${escHtml(name)}</div>
          <div class="seq-item-meta">${seq.length.toLocaleString()} bp · GC ${gc}%</div>
        </div>
        <button class="seq-item-remove" data-name="${escHtml(name)}" title="Remove">×</button>
      </div>`;
  }).join('');

  // Events
  seqList.querySelectorAll('.seq-item').forEach(el => {
    el.addEventListener('click', e => {
      if (e.target.classList.contains('seq-item-remove')) return;
      const name = el.dataset.name;
      state.selectedName = name;
      renderSeqList();

      // Load name and sequence text into input fields for editing/re-adding
      if (state.sequences[name]) {
        seqNameInput.value = name;
        seqTextarea.value = state.sequences[name];
      }
    });
  });
  seqList.querySelectorAll('.seq-item-remove').forEach(btn => {
    btn.addEventListener('click', () => removeSequence(btn.dataset.name));
  });

  updateRunBtn();
}

function calcGC(seq) {
  const s = seq.toUpperCase();
  const gc = (s.split('G').length - 1) + (s.split('C').length - 1);
  return s.length ? (gc / s.length * 100).toFixed(1) : '0.0';
}

function escHtml(str) {
  return str.replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}

// ── Sequence CRUD ─────────────────────────────────────────────────────────────
async function addSequence(name, rawSeq) {
  name = name.trim();
  rawSeq = rawSeq.trim();
  if (!name) { toast('Please enter a sequence name.', 'error'); return false; }
  if (!rawSeq) { toast('Please enter a sequence.', 'error'); return false; }

  const res = await fetch('/api/validate', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ sequence: rawSeq }),
  });
  const data = await res.json();
  if (!data.valid) { toast(data.warning || 'Invalid sequence.', 'error'); return false; }
  if (data.warning) toast(data.warning, 'info');

  state.sequences[name] = data.cleaned;
  renderSeqList();
  refreshNameCounter();
  setStatus(`Added: ${name} (${data.cleaned.length.toLocaleString()} bp)`);
  toast(`Added "${name}"`, 'success');
  return true;
}

function removeSequence(name) {
  delete state.sequences[name];
  if (state.selectedName === name) state.selectedName = null;
  renderSeqList();
  setStatus(`Removed: ${name}`);
}

// ── Button handlers ───────────────────────────────────────────────────────────
btnAdd.addEventListener('click', async () => {
  const ok = await addSequence(seqNameInput.value, seqTextarea.value);
  if (ok) seqTextarea.value = '';
});

btnRandom.addEventListener('click', async () => {
  setStatus('Generating random sequence…');
  const res = await fetch('/api/random');
  const data = await res.json();
  state.sequences[data.name] = data.sequence;
  renderSeqList();
  refreshNameCounter();
  setStatus(`Generated: ${data.name}`);
  toast(`Added "${data.name}"`, 'success');
});

btnFasta.addEventListener('click', () => {
  fastaArea.classList.toggle('hidden');
});
btnFastaCancel.addEventListener('click', () => {
  fastaArea.classList.add('hidden');
  fastaInput.value = '';
});
btnFastaImport.addEventListener('click', async () => {
  const text = fastaInput.value.trim();
  if (!text) { toast('Paste FASTA text first.', 'error'); return; }

  const res = await fetch('/api/parse_fasta', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ text }),
  });
  const data = await res.json();
  let added = 0;
  for (const [name, info] of Object.entries(data)) {
    state.sequences[name] = info.sequence;
    added++;
  }
  if (added === 0) { toast('No valid sequences found in FASTA.', 'error'); return; }
  fastaArea.classList.add('hidden');
  fastaInput.value = '';
  renderSeqList();
  refreshNameCounter();
  toast(`Imported ${added} sequence(s) from FASTA`, 'success');
  setStatus(`Imported ${added} FASTA sequence(s)`);
});

btnLoadSamples.addEventListener('click', async () => {
  setStatus('Loading sample sequences…');
  const res = await fetch('/api/samples');
  const samples = await res.json();
  for (const [name, seq] of Object.entries(samples)) {
    state.sequences[name] = seq;
  }
  renderSeqList();
  refreshNameCounter();
  toast(`Loaded ${Object.keys(samples).length} sample sequences`, 'success');
  setStatus(`Loaded ${Object.keys(samples).length} sample sequences`);
});

// K-mer slider
kSlider.addEventListener('input', () => {
  const k = getK();
  kDisplay.textContent = k;
  // Update slider gradient fill
  const pct = ((k - 3) / (8 - 3)) * 100;
  kSlider.style.background =
    `linear-gradient(to right, var(--accent) ${pct}%, var(--accent) ${pct}%, var(--border) ${pct}%)`;
});
// Init gradient
kSlider.dispatchEvent(new Event('input'));

// Radio metric
document.querySelectorAll('.radio-item').forEach(item => {
  item.addEventListener('click', () => {
    document.querySelectorAll('.radio-item').forEach(i => i.classList.remove('active'));
    item.classList.add('active');
    item.querySelector('input[type="radio"]').checked = true;
  });
});

// ── Run Analysis ─────────────────────────────────────────────────────────────
btnRun.addEventListener('click', runAnalysis);

async function runAnalysis() {
  const names = Object.keys(state.sequences);
  if (names.length < 1) { toast('Add at least one sequence first.', 'error'); return; }

  // Show loading
  showLoadingOverlay();
  setStatus('Running analysis…');
  btnRun.disabled = true;

  try {
    const res = await fetch('/api/analyze', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        sequences: state.sequences,
        k: getK(),
        metric: getMetric(),
      }),
    });

    if (!res.ok) {
      const err = await res.json();
      throw new Error(err.error || 'Analysis failed');
    }

    const data = await res.json();
    state.lastResult = data;

    renderPlot(data);
    renderStats(data.stats);
    if (data.distance_matrix) renderMatrix(data.distance_matrix, data.metric);

    resultsSection.classList.remove('hidden');
    btnExportCsv.disabled = false;
    btnExportPlot.disabled = false;

    vizMeta.textContent = `k=${data.k}  ·  ${data.metric}  ·  ${names.length} seq`;
    setStatus(`Analysis complete — k=${data.k}, metric=${data.metric}, ${names.length} sequences`);
    toast('Analysis complete!', 'success');
  } catch (err) {
    toast(`Error: ${err.message}`, 'error', 5000);
    setStatus(`Error: ${err.message}`);
  } finally {
    removeLoadingOverlay();
    updateRunBtn();
  }
}

// ── Loading overlay helpers ───────────────────────────────────────────────────
function showLoadingOverlay() {
  plotOverlay.classList.add('hidden');
  let ov = document.querySelector('.loading-overlay');
  if (!ov) {
    ov = document.createElement('div');
    ov.className = 'loading-overlay';
    ov.innerHTML = '<div class="loading-spinner"></div><div class="loading-text">Computing CGR…</div>';
    plotEl.parentElement.style.position = 'relative';
    plotEl.parentElement.appendChild(ov);
  }
}
function removeLoadingOverlay() {
  document.querySelector('.loading-overlay')?.remove();
}

// ── Plot rendering ────────────────────────────────────────────────────────────
function renderPlot(data) {
  const traces = [];

  // Tetrahedron edges
  const verts = data.vertices;
  const bases = ['A', 'T', 'G', 'C'];
  const edgePairs = [[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
  const vertArr = bases.map(b => verts[b]);

  edgePairs.forEach(([i, j]) => {
    traces.push({
      type: 'scatter3d', mode: 'lines',
      x: [vertArr[i][0], vertArr[j][0]],
      y: [vertArr[i][1], vertArr[j][1]],
      z: [vertArr[i][2], vertArr[j][2]],
      line: { color: '#1c3050', width: 2 },
      hoverinfo: 'skip',
      showlegend: false,
    });
  });

  // Vertex labels
  bases.forEach(b => {
    const v = verts[b];
    traces.push({
      type: 'scatter3d', mode: 'markers+text',
      x: [v[0]], y: [v[1]], z: [v[2]],
      marker: { size: 8, color: BASE_COLORS[b], symbol: 'circle',
                line: { color: '#fff', width: 1 } },
      text: [b], textposition: 'top center',
      textfont: { size: 14, color: BASE_COLORS[b], family: 'JetBrains Mono' },
      hoverinfo: 'text',
      hovertext: `Base ${b}`,
      showlegend: false,
      name: `Vertex ${b}`,
    });
  });

  // CGR point cloud per sequence
  const seqNames = Object.keys(data.cgr_traces);
  seqNames.forEach((name, i) => {
    const pts = data.cgr_traces[name];
    if (!pts || pts.length === 0) return;
    const xs = pts.map(p => p[0]);
    const ys = pts.map(p => p[1]);
    const zs = pts.map(p => p[2]);
    const color = colorForIndex(i);

    traces.push({
      type: 'scatter3d', mode: 'markers',
      x: xs, y: ys, z: zs,
      name: name,
      marker: {
        size: 2.5,
        color: color,
        opacity: 0.7,
      },
      hoverinfo: 'name',
    });
  });

  const layout = {
    paper_bgcolor: 'transparent',
    plot_bgcolor:  'transparent',
    scene: {
      bgcolor: '#080e16',
      xaxis: { showgrid: false, zeroline: false, showline: false, showticklabels: false,
               title: '', backgroundcolor: 'transparent' },
      yaxis: { showgrid: false, zeroline: false, showline: false, showticklabels: false,
               title: '', backgroundcolor: 'transparent' },
      zaxis: { showgrid: false, zeroline: false, showline: false, showticklabels: false,
               title: '', backgroundcolor: 'transparent' },
      camera: { eye: { x: 1.5, y: 1.5, z: 0.8 } },
    },
    margin: { l: 0, r: 0, t: 0, b: 0 },
    legend: {
      font: { family: 'Inter', size: 12, color: '#c8daf0' },
      bgcolor: 'rgba(13,24,37,0.8)',
      bordercolor: '#1c3050',
      borderwidth: 1,
      x: 0.02, y: 0.98,
    },
    showlegend: seqNames.length > 0,
  };

  const config = {
    displayModeBar: true,
    displaylogo: false,
    modeBarButtonsToRemove: ['toImage', 'sendDataToCloud'],
    responsive: true,
  };

  Plotly.react(plotEl, traces, layout, config);
  plotOverlay.classList.add('hidden');
}

// ── Stats Table ───────────────────────────────────────────────────────────────
function renderStats(stats) {
  const names = Object.keys(stats);
  statsTbody.innerHTML = names.map((name, i) => {
    const s = stats[name];
    const color = colorForIndex(i);
    return `<tr>
      <td class="name-cell">
        <span style="display:inline-block;width:8px;height:8px;border-radius:50%;
          background:${color};margin-right:8px;vertical-align:middle;"></span>
        ${escHtml(name)}
      </td>
      <td>${s.length.toLocaleString()}</td>
      <td>${s.gc}%</td>
      <td>${s.A}%</td>
      <td>${s.T}%</td>
      <td>${s.G}%</td>
      <td>${s.C}%</td>
    </tr>`;
  }).join('');
}

// ── Distance Matrix ───────────────────────────────────────────────────────────
function renderMatrix(distData, metric) {
  const { names, matrix } = distData;
  if (!names || names.length < 2) {
    matrixWrap.innerHTML = '<p style="padding:12px 16px;color:var(--text-dim);font-size:12px;">Need at least 2 sequences for a matrix.</p>';
    return;
  }

  matrixMeta.textContent = `metric: ${metric}`;

  // Compute min/max for color coding
  let minVal = Infinity, maxVal = -Infinity;
  for (let i = 0; i < names.length; i++) {
    for (let j = 0; j < names.length; j++) {
      if (i !== j) {
        minVal = Math.min(minVal, matrix[i][j]);
        maxVal = Math.max(maxVal, matrix[i][j]);
      }
    }
  }
  const range = maxVal - minVal || 1;

  const header = `<tr>
    <th></th>
    ${names.map(n => `<th title="${escHtml(n)}">${escHtml(n.length > 12 ? n.slice(0,12)+'…' : n)}</th>`).join('')}
  </tr>`;

  const rows = names.map((rowName, i) => {
    const cells = names.map((colName, j) => {
      if (i === j) return `<td class="cell-diag">—</td>`;
      const val = matrix[i][j];
      const norm = (val - minVal) / range; // 0=similar, 1=distant
      const g = Math.round(229 * (1 - norm));
      const r = Math.round(56 + 200 * norm);
      return `<td class="cell-val" style="color:rgb(${r},${g},${Math.round(80 + 100*(1-norm))})"
                title="${rowName} ↔ ${colName}: ${val.toFixed(6)}">${val.toFixed(4)}</td>`;
    }).join('');
    return `<tr><td class="name-cell" title="${escHtml(rowName)}">${escHtml(rowName.length > 14 ? rowName.slice(0,14)+'…' : rowName)}</td>${cells}</tr>`;
  }).join('');

  matrixWrap.innerHTML = `<table class="matrix-table"><thead>${header}</thead><tbody>${rows}</tbody></table>`;
}

// ── Export ────────────────────────────────────────────────────────────────────
btnExportCsv.addEventListener('click', () => {
  if (!state.lastResult?.distance_matrix) return;
  const { names, matrix } = state.lastResult.distance_matrix;
  let csv = ',' + names.join(',') + '\n';
  names.forEach((n, i) => {
    csv += n + ',' + matrix[i].map(v => v.toFixed(6)).join(',') + '\n';
  });
  downloadFile('cgr_distance_matrix.csv', csv, 'text/csv');
  toast('CSV exported', 'success');
});

btnExportPlot.addEventListener('click', () => {
  Plotly.downloadImage(plotEl, { format: 'png', width: 1600, height: 1000, filename: 'cgr3d_plot' });
  toast('Plot download started', 'success');
});

function downloadFile(filename, content, type) {
  const blob = new Blob([content], { type });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url; a.download = filename;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(url); a.remove(); }, 500);
}

// ── Keyboard shortcut ─────────────────────────────────────────────────────────
document.addEventListener('keydown', e => {
  if ((e.ctrlKey || e.metaKey) && e.key === 'Enter') {
    if (!btnRun.disabled) runAnalysis();
  }
});

// ── Init ──────────────────────────────────────────────────────────────────────
renderSeqList();
setStatus('Ready. Load sequences to begin analysis. (Ctrl+Enter to run)');
