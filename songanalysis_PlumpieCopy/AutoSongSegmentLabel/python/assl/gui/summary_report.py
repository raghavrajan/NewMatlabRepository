"""Summary report: port of ASSL_GenerateSummaryReport.m.

For every syllable label with at least 5 examples, five random examples are
concatenated (100 ms gaps) and shown as a spectrogram, 3 panels per row.
The figure is shown and saved as
<StartDir>/ASSLNoteFiles/<FileListName>.ASSL.Summary.png (300 dpi).
"""

import os

import numpy as np

from .. import dsp
from . import common as C

PAD_MS = 10.0   # MATLAB subtracts 0.01 from times in ms; 10 ms was intended


def summary_figure(A, rng=None):
    from matplotlib.figure import Figure
    rng = rng or np.random.default_rng()
    labels, fileno, on, off = [], [], [], []
    for i, labs in enumerate(A.SyllLabels):
        for j, c in enumerate(labs):
            labels.append(c)
            fileno.append(i)
            on.append(A.SyllOnsets[i][j])
            off.append(A.SyllOffsets[i][j])
    labels = np.array(labels)
    uniq = sorted(set(labels.tolist()))
    keep = [u for u in uniq if np.sum(labels == u) >= 5]
    nrows = max(1, int(np.ceil(len(keep) / 3)))
    fig = Figure(figsize=(11, 7.25), facecolor='w')
    cache = {}
    for p, u in enumerate(keep):
        rel = np.nonzero(labels == u)[0]
        sample = rel[rng.permutation(len(rel))[:5]]
        parts = []
        fs = None
        for k, s in enumerate(sample):
            fi = fileno[s]
            if fi not in cache:
                cache.clear()
                cache[fi] = A.get_raw(fi)
            data, fs = cache[fi]
            gap = np.zeros(int(dsp.matlab_round(fs * 0.1)))
            if k == 0:
                parts.append(gap)
            a = max(int(dsp.matlab_round((on[s] - PAD_MS) * fs / 1000)), 1)
            b = min(int(dsp.matlab_round((off[s] + PAD_MS) * fs / 1000)), len(data))
            parts += [data[a - 1:b], gap]
        ax = fig.add_subplot(nrows, 3, p + 1)
        song = np.concatenate(parts)
        idx, freq = dsp.spectrogram_idx(song, fs, 0.99)
        ax.imshow(idx, extent=[1 / fs, len(song) / fs, freq[0], freq[-1]], origin='lower', aspect='auto',
                  cmap=C.spect_cmap(-55, 0, 2), vmin=0.5, vmax=100.5, interpolation='nearest')
        ax.set_ylim(300, 8000)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color('w')
        ax.set_title(u, fontsize=14)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.02, top=0.95, hspace=0.3, wspace=0.05)
    return fig


def generate_summary_report(A, parent=None, show=True):
    if not A.SyllLabels:
        C.msgbox('Segment and label songs first', parent=parent)
        return None
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    fig = summary_figure(A)
    canvas = FigureCanvasQTAgg(fig)
    out_dir = os.path.join(A.StartDir, 'ASSLNoteFiles')
    os.makedirs(out_dir, exist_ok=True)
    name = A.FileListName or (A.FileName[0] if A.FileName else 'ASSL')
    out = os.path.join(out_dir, name + '.ASSL.Summary.png')
    fig.savefig(out, dpi=300, facecolor='w')
    print('Saved summary report to %s' % out)
    if show:
        canvas.setWindowTitle('ASSL summary report')
        canvas.resize(1100, 725)
        canvas.show()
        if parent is not None:
            parent._summary_canvas = canvas
    return out
