"""Syllable template creation.

Ports of MakeAllSyllableTemplatesFromFile.m, MakeSpecificSyllableTemplatesFromFile.m,
MakeTemplatesMicrolesionSpectralMatchAnalysis.m and StretchCompressTemplates.m.
Templates are saved in the same MATLAB layout
(SyllableTemplates{k}{example}.MotifTemplate(warp)) so files made here can be
used by the MATLAB GUI and vice versa.

Only FreqStretch = 0 (no pitch shifting) is supported, which is what the
GUI always uses.
"""

import os

import numpy as np

from . import dsp
from . import io as assl_io


def make_templates(raw, fs, onsets_offsets, labels, unique_labels, time_stretch,
                   freq_stretch=(0,), fft_win_size=8, fft_win_overlap=4, normalization=1):
    """Port of MakeTemplatesMicrolesionSpectralMatchAnalysis.m.

    onsets_offsets: (n, 2) array in seconds; labels: str of length n.
    Returns (SyllableTemplates, png_song, png_label_times).
    """
    if any(f != 0 for f in freq_stretch):
        raise NotImplementedError('Pitch-shifted templates (FreqStretch ~= 0) are not supported')
    raw = np.asarray(raw, dtype=float)
    time = np.arange(len(raw)) / fs
    S, T = dsp.template_spectrogram(raw, fs, fft_win_size, fft_win_overlap)
    padding = 0.1
    png_song = [np.zeros(int(dsp.matlab_round(padding * fs)))]
    t_syll = padding
    label_times = []
    templates = []
    for lab in unique_labels:
        indices = [i for i, c in enumerate(labels) if c == lab]
        examples = []
        for si in range(min(3, len(indices))):
            on, off = onsets_offsets[indices[si]]
            end = off - 0.125 * (off - on)
            sel = (time >= on) & (time <= end)
            motif = raw[sel]
            warps = []
            for j, fstr in enumerate(freq_stretch):
                for i, ts in enumerate(time_stretch):
                    if si == 0 and i == 0:
                        png_song += [motif, np.zeros(int(dsp.matlab_round(padding * fs)))]
                        label_times.append(t_syll)
                        t_syll += len(motif) / fs + padding
                    tsel = (T >= on) & (T <= end)
                    w = {'Label': lab, 'FFTWinSize': float(fft_win_size),
                         'FFTWinOverlap': float(fft_win_overlap), 'TimeStretch': float(ts)}
                    if i == 0 and j == 0:
                        w['Fs'] = float(fs)
                        w['RawSound'] = motif
                    else:
                        w['Fs'] = np.zeros((0, 0))
                        w['RawSound'] = np.zeros((0, 0))
                    w['PitchShiftedSound'] = motif
                    if tsel.sum() >= 2:
                        w['MotifTemplate'] = dsp.stretch_compress_template(S[:, tsel], T[tsel], 1 + ts / 100, normalization)
                    else:
                        w['MotifTemplate'] = np.zeros((S.shape[0], 0))
                    w['Normalization'] = float(normalization)
                    w['FreqStretch'] = float(fstr)
                    warps.append(w)
            examples.append(warps)
        templates.append(examples)
    return templates, np.concatenate(png_song), np.array(label_times)


def plot_template_png(path, song, fs, label_times, unique_labels, dpi=300):
    """PlotSpectrogram_SongVar + labels, saved as a png (like MATLAB print)."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from .gui.common import spect_cmap
    idx, freq = dsp.spectrogram_idx(song, fs, 0.9)
    fig = Figure(figsize=(max(4, len(song) / fs * 4), 3))
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0.01, 0.01, 0.98, 0.98])
    ax.imshow(idx, extent=[0, len(song) / fs, freq[0], freq[-1]], origin='lower', aspect='auto',
              cmap=spect_cmap(-55, 0, 2), vmin=0.5, vmax=100.5, interpolation='nearest')
    ax.set_ylim(300, 8000)
    for t, lab in zip(label_times, unique_labels):
        ax.text(t, 7000, lab, fontsize=24, color='b')
    ax.set_xticks([])
    ax.set_yticks([])
    fig.savefig(path, dpi=dpi)


def make_all_syllable_templates(raw, fs, song_file, output_dir, template_increment, time_stretch,
                                freq_stretch, exclusions, labels, onsets, offsets):
    """Port of MakeAllSyllableTemplatesFromFile.m. onsets/offsets in ms."""
    unique_labels = sorted(set(labels) - set(exclusions or ''))
    oo = np.column_stack([np.asarray(onsets) / 1000, np.asarray(offsets) / 1000])
    tmpl, png_song, label_times = make_templates(raw, fs, oo, labels, unique_labels, time_stretch, freq_stretch)
    out = song_file + '.SyllTemplates.' + str(template_increment) + '.template.mat'
    assl_io.save_syllable_templates(os.path.join(output_dir, out), tmpl)
    plot_template_png(os.path.join(output_dir, out + '.SyllableTemplates.png'), png_song, fs, label_times, unique_labels)
    print('Saved templates to %s in directory %s' % (out, output_dir))
    return os.path.join(output_dir, out)


def make_specific_sequence_templates(raw, fs, song_file, output_dir, template_increment, sequence,
                                     time_stretch, freq_stretch, labels, onsets, offsets):
    """Port of MakeSpecificSyllableTemplatesFromFile.m.

    One template file per occurrence of ``sequence`` in ``labels``, spanning
    the whole sequence (+/- 10 ms), saved as variable MotifTemplate.
    """
    import scipy.io as sio
    saved = []
    start = 0
    count = 0
    while True:
        k = labels.find(sequence, start)
        if k < 0:
            break
        count += 1
        e = k + len(sequence) - 1
        oo = np.array([[onsets[k] / 1000 - 0.01, offsets[e] / 1000 + 0.01]])
        tmpl, _s, _t = make_templates(raw, fs, oo, 'X', ['X'], time_stretch, freq_stretch)
        warps = tmpl[0][0]
        for w in warps:
            w['Label'] = sequence
        fields = list(warps[0].keys())
        sarr = np.zeros((1, len(warps)), dtype=[(f, object) for f in fields])
        for i, w in enumerate(warps):
            for f in fields:
                v = w[f]
                sarr[0, i][f] = v.reshape(-1, 1) if isinstance(v, np.ndarray) and v.ndim == 1 else v
        out = '%s.%s.%d.template.mat' % (song_file, sequence, count + template_increment)
        sio.savemat(os.path.join(output_dir, out), {'MotifTemplate': sarr}, do_compression=True)
        print('Saved templates to %s in directory %s' % (out, output_dir))
        saved.append(out)
        start = k + 1
    return saved
