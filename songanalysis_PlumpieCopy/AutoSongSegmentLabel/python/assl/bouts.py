"""Bout detection and syllable sequence statistics.

Ports of ASSLGetBoutEdges.m and CalculateSyllTransitionProbabilities.m.
"""

import os

import numpy as np

from . import io as assl_io


def get_bout_edges(onsets, offsets, inter_bout_interval, bout_padding, file_dur):
    """Port of ASSLGetBoutEdges.m.

    onsets/offsets, inter_bout_interval and bout_padding in ms; file_dur in s.
    Returns an (n, 2) array of [onset, offset] in ms. Bouts that touch the
    file edges or have fewer than 3 syllables are dropped.
    """
    onsets = np.asarray(onsets, dtype=float)
    offsets = np.asarray(offsets, dtype=float)
    bouts = []
    if len(onsets) == 0:
        return np.zeros((0, 2))
    intervals = onsets[1:] - offsets[:-1]
    long_ints = np.nonzero(intervals >= inter_bout_interval)[0]
    edge = inter_bout_interval - bout_padding
    if len(long_ints):
        for i, li in enumerate(long_ints):
            if i == 0:
                b_on = onsets[0] - bout_padding
            else:
                b_on = onsets[long_ints[i - 1] + 1] - bout_padding
            b_off = offsets[li] + bout_padding
            if b_on > edge:
                bouts.append([b_on, b_off])
        b_on = onsets[long_ints[-1] + 1] - bout_padding
        b_off = offsets[-1] + bout_padding
        if b_off < file_dur * 1000 - edge:
            bouts.append([b_on, b_off])
    else:
        b_on = onsets[0] - bout_padding
        b_off = offsets[-1] + bout_padding
        if b_on > edge and b_off < 1000 * file_dur - edge:
            bouts.append([b_on, b_off])
    bouts = np.array(bouts, dtype=float).reshape(-1, 2)
    keep = [np.sum((onsets >= b[0]) & (onsets <= b[1])) >= 3 for b in bouts]
    return bouts[np.asarray(keep, dtype=bool)] if len(bouts) else bouts


def bout_label_strings(onsets, offsets, labels, inter_bout_interval):
    """Split one file's labels into bouts at intervals >= inter_bout_interval (s).

    Returns a string with each bout wrapped as 'Q...q' (as in
    CalculateSyllTransitionProbabilities.m).
    """
    onsets = np.asarray(onsets, dtype=float)
    offsets = np.asarray(offsets, dtype=float)
    if len(onsets) == 0:
        return ''
    isi = (onsets[1:] - offsets[:-1]) / 1000
    long_ints = np.nonzero(isi >= inter_bout_interval)[0]
    starts = [0] + list(long_ints + 1)
    ends = list(long_ints) + [len(onsets) - 1]
    return ''.join('Q' + labels[s:e + 1] + 'q' for s, e in zip(starts, ends))


def syll_transition_probabilities(all_labels):
    """Transition probabilities from a 'Q..q' bout string.

    Returns (unique_labels, prob matrix [from, to]), printing a summary as
    the MATLAB function does.
    """
    uniq = sorted(set(all_labels))
    arr = np.array(list(all_labels))
    P = np.zeros((len(uniq), len(uniq)))
    for i, u in enumerate(uniq):
        if u == 'q':
            continue
        m = np.nonzero(arr == u)[0]
        m = m[m + 1 < len(arr)]
        nxt = arr[m + 1]
        for j, v in enumerate(uniq):
            P[i, j] = np.sum(nxt == v) / max(len(np.nonzero(arr == u)[0]), 1)
    print('Syllable transition probabilities ')
    for i, u in enumerate(uniq):
        print(''.join('%s(%g), ' % (u + uniq[j], P[i, j]) for j in np.nonzero(P[i] > 0)[0]))
    print('Syllable frequencies')
    print(''.join('%s-%i, ' % (u, np.sum(arr == u)) for u in uniq))
    return uniq, P


def syll_transition_probabilities_from_files(note_file_list, note_dir, inter_bout_interval):
    """Port of CalculateSyllTransitionProbabilities.m (reads .not.mat files)."""
    files = assl_io.read_file_list(note_file_list)
    all_labels = ''
    for f in files:
        n = assl_io.load_note_file(os.path.join(note_dir, f + '.not.mat'))
        all_labels += bout_label_strings(n['onsets'], n['offsets'], n['labels'], inter_bout_interval)
    return syll_transition_probabilities(all_labels)
