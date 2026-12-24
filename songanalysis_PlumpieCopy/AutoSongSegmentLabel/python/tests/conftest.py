"""Shared fixtures for the ASSL test suite.

The GUI tests run Qt offscreen (no window appears) unless QT_QPA_PLATFORM is
already set. Mouse clicks / key presses (``ginput``) and dialogs are replaced
by scripted inputs, see the ``gui`` fixture.

Run from the ``python`` directory:  python -m pytest tests
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from assl.__main__ import _fix_qt_plugin_path  # noqa: E402

_fix_qt_plugin_path()

import matplotlib  # noqa: E402

matplotlib.use('QtAgg')

from PyQt5 import QtWidgets  # noqa: E402

# Planted syllables of the synthetic songs: (start s, end s, fundamental Hz)
SYLLABLES = [(0.5, 0.6, 900), (0.7, 0.85, 1500), (1.0, 1.08, 2500), (1.3, 1.45, 900),
             (1.55, 1.7, 1500), (1.85, 1.93, 2500), (3.0, 3.1, 900)]
SONG_FS = 44100
N_SONGS = 3
EXPECTED_ONSETS_MS = [504, 704, 1001, 1305, 1553, 1851, 3004]


def make_songs(out_dir, n=N_SONGS, fs=SONG_FS, seed=0):
    """Write ``n`` 4-s wav files with harmonic syllables + filelist.txt."""
    import soundfile as sf
    rng = np.random.default_rng(seed)
    os.makedirs(out_dir, exist_ok=True)
    names = []
    for f in range(n):
        x = rng.normal(0, 0.002, int(fs * 4))
        t = np.arange(len(x)) / fs
        for a, b, f0 in SYLLABLES:
            m = (t >= a) & (t < b)
            tt = t[m] - a
            env = np.sin(np.pi * tt / (b - a))
            x[m] += 0.3 * env * sum(np.sin(2 * np.pi * f0 * k * tt) / k for k in range(1, 4))
        fn = 'song%d.wav' % f
        sf.write(os.path.join(out_dir, fn), x, fs)
        names.append(fn)
    with open(os.path.join(out_dir, 'filelist.txt'), 'w') as fh:
        fh.write('\n'.join(names) + '\n')
    return out_dir


@pytest.fixture(scope='session')
def qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    yield app


@pytest.fixture(scope='session')
def song_template_dir(tmp_path_factory):
    return make_songs(str(tmp_path_factory.mktemp('song_template')))


@pytest.fixture
def songs(tmp_path, song_template_dir):
    """A fresh copy of the synthetic songs for one test."""
    import shutil
    d = str(tmp_path / 'songs')
    shutil.copytree(song_template_dir, d)
    return d


class ScriptedGui:
    """Replaces ginput and dialogs with scripted answers.

    clicks:  list of (x, button) / (x, y, button) / None (None = Enter).
             button 1 = left, 3 = right, ord('a') = key 'a'.
    answers: values returned, in order, by inputdlg / inputdlg_float.
    msgs:    texts of message boxes shown.
    """

    def __init__(self):
        self.clicks = []
        self.answers = []
        self.msgs = []
        self.played = []
        self.getfile = None     # (filename, dir) for uigetfile
        self.getdir = None

    def ginput(self, canvases, n=1, **_kw):
        xs, ys, bs = [], [], []
        for _ in range(n):
            if not self.clicks:
                break
            c = self.clicks.pop(0)
            if c is None:
                break
            x, y, b = (c[0], 0.0, c[1]) if len(c) == 2 else c
            xs.append(x)
            ys.append(y)
            bs.append(b)
        return xs, ys, bs, None

    def answer(self, *_a, **_k):
        return self.answers.pop(0) if self.answers else None


@pytest.fixture
def gui(monkeypatch, tmp_path, qapp):
    """Scripted inputs; the working directory (MATLAB StartDir) is tmp_path/run."""
    from assl.gui import common as C
    g = ScriptedGui()
    run = tmp_path / 'run'
    run.mkdir()
    monkeypatch.chdir(run)
    monkeypatch.setattr(C, 'ginput', g.ginput)
    monkeypatch.setattr(C, 'msgbox', lambda text, *a, **k: g.msgs.append(text))
    monkeypatch.setattr(C, 'inputdlg', lambda *a, **k: (lambda v: None if v is None else str(v))(g.answer()))
    monkeypatch.setattr(C, 'inputdlg_float', lambda *a, **k: (lambda v: None if v is None else float(v))(g.answer()))
    monkeypatch.setattr(C, 'uigetfile', lambda *a, **k: g.getfile)
    monkeypatch.setattr(C, 'uigetdir', lambda *a, **k: g.getdir)
    monkeypatch.setattr(C, 'soundsc', lambda data, fs: g.played.append((len(data), fs)))
    monkeypatch.setattr(C, 'NO_WAIT', True, raising=False)
    yield g
    for w in QtWidgets.QApplication.topLevelWidgets():
        w.close()
    qapp.processEvents()


@pytest.fixture
def main(gui, songs, qapp):
    """Main window with the synthetic file list loaded and segmented."""
    from assl.gui.main_window import MainWindow
    w = MainWindow()
    w.show()
    w.ASSL.InputFileMode = 'multiple'
    w.FileListButton.setChecked(True)
    w.WavFileButton.setChecked(True)
    gui.getfile = ('filelist.txt', songs)
    w.LoadFilesButton_Callback()
    w.SegementSongsAronovFeeButton_Callback()
    qapp.processEvents()
    return w


def set_labels(w, pattern='abcabca'):
    """Give every file the same labels (synthetic songs have 7 syllables)."""
    A = w.ASSL
    A.SyllLabels = [pattern[:len(o)] for o in A.SyllOnsets]
