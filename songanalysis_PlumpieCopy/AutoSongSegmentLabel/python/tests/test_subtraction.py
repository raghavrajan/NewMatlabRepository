"""Matched playback subtraction on simulated playbacks."""

import numpy as np
import pytest
from scipy import ndimage, signal

from assl import subtraction

FS = 44100
AT = FS // 2


def _playback(gain=1.0, delay=0.0, ppm=0.0, echoes=()):
    rng = np.random.default_rng(1)
    sos = signal.butter(4, [500, 8000], 'band', fs=FS, output='sos')
    src = signal.sosfilt(sos, rng.normal(size=FS)) * (1 + np.sin(2 * np.pi * 6 * np.arange(FS) / FS))
    y = np.zeros(2 * FS)
    y[AT:AT + FS] = src
    out = y.copy()
    for ms, g in echoes:
        out += g * np.roll(y, int(ms * FS / 1000))
    pos = np.arange(len(y)) * (1 + ppm * 1e-6) - delay
    return gain * ndimage.map_coordinates(out, [pos], order=5)


def _call():
    c = np.zeros(2 * FS)
    n = FS // 10
    t = np.arange(n) / FS
    c[AT + 20000:AT + 20000 + n] = 0.2 * np.hanning(n) * sum(np.sin(2 * np.pi * 600 * k * t) for k in range(1, 6))
    return c


@pytest.mark.parametrize('kw, ppm', [
    (dict(gain=0.7, delay=0.5), 0),
    (dict(gain=-0.7, delay=0.5), 0),
    (dict(gain=0.7, delay=0.3, echoes=[(4, 0.4), (11, -0.2)]), 0),
    (dict(gain=0.7, delay=0.3, ppm=30, echoes=[(4, 0.4)]), 30)])
def test_call_under_playback_is_kept(kw, ppm):
    rng = np.random.default_rng(2)
    tmpl = _playback()[AT - 2000:AT + FS + 2000]
    pb, call = _playback(**kw), _call()
    raw = pb + call + rng.normal(0, 0.002, len(pb))
    m = subtraction.match_playback(raw, tmpl, FS, 0, len(raw))
    est = np.zeros(len(raw))
    a, b = max(m.start, 0), min(m.start + len(m.estimate), len(raw))
    est[a:b] = m.estimate[a - m.start:b - m.start]
    left = raw - est - call
    assert np.std(left) < 0.1 * np.std(pb)                  # over 20 dB removed
    s = slice(AT + 20000, AT + 20000 + FS // 10)
    assert np.corrcoef((raw - est)[s], call[s])[0, 1] > 0.9
    assert m.drift_ppm == pytest.approx(ppm, abs=5)


def test_unrelated_template_and_silence():
    rng = np.random.default_rng(3)
    raw = _playback()
    m = subtraction.match_playback(raw, rng.normal(size=FS), FS, 0, len(raw))
    assert m.removed_db < 3
    assert subtraction.match_playback(raw, np.zeros(FS), FS, 0, len(raw)) is None
    assert subtraction.match_playback(np.zeros(FS), raw, FS, 0, FS) is None


def test_loud_sounds_over_the_playback():
    """Noise bursts 20 dB above the playback do not spoil the fit elsewhere."""
    rng = np.random.default_rng(4)
    tmpl = _playback()[AT - 2000:AT + FS + 2000]
    pb = _playback(gain=0.7, delay=0.3, echoes=[(4, 0.4)])
    raw = pb + rng.normal(0, 0.002, len(pb))
    clean = np.ones(len(raw), bool)
    for a in (3000, 15000, 30000):
        raw[AT + a:AT + a + 3000] += rng.normal(0, 10 * np.std(pb[AT:AT + FS]), 3000)
        clean[AT + a - 50:AT + a + 3050] = False
    m = subtraction.match_playback(raw, tmpl, FS, 0, len(raw))
    left = raw.copy()
    left[m.start:m.start + len(m.estimate)] -= m.estimate
    s = np.zeros(len(raw), bool)
    s[AT:AT + FS] = True
    assert np.std(left[s & clean]) < 0.1 * np.std(pb[s & clean])
    assert m.removed_db > 15
