"""Numerical core (no GUI): segmentation, FF, template matching, file I/O."""

import os

import numpy as np

from assl import dsp, io as assl_io, yin
from assl.bouts import get_bout_edges

from conftest import EXPECTED_ONSETS_MS, SYLLABLES


def _song(songs, k=0):
    x, fs = assl_io.get_data(songs, 'song%d.wav' % k, 'wav', 1)
    return x, fs


def test_segmentation_finds_planted_syllables(songs):
    x, fs = _song(songs)
    la = dsp.log_amplitude_aronov_fee(x, fs, 5, 0.9, 1000, 4000)
    on, off = dsp.segment_data_aronov_fee(la, fs, 5, 10, np.array([-30.0, -36.0]))
    assert np.round(on).astype(int).tolist() == EXPECTED_ONSETS_MS
    assert np.all(off > on)
    for (a, b, _f0), o, f in zip(SYLLABLES, on, off):
        assert abs(o / 1000 - a) < 0.01 and abs(f / 1000 - b) < 0.01


def test_log_amplitude_of_silence_is_minus_inf_not_nan():
    x = np.zeros(4410)
    la = dsp.log_amplitude_aronov_fee(x, 44100)
    assert not np.any(np.isnan(la))


def test_yin_fundamental_frequency(songs):
    x, fs = _song(songs)
    f0 = 2.0 ** yin.yin(x, fs, minf0=300)['f0'] * 440
    t = np.linspace(0, len(x) / fs, len(f0))
    for a, b, true_f0 in SYLLABLES:
        m = (t > a + 0.02) & (t < b - 0.02)
        assert abs(np.nanmedian(f0[m]) - true_f0) / true_f0 < 0.03


def test_template_match_finds_planted_offset():
    rng = np.random.default_rng(1)
    data = rng.normal(size=(30, 200))
    template = data[:, 20:40]
    template = (template - template.mean()) / template.std(ddof=1)
    m = dsp.cal_template_match(template, data)
    assert int(np.argmax(m)) == 20


def test_matlab_round_is_half_away_from_zero():
    assert dsp.matlab_round(2.5) == 3 and dsp.matlab_round(-2.5) == -3 and dsp.matlab_round(0.5) == 1


def test_note_file_roundtrip(tmp_path):
    p = str(tmp_path / 'x.wav.not.mat')
    on, off = np.array([10.0, 50.0]), np.array([30.0, 80.0])
    assl_io.save_note_file(p, on, off, 'ab', np.array([-30.0, -36.0]), 5, 5, 10)
    n = assl_io.load_note_file(p)
    assert np.allclose(n['onsets'], on) and np.allclose(n['offsets'], off)
    assert n['labels'] == 'ab'


def test_bout_edges():
    on = np.array([a for a, _b, _f in SYLLABLES]) * 1000
    off = np.array([b for _a, b, _f in SYLLABLES]) * 1000
    b = get_bout_edges(on, off, 500, 100, 4.0)
    # the lone syllable at 3 s is not a bout (< 3 syllables)
    assert np.allclose(b, [[400, 2030]])
    # a 200 ms inter-bout interval splits at the 220 ms gap
    assert np.allclose(get_bout_edges(on, off, 200, 100, 4.0), [[400, 1180], [1200, 2030]])


def test_file_list(songs):
    assert assl_io.read_file_list(os.path.join(songs, 'filelist.txt')) == ['song0.wav', 'song1.wav', 'song2.wav']
