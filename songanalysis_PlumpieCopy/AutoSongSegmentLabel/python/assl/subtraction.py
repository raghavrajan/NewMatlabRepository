"""Subtract a known playback from a recording.

A sound played from a speaker is the same every time, apart from volume,
sub-sample timing, echoes and the response of the speaker, room and
microphone. All of these are linear, so one short FIR filter, fitted by least
squares, turns a clean recording of the playback into the playback as it was
picked up in another recording. What is left after subtracting it is
everything that was not the playback, e.g. a bird calling during it.

Not in the MATLAB version, which subtracts the template unchanged.
"""

from collections import namedtuple
from fractions import Fraction

import numpy as np
from scipy import linalg, ndimage, signal

HIGHPASS_HZ = 300.0
RIDGE = 1e-4            # relative to template power; keeps the fit stable

# estimate:   the playback as fitted to the recording
# start:      0-based sample of the recording where ``estimate`` starts
# removed_db: drop in energy (above 300 Hz) over the playback; higher is better
# drift_ppm:  clock difference between template and recording
Match = namedtuple('Match', 'estimate start removed_db drift_ppm')


def resample(x, fs_from, fs_to):
    """Resample ``x`` if the sampling rates differ."""
    if fs_from == fs_to:
        return np.asarray(x, dtype=float)
    r = Fraction(fs_to / fs_from).limit_denominator(1000)
    return signal.resample_poly(np.asarray(x, dtype=float), r.numerator, r.denominator)


def _highpass(x, fs):
    sos = signal.butter(4, HIGHPASS_HZ, 'highpass', fs=fs, output='sos')
    x = np.asarray(x, dtype=float)
    return signal.sosfiltfilt(sos, x - np.median(x))


def _stretch(coef, ppm):
    """Template (as spline coefficients) with its clock changed by ``ppm``."""
    pos = np.arange(len(coef)) * (1 + ppm * 1e-6)
    return ndimage.map_coordinates(coef, [pos], order=5, prefilter=False, mode='constant')


def _fit(d, t, L):
    """Least-squares FIR filter (length L) from ``t`` to ``d``, applied to ``t``.

    ``d`` has len(t) + L - 1 samples, the full length of the filtered template.
    """
    n = signal.fftconvolve
    ac = n(t, t[::-1])[len(t) - 1:]
    ac = np.r_[ac, np.zeros(max(0, L - len(ac)))][:L]
    if ac[0] <= 0:
        return np.zeros(len(d))
    xc = n(d, t[::-1])[len(t) - 1:len(t) - 1 + L]
    ac[0] *= 1 + RIDGE
    return n(t, linalg.solve_toeplitz(ac, xc))


def match_playback(raw, template, fs, lo, hi, filter_ms=40.0, pre_ms=3.0, max_drift_ppm=100.0):
    """Fit ``template`` to the playback that starts within raw[lo:hi].

    raw and template must have the same sampling rate ``fs``. Returns a Match,
    or None if there is nothing to fit.
    """
    t = _highpass(template, fs)
    lo, hi = max(int(lo), 0), min(int(hi), len(raw))
    if hi - lo < 2 or not np.any(t):
        return None
    d = _highpass(raw, fs)
    # abs: the polarity can differ between recording set-ups
    r = np.abs(signal.correlate(d[lo:hi], t, 'full', method='fft'))
    start = lo + int(np.argmax(r)) - (len(t) - 1)

    # a filter that is long compared to the template would also fit (and so
    # remove) sounds that are not part of the playback
    L = max(min(int(round(filter_ms * fs / 1000)), len(t) // 10), 1)
    start -= min(int(round(pre_ms * fs / 1000)), L - 1)
    n = len(t) + L - 1
    seg = np.zeros(n)
    a, b = max(start, 0), min(start + n, len(d))
    if b <= a:
        return None
    seg[a - start:b - start] = d[a:b]
    energy = seg @ seg
    if energy <= 0:
        return None

    coef = ndimage.spline_filter1d(t, order=5, mode='constant')

    def attempt(ppm):
        est = _fit(seg, t if ppm == 0 else _stretch(coef, ppm), L)
        return np.sum((seg - est) ** 2), est

    best_ppm, (best, est) = 0.0, attempt(0.0)
    if max_drift_ppm > 0:
        # coarse to fine search of the clock difference
        step = max_drift_ppm / 5
        grid = np.arange(-5, 6) * step
        for _ in range(4):
            for ppm in grid:
                if ppm == best_ppm or abs(ppm) > max_drift_ppm:
                    continue
                left, e = attempt(ppm)
                if left < best:
                    best, best_ppm, est = left, float(ppm), e
            step /= 3
            grid = best_ppm + np.array([-2, -1, 1, 2]) * step
    return Match(est, start, float(10 * np.log10(energy / max(best, energy * 1e-12))), best_ppm)
