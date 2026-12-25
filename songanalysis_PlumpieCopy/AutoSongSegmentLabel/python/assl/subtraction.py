"""Subtract a known playback from a recording.

A sound played from a speaker is the same every time, apart from volume,
sub-sample timing, echoes and the response of the speaker, room and
microphone. All of these are linear, so one short FIR filter, fitted by least
squares, turns a clean recording of the playback into the playback as it was
picked up in another recording. What is left after subtracting it is
everything that was not the playback, e.g. a bird calling during it.

Sounds made close to the microphone (calls, hops, wing flaps) can be much
louder than the playback. The fit is therefore repeated with less weight on
the moments that the playback does not explain, see _fit_robust.

Not in the MATLAB version, which subtracts the template unchanged.
"""

from collections import namedtuple
from fractions import Fraction

import numpy as np
from scipy import fft, linalg, ndimage, signal

HIGHPASS_HZ = 300.0
RIDGE = 1e-4            # relative to template power; keeps the fit stable

# estimate:   the playback as fitted to the recording
# start:      0-based sample of the recording where ``estimate`` starts
# removed_db: typical (median over 5 ms frames) drop in energy above 300 Hz, where
#             the playback is louder than the background; higher is better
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


def _frame_energy(x, idx):
    return np.bincount(idx, x ** 2) / np.bincount(idx)


def _fit_robust(d, t, L, est, frame, rounds=5, iterations=12):
    """Refit the filter with frames weighted by 1 / (energy left in them).

    ``est`` is the plain least-squares fit to start from. Each round solves the
    weighted least-squares problem by conjugate gradients, preconditioned with
    the Toeplitz matrix of the weighted template.
    """
    n = len(d)
    nf = fft.next_fast_len(n + L, real=True)
    T = fft.rfft(t, nf)

    def apply(h):
        return fft.irfft(T * fft.rfft(h, nf), nf)[:n]

    def adjoint(y):
        return fft.irfft(np.conj(T) * fft.rfft(y, nf), nf)[:L]

    idx = np.arange(n) // frame
    h = np.zeros(L)
    for k in range(rounds):
        e = _frame_energy(d - est, idx)
        w = (1 / (e + np.percentile(e, 10) + 1e-6 * np.mean(d ** 2)))[idx]
        w /= w.max()
        tw = t * np.sqrt(w[:len(t)])
        ac = signal.fftconvolve(tw, tw[::-1])[len(t) - 1:len(t) - 1 + L]
        if ac[0] <= 0:
            break
        ridge = RIDGE * ac[0]
        ac[0] += ridge
        g = adjoint(w * (d - apply(h))) - ridge * h
        z = linalg.solve_toeplitz(ac, g)
        p, gz = z, g @ z
        first = gz
        for _ in range(iterations):
            if gz <= 1e-6 * first or gz <= 0:
                break
            q = adjoint(w * apply(p)) + ridge * p
            a = gz / (p @ q)
            h = h + a * p
            g = g - a * q
            z = linalg.solve_toeplitz(ac, g)
            gz, old = g @ z, gz
            p = z + gz / old * p
        est = apply(h)
    return est


def _removed_db(d, est, frame):
    """See Match. 0 if the playback is nowhere louder than the background."""
    idx = np.arange(len(d)) // frame
    left, fitted = _frame_energy(d - est, idx), _frame_energy(est, idx)
    loud = fitted > 4 * np.percentile(left, 10) + 1e-6 * np.mean(d ** 2)
    if not np.any(loud):
        return 0.0
    before = _frame_energy(d, idx)[loud]
    return float(np.median(10 * np.log10(before / np.maximum(left[loud], before * 1e-12) + 1e-12)))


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
    frame = max(int(round(0.005 * fs)), 1)
    est = _fit_robust(seg, t if best_ppm == 0 else _stretch(coef, best_ppm), L, est, frame)
    return Match(est, start, _removed_db(seg, est, frame), best_ppm)
