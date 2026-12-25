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

The recording may hold only part of the playback: it can start or end during
the playback, or the playback can start late or stop early. Only the stretch
of the template that is found in the recording is fitted and subtracted.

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
# used:       (first, last + 1) template sample that was found and subtracted
# score:      how far the match stands out from chance; see MIN_SCORE
Match = namedtuple('Match', 'estimate start removed_db drift_ppm used score')

MIN_SCORE = 10.0        # below this the playback is probably not in the recording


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


def _fit_robust(d, t, L, est, frame, valid, rounds=5, iterations=12):
    """Refit the filter with frames weighted by 1 / (energy left in them).

    ``est`` is the plain least-squares fit to start from; samples where
    ``valid`` is 0 are ignored. Each round solves the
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
    used = np.bincount(idx, valid) > 0
    h = np.zeros(L)
    for k in range(rounds):
        e = _frame_energy(d - est, idx)
        w = (1 / (e + np.percentile(e[used], 10) + 1e-6 * np.mean(d ** 2)))[idx] * valid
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
            if gz <= 1e-5 * first or gz <= 0:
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


def _level(x, fs):
    """Local (20 ms) rms."""
    return np.sqrt(np.maximum(ndimage.uniform_filter1d(x ** 2, max(int(0.02 * fs), 1), mode='constant'), 0))


def _locate(d, t, fs):
    """Best start of ``t`` relative to ``d`` (can be negative) and its score.

    Both are first brought to an even level, so that loud sounds do not decide
    and soft syllables count as much as loud ones. The correlation is divided
    by the size of the template part that overlaps ``d``, so partly recorded
    playbacks are compared fairly with complete ones.
    """
    lt, ld = _level(t, fs), _level(d, fs)
    te = t / (lt + 0.02 * lt.max())
    de = d / (ld + np.percentile(ld, 20) + 1e-6 * ld.max())
    c = signal.correlate(de, te, 'full', method='fft')      # lags -(len(t)-1) ...
    cs = np.r_[0, np.cumsum(te ** 2)]
    lag = np.arange(len(c)) - (len(t) - 1)
    overlap = cs[np.clip(len(d) - lag, 0, len(t))] - cs[np.clip(-lag, 0, len(t))]
    r = np.abs(c) / np.sqrt(overlap + 0.01 * cs[-1])        # abs: polarity can differ
    k = int(np.argmax(r))
    return int(lag[k]), float(r[k] / (np.median(r) / 0.6745 + 1e-30))


def _present(d, est, valid, frame, background):
    """First and last + 1 sample of the stretch where ``est`` really is in ``d``.

    Each frame votes for (subtracting lowers its energy) or against; the
    stretch with the highest total is kept. An end is only cut off if the
    votes against it are clear.
    """
    idx = np.arange(len(d)) // frame
    v = np.log((_frame_energy(d * valid, idx) + background) /
               (_frame_energy((d - est) * valid, idx) + background))
    cs = np.r_[0, np.cumsum(v)]
    low = np.minimum.accumulate(cs)
    b = int(np.argmax(cs - low))
    a = int(np.argmin(cs[:b + 1]))
    if cs[b] - cs[a] < 5:       # nothing clearly found: no basis for cutting
        return 0, len(d)
    first = a * frame if cs[a] < -5 else 0
    last = b * frame if cs[-1] - cs[b] < -5 else len(d)
    return first, min(last, len(d))


def match_playback(raw, template, fs, lo=0, hi=None, filter_ms=40.0, pre_ms=3.0, max_drift_ppm=100.0):
    """Fit ``template`` to the playback in raw[lo:hi] (default: anywhere).

    raw and template must have the same sampling rate ``fs``. Returns a Match,
    or None if there is nothing to fit.
    """
    t = _highpass(template, fs)
    lo, hi = max(int(lo), 0), len(raw) if hi is None else min(int(hi), len(raw))
    if hi - lo < 2 or not np.any(t):
        return None
    d = _highpass(raw, fs)
    if not np.any(d[lo:hi]):
        return None
    lag, score = _locate(d[lo:hi], t, fs)

    pre = int(round(pre_ms * fs / 1000))
    longest = max(int(round(filter_ms * fs / 1000)), 1)
    start = lo + lag - pre
    n = len(t) + longest - 1
    seg, valid = np.zeros(n), np.zeros(n)
    a, b = max(start, 0), min(start + n, len(d))
    if b <= a:
        return None
    seg[a - start:b - start] = d[a:b]
    valid[a - start:b - start] = 1
    frame = max(int(round(0.005 * fs)), 1)
    background = np.percentile(_frame_energy(d, np.arange(len(d)) // frame), 10) + 1e-6 * np.mean(seg ** 2)

    coef = ndimage.spline_filter1d(t, order=5, mode='constant')
    # template samples that can be in the recording
    used = (max(-start - pre, 0), min(len(t), len(d) - start - pre))

    def part(ppm):
        return (t if ppm == 0 else _stretch(coef, ppm))[used[0]:used[1]]

    def filter_length():
        # a filter that is long compared to the template would also fit (and
        # so remove) sounds that are not part of the playback
        return max(min(longest, (used[1] - used[0]) // 10), min(pre + 1, longest))

    def fit(ppm):
        L = filter_length()
        w = slice(used[0], used[1] + L - 1)
        est = np.zeros(n)
        est[w] = _fit(seg[w], part(ppm), L)
        return est

    def refit(ppm, est, rounds):
        L = filter_length()
        w = slice(used[0], used[1] + L - 1)
        new = np.zeros(n)
        new[w] = _fit_robust(seg[w], part(ppm), L, est[w], frame, valid[w], rounds)
        return new

    def shrink(est):
        """Drop template ends that are not in the recording; True if changed."""
        nonlocal used
        first, last = _present(seg, est, valid, frame, background)
        new = (max(used[0], first - pre if first > 0 else 0),
               min(used[1], last - pre if last < n else len(t)))
        if new[1] - new[0] < frame or new == used:
            return False
        used = new
        # the end of a dropped part must not influence the fit
        valid[:max(first, 0)] = 0
        valid[last:] = 0
        return True

    if used[1] - used[0] < frame:
        return None
    est = fit(0.0)
    for _ in range(3):
        if not shrink(refit(0.0, est, 2)):
            break
        est = fit(0.0)

    ppm = 0.0
    def energy_left(ppm):
        # as fit(), but without computing the estimate: for a least-squares
        # filter h the energy left is |d|^2 - h . xcorr(d, t)
        L = filter_length()
        x = part(ppm)
        X = fft.rfft(x, nf)
        ac = fft.irfft(np.abs(X) ** 2, nf)[:L]
        xc = fft.irfft(np.conj(X) * D, nf)[:L]
        ac[0] *= 1 + RIDGE
        return -(linalg.solve_toeplitz(ac, xc) @ xc)

    if max_drift_ppm > 0 and used[1] - used[0] >= fs:     # too small to measure in under 1 s
        # coarse to fine search of the clock difference
        w = slice(used[0], used[1] + filter_length() - 1)
        nf = fft.next_fast_len(2 * (w.stop - w.start), real=True)
        D = fft.rfft((seg * valid)[w], nf)
        best = energy_left(0.0)
        step = max_drift_ppm / 5
        grid = np.arange(-5, 6) * step
        for _ in range(4):
            for p in grid:
                if p == ppm or abs(p) > max_drift_ppm:
                    continue
                left = energy_left(p)
                if left < best:
                    best, ppm = left, float(p)
            step /= 3
            grid = ppm + np.array([-2, -1, 1, 2]) * step

        est = fit(ppm)

    for _ in range(3):
        est = refit(ppm, est, 4)
        if not shrink(est):
            break
    ok = valid > 0
    return Match(est, start, _removed_db(seg[ok], est[ok], frame), ppm, used, score)
