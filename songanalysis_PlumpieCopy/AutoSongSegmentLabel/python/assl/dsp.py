"""Signal processing used by AutoSongSegmentLabel.

Each function names the MATLAB file it ports. Indexing conventions are kept
so that onsets/offsets (in ms) come out identical to the MATLAB version: a
threshold crossing at MATLAB sample index k (1-based) gives a time of
k*1000/Fs ms.
"""

import numpy as np
from scipy import signal


# --------------------------------------------------------------------------
# MATLAB-compatible primitives
# --------------------------------------------------------------------------

def conv_same(a, b):
    """MATLAB conv(a, b, 'same') for 1-D vectors."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    full = signal.fftconvolve(a, b, mode='full')
    start = len(b) // 2
    return full[start:start + len(a)]


def filtfilt_fir(b, x):
    """MATLAB filtfilt(b, 1, x) (padding length 3*(nfilt-1))."""
    x = np.asarray(x, dtype=float)
    padlen = min(3 * (len(b) - 1), len(x) - 1)
    return signal.filtfilt(b, [1.0], x, padlen=padlen)


def fir1_bandpass(order, f_lo, f_hi, fs):
    """MATLAB fir1(order, [f_lo f_hi]*2/fs, 'bandpass') (Hamming window)."""
    return signal.firwin(order + 1, [f_lo, f_hi], pass_zero=False, fs=fs, window='hamming')


def bandpass(rawsong, fs, f_low, f_high):
    """Port of uisonganal/bandpass.m (8th order Butterworth, zero phase)."""
    if f_high >= 0.5 * fs - 500:
        f_high = 0.5 * fs - 1000
    sos = signal.butter(8, [f_low * 2 / fs, f_high * 2 / fs], btype='band', output='sos')
    x = np.asarray(rawsong, dtype=float)
    if len(x) <= 3 * 2 * sos.shape[0]:
        return x.copy()
    return signal.sosfiltfilt(sos, x)


def hanning(n):
    """MATLAB hanning(n) (symmetric, no zero end points)."""
    return signal.windows.hann(n + 2, sym=True)[1:-1]


def nextpow2(n):
    return int(np.ceil(np.log2(n)))


def matlab_round(x):
    """MATLAB round (half away from zero)."""
    x = np.asarray(x, dtype=float)
    r = np.sign(x) * np.floor(np.abs(x) + 0.5)
    return r.astype(int) if r.ndim else int(r)


# --------------------------------------------------------------------------
# Amplitude envelopes
# --------------------------------------------------------------------------

def log_amplitude_aronov_fee(raw, fs, fft_win_size=5, fft_win_overlap=0.9,
                             f_high=1000, f_low=4000):
    """Port of ASSLCalculateLogAmplitudeAronovFee.m.

    ``f_high`` is the high-pass cut-off and ``f_low`` the low-pass cut-off,
    in Hz, as in the MATLAB code. Window size is in ms.
    """
    b = fir1_bandpass(80, f_high, f_low, fs)
    filt = filtfilt_fir(b, raw)
    n = max(1, matlab_round(fft_win_size / 1000 * fs))
    win = np.ones(n) / n
    # FFT convolution can leave tiny negative values where MATLAB's direct
    # convolution of a non-negative signal gives exactly 0 (-> -Inf dB)
    power = np.maximum(conv_same(filt * filt, win), 0.0)
    with np.errstate(divide='ignore'):
        return 10 * np.log10(power)


def log_amplitude(raw, fs, fft_win_size=5, fft_win_overlap=0.9, f_high=1000, f_low=7000):
    """Port of ASSLCalculateLogAmplitude.m (same computation, different defaults)."""
    return log_amplitude_aronov_fee(raw, fs, fft_win_size, fft_win_overlap, f_high, f_low)


def amplitude_aronov_fee_without_log(raw, fs, fft_win_size=5, fft_win_overlap=0.9,
                                     f_high=1000, f_low=4000):
    """Port of ASSLCalculateLogAmplitudeAronovFee_WithoutLog.m."""
    b = fir1_bandpass(80, f_high, f_low, fs)
    filt = filtfilt_fir(b, raw)
    n = max(1, matlab_round(fft_win_size / 1000 * fs))
    return conv_same(np.abs(filt), np.ones(n) / n)


def log_amplitude_kao(raw, fs, *args):
    """Port of ASSLCalculateLogAmplitudeKao.m (2 ms rectified smoothing)."""
    n = max(1, matlab_round(2 * fs / 1000))
    return conv_same(np.abs(raw), np.ones(n) / n)


# --------------------------------------------------------------------------
# Segmentation
# --------------------------------------------------------------------------

def _transitions(mask):
    """MATLAB conv([1 -1], double(mask)); returns 1-based onset/offset idx."""
    t = np.concatenate([mask.astype(int), [0]]) - np.concatenate([[0], mask.astype(int)])
    onsets = np.nonzero(t > 0)[0] + 1
    offsets = np.nonzero(t < 0)[0] + 1
    return onsets, offsets


def _merge_and_filter(onsets, offsets, fs, min_int, min_dur):
    onsets = np.asarray(onsets, dtype=float)
    offsets = np.asarray(offsets, dtype=float)
    if len(onsets) > 1:
        temp_int = (onsets[1:] - offsets[:-1]) * 1000 / fs
        real_ints = temp_int > min_int
        onsets = np.concatenate([[onsets[0]], onsets[1:][real_ints]])
        offsets = np.concatenate([offsets[:-1][real_ints], [offsets[-1]]])
    temp_dur = (offsets - onsets) * 1000 / fs
    real_durs = temp_dur > min_dur
    onsets = onsets[real_durs]
    offsets = offsets[real_durs]
    return onsets * 1000 / fs, offsets * 1000 / fs


def segment_data(smooth, fs, min_int, min_dur, threshold):
    """Port of ASSLSegmentData.m. Returns onsets, offsets in ms."""
    threshold = np.atleast_1d(threshold)[0]
    on, off = _transitions(np.asarray(smooth) > threshold)
    if len(on) == 0:
        return np.zeros(0), np.zeros(0)
    if len(on) != len(off):
        print('number of note onsets and offsets do not match')
        return np.zeros(0), np.zeros(0)
    return _merge_and_filter(on, off, fs, min_int, min_dur)


def segment_data_aronov_fee(smooth, fs, min_int, min_dur, threshold):
    """Port of ASSLSegmentDataAronovFee.m (two-threshold segmentation).

    threshold = [upper, lower]. Syllables are detected with the upper
    threshold and their boundaries extended to the lower threshold.
    """
    threshold = np.atleast_1d(np.asarray(threshold, dtype=float))
    upper = threshold[0]
    lower = threshold[1] if len(threshold) > 1 else threshold[0]
    smooth = np.asarray(smooth)
    on_u, off_u = _transitions(smooth > upper)
    on_l, off_l = _transitions(smooth > lower)
    if len(on_u) == 0:
        return np.zeros(0), np.zeros(0)
    if len(on_u) != len(off_u):
        print('number of note onsets and offsets do not match')
        return np.zeros(0), np.zeros(0)
    onsets = np.empty(len(on_u))
    offsets = np.empty(len(on_u))
    for i in range(len(on_u)):
        idx = np.nonzero(on_l <= on_u[i])[0]
        onsets[i] = on_l[idx[-1]] if len(idx) else on_u[i]
        idx = np.nonzero(off_l >= off_u[i])[0]
        offsets[i] = off_l[idx[0]] if len(idx) else off_u[i]
    onsets, first = np.unique(onsets, return_index=True)
    offsets = offsets[first]
    return _merge_and_filter(onsets, offsets, fs, min_int, min_dur)


def fisher_threshold(data):
    """Port of ASSLCalculateFisherThreshold.m. Returns [upper, lower]."""
    data = np.asarray(data, dtype=float)
    data = data[np.isfinite(data)]
    max_value = -10000
    thr = data.min()
    var_all = np.var(data, ddof=1)
    for i in np.linspace(data.min(), data.max(), 100):
        g1 = data[data < i]
        g2 = data[data >= i]
        if len(g1) > 1 and len(g2) > 1:
            crit = np.sqrt(var_all) / np.sqrt(np.var(g1, ddof=1) + np.var(g2, ddof=1))
        else:
            crit = 1
        if crit > max_value:
            max_value = crit
            thr = i
    below = data[data < thr]
    lower = below.mean() + 2 * below.std(ddof=1) if len(below) > 1 else thr - 1
    if lower > thr:
        lower = thr - 1
    return np.array([thr, lower])


def threshold_crossings(data, threshold):
    """Port of FindThresholdCrossings.m (returns 0-based indices)."""
    data = np.asarray(data, dtype=float)
    crossings = np.nonzero(np.abs(data - threshold) <= 0.5)[0]
    pc = np.nonzero(np.diff(crossings) > 1)[0]
    if len(pc) == 0:
        return np.zeros(0, dtype=int)
    groups = np.split(crossings, pc + 1)
    return np.array([g[np.argmin(np.abs(data[g]))] for g in groups])


# --------------------------------------------------------------------------
# Spectrogram display (uisonganal scale_spect / make_map / disp_idx_spect)
# --------------------------------------------------------------------------

def scale_spect(spect):
    """Port of scale_spect.m: index array 1..100 (dB below max)."""
    s = np.abs(spect)
    max_val = s.max() if s.size else 1.0
    s = np.where(s == 0, 1e-9 * max_val, s)
    s = 20 * np.log10(s)
    s = s - s.max()
    s = np.maximum(-100, s)
    return np.maximum(1, np.abs(np.floor(s))).astype(np.int16)


def hot(n):
    """MATLAB hot(n) colormap."""
    n1 = int(np.fix(3 / 8 * n))
    n2 = n1
    n3 = n - n1 - n2
    r = np.concatenate([np.arange(1, n1 + 1) / n1, np.ones(n - n1)])
    g = np.concatenate([np.zeros(n1), np.arange(1, n2 + 1) / n2, np.ones(n3)])
    b = np.concatenate([np.zeros(n1 + n2), np.arange(1, n3 + 1) / n3])
    return np.column_stack([r, g, b])


def brighten(cmap, beta):
    """MATLAB brighten(map, beta)."""
    if beta == 0:
        return cmap
    gamma = 1 - min(1 - np.finfo(float).eps, beta) if beta > 0 else 1 / (1 + max(-1 + np.finfo(float).eps, beta))
    return cmap ** gamma


def make_map(spect_floor, spect_ceil, spect_range, cmap_name=None, gamma_type=None):
    """Port of make_map.m. Returns a (100, 3) colormap for index arrays."""
    if cmap_name is not None:
        gamma = 'brightness'
        if gamma_type is not None and cmap_name.lower().startswith('gray'):
            gamma = gamma_type
    else:
        gamma = 'classic'
    spect_floor = int(np.round(abs(spect_floor)))
    spect_ceil = int(np.round(abs(spect_ceil)))
    if spect_ceil < 1 or spect_ceil > 100:
        spect_ceil = 1
    if spect_floor < spect_ceil:
        spect_floor = spect_ceil
    saturated = np.zeros((spect_ceil - 1, 3))
    blanked = np.ones((max(0, 99 - spect_floor), 3))
    map_size = 100 - saturated.shape[0] - blanked.shape[0]
    if gamma.lower().startswith('classic'):
        g = np.flipud(1 - (np.arange(1, map_size + 1) / map_size) ** spect_range)
        cmap = np.column_stack([g, g, g])
    else:
        beta = (spect_range - 2) / 2
        if cmap_name.lower() == 'hot':
            cmap = hot(map_size)
        else:
            import matplotlib
            cmap = matplotlib.colormaps[cmap_name.lower()](np.linspace(0, 1, map_size))[:, :3]
        cmap = brighten(cmap, beta)
    return np.vstack([saturated, cmap, blanked])


def spectrogram_idx(rawsong, fs, overlap_frac=0.95, f_low=300, f_high=10000):
    """Spectrogram as in PlotSpectrogramInAxis.m (and LowRes / SongVar).

    Returns (idx_spect, freq) where idx_spect is the scale_spect index
    array (rows = frequency). overlap_frac is 0.95 for PlotSpectrogramInAxis,
    0.3 for the LowRes version and 0.99 for the SongVar version.
    """
    filt = bandpass(rawsong, fs, f_low, f_high)
    nfft = 2 ** nextpow2(round(fs * 8 / 1000))
    win = hanning(nfft)
    noverlap = int(matlab_round(overlap_frac * nfft))
    if len(filt) < nfft:
        filt = np.concatenate([filt, np.zeros(nfft - len(filt))])
    frames = np.lib.stride_tricks.sliding_window_view(filt, nfft)[::max(nfft - noverlap, 1)]
    spect = np.empty((nfft // 2 + 1, len(frames)), dtype=np.float32)
    for a in range(0, len(frames), 2048):       # in pieces: much faster for long files
        spect[:, a:a + 2048] = np.abs(np.fft.rfft(frames[a:a + 2048] * win, axis=1)).T
    return scale_spect(spect), np.fft.rfftfreq(nfft, 1 / fs)


# --------------------------------------------------------------------------
# Multitaper spectrogram (CalculateMultiTaperSpectrogram.m using pmtm)
# --------------------------------------------------------------------------

def pmtm_matrix(frames, nw, nfft, fs):
    """Thomson multitaper PSD (MATLAB pmtm default 'adapt' method).

    frames: (nframes, N). Returns (Pxx (nfreq, nframes), f).
    """
    n = frames.shape[1]
    k = int(2 * nw - 1)
    tapers, eigs = signal.windows.dpss(n, nw, Kmax=k, return_ratios=True)
    tapers = np.atleast_2d(tapers)
    eigs = np.atleast_1d(eigs)
    x = np.asarray(frames, dtype=float)
    sk = np.abs(np.fft.fft(x[:, None, :] * tapers[None, :, :], n=nfft, axis=2)) ** 2  # (F, K, nfft)
    if k == 1:
        S = sk[:, 0, :]
    else:
        # Adaptive weighting exactly as in MATLAB pmtm:
        #   b = S ./ (S*V' + a');  wk = b.^2 .* V';  S = sum(wk.*Sk)/sum(wk)
        sig2 = np.sum(x ** 2, axis=1) / n                    # (F,)
        S = (sk[:, 0, :] + sk[:, 1, :]) / 2                  # (F, nfft)
        S1 = np.zeros_like(S)
        tol = 0.0005 * sig2 / nfft                           # (F,)
        a = sig2[:, None] * (1 - eigs)[None, :]              # (F, K)
        lam = eigs[None, :, None]                            # (1, K, 1)
        active = np.ones(len(x), dtype=bool)
        for _ in range(200):
            active = np.sum(np.abs(S - S1), axis=1) / nfft > tol
            if not active.any():
                break
            Sa = S[active][:, None, :]
            b = Sa / (Sa * lam + a[active][:, :, None])
            wk = b ** 2 * lam
            new = np.sum(wk * sk[active], axis=1) / np.sum(wk, axis=1)
            S1[active] = S[active]
            S[active] = new
    # one-sided
    if nfft % 2 == 0:
        sel = np.arange(nfft // 2 + 1)
        pxx = S[:, sel].copy()
        pxx[:, 1:-1] *= 2
    else:
        sel = np.arange((nfft + 1) // 2)
        pxx = S[:, sel].copy()
        pxx[:, 1:] *= 2
    pxx = pxx / fs
    f = sel * fs / nfft
    return pxx.T, f


def multitaper_spectrogram(song, fs, window_size=8, step_size=4, bandwidth=1.5):
    """Port of CalculateMultiTaperSpectrogram.m.

    Returns (PowSpect dB, Freq, PowSpect1 linear, Time).
    """
    song = np.asarray(song, dtype=float)
    w = int(matlab_round(window_size * fs / 1000))
    s = int(matlab_round(step_size * fs / 1000))
    starts = np.arange(0, len(song) - w, s)  # MATLAB 1:Step:(len-W)
    if len(starts) == 0:
        return np.zeros((w // 2 + 1, 0)), np.arange(w // 2 + 1) * fs / w, np.zeros((w // 2 + 1, 0)), np.zeros(0)
    frames = song[starts[:, None] + np.arange(w)[None, :]]
    pxx, f = pmtm_matrix(frames, bandwidth, w, fs)
    with np.errstate(divide='ignore'):
        pdb = 10 * np.log10(np.abs(pxx))
    t = np.linspace(1 / fs, len(song) / fs, pxx.shape[1])
    return pdb, f, pxx, t


def template_spectrogram(song, fs, fft_win_size=8, fft_step=4):
    """log10 multitaper spectrogram limited to 860-8600 Hz (template matching)."""
    _p, f, s1, t = multitaper_spectrogram(song, fs, fft_win_size, fft_step, 1.5)
    sel = (f >= 860) & (f <= 8600)
    with np.errstate(divide='ignore'):
        S = np.log10(np.abs(s1[sel, :]))
    return S, t


# --------------------------------------------------------------------------
# Template matching (ASSLTemplateMatch.m + CalTemplateMatch.c +
# CalculateMeanSTDforSpectralMatch.c)
# --------------------------------------------------------------------------

def cal_template_match(template, data):
    """Sliding z-scored match: 1/sum((z(window) - template)^2).

    Equivalent to CalTemplateMatch(WMotif, TempS, WinMean, WinSTD).
    """
    rows, tcols = template.shape
    dcols = data.shape[1]
    nwin = dcols - tcols + 1
    if nwin <= 0:
        return np.zeros(0)
    n = rows * tcols
    colsum = data.sum(axis=0)
    colsq = (data ** 2).sum(axis=0)
    cs = np.concatenate([[0], np.cumsum(colsum)])
    cq = np.concatenate([[0], np.cumsum(colsq)])
    sum_d = cs[tcols:] - cs[:nwin]
    sum_d2 = cq[tcols:] - cq[:nwin]
    mean = sum_d / n
    var = (sum_d2 - n * mean ** 2) / (n - 1)
    std = np.sqrt(np.maximum(var, 0))
    cross = signal.correlate(data, template, mode='valid').ravel()[:nwin]
    sum_t = template.sum()
    sum_t2 = (template ** 2).sum()
    with np.errstate(divide='ignore', invalid='ignore'):
        zz = (sum_d2 - 2 * mean * sum_d + n * mean ** 2) / std ** 2
        zt = (cross - mean * sum_t) / std
        sse = zz - 2 * zt + sum_t2
        return 1.0 / sse


def template_match(S, motif_templates, stretch_values=None):
    """Port of ASSLTemplateMatch.m. motif_templates: list of warp dicts or arrays."""
    matches = []
    for w in motif_templates:
        wm = w['MotifTemplate'] if isinstance(w, dict) else w
        if wm.shape[1] > S.shape[1]:
            continue
        matches.append(cal_template_match(wm, S) * wm.size)
    if not matches:
        return np.zeros(0)
    L = len(matches[-1])
    return np.max(np.vstack([m[:L] for m in matches]), axis=0)


def stretch_compress_template(S, T, time_stretch, normalization=1):
    """Port of StretchCompressTemplates.m (spline time warping)."""
    from scipy.interpolate import CubicSpline
    xx = np.linspace(T[0], T[-1], int(matlab_round(time_stretch * len(T))))
    if len(T) < 2:
        warped = np.repeat(S, len(xx), axis=1) if len(xx) else S
    else:
        warped = CubicSpline(T, S, axis=1, bc_type='not-a-knot')(xx)
    if normalization == 1:
        warped = (warped - warped.mean()) / warped.std(ddof=1)
    elif normalization == 2:
        med = np.median(warped)
        mad = np.mean(np.abs(warped - warped.mean()))
        warped = (warped - med) / mad
    return warped
