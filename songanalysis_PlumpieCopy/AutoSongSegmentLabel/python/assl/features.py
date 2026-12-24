"""Acoustic features of syllables.

Ports of SoundAnalysisMatlab/deriv.m (Sound Analysis Pro features),
ASSLCalculateSAPFeatsWithOnsets.m, ASSLCalculateSAPFeatsWithOnsets_SplitSylls.m
and ASSLCalculateFFWithOnsets.m.
"""

import os

import numpy as np
from scipy import signal

from . import dsp
from .yin import yin

# Parameters from SoundAnalysisMatlab/parameters.mat
SAP_PARAM = dict(fs=44100, pad=1024, window=409, winstep=44, spectrum_range=256,
                 min_freq_winer_ampl=20, max_freq_winer_ampl=200, up_pitch=3,
                 low_pitch=55, pitch_HoP=1800, gdn_HoP=100, up_wiener=-2)

_TAPERS = None

FEATURES_TO_CALCULATE = ['Duration', 'LogAmplitude', 'Entropy', 'MeanFrequency',
                         'AmplitudeModulation', 'PitchGoodness', 'FrequencyModulation',
                         'FundamentalFrequency', 'EntropyVariance']
RAW_FEATURES_TO_CALCULATE = ['LogAmplitude', 'Entropy', 'MeanFrequency', 'AmplitudeModulation',
                             'PitchGoodness', 'FrequencyModulation', 'FundamentalFrequency']
EXTRA_FEATURES = ['RMSAmplitude', 'FirstHalfFM', 'SecondHalfFM', 'FirstHalfPG',
                  'SecondHalfPG', 'SDMeanFreq', 'RisingSlope', 'FallingSlope']
ALL_FEATURES = FEATURES_TO_CALCULATE + EXTRA_FEATURES


def _tapers():
    global _TAPERS
    if _TAPERS is None:
        _TAPERS = np.loadtxt(os.path.join(os.path.dirname(__file__), 'data', 'sap_tapers.txt'))
    return _TAPERS


def filter_sound_sam(x):
    """Port of filter_sound_sam.m (2nd order high-pass IIR)."""
    b = np.array([1.0, -2.0, 1.0]) / 1.020353514
    a = np.array([1.0, -1.9597070338, 0.9605029194])
    return signal.lfilter(b, a, np.asarray(x, dtype=float))


def sap_deriv(ts, fs):
    """Port of deriv.m. Returns dict of per-frame SAP features."""
    p = SAP_PARAM
    ts = filter_sound_sam(ts)
    E = _tapers()
    W, step = p['window'], p['winstep']
    starts = np.arange(0, len(ts) - W + 1, step)
    empty = np.zeros(0)
    if len(starts) == 0:
        return dict(AM=empty, FM=empty, Entropy=empty, amplitude=empty,
                    gravity_center=empty, PitchGoodness=empty, Pitch=empty)
    tsm = ts[starts[:, None] + np.arange(W)[None, :]]
    J1 = np.fft.fft(tsm * E[:, 0][None, :], p['pad'], axis=1)[:, :p['spectrum_range']] * 27539
    J2 = np.fft.fft(tsm * E[:, 1][None, :], p['pad'], axis=1)[:, :p['spectrum_range']] * 27539
    pow_spec = J1.real ** 2 + J2.real ** 2 + J1.imag ** 2 + J2.imag ** 2
    time_deriv = -1 * (J1.real * J2.real + J1.imag * J2.imag)
    freq_deriv = J1.imag * J2.real - J1.real * J2.imag
    td_max = np.max(time_deriv ** 2, axis=1)
    fd_max = np.max(freq_deriv ** 2, axis=1)
    fidx = np.arange(p['min_freq_winer_ampl'], p['max_freq_winer_ampl'] + 1)  # MATLAB 1-based values
    cols = fidx - 1
    amplitude = pow_spec[:, cols].sum(axis=1)
    log_power = time_deriv[:, cols] ** 2 + freq_deriv[:, cols] ** 2
    eps = np.finfo(float).eps
    sum_log = np.sum(np.log(pow_spec[:, cols] + eps), axis=1)
    log_sum = pow_spec[:, cols].sum(axis=1)
    gravity = np.sum(fidx[None, :] * log_power, axis=1)
    gc_base = log_power.sum(axis=1)
    AM = time_deriv[:, cols].sum(axis=1)
    gravity = gravity / np.maximum(gc_base, 1) * fs / p['pad']
    AM = AM / (amplitude + eps)
    amplitude_db = np.log10(amplitude + 1) * 10 - 70
    log_sum = np.where(log_sum == 0, len(fidx), log_sum)
    log_sum = np.log(log_sum / len(fidx))
    entropy = sum_log / len(fidx) - log_sum
    entropy[log_sum == 0] = 0
    FM = np.arctan(td_max / (fd_max + eps))
    cFM, sFM = np.cos(FM), np.sin(FM)
    sd = time_deriv[:, 2:255] * sFM[:, None] + freq_deriv[:, 2:255] * cFM[:, None]
    cep = np.fft.fft(sd / (pow_spec[:, 2:255] + eps), 512, axis=1) * 0.5
    x = np.abs(cep[:, p['up_pitch'] - 1:p['low_pitch']]) ** 2
    pg = x.max(axis=1)
    pitch = np.argmax(x, axis=1) + 1
    pitch[pg < 1] = 1
    pg = np.maximum(pg, 1)
    return dict(AM=AM, FM=FM * 180 / np.pi, Entropy=entropy, amplitude=amplitude_db,
                gravity_center=gravity, PitchGoodness=pg, Pitch=pitch + 3)


def _fundamental_frequency(song, fs, minf0=350, maxf0=None):
    try:
        r = yin(song, fs, minf0=minf0, maxf0=maxf0)
        ff = 2.0 ** r['f0'] * 440
        ff_t = np.linspace(1 / fs, len(song) / fs, len(ff))
        return ff, ff_t
    except Exception:
        return None, None


def sap_feats_with_onsets(song, time, fs, onsets, offsets):
    """Port of ASSLCalculateSAPFeatsWithOnsets.m.

    onsets/offsets in seconds on the same time base as ``time``.
    Returns (feats dict of arrays, raw feats dict of lists, feats_fs dict).
    """
    onsets = np.atleast_1d(np.asarray(onsets, dtype=float))
    offsets = np.atleast_1d(np.asarray(offsets, dtype=float))
    names = ['Duration', 'LogAmplitude', 'Entropy', 'MeanFrequency', 'AmplitudeModulation',
             'PitchGoodness', 'FrequencyModulation', 'EntropyVariance', 'FundamentalFrequency',
             'STDLogAmplitude', 'STDEntropy', 'STDMeanFrequency', 'STDAmplitudeModulation',
             'STDPitchGoodness', 'STDFrequencyModulation']
    feats = {k: np.full(len(onsets), np.nan) for k in names}
    raw = {k: [None] * len(onsets) for k in RAW_FEATURES_TO_CALCULATE}
    feats_fs = {'SAPFeats_Fs': None, 'FF_Fs': None}
    if len(onsets) == 0:
        return feats, raw, feats_fs
    d = sap_deriv(song, fs)
    n = len(d['amplitude'])
    T = time[0] + np.arange(n) * SAP_PARAM['winstep'] / fs
    feats_fs['SAPFeats_Fs'] = fs / SAP_PARAM['winstep']
    ff, ff_t = _fundamental_frequency(song, fs, 350)
    if ff is not None:
        # NOTE: the MATLAB code built FF_T relative to the start of the
        # excerpt while onsets are absolute, and tested `if ~isnan(FF)` on a
        # vector that always has NaN padding, so FundamentalFrequency was
        # always NaN. Here FF is aligned to the same time base as the
        # onsets and NaN frames are ignored.
        ff_t = ff_t + time[0] - 1 / fs
        feats_fs['FF_Fs'] = 1 / (ff_t[1] - ff_t[0]) if len(ff_t) > 1 else None
    mapping = {'LogAmplitude': 'amplitude', 'Entropy': 'Entropy', 'MeanFrequency': 'gravity_center',
               'AmplitudeModulation': 'AM', 'PitchGoodness': 'PitchGoodness',
               'FrequencyModulation': 'FM'}
    for i in range(len(onsets)):
        s = np.nonzero(T <= onsets[i])[0]
        s = s[-1] if len(s) else 0
        e = np.nonzero(T >= offsets[i])[0]
        e = e[0] if len(e) else len(T) - 1
        sl = slice(s, e + 1)
        feats['Duration'][i] = offsets[i] - onsets[i]
        for k, src in mapping.items():
            v = d[src][sl]
            feats[k][i] = np.mean(v) if len(v) else np.nan
            feats['STD' + k][i] = np.std(v, ddof=1) if len(v) > 1 else 0.0
            raw[k][i] = v.copy()
        v = d['Entropy'][sl]
        feats['EntropyVariance'][i] = np.var(v, ddof=1) if len(v) > 1 else 0.0
        if ff is not None:
            s = np.nonzero(ff_t <= onsets[i])[0]
            s = s[-1] if len(s) else 0
            e = np.nonzero(ff_t >= offsets[i])[0]
            e = e[0] if len(e) else len(ff_t) - 1
            v = ff[s:e + 1]
            feats['FundamentalFrequency'][i] = np.nanmean(v) if np.any(np.isfinite(v)) else np.nan
            raw['FundamentalFrequency'][i] = v.copy()
        else:
            raw['FundamentalFrequency'][i] = np.array([np.nan])
    return feats, raw, feats_fs


def sap_feats_split_sylls(song, time, fs, onsets, offsets):
    """Port of ASSLCalculateSAPFeatsWithOnsets_SplitSylls.m.

    Features computed one syllable at a time on the syllable +/- 100 ms.
    onsets/offsets in seconds. Returns (feats, raw_feats, feats_fs).
    """
    onsets = np.atleast_1d(np.asarray(onsets, dtype=float)).copy()
    offsets = np.atleast_1d(np.asarray(offsets, dtype=float))
    song = np.asarray(song, dtype=float)
    time = np.asarray(time, dtype=float)
    feats = {k: np.full(len(onsets), np.nan) for k in ALL_FEATURES}
    raw = {k: [None] * len(onsets) for k in RAW_FEATURES_TO_CALCULATE}
    feats_fs = {'SAPFeats_Fs': None, 'FF_Fs': None}
    if len(onsets) == 0:
        return feats, raw, feats_fs
    logamp = dsp.log_amplitude_aronov_fee(song, fs, 5, 0.9)
    padding = 0.1
    for i in range(len(onsets)):
        if onsets[i] == 0:
            onsets[i] = 1
        if onsets[i] < padding:
            s = 0
        else:
            s = np.nonzero(time <= onsets[i] - padding)[0][-1]
        if offsets[i] > len(song) / fs - padding:
            e = len(song) - 1
        else:
            e = np.nonzero(time <= offsets[i] + padding)[0][-1]
        tf, tr, tfs = sap_feats_with_onsets(song[s:e + 1], time[s:e + 1], fs,
                                            onsets[i:i + 1], offsets[i:i + 1])
        feats_fs = tfs
        for k in FEATURES_TO_CALCULATE:
            feats[k][i] = tf[k][0]
        feats['RMSAmplitude'][i] = np.sqrt(np.mean(song[s:e + 1] ** 2))
        fm = tr['FrequencyModulation'][0]
        pgd = tr['PitchGoodness'][0]
        L = len(fm)
        h = int(dsp.matlab_round(L / 2))
        feats['FirstHalfFM'][i] = np.mean(fm[:h]) if h > 0 else np.nan
        feats['SecondHalfFM'][i] = np.mean(fm[h:]) if L > h else np.nan
        feats['FirstHalfPG'][i] = np.mean(pgd[:h]) if h > 0 else np.nan
        feats['SecondHalfPG'][i] = np.mean(pgd[h:]) if L > h else np.nan
        mf = tr['MeanFrequency'][0]
        feats['SDMeanFreq'][i] = np.std(mf, ddof=1) if len(mf) > 1 else 0.0
        a0 = int(dsp.matlab_round(onsets[i] * fs)) - 1
        a1 = int(dsp.matlab_round(offsets[i] * fs))
        sla = logamp[max(a0, 0):a1]
        th = 0.01
        k = int(dsp.matlab_round(fs * th))
        feats['RisingSlope'][i] = (sla[k - 1] - sla[0]) / th if 0 < k <= len(sla) else np.nan
        feats['FallingSlope'][i] = (sla[-1] - sla[-1 - k]) / th if 0 <= k < len(sla) else np.nan
        for kk in RAW_FEATURES_TO_CALCULATE:
            raw[kk][i] = tr[kk][0]
    return feats, raw, feats_fs


def ff_with_onsets(song, time, fs, onsets, offsets, start_pct, end_pct, max_ff, min_ff):
    """Port of ASSLCalculateFFWithOnsets.m.

    onsets/offsets in seconds. Returns array (nsyll, 2): [median FF, mean FF].
    """
    onsets = np.atleast_1d(np.asarray(onsets, dtype=float))
    offsets = np.atleast_1d(np.asarray(offsets, dtype=float))
    out = np.full((len(onsets), 2), np.nan)
    if len(onsets) == 0:
        return np.zeros((0, 2))
    try:
        r = yin(song, fs, minf0=min_ff, maxf0=max_ff)
        ff = 2.0 ** r['f0'] * 440
        ff_t = np.linspace(time[0], time[-1], len(ff))
    except Exception:
        return out
    if np.all(np.isnan(ff)):
        return out
    for i in range(len(onsets)):
        L = offsets[i] - onsets[i]
        st = onsets[i] + start_pct * L / 100
        en = onsets[i] + end_pct * L / 100
        s = np.nonzero(ff_t <= st)[0]
        s = s[-1] if len(s) else 0
        e = np.nonzero(ff_t >= en)[0]
        e = e[0] if len(e) else len(ff_t) - 1
        v = ff[s:e + 1]
        if np.any(np.isfinite(v)):
            out[i, 0] = np.nanmedian(v)
            out[i, 1] = np.nanmean(v)
    return out
