"""Adjust syllable boundaries window.

Port of ASSLAdjustSyllableBoundaries.m/.fig, ASSLGetIndividualSyllData.m and
ASSLPlotSyllAmplitudeWaveforms.m.

The MATLAB code converts samples to ms with a hard-coded factor of 32 and
searches +/-160 samples, i.e. it assumes Fs = 32 kHz. Here the factor is
Fs/1000 samples per ms and the search window is 5 ms, which gives identical
results at 32 kHz and correct ones at other sampling rates.
"""

import numpy as np

from .. import dsp
from . import common as C

PRE_TIME = 25.0
POST_TIME = 25.0
SEARCH_MS = 5.0


def get_individual_syll_data(A, unique_labels, all_idx, all_labels):
    """Port of ASSLGetIndividualSyllData.m."""
    out = []
    cache = {}
    for lab in unique_labels:
        sd = {'Label': lab, 'FileSyllIndices': [], 'Amplitude': [], 'Time': [], 'OffsetTime': [],
              'OffsetAlignedTime': [], 'spms': [], 'Adjust': None}
        for k in [m for m, c in enumerate(all_labels) if c == lab]:
            fi, si = all_idx[k]
            if fi not in cache:
                cache.clear()
                raw, fs = A.get_raw(fi)
                time = np.arange(1, len(raw) + 1) / fs * 1000
                la = dsp.log_amplitude_aronov_fee(raw, fs, A.FFTWinSizeSegmenting, A.FFTWinOverlapSegmenting)
                cache[fi] = (fs, time, la)
            fs, time, la = cache[fi]
            on = A.SyllOnsets[fi][si]
            off = A.SyllOffsets[fi][si]
            s = np.nonzero(time >= on - PRE_TIME)[0][0]
            e = np.nonzero(time <= off + POST_TIME)[0][-1]
            t = time[s:e + 1] - on
            sd['FileSyllIndices'].append((fi, si))
            sd['Amplitude'].append(la[s:e + 1])
            sd['Time'].append(t)
            sd['OffsetTime'].append(t[-1] - POST_TIME)
            sd['OffsetAlignedTime'].append(time[s:e + 1] - off)
            sd['spms'].append(fs / 1000.0)
        sd['Adjust'] = np.zeros((len(sd['Amplitude']), 2))
        out.append(sd)
    print('Finished getting individual syllable data')
    return out


def plot_syll_amplitude_waveforms(canvas, sd, condition):
    """Port of ASSLPlotSyllAmplitudeWaveforms.m."""
    canvas.clear()
    ax = canvas.ax
    for i, a in enumerate(sd['Amplitude']):
        if condition == 'NormalOnset':
            t = sd['Time'][i]
        elif condition == 'AdjustedOnset':
            t = sd['Time'][i] - sd['Adjust'][i, 0]
        elif condition == 'NormalOffset':
            t = sd['OffsetAlignedTime'][i]
        else:
            t = sd['OffsetAlignedTime'][i] - sd['Adjust'][i, 1]
        ax.plot(t, a, 'b', lw=0.6)
    ax.autoscale(tight=True)
    y0, y1 = ax.get_ylim()
    ax.plot([0, 0], [y0, y1], 'k--')
    canvas.draw_idle()


def _first(mask):
    k = np.nonzero(mask)[0]
    return int(k[0]) if len(k) else None


def _last(mask):
    k = np.nonzero(mask)[0]
    return int(k[-1]) if len(k) else None


class AdjustSyllableBoundariesWindow(C.Window):
    def __init__(self, main, parent=None):
        super().__init__('ASSLAdjustSyllableBoundaries', size_chars=(207.17, 60.0), parent=parent)
        self.ASB = main.ASSL.copy()
        A = self.ASB
        p1 = self.place(C.Panel('Syllable list'), [0.0394, 0.6141, 0.0998, 0.3218])
        self.SyllableListBox = p1.place(C.listbox(cb=self.SyllableListBox_Callback), [0.1083, 0.0649, 0.7917, 0.9039])
        p3 = self.place(C.Panel('All Syllable Waveforms'), [0.4875, 0.0038, 0.5052, 0.9308])
        m = (45, 30, 4, 4)
        self.ASSLAllSyllWaveformAxes = C.place_axes(p3, [0.0897, 0.5717, 0.4135, 0.3948], margins=m)
        self.ASSLAdjustedSyllWaveformAxes = C.place_axes(p3, [0.0897, 0.0736, 0.4183, 0.4302], margins=m)
        self.ASSLAllSyllOffsetWaveformAxes = C.place_axes(p3, [0.5673, 0.5717, 0.4135, 0.3948], margins=m)
        self.ASSLAdjustedSyllOffsetWaveformAxes = C.place_axes(p3, [0.5673, 0.0736, 0.4183, 0.4302], margins=m)
        p4 = self.place(C.Panel('Methods for adjusting boundaries'), [0.1601, 0.55, 0.317, 0.3859])
        B = C.button
        p4.place(B('Return adjusted boundaries', self.ReturnAdjBoundariesButton_Callback), [0.0487, 0.064, 0.8821, 0.096])
        p4.place(B('Full width at half-maximum as threshold', self.FWHMAdjustButton_Callback), [0.0487, 0.2488, 0.8821, 0.096])
        p4.place(B('Adjust using second derivative peaks', self.SecondDerivAdjustButton_Callback), [0.0487, 0.3981, 0.8821, 0.096])
        p4.place(B('Adjust using first derivative peaks', self.FirstDerivAdjustButton_Callback), [0.0487, 0.5473, 0.8821, 0.096])
        p4.place(B('Adjust using fixed threshold', self.ThresholdAdjustButton_Callback), [0.0487, 0.6966, 0.8821, 0.096])
        p4.place(B('Adjust using correlation with a template', self.AdjustWithCorrelationsButton_Callback), [0.0462, 0.8459, 0.8821, 0.096])

        self.SyllData = []
        if A.SyllLabels:
            all_idx, all_labels = [], ''
            for i, labs in enumerate(A.SyllLabels):
                all_idx += [(i, j) for j in range(len(labs))]
                all_labels += labs
            self.UniqueSyllLabels = sorted(set(all_labels))
            self.SyllCounter = 0
            self.SyllableListBox.blockSignals(True)
            self.SyllableListBox.addItems(self.UniqueSyllLabels)
            self.SyllableListBox.setCurrentRow(0)
            self.SyllableListBox.blockSignals(False)
            self.SyllData = get_individual_syll_data(A, self.UniqueSyllLabels, all_idx, all_labels)
            A.AdjSyllOnsets = [np.asarray(o, dtype=float).copy() for o in A.SyllOnsets]
            A.AdjSyllOffsets = [np.asarray(o, dtype=float).copy() for o in A.SyllOffsets]
            self._adjusted = False
            self.plot_current()

    # ------------------------------------------------------------------
    def plot_current(self):
        if not self.SyllData:
            return
        sd = self.SyllData[self.SyllCounter]
        plot_syll_amplitude_waveforms(self.ASSLAllSyllWaveformAxes, sd, 'NormalOnset')
        plot_syll_amplitude_waveforms(self.ASSLAllSyllOffsetWaveformAxes, sd, 'NormalOffset')
        if self._adjusted:
            plot_syll_amplitude_waveforms(self.ASSLAdjustedSyllWaveformAxes, sd, 'AdjustedOnset')
            plot_syll_amplitude_waveforms(self.ASSLAdjustedSyllOffsetWaveformAxes, sd, 'AdjustedOffset')

    def SyllableListBox_Callback(self):
        self.SyllCounter = max(self.SyllableListBox.currentRow(), 0)
        self.plot_current()

    def _store(self, sd, i):
        A = self.ASB
        fi, si = sd['FileSyllIndices'][i]
        A.AdjSyllOnsets[fi][si] = A.SyllOnsets[fi][si] + sd['Adjust'][i, 0]
        A.AdjSyllOffsets[fi][si] = A.SyllOffsets[fi][si] + sd['Adjust'][i, 1]

    @staticmethod
    def _se(sd, i):
        """0-based syllable start / end sample, samples-per-ms and search window."""
        t = sd['Time'][i]
        s = _first(t >= 0)
        e = _first(t >= sd['OffsetTime'][i])
        spms = sd['spms'][i]
        return s, e, spms, int(round(SEARCH_MS * spms))

    def _finish(self, msg=None):
        self._adjusted = True
        self.plot_current()
        if msg:
            print(msg)

    # ------------------------------------------------------------------
    def AdjustWithCorrelationsButton_Callback(self):
        for sd in self.SyllData:
            s1, e1, _spms, W = self._se(sd, 0)
            a1 = sd['Amplitude'][0]
            for i in range(1, len(sd['Time'])):
                s, e, spms, W = self._se(sd, i)
                ai = sd['Amplitude'][i]
                x, y = a1[:s1 + 1 + W], ai[:s + 1 + W]
                c = np.correlate(np.nan_to_num(x), np.nan_to_num(y), 'full')
                sd['Adjust'][i, 0] = (np.argmax(c) - (len(y) - 1)) / spms
                x, y = a1[max(e1 - W, 0):], ai[max(e - W, 0):]
                c = np.correlate(np.nan_to_num(x), np.nan_to_num(y), 'full')
                sd['Adjust'][i, 1] = (np.argmax(c) - (len(y) - 1)) / spms
                self._store(sd, i)
        self._finish()

    def ThresholdAdjustButton_Callback(self):
        thr = C.inputdlg_float('Set new threshold', 'Threshold box', parent=self)
        if thr is None:
            return
        for sd in self.SyllData:
            for i in range(len(sd['Time'])):
                s, e, spms, W = self._se(sd, i)
                a = sd['Amplitude'][i]
                k = _last(a[:s + 1 + W] <= thr)
                sd['Adjust'][i, 0] = 0 if k is None else (k - s) / spms
                lo = max(e - W, 0)
                k = _first(a[lo:] <= thr)
                sd['Adjust'][i, 1] = 0 if k is None else (k + lo - e) / spms
                self._store(sd, i)
        self._finish()

    def _deriv_adjust(self, order, smooth_ms, msg):
        for sd in self.SyllData:
            for i in range(len(sd['Time'])):
                s, e, spms, W = self._se(sd, i)
                n = int(round(smooth_ms * spms))
                d = np.diff(sd['Amplitude'][i], order)
                d = dsp.conv_same(d, np.ones(n) / n)
                seg = d[:s + 1 + W]
                sd['Adjust'][i, 0] = (int(np.nanargmax(seg)) - s) / spms if len(seg) else 0
                lo = max(e - W, 0)
                seg = -d[lo:]
                sd['Adjust'][i, 1] = (int(np.nanargmax(seg)) + lo - e) / spms if len(seg) else 0
                self._store(sd, i)
        self._finish(msg)

    def FirstDerivAdjustButton_Callback(self):
        self._deriv_adjust(1, 2, 'Finished adjusting boundaries with first derivative peaks')

    def SecondDerivAdjustButton_Callback(self):
        self._deriv_adjust(2, 5, 'Finished adjusting boundaries with second derivative peaks')

    def FWHMAdjustButton_Callback(self):
        for sd in self.SyllData:
            for i in range(len(sd['Time'])):
                a = sd['Amplitude'][i]
                t = sd['Time'][i]
                fin = a[np.isfinite(a)]
                thr = (fin.max() + fin.min()) / 2
                crossings = dsp.threshold_crossings(a, thr)
                s, e, _spms, _W = self._se(sd, i)
                if len(crossings) == 0:
                    sd['Adjust'][i] = 0
                else:
                    if a[s] < thr:
                        k = _first(a[s:] >= thr)
                        k = None if k is None else k + s
                    else:
                        k = _last(a[:s + 1] <= thr)
                    sd['Adjust'][i, 0] = 0 if k is None else t[k]
                    if a[e] > thr:
                        k = _first(a[e:] <= thr)
                        k = None if k is None else k + e
                    else:
                        k = _last(a[:e + 1] >= thr)
                    sd['Adjust'][i, 1] = 0 if k is None else t[k] - sd['OffsetTime'][i]
                self._store(sd, i)
        self._finish('Finished adjusting using full-width-at-half-maximum as threshold')

    def ReturnAdjBoundariesButton_Callback(self):
        from .main_window import MainWindow
        main = MainWindow.instance
        if main is not None:
            main.ASSL.AdjSyllOnsets = [o.copy() for o in self.ASB.AdjSyllOnsets]
            main.ASSL.AdjSyllOffsets = [o.copy() for o in self.ASB.AdjSyllOffsets]
            C.msgbox('Returned adjusted syllable boundaries to Auto Song Segment Label', parent=self)
