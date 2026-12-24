"""Feature scatter plot windows.

Port of ASSLPlotFeatures.m/.fig + ASSLPFPlotData.m, and the shared base used
by ASSLTemplateMatchPlotResults (tm_plot_results.py).
"""

import os

import numpy as np
import scipy.io as sio

from .. import dsp
from . import common as C
from .main_window import plot_data


def make_template_spectral_match(raw, fs, time_range, fft_win_size, fft_win_overlap):
    """Port of ASSLMakeTemplatesSpectralMatchAnalysis.m (the numeric part)."""
    from scipy import signal
    time = np.arange(1, len(raw) + 1) / fs
    motif = raw[(time >= time_range[0]) & (time <= time_range[1])]
    win = int(dsp.matlab_round(fft_win_size / 1000 * fs))
    ovl = int(dsp.matlab_round(fft_win_overlap / 1000 * win))
    f, t, S1 = signal.stft(motif, fs, window=signal.windows.hamming(win, sym=True), nperseg=win,
                           noverlap=ovl, nfft=win, boundary=None, padded=False, detrend=False,
                           return_onesided=True, scaling='spectrum')
    # (a constant scale factor relative to MATLAB's spectrogram cancels in the z-scoring)
    sel = (f >= 860) & (f <= 8600)
    with np.errstate(divide='ignore'):
        S = np.log10(np.abs(S1[sel, :]))
    return (S - S.mean()) / S.std(ddof=1)


def nearest_mahalanobis(points, q):
    """knnsearch(points, q, 'Distance', 'mahalanobis') -> 0-based index."""
    ok = np.all(np.isfinite(points), axis=1)
    P = points[ok]
    cov = np.cov(P, rowvar=False)
    inv = np.linalg.pinv(np.atleast_2d(cov))
    d = P - q
    dist = np.einsum('ij,jk,ik->i', d, inv, d)
    return int(np.nonzero(ok)[0][np.argmin(dist)])


class FeatureScatterBase(C.Window):
    """Common behaviour of the PlotFeatures / TemplateMatchPlotResults windows."""

    def _init_data(self, FeatVals, FeatNames, DataStruct):
        self.FeatVals = np.atleast_2d(np.asarray(FeatVals, dtype=float))
        self.FeatNames = list(FeatNames)
        self.DataStruct = DataStruct
        self.SyllIndex = 0
        self.XVal = 0
        self.YVal = 0
        self.TemplateFileName = ''
        self.SyllableLabel = ''

    def _fill_lists(self):
        for lb in (self.XListBox, self.YListBox):
            lb.blockSignals(True)
            lb.clear()
            lb.addItems(self.FeatNames)
            lb.setCurrentRow(0)
            lb.blockSignals(False)

    # -- the scatter plot -------------------------------------------------
    def highlight_indices(self):
        return None

    def plot_scatter(self):
        cv = self.FeatureAxis
        cv.clear()
        ax = cv.ax
        X, Y = self.FeatVals[:, self.XVal], self.FeatVals[:, self.YVal]
        ax.plot(X, Y, 'k+', ms=3)
        ax.plot(X[self.SyllIndex], Y[self.SyllIndex], 'ro', ms=6, mfc='none')
        ax.set_xlabel(self.FeatNames[self.XVal], fontsize=11, fontweight='bold')
        ax.set_ylabel(self.FeatNames[self.YVal], fontsize=11, fontweight='bold')
        h = self.highlight_indices()
        if h is not None and len(h):
            ax.plot(X[h], Y[h], 'r+', ms=3)
        ax.autoscale(tight=True)
        cv.draw_idle()

    def plot_syllable(self):
        D = self.DataStruct
        n = self.FeatVals.shape[0]
        self.SyllableNoText.setText('Syllable # : %d of %d syllables' % (self.SyllIndex + 1, n))
        if D.SyllIndices is None or len(D.SyllIndices) == 0:
            return
        fi = int(D.SyllIndices[self.SyllIndex, 0]) - 1
        si = int(D.SyllIndices[self.SyllIndex, 1]) - 1
        raw, fs = D.get_raw(fi)
        time = np.arange(1, len(raw) + 1) / fs
        la = dsp.log_amplitude(raw, fs, D.FFTWinSizeSegmenting, D.FFTWinOverlapSegmenting)
        on = D.SyllOnsets[fi][si]
        off = D.SyllOffsets[fi][si]
        tr = [on / 1000 - 0.005, off / 1000 + 0.005]
        thr = D.Threshold[fi] if D.Threshold else None
        plot_data(self.SpecAxis, self.AmpAxis, raw, fs, time, la, thr, [on], [off], None, tr)
        self.SpecAxis.hide_ticks()

    def plot_all(self):
        self.plot_scatter()
        self.plot_syllable()

    # -- callbacks ---------------------------------------------------------
    def XListBox_Callback(self):
        self.XVal = max(self.XListBox.currentRow(), 0)
        self.plot_scatter()

    def YListBox_Callback(self):
        self.YVal = max(self.YListBox.currentRow(), 0)
        self.plot_scatter()

    def _set_syll(self, k):
        n = len(self.DataStruct.SyllIndices) if self.DataStruct.SyllIndices is not None else self.FeatVals.shape[0]
        self.SyllIndex = int(min(max(k, 0), max(n - 1, 0)))
        self.plot_all()

    def PrevSyllButton_Callback(self):
        self._set_syll(self.SyllIndex - 1)

    def NextSyllButton_Callback(self):
        self._set_syll(self.SyllIndex + 1)

    def PickSyllableButton_Callback(self):
        xs, ys, bs, _c = C.ginput([self.FeatureAxis], 1)
        if not xs:
            return
        k = nearest_mahalanobis(self.FeatVals[:, [self.XVal, self.YVal]], np.array([xs[0], ys[0]]))
        self._set_syll(int(self.DataStruct.SyllIndices[k, 2]) - 1)

    def TemplateFileNameEdit_Callback(self):
        self.TemplateFileName = self.TemplateFileNameEdit.text()

    def SyllableLabelEdit_Callback(self):
        self.SyllableLabel = self.SyllableLabelEdit.text()

    def MakeTemplateButton_Callback(self):
        D = self.DataStruct
        self.TemplateFileNameEdit_Callback()
        self.SyllableLabelEdit_Callback()
        if not self.TemplateFileName:
            C.msgbox('Enter a template file name first', parent=self)
            return
        fi = int(D.SyllIndices[self.SyllIndex, 0]) - 1
        si = int(D.SyllIndices[self.SyllIndex, 1]) - 1
        tr = [D.SyllOnsets[fi][si] / 1000 - 0.005, D.SyllOffsets[fi][si] / 1000 + 0.005]
        out_dir = os.path.join(D.StartDir, 'Templates')
        os.makedirs(out_dir, exist_ok=True)
        raw, fs = D.get_raw(fi)
        S = make_template_spectral_match(raw, fs, tr, D.FFTWinSizeTempMatch, D.FFTWinOverlapTempMatch)
        fn = self.TemplateFileName
        if not fn.endswith('.mat'):
            fn += '.mat'
        sio.savemat(os.path.join(out_dir, fn), {
            'MotifTemplate': S, 'DirName': D.DirName or '', 'FileName': D.FileName[fi],
            'FileType': D.FileType, 'SongChanNo': float(D.SongChanNo), 'XDur': np.array(tr),
            'SyllableLabel': self.SyllableLabel})
        print('Saved templates to %s in directory %s' % (fn, out_dir))
        # MATLAB shows the template with contourf in a new figure
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        fig = Figure(figsize=(5, 4))
        cv = FigureCanvasQTAgg(fig)
        ax = fig.add_subplot(111)
        cs = ax.contourf(S, cmap='jet')
        fig.colorbar(cs)
        cv.setWindowTitle(fn)
        cv.show()
        self._extra = cv


class PlotFeaturesWindow(FeatureScatterBase):
    def __init__(self, FeatVals, FeatNames, DataStruct, parent=None):
        super().__init__('ASSLPlotFeatures', size_chars=(199.83, 45.14), parent=parent)
        self._init_data(FeatVals, FeatNames, DataStruct)
        B = C.button
        p1 = self.place(C.Panel('Features to plot'), [0.0192, 0.0997, 0.141, 0.8766])
        self.XListBox = p1.place(C.listbox(cb=self.XListBox_Callback), [0.1891, 0.5193, 0.6618, 0.4203])
        self.YListBox = p1.place(C.listbox(cb=self.YListBox_Callback), [0.1891, 0.0369, 0.6618, 0.4203])
        p1.place(C.text_label('Y-Axis'), [0.1891, 0.4722, 0.6618, 0.0283])
        p1.place(C.text_label('X-Axis'), [0.1891, 0.9525, 0.6618, 0.0283])
        self.FeatureAxis = C.place_axes(self, [0.2093, 0.0918, 0.4412, 0.8813], margins=(60, 45, 8, 8))
        self.SpecAxis = C.place_axes(self, [0.7081, 0.5902, 0.186, 0.2864], margins=(2, 2, 2, 2))
        self.AmpAxis = C.place_axes(self, [0.7081, 0.2737, 0.186, 0.2864], margins=(55, 38, 4, 4))
        self.place(B('<<', self.PrevSyllButton_Callback), [0.7573, 0.8892, 0.0284, 0.0364])
        self.place(B('>>', self.NextSyllButton_Callback), [0.8015, 0.8892, 0.0284, 0.0364])
        self.SyllableNoText = self.place(C.text_label('Syllable No :'), [0.6939, 0.9462, 0.2235, 0.0253])
        self.place(B('Make Template', self.MakeTemplateButton_Callback), [0.7081, 0.1266, 0.1451, 0.0585])
        self.place(C.text_label('Template file name'), [0.7081, 0.0918, 0.1843, 0.0253])
        self.TemplateFileNameEdit = self.place(C.edit('', self.TemplateFileNameEdit_Callback), [0.7089, 0.0475, 0.1843, 0.0411])
        self.SyllableLabelEdit = self.place(C.edit('', self.SyllableLabelEdit_Callback), [0.9108, 0.0475, 0.0784, 0.0411])
        self.place(C.text_label('Syllable label'), [0.9124, 0.0918, 0.0751, 0.0253])
        self.place(B('Pick syllable', self.PickSyllableButton_Callback), [0.8749, 0.1266, 0.1159, 0.0585])
        self._fill_lists()
        self.plot_all()
