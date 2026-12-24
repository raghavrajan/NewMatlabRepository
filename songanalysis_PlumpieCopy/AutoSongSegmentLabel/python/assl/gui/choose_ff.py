"""Choose syllable FF boundaries window.

Port of ASSLChooseSyllFFBoundaries.m/.fig, CalculatePlotSyllFFBoundaries.m,
ASSLPlotSyllFFBoundaries.m and ASSLReCalculateSyllFF.m.
"""

import numpy as np

from .. import yin as Y
from . import common as C

FIG_W, FIG_H = 156.17, 33.57

BOUNDARY_CHOICES = ['Specify limits by percent from beginning',
                    'Specify limits by percent from end',
                    'Specify limits by time from beginning (ms)',
                    'Specify limits by time from end (ms)']


def _ch(pos):
    return [pos[0] / FIG_W, pos[1] / FIG_H, pos[2] / FIG_W, pos[3] / FIG_H]


class ChooseSyllFFBoundariesWindow(C.Window):
    def __init__(self, DataStruct, parent=None):
        super().__init__('ASSLChooseFFBoundaries', size_chars=(FIG_W, FIG_H), parent=parent)
        self.D = DataStruct
        B = C.button
        self.axes1 = C.place_axes(self, _ch([24.8333, 3.5, 116.8333, 14.4286]), margins=(45, 30, 4, 4))
        self.place(B('Done', self.DoneButton_Callback), _ch([116.6667, 26.3571, 25.0, 3.5]))
        self.BoundaryChoiceMenu = self.place(C.popup(BOUNDARY_CHOICES, self.BoundaryChoiceMenu_Callback), _ch([25.0, 30.7143, 51.1667, 1.6429]))
        self.StartLimitEdit = self.place(C.edit('0', self.StartLimitEdit_Callback), _ch([50.0, 28.2143, 26.1667, 1.5714]))
        self.EndLimitEdit = self.place(C.edit('100', self.EndLimitEdit_Callback), _ch([50.0, 26.3571, 26.1667, 1.5714]))
        self.place(C.text_label('Start Limit'), _ch([25.0, 28.3571, 23.8333, 1.3571]))
        self.place(C.text_label('End limit'), _ch([25.0, 26.4286, 23.8333, 1.3571]))
        self.place(B('Re-calculate FF', self.ReCalculateButton_Callback), _ch([83.3333, 26.3571, 25.0, 3.5]))
        self.SyllableIdentityLabel = self.place(C.text_label('Syllable '), _ch([83.8333, 20.8571, 57.0, 3.7143]))
        self.place(C.text_label('No of plot examples'), _ch([25.0, 24.4286, 23.8333, 1.3571]))
        self.NumExamplesEdit = self.place(C.edit('3', self.NumExamplesEdit_Callback), _ch([50.0, 24.3571, 26.1667, 1.5714]))
        self.NextButton = self.place(B('Next 3', self.NextButton_Callback), _ch([113.8333, 18.6429, 11.1667, 1.7143]))
        self.PrevButton = self.place(B('Prev 3', self.PrevButton_Callback), _ch([128.5, 18.5714, 11.1667, 1.7143]))
        self.place(C.text_label('Max FF (Hz)'), _ch([25.0, 22.2857, 23.8333, 1.3571]))
        self.MaxFFEdit = self.place(C.edit('', self.MaxFFEdit_Callback), _ch([50.0, 22.2143, 26.1667, 1.5714]))
        self.place(C.text_label('Min FF (Hz)'), _ch([25.0, 20.1429, 23.8333, 1.3571]))
        self.MinFFEdit = self.place(C.edit('', self.MinFFEdit_Callback), _ch([50.0, 20.0714, 26.1667, 1.5714]))

        D = self.D
        if D.FeatValues is None or not np.size(D.FeatValues) or 'FundamentalFrequency' not in (D.Raw or {}):
            raise RuntimeError('Calculate features (including FundamentalFrequency) before choosing FF boundaries')
        feats = list(D.ToBeUsedFeatures)
        self.ff_col = feats.index('FundamentalFrequency') if 'FundamentalFrequency' in feats else -1
        self.BoundaryChoice = 0
        self.StartLimit = 0.0
        self.EndLimit = 100.0
        self.UniqueSyllLabels = sorted(set(D.SyllIndexLabels))
        self.SyllIndex = 0
        self.NumExamples = 3
        self.MaxFF = [None] * len(self.UniqueSyllLabels)
        self.MinFF = [None] * len(self.UniqueSyllLabels)
        self.CurrentStartIndex = 1
        self.FFSyllBoundaries = np.zeros((len(D.SyllIndexLabels), 2))
        self.FFBoundaryLimits = np.zeros((len(self.UniqueSyllLabels), 2))
        self.FF = np.asarray(D.FeatValues, dtype=float)[:, self.ff_col].copy()
        self.calculate_plot()
        self.FFBoundaryLimits[self.SyllIndex] = [self.StartLimit, self.EndLimit]

    # ------------------------------------------------------------------
    def _syll_segment(self, idx):
        """Raw syllable samples for global syllable ``idx`` (0-based)."""
        D = self.D
        fi = int(D.SyllIndices[idx, 0]) - 1
        si = int(D.SyllIndices[idx, 1]) - 1
        raw, fs = D.get_raw(fi)
        ons = D.AdjSyllOnsets if D.AdjSyllOnsets else D.SyllOnsets
        offs = D.AdjSyllOffsets if D.AdjSyllOffsets else D.SyllOffsets
        st = int(np.ceil(fs * ons[fi][si] / 1000))
        st = 1 if st == 0 else (len(raw) - 1 if st >= len(raw) else st)
        en = int(np.ceil(fs * offs[fi][si] / 1000))
        en = 2 if en == 0 else min(en, len(raw))
        return raw[st - 1:en], fs, fi, si

    def _indices(self):
        lab = self.UniqueSyllLabels[self.SyllIndex]
        return [i for i, c in enumerate(self.D.SyllIndexLabels) if c == lab]

    def _boundaries(self, n, fs):
        c = BOUNDARY_CHOICES[self.BoundaryChoice]
        s, e = self.StartLimit, self.EndLimit
        if c.startswith('Specify limits by percent from beginning'):
            return np.ceil(s / 100 * n), np.ceil(e / 100 * n)
        if c.startswith('Specify limits by percent from end'):
            return n - np.ceil(s / 100 * n), n - np.ceil(e / 100 * n)
        if c.startswith('Specify limits by time from beginning'):
            return np.ceil(s * fs / 1000), n - np.ceil(e * fs / 1000)
        return n - np.ceil(s * fs / 1000), n - np.ceil(e * fs / 1000)

    def _draw(self, plot_range, recalc):
        """Shared loop of CalculatePlotSyllFFBoundaries / ASSLPlotSyllFFBoundaries."""
        D = self.D
        ax = self.axes1.ax
        self.axes1.clear()
        from .. import dsp
        elapsed = 0.0
        dur = 0.0
        indices = self._indices()
        tmax = None
        for i, idx in enumerate(indices):
            if not recalc and not (plot_range[0] <= i < plot_range[1]):
                continue
            syl, fs, fi, si = self._syll_segment(idx)
            time = np.arange(1, len(syl) + 1) / fs + elapsed + 0.04
            elapsed = time[-1]
            if recalc:
                self.FFSyllBoundaries[idx] = self._boundaries(len(syl), fs)
            ff = np.asarray(D.Raw['FundamentalFrequency'][fi][si], dtype=float).ravel()
            ffx = np.linspace(time[0], time[-1], len(ff))
            b0 = time[0] + self.FFSyllBoundaries[idx, 0] / fs
            b1 = time[0] + self.FFSyllBoundaries[idx, 1] / fs
            k0 = np.nonzero(ffx <= b0)[0]
            k0 = k0[-1] if len(k0) else 0
            k1 = np.nonzero(ffx >= b1)[0]
            k1 = k1[0] if len(k1) else len(ffx) - 1
            if len(ff):
                self.FF[idx] = np.mean(ff[k0:k1 + 1])
                dur = ffx[k1] - ffx[k0]
            else:
                self.FF[idx] = np.nan
            if plot_range[0] <= i < plot_range[1]:
                img, freq = dsp.spectrogram_idx(syl, fs, 0.99)
                ax.imshow(img, extent=[time[0], time[-1], freq[0], freq[-1]], origin='lower', aspect='auto',
                          cmap=C.spect_cmap(-55, 0, 2), vmin=0.5, vmax=100.5, interpolation='nearest')
                ax.plot(ffx, ff, 'b', lw=2)
                ax.plot([b0, b0], [300, 8000], 'r--', lw=2)
                ax.plot([b1, b1], [300, 8000], 'g--', lw=2)
                if len(ff):
                    ax.plot(ffx[k0:k1 + 1], np.full(k1 - k0 + 1, self.FF[idx]), 'g--', lw=2)
                tmax = time[-1]
        if tmax is not None:
            ax.set_xlim(0, 1.1 * tmax)
        ax.set_ylim(300, 8000)
        self.axes1.draw_idle()
        return dur, len(indices)

    def _label(self, dur, n=None):
        s = 'Syllable %s: #%d of %d syllables; Time dur of FF = %g sec' % (
            self.UniqueSyllLabels[self.SyllIndex], self.SyllIndex + 1, len(self.UniqueSyllLabels), round(dur, 4))
        if n is not None:
            s += '; %d:%d of %d' % (self.CurrentStartIndex, self.CurrentStartIndex + self.NumExamples - 1, n)
        self.SyllableIdentityLabel.setText(s)

    def calculate_plot(self, max_ff=None, min_ff=None):
        if max_ff is not None or min_ff is not None:
            self.recalculate_syll_ff(max_ff, min_ff)
        dur, _n = self._draw((0, self.NumExamples), recalc=True)
        self._label(dur)
        print('Finished calculating boundaries')

    def plot_boundaries(self):
        s = self.CurrentStartIndex - 1
        dur, n = self._draw((s, s + self.NumExamples), recalc=False)
        self._label(dur, n)
        print('Finished plotting boundaries')

    def recalculate_syll_ff(self, max_ff, min_ff):
        """Port of ASSLReCalculateSyllFF.m."""
        D = self.D
        lab = self.UniqueSyllLabels[self.SyllIndex]
        for i in range(D.nfiles()):
            if (i + 1) % 10 == 0:
                print('>%d' % (i + 1), end='', flush=True)
            raw, fs = D.get_raw(i)
            f0 = Y.yin(raw, fs, minf0=min_ff if min_ff is not None else 300, maxf0=max_ff)['f0']
            fft = np.linspace(1 / fs, len(raw) / fs, len(f0))
            ffv = 2.0 ** f0 * 440
            for j, c in enumerate(D.SyllLabels[i]):
                if c != lab:
                    continue
                k0 = np.nonzero(fft <= D.SyllOnsets[i][j] / 1000)[0]
                k0 = k0[-1] if len(k0) else 0
                k1 = np.nonzero(fft >= D.SyllOffsets[i][j] / 1000)[0]
                k1 = k1[0] if len(k1) else len(fft) - 1
                D.Raw['FundamentalFrequency'][i][j] = ffv[k0:k1 + 1]
        print()

    # ------------------------------------------------------------------
    def DoneButton_Callback(self):
        if self.SyllIndex == len(self.UniqueSyllLabels) - 1:
            self.FFBoundaryLimits[self.SyllIndex] = [self.StartLimit, self.EndLimit]
            from .main_window import MainWindow
            main = MainWindow.instance
            if main is not None:
                A = main.ASSL
                A.FFSyllBoundaries = self.FFSyllBoundaries
                A.FFBoundaryChoice = BOUNDARY_CHOICES[self.BoundaryChoice]
                A.FFUniqueSyllLabels = ''.join(self.UniqueSyllLabels)
                A.FFBoundaryLimits = self.FFBoundaryLimits
                A.MaxFF = self.MaxFF
                A.MinFF = self.MinFF
                fv = np.array(A.FeatValues, dtype=float)
                fv[:, self.ff_col] = self.FF
                A.FeatValues = fv
                A.Raw['FundamentalFrequency'] = self.D.Raw['FundamentalFrequency']
                C.msgbox('Returned syllable boundary information to Auto Song Segment Label', parent=self)
        else:
            self.FFBoundaryLimits[self.SyllIndex] = [self.StartLimit, self.EndLimit]
            self.SyllIndex += 1
            self.CurrentStartIndex = 1
            self.StartLimit, self.EndLimit = 0.0, 100.0
            self.StartLimitEdit.setText('0')
            self.EndLimitEdit.setText('100')
            self._show_ff_limits()
            self.calculate_plot()

    def _show_ff_limits(self):
        mx, mn = self.MaxFF[self.SyllIndex], self.MinFF[self.SyllIndex]
        self.MaxFFEdit.setText('' if mx is None else '%g' % mx)
        self.MinFFEdit.setText('' if mn is None else '%g' % mn)

    def BoundaryChoiceMenu_Callback(self):
        self.BoundaryChoice = self.BoundaryChoiceMenu.currentIndex()

    @staticmethod
    def _num(edit):
        try:
            return float(edit.text())
        except ValueError:
            return None

    def StartLimitEdit_Callback(self):
        v = self._num(self.StartLimitEdit)
        if v is not None:
            self.StartLimit = v

    def EndLimitEdit_Callback(self):
        v = self._num(self.EndLimitEdit)
        if v is not None:
            self.EndLimit = v

    def ReCalculateButton_Callback(self):
        self.StartLimitEdit_Callback()
        self.EndLimitEdit_Callback()
        self.MaxFFEdit_Callback()
        self.MinFFEdit_Callback()
        self.CurrentStartIndex = 1
        self.calculate_plot(self.MaxFF[self.SyllIndex], self.MinFF[self.SyllIndex])
        self.FFBoundaryLimits[self.SyllIndex] = [self.StartLimit, self.EndLimit]

    def NumExamplesEdit_Callback(self):
        v = self._num(self.NumExamplesEdit)
        if v is not None and v >= 1:
            self.NumExamples = int(v)
            self.NextButton.setText('Next %d' % self.NumExamples)
            self.PrevButton.setText('Prev %d' % self.NumExamples)

    def NextButton_Callback(self):
        self.CurrentStartIndex = max(self.CurrentStartIndex + self.NumExamples, 1)
        self.plot_boundaries()

    def PrevButton_Callback(self):
        self.CurrentStartIndex = max(self.CurrentStartIndex - self.NumExamples, 1)
        self.plot_boundaries()

    def MaxFFEdit_Callback(self):
        self.MaxFF[self.SyllIndex] = self._num(self.MaxFFEdit)

    def MinFFEdit_Callback(self):
        self.MinFF[self.SyllIndex] = self._num(self.MinFFEdit)
