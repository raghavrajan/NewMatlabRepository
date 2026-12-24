"""Pick bouts window: port of ASSLPickBouts.m/.fig."""

import os

import numpy as np
from PyQt5 import QtCore

from .. import dsp
from ..bouts import get_bout_edges
from . import common as C
from .review_base import ReviewBase


class PickBoutsWindow(ReviewBase):
    TITLE = 'ASSLPickBouts'

    def __init__(self, ASSL, parent=None):
        super().__init__(self.TITLE, size_chars=(208.17, 55.0), parent=parent)
        self._init_review(ASSL)
        self._build()
        self._opening()

    def _build(self):
        B = C.button
        p2 = self.place(C.Panel('Spectrograms, amplitude plots'), [0.0136, 0.0558, 0.9696, 0.7039])
        self.ReviewSpecAxis = C.place_axes(p2, [0.0563, 0.4955, 0.92, 0.3258], margins=(2, 2, 2, 2))
        self.ReviewLabelAxis = C.place_axes(p2, [0.0563, 0.4118, 0.92, 0.0609], margins=(2, 2, 2, 2))
        self.ReviewAmplitudeAxis = C.place_axes(p2, [0.056, 0.0902, 0.92, 0.296])
        self.ReviewSpecAxis.hide_ticks()
        self.ReviewLabelAxis.hide_ticks()
        self.InstructionsTextLabel = p2.place(C.text_label('Instructions:', QtCore.Qt.AlignLeft), [0.0381, 0.9027, 0.9321, 0.0724])
        self.SongFileNameTextLabel = p2.place(C.text_label('Song filename: ', QtCore.Qt.AlignLeft), [0.0381, 0.8326, 0.70, 0.052])
        self.toolbar = C.NavigationToolbar2QT(self.ReviewAmplitudeAxis, self)
        self.toolbar.setIconSize(QtCore.QSize(16, 16))
        p2.place(self.toolbar, [0.76, 0.83, 0.22, 0.06])

        p4 = self.place(C.Panel('Review labelling'), [0.0152, 0.7831, 0.6653, 0.187])
        P = p4.place
        P(B('Pick bout edges', self.PickBoutEdgesButton_Callback), [0.0169, 0.7073, 0.1644, 0.2358])
        P(B('Delete all bout edges', self.DelAllBoutEdgesButton_Callback), [0.1935, 0.6992, 0.2128, 0.2358])
        P(B('Save bout note files', self.SaveBoutNoteFilesButton_Callback), [0.4184, 0.6992, 0.2128, 0.2358])
        P(C.text_label('Inter bout interval (sec)'), [0.659, 0.7073, 0.2007, 0.1707])
        self.InterBoutIntervalEdit = P(C.edit('0.5', self.InterBoutIntervalEdit_Callback), [0.8706, 0.6992, 0.0677, 0.2358])
        self.PrevTimeButton = P(B('Previous 3 sec', self.PrevTimeButton_Callback), [0.0157, 0.4146, 0.1427, 0.2358])
        self.NextTimeButton = P(B('Next 3 sec', self.NextTimeButton_Callback), [0.1753, 0.4146, 0.1137, 0.2358])
        P(C.text_label('Time step (sec)'), [0.3059, 0.4228, 0.1487, 0.1707])
        self.TimeStepEdit = P(C.edit('3', self.TimeStepEdit_Callback), [0.4716, 0.4146, 0.0423, 0.2358])
        P(C.text_label('Bout padding time (sec)'), [0.6602, 0.4228, 0.2007, 0.1707])
        self.BoutPaddingTimeEdit = P(C.edit('0.1', self.BoutPaddingTimeEdit_Callback), [0.8718, 0.4146, 0.0677, 0.2358])
        P(B('Jump to File #', self.JumpFileButton_Callback), [0.0169, 0.0976, 0.1391, 0.2358])
        P(B('Previous File', self.PrevFileButton_Callback), [0.1729, 0.0976, 0.1306, 0.2358])
        P(B('Next File', self.NextFileButton_Callback), [0.3204, 0.0976, 0.104, 0.2358])
        P(B('Recalculate bout edges', self.ReCalcBoutEdgesButton_Callback), [0.7001, 0.0813, 0.214, 0.2358])

        p7 = self.place(C.Panel(''), [0.7998, 0.8, 0.1609, 0.1312])
        self.PlayFileButton = self.place(B('Play File', self.PlayFileButton_Callback), [0.8271, 0.8675, 0.1089, 0.0377])
        self.LoResHiResToggle = self.place(C.toggle('High Res Spectrogram', self.LoResHiResToggle_Callback, checked=True), [0.8143, 0.8182, 0.1361, 0.0377])

    def _opening(self):
        R = self.R
        self.TimeStep = float(self.TimeStepEdit.text())
        self.InterBoutInterval = float(self.InterBoutIntervalEdit.text()) * 1000
        self.BoutPaddingTime = float(self.BoutPaddingTimeEdit.text()) * 1000
        self.LoResHiRes = 1
        self.ScaleBarToggleValue = 0
        self.BoutOnsetsOffsets = [None] * R.nfiles()
        self._calc_bouts()
        self.goto_file(0)

    def _calc_bouts(self):
        R = self.R
        for i in range(R.nfiles()):
            if R.FileDur[i] is None:
                raw, fs = R.get_raw(i)
                R.FileDur[i] = len(raw) / fs
            self.BoutOnsetsOffsets[i] = get_bout_edges(R.SyllOnsets[i], R.SyllOffsets[i],
                                                       self.InterBoutInterval, self.BoutPaddingTime, R.FileDur[i])

    def file_data(self):
        """Pick bouts uses ASSLCalculateLogAmplitude with default cut-offs."""
        key = (self.F, self.R.FileName[self.F])
        if self._cache is None or self._cache[0] != key:
            raw, fs = self.R.get_raw(self.F)
            time = np.arange(1, len(raw) + 1) / fs
            la = dsp.log_amplitude(raw, fs, self.R.FFTWinSizeSegmenting, self.R.FFTWinOverlapSegmenting)
            self._cache = (key, raw, fs, time, la)
        return self._cache[1:]

    def plot_review(self, show_labels=True, threshold=True):
        super().plot_review(show_labels, threshold)
        self._bout_lines = []          # axes was cleared
        self._draw_bouts()

    def _draw_bouts(self):
        ax = self.ReviewSpecAxis.ax
        for ln in getattr(self, '_bout_lines', []):
            if ln.axes is not None:
                ln.remove()
        self._bout_lines = []
        if len(self.onsets) > 1:
            for b in self.BoutOnsetsOffsets[self.F]:
                self._bout_lines += ax.plot(b / 1000, [7500, 7500], 'b', lw=3)
        self.ReviewSpecAxis.draw_idle()

    def update_filename_label(self):
        super().update_filename_label()
        total = sum(len(b) for b in self.BoutOnsetsOffsets if b is not None)
        self.SongFileNameTextLabel.setText(self.SongFileNameTextLabel.text() + '; %d bouts' % total)

    # ------------------------------------------------------------------
    def SaveBoutNoteFilesButton_Callback(self):
        R = self.R
        d = C.uigetdir(self, 'Pick the directory where bout files should be saved as .not.mat files in BoutNoteFiles dir', os.getcwd())
        if not d:
            return
        out = os.path.join(d, 'BoutNoteFiles')
        os.makedirs(out, exist_ok=True)
        import scipy.io as sio
        for i in range(R.nfiles()):
            b = self.BoutOnsetsOffsets[i]
            if b is not None and len(b):
                on, off, lab = b[:, 0].reshape(-1, 1), b[:, 1].reshape(-1, 1), 'B' * len(b)
            else:
                on = off = np.zeros((0, 0))
                lab = np.zeros((0, 0))
            sio.savemat(os.path.join(out, R.FileName[i] + '.not.mat'),
                        {'onsets': on, 'offsets': off, 'labels': lab, 'min_int': float(self.InterBoutInterval)})
        C.msgbox('Finished writing bout .not.mat files to ' + out, parent=self)

    def TimeStepEdit_Callback(self):
        try:
            self.TimeStep = float(self.TimeStepEdit.text())
        except ValueError:
            pass

    def PickBoutEdgesButton_Callback(self):
        self.set_instructions('Instructions: Bouts are marked with blue lines on top. Left click to delete a bout. Be sure to click within the syllable. Type N for next time step, P for previous time step, n for next file and p for previous file. Type q to quit')
        while True:
            xs, ys, bs = self.ginput(1)
            if not bs:
                continue
            b = bs[0]
            if b == ord('q'):
                break
            if b == 1:
                x = xs[0] * 1000
                tb = self.BoutOnsetsOffsets[self.F]
                if tb is not None and len(tb):
                    for i in range(len(tb)):
                        if tb[i, 0] <= x <= tb[i, 1]:
                            tb = np.delete(tb, i, axis=0)
                            break
                    self.BoutOnsetsOffsets[self.F] = tb
                    self._draw_bouts()
                    self.update_filename_label()
            elif b == ord('N'):
                self.NextTimeButton_Callback()
            elif b == ord('P'):
                self.PrevTimeButton_Callback()
            elif b == ord('n'):
                self.NextFileButton_Callback()
            elif b == ord('p'):
                self.PrevFileButton_Callback()
        self.set_instructions()

    def DelAllBoutEdgesButton_Callback(self):
        self.BoutOnsetsOffsets = [np.zeros((0, 2)) for _ in range(self.R.nfiles())]
        self._draw_bouts()
        self.update_filename_label()
        print('Deleted all bout edges')

    def InterBoutIntervalEdit_Callback(self):
        try:
            self.InterBoutInterval = float(self.InterBoutIntervalEdit.text()) * 1000
        except ValueError:
            pass

    def BoutPaddingTimeEdit_Callback(self):
        try:
            self.BoutPaddingTime = float(self.BoutPaddingTimeEdit.text()) * 1000
        except ValueError:
            pass

    def ReCalcBoutEdgesButton_Callback(self):
        self._calc_bouts()
        self.goto_file(0)
