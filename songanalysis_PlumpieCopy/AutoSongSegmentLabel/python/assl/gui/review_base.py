"""Shared machinery of the syllable review windows.

ASSLReviewTemplateMatching, ASSLReviewTemplateMatching_WithSubtraction2,
ASSLLabelSongs and ASSLPickBouts all show a spectrogram / label strip /
amplitude plot for one file, step through files and through time, and edit
syllables with ginput clicks. This module ports that common code:
ASSLReviewTMPlotData.m, ASSLReviewPlotData(LowRes).m, ASSLReviewPlotLabels.m
and the Next/Prev time and file callbacks.
"""


import numpy as np
from PyQt5 import QtCore, QtWidgets

from . import common as C


class ReviewBase(C.Window):
    """Base class. Subclasses build the layout and call _init_review()."""

    INSTRUCTIONS = 'Instructions:'

    # ------------------------------------------------------------------
    # state helpers
    # ------------------------------------------------------------------
    def _init_review(self, R):
        """R is a copy of the main ASSL data (handles.ASSLReviewTMResults)."""
        self.R = R
        R.ensure_lists()
        self.F = 0
        self.SpectFloor = -55.0
        self.SpectCeil = 0.0
        self.Brightness = 2.0
        self.LoResHiRes = 0
        self.ScaleBarToggleValue = 1
        self.LongIntervalCutoff = 0.5
        self.TimeStep = 3.0
        self.Prev = {}
        self._cache = None

    @property
    def onsets(self):
        return self.R.SyllOnsets[self.F]

    @onsets.setter
    def onsets(self, v):
        self.R.SyllOnsets[self.F] = np.asarray(v, dtype=float)

    @property
    def offsets(self):
        return self.R.SyllOffsets[self.F]

    @offsets.setter
    def offsets(self, v):
        self.R.SyllOffsets[self.F] = np.asarray(v, dtype=float)

    @property
    def labels(self):
        return self.R.SyllLabels[self.F] or ''

    @labels.setter
    def labels(self, v):
        self.R.SyllLabels[self.F] = ''.join(v)

    def save_undo(self):
        """Store PrevSyllLabels/Onsets/Offsets for the current file."""
        self.Prev[self.F] = (self.onsets.copy(), self.offsets.copy(), self.labels)

    def undo(self):
        if self.F in self.Prev:
            on, off, lab = self.Prev.pop(self.F)
            self.onsets, self.offsets, self.labels = on, off, lab
            self.replot(keep_zoom=True)

    def sort_sylls(self):
        order = np.argsort(self.onsets, kind='stable')
        lab = self.labels
        self.onsets = self.onsets[order]
        self.offsets = self.offsets[order]
        self.labels = ''.join(lab[k] for k in order) if len(lab) == len(order) else lab

    def delete_sylls(self, idx):
        idx = np.atleast_1d(idx)
        keep = np.setdiff1d(np.arange(len(self.onsets)), idx)
        lab = self.labels
        self.onsets = self.onsets[keep]
        self.offsets = self.offsets[keep]
        self.labels = ''.join(lab[k] for k in keep if k < len(lab))

    def append_syll(self, on, off, label):
        self.onsets = np.append(self.onsets, on)
        self.offsets = np.append(self.offsets, off)
        self.labels = self.labels + label
        self.sort_sylls()

    def set_label(self, k, label):
        lab = list(self.labels.ljust(len(self.onsets), '0'))
        lab[k] = label
        self.labels = lab

    def syll_at(self, x_ms):
        """Index of the syllable whose onset is the last one <= x (ms), or None."""
        idx = np.nonzero(self.onsets <= x_ms)[0]
        return int(idx[-1]) if len(idx) else None

    def within_syll(self, x_ms):
        k = self.syll_at(x_ms)
        if k is None or x_ms > self.offsets[k]:
            return None
        return k

    # ------------------------------------------------------------------
    # data for the current file
    # ------------------------------------------------------------------
    def file_data(self):
        """(RawData, Fs, Time, LogAmplitude) of the current file (cached)."""
        key = (self.F, self.R.FileName[self.F])
        if self._cache is None or self._cache[0] != key:
            raw, fs = self.R.get_raw(self.F)
            time = np.arange(1, len(raw) + 1) / fs
            la = self.R.log_amplitude(raw, fs)
            self._cache = (key, raw, fs, time, la)
            if self.R.FileDur[self.F] is None:
                self.R.FileDur[self.F] = len(raw) / fs
        return self._cache[1:]

    # ------------------------------------------------------------------
    # plotting
    # ------------------------------------------------------------------
    def spec_canvases(self):
        return [self.ReviewSpecAxis, self.ReviewLabelAxis, self.ReviewAmplitudeAxis]

    _shown = None           # (sound, fs) in the spectrogram axis
    _shown_spects = None    # its spectrograms computed so far, by mode
    _drawn_res = None       # LoResHiRes of the spectrogram on screen
    _res_timer = None

    def shown_spectrogram(self, sound, fs, mode):
        """Spectrogram of the sound to show; kept until another sound is shown."""
        if self._shown is None or self._shown[0] is not sound:
            self._shown, self._shown_spects = (sound, fs), {}
        if mode not in self._shown_spects:
            self._shown_spects[mode] = C.song_spectrogram(sound, fs, mode)
        self._drawn_res = 0 if mode == 'lo' else 1
        return self._shown_spects[mode]

    def update_filename_label(self):
        R = self.R
        self.SongFileNameTextLabel.setText('Song File Name : %s : #%d of %d files'
                                           % (R.FileName[self.F], self.F + 1, R.nfiles()))

    def plot_review(self, show_labels=True, threshold=True):
        """Port of ASSLReviewTMPlotData.m + ASSLReviewPlotData(LowRes).m."""
        raw, fs, time, la = self.file_data()
        spec, lab, amp = self.ReviewSpecAxis, self.ReviewLabelAxis, self.ReviewAmplitudeAxis
        onsets = self.onsets / 1000
        offsets = self.offsets / 1000

        spec.clear()
        mode = 'hi' if self.LoResHiRes == 1 else 'lo'
        C.plot_spectrogram(spec, raw, fs, 0.0, mode, self.SpectFloor, self.SpectCeil, self.Brightness,
                           spect=self.shown_spectrogram(raw, fs, mode))
        for a, b in zip(onsets, offsets):
            spec.ax.plot([a, a, b, b], [300, 7000, 7000, 300], 'b', lw=0.8)
        spec_lim = [time[0], time[-1], 300, 8000]
        spec.ax.set_xlim(spec_lim[:2])
        spec.ax.set_ylim(300, 8000)

        lab.clear()
        if show_labels:
            self._draw_labels(-1)
        lab_lim = [time[0], time[-1], 0.9, 1.1]
        lab.ax.set_xlim(lab_lim[:2])
        lab.ax.set_ylim(0.9, 1.1)
        lab.hide_ticks()

        amp.clear()
        amp.ax.plot(time, la, 'k', lw=0.6)
        if threshold and self.R.Threshold is not None:
            for th in np.atleast_1d(self.R.Threshold[self.F]):
                amp.ax.plot([time[0], time[-1]], [th, th], 'r--', lw=0.8)
        amp.ax.set_xlabel('Time (sec)', fontsize=9)
        amp.ax.set_ylabel('Amplitude (V)', fontsize=9)
        fin = la[np.isfinite(la)]
        amp_lim = [time[0], time[-1], fin.min(), fin.max()]
        amp.ax.set_xlim(amp_lim[:2])
        amp.ax.set_ylim(amp_lim[2:])
        for a, b in zip(onsets, offsets):
            amp.ax.plot([a, a, b, b], [amp_lim[2], amp_lim[3], amp_lim[3], amp_lim[2]], 'b', lw=0.8)

        if self.ScaleBarToggleValue == 1:
            dur = self.R.FileDur[self.F] or len(raw) / fs
            ons = np.concatenate([self.onsets, [dur * 1000]])
            offs = np.concatenate([[0], self.offsets])
            for k in np.nonzero(ons - offs >= self.LongIntervalCutoff * 1000)[0]:
                for c, lim in ((spec, spec_lim), (amp, amp_lim)):
                    c.ax.fill([offs[k] / 1000, offs[k] / 1000, ons[k] / 1000, ons[k] / 1000],
                              [lim[2], lim[3], lim[3], lim[2]], color='g', alpha=0.15, lw=0)
        C.adjust_spectrogram(spec, self.SpectFloor, self.SpectCeil, self.Brightness)
        self.SpecAxisLimits, self.LabelAxisLimits, self.AmpAxisLimits = spec_lim, lab_lim, amp_lim
        for c in (spec, lab, amp):
            c.draw_idle()

    def _draw_labels(self, current):
        """Port of ASSLReviewPlotLabels.m (current label drawn in red)."""
        lab = self.ReviewLabelAxis
        for c in list(lab.ax.texts):
            c.remove()
        labels = self.labels
        for k, (on, ch) in enumerate(zip(self.onsets / 1000, labels)):
            lab.ax.text(on, 1, ch, color='r' if k == current else 'b', clip_on=True,
                        va='center', fontsize=10)

    def plot_labels(self, current):
        self._draw_labels(current)
        lim = self.ZoomLabelAxisLimits
        self.ReviewLabelAxis.ax.set_xlim(lim[0], lim[1])
        self.ReviewLabelAxis.draw_idle()

    def apply_zoom(self):
        for c, lim in ((self.ReviewSpecAxis, self.ZoomSpecAxisLimits),
                       (self.ReviewLabelAxis, self.ZoomLabelAxisLimits),
                       (self.ReviewAmplitudeAxis, self.ZoomAmpAxisLimits)):
            c.ax.set_xlim(lim[0], lim[1])
            c.ax.set_ylim(lim[2], lim[3])
            c.draw_idle()

    def reset_zoom(self):
        self.ZoomSpecAxisLimits = list(self.SpecAxisLimits)
        self.ZoomAmpAxisLimits = list(self.AmpAxisLimits)
        self.ZoomLabelAxisLimits = list(self.LabelAxisLimits)

    def replot(self, keep_zoom=True):
        if keep_zoom and hasattr(self, 'ZoomSpecAxisLimits'):
            z = (list(self.ZoomSpecAxisLimits), list(self.ZoomLabelAxisLimits), list(self.ZoomAmpAxisLimits))
            self.plot_review()
            self.ZoomSpecAxisLimits, self.ZoomLabelAxisLimits, self.ZoomAmpAxisLimits = z
            self.apply_zoom()
        else:
            self.plot_review()
            self.reset_zoom()

    def sync_zoom_from_axes(self):
        """Pick up zoom done with the matplotlib toolbar."""
        x0, x1 = self.ReviewSpecAxis.ax.get_xlim()
        for lim in (self.ZoomSpecAxisLimits, self.ZoomAmpAxisLimits, self.ZoomLabelAxisLimits):
            lim[0], lim[1] = x0, x1

    # ------------------------------------------------------------------
    # navigation callbacks (identical in all review windows)
    # ------------------------------------------------------------------
    def goto_file(self, idx):
        self.F = int(min(max(idx, 0), self.R.nfiles() - 1))
        self.update_filename_label()
        self.replot(keep_zoom=False)

    def NextFileButton_Callback(self):
        self.goto_file(self.F + 1)

    def PrevFileButton_Callback(self):
        self.goto_file(self.F - 1)

    def JumpFileButton_Callback(self):
        s = C.inputdlg('Enter the file # to jump to', 'File #', parent=self)
        if s is None:
            return
        try:
            self.goto_file(int(float(s)) - 1)
        except ValueError:
            pass

    def _step_time(self, direction):
        self.sync_zoom_from_axes()
        Z, S, ts = self.ZoomSpecAxisLimits, self.SpecAxisLimits, self.TimeStep
        if (Z[1] - Z[0]) > 1.1 * ts:
            Z[1] = S[0] + ts
        else:
            Z[0] = Z[0] + direction * 0.9 * ts
            Z[1] = Z[0] + ts
        if Z[0] < 0:
            Z[0] = 0
            Z[1] = Z[0] + ts
        if Z[1] > S[1]:
            Z[1] = S[1] + ts * 0.1
            Z[0] = Z[1] - ts
        self.ZoomAmpAxisLimits[0:2] = Z[0:2]
        self.ZoomLabelAxisLimits[0:2] = Z[0:2]
        self.apply_zoom()

    def NextTimeButton_Callback(self):
        self._step_time(+1)

    def PrevTimeButton_Callback(self):
        self._step_time(-1)

    def TimeStepEdit_Callback(self):
        try:
            self.TimeStep = float(self.TimeStepEdit.text())
        except ValueError:
            return
        self.NextTimeButton.setText('Next %g sec' % self.TimeStep)
        self.PrevTimeButton.setText('Prev %g sec' % self.TimeStep)

    # ------------------------------------------------------------------
    # interaction helpers
    # ------------------------------------------------------------------
    def set_instructions(self, text=None):
        self.InstructionsTextLabel.setText(text or self.INSTRUCTIONS)
        self.InstructionsTextLabel.repaint()

    def ginput(self, n=1):
        """ginput on the review axes; returns (x_sec, y, button) lists."""
        self.sync_zoom_from_axes()
        xs, ys, bs, _ = C.ginput(self.spec_canvases(), n)
        return xs, ys, bs

    def pick_limits(self, line_in_seconds=True):
        """Left/right click to set left/right limits, Enter to accept, q to quit.

        Returns (LeftLimit_ms, RightLimit_ms) or None if cancelled.
        """
        ax = self.ReviewSpecAxis.ax
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        left, right = x0 * 1000, x1 * 1000
        lines = []

        def draw():
            for ln in lines:
                ln.remove()
            lines.clear()
            lines.append(ax.plot([left / 1000] * 2, [y0, y1], 'r--')[0])
            lines.append(ax.plot([right / 1000] * 2, [y0, y1], 'g--')[0])
            self.ReviewSpecAxis.draw_idle()

        draw()
        result = None
        while True:
            xs, ys, bs = self.ginput(1)
            if not bs:          # Enter pressed
                result = (left, right)
                break
            if bs[0] == 1:
                left = xs[0] * 1000
            elif bs[0] == 3:
                right = xs[0] * 1000
            elif bs[0] == ord('q'):
                break
            draw()
        for ln in lines:
            ln.remove()
        self.ReviewSpecAxis.draw_idle()
        return result

    def get_key_label(self, prompt=None):
        """Wait for a typed key in the axes (ginput button >= 32)."""
        while True:
            xs, ys, bs = self.ginput(1)
            if not bs:
                return None
            if bs[0] > 3:
                return xs[0], chr(bs[0])

    # ------------------------------------------------------------------
    # spectrogram controls
    # ------------------------------------------------------------------
    def SpectrumFloorSlider_Callback(self):
        self.SpectFloor = self.SpectrumFloorSlider.floatValue()
        C.adjust_spectrogram(self.ReviewSpecAxis, self.SpectFloor, self.SpectCeil, self.Brightness)

    def SpectrumCeilSlider_Callback(self):
        self.SpectCeil = self.SpectrumCeilSlider.floatValue()
        C.adjust_spectrogram(self.ReviewSpecAxis, self.SpectFloor, self.SpectCeil, self.Brightness)

    def BrightnessSlider_Callback(self):
        self.Brightness = self.BrightnessSlider.floatValue()
        C.adjust_spectrogram(self.ReviewSpecAxis, self.SpectFloor, self.SpectCeil, self.Brightness)

    def show_resolution_on_toggle(self):
        self.LoResHiResToggle.setChecked(self.LoResHiRes == 1)
        self.LoResHiResToggle.setText('High Res Spectrogram' if self.LoResHiRes else 'Low Res Spectrogram')

    def LoResHiResToggle_Callback(self):
        self.LoResHiRes = 1 if self.LoResHiResToggle.isChecked() else 0
        self.show_resolution_on_toggle()
        self.LoResHiResToggle.repaint()     # now, not after the slow drawing
        # draw once the clicks made so far are handled, so that several quick
        # clicks draw only the last choice
        if self._res_timer is None:
            self._res_timer = QtCore.QTimer(self)
            self._res_timer.setSingleShot(True)
            self._res_timer.timeout.connect(lambda: C.run_callback(self.draw_resolution))
        self._res_timer.start(50)

    def draw_resolution(self):
        """Swap the spectrogram image; zoom, lines and other axes stay as they are."""
        im = self.ReviewSpecAxis.spec_image
        if im is None or self._shown is None or self._drawn_res == self.LoResHiRes:
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            idx, _freq = self.shown_spectrogram(*self._shown, 'hi' if self.LoResHiRes else 'lo')
            im.set_data(idx)
            self.ReviewSpecAxis.draw()
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()

    def sound_on_screen(self):
        """(sound, fs) in the spectrogram: the recording, or what a subtraction left."""
        return self._shown if self._shown is not None else self.file_data()[:2]

    def PlayFileButton_Callback(self):
        raw, fs = self.sound_on_screen()
        self.sync_zoom_from_axes()
        Z = self.ZoomSpecAxisLimits
        a = max(int(np.ceil(Z[0] * fs)), 1)
        b = int(np.floor(Z[1] * fs))
        C.soundsc(raw[a - 1:b] if b < len(raw) else raw[a - 1:], fs)
