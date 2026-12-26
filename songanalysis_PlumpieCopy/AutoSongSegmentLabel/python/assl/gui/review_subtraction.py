"""Review labelling with template subtraction.

Port of ASSLReviewTemplateMatching_WithSubtraction2.m/.fig. All review
functions are inherited from the review window; this adds the subtraction
template panel. "Match to playback" (not in MATLAB) fits the template to the
recording before subtracting it, see ../subtraction.py.
"""

import os

import numpy as np
import scipy.io as sio
import soundfile as sf
from scipy import signal

from .. import dsp, subtraction
from . import common as C
from .review_template_matching import ReviewTemplateMatchingWindow


class ReviewTemplateMatchingSubtractionWindow(ReviewTemplateMatchingWindow):
    TITLE = 'ASSLReviewTemplateMatching_WithSubtraction2'

    ALIGN_STEP_MS = 1.0
    POOR_MATCH_DB = 6.0

    def __init__(self, ASSL, parent=None):
        C.Window.__init__(self, self.TITLE, size_chars=(208.29, 49.31), parent=parent)
        self._init_review(ASSL)
        self._build()
        self.TemplatePrePostTime = float(self.TemplatePrePostTimeEdit.text())
        self.SubTemplate = None
        self.TemplateAlignment = None
        self.SubEstimate = None     # what is subtracted, starting at TemplateAlignment
        self.SubFile = None         # file index it belongs to
        self._opening()

    def _build(self):
        B = C.button
        self._build_spec_panel([0.0136, 0.0175, 0.9696, 0.5923])
        self._build_review_panel([0.0152, 0.6405, 0.5612, 0.3405])
        p6 = self.place(C.Panel('Subtraction Template'), [0.5857, 0.6208, 0.3957, 0.3583])
        self.TemplateSpecAxis = C.place_axes(p6, [0.0327, 0.4555, 0.9204, 0.5096], margins=(1, 1, 1, 1))
        self.TemplateSpecAxis.hide_ticks()
        P = self.place
        P(B('Choose Subtraction Template', self.ChooseSubtractionTemplate_Callback), [0.5912, 0.7278, 0.1804, 0.0349])
        P(B('Create Subtraction Template', self.CreateSubtractionTemplate_Callback), [0.5919, 0.6861, 0.1804, 0.0349])
        P(B('Subtract Template', self.SubtractTemplate_Callback), [0.7901, 0.7278, 0.0880, 0.0349])
        P(B('Save subtracted sound', self.SaveSubtractedSound_Callback), [0.8825, 0.7278, 0.0880, 0.0349])
        self.MatchTemplateToggle = P(C.toggle('Match to playback', checked=True), [0.7901, 0.6906, 0.0745, 0.0349])
        P(C.text_label('Filter (ms)'), [0.7901, 0.6467, 0.0440, 0.0259])
        self.FilterLengthEdit = P(C.edit('40'), [0.8355, 0.6433, 0.0291, 0.0349])
        P(B('Increase alignment', self.IncreaseAlignmentButton_Callback), [0.8683, 0.6489, 0.1015, 0.0349])
        P(B('Decrease alignment', self.DecreaseAlignmentButton_Callback), [0.8683, 0.6906, 0.1015, 0.0349])
        P(C.text_label('Extra pre and post time (sec)'), [0.5919, 0.6467, 0.1379, 0.0259])
        self.TemplatePrePostTimeEdit = P(C.edit('0.1', self.TemplatePrePostTimeEdit_Callback), [0.7325, 0.6433, 0.0391, 0.0349])

    # ------------------------------------------------------------------
    def ChooseSubtractionTemplate_Callback(self):
        fn, d = C.uigetfile(self, 'Choose template file', 'MAT files (*.mat)')
        if not fn:
            return
        m = sio.loadmat(os.path.join(d, fn), squeeze_me=True)
        self.SubTemplate = (np.asarray(m['RawData'], dtype=float).ravel(), float(m['Fs']))
        self.TemplateFileName, self.TemplateFileDirName = fn, d
        raw, fs = self.SubTemplate
        cv = self.TemplateSpecAxis
        cv.clear()
        C.plot_spectrogram(cv, raw, fs, 1 / fs, 'songvar')
        cv.draw_idle()

    def CreateSubtractionTemplate_Callback(self):
        self.set_instructions('Instructions: Left click to specify the start syllable for the template; right click to specify the end syllable for the template and then hit enter. Type q to quit at any time without creating a template')
        self.sync_zoom_from_axes()
        Z = self.ZoomSpecAxisLimits
        on, off, labs = self.onsets, self.offsets, self.labels
        inview = np.nonzero((on / 1000 >= Z[0]) & (on / 1000 <= Z[1]))[0]
        left = on[inview[0]] if len(inview) else Z[0] * 1000
        right = off[inview[-1]] if len(inview) else Z[1] * 1000
        start_label = labs[inview[0]] if len(inview) and inview[0] < len(labs) else '0'
        end_label = labs[inview[-1]] if len(inview) and inview[-1] < len(labs) else '0'
        ax = self.ReviewSpecAxis.ax
        lines = []

        def draw():
            for ln in lines:
                if ln.axes is not None:
                    ln.remove()
            lines.clear()
            lines.extend(ax.plot([left / 1000] * 2, [300, 8000], 'r--', lw=2))
            lines.extend(ax.plot([right / 1000] * 2, [300, 8000], 'g--', lw=2))
            self.ReviewSpecAxis.draw_idle()

        draw()
        create = False
        while True:
            xs, ys, bs, _c = C.ginput([self.ReviewSpecAxis], 1)
            if not bs:
                create = True
                break
            if bs[0] == ord('q'):
                break
            k = self.within_syll(xs[0] * 1000)
            if k is None:
                C.msgbox('Click within a syllable', parent=self)
                continue
            lab = labs[k] if k < len(labs) else '0'
            if bs[0] == 1:
                left, start_label = on[k], lab
            elif bs[0] == 3:
                right, end_label = off[k], lab
            draw()
        if create:
            raw, fs, _t, _la = self.file_data()
            pp = self.TemplatePrePostTime * 1000   # sec -> ms (MATLAB mixed units here)
            a = max(int(np.ceil((left - pp) * fs / 1000)), 1)
            b = min(int(np.floor((right + pp) * fs / 1000)), len(raw))
            data = raw[a - 1:b]
            default = '%s.%s_%s.template.mat' % (self.R.FileName[self.F], start_label, end_label)
            fn = C.inputdlg('Type the filename for the template', 'Template file name', default, parent=self) or default
            sio.savemat(fn, {'RawData': data.reshape(-1, 1), 'Fs': float(fs)})
            print('Saved template to file: %s' % os.path.abspath(fn))
        for ln in lines:
            if ln.axes is not None:
                ln.remove()
        self.ReviewSpecAxis.draw_idle()
        self.set_instructions()

    def SubtractTemplate_Callback(self):
        if self.SubTemplate is None:
            C.msgbox('Choose a subtraction template first', parent=self)
            return
        matched = self.MatchTemplateToggle.isChecked()
        if matched:
            self.set_instructions('Instructions: Press enter to find the playback anywhere in the file, or left click a syllable to look for it only around there. Press any other key or button to quit without subtracting a template')
        else:
            self.set_instructions('Instructions: Left click to specify the start syllable for template subtraction. Press any other key or button to quit without subtracting a template')
        xs, ys, bs, _c = C.ginput([self.ReviewSpecAxis], 1)
        self.set_instructions()
        if not bs and matched:
            raw, fs, traw, note = self._data_and_template()
            self._subtract_matched(raw, fs, traw, 1, len(raw), note)
            return
        if not bs or bs[0] != 1:
            return
        k = self.within_syll(xs[0] * 1000)
        if k is None:
            C.msgbox('Click within a syllable', parent=self)
            return
        start = self.onsets[k]
        raw, fs, traw, note = self._data_and_template()
        pp = self.TemplatePrePostTime
        si = int(np.ceil((start / 1000 - pp * 5) * fs)) if start / 1000 > pp * 5 else 1
        ei = min(int(np.floor((start / 1000 + len(traw) / fs + 2 * pp) * fs)), len(raw))
        if matched:
            self._subtract_matched(raw, fs, traw, si, ei, note)
            return
        seg = raw[si - 1:ei]
        r = signal.correlate(seg, traw, 'full', method='auto')
        lag = int(np.argmax(r)) - (len(traw) - 1)
        self.TemplateAlignment = lag + si     # 1-based sample index, as MATLAB
        self.SubEstimate = traw - np.median(raw)
        self.SubFile = self.F
        self._apply_subtraction(play=True)
        self.set_instructions(note + 'Template subtracted unchanged')

    def _data_and_template(self):
        raw, fs, _t, _la = self.file_data()
        traw, tfs = self.SubTemplate
        note = ''
        if tfs != fs:
            note = 'Template resampled from %g to %g Hz. ' % (tfs, fs)
            traw = subtraction.resample(traw, tfs, fs)
        return raw, fs, traw, note

    def _subtract_matched(self, raw, fs, traw, si, ei, note):
        try:
            filter_ms = float(self.FilterLengthEdit.text())
        except ValueError:
            filter_ms = 0
        if not filter_ms > 0:
            C.msgbox('Filter length should be a number of ms above 0', parent=self)
            return
        self.set_instructions('Matching the template to the playback ...')
        m = subtraction.match_playback(raw, traw, fs, si - 1, ei, filter_ms)
        self.set_instructions()
        if m is None:
            C.msgbox('Nothing to subtract: the template or this part of the song is empty', parent=self)
            return
        if m.score < subtraction.MIN_SCORE:
            C.msgbox('This playback was not found, nothing was subtracted', parent=self)
            return
        self.SubEstimate = m.estimate
        self.TemplateAlignment = m.start + 1
        self.SubFile = self.F
        self._apply_subtraction(play=True)
        u = [x / fs for x in m.used]
        whole = m.used[0] == 0 and m.used[1] == len(traw)
        at = (m.start + m.used[0]) / fs
        text = 'Playback at %.2f-%.2f s: removed %.1f dB using %s (clock difference %.0f ppm)' % (
            max(at, 0), at + u[1] - u[0], m.removed_db,
            'the whole template' if whole else '%.2f-%.2f s of the %.2f s template' % (u[0], u[1], len(traw) / fs),
            m.drift_ppm)
        if m.removed_db < self.POOR_MATCH_DB:
            text += '. Little was removed: check the template, or other sounds may be louder than the playback'
        print(text)
        self.set_instructions(note + text)

    def _apply_subtraction(self, play=False):
        raw, fs, _t, _la = self.file_data()
        est = self.SubEstimate
        new = raw - np.median(raw)
        a = self.TemplateAlignment - 1
        lo, hi = max(a, 0), min(a + len(est), len(raw))
        if hi > lo:
            new[lo:hi] -= est[lo - a:hi - a]
        self.NewRawData = new
        R = self.R
        self.sync_zoom_from_axes()
        Z = list(self.ZoomSpecAxisLimits)
        spec = self.ReviewSpecAxis
        spec.clear()
        # 99% overlap (as MATLAB) takes long and over 1 GB for long recordings
        mode = 'songvar' if len(new) / fs <= 10 else 'hi'
        C.plot_spectrogram(spec, new, fs, 1 / fs, mode, self.SpectFloor, self.SpectCeil, self.Brightness,
                           spect=self.shown_spectrogram(new, fs, mode))
        self.LoResHiRes = 1         # the subtracted sound is drawn in high resolution
        self.show_resolution_on_toggle()
        spec.ax.set_xlim(Z[0], Z[1])
        spec.draw_idle()
        la = dsp.log_amplitude_aronov_fee(new, fs, R.FFTWinSizeSegmenting, R.FFTWinOverlapSegmenting,
                                          R.HiPassCutOff, R.LoPassCutOff)
        time = np.arange(1, len(la) + 1) / fs
        amp = self.ReviewAmplitudeAxis
        ylim = amp.ax.get_ylim()
        amp.clear()
        ax = amp.ax
        ax.plot(time, la, 'k', lw=0.6)
        if R.Threshold and R.Threshold[self.F] is not None:
            for th in np.atleast_1d(R.Threshold[self.F]):
                ax.plot([time[0], time[-1]], [th, th], 'r--')
        ax.set_xlabel('Time (sec)', fontsize=10)
        ax.set_ylabel('Amplitude (V)', fontsize=10)
        ax.set_xlim(Z[0], Z[1])
        ax.set_ylim(*ylim)
        for o, f in zip(self.onsets / 1000, self.offsets / 1000):
            ax.plot([o, o, f, f], [ylim[0], ylim[1], ylim[1], ylim[0]], 'b', lw=0.8)
        amp.draw_idle()
        if play:
            a = max(int(np.ceil(Z[0] * fs)), 1)
            b = min(int(np.floor(Z[1] * fs)), len(new))
            C.soundsc(new[a - 1:b], fs)

    def SaveSubtractedSound_Callback(self):
        """Save the file after subtraction and, separately, what was subtracted.

        <name>_templatesubtracted.wav is the recording without the playback,
        <name>_restsubtracted.wav only the playback. Both have the length and
        amplitudes of the recording.
        """
        if self.SubEstimate is None or self.SubFile != self.F:
            C.msgbox('Subtract a template from this file first', parent=self)
            return
        source = os.path.join(self.R.FileDir[self.F], self.R.FileName[self.F])
        stem = source[:-4] if source.lower().endswith('.wav') else source
        fn, d = C.uiputfile(self, 'Save subtracted sound', 'WAV files (*.wav)', stem + '_templatesubtracted.wav')
        if not fn:
            return
        path = os.path.join(d, fn)
        if not fn.lower().endswith('.wav'):
            path += '.wav'
            if os.path.exists(path):      # the dialog only asked about the name typed
                C.msgbox('%s already exists. Choose another name' % path, parent=self)
                return
        stem = path[:-4]
        if stem.endswith('_templatesubtracted'):
            stem = stem[:-len('_templatesubtracted')]
        rest_path = stem + '_restsubtracted.wav'
        if os.path.exists(rest_path) and not os.path.exists(path):
            C.msgbox('%s already exists. Choose another name' % rest_path, parent=self)
            return
        if os.path.exists(source) and any(os.path.exists(p) and os.path.samefile(p, source) for p in (path, rest_path)):
            C.msgbox('This would overwrite the original recording. Choose another name', parent=self)
            return
        raw, fs, _t, _la = self.file_data()
        # what was subtracted, without the constant offset of the recording
        rest = raw - np.median(raw) - self.NewRawData
        # float: keeps the amplitudes of the recording and cannot clip
        sf.write(path, self.NewRawData, int(round(fs)), subtype='FLOAT')
        sf.write(rest_path, rest, int(round(fs)), subtype='FLOAT')
        text = 'Saved subtracted sound to %s and the playback alone to %s' % (path, os.path.basename(rest_path))
        if np.max(np.abs(self.NewRawData)) > 1:
            text += '. Amplitudes exceed 1, so some audio players will distort it'
        print(text)
        self.set_instructions(text)

    def _shift_alignment(self, ms):
        # Empty callbacks in the MATLAB GUI; here they nudge the template.
        if self.SubEstimate is None or self.SubFile != self.F:
            return
        _raw, fs, _t, _la = self.file_data()
        self.TemplateAlignment += int(round(ms * fs / 1000))
        print('Template alignment: sample %d' % self.TemplateAlignment)
        self._apply_subtraction(play=True)

    def IncreaseAlignmentButton_Callback(self):
        self._shift_alignment(self.ALIGN_STEP_MS)

    def DecreaseAlignmentButton_Callback(self):
        self._shift_alignment(-self.ALIGN_STEP_MS)

    def TemplatePrePostTimeEdit_Callback(self):
        try:
            self.TemplatePrePostTime = float(self.TemplatePrePostTimeEdit.text())
        except ValueError:
            pass
