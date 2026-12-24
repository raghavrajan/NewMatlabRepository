"""Review labelling window: port of ASSLReviewTemplateMatching.m/.fig."""

import os

import numpy as np
from PyQt5 import QtCore

from .. import dsp
from . import common as C
from .review_base import ReviewBase


class ReviewTemplateMatchingWindow(ReviewBase):
    TITLE = 'ASSLReviewTemplateMatching'

    def __init__(self, ASSL, parent=None):
        super().__init__(self.TITLE, size_chars=(208.29, 49.31), parent=parent)
        self._init_review(ASSL)
        self._build()
        self._opening()

    # ------------------------------------------------------------------
    def _build_spec_panel(self, pos):
        p2 = self.place(C.Panel('Spectrograms, amplitude plots'), pos)
        self.ReviewSpecAxis = C.place_axes(p2, [0.0563, 0.4811, 0.85, 0.3256], margins=(2, 2, 2, 2))
        self.ReviewLabelAxis = C.place_axes(p2, [0.0563, 0.395, 0.85, 0.0609], margins=(2, 2, 2, 2))
        self.ReviewAmplitudeAxis = C.place_axes(p2, [0.056, 0.0734, 0.85, 0.296])
        self.ReviewLabelAxis.hide_ticks()
        self.ReviewSpecAxis.hide_ticks()
        self.toolbar = C.NavigationToolbar2QT(self.ReviewAmplitudeAxis, self)
        self.toolbar.setIconSize(QtCore.QSize(16, 16))
        p2.place(self.toolbar, [0.62, 0.83, 0.22, 0.05])
        self.InstructionsTextLabel = p2.place(C.text_label('Instructions:', QtCore.Qt.AlignLeft), [0.0381, 0.8803, 0.80, 0.0914])
        self.SongFileNameTextLabel = p2.place(C.text_label('Song filename: ', QtCore.Qt.AlignLeft), [0.0381, 0.8326, 0.58, 0.052])
        p2.place(C.button('Play axis', self.PlayFileButton_Callback), [0.8699, 0.958, 0.0953, 0.0504])
        p2.place(C.button('Play portion', self.PlayPortionButton_Callback), [0.8691, 0.8929, 0.0953, 0.0504])
        self.LoResHiResToggle = p2.place(C.toggle('Low Res Spectrogram', self.LoResHiResToggle_Callback), [0.8401, 0.8172, 0.1508, 0.0609])
        V = QtCore.Qt.Vertical
        self.SpectrumFloorSlider = p2.place(C.Slider(-100, 0, -55, V, self.SpectrumFloorSlider_Callback), [0.9188, 0.4832, 0.0141, 0.3193])
        self.SpectrumCeilSlider = p2.place(C.Slider(-100, 0, 0, V, self.SpectrumCeilSlider_Callback), [0.9428, 0.4811, 0.0141, 0.3193])
        self.BrightnessSlider = p2.place(C.Slider(0, 4, 2, V, self.BrightnessSlider_Callback), [0.9669, 0.4811, 0.0141, 0.3193])
        for s, t in ((self.SpectrumFloorSlider, 'Floor'), (self.SpectrumCeilSlider, 'Ceil'), (self.BrightnessSlider, 'Bright')):
            s.setToolTip('Spectrogram ' + t)
        return p2

    def _build_review_panel(self, pos):
        B = C.button
        p4 = self.place(C.Panel('Review labelling'), pos)
        P = p4.place
        P(B('Delete syllable', self.DeleteSyllButton_Callback), [0.0129, 0.8679, 0.1679, 0.1094])
        P(B('Delete multiple syllables', self.DeleteMultipleSyllButton_Callback), [0.1937, 0.8679, 0.2826, 0.1094])
        P(B('Delete syllables within specified limits', self.DeleteSyllsWithinLimitsButton_Callback), [0.4907, 0.8679, 0.406, 0.1094])
        P(B('Add syllable', self.AddSyllButton_Callback), [0.0143, 0.7396, 0.1521, 0.1094])
        P(B('Add multiple syllables', self.AddMultipleSyllablesButton_Callback), [0.175, 0.7396, 0.2453, 0.1094])
        P(B('Split syllable', self.SplitSyllButton_Callback), [0.4333, 0.7358, 0.1578, 0.1094])
        P(B('Split multiple syllables', self.SplitMultipleSyllsButton_Callback), [0.604, 0.7358, 0.2468, 0.1094])
        self.PrevTimeButton = P(B('Previous 3 sec', self.PrevTimeButton_Callback), [0.0129, 0.6038, 0.1693, 0.1094])
        self.NextTimeButton = P(B('Next 3 sec', self.NextTimeButton_Callback), [0.1951, 0.6038, 0.1349, 0.1094])
        P(C.text_label('Time step (sec)'), [0.34, 0.6189, 0.1765, 0.0792])
        self.TimeStepEdit = P(C.edit('3', self.TimeStepEdit_Callback), [0.5136, 0.6038, 0.0502, 0.1094])
        P(B('Undo previous action', self.UndoPreviousButton_Callback), [0.5782, 0.6038, 0.2339, 0.1094])
        P(B('Merge syllable', self.MergeSyllButton_Callback), [0.8192, 0.6038, 0.175, 0.1094])
        P(B('Jump to File #', self.JumpFileButton_Callback), [0.0129, 0.4679, 0.165, 0.1094])
        P(B('Previous File', self.PrevFileButton_Callback), [0.1908, 0.4679, 0.1549, 0.1094])
        P(B('Next File', self.NextFileButton_Callback), [0.3544, 0.4679, 0.1234, 0.1094])
        P(B('Change specific labels within limits', self.ChangeSpecificLabelsWithinLimitsButton_Callback), [0.4878, 0.4642, 0.3759, 0.1094])
        P(B('Edit Label', self.EditSyllLabelButton_Callback), [0.8723, 0.4642, 0.1191, 0.1094])
        P(B('Resegment file with new threshold', self.ResegmentButton_Callback), [0.0129, 0.3358, 0.3716, 0.1094])
        P(B('Change multiple syllable labels', self.ChangeMultSyllLabels_Callback), [0.3931, 0.3321, 0.3372, 0.1094])
        P(B('Return edited syllables', self.ReturnEditedSyllablesButton_Callback), [0.7403, 0.3283, 0.2525, 0.1094])
        P(B('Delete all syllables', self.DeleteAllSyllButton_Callback), [0.0143, 0.2038, 0.2152, 0.1094])
        P(B('Change all labels within limits', self.ChangeAllLabelsWithinLimitsButton_Callback), [0.2439, 0.1962, 0.3228, 0.1094])
        P(B('Add syllable with custom boundaries', self.AddSyllCustomBoundariesButton_Callback), [0.5796, 0.1925, 0.396, 0.1094])
        P(B('Label syllables continuously', self.LabelSyllsContinuousButton_Callback), [0.016, 0.0615, 0.274, 0.11])
        P(C.text_label('Long interval cut-off (sec)'), [0.3673, 0.0637, 0.2469, 0.0797])
        self.LongIntervalCutoffEdit = P(C.edit('0.5', self.LongIntervalCutoffEdit_Callback), [0.6265, 0.0558, 0.07, 0.1076])
        self.ScaleBarToggle = P(C.toggle('Mark Long Intervals ON', self.ScaleBarToggle_Callback, checked=True), [0.7076, 0.0558, 0.274, 0.1116])
        return p4

    def _build(self):
        self._build_spec_panel([0.0136, 0.0175, 0.9696, 0.5923])
        self._build_review_panel([0.0152, 0.6405, 0.5612, 0.3405])
        p6 = self.place(C.Panel('Templates and labels'), [0.5861, 0.7562, 0.3955, 0.2226])
        self.TemplateSpecAxis = C.place_axes(p6, [0.0327, 0.0904, 0.9204, 0.8494], margins=(1, 1, 1, 1))
        self.TemplateSpecAxis.hide_ticks()

    def _opening(self):
        R = self.R
        self.ScaleBarToggleValue = 1 if self.ScaleBarToggle.isChecked() else 0
        self.LongIntervalCutoff = float(self.LongIntervalCutoffEdit.text())
        self.LoResHiRes = 0
        self.show_template_image()
        self.F = 0
        self.update_filename_label()
        self.plot_review()
        self.reset_zoom()
        self.TimeStep = float(self.TimeStepEdit.text())

    def show_template_image(self):
        R = self.R
        ax = self.TemplateSpecAxis
        ax.clear()
        ax.hide_ticks()
        if R.TemplateDir and R.TemplateFileName:
            png = os.path.join(R.TemplateDir, R.TemplateFileName + '.SyllableTemplates.png')
            if os.path.exists(png):
                import matplotlib.image as mpimg
                ax.ax.imshow(mpimg.imread(png), aspect='auto')
                ax.hide_ticks()
        ax.draw_idle()

    def _after_edit(self):
        self.replot(keep_zoom=True)
        self.set_instructions()

    # ------------------------------------------------------------------
    # Syllable editing callbacks
    # ------------------------------------------------------------------
    def DeleteSyllButton_Callback(self):
        self.set_instructions('Instructions: Click within the syllable that needs to be deleted')
        self.save_undo()
        xs, ys, bs = self.ginput(1)
        if not xs:
            return self.set_instructions()
        k = self.within_syll(xs[0] * 1000)
        if k is None:
            C.msgbox('Click within a syllable', parent=self)
        else:
            self.delete_sylls(k)
            self.replot(keep_zoom=True)
        self.set_instructions()

    def _new_syll_bounds(self, x_ms, new_threshold, clamp=True):
        raw, fs, time, la = self.file_data()
        crossings = time[la < new_threshold] * 1000
        before = crossings[crossings < x_ms]
        after = crossings[crossings > x_ms]
        start = before[-1] if len(before) else (1 if clamp else None)
        end = after[0] if len(after) else (time[-1] * 1000 if clamp else None)
        return start, end

    def AddSyllButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: Click within the syllable that needs to be added and type a label for the new syllable')
        xs, ys, bs = self.ginput(2)
        if len(xs) < 2:
            return self.set_instructions()
        x = xs[0] * 1000
        k = self.syll_at(x)
        if k is not None and x <= self.offsets[k]:
            C.msgbox('Click outside a syllable', parent=self)
            return self.set_instructions()
        thr = C.inputdlg_float('Enter the amplitude threshold for segmenting new syllable', 'Syllable threshold', parent=self)
        start, end = self._new_syll_bounds(x, thr)
        self.append_syll(start, end, chr(bs[1]) if bs[1] > 3 else '0')
        self._after_edit()

    def MergeSyllButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: First click on the two extreme syllables that need to be merged and then type the new syllable label')
        xs, ys, bs = self.ginput(3)
        if len(xs) < 3:
            return self.set_instructions()
        first = self.syll_at(xs[0] * 1000)
        last = self.syll_at(xs[1] * 1000)
        if first is None or xs[0] * 1000 > self.offsets[first] or last is None or xs[1] * 1000 > self.offsets[last]:
            C.msgbox('Click within a syllable', parent=self)
            return self.set_instructions()
        off = self.offsets.copy()
        self.set_label(first, chr(bs[2]) if bs[2] > 3 else self.labels[first])
        off[first] = off[last]
        self.offsets = off
        if last != first:
            self.delete_sylls(last)
        self._after_edit()

    def _split(self, k, new_threshold):
        raw, fs, time, la = self.file_data()
        s = int(dsp.matlab_round(self.onsets[k] * fs / 1000))
        e = int(dsp.matlab_round(self.offsets[k] * fs / 1000))
        on, off = dsp.segment_data(la[max(s, 1) - 1:e], fs, 0, 0, new_threshold)
        if len(on) == 0:
            return
        on = on + self.onsets[k]
        off = off + self.onsets[k]
        offs = self.offsets.copy()
        offs[k] = off[0]
        self.offsets = offs
        lab = self.labels[k] if k < len(self.labels) else '0'
        for a, b in zip(on[1:], off[1:]):
            self.append_syll(a, b, lab)

    def SplitSyllButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: First click within the syllable that needs to be split and then enter the threshold that has to be used to split the syllable. Type q to quit')
        xs, ys, bs = self.ginput(1)
        if not xs:
            return self.set_instructions()
        thr = C.inputdlg_float('Enter the amplitude threshold for splitting the syllable', 'Syllable threshold', parent=self)
        if bs[0] != ord('q'):
            k = self.within_syll(xs[0] * 1000)
            if k is None:
                C.msgbox('Click inside a syllable', parent=self)
            else:
                self._split(k, thr)
                self.replot(keep_zoom=True)
        self.set_instructions()

    def EditSyllLabelButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: First click within the syllable that needs to be changed and then type the new syllable label')
        xs, ys, bs = self.ginput(2)
        if len(xs) < 2:
            return self.set_instructions()
        k = self.within_syll(xs[0] * 1000)
        if k is None:
            C.msgbox('Click within a syllable', parent=self)
        else:
            self.set_label(k, chr(bs[1]) if bs[1] > 3 else '0')
            self.replot(keep_zoom=True)
        self.set_instructions()

    def ReturnEditedSyllablesButton_Callback(self):
        from .main_window import MainWindow
        main = MainWindow.instance
        if main is None:
            return
        A = main.ASSL
        A.SyllLabels = [str(l) for l in self.R.SyllLabels]
        A.SyllOnsets = [np.asarray(o, dtype=float).copy() for o in self.R.SyllOnsets]
        A.SyllOffsets = [np.asarray(o, dtype=float).copy() for o in self.R.SyllOffsets]
        if self.R.Threshold is not None:
            A.Threshold = [np.asarray(t, dtype=float).copy() for t in self.R.Threshold]
        C.msgbox('Returned edit syllable details to Auto Song Segment Label', parent=self)

    def DeleteMultipleSyllButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: Left click within syllables that needs to be deleted and right click when done deleting')
        while True:
            xs, ys, bs = self.ginput(1)
            if not bs or bs[0] == 3:
                break
            k = self.within_syll(xs[0] * 1000)
            if k is None:
                print('Click within a syllable')
            else:
                self.delete_sylls(k)
                self.replot(keep_zoom=True)
        self.set_instructions()

    def AddMultipleSyllablesButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: First click within the axes and then type a common label for all new syllables')
        xs, ys, bs = self.ginput(2)
        if len(bs) < 2:
            return self.set_instructions()
        new_label = chr(bs[1]) if bs[1] > 3 else '0'
        thr = C.inputdlg_float('Enter the amplitude threshold for segmenting new syllable', 'Syllable threshold', parent=self)
        while True:
            self.set_instructions('Instructions: Left click within individual syllables that need to be added; right click when done')
            xs, ys, bs = self.ginput(1)
            if not bs or bs[0] == 3:
                break
            x = xs[0] * 1000
            k = self.syll_at(x)
            if k is not None and x <= self.offsets[k]:
                C.msgbox('Click outside a syllable', parent=self)
                continue
            start, end = self._new_syll_bounds(x, thr, clamp=False)
            if start is None or end is None:
                continue
            self.append_syll(start, end, new_label)
            self.replot(keep_zoom=True)
        self.set_instructions()

    def DeleteSyllsWithinLimitsButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: Left click to specify the left limit; right click to specify the right limit and then hit enter. Type q to quit at any time without deleting')
        lim = self.pick_limits()
        if lim is not None:
            idx = np.nonzero((self.onsets >= lim[0]) & (self.onsets <= lim[1]))[0]
            self.delete_sylls(idx)
            self.replot(keep_zoom=True)
        self.set_instructions()

    def ChangeSpecificLabelsWithinLimitsButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: Left click to specify the left limit; right click to specify the right limit and then hit enter. You will then be asked for the original and new labels. Type q to quit at any time without changing')
        lim = self.pick_limits()
        if lim is not None:
            orig = C.inputdlg('Type the syllable label that needs to be changed', 'Original syllable label', parent=self)
            new = C.inputdlg('Type the new syllable label', 'New syllable label', parent=self)
            if orig and new:
                lab = list(self.labels)
                for k in np.nonzero((self.onsets >= lim[0]) & (self.onsets <= lim[1]))[0]:
                    if k < len(lab) and lab[k] == orig[0]:
                        lab[k] = new[0]
                self.labels = lab
                self.replot(keep_zoom=True)
        self.set_instructions()

    def UndoPreviousButton_Callback(self):
        # Empty in the MATLAB GUI although the previous state was stored;
        # here it restores the state saved before the last edit.
        self.undo()

    def ResegmentButton_Callback(self):
        R = self.R
        self.set_instructions('Instructions: Enter the new threshold')
        up = C.inputdlg_float('Enter the UPPER amplitude threshold for segmenting new syllable', 'Syllable threshold', parent=self)
        lo = C.inputdlg_float('Enter the LOWER amplitude threshold for segmenting new syllable', 'Syllable threshold', parent=self)
        self.save_undo()
        R.Threshold[self.F] = np.array([up, lo])
        raw, fs, time, la = self.file_data()
        on, off = dsp.segment_data_aronov_fee(la, fs, R.MinInt, R.MinDur, R.Threshold[self.F])
        self.onsets, self.offsets = on, off
        self.labels = '0' * len(on)
        print(' Detected %d syllables for %s' % (len(on), R.FileName[self.F]))
        self.replot(keep_zoom=True)
        self.set_instructions()

    def ChangeMultSyllLabels_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: First click within the axes and then type a common label for all new syllables')
        xs, ys, bs = self.ginput(2)
        if len(bs) < 2:
            return self.set_instructions()
        new_label = chr(bs[1]) if bs[1] > 3 else '0'
        while True:
            self.set_instructions('Instructions: Left click within individual syllables whose label needs to be changed; right click when done')
            xs, ys, bs = self.ginput(1)
            if not bs or bs[0] == 3:
                break
            k = self.within_syll(xs[0] * 1000)
            if k is None:
                print('Click within a syllable')
            else:
                self.set_label(k, new_label)
                self.replot(keep_zoom=True)
        self.set_instructions()

    def DeleteAllSyllButton_Callback(self):
        self.save_undo()
        self.onsets = np.zeros(0)
        self.offsets = np.zeros(0)
        self.labels = ''
        self.replot(keep_zoom=True)
        self.set_instructions()

    def ChangeAllLabelsWithinLimitsButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: Left click to specify the left limit; right click to specify the right limit and then hit enter. You will then be asked to enter the new syllable label. Type q to quit at any time without changing')
        lim = self.pick_limits()
        if lim is not None:
            new = C.inputdlg('Type the new syllable label', 'New syllable label', parent=self)
            if new:
                lab = list(self.labels.ljust(len(self.onsets), '0'))
                for k in np.nonzero((self.onsets >= lim[0]) & (self.onsets <= lim[1]))[0]:
                    lab[k] = new[0]
                self.labels = lab
                self.replot(keep_zoom=True)
        self.set_instructions()

    def AddSyllCustomBoundariesButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: Left click to specify the left boundary of the syllable, right click to specify the right boundary, then hit enter and enter the label of the new syllable. Press q to quit at any time')
        lim = self.pick_limits()
        if lim is not None:
            new = C.inputdlg('Type the new syllable label', 'New syllable label', parent=self)
            if new:
                inside = np.nonzero((self.onsets >= lim[0]) & (self.onsets <= lim[1]))[0]
                if len(inside):
                    C.msgbox('Cannot add syllable as specified boundaries already have a syllable inside them', parent=self)
                else:
                    self.append_syll(lim[0], lim[1], new[0])
                    self.replot(keep_zoom=True)
        self.set_instructions()

    def PlayPortionButton_Callback(self):
        self.set_instructions('Instructions: Left click to specify the left boundary of the syllable, right click to specify the right boundary, then hit enter. Press q to quit at any time')
        lim = self.pick_limits()
        if lim is not None:
            raw, fs, _t, _la = self.file_data()
            a = max(int(np.ceil(lim[0] * fs / 1000)), 1)
            b = int(np.floor(lim[1] * fs / 1000))
            C.soundsc(raw[a - 1:b], fs)
        self.set_instructions()

    def SplitMultipleSyllsButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: First click within the axis and then enter the threshold that has to be used to split the syllable')
        xs, ys, bs = self.ginput(1)
        if not xs:
            return self.set_instructions()
        thr = C.inputdlg_float('Enter the amplitude threshold for splitting the syllable', 'Syllable threshold', parent=self)
        while True:
            self.set_instructions('Left click on each individual syllable that needs to be split. Right click to quit')
            xs, ys, bs = self.ginput(1)
            if not bs or bs[0] == 3:
                break
            k = self.within_syll(xs[0] * 1000)
            if k is None:
                print('Click inside a syllable')
            else:
                self._split(k, thr)
                self.replot(keep_zoom=True)
        self.set_instructions()

    def LabelSyllsContinuousButton_Callback(self):
        self.save_undo()
        self.set_instructions('Instructions: Enter the syllable labels one at a time. The syllable currently being labelled will be shown in red. If you want to go back to a different syllable, left click within the boundaries of that syllable. Type q when you have finished entering labels')
        if len(self.onsets) == 0:
            return self.set_instructions()
        self.sync_zoom_from_axes()

        def in_view():
            Z = self.ZoomSpecAxisLimits
            return np.nonzero((self.onsets >= Z[0] * 1000) & (self.onsets <= Z[1] * 1000))[0]

        cur = in_view()
        guard = 0
        while len(cur) == 0 and guard < 1000:
            if self.ZoomSpecAxisLimits[0] <= 0.5:
                self.NextTimeButton_Callback()
            else:
                self.PrevTimeButton_Callback()
            cur = in_view()
            guard += 1
        if len(cur) == 0:
            return self.set_instructions()
        cur = int(cur[0])
        self.labels = self.labels.ljust(len(self.onsets), '0')
        self.plot_labels(cur)
        while True:
            xs, ys, bs = self.ginput(1)
            if not bs:
                continue
            b = bs[0]
            if b == ord('q'):
                break
            if b <= 3:
                view = in_view()
                if len(view):
                    cur = int(view[np.argmin(np.abs(self.onsets[view] - xs[0] * 1000))])
                self.plot_labels(cur)
            else:
                self.set_label(cur, chr(b))
                cur += 1
                view = in_view()
                if cur > len(self.labels) - 1:
                    cur -= 1
                elif len(view) and cur > view.max():
                    if cur != len(self.labels) - 1:
                        self.NextTimeButton_Callback()
                self.plot_labels(cur)
        self.plot_labels(-1)
        self.set_instructions()

    def ScaleBarToggle_Callback(self):
        if self.ScaleBarToggleValue == 1:
            self.ScaleBarToggle.setText('Mark Long Intervals OFF')
            self.ScaleBarToggleValue = 0
        else:
            self.ScaleBarToggle.setText('Mark Long Intervals ON')
            self.ScaleBarToggleValue = 1
        self.replot(keep_zoom=True)

    def LongIntervalCutoffEdit_Callback(self):
        try:
            self.LongIntervalCutoff = float(self.LongIntervalCutoffEdit.text())
        except ValueError:
            pass
