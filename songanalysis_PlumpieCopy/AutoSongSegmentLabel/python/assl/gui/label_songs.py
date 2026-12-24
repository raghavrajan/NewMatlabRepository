"""Label songs window: port of ASSLLabelSongs.m/.fig."""

import os

import numpy as np
from PyQt5 import QtCore

from .. import io as assl_io
from .. import templates as T
from . import common as C
from .review_template_matching import ReviewTemplateMatchingWindow


class LabelSongsWindow(ReviewTemplateMatchingWindow):
    TITLE = 'ASSLLabelSongs'

    def __init__(self, ASSL, parent=None):
        C.Window.__init__(self, self.TITLE, size_chars=(141.5, 54.93), parent=parent)
        self._init_review(ASSL)
        self._build()
        self._opening()

    def _build(self):
        B = C.button
        p2 = self.place(C.Panel('Spectrograms, amplitude plots'), [0.02, 0.0221, 0.9223, 0.6255])
        self.ReviewSpecAxis = C.place_axes(p2, [0.0563, 0.427, 0.92, 0.3096], margins=(2, 2, 2, 2))
        self.ReviewLabelAxis = C.place_axes(p2, [0.0563, 0.3474, 0.92, 0.0579], margins=(2, 2, 2, 2))
        self.ReviewAmplitudeAxis = C.place_axes(p2, [0.056, 0.0419, 0.92, 0.2812])
        self.ReviewSpecAxis.hide_ticks()
        self.ReviewLabelAxis.hide_ticks()
        self.InstructionsTextLabel = p2.place(C.text_label('Instructions:', QtCore.Qt.AlignLeft), [0.0385, 0.8267, 0.932, 0.1514])
        self.SongFileNameTextLabel = p2.place(C.text_label('Song filename: ', QtCore.Qt.AlignLeft), [0.0381, 0.7473, 0.70, 0.0494])
        self.toolbar = C.NavigationToolbar2QT(self.ReviewAmplitudeAxis, self)
        self.toolbar.setIconSize(QtCore.QSize(16, 16))
        p2.place(self.toolbar, [0.74, 0.745, 0.24, 0.06])

        p4 = self.place(C.Panel('Review labelling'), [0.0224, 0.6723, 0.9199, 0.2978])
        P = p4.place
        P(B('Delete syllable', self.DeleteSyllButton_Callback), [0.0188, 0.8173, 0.1696, 0.1394])
        P(B('Delete multiple syllables', self.DeleteMultipleSyllButton_Callback), [0.2043, 0.8173, 0.2855, 0.1394])
        P(B('Delete syllables within specified limits', self.DeleteSyllsWithinLimitsButton_Callback), [0.5058, 0.8173, 0.4101, 0.1394])
        P(B('Add syllable', self.AddSyllButton_Callback), [0.0217, 0.6346, 0.1536, 0.1394])
        P(B('Add multiple syllables', self.AddMultipleSyllablesButton_Callback), [0.1913, 0.6346, 0.2478, 0.1394])
        P(B('Split syllable', self.SplitSyllButton_Callback), [0.4551, 0.6346, 0.1594, 0.1394])
        P(B('Merge syllable', self.MergeSyllButton_Callback), [0.6348, 0.6346, 0.1768, 0.1394])
        self.PrevTimeButton = P(B('Previous 3 sec', self.PrevTimeButton_Callback), [0.0188, 0.4519, 0.171, 0.1394])
        self.NextTimeButton = P(B('Next 3 sec', self.NextTimeButton_Callback), [0.2101, 0.4519, 0.1362, 0.1394])
        P(C.text_label('Time step (sec)'), [0.3667, 0.4712, 0.1783, 0.101])
        self.TimeStepEdit = P(C.edit('3', self.TimeStepEdit_Callback), [0.5652, 0.4519, 0.0507, 0.1394])
        P(B('Insert Syllable Labels', self.EditSyllLabelButton_Callback), [0.6345, 0.4471, 0.2535, 0.1394])
        P(B('Jump to File #', self.JumpFileButton_Callback), [0.0203, 0.2644, 0.1667, 0.1394])
        P(B('Previous File', self.PrevFileButton_Callback), [0.2072, 0.2644, 0.1565, 0.1394])
        P(B('Next File', self.NextFileButton_Callback), [0.3841, 0.2644, 0.1246, 0.1394])
        P(B('Make all syllable templates', self.MakeAllSyllTemplatesButton_Callback), [0.529, 0.2644, 0.3604, 0.1394])
        P(B('Make templates for specific sequence', self.MakeSpecificSeqTemplatesButton_Callback), [0.0232, 0.0721, 0.3604, 0.1394])

    def _opening(self):
        self.ScaleBarToggleValue = 0      # no long-interval marking in this window
        self.LoResHiRes = 1               # ASSLReviewPlotData (high resolution)
        self.F = 0
        self.update_filename_label()
        self.plot_review()
        self.reset_zoom()
        self.TimeStep = float(self.TimeStepEdit.text())

    # "Insert Syllable Labels" = continuous labelling
    def EditSyllLabelButton_Callback(self):
        self.LabelSyllsContinuousButton_Callback()

    def MakeAllSyllTemplatesButton_Callback(self):
        R, F = self.R, self.F
        print('Writing note file ...')
        assl_io.save_note_file(R.note_file(F), self.onsets, self.offsets, self.labels,
                               R.Threshold[F], R.FFTWinSizeSegmenting, R.MinInt, R.MinDur)
        out_dir = C.uigetdir(self, 'Choose the directory for the template file', os.getcwd())
        if not out_dir:
            return
        time_stretch = np.arange(-6, 11, 2)
        print('Writing templates ...')
        raw, fs, _t, _la = self.file_data()
        T.make_all_syllable_templates(raw, fs, R.FileName[F], out_dir, 0, time_stretch, [0], '',
                                      self.labels, self.onsets, self.offsets)
        # Summary figure of one example of each syllable (SyllableTemplates.png)
        uniq = sorted(set(self.labels))
        song = []
        label_times = []
        boxes = []
        n = 0
        for lab in uniq:
            idx = [k for k, c in enumerate(self.labels) if c == lab]
            k = idx[min(3, len(idx)) - 1]
            on = self.onsets[k] - 15
            off = self.offsets[k] + 15
            seg = raw[max(int(round(on * fs / 1000)), 1) - 1:int(round(off * fs / 1000))]
            label_times.append((len(seg) / 5 + n) / fs)
            boxes.append((n / fs + 0.015, (n + len(seg)) / fs - 0.015))
            song.append(seg)
            n += len(seg)
        song = np.concatenate(song) if song else np.zeros(1)
        self._template_summary_png(os.path.join(out_dir, 'SyllableTemplates.png'), song, fs,
                                   label_times, uniq, boxes)

    @staticmethod
    def _template_summary_png(path, song, fs, label_times, labels, boxes):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from .. import dsp
        fig = Figure(figsize=(3.25, 1.5), facecolor='w')
        FigureCanvasAgg(fig)
        ax = fig.add_axes([0.01, 0.01, 0.98, 0.98])
        idx, freq = dsp.spectrogram_idx(song, fs, 0.99)
        t = (np.arange(1, len(song) + 1)) / fs
        ax.imshow(idx, extent=[t[0], t[-1], freq[0], freq[-1]], origin='lower', aspect='auto',
                  cmap=C.spect_cmap(-55, 0, 2), vmin=0.5, vmax=100.5, interpolation='nearest')
        ax.set_ylim(300, 8000)
        for lt, lab in zip(label_times, labels):
            ax.text(lt, 7500, lab, color='b', fontsize=16, fontweight='bold')
        for a, b in boxes:
            ax.plot([a, a, b, b], [0, 7900, 7900, 0], 'b', lw=2)
        ax.set_axis_off()
        fig.savefig(path, dpi=100)

    def MakeSpecificSeqTemplatesButton_Callback(self):
        R, F = self.R, self.F
        out_dir = C.uigetdir(self, 'Choose the directory for the template file', os.getcwd())
        if not out_dir:
            return
        seq = C.inputdlg('Type the sequence for which templates need to be made', 'Sequence selection', parent=self)
        if not seq:
            return
        print('Writing templates ...')
        raw, fs, _t, _la = self.file_data()
        T.make_specific_sequence_templates(raw, fs, R.FileName[F], out_dir, 0, seq,
                                           np.arange(-6, 11, 2), [0], self.labels, self.onsets, self.offsets)
