"""Main window: port of AutoSongSegmentLabel.m / AutoSongSegmentLabel.fig."""

import os
import subprocess

import numpy as np
import scipy.io as sio
from PyQt5 import QtCore, QtWidgets

from .. import dsp, features
from .. import io as assl_io
from ..state import ASSLData
from . import common as C


def plot_data(spec, amp, raw, fs, time, logamp, threshold=None, onsets=None, offsets=None,
              labels=None, time_range=None):
    """Port of ASSLPlotData.m. Returns (SpecAxisLimits, AmpAxisLimits)."""
    spec.clear()
    t_start = time[0] - 1 / fs if len(time) else 0.0   # PlotSpectrogramInAxis time starts at 0
    if time_range is not None:
        s = np.nonzero(time <= time_range[0])[0][-1]
        e = np.nonzero(time <= time_range[1])[0][-1]
        C.plot_spectrogram(spec, raw[s:e + 1], fs, s / fs, 'hi')
        time = time[s:e + 1]
        logamp = logamp[s:e + 1]
    else:
        C.plot_spectrogram(spec, raw, fs, t_start, 'hi')
    ax = spec.ax
    if onsets is not None and len(onsets):
        on = np.asarray(onsets) / 1000
        off = np.asarray(offsets) / 1000
        for a, b in zip(on, off):
            ax.plot([a, a, b, b], [300, 7000, 7000, 300], 'b', lw=0.8)
        if labels is not None:
            for a, lab in zip(on, labels):
                ax.text(a, 7500, lab, color='b', clip_on=True)
    spec_lim = [time[0], time[-1], 300, 8000]
    ax.set_xlim(spec_lim[0], spec_lim[1])
    ax.set_ylim(300, 8000)
    spec.draw_idle()

    amp.clear()
    a = amp.ax
    a.plot(time, logamp, 'k', lw=0.6)
    if threshold is not None:
        for th in np.atleast_1d(threshold):
            a.plot([time[0], time[-1]], [th, th], 'r--', lw=0.8)
    a.set_xlabel('Time (sec)', fontsize=9)
    a.set_ylabel('Amplitude (V)', fontsize=9)
    fin = logamp[np.isfinite(logamp)]
    lo, hi = (fin.min(), fin.max()) if fin.size else (0, 1)
    amp_lim = [time[0], time[-1], lo, hi]
    a.set_xlim(amp_lim[0], amp_lim[1])
    a.set_ylim(lo, hi)
    if onsets is not None and len(onsets):
        for x0, x1 in zip(np.asarray(onsets) / 1000, np.asarray(offsets) / 1000):
            a.plot([x0, x0, x1, x1], [lo, hi, hi, lo], 'b', lw=0.8)
    amp.draw_idle()
    return spec_lim, amp_lim


class MainWindow(C.Window):
    """AutoSongSegmentLabel main window."""

    instance = None   # lets sub-windows find the main window (findobj Name)
    NO_RAW_FEATURES = {'Duration', 'EntropyVariance', 'RMSAmplitude', 'FirstHalfFM', 'SecondHalfFM',
                       'FirstHalfPG', 'SecondHalfPG', 'SDMeanFreq', 'RisingSlope', 'FallingSlope'}

    def __init__(self):
        super().__init__('AutoSongSegmentLabel', size_norm=(0.7719, 0.6991))
        MainWindow.instance = self
        self.ASSL = ASSLData()
        self.children_windows = []
        self._build()
        self._opening()

    # ------------------------------------------------------------------
    # Layout (from AutoSongSegmentLabel.fig)
    # ------------------------------------------------------------------
    def _build(self):
        B = C.button
        # Load Files panel
        p1 = self.place(C.Panel('Load Files'), [0.0169, 0.7086, 0.1997, 0.2649])
        bg = p1.place(C.Panel('File Type'), [0.0274, 0.3602, 0.4726, 0.6344])
        self.FileTypeGroup = QtWidgets.QButtonGroup(self)
        self.OKrankFileButton = bg.place(QtWidgets.QRadioButton('OKrank file'), [0.0448, 0.7183, 0.903, 0.2472])
        self.ObsFileButton = bg.place(QtWidgets.QRadioButton('Observer file'), [0.0373, 0.4769, 0.9254, 0.2501])
        self.WavFileButton = bg.place(QtWidgets.QRadioButton('Wav file'), [0.0373, 0.2377, 0.9328, 0.2501])
        self.IntanFileButton = bg.place(QtWidgets.QRadioButton('Intan file'), [0.0373, 0.0412, 0.9328, 0.2501])
        for b, t in ((self.OKrankFileButton, 'okrank'), (self.ObsFileButton, 'obs'),
                     (self.WavFileButton, 'wav'), (self.IntanFileButton, 'intan')):
            self.FileTypeGroup.addButton(b)
            b.toggled.connect(lambda on, t=t: on and setattr(self.ASSL, 'FileType', t))
        self.LoadFilesButton = p1.place(B('Load Files', self.LoadFilesButton_Callback), [0.0414, 0.0702, 0.9195, 0.1573])
        p1.place(C.text_label('Song Channel No'), [0.0598, 0.2451, 0.5379, 0.0908])
        self.SongChanNoEdit = p1.place(C.edit('1', self.SongChanNoEdit_Callback), [0.6391, 0.227, 0.308, 0.1271])
        p10 = p1.place(C.Panel('Panel'), [0.5205, 0.4785, 0.4452, 0.4839])
        self.ModeGroup = QtWidgets.QButtonGroup(self)
        self.SingleFileButton = p10.place(QtWidgets.QRadioButton('Single file'), [0.0159, 0.53, 0.9603, 0.3333])
        self.FileListButton = p10.place(QtWidgets.QRadioButton('File List'), [0.0159, 0.1311, 0.9603, 0.3333])
        self.ModeGroup.addButton(self.SingleFileButton)
        self.ModeGroup.addButton(self.FileListButton)
        self.SingleFileButton.toggled.connect(lambda on: on and setattr(self.ASSL, 'InputFileMode', 'single'))
        self.FileListButton.toggled.connect(lambda on: on and setattr(self.ASSL, 'InputFileMode', 'multiple'))

        # Syllable Detection panel
        p3 = self.place(C.Panel('Syllable Detection'), [0.0169, 0.0371, 0.1997, 0.6583])
        L = lambda t, pos: p3.place(C.text_label(t), pos)
        E = lambda v, cb, pos: p3.place(C.edit(v, cb), pos)
        L('FFT Window size (ms)', [0.0366, 0.9526, 0.5385, 0.0337])
        self.FFTWinSizeSegmentingEdit = E('5', self.FFTWinSizeSegmentingEdit_Callback, [0.6918, 0.9543, 0.2603, 0.0353])
        L('FFT Window Overlap (Segmenting)', [0.044, 0.8614, 0.6593, 0.0615])
        self.FFTWinOverlapSegmentingEdit = E('0.9', self.FFTWinOverlapSegmentingEdit_Callback, [0.6884, 0.8753, 0.2671, 0.0353])
        L('Min inter-syll interval (ms)', [0.044, 0.8059, 0.6557, 0.0337])
        self.MinIntEdit = E('5', self.MinIntEdit_Callback, [0.6884, 0.8108, 0.2671, 0.0353])
        L('Min syll duration (ms)', [0.0403, 0.7424, 0.6667, 0.0337])
        self.MinSyllDurEdit = E('10', self.MinSyllDurEdit_Callback, [0.6884, 0.7464, 0.2671, 0.0353])
        L('FFT Window size (ms)', [0.0366, 0.6928, 0.5385, 0.0337])
        self.FFTWinSizeTempMatchEdit = E('8', self.FFTWinSizeTempMatchEdit_Callback, [0.6918, 0.6944, 0.2603, 0.0353])
        L('FFT Window Overlap (Template matching)', [0.033, 0.6234, 0.6007, 0.0595])
        self.FFTWinOverlapTempMatchEdit = E('0.5', self.FFTWinOverlapTempMatchEdit_Callback, [0.6884, 0.6362, 0.2671, 0.0353])
        L('High Pass Filter cut-off', [0.0342, 0.5863, 0.5993, 0.0312])
        self.HiPassCutOffEdit = E('1000', self.HiPassCutOffEdit_Callback, [0.6918, 0.5863, 0.2671, 0.0353])
        L('Low Pass Filter cut-off', [0.0342, 0.5405, 0.5993, 0.0312])
        self.LoPassCutOffEdit = E('4000', self.LoPassCutOffEdit_Callback, [0.6918, 0.5405, 0.2671, 0.0353])
        L('Upper Threshold', [0.0308, 0.4864, 0.5993, 0.0312])
        self.UpperThresholdEdit = E('-30', self.UpperThresholdEdit_Callback, [0.6884, 0.4864, 0.2671, 0.0353])
        L('Lower Threshold', [0.0308, 0.4407, 0.5993, 0.0312])
        self.LowerThresholdEdit = E('-36', self.LowerThresholdEdit_Callback, [0.6884, 0.4407, 0.2671, 0.0353])
        p3.place(B('Segment Songs (Aronov, Fee)', self.SegementSongsAronovFeeButton_Callback), [0.0479, 0.3447, 0.9144, 0.052])
        p3.place(B('Delete Note Files', self.DeleteNoteFilesButton_Callback), [0.0479, 0.274, 0.9144, 0.052])
        p3.place(B('Pick bouts', self.PickBoutsButton_Callback), [0.0479, 0.203, 0.9144, 0.052])
        p3.place(B('Label Songs', self.LabelSongsButton_Callback), [0.0514, 0.1364, 0.9144, 0.052])

        # Features panel
        p5 = self.place(C.Panel('Features'), [0.6478, 0.5391, 0.2706, 0.4305])
        p5.place(B('Calculate Features', self.CalculateFeaturesButton_Callback), [0.0579, 0.8007, 0.4358, 0.1144])
        p5.place(B('Save feature values', self.SaveFeatValsButton_Callback), [0.0579, 0.6438, 0.4358, 0.1144])
        p5.place(B('Delete feature value files', self.DelFeatValueFilesButton_Callback), [0.0579, 0.4935, 0.4358, 0.1144])
        p5.place(B('Plot Features', self.PlotFeaturesButton_Callback), [0.0579, 0.3562, 0.4358, 0.1144])
        p5.place(B('Analyze syllables', self.AnalyzeSyllablesButton_Callback), [0.0579, 0.2059, 0.4358, 0.1144])
        p5.place(B('Choose boundaries for FF', self.ChooseSyllFFBoundariesButton_Callback), [0.0479, 0.0654, 0.4559, 0.1144])
        p5.place(C.text_label('Features to be used'), [0.5202, 0.9092, 0.4367, 0.0498])
        self.ToBeUsedFeaturesListBox = p5.place(C.listbox(), [0.5214, 0.0621, 0.4358, 0.8497])

        # Template Matching panel
        p6 = self.place(C.Panel('Template Matching'), [0.6478, 0.2813, 0.2692, 0.2515])
        p6.place(B('Set template file directory', self.SetTemplateDirButton_Callback), [0.0329, 0.7495, 0.45, 0.185])
        p6.place(B('Load templates', self.LoadTemplatesButton_Callback), [0.0354, 0.5313, 0.45, 0.185])
        p6.place(B('Do template matching', self.DoTemplateMatchingButton_Callback), [0.0329, 0.306, 0.4506, 0.185])
        p6.place(B('Show results', self.ShowResultsButton_Callback), [0.5873, 0.7531, 0.3772, 0.185])
        p6.place(B('Review labelling', self.ReviewLabelsPushButton_Callback), [0.5823, 0.5306, 0.3772, 0.185])
        p6.place(B('Fix syllable boundaries', self.FixSyllBoundariesButton_Callback), [0.5823, 0.3118, 0.3772, 0.185])
        p6.place(B('Review Labelling with Subtraction', self.ReviewLabellingwSubtractionButton_Callback), [0.0354, 0.0863, 0.5772, 0.1827])

        # Results - Output panel
        p7 = self.place(C.Panel('Results - Output'), [0.6471, 0.0012, 0.2672, 0.2848])
        p7.place(B('Write syllable data to notes files', self.WriteNoteFilesButton_Callback), [0.0785, 0.8784, 0.8802, 0.1061])
        p7.place(B('Write adjusted syllable data to notes files', self.WriteAdjustedNoteFilesButton_Callback), [0.0785, 0.7691, 0.8802, 0.1061])
        p7.place(B('Load Data', self.LoadDataButton_Callback), [0.0785, 0.6461, 0.8802, 0.1061])
        p7.place(B('Write Log File', self.WriteLogFileButton_Callback), [0.0785, 0.5296, 0.8802, 0.1061])
        self.SaveDataButton = p7.place(B('Save data', self.SaveDataButton_Callback, enabled=False), [0.0765, 0.4016, 0.8801, 0.1056])
        p7.place(B('Save Onsets, offsets as text file', self.SaveExcelButton_Callback), [0.0842, 0.2809, 0.8801, 0.1056])
        p7.place(B('Save syllable transitions as text file', self.SaveSyllTransButton_Callback), [0.0842, 0.1452, 0.8801, 0.1056])
        p7.place(B('Generate Summary Report', self.GenerateSummaryButton_Callback), [0.0816, 0.0344, 0.8801, 0.1056])

        # Clustering panel
        p9 = self.place(C.Panel('Clustering Syllables based on features'), [0.2254, 0.106, 0.4143, 0.0927])
        self.ClusterKlustakwikButton = p9.place(B('Cluster using Klustakwik', self.ClusterKlustakwikButton_Callback, enabled=False), [0.0328, 0.1, 0.2918, 0.75])
        p9.place(B('Set KlustaKwik Executable', self.SetKlustaKwikExecButton_Callback), [0.3492, 0.1, 0.2934, 0.75])
        p9.place(B('Review Individual Syllables', self.ReviewIndividualSyllButton_Callback), [0.6787, 0.1, 0.2934, 0.75])

        # Graphs panel
        p8 = self.place(C.Panel('Graphs panel'), [0.2254, 0.204, 0.413, 0.7616])
        self.ASSLSpecAxis = C.place_axes(p8, [0.1003, 0.6125, 0.8306, 0.2946], margins=(4, 4, 4, 4))
        self.ASSLSpecAxis.hide_ticks()
        self.ASSLAmpAxis = C.place_axes(p8, [0.1003, 0.2018, 0.8306, 0.3429])
        self.ASSLAmpToolbar = C.NavigationToolbar2QT(self.ASSLAmpAxis, None)
        p8.place(B('<<', self.PrevFileButton_Callback), [0.8076, 0.9518, 0.0592, 0.0393])
        p8.place(B('>>', self.NextFileButton_Callback), [0.898, 0.9518, 0.0592, 0.0393])
        self.SongFileNameText = p8.place(C.text_label('Song File Name :', QtCore.Qt.AlignLeft), [0.0806, 0.9318, 0.72, 0.06])
        self.XOffsetSlider = p8.place(C.Slider(0, 1, 0, cb=self.XOffsetSlider_Callback), [0.0954, 0.1021, 0.8306, 0.0375])
        self.XZoomSlider = p8.place(C.Slider(0.01, 1, 1, cb=self.XZoomSlider_Callback), [0.0954, 0.0407, 0.8306, 0.0375])
        p8.place(C.text_label('Offset', QtCore.Qt.AlignLeft), [0.005, 0.1021, 0.09, 0.0375])
        p8.place(C.text_label('Zoom', QtCore.Qt.AlignLeft), [0.005, 0.0407, 0.09, 0.0375])

    def _opening(self):
        """AutoSongSegmentLabel_OpeningFcn."""
        A = self.ASSL
        A.FileType = 'okrank'
        self.OKrankFileButton.setChecked(True)
        A.InputFileMode = 'single'
        self.SingleFileButton.setChecked(True)
        A.FileIndex = 0
        A.SongChanNo = float(self.SongChanNoEdit.text())
        A.FFTWinSizeSegmenting = float(self.FFTWinSizeSegmentingEdit.text())
        A.FFTWinOverlapSegmenting = float(self.FFTWinOverlapSegmentingEdit.text())
        A.MinInt = float(self.MinIntEdit.text())
        A.MinDur = float(self.MinSyllDurEdit.text())
        A.FFTWinOverlapTempMatch = float(self.FFTWinOverlapTempMatchEdit.text())
        A.FFTWinSizeTempMatch = float(self.FFTWinSizeTempMatchEdit.text())
        A.AutoThreshold = 0
        A.FixedThreshold = np.array([float(self.UpperThresholdEdit.text()), float(self.LowerThresholdEdit.text())])
        A.LoPassCutOff = float(self.LoPassCutOffEdit.text())
        A.HiPassCutOff = float(self.HiPassCutOffEdit.text())
        flist = os.path.join(os.path.dirname(os.path.dirname(__file__)), 'data', 'ASSLFeatureList.txt')
        A.ToBeUsedFeatures = assl_io.read_file_list(flist)
        self.ToBeUsedFeaturesListBox.clear()
        self.ToBeUsedFeaturesListBox.addItems(A.ToBeUsedFeatures)
        A.StartDir = os.getcwd()

    # ------------------------------------------------------------------
    # helpers
    # ------------------------------------------------------------------
    def _replot(self, include_labels=True):
        A = self.ASSL
        i = A.FileIndex
        raw, fs = A.get_raw(i)
        time = np.arange(1, len(raw) + 1) / fs
        la = A.log_amplitude(raw, fs)
        kw = {}
        if A.SyllOnsets is not None and i < len(A.SyllOnsets):
            kw = dict(threshold=A.Threshold[i], onsets=A.SyllOnsets[i], offsets=A.SyllOffsets[i])
            if include_labels and A.SyllLabels is not None:
                kw['labels'] = A.SyllLabels[i]
        A.SpecAxisLimits, A.AmpAxisLimits = plot_data(self.ASSLSpecAxis, self.ASSLAmpAxis, raw, fs, time, la, **kw)
        self.XOffsetSlider.setRangeFloat(time[0], time[-1])
        self.XOffsetSlider.setFloatValue(time[0])
        self.XZoomSlider.setRangeFloat(0.01, time[-1])
        self.XZoomSlider.setFloatValue(time[-1])
        A.XOffset = self.XOffsetSlider.floatValue()
        A.XZoom = self.XZoomSlider.floatValue()
        return raw, fs, time

    def _need_files(self):
        if not self.ASSL.FileName:
            C.msgbox('Load files first', parent=self)
            return False
        return True

    def _set_label(self):
        A = self.ASSL
        self.SongFileNameText.setText('Song File Name : ' + os.path.join(A.FileDir[A.FileIndex], A.FileName[A.FileIndex]))

    def _load_existing_note(self, i):
        """Load an existing .not.mat into the per-file lists. Returns True if loaded."""
        A = self.ASSL
        nf = A.note_file(i)
        if not os.path.exists(nf):
            return False
        T = assl_io.load_note_file(nf)
        A.SyllOnsets[i] = T['onsets']
        A.SyllOffsets[i] = T['offsets']
        A.SyllLabels[i] = T['labels']
        A.Threshold[i] = T['threshold'] if 'threshold' in T else np.array([-30.0])
        if 'FileLength' not in T:
            raw, fs = A.get_raw(i)
            A.FileDur[i] = len(raw) / fs
        return True

    # ------------------------------------------------------------------
    # Load files
    # ------------------------------------------------------------------
    def LoadFilesButton_Callback(self, navigating=False):
        A = self.ASSL
        if 'single' in A.InputFileMode:
            if not navigating:
                fn, d = C.uigetfile(self, 'Choose input file')
                if fn is None:
                    return
                A.FileName = [fn]
                A.FileDir = [d]
                A.DirName = d
                A.FileListName = ''
                A.Threshold = None
                A.SyllOnsets = None
                A.SyllOffsets = None
                A.SyllLabels = None
                A.FileDur = []
            A.FileIndex = 0
        else:
            if not navigating:
                filt = 'CSV files (*.csv)' if 'multiplefilelists' in A.InputFileMode else 'All files (*)'
                fn, d = C.uigetfile(self, 'Choose input file list', filt)
                if fn is None:
                    return
                A.FileListName, A.DirName = fn, d
                A.Threshold = None
                A.SyllOnsets = None
                A.SyllOffsets = None
                A.SyllLabels = None
                A.FileDur = []
                A.FileIndex = 0
            files = assl_io.read_file_list(os.path.join(A.DirName, A.FileListName))
            A.FileName, A.FileDir = [], []
            for f in files:
                head, tail = os.path.split(f)
                if not head:
                    A.FileDir.append(A.DirName)
                    A.FileName.append(f)
                else:
                    A.FileDir.append(head if os.path.isabs(head) else os.path.join(A.DirName, head))
                    A.FileName.append(tail)
        self._set_label()
        A.NoteFileDirName = []
        for i in range(len(A.FileName)):
            nd = os.path.join(A.FileDir[i], 'ASSLNoteFiles')
            A.NoteFileDirName.append(nd)
            os.makedirs(nd, exist_ok=True)
        self._replot()

    # ------------------------------------------------------------------
    # Syllable detection
    # ------------------------------------------------------------------
    def SegmentSongsButton_Callback(self):
        """Single-threshold segmentation (callback kept from the MATLAB code)."""
        A = self.ASSL
        if not self._need_files():
            return
        A.SyllLabels = None
        A.SyllOnsets = A.SyllOffsets = A.Threshold = None
        A.ensure_lists()
        for i in range(A.nfiles()):
            if self._load_existing_note(i):
                print('Loaded syllable data from ' + A.note_file(i))
                continue
            raw, fs = A.get_raw(i)
            A.FileDur[i] = len(raw) / fs
            la = A.log_amplitude(raw, fs)
            A.Threshold[i] = np.array(A.FixedThreshold) if A.AutoThreshold == 0 else dsp.fisher_threshold(la)
            A.SyllOnsets[i], A.SyllOffsets[i] = dsp.segment_data(la, fs, A.MinInt, A.MinDur, A.Threshold[i])
            A.SyllLabels[i] = '0' * len(A.SyllOnsets[i])
            print(' Detected %d syllables for %s' % (len(A.SyllOnsets[i]), A.FileName[i]))
        self._set_label()
        self._replot(include_labels=False)

    def SegementSongsAronovFeeButton_Callback(self):
        A = self.ASSL
        if not self._need_files():
            return
        A.SyllLabels = None
        A.SyllOnsets = None
        A.SyllOffsets = None
        A.Threshold = None
        A.ensure_lists()
        progress = QtWidgets.QProgressDialog('Segmenting files...', 'Cancel', 0, A.nfiles(), self)
        progress.setWindowModality(QtCore.Qt.WindowModal)
        for i in range(A.nfiles()):
            progress.setValue(i)
            QtWidgets.QApplication.processEvents()
            if progress.wasCanceled():
                break
            if self._load_existing_note(i):
                print(' File #%d: Loaded syllable data from %s' % (i + 1, A.note_file(i)))
                continue
            raw, fs = A.get_raw(i)
            A.FileDur[i] = len(raw) / fs
            la = A.log_amplitude(raw, fs)
            A.Threshold[i] = np.array(A.FixedThreshold, dtype=float) if A.AutoThreshold == 0 else dsp.fisher_threshold(la)
            A.SyllOnsets[i], A.SyllOffsets[i] = dsp.segment_data_aronov_fee(la, fs, A.MinInt, A.MinDur, A.Threshold[i])
            A.SyllLabels[i] = '0' * len(A.SyllOnsets[i])
            print(' File #%d: Detected %d syllables for %s' % (i + 1, len(A.SyllOnsets[i]),
                                                          os.path.join(A.FileDir[i], A.FileName[i])))
        progress.setValue(A.nfiles())
        self.SongFileNameText.setText('Song File Name : ' + A.FileName[A.FileIndex])
        self._replot(include_labels=False)

    def DeleteNoteFilesButton_Callback(self):
        A = self.ASSL
        if not self._need_files():
            return
        r = QtWidgets.QMessageBox.question(self, 'Delete note files',
                                           'Delete the .not.mat note files for all %d loaded files?' % A.nfiles())
        if r != QtWidgets.QMessageBox.Yes:
            return
        for i in range(A.nfiles()):
            try:
                os.remove(A.note_file(i))
            except OSError:
                pass
        print('Finished deleting notes files')

    # ------------------------------------------------------------------
    # Features
    # ------------------------------------------------------------------
    def _feature_files(self):
        root = self.ASSL.root_output_name()
        return dict(root=root,
                    FeatValues=root + '.FeatValues.mat',
                    RawFeatValues=root + '.RawFeatValues.mat',
                    SyllIndices=root + '.SyllIndices.mat',
                    SyllIndexLabels=root + '.SyllIndexLabels.mat')

    @staticmethod
    def _load_temp(path):
        return sio.loadmat(path, squeeze_me=True, struct_as_record=False)['Temp']

    def CalculateFeaturesButton_Callback(self):
        A = self.ASSL
        if not self._need_files():
            return
        if A.SyllOnsets is None:
            C.msgbox('Segment songs first', parent=self)
            return
        os.makedirs(os.path.join(A.StartDir, 'ASSLNoteFiles'), exist_ok=True)
        ff = self._feature_files()
        flags = []
        loaded = {}
        cell = lambda x: list(x.ravel()) if isinstance(x, np.ndarray) and x.dtype == object else [x]
        for feat in A.ToBeUsedFeatures:
            out = ff['root'] + '.' + feat + '.mat'
            raw_out = ff['root'] + '.' + feat + '.raw.mat'
            if not os.path.exists(out):
                flags.append(0)
                continue
            loaded[feat] = [assl_io.to_vec(e) for e in cell(self._load_temp(out))]
            # (The MATLAB code only exempted Duration/EntropyVariance here, so
            # features that never get a .raw.mat file prevented reloading.)
            if feat not in self.NO_RAW_FEATURES:
                if os.path.exists(raw_out):
                    loaded['Raw.' + feat] = [[assl_io.to_vec(a) for a in cell(pf)] for pf in cell(self._load_temp(raw_out))]
                    flags.append(1)
                else:
                    flags.append(0)
            else:
                flags.append(1 if os.path.exists(ff['FeatValues']) else 0)
        # Only reuse cached features if they match the current files and
        # syllables (MATLAB reused them unconditionally, which silently gave
        # wrong features if a file list name was reused or songs re-segmented).
        counts = [len(o) for o in A.SyllOnsets]
        consistent = all(len(v) == len(counts) and
                         all(len(np.atleast_1d(x)) == c for x, c in zip(v, counts))
                         for k, v in loaded.items() if not k.startswith('Raw.'))
        if flags and sum(flags) == len(A.ToBeUsedFeatures) and not consistent:
            print('Existing feature files do not match the current syllables; recalculating')
        if flags and sum(flags) == len(A.ToBeUsedFeatures) and consistent:
            for k, v in loaded.items():
                if k.startswith('Raw.'):
                    A.Raw[k[4:]] = v
                else:
                    A.Feats[k] = v
            A.FeatValues = np.atleast_2d(self._load_temp(ff['FeatValues']))
            if os.path.exists(ff['SyllIndices']):
                A.SyllIndices = np.atleast_2d(self._load_temp(ff['SyllIndices'])).astype(int)
            if os.path.exists(ff['SyllIndexLabels']):
                A.SyllIndexLabels = assl_io.labels_to_str(self._load_temp(ff['SyllIndexLabels']))
            print('Loaded calculated feature values from existing files')
            self.SaveDataButton.setEnabled(True)
            self.ClusterKlustakwikButton.setEnabled(True)
            return

        A.FeatValues = []
        A.RawFeatValues = []
        A.SyllIndices = []
        A.SyllIndexLabels = ''
        A.FeatsFs = []
        A.Feats = {f: [None] * A.nfiles() for f in A.ToBeUsedFeatures}
        A.Raw = {}
        syll_no = 0
        progress = QtWidgets.QProgressDialog('Calculating features...', 'Cancel', 0, A.nfiles(), self)
        progress.setWindowModality(QtCore.Qt.WindowModal)
        for i in range(A.nfiles()):
            progress.setValue(i)
            QtWidgets.QApplication.processEvents()
            if progress.wasCanceled():
                return
            raw, fs = A.get_raw(i)
            time = np.arange(1, len(raw) + 1) / fs
            feats, rawfeats, feats_fs = features.sap_feats_split_sylls(
                raw, time, fs, A.SyllOnsets[i] / 1000, A.SyllOffsets[i] / 1000)
            n = len(A.SyllOnsets[i])
            cols, rawcols = [], []
            for f in A.ToBeUsedFeatures:
                A.Feats[f][i] = np.asarray(feats[f], dtype=float)
                cols.append(A.Feats[f][i])
                if f in rawfeats:
                    A.Raw.setdefault(f, [None] * A.nfiles())[i] = rawfeats[f]
                    rawcols.append(rawfeats[f])
            if n:
                A.FeatValues.append(np.column_stack(cols))
                A.RawFeatValues.extend([list(r) for r in zip(*rawcols)])
                A.SyllIndices.append(np.column_stack([np.full(n, i + 1), np.arange(1, n + 1),
                                                      np.arange(1, n + 1) + syll_no]))
            A.FeatsFs.append(feats_fs)
            if A.SyllLabels is not None:
                A.SyllIndexLabels += A.SyllLabels[i]
            syll_no += n
            if (i + 1) % 5 == 0:
                print('%i>' % (i + 1), end='', flush=True)
        progress.setValue(A.nfiles())
        nfeat = len(A.ToBeUsedFeatures)
        A.FeatValues = np.vstack(A.FeatValues) if A.FeatValues else np.zeros((0, nfeat))
        A.SyllIndices = np.vstack(A.SyllIndices).astype(int) if A.SyllIndices else np.zeros((0, 3), dtype=int)
        print()
        self.SaveDataButton.setEnabled(True)
        self.ClusterKlustakwikButton.setEnabled(True)
        print('Finished calculating features')

    def SaveFeatValsButton_Callback(self):
        A = self.ASSL
        if A.FeatValues is None:
            C.msgbox('Calculate features first', parent=self)
            return
        ff = self._feature_files()
        os.makedirs(os.path.dirname(ff['root']), exist_ok=True)

        def cell(lst, conv):
            arr = np.empty((1, len(lst)), dtype=object)
            for k, v in enumerate(lst):
                arr[0, k] = conv(v) if v is not None else np.zeros((0, 0))
            return arr

        sio.savemat(ff['FeatValues'], {'Temp': np.asarray(A.FeatValues, dtype=float)})
        rv = A.RawFeatValues or []
        rv_cell = np.empty((len(rv), len(rv[0]) if rv else 0), dtype=object)
        for r, row in enumerate(rv):
            for c, v in enumerate(row):
                rv_cell[r, c] = np.asarray(v, dtype=float).reshape(-1, 1)
        sio.savemat(ff['RawFeatValues'], {'Temp': rv_cell})
        sio.savemat(ff['SyllIndices'], {'Temp': np.asarray(A.SyllIndices, dtype=float)})
        sio.savemat(ff['SyllIndexLabels'], {'Temp': np.array(A.SyllIndexLabels or '').reshape(-1, 1) if A.SyllIndexLabels else np.zeros((0, 0))})
        for f in A.ToBeUsedFeatures:
            if f not in self.NO_RAW_FEATURES and f in A.Raw:
                sio.savemat(ff['root'] + '.' + f + '.raw.mat',
                            {'Temp': cell(A.Raw[f], lambda per: cell(per, lambda a: np.asarray(a if a is not None else [], dtype=float).reshape(-1, 1)))})
            sio.savemat(ff['root'] + '.' + f + '.mat',
                        {'Temp': cell(A.Feats[f], lambda a: np.asarray(a, dtype=float).reshape(1, -1))})
        print('Finished saving feature value files')

    def DelFeatValueFilesButton_Callback(self):
        A = self.ASSL
        if not self._need_files():
            return
        ff = self._feature_files()
        for f in A.ToBeUsedFeatures:
            for p in (ff['root'] + '.' + f + '.mat', ff['FeatValues'], ff['RawFeatValues'],
                      ff['SyllIndices'], ff['SyllIndexLabels'], ff['root'] + '.' + f + '.raw.mat'):
                try:
                    os.remove(p)
                except OSError:
                    pass
        self.ClusterKlustakwikButton.setEnabled(False)
        print('Finished deleting feature value files')

    def PlotFeaturesButton_Callback(self):
        if self.ASSL.FeatValues is None:
            C.msgbox('Calculate features first', parent=self)
            return
        from .plot_features import PlotFeaturesWindow
        self._open(PlotFeaturesWindow(self.ASSL.FeatValues, list(self.ASSL.ToBeUsedFeatures), self.ASSL))

    def AnalyzeSyllablesButton_Callback(self):
        from .analyze_syllables import AnalyzeSyllablesWindow
        self._open(AnalyzeSyllablesWindow(self.ASSL.copy()))

    def ChooseSyllFFBoundariesButton_Callback(self):
        from .choose_ff import ChooseSyllFFBoundariesWindow
        self._open(ChooseSyllFFBoundariesWindow(self.ASSL.copy()))

    # ------------------------------------------------------------------
    # Template matching
    # ------------------------------------------------------------------
    def SetTemplateDirButton_Callback(self):
        d = C.uigetdir(self, 'Choose the directory with the template files', os.getcwd())
        if d:
            self.ASSL.TemplateDir = d

    def LoadTemplatesButton_Callback(self):
        fn, d = C.uigetfile(self, 'Choose input file', 'Template files (*.mat);;All files (*)',
                            self.ASSL.TemplateDir or '')
        if fn is None:
            return
        self.ASSL.TemplateFileName, self.ASSL.TemplateDir = fn, d
        self.ASSL.Templates = [assl_io.load_syllable_templates(os.path.join(d, fn))]
        print('Finished loading %d templates' % len(self.ASSL.Templates[0]))

    def DoTemplateMatchingButton_Callback(self):
        A = self.ASSL
        if not self._need_files() or A.SyllOnsets is None:
            C.msgbox('Load and segment files first', parent=self)
            return
        if not A.Templates:
            C.msgbox('Load templates first', parent=self)
            return
        templates = A.Templates[0]
        A.StretchValues = np.array([-3, 0, 3])
        A.SyllableTemplateMatches = [None] * A.nfiles()
        progress = QtWidgets.QProgressDialog('Template matching...', 'Cancel', 0, A.nfiles(), self)
        progress.setWindowModality(QtCore.Qt.WindowModal)
        for i in range(A.nfiles()):
            progress.setValue(i)
            QtWidgets.QApplication.processEvents()
            if progress.wasCanceled():
                break
            if len(A.SyllOnsets[i]) == 0:
                A.SyllLabels[i] = ''
                continue
            nf = A.note_file(i)
            if os.path.exists(nf):
                T = assl_io.load_note_file(nf)
                if int(np.asarray(T.get('template_match', 0)).ravel()[0] if np.size(T.get('template_match', 0)) else 0) == 1:
                    print('%d:%s: Already done' % (i + 1, A.FileName[i]))
                    continue
            print('%d:%s:' % (i + 1, A.FileName[i]), end='', flush=True)
            raw, fs = A.get_raw(i)
            pre, post = 0.5, 0.5
            onsets = list(A.SyllOnsets[i])
            offsets = list(A.SyllOffsets[i])
            labels = list(A.SyllLabels[i]) if A.SyllLabels[i] else ['0'] * len(onsets)
            matches = np.zeros((len(onsets), len(templates)))
            for j in range(len(onsets)):
                onset_idx = int(dsp.matlab_round(onsets[j] / 1000 * fs))
                w0 = onset_idx - int(dsp.matlab_round(pre * fs))
                w1 = onset_idx + int(dsp.matlab_round(post * fs))
                w0c = max(w0, 1)
                w1c = min(w1, len(raw))
                S, T = dsp.template_spectrogram(raw[w0c - 1:w1c], fs, 8, 4)
                if len(T) < 2:
                    labels[j] = '0'
                    continue
                mfs = 1 / (T[1] - T[0])
                temp_match = []
                for k in range(len(templates)):
                    ex = templates[k][min(len(templates[k]), 3) - 1]
                    temp_match.append(dsp.template_match(S, ex, A.StretchValues))
                    print('>', end='', flush=True)
                L = min(len(t) for t in temp_match)
                SM = np.vstack([t[:L] for t in temp_match]) if L > 0 else np.zeros((len(templates), 0))
                apre = 0.015
                if w0 > 0:
                    sw = [int(dsp.matlab_round((pre - apre) * mfs)), int(dsp.matlab_round((pre + apre) * mfs))]
                else:
                    extra = w0 / fs
                    sw = [int(dsp.matlab_round((pre - extra - apre) * mfs)), int(dsp.matlab_round((pre - extra + apre) * mfs))]
                sw[0] = max(sw[0], 1)
                if sw[0] > SM.shape[1] or sw[1] > SM.shape[1]:
                    labels[j] = '0'
                    matches[j, :] = 0
                else:
                    mv = SM[:, sw[0] - 1:sw[1]].max(axis=1)
                    matches[j, :] = mv
                    k2 = int(np.argmax(mv))
                    if mv[k2] > 1:
                        best = templates[k2][0][0]
                        labels[j] = best['Label'][:1] or '0'
                        tlen = best['MotifTemplate'].shape[1] / mfs
                        rest = np.asarray(offsets[j:]) / 1000
                        mi = int(np.argmin(np.abs(rest - (onsets[j] / 1000 + tlen))))
                        offsets[j] = offsets[mi + j]
                    else:
                        labels[j] = '0'
            # remove syllables whose onsets fall inside an earlier syllable
            changed = True
            while changed and len(onsets) > 2:
                changed = False
                for j in range(len(onsets) - 1):
                    for k in range(j + 1, len(onsets)):
                        if onsets[j] <= onsets[k] <= offsets[j]:
                            del onsets[k], offsets[k], labels[k]
                            matches = np.delete(matches, k, axis=0)
                            changed = True
                            break
                    if changed:
                        break
            A.SyllOnsets[i] = np.asarray(onsets, dtype=float)
            A.SyllOffsets[i] = np.asarray(offsets, dtype=float)
            A.SyllLabels[i] = ''.join(labels)
            A.SyllableTemplateMatches[i] = matches
            assl_io.save_note_file(nf, A.SyllOnsets[i], A.SyllOffsets[i], A.SyllLabels[i],
                                   A.Threshold[i], A.FFTWinSizeSegmenting, A.MinInt, A.MinDur,
                                   template_match=1.0)
            print()
        progress.setValue(A.nfiles())
        self.SongFileNameText.setText('Song File Name : ' + A.FileName[A.FileIndex])
        self._replot()

    def ShowResultsButton_Callback(self):
        if self.ASSL.FeatValues is None:
            C.msgbox('Calculate features first', parent=self)
            return
        from .tm_plot_results import TemplateMatchPlotResultsWindow
        self._open(TemplateMatchPlotResultsWindow(self.ASSL.FeatValues, list(self.ASSL.ToBeUsedFeatures), self.ASSL))

    def ReviewLabelsPushButton_Callback(self):
        if not self._need_files() or self.ASSL.SyllOnsets is None:
            C.msgbox('Load and segment files first', parent=self)
            return
        from .review_template_matching import ReviewTemplateMatchingWindow
        self._open(ReviewTemplateMatchingWindow(self.ASSL.copy()))

    def ReviewLabellingwSubtractionButton_Callback(self):
        if not self._need_files() or self.ASSL.SyllOnsets is None:
            C.msgbox('Load and segment files first', parent=self)
            return
        from .review_subtraction import ReviewTemplateMatchingSubtractionWindow
        self._open(ReviewTemplateMatchingSubtractionWindow(self.ASSL.copy()))

    def FixSyllBoundariesButton_Callback(self):
        if not self._need_files() or self.ASSL.SyllOnsets is None:
            C.msgbox('Load and segment files first', parent=self)
            return
        from .adjust_boundaries import AdjustSyllableBoundariesWindow
        self._open(AdjustSyllableBoundariesWindow(self))

    def LabelSongsButton_Callback(self):
        if not self._need_files() or self.ASSL.SyllOnsets is None:
            C.msgbox('Load and segment files first', parent=self)
            return
        from .label_songs import LabelSongsWindow
        self._open(LabelSongsWindow(self.ASSL.copy()))

    def PickBoutsButton_Callback(self):
        if not self._need_files() or self.ASSL.SyllOnsets is None:
            C.msgbox('Load and segment files first', parent=self)
            return
        from .pick_bouts import PickBoutsWindow
        self._open(PickBoutsWindow(self.ASSL.copy()))

    def ReviewIndividualSyllButton_Callback(self):
        # Empty callback in the MATLAB GUI; kept as a no-op for equivalence.
        pass

    # ------------------------------------------------------------------
    # Results - output
    # ------------------------------------------------------------------
    def _write_notes(self, onsets_attr, outdir_name=None, msg=''):
        A = self.ASSL
        for i in range(A.nfiles()):
            if outdir_name:
                d = os.path.join(A.FileDir[i], outdir_name)
                os.makedirs(d, exist_ok=True)
                path = os.path.join(d, A.FileName[i] + '.not.mat')
            else:
                path = A.note_file(i)
            if outdir_name and len(A.SyllOnsets[i]) == 0:
                on, off, lab = [], [], ''
            else:
                on = getattr(A, onsets_attr[0])[i]
                off = getattr(A, onsets_attr[1])[i]
                lab = A.SyllLabels[i]
            assl_io.save_note_file(path, on, off, lab, A.Threshold[i], A.FFTWinSizeSegmenting,
                                   A.MinInt, A.MinDur)
        C.msgbox(msg, parent=self)

    def WriteNoteFilesButton_Callback(self):
        if self.ASSL.SyllOnsets is None:
            C.msgbox('No syllable data to write', parent=self)
            return
        self._write_notes(('SyllOnsets', 'SyllOffsets'), None,
                          'Finished writing syllable boundaries to note files')

    def WriteAdjustedNoteFilesButton_Callback(self):
        if self.ASSL.AdjSyllOnsets is None:
            C.msgbox('No adjusted syllable boundaries (use "Fix syllable boundaries" first)', parent=self)
            return
        self._write_notes(('AdjSyllOnsets', 'AdjSyllOffsets'), 'AdjustedNoteFiles',
                          'Finished writing adjusted syllable boundaries to note files')

    def LoadDataButton_Callback(self):
        fn, d = C.uigetfile(self, 'Choose the file that has the saved data', 'MAT files (*.mat)')
        if fn is None:
            return
        self.ASSL = ASSLData.load(os.path.join(d, fn))
        if self.ASSL.FeatValues is not None:
            self.SaveDataButton.setEnabled(True)
            self.ClusterKlustakwikButton.setEnabled(True)
        if self.ASSL.FileName:
            self._set_label()
            self._replot()
        print('Loaded data from ' + fn)

    def WriteLogFileButton_Callback(self):
        # The MATLAB callback creates an empty log file named after the first file.
        import datetime
        A = self.ASSL
        if not A.FileName:
            return
        t = datetime.datetime.now()
        name = '%s_SSOutput_%d%d%d%d%d%d.log' % (A.FileName[0], t.year, t.month, t.day, t.hour, t.minute, t.second)
        open(name, 'w').close()
        print('Wrote log file ' + name)

    def SaveDataButton_Callback(self):
        out = self.ASSL.root_output_name() + '.ASSLData.mat'
        self.ASSL.save(out)
        print('Finished saving data')

    def _feature_value(self, f, i, j):
        A = self.ASSL
        if f in A.Feats and A.Feats[f][i] is not None and j < len(A.Feats[f][i]):
            return A.Feats[f][i][j]
        return np.nan

    def SaveExcelButton_Callback(self):
        A = self.ASSL
        if A.SyllOnsets is None:
            C.msgbox('No syllable data', parent=self)
            return
        out = A.root_output_name() + '.ASSLOnsetOffsetData.txt'
        with open(out, 'w') as fid:
            fid.write('FileName\tSyll #\tSyll Label\t Syll Onset (ms)\t Syll Offset (ms)\t Syll Duration (sec)\t '
                      'Mean Frequency (Hz)\t Entropy\tLog Amplitude (dB)\tPitch Goodness\tFrequency Modulation\t'
                      'Amplitude Modulation\tEntropy Variance\tFundamental Frequency (Hz)\tRMS Amplitude\n')
            for i in range(len(A.SyllOnsets)):
                for j in range(len(A.SyllOnsets[i])):
                    lab = A.SyllLabels[i][j] if j < len(A.SyllLabels[i]) else ''
                    fid.write('%s\t%i\t%s\t%g\t%g\t' % (A.FileName[i], j + 1, lab, A.SyllOnsets[i][j], A.SyllOffsets[i][j]))
                    for f in A.ToBeUsedFeatures:
                        fid.write('%g\t' % self._feature_value(f, i, j))
                    fid.write('\n')
        print('Wrote data about labels, onsets and offsets to ' + out)

    def SaveSyllTransButton_Callback(self):
        A = self.ASSL
        if A.SyllOnsets is None:
            C.msgbox('No syllable data', parent=self)
            return
        syll = C.inputdlg('Choose the syllable for which transitions need to be written to file',
                          'Syllable choice box', parent=self)
        if not syll:
            return
        out = A.root_output_name() + '.ASSLSyllTransitionData.Syll' + syll + '.txt'
        with open(out, 'w') as fid:
            fid.write('FileName\tSyll #\tSyll Label\t Next Syll Label\t Syll Onset (ms)\t Syll Offset (ms)\t '
                      'Syll Duration (sec)\t Mean Frequency (Hz)\t Entropy\tLog Amplitude (dB)\tPitch Goodness\t'
                      'FrequencyModulation\tAmplitudeModulation\tEntropyVariance\n')
            for i in range(len(A.SyllOnsets)):
                labs = A.SyllLabels[i]
                for j in [k for k, c in enumerate(labs) if c == syll[0]]:
                    nxt = 'q' if j == len(labs) - 1 else labs[j + 1]
                    fid.write('%s\t%i\t%s\t%s\t%g\t%g\t' % (A.FileName[i], j + 1, labs[j], nxt,
                                                         A.SyllOnsets[i][j], A.SyllOffsets[i][j]))
                    for f in A.ToBeUsedFeatures:
                        fid.write('%g\t' % self._feature_value(f, i, j))
                    fid.write('\n')
        print('Wrote data about syllable transition information to ' + out)

    def GenerateSummaryButton_Callback(self):
        from .summary_report import generate_summary_report
        generate_summary_report(self.ASSL, self)

    # ------------------------------------------------------------------
    # KlustaKwik clustering
    # ------------------------------------------------------------------
    def ClusterKlustakwikButton_Callback(self):
        A = self.ASSL
        not_used = ['LogAmplitude', 'RMSAmplitude', 'FundamentalFrequency']
        use = [k for k, f in enumerate(A.ToBeUsedFeatures) if f not in not_used]
        X = np.asarray(A.FeatValues, dtype=float)[:, use]
        Z = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)
        base = os.path.join(A.StartDir, A.FileName[0])
        with open(base + '.fet.1', 'w') as fid:
            fid.write('%i\n' % Z.shape[1])
            for row in Z:
                fid.write(''.join('%g\t' % v for v in row) + '\n')
        if not A.KlustaKwikFile:
            C.msgbox('You have not chosen the KlustaKwik executable file', parent=self)
            return
        exe = os.path.join(A.KlustaKwikDir, A.KlustaKwikFile)
        subprocess.call([exe, base, '1', '-UseDistributional', '0', '-MaxClusters', '25',
                         '-MaxPossibleClusters', '30', '-MinClusters', '15'])
        T = np.loadtxt(base + '.clu.1').astype(int)
        T = np.where(T < 16, T + 64, T)
        T = np.where((T > 15) & (T < 31), T - 15 + 96, T)
        A.SyllIndexLabels = ''.join(chr(v) for v in T[1:])
        print('Clustered syllables into %d groups' % len(np.unique(T)))

    def SetKlustaKwikExecButton_Callback(self):
        fn, d = C.uigetfile(self, 'Choose the klustakwik executable file')
        if fn:
            self.ASSL.KlustaKwikFile, self.ASSL.KlustaKwikDir = fn, d
            print('Finished setting location of KlustaKwik executable')

    # ------------------------------------------------------------------
    # Parameters
    # ------------------------------------------------------------------
    def _float(self, w, default):
        try:
            return float(w.text())
        except ValueError:
            return default

    def SongChanNoEdit_Callback(self):
        t = self.SongChanNoEdit.text()
        try:
            self.ASSL.SongChanNo = float(t)
        except ValueError:
            self.ASSL.SongChanNo = t

    def FFTWinOverlapSegmentingEdit_Callback(self):
        self.ASSL.FFTWinOverlapSegmenting = self._float(self.FFTWinOverlapSegmentingEdit, np.nan)

    def FFTWinSizeSegmentingEdit_Callback(self):
        self.ASSL.FFTWinSizeSegmenting = self._float(self.FFTWinSizeSegmentingEdit, np.nan)

    def MinIntEdit_Callback(self):
        self.ASSL.MinInt = self._float(self.MinIntEdit, np.nan)

    def MinSyllDurEdit_Callback(self):
        self.ASSL.MinDur = self._float(self.MinSyllDurEdit, np.nan)

    def FFTWinOverlapTempMatchEdit_Callback(self):
        self.ASSL.FFTWinOverlapTempMatch = self._float(self.FFTWinOverlapTempMatchEdit, np.nan)

    def FFTWinSizeTempMatchEdit_Callback(self):
        self.ASSL.FFTWinSizeTempMatch = self._float(self.FFTWinSizeTempMatchEdit, np.nan)

    def LoPassCutOffEdit_Callback(self):
        self.ASSL.LoPassCutOff = self._float(self.LoPassCutOffEdit, np.nan)

    def HiPassCutOffEdit_Callback(self):
        self.ASSL.HiPassCutOff = self._float(self.HiPassCutOffEdit, np.nan)

    def UpperThresholdEdit_Callback(self):
        self.ASSL.FixedThreshold = np.array(self.ASSL.FixedThreshold, dtype=float)
        self.ASSL.FixedThreshold[0] = self._float(self.UpperThresholdEdit, np.nan)

    def LowerThresholdEdit_Callback(self):
        self.ASSL.FixedThreshold = np.array(self.ASSL.FixedThreshold, dtype=float)
        self.ASSL.FixedThreshold[1] = self._float(self.LowerThresholdEdit, np.nan)

    # ------------------------------------------------------------------
    # Navigation
    # ------------------------------------------------------------------
    def _apply_xlim(self):
        A = self.ASSL
        x0, x1 = A.XOffset, A.XOffset + A.XZoom
        self.ASSLSpecAxis.ax.set_xlim(x0, x1)
        self.ASSLAmpAxis.ax.set_xlim(x0, x1)
        A.SpecAxisLimits = [x0, x1] + list(A.SpecAxisLimits[2:4])
        A.AmpAxisLimits = [x0, x1] + list(A.AmpAxisLimits[2:4])
        self.ASSLSpecAxis.draw_idle()
        self.ASSLAmpAxis.draw_idle()

    def XZoomSlider_Callback(self):
        if not self.ASSL.FileName:
            return
        self.ASSL.XZoom = self.XZoomSlider.floatValue()
        self._apply_xlim()

    def XOffsetSlider_Callback(self):
        if not self.ASSL.FileName:
            return
        A = self.ASSL
        A.XOffset = self.XOffsetSlider.floatValue()
        A.XZoom = A.SpecAxisLimits[1] - A.SpecAxisLimits[0]
        self._apply_xlim()

    def PrevFileButton_Callback(self):
        if not self.ASSL.FileName:
            return
        self.ASSL.FileIndex = min(max(self.ASSL.FileIndex - 1, 0), self.ASSL.nfiles() - 1)
        self.LoadFilesButton_Callback(navigating=True)

    def NextFileButton_Callback(self):
        if not self.ASSL.FileName:
            return
        self.ASSL.FileIndex = min(max(self.ASSL.FileIndex + 1, 0), self.ASSL.nfiles() - 1)
        self.LoadFilesButton_Callback(navigating=True)

    # ------------------------------------------------------------------
    def _open(self, win):
        self.children_windows = [w for w in self.children_windows if _alive(w)]
        self.children_windows.append(win)
        win.show()
        win.raise_()


def _alive(w):
    try:
        w.isVisible()
        return True
    except RuntimeError:
        return False
