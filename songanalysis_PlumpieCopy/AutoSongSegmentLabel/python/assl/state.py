"""The ASSL data structure (handles.ASSL in the MATLAB GUI).

Attribute names follow the MATLAB field names so the ported code reads like
the original. Per-file data (SyllOnsets, SyllOffsets, SyllLabels, Threshold,
FileDur, ...) are Python lists indexed by file (0-based); onsets/offsets are
numpy float arrays in ms and labels are str.
"""

import copy
import os

import numpy as np
import scipy.io as sio

from . import dsp
from . import io as assl_io


class ASSLData:
    def __init__(self):
        self.FileType = 'okrank'
        self.InputFileMode = 'single'
        self.FileIndex = 0
        self.SongChanNo = 1
        self.XOffset = 0.0
        self.XZoom = 1.0
        self.FFTWinSizeSegmenting = 5.0
        self.FFTWinOverlapSegmenting = 0.9
        self.MinInt = 5.0
        self.MinDur = 10.0
        self.FFTWinOverlapTempMatch = 0.5
        self.FFTWinSizeTempMatch = 8.0
        self.AutoThreshold = 0
        self.FixedThreshold = np.array([-30.0, -36.0])
        self.LoPassCutOff = 4000.0
        self.HiPassCutOff = 1000.0
        self.ToBeUsedFeatures = []
        self.StartDir = os.getcwd()
        self.FileName = []
        self.FileDir = []
        self.DirName = ''
        self.FileListName = ''
        self.NoteFileDirName = []
        self.SyllOnsets = None
        self.SyllOffsets = None
        self.SyllLabels = None
        self.Threshold = None
        self.FileDur = []
        self.FeatValues = None
        self.RawFeatValues = None
        self.SyllIndices = None
        self.SyllIndexLabels = None
        self.FeatsFs = []
        self.Feats = {}        # feature name -> list (per file) of arrays
        self.Raw = {}          # feature name -> list (per file) of lists of arrays
        self.Templates = None
        self.TemplateFileName = ''
        self.TemplateDir = ''
        self.SyllableTemplateMatches = []
        self.AdjSyllOnsets = None
        self.AdjSyllOffsets = None
        self.KlustaKwikFile = None
        self.KlustaKwikDir = None

    # ------------------------------------------------------------------
    def copy(self):
        return copy.deepcopy(self)

    def has(self, name):
        return getattr(self, name, None) is not None

    def nfiles(self):
        return len(self.FileName)

    def get_raw(self, i):
        return assl_io.get_data(self.FileDir[i], self.FileName[i], self.FileType, self.SongChanNo)

    def log_amplitude(self, raw, fs):
        return dsp.log_amplitude_aronov_fee(raw, fs, self.FFTWinSizeSegmenting,
                                            self.FFTWinOverlapSegmenting,
                                            self.HiPassCutOff, self.LoPassCutOff)

    def note_file(self, i):
        return os.path.join(self.NoteFileDirName[i], self.FileName[i] + '.not.mat')

    def root_output_name(self):
        """RootOutputFileName used for the feature/summary files."""
        if self.FileListName:
            return os.path.join(self.StartDir, 'ASSLNoteFiles', self.FileListName)
        return os.path.join(self.NoteFileDirName[0], self.FileName[0])

    def ensure_lists(self):
        n = self.nfiles()
        for name in ('SyllOnsets', 'SyllOffsets'):
            if getattr(self, name) is None:
                setattr(self, name, [np.zeros(0) for _ in range(n)])
        if self.SyllLabels is None:
            self.SyllLabels = ['' for _ in range(n)]
        if self.Threshold is None:
            self.Threshold = [np.array(self.FixedThreshold, dtype=float) for _ in range(n)]
        while len(self.FileDur) < n:
            self.FileDur.append(None)

    # ------------------------------------------------------------------
    # Save / load the whole structure (SaveDataButton / LoadDataButton)
    # ------------------------------------------------------------------
    def to_matlab(self):
        def cell(lst, conv=lambda v: v):
            arr = np.empty((1, len(lst)), dtype=object)
            for i, v in enumerate(lst):
                arr[0, i] = conv(v) if v is not None else np.zeros((0, 0))
            return arr

        d = {}
        for k, v in self.__dict__.items():
            if k in ('Templates',):
                continue
            if v is None:
                continue
            if k in ('SyllOnsets', 'SyllOffsets', 'AdjSyllOnsets', 'AdjSyllOffsets'):
                d[k] = cell(v, lambda a: np.asarray(a, dtype=float).reshape(-1, 1))
            elif k in ('SyllLabels',):
                d[k] = cell(v, lambda s: s if s else np.zeros((0, 0)))
            elif k in ('Threshold',):
                d[k] = cell(v, lambda a: np.atleast_1d(np.asarray(a, dtype=float)).reshape(1, -1))
            elif k in ('FileName', 'FileDir', 'NoteFileDirName', 'ToBeUsedFeatures'):
                d[k] = cell(v, str)
            elif k == 'FileDur':
                d[k] = cell(v, float)
            elif k == 'Feats':
                for fname, lst in v.items():
                    d[fname] = cell(lst, lambda a: np.asarray(a, dtype=float).ravel())
            elif k == 'Raw':
                sub = {}
                for fname, lst in v.items():
                    sub[fname] = cell(lst, lambda per: cell(per, lambda a: np.asarray(a if a is not None else [], dtype=float).ravel()))
                if sub:
                    d['Raw'] = sub
            elif k in ('FeatsFs', 'SyllableTemplateMatches'):
                continue
            elif isinstance(v, (str, int, float, np.ndarray, np.number)):
                d[k] = v
        return d

    def save(self, path):
        sio.savemat(path, {'ASSL': self.to_matlab()}, do_compression=True)

    @classmethod
    def load(cls, path):
        m = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
        if 'ASSL' in m:
            s = m['ASSL']
        elif 'handles' in m:   # file saved by the MATLAB GUI
            s = m['handles'].ASSL
        else:
            raise ValueError('No ASSL data found in ' + path)
        self = cls()
        fields = s._fieldnames
        celllist = lambda x: list(x.ravel()) if isinstance(x, np.ndarray) and x.dtype == object else ([x] if not isinstance(x, np.ndarray) else [x])
        for k in fields:
            v = getattr(s, k)
            if k in ('SyllOnsets', 'SyllOffsets', 'AdjSyllOnsets', 'AdjSyllOffsets'):
                setattr(self, k, [assl_io.to_vec(e) for e in celllist(v)])
            elif k == 'SyllLabels':
                setattr(self, k, [assl_io.labels_to_str(e) for e in celllist(v)])
            elif k == 'Threshold':
                setattr(self, k, [assl_io.to_vec(e) for e in celllist(v)])
            elif k in ('FileName', 'FileDir', 'NoteFileDirName', 'ToBeUsedFeatures'):
                setattr(self, k, [str(e) for e in celllist(v)])
            elif k == 'FileDur':
                setattr(self, k, [float(np.asarray(e).ravel()[0]) if np.size(e) else None for e in celllist(v)])
            elif k == 'Raw':
                for fname in getattr(v, '_fieldnames', []):
                    per_file = celllist(getattr(v, fname))
                    self.Raw[fname] = [[assl_io.to_vec(a) for a in celllist(pf)] for pf in per_file]
            elif isinstance(v, str):
                setattr(self, k, v)
            elif isinstance(v, np.ndarray) and v.dtype != object:
                setattr(self, k, v)
            elif isinstance(v, (int, float, np.number)):
                setattr(self, k, v)
        from .features import ALL_FEATURES
        for fname in ALL_FEATURES:
            if fname in fields:
                self.Feats[fname] = [assl_io.to_vec(e) for e in celllist(getattr(s, fname))]
        self.FileIndex = int(np.asarray(self.FileIndex).ravel()[0]) if np.size(self.FileIndex) else 0
        if 'handles' in m:
            self.FileIndex = max(0, self.FileIndex - 1)   # MATLAB is 1-based
        if isinstance(self.SyllIndexLabels, np.ndarray) and self.SyllIndexLabels.dtype.kind in 'US':
            self.SyllIndexLabels = ''.join(self.SyllIndexLabels.ravel().tolist())
        return self
