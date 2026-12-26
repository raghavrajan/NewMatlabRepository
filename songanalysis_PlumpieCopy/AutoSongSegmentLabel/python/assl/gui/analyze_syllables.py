"""Analyze syllables window: port of ASSLAnalyzeSyllables.m/.fig + ASSLASPlotData.m."""

import numpy as np
from PyQt5 import QtCore, QtWidgets
from scipy import stats

from .. import dsp
from ..bouts import bout_label_strings
from . import common as C

COLORS = 'rgbmc'
SYMBOLS = 'o+sdp<h'
BOUT_DEFINITIONS = ['Treat each new file as a bout', 'Use specified inter-bout interval']
INDIV_PLOT_OPTIONS = ['Plot individual traces', 'Plot mean + std.dev', 'Plot mean + std. error']


def confidence_ellipse(ax, data, colour, std_len=1.96):
    """Port of PlotConfidenceEllipse.m."""
    data = data[np.all(np.isfinite(data), axis=1)]
    if len(data) < 3:
        return
    conf = 2 * stats.norm.cdf(std_len) - 1
    scale = stats.chi2.ppf(conf, 2)
    cov = np.cov(data, rowvar=False) * scale
    mu = data.mean(axis=0)
    d, v = np.linalg.eigh(cov)
    order = np.argsort(d)[::-1]
    d, v = np.clip(d[order], 0, None), v[:, order]
    t = np.linspace(0, 2 * np.pi, 100)
    e = (v @ np.diag(np.sqrt(d))) @ np.vstack([np.cos(t), np.sin(t)]) + mu[:, None]
    ax.fill(e[0], e[1], color=colour, edgecolor='none', alpha=0.2)


def zscore(x):
    x = np.asarray(x, dtype=float)
    return (x - np.nanmean(x, axis=0)) / np.nanstd(x, axis=0, ddof=1)


def kmeans(X, k, distance='sqeuclidean', replicates=10, max_iter=10000, seed=0):
    """Minimal MATLAB-like kmeans supporting 'sqeuclidean' and 'cityblock'."""
    rng = np.random.default_rng(seed)
    best, best_cost = None, np.inf
    for _ in range(replicates):
        # k-means++ seeding
        cent = [X[rng.integers(len(X))]]
        for _j in range(1, k):
            d = np.min([np.sum((X - c) ** 2, 1) for c in cent], axis=0)
            p = d / d.sum() if d.sum() > 0 else None
            cent.append(X[rng.choice(len(X), p=p)])
        cent = np.array(cent)
        lab = None
        for _it in range(max_iter):
            if distance == 'cityblock':
                D = np.abs(X[:, None, :] - cent[None]).sum(2)
            else:
                D = ((X[:, None, :] - cent[None]) ** 2).sum(2)
            new = D.argmin(1)
            if lab is not None and np.array_equal(new, lab):
                break
            lab = new
            for j in range(k):
                if np.any(lab == j):
                    cent[j] = np.median(X[lab == j], 0) if distance == 'cityblock' else X[lab == j].mean(0)
        cost = D[np.arange(len(X)), lab].sum()
        if cost < best_cost:
            best, best_cost = lab.copy(), cost
    return best


class AnalyzeSyllablesWindow(C.Window):
    def __init__(self, DataStruct, parent=None):
        super().__init__('ASSLAnalyzeSyllables', size_chars=(209.86, 54.69), parent=parent)
        self.D = D = DataStruct
        if D.FeatValues is None or not np.size(D.FeatValues):
            raise RuntimeError('Calculate features before analysing syllables')
        D.FeatValues = np.asarray(D.FeatValues, dtype=float)
        D.SyllIndices = np.asarray(D.SyllIndices, dtype=int)
        D.OldSyllIndexLabels = D.SyllIndexLabels
        self._build()
        self.FeatNames = list(D.ToBeUsedFeatures)
        for lb in (self.XListBox, self.YListBox):
            lb.blockSignals(True)
            lb.addItems(self.FeatNames)
            lb.setCurrentRow(0)
            lb.blockSignals(False)
        self.MarkerSize = 4.0
        self.BoutDefinitionChoice = 0
        self.IndividualFeatPlotChoice = 0
        self.InterBoutInterval = 2.0
        self.KMeans_DistanceChoice = 0
        self.XVal = self.YVal = 0
        self.SyllOutline = None
        self.replot_syll_features()
        self.reassign_syll_details()

    # ------------------------------------------------------------------
    def _build(self):
        B = C.button
        P = self.place
        m = (60, 45, 8, 8)
        self.ASSLFeaturePlotAxis = C.place_axes_beside(self, 0.303, [0.3651, 0.6612, 0.4444, 0.2897], margins=(60, 20, 8, 8))
        self.ASSLNextSyllAxis = C.place_axes_beside(self, 0.303, [0.3651, 0.3243, 0.4444, 0.2897], margins=m)
        self.ASSLASLegendAxis = C.place_axes(self, [0.8363, 0.3267, 0.1519, 0.6229], margins=(2, 2, 2, 2))
        self.ASSLASLegendAxis.ax.set_axis_off()
        self.SyllAmpWF = C.place_axes_beside(self, 0.329, [0.4078, 0.056, 0.162, 0.1497], margins=(45, 32, 4, 4))
        self.SyllSpect = C.place_axes(self, [0.6249, 0.056, 0.162, 0.1497], margins=(4, 4, 4, 4))
        self.SyllSpect.hide_ticks()

        p1 = P(C.Panel('Features to plot'), [0.0177, 0.6366, 0.2832, 0.3234])
        self.XListBox = p1.place(C.listbox(cb=self.XListBox_Callback), [0.02, 0.1874, 0.3058, 0.7105])
        self.YListBox = p1.place(C.listbox(cb=self.YListBox_Callback), [0.339, 0.1874, 0.3058, 0.7105])
        p1.place(C.text_label('Y-Axis'), [0.3293, 0.9233, 0.3134, 0.0476])
        p1.place(C.text_label('X-Axis'), [0.02, 0.9233, 0.3134, 0.0476])
        self.SyllableListBox = p1.place(C.listbox(cb=self.SyllableListBox_Callback, multi=True), [0.6692, 0.1874, 0.1466, 0.7105])
        p1.place(C.text_label('Syllables'), [0.6261, 0.9233, 0.2271, 0.0476])
        self.MarkerSizeEdit = p1.place(C.edit('4', self.MarkerSizeEdit_Callback), [0.3155, 0.0604, 0.1578, 0.083])
        p1.place(C.text_label(' Marker Size'), [0.0655, 0.0755, 0.233, 0.0491])
        self.ConfEllipseListBox = p1.place(C.listbox(cb=self.ConfEllipseListBox_Callback, multi=True), [0.8392, 0.1901, 0.1466, 0.7105])
        p1.place(C.text_label('Ellipses'), [0.7961, 0.926, 0.2271, 0.0476])

        p3 = P(C.Panel('Previous/Next'), [0.0174, 0.254, 0.2208, 0.371])
        self.CurrSyllListBox = p3.place(C.listbox(cb=self.CurrSyllListBox_Callback), [0.0963, 0.5779, 0.3556, 0.335])
        p3.place(C.text_label('Current Syllable'), [0.0667, 0.9293, 0.4185, 0.0412])
        self.PrevNextSyllListBox = p3.place(C.listbox(cb=self.PrevNextSyllListBox_Callback, multi=True), [0.5667, 0.5751, 0.3556, 0.3343])
        self.PrevNextSyllMenu = p3.place(C.popup(['Prev Syllable', 'Next Syllable'], self.PrevNextSyllMenu_Callback), [0.5519, 0.9093, 0.4185, 0.0822])
        self.BoutDefinitionMenu = p3.place(C.popup(BOUT_DEFINITIONS, self.BoutDefinitionMenu_Callback), [0.0778, 0.4249, 0.8444, 0.1105])
        p3.place(B('Calculate syllable transition probabilities', self.CalSyllTransProbButton_Callback), [0.0667, 0.2805, 0.8741, 0.0708])
        p3.place(B('Locate syllable outliers', self.LocateSyllOutliersButton_Callback), [0.0667, 0.1926, 0.8741, 0.0708])
        self.IndividualFeatPlotChoiceMenu = p3.place(C.popup(INDIV_PLOT_OPTIONS, self.IndividualFeatPlotChoiceMenu_Callback), [0.0667, 0.1048, 0.8852, 0.0652])

        self.SyllInfoText = P(C.text_label('Syllable Info:', QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop), [0.8364, 0.02, 0.1499, 0.2164])

        p5 = P(C.Panel('Cluster operations'), [0.0184, 0.0149, 0.3084, 0.2274])
        Q = p5.place
        Q(B('Pick Syllable', self.PickSyllableButton_Callback), [0.0223, 0.8424, 0.3898, 0.1196])
        Q(B('Merge syllables', self.MergeSyllsButton_Callback), [0.0223, 0.7174, 0.3898, 0.1196])
        Q(B('Change syllable labels', self.ChangeSyllLabelsButton_Callback), [0.0223, 0.587, 0.3898, 0.1196])
        Q(B('Return syllable data', self.ReturnSyllDataButton_Callback), [0.0223, 0.4565, 0.3898, 0.1196])
        Q(B('Rename select syllables', self.RenameSelectSyllablesButton_Callback), [0.0223, 0.3207, 0.3898, 0.1196])
        Q(B('Delete select syllables', self.DeleteSelectSyllablesButton_Callback), [0.0223, 0.1902, 0.3898, 0.1196])
        Q(B('Delete syllable labels', self.DeleteSyllLabelsButton_Callback), [0.0223, 0.0489, 0.3898, 0.1196])
        Q(B('Kmeans re-cluster chosen syllables', self.KMeansReClusterChosenSyllButton_Callback), [0.4254, 0.837, 0.5612, 0.1196])
        self.DistanceMeasureTypePopupMenu = Q(C.popup(['sqeuclidean', 'cityblock'], self.DistanceMeasureTypePopupMenu_Callback), [0.4254, 0.5652, 0.5612, 0.1087])
        Q(B('Undo last change', self.UndoLastChangeButton_Callback), [0.4254, 0.0489, 0.5612, 0.1196])
        Q(C.text_label('Distance measure type'), [0.4254, 0.6902, 0.5612, 0.1087])

        # uitoolbar (zoom in / zoom out / data cursor)
        self.toolbar = C.NavigationToolbar2QT(self.ASSLFeaturePlotAxis, self)
        self.toolbar.setIconSize(QtCore.QSize(16, 16))
        self.DataCursorAction = self.toolbar.addAction('Data cursor')
        self.DataCursorAction.setCheckable(True)
        self.DataCursorAction.setToolTip('Click on a point to show syllable details')
        P(self.toolbar, [0.0, 0.965, 0.35, 0.035])
        self.ASSLFeaturePlotAxis.mpl_connect('button_press_event', self._data_cursor_click)

    # ------------------------------------------------------------------
    # helpers
    # ------------------------------------------------------------------
    @staticmethod
    def _rows(lb):
        return sorted(lb.row(i) for i in lb.selectedItems())

    def _color(self, k):
        return COLORS[self.UniqueSyllColors[k]]

    def _symbol(self, k):
        return SYMBOLS[self.UniqueSyllSymbols[k]]

    def _label_indices(self, lab):
        return np.array([i for i, c in enumerate(self.D.SyllIndexLabels) if c == lab], dtype=int)

    def as_plot_data(self, display_xlabel, color, symbol, size, canvas, clear=True, indices=None):
        """Port of ASSLASPlotData.m."""
        D = self.D
        if indices is None:
            indices = np.arange(D.FeatValues.shape[0])
        if clear:
            canvas.clear()
        ax = canvas.ax
        mk = {'+': '+', '.': '.', '<': '<'}.get(symbol, symbol)
        ax.plot(D.FeatValues[indices, self.XVal], D.FeatValues[indices, self.YVal], ls='none',
                marker=mk, color=color, ms=size, mfc=color)
        if display_xlabel:
            ax.set_xlabel(self.FeatNames[self.XVal], fontsize=11, fontweight='bold')
        ax.set_ylabel(self.FeatNames[self.YVal], fontsize=11, fontweight='bold')
        ax.autoscale(tight=True)
        canvas.draw_idle()

    def selected_indices(self):
        """Indices of syllables shown in the main plot (All -> all)."""
        sel = self._rows(self.SyllableListBox) or [0]
        if sel[0] == 0:
            return np.arange(len(self.D.SyllIndexLabels))
        return np.concatenate([self._label_indices(self.UniqueSylls[s - 1]) for s in sel])

    def plot_main(self):
        sel = self._rows(self.SyllableListBox) or [0]
        grey_size = min(abs(self.MarkerSize - 2), 1) + 1
        for i, s in enumerate(sel):
            if s == 0:
                self.as_plot_data(0, (0.5, 0.5, 0.5), '.', grey_size, self.ASSLFeaturePlotAxis)
            else:
                self.as_plot_data(0, self._color(s - 1), self._symbol(s - 1), self.MarkerSize, self.ASSLFeaturePlotAxis,
                                  clear=(i == 0), indices=self._label_indices(self.UniqueSylls[s - 1]))
        for k in self._rows(self.ConfEllipseListBox):
            idx = self._label_indices(self.UniqueSylls[k])
            confidence_ellipse(self.ASSLFeaturePlotAxis.ax, self.D.FeatValues[np.ix_(idx, [self.XVal, self.YVal])], self._color(k))
        self.SyllOutline = None
        self.ASSLFeaturePlotAxis.draw_idle()

    def plot_next(self):
        """Features of syllables preceded/followed by the chosen ones (lower plot)."""
        cur = self.CurrSyllListBox.currentRow()
        pn = self._rows(self.PrevNextSyllListBox)
        prev = self.PrevNextSyllMenu.currentIndex() == 0
        labels = self.D.SyllIndexLabels
        self.ASSLNextSyllAxis.clear()
        if cur < 0 or not self.UniqueSylls:
            self.ASSLNextSyllAxis.draw_idle()
            return
        for i, k in enumerate(pn):
            pair = (self.UniqueSylls[k] + self.UniqueSylls[cur]) if prev else (self.UniqueSylls[cur] + self.UniqueSylls[k])
            starts = [j for j in range(len(labels) - 1) if labels[j:j + 2] == pair]
            idx = np.array([j + 1 for j in starts] if prev else starts, dtype=int)
            self.as_plot_data(1, self._color(k), self._symbol(k), self.MarkerSize, self.ASSLNextSyllAxis,
                              clear=(i == 0), indices=idx)
        self.ASSLNextSyllAxis.draw_idle()

    def replot_syll_features(self):
        """Port of RePlotSyllFeatures."""
        D = self.D
        self.XVal = max(self.XListBox.currentRow(), 0)
        self.YVal = max(self.YListBox.currentRow(), 0)
        self.as_plot_data(0, (0.5, 0.5, 0.5), '.', min(abs(self.MarkerSize - 2), 1) + 1, self.ASSLFeaturePlotAxis)
        self.SyllOutline = None
        self.UniqueSylls = sorted(set(D.SyllIndexLabels))
        n = len(self.UniqueSylls)
        self.UniqueSyllColors = [i % len(COLORS) for i in range(n)]
        self.UniqueSyllSymbols = [min(int(np.ceil((i + 1) / len(COLORS))) - 1, len(SYMBOLS) - 1) for i in range(n)]
        lg = self.ASSLASLegendAxis
        lg.clear()
        for i, u in enumerate(self.UniqueSylls):
            lg.ax.text(1, n - i, '%s - %s - %d' % (u, self._symbol(i), D.SyllIndexLabels.count(u)),
                       color=self._color(i), fontsize=13, fontweight='bold')
        lg.ax.set_xlim(0.9, 1.4)
        lg.ax.set_ylim(0, n + 1)
        lg.ax.set_axis_off()
        lg.draw_idle()
        for lb, items in ((self.SyllableListBox, ['All'] + self.UniqueSylls), (self.ConfEllipseListBox, self.UniqueSylls),
                          (self.CurrSyllListBox, self.UniqueSylls), (self.PrevNextSyllListBox, self.UniqueSylls)):
            lb.blockSignals(True)
            lb.clear()
            lb.addItems(items)
            if lb is not self.ConfEllipseListBox and items:
                lb.setCurrentRow(0)
            lb.blockSignals(False)
        self.plot_next()

    def reassign_syll_details(self):
        D = self.D
        for i in range(D.nfiles()):
            idx = np.nonzero(D.SyllIndices[:, 0] == i + 1)[0]
            D.SyllLabels[i] = ''.join(D.SyllIndexLabels[k] for k in idx)
        print('Finished reassigning syllable onset, offset, label information')

    def _save_old(self):
        self.D.OldSyllIndexLabels = self.D.SyllIndexLabels

    # ------------------------------------------------------------------
    # list/plot callbacks
    # ------------------------------------------------------------------
    def XListBox_Callback(self):
        self.XVal = max(self.XListBox.currentRow(), 0)
        self.plot_main()
        self.plot_next()

    def YListBox_Callback(self):
        self.YVal = max(self.YListBox.currentRow(), 0)
        self.plot_main()
        self.plot_next()

    def CurrSyllListBox_Callback(self):
        self.plot_next()

    def PrevNextSyllListBox_Callback(self):
        self.plot_next()

    def PrevNextSyllMenu_Callback(self):
        pass

    def SyllableListBox_Callback(self):
        self.plot_main()

    def ConfEllipseListBox_Callback(self):
        self.plot_main()

    def MarkerSizeEdit_Callback(self):
        try:
            self.MarkerSize = float(self.MarkerSizeEdit.text())
        except ValueError:
            pass

    def BoutDefinitionMenu_Callback(self):
        self.BoutDefinitionChoice = self.BoutDefinitionMenu.currentIndex()

    def IndividualFeatPlotChoiceMenu_Callback(self):
        self.IndividualFeatPlotChoice = self.IndividualFeatPlotChoiceMenu.currentIndex()

    def LocateSyllOutliersButton_Callback(self):
        pass   # empty in the MATLAB GUI

    def DistanceMeasureTypePopupMenu_Callback(self):
        self.KMeans_DistanceChoice = self.DistanceMeasureTypePopupMenu.currentIndex()

    # ------------------------------------------------------------------
    def CalSyllTransProbButton_Callback(self):
        D = self.D
        if self.BoutDefinitionChoice == 0:
            all_labels = ''.join('Q' + l + 'q' for l in D.SyllLabels)
        else:
            # empty in the MATLAB GUI; here bouts are split at the inter-bout interval
            all_labels = ''.join(bout_label_strings(D.SyllOnsets[i], D.SyllOffsets[i], D.SyllLabels[i], self.InterBoutInterval)
                                 for i in range(D.nfiles()))
        uniq = sorted(set(all_labels))
        arr = np.array(list(all_labels))
        rows = [u for u in uniq if u != 'q']
        P = np.zeros((len(rows), len(uniq)))
        for r, u in enumerate(rows):
            m = np.nonzero(arr == u)[0]
            nxt = arr[m[m + 1 < len(arr)] + 1]
            for j, v in enumerate(uniq):
                P[r, j] = np.sum(nxt == v) / len(m)
        P[P < 0.001] = 0
        self.SyllTransitionProb = P
        self.AllLabels = all_labels
        # table (uitable)
        tbl = QtWidgets.QTableWidget(len(rows), len(uniq))
        tbl.setWindowTitle('Syllable transition probabilities')
        tbl.setHorizontalHeaderLabels(uniq)
        tbl.setVerticalHeaderLabels(rows)
        for r in range(len(rows)):
            for j in range(len(uniq)):
                tbl.setItem(r, j, QtWidgets.QTableWidgetItem('%.4g' % P[r, j]))
        tbl.resize(60 * len(uniq) + 100, 25 * len(rows) + 80)
        tbl.show()
        # imagesc figure
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        fig = Figure(figsize=(5, 4))
        cv = FigureCanvasQTAgg(fig)
        ax = fig.add_subplot(111)
        im = ax.imshow(P, aspect='auto', interpolation='nearest')
        ax.set_xticks(range(len(uniq)), uniq)
        ax.set_yticks(range(len(rows)), rows)
        fig.colorbar(im)
        cv.setWindowTitle('Syllable transition probabilities')
        cv.show()
        self._extra = (tbl, cv)

    # ------------------------------------------------------------------
    def show_syllable(self, num, x=None, y=None, info_extra=True):
        """Show spectrogram/amplitude of global syllable ``num`` (0-based)."""
        D = self.D
        fi = int(D.SyllIndices[num, 0]) - 1
        si = int(D.SyllIndices[num, 1]) - 1
        raw, fs = D.get_raw(fi)
        a = int(min(max(dsp.matlab_round((D.SyllOnsets[fi][si] - 10) * fs / 1000), 1), len(raw)))
        b = int(min(max(dsp.matlab_round((D.SyllOffsets[fi][si] + 10) * fs / 1000), 1), len(raw)))
        if x is None:
            x, y = D.FeatValues[num, self.XVal], D.FeatValues[num, self.YVal]
        if (b - a) > 0.01 * fs:
            ax = self.ASSLFeaturePlotAxis.ax
            if self.SyllOutline is not None and self.SyllOutline.axes is not None:
                self.SyllOutline.remove()
            self.SyllOutline, = ax.plot([x], [y], 'ro', ms=10, mew=2, mfc='none')
            self.ASSLFeaturePlotAxis.draw_idle()
            seg = raw[a - 1:b]
            self.SyllSpect.clear()
            C.plot_spectrogram(self.SyllSpect, seg, fs, 1 / fs, 'songvar')
            self.SyllSpect.ax.set_xlim(0, 0.3)
            self.SyllSpect.draw_idle()
            la = dsp.log_amplitude_aronov_fee(seg, fs, D.FFTWinSizeSegmenting, D.FFTWinOverlapSegmenting,
                                              D.HiPassCutOff, D.LoPassCutOff)
            cv = self.SyllAmpWF
            cv.clear()
            cv.ax.plot(np.arange(1, len(seg) + 1) * 1000 / fs, la, 'k', lw=0.7)
            cv.ax.autoscale(tight=True)
            cv.ax.set_xlim(0, 300)
            cv.ax.set_xlabel('Time (ms)', fontsize=9, fontweight='bold')
            cv.ax.set_ylabel('Log Amplitude (dB)', fontsize=9, fontweight='bold')
            cv.draw_idle()
        txt = ['X: %g' % x, 'Y: %g' % y, 'FileNo. %d' % (fi + 1)]
        if info_extra:
            txt.append('Directory %s' % D.FileDir[fi])
        txt.append('FileName %s' % D.FileName[fi])
        if info_extra:
            txt.append('Onset :%gms; Offset: %gms' % (D.SyllOnsets[fi][si], D.SyllOffsets[fi][si]))
        txt.append('SyllNo. %d' % (si + 1))
        self.SyllInfoText.setText('\n'.join(txt))

    def _nearest_z(self, indices, x, y):
        F = self.D.FeatValues[np.ix_(indices, [self.XVal, self.YVal])]
        mu, sd = np.nanmean(F, 0), np.nanstd(F, 0, ddof=1)
        q = (np.array([x, y]) - mu) / sd
        Z = (F - mu) / sd
        d = np.nansum((Z - q) ** 2, 1)
        d[~np.all(np.isfinite(Z), 1)] = np.inf
        return int(indices[np.argmin(d)])

    def PickSyllableButton_Callback(self):
        xs, ys, bs, _c = C.ginput([self.ASSLFeaturePlotAxis], 1)
        if not xs:
            return
        self.show_syllable(self._nearest_z(self.selected_indices(), xs[0], ys[0]))

    def _data_cursor_click(self, ev):
        if not self.DataCursorAction.isChecked() or ev.inaxes is None or ev.xdata is None:
            return
        F = self.D.FeatValues[:, [self.XVal, self.YVal]]
        d = np.nansum((F - [ev.xdata, ev.ydata]) ** 2, 1)
        num = int(np.argmin(d))
        self.show_syllable(num, ev.xdata, ev.ydata, info_extra=False)

    def MergeSyllsButton_Callback(self):
        self._save_old()
        s = C.inputdlg('Enter the syllables that need to be merged, separated by commas', 'Syllables to merge', parent=self)
        if not s:
            return
        sylls = [c for c in s.replace(' ', '').split(',') if c]
        sylls = [c[0] for c in sylls]
        if sylls:
            D = self.D
            D.SyllIndexLabels = ''.join(sylls[0] if c in sylls else c for c in D.SyllIndexLabels)
        self.replot_syll_features()
        self.reassign_syll_details()
        print('Finished merging syllables')

    def ChangeSyllLabelsButton_Callback(self):
        self._save_old()
        old = C.inputdlg('Enter the syllable that needs to be changed', 'Syllables to change', parent=self)
        new = C.inputdlg('Enter the new syllable label', 'New syllable label', parent=self)
        if old and new:
            self.D.SyllIndexLabels = self.D.SyllIndexLabels.replace(old[0], new[0])
        self.replot_syll_features()
        self.reassign_syll_details()
        print('Finished merging syllables')

    def ReturnSyllDataButton_Callback(self):
        from .main_window import MainWindow
        main = MainWindow.instance
        if main is not None:
            A, D = main.ASSL, self.D
            A.SyllLabels = list(D.SyllLabels)
            A.SyllOnsets = [o.copy() for o in D.SyllOnsets]
            A.SyllOffsets = [o.copy() for o in D.SyllOffsets]
            A.SyllIndexLabels = D.SyllIndexLabels
            C.msgbox('Returned edit syllable details to Auto Song Segment Label', parent=self)

    def _draw_polygon(self):
        """Left clicks add vertices; right click / Enter ends. Returns (x, y, lines)."""
        cv = self.ASSLFeaturePlotAxis
        ax = cv.ax
        xs, ys, lines = [], [], []
        while True:
            px, py, b, _c = C.ginput([cv], 1)
            if not b or b[0] == 3:
                break
            xs.append(px[0])
            ys.append(py[0])
            if len(xs) > 1:
                lines += ax.plot(xs[-2:], ys[-2:], 'y', lw=2)
                cv.draw_idle()
        if xs:
            lines += ax.plot([xs[-1], xs[0]], [ys[-1], ys[0]], 'y', lw=2)
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        return np.clip(xs, x0, x1), np.clip(ys, y0, y1), lines

    def _inpolygon(self, indices, x, y):
        from matplotlib.path import Path
        pts = self.D.FeatValues[np.ix_(indices, [self.XVal, self.YVal])]
        return Path(np.column_stack([x, y])).contains_points(pts, radius=1e-12)

    def _flash(self, idx, lines):
        ax = self.ASSLFeaturePlotAxis.ax
        h = ax.plot(self.D.FeatValues[idx, self.XVal], self.D.FeatValues[idx, self.YVal], 'yo', mew=2, mfc='none')
        self.ASSLFeaturePlotAxis.draw()
        loop = QtCore.QEventLoop()
        QtCore.QTimer.singleShot(2000 if not getattr(C, 'NO_WAIT', False) else 0, loop.quit)
        loop.exec_()
        for ln in lines + h:
            if ln.axes is not None:
                ln.remove()

    def RenameSelectSyllablesButton_Callback(self):
        self._save_old()
        x, y, lines = self._draw_polygon()
        idx = self.selected_indices()
        sel = idx[self._inpolygon(idx, x, y)] if len(x) > 2 else np.zeros(0, dtype=int)
        self._flash(sel, lines)
        new = C.inputdlg('Enter the new syllable label', 'New syllable label', parent=self)
        if new and len(sel):
            lab = list(self.D.SyllIndexLabels)
            for k in sel:
                lab[k] = new[0]
            self.D.SyllIndexLabels = ''.join(lab)
        self.replot_syll_features()
        self.reassign_syll_details()
        print('Finished renaming select syllables')

    def _delete_sylls(self, sylls):
        """Remove global syllables (0-based) from every per-syllable structure."""
        D = self.D
        sylls = np.unique(np.asarray(sylls, dtype=int))
        if len(sylls) == 0:
            return
        for f in np.unique(D.SyllIndices[sylls, 0]):
            fi = int(f) - 1
            nums = D.SyllIndices[sylls[D.SyllIndices[sylls, 0] == f], 1] - 1
            keep = np.setdiff1d(np.arange(len(D.SyllOnsets[fi])), nums)
            D.SyllOnsets[fi] = np.asarray(D.SyllOnsets[fi])[keep]
            D.SyllOffsets[fi] = np.asarray(D.SyllOffsets[fi])[keep]
            D.SyllLabels[fi] = ''.join(D.SyllLabels[fi][k] for k in keep if k < len(D.SyllLabels[fi]))
            for name, per_file in (D.Feats or {}).items():
                if per_file is not None and fi < len(per_file) and per_file[fi] is not None:
                    v = np.asarray(per_file[fi])
                    per_file[fi] = v[keep[keep < len(v)]]
            for name, per_file in (D.Raw or {}).items():
                if per_file is not None and fi < len(per_file) and per_file[fi] is not None:
                    per_file[fi] = [per_file[fi][k] for k in keep if k < len(per_file[fi])]
        keep = np.setdiff1d(np.arange(len(D.SyllIndexLabels)), sylls)
        D.SyllIndexLabels = ''.join(D.SyllIndexLabels[k] for k in keep)
        D.SyllIndices = D.SyllIndices[keep]
        D.FeatValues = D.FeatValues[keep]
        if D.RawFeatValues is not None and len(D.RawFeatValues):
            if isinstance(D.RawFeatValues, np.ndarray):
                D.RawFeatValues = D.RawFeatValues[keep]
            else:
                D.RawFeatValues = [D.RawFeatValues[k] for k in keep]
        for f in np.unique(D.SyllIndices[:, 0]):
            rows = np.nonzero(D.SyllIndices[:, 0] == f)[0]
            D.SyllIndices[rows, 1] = np.arange(1, len(rows) + 1)
        D.SyllIndices[:, 2] = np.arange(1, len(D.SyllIndices) + 1)

    def DeleteSelectSyllablesButton_Callback(self):
        self._save_old()
        x, y, lines = self._draw_polygon()
        idx = self.selected_indices()
        if len(x) > 1:
            sel = idx[self._inpolygon(idx, x, y)]
        elif len(x) == 1:
            sel = np.array([self._nearest_z(idx, x[0], y[0])])
        else:
            sel = np.zeros(0, dtype=int)
        self._flash(sel, lines)
        self._delete_sylls(sel)
        self.replot_syll_features()
        print('Finished deleting select syllables')

    def DeleteSyllLabelsButton_Callback(self):
        self._save_old()
        s = C.inputdlg('Enter the syllable that needs to be changed - only one', 'Syllables to delete', parent=self)
        if s:
            self._delete_sylls(self._label_indices(s[0]))
        self.replot_syll_features()
        self.reassign_syll_details()
        print('Finished deleting syllables with label %s' % (s or ''))

    def KMeansReClusterChosenSyllButton_Callback(self):
        D = self.D
        self._save_old()
        not_used = [D.ToBeUsedFeatures.index(f) for f in ('LogAmplitude', 'RMSAmplitude', 'FundamentalFrequency')
                    if f in D.ToBeUsedFeatures]
        use = [i for i in range(len(D.ToBeUsedFeatures)) if i not in not_used]
        sel = self._rows(self.SyllableListBox)
        if sel and 0 not in sel and len(sel) > 1:
            clusters = [self._label_indices(self.UniqueSylls[s - 1]) for s in sel]
            allidx = np.concatenate(clusters)
            Z = zscore(D.FeatValues)[np.ix_(allidx, use)]
            Z = np.nan_to_num(Z)
            ids = kmeans(Z, len(sel), self.DistanceMeasureTypePopupMenu.currentText())
            lab = list(D.SyllIndexLabels)
            reassigned = []
            for i in range(len(sel)):
                new = np.nonzero(ids == i)[0]
                diffs = np.array([abs(len(new) - len(c)) for c in clusters], dtype=float)
                diffs[reassigned] = 1e9
                k = int(np.argmin(diffs))
                for n in allidx[new]:
                    lab[n] = self.UniqueSylls[sel[k] - 1]
                reassigned.append(k)
            D.SyllIndexLabels = ''.join(lab)
        self.replot_syll_features()
        self.reassign_syll_details()

    def UndoLastChangeButton_Callback(self):
        D = self.D
        if len(D.OldSyllIndexLabels) == len(D.SyllIndices):
            D.SyllIndexLabels = D.OldSyllIndexLabels
        self.replot_syll_features()
        self.reassign_syll_details()
        print('Undid last change')
