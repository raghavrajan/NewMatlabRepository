"""Template-match results window: port of ASSLTemplateMatchPlotResults.m/.fig + ASSLTMPFPlotData.m."""

import numpy as np

from . import common as C
from .plot_features import FeatureScatterBase

FIG_W, FIG_H = 199.83, 50.0


def _ch(pos, w=FIG_W, h=FIG_H):
    """MATLAB character-unit position -> normalized position in a parent of w x h chars."""
    return [pos[0] / w, pos[1] / h, pos[2] / w, pos[3] / h]


class TemplateMatchPlotResultsWindow(FeatureScatterBase):
    def __init__(self, FeatVals, FeatNames, DataStruct, parent=None):
        super().__init__('ASSLTemplateMatchPlotResults', size_chars=(FIG_W, FIG_H), parent=parent)
        self._init_data(FeatVals, FeatNames, DataStruct)
        B = C.button
        p1 = self.place(C.Panel('Features to plot'), _ch([3.8333, 16.2143, 28.1667, 32.7857]))
        pw, ph = 28.1667, 32.7857
        self.XListBox = p1.place(C.listbox(cb=self.XListBox_Callback), _ch([5.1667, 16.3571, 18.1667, 12.9443], pw, ph))
        self.YListBox = p1.place(C.listbox(cb=self.YListBox_Callback), _ch([5.2, 0.7637, 18.2, 12.9443], pw, ph))
        p1.place(C.text_label('Y-Axis'), _ch([5.2, 14.1209, 18.2, 1.0769], pw, ph))
        p1.place(C.text_label('X-Axis'), _ch([5.2, 29.478, 18.2, 1.0769], pw, ph))
        self.FeatureAxis = C.place_axes(self, _ch([41.8333, 17.7857, 83.1667, 31.0714]), margins=(60, 45, 8, 8))
        self.SpecAxis = C.place_axes(self, _ch([141.5, 32.0714, 33.5, 12.4286]), margins=(2, 2, 2, 2))
        self.AmpAxis = C.place_axes(self, _ch([141.5, 17.7857, 33.5, 12.4286]), margins=(55, 38, 4, 4))
        self.place(B('<<', self.PrevSyllButton_Callback), _ch([151.3333, 45.0714, 5.6667, 1.6429]))
        self.place(B('>>', self.NextSyllButton_Callback), _ch([160.1667, 45.0714, 5.6667, 1.6429]))
        self.SyllableNoText = self.place(C.text_label('Syllable No :'), _ch([138.6667, 47.6429, 44.6667, 1.1429]))
        self.SyllableStatsText = self.place(C.text_label('Syllable match values'), _ch([141.5, 3.4286, 33.5, 7.2143]))
        self.place(B('Pick syllable', self.PickSyllableButton_Callback), _ch([146.8333, 11.5714, 23.1667, 2.6429]))
        self.TemplateSpecAxis = C.place_axes(self, _ch([41.5, 3.4286, 33.5, 10.8571]), margins=(25, 18, 4, 4))
        p4 = self.place(C.Panel('Templates'), _ch([4.0, 3.1429, 28.1667, 11.7143]))
        self.TemplateListBox = p4.place(C.listbox(cb=self.TemplateListBox_Callback),
                                        _ch([5.1667, 0.5, 18.1667, 9.5], 28.1667, 11.7143))
        self.TemplateMatchHistAxis = C.place_axes(self, _ch([91.3333, 3.3571, 33.5, 10.8571]), margins=(35, 25, 4, 4))
        # MakeTemplate callbacks exist in the MATLAB code but have no controls in this figure
        self.TemplateFileNameEdit = C.edit('')
        self.SyllableLabelEdit = C.edit('')

        self.templates = DataStruct.Templates[0] if DataStruct.Templates else []
        labels = [t[0][0]['Label'] for t in self.templates]
        self.TemplateListBox.blockSignals(True)
        self.TemplateListBox.addItems([str(l) for l in labels])
        self.TemplateListBox.setCurrentRow(0)
        self.TemplateListBox.blockSignals(False)
        self.TemplateIndex = 0
        self._fill_lists()
        self.plot_all()

    def template_label(self):
        it = self.TemplateListBox.item(self.TemplateIndex)
        return it.text() if it is not None else None

    def highlight_indices(self):
        lab = self.template_label()
        sil = self.DataStruct.SyllIndexLabels or ''
        if not lab:
            return None
        return np.array([i for i, c in enumerate(sil) if c == lab[0]], dtype=int)

    def plot_all(self):
        super().plot_all()
        self.plot_template()

    def plot_template(self):
        cv = self.TemplateSpecAxis
        cv.clear()
        if self.templates:
            warps = self.templates[self.TemplateIndex][0]
            w = warps[min(3, len(warps) - 1)]['MotifTemplate']
            if np.size(w) and min(w.shape) >= 2:
                cv.ax.contourf(w, cmap='jet')
        cv.draw_idle()
        # Histogram of match values to this template (commented out in the
        # MATLAB code; shown here when template matching results exist).
        hv = self.TemplateMatchHistAxis
        hv.clear()
        M = [m for m in (self.DataStruct.SyllableTemplateMatches or []) if m is not None and np.size(m)]
        if M:
            M = np.vstack([np.atleast_2d(m) for m in M])
            if self.TemplateIndex < M.shape[1]:
                v = M[:, self.TemplateIndex]
                v = v[np.isfinite(v)]
                if v.size:
                    edges = np.arange(0, np.nanmax(M) + 0.1, 0.1)
                    h, _ = np.histogram(v, edges)
                    hv.ax.plot(edges[:-1], h, 'k')
                    hv.ax.autoscale(tight=True)
            self._update_stats(M)
        hv.draw_idle()

    def _update_stats(self, M):
        D = self.DataStruct
        if D.SyllIndices is None or len(D.SyllIndices) == 0 or self.SyllIndex >= M.shape[0]:
            return
        labels = [t[0][0]['Label'] for t in self.templates]
        vals = M[self.SyllIndex]
        self.SyllableStatsText.setText('Syllable match values\n' + '  '.join(
            '%s: %.2f' % (l, v) for l, v in zip(labels, vals)))

    def TemplateListBox_Callback(self):
        self.TemplateIndex = max(self.TemplateListBox.currentRow(), 0)
        self.plot_all()
