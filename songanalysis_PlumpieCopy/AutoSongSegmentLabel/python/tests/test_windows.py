"""The other sub-windows: label songs + templates, pick bouts, features,
FF boundaries, boundary adjustment, syllable analysis and subtraction."""

import os

import numpy as np
import pytest
import scipy.io as sio

from conftest import N_SONGS, set_labels


def _show(win, qapp):
    win.show()
    qapp.processEvents()
    return win


# ----------------------------------------------------------------------
# Label songs, template creation, template matching
# ----------------------------------------------------------------------
def test_label_songs_templates_and_template_matching(main, gui, qapp, tmp_path):
    from assl.gui.label_songs import LabelSongsWindow
    ls = _show(LabelSongsWindow(main.ASSL.copy()), qapp)
    gui.clicks = [(0, ord(c)) for c in 'abcabca'] + [(0, ord('q'))]
    ls.EditSyllLabelButton_Callback()                     # "Insert Syllable Labels"
    assert ls.labels == 'abcabca'

    tdir = str(tmp_path / 'templates')
    os.makedirs(tdir)
    gui.getdir = tdir
    ls.MakeAllSyllTemplatesButton_Callback()
    tfile = 'song0.wav.SyllTemplates.0.template.mat'
    assert sorted(os.listdir(tdir)) == ['SyllableTemplates.png', tfile, tfile + '.SyllableTemplates.png']

    # specific-sequence templates: 'bc' occurs twice in 'abcabca'
    gui.answers = ['bc']
    ls.MakeSpecificSeqTemplatesButton_Callback()
    assert os.path.exists(os.path.join(tdir, 'song0.wav.bc.1.template.mat'))
    assert os.path.exists(os.path.join(tdir, 'song0.wav.bc.2.template.mat'))

    # remove the note file written above so that no file is "already done"
    for i in range(N_SONGS):
        if os.path.exists(main.ASSL.note_file(i)):
            os.remove(main.ASSL.note_file(i))
    gui.getfile = (tfile, tdir)
    main.LoadTemplatesButton_Callback()
    t = main.ASSL.Templates[0]
    assert [x[0][0]['Label'] for x in t] == ['a', 'b', 'c']
    assert len(t[0][0]) == 9                               # 9 time warps (-6:2:10 %)
    main.DoTemplateMatchingButton_Callback()
    assert main.ASSL.SyllLabels == ['abcabca'] * N_SONGS
    M = main.ASSL.SyllableTemplateMatches[0]
    assert np.all(np.argmax(M, axis=1) == [0, 1, 2, 0, 1, 2, 0])

    # results window with the template list and match values
    main.CalculateFeaturesButton_Callback()
    from assl.gui.tm_plot_results import TemplateMatchPlotResultsWindow
    tm = _show(TemplateMatchPlotResultsWindow(main.ASSL.FeatValues, list(main.ASSL.ToBeUsedFeatures), main.ASSL), qapp)
    tm.TemplateListBox.setCurrentRow(1)
    assert len(tm.highlight_indices()) == 2 * N_SONGS      # 'b' twice per file
    assert tm.SyllableStatsText.text().startswith('Syllable match values\na:')


# ----------------------------------------------------------------------
def test_pick_bouts(main, gui, qapp, tmp_path):
    from assl.gui.pick_bouts import PickBoutsWindow
    pb = _show(PickBoutsWindow(main.ASSL.copy()), qapp)
    assert [len(b) for b in pb.BoutOnsetsOffsets] == [1] * N_SONGS
    assert pb.SongFileNameTextLabel.text().endswith('; 3 bouts')
    gui.clicks = [(0, ord('n')), (0.6, 1), (0, ord('q'))]  # next file, delete its bout
    pb.PickBoutEdgesButton_Callback()
    assert pb.F == 1 and len(pb.BoutOnsetsOffsets[1]) == 0
    assert pb.SongFileNameTextLabel.text().endswith('; 2 bouts')
    pb.InterBoutIntervalEdit.setText('0.2')
    pb.InterBoutIntervalEdit_Callback()
    pb.ReCalcBoutEdgesButton_Callback()
    assert [len(b) for b in pb.BoutOnsetsOffsets] == [2] * N_SONGS
    gui.getdir = str(tmp_path)
    pb.SaveBoutNoteFilesButton_Callback()
    m = sio.loadmat(str(tmp_path / 'BoutNoteFiles' / 'song0.wav.not.mat'), squeeze_me=True)
    assert str(m['labels']) == 'BB' and m['min_int'] == 200


# ----------------------------------------------------------------------
def test_plot_features(main, gui, qapp):
    from assl.gui.plot_features import PlotFeaturesWindow
    main.CalculateFeaturesButton_Callback()
    A = main.ASSL
    pf = _show(PlotFeaturesWindow(A.FeatValues, list(A.ToBeUsedFeatures), A), qapp)
    pf.XListBox.setCurrentRow(2)
    pf.YListBox.setCurrentRow(1)
    pf.NextSyllButton_Callback()
    assert pf.SyllIndex == 1
    X = A.FeatValues
    gui.clicks = [(X[5, 2], X[5, 1], 1)]
    pf.PickSyllableButton_Callback()
    assert pf.SyllIndex == 5 and pf.SyllableNoText.text() == 'Syllable # : 6 of 21 syllables'
    pf.TemplateFileNameEdit.setText('tmpl1')
    pf.SyllableLabelEdit.setText('a')
    pf.MakeTemplateButton_Callback()
    m = sio.loadmat(os.path.join(A.StartDir, 'Templates', 'tmpl1.mat'), squeeze_me=True)
    S = m['MotifTemplate']
    assert S.ndim == 2 and abs(S.mean()) < 1e-6 and str(m['SyllableLabel']) == 'a'


# ----------------------------------------------------------------------
def test_choose_ff_boundaries(main, gui, qapp):
    from assl.gui.choose_ff import ChooseSyllFFBoundariesWindow
    main.CalculateFeaturesButton_Callback()
    cf = _show(ChooseSyllFFBoundariesWindow(main.ASSL.copy()), qapp)
    true_ff = np.tile([900, 1500, 2500, 900, 1500, 2500, 900], N_SONGS)
    assert np.allclose(cf.FF, true_ff, rtol=0.05)
    cf.StartLimitEdit.setText('25')
    cf.EndLimitEdit.setText('75')
    cf.MinFFEdit.setText('500')
    cf.MaxFFEdit.setText('3000')
    cf.ReCalculateButton_Callback()
    assert np.allclose(cf.FF, true_ff, rtol=0.02)
    cf.NextButton_Callback()
    assert cf.SyllableIdentityLabel.text().endswith('4:6 of 21')
    cf.DoneButton_Callback()                                # only one label ('0')
    col = main.ASSL.ToBeUsedFeatures.index('FundamentalFrequency')
    assert np.allclose(main.ASSL.FeatValues[:, col], cf.FF)
    assert gui.msgs[-1] == 'Returned syllable boundary information to Auto Song Segment Label'


# ----------------------------------------------------------------------
@pytest.mark.parametrize('method', ['AdjustWithCorrelations', 'ThresholdAdjust', 'FirstDerivAdjust',
                                    'SecondDerivAdjust', 'FWHMAdjust'])
def test_adjust_boundaries(main, gui, qapp, method):
    from assl.gui.adjust_boundaries import AdjustSyllableBoundariesWindow
    set_labels(main)
    ab = _show(AdjustSyllableBoundariesWindow(main), qapp)
    assert ab.UniqueSyllLabels == ['a', 'b', 'c']
    gui.answers = [-45]
    getattr(ab, method + 'Button_Callback')()
    adj = np.vstack([sd['Adjust'] for sd in ab.SyllData])
    assert adj.shape == (21, 2) and np.all(np.isfinite(adj)) and np.all(np.abs(adj) < 30)
    ab.SyllableListBox.setCurrentRow(2)
    ab.ReturnAdjBoundariesButton_Callback()
    A = main.ASSL
    for sd in ab.SyllData:
        for (fi, si), (d_on, d_off) in zip(sd['FileSyllIndices'], sd['Adjust']):
            assert A.AdjSyllOnsets[fi][si] == pytest.approx(A.SyllOnsets[fi][si] + d_on)
            assert A.AdjSyllOffsets[fi][si] == pytest.approx(A.SyllOffsets[fi][si] + d_off)


def test_adjust_threshold_moves_onsets_to_crossing(main, gui, qapp):
    from assl.gui.adjust_boundaries import AdjustSyllableBoundariesWindow
    set_labels(main)
    ab = _show(AdjustSyllableBoundariesWindow(main), qapp)
    gui.answers = [-45]          # below the -30 dB segmentation threshold
    ab.ThresholdAdjustButton_Callback()
    adj = np.vstack([sd['Adjust'] for sd in ab.SyllData])
    assert np.all(adj[:, 0] <= 0) and np.all(adj[:, 1] >= 0)   # boundaries widen


# ----------------------------------------------------------------------
def test_analyze_syllables(main, gui, qapp):
    from assl.gui.analyze_syllables import AnalyzeSyllablesWindow
    set_labels(main)
    main.CalculateFeaturesButton_Callback()
    a = _show(AnalyzeSyllablesWindow(main.ASSL.copy()), qapp)
    D = a.D
    assert D.SyllIndexLabels == 'abcabca' * N_SONGS
    a.XListBox.setCurrentRow(1)
    a.YListBox.setCurrentRow(2)
    a.ConfEllipseListBox.item(0).setSelected(True)
    a.PrevNextSyllListBox.item(1).setSelected(True)

    X = D.FeatValues
    gui.clicks = [(X[3, 1], X[3, 2], 1)]
    a.PickSyllableButton_Callback()
    assert 'SyllNo.' in a.SyllInfoText.text()

    a.CalSyllTransProbButton_Callback()
    # rows Q a b c; columns Q a b c q: a->b 2/3, a->q 1/3, b->c 1, c->a 1
    assert np.allclose(a.SyllTransitionProb[1], [0, 0, 2 / 3, 0, 1 / 3])
    assert np.allclose(a.SyllTransitionProb[2], [0, 0, 0, 1, 0])

    gui.answers = ['a,b']
    a.MergeSyllsButton_Callback()
    assert D.SyllIndexLabels == 'aacaaca' * N_SONGS and D.SyllLabels[0] == 'aacaaca'
    a.UndoLastChangeButton_Callback()
    assert D.SyllIndexLabels == 'abcabca' * N_SONGS

    gui.answers = ['c', 'x']
    a.ChangeSyllLabelsButton_Callback()
    assert D.SyllIndexLabels == 'abxabxa' * N_SONGS

    # lasso every point (polygon bigger than the data), rename to 'z'
    xs, ys = X[:, 1], X[:, 2]
    pad = 10 * (np.ptp(xs) + np.ptp(ys) + 1)
    gui.clicks = [(xs.min() - pad, ys.min() - pad, 1), (xs.max() + pad, ys.min() - pad, 1),
                  (xs.max() + pad, ys.max() + pad, 1), (xs.min() - pad, ys.max() + pad, 1), (0, 0, 3)]
    gui.answers = ['z']
    a.SyllableListBox.clearSelection()
    a.SyllableListBox.item(0).setSelected(True)
    a.ASSLFeaturePlotAxis.ax.set_xlim(xs.min() - 2 * pad, xs.max() + 2 * pad)
    a.ASSLFeaturePlotAxis.ax.set_ylim(ys.min() - 2 * pad, ys.max() + 2 * pad)
    a.RenameSelectSyllablesButton_Callback()
    assert set(D.SyllIndexLabels) == {'z'}
    a.UndoLastChangeButton_Callback()

    gui.answers = ['x']
    a.DeleteSyllLabelsButton_Callback()
    assert len(D.SyllIndexLabels) == 15 and D.FeatValues.shape[0] == 15
    assert [len(o) for o in D.SyllOnsets] == [5] * N_SONGS
    assert D.SyllIndices[:, 2].tolist() == list(range(1, 16))
    a.ReturnSyllDataButton_Callback()
    assert main.ASSL.SyllLabels == ['ababa'] * N_SONGS


def test_kmeans_recluster(main, gui, qapp):
    from assl.gui.analyze_syllables import AnalyzeSyllablesWindow
    set_labels(main)
    main.CalculateFeaturesButton_Callback()
    a = _show(AnalyzeSyllablesWindow(main.ASSL.copy()), qapp)
    a.SyllableListBox.clearSelection()
    a.SyllableListBox.item(1).setSelected(True)   # a
    a.SyllableListBox.item(3).setSelected(True)   # c
    a.KMeansReClusterChosenSyllButton_Callback()
    lab = np.array(list(a.D.SyllIndexLabels))
    # the 'a' and 'c' syllables are separated into two clusters again
    # (MATLAB matches clusters to labels by size, so the names may swap)
    is_a = np.array(list('abcabca' * N_SONGS)) == 'a'
    is_c = np.array(list('abcabca' * N_SONGS)) == 'c'
    assert len(set(lab[is_a])) == 1 and len(set(lab[is_c])) == 1 and lab[is_a][0] != lab[is_c][0]


# ----------------------------------------------------------------------
def test_subtraction(main, gui, qapp, tmp_path):
    from assl.gui.review_subtraction import ReviewTemplateMatchingSubtractionWindow as W
    r = _show(W(main.ASSL.copy()), qapp)
    on, off = r.onsets / 1000, r.offsets / 1000
    gui.clicks = [((on[1] + off[1]) / 2, 1), ((on[2] + off[2]) / 2, 3), None]
    gui.answers = [str(tmp_path / 'sub.template.mat')]
    r.CreateSubtractionTemplate_Callback()
    gui.getfile = ('sub.template.mat', str(tmp_path))
    r.ChooseSubtractionTemplate_Callback()
    tmpl, fs = r.SubTemplate
    # syllables 2-3 plus 0.1 s before and after
    assert len(tmpl) / fs == pytest.approx(off[2] - on[1] + 0.2, abs=0.002)

    r.MatchTemplateToggle.setChecked(False)               # as MATLAB
    gui.clicks = [((on[1] + off[1]) / 2, 1)]
    r.SubtractTemplate_Callback()
    raw, fs, _t, _la = r.file_data()
    a = r.TemplateAlignment - 1
    assert r.TemplateAlignment == int(np.ceil((on[1] - 0.1) * fs))
    assert np.sqrt(np.mean(r.NewRawData[a:a + len(tmpl)] ** 2)) < 1e-12
    assert gui.played
    r.IncreaseAlignmentButton_Callback()
    assert r.TemplateAlignment - 1 == a + round(fs / 1000)
    r.DecreaseAlignmentButton_Callback()
    assert r.TemplateAlignment - 1 == a


def test_matched_subtraction_window(main, gui, qapp, tmp_path, monkeypatch):
    """Template at another volume, polarity and sampling rate."""
    from scipy.signal import resample_poly
    from assl.gui import common as C
    from assl.gui.review_subtraction import ReviewTemplateMatchingSubtractionWindow as W
    r = _show(W(main.ASSL.copy()), qapp)
    on, off = r.onsets / 1000, r.offsets / 1000
    raw, fs, _t, _la = r.file_data()
    a, b = int((on[1] - 0.1) * fs), int((off[2] + 0.1) * fs)
    sio.savemat(str(tmp_path / 'other.mat'), {'RawData': -0.4 * resample_poly(raw[a:b], 1, 2), 'Fs': fs / 2})
    gui.getfile = ('other.mat', str(tmp_path))
    r.ChooseSubtractionTemplate_Callback()
    gui.clicks = [((on[1] + off[1]) / 2, 1)]
    r.SubtractTemplate_Callback()
    assert not gui.msgs
    assert 'resampled' in r.InstructionsTextLabel.text() and 'removed' in r.InstructionsTextLabel.text()
    s = slice(int(on[1] * fs), int(off[2] * fs))
    assert np.std(r.NewRawData[s]) < 0.1 * np.std(raw[s])
    # outside the playback nothing changes
    assert np.allclose(r.NewRawData[:a - 4410], raw[:a - 4410] - np.median(raw))
    # Play axis and Play portion play the sound on screen
    heard = []
    monkeypatch.setattr(C, 'soundsc', lambda data, fs: heard.append(np.array(data)))
    r.ReviewSpecAxis.ax.set_xlim(on[1], off[1])
    r.PlayFileButton_Callback()
    gui.clicks = [(on[1], 1), (off[1], 3), None]
    r.PlayPortionButton_Callback()
    i, j = int(np.ceil(on[1] * fs)), int(np.floor(off[1] * fs))
    for h in heard:
        assert abs(len(h) - (j - i)) < 3 and np.allclose(h[:j - i - 3], r.NewRawData[i - 1:j - 4])
    assert len(heard) == 2
    # drawn in high resolution, and the button says so; low resolution then
    # shows the subtracted sound too
    assert r.LoResHiResToggle.isChecked() and r.LoResHiResToggle.text() == 'High Res Spectrogram'
    r.LoResHiResToggle.click()
    r.draw_resolution()
    assert r._shown[0] is r.NewRawData and r._drawn_res == 0
    before = r.TemplateAlignment
    r.IncreaseAlignmentButton_Callback()
    assert r.TemplateAlignment == before + round(fs / 1000)
    # enter instead of a click: finds the template anywhere in the file
    found = r.TemplateAlignment
    gui.clicks = [None]
    r.SubtractTemplate_Callback()
    assert abs(r.TemplateAlignment - (found - round(fs / 1000))) <= 2 and not gui.msgs
    assert np.std(r.NewRawData[s]) < 0.1 * np.std(raw[s])
    # saving: same length and amplitudes, never over the original recording
    import soundfile as sf
    source = os.path.join(r.R.FileDir[r.F], r.R.FileName[r.F])
    original = open(source, 'rb').read()
    suggested = []

    def pick_original(parent, title, filt, start):
        suggested.append(start)
        return os.path.basename(source), os.path.dirname(source)

    monkeypatch.setattr(C, 'uiputfile', pick_original)
    r.SaveSubtractedSound_Callback()
    assert suggested == [source[:-4] + '_templatesubtracted.wav']
    assert 'overwrite' in gui.msgs.pop() and open(source, 'rb').read() == original
    monkeypatch.setattr(C, 'uiputfile', lambda *a, **k: ('clean', str(tmp_path)))
    r.SaveSubtractedSound_Callback()
    saved, saved_fs = sf.read(str(tmp_path / 'clean.wav'))
    assert saved_fs == fs and np.allclose(saved, r.NewRawData, atol=1e-6)
    rest, _fs = sf.read(str(tmp_path / 'clean_restsubtracted.wav'))
    assert np.allclose(rest + saved, raw - np.median(raw), atol=1e-6)
    assert not np.any(rest[:a - 4410])                    # silent outside the playback
    # an existing playback file is not replaced without asking
    (tmp_path / 'x_restsubtracted.wav').write_bytes(b'keep')
    monkeypatch.setattr(C, 'uiputfile', lambda *a, **k: ('x_templatesubtracted.wav', str(tmp_path)))
    r.SaveSubtractedSound_Callback()
    assert 'already exists' in gui.msgs.pop() and not (tmp_path / 'x_templatesubtracted.wav').exists()
    monkeypatch.setattr(C, 'uiputfile', lambda *a, **k: ('clean', str(tmp_path)))
    r.SaveSubtractedSound_Callback()                      # 'clean' -> existing clean.wav
    assert 'already exists' in gui.msgs.pop()
    # an alignment found in one file is not applied to the next
    before = r.TemplateAlignment
    r.replot()                                            # recording on screen again
    heard.clear()
    r.PlayFileButton_Callback()
    assert np.array_equal(heard[0], raw[int(np.ceil(r.ZoomSpecAxisLimits[0] * fs)) - 1:][:len(heard[0])])
    r.NextFileButton_Callback()
    r.PlayFileButton_Callback()
    assert np.array_equal(heard[1], r.file_data()[0][:len(heard[1])])
    r.SaveSubtractedSound_Callback()
    assert 'first' in gui.msgs.pop()
    r.IncreaseAlignmentButton_Callback()
    assert r.TemplateAlignment == before


def test_analyze_syllables_y_labels_visible(main, gui, qapp):
    """No y label or tick label is cut off or behind a panel, for any feature."""
    from assl.gui import common as C
    from assl.gui.analyze_syllables import AnalyzeSyllablesWindow
    set_labels(main)
    main.CalculateFeaturesButton_Callback()
    a = _show(AnalyzeSyllablesWindow(main.ASSL.copy()), qapp)
    a.PrevNextSyllListBox.item(1).setSelected(True)
    X = a.D.FeatValues
    gui.clicks = [(X[3, 0], X[3, 0], 1)]
    a.PickSyllableButton_Callback()
    panels = [c for c in a.children() if isinstance(c, C.Panel)]
    for size in ((800, 570), (1500, 900)):
        a.resize(*size)
        qapp.processEvents()
        for k in range(len(a.FeatNames)):
            a.YListBox.setCurrentRow(k)
            for cv in (a.ASSLFeaturePlotAxis, a.ASSLNextSyllAxis, a.SyllAmpWF):
                assert not any(p.geometry().intersects(cv.geometry()) for p in panels)
                cv.draw()
                box = cv.ax.yaxis.get_tightbbox(cv.get_renderer())
                assert cv.ax.get_ylabel() and box.x0 >= 0
                name = cv.ax.yaxis.label.get_window_extent(cv.get_renderer())
                assert name.y0 >= 0 and name.y1 <= cv.fig.bbox.height
