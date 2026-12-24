"""Main window: load, segment, features, outputs, and opening every sub-window."""

import os

import numpy as np
import pytest

from conftest import EXPECTED_ONSETS_MS, N_SONGS, set_labels


def test_load_and_segment(main):
    A = main.ASSL
    assert A.nfiles() == N_SONGS
    for on in A.SyllOnsets:
        assert np.allclose(on, EXPECTED_ONSETS_MS, atol=2)   # noise differs per file
    assert A.SyllLabels == ['0' * 7] * N_SONGS


def test_navigation_and_zoom(main):
    main.NextFileButton_Callback()
    assert main.ASSL.FileIndex == 1
    main.XZoomSlider.setFloatValue(1.0)
    main.XZoomSlider_Callback()


def test_features_save_and_reload(main, capsys):
    A = main.ASSL
    main.CalculateFeaturesButton_Callback()
    assert A.FeatValues.shape == (7 * N_SONGS, len(A.ToBeUsedFeatures))
    assert A.SyllIndices[:3].tolist() == [[1, 1, 1], [1, 2, 2], [1, 3, 3]]
    # FundamentalFrequency was always NaN in MATLAB; check it now works
    ff = A.FeatValues[:7, A.ToBeUsedFeatures.index('FundamentalFrequency')]
    assert np.allclose(ff, [900, 1500, 2500, 900, 1500, 2500, 900], rtol=0.05)
    main.SaveFeatValsButton_Callback()
    capsys.readouterr()
    main.CalculateFeaturesButton_Callback()
    assert 'Loaded calculated feature values from existing files' in capsys.readouterr().out


def test_stale_feature_cache_is_not_reused(main, capsys):
    main.CalculateFeaturesButton_Callback()
    main.SaveFeatValsButton_Callback()
    main.ASSL.SyllOnsets[0] = main.ASSL.SyllOnsets[0][:-1]     # pretend re-segmentation
    main.ASSL.SyllOffsets[0] = main.ASSL.SyllOffsets[0][:-1]
    main.ASSL.SyllLabels[0] = main.ASSL.SyllLabels[0][:-1]
    capsys.readouterr()
    main.CalculateFeaturesButton_Callback()
    assert 'do not match' in capsys.readouterr().out
    assert main.ASSL.FeatValues.shape[0] == 7 * N_SONGS - 1


def test_outputs(main, songs):
    from assl import io as assl_io
    main.CalculateFeaturesButton_Callback()
    main.WriteNoteFilesButton_Callback()
    for i in range(N_SONGS):
        n = assl_io.load_note_file(main.ASSL.note_file(i))
        assert np.allclose(n['onsets'], main.ASSL.SyllOnsets[i])
    main.SaveExcelButton_Callback()
    main.SaveDataButton_Callback()
    out = os.listdir(os.path.join(os.getcwd(), 'ASSLNoteFiles'))
    assert any(f.endswith('.ASSLData.mat') for f in out)


def test_save_and_load_data(main, gui):
    from assl.state import ASSLData
    main.CalculateFeaturesButton_Callback()
    main.SaveDataButton_Callback()
    d = os.path.join(os.getcwd(), 'ASSLNoteFiles')
    fn = [f for f in os.listdir(d) if f.endswith('.ASSLData.mat')][0]
    B = ASSLData.load(os.path.join(d, fn))
    assert B.FileName == main.ASSL.FileName
    assert np.allclose(B.SyllOnsets[1], main.ASSL.SyllOnsets[1])
    assert np.allclose(B.FeatValues, main.ASSL.FeatValues, equal_nan=True)


@pytest.mark.parametrize('button', [
    'PlotFeaturesButton', 'AnalyzeSyllablesButton', 'ChooseSyllFFBoundariesButton', 'ShowResultsButton',
    'ReviewLabelsPushButton', 'ReviewLabellingwSubtractionButton', 'FixSyllBoundariesButton',
    'LabelSongsButton', 'PickBoutsButton'])
def test_open_sub_window(main, gui, qapp, button):
    set_labels(main)
    main.CalculateFeaturesButton_Callback()
    n = len(main.children_windows)
    getattr(main, button + '_Callback')()
    qapp.processEvents()
    assert len(main.children_windows) == n + 1, gui.msgs


def test_summary_report(main):
    set_labels(main)
    main.GenerateSummaryButton_Callback()
    png = os.path.join(os.getcwd(), 'ASSLNoteFiles', 'filelist.txt.ASSL.Summary.png')
    assert os.path.getsize(png) > 10000
