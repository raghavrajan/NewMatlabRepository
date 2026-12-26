"""Review labelling window (ASSLReviewTemplateMatching) editing operations.

Clicks are given in seconds (x) with button 1 = left, 3 = right, or a key code.
Synthetic syllable onsets (ms): 504, 704, 1001, 1305, 1553, 1851, 3004.
"""

import numpy as np
import pytest


@pytest.fixture
def review(main, qapp):
    from assl.gui.review_template_matching import ReviewTemplateMatchingWindow
    r = ReviewTemplateMatchingWindow(main.ASSL.copy())
    r.show()
    qapp.processEvents()
    return r


def test_delete_and_undo(review, gui):
    gui.clicks = [(0.55, 1)]
    review.DeleteSyllButton_Callback()
    assert len(review.onsets) == 6 and round(review.onsets[0]) == 704
    review.UndoPreviousButton_Callback()
    assert len(review.onsets) == 7 and round(review.onsets[0]) == 504


def test_merge(review, gui):
    gui.clicks = [(0.55, 1), (0.75, 1), (0.8, ord('m'))]
    review.MergeSyllButton_Callback()
    assert review.labels == 'm00000'
    assert round(review.offsets[0]) == round(review.R.SyllOffsets[0][0]) and round(review.onsets[1]) == 1001


def test_edit_label(review, gui):
    gui.clicks = [(0.75, 1), (0, ord('x'))]
    review.EditSyllLabelButton_Callback()
    assert review.labels == '0x00000'


def test_add_syllable(review, gui):
    gui.clicks = [(2.5, 1), (0, ord('n'))]
    gui.answers = [-60]
    review.AddSyllButton_Callback()
    assert len(review.onsets) == 8
    assert review.labels[6] == 'n'      # sorted in time: before the syllable at 3 s
    assert review.onsets[6] < 2500 < review.offsets[6]


def test_add_inside_syllable_is_refused(review, gui):
    gui.clicks = [(0.55, 1), (0, ord('n'))]
    gui.answers = [-60]
    review.AddSyllButton_Callback()
    assert len(review.onsets) == 7 and gui.msgs == ['Click outside a syllable']


def test_merge_then_split(review, gui):
    # merge the first two syllables (with the silent gap between them) ...
    gui.clicks = [(0.55, 1), (0.75, 1), (0, ord('m'))]
    review.MergeSyllButton_Callback()
    assert len(review.onsets) == 6
    # ... and split them again at the segmentation threshold
    gui.clicks = [(0.55, 1)]
    gui.answers = [-30]
    review.SplitSyllButton_Callback()
    assert len(review.onsets) == 7
    assert np.allclose(review.onsets[:2], [504, 704], atol=5)   # single vs two-threshold segmentation
    assert review.labels[:2] == 'mm'


def test_change_specific_labels_within_limits(review, gui):
    review.labels = 'abababa'
    gui.clicks = [(0.2, 1), (1.5, 3), None]
    gui.answers = ['a', 'z']
    review.ChangeSpecificLabelsWithinLimitsButton_Callback()
    # only the 'a's with onsets inside 0.2-1.5 s change
    assert review.labels == 'zbzbaba'


def test_delete_within_limits(review, gui):
    gui.clicks = [(0.6, 1), (1.6, 3), None]
    review.DeleteSyllsWithinLimitsButton_Callback()
    assert np.round(review.onsets).astype(int).tolist() == [504, 1851, 3004]


def test_limits_cancelled_with_q(review, gui):
    gui.clicks = [(0.6, 1), (1.6, 3), (0, ord('q'))]
    review.DeleteSyllsWithinLimitsButton_Callback()
    assert len(review.onsets) == 7


def test_time_stepping(review):
    review.TimeStepEdit.setText('2')
    review.TimeStepEdit_Callback()
    review.NextTimeButton_Callback()
    z = review.ZoomSpecAxisLimits
    assert z[0] == pytest.approx(0, abs=1e-3) and z[1] == pytest.approx(2, abs=1e-3)
    review.NextTimeButton_Callback()
    z = review.ZoomSpecAxisLimits
    assert z[0] == pytest.approx(1.8, abs=1e-3) and z[1] == pytest.approx(3.8, abs=1e-3)


def test_label_continuously(review, gui):
    review.TimeStepEdit.setText('2')
    review.TimeStepEdit_Callback()
    review.NextTimeButton_Callback()
    gui.clicks = [(0, ord('a')), (0, ord('b')), (0, ord('c')), (1.32, 1), (0, ord('d')), (0, ord('q'))]
    review.LabelSyllsContinuousButton_Callback()
    assert review.labels == 'abcd000'


def test_resegment(review, gui):
    gui.answers = [-20, -25]
    review.ResegmentButton_Callback()
    assert len(review.onsets) == 7 and review.labels == '0' * 7


def test_delete_all_and_lo_res(review):
    review.LoResHiResToggle.setChecked(True)
    review.LoResHiResToggle_Callback()
    review.DeleteAllSyllButton_Callback()
    assert len(review.onsets) == 0


def test_play_portion(review, gui):
    gui.clicks = [(0.5, 1), (1.0, 3), None]
    review.PlayPortionButton_Callback()
    assert gui.played and abs(gui.played[0][0] - 0.5 * 44100) < 2


def test_return_to_main(review, main, gui):
    gui.clicks = [(0.75, 1), (0, ord('x'))]
    review.EditSyllLabelButton_Callback()
    review.NextFileButton_Callback()
    assert review.F == 1
    review.ReturnEditedSyllablesButton_Callback()
    assert main.ASSL.SyllLabels[0] == '0x00000'
    assert gui.msgs[-1] == 'Returned edit syllable details to Auto Song Segment Label'


def test_resolution_toggle(review, qapp, monkeypatch):
    """Text follows every click at once; quick clicks draw only the last choice."""
    import time
    from assl.gui import common as C
    computed = []
    original = C.song_spectrogram
    monkeypatch.setattr(C, 'song_spectrogram', lambda s, fs, mode: computed.append(mode) or original(s, fs, mode))

    def settle():
        end = time.time() + 0.3
        while time.time() < end:
            qapp.processEvents()

    button, image = review.LoResHiResToggle, review.ReviewSpecAxis.spec_image
    ax = review.ReviewSpecAxis.ax
    ax.set_xlim(0.5, 1.5)                                   # zoomed with the toolbar
    n_low = image.get_array().shape[1]
    for k in range(5):
        button.click()
        assert button.text() == ('High Res Spectrogram' if k % 2 == 0 else 'Low Res Spectrogram')
    assert computed == []
    settle()
    assert computed == ['hi'] and image.get_array().shape[1] > 5 * n_low
    assert ax.get_xlim() == (0.5, 1.5) and review.ReviewSpecAxis.spec_image is image
    button.click()
    settle()
    button.click()
    settle()
    assert computed == ['hi'] and button.isChecked()       # both kept in memory
    button.click()
    button.click()
    settle()
    assert image.get_array().shape[1] > 5 * n_low           # back where it was
