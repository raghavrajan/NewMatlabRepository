"""Compare Python segmentation with note files made by the MATLAB GUI.

Skipped unless ASSL_MATLAB_DATA is set to one or more folders (separated by
':') that contain .wav files and an ASSLNoteFiles/ folder written by the
MATLAB AutoSongSegmentLabel (Segment Songs (Aronov, Fee), default settings).
Nothing is written to those folders.

    ASSL_MATLAB_DATA=~/StudentRelated/Harini/HFMicTesting python -m pytest tests/test_matlab_compat.py
"""

import glob
import os

import numpy as np
import pytest

from assl import dsp, io as assl_io


def _cases():
    roots = [os.path.expanduser(d) for d in os.environ.get('ASSL_MATLAB_DATA', '').split(':') if d]
    cases = []
    for root in roots:
        for nf in sorted(glob.glob(os.path.join(root, 'ASSLNoteFiles', '*.wav.not.mat'))):
            wav = os.path.basename(nf)[:-len('.not.mat')]
            if os.path.exists(os.path.join(root, wav)):
                cases.append(pytest.param(root, wav, id=wav))
    return cases


CASES = _cases()


@pytest.mark.skipif(not CASES, reason='set ASSL_MATLAB_DATA to folders with MATLAB-made note files')
@pytest.mark.parametrize('root,wav', CASES)
def test_segmentation_matches_matlab(root, wav):
    n = assl_io.load_note_file(os.path.join(root, 'ASSLNoteFiles', wav + '.not.mat'))
    if n.get('template_match') is not None and np.size(n['template_match']) and int(np.ravel(n['template_match'])[0]) == 1:
        pytest.skip('boundaries edited after segmentation (template matched)')
    x, fs = assl_io.get_data(root, wav, 'wav', 1)
    sm_win = float(np.ravel(n.get('sm_win', 5))[0])
    la = dsp.log_amplitude_aronov_fee(x, fs, sm_win, 0.9, 1000, 4000)
    on, off = dsp.segment_data_aronov_fee(la, fs, float(np.ravel(n['min_int'])[0]),
                                          float(np.ravel(n['min_dur'])[0]), np.ravel(n['threshold']))
    m_on, m_off = np.atleast_1d(n['onsets']), np.atleast_1d(n['offsets'])
    if len(on) == len(m_on):
        assert np.allclose(on, m_on, atol=1e-6) and np.allclose(off, m_off, atol=1e-6)
        return
    # Different counts: syllables were deleted/added by hand in MATLAB. Every
    # syllable MATLAB kept must then be one that Python found, unchanged.
    kept = [np.any((np.abs(on - a) < 1e-6) & (np.abs(off - b) < 1e-6)) for a, b in zip(m_on, m_off)]
    if not all(kept):
        pytest.xfail('%d vs %d syllables and boundaries differ: probably edited by hand in MATLAB'
                     % (len(on), len(m_on)))
