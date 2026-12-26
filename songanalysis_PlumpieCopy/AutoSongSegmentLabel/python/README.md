# AutoSongSegmentLabel – Python port

A Python/PyQt5 port of the MATLAB GUI `AutoSongSegmentLabel` (ASSL) for
segmenting and labelling birdsong, with all of its sub-windows. Every window
uses the control layout of the original GUIDE `.fig` file, and the callbacks
keep the MATLAB names (e.g. `SegementSongsAronovFeeButton_Callback`), so the
MATLAB code can be used as a reference.

## Running

```bash
cd AutoSongSegmentLabel/python
python -m assl
```

To install it on any computer (Windows, macOS or Linux; needs Python and git),
which also installs the packages it needs:

```
pip install "git+https://github.com/raghavrajan/NewMatlabRepository@python-port#subdirectory=songanalysis_PlumpieCopy/AutoSongSegmentLabel/python"
```

Then type `assl` in the folder with your data. To update, run the same command
with `--force-reinstall --no-deps` after `pip install`.

Requirements: Python ≥ 3.9, `numpy`, `scipy`, `matplotlib`, `PyQt5`,
`soundfile`. Optional: `sounddevice` (audio playback on any system; otherwise
the player that comes with Windows or macOS, or `paplay`, `aplay` or `ffplay`
on Linux, is used) and KlustaKwik on the PATH (clustering).

`python -m assl` sets `QT_PLUGIN_PATH` automatically when PyQt5 has picked up
a different Qt library than its own (this happens in the miniconda
environment on this machine, where Qt otherwise fails with
"Could not load the Qt platform plugin").

PyQt5 5.15.12 crashes at the start of any program; use another version, e.g.
`pip install "PyQt5!=5.15.12"`. The installation above takes care of this.

## Files

| Module | MATLAB original |
|---|---|
| `assl/gui/main_window.py` | `AutoSongSegmentLabel.m/.fig`, `ASSLPlotData.m` |
| `assl/gui/review_template_matching.py` | `ASSLReviewTemplateMatching.m/.fig` (Review labelling) |
| `assl/gui/review_subtraction.py` | `ASSLReviewTemplateMatching_WithSubtraction2.m/.fig` |
| `assl/gui/review_base.py` | shared review code: `ASSLReviewTMPlotData.m`, `ASSLReviewPlotLabels.m`, `ASSLAdjustSpectrogram.m` |
| `assl/gui/label_songs.py` | `ASSLLabelSongs.m/.fig` |
| `assl/gui/pick_bouts.py` | `ASSLPickBouts.m/.fig` |
| `assl/gui/analyze_syllables.py` | `ASSLAnalyzeSyllables.m/.fig`, `ASSLASPlotData.m`, `PlotConfidenceEllipse.m` |
| `assl/gui/adjust_boundaries.py` | `ASSLAdjustSyllableBoundaries.m/.fig`, `ASSLGetIndividualSyllData.m` |
| `assl/gui/choose_ff.py` | `ASSLChooseSyllFFBoundaries.m/.fig`, `CalculatePlotSyllFFBoundaries.m`, `ASSLReCalculateSyllFF.m` |
| `assl/gui/plot_features.py` | `ASSLPlotFeatures.m/.fig`, `ASSLPFPlotData.m`, `ASSLMakeTemplatesSpectralMatchAnalysis.m` |
| `assl/gui/tm_plot_results.py` | `ASSLTemplateMatchPlotResults.m/.fig`, `ASSLTMPFPlotData.m` |
| `assl/gui/summary_report.py` | `ASSL_GenerateSummaryReport.m` |
| `assl/gui/common.py` | layout helpers, `ginput`, dialogs, spectrogram display |
| `assl/io.py` | file readers (okrank, observer, wav, Intan .rhd), `.not.mat` and template I/O |
| `assl/dsp.py` | amplitude, segmentation, spectrograms, multitaper template matching |
| `assl/features.py`, `assl/yin.py` | SAP features (`deriv.m`) and YIN fundamental frequency |
| `assl/templates.py` | `MakeAllSyllableTemplatesFromFile.m`, `MakeSpecificSyllableTemplatesFromFile.m` |
| `assl/bouts.py` | `ASSLGetBoutEdges.m`, `CalculateSyllTransitionProbabilities.m` |
| `assl/state.py` | the `handles.ASSL` structure (`ASSLData`) |

## Tests

```bash
cd AutoSongSegmentLabel/python
python -m pytest            # about 1.5 minutes
python -m pytest tests/test_review.py -k merge -v    # one file / test
```

The tests generate synthetic songs (three 4-s wav files with 7 harmonic
syllables at 900/1500/2500 Hz) in a temporary folder, so they need no data
and write nothing into the repository. GUI tests run Qt offscreen; mouse
clicks, key presses and dialogs are scripted (see `ScriptedGui` in
`tests/conftest.py`). To watch the windows while the tests run, use
`QT_QPA_PLATFORM=xcb python -m pytest`.

| File | Covers |
|---|---|
| `tests/test_core.py` | segmentation, YIN FF, template matching, note files, bouts |
| `tests/test_main_window.py` | loading, segmenting, features (save/reload, stale-cache check), outputs, Save/Load Data, opening every sub-window, summary report |
| `tests/test_review.py` | every editing operation of the Review labelling window |
| `tests/test_sound.py` | sound playback on Linux, macOS and Windows (simulated players) |
| `tests/test_windows.py` | Label Songs + template creation + template matching, TM results, Pick Bouts, Plot Features, FF boundaries, boundary adjustment, Analyze Syllables, subtraction |
| `tests/test_matlab_compat.py` | Python segmentation vs. note files made by the MATLAB GUI (optional, see below) |

`test_matlab_compat.py` is skipped unless you point it at folders containing
`.wav` files and a MATLAB-made `ASSLNoteFiles/` folder (read only):

```bash
ASSL_MATLAB_DATA=~/StudentRelated/Harini/HFMicTesting:~/Archived_from_Gmail/intronotestuff \
    python -m pytest tests/test_matlab_compat.py
```

Files whose syllables were edited by hand in MATLAB still pass if every
syllable MATLAB kept was found unchanged by Python; otherwise they are
reported as "xfail" rather than failures.

## Compatibility with the MATLAB version

The Python and MATLAB versions read and write the same files, so you can
switch between them on the same data:

* `.not.mat` note files (onsets/offsets in ms, labels, threshold, sm_win,
  min_int, min_dur, template_match);
* the feature files `<root>.<Feature>.mat`, `.raw.mat`, `.FeatValues.mat`,
  `.SyllIndices.mat`, `.SyllIndexLabels.mat`;
* syllable template files (`*.template.mat`), so templates made in either
  version work in the other;
* `Save Data` / `Load Data` (`.ASSLData.mat`), which can also read files
  saved by the MATLAB GUI.

Segmentation was checked against note files made by the MATLAB GUI on 8
recordings (44.1 and 48 kHz). The onsets and offsets were identical, to
0.0000 ms.

Where the MATLAB code used `ginput`, the Python version does the same: left
click = 1, right click = 3, typed keys = their character code, and Enter
finishes.

## Differences from the MATLAB version

These are deliberate. Each is a bug fix, or a callback that was empty in
MATLAB:

* **FundamentalFrequency feature.** It was always NaN in MATLAB because of a
  time-alignment bug. It is now computed (YIN).
* **Feature cache.** Feature files are reused only if they match the current
  syllables. In MATLAB, features with no `.raw.mat` file stopped the cache
  from ever loading. And when it did load, it was used without checking that
  it matched.
* **Delete Note Files** asks for confirmation first.
* **Review labelling – Undo previous action** works. It was empty in MATLAB,
  although the previous state was saved.
* **Limit lines** (`Delete syllables within limits` etc.) are drawn in
  seconds. MATLAB drew them in ms, off-screen.
* **Spectrogram channel.** The review windows show the song channel; MATLAB
  sometimes used channel 1.
* **Subtraction review.**
  * *Extra pre and post time (sec)* is now treated as seconds. MATLAB
    subtracted it from a time in ms.
  * *Increase/Decrease alignment* (empty in MATLAB) shift the subtracted
    template by 1 ms and recompute.
  * *Match to playback* (on by default, not in MATLAB) is for playbacks from
    a speaker. It fits a short filter that corrects volume, timing, echoes
    and speaker/microphone response, plus a small clock difference, and
    subtracts the fitted template (`assl/subtraction.py`). Moments with
    louder sounds that are not playback count less in the fit. After *Subtract
    Template*, press enter to find the playback anywhere in the file (no
    syllables needed) or click a syllable to look only around it. The template
    can hold several repeats: if the start or end of the playback is missing
    from the recording, only the part that is there is subtracted. The template can
    come from another session if it is the same playback sound. *Filter (ms)*
    is the filter length (at most 1/10 of the template); try longer in echoey
    rooms. The dB removed is shown in the instructions line. Switch it off to
    subtract the template unchanged, as MATLAB does.
  * *Play axis* and *Play portion* play what the spectrogram shows: the
    subtracted sound after a subtraction, the recording once it is redrawn
    (e.g. after editing a syllable or changing file).
  * *Save subtracted sound* (not in MATLAB) writes the whole file after the
    latest subtraction as a 32-bit float wav, with the same length and
    amplitudes as the recording. The suggested name is that of the recording
    with `_templatesubtracted.wav` at the end, in the same folder. The
    playback alone (recording minus subtracted sound) is saved next to it with
    `_restsubtracted.wav` at the end, e.g. to mark playback onsets. It will not overwrite the recording.
  * A template with another sampling rate is resampled to that of the song.
* **Adjust syllable boundaries.** MATLAB hard-coded 32 samples/ms and a
  160-sample search window, which is only right at 32 kHz. Both now scale
  with Fs, so results at 32 kHz are unchanged.
* **Analyze syllables.**
  * *Use specified inter-bout interval* (empty in MATLAB) splits bouts at
    2 s gaps for the transition probabilities.
  * The data-cursor toolbar tool is a *Data cursor* toolbar action.
* **Template match results.** The match-value histogram, which is commented
  out in MATLAB, is drawn when template-matching results are available. The
  match values of the current syllable are listed.
* **Summary report** pads syllables by 10 ms (MATLAB subtracted 0.01 from a
  time in ms).
* **Syllable templates.** Only `FreqStretch = 0` (no pitch shifting) is
  supported, which is what the GUI always uses. Pitch-shifted templates
  needed an extra MATLAB toolbox.

Not ported: `ASSLReviewIndividualSyllables`. Its button in the main GUI does
nothing in MATLAB either.
