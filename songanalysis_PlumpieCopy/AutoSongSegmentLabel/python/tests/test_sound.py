"""Sound playback on each operating system (players are replaced by stand-ins)."""

import sys
import types

import numpy as np
import pytest
import soundfile as sf

from assl.gui import common as C

Y = 0.02 * np.sin(np.arange(3200) / 5)


@pytest.fixture
def sound(monkeypatch):
    """Fresh playback state, no sounddevice; records what is played."""
    log = types.SimpleNamespace(played=[], msgs=[])
    monkeypatch.setattr(C, '_sound', {'dir': None, 'count': 0, 'process': None, 'warned': False})
    monkeypatch.setattr(C, 'msgbox', lambda text, *a, **k: log.msgs.append(text))
    monkeypatch.setitem(sys.modules, 'sounddevice', None)       # import fails
    return log


def _fake_sounddevice(monkeypatch, played, accepted):
    class PortAudioError(Exception):
        pass

    def play(y, fs):
        if fs not in accepted:
            raise PortAudioError('Invalid sample rate')
        played.append((len(y), fs, float(np.max(np.abs(y)))))

    sd = types.SimpleNamespace(PortAudioError=PortAudioError, play=play,
                               query_devices=lambda kind: {'default_samplerate': 48000.0})
    monkeypatch.setitem(sys.modules, 'sounddevice', sd)


def test_sounddevice(monkeypatch, sound):
    _fake_sounddevice(monkeypatch, sound.played, {32000, 48000})
    C.soundsc(Y, 32000)
    assert sound.played == [(3200, 32000, pytest.approx(0.99, abs=1e-3))]


def test_sound_card_refuses_the_sampling_rate(monkeypatch, sound):
    _fake_sounddevice(monkeypatch, sound.played, {48000})
    C.soundsc(Y, 32000)
    n, fs, peak = sound.played[0]
    assert (n, fs) == (4800, 48000) and peak <= 1


@pytest.mark.parametrize('platform, player', [('darwin', 'afplay'), ('linux', 'paplay'), ('linux', 'aplay')])
def test_system_player(monkeypatch, sound, platform, player):
    class Popen:
        def __init__(self, args, **_k):
            sound.played.append((args[0], sf.info(args[-1]).samplerate))
            self.stopped = False
            sound.last = self

        def poll(self):
            return None

        def terminate(self):
            self.stopped = True

    monkeypatch.setattr(C, 'sys', types.SimpleNamespace(platform=platform))
    monkeypatch.setattr(C.shutil, 'which', lambda c: c if c == player else None)
    monkeypatch.setattr(C.subprocess, 'Popen', Popen)
    C.soundsc(Y, 32000)
    first = sound.last
    C.soundsc(Y, 32000)
    assert sound.played == [(player, 32000)] * 2 and first.stopped and not sound.msgs


def test_windows_player(monkeypatch, sound):
    ws = types.SimpleNamespace(SND_FILENAME=0x20000, SND_ASYNC=1,
                               PlaySound=lambda path, flags: sound.played.append((sf.info(path).subtype, flags)))
    monkeypatch.setitem(sys.modules, 'winsound', ws)
    monkeypatch.setattr(C, 'sys', types.SimpleNamespace(platform='win32'))
    C.soundsc(Y, 32000)
    assert sound.played == [('PCM_16', 0x20001)]


def test_no_player_is_reported_once(monkeypatch, sound):
    monkeypatch.setattr(C, 'sys', types.SimpleNamespace(platform='linux'))
    monkeypatch.setattr(C.shutil, 'which', lambda c: None)
    C.soundsc(Y, 32000)
    C.soundsc(Y, 32000)
    assert len(sound.msgs) == 1 and 'sounddevice' in sound.msgs[0]
