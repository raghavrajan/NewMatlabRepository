"""Shared GUI building blocks for the PyQt5 port of AutoSongSegmentLabel.

* NormWidget / Panel place child widgets at MATLAB-style normalized
  positions [x, y, w, h] (origin bottom-left), so every window reproduces
  the layout of its GUIDE .fig file and scales with the window.
* AxesCanvas is a matplotlib canvas holding one axes; its position is the
  MATLAB axes 'Position' (the plot box), tick labels get extra margin.
* ginput() is a blocking replacement for MATLAB ginput that returns mouse
  buttons (1/2/3) and typed keys (character codes), and stops on Enter.
"""

import atexit
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from PyQt5 import QtCore, QtGui, QtWidgets
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure

from .. import dsp

DEFAULT_FONT_PT = 9


# --------------------------------------------------------------------------
# Normalized layout
# --------------------------------------------------------------------------

class NormMixin:
    """Mixin positioning children at normalized MATLAB positions."""

    def _norm_init(self):
        self._norm_children = []

    def place(self, widget, pos, margins=None):
        """Place ``widget`` at normalized ``pos`` = [x, y, w, h] (MATLAB).

        ``margins`` (left, bottom, right, top) in pixels enlarges the widget
        outside the rect (used for axes tick labels).
        """
        widget.setParent(self)
        self._norm_children.append((widget, list(pos), margins))
        widget.show()
        # axes (whose canvas extends outside the plot box for tick labels)
        # go underneath the controls, like MATLAB draws uicontrols on top
        if isinstance(widget, AxesCanvas):
            widget.lower()
        self._relayout()
        return widget

    def _content_rect(self):
        return self.rect()

    def _relayout(self):
        r = self._content_rect()
        W, H = r.width(), r.height()
        for w, (x, y, ww, hh), m in self._norm_children:
            px = r.x() + x * W
            py = r.y() + (1 - y - hh) * H
            pw = ww * W
            ph = hh * H
            if m is not None:
                l, b, rr, t = m
                px -= l
                py -= t
                pw += l + rr
                ph += t + b
            w.setGeometry(int(round(px)), int(round(py)), max(1, int(round(pw))), max(1, int(round(ph))))

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self._relayout()


class NormWidget(NormMixin, QtWidgets.QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._norm_init()


class Panel(NormMixin, QtWidgets.QGroupBox):
    """Equivalent of a MATLAB uipanel / uibuttongroup."""

    def __init__(self, title='', parent=None, font_pt=None):
        super().__init__(title, parent)
        self._norm_init()
        if font_pt:
            f = self.font()
            f.setPointSizeF(font_pt)
            self.setFont(f)

    def _content_rect(self):
        r = self.contentsRect()
        top = self.fontMetrics().height() if self.title() else 2
        return QtCore.QRect(r.x() + 2, r.y() + top, r.width() - 4, r.height() - top - 2)


class Window(NormMixin, QtWidgets.QWidget):
    """Top-level window sized like the MATLAB figure."""

    def __init__(self, title, size_chars=None, size_norm=None, parent=None):
        super().__init__(parent)
        self._norm_init()
        self.setWindowTitle(title)
        self.setAttribute(QtCore.Qt.WA_DeleteOnClose)
        f = self.font()
        f.setPointSizeF(DEFAULT_FONT_PT)
        self.setFont(f)
        scr = QtWidgets.QApplication.primaryScreen().availableGeometry()
        if size_norm is not None:
            w, h = size_norm
            self.resize(int(scr.width() * w), int(scr.height() * h))
        elif size_chars is not None:
            # MATLAB character units are ~ 7 x 15 px on a 96 dpi screen
            w = min(int(size_chars[0] * 7), scr.width())
            h = min(int(size_chars[1] * 15), int(scr.height() * 0.95))
            self.resize(w, h)


# --------------------------------------------------------------------------
# Simple widget constructors (uicontrol styles)
# --------------------------------------------------------------------------

class FitButton(QtWidgets.QPushButton):
    """Push button whose font shrinks so the text always fits (MATLAB-like)."""

    def __init__(self, text, parent=None):
        super().__init__(text, parent)
        self._base_pt = None

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self._fit()

    def setText(self, t):
        super().setText(t)
        self._fit()

    def _fit(self):
        f = QtGui.QFont(self.font())
        if self._base_pt is None:
            self._base_pt = f.pointSizeF() if f.pointSizeF() > 0 else DEFAULT_FONT_PT
        pt = self._base_pt
        avail_w = max(10, self.width() - 8)
        avail_h = max(6, self.height() - 2)
        while pt > 5:
            f.setPointSizeF(pt)
            fm = QtGui.QFontMetrics(f)
            if fm.horizontalAdvance(self.text()) <= avail_w and fm.height() <= avail_h:
                break
            pt -= 0.5
        if abs(self.font().pointSizeF() - pt) > 0.01:
            self.setFont(f)


def button(text, cb=None, enabled=True):
    b = FitButton(text)
    if cb is not None:
        b.clicked.connect(lambda _=False: run_callback(cb))
    b.setEnabled(enabled)
    return b


def toggle(text, cb=None, checked=False):
    b = FitButton(text)
    b.setCheckable(True)
    b.setChecked(checked)
    if cb is not None:
        b.clicked.connect(lambda _=False: run_callback(cb))
    return b


def text_label(text, align=QtCore.Qt.AlignCenter, wrap=True):
    lab = QtWidgets.QLabel(text)
    lab.setAlignment(align | QtCore.Qt.AlignVCenter)
    lab.setWordWrap(wrap)
    return lab


def edit(text, cb=None):
    e = QtWidgets.QLineEdit(str(text))
    e.setAlignment(QtCore.Qt.AlignCenter)
    if cb is not None:
        e.editingFinished.connect(lambda: run_callback(cb))
    return e


def listbox(items=(), cb=None, multi=False):
    lb = QtWidgets.QListWidget()
    lb.addItems([str(i) for i in items])
    if multi:
        lb.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
    if lb.count():
        lb.setCurrentRow(0)
    if cb is not None:
        lb.itemSelectionChanged.connect(lambda: run_callback(cb))
    return lb


def popup(items, cb=None):
    c = QtWidgets.QComboBox()
    c.addItems(list(items))
    if cb is not None:
        c.currentIndexChanged.connect(lambda _=0: run_callback(cb))
    return c


class Slider(QtWidgets.QSlider):
    """Float-valued slider like MATLAB uicontrol('Style','slider')."""

    valueChangedFloat = QtCore.pyqtSignal(float)
    STEPS = 1000

    def __init__(self, vmin=0.0, vmax=1.0, value=0.0, orientation=None, cb=None):
        super().__init__(orientation or QtCore.Qt.Horizontal)
        self.setRange(0, self.STEPS)
        self._min, self._max = float(vmin), float(vmax)
        self.setFloatValue(value)
        if cb is not None:
            self.sliderReleased.connect(lambda: run_callback(cb))
            self.actionTriggered.connect(self._action)
        self._cb = cb

    def _action(self, action):
        if action != QtWidgets.QAbstractSlider.SliderMove and self._cb is not None:
            QtCore.QTimer.singleShot(0, lambda: run_callback(self._cb))

    def setRangeFloat(self, vmin, vmax):
        v = self.floatValue()
        self._min, self._max = float(vmin), float(vmax)
        self.setFloatValue(min(max(v, self._min), self._max))

    def setFloatValue(self, v):
        span = (self._max - self._min) or 1.0
        self.blockSignals(True)
        self.setValue(int(round((float(v) - self._min) / span * self.STEPS)))
        self.blockSignals(False)

    def floatValue(self):
        return self._min + self.value() / self.STEPS * (self._max - self._min)

    def minimum_f(self):
        return self._min

    def maximum_f(self):
        return self._max


def run_callback(cb):
    """Run a GUI callback, reporting exceptions in a message box."""
    app = QtWidgets.QApplication.instance()
    try:
        cb()
    except GInputAborted:
        pass
    except Exception as e:  # pragma: no cover - interactive
        import traceback
        traceback.print_exc()
        QtWidgets.QMessageBox.critical(app.activeWindow(), 'Error', '%s: %s' % (type(e).__name__, e))


# --------------------------------------------------------------------------
# Matplotlib axes canvas
# --------------------------------------------------------------------------

class AxesCanvas(FigureCanvasQTAgg):
    """A canvas containing a single axes occupying the MATLAB plot box."""

    MARGINS = (55, 38, 8, 18)   # left, bottom, right, top (pixels)

    def __init__(self, margins=None, fontsize=8):
        self.fig = Figure()
        super().__init__(self.fig)
        self.margins = margins if margins is not None else self.MARGINS
        self.fig.patch.set_alpha(0.0)          # show the window colour around the plot box
        self.setStyleSheet('background: transparent')
        self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.tick_params(labelsize=fontsize)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)
        self.fontsize = fontsize
        self.spec_image = None

    # part of the canvas width left of the plot box, for canvases made by
    # place_axes_beside(); None: fixed margins only
    left_space = None

    def place_margins(self):
        return self.margins

    def draw(self):
        if self.left_space is not None:
            self._fit_ylabel()
        super().draw()

    def _fit_ylabel(self):
        """Make y label and tick labels fit, moving the plot's left edge if needed."""
        ax, W, H = self.ax, self.fig.bbox.width, self.fig.bbox.height
        box = ax.get_position()
        ax.set_position([self.left_space, box.y0, max(0.01, box.x1 - self.left_space), box.height])
        label = ax.yaxis.label
        if not label.get_text():
            return
        wanted = getattr(label, '_assl_size', None) or label.get_fontsize()
        label._assl_size = wanted
        label.set_fontsize(wanted)
        renderer = self.get_renderer()
        middle = (box.y0 + box.height / 2) * H
        room = 2 * min(middle, H - middle) - 4
        height = label.get_window_extent(renderer).height
        if height > room:
            label.set_fontsize(max(5, wanted * room / height))
        hidden = 4 - ax.yaxis.get_tightbbox(renderer).x0
        if hidden > 0:
            left = min(self.left_space + hidden / W, 0.6)
            ax.set_position([left, box.y0, max(0.01, box.x1 - left), box.height])

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        w, h = max(self.width(), 1), max(self.height(), 1)
        l, b, r, t = self.margins
        self.ax.set_position([l / w, b / h, max(0.01, 1 - (l + r) / w), max(0.01, 1 - (b + t) / h)])
        self.draw_idle()

    def clear(self):
        self.ax.cla()
        self.ax.tick_params(labelsize=self.fontsize)
        self.spec_image = None

    def hide_ticks(self):
        self.ax.set_xticks([])
        self.ax.set_yticks([])
        for s in self.ax.spines.values():
            s.set_color('w')


def place_axes(parent, pos, margins=None, fontsize=8):
    c = AxesCanvas(margins=margins, fontsize=fontsize)
    parent.place(c, pos, margins=c.margins)
    return c


def place_axes_beside(parent, x0, pos, margins):
    """Like place_axes, but the canvas starts at ``x0`` (normalized; e.g. the
    edge of a panel), so all the space from there is used for the y labels."""
    x, y, w, h = pos
    c = AxesCanvas(margins=(0,) + tuple(margins[1:]))
    c.left_space = (x - x0) / (x + w - x0)
    parent.place(c, [x0, y, x + w - x0, h], margins=c.margins)
    return c


# --------------------------------------------------------------------------
# Blocking ginput replacement
# --------------------------------------------------------------------------

class GInputAborted(Exception):
    pass


_KEYMAP = {QtCore.Qt.Key_Return: None, QtCore.Qt.Key_Enter: None}


def ginput(canvases, n=1, cursor=QtCore.Qt.CrossCursor):
    """Wait for ``n`` clicks/key presses on the given canvas(es).

    Returns (x, y, button, canvas) lists, like MATLAB ginput: button is 1
    (left), 2 (middle), 3 (right) for mouse clicks or the character code for
    a key press (x/y then give the current mouse location). Pressing Enter
    returns early with what has been collected so far (MATLAB returns empty
    when Enter is pressed first).
    """
    if not isinstance(canvases, (list, tuple)):
        canvases = [canvases]
    xs, ys, bs, cs = [], [], [], []
    loop = QtCore.QEventLoop()
    last = {'x': None, 'y': None, 'canvas': canvases[0]}
    cids = []

    def finish():
        if loop.isRunning():
            loop.quit()

    def on_move(ev):
        if ev.inaxes is not None:
            last['x'], last['y'] = ev.xdata, ev.ydata
            last['canvas'] = ev.canvas

    def on_click(ev):
        if ev.inaxes is None:
            return
        if ev.canvas.toolbar is not None and getattr(ev.canvas.toolbar, 'mode', ''):
            return
        btn = {1: 1, 2: 2, 3: 3}.get(int(ev.button), 1)
        xs.append(ev.xdata)
        ys.append(ev.ydata)
        bs.append(btn)
        cs.append(ev.canvas)
        if len(xs) >= n:
            finish()

    def on_key(ev):
        k = ev.key
        if k is None:
            return
        if k in ('enter', 'return'):
            finish()
            return
        if k == 'escape':
            finish()
            return
        if len(k) == 1:
            xs.append(ev.xdata if ev.xdata is not None else last['x'])
            ys.append(ev.ydata if ev.ydata is not None else last['y'])
            bs.append(ord(k))
            cs.append(ev.canvas)
            if len(xs) >= n:
                finish()

    for c in canvases:
        cids.append((c, c.mpl_connect('button_press_event', on_click)))
        cids.append((c, c.mpl_connect('key_press_event', on_key)))
        cids.append((c, c.mpl_connect('motion_notify_event', on_move)))
        c.setCursor(cursor)
    canvases[0].setFocus()
    win = canvases[0].window()

    class _CloseFilter(QtCore.QObject):
        def eventFilter(self, obj, ev):
            if ev.type() == QtCore.QEvent.Close:
                finish()
            return False

    filt = _CloseFilter()
    win.installEventFilter(filt)
    try:
        loop.exec_()
    finally:
        win.removeEventFilter(filt)
        for c, cid in cids:
            try:
                c.mpl_disconnect(cid)
                c.unsetCursor()
            except RuntimeError:
                pass
    # replace None coordinates for key presses with something sensible
    for i in range(len(xs)):
        if xs[i] is None:
            xs[i] = last['x'] if last['x'] is not None else np.nan
            ys[i] = last['y'] if last['y'] is not None else np.nan
    return xs, ys, bs, cs


# --------------------------------------------------------------------------
# Dialogs
# --------------------------------------------------------------------------

def msgbox(text, title='', parent=None):
    QtWidgets.QMessageBox.information(parent, title or ' ', text)


def inputdlg(prompt, title='', default='', parent=None):
    """Like MATLAB inputdlg for a single field; returns str or None."""
    txt, ok = QtWidgets.QInputDialog.getText(parent, title or ' ', prompt, text=str(default))
    return txt if ok else None


def inputdlg_float(prompt, title='', default='', parent=None):
    s = inputdlg(prompt, title, default, parent)
    if s is None:
        raise GInputAborted()
    try:
        return float(s)
    except ValueError:
        return float('nan')


def inputdlg_multi(prompts, title='', defaults=None, parent=None):
    """Multi-field inputdlg. Returns list of strings or None."""
    dlg = QtWidgets.QDialog(parent)
    dlg.setWindowTitle(title or ' ')
    lay = QtWidgets.QFormLayout(dlg)
    edits = []
    defaults = defaults or [''] * len(prompts)
    for p, d in zip(prompts, defaults):
        e = QtWidgets.QLineEdit(str(d))
        lay.addRow(p, e)
        edits.append(e)
    bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
    bb.accepted.connect(dlg.accept)
    bb.rejected.connect(dlg.reject)
    lay.addRow(bb)
    if dlg.exec_() != QtWidgets.QDialog.Accepted:
        return None
    return [e.text() for e in edits]


def uigetfile(parent, title, filt='All files (*)', start=''):
    """Returns (filename, directory) or (None, None)."""
    path, _ = QtWidgets.QFileDialog.getOpenFileName(parent, title, start, filt)
    if not path:
        return None, None
    return os.path.basename(path), os.path.dirname(path)


def uiputfile(parent, title, filt='All files (*)', start=''):
    path, _ = QtWidgets.QFileDialog.getSaveFileName(parent, title, start, filt)
    if not path:
        return None, None
    return os.path.basename(path), os.path.dirname(path)


def uigetdir(parent, title, start=''):
    d = QtWidgets.QFileDialog.getExistingDirectory(parent, title, start)
    return d or None


# --------------------------------------------------------------------------
# Spectrogram plotting (PlotSpectrogramInAxis*.m + disp_idx_spect.m)
# --------------------------------------------------------------------------

DEFAULT_SPECT = dict(floor=-55, ceil=0, brightness=2)


def spect_cmap(floor=-55, ceil=0, brightness=2, name='hot', gamma='classic'):
    return ListedColormap(dsp.make_map(floor, ceil, brightness, name, gamma))


def song_spectrogram(raw, fs, mode):
    return dsp.spectrogram_idx(raw, fs, {'hi': 0.95, 'lo': 0.3, 'songvar': 0.99}[mode])


def plot_spectrogram(canvas, raw, fs, t_start=0.0, mode='hi', floor=-55, ceil=0, brightness=2,
                     xlim=None, ylabel=False, hide_ticks=True, spect=None):
    """Draw a song spectrogram the way the MATLAB plotting functions do.

    mode: 'hi' (PlotSpectrogramInAxis, 95% overlap), 'lo' (LowRes, 30%
    overlap, floor -50, ceil 10, range 1.2), or 'songvar' (99% overlap).
    ``t_start`` is the time (s) of the first sample of ``raw``. ``spect`` is the
    result of song_spectrogram() if it was computed before.
    """
    ax = canvas.ax
    idx, freq = song_spectrogram(raw, fs, mode) if spect is None else spect
    t0 = t_start
    t1 = t_start + (len(raw) - 1) / fs
    if mode == 'lo':
        floor, ceil, brightness = -50, 10, 1.2
    cm = spect_cmap(floor, ceil, brightness)
    im = ax.imshow(idx, extent=[t0, t1, freq[0], freq[-1]], origin='lower', aspect='auto',
                   cmap=cm, vmin=0.5, vmax=100.5, interpolation='nearest')
    canvas.spec_image = im
    ax.set_xlim(*(xlim if xlim is not None else (t0, t1)))
    ax.set_ylim(300, 8000)
    if hide_ticks:
        ax.set_xticks([])
        ax.set_yticks([])
    if ylabel:
        ax.set_ylabel('Frequency (Hz)', fontsize=canvas.fontsize + 1)
    return im


def adjust_spectrogram(canvas, floor, ceil, brightness, name='hot', gamma='classic'):
    """Port of ASSLAdjustSpectrogram.m: change the colormap only."""
    if canvas.spec_image is not None:
        canvas.spec_image.set_cmap(spect_cmap(floor, ceil, brightness, name, gamma))
        canvas.draw_idle()


# --------------------------------------------------------------------------
# Sound playback (soundsc)
# --------------------------------------------------------------------------

_sound = {'dir': None, 'count': 0, 'process': None, 'warned': False}


def _play_sounddevice(y, fs):
    """Play through the sounddevice package (Linux, macOS and Windows)."""
    import sounddevice as sd
    try:
        sd.play(y, fs)
    except sd.PortAudioError:
        # some sound cards refuse unusual sampling rates: use their own rate
        from ..subtraction import resample
        own = int(sd.query_devices(kind='output')['default_samplerate'])
        if own == fs:
            raise
        z = resample(y, fs, own)
        sd.play((z / max(1.0, np.max(np.abs(z)))).astype(np.float32), own)


def _play_system(y, fs):
    """Play with what the operating system provides."""
    import soundfile as sf
    if _sound['dir'] is None:       # removed when the program ends
        _sound['dir'] = tempfile.mkdtemp(prefix='assl_')
        atexit.register(shutil.rmtree, _sound['dir'], ignore_errors=True)
    _sound['count'] += 1
    path = os.path.join(_sound['dir'], 'sound%d.wav' % _sound['count'])
    if sys.platform == 'win32':
        import winsound
        sf.write(path, y, fs, subtype='PCM_16')
        winsound.PlaySound(path, winsound.SND_FILENAME | winsound.SND_ASYNC)
        return
    commands = [['afplay'], ['paplay'], ['aplay', '-q'], ['ffplay', '-nodisp', '-autoexit']]
    command = next((c for c in commands if shutil.which(c[0])), None)
    if command is None:
        raise RuntimeError('no sound player found')
    sf.write(path, y, fs, subtype='PCM_16')
    if _sound['process'] is not None and _sound['process'].poll() is None:
        _sound['process'].terminate()       # a new sound replaces the old one
    _sound['process'] = subprocess.Popen(command + [path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def soundsc(data, fs):
    """Play scaled sound, like MATLAB soundsc."""
    data = np.asarray(data, dtype=float)
    if data.size == 0:
        return
    m = np.max(np.abs(data)) or 1.0
    y = (data / m * 0.99).astype(np.float32)
    errors = []
    for play in (_play_sounddevice, _play_system):
        try:
            play(y, int(round(fs)))
            return
        except Exception as e:      # e.g. not installed, no sound card
            errors.append(str(e))
    print('Could not play sound: %s' % '; '.join(errors))
    if not _sound['warned']:        # once: subtraction also plays its result
        _sound['warned'] = True
        msgbox('Could not play sound. Check the sound output of this computer, or install the '
               'player with: pip install sounddevice\n\n' + '\n'.join(errors))
