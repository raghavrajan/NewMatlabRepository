"""Launch the AutoSongSegmentLabel GUI: python -m assl"""

import os
import sys


def _fix_qt_plugin_path():
    """Use Qt plugins that match the Qt libraries actually loaded.

    In some conda environments the pip PyQt5 wheel ends up loading conda's
    libQt5*.so (via RPATH) while looking for plugins inside the wheel, which
    makes every platform plugin fail to load. Point Qt at the plugins that
    belong to the loaded libraries.
    """
    if 'QT_PLUGIN_PATH' in os.environ or not sys.platform.startswith('linux'):
        return
    from PyQt5 import QtCore  # noqa: F401  (loads libQt5Core)
    try:
        with open('/proc/self/maps') as f:
            libs = [ln.split()[-1] for ln in f if 'libQt5Core.so' in ln]
    except OSError:
        return
    if not libs:
        return
    libdir = os.path.dirname(libs[0])
    if os.sep + 'PyQt5' + os.sep in libdir:
        return
    plugins = os.path.join(os.path.dirname(libdir), 'plugins')
    if os.path.isdir(os.path.join(plugins, 'platforms')):
        os.environ['QT_PLUGIN_PATH'] = plugins


def main():
    _fix_qt_plugin_path()
    import matplotlib
    matplotlib.use('QtAgg')
    from PyQt5 import QtWidgets
    from .gui.main_window import MainWindow

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    win = MainWindow()
    win.show()
    return app.exec_()


if __name__ == '__main__':
    sys.exit(main())
