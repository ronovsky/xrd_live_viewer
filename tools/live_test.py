"""Headless test of live updating.

    python tools/live_test.py SCAN.zip

Writes frames of SCAN.zip into a temp folder (half-written files included)
while the viewer watches it; then drops in a second scan and checks that the
viewer switches to it ("auto-open newest") and follows its last frame.
"""
import os
import sys
import tempfile
import threading
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from simulate_live import run  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402


QT_PROBLEMS = []


def _qt_handler(mode, ctx, msg):
    if any(k in msg for k in ("different thread", "another thread", "Cannot create children")):
        QT_PROBLEMS.append(msg)
    sys.__stderr__.write(msg + "\n")


QtCore.qInstallMessageHandler(_qt_handler)


def main():
    zp = sys.argv[1]
    d = tempfile.mkdtemp()
    app = QtWidgets.QApplication(sys.argv)
    ini = os.path.join(tempfile.mkdtemp(), "s.ini")
    w = MainWindow(d, 0.3, 1, settings=QtCore.QSettings(ini, QtCore.QSettings.IniFormat))
    w.chk_follow.setChecked(True)
    w.chk_newest.setChecked(True)
    w.show()

    t1 = threading.Thread(target=run, args=(zp, os.path.join(d, "scanA"), 0.2, 25, "liveA_0001_0001_p4_lima1"))
    t1.start()
    seen = []
    t0 = time.time()
    while t1.is_alive() or time.time() - t0 < 2:
        app.processEvents()
        if w.scan is not None and (not seen or seen[-1] != w.scan.n_frames):
            seen.append(w.scan.n_frames)
            # following: the slider must sit on the last frame, and every frame must be complete
            assert w.frame == w.scan.n_frames - 1, (w.frame, w.scan.n_frames)
            assert np.isfinite(w.scan.I).mean() > 0.99
        time.sleep(0.02)
        if time.time() - t0 > 60:
            break
    t1.join()
    for _ in range(100):
        app.processEvents()
        time.sleep(0.02)
    print("frame counts seen while growing:", seen)
    assert w.scan.n_frames == 25, w.scan.n_frames

    t2 = threading.Thread(target=run, args=(zp, os.path.join(d, "scanB"), 0.1, 8, "liveB_0001_0002_p4_lima1"))
    t2.start()
    t2.join()
    t0 = time.time()
    while time.time() - t0 < 5 and not (w.scan.key.startswith("liveB") and w.scan.n_frames == 8):
        app.processEvents()
        time.sleep(0.02)
    print("now showing:", w.scan.key, w.scan.n_frames, "frame", w.frame)
    assert w.scan.key.startswith("liveB") and w.scan.n_frames == 8 and w.frame == 7
    w.close()
    for _ in range(20):
        app.processEvents()
        time.sleep(0.02)
    assert not QT_PROBLEMS, QT_PROBLEMS
    print("LIVE TEST OK")
    for _ in range(20):
        app.processEvents()
        time.sleep(0.02)


if __name__ == "__main__":
    main()
