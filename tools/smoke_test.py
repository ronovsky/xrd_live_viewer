"""Headless smoke test of the GUI.

    python tools/smoke_test.py FOLDER_OR_ZIP [OUT_DIR]

Opens the viewer off-screen on FOLDER (depth 0), waits for the newest scan to
load, steps through frames in every intensity mode and checks that the curve
always stays inside the visible y-range. Saves screenshots to OUT_DIR.
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
if os.name == "nt":
    os.environ.setdefault("QT_QPA_FONTDIR", r"C:\Windows\Fonts")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive.gui import MainWindow  # noqa: E402


QT_PROBLEMS = []


def _qt_handler(mode, ctx, msg):
    if any(k in msg for k in ("different thread", "another thread", "Cannot create children")):
        QT_PROBLEMS.append(msg)
    sys.__stderr__.write(msg + "\n")


QtCore.qInstallMessageHandler(_qt_handler)


def wait(app, cond, timeout=60):
    t = time.time()
    while not cond():
        app.processEvents()
        time.sleep(0.02)
        if time.time() - t > timeout:
            raise TimeoutError
    app.processEvents()


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    folder = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else tempfile.mkdtemp()
    os.makedirs(out, exist_ok=True)
    app = QtWidgets.QApplication(sys.argv)
    ini = os.path.join(tempfile.mkdtemp(), "s.ini")
    w = MainWindow(folder, 1.0, 0, settings=QtCore.QSettings(ini, QtCore.QSettings.IniFormat))
    w.resize(1800, 1000)
    w.show()
    wait(app, lambda: w.scan is not None)
    print("scans found:", len(w.sources), "opened:", w.scan.key, w.scan.I.shape)
    print("masks:", {k: os.path.basename(s.mask) for k, s in w.sources.items()})
    print("header label:", w.lbl_mask.text())

    w.vb1.setXRange(4.2, 5.0, padding=0)  # around Pt/Ir 220
    w.spin_pk0.setValue(4.40)
    w.spin_pk1.setValue(4.65)
    w.chk_trace.setChecked(True)
    bad = 0
    modes = [(bg, n) for bg in (False, True) for n in range(4)]
    for mode, (bgm, nrm) in enumerate(modes):
        w.set_mode(bgm, nrm)
        app.processEvents()
        t = time.time()
        for f in range(w.scan.n_frames):
            w.set_frame(f)
            x, y = w.curve.getData()
            m = (x >= 4.2) & (x <= 5.0)
            y0, y1 = w.vb1.viewRange()[1]
            if np.isfinite(y[m]).any() and (np.nanmin(y[m]) < y0 - 1e-9 or np.nanmax(y[m]) > y1 + 1e-9):
                bad += 1
        dt = (time.time() - t) / w.scan.n_frames
        print(f"mode {mode} ({w.mode_text()}): {dt * 1000:.1f} ms/frame")
        w.set_frame(75)
        app.processEvents()
        w.grab().save(os.path.join(out, f"mode{mode}_frame75.png"))
    print("frames with curve outside y-window:", bad)
    for name in ("IrO2 hollandite", "TiO2 rutile", "Graphite-2H"):
        w.phase_checks[name].setChecked(True)
    w.set_mode(True, 1)
    w.vb1.setXRange(1.0, 8.0, padding=0)
    w.set_frame(75)
    app.processEvents()
    w.grab().save(os.path.join(out, "phases_bgsubnorm_frame75.png"))
    vis = sum(t.isVisible() for t, *_ in w.labels1)
    print(f"hkl labels: {len(w.labels1)} in pattern, {vis} visible at q 1-8")
    w.vb1.setXRange(2.2, 3.0, padding=0)
    app.processEvents()
    w.grab().save(os.path.join(out, "phases_zoom_hkl.png"))
    vis2 = sum(t.isVisible() for t, *_ in w.labels1)
    print(f"visible after zoom to q 2.2-3.0: {vis2}")
    print("screenshots in", out)
    w.close()
    for _ in range(20):
        app.processEvents()
        time.sleep(0.02)
    print("Qt threading warnings:", len(QT_PROBLEMS))
    return 1 if bad or QT_PROBLEMS else 0  # (now also counts warnings raised while closing)


if __name__ == "__main__":
    sys.exit(main())
