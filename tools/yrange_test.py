"""GUI test of the y range of the pattern (B7): with Auto-fit Y on the current curve fills the view
in all 8 intensity modes; with it off the curve never leaves the view entirely when walking through
the frames or switching background / normalization (the y range is refitted then).

    python tools/yrange_test.py SCAN.zip
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive import processing as proc  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_y_")
    st = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(sys.argv[1], 2.0, 0, None, settings=st)
    w.resize(1500, 1000)
    w.show()
    t0 = time.time()
    while w.scan is None and time.time() - t0 < 60:
        app.processEvents()
        time.sleep(0.02)
    for _ in range(20):
        app.processEvents()
    fails = []
    w.vb1.setXRange(2.0, 6.0, padding=0)
    nf = w.scan.n_frames
    for autoy in (True, False):
        w.chk_autoy.setChecked(autoy)
        for bg in (0, 1):
            for n in range(len(proc.NORMS)):
                w.cmb_bg.setCurrentIndex(bg)
                w.cmb_norm.setCurrentIndex(n)
                worst = 1.0
                for f in range(0, nf, max(1, nf // 12)):
                    w.set_frame(f)
                    app.processEvents()
                    x, y = w.curve.getData()
                    m = (x >= 2) & (x <= 6) & np.isfinite(y)
                    if m.sum() < 2:
                        continue        # frame without a peak in peak-normalized modes: gap
                    y0, y1 = w.vb1.viewRange()[1]
                    worst = min(worst, float(np.mean((y[m] >= y0) & (y[m] <= y1))))
                ok = worst >= (0.95 if autoy else 0.05)
                if not ok:
                    fails.append((autoy, bg, n))
                print(("ok   " if ok else "FAIL ") + f"auto-Y {'on ' if autoy else 'off'} {proc.BG_MODES[bg]:16s} "
                      f"{proc.NORMS[n]:26s} least fraction of the curve in view {worst:.2f}")
    w.close()
    print("PASS" if not fails else f"FAILED: {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
