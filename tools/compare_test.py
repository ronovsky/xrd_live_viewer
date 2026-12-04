"""GUI test of frame comparison: pin frames from two scans, modes, waterfall, export, go-to.

    python tools/compare_test.py FOLDER_WITH_TWO_OR_MORE_SCANS [screenshot.png]
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402

from xrdlive.gui import MainWindow  # noqa: E402

warnings = []


def handler(mode, ctx, msg):
    if "thread" in msg.lower() or "timer" in msg.lower():
        warnings.append(msg)


def wait(cond, timeout, app):
    t0 = time.time()
    while not cond():
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        if time.time() - t0 > timeout:
            return False
        time.sleep(0.02)
    return True


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    folder = sys.argv[1]
    shot = sys.argv[2] if len(sys.argv) > 2 else None
    QtCore.qInstallMessageHandler(handler)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_cmp_")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(folder, 2.0, 0, None, settings=settings)
    w.show()
    w.chk_newest.setChecked(False)
    cp = w.compare
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    check(wait(lambda: w.scan is not None and len(w.sources) >= 2, 60, app), f"{len(w.sources)} scans found")
    keys = sorted(w.sources, key=lambda k: -w.sources[k].mtime)
    a, b = keys[0], keys[1]
    w.open_scan(a)
    check(wait(lambda: w.scan is not None and w.scan.key == a, 60, app), f"opened {a}")
    na = w.scan.n_frames
    cp.ed_frames.setText(f"0, {na // 4}-{na // 2}:{max(1, na // 4)}, -1")
    cp.add_frames()
    n_a = len(cp.pins)
    check(n_a >= 3, f"pinned {n_a} frames of {a}")
    w.open_scan(b)
    check(wait(lambda: w.scan is not None and w.scan.key == b, 60, app), f"opened {b}")
    w.set_frame(w.scan.n_frames // 2)
    cp.pin_current()
    cp.pin_current()  # duplicate ignored
    check(len(cp.pins) == n_a + 1, "pinned current frame of the second scan (duplicate ignored)")
    check(all(c.isVisible() for c in cp.items), "pinned curves of both scans drawn")
    check(len(cp.hm_marks) == 1, "heatmap marks the pinned frame of the open scan")

    w.vb1.setXRange(2.0, 6.0, padding=0)
    bad = 0
    for mode in range(4):
        w.cmb_mode.setCurrentIndex(mode)
        app.processEvents()
        y0, y1 = w.vb1.viewRange()[1]
        for yy in cp.y_in_window(2.0, 6.0) + [w._y(w.P[w.frame][(w.scan.q >= 2) & (w.scan.q <= 6)])]:
            yy = yy[np.isfinite(yy)]
            if yy.size and (yy.min() < y0 - 1e-9 or yy.max() > y1 + 1e-9):
                bad += 1
    check(bad == 0, "auto-Y keeps all pinned curves and the current frame visible in every mode")
    w.cmb_mode.setCurrentIndex(0)
    cp.spin_off.setValue(0.5)
    app.processEvents()
    ys = [np.nanmedian(y) for y in cp.y_in_window(2.0, 6.0)]
    check(cp._step > 0 and ys[-1] > ys[0], f"waterfall offset applied (step {cp._step:.3g})")
    cp.list.item(0).setCheckState(Qt.Unchecked)
    app.processEvents()
    check(not cp.items[0].isVisible(), "unticked curve hidden")
    cp.chk_current.setChecked(False)
    check(not w.curve.isVisible(), "current frame can be hidden")
    cp.chk_current.setChecked(True)

    out = os.path.join(tmp, "cmp.txt")
    QtWidgets.QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (out, ""))
    cp.export()
    arr = np.loadtxt(out, comments="#")
    check(arr.shape[1] == 2 * (len(cp.pins) - 1), f"export: {arr.shape[1] // 2} curves (unticked left out)")

    target = cp.pins[1]
    cp._goto(cp.list.item(1))
    check(wait(lambda: w.scan is not None and w.scan.key == target.key and w.frame == target.frame, 60, app),
          f"double-click goes to {target.short}")
    if shot:
        app.processEvents()
        w.grab().save(shot)
        print("screenshot:", shot)
    cp.clear()
    check(not cp.pins and not cp.legend.isVisible(), "clear")
    check(not warnings, f"Qt threading warnings: {len(warnings)}")
    w.close()
    print("COMPARE TEST", "FAILED: " + "; ".join(fails) if fails else "OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
