"""GUI test of the per-phase minimum relative intensity of the reference lines (B10).

    python tools/phasemin_test.py SCAN.zip
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
import pyqtgraph as pg  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive.gui import HEATMAP_MIN_I, MainWindow  # noqa: E402


def wait(cond, timeout, app):
    t0 = time.time()
    while not cond():
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        if time.time() - t0 > timeout:
            return False
        time.sleep(0.02)
    return True


def lines_of(w, plot, color):
    """q positions of the dashed / stick line items of one colour in a plot."""
    out = []
    for p, it in w.phase_items:
        if p is plot and isinstance(it, pg.PlotDataItem) and it.opts["pen"].color().name() == color:
            x, _ = it.getData()
            out += [] if x is None else list(np.round(x[::2], 4))
    return sorted(out)


def labels_of(w, color):
    return sorted(round(qq, 4) for t, qq, _ in w.labels1 if t.color.name() == color)


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    scan = sys.argv[1]
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_phmin_")
    ini = os.path.join(tmp, "s.ini")
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    settings = QtCore.QSettings(ini, QtCore.QSettings.IniFormat)
    w = MainWindow(scan, 1.0, 0, None, settings=settings)
    w.show()
    check(wait(lambda: w.scan is not None, 60, app), "scan loaded")
    for n, c in w.phase_checks.items():
        c.setChecked(n in ("Pt", "α-Ti"))
    w.chk_hkl.setChecked(True)
    w.chk_hmlines.setChecked(True)
    w.spin_minI.setValue(5)
    app.processEvents()
    pt = next(p for p in w.phases if p.name == "Pt")
    ti = next(p for p in w.phases if p.name == "α-Ti")
    cpt, cti = pt.color.lower(), ti.color.lower()
    check("Pt" in w.phase_min_spins and w.phase_min_spins["Pt"].text() == "all", "a min-I box per phase ('all')")

    def expect(p, thr):
        return sorted(np.round(p.q[p.rel >= thr], 4))

    base_pt = lines_of(w, w.p1, cpt)
    check(base_pt == expect(pt, 5), f"Pt lines with the global 5 %: {len(base_pt)}")
    w.phase_min_spins["Pt"].setValue(30)
    app.processEvents()
    check(lines_of(w, w.p1, cpt) == expect(pt, 30), f"Pt ≥ 30 %: pattern lines {len(lines_of(w, w.p1, cpt))} "
          f"(of {len(base_pt)})")
    check(lines_of(w, w.p3, cpt) == expect(pt, max(30, HEATMAP_MIN_I)), "Pt ≥ 30 % on the heatmap")
    check(lines_of(w, w.p2, cpt) == expect(pt, 30), "Pt ≥ 30 % in the stick strip")
    check(set(labels_of(w, cpt)) <= set(expect(pt, 30)), "no hkl labels below 30 %")
    check(lines_of(w, w.p1, cti) == expect(ti, 5), "α-Ti keeps the global 5 %")
    w.spin_minI.setValue(50)
    app.processEvents()
    check(lines_of(w, w.p1, cpt) == expect(pt, 50), "global min I above the phase's: the larger applies")
    w.spin_minI.setValue(5)
    w.phase_min_spins["α-Ti"].setValue(60)
    app.processEvents()
    check(lines_of(w, w.p1, cti) == expect(ti, 60) and lines_of(w, w.p1, cpt) == expect(pt, 30),
          "settings are per phase")
    nr = w._nearest_reflection(float(pt.q[pt.rel < 30][0]), 1e-4)
    check(nr is None or nr[1].name != "Pt", "hover ignores hidden reflections")
    w.btn_reload_ph.click()
    app.processEvents()
    check(w.phase_min_spins["Pt"].value() == 30, "kept over Reload")
    w.close()
    s2 = QtCore.QSettings(ini, QtCore.QSettings.IniFormat)
    w2 = MainWindow(scan, 1.0, 0, None, settings=s2)
    check(w2.phase_min_spins["Pt"].value() == 30 and w2.phase_min_spins["α-Ti"].value() == 60
          and w2.phase_min_spins["Ir"].value() == 0, "remembered after a restart")
    w2.close()
    print("ALL OK" if not fails else f"FAILED: {len(fails)}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
