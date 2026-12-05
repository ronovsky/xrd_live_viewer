"""GUI test of the scan list columns and the peak-fit analysis window.

    python tools/fit_test.py FOLDER_WITH_TWO_OR_MORE_SCANS [q0 q1 [scan number with a peak there [screenshot.png]]]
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

from xrdlive.compare import scan_no  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402

warnings = []


def handler(mode, ctx, msg):
    if ("thread" in msg.lower() or "timer" in msg.lower()) and "precise timer" not in msg:  # Windows timer-resolution notice
        warnings.append(msg)
        print("     Qt:", msg[:160])


def wait(cond, timeout, app):
    t0 = time.time()
    while not cond():
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        if time.time() - t0 > timeout:
            return False
        time.sleep(0.02)
    return True


def settle(app, t=0.3):
    t0 = time.time()
    while time.time() - t0 < t:
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        time.sleep(0.02)


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    folder = sys.argv[1]
    q0, q1 = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (4.40, 4.65)
    want = sys.argv[4] if len(sys.argv) > 4 else "0181"
    shot = sys.argv[5] if len(sys.argv) > 5 else None
    QtCore.qInstallMessageHandler(handler)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_fit_")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(folder, 2.0, 0, None, settings=settings)
    w.resize(1500, 950)
    w.show()
    w.chk_newest.setChecked(False)
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    check(wait(lambda: w.scan is not None and len(w.sources) >= 2, 60, app), f"{len(w.sources)} scans found")

    # ---------------------------------------------------------------- scan list columns
    t = w.tree
    h = t.header()
    labels = [t.headerItem().text(i) for i in range(t.columnCount())]
    check(labels[:3] == ["Scan", "No.", "Frames"], f"scan list columns {labels}")
    rows = [t.topLevelItem(i) for i in range(t.topLevelItemCount())]
    check(all(r.text(1) == scan_no(r.data(0, Qt.UserRole)) for r in rows), "second column = scan number")
    check(all(h.sectionResizeMode(i) == QtWidgets.QHeaderView.Interactive for i in range(h.count()))
          and h.sectionsMovable(), "columns resizable by dragging and movable")
    mt = [w.sources[r.data(0, Qt.UserRole)].mtime for r in rows]
    check(mt == sorted(mt, reverse=True), "default order: newest first")
    t.sortByColumn(1, Qt.AscendingOrder)
    nos = [int(t.topLevelItem(i).text(1)) for i in range(t.topLevelItemCount()) if t.topLevelItem(i).text(1).isdigit()]
    check(nos == sorted(nos), f"click 'No.' sorts by scan number numerically: {nos[:6]}…")
    h.resizeSection(0, 123)
    h.setSectionHidden(4, True)
    h.moveSection(h.visualIndex(2), 0)
    w._sources_updated(dict(w.sources))   # a folder poll rebuilds the list
    settle(app)
    check(h.sectionSize(0) == 123 and h.isSectionHidden(4) and h.visualIndex(2) == 0,
          "width, hidden column and order survive a folder poll")
    w._save_settings()

    # ---------------------------------------------------------------- fit window
    fw = w.fitwin
    key = next((k for k in w.sources if scan_no(k) == want), None)
    if key is not None:
        w.open_scan(key)
        check(wait(lambda: w.scan is not None and w.scan.key == key, 60, app), f"opened {key}")
        w.set_frame(w.scan.n_frames * 3 // 4)
    w.set_mode(False, 0)
    fw.open()
    settle(app)
    check(fw.isVisible() and fw.region.isVisible(), "fit window opens, orange q region shown in the pattern")
    fw.spin_q0.setValue(q0)
    fw.spin_q1.setValue(q1)
    settle(app)
    a, b = fw.region.getRegion()
    check(abs(a - q0) < 1e-6 and abs(b - q1) < 1e-6, f"typed q range moves the region: {a:.3f}–{b:.3f}")
    fw.region.setRegion((q0 - 0.01, q1))
    settle(app)
    check(abs(fw.spin_q0.value() - (q0 - 0.01)) < 1e-6, "dragging the region updates the q fields")
    fw.region.setRegion((q0, q1))
    fw.params_changed()
    settle(app)
    x, y = fw.curve_fit.getData()
    check(x is not None and len(x) > 5 and np.isfinite(y).any(), f"current frame fit drawn ({0 if x is None else len(x)} pts)")
    check("centre" in fw.lbl_cur.text(), "current fit result: " + fw.lbl_cur.text()[:120])

    # pinned frames
    w.compare.pin_current()
    settle(app, 0.5)
    pin_rows = [r for r in fw._rows if r[1] == "pin"]
    check(len(pin_rows) == 1 and pin_rows[0][2].ok, f"pinned frame fitted: {pin_rows[0][2].msg if pin_rows else '-'}")
    r_pin = pin_rows[0][2] if pin_rows else None

    # fit frames of all scans (window −2/+2)
    f = min(50, w.scan.n_frames - 3)
    fw.ed_frames.setText(str(f))
    fw.spin_m.setValue(2)
    fw.spin_p.setValue(2)
    fw.ed_scans.setText("")
    from xrdlive.seriesfilter import TICKED_SAMPLES    # every sample in the folder (all ticked)
    fw.cmb_sample.setCurrentIndex(fw.cmb_sample.findData(TICKED_SAMPLES))
    fw.fit_scans_clicked()
    nsc = len(w.sources)
    nsc = sum(s_.n_frames > f for s_ in w.sources.values())
    ok = wait(lambda: len(fw.pins) == nsc and all(p.q is not None or p.error for p in fw.pins), 120, app)
    settle(app, 0.5)
    check(ok, f"frame {f} (avg {f - 2}–{f + 2}) fetched in all {nsc} scans that have it")
    rows = [r for r in fw._rows if r[1] == "scan"]
    n_ok = sum(r[2].ok for r in rows)
    check(len(rows) == nsc and fw.table.rowCount() == len(fw._rows), f"table: {fw.table.rowCount()} rows, {n_ok} ok fits")
    check(all(p.n == 5 for p in fw.pins if p.q is not None and p.complete), "each scan fit averages 5 frames")
    ser = fw._series()
    xs = sorted(x for pts in ser.values() for x, _, _ in pts)
    check(xs and all(isinstance(v, int) for v in xs), f"plotted against scan number: {xs}")
    n_pts = sum(len(it.data) for plot, it in fw.plot_items if hasattr(it, "data") and plot is fw.pf
                and it.__class__.__name__ == "ScatterPlotItem")
    check(n_pts == len(xs), f"FWHM plot has {n_pts} points with error bars")
    eb = [it for plot, it in fw.plot_items if it.__class__.__name__ == "ErrorBarItem"]
    check(len(eb) >= 3, f"{len(eb)} error-bar items (amplitude, FWHM, centre)")
    good = [r for _, _, r in rows if r.ok]
    if good:
        r = good[0]
        check(r.d_fwhm > 0 and r.d_amp > 0 and q0 <= r.center <= q1,
              f"example: FWHM {r.fwhm:.4f}±{r.d_fwhm:.4f}, A {r.amp:.4g}±{r.d_amp:.2g}, centre {r.center:.4f}")

    # changing the endpoint count refits everything
    before = {p.id: r.slope for p, _, r in fw._rows if p.q is not None}
    fw.spin_nend.setValue(12)
    settle(app, 0.5)
    after = {p.id: r.slope for p, _, r in fw._rows if p.q is not None}
    check(any(abs(before[k] - after[k]) > 0 for k in before if k in after), "end-point count change refits")
    fw.spin_nend.setValue(5)

    # fitted as displayed with ÷ peak height in the same range: amplitude ≈ 1
    w.spin_pk0.setValue(q0)
    w.spin_pk1.setValue(q1)
    w.set_mode(False, 2)
    fw.cmb_on.setCurrentIndex(1)
    settle(app, 0.6)
    amps = [r.amp for p, _, r in fw._rows if r.ok]
    check(amps and 0.6 < np.median(amps) < 1.4, f"as displayed (÷ peak height): median amplitude {np.median(amps) if amps else 'n/a'}")
    x, y = fw.curve_fit.getData()
    cur = w._current()[0]
    m = (w.scan.q >= q0) & (w.scan.q <= q1)
    check(x is not None and len(x) and abs(np.nanmax(y) - np.nanmax(cur[m])) < 0.5,
          "displayed fit drawn over the normalized pattern")
    fw.cmb_on.setCurrentIndex(0)
    settle(app, 0.4)
    x, y = fw.curve_fit.getData()
    check(x is not None and len(x) and abs(np.nanmax(y) - np.nanmax(cur[m])) < 0.5,
          "raw fit scaled onto the normalized pattern")
    if r_pin is not None:
        rp = [r for _, s_, r in fw._rows if s_ == "pin"][0]
        check(abs(rp.fwhm - r_pin.fwhm) < 1e-9, "raw fit does not depend on the display mode")
    w.set_mode(True, 0)
    settle(app, 0.3)
    x, _ = fw.curve_fit.getData()
    check(x is None or len(x) == 0, "raw fit not drawn over SNIP-subtracted data")
    w.set_mode(False, 0)

    # automatic fits of new scans
    fw.ed_frames.setText("10")
    fw.spin_m.setValue(0)
    fw.spin_p.setValue(0)
    fw.chk_auto.setChecked(True)
    check(fw.auto["on"] and fw.auto["frames"] == "10", "auto-fit rule stored")
    newest = max(w.sources, key=lambda k: w.sources[k].mtime)
    n0 = len(fw.pins)
    fw.sources_changed(w.sources, {newest})
    ok = wait(lambda: any(p.auto and p.key == newest and p.q is not None for p in fw.pins), 60, app)
    settle(app, 0.4)
    check(ok and len(fw.pins) == n0 + 1, f"new scan {newest} fitted automatically at frame 10")
    fw.chk_auto.setChecked(False)

    # go to a point
    other = [k for k in w.sources if k != w.scan.key][0]
    fw.goto(other, 7)
    check(wait(lambda: w.scan is not None and w.scan.key == other and w.frame == 7, 60, app), f"click → {other} frame 7")

    # table columns adjustable; export
    th = fw.table.horizontalHeader()
    check(th.sectionsMovable() and th.sectionResizeMode(0) == QtWidgets.QHeaderView.Interactive,
          "fit table columns resizable / movable")
    fw.table.sortByColumn(6, Qt.AscendingOrder)
    vals = [fw.table.item(i, 6).data(Qt.UserRole + 1) for i in range(fw.table.rowCount())
            if fw.table.item(i, 6) is not None and fw.table.item(i, 6).text()]
    check(vals == sorted(vals), "sorting the table by FWHM is numeric")
    path = os.path.join(tmp, "fits.tsv")
    orig = QtWidgets.QFileDialog.getSaveFileName
    QtWidgets.QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (path, ""))
    fw.export()
    QtWidgets.QFileDialog.getSaveFileName = orig
    txt = open(path, encoding="utf-8").read().splitlines()
    check(txt[0].startswith("# xrdlive peak fit") and len(txt) == 3 + len(fw._rows), f"export: {len(txt) - 3} rows")
    if shot:
        settle(app, 0.5)
        fw.grab().save(shot)
        w.grab().save(os.path.splitext(shot)[0] + "_main.png")
        print("screenshots:", shot)

    # restore column layout in a new window
    w._save_settings()
    w.close()
    settle(app, 0.5)
    w2 = MainWindow(folder, 2.0, 0, None, settings=settings)
    h2 = w2.tree.header()
    check(h2.sectionSize(0) == 123 and h2.isSectionHidden(4) and h2.visualIndex(2) == 0,
          "scan list column layout restored after restart")
    check(w2.fitwin.spin_q0.value() == q0 and w2.fitwin.spin_nend.value() == 5, "fit settings restored")
    w2.close()
    settle(app, 0.5)
    check(not warnings, f"no Qt thread/timer warnings ({len(warnings)})")
    print("FIT TEST", "OK" if not fails else f"FAILED: {fails}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
