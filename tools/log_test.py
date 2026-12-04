"""GUI test of the interaction log (B18): actions, view, frames and fits streams, no hover,
session folder, compression of earlier sessions, size of a busy session.

    python tools/log_test.py SCAN.zip
"""
import glob
import gzip
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from PySide6 import QtCore, QtGui, QtTest, QtWidgets  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402

from xrdlive import interlog  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402


def wait(cond, timeout, app):
    t0 = time.time()
    while not cond():
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        if time.time() - t0 > timeout:
            return False
        time.sleep(0.02)
    return True


def settle(app, n=10):
    for _ in range(n):
        app.processEvents()


def read(d, stream):
    out = []
    for f in sorted(glob.glob(os.path.join(d, f"{stream}_*.log"))):
        out += open(f, encoding="utf-8").read().splitlines()
    for f in sorted(glob.glob(os.path.join(d, f"{stream}_*.log.gz"))):
        out += gzip.open(f, "rt", encoding="utf-8").read().splitlines()
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    src = sys.argv[1]
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_log_")
    logs = os.path.join(tmp, "logs")
    # an "earlier session" with an uncompressed file → must be gzipped at start
    old = os.path.join(logs, "2000-01-01_000000")
    os.makedirs(old)
    with open(os.path.join(old, "actions_2000-01-01.log"), "w") as f:
        f.write("2000-01-01 00:00:00.000\tsession start\n")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(src, 2.0, 0, None, settings=settings, log_dir=logs)
    w.resize(1500, 1000)
    w.show()
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    check(wait(lambda: w.scan is not None, 60, app), "scan opened")
    settle(app)
    sess = w.ilog.dir
    check(os.path.dirname(sess) == logs, f"session folder {os.path.basename(sess)}")

    # --- actions
    w.chk_log1d.click()                       # checkbox
    w.cmb_bg.setCurrentIndex(1)               # combo
    w.spin_minI.setValue(7.5)                 # spin box
    w.compare.ed_frames.setText("0, 5")
    w.compare.add_frames()                    # pins
    w.compare.list.item(0).setCheckState(Qt.Unchecked)
    w.stack.sections[0].btn.click()           # section header
    w.spin_line_w.setValue(3.0)
    QtTest.QTest.keyClick(w, Qt.Key_Right)    # shortcut
    w.statusBar().showMessage("hello status")
    menu = QtWidgets.QMenu(w)
    menu.addAction("Test menu entry")
    menu.popup(w.mapToGlobal(QtCore.QPoint(200, 200)))
    settle(app)
    QtTest.QTest.keyClick(menu, Qt.Key_Down)
    QtTest.QTest.keyClick(menu, Qt.Key_Return)
    settle(app)
    # --- frames
    nf = w.scan.n_frames
    for f in range(0, min(nf, 30)):
        w.set_frame(f)
    w.spin_avg_p.setValue(2)
    # --- view (pan / zoom)
    for k in range(50):
        w.vb1.setXRange(2.0 + 0.01 * k, 6.0 + 0.01 * k, padding=0)
    # --- hover must not be logged
    vb = w.vb1
    for k in range(50):
        p = vb.mapViewToScene(QtCore.QPointF(3.0 + 0.01 * k, 1.0))
        w.pw.scene().sigMouseMoved.emit(p)
    # --- fits
    w.fitwin.open()
    settle(app)
    w.fitwin.chk_pins.setChecked(True)
    w.fitwin.update_all()
    settle(app)
    t0 = time.perf_counter()
    for k in range(2000):
        interlog.log("view", "pattern", 1.0, 2.0, 3.0, 4.0)
    dt_us = (time.perf_counter() - t0) / 2000 * 1e6
    w.ilog.flush()
    A, V, F, FI = (read(sess, s) for s in ("actions", "view", "frames", "fits"))
    txt = "\n".join(A)
    for what in ("session start", "chk_log1d", "cmb_bg", "spin_minI\t7.5", "pin\t", "list item",
                 "'Experiment folder (watched)'", "spin_line_w\t3", "key\tRight", "status\thello status",
                 "menu\tTest menu entry", "open scan", "scan loaded", "watch"):
        check(what in txt, f"actions: {what!r}")
    check(len(F) >= 25 and any("avg 29-31" in l for l in F), f"frames: {len(F)} lines, averaging window")
    check(sum(l.split("\t")[1] == "pattern" for l in V) >= 2050, f"view: {len(V)} lines, plot named")
    check(any(l.split("\t")[1:4] == ["pattern", "2.49", "6.49"] for l in V), "view: pan to 2.49-6.49 logged")
    check(len(FI) >= 1 and any("fwhm" in l for l in FI), f"fits: {len(FI)} lines")
    check(not glob.glob(os.path.join(sess, "hover*")) and "hover" not in txt, "no hover stream")
    check(all(l.count("\t") >= 1 and l[:4].isdigit() for l in A + V + F + FI), "every line time-stamped")
    check(os.path.exists(os.path.join(old, "actions_2000-01-01.log.gz"))
          and not os.path.exists(os.path.join(old, "actions_2000-01-01.log")), "earlier session gzipped")
    check(dt_us < 50, f"queueing a line costs {dt_us:.1f} µs in the GUI thread")
    size = sum(os.path.getsize(f) for f in glob.glob(os.path.join(sess, "*")))
    nl = len(A) + len(V) + len(F) + len(FI)
    print(f"     {nl} lines, {size / 1024:.1f} kB ({size / max(nl, 1):.0f} B/line)")
    # --- switching logging off and on in the GUI
    w.chk_log.click()
    settle(app)
    check(w.ilog is None and interlog._current is None, "logging switched off")
    A_off = read(sess, "actions")
    check(A_off and "logging switched off" in A_off[-2] and "session end" in A_off[-1], "off: last lines written")
    w.chk_autoy.click()
    w.set_frame(3)
    settle(app)
    n_after = len(read(sess, "actions")) + len(read(sess, "frames"))
    check(n_after == len(A_off) + len(read(sess, "frames")) and read(sess, "actions") == A_off,
          "nothing logged while off")
    check(settings.value("log_on", True, bool) is False, "off remembered")
    w.chk_log.click()
    settle(app)
    check(w.ilog is not None and w.ilog.dir != sess, f"switched on again: new session {os.path.basename(w.ilog.dir)}")
    sess = w.ilog.dir
    w.chk_autoy.click()
    w.ilog.flush()
    check(any("logging switched on" in l for l in read(sess, "actions"))
          and any("chk_autoy" in l for l in read(sess, "actions")), "logging again after switching on")
    w.close()
    settle(app)
    A = read(sess, "actions")
    check(A and "session end" in A[-1], "session end written on close")
    check(interlog._current is None, "log uninstalled after close")
    print("PASS" if not fails else f"FAILED: {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
