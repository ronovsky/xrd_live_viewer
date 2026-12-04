"""GUI test of frame comparison: pin frames from several scans, modes, waterfall, export, go-to,
averaging windows (open scan and backend), pinning in other scans, auto-pins for new scans.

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

from xrdlive import processing as proc  # noqa: E402
from xrdlive import scanio  # noqa: E402
from xrdlive.compare import ApplyDialog, scan_no  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402

warnings = []
MODES = [(bg, n) for bg in (False, True) for n in range(4)]  # background × normalization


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
    w.spin_pk0.setValue(2.6)
    w.spin_pk1.setValue(2.9)
    for bgm, nrm in MODES:
        w.set_mode(bgm, nrm)
        app.processEvents()
        y0, y1 = w.vb1.viewRange()[1]
        for yy in cp.y_in_window(2.0, 6.0) + [w._y(w._current()[0][(w.scan.q >= 2) & (w.scan.q <= 6)])]:
            yy = yy[np.isfinite(yy)]
            if yy.size and (yy.min() < y0 - 1e-9 or yy.max() > y1 + 1e-9):
                bad += 1
    check(bad == 0, "auto-Y keeps all pinned curves and the current frame visible in all 8 modes")

    # ---- normalization to a peak in a q range
    pr = (2.6, 2.9)
    w.set_mode(False, proc.N_PEAK)
    app.processEvents()
    qs = w.scan.q
    hcur = proc.peak_measure(qs, w._current()[0], *pr, proc.N_PEAK, baseline=True)
    hpins = [proc.peak_measure(p.q, cp.processed(p), *pr, proc.N_PEAK, baseline=True) for p, _ in cp._shown()]
    hrows = proc.peak_measure(qs, w.P, *pr, proc.N_PEAK, baseline=True)
    check(abs(hcur - 1) < 1e-6 and all(abs(h - 1) < 1e-6 for h in hpins if np.isfinite(h))
          and np.nanmax(np.abs(hrows - 1)) < 1e-6,
          f"peak height in q {pr[0]}-{pr[1]} = 1 for current frame, {len(hpins)} pins and every heatmap row")
    check(w.pk_region.isVisible() and "peak height" in w.mode_text(), f"range shown; y label '{w.mode_text()}'")
    w.set_mode(True, proc.N_AREA)
    app.processEvents()
    acur = proc.peak_measure(qs, w._current()[0], *pr, proc.N_AREA, baseline=False)
    check(abs(acur - 1) < 1e-6 or not np.isfinite(acur), f"bg-subtracted, ÷ peak area: area = {acur:.6g}")
    w.pk_region.setRegion((2.65, 2.95))
    w.pk_region.sigRegionChangeFinished.emit(w.pk_region)
    app.processEvents()
    check(abs(w.spin_pk0.value() - 2.65) < 1e-3 and abs(w.spin_pk1.value() - 2.95) < 1e-3
          and w.mode_key()[3] == w.pk_range(), "dragging the region sets the range and recomputes")
    w.chk_trace.setChecked(True)
    app.processEvents()
    ref = proc.peak_measure(qs, w._filled() - w._background(w._filled()), 2.65, 2.95, proc.N_AREA, baseline=False)
    check(w.tw.isVisible() and w.trace_vals is not None and len(w.trace_vals) == w.scan.n_frames
          and np.allclose(w.trace_vals, ref, equal_nan=True), "peak trace = area per frame before normalization")
    w.chk_trace.setChecked(False)
    w.set_mode(False, 0)
    check(not w.pk_region.isVisible() and not w.tw.isVisible(), "range and trace hidden without peak normalization")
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

    # ---- averaging of the current frame (frame bar), pinned as shown
    f0 = w.frame
    w.spin_avg_m.setValue(2)
    w.spin_avg_p.setValue(3)
    app.processEvents()
    F, n = w._filled(), w.scan.n_frames
    lo, hi = max(0, f0 - 2), min(n - 1, f0 + 3)
    _, ycur = w.curve.getData()
    check(w.avg_range() == (lo, hi) and np.allclose(ycur, F[lo:hi + 1].mean(axis=0), equal_nan=True),
          f"current curve = average of frames {lo}-{hi}")
    check(w.avg_band.isVisible() and f"avg {lo}" in w.lbl_frame.text(), "heatmap band and frame label show the window")
    w.spin_pk0.setValue(2.6)
    w.spin_pk1.setValue(2.9)
    for bgm, nrm in MODES:
        w.set_mode(bgm, nrm)
        app.processEvents()
        y0, y1 = w.vb1.viewRange()[1]
        yy = w._y(w._current()[0][(w.scan.q >= 2) & (w.scan.q <= 6)])
        yy = yy[np.isfinite(yy)]
        if yy.size and (yy.min() < y0 - 1e-9 or yy.max() > y1 + 1e-9):
            bad += 1
    check(bad == 0, "auto-Y follows the averaged curve in every mode")
    w.set_mode(False, 0)
    k0 = w.scan.key
    w.set_frame(min(n - 1, f0 + 1))
    cp.pin_current()
    pcur = cp.pins[-1]
    check((pcur.minus, pcur.plus) == (2, 3) and np.allclose(pcur.I, w.current_raw()),
          "pinning takes the averaged curve shown")
    w.open_scan(b)
    check(wait(lambda: w.scan is not None and w.scan.key == b, 60, app) and w.avg_range()[1] > w.avg_range()[0],
          "averaging stays when another scan is opened")
    w.spin_avg_m.setValue(0)
    w.spin_avg_p.setValue(0)
    app.processEvents()
    check(not w.avg_band.isVisible(), "0/0 = single frame again")
    w._pending_frame = (k0, f0)
    w.open_scan(k0)
    wait(lambda: w.scan is not None and w.scan.key == k0, 60, app)

    # ---- averaging windows of pins
    cp.list.item(0).setCheckState(Qt.Checked)
    pa = cp.pins[1]  # of scan a, which is open now
    cp.set_window([pa], 2, 3)
    F, n = w._filled(), w.scan.n_frames
    lo, hi = max(0, pa.frame - 2), min(n - 1, pa.frame + 3)
    check(pa.lo == lo and pa.hi == hi and np.allclose(pa.I, F[lo:hi + 1].mean(axis=0)),
          f"open scan: frame {pa.frame} averaged over frames {lo}-{hi}")
    app.processEvents()
    bands = [m for m in cp.hm_marks if not hasattr(m, "angle")]
    n_avg = sum(1 for q_, _ in cp._shown() if q_.key == w.scan.key and q_.averaged)
    check(len(bands) == n_avg >= 1, f"heatmap shows averaged pins as bands ({n_avg})")
    pb = next(p for p in cp.pins if p.key == b)
    cp.set_window([pb], 1, 1)
    check(wait(lambda: not pb.pending and pb.n == 3, 60, app), f"window of a pin of another scan changed ({pb.short})")
    old = scanio.MIN_AGE_S
    scanio.MIN_AGE_S = 0
    try:
        ref = scanio.load_scan(w.sources[b])
    finally:
        scanio.MIN_AGE_S = old
    check(np.allclose(pb.I, proc.fill_nan(ref.I[pb.frame - 1:pb.frame + 2]).mean(axis=0), rtol=1e-6),
          "average of the other scan (read in the backend) matches the full load")

    others = [k for k in keys if k not in (a, b)][:3]
    fr = max(2, min(w.sources[k].n_frames for k in others) // 2)
    dlg = ApplyDialog(cp, w.sources, str(fr), 2, 3, cp.auto)
    nos = {scan_no(k) for k in others}
    dlg.ed_filter.setText(", ".join(sorted(nos)))
    dlg.tick_shown()
    ticked = dlg.keys()
    check(set(others) <= set(ticked) and all(scan_no(k) in nos for k in ticked),
          f"dialog: typing scan numbers {', '.join(sorted(nos))} ticks those scans")
    r = dlg.result_dict()
    check((r["frames"], r["minus"], r["plus"]) == (str(fr), 2, 3), "dialog returns frames and window")
    nadd = cp.apply_to_scans(str(fr), 2, 3, others)
    newp = [p for p in cp.pins if p.key in others]
    check(nadd == len(others) == len(newp), f"pinned frame {fr} (-2/+3) in {len(others)} other scans")
    check(wait(lambda: all(not p.pending for p in newp), 120, app)
          and all(p.q is not None and p.lo == fr - 2 and p.n >= 3 for p in newp),
          "their averages arrive from the backend")

    c = next((k for k in keys if all(p.key != k for p in cp.pins)), None)
    if c is not None:
        cp.set_auto(True, "3", 1, 1, 10)
        srcs = dict(w.sources)
        w._sources_updated({k: v for k, v in srcs.items() if k != c})
        w._sources_updated(srcs)  # c appears as a new scan
        pc = [p for p in cp.pins if p.key == c]
        check(len(pc) == 1 and pc[0].auto, f"new scan {c} auto-pinned")
        check(wait(lambda: not pc[0].pending and pc[0].q is not None, 60, app) and pc[0].n == 3,
              "auto-pin averages frames 2-4 of the new scan")
        cp.set_auto(False)
    # window past the end of a scan: partial average, re-read when the scan grows
    k = others[0]
    nk = w.sources[k].n_frames
    pe = cp._new_pin(k, nk - 1, 1, 2)
    cp._fill([pe])
    check(wait(lambda: not pe.pending, 60, app) and pe.q is not None and not pe.complete
          and "waiting for more" in pe.label, f"window past the last frame: partial ({pe.lo}-{pe.hi}), marked waiting")
    pe.n_frames -= 1  # pretend the scan had one frame less when it was read
    cp.sources_changed(w.sources, set())
    check(pe.pending, "a grown scan triggers a new read of incomplete pins")
    check(wait(lambda: not pe.pending, 60, app), "re-read finished")
    if shot:
        app.processEvents()
        w.grab().save(shot)
        print("screenshot:", shot)
    # frame slider on its own line
    check(w.slider.width() > 0.5 * w.width(), f"frame slider on its own line: {w.slider.width()} of {w.width()} px")
    # pins remembered for the next start
    cp.clear()
    check(not cp.pins and not cp.legend.isVisible(), "clear")
    pa = cp._new_pin(a, 3, 1, 2)
    pb = cp._new_pin(b, 5, 0, 0)
    cp._fill([pa, pb])
    cp.list.item(1).setCheckState(Qt.Unchecked)
    want = [(p.key, p.frame, p.minus, p.plus, p.color) for p in cp.pins]
    w._save_settings()
    check(not warnings, f"Qt threading warnings: {len(warnings)}")
    w.close()
    app.processEvents()
    w2 = MainWindow(folder, 2.0, 0, None, settings=settings)
    w2.show()
    w2.chk_newest.setChecked(False)
    cp2 = w2.compare
    ok = wait(lambda: cp2.restore_box is not None and cp2.restore_box.isVisible(), 60, app)
    check(ok and "2 pinned frame(s)" in cp2.restore_box.text(), "restart: asks whether to load the 2 pins of the last session")
    if ok:
        cp2.restore_box.buttons()[0].click()   # "Load"
    check(wait(lambda: len(cp2.pins) == 2 and all(p.q is not None for p in cp2.pins), 60, app),
          "Load: both pins back with data")
    got = [(p.key, p.frame, p.minus, p.plus, p.color) for p in cp2.pins]
    check(got == want, f"same scans, frames, windows and colours: {got}")
    check(cp2.list.item(1).checkState() == Qt.Unchecked and cp2.pins[0].n == 4, "hidden pin stays hidden; window 2-5 averaged")
    w2.close()
    app.processEvents()
    # declining keeps the saved list for the next start
    w3 = MainWindow(folder, 2.0, 0, None, settings=settings)
    w3.show()
    ok = wait(lambda: w3.compare.restore_box is not None and w3.compare.restore_box.isVisible(), 60, app)
    if ok:
        [bt for bt in w3.compare.restore_box.buttons() if bt.text() == "Not now"][0].click()
    app.processEvents()
    w3._save_settings()
    check(ok and not w3.compare.pins and len(w3.compare.saved_pins()) == 2, "Not now: nothing loaded, list kept for later")
    w3.close()
    print("COMPARE TEST", "FAILED: " + "; ".join(fails) if fails else "OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
