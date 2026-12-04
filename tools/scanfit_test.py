"""GUI test of scan fits and trends (R14–R16): per-phase options, fitting frames of a scan in the
engine (parallel workers), skipping frames already fitted, the trend window (frame with the most of
the phase per scan, frames of one scan), saved results read back by a new window, automatic fits of
new scans.

    python tools/scanfit_test.py SCAN.zip [screenshot.png]
"""
import json
import os
import shutil
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive import refine  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402

warnings = []


def handler(mode, ctx, msg):
    if ("thread" in msg.lower() or "timer" in msg.lower()) and "precise timer" not in msg:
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
    src_zip = sys.argv[1]
    shot = sys.argv[2] if len(sys.argv) > 2 else None
    QtCore.qInstallMessageHandler(handler)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_scanfit_")
    res_dir = os.path.join(tmp, "results")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    settings.setValue("ref_results_dir", res_dir)
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    w = MainWindow(src_zip, 1.0, 0, None, settings=settings)
    w.resize(1500, 1000)
    w.show()
    rp = w.refine_panel
    check(wait(lambda: w.scan is not None, 60, app), "scan loaded")
    check(wait(lambda: not rp.fitter.busy(), 60, app), "empty results folder read")
    # phases and per-phase options
    for n, c in rp.fit_checks.items():
        c.setChecked(n in ("Pt", "Ir"))
    rp.spin_q0.setValue(2.0)
    rp.spin_q1.setValue(9.0)
    rp.set_options(dict(size="fit", strain="fix"))
    rp.phase_combos["Ir"]["cell"].setCurrentText("fix")
    rp.phase_combos["Pt"]["strain"].setCurrentText("fit")
    o = rp.options()
    check(o["phase_opts"] == {"Ir": {"cell": "fix"}, "Pt": {"strain": "fit"}}, f"per-phase options {o['phase_opts']}")
    check(not rp.phase_combos["Pt"]["texture"].isEnabled(), "texture per phase off in Le Bail")
    rp.ed_sframes.setText("40-60:10")
    rp.spin_workers.setValue(2)
    key = w.scan.key
    t0 = time.time()
    rp.fit_this_scan()
    check(rp.fitter.busy(), "scan fit started")
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 600, app), f"scan fit finished ({time.time() - t0:.0f} s)")
    print("     ", rp.lbl_scan.text())
    sid = next(iter(rp.fitter.store), None)
    recs = rp.fitter.store.get(sid, {}).get(key, {})
    check(sorted(recs) == [40, 50, 60] and all(r.get("ok") for r in recs.values()), f"frames fitted: {sorted(recs)}")
    r50 = recs.get(50, {})
    pt, ir = (r50.get("phases") or {}).get("Pt", {}), (r50.get("phases") or {}).get("Ir", {})
    check(ir.get("a") and ir["a"][1] in (None, 0) and pt.get("strain_pct") is not None,
          f"per-phase options used: Ir cell held {ir.get('a')}, Pt strain {pt.get('strain_pct')}")
    files = os.listdir(res_dir) if os.path.isdir(res_dir) else []
    check(len(files) == 1 and files[0].startswith(key), f"saved: {files}")
    # same setup again: nothing new to fit
    rp.fit_this_scan()
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 120, app), "second run finished")
    check("0 frames fitted" in rp.lbl_scan.text(), f"frames done are skipped: {rp.lbl_scan.text()!r}")

    # trends
    tw = rp.trends
    rp.btn_trends.click()
    app.processEvents()
    check(tw.isVisible() and tw.cmb_setup.count() == 1 and "Le Bail Pt+Ir" in tw.cmb_setup.currentText(),
          f"setup listed: {tw.cmb_setup.currentText()!r}")
    tw.cmb_phase.setCurrentText("Pt")
    tw.cmb_mode.setCurrentIndex(0)
    pts = tw.points()
    am = {fr: tw.amount(r, "Pt")[0] for fr, r in recs.items()}
    best = max(am, key=am.get)
    check(len(pts) == 1 and pts[0][2] == best, f"one point per scan at the frame with most Pt (frame {best}, {am})")
    check(tw.table.rowCount() == 1 and tw.plots["a"].isVisible() and tw.plots["amount"].listDataItems(),
          "plotted and tabled")
    tw.cmb_mode.setCurrentIndex(3)
    check(len(tw.points()) == 3 and tw.cmb_scan.isEnabled(), "frames of one scan: 3 points")
    tw.chk_all.setChecked(True)
    check(set(tw.points()[0][4]) == {"Pt", "Ir"}, "all phases")
    tw.cmb_mode.setCurrentIndex(1)
    check(len(tw.points()) == 1 and tw.points()[0][3] is None, "mean of the frames")
    if shot:
        tw.cmb_mode.setCurrentIndex(3)
        app.processEvents()
        tw.grab().save(shot)
        w.dock_refine.raise_()
        app.processEvents()
        w.grab().save(os.path.splitext(shot)[0] + "_tab.png")
        print("screenshot:", shot)
    # automatic fits of new scans: the same scan "appears" (its frames are done → quick job)
    rp.chk_sauto.setChecked(True)
    rp.sources_changed(w.sources, {key})
    check(rp.fitter.busy() or rp.fitter.queue, "new scan queued automatically")
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 120, app), "automatic fit finished")
    rp.chk_sauto.setChecked(False)
    rp.save_settings()
    w.close()
    app.processEvents()

    # a new window reads the saved results back
    w2 = MainWindow(src_zip, 1.0, 0, None, settings=settings)
    w2.show()
    rp2 = w2.refine_panel
    check(wait(lambda: rp2.fitter.store and not rp2.fitter.busy(), 120, app), "saved results read at start")
    n = sum(len(v) for d in rp2.fitter.store.values() for v in d.values())
    check(n == 3 and rp2.fitter.setups.get(sid, {}).get("label", "").startswith("Le Bail"),
          f"{n} saved frame fits, setup {rp2.fitter.setups.get(sid, {}).get('label')!r}")
    check(rp2.phase_combos.get("Ir", {}).get("cell") is not None
          and rp2.phase_combos["Ir"]["cell"].currentText() == "fix", "per-phase options remembered")
    check(not warnings, f"Qt threading warnings: {len(warnings)} {warnings[:2]}")
    w2.close()
    shutil.rmtree(tmp, ignore_errors=True)
    print("SCANFIT TEST", "FAILED: " + "; ".join(fails) if fails else "OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
