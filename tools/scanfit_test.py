"""GUI test of scan fits and trends (R14–R16): per-phase options, fitting frames of a scan in the
engine (parallel workers), skipping frames already fitted, the trend window (frame with the most of
the phase per scan, frames of one scan), saved results read back by a new window, automatic fits of
new scans, the scan fit browser (frame slider over the saved full fits).

    python tools/scanfit_test.py SCAN.zip [screenshot.png]
"""
import json
import os
import shutil
import sys
import tempfile
import time

import numpy as np

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive import refine  # noqa: E402
from xrdlive.compare import scan_no  # noqa: E402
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
    files = sorted(os.listdir(res_dir)) if os.path.isdir(res_dir) else []
    check(len(files) == 2 and files[0].startswith(key) and files[0].endswith(refine.CURVES_SUFFIX)
          and files[1].endswith(refine.RESULTS_SUFFIX), f"saved: {files}")
    # same setup again: nothing new to fit
    rp.fit_this_scan()
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 120, app), "second run finished")
    check("0 frames fitted" in rp.lbl_scan.text(), f"frames done are skipped: {rp.lbl_scan.text()!r}")
    # every frame's full fit is saved; a frame without its curves file is fitted again
    cps = {fr: refine.curves_path(res_dir, key, sid, fr) for fr in (40, 50, 60)}
    check(all(os.path.isfile(c) for c in cps.values()) and all(r.get("curves") for r in recs.values()),
          f"curves saved per frame ({os.path.getsize(cps[50]) // 1024 if os.path.isfile(cps[50]) else 0} kB each)")
    full = refine.load_fit(cps[50]) if os.path.isfile(cps[50]) else {}
    check(full.get("frame") == 50 and set(full.get("phase_curves") or {}) == {"Pt", "Ir"}
          and len(full.get("y_calc") or []) == len(full.get("q") or [1]) and full.get("checks"),
          "saved fit has curves, ticks and checks")
    os.remove(cps[40])
    rp.fit_this_scan()
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 300, app), "third run finished")
    check("1 frames fitted" in rp.lbl_scan.text() and os.path.isfile(cps[40]),
          f"frame without curves fitted again: {rp.lbl_scan.text()!r}")

    # scan fit browser: scan list, frame slider (stops on fitted frames), Fit view of each frame
    sv = rp.scanview
    rp.btn_scanview.click()
    check(sv.isVisible() and sv.key() == key and sv.sid() == sid, f"browser opened on the open scan ({sv.key()})")
    sv.set_frame(50)
    check(wait(lambda: (sv.view.res or {}).get("frame") == 50, 30, app), "frame 50 read and shown")
    names = [it.name() for it in sv.view.p_main.listDataItems() if it.name()]
    check({"Pt", "Ir", "observed", "calculated", "background"} <= set(names) and "frame 50" in sv.view.lbl_title.text(),
          f"Fit view of frame 50: {names}")
    sv.slider.setValue(44)
    check(sv.slider.value() == 40 and wait(lambda: (sv.view.res or {}).get("frame") == 40, 30, app),
          "slider at 44 stops on fitted frame 40")
    sv.step(1)
    sv.step(1)
    sv.step(1)
    check(sv.slider.value() == 60 and wait(lambda: (sv.view.res or {}).get("frame") == 60, 30, app),
          "▶ steps over fitted frames, stops at the last")
    check("3 of 3 fitted" in sv.lbl_frame.text(), f"frame label: {sv.lbl_frame.text()!r}")
    sv.view.p_main.setXRange(4.0, 5.0, padding=0)
    sv.view._zoomed = True
    sv.step(-1)
    check(wait(lambda: (sv.view.res or {}).get("frame") == 50, 30, app)
          and abs(sv.view.p_main.vb.viewRange()[0][0] - 4.0) < 1e-6, "zoom kept from frame to frame")
    n_strip = sum(len(it.data) for it in sv.strip.getPlotItem().items if isinstance(it, __import__("pyqtgraph").ScatterPlotItem))
    check(n_strip == 3, f"Rwp strip: {n_strip} frames")
    if shot:
        sv.grab().save(os.path.splitext(shot)[0] + "_fits.png")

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
    # frame N, frame N ± averaged, most of the phase ± averaged
    tw.chk_all.setChecked(False)
    pa = {fr: r["phases"]["Pt"]["a"][0] for fr, r in recs.items()}
    tw.cmb_mode.setCurrentIndex(4)
    tw.spin_frame.setValue(50)
    pts = tw.points()
    check(tw.spin_frame.isEnabled() and not tw.spin_am.isEnabled() and len(pts) == 1 and pts[0][2] == 50
          and abs(pts[0][4]["Pt"]["a"][0] - pa[50]) < 1e-12, "frame N = 50")
    tw.spin_frame.setValue(45)
    check(tw.points() == [], "frame N not fitted: no point")
    tw.cmb_mode.setCurrentIndex(5)
    tw.spin_frame.setValue(50)
    tw.spin_am.setValue(10)
    tw.spin_ap.setValue(10)
    pts = tw.points()
    check(len(pts) == 1 and abs(pts[0][4]["Pt"]["a"][0] - np.mean([pa[40], pa[50], pa[60]])) < 1e-12
          and np.isfinite(pts[0][4]["Pt"]["a"][1]), "frame 50 averaged −10/+10 = mean of 40, 50, 60 (± s.e.)")
    tw.cmb_mode.setCurrentIndex(6)
    pts = tw.points()
    check(len(pts) == 1 and pts[0][2] == best and abs(pts[0][4]["Pt"]["a"][0] - np.mean(
        [pa[f] for f in pa if best - 10 <= f <= best + 10])) < 1e-12, f"most Pt (frame {best}) averaged −10/+10")
    tw.cmb_mode.setCurrentIndex(0)
    # refit every scan of the series with changed settings → a second series
    rp.phase_combos["Pt"]["size"].setCurrentText("fix")
    tw.btn_refit.click()
    check(rp.fitter.busy() or rp.fitter.queue, "refit queued")
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 600, app), "refit finished")
    sids = [s_ for s_ in rp.fitter.store if rp.fitter.store[s_]]
    other = [s_ for s_ in sids if s_ != sid]
    check(len(sids) == 2 and other and sorted(rp.fitter.store[other[0]].get(key, {})) == [40, 50, 60]
          and all(r["phases"]["Pt"].get("size_nm") is None for r in rp.fitter.store[other[0]][key].values()),
          "refit made a second series with Pt size fixed")
    tw.refresh()
    check(tw.cmb_setup.count() == 2 and tw.sid() == other[0], "the new series is shown first")
    # heatmap: frame (y) × scan number (x) per ticked parameter
    tw.chk_par["a"].setChecked(True)
    tw.chk_heat.setChecked(True)
    app.processEvents()
    shown = [k for k, c in tw.chk_par.items() if c.isChecked()]
    # (no size map: Pt size is fixed in this series, so there are no values)
    check(tw.plot_stack.currentIndex() == 1 and set(tw.heat_imgs) == set(shown) - {"size_nm"},
          f"heatmaps drawn: {sorted(tw.heat_imgs)}")
    img, arr, x0, srcf = tw.heat_imgs["a"]
    no = int(scan_no(key))
    rec2 = rp.fitter.store[other[0]][key]
    check(arr.shape[0] >= 61 and np.isnan(arr[30, no - x0]) and srcf[44, no - x0] == 40 and srcf[46, no - x0] == 50 and abs(arr[50, no - x0] - rec2[50]["phases"]["Pt"]["a"][0]) < 1e-12,
          f"matrix {arr.shape}: frame 50 = Pt a, rows to halfway between fitted frames (45 → 40, 46 → 50), frame 30 empty")
    for _ in range(5):
        app.processEvents()
    pos = tw.heat_plots["a"].vb.mapViewToScene(QtCore.QPointF(no, 52))
    hit = tw._heat_at(pos)
    check(hit is not None and hit[1] == no and hit[2] == 50, f"cell under the mouse (row 52 → fitted frame 50): {hit}")
    if shot:
        tw.grab().save(os.path.splitext(shot)[0] + "_heat.png")
    tw.chk_heat.setChecked(False)
    check(tw.plot_stack.currentIndex() == 0, "back to the trend plots")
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
    frozen = rp.auto_job(w.sources[key])
    check("Automatic fits frozen" in rp.lbl_scan.text() and frozen is not None, f"settings frozen: {rp.lbl_scan.text()[:90]!r}")
    # change the tab meanwhile (another phase set, another range): automatic jobs keep the frozen setup
    q1 = rp.spin_q1.value()
    rp.spin_q1.setValue(7.0)
    rp.fit_checks["Ir"].setChecked(False)
    later = rp.auto_job(w.sources[key])
    now = rp.scan_job(w.sources[key])
    check(later["setup_id"] == frozen["setup_id"] and later["phases"] == ["Pt", "Ir"] and later["q_range"][1] == q1
          and now["setup_id"] != frozen["setup_id"], "auto jobs use the frozen settings, manual jobs the current ones")
    rp.fit_checks["Ir"].setChecked(True)
    rp.spin_q1.setValue(q1)
    rp.sources_changed(w.sources, {key})
    check(rp.fitter.busy() or rp.fitter.queue, "new scan queued automatically")
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 120, app), "automatic fit finished")
    rp.chk_sauto.setChecked(False)
    # weak phases held at the scan's strongest frame (second pass): a new series
    rp.chk_hold.setChecked(True)
    rp.spin_hold.setValue(50)
    before = set(rp.fitter.store)
    rp.fit_this_scan()
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 600, app), "fit with weak phases held finished")
    print("     ", rp.lbl_scan.text())
    sid_h = next(iter(set(rp.fitter.store) - before), None)
    rh = rp.fitter.store.get(sid_h, {}).get(key, {})
    held = {fr: r.get("held") for fr, r in rh.items() if r.get("held")}
    check(bool(held) and "refitted with weak phases held" in rp.lbl_scan.text()
          and "held below 50 %" in rp.fitter.setups.get(sid_h, {}).get("label", ""), f"frames refitted with held phases: {held}")
    ok_h = True
    for fr, hd in held.items():
        for n, ref in hd.items():
            ref_rec = rh.get(ref, {})
            ok_h &= ref not in held or n not in (held.get(ref) or {})
            ok_h &= abs(rh[fr]["phases"][n]["a"][0] - ref_rec["phases"][n]["a"][0]) < 1e-9
            ok_h &= (rh[fr]["phases"][n]["a"][1] in (None, 0))
    check(ok_h, "held phase's cell = its strongest frame's, not refined")
    fr0, hd0 = next(iter(held.items())) if held else (None, {})
    tw.refresh()
    tw.cmb_setup.setCurrentIndex(max(0, tw.cmb_setup.findData(sid_h)))
    n0 = next(iter(hd0), None)
    check(n0 is not None and np.isnan(tw.value(rh[fr0], n0, "a")[0]) and np.isfinite(tw.value(rh[fr0], n0, "amount")[0]),
          "trends: no cell for a held phase in that frame, amount kept")
    rp.chk_hold.setChecked(False)
    rp.save_settings()
    w.close()
    app.processEvents()

    # a new window reads the saved results back
    w2 = MainWindow(src_zip, 1.0, 0, None, settings=settings)
    w2.show()
    rp2 = w2.refine_panel
    check(wait(lambda: rp2.fitter.store and not rp2.fitter.busy(), 120, app), "saved results read at start")
    n = sum(len(v) for d in rp2.fitter.store.values() for v in d.values())
    check(n == 9 and rp2.fitter.setups.get(sid, {}).get("label", "").startswith("Le Bail"),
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
