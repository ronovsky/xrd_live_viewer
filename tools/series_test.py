"""GUI test of trend series per sample position and left-out scans (R20), in the peak fit window and the
Refinement trends (plots and heatmaps), on a sample with positions.

    python tools/series_test.py PROCESSED_SAMPLE_FOLDER OTHER_SCAN.zip PROFILE_DIR [screenshot.png]

PROCESSED_SAMPLE_FOLDER: e.g. ../06_electrolyzer_Pt_and_Ir_120kV_PROCESSED_DATA (RAW_DATA next to it).
PROFILE_DIR: folder with a calibration matching the sample (e.g. ../calibration).
"""
import os
import shutil
import sys
import tempfile
import time

import numpy as np

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from PySide6 import QtCore, QtWidgets  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402

from xrdlive import samples as smp  # noqa: E402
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
    folder, other, prof = sys.argv[1], sys.argv[2], sys.argv[3]
    shot = sys.argv[4] if len(sys.argv) > 4 else None
    QtCore.qInstallMessageHandler(handler)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_series_")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    settings.setValue("ref_results_dir", os.path.join(tmp, "results"))
    settings.setValue("ref_profile_dir", os.path.abspath(prof))
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    w = MainWindow(f"{folder};{other}", 1.0, 4, None, settings=settings)
    w.resize(1500, 1000)
    w.show()
    check(wait(lambda: len(w.sources) > 50, 60, app), f"scans found: {len(w.sources)}")
    big = next((s for s in {w.sample_of(k) for k in w.sources} if s.startswith("06_")), None)
    small = next(s for s in {w.sample_of(k) for k in w.sources} if s != big)
    check(wait(lambda: (w.structure.get(big) or {}).get("positions"), 60, app), "positions read")
    w.set_samples_shown([big])
    no = {smp.parse_key(k)[2]: k for k in w.sources if w.sample_of(k) == big}

    # ---------------------------------------------------------------- peak fit window
    fw = w.fitwin
    fw.open()
    fw.set_range(2.74, 2.87)
    fw.ed_frames.setText("30")
    fw.ed_scans.setText("")
    fw.cmb_sample.setCurrentIndex(fw.cmb_sample.findData(big))
    fw.fit_scans_clicked()
    check(wait(lambda: sum(1 for p, s, r in fw._rows if p.q is not None) >= 53, 240, app),
          f"peak fits of the 53 scans: {sum(1 for p, s, r in fw._rows if p.q is not None)}")
    fw.chk_bad.setChecked(True)          # every fit with a finite amplitude, whatever its status
    valid = {smp.parse_key(p.key)[2] for p, s_, r in fw._rows if p.q is not None and np.isfinite(r.amp)}
    pos = {p["id"]: {smp.parse_key(k)[2] for k in p["keys"]} for p in w.structure[big]["positions"]}
    print(f"      {len(valid)} fits with an amplitude; positions {[(k, len(v)) for k, v in pos.items()]}")

    def nos(lab):
        return sorted(t[0] for t in ser.get(lab, []))
    ser = fw._series()
    check(list(ser) == ["frame 30"] and nos("frame 30") == sorted(valid - {4}),
          f"one series, aborted scan 4 left out ({len(nos('frame 30'))} scans)")
    fw.series_box.chk_split.setChecked(True)
    ser = fw._series()
    check(sorted(ser) == ["frame 30 · P1", "frame 30 · P2"] and nos("frame 30 · P1") == sorted(valid & pos["P1"])
          and nos("frame 30 · P2") == sorted(valid & pos["P2"]), "one series per position, rare positions unticked")
    tb = w.refine_panel.trends.series_box
    check(tb.chk_split.isChecked() and tb.lst_pos.count() == 4, "Refinement trends show the same setting (4 positions)")
    lw = fw.series_box.lst_pos
    for i in range(lw.count()):
        if lw.item(i).text().startswith("P3"):
            lw.item(i).setCheckState(Qt.Checked)
    ser = fw._series()
    check(nos("frame 30 · P3") == sorted(valid & {2}), "P3 ticked: its single scan appears (if fitted)")
    fw.series_box.ed_skip.setText("5, 7")
    fw.series_box.ed_skip.editingFinished.emit()
    ser = fw._series()
    check(nos("frame 30 · P2") == sorted((valid & pos["P2"]) - {5, 7}) and tb.ed_skip.text() == "5, 7",
          "scans 5, 7 left out (both windows)")
    check(len(fw.legend.items) == len(ser), f"legend: {len(fw.legend.items)} series")
    w.series["skip_aborted"] = False
    w.series_changed()
    ser = fw._series()
    check(len(ser.get("frame 30 · P4", [])) == 0, "aborted scan 4 back, but its position P4 is unticked")
    w.series["skip_aborted"] = True
    w.set_skip_text(big, "")
    w.series_changed()
    if shot:
        fw.grab().save(os.path.splitext(shot)[0] + "_peakfit.png")
    fw.close()

    # ---------------------------------------------------------------- Le Bail scan fits, trends
    rp = w.refine_panel
    for n, c in rp.fit_checks.items():
        c.setChecked(n in ("Pt", "Ir"))
    rp.spin_q0.setValue(2.5)
    rp.spin_q1.setValue(6.0)
    rp.set_options(dict(method="lebail", size="fit", strain="fix"))
    rp.ed_sframes.setText("20-40:10")
    rp.spin_workers.setValue(4)
    rp.ed_sscans.setText("1-3, 5-7")
    rp.cmb_ssample.setCurrentIndex(rp.cmb_ssample.findData(big))
    t0 = time.time()
    rp.fit_these_scans()
    check(wait(lambda: not rp.fitter.busy() and not rp.fitter.queue, 900, app), f"6 scans fitted ({time.time() - t0:.0f} s)")
    print("     ", rp.lbl_scan.text())
    sid = next(iter(rp.fitter.store), None)
    data = rp.fitter.store.get(sid, {})
    check(sorted(smp.parse_key(k)[2] for k in data) == [1, 2, 3, 5, 6, 7], f"scans in the series: {sorted(smp.parse_key(k)[2] for k in data)}")
    tw = rp.trends
    tw.open()
    tw.refresh()
    tw.cmb_phase.setCurrentText("Pt")
    tw.cmb_mode.setCurrentIndex(0)
    w.series["pos_on"] = {}
    w.series_changed()
    pts = tw.points()
    groups = {}
    for t in pts:
        groups.setdefault(t[6], []).append(smp.parse_key(t[1])[2])
    check(groups == {"P1": [1, 3, 6], "P2": [5, 7]}, f"trend series: {groups}")
    leg = [it[1].text for it in tw.legend.items]
    check(sorted(leg) == ["P1", "P2"], f"legend {leg}")
    # heatmaps: one per parameter and position, columns filled to halfway between a position's scans
    for k, c in tw.chk_par.items():
        c.setChecked(k in ("a", "amount"))
    tw.chk_heat.setChecked(True)
    app.processEvents()
    check(set(tw.heat_imgs) == {"a|P1", "a|P2", "amount|P1", "amount|P2"}, f"heatmaps: {sorted(tw.heat_imgs)}")
    cols = list(tw.heat_cols.get("a|P1"))
    check(cols == [1, 1, 3, 3, 6, 6], f"P1 columns from scans {cols}")
    img, arr, x0, src = tw.heat_imgs["a|P1"]
    rec3 = data[no[3]][30]
    check(abs(arr[30, 3 - x0] - rec3["phases"]["Pt"]["a"][0]) < 1e-12 and abs(arr[30, 4 - x0] - rec3["phases"]["Pt"]["a"][0]) < 1e-12,
          "column of scan 4 shows scan 3 (P1's neighbour)")
    for _ in range(5):
        app.processEvents()
    pos = tw.heat_plots["a|P1"].vb.mapViewToScene(QtCore.QPointF(4, 30))
    hit = tw._heat_at(pos)
    check(hit is not None and hit[0] == "a|P1" and hit[1] == 3 and hit[2] == 30, f"cell under the mouse → scan 3, frame 30: {hit}")
    if shot:
        tw.grab().save(os.path.splitext(shot)[0] + "_heat.png")
    tw.chk_heat.setChecked(False)
    # leave out a scan from a point's menu (same as right-click → Leave out)
    w.add_skip(no[3])
    pts = tw.points()
    check(sorted(smp.parse_key(t[1])[2] for t in pts if t[6] == "P1") == [1, 6] and w.fitwin.series_box.ed_skip.text() == "3",
          "scan 3 left out: P1 = 1, 6; shown in the peak fit window too")
    # another sample ticked only: nothing of this series
    w.set_samples_shown([small])
    check(tw.points() == [] and tw.cmb_scan.count() == 0, "other sample only: no points")
    w.set_samples_shown([big, small])
    pts = tw.points()
    check(pts and all(t[6].startswith(big) for t in pts), f"two samples: series named with the sample ({pts[0][6] if pts else ''})")
    if shot:
        tw.grab().save(shot)
    w._save_settings()
    check('"split": true' in settings.value("series", "", str), "series settings remembered")
    check(not warnings, f"Qt threading warnings: {len(warnings)} {warnings[:2]}")
    w.close()
    shutil.rmtree(tmp, ignore_errors=True)
    print("SERIES TEST", "FAILED: " + "; ".join(fails) if fails else "OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
