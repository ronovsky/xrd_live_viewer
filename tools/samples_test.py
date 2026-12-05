"""GUI test of samples and sample positions (R19): samples list, positions from the Bliss master in
RAW_DATA, Pos. / Command columns, hiding samples, 'Fit these scans' and new-scan hooks per sample.

    python tools/samples_test.py PROCESSED_SAMPLE_FOLDER OTHER_SCAN.zip [screenshot.png]

PROCESSED_SAMPLE_FOLDER: e.g. ../06_electrolyzer_Pt_and_Ir_120kV_PROCESSED_DATA (its RAW_DATA next to it).
"""
import dataclasses
import os
import sys
import tempfile
import time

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
    folder, other = sys.argv[1], sys.argv[2]
    shot = sys.argv[3] if len(sys.argv) > 3 else None
    QtCore.qInstallMessageHandler(handler)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_samples_")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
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
    check(wait(lambda: (w.structure.get(big) or {}).get("positions"), 60, app), "positions read from the master file")
    d = w.structure.get(big) or {}
    pos = d.get("positions") or []
    print("     ", d.get("datasets"), d.get("source"))
    for p in pos:
        print(f"      {p['id']} {p['n']:3d} {'rare' if p['rare'] else '    '} {p['label']}")
    check(d.get("source") == "motors", f"positions from motors ({d.get('source')})")
    check([p["n"] for p in pos] == [26, 24, 1, 1, 1] and [p["rare"] for p in pos] == [False, False, True, True, True],
          f"P1 26, P2 24 scans, three single scans: {[p['n'] for p in pos]}")
    no = {smp.parse_key(k)[2]: k for k in w.sources if w.sample_of(k) == big}
    p1 = [smp.parse_key(k)[2] for k in pos[0]["keys"]] if pos else []
    check(p1[:9] == [1, 3, 6, 8, 10, 12, 14, 16, 17], f"P1 starts 1, 3, 6, 8, … 16, 17: {p1[:9]}")
    # scan list: Pos. and Command columns
    items = {w.tree.topLevelItem(i).data(0, Qt.UserRole): w.tree.topLevelItem(i) for i in range(w.tree.topLevelItemCount())}
    it3, it2, it4, it5 = (items.get(no.get(n)) for n in (3, 2, 4, 5))
    check(it3 is not None and it3.text(7) == "P1" and it5.text(7) == "P2" and it2.text(7) == "P3",
          f"Pos. column: scan 3 {it3.text(7) if it3 else ''}, scan 5 {it5.text(7) if it5 else ''}, scan 2 {it2.text(7) if it2 else ''}")
    check(it4 is not None and "ascan h1tz" in it4.text(8) and "user_abort" in it4.text(8), f"Command column: {it4.text(8) if it4 else ''}")
    # second axis of the heatmap: the scanned motor (h1tz) at each frame
    w.open_scan(no[3])
    check(wait(lambda: w.scan is not None and w.scan.key == no[3], 60, app), "scan 3 opened")
    app.processEvents()
    ax = w.p3.getAxis("right")
    lab = ax.labelText
    check(ax.isVisible() and "h1tz" in lab and "mm" in (lab + ax.labelUnits), f"motor axis shown: {lab!r}")
    v0, v60 = w.motor_axis.value_at(0), w.motor_axis.value_at(60)
    check(abs(v0 + 3.578) < 2e-3 and abs(v60 + 3.278) < 2e-3, f"h1tz at frame 0 / 60: {v0:.4f} / {v60:.4f}")
    lv = w.motor_axis.tickValues(-0.5, 60.5, 500)
    rows = lv[0][1] if lv else []
    labs = w.motor_axis.tickStrings(rows, 1, lv[0][0]) if lv else []
    vals = [float(t) for t in labs]
    check(len(rows) >= 3 and all(abs(w.motor_axis.value_at(r) - v) < 1e-6 for r, v in zip(rows, vals))
          and all(abs(v / lv[0][0] - round(v / lv[0][0])) < 1e-6 for v in vals), f"ticks at round h1tz values: {labs}")
    check("h1tz -3.5" in w.lbl_frame.text(), f"frame label: {w.lbl_frame.text()!r}")
    if shot:
        w.grab().save(os.path.splitext(shot)[0] + "_motor.png")
    other_key = next(k for k in w.sources if not k.startswith(big))
    w.open_scan(other_key)
    check(wait(lambda: w.scan is not None and w.scan.key == other_key, 60, app), "scan without master opened")
    app.processEvents()
    check(not w.p3.getAxis("right").isVisible(), "no motor axis without motor values")
    # samples list
    names = {w.lst_samples.item(i).data(Qt.UserRole): w.lst_samples.item(i) for i in range(w.lst_samples.count())}
    check(len(names) == 2 and big in names and "2 positions" in names[big].text(), f"samples list: {[i.text() for i in names.values()]}")
    small = next(n for n in names if n != big)
    # only one sample shown
    w.set_samples_shown([big])
    hidden = [k for k, it in items.items() if it.isHidden()]
    check(all(w.sample_of(k) == small for k in hidden) and hidden, f"other sample hidden in the scan list ({len(hidden)} rows)")
    # 'Fit these scans' only in the ticked sample (jobs captured, not run)
    rp = w.refine_panel
    queued = []
    rp.scan_job = lambda src, quiet=False: {"source": {"key": src.key}, "setup_id": "x"}
    rp.fitter.enqueue = lambda job, front=False: queued.append(job["source"]["key"]) or True
    small_no = smp.parse_key(next(k for k in w.sources if w.sample_of(k) == small))[2]
    rp.ed_sscans.setText(str(small_no))
    rp.fit_these_scans()
    check(not queued and "No scan matches" in rp.lbl_scan.text(), f"scan {small_no} of the hidden sample not fitted: {rp.lbl_scan.text()!r}")
    rp.ed_sscans.setText("1-3")
    rp.fit_these_scans()
    check(sorted(smp.parse_key(k)[2] for k in queued) == [1, 2, 3] and all(w.sample_of(k) == big for k in queued),
          f"'1-3' fits scans 1, 2, 3 of {big} only: {queued}")
    fits = []
    w.fitwin.fit_scans = lambda frames, m, p, keys: fits.append(sorted(keys)) or len(keys)
    w.fitwin.ed_frames.setText("5")
    w.fitwin.ed_scans.setText("")
    w.fitwin.fit_scans_clicked()
    check(fits and all(w.sample_of(k) == big for k in fits[0]) and len(fits[0]) == 53, "peak fit: all scans of the ticked sample only")
    # new scans: only those of ticked samples reach the automatic fits
    got = []
    rp.sources_changed = lambda srcs, new: got.append(set(new))
    base = next(iter(w.sources.values()))
    fake = dict(w.sources)
    for k in (f"{big}_0001_0999_p4_lima1", f"{small}_0001_0999_p4_lima1"):
        fake[k] = dataclasses.replace(base, key=k, mtime=1.0)
    w._sources_updated(fake)
    check(got and got[-1] == {f"{big}_0001_0999_p4_lima1"}, f"new scans passed on: {got[-1] if got else None}")
    # all samples again
    w.set_samples_shown([big, small])
    check(not any(w.tree.topLevelItem(i).isHidden() for i in range(w.tree.topLevelItemCount())), "all samples shown")
    if shot:
        w.grab().save(shot)
    w._save_settings()
    w.set_samples_shown([big])
    w._save_settings()
    check(settings.value("samples_off", "", str) == f'["{small}"]', "hidden samples remembered")
    check(not warnings, f"Qt threading warnings: {len(warnings)} {warnings[:2]}")
    w.close()
    print("SAMPLES TEST", "FAILED: " + "; ".join(fails) if fails else "OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
