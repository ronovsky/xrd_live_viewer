"""GUI test of samples and sample positions (R19): samples list, positions from the Bliss master in
RAW_DATA, Pos. / Command columns, hiding samples, 'Fit these scans' and new-scan hooks per sample.

    python tools/samples_test.py PROCESSED_SAMPLE_FOLDER OTHER_SCAN.zip [screenshot.png]

PROCESSED_SAMPLE_FOLDER: e.g. ../06_electrolyzer_Pt_and_Ir_120kV_PROCESSED_DATA (its RAW_DATA next to it).
"""
import dataclasses
import os
import shutil
import sys
import tempfile
import time
import types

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


def server_layout(w, big, tmp, check):
    """The beamline layout …/RAW_DATA/<sample>/<dataset>/<dataset>.h5 next to …/PROCESSED_DATA/<sample>/…:
    the master is found by replacing PROCESSED_DATA with RAW_DATA, and the PROCESSED copy's links resolve."""
    d0 = (w.structure.get(big) or {}).get("datasets") or {}
    raw = next(iter(d0.values()), "")
    keys = [k for k in w.sources if w.sample_of(k) == big]
    if not raw or not keys:
        check(False, "server layout: no RAW master to test with")
        return
    ds = os.path.basename(os.path.dirname(raw))
    root = os.path.join(tmp, "visitor", "ma7305", "id31", "20261201")
    rdir = os.path.join(root, "RAW_DATA", big, ds)
    pdir = os.path.join(root, "PROCESSED_DATA", big, ds)
    os.makedirs(rdir)
    os.makedirs(os.path.join(pdir, "export"))
    try:
        os.link(raw, os.path.join(rdir, ds + ".h5"))       # same volume: no 100 MB copy
    except OSError:
        shutil.copy(raw, os.path.join(rdir, ds + ".h5"))
    proc_master = os.path.join(os.path.dirname(w.sources[keys[0]].path), "..", ds + ".h5")
    if os.path.isfile(proc_master):
        shutil.copy(proc_master, os.path.join(pdir, ds + ".h5"))
    fake = {k: types.SimpleNamespace(path=os.path.join(pdir, "export", k + ".zip")) for k in keys}
    st = smp.build_structure(fake)
    d = st.get(big) or {}
    found = next(iter((d.get("datasets") or {}).values()), "")
    check(os.path.normcase(found) == os.path.normcase(os.path.join(rdir, ds + ".h5")),
          f"server layout: master found in RAW_DATA ({os.path.relpath(found, root) if found else None})")
    check([p["n"] for p in d.get("positions") or []] == [26, 24, 2, 1], "server layout: same positions")
    if os.path.isfile(os.path.join(pdir, ds + ".h5")):
        info = smp.read_master(os.path.join(pdir, ds + ".h5"))
        check(info and all(i["source"] == "motors" for i in info.values()),
              "server layout: the PROCESSED copy's links to RAW_DATA resolve (motors read through it)")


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
    check([p["n"] for p in pos] == [26, 24, 2, 1] and [p["rare"] for p in pos] == [False, False, True, True],
          f"P1 26, P2 24 scans, P3 scans 2 + 4 (h1tz range shifted 0.2), P4 scan 54: {[p['n'] for p in pos]}")
    p3 = pos[2] if len(pos) > 2 else {}
    check(p3.get("shifted") == ["h1tz"] and "h1tz -3.64→-3.14 (shifted)" in p3.get("label", ""),
          f"P3: shifted range in the label: {p3.get('label')!r}")
    check(pos and set(pos[0]["differ"]) == {"h1tz", "h1tx", "h1ty", "nai", "sampx", "sampy"},
          f"motors that differ between positions: {pos[0]['differ'] if pos else None}")
    server_layout(w, big, tmp, check)
    # viewer Python without h5py (Python 3.15): the master is read by .venv-refine's Python
    raw = next(iter((w.structure.get(big) or {}).get("datasets", {}).values()), "")
    if raw and smp.helper_python():
        saved = sys.modules.get("h5py")
        sys.modules["h5py"] = None
        try:
            t0 = time.time()
            via = smp.read_master_any(raw)
        finally:
            if saved is None:
                sys.modules.pop("h5py", None)
            else:
                sys.modules["h5py"] = saved
        direct = smp.read_master(raw)
        same = sorted(via) == sorted(direct) and all(
            via[n]["fixed"] == direct[n]["fixed"] and list(via[n]["scanned"]["h1tz"]) == list(direct[n]["scanned"]["h1tz"])
            and via[n]["axis"] == direct[n]["axis"] for n in direct)
        check(same, f"without h5py: master read through .venv-refine, same result ({time.time() - t0:.1f} s)")
    else:
        print("      (no .venv-refine: the no-h5py path is not tested)")
    no = {smp.parse_key(k)[2]: k for k in w.sources if w.sample_of(k) == big}
    p1 = [smp.parse_key(k)[2] for k in pos[0]["keys"]] if pos else []
    check(p1[:9] == [1, 3, 6, 8, 10, 12, 14, 16, 17], f"P1 starts 1, 3, 6, 8, … 16, 17: {p1[:9]}")
    # scan list: Pos. and Command columns
    items = {w.tree.topLevelItem(i).data(0, Qt.UserRole): w.tree.topLevelItem(i) for i in range(w.tree.topLevelItemCount())}
    it3, it2, it4, it5 = (items.get(no.get(n)) for n in (3, 2, 4, 5))
    check(it3 is not None and it3.text(7) == "P1" and it5.text(7) == "P2" and it2.text(7) == "P3"
          and it4.text(7) == "P3",
          f"Pos. column: scan 3 {it3.text(7) if it3 else ''}, scan 5 {it5.text(7) if it5 else ''}, "
          f"scan 2 {it2.text(7) if it2 else ''}, scan 4 {it4.text(7) if it4 else ''}")
    tt = it3.toolTip(7) if it3 else ""
    check("<b>h1tx 6.6818</b>" in tt and "<b>h1tz -3.578→-3.278</b>" in tt and "saz2 85" in tt
          and "<b>saz2" not in tt and tt.count("<br>") >= 20,
          f"Pos. tooltip: all motors, the changing ones bold ({tt.count('<br>')} lines)")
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
    ml = w.lbl_motors.text()
    check(w.lbl_motors.isVisible() and "<b>P1</b> (26 scans)" in ml and "<b>nai -0.293</b>" in ml
          and "fty -500.053" in ml and "<b>fty" not in ml,
          f"motor line under the slider: {ml[:120]!r}…")
    if shot:
        w.grab().save(os.path.splitext(shot)[0] + "_motor.png")
    other_key = next(k for k in w.sources if not k.startswith(big))
    w.open_scan(other_key)
    check(wait(lambda: w.scan is not None and w.scan.key == other_key, 60, app), "scan without master opened")
    app.processEvents()
    check(not w.p3.getAxis("right").isVisible(), "no motor axis without motor values")
    check(not w.lbl_motors.isVisible(), "no motor line without motor values")
    # samples list
    names = {w.lst_samples.item(i).data(Qt.UserRole): w.lst_samples.item(i) for i in range(w.lst_samples.count())}
    check(len(names) == 2 and big in names and "2 positions" in names[big].text(), f"samples list: {[i.text() for i in names.values()]}")
    small = next(n for n in names if n != big)
    # only one sample shown
    w.set_samples_shown([big])
    hidden = [k for k, it in items.items() if it.isHidden()]
    check(all(w.sample_of(k) == small for k in hidden) and hidden, f"other sample hidden in the scan list ({len(hidden)} rows)")
    # 'Fit these scans' in the chosen sample (jobs captured, not run): scan numbers restart per sample
    from xrdlive.seriesfilter import OPEN_SAMPLE, TICKED_SAMPLES
    rp = w.refine_panel
    queued = []
    rp.scan_job = lambda src, quiet=False: {"source": {"key": src.key}, "setup_id": "x"}
    rp.fitter.enqueue = lambda job, front=False: queued.append(job["source"]["key"]) or True
    cs = rp.cmb_ssample
    names = [cs.itemData(i) for i in range(cs.count())]
    check(names[0] == OPEN_SAMPLE and names[-1] == TICKED_SAMPLES and {big, small} <= set(names),
          f"sample choice: {[cs.itemText(i) for i in range(cs.count())]}")
    small_no = smp.parse_key(next(k for k in w.sources if w.sample_of(k) == small))[2]
    cs.setCurrentIndex(cs.findData(big))
    rp.ed_sscans.setText(str(small_no))
    rp.fit_these_scans()
    check(not queued and "No scan of" in rp.lbl_scan.text() and big in rp.lbl_scan.text(),
          f"scan {small_no} of the other sample not fitted: {rp.lbl_scan.text()!r}")
    rp.ed_sscans.setText("1-3")
    rp.fit_these_scans()
    check(sorted(smp.parse_key(k)[2] for k in queued) == [1, 2, 3] and all(w.sample_of(k) == big for k in queued)
          and big in rp.lbl_scan.text(), f"'1-3' of {big}: {len(queued)} queued ({rp.lbl_scan.text()!r})")
    # open scan's sample (default): follows the scan open in the main window
    cs.setCurrentIndex(cs.findData(OPEN_SAMPLE))
    w.open_scan(no[5])
    check(wait(lambda: w.scan is not None and w.scan.key == no[5], 60, app), "scan 5 opened")
    check(big in cs.itemText(0) and cs.accepts(no[1]) and not cs.accepts(other_key),
          f"open scan's sample = {big}: {cs.itemText(0)!r}")
    queued.clear()
    rp.ed_sscans.setText("")
    rp.fit_these_scans()
    check(len(queued) == 53 and all(w.sample_of(k) == big for k in queued), f"empty filter: all {len(queued)} scans of {big}")
    # peak fit window: its own sample choice
    fits = []
    w.fitwin.fit_scans = lambda frames, m, p, keys: fits.append(sorted(keys)) or len(keys)
    w.fitwin.ed_frames.setText("5")
    w.fitwin.ed_scans.setText("")
    cf = w.fitwin.cmb_sample
    cf.setCurrentIndex(cf.findData(small))
    w.fitwin.fit_scans_clicked()
    check(fits and [w.sample_of(k) for k in fits[-1]] == [small], f"peak fit, sample {small}: {len(fits[-1]) if fits else 0} scan")
    cf.setCurrentIndex(cf.findData(TICKED_SAMPLES))
    w.fitwin.fit_scans_clicked()
    check(len(fits[-1]) == 53 and all(w.sample_of(k) == big for k in fits[-1]), "peak fit, ticked samples: the 53 scans of the ticked one")
    # new scans: only those of the chosen sample reach the automatic fits
    got = []
    rp.fitter.sources_changed = lambda srcs, new, on, mk: got.append(set(new))
    base = next(iter(w.sources.values()))
    fake = dict(w.sources)
    for k in (f"{big}_0001_0999_p4_lima1", f"{small}_0001_0999_p4_lima1"):
        fake[k] = dataclasses.replace(base, key=k, mtime=1.0)
    w._sources_updated(fake)
    check(got and got[-1] == {f"{big}_0001_0999_p4_lima1"}, f"new scans passed on (open scan's sample): {got[-1] if got else None}")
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
    shutil.rmtree(tmp, ignore_errors=True)
    print("SAMPLES TEST", "FAILED: " + "; ".join(fails) if fails else "OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
