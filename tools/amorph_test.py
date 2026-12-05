"""GUI test of the phase-character window (1D classes and components, 2D detector check) on sample 06.

    python tools/amorph_test.py "C:\\path\\to\\PROCESSED_DATA\\06_electrolyzer_Pt_and_Ir_120kV" [scan number] [screenshot dir]

Needs the RAW_DATA master next to PROCESSED_DATA (laptop copy or beamline layout) and hdf5plugin.
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive import amorph  # noqa: E402
from xrdlive import samples as smp  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402

warnings = []


def handler(mode, ctx, msg):
    if ("thread" in msg.lower() or "timer" in msg.lower()) and "precise timer" not in msg:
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
    want = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    shots = sys.argv[3] if len(sys.argv) > 3 else None
    QtCore.qInstallMessageHandler(handler)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_amorph_")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    w = MainWindow(folder, 1.0, 4, None, settings=settings)
    w.resize(1500, 950)
    w.show()
    w.chk_newest.setChecked(False)
    check(wait(lambda: len(w.sources) > 10, 60, app), f"scans found: {len(w.sources)}")
    key = next((k for k in w.sources if smp.parse_key(k)[2] == want), None)
    check(key is not None, f"scan {want} found")
    big = w.sample_of(key)
    check(wait(lambda: (w.structure.get(big) or {}).get("positions"), 60, app), "positions read from the master")
    w.open_scan(key)
    check(wait(lambda: w.scan is not None and w.scan.key == key, 60, app), "scan loaded")
    aw = w.amorphwin
    aw.resize(1400, 900)
    w.set_frame(2)
    aw.open()       # analyses at once
    check(wait(lambda: aw.res1 is not None, 120, app), f"1D analysis done: {aw.lbl_status.text()}")
    r = aw.res1
    if r is None:
        print("FAILED:", len(fails))
        sys.exit(1)
    sharp = [c for c in r.components if c.kind == "sharp"]
    broad = [c for c in r.components if c.kind == "broad"]
    ti = [c for c in sharp if c.best and c.best.name == "α-Ti" and c.best.score > 0.7]
    check(len(ti) >= 2, f"α-Ti found as ≥ 2 sharp components (textured layers): {len(ti)}")
    nano = [c for c in broad if c.role == "nanocrystalline"]
    check(any(c.crystal_match.name in ("Pt", "Ir") for c in nano),
          f"catalyst layer: a nanocrystalline broad component matching Pt/Ir: "
          f"{[(c.crystal_match.name, round(c.crystal_match.score, 2)) for c in nano]}")
    check(any(c.role == "crystalline (peak bases)" and c.crystal_match.name == "α-Ti" for c in broad),
          "broad bases of the Ti peaks counted as crystalline")
    am_ = [c for c in broad if c.role == "amorphous"]
    check(any(c.maxima and 0.95 < c.maxima[0][0] < 1.15 for c in am_),
          f"amorphous component with its halo at ≈ 1.05 Å⁻¹: {[round(c.maxima[0][0], 2) for c in am_ if c.maxima]}")
    check(r.labels[0] == "crystalline" and r.labels[-1] == "amorphous",
          f"depth profile: first frame crystalline ({r.labels[0]}), last amorphous ({r.labels[-1]})")
    check(aw._xlabel.startswith("h1tz") and abs(aw._xvals[0] - (-3.578)) < 1e-3,
          f"profile against the motor: {aw._xlabel}, {aw._xvals[0]:.4f}")
    tot = sum(r.fractions[k] for k in amorph.PARTS)
    check(np.allclose(tot, 1, atol=1e-6), "width parts add up to the pattern")
    check(len(aw.p_cls.listDataItems()) == 7 and len(aw.p_cmp.listDataItems()) == len(r.components),
          "profile plots drawn (3 classes, 3 width parts, suspected artefact)")
    check(any(a.kind == "masked gap" and a.used for a in r.artefacts) and aw.tbl_art.rowCount() > 0
          and "1D only" in aw.lbl_art.text(), f"1D artefacts before the detector check: {aw.tbl_art.rowCount()} rows")
    check(aw.tbl.rowCount() == len(r.components), "components table filled")
    check("crystalline" in aw.lbl_frame.text(), f"current frame label: {aw.lbl_frame.text()[:60]}")
    # frame follows the main slider
    w.set_frame(45)
    app.processEvents()
    check("Frame 45" in aw.lbl_frame.text() and "amorphous" in aw.lbl_frame.text(), "frame 45 shown as amorphous")
    check(abs(aw.vlines[0].value() - aw._xvals[45]) < 1e-9, "profile cursor at the current frame")

    # 2D detector check
    aw.spin_nfr.setValue(7)
    aw.run_2d()
    check(wait(lambda: aw.res2 is not None or "failed" in aw.lbl_status.text(), 300, app),
          f"detector check: {aw.lbl_status.text()}")
    d = aw.res2
    if d is not None:
        print("     ", aw.lbl_det.text().replace("<br>", "\n      ")[:900])
        check(d.mask_path.endswith("20261201_mask_no_Soller_MM.edf"), f"mask found locally: {d.mask_path}")
        check(d.honeycomb_rms > 0.15, f"Soller honeycomb detected (rms {d.honeycomb_rms:.3f})")
        check(len(d.bands) == 8 and d.ref_bands == [7], f"8 module rows, reference = bottom row: {d.ref_bands}")
        up = [t for t in d.band_T[:-1] if np.isfinite(t)]
        check(up and max(up) < 0.85 and up == sorted(up), f"upper rows attenuated, more towards the top: "
              f"{[round(t, 2) for t in d.band_T]}")
        check(0.02 < d.ripple_rms < 0.3, f"1D ripple reported: {d.ripple_rms:.3f}")
        pt45 = int(w.scan.frame_idx[45])
        check(pt45 in d.frame_stats, "ring statistics of the current frame (45) computed")
        w.set_frame(2)
        app.processEvents()
        aw.run_frame_stats()
        check(wait(lambda: int(w.scan.frame_idx[2]) in d.frame_stats, 120, app), "rings of frame 2 on demand")
        s2, s45 = d.frame_stats.get(int(w.scan.frame_idx[2])), d.frame_stats.get(pt45)
        if s2 and s45:
            check(s2.spot_index > 2 * s45.spot_index,
                  f"Ti frame spottier than the membrane frame: {s2.spot_index:.3f} vs {s45.spot_index:.3f}")
        check(len(aw.p_spot.listDataItems()) == 2, "2D ring indices on the profile")
        out = os.path.join(tmp, "m.edf")
        from xrdlive import amorph2d
        m = np.zeros(d.T.shape, np.uint8)
        m[::7, ::5] = 1
        amorph2d.write_edf(out, m)
        check(np.array_equal(amorph2d.read_edf(out), m), "EDF mask written and read back")
    csvp = os.path.join(tmp, "pc.csv")
    aw.write_csv(csvp)
    txt = open(csvp, encoding="utf-8").read()
    check("crystalline" in txt and "honeycomb_rms" in txt and txt.count("\n") > 70, "CSV export")
    if shots:
        os.makedirs(shots, exist_ok=True)
        for i, name in enumerate(("profile", "frame", "components", "detector")):
            aw.tabs.setCurrentIndex(i)
            app.processEvents()
            aw.grab().save(os.path.join(shots, f"amorph_{name}.png"))
    # another scan drops the results
    other = next((k for k in w.sources if smp.parse_key(k)[2] == 3), None)
    if other:
        aw.chk_auto.setChecked(False)
        w.open_scan(other)
        wait(lambda: w.scan is not None and w.scan.key == other, 60, app)
        check(wait(lambda: aw.res1 is not None and aw.sig1[0] == other, 120, app),
              "results of the old scan dropped, new scan analysed when the window is open")
        check(aw.res2 is None, "detector check cleared for the new scan")
    check(not warnings, f"no Qt thread warnings ({len(warnings)})")
    w.close()
    print("ALL OK" if not fails else f"FAILED: {len(fails)}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
