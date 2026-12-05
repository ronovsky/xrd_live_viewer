"""GUI test of the detector image window (B22) on sample 06 (RAW_DATA master next to PROCESSED_DATA).

    python tools/detview_test.py "C:\\path\\to\\PROCESSED_DATA\\06_electrolyzer_Pt_and_Ir_120kV" [scan] [screenshot dir]
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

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
    tmp = tempfile.mkdtemp(prefix="xrdlive_dv_")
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
    big = w.sample_of(key)
    check(wait(lambda: (w.structure.get(big) or {}).get("datasets"), 60, app), "master known")
    w.open_scan(key)
    check(wait(lambda: w.scan is not None and w.scan.key == key, 60, app), "scan loaded")
    for n, c in w.phase_checks.items():
        c.setChecked(n in ("Pt", "α-Ti"))
    w.set_frame(2)
    dv = w.detview
    dv.resize(1100, 900)
    t0 = time.time()
    dv.open()
    check(wait(lambda: dv.cur is not None, 120, app), f"RAW frame shown ({time.time() - t0:.1f} s, first one builds "
          "the geometry)")
    c = dv.cur
    if c is None:
        sys.exit(1)
    check(c["pos"] == 2 and c["pt"] == int(w.scan.frame_idx[2]) and c["img"].shape == (2180, 2073),
          f"frame 2 of {key}: point #{c['pt']}, {c['img'].shape}")
    check(c["mpath"].endswith("20261201_mask_no_Soller_MM.edf"), f"mask from the header found: {c['mpath']}")
    # the image is what the integration used: its ring mean follows the 1D pattern
    g = c["geo"]
    qi, I1 = w.scan.q, w.scan.I[2]
    for q0 in (2.82, 3.65):
        sel = (np.abs(g["q"] - q0) < 0.003) & ~c["mask"] & ~c["flag"]
        sel2 = (np.abs(g["q"] - (q0 + 0.15)) < 0.003) & ~c["mask"] & ~c["flag"]
        peak_img = np.mean(c["img"][sel] / g["corr"][sel]) / np.mean(c["img"][sel2] / g["corr"][sel2])
        peak_1d = np.interp(q0, qi, I1) / np.interp(q0 + 0.15, qi, I1)
        check(abs(np.log(peak_img / peak_1d)) < 0.35, f"ring {q0}: peak/background {peak_img:.2f} (image) vs "
              f"{peak_1d:.2f} (1D)")
    # mask modes
    dv.cmb_mask.setCurrentIndex(1)
    app.processEvents()
    check(dv.ov.isVisible(), "mask as red overlay")
    dv.cmb_mask.setCurrentIndex(2)
    app.processEvents()
    lo = dv._levels[0]
    m = c["mask"]
    check(not dv.ov.isVisible() and np.all(dv.img.image[m] < lo), "masked pixels hidden")
    dv.cmb_mask.setCurrentIndex(0)
    app.processEvents()
    mc = m & ~c["flag"] & (c["img"] > 0)          # masked pixels with counts (gap pixels carry flag values)
    check(not dv.ov.isVisible() and mc.sum() > 1000 and np.mean(dv.img.image[mc] >= lo) > 0.5,
          f"mask off: {int(mc.sum())} masked pixels with counts shown")
    # rings
    n_rings = sum(1 for p, it in dv.ring_items if p is dv.p_img)
    check(n_rings > 5, f"phase rings drawn: {n_rings}")
    x, y = g["tracer"].ring(2.82)
    ok = np.isfinite(x)
    qq = g["q"][np.clip(y[ok].astype(int), 0, 2179), np.clip(x[ok].astype(int), 0, 2072)]
    br, bc = g["tracer"].rr[0, 0], g["tracer"].cc[0, 0]
    px = 2.82 / np.median(np.hypot(y[ok] - br, x[ok] - bc))       # q per pixel at this radius
    check(ok.sum() > 100 and np.max(np.abs(qq - 2.82)) < 1.2 * px, f"ring at q 2.82 within a pixel of q 2.82 "
          f"(max {np.max(np.abs(qq - 2.82)) / px:.2f} px)")
    # cake linked to the pattern
    w.vb1.setXRange(2.4, 3.0, padding=0)
    app.processEvents()
    xr = dv.p_cake.vb.viewRange()[0]
    check(abs(xr[0] - 2.4) < 0.02 and abs(xr[1] - 3.0) < 0.02, f"cake q linked to the pattern: {xr}")
    check(dv.cake.image is not None and dv.cake.image.shape == (360, 1500), "cake 360 χ × 1500 q")
    dv.show_q(3.0)
    check(dv.cursor_ring.getData()[0] is not None and dv.cake_cursor.isVisible(), "cursor ring at the hovered q")
    # follows the slider; fast changes end on the last one
    for f in range(10, 25):
        w.set_frame(f)
        app.processEvents()
    check(wait(lambda: dv.cur is not None and dv.cur["pos"] == 24, 60, app), "slider dragged 10→24: shows frame 24")
    # own slider, linked: both sliders move together
    check(dv.slider.value() == 24 and dv.linked(), "linked: the window's slider shows the main frame")
    dv.slider.setValue(30)
    app.processEvents()
    check(w.frame == 30 and wait(lambda: dv.cur["pos"] == 30, 60, app), "linked: its slider moves the main frame")
    # averaging RAW frames (linked: the main window's −/+)
    w.spin_avg_m.setValue(2)
    w.spin_avg_p.setValue(2)
    app.processEvents()
    check(wait(lambda: dv.cur["lo"] == 28 and dv.cur["hi"] == 32, 120, app) and not dv.spin_m.isEnabled()
          and dv.spin_m.value() == 2, "linked: main averaging −2/+2 → RAW frames 28–32 averaged")
    from xrdlive import amorph2d
    from xrdlive.detview import raw_source
    master, n, det = raw_source(w, w.scan)
    pts = [int(w.scan.frame_idx[i]) for i in range(28, 33)]
    raw = amorph2d.load_frames(master, n, pts, det)
    ok_px = ~dv.cur["flag"]
    ref = np.mean([raw[p_].astype(np.float64) for p_ in pts], axis=0)
    check(np.allclose(dv.cur["img"][ok_px], ref[ok_px], rtol=1e-5), "averaged image = mean of the 5 RAW frames")
    check("mean of frames 28–32" in dv.lbl.text(), "label names the averaged frames")
    w.spin_avg_m.setValue(0)
    w.spin_avg_p.setValue(0)
    # unlinked: browse on its own
    dv.chk_linked.setChecked(False)
    w.set_frame(5)
    app.processEvents()
    check(dv.slider.value() == 30, "unlinked: the main slider does not move it")
    dv.slider.setValue(40)
    dv.spin_p.setValue(1)
    app.processEvents()
    check(w.frame == 5 and dv.spin_p.isEnabled() and wait(lambda: dv.cur["pos"] == 40 and dv.cur["hi"] == 41, 60, app),
          "unlinked: own slider (40) and own averaging (+1), main stays at 5")
    dv.spin_p.setValue(0)
    dv.chk_linked.setChecked(True)
    app.processEvents()
    check(wait(lambda: dv.cur["pos"] == 5 and dv.slider.value() == 5, 60, app), "linked again: follows the main frame")
    w.set_frame(24)
    wait(lambda: dv.cur["pos"] == 24, 60, app)
    # a second mask for comparison (the Soller honeycomb mask from calibration/, if present)
    other = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(folder))), "calibration", "mask_soller_MR.edf")
    small = os.path.join(tmp, "small.edf")
    amorph2d.write_edf(small, np.zeros((10, 10), np.uint8))
    check("is 10 × 10" in dv.load_mask(small) and dv.alt_mask is None, "a mask of another shape is refused")
    if os.path.isfile(other):
        check(dv.load_mask(other) == "" and dv.cmb_which.isEnabled(), f"mask loaded: {os.path.basename(other)}")
        dv.cmb_mask.setCurrentIndex(3)
        app.processEvents()
        cc = getattr(dv, "compare_counts", {})
        hm, am_ = dv.cur["mask"], dv.alt_mask
        check(dv.ov.isVisible() and cc.get("loaded_only") == int((am_ & ~hm).sum()) and cc.get("header_only") ==
              int((hm & ~am_).sum()) and "loaded only" in dv.lbl.text(),
              f"compare: header only {cc.get('header_only')}, loaded only {cc.get('loaded_only')}, both {cc.get('both')}")
        cake_h = dv.cake.image.copy()
        dv.cmb_which.setCurrentIndex(1)
        dv.cmb_mask.setCurrentIndex(2)
        app.processEvents()
        check(np.all(dv.img.image[am_] < dv._levels[0]) and dv.active_mask() is am_ and "(in use)" in dv.lbl.text(),
              "use loaded mask: its pixels hidden")
        check(not np.array_equal(cake_h, dv.cake.image), "cake recomputed with the loaded mask")
        ic_ = dv.int_curves
        check({"header", "loaded", "file"} <= set(ic_), f"integrated under the cake: {sorted(ic_)}")
        qh, Ih = ic_["header"]
        _, If = ic_["file"]
        sel = (qh > 1.5) & (qh < 10) & np.isfinite(Ih) & np.isfinite(If)
        cc = np.corrcoef(np.log(Ih[sel]), np.log(If[sel]))[0, 1]
        check(cc > 0.98, f"header-mask integration follows the 1D file (log correlation {cc:.3f})")
        _, Ia = ic_["loaded"]
        check(np.nanmax(np.abs(np.log(Ia[sel] / Ih[sel]))) > 0.01, "loaded mask gives another integrated pattern")
        dv.cmb_which.setCurrentIndex(0)
        dv.cmb_mask.setCurrentIndex(1)
        app.processEvents()
    else:
        print("      (no calibration/mask_soller_MR.edf: comparison not tested)")
    # ÷ T after a detector check; artefact rings after the phase-character analysis
    check(not dv.chk_T.isEnabled(), "÷ T unavailable before a detector check")
    aw = w.amorphwin
    aw.spin_nfr.setValue(5)
    aw.open()
    check(wait(lambda: aw.res1 is not None, 120, app), "phase character analysed")
    aw.run_2d()
    check(wait(lambda: aw.res2 is not None, 300, app), "detector check done")
    dv._show(reset_levels=True)
    check(dv.chk_T.isEnabled(), "÷ T available")
    dv.chk_T.setChecked(True)
    app.processEvents()
    check("÷ T" in dv.lbl.text(), "image divided by T")
    dv._draw_rings()
    n_art = sum(1 for p, it in dv.ring_items if p is dv.p_cake) - n_rings
    check(n_art > 0, f"artefact rings / bands drawn: {n_art}")
    check(len(getattr(w, "artefact_items", [])) > 0, f"artefacts shaded in the main pattern: {len(w.artefact_items)}")
    check(aw.res1.ripple is not None and aw.tbl_art.rowCount() > 0 and "artefact" in aw.res1.shares,
          f"Artefacts tab: {aw.tbl_art.rowCount()} rows; {aw.lbl_art.text()[:90]}")
    check(any(a.kind == "masked gap" and a.q0 < 6.51 < a.q1 for a in aw.res1.artefacts), "masked gap at 6.51 Å⁻¹")
    aw.tbl_art.selectRow(0)
    aw._goto_artefact(0, 0)
    app.processEvents()
    a0 = aw._shown_artefacts()[0]
    xr = w.vb1.viewRange()[0]
    check(xr[0] <= 0.5 * (a0.q0 + a0.q1) <= xr[1] and dv.cake_cursor.isVisible(), "double-click: zoom there + ring")
    if shots:
        os.makedirs(shots, exist_ok=True)
        dv.chk_T.setChecked(False)
        dv.cmb_mask.setCurrentIndex(1)
        app.processEvents()
        dv.grab().save(os.path.join(shots, "detview.png"))
        aw.tabs.setCurrentIndex(3)
        app.processEvents()
        aw.grab().save(os.path.join(shots, "amorph_artefacts.png"))
        w.grab().save(os.path.join(shots, "main_with_bands.png"))
    check(not warnings, f"no Qt thread warnings ({len(warnings)})")
    w.close()
    print("ALL OK" if not fails else f"FAILED: {len(fails)}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
