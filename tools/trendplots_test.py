"""GUI test of the Refinement trends plots (R16): per-plot y zoom, linked x, point / line style, current-scan
marker, remembered settings. Synthetic fit records (no fitting), real scans for the keys.

    python tools/trendplots_test.py ZIP1 ZIP2 ZIP3 [screenshot.png]
"""
import os
import shutil
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402

from xrdlive.compare import scan_no  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402


def wait(cond, timeout, app):
    t0 = time.time()
    while not cond():
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        if time.time() - t0 > timeout:
            return False
        time.sleep(0.02)
    return True


class Wheel:
    """Minimal stand-in for a QGraphicsSceneWheelEvent (ViewBox.wheelEvent reads these)."""

    def __init__(self, delta, mods=Qt.NoModifier, pos=QtCore.QPointF(50, 50)):
        self._d, self._m, self._p = delta, mods, pos

    def delta(self):
        return self._d

    def modifiers(self):
        return self._m

    def pos(self):
        return self._p

    def accept(self):
        pass

    def ignore(self):
        pass


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    zips = sys.argv[1:4]
    shot = sys.argv[4] if len(sys.argv) > 4 else None
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_trp_")
    folder = os.path.join(tmp, "data")
    os.makedirs(folder)
    for z in zips:
        shutil.copy(z, folder)
    ini = os.path.join(tmp, "s.ini")
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    w = MainWindow(folder, 1.0, 0, None, settings=QtCore.QSettings(ini, QtCore.QSettings.IniFormat))
    w.show()
    check(wait(lambda: len(w.sources) >= 3 and w.scan is not None, 120, app), "3 scans listed")
    keys = sorted(w.sources, key=scan_no)[:3]
    rp = w.refine_panel
    f = rp.fitter
    sid = "test_setup"
    f.register_setup(sid, dict(phases=["Pt", "Ir"], options=dict(method="lebail")), "Le Bail Pt+Ir (test)")
    rng = np.random.default_rng(1)
    for i, k in enumerate(keys):
        for fr in range(0, 30, 3):
            amt = 100 + 50 * np.sin(fr / 6) + 20 * i
            f.add_record(dict(setup_id=sid, key=k, frame=fr, ok=True, n_frames=30, rwp=5 + rng.random(),
                              phases={"Pt": dict(area=(amt, 3.0), a=(3.92 + 0.001 * i + 1e-4 * fr, 2e-4),
                                                 size_nm=(4 + i, 0.2), size_esd=0.2),
                                      "Ir": dict(area=(amt / 3, 2.0), a=(3.84, 3e-4), size_nm=(3.0, 0.1))}))
    tw = rp.trends
    tw.open()
    app.processEvents()
    tw.cmb_phase.setCurrentText("Pt")
    tw.cmb_mode.setCurrentIndex(0)
    for k, c in tw.chk_par.items():
        c.setChecked(k in ("amount", "a", "size_nm", "rwp"))
    tw.redraw()
    app.processEvents()
    st = tw.stack
    pa, pl = st.panels["amount"], st.panels["a"]
    check(st.shown() == ["amount", "a", "size_nm", "rwp"] and not st.panels["c"].isVisible(),
          f"shown panels {st.shown()}")
    check(len(tw.points()) == 3 and pa.plot.listDataItems(), "3 points plotted")
    # x linked, y independent
    xr0 = pl.vb.viewRange()[0]
    ya0 = list(pa.vb.viewRange()[1])
    yl0 = list(pl.vb.viewRange()[1])
    pa.vb.wheelEvent(Wheel(240))
    app.processEvents()
    check(pl.vb.viewRange()[0] != xr0 and np.allclose(pl.vb.viewRange()[0], pa.vb.viewRange()[0], rtol=1e-6),
          "wheel = x zoom, linked to the other plots")
    check(np.allclose(pl.vb.viewRange()[1], yl0), "other plots' y untouched by an x zoom")
    pa.vb.wheelEvent(Wheel(240, Qt.ShiftModifier))
    app.processEvents()
    ya1 = pa.vb.viewRange()[1]
    check((ya1[1] - ya1[0]) < 0.8 * (ya0[1] - ya0[0]) and np.allclose(pl.vb.viewRange()[1], yl0),
          "Shift+wheel = y zoom of that plot only")
    check(not pa.btn_auto.isChecked() and pl.btn_auto.isChecked(), "zooming y switches that plot's auto off")
    pa.vb.wheelEvent(Wheel(-240), axis=1)          # what the y axis passes on
    check(not np.allclose(pa.vb.viewRange()[1], ya1), "wheel over the y axis zooms y")
    # typed y range
    pl.ed_lo.setText("3.915")
    pl.ed_hi.setText("3.93")
    pl._typed()
    check(np.allclose(pl.y_range(), (3.915, 3.93)), f"typed y range {pl.y_range()}")
    tw.redraw()
    app.processEvents()
    check(np.allclose(pl.y_range(), (3.915, 3.93)), "manual y range kept over a redraw")
    pl.fit_y()
    app.processEvents()
    lo, hi = pl.y_range()
    check(pl.btn_auto.isChecked() and lo < 3.921 and hi > 3.922, f"fit y → auto ({lo:.4f}–{hi:.4f})")
    # log y
    pa.btn_log.setChecked(True)
    app.processEvents()
    lo, hi = pa.y_range()
    sc = [it for it in pa.plot.listDataItems() if type(it).__name__ == "ScatterPlotItem"]
    ys = sc[0].data["y"] if sc else []
    vals = [pt[2] for pt in sc[0].data["data"]] if sc else []
    check(pa.plot.getAxis("left").logMode and np.allclose(ys, np.log10(vals)) and 0 < lo < min(vals)
          and max(vals) < hi < 1000, f"log y: points at log10, range shown linear ({lo:.3g}–{hi:.3g})")
    check(sc and "y = " in tw._tip(0, ys[0], sc[0].data["data"][0]) and f"{vals[0]:.5g}" in tw._tip(0, ys[0], sc[0].data["data"][0]),
          "hover shows the real value in log y")
    # unlink x
    st.chk_link.setChecked(False)
    xa = list(pa.vb.viewRange()[0])
    pl.vb.wheelEvent(Wheel(240))
    check(np.allclose(pa.vb.viewRange()[0], xa), "link x off: x zoom stays in its plot")
    st.chk_link.setChecked(True)
    st.fit_all()
    app.processEvents()
    check(all(st.panels[k].btn_auto.isChecked() for k in st.shown()), "Fit all")
    # style
    st.cmb_marker.setCurrentText("square")
    st.spin_size.setValue(12)
    st.cmb_line.setCurrentText("dashed")
    st.spin_width.setValue(2.5)
    app.processEvents()
    sc = [it for it in pa.plot.listDataItems() if hasattr(it, "points") and not hasattr(it, "curve")]
    curves = [it for it in pa.plot.listDataItems() if hasattr(it, "curve")]
    ok = sc and sc[0].opts["symbol"] == "s" and sc[0].opts["size"] == 12
    pen = curves[0].opts["pen"] if curves else None
    check(bool(ok) and pen is not None and pen.style() == Qt.DashLine and abs(pen.widthF() - 2.5) < 1e-6,
          "points square 12 px, line dashed 2.5 px")
    st.cmb_line.setCurrentText("steps")
    app.processEvents()
    curves = [it for it in pa.plot.listDataItems() if hasattr(it, "curve")]
    check(curves and len(curves[0].xData) == 5, "steps: a staircase through 3 points")
    st.cmb_line.setCurrentText("none")
    st.chk_err.setChecked(False)
    app.processEvents()
    kinds = {type(it).__name__ for it in pa.plot.items}
    check("PlotDataItem" not in kinds and "ErrorBarItem" not in kinds, f"no line, no error bars ({sorted(kinds)})")
    st.cmb_line.setCurrentText("solid")
    st.chk_err.setChecked(True)
    # current-scan marker
    w.open_scan(keys[1])
    check(wait(lambda: w.scan is not None and w.scan.key == keys[1], 60, app), "second scan opened")
    w.set_frame(3)
    app.processEvents()
    check(pa.marker.isVisible() and pa.marker.value() == float(scan_no(keys[1])),
          f"marker at scan {scan_no(keys[1])}")
    tw.cmb_mode.setCurrentIndex(3)
    tw.cmb_scan.setCurrentText(keys[1])
    app.processEvents()
    check(pa.marker.value() == 3.0 and abs(pa.vb.viewRange()[0][1] - 27) < 5, "frames mode: marker at the frame, x refitted")
    tw.cmb_mode.setCurrentIndex(0)
    app.processEvents()
    # heatmap page still maps the mouse to its cells (it shares the stacked widget with the plots)
    tw.chk_heat.setChecked(True)
    for _ in range(5):
        app.processEvents()
    k0 = next(iter(tw.heat_imgs), None)
    hit = None
    if k0:
        img, arr, x0, src = tw.heat_imgs[k0]
        no1 = int(scan_no(keys[1]))
        pos = tw.heat_plots[k0].vb.mapViewToScene(QtCore.QPointF(no1, 9))
        hit = tw._heat_at(pos)
    check(hit is not None and hit[1] == int(scan_no(keys[1])) and hit[2] == 9, f"heatmap cell under the mouse: {hit}")
    # log colour scales with a cutoff
    for k, c in tw.chk_par.items():
        c.setChecked(k in ("amount", "a"))
    tw.cmb_hscale.setCurrentIndex(tw.cmb_hscale.findData("logmin"))
    tw.spin_dec.setValue(2.0)
    app.processEvents()
    img, arr, x0, src = tw.heat_imgs["a"]
    fin = arr[np.isfinite(arr)]
    d = fin - fin.min()
    top = np.percentile(d[d > 0], 99)
    disp = img.image
    lv = img.getLevels()
    check(np.allclose(lv, (np.log10(top / 100), np.log10(top))) and np.nanmin(disp) >= np.log10(top / 100) - 1e-12
          and "log, above" in tw.heat_plots["a"].titleLabel.text,
          f"a: log above the minimum, 2 decades (Δ {top / 100:.2g}–{top:.2g} Å)")
    check(np.isnan(disp).sum() == np.isnan(arr).sum(), "blank cells stay blank")
    hit = tw._heat_at(tw.heat_plots["a"].vb.mapViewToScene(QtCore.QPointF(int(scan_no(keys[1])), 9)))
    check(hit is not None and abs(hit[3] - (3.92 + 0.001 + 9e-4)) < 1e-9, f"hover shows the real value ({hit and hit[3]})")
    tw.cmb_hscale.setCurrentIndex(tw.cmb_hscale.findData("log"))
    app.processEvents()
    img, arr, *_ = tw.heat_imgs["amount"]
    lo, hi = img.getLevels()
    check(abs((hi - lo) - 2.0) < 1e-9 and "(log)" in tw.heat_plots["amount"].titleLabel.text, "amount: log, 2 decades")
    tw.cmb_hscale.setCurrentIndex(0)
    check(not tw.spin_dec.isEnabled(), "decades only for the log scales")
    tw.cmb_hscale.setCurrentIndex(tw.cmb_hscale.findData("logmin"))
    tw.chk_heat.setChecked(False)
    app.processEvents()
    if shot:
        tw.resize(1300, 880)
        app.processEvents()
        tw.grab().save(shot)
        st.save_image(os.path.splitext(shot)[0] + "_plots.png")
        print("      screenshot", shot)
    check(tw.minimumSizeHint().width() < 1250, f"window fits 1250 px (minimum {tw.minimumSizeHint().width()} px)")
    p = st.save_image(os.path.join(tmp, "t.png"))
    check(not QtGui.QImage(p).isNull(), "Save image")
    # remembered
    w.close()
    w.settings.sync()
    w2 = MainWindow(folder, 1.0, 0, None, settings=QtCore.QSettings(ini, QtCore.QSettings.IniFormat))
    s2 = w2.refine_panel.trends.stack
    check(s2.style.marker == "square" and s2.style.size == 12 and s2.style.width == 2.5
          and s2.panels["amount"].btn_log.isChecked() and s2.chk_link.isChecked()
          and w2.refine_panel.trends.cmb_hscale.currentData() == "logmin" and w2.refine_panel.trends.spin_dec.value() == 2.0,
          "style, log y, link x, heatmap colour scale remembered")
    w2.close()
    print("ALL OK" if not fails else f"FAILED: {len(fails)}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
