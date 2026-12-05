"""GUI test of the side panel layout and the reference-line style (v0.12):
collapsible sections with adjustable heights (remembered, also in the Refinement tab), the pin list growing with its section,
adjustable width / text size of the reference lines and hkl labels.

    python tools/layout_test.py SCAN_OR_FOLDER [screenshot.png]
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
import pyqtgraph as pg  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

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


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    src = sys.argv[1]
    shot = sys.argv[2] if len(sys.argv) > 2 else None
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_lay_")
    ini = os.path.join(tmp, "s.ini")
    settings = QtCore.QSettings(ini, QtCore.QSettings.IniFormat)
    w = MainWindow(src, 2.0, 0, None, settings=settings)
    w.resize(1500, 1000)
    w.show()
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    check(wait(lambda: w.scan is not None, 60, app), "scan opened")
    settle(app)
    st = w.stack
    names = [s.name for s in st.sections]
    check(names == ["folder", "scans", "display", "compare", "phases"], f"sections {names}")
    sec = {s.name: s for s in st.sections}
    print("     default sizes:", dict(zip([x.name for x in st.sections], st.sizes())))
    check(sec["scans"].height() >= 150 and sec["compare"].height() >= 150,
          f"default layout: Scans {sec['scans'].height()} px, Compare {sec['compare'].height()} px")
    check(st.height() <= w.dock_controls.widget().height(), "default layout fits the dock (no outer scrolling)")

    # --- collapse / expand
    h_disp = sec["display"].height()
    sec["display"].btn.click()
    settle(app)
    check(not sec["display"].is_expanded() and sec["display"].height() <= sec["display"].header_height() + 1,
          f"Display collapses to its header ({h_disp} → {sec['display'].height()} px)")
    check(not sec["display"].body.isVisible(), "collapsed body hidden")
    sec["display"].btn.click()
    settle(app)
    check(sec["display"].is_expanded() and sec["display"].body.isVisible()
          and sec["display"].height() >= sec["display"].body.minimumSizeHint().height(),
          f"Display expands again ({sec['display'].height()} px)")

    # --- pin list grows with its section
    cp = w.compare
    nf = w.scan.n_frames
    cp.ed_frames.setText(f"0-{nf - 1}:{max(1, nf // 12)}")
    cp.add_frames()
    settle(app)
    h0 = cp.list.height()
    hc0 = sec["compare"].height()
    sec["folder"].btn.click()
    sec["phases"].btn.click()
    sec["display"].btn.click()
    settle(app)
    check(not sec["folder"].is_expanded() and not sec["phases"].is_expanded(), "folder, display, phases collapsed")
    check(all(sec[n].height() <= sec[n].header_height() + 1 for n in ("folder", "phases", "display")),
          "collapsed sections take only their header height")
    check(sec["compare"].height() > hc0 + 100, f"freed height goes to the Compare section ({hc0} → "
                                               f"{sec['compare'].height()} px)")
    # drag the handle between Scans and Compare up as far as it goes
    sizes = st.sizes()
    i, j = st.indexOf(sec["compare"]), st.indexOf(sec["scans"])
    give = sizes[j] - sec["scans"].minimumSizeHint().height()
    sizes[i] += give
    sizes[j] -= give
    st.setSizes(sizes)
    settle(app)
    h1 = cp.list.height()
    rows = cp.list.sizeHintForRow(0) or 18
    check(h1 > h0 + 3 * rows, f"pin list grows with the Compare section ({h0} → {h1} px, "
                              f"{h0 // rows} → {h1 // rows} rows of {len(cp.pins)})")
    sec["display"].btn.click()
    settle(app)
    check(sec["display"].height() >= sec["display"].body.minimumSizeHint().height(),
          f"re-opened Display gets its height back ({sec['display'].height()} px)")

    # --- Refinement tab: three sections
    w.dock_refine.raise_()
    settle(app)
    rs = w.refine_panel.stack
    rsec = {s.name: s for s in rs.sections}
    check(list(rsec) == ["instrument", "lebail", "scans"], f"refinement sections {list(rsec)}")
    t0 = w.refine_panel.txt_fit.height()
    rsec["instrument"].btn.click()
    settle(app)
    check(rsec["instrument"].height() <= rsec["instrument"].header_height() + 1,
          "Instrument section collapses to its header")
    t1 = w.refine_panel.txt_fit.height()
    check(t1 > t0 + 20, f"Le Bail result box takes the freed height ({t0} → {t1} px)")
    w.dock_controls.raise_()
    settle(app)

    # --- range regions: thick edges with a wide mouse area
    for nm, reg in (("peak (blue)", w.pk_region), ("fit (orange)", w.fitwin.region)):
        reg.setVisible(True)
        settle(app)
        ln = reg.lines[0]
        px = ln.pixelVectors()[1].x() if ln.pixelVectors()[1] is not None else 0
        br = ln.boundingRect()
        half = abs(br.height()) / 2 / max(abs(ln.pixelVectors()[1].y()), 1e-12) if ln.pixelVectors()[1] is not None else 0
        check(ln.pen.widthF() >= 3 and half >= 9, f"{nm} region edges {ln.pen.widthF():g} px, grab ±{half:.0f} px")
    w.fitwin.region.setVisible(False)
    w.pk_region.setVisible(False)

    # --- the stack fits a short dock; handles still move
    w.resize(1500, 650)
    settle(app, 20)
    dock_h = w.dock_controls.widget().height()
    check(st.height() <= dock_h, f"side panel fits the dock at 650 px window ({st.height()} ≤ {dock_h})")
    for x in st.sections:          # all open: the cramped case of the beamline screen
        if not x.is_expanded():
            x.btn.click()
    settle(app)
    print("     sizes in a short dock, all open:", dict(zip([x.name for x in st.sections], st.sizes())))
    before = sec["scans"].height()
    sizes = st.sizes()
    i = st.indexOf(sec["scans"])
    j = max((k for k in range(len(sizes)) if k != i), key=lambda k: sizes[k] - st.widget(k).minimumSizeHint().height())
    sizes[i] += 80
    sizes[j] -= 80
    st.setSizes(sizes)
    settle(app)
    check(sec["scans"].height() >= before + 60, f"handle moves with all sections open in a short dock "
                                                 f"(Scans {before} → {sec['scans'].height()} px)")
    sec["folder"].btn.click()
    sec["phases"].btn.click()
    w.resize(1500, 1000)
    settle(app, 20)

    # --- reference lines: width and label size
    w._draw_phases()
    settle(app)
    lines = [it for p, it in w.phase_items if p is w.p1 and not hasattr(it, "textItem")]
    check(bool(lines), f"{len(lines)} reference line sets drawn")
    check(all(abs(it.opts["pen"].widthF() - 2.0) < 1e-6 for it in lines), "default line width 2 px")
    check(all(t.textItem.font().pointSize() == 9 for t, *_ in w.labels1), "default hkl size 9 pt")
    w.spin_line_w.setValue(4.0)
    w.spin_label_pt.setValue(14)
    w.chk_label_bold.setChecked(True)
    settle(app)
    lines = [it for p, it in w.phase_items if p is w.p1 and not hasattr(it, "textItem")]
    check(all(abs(it.opts["pen"].widthF() - 4.0) < 1e-6 for it in lines), "line width set to 4 px")
    heat = [it for p, it in w.phase_items if p is w.p3]
    marks = [w.trace_line.pen] + [ln.pen for ln in w.avg_band.lines]
    check((not w.chk_hmlines.isChecked() or heat) and all(abs(it.opts["pen"].widthF() - 4.0) < 1e-6 for it in heat)
          and all(abs(pn.widthF() - 4.0) < 1e-6 for pn in marks) and abs(w.frame_line.pen.widthF() - 5.0) < 1e-6,
          f"heatmap lines and −/+ band edges as wide as the pattern lines, frame line 1 px wider "
          f"({len(heat)} heatmap sets)")
    # heatmap: y pinned to all frames, x free; frame line easy to grab
    nf = w.scan.n_frames
    full = (-0.5, nf - 0.5)
    yr = lambda: tuple(w.vb3.viewRange()[1])  # noqa: E731
    check(w.vb3.state["mouseEnabled"] == [True, False], "heatmap: mouse pans / zooms q only")
    w.vb3.scaleBy((1, 0.4))
    w.vb3.translateBy(y=5)
    w.vb3.setYRange(3, 8, padding=0)
    settle(app)
    check(np.allclose(yr(), full, atol=1e-6), f"heatmap height fixed to all frames: {yr()}")
    x0 = w.vb3.viewRange()[0][0]
    w.vb3.translateBy(x=0.3)
    settle(app)
    check(abs(w.vb3.viewRange()[0][0] - x0 - 0.3) < 1e-6, "heatmap still pans left / right")
    _, ortho = w.frame_line.pixelVectors(direction=pg.Point(1, 0))
    half_px = abs(w.frame_line.boundingRect().height() / 2 / ortho.y())
    check(half_px >= 12, f"frame line grab zone ± {half_px:.0f} px")
    w.spin_line_w.setValue(1.0)
    settle(app)
    check(abs(w.frame_line.pen.widthF() - 3.0) < 1e-6, "frame line at least 3 px with thin reference lines")
    w.spin_line_w.setValue(4.0)
    settle(app)
    check(all(t.textItem.font().pointSize() == 14 and t.textItem.font().bold() for t, *_ in w.labels1 + w.labels2),
          "hkl labels 14 pt bold (pattern and stick strip)")
    vis = [t for t, *_ in w.labels1 if t.isVisible()]
    w.spin_label_pt.setValue(6)
    settle(app)
    vis_small = [t for t, *_ in w.labels1 if t.isVisible()]
    check(len(vis_small) >= len(vis), f"smaller labels: more fit without overlap ({len(vis)} → {len(vis_small)})")
    w.spin_label_pt.setValue(14)
    settle(app)
    if shot:
        w.grab().save(shot)
        print("screenshot", shot)

    # --- remembered
    sizes_before = st.sizes()
    w._save_settings()
    settings.sync()
    w.close()
    settle(app)
    s2 = QtCore.QSettings(ini, QtCore.QSettings.IniFormat)
    w2 = MainWindow(src, 2.0, 0, None, settings=s2)
    w2.resize(1500, 1000)
    w2.show()
    settle(app, 20)
    sec2 = {s.name: s for s in w2.stack.sections}
    check(not sec2["folder"].is_expanded() and not sec2["phases"].is_expanded()
          and sec2["compare"].is_expanded(), "collapsed sections remembered")
    check(abs(sec2["compare"].height() - sec["compare"].height()) <= 25,
          f"section heights remembered (Compare {sec['compare'].height()} → {sec2['compare'].height()} px)")
    rsec2 = {s.name: s for s in w2.refine_panel.stack.sections}
    check(not rsec2["instrument"].is_expanded() and rsec2["lebail"].is_expanded(),
          "collapsed Refinement section remembered")
    check(w2.spin_line_w.value() == 4.0 and w2.spin_label_pt.value() == 14 and w2.chk_label_bold.isChecked(),
          "line width and hkl size remembered")
    w2.close()
    print("PASS" if not fails else f"FAILED: {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
