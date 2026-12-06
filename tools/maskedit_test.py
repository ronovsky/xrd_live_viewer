"""GUI test of the mask editor in the detector image window (B24) on sample 06.

    python tools/maskedit_test.py "C:/path/to/PROCESSED_DATA/06_electrolyzer_Pt_and_Ir_120kV" [scan]
"""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive import amorph2d  # noqa: E402
from xrdlive import samples as smp  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402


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
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_med_")
    ini = os.path.join(tmp, "s.ini")
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    w = MainWindow(folder, 1.0, 4, None, settings=QtCore.QSettings(ini, QtCore.QSettings.IniFormat))
    w.show()
    w.chk_newest.setChecked(False)
    wait(lambda: len(w.sources) > 10, 60, app)
    key = next(k for k in w.sources if smp.parse_key(k)[2] == want)
    wait(lambda: (w.structure.get(w.sample_of(key)) or {}).get("datasets"), 60, app)
    w.open_scan(key)
    wait(lambda: w.scan is not None and w.scan.key == key, 60, app)
    w.set_frame(24)
    dv = w.detview
    dv.open()
    check(wait(lambda: dv.cur is not None, 120, app), "frame shown")
    hm = dv.cur["mask"]
    dv.btn_edit.setChecked(True)
    app.processEvents()
    check(dv.edit_bar.isVisible() and dv.editing() and np.array_equal(dv.alt_mask, hm), "Edit: starts from the header mask")
    check(dv.cmb_which.currentIndex() == 1 and dv.cmb_mask.currentIndex() == 3, "edited mask in use, compare view")
    check(not dv.p_img.vb.state["mouseEnabled"][0], "image does not pan while editing")
    qa, Ia0 = dv.int_curves["loaded"]
    # q range (beam stop)
    dv.spin_q0.setValue(0.0)
    dv.spin_q1.setValue(0.6)
    t0 = time.time()
    dv.btn_ring.click()
    dt = time.time() - t0
    _, Ia1 = dv.int_curves["loaded"]
    lowq = qa < 0.55
    check(np.all(~np.isfinite(Ia1[lowq])) and np.any(np.isfinite(Ia0[lowq])),
          f"mask q 0–0.6: the integrated pattern of the edited mask is empty there (updated in {dt:.2f} s)")
    # brush, rectangle, polygon (coordinates x = column, y = row)
    free = ~dv.alt_mask
    r, c = np.argwhere(free[1000:1200, 300:500])[0] + (1000, 300)
    dv.cmb_tool.setCurrentText("brush: mask")
    dv.spin_brush.setValue(6)
    n0 = int(dv.alt_mask.sum())
    dv._drag(True, False, (c + 0.5, r + 0.5), False)
    dv._drag(False, False, (c + 20.5, r + 0.5), False)
    dv._drag(False, True, (c + 40.5, r + 0.5), False)
    check(dv.alt_mask[r, c] and dv.alt_mask[r, c + 40] and int(dv.alt_mask.sum()) > n0 + 300,
          f"brush stroke masks a 6 px line: +{int(dv.alt_mask.sum()) - n0} px")
    dv._drag(True, False, (c + 20.5, r + 0.5), True)          # Shift: erase with the mask brush
    dv._drag(False, True, (c + 20.5, r + 0.5), True)
    check(not dv.alt_mask[r, c + 20], "Shift + brush erases")
    dv.cmb_tool.setCurrentText("rectangle: mask")
    dv._drag(True, False, (1500.0, 300.0), False)
    dv._drag(False, True, (1600.0, 360.0), False)
    check(dv.alt_mask[300:360, 1500:1600].all(), "rectangle masks 100 × 60 px")
    dv.cmb_tool.setCurrentText("polygon: unmask")
    for xy in ((1510.0, 310.0), (1590.0, 310.0), (1590.0, 350.0)):
        dv._click(xy, False, False)
    dv._click((1510.0, 350.0), True, False)
    check(not dv.alt_mask[330, 1550] and dv.alt_mask[355, 1505], "polygon (3 clicks + double-click) unmasks inside")
    # undo / redo
    before = dv.alt_mask.copy()
    dv.undo()
    check(dv.alt_mask[330, 1550], "undo brings the polygon's pixels back")
    dv.redo()
    check(np.array_equal(dv.alt_mask, before), "redo")
    dv.mask_above(1e9)
    dv.apply_op("zero counts", lambda m: m | ((dv.cur["img"] <= 0) & ~dv.cur["flag"]))
    check("unsaved" in dv.lbl_edit.text() and "vs header" in dv.lbl_edit.text(), f"status: {dv.lbl_edit.text()[:80]}")
    # integrated pattern follows: edited vs header differ, header unchanged
    qh, Ih = dv.int_curves["header"]
    check(np.nanmax(np.abs(np.nan_to_num(dv.int_curves["loaded"][1]) - np.nan_to_num(Ih))) > 0, "live integration differs from the header's")
    # save, read back, remembered
    out = dv.save_mask(os.path.join(tmp, "edited.edf"))
    back = amorph2d.read_edf(out) != 0
    check(np.array_equal(back, dv.alt_mask) and not dv.edit_dirty and "unsaved" not in dv.lbl_edit.text(),
          f"saved and read back ({int(back.sum()):,} px)")
    w.close()
    w.settings.sync()
    w2 = MainWindow(folder, 1.0, 4, None, settings=QtCore.QSettings(ini, QtCore.QSettings.IniFormat))
    check(w2.detview.alt_path == out, "saved mask is the loaded mask next time")
    w2.close()
    print("ALL OK" if not fails else f"FAILED: {len(fails)}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
