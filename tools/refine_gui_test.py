"""GUI test of the Refinement tab: calibration from a standard file, mask-match flag, Le Bail fit.

    python tools/refine_gui_test.py SCAN.zip CEO2.xye [frame] [screenshot.png]

Runs the viewer off-screen with temporary settings and a temporary profile folder. Needs the
rietx engine (the repository's .venv, which has rietx since v0.23).
"""
import json
import os
import shutil
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402

from xrdlive import refine, scanio  # noqa: E402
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
    scan_zip, ceo2 = sys.argv[1], sys.argv[2]
    frame = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    shot = sys.argv[4] if len(sys.argv) > 4 else None
    QtCore.qInstallMessageHandler(handler)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_reftest_")
    settings = QtCore.QSettings(os.path.join(tmp, "s.ini"), QtCore.QSettings.IniFormat)
    settings.setValue("ref_profile_dir", os.path.join(tmp, "profiles"))
    w = MainWindow(scan_zip, 1.0, 0, None, settings=settings)
    w.show()
    rp = w.refine_panel
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    check(rp.engine is not None, f"rietx engine found: {rp.engine}")
    check(wait(lambda: w.scan is not None, 30, app), "scan loaded")
    w.set_frame(frame)
    app.processEvents()
    # no calibration in the folder yet -> built-in default, which matches this beamtime's mask
    check(rp.active is not None and rp.active.is_default, f"automatic choice = default ({rp.active_note})")
    print("     flag:", w.lbl_inst.text(), "|", rp.lbl_match.text().splitlines()[0])

    # calibration job (what "Calibrate from standard file…" starts after the file dialog)
    t0 = time.time()
    rp._start_job(dict(kind="calibrate", path=ceo2, standard="CeO2", out_dir=os.path.join(tmp, "profiles"), plot=True),
                  "calibrating")
    check(wait(lambda: rp.proc is None, 240, app), f"calibration job finished ({time.time() - t0:.1f} s)")
    print("     ", rp.lbl_job.text().replace("\n", " | "))
    check(rp.active is not None and not rp.active.is_default and rp.active.standard.startswith("CeO2"),
          "new calibration selected")
    txt = rp.txt_inst.toPlainText()
    check("U " in txt and "FWHM" in txt, "instrument parameters shown")
    print("\n".join("     " + l for l in txt.splitlines()))
    check(rp.active_why == [] and "✔" in w.lbl_inst.text(), f"mask flag OK for matching mask: {w.lbl_inst.text()!r}")

    # same calibration with another mask, chosen by hand -> red flag
    bad = os.path.join(tmp, "other_mask.json")
    d = json.load(open(rp.active.path, encoding="utf-8"))
    d["mask"], d["name"] = "/data/some_other_mask.edf", "other_mask"
    json.dump(d, open(bad, "w", encoding="utf-8"))
    rp.extra_paths.append(bad)
    rp.reload_profiles(select=bad)
    check(rp.active.name == "other_mask" and any(x.startswith("mask") for x in rp.active_why)
          and "⚠" in w.lbl_inst.text(), f"mask mismatch flagged: {w.lbl_inst.text()!r}")
    print("     ", rp.lbl_match.text())

    # Le Bail fit of the frame with phases chosen from the reference phases
    for n, c in rp.fit_checks.items():
        c.setChecked(n in ("Pt", "Ir"))
    check("C turbostratic" not in rp.fit_checks and "IrO2 hollandite" in rp.fit_checks,
          "fit list = refinable reference phases")
    rp.spin_q0.setValue(2.0)
    rp.spin_q1.setValue(9.0)
    rp.spin_med.setValue(5)
    t0 = time.time()
    rp.fit_frame()
    check(wait(lambda: rp.proc is None, 240, app), f"fit job finished ({time.time() - t0:.1f} s)")
    print("     ", rp.lbl_job.text())
    check(rp.fit is not None and set(rp.fit["phases"]) == {"Pt", "Ir"}, "fit result for Pt, Ir")
    check(rp.fit is not None and rp.fit.get("mismatch"), "fit reports the manual, mismatched profile")
    x, y = rp.curve_calc.getData()
    check(x is not None and len(x) > 100, "fit overlay drawn")
    print("     ", rp.txt_fit.toPlainText().replace("\n", "\n      "))
    # result carries the parts, ticks, checks; the Fit view opens and shows them
    f_ = rp.fit or {}
    check(set(f_.get("phase_curves") or {}) == {"Pt", "Ir"} and all(len(v) == len(f_["q"]) for v in f_["phase_curves"].values()),
          "a curve per phase")
    check(all((f_.get("ticks") or {}).get(n, {}).get("q") for n in ("Pt", "Ir")), "reflection ticks per phase")
    check(f_.get("checks") and f_["checks"][0][0] == "info", f"{len(f_.get('checks') or [])} quality checks")
    check(len(f_.get("candidates") or []) == 4, "auto size × strain: 4 models compared")
    fv = rp.fitview
    check(fv.isVisible() and fv.res is f_, "Fit view opened after the fit")
    names = [it.name() for it in fv.p_main.listDataItems() if it.name()]
    check({"Pt", "Ir", "background", "observed", "calculated"} <= set(names), f"Fit view curves: {names}")
    check(fv.p_diff.listDataItems() and "Models compared" in fv.txt.toPlainText()
          and "Phases" in fv.txt.toPlainText(), "difference curve, checks and model table shown")
    print("      verdict:", fv.txt.toPlainText().splitlines()[0])
    if shot:
        fv.grab().save(os.path.splitext(shot)[0] + "_fitview.png")
    # options set by hand: size and strain fixed, 6 background terms → one model, 6 terms
    rp.set_options(dict(size="fix", strain="fix", bg="n", bg_terms=6))
    check(rp.options()["bg"] == "n" and rp.spin_bg.isEnabled(), "options read back")
    rp.fit_frame()
    check(wait(lambda: rp.proc is None, 240, app), "fit with fixed options finished")
    f_ = rp.fit or {}
    check(len(f_.get("candidates") or []) == 1 and (f_.get("stats") or {}).get("bg_terms") == 6
          and all(d.get("size_nm") is None and d.get("strain_pct") is None for d in f_.get("phases", {}).values()),
          f"options used: {f_.get('background_note')}, {f_.get('choice')}")
    check(not rp.opt["biso"].isEnabled() and not rp.opt["texture"].isEnabled(), "B / texture off for Le Bail")
    # Rietveld: intensities from the structures → weight fractions. Pt and Ir are not in every frame
    # (0181 frame 80 has none: their scales go to 0 and there are no fractions, which must be said)
    rp.set_options(dict(method="rietveld", size="fix", strain="fix", texture="sh4"))
    check(rp.opt["texture"].isEnabled() and "Rietveld" in rp.btn_fit.text(), "Rietveld chosen: B / texture on")
    rp.fit_frame()
    check(wait(lambda: rp.proc is None, 300, app), "Rietveld fit finished")
    f_ = rp.fit or {}
    wf = f_.get("fractions") or {}
    zero = [n for n, d in (f_.get("phases") or {}).items() if not (d.get("scale") or [0])[0]]
    if zero:
        check(not wf and any(c[1].startswith("No weight fractions") for c in f_.get("checks") or []),
              f"phases with zero scale ({', '.join(zero)}): no weight fractions, and the checks say why")
        # a frame with a strong phase: α-Ti where the scan has the most sharp intensity
        sc = w.scan
        tf = int(np.argmax(np.nanmax(sc.I[:, (sc.q > 2.75) & (sc.q < 2.85)], axis=1)))
        for n, c in rp.fit_checks.items():
            c.setChecked(n in ("α-Ti", "Pt"))
        w.set_frame(tf)
        app.processEvents()
        rp.fit_frame()
        check(wait(lambda: rp.proc is None, 300, app), f"Rietveld fit of frame {tf} (α-Ti, Pt) finished")
        f_ = rp.fit or {}
        wf = f_.get("fractions") or {}
        want = {n for n, d in (f_.get("phases") or {}).items() if (d.get("scale") or [0])[0]}
        check(f_.get("method") == "rietveld" and "α-Ti" in wf and set(wf) == want
              and abs(sum(v[0] for v in wf.values()) - 1) < 1e-6,
              "weight fractions: " + ", ".join(f"{n} {100 * v[0]:.1f} %" for n, v in wf.items()))
        tex_ok = all(d.get("texture") for d in f_.get("phases", {}).values())
        for n, c in rp.fit_checks.items():        # back to Pt, Ir on the first frame for the rest
            c.setChecked(n in ("Pt", "Ir"))
        w.set_frame(frame)
        app.processEvents()
    else:
        check(f_.get("method") == "rietveld" and set(wf) == {"Pt", "Ir"} and abs(sum(v[0] for v in wf.values()) - 1) < 1e-6,
              "weight fractions: " + ", ".join(f"{n} {100 * v[0]:.1f} %" for n, v in wf.items()))
        tex_ok = all(d.get("texture") for d in f_.get("phases", {}).values())
    check(tex_ok, "texture refined per phase")
    check("wt %" in rp.txt_fit.toPlainText() and "Rietveld" in rp.fitview.txt.toPlainText()
          and "Rietveld" in fv.windowTitle(), "Rietveld shown in the result and the Fit view")
    # limits set by hand: Pt's cell fixed at a typed value, Ir's size fitted within 30–40 nm
    from xrdlive.limitsdlg import C_VALUE, C_MIN, C_MAX
    rp.set_options(dict(method="lebail", size="fix", strain="fix", bg="n", bg_terms=6))
    rp.phase_combos["Pt"]["cell"].setCurrentText("fix")
    rp.phase_combos["Ir"]["size"].setCurrentText("fit")
    dlg = rp.limits_dlg
    rp.btn_limits.click()
    app.processEvents()
    rows = {dlg.table.item(r, 0).data(Qt.UserRole): r for r in range(dlg.table.rowCount())}
    check(dlg.isVisible() and {("Pt", "a"), ("Ir", "size"), (refine.INSTRUMENT, "zero")} <= set(rows)
          and ("Pt", "c") not in rows, f"limits table: {len(rows)} rows (no c for cubic phases)")
    last_a = (rp.fit or {}).get("phases", {}).get("Pt", {}).get("a", [None])[0]
    dlg.table.selectRow(rows[("Pt", "a")])
    dlg.take_last_fit()
    check(last_a is not None and abs(rp.limits["Pt"]["a"]["value"] - last_a) < 1e-9, "value taken from the last fit")
    rows = {dlg.table.item(r, 0).data(Qt.UserRole): r for r in range(dlg.table.rowCount())}
    dlg.table.item(rows[("Pt", "a")], C_VALUE).setText("3.9300")
    dlg.table.item(rows[("Ir", "size")], C_MIN).setText("30")
    dlg.table.item(rows[("Ir", "size")], C_MAX).setText("40")
    check(rp.limits["Pt"]["a"] == {"value": 3.93} and rp.limits["Ir"]["size"] == {"min": 30.0, "max": 40.0}
          and "2 set" in rp.btn_limits.text(), f"limits typed in: {rp.limits} ({rp.btn_limits.text()})")
    rp.fit = None
    rp.fit_frame()
    check(wait(lambda: rp.proc is None, 240, app) and rp.fit is not None, f"fit with limits finished: {rp.lbl_job.text()[:200]}")
    f_ = rp.fit or {}
    pa = f_.get("phases", {}).get("Pt", {}).get("a") or [None]
    isz = f_.get("phases", {}).get("Ir", {}).get("size_nm")
    check(pa[0] is not None and abs(pa[0] - 3.93) < 1e-9, f"Pt a held at the typed value: {pa}")
    check(isz is not None and 30 - 1e-6 <= isz <= 40 + 1e-6, f"Ir size within 30–40 nm: {isz}")
    fl = f_.get("phases", {}).get("Ir", {}).get("flags") or []
    print("      Ir flags:", fl)
    check((isz is None or 30.3 < isz < 39.7) or any("your" in x for x in fl), "a value on your bound is flagged")
    dlg.clear(selected=False)
    dlg.close()
    rp.phase_combos["Pt"]["cell"].setCurrentText("=")
    rp.phase_combos["Ir"]["size"].setCurrentText("=")
    check(not rp.limits and "set" not in rp.btn_limits.text(), "limits cleared")
    rp.set_options(dict(size="fix", strain="fix", bg="n", bg_terms=6))
    rp.save_settings()
    check(json.loads(settings.value("ref_options"))["bg_terms"] == 6, "options remembered")
    rp.set_options({})
    w.set_frame(frame + 1 if frame + 1 < w.scan.n_frames else frame - 1)
    x, _ = rp.curve_calc.getData()
    check(x is None or len(x) == 0, "overlay hidden on another frame")
    w.set_frame(frame)
    # fit of the averaged frame (averaging set next to the frame slider)
    w.spin_avg_m.setValue(1)
    w.spin_avg_p.setValue(1)
    x, _ = rp.curve_calc.getData()
    check(x is None or len(x) == 0, "single-frame fit not drawn over the averaged curve")
    rp.fit_frame()
    check(wait(lambda: rp.proc is None, 240, app), "fit of the averaged frame finished")
    lo, hi = w.avg_range()
    check(rp.fit is not None and (rp.fit.get("lo"), rp.fit.get("hi")) == (lo, hi)
          and f"average of frames {lo}" in rp.txt_fit.toPlainText(), f"fit used frames {lo}-{hi}")
    x, _ = rp.curve_calc.getData()
    check(x is not None and len(x) > 100, "its overlay is drawn over the averaged curve")
    w.spin_avg_m.setValue(0)
    w.spin_avg_p.setValue(0)
    rp.cmb_prof.setCurrentIndex(0)
    check(rp.active is not None and not rp.active_why, f"automatic again: {rp.active_note}")
    if shot:
        w.dock_refine.raise_()
        app.processEvents()
        w.grab().save(shot)
        print("screenshot:", shot)
    check(not warnings, f"Qt threading warnings: {len(warnings)} {warnings[:3]}")
    w.close()
    shutil.rmtree(tmp, ignore_errors=True)
    print("REFINE GUI TEST", "FAILED: " + "; ".join(fails) if fails else "OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
