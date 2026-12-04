"""Refinement panel of the viewer: instrument calibration (CeO₂ etc.) and Le Bail fits.

rietx runs in a separate process (``python -m xrdlive.refine job``), started with QProcess, so
the viewer needs neither rietx nor a recent Python, and the GUI never waits for a fit.
The engine is this Python if it has rietx, else the repository's ``.venv-refine``.
"""
from __future__ import annotations

import html
import json
import os
import time
import warnings
from typing import List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import interlog, refine, scanio
from .fitview import FitView
from .widgets import Section, SectionStack

AUTO = "__auto__"
JOB_TIMEOUT_S = 300
FWHM_AT_Q = (2.0, 5.0, 10.0)
# fit options: (key, label, choices, tooltip)
OPTION_ROWS = (
    ("method", "Method", ("Le Bail", "Rietveld"),
     "Le Bail: every reflection's intensity is free: cells, size, strain; no phase amounts.\n"
     "Rietveld: intensities from the crystal structure (phases.json atoms): also weight fractions; "
     "B factors and texture as chosen. Needs the right structures and a good intensity model."),
    ("biso", "B factors", ("fix", "fit"), "Rietveld only. fix: B from phases.json; fit: refined per atom "
                                          "(often correlated with texture and the background; B < 0 is flagged)"),
    ("texture", "Texture", ("none", "sh4", "sh6"),
     "Rietveld only. Spherical-harmonics preferred orientation of order 4 or 6 (at least the lowest order the "
     "phase's Laue class allows)"),
    ("cell", "Cell", ("fit", "fix"), "fit: lattice parameters refined (within ±2 % of the reference); "
                                     "fix: kept at the reference values"),
    ("size", "Size", ("auto", "fit", "fix"),
     "Crystallite size (Lorentzian 1/cosθ broadening on top of the instrument).\n"
     "auto: fitted with and without, kept only if > 3 esd or clearly needed by the BIC (ΔBIC > 10);\n"
     "fit: always refined; fix: not refined (peaks as narrow as the instrument)"),
    ("strain", "Microstrain", ("auto", "fit", "fix"),
     "Microstrain (Lorentzian tanθ broadening).\nauto: fitted with and without, kept only if > 3 esd or "
     "clearly needed by the BIC;\nfit: always refined; fix: not refined"),
    ("zero", "Zero shift", ("fix", "fit"), "fix: the zero of the calibration is used (recommended: it correlates "
                                           "with the cells); fit: refined as well"),
)
OK_STYLE = "color:#11772d; font-weight:600"
BAD_STYLE = "color:#c00; font-weight:600"


def _mono():
    f = QtGui.QFont("Consolas", 9)
    f.setStyleHint(QtGui.QFont.Monospace)
    return f


class RefinePanel(QtWidgets.QWidget):
    """Lives in a dock of MainWindow `win`; reads win.scan / win.frame / win.vb1, draws in win.p1."""

    def __init__(self, win):
        super().__init__()
        self.win = win
        self.profiles: List[refine.InstrumentProfile] = []
        self.extra_paths: List[str] = []   # profiles chosen from outside the profile folder
        self.active: Optional[refine.InstrumentProfile] = None
        self.active_note = ""
        self.active_why: List[str] = []
        self.engine = refine.engine_python()
        self.proc: Optional[QtCore.QProcess] = None
        self.job_kind = ""
        self.job_t0 = 0.0
        self.fit = None          # last Le Bail result (dict) + "key", "frame"
        self._timeout: Optional[QtCore.QTimer] = None
        self._shown_key = None
        self._build()
        self._restore()

    # ------------------------------------------------------------------ UI
    def _build(self):
        pl = QtWidgets.QVBoxLayout(self)
        pl.setContentsMargins(4, 4, 4, 4)
        self.stack = SectionStack(self.win.settings, "refine_panel")

        g = QtWidgets.QWidget()
        gl = QtWidgets.QGridLayout(g)
        self.ed_dir = QtWidgets.QLineEdit()
        self.ed_dir.setToolTip("Folder with the calibrations (one JSON per standard measurement). "
                               "Keep one folder per experiment.")
        b = QtWidgets.QPushButton("…")
        b.setFixedWidth(30)
        b.clicked.connect(self._browse_dir)
        self.cmb_prof = QtWidgets.QComboBox()
        self.cmb_prof.setToolTip("Automatic: the calibration with the same wavelength, mask and detector distance as "
                                 "the scan, measured last before it; otherwise the built-in default.\n"
                                 "Choosing one by hand uses it even if it does not match (flagged in red).")
        self.cmb_std = QtWidgets.QComboBox()
        self.cmb_std.addItems(list(refine.STANDARDS))
        self.btn_cal = QtWidgets.QPushButton("Calibrate from standard file…")
        self.btn_cal.setToolTip("Choose an integrated standard pattern (.xye, header with energy, mask, distance): "
                                "the instrument profile is refined and saved in the profile folder.\n"
                                "Choosing a .json profile instead uses that calibration.")
        self.lbl_match = QtWidgets.QLabel("")
        self.lbl_match.setWordWrap(True)
        self.lbl_match.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.txt_inst = QtWidgets.QPlainTextEdit(readOnly=True)
        self.txt_inst.setFont(_mono())
        self.txt_inst.setLineWrapMode(QtWidgets.QPlainTextEdit.NoWrap)
        self.txt_inst.setMinimumHeight(70)
        gl.addWidget(QtWidgets.QLabel("Profiles"), 0, 0)
        gl.addWidget(self.ed_dir, 0, 1, 1, 2)
        gl.addWidget(b, 0, 3)
        gl.addWidget(QtWidgets.QLabel("Use"), 1, 0)
        gl.addWidget(self.cmb_prof, 1, 1, 1, 3)
        gl.addWidget(self.cmb_std, 2, 0)
        gl.addWidget(self.btn_cal, 2, 1, 1, 3)
        gl.addWidget(self.lbl_match, 3, 0, 1, 4)
        gl.addWidget(self.txt_inst, 4, 0, 1, 4)
        gl.setRowStretch(4, 1)
        self.stack.add(Section("Instrument (calibrated on a standard, CeO₂)", g, grow=True,
                               name="instrument"), 1)

        g = QtWidgets.QWidget()
        gl = QtWidgets.QGridLayout(g)
        self.phase_box = QtWidgets.QWidget()
        self.phase_grid = QtWidgets.QGridLayout(self.phase_box)
        self.phase_grid.setContentsMargins(0, 0, 0, 0)
        self.fit_checks = {}
        self.btn_shown = QtWidgets.QPushButton("= shown phases")
        self.btn_shown.setToolTip("Tick the phases that are shown as reference lines")
        self.spin_q0 = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=50, value=1.0, decimals=3, singleStep=0.1)
        self.spin_q1 = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=50, value=10.0, decimals=3, singleStep=0.1)
        self.btn_view = QtWidgets.QPushButton("= view")
        self.btn_view.setToolTip("Fit range = the q window shown in the pattern")
        self.spin_med = QtWidgets.QSpinBox(minimum=0, maximum=51, value=0)
        self.spin_med.setToolTip("Median filter width (points) against single-grain spots; 0 = off")
        self.opt_box = QtWidgets.QGroupBox("Fit options")
        ol = QtWidgets.QGridLayout(self.opt_box)
        ol.setContentsMargins(6, 4, 6, 4)
        self.opt = {}
        self.opt_labels = {}
        for i, (k, lab, choices, tip) in enumerate(OPTION_ROWS):
            cb = QtWidgets.QComboBox()
            cb.addItems(list(choices))
            cb.setToolTip(tip)
            lb = QtWidgets.QLabel(lab)
            lb.setToolTip(tip)
            ol.addWidget(lb, i // 2, 2 * (i % 2))
            ol.addWidget(cb, i // 2, 2 * (i % 2) + 1)
            self.opt[k] = cb
            self.opt_labels[k] = lb
        self.opt["method"].currentIndexChanged.connect(lambda *_: self._method_enable())
        r = (len(OPTION_ROWS) + 1) // 2
        self.cmb_bg = QtWidgets.QComboBox()
        self.cmb_bg.addItems(["auto", "set"])
        self.cmb_bg.setToolTip("Chebyshev background.\nauto: number of terms chosen by rietx (BIC and the "
                               "Durbin–Watson of the residual between the peaks);\nset: the number given here")
        self.spin_bg = QtWidgets.QSpinBox(minimum=1, maximum=30, value=8, suffix=" terms")
        self.spin_bg.setToolTip("Number of Chebyshev background terms when set by hand. Too many: the background "
                                "takes the peak tails (sizes too large, background below zero); too few: "
                                "systematic misfit between the peaks.")
        self.chk_seed = QtWidgets.QCheckBox("seed")
        self.chk_seed.setChecked(True)
        self.chk_seed.setToolTip("Start the background at the 20th percentile of the data (else at zero)")
        ol.addWidget(QtWidgets.QLabel("Background"), r, 0)
        ol.addWidget(self.cmb_bg, r, 1)
        ol.addWidget(self.spin_bg, r, 2)
        ol.addWidget(self.chk_seed, r, 3)
        self.cmb_bg.currentIndexChanged.connect(lambda *_: self._bg_enable())
        self.btn_view_fit = QtWidgets.QPushButton("Fit view…")
        self.btn_view_fit.setToolTip("Open the fit window: observed, calculated, background and each phase "
                                     "separately, reflection ticks with hkl, difference, and the quality checks")
        self.btn_view_fit.setEnabled(False)
        self.chk_autoview = QtWidgets.QCheckBox("open after a fit")
        self.chk_autoview.setChecked(True)
        self.btn_fit = QtWidgets.QPushButton("Fit frame")
        self.btn_fit.setStyleSheet("font-weight:600")
        self.chk_overlay = QtWidgets.QCheckBox("show fit in pattern")
        self.chk_overlay.setChecked(True)
        self.lbl_job = QtWidgets.QLabel("")
        self.lbl_job.setWordWrap(True)
        self.txt_fit = QtWidgets.QTextBrowser()
        self.txt_fit.setFont(_mono())
        self.txt_fit.setMinimumHeight(70)
        gl.addWidget(QtWidgets.QLabel("Phases (from the reference phases):"), 0, 0, 1, 3)
        gl.addWidget(self.btn_shown, 0, 3)
        gl.addWidget(self.phase_box, 1, 0, 1, 4)
        gl.addWidget(QtWidgets.QLabel("q range"), 2, 0)
        gl.addWidget(self.spin_q0, 2, 1)
        gl.addWidget(self.spin_q1, 2, 2)
        gl.addWidget(self.btn_view, 2, 3)
        gl.addWidget(QtWidgets.QLabel("median"), 3, 0)
        gl.addWidget(self.spin_med, 3, 1)
        gl.addWidget(self.opt_box, 4, 0, 1, 4)
        gl.addWidget(self.btn_fit, 5, 0, 1, 2)
        gl.addWidget(self.chk_overlay, 5, 2, 1, 2)
        gl.addWidget(self.btn_view_fit, 6, 0, 1, 2)
        gl.addWidget(self.chk_autoview, 6, 2, 1, 2)
        gl.addWidget(self.lbl_job, 7, 0, 1, 4)
        gl.addWidget(self.txt_fit, 8, 0, 1, 4)
        gl.setRowStretch(8, 1)
        self.stack.add(Section("Fit of the current frame (Le Bail / Rietveld)", g, grow=True, name="lebail"), 1)
        pl.addWidget(self.stack, 1)

        # overlay curves in the pattern
        self.curve_calc = pg.PlotDataItem(pen=pg.mkPen((220, 30, 30), width=1.3))
        self.curve_fbg = pg.PlotDataItem(pen=pg.mkPen((30, 150, 60), width=1, style=Qt.DashLine))
        for c in (self.curve_calc, self.curve_fbg):
            c.setZValue(11)
            self.win.p1.addItem(c, ignoreBounds=True)

        self.ed_dir.editingFinished.connect(self.reload_profiles)
        self.cmb_prof.currentIndexChanged.connect(lambda *_: self.update_active())
        self.btn_cal.clicked.connect(self._choose_standard)
        self.btn_shown.clicked.connect(self._use_shown)
        self.btn_view.clicked.connect(self._range_from_view)
        self.btn_fit.clicked.connect(self.fit_frame)
        self.chk_overlay.toggled.connect(lambda *_: self.show_overlay())
        self.fitview = FitView(self.win)
        self.btn_view_fit.clicked.connect(self.open_fit_view)

        if self.engine is None:
            msg = ("rietx not found: run install_refine.bat (needs Python ≥ 3.11). "
                   "Profiles can be viewed; calibration and fits are disabled.")
            for w in (self.btn_cal, self.btn_fit):
                w.setEnabled(False)
                w.setToolTip(msg)
            self.lbl_job.setText(msg)
            self.lbl_job.setStyleSheet("color:#a60")

    # ------------------------------------------------------------------ settings
    def _restore(self):
        s = self.win.settings
        self.ed_dir.setText(s.value("ref_profile_dir", refine.DEFAULT_PROFILE_DIR, str))
        self.cmb_std.setCurrentText(s.value("ref_standard", "CeO2", str))
        try:
            self.extra_paths = [p for p in json.loads(s.value("ref_extra", "[]", str)) if os.path.isfile(p)]
        except Exception:
            self.extra_paths = []
        self._wanted_profile = s.value("ref_profile", AUTO, str)
        try:
            self._fit_state = json.loads(s.value("ref_phases", '["Pt", "Ir"]', str))
        except Exception:
            self._fit_state = ["Pt", "Ir"]
        self.spin_q0.setValue(float(s.value("ref_q0", 1.0)))
        self.spin_q1.setValue(float(s.value("ref_q1", 10.0)))
        self.spin_med.setValue(int(s.value("ref_median", 0)))
        try:
            opts = json.loads(s.value("ref_options", "{}", str))
        except Exception:
            opts = {}
        if not opts and not s.value("ref_size", True, bool):  # settings of ≤ 0.13: size off
            opts = dict(size="fix")
        self.set_options(opts)
        self.chk_autoview.setChecked(s.value("ref_autoview", True, bool))
        self.chk_overlay.setChecked(s.value("ref_overlay", True, bool))
        self.stack.restore()
        self.reload_profiles()

    def save_settings(self):
        s = self.win.settings
        s.setValue("ref_profile_dir", self.ed_dir.text())
        s.setValue("ref_standard", self.cmb_std.currentText())
        s.setValue("ref_extra", json.dumps(self.extra_paths))
        s.setValue("ref_profile", self.cmb_prof.currentData() or AUTO)
        s.setValue("ref_phases", json.dumps(self.fit_phases()))
        s.setValue("ref_q0", self.spin_q0.value())
        s.setValue("ref_q1", self.spin_q1.value())
        s.setValue("ref_median", self.spin_med.value())
        s.setValue("ref_options", json.dumps(self.options()))
        s.setValue("ref_autoview", self.chk_autoview.isChecked())
        self.fitview.save_settings()
        s.setValue("ref_overlay", self.chk_overlay.isChecked())
        self.stack.save()

    def shutdown(self):
        if self.proc is not None:
            self.proc.kill()
            self.proc.waitForFinished(2000)

    # ------------------------------------------------------------------ options
    def options(self) -> dict:
        """Fit options for the job (refine.FIT_DEFAULTS keys)."""
        o = {k: cb.currentText() for k, cb in self.opt.items()}
        o["method"] = "rietveld" if o["method"] == "Rietveld" else "lebail"
        o["bg"] = self.cmb_bg.currentText() if self.cmb_bg.currentText() == "auto" else "n"
        o["bg_terms"] = self.spin_bg.value()
        o["seed_bg"] = self.chk_seed.isChecked()
        return o

    def set_options(self, opts: dict):
        o = dict(refine.FIT_DEFAULTS, **(opts or {}))
        for k, cb in self.opt.items():
            v = {"lebail": "Le Bail", "rietveld": "Rietveld"}.get(o.get(k), o.get(k)) if k == "method" else o.get(k)
            i = cb.findText(str(v))
            cb.setCurrentIndex(max(i, 0))
        self._method_enable()
        self.cmb_bg.setCurrentText("auto" if o.get("bg", "auto") == "auto" else "set")
        self.spin_bg.setValue(int(o.get("bg_terms", 8)))
        self.chk_seed.setChecked(bool(o.get("seed_bg", True)))
        self._bg_enable()

    def _method_enable(self):
        riet = self.opt["method"].currentText() == "Rietveld"
        for k in ("biso", "texture"):
            self.opt[k].setEnabled(riet)
            self.opt_labels[k].setEnabled(riet)
        self.btn_fit.setText("Fit frame (Rietveld)" if riet else "Fit frame (Le Bail)")

    def _bg_enable(self):
        self.spin_bg.setEnabled(self.cmb_bg.currentText() != "auto")

    def open_fit_view(self):
        if self.fit is None:
            return
        self.fitview.set_result(self.fit)
        self.fitview.open()

    # ------------------------------------------------------------------ phases
    def set_phases(self, phases):
        """Called by the window whenever the reference phases are (re)loaded."""
        state = self.fit_phases() if self.fit_checks else self._fit_state
        try:
            ok = set(refine.refinable_phases(self.win.phases_path))
        except Exception:
            ok = set()
        while self.phase_grid.count():
            w = self.phase_grid.takeAt(0).widget()
            if w is not None:
                w.deleteLater()
        self.fit_checks = {}
        i = 0
        for p in phases:
            if p.name not in ok:
                continue  # sticks-only phases (e.g. turbostratic C) cannot be refined
            cb = QtWidgets.QCheckBox(p.name)
            cb.setChecked(p.name in state)
            cb.setStyleSheet(f"QCheckBox {{ color: {p.color}; font-weight: 600; }}")
            self.phase_grid.addWidget(cb, i // 2, i % 2)
            self.fit_checks[p.name] = cb
            i += 1

    def fit_phases(self) -> List[str]:
        return [n for n, c in self.fit_checks.items() if c.isChecked()]

    def _use_shown(self):
        shown = {p.name for p in self.win._enabled_phases()}
        for n, c in self.fit_checks.items():
            c.setChecked(n in shown)

    def _range_from_view(self):
        x0, x1 = self.win.vb1.viewRange()[0]
        self.spin_q0.setValue(max(x0, 0.0))
        self.spin_q1.setValue(x1)

    # ------------------------------------------------------------------ profiles
    def _browse_dir(self):
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Instrument profile folder", self.ed_dir.text())
        if d:
            self.ed_dir.setText(os.path.normpath(d))
            self.reload_profiles()

    def reload_profiles(self, select: Optional[str] = None):
        """Read the profile folder (a few small JSON files) and refill the choice box."""
        want = select or self.cmb_prof.currentData() or getattr(self, "_wanted_profile", AUTO)
        profs = refine.load_profiles([self.ed_dir.text().strip()], include_default=True)
        have = {os.path.normcase(os.path.abspath(p.path)) for p in profs}
        for path in self.extra_paths:
            if os.path.normcase(os.path.abspath(path)) not in have:
                try:
                    profs.append(refine.InstrumentProfile.load(path))
                except Exception:
                    pass
        self.profiles = profs
        self._shown_key = None
        self.cmb_prof.blockSignals(True)
        self.cmb_prof.clear()
        self.cmb_prof.addItem("Automatic (match mask, wavelength, distance)", AUTO)
        for p in profs:
            label = ("built-in default — " if p.is_default else "") + p.name
            self.cmb_prof.addItem(label, p.path)
            self.cmb_prof.setItemData(self.cmb_prof.count() - 1, p.describe(), Qt.ToolTipRole)
        idx = self.cmb_prof.findData(want)
        self.cmb_prof.setCurrentIndex(max(idx, 0))
        self.cmb_prof.blockSignals(False)
        self.update_active()

    def _frame_meta(self):
        """Header of the current frame (first frame's header with this frame's mask)."""
        sc = self.win.scan
        if sc is None:
            return None, 0.0
        meta = dict(sc.meta or {})
        f = self.win.frame
        if f < len(sc.masks) and sc.masks[f]:
            meta["mask_file"] = sc.masks[f]
        return meta, sc.source.mtime

    def update_active(self):
        """Pick the profile for the current frame, show its parameters and the match flag."""
        meta, when = self._frame_meta()
        sel = self.cmb_prof.currentData() or AUTO
        manual = sel != AUTO
        if manual:
            self.active = next((p for p in self.profiles if p.path == sel), None)
            self.active_why = refine.mismatch(self.active, meta) if (self.active and meta) else []
            self.active_note = "chosen by hand"
        elif meta is not None:
            self.active, self.active_note = refine.select_profile(self.profiles, meta, when)
            self.active_why = refine.mismatch(self.active, meta) if self.active else []
        else:
            self.active, self.active_note, self.active_why = None, "no scan open", []
        key = (self.active.path if self.active else None, tuple(self.active_why), self.active_note,
               manual, meta is None)
        if key == self._shown_key:
            return
        self._shown_key = key
        self._show_instrument()
        self._show_flag(meta, manual)

    def _show_flag(self, meta, manual):
        p = self.active
        lab = self.win.lbl_inst
        if p is None:
            self.lbl_match.setText(self.active_note)
            lab.setText("")
            return
        std = "default" if p.is_default else (p.standard.split()[0] if p.standard else "standard")
        if meta is None:
            txt, style = f"Instrument: {p.name}", "color:#333"
            short = ""
        elif self.active_why:
            scan_mask = scanio.mask_basename(scanio.mask_from_meta(meta)) or "?"
            txt = (f"⚠ The {std} calibration does not match this scan: {'; '.join(self.active_why)}. "
                   f"The mask (and λ, distance) of the standard and of the scans should be the same; "
                   f"peak widths and sizes are then only approximate.")
            style = BAD_STYLE
            short = f"⚠ {std} mask/setup ≠ scan" if any(w.startswith("mask") for w in self.active_why) \
                else f"⚠ {std} setup ≠ scan"
            lab.setToolTip(f"Instrument profile {p.name}\nscan mask: {scan_mask}\n" + "\n".join(self.active_why))
        else:
            txt = f"✔ {std} calibration matches this scan (mask, wavelength, distance)."
            style = OK_STYLE
            short = f"✔ {std} matches"
            lab.setToolTip(f"Instrument profile {p.name}\nmask {scanio.mask_basename(p.mask)}")
        if not manual and meta is not None:
            txt += f"\nAutomatic choice: {self.active_note}"
        self.lbl_match.setText(txt)
        self.lbl_match.setStyleSheet(style)
        lab.setText(f"instrument: {short}" if short else "")
        lab.setStyleSheet(style)

    def _show_instrument(self):
        p = self.active
        if p is None:
            self.txt_inst.setPlainText("no instrument profile")
            return
        w = p.widths
        lines = [p.name + ("   [built-in default]" if p.is_default else ""),
                 f"standard   {p.standard or '?'}",
                 f"file       {p.source_file or '?'}",
                 f"profile    {p.path}",
                 f"λ          {p.wavelength_A:.5f} Å   ({p.energy_keV:.2f} keV)",
                 f"distance   {p.distance_m * 1e3:.1f} mm" if p.distance_m else "distance   ?",
                 f"mask       {scanio.mask_basename(p.mask) or '?'}",
                 f"measured   {p.valid_from or '?'}",
                 f"q range    {p.q_range[0]:g}–{p.q_range[1]:g} Å⁻¹    Rwp {p.rwp:.4f}" if p.rwp is not None
                 else f"q range    {p.q_range[0]:g}–{p.q_range[1]:g} Å⁻¹",
                 "TCHZ (2θ, deg):  ΓG² = U tan²θ + V tanθ + W,  ΓL = X/cosθ + Y tanθ",
                 f"  U {w.get('u', 0):+.5g}   V {w.get('v', 0):+.5g}   W {w.get('w', 0):+.5g}",
                 f"  X {w.get('x', 0):+.5g}   Y {w.get('y', 0):+.5g}   zero {w.get('zero', 0):+.5g}°"]
        try:
            fq = refine.fwhm_q(w, np.array(FWHM_AT_Q), p.wavelength_A)
            lines.append("instrument FWHM  " + "   ".join(f"q {q:g}: {v:.4f}" for q, v in zip(FWHM_AT_Q, fq)) + " Å⁻¹")
        except Exception:
            pass
        if p.notes:
            lines.append(p.notes)
        self.txt_inst.setPlainText("\n".join(lines))

    def _choose_standard(self):
        start = self.win.settings.value("ref_last_std_dir", self.win.ed_folder.text().split(";")[0], str)
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Integrated standard pattern (or a saved profile)", start,
            "Standard pattern (*.xye *.xy *.dat);;Instrument profile (*.json);;All files (*)")
        if not path:
            return
        path = os.path.normpath(path)
        self.win.settings.setValue("ref_last_std_dir", os.path.dirname(path))
        if path.lower().endswith(".json"):
            try:
                refine.InstrumentProfile.load(path)
            except Exception as e:
                QtWidgets.QMessageBox.warning(self, "Instrument profile", f"Not an instrument profile:\n{e}")
                return
            if path not in self.extra_paths:
                self.extra_paths.append(path)
            self.reload_profiles(select=path)
            return
        same = [p for p in self.profiles if not p.is_default and p.source_file
                and os.path.normcase(os.path.abspath(p.source_file)) == os.path.normcase(os.path.abspath(path))]
        if same:
            r = QtWidgets.QMessageBox.question(
                self, "Calibration exists",
                f"{os.path.basename(path)} was already calibrated:\n{same[0].name}\n\n"
                "Yes: use that calibration.   No: calibrate again.",
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No | QtWidgets.QMessageBox.Cancel)
            if r == QtWidgets.QMessageBox.Cancel:
                return
            if r == QtWidgets.QMessageBox.Yes:
                self.reload_profiles(select=same[0].path)
                return
        out_dir = self.ed_dir.text().strip() or refine.DEFAULT_PROFILE_DIR
        self._start_job(dict(kind="calibrate", path=path, standard=self.cmb_std.currentText(),
                             out_dir=out_dir, plot=True),
                        f"Calibrating on {os.path.basename(path)} ({self.cmb_std.currentText()}) …")

    # ------------------------------------------------------------------ fitting
    def fit_frame(self):
        sc = self.win.scan
        if sc is None:
            return
        names = self.fit_phases()
        if not names:
            self.lbl_job.setText("Tick at least one phase to fit.")
            return
        if self.active is None:
            self.lbl_job.setText("No instrument profile.")
            return
        q0, q1 = self.spin_q0.value(), self.spin_q1.value()
        if q1 <= q0:
            self.lbl_job.setText("q range: max must be above min.")
            return
        f = self.win.frame
        meta, when = self._frame_meta()
        meta = {k: v for k, v in meta.items() if isinstance(v, (str, int, float))}
        lo, hi = self.win.avg_range()  # fit the averaged frame when averaging is set
        with np.errstate(all="ignore"), warnings.catch_warnings():  # masked bins are NaN in every frame
            warnings.simplefilter("ignore", RuntimeWarning)
            I = np.nan_to_num(np.nanmean(np.asarray(sc.I[lo:hi + 1], float), axis=0), nan=0.0)
            sig = None
            if sc.sigma is not None:
                s2 = np.asarray(sc.sigma[lo:hi + 1], float) ** 2
                sig = np.nan_to_num(np.sqrt(np.nansum(s2, axis=0)) / (hi - lo + 1), nan=0.0)
        manual = (self.cmb_prof.currentData() or AUTO) != AUTO
        job = dict(kind="lebail", q=np.asarray(sc.q, float).tolist(), I=I.tolist(),
                   sigma=None if sig is None else sig.tolist(), meta=meta, when=when,
                   phases=names, phases_path=self.win.phases_path,
                   profile_path=self.active.path if manual else None,
                   profile_dirs=[self.ed_dir.text().strip() or refine.DEFAULT_PROFILE_DIR],
                   q_range=[q0, q1], median=self.spin_med.value(), options=self.options())
        self._job_ctx = dict(key=sc.key, frame=f, lo=lo, hi=hi, frame_idx=int(sc.frame_idx[f]), phase_names=names,
                             q_range=(q0, q1),
                             median=self.spin_med.value())
        interlog.action("le bail start", sc.key, f"frame {f}", f"frames {lo}-{hi}", ",".join(names),
                        f"q {q0:g}-{q1:g}", json.dumps(self.options()))
        avg = f" (average of frames {lo}–{hi})" if hi > lo else ""
        self._start_job(job, f"Fitting {sc.key} frame {f}{avg} with {', '.join(names)} …")

    # ------------------------------------------------------------------ process
    def _start_job(self, job, text):
        if self.engine is None:
            return
        if self.proc is not None:
            self.lbl_job.setText("Busy: wait for the running job.")
            return
        self.job_kind = job["kind"]
        self.job_t0 = time.time()
        pr = QtCore.QProcess(self)
        env = QtCore.QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONIOENCODING", "utf-8")
        pr.setProcessEnvironment(env)
        pr.setWorkingDirectory(os.path.dirname(refine.PKG_DIR))
        pr.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        pr.finished.connect(self._job_finished)
        pr.errorOccurred.connect(self._job_error)
        self.proc = pr
        self._payload = json.dumps(job).encode("utf-8")
        pr.started.connect(self._job_started)
        self._timeout = QtCore.QTimer(self, singleShot=True)
        self._timeout.timeout.connect(self._job_timeout)
        self._timeout.start(JOB_TIMEOUT_S * 1000)
        self.btn_fit.setEnabled(False)
        self.btn_cal.setEnabled(False)
        self.lbl_job.setText(text)
        self.lbl_job.setStyleSheet("color:#333")
        pr.start(self.engine, ["-m", "xrdlive.refine", "job"])

    def _job_started(self):
        self.proc.write(self._payload)
        self.proc.closeWriteChannel()

    def _job_timeout(self):
        if self.proc is not None:
            self.proc.kill()
            self.lbl_job.setText(f"Stopped: no result after {JOB_TIMEOUT_S} s.")

    def _job_error(self, err):
        if err == QtCore.QProcess.FailedToStart:
            self._finish_job(None, f"Could not start {self.engine}")

    def _job_finished(self, *_):
        if self.proc is None:
            return
        out = bytes(self.proc.readAll()).decode("utf-8", "replace")
        res = None
        for line in out.splitlines():
            if line.startswith(refine.RESULT_TAG):
                try:
                    res = json.loads(line[len(refine.RESULT_TAG):])
                except Exception:
                    pass
        self._finish_job(res, out[-1500:] if res is None else "")

    def _finish_job(self, res, tail):
        if self._timeout is not None:
            self._timeout.stop()
        if self.proc is not None:
            self.proc.deleteLater()
        self.proc = None
        self.btn_fit.setEnabled(True)
        self.btn_cal.setEnabled(True)
        dt = time.time() - self.job_t0
        if res is None or not res.get("ok"):
            err = (res or {}).get("error") or "no result"
            self.lbl_job.setText(f"Failed after {dt:.1f} s: {err}")
            interlog.action("refinement failed", err, (res or {}).get("traceback") or tail or "")
            self.lbl_job.setStyleSheet(BAD_STYLE)
            detail = (res or {}).get("traceback") or tail
            if detail:
                self.lbl_job.setToolTip(detail)
            return
        self.lbl_job.setToolTip("")
        if res["kind"] == "calibrate":
            interlog.action("calibrated", res.get("profile_path", ""), res.get("status", ""),
                            f"Rwp {res.get('rwp', float('nan')):.4f}", res.get("notes", "") or "")
            self.lbl_job.setText(f"Calibrated: {res['status']}, Rwp {res['rwp']:.4f} ({dt:.1f} s)"
                                 + (f" — {res['notes']}" if res.get("notes") else "")
                                 + (f"\nplot: {res['plot']}" if res.get("plot") else ""))
            self.lbl_job.setStyleSheet(BAD_STYLE if res.get("notes") else OK_STYLE)
            d = os.path.dirname(res["profile_path"])
            if os.path.normcase(os.path.abspath(d)) != os.path.normcase(os.path.abspath(self.ed_dir.text().strip() or ".")):
                self.extra_paths.append(res["profile_path"])
            self.reload_profiles(select=res["profile_path"])
        else:
            res.update(self._job_ctx)
            self.fit = res
            nb = sum(1 for c in res.get("checks") or [] if c[0] == "bad")
            nw = sum(1 for c in res.get("checks") or [] if c[0] == "warn")
            meth = "Rietveld" if res.get("method") == "rietveld" else "Le Bail"
            self.lbl_job.setText(f"{meth} fit of frame {res['frame']}: Rwp {res['rwp']:.4f} ({dt:.1f} s)"
                                 + (f" — {nb} problem(s)" if nb else "") + (f", {nw} warning(s)" if nw else "")
                                 + ("" if nb or nw else " — no problem found"))
            interlog.action(f"{meth.lower()} fit", res.get("key", ""), f"frame {res.get('frame')}", res.get("status", ""),
                            f"Rwp {res['rwp']:.4f}", f"profile {res.get('profile_name', '')}",
                            "; ".join(f"{n}: " + ", ".join(f"{k}={v}" for k, v in d.items()
                                                           if isinstance(v, (int, float, str)))
                                      for n, d in (res.get("phases") or {}).items()))
            self.lbl_job.setStyleSheet(BAD_STYLE if nb else ("color:#b36b00; font-weight:600" if nw else OK_STYLE))
            self._show_fit_text()
            self.show_overlay()
            self.btn_view_fit.setEnabled(True)
            if self.chk_autoview.isChecked() or self.fitview.isVisible():
                self.fitview.set_result(res)
                if self.chk_autoview.isChecked():
                    self.fitview.open()

    def _show_fit_text(self):
        r = self.fit
        e = html.escape
        avg = f", average of frames {r['lo']}–{r['hi']}" if r.get("hi", 0) > r.get("lo", 0) else ""
        rows = [f"<b>{e(r['key'])}</b> frame {r['frame']} (#{r['frame_idx']:04d}){avg}, "
                f"q {r['q_range'][0]:g}–{r['q_range'][1]:g} Å⁻¹"
                + (f", median {r['median']}" if r['median'] else ""),
                f"{'Rietveld' if r.get('method') == 'rietveld' else 'Le Bail'}: {e(r['status'])}, "
                f"Rwp {r['rwp']:.4f}, {r['seconds']:.1f} s",
                f"instrument: {e(r['profile_name'])}"
                + (f" <span style='color:#c00'>⚠ {e('; '.join(r['mismatch']))}</span>" if r.get("mismatch") else "")]
        rows.append("<table cellspacing=0 cellpadding=2>"
                    "<tr><th align=left>phase</th><th align=left>a (Å)</th><th align=left>c (Å)</th>"
                    "<th align=left>size</th><th align=left>strain</th><th align=left>wt %</th></tr>")
        for n, d in r["phases"].items():
            def cell(v):
                if not v or v[0] is None:
                    return ""
                return f"{v[0]:.5f}±{(v[1] or 0):.5f}"
            c = cell(d.get("c")) if d.get("c") and d.get("a") and abs(d["c"][0] - d["a"][0]) > 1e-9 else ""
            size = f"{d['size_nm']:.1f} nm" if d.get("size_nm") else "—"
            strain = f"{d['strain_pct']:.3f} %" if d.get("strain_pct") is not None else "—"
            wf = d.get("wf")
            wft = (f"{100 * wf[0]:.1f}" + (f"±{100 * wf[1]:.1f}" if wf[1] else "")) if wf else "—"
            col = "#c00" if not d.get("reliable", True) else "#000"
            rows.append(f"<tr style='color:{col}'><td>{e(n)}</td><td>{cell(d.get('a'))}</td><td>{c}</td>"
                        f"<td>{size}</td><td>{strain}</td><td>{wft}</td></tr>")
            if d.get("flags"):
                rows.append(f"<tr style='color:#c00'><td></td><td colspan=5>UNRELIABLE: {e('; '.join(d['flags']))}</td></tr>")
        rows.append("</table>")
        icons = {"ok": ("✔", "#11772d"), "warn": ("⚠", "#b36b00"), "bad": ("✖", "#c00")}
        checks = [f"<span style='color:{icons[lv][1]}'>{icons[lv][0]} {e(t)}</span>"
                  for lv, t in (r.get("checks") or []) if lv in icons]
        if r.get("choice"):
            checks.append(f"model: {e(r['choice'])}; background: {e(r.get('background_note') or '')}")
        self.txt_fit.setHtml("<br>".join(rows[:3]) + "".join(rows[3:]) + "<br>".join(checks))

    # ------------------------------------------------------------------ overlay
    def show_overlay(self):
        """Draw the last fit over the pattern when its frame is shown without background subtraction
        (any normalization: the fit is divided by the same factor as the pattern)."""
        w, r = self.win, self.fit
        ok = (r is not None and self.chk_overlay.isChecked() and w.scan is not None and w.P is not None
              and r["key"] == w.scan.key and r["frame"] == w.frame and not w.bg_on()
              and (r.get("lo", r["frame"]), r.get("hi", r["frame"])) == w.avg_range())
        if not ok:
            self.curve_calc.setData([], [])
            self.curve_fbg.setData([], [])
            return
        q = np.array(r["q"], float)
        calc = np.array([np.nan if v is None else v for v in r["y_calc"]], float)
        bg = np.array([np.nan if v is None else v for v in r["y_bg"]], float)
        m = w.norm_factor_of(w.scan.q, w.current_raw())
        with np.errstate(all="ignore"):
            calc, bg = calc / m, bg / m
        self.curve_calc.setData(q, w._y(calc))
        self.curve_fbg.setData(q, w._y(bg))
