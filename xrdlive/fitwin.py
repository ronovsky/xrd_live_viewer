"""Peak-fit analysis window: one Gaussian on a linear background in a chosen q range, fitted to
pinned frames and/or chosen frames of many scans (also automatically for every new scan), with
FWHM, amplitude (or area) and centre plotted against the scan number.

Scan fits use the same machinery as pins (compare.FrameFetcher): frames of the open scan come from
memory, others are read in the backend thread, and windows of a running scan are completed as it
grows. Fitting itself is fast (numpy LM on the points of the range) and runs in the GUI thread.
"""
from __future__ import annotations

import json
import os
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import interlog
from .compare import PALETTE, FrameFetcher, Pinned, parse_frames, scan_filter, scan_no
from .peakfit import PeakFit, fit_gaussian
from .seriesfilter import SampleChoice, SeriesFilter, leave_out_menu
from .widgets import SORT_ROLE, SortTableItem, adjustable_columns, fit_columns, save_columns, thick_edges

MAX_TARGETS = 3000
FIT_ON = ("raw intensity (averaged frames)", "as displayed (background, normalization)")
TOP = ("Amplitude", "Area")
COLS = ["Scan", "No.", "Frames", "From", "Centre (Å⁻¹)", "± centre", "FWHM (Å⁻¹)", "± FWHM",
        "Amplitude", "± amplitude", "Area", "± area", "χ²ᵣ", "Status"]


def _num(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


class FitWindow(QtWidgets.QWidget, FrameFetcher):
    """Separate window (kept alive while hidden, so automatic fits continue)."""

    def __init__(self, win):
        super().__init__(win, Qt.Window)
        self.win = win
        self.pins: List[Pinned] = []          # scan-fit targets (not drawn in the pattern)
        self._cache: Dict[int, tuple] = {}    # target id -> (signature, PeakFit)
        self._rows_sig = None
        self._rows: List[tuple] = []          # (Pinned, source, PeakFit)
        self._sync = False
        s = win.settings
        self.setWindowTitle("Peak fit — FWHM and amplitude vs scan")
        try:
            self.auto = json.loads(s.value("fit_auto", "{}", str))
        except Exception:
            self.auto = {}
        self.auto = dict(dict(on=False, frames="", minus=0, plus=0), **self.auto)

        # ---------------------------------------------------------- controls
        ctl = QtWidgets.QWidget()
        cl = QtWidgets.QVBoxLayout(ctl)
        cl.setContentsMargins(0, 0, 0, 0)

        g = QtWidgets.QGroupBox("Peak")
        gl = QtWidgets.QGridLayout(g)
        self.spin_q0 = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=60.0, decimals=4, singleStep=0.005,
                                                value=float(s.value("fit_q0", 2.0)), suffix=" Å⁻¹")
        self.spin_q1 = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=60.0, decimals=4, singleStep=0.005,
                                                value=float(s.value("fit_q1", 2.2)), suffix=" Å⁻¹")
        for sp in (self.spin_q0, self.spin_q1):
            sp.setToolTip("q range of the fit. Type it here or drag the orange region (or its edges) "
                          "in the pattern.")
            sp.setKeyboardTracking(False)
        self.btn_view = QtWidgets.QPushButton("= view")
        self.btn_view.setToolTip("Use the q range now visible in the pattern (zoom to the peak first)")
        self.btn_norm = QtWidgets.QPushButton("= norm. range")
        self.btn_norm.setToolTip("Copy the peak q range used for normalization / peak trace")
        self.spin_nend = QtWidgets.QSpinBox(minimum=1, maximum=200, value=int(s.value("fit_nend", 5)))
        self.spin_nend.setToolTip("The linear background goes through the mean of this many points at each "
                                  "end of the range (more points = less sensitive to noise)")
        self.cmb_on = QtWidgets.QComboBox()
        self.cmb_on.addItems(FIT_ON)
        self.cmb_on.setCurrentIndex(int(s.value("fit_mode", 0)))
        self.cmb_on.setToolTip("Raw: the (averaged) intensities as measured. As displayed: after the "
                               "background and normalization chosen in the main window (no log).")
        self.chk_cur = QtWidgets.QCheckBox("show the fit of the current frame in the pattern")
        self.chk_cur.setChecked(s.value("fit_cur", True, bool))
        self.lbl_cur = QtWidgets.QLabel("")
        self.lbl_cur.setWordWrap(True)
        self.lbl_cur.setTextInteractionFlags(Qt.TextSelectableByMouse)
        gl.addWidget(QtWidgets.QLabel("q range"), 0, 0)
        gl.addWidget(self.spin_q0, 0, 1)
        gl.addWidget(self.spin_q1, 0, 2)
        gl.addWidget(self.btn_view, 1, 1)
        gl.addWidget(self.btn_norm, 1, 2)
        gl.addWidget(QtWidgets.QLabel("background end points"), 2, 0, 1, 2)
        gl.addWidget(self.spin_nend, 2, 2)
        gl.addWidget(QtWidgets.QLabel("fit"), 3, 0)
        gl.addWidget(self.cmb_on, 3, 1, 1, 2)
        gl.addWidget(self.chk_cur, 4, 0, 1, 3)
        gl.addWidget(self.lbl_cur, 5, 0, 1, 3)
        cl.addWidget(g)

        g = QtWidgets.QGroupBox("Pinned frames")
        gl = QtWidgets.QVBoxLayout(g)
        self.chk_pins = QtWidgets.QCheckBox("fit all pinned frames (kept up to date)")
        self.chk_pins.setChecked(s.value("fit_pins", True, bool))
        self.chk_pins.setToolTip("Every frame in the comparison list is fitted; new pins (also the "
                                 "automatic pins of new scans) are fitted as their data arrive")
        gl.addWidget(self.chk_pins)
        cl.addWidget(g)

        g = QtWidgets.QGroupBox("Frames of many scans")
        gl = QtWidgets.QGridLayout(g)
        self.ed_frames = QtWidgets.QLineEdit(s.value("fit_frames", "", str))
        self.ed_frames.setPlaceholderText("frames, e.g. 15 or 0, 50, -1")
        self.ed_frames.setToolTip("Frame positions as on the slider (0 = first, -1 = last); a-b:step for a "
                                  "series. Each is averaged with the window −/+ next to it.")
        self.spin_m = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="−", value=int(s.value("fit_m", 0)))
        self.spin_p = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="+", value=int(s.value("fit_p", 0)))
        self.btn_cur = QtWidgets.QPushButton("= current")
        self.btn_cur.setToolTip("Take the current frame and the averaging window of the frame slider")
        self.ed_scans = QtWidgets.QLineEdit(s.value("fit_scans", "", str))
        self.ed_scans.setPlaceholderText("scans, e.g. 101-120 (empty = all)")
        self.ed_scans.setToolTip("Scan numbers and ranges, or parts of the name, of the sample chosen above; "
                                 "empty = all its scans")
        self.cmb_sample = SampleChoice(win, "fit_sample")
        self.btn_fit = QtWidgets.QPushButton("Fit these scans")
        self.chk_auto = QtWidgets.QCheckBox("fit every new scan automatically (these frames)")
        self.chk_auto.setChecked(bool(self.auto.get("on")))
        self.chk_auto.setToolTip("When a new scan appears, fit the frames above in it (frames not measured "
                                 "yet are fitted as soon as they arrive)")
        self.btn_clear = QtWidgets.QPushButton("Clear scan fits")
        gl.addWidget(QtWidgets.QLabel("frames"), 0, 0)
        gl.addWidget(self.ed_frames, 0, 1, 1, 3)
        gl.addWidget(QtWidgets.QLabel("average"), 1, 0)
        gl.addWidget(self.spin_m, 1, 1)
        gl.addWidget(self.spin_p, 1, 2)
        gl.addWidget(self.btn_cur, 1, 3)
        gl.addWidget(QtWidgets.QLabel("sample"), 2, 0)
        gl.addWidget(self.cmb_sample, 2, 1, 1, 3)
        gl.addWidget(QtWidgets.QLabel("scans"), 3, 0)
        gl.addWidget(self.ed_scans, 3, 1, 1, 3)
        gl.addWidget(self.btn_fit, 4, 0, 1, 2)
        gl.addWidget(self.btn_clear, 4, 2, 1, 2)
        gl.addWidget(self.chk_auto, 5, 0, 1, 4)
        cl.addWidget(g)

        g = QtWidgets.QGroupBox("Plot")
        gl = QtWidgets.QGridLayout(g)
        self.cmb_top = QtWidgets.QComboBox()
        self.cmb_top.addItems(TOP)
        self.cmb_top.setCurrentIndex(int(s.value("fit_top", 0)))
        self.cmb_top.setToolTip("Amplitude = height of the Gaussian above the background; area = A·s·√(2π)")
        self.chk_centre = QtWidgets.QCheckBox("centre")
        self.chk_centre.setChecked(s.value("fit_centre", True, bool))
        self.chk_bad = QtWidgets.QCheckBox("also failed / insignificant fits")
        self.chk_bad.setChecked(s.value("fit_bad", False, bool))
        self.chk_bad.setToolTip("Plot fits whose status is not 'ok' too (hollow symbols)")
        self.btn_export = QtWidgets.QPushButton("Export table…")
        gl.addWidget(QtWidgets.QLabel("top plot"), 0, 0)
        gl.addWidget(self.cmb_top, 0, 1)
        gl.addWidget(self.chk_centre, 0, 2)
        gl.addWidget(self.chk_bad, 1, 0, 1, 3)
        gl.addWidget(self.btn_export, 2, 0, 1, 3)
        cl.addWidget(g)
        self.series_box = SeriesFilter(win, lambda: self._redraw())
        cl.addWidget(self.series_box)
        hint = QtWidgets.QLabel("Click a point or double-click a row to show that scan and frame.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#666")
        cl.addWidget(hint)
        cl.addStretch(1)

        # ---------------------------------------------------------- plots + table
        self.gw = pg.GraphicsLayoutWidget()
        self.gw.setBackground("w")
        self.pa = self.gw.addPlot(row=0, col=0)
        self.pf = self.gw.addPlot(row=1, col=0)
        self.pc = self.gw.addPlot(row=2, col=0)
        for p, lab in ((self.pa, "Amplitude"), (self.pf, "FWHM (Å⁻¹)"), (self.pc, "Centre (Å⁻¹)")):
            p.showGrid(x=True, y=True, alpha=0.25)
            p.setLabel("left", lab)
            p.getAxis("left").setWidth(70)
        self.pf.setXLink(self.pa)
        self.pc.setXLink(self.pa)
        self.pc.setLabel("bottom", "scan number")
        self.legend = self.pa.addLegend(offset=(-10, 5), labelTextSize="8pt")
        self.plot_items = []

        self.table = QtWidgets.QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setAlternatingRowColors(True)
        self.table.setWordWrap(False)
        self.table.verticalHeader().setDefaultSectionSize(22)
        self.table.setSortingEnabled(True)
        self.table.sortByColumn(1, Qt.AscendingOrder)
        self.table.setContextMenuPolicy(Qt.CustomContextMenu)
        self._cols_set = adjustable_columns(self.table, s, "fit_cols")

        right = QtWidgets.QSplitter(Qt.Vertical)
        right.addWidget(self.gw)
        right.addWidget(self.table)
        right.setStretchFactor(0, 3)
        right.setStretchFactor(1, 2)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(ctl)
        scroll.setMinimumWidth(330)
        self.split = QtWidgets.QSplitter(Qt.Horizontal)
        self.split.addWidget(scroll)
        self.split.addWidget(right)
        self.split.setStretchFactor(1, 1)
        self.split.setSizes([400, 800])
        self.split_v = right
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.addWidget(self.split)
        self.status = QtWidgets.QLabel("")
        lay.addWidget(self.status)
        self.resize(1200, 800)
        for k, w in (("fit_geom", None), ("fit_split", self.split), ("fit_split_v", self.split_v)):
            v = s.value(k)
            if v is not None:
                try:
                    (w.restoreState(v) if w is not None else self.restoreGeometry(v))
                except Exception:
                    pass

        # ---------------------------------------------------------- items in the main window
        self.region = pg.LinearRegionItem((self.spin_q0.value(), self.spin_q1.value()), orientation="vertical",
                                          brush=pg.mkBrush(255, 140, 0, 40), pen=pg.mkPen("#e07000", width=1.2))
        self.region.setZValue(-4)
        thick_edges(self.region, "#e07000")
        self.region.setToolTip("Peak-fit q range: drag it or its edges")
        self.region.setVisible(False)
        win.p1.addItem(self.region, ignoreBounds=True)
        self.curve_fit = pg.PlotDataItem(pen=pg.mkPen("#e07000", width=1.6))
        self.curve_bgl = pg.PlotDataItem(pen=pg.mkPen("#e07000", width=1.0, style=Qt.DashLine))
        for c in (self.curve_fit, self.curve_bgl):
            c.setZValue(12)
            win.p1.addItem(c, ignoreBounds=True)

        self._timer = QtCore.QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(60)
        self._timer.timeout.connect(self.update_all)

        # ---------------------------------------------------------- signals
        self.region.sigRegionChanged.connect(self._region_moved)
        self.region.sigRegionChangeFinished.connect(lambda *_: self.params_changed())
        self.spin_q0.valueChanged.connect(self._spins_changed)
        self.spin_q1.valueChanged.connect(self._spins_changed)
        self.btn_view.clicked.connect(self._from_view)
        self.btn_norm.clicked.connect(lambda: self.set_range(*win.pk_range()))
        self.spin_nend.valueChanged.connect(lambda *_: self.params_changed())
        self.cmb_on.currentIndexChanged.connect(lambda *_: self.params_changed())
        self.chk_cur.toggled.connect(lambda *_: self.update_current())
        self.chk_pins.toggled.connect(lambda *_: self.schedule())
        self.btn_cur.clicked.connect(self._take_current)
        self.btn_fit.clicked.connect(self.fit_scans_clicked)
        self.ed_scans.returnPressed.connect(self.fit_scans_clicked)
        self.chk_auto.toggled.connect(self._auto_toggled)
        self.ed_frames.editingFinished.connect(self._auto_store)
        self.spin_m.valueChanged.connect(lambda *_: self._auto_store())
        self.spin_p.valueChanged.connect(lambda *_: self._auto_store())
        self.btn_clear.clicked.connect(self.clear_scan_fits)
        self.cmb_top.currentIndexChanged.connect(lambda *_: self._redraw())
        self.chk_centre.toggled.connect(lambda *_: self._redraw())
        self.chk_bad.toggled.connect(lambda *_: self._redraw())
        self.btn_export.clicked.connect(self.export)
        self.table.itemDoubleClicked.connect(lambda it: self._goto_row(it.row()))
        self.table.customContextMenuRequested.connect(self._table_menu)

    # ------------------------------------------------------------------ settings / visibility
    def save_settings(self):
        s = self.win.settings
        self.cmb_sample.save()
        s.setValue("fit_q0", self.spin_q0.value())
        s.setValue("fit_q1", self.spin_q1.value())
        s.setValue("fit_nend", self.spin_nend.value())
        s.setValue("fit_mode", self.cmb_on.currentIndex())
        s.setValue("fit_cur", self.chk_cur.isChecked())
        s.setValue("fit_pins", self.chk_pins.isChecked())
        s.setValue("fit_frames", self.ed_frames.text())
        s.setValue("fit_m", self.spin_m.value())
        s.setValue("fit_p", self.spin_p.value())
        s.setValue("fit_scans", self.ed_scans.text())
        s.setValue("fit_top", self.cmb_top.currentIndex())
        s.setValue("fit_centre", self.chk_centre.isChecked())
        s.setValue("fit_bad", self.chk_bad.isChecked())
        s.setValue("fit_open", self.isVisible())
        s.setValue("fit_geom", self.saveGeometry())
        s.setValue("fit_split", self.split.saveState())
        s.setValue("fit_split_v", self.split_v.saveState())
        save_columns(self.table, s)
        self._auto_store()

    def open(self):
        self.show()
        self.raise_()
        self.activateWindow()

    def showEvent(self, ev):
        super().showEvent(ev)
        self.region.setVisible(True)
        self.update_current()
        self.schedule()

    def hideEvent(self, ev):
        super().hideEvent(ev)
        self.region.setVisible(False)
        self.update_current()

    # ------------------------------------------------------------------ q range
    def q_range(self):
        a, b = self.spin_q0.value(), self.spin_q1.value()
        return (a, b) if a <= b else (b, a)

    def set_range(self, a, b):
        self._sync = True
        self.spin_q0.setValue(min(a, b))
        self.spin_q1.setValue(max(a, b))
        self.region.setRegion((min(a, b), max(a, b)))
        self._sync = False
        self.params_changed()

    def _region_moved(self):
        if self._sync:
            return
        a, b = self.region.getRegion()
        self._sync = True
        self.spin_q0.setValue(a)
        self.spin_q1.setValue(b)
        self._sync = False
        self.update_current()

    def _spins_changed(self):
        if self._sync:
            return
        self._sync = True
        self.region.setRegion(self.q_range())
        self._sync = False
        self.params_changed()

    def _from_view(self):
        self.set_range(*self.win.vb1.viewRange()[0])

    def params_changed(self):
        self.update_current()
        self.schedule()

    def params_sig(self):
        w = self.win
        disp = self.cmb_on.currentIndex() == 1
        return (self.q_range(), self.spin_nend.value(), disp,
                (w.mode_key(), w.spin_bgwin.value()) if disp else None)

    # ------------------------------------------------------------------ fitting
    def _data(self, q, I, bgcache):
        if self.cmb_on.currentIndex() == 1:
            return self.win.process_pattern(q, I, bgcache)[0]
        return I

    def fit(self, q, I, bgcache=None) -> PeakFit:
        a, b = self.q_range()
        return fit_gaussian(q, self._data(q, I, {} if bgcache is None else bgcache), a, b, self.spin_nend.value())

    def update_current(self):
        """Fit the shown (averaged) frame and draw the fit in the pattern."""
        w = self.win
        on = self.isVisible() and self.chk_cur.isChecked() and w.scan is not None and w.P is not None
        if not on:
            self.curve_fit.setData([], [])
            self.curve_bgl.setData([], [])
            if self.isVisible():
                self.lbl_cur.setText("")
            return
        q = w.scan.q
        raw = w.current_raw()
        a, b = self.region.getRegion() if not self._sync else self.q_range()
        a, b = min(a, b), max(a, b)
        y = self._data(q, raw, {})
        r = fit_gaussian(q, y, a, b, self.spin_nend.value())
        lo, hi = w.avg_range()
        what = f"frame {w.frame}" + (f" (avg {lo}–{hi})" if hi > lo else "")
        self.lbl_cur.setText(f"<b>current {what}:</b> " + self._result_text(r))
        # draw in display units
        scale = 1.0
        if self.cmb_on.currentIndex() == 0:
            if w.bg_on():
                self.curve_fit.setData([], [])
                self.curve_bgl.setData([], [])
                self.lbl_cur.setText(self.lbl_cur.text() + "<br><i>(curve not drawn: the pattern shows the "
                                     "background-subtracted data, the fit uses raw intensity)</i>")
                return
            scale = w.norm_factor_of(q, raw)
            if not np.isfinite(scale) or scale == 0:
                scale = 1.0
        m = (q >= a) & (q <= b)
        x = q[m]
        if r.ok or np.isfinite(r.amp):
            self.curve_fit.setData(x, w._y(r.model(x) / scale))
        else:
            self.curve_fit.setData([], [])
        self.curve_bgl.setData(x, w._y(r.background(x) / scale)) if x.size else self.curve_bgl.setData([], [])

    @staticmethod
    def _result_text(r: PeakFit) -> str:
        if not np.isfinite(r.amp):
            return r.msg
        t = (f"centre {r.center:.4f} ± {r.d_center:.4f}, FWHM {r.fwhm:.4f} ± {r.d_fwhm:.4f} Å⁻¹, "
             f"amplitude {r.amp:.4g} ± {r.d_amp:.2g}")
        return t + ("" if r.ok else f"  — {r.msg}")

    def schedule(self):
        self._timer.start()

    def _targets(self):
        """(Pinned, source) for every frame set to fit; same scan/frames/window only once."""
        out, seen = [], set()
        if self.chk_pins.isChecked():
            for p in self.win.compare.pins:
                out.append((p, "pin"))
                seen.add((p.key, p.frame, p.minus, p.plus))
        for p in self.pins:
            if (p.key, p.frame, p.minus, p.plus) not in seen:
                out.append((p, "scan"))
        return out

    def update_all(self):
        """Refit what changed, then rebuild the table and plots if any result changed.
        Only while the window is shown (it is brought up to date when it opens)."""
        if not self.isVisible():
            return
        sig = self.params_sig()
        rows = []
        keep = {}
        for p, src in self._targets():
            if p.q is None:
                rows.append((p, src, PeakFit(False, p.error or ("loading…" if p.pending else "waiting for frames"))))
                continue
            key = (sig, p.lo, p.hi, p.n, id(p.I))
            c = self._cache.get(p.id)
            if c is None or c[0] != key:
                with np.errstate(all="ignore"):
                    c = (key, self.fit(p.q, p.I, p.bg))
                r = c[1]
                interlog.log("fits", p.key, f"frame {p.frame}", f"avg {p.lo}-{p.hi}", src,
                             f"q {self.q_range()[0]:.5f}-{self.q_range()[1]:.5f}", f"n_end {self.spin_nend.value()}",
                             FIT_ON[self.cmb_on.currentIndex()], r.msg,
                             f"centre {r.center:.6g}±{r.d_center:.2g}", f"fwhm {r.fwhm:.6g}±{r.d_fwhm:.2g}",
                             f"amp {r.amp:.6g}±{r.d_amp:.2g}", f"area {r.area:.6g}±{r.d_area:.2g}")
            keep[p.id] = c
            rows.append((p, src, c[1]))
        self._cache = keep
        rsig = tuple((p.id, src, id(r), p.q is not None, p.pending, p.error) for p, src, r in rows)
        if rsig == self._rows_sig:
            return
        self._rows_sig = rsig
        self._rows = rows
        self._fill_table()
        self._redraw()
        n_ok = sum(r.ok for _, _, r in rows)
        self.status.setText(f"{len(rows)} fitted frame sets, {n_ok} ok · q {self.q_range()[0]:.4f}–"
                            f"{self.q_range()[1]:.4f} Å⁻¹, background from {self.spin_nend.value()} end points")

    def _fill_table(self):
        t = self.table
        sb = t.verticalScrollBar().value()
        t.setSortingEnabled(False)
        t.setRowCount(len(self._rows))
        for i, (p, src, r) in enumerate(self._rows):
            no = scan_no(p.key)
            frames = f"{p.frame}" + (f" [{p.want_lo}–{p.want_hi}]" if p.averaged else "")
            if p.q is not None and not p.complete:
                frames += f" (have {p.lo}–{p.hi})"
            vals = [(p.key, None), (no, _num(no)), (frames, p.frame), (src, None)]
            for v, d in ((r.center, r.d_center), (r.fwhm, r.d_fwhm), (r.amp, r.d_amp), (r.area, r.d_area)):
                vals += [(f"{v:.5g}" if np.isfinite(v) else "", v), (f"{d:.2g}" if np.isfinite(d) else "", d)]
            vals += [(f"{r.redchi:.3g}" if np.isfinite(r.redchi) else "", r.redchi),
                     (r.msg if (p.q is None or p.complete) else r.msg + " (partial)", None)]
            for j, (txt, key) in enumerate(vals):
                it = SortTableItem(txt)
                if key is not None:
                    it.setData(SORT_ROLE, float(key))
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                if j == 0:
                    it.setData(Qt.UserRole, p.id)
                    it.setToolTip(p.key)
                if not r.ok:
                    it.setForeground(QtGui.QColor("#999"))
                t.setItem(i, j, it)
        t.setSortingEnabled(True)
        if self._rows and not self._cols_set:
            fit_columns(t)
            self._cols_set = True
        t.verticalScrollBar().setValue(sb)

    def _series(self):
        """Group the results into series by frame window (and by sample position / sample, see
        win.series_group): label -> list of (x, Pinned, PeakFit). Left-out scans are not in any."""
        groups: Dict[str, list] = {}
        for p, src, r in self._rows:
            if p.q is None or not np.isfinite(r.amp):
                continue
            if not r.ok and not self.chk_bad.isChecked():
                continue
            no = scan_no(p.key)
            if not no.isdigit():
                continue
            grp = self.win.series_group(p.key)
            if grp is None:
                continue
            lab = f"frame {p.frame}" + (f" (−{p.minus}/+{p.plus})" if p.averaged else "") + (f" · {grp}" if grp else "")
            groups.setdefault(lab, []).append((int(no), p, r))
        return groups

    def samples_changed(self):
        """Samples ticked in the scan list, positions or left-out scans changed (any window)."""
        self.series_box.refresh()
        self._redraw()

    def _redraw(self):
        for plot, it in self.plot_items:
            plot.removeItem(it)
        self.plot_items = []
        self.legend.clear()
        area = self.cmb_top.currentIndex() == 1
        self.pa.setLabel("left", TOP[self.cmb_top.currentIndex()])
        self.pc.setVisible(self.chk_centre.isChecked())
        self.pf.setLabel("bottom", "" if self.chk_centre.isChecked() else "scan number")
        for k, (lab, pts) in enumerate(sorted(self._series().items(), key=lambda kv: kv[0])):
            col = PALETTE[k % len(PALETTE)]
            pts.sort(key=lambda t: t[0])
            x = np.array([t[0] for t in pts], float)
            ok = np.array([t[2].ok for t in pts])
            data = [(t[1].key, t[1].frame) for t in pts]
            for plot, vals, errs in (
                    (self.pa, [t[2].area if area else t[2].amp for t in pts],
                     [t[2].d_area if area else t[2].d_amp for t in pts]),
                    (self.pf, [t[2].fwhm for t in pts], [t[2].d_fwhm for t in pts]),
                    (self.pc, [t[2].center for t in pts], [t[2].d_center for t in pts])):
                y = np.array(vals, float)
                e = np.nan_to_num(np.array(errs, float), nan=0.0)
                eb = pg.ErrorBarItem(x=x, y=y, height=2 * e, beam=0.25, pen=pg.mkPen(col, width=1))
                line = pg.PlotDataItem(x, y, pen=pg.mkPen(col, width=0.8))
                brushes = [pg.mkBrush(col) if o else pg.mkBrush(None) for o in ok]
                sc = pg.ScatterPlotItem(x=x, y=y, data=data, size=7, pen=pg.mkPen(col), brush=brushes,
                                        hoverable=True, tip=self._tip)
                sc.sigClicked.connect(self._point_clicked)
                for it in (line, eb, sc):
                    plot.addItem(it)
                    self.plot_items.append((plot, it))
                if plot is self.pa:
                    self.legend.addItem(sc, lab)

    @staticmethod
    def _tip(x, y, data):
        return f"{data[0]}\nframe {data[1]}\ny = {y:.5g}\n(click to show)"

    def _point_clicked(self, _plot, points, *ev):
        if len(points):
            key, frame = points[0].data()
            if ev and hasattr(ev[0], "button") and ev[0].button() == Qt.RightButton:
                leave_out_menu(self.win, key, self, QtGui.QCursor.pos())
                return
            self.goto(key, frame)

    # ------------------------------------------------------------------ scan fits
    def _new_target(self, key, frame, minus, plus, auto=False) -> Optional[Pinned]:
        if any(p.key == key and p.frame == frame and p.minus == minus and p.plus == plus for p in self.pins):
            return None
        if len(self.pins) >= MAX_TARGETS:
            return None
        p = Pinned(key, int(frame), "#000", int(minus), int(plus), auto)
        self.pins.append(p)
        return p

    def _take_current(self):
        w = self.win
        self.ed_frames.setText(str(w.frame))
        m, p = w.avg_window()
        self.spin_m.setValue(m)
        self.spin_p.setValue(p)
        self._auto_store()

    def fit_scans(self, frames_text: str, minus: int, plus: int, keys) -> int:
        new = []
        for k in sorted(keys):
            src = self.win.sources.get(k)
            if src is None or src.n_frames == 0:
                continue
            for f in parse_frames(frames_text, src.n_frames):
                p = self._new_target(k, f, minus, plus)
                if p is not None:
                    new.append(p)
        self._fill(new)
        self.schedule()
        return len(new)

    def fit_scans_clicked(self):
        # only the chosen sample (scan numbers restart in every sample)
        keys = [k for k in scan_filter(self.ed_scans.text(), self.win.sources) if self.cmb_sample.accepts(k)]
        if not self.ed_frames.text().strip():
            self.status.setText("Give the frames to fit (e.g. 15), or press '= current'")
            return
        try:
            n = self.fit_scans(self.ed_frames.text(), self.spin_m.value(), self.spin_p.value(), keys)
        except ValueError as e:
            self.status.setText(str(e))
            return
        self.status.setText(f"Fitting {n} new frame set(s) in {len(keys)} scan(s) of {self.cmb_sample.describe()}…")

    def _auto_store(self):
        a = self.auto
        a.update(on=self.chk_auto.isChecked(), frames=self.ed_frames.text().strip(),
                 minus=self.spin_m.value(), plus=self.spin_p.value())
        self.win.settings.setValue("fit_auto", json.dumps(a))

    def _auto_toggled(self, on):
        if on:
            try:
                ok = bool(parse_frames(self.ed_frames.text(), None))
            except ValueError as e:
                self.status.setText(str(e))
                ok = False
            if not ok:
                self.chk_auto.blockSignals(True)
                self.chk_auto.setChecked(False)
                self.chk_auto.blockSignals(False)
                if not self.status.text():
                    self.status.setText("Give frame numbers first (e.g. 15; -1 needs a finished scan)")
                return
        self._auto_store()

    def sources_changed(self, srcs: Dict, new_keys):
        self.complete_growing(srcs)
        new_keys = {k for k in new_keys if self.cmb_sample.accepts(k)}   # only the chosen sample's new scans
        a = self.auto
        if new_keys and a.get("on") and a.get("frames"):
            try:
                frames = parse_frames(a["frames"], None)
            except ValueError:
                return
            new = [p for k in sorted(new_keys, key=lambda k: srcs[k].mtime) for f in frames
                   if (p := self._new_target(k, f, int(a["minus"]), int(a["plus"]), auto=True)) is not None]
            self._fill(new)
            self.schedule()

    def clear_scan_fits(self):
        self.pins = []
        self.schedule()

    # FrameFetcher hooks
    def _target_changed(self, p):
        self.schedule()

    def _batch_done(self):
        self.schedule()

    # ------------------------------------------------------------------ table actions
    def _row_target(self, row) -> Optional[Pinned]:
        it = self.table.item(row, 0)
        if it is None:
            return None
        pid = it.data(Qt.UserRole)
        for p, _, _ in self._rows:
            if p.id == pid:
                return p
        return None

    def _goto_row(self, row):
        p = self._row_target(row)
        if p is not None:
            self.goto(p.key, p.frame)

    def goto(self, key, frame):
        w = self.win
        if w.scan is not None and w.scan.key == key:
            w.set_frame(frame)
        elif key in w.sources:
            w._pending_frame = (key, frame)
            w.open_scan(key)

    def _table_menu(self, pos):
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        it = self.table.itemAt(pos)
        if it is not None and it.row() not in rows:
            rows = [it.row()]
        menu = QtWidgets.QMenu(self)
        if rows:
            menu.addAction("Go to this frame", lambda: self._goto_row(rows[0]))
            tg = [self._row_target(r) for r in rows]
            ids = {p.id for p in tg if p is not None}
            if any(p.id in ids for p in self.pins):
                menu.addAction("Remove selected scan fits", lambda: self._remove_ids(ids))
        menu.addAction("Clear scan fits", self.clear_scan_fits)
        menu.addAction("Export table…", self.export)
        menu.exec(self.table.viewport().mapToGlobal(pos))

    def _remove_ids(self, ids):
        self.pins = [p for p in self.pins if p.id not in ids]
        self.schedule()

    def export(self):
        if not self._rows:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export peak fits", "peak_fits.tsv",
                                                        "Tab-separated (*.tsv *.txt)")
        if not path:
            return
        lo, hi = self.q_range()
        mode = FIT_ON[self.cmb_on.currentIndex()]
        if self.cmb_on.currentIndex() == 1:
            mode += f": {self.win.mode_text()}"
        head = ["scan", "scan_no", "frame", "avg_lo", "avg_hi", "n_frames", "from", "centre", "d_centre",
                "fwhm", "d_fwhm", "amplitude", "d_amplitude", "area", "d_area", "bg_slope", "bg_offset",
                "redchi", "status"]
        lines = [f"# xrdlive peak fit: Gaussian on a linear background through the mean of "
                 f"{self.spin_nend.value()} points at each end of q {lo:.5f}-{hi:.5f} 1/A; fitted: {mode}",
                 "# errors: 1 sigma from the covariance scaled by the reduced chi2 (background fixed)",
                 "\t".join(head)]
        for p, src, r in sorted(self._rows, key=lambda t: (scan_no(t[0].key), t[0].frame)):
            vals = [p.key, scan_no(p.key), p.frame, p.lo, p.hi, p.n, src, r.center, r.d_center, r.fwhm,
                    r.d_fwhm, r.amp, r.d_amp, r.area, r.d_area, r.slope, r.offset, r.redchi, r.msg]
            lines.append("\t".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in vals))
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        self.status.setText(f"Saved {len(self._rows)} rows to {os.path.basename(path)}")
        interlog.action("export peak fits", path, f"{len(self._rows)} rows")
