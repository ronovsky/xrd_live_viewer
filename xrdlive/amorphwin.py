"""Phase-character window: crystalline / nanocrystalline / amorphous along the open scan (a depth profile),
the components found across the scan with their best stick phases, and a detector check from the RAW
2D frames (Soller honeycomb, attenuation of the upper module rows, coverage, mask candidates,
spottiness and texture of the rings).

Both analyses run in a worker thread (the 2D one reads the RAW frames through the Bliss master);
results are kept per scan until the scan changes or grows.
"""
from __future__ import annotations

import csv
import os
import threading
import time
import traceback
from typing import Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt, QObject, Signal

from . import amorph, amorph2d, interlog
from .detview import raw_source

CLASS_COLORS = {"crystalline": "#1f77b4", "nanocrystalline": "#ff7f0e", "amorphous": "#2ca02c"}
PART_COLORS = {"sharp": "#1f77b4", "nano": "#ff7f0e", "halo": "#2ca02c", "smooth": "#d62728"}
COMP_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
               "#bcbd22", "#17becf", "#393b79", "#637939"]
ART_COLS = ["q from", "q to", "Kind", "From", "Counted", "Size", "Note"]
COMP_COLS = ["#", "Part", "Role", "Artefact share", "Peaks at", "Best match (score, q×)", "2nd", "Crystalline q 2–10", "Maxima (Å⁻¹)"]


class _Signals(QObject):
    done = Signal(str, object, object)     # kind, request id, result
    failed = Signal(str, object, str)
    progress = Signal(str, str)


def _run_in_thread(sig: _Signals, kind: str, rid, fn):
    def target():
        try:
            res = fn(lambda m: sig.progress.emit(kind, m))
            sig.done.emit(kind, rid, res)
        except Exception as e:  # noqa: BLE001 - shown in the window
            sig.failed.emit(kind, rid, f"{type(e).__name__}: {e}\n{traceback.format_exc(limit=3)}")
    t = threading.Thread(target=target, daemon=True, name=f"xrdlive-{kind}")
    t.start()
    return t


class AmorphWindow(QtWidgets.QWidget):
    def __init__(self, win):
        super().__init__(win, Qt.Window)
        self.win = win
        self.setWindowTitle("Phase character — crystalline / nanocrystalline / amorphous")
        s = win.settings
        self.res1: Optional[amorph.ScanResult] = None
        self.res2: Optional[amorph2d.CheckResult] = None
        self.sig1 = None          # (key, n_frames, settings) of res1
        self.sig2 = None
        self._busy = {"1d": None, "2d": None}
        self._rid = 0
        self._ctx2d = None        # data kept for on-demand frame statistics (binner, corr, T)
        self._xvals, self._xlabel = None, "frame"
        self.flags2d = None       # (artefact flags, ripple on res1.q or None) of the detector check
        self.sig = _Signals()
        self.sig.done.connect(self._done)
        self.sig.failed.connect(self._failed)
        self.sig.progress.connect(self._progress)

        # ---------------------------------------------------------- controls
        ctl = QtWidgets.QWidget()
        cl = QtWidgets.QVBoxLayout(ctl)
        cl.setContentsMargins(0, 0, 0, 0)

        g = QtWidgets.QGroupBox("1D: width split and components")
        gl = QtWidgets.QGridLayout(g)
        w0 = [float(x) for x in s.value("am_windows", list(amorph.DEFAULT_WINDOWS))]
        self.spin_w = []
        for j, (lab, tip) in enumerate((
                ("sharp | medium", "SNIP half-window between sharp (Bragg) and medium widths. Peaks narrower than about "
                                   "this go to 'sharp'."),
                ("medium | broad", "SNIP half-window between medium (nanocrystalline peaks, narrow halos) and broad "
                                   "(halos). Width alone cannot separate a 3 nm Pt peak (FWHM ≈ 0.19 Å⁻¹) from a narrow "
                                   "ionomer halo (≈ 0.35 Å⁻¹): the classes use the components for that."),
                ("broad | background", "SNIP half-window between broad halos and the smooth background (Compton, air, "
                                       "cell)."))):
            sp = QtWidgets.QDoubleSpinBox(minimum=0.005, maximum=5.0, decimals=3, singleStep=0.01, value=w0[j],
                                          suffix=" Å⁻¹")
            sp.setToolTip(tip)
            gl.addWidget(QtWidgets.QLabel(lab), j, 0)
            gl.addWidget(sp, j, 1)
            self.spin_w.append(sp)
        qr = [float(x) for x in s.value("am_qrange", list(amorph.DEFAULT_QRANGE))]
        self.spin_qa = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=50, decimals=2, value=qr[0], suffix=" Å⁻¹")
        self.spin_qb = QtWidgets.QDoubleSpinBox(minimum=0.1, maximum=50, decimals=2, value=qr[1], suffix=" Å⁻¹")
        for sp in (self.spin_qa, self.spin_qb):
            sp.setToolTip("q range of the shares (integrated intensity)")
        hb = QtWidgets.QHBoxLayout()
        hb.addWidget(self.spin_qa)
        hb.addWidget(self.spin_qb)
        gl.addWidget(QtWidgets.QLabel("q range"), 3, 0)
        gl.addLayout(hb, 3, 1)
        self.spin_ks = QtWidgets.QSpinBox(minimum=0, maximum=12, value=int(s.value("am_ks", 5)))
        self.spin_kb = QtWidgets.QSpinBox(minimum=0, maximum=12, value=int(s.value("am_kb", 5)))
        self.spin_ks.setToolTip("Number of components of the sharp part (NMF across the frames). Layers of the "
                                "same phase with different texture come out as separate components.")
        self.spin_kb.setToolTip("Number of components of the medium + broad part. Too few merges layers (e.g. the "
                                "catalyst layer into a carbon component).")
        hb = QtWidgets.QHBoxLayout()
        hb.addWidget(QtWidgets.QLabel("sharp"))
        hb.addWidget(self.spin_ks)
        hb.addWidget(QtWidgets.QLabel("broad"))
        hb.addWidget(self.spin_kb)
        gl.addWidget(QtWidgets.QLabel("components"), 4, 0)
        gl.addLayout(hb, 4, 1)
        self.spin_nano = QtWidgets.QDoubleSpinBox(minimum=0.3, maximum=0.99, decimals=2, singleStep=0.05,
                                                  value=float(s.value("am_nano", amorph.NANO_SCORE)))
        self.spin_nano.setToolTip("A broad component whose best crystalline phase (q 2–10 Å⁻¹) correlates at least this "
                                  "well is nanocrystalline; if that phase also has a sharp component, it is the base "
                                  "of those peaks (crystalline). Otherwise it is amorphous.")
        gl.addWidget(QtWidgets.QLabel("nano if match ≥"), 5, 0)
        gl.addWidget(self.spin_nano, 5, 1)
        self.btn_run = QtWidgets.QPushButton("Analyse scan")
        self.btn_run.setToolTip("Width split of every frame, components across the scan, classes per frame")
        self.btn_run.clicked.connect(self.run_1d)
        self.chk_auto = QtWidgets.QCheckBox("again when the scan changes or grows")
        self.chk_auto.setChecked(s.value("am_auto", False, bool))
        gl.addWidget(self.btn_run, 6, 0, 1, 2)
        gl.addWidget(self.chk_auto, 7, 0, 1, 2)
        cl.addWidget(g)

        g = QtWidgets.QGroupBox("2D: detector check (RAW frames)")
        gl = QtWidgets.QGridLayout(g)
        self.spin_nfr = QtWidgets.QSpinBox(minimum=3, maximum=40, value=int(s.value("am_nfr", 9)))
        self.spin_nfr.setToolTip("Frames read from the RAW file, spread over the scan (+ the current frame). More "
                                 "frames: a cleaner transmission map, longer run (≈ 1 s per frame).")
        self.spin_ref = QtWidgets.QSpinBox(minimum=1, maximum=4, value=int(s.value("am_ref", 1)))
        self.spin_ref.setToolTip("Reference: this many detector module rows, starting with the one holding the beam "
                                 "centre. Rows above are shadowed by the current collectors and end plates.")
        gl.addWidget(QtWidgets.QLabel("frames"), 0, 0)
        gl.addWidget(self.spin_nfr, 0, 1)
        gl.addWidget(QtWidgets.QLabel("reference rows"), 1, 0)
        gl.addWidget(self.spin_ref, 1, 1)
        self.ed_maskdir = QtWidgets.QLineEdit(s.value("am_maskdir", "", str))
        self.ed_maskdir.setPlaceholderText("mask folder (optional)")
        self.ed_maskdir.setToolTip("Where to look for the mask named in the header, besides calibration/ folders "
                                   "next to the data")
        gl.addWidget(self.ed_maskdir, 2, 0, 1, 2)
        self.btn_2d = QtWidgets.QPushButton("Detector check")
        self.btn_2d.setToolTip("Read RAW frames through the master file and check the detector and integration")
        self.btn_2d.clicked.connect(self.run_2d)
        self.btn_fstats = QtWidgets.QPushButton("Rings of current frame")
        self.btn_fstats.setToolTip("Spottiness and texture of the current frame's rings (uses the transmission map "
                                   "of the last detector check)")
        self.btn_fstats.clicked.connect(self.run_frame_stats)
        self.btn_savemask = QtWidgets.QPushButton("Save mask + candidates…")
        self.btn_savemask.setToolTip("Write the scan's mask plus the hot / cold pixel candidates as a new EDF mask")
        self.btn_savemask.clicked.connect(self.save_mask)
        gl.addWidget(self.btn_2d, 3, 0, 1, 2)
        gl.addWidget(self.btn_fstats, 4, 0, 1, 2)
        gl.addWidget(self.btn_savemask, 5, 0, 1, 2)
        cl.addWidget(g)

        self.btn_export = QtWidgets.QPushButton("Export CSV…")
        self.btn_export.clicked.connect(self.export)
        cl.addWidget(self.btn_export)
        self.lbl_status = QtWidgets.QLabel("")
        self.lbl_status.setWordWrap(True)
        self.lbl_status.setStyleSheet("color:#555")
        cl.addWidget(self.lbl_status)
        self.lbl_frame = QtWidgets.QLabel("")
        self.lbl_frame.setWordWrap(True)
        self.lbl_frame.setTextFormat(Qt.RichText)
        cl.addWidget(self.lbl_frame)
        cl.addStretch(1)
        ctl.setMaximumWidth(330)

        # ---------------------------------------------------------- plots
        self.tabs = QtWidgets.QTabWidget()
        # profile
        self.gw_prof = pg.GraphicsLayoutWidget()
        self.gw_prof.setBackground("w")
        self.p_cls = self.gw_prof.addPlot(row=0, col=0)
        self.p_cls.addLegend(offset=(5, 5))
        self.p_cls.setLabel("left", "share of ∫I")
        self.p_cmp = self.gw_prof.addPlot(row=1, col=0)
        self.p_cmp.addLegend(offset=(-5, 5), colCount=2)
        self.p_cmp.setLabel("left", "component amount")
        self.p_cmp.setXLink(self.p_cls)
        self.p_spot = self.gw_prof.addPlot(row=2, col=0)
        self.p_spot.addLegend(offset=(5, 5))
        self.p_spot.setLabel("left", "2D ring index")
        self.p_spot.setXLink(self.p_cls)
        self.gw_prof.ci.layout.setRowStretchFactor(0, 3)
        self.gw_prof.ci.layout.setRowStretchFactor(1, 3)
        self.gw_prof.ci.layout.setRowStretchFactor(2, 2)
        self.vlines = []
        for p in (self.p_cls, self.p_cmp, self.p_spot):
            ln = pg.InfiniteLine(angle=90, pen=pg.mkPen("#888", style=Qt.DashLine))
            p.addItem(ln)
            self.vlines.append(ln)
            p.showGrid(x=True, y=True, alpha=0.2)
        self.tabs.addTab(self.gw_prof, "Profile")
        # frame
        fw = QtWidgets.QWidget()
        fl = QtWidgets.QVBoxLayout(fw)
        fl.setContentsMargins(0, 0, 0, 0)
        self.chk_flog = QtWidgets.QCheckBox("log intensity")
        self.chk_flog.setChecked(True)
        self.chk_flog.toggled.connect(self._draw_frame)
        fl.addWidget(self.chk_flog)
        self.pw_frame = pg.PlotWidget(background="w")
        self.pw_frame.addLegend(offset=(5, 5))
        self.pw_frame.setLabel("bottom", "q (Å⁻¹)")
        fl.addWidget(self.pw_frame, 1)
        self.tabs.addTab(fw, "Frame")
        # components
        cw = QtWidgets.QSplitter(Qt.Vertical)
        self.pw_comp = pg.PlotWidget(background="w")
        self.pw_comp.setLabel("bottom", "q (Å⁻¹)")
        self.pw_comp.hideAxis("left")
        cw.addWidget(self.pw_comp)
        self.tbl = QtWidgets.QTableWidget(0, len(COMP_COLS))
        self.tbl.setHorizontalHeaderLabels(COMP_COLS)
        self.tbl.verticalHeader().setVisible(False)
        self.tbl.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.tbl.horizontalHeader().setStretchLastSection(True)
        cw.addWidget(self.tbl)
        cw.setStretchFactor(0, 3)
        cw.setStretchFactor(1, 2)
        self.tabs.addTab(cw, "Components")
        # artefacts
        aw = QtWidgets.QWidget()
        al = QtWidgets.QVBoxLayout(aw)
        al.setContentsMargins(0, 0, 0, 0)
        hb = QtWidgets.QHBoxLayout()
        self.chk_bands = QtWidgets.QCheckBox("mark in the main pattern and heatmap")
        self.chk_bands.setChecked(self.win.settings.value("am_bands", True, bool))
        self.chk_bands.setToolTip("Shade the suspected detector / mask / integration features in the main window "
                                  "(counted ones stronger, candidates faint)")
        self.chk_bands.toggled.connect(self._push_bands)
        self.chk_cand = QtWidgets.QCheckBox("show candidates")
        self.chk_cand.setChecked(self.win.settings.value("am_cand", False, bool))
        self.chk_cand.setToolTip("Also list / shade features that are only candidates (1D 'same in every frame' "
                                 "not confirmed by the detector check; imprint features, whose share is counted "
                                 "through the predicted ripple)")
        self.chk_cand.toggled.connect(self._draw_artefacts)
        hb.addWidget(self.chk_bands)
        hb.addWidget(self.chk_cand)
        hb.addStretch(1)
        al.addLayout(hb)
        self.lbl_art = QtWidgets.QLabel("")
        self.lbl_art.setWordWrap(True)
        self.lbl_art.setTextFormat(Qt.RichText)
        al.addWidget(self.lbl_art)
        self.tbl_art = QtWidgets.QTableWidget(0, len(ART_COLS))
        self.tbl_art.setHorizontalHeaderLabels(ART_COLS)
        self.tbl_art.verticalHeader().setVisible(False)
        self.tbl_art.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.tbl_art.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.tbl_art.horizontalHeader().setStretchLastSection(True)
        self.tbl_art.setToolTip("Double-click: zoom the main pattern there (and show the ring in the detector image)")
        self.tbl_art.cellDoubleClicked.connect(self._goto_artefact)
        al.addWidget(self.tbl_art, 1)
        self.tabs.addTab(aw, "Artefacts")
        # detector
        dw = QtWidgets.QSplitter(Qt.Horizontal)
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        self.lbl_det = QtWidgets.QLabel("Run the detector check.")
        self.lbl_det.setWordWrap(True)
        self.lbl_det.setTextFormat(Qt.RichText)
        ll.addWidget(self.lbl_det)
        self.gw_det = pg.GraphicsLayoutWidget()
        self.gw_det.setBackground("w")
        self.p_imp = self.gw_det.addPlot(row=0, col=0)
        self.p_imp.addLegend(offset=(5, 5))
        self.p_imp.setLabel("bottom", "q (Å⁻¹)")
        self.p_band = self.gw_det.addPlot(row=1, col=0)
        self.p_band.addLegend(offset=(5, 5))
        self.p_band.setLabel("bottom", "q (Å⁻¹)")
        self.p_band.setLabel("left", "T of module row")
        self.p_ring = self.gw_det.addPlot(row=2, col=0)
        self.p_ring.addLegend(offset=(5, 5))
        self.p_ring.setLabel("bottom", "q (Å⁻¹)")
        for p in (self.p_imp, self.p_band, self.p_ring):
            p.showGrid(x=True, y=True, alpha=0.2)
        self.p_band.setXLink(self.p_imp)
        self.p_ring.setXLink(self.p_imp)
        ll.addWidget(self.gw_det, 1)
        dw.addWidget(left)
        self.gw_T = pg.GraphicsLayoutWidget()
        self.gw_T.setBackground("w")
        self.p_T = self.gw_T.addPlot(title="transmission map T (pixel / reference ring median)")
        self.p_T.invertY(True)
        self.p_T.setAspectLocked(True)
        self.img_T = pg.ImageItem()
        self.p_T.addItem(self.img_T)
        self.bar_T = pg.ColorBarItem(values=(0, 1.5), colorMap=pg.colormap.get("viridis"))
        self.bar_T.setImageItem(self.img_T, insert_in=self.p_T)
        self.sc_hot = pg.ScatterPlotItem(size=3, pen=None, brush=pg.mkBrush("#ff00ff"))
        self.p_T.addItem(self.sc_hot)
        dw.addWidget(self.gw_T)
        dw.setStretchFactor(0, 3)
        dw.setStretchFactor(1, 2)
        self.tabs.addTab(dw, "Detector (2D)")

        lay = QtWidgets.QHBoxLayout(self)
        lay.addWidget(ctl)
        lay.addWidget(self.tabs, 1)
        geo = s.value("am_geometry")
        if geo is not None:
            self.restoreGeometry(geo)
        else:
            self.resize(1300, 850)
        self._update_buttons()

    # ------------------------------------------------------------------ plumbing
    def save_settings(self):
        s = self.win.settings
        s.setValue("am_windows", [sp.value() for sp in self.spin_w])
        s.setValue("am_qrange", [self.spin_qa.value(), self.spin_qb.value()])
        s.setValue("am_ks", self.spin_ks.value())
        s.setValue("am_kb", self.spin_kb.value())
        s.setValue("am_nano", self.spin_nano.value())
        s.setValue("am_auto", self.chk_auto.isChecked())
        s.setValue("am_nfr", self.spin_nfr.value())
        s.setValue("am_ref", self.spin_ref.value())
        s.setValue("am_maskdir", self.ed_maskdir.text())
        s.setValue("am_geometry", self.saveGeometry())
        s.setValue("am_bands", self.chk_bands.isChecked())
        s.setValue("am_cand", self.chk_cand.isChecked())

    def open(self):
        self.show()
        self.raise_()
        self.activateWindow()
        if self.res1 is None and self.win.scan is not None and self._busy["1d"] is None:
            self.run_1d()

    def _settings_1d(self):
        return dict(windows=tuple(sorted(sp.value() for sp in self.spin_w)),
                    q_range=(min(self.spin_qa.value(), self.spin_qb.value()), max(self.spin_qa.value(), self.spin_qb.value())),
                    k_sharp=self.spin_ks.value(), k_broad=self.spin_kb.value(), nano_score=self.spin_nano.value())

    def _update_buttons(self):
        sc = self.win.scan
        self.btn_run.setEnabled(sc is not None and self._busy["1d"] is None)
        self.btn_2d.setEnabled(sc is not None and self._busy["2d"] is None)
        self.btn_fstats.setEnabled(self._ctx2d is not None and self._busy["2d"] is None)
        self.btn_savemask.setEnabled(self.res2 is not None)
        self.btn_export.setEnabled(self.res1 is not None or self.res2 is not None)

    def scan_updated(self, scan):
        """New scan or new frames: results of another scan are dropped; a grown scan is re-analysed if asked."""
        if self.sig1 is not None and self.sig1[0] != scan.key:
            self.res1 = self.sig1 = None
            self._clear_1d()
            self.win.set_artefact_bands([])
        if self.sig2 is not None and self.sig2[0] != scan.key:
            self.res2 = self.sig2 = None
            self._ctx2d = None
            self.flags2d = None
            self._clear_2d()
        self._update_buttons()
        if not self.isVisible():
            return
        stale = self.sig1 is None or self.sig1[1] != scan.n_frames
        if self.chk_auto.isChecked() and stale and self._busy["1d"] is None:
            self.run_1d()
        elif self.res1 is None and self._busy["1d"] is None:
            self.run_1d()

    def _axis(self, key, frame_idx):
        """Motor values at the frames (scanned motor of the scan) or None; and the axis label."""
        info = self.win.scan_info(key) or {}
        axes = info.get("axis") or {}
        motor = next((m for m in (info.get("scanned") or {}) if m in axes), next(iter(axes), None))
        if motor is None:
            return None, "frame"
        pts = axes[motor]
        vals = np.array([pts[int(i)] if 0 <= int(i) < len(pts) else np.nan for i in frame_idx], float)
        if not np.all(np.isfinite(vals)):
            return None, "frame"
        unit = (info.get("units") or {}).get(motor, "")
        return vals, f"{motor} ({unit})" if unit else motor

    def _x(self):
        if self.res1 is not None and self._xvals is not None:
            return self._xvals
        sc = self.win.scan
        return np.arange(sc.n_frames if sc is not None else 0, dtype=float)

    # ------------------------------------------------------------------ 1D
    def run_1d(self):
        sc = self.win.scan
        if sc is None or self._busy["1d"] is not None:
            return
        st = self._settings_1d()
        q, I = np.array(sc.q, float), np.array(sc.I, float)
        phases = list(getattr(self.win, "phases", []) or [])
        self._rid += 1
        rid = (self._rid, sc.key, sc.n_frames, tuple(sorted(st.items())), np.array(sc.frame_idx))
        self._busy["1d"] = rid
        self.lbl_status.setText(f"Analysing {sc.n_frames} frames …")
        interlog.action("phase character: analyse", sc.key, f"{sc.n_frames} frames", str(st))
        self._update_buttons()

        def job(progress):
            t0 = time.time()
            r = amorph.analyse(q, I, phases, st["windows"], st["q_range"], st["k_sharp"], st["k_broad"],
                               nano_score=st["nano_score"])
            r.settings["seconds"] = time.time() - t0
            return r
        _run_in_thread(self.sig, "1d", rid, job)

    def _clear_1d(self):
        for p in (self.p_cls, self.p_cmp):
            for it in [i for i in p.listDataItems()]:
                p.removeItem(it)
            if p.legend is not None:
                p.legend.clear()
        self.pw_frame.clear()
        self.pw_comp.clear()
        self.tbl.setRowCount(0)
        self.tbl_art.setRowCount(0)
        self.lbl_art.setText("")
        self.lbl_frame.setText("")

    def _draw_1d(self):
        self._clear_1d()
        r = self.res1
        if r is None:
            return
        x = self._x()
        for c in amorph.CLASSES:
            self.p_cls.plot(x, r.shares[c], pen=pg.mkPen(CLASS_COLORS[c], width=2.2), name=c)
        for k, lab in (("sharp", "sharp"), ("nano", "medium"), ("halo", "broad")):
            self.p_cls.plot(x, r.fractions[k], pen=pg.mkPen(PART_COLORS[k], width=1, style=Qt.DotLine),
                            name=f"width: {lab}")
        if "artefact" in r.shares:
            self.p_cls.plot(x, r.shares["artefact"], pen=pg.mkPen("#7f7f7f", width=1.8, style=Qt.DashDotLine),
                            name="suspected artefact")
        self.p_cls.setLabel("bottom", self._xlabel)
        Wmax = max((c.W.max() for c in r.components), default=1.0) or 1.0
        for j, c in enumerate(r.components):
            pen = pg.mkPen(COMP_COLORS[j % len(COMP_COLORS)], width=1.8,
                           style=Qt.SolidLine if c.kind == "sharp" else Qt.DashLine)
            self.p_cmp.plot(x, c.W / Wmax, pen=pen, name=self._comp_short(j, c))
        self.p_cmp.setLabel("bottom", self._xlabel)
        # components tab
        off = 0.0
        q = r.q
        for j, c in reversed(list(enumerate(r.components))):
            col = COMP_COLORS[j % len(COMP_COLORS)]
            self.pw_comp.plot(q, c.H + off, pen=pg.mkPen(col, width=1.2))
            t = pg.TextItem(self._comp_name(j, c), color=col, anchor=(1, 0))
            t.setPos(float(q[-1]), off + 0.95)
            self.pw_comp.addItem(t)
            off += 1.1
        self.tbl.setRowCount(len(r.components))
        for j, c in enumerate(r.components):
            m = c.matches
            vals = [f"C{j + 1}", c.kind, c.role, f"{100 * c.in_artefacts:.0f} %", f"{x[c.peak_frame]:.4g}",
                    f"{m[0].name} {m[0].score:.2f} ×{m[0].stretch:.3f}" if m else "",
                    f"{m[1].name} {m[1].score:.2f}" if len(m) > 1 else "",
                    f"{c.crystal_match.name} {c.crystal_match.score:.2f}" if c.crystal_match else "",
                    ", ".join(f"{a:.2f}" for a, _ in c.maxima[:5])]
            for k, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if k == 0:
                    it.setForeground(QtGui.QColor(COMP_COLORS[j % len(COMP_COLORS)]))
                self.tbl.setItem(j, k, it)
        self.tbl.resizeColumnsToContents()
        self._draw_artefacts()
        self.update_current()

    def _shown_artefacts(self):
        r = self.res1
        if r is None:
            return []
        cand = self.chk_cand.isChecked()
        return [a for a in r.artefacts if a.used or cand]

    def _draw_artefacts(self):
        r = self.res1
        arts = self._shown_artefacts()
        self.tbl_art.setRowCount(len(arts))
        for i, a in enumerate(arts):
            vals = [f"{a.q0:.3f}", f"{a.q1:.3f}", a.kind, a.source, "yes" if a.used else "candidate",
                    f"{100 * a.strength:.1f} %", a.note]
            for k, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if k == 2:
                    it.setForeground(QtGui.QColor(*self.win.ARTEFACT_COLORS.get(a.kind, (90, 90, 90))))
                self.tbl_art.setItem(i, k, it)
        self.tbl_art.resizeColumnsToContents()
        if r is not None:
            n_used = sum(a.used for a in r.artefacts)
            n_c = sum(not a.used for a in r.artefacts)
            ma = float(np.nanmax(r.shares["artefact"])) if "artefact" in r.shares else 0.0
            how = ("2D detector check included: masked gaps, coverage / attenuation steps, the honeycomb "
                   "ripple predicted for every frame" if r.ripple is not None else
                   "1D only (bins without pixels; 'same in every frame' candidates): run the <b>detector "
                   "check</b> to confirm candidates and count the honeycomb ripple")
            self.lbl_art.setText(f"{n_used} counted, {n_c} candidate(s). Suspected artefact: up to "
                                 f"<b>{100 * ma:.1f} %</b> of a frame's intensity (taken out of 'crystalline'). {how}.")
        self._push_bands()

    def _push_bands(self):
        on = self.chk_bands.isChecked() and self.res1 is not None
        self.win.set_artefact_bands([(a.q0, a.q1, a.kind, a.used) for a in self._shown_artefacts()] if on else [])

    def _goto_artefact(self, row, _col):
        arts = self._shown_artefacts()
        if not (0 <= row < len(arts)):
            return
        a = arts[row]
        qc, w = 0.5 * (a.q0 + a.q1), max(0.4, 6 * (a.q1 - a.q0))
        self.win.vb1.setXRange(qc - w / 2, qc + w / 2, padding=0)
        dv = getattr(self.win, "detview", None)
        if dv is not None and dv.isVisible():
            dv.show_q(qc)

    @staticmethod
    def _comp_short(j, c) -> str:
        """Legend name: C1 α-Ti / C7 Pt (nano) / C9 halo 1.05; the table has the details."""
        b = c.best
        if c.kind == "broad" and c.crystal_like and c.crystal_match:
            what = c.crystal_match.name + (" (nano)" if c.role == "nanocrystalline" else " (bases)")
        elif c.kind == "broad":
            what = f"halo {c.maxima[0][0]:.2f}" if c.maxima else "broad"
        else:
            what = b.name if b and b.score >= 0.6 else "sharp ?"
        return f"C{j + 1} {what}"

    @staticmethod
    def _comp_name(j, c) -> str:
        b = c.best
        what = (c.crystal_match.name if c.kind == "broad" and c.crystal_like and c.crystal_match
                else (b.name if b and b.score >= 0.6 else (f"halo {c.maxima[0][0]:.2f}" if c.maxima else "?")))
        return f"C{j + 1} {c.kind}: {what} ({c.role})"

    def _draw_frame(self):
        self.pw_frame.clear()
        r = self.res1
        if r is None:
            return
        f = min(self.win.frame, r.parts["total"].shape[0] - 1)
        P = {k: v[f] for k, v in r.parts.items()}
        q = r.q
        log = self.chk_flog.isChecked()
        self.pw_frame.setLogMode(False, log)
        def y(a):
            return np.clip(a, max(np.nanpercentile(P["smooth"], 1) * 0.3, 1e-6), None) if log else a
        self.pw_frame.plot(q, y(P["total"]), pen=pg.mkPen("k", width=1), name="I")
        self.pw_frame.plot(q, y(P["smooth"] + P["halo"] + P["nano"]), pen=pg.mkPen(PART_COLORS["nano"], width=1.5),
                           name="+ medium (I − sharp)")
        self.pw_frame.plot(q, y(P["smooth"] + P["halo"]), pen=pg.mkPen(PART_COLORS["halo"], width=1.5), name="+ broad")
        self.pw_frame.plot(q, y(P["smooth"]), pen=pg.mkPen(PART_COLORS["smooth"], width=1.5), name="background")
        if r.artefact_parts is not None and np.any(r.artefact_parts[f]):
            self.pw_frame.plot(q, y(P["total"] - r.artefact_parts[f]), pen=pg.mkPen("#7f7f7f", width=1.2),
                               name="I − suspected artefact")
        for a in self._shown_artefacts():
            rgb = self.win.ARTEFACT_COLORS.get(a.kind, (120, 120, 120))
            it = pg.LinearRegionItem((a.q0, max(a.q1, a.q0 + 1e-3)), movable=False,
                                     brush=pg.mkBrush(*rgb, 60 if a.used else 25), pen=pg.mkPen(None))
            it.setZValue(-20)
            self.pw_frame.addItem(it)
        self.pw_frame.setTitle(f"frame {f}: {r.labels[f]}")

    def update_current(self):
        if not self.isVisible():
            return
        f = self.win.frame
        x = self._x()
        if len(x):
            xv = x[min(f, len(x) - 1)]
            for ln in self.vlines:
                ln.setPos(xv)
        r = self.res1
        if r is not None and f < len(r.labels):
            sh = {c: r.shares[c][f] for c in amorph.CLASSES}
            fr = r.fractions
            txt = (f"<b>Frame {f}</b>: <b>{r.labels[f]}</b><br>"
                   + "<br>".join(f"<span style='color:{CLASS_COLORS[c]}'>{c}</span> {sh[c]:.2f}" for c in amorph.CLASSES)
                   + (f"<br><span style='color:#7f7f7f'>suspected artefact</span> {r.shares['artefact'][f]:.3f}"
                      if "artefact" in r.shares else "")
                   + f"<br><span style='color:#666'>width split: sharp {fr['sharp'][f]:.2f}, medium {fr['nano'][f]:.2f}, "
                     f"broad {fr['halo'][f]:.2f}, background {fr['smooth'][f]:.2f}</span>")
            sc = self.win.scan
            pt = int(sc.frame_idx[f]) if sc is not None and f < len(sc.frame_idx) else f
            if self.res2 is not None and pt in self.res2.frame_stats:
                fs = self.res2.frame_stats[pt]
                txt += f"<br>2D: spot index {fs.spot_index:.3f}, texture {fs.texture_index:.3f}"
            self.lbl_frame.setText(txt)
            self._draw_frame()
        self._draw_ring_stats()

    # ------------------------------------------------------------------ 2D
    def run_2d(self):
        sc = self.win.scan
        if sc is None or self._busy["2d"] is not None:
            return
        try:
            master, n, det = raw_source(self.win, sc)
        except ValueError as e:
            self.lbl_status.setText(str(e))
            return
        try:
            geom = amorph2d.Geometry.from_meta(sc.meta)
        except Exception as e:  # noqa: BLE001
            self.lbl_status.setText(f"No geometry in the header: {e}")
            return
        mref = sc.meta.get("mask_file", "") or (sc.masks[0] if sc.masks else "")
        extra = [self.ed_maskdir.text().strip()] if self.ed_maskdir.text().strip() else []
        cur = int(self.win.frame)
        nsamp, nref = self.spin_nfr.value(), self.spin_ref.value()
        fidx = np.array(sc.frame_idx)
        src_path = sc.source.path
        self._rid += 1
        rid = (self._rid, sc.key, sc.n_frames, nsamp, nref, cur)
        self._busy["2d"] = rid
        self.lbl_status.setText("Reading RAW frames …")
        interlog.action("phase character: detector check", sc.key, master, f"frames {nsamp}, ref rows {nref}")
        self._update_buttons()

        def job(progress):
            t0 = time.time()
            mpath = amorph2d.find_mask(mref, src_path, extra)
            mask = amorph2d.read_edf(mpath) if mpath else None
            nraw = amorph2d.n_frames(master, n, det)
            # the frame number in the .xye name is the point index in the RAW file
            cur_pt = int(fidx[cur]) if cur < len(fidx) else 0
            want = amorph2d.sample_frames(nraw, nsamp, [cur_pt])
            progress(f"reading {len(want)} frames of scan {n} …")
            imgs = amorph2d.load_frames(master, n, want, det)
            progress("checking …")
            res = amorph2d.check(imgs, geom, mask, mpath or "", nref, stats_frames=list(imgs), progress=progress)
            if mref and not mpath:
                res.notes.append(f"mask {os.path.basename(mref)} not found here (searched calibration/ folders next "
                                 "to the data and the mask folder)")
            res.notes.append(f"{len(imgs)} frames in {time.time() - t0:.1f} s")
            return res, dict(B=res.binner, corr=res.corr, T=res.T, master=master, scan=n, det=det, pt_of=list(fidx),
                             mask=mask, geom=geom)
        _run_in_thread(self.sig, "2d", rid, job)

    def run_frame_stats(self):
        if self._ctx2d is None or self.res2 is None or self._busy["2d"] is not None:
            return
        ctx = self._ctx2d
        f = int(self.win.frame)
        pt = int(ctx["pt_of"][f]) if f < len(ctx["pt_of"]) else f
        self._rid += 1
        rid = (self._rid, "frame", f, pt)
        self._busy["2d"] = rid
        self._update_buttons()

        def job(progress):
            img = amorph2d.load_frames(ctx["master"], ctx["scan"], [pt], ctx["det"])[pt]
            return amorph2d.frame_stats(pt, img, ctx["B"], ctx["corr"], ctx["T"])
        _run_in_thread(self.sig, "frame", rid, job)

    def _clear_2d(self):
        for p in (self.p_imp, self.p_band, self.p_ring, self.p_spot):
            for it in [i for i in p.listDataItems()]:
                p.removeItem(it)
            if p.legend is not None:
                p.legend.clear()
        self.img_T.clear()
        self.sc_hot.clear()
        self.lbl_det.setText("Run the detector check.")

    def _frame_of_point(self, pt):
        sc = self.win.scan
        if sc is None:
            return None
        w = np.flatnonzero(np.array(sc.frame_idx) == pt)
        return int(w[0]) if w.size else None

    def _draw_2d(self):
        self._clear_2d()
        r = self.res2
        if r is None:
            return
        self.p_imp.plot(r.q, r.imprint, pen=pg.mkPen("#1f77b4", width=1.3), name="1D imprint (ring mean of T)")
        self.p_imp.plot(r.q, r.imprint_slow, pen=pg.mkPen("#ff7f0e", width=1.5), name="slow part")
        self.p_imp.plot(r.q, r.coverage, pen=pg.mkPen("#d62728", width=1.2), name="azimuthal coverage")
        self.p_imp.plot(r.q, r.ref_share, pen=pg.mkPen("#2ca02c", width=1.2), name="share of ring in reference rows")
        nb = len(r.bands)
        for k, (a, b) in enumerate(r.bands):
            col = pg.intColor(k, hues=max(nb, 2), values=1, maxValue=200)
            ref = " (ref)" if k in r.ref_bands else ""
            self.p_band.plot(r.q_coarse, r.band_T_q[k], pen=pg.mkPen(col, width=2 if ref else 1.3),
                             symbol="o", symbolSize=5, symbolBrush=col, name=f"rows {a}–{b}{ref}: {r.band_T[k]:.2f}")
        T = r.T
        self.img_T.setImage(np.nan_to_num(T, nan=0.0), autoLevels=False, levels=(0, 1.5))   # row-major (gui)
        hy, hx = np.nonzero(r.hot | r.cold)
        if hx.size:
            self.sc_hot.setData(hx + 0.5, hy + 0.5)
        # per-frame ring indices on the profile tab
        pts = sorted(r.frame_stats)
        fr = [self._frame_of_point(p) for p in pts]
        ok = [(f, r.frame_stats[p]) for f, p in zip(fr, pts) if f is not None]
        if ok:
            x = self._x()
            xs = np.array([x[f] if f < len(x) else f for f, _ in ok], float)
            o = np.argsort(xs)
            for attr, col, sym, nm in (("spot_index", "#9467bd", "o", "spot index (Bragg rings)"),
                                       ("texture_index", "#8c564b", "s", "texture index")):
                ys = np.array([getattr(s, attr) for _, s in ok], float)[o]
                fin = np.isfinite(ys)       # frames without Bragg rings have no index
                self.p_spot.plot(xs[o][fin], ys[fin], pen=pg.mkPen(col, width=1.5), symbol=sym, symbolSize=6,
                                 symbolBrush=col, name=nm)
            self.p_spot.setLabel("bottom", self._xlabel if self.res1 is not None else "frame")
        mname = os.path.basename(r.mask_path) if r.mask_path else "none"
        soller = r.honeycomb_rms > 0.08
        lines = [f"<b>Mask</b>: {mname} ({100 * r.mask_fraction:.1f} % masked); frames used: "
                 f"{', '.join(str(i) for i in r.frames_used)}",
                 f"<b>Soller honeycomb</b>: rms {r.honeycomb_rms:.3f} of T "
                 f"{'— <b>present</b> (measured with the collimator)' if soller else '— not seen'}; "
                 f"1D ripple it leaves (1–12 Å⁻¹): <b>{100 * r.ripple_rms:.1f} %</b> rms. "
                 "The ripple lands in the sharp part of the width split; a component of it can show up as an "
                 "unassigned sharp component on strong halos.",
                 "<b>Module rows</b> (T relative to the reference rows): "
                 + ", ".join(f"{a}–{b}: {t:.2f}" if np.isfinite(t) else f"{a}–{b}: — (q beyond the reference rows)"
                             for (a, b), t in zip(r.bands, r.band_T)),
                 f"<b>Mask candidates</b>: {int(r.hot.sum())} always-hot, {int(r.cold.sum())} always-cold pixels "
                 "(magenta on the map)"]
        lines += [f"<span style='color:#a60'>{n}</span>" for n in r.notes]
        self.lbl_det.setText("<br>".join(lines))
        self._draw_ring_stats()

    def _draw_ring_stats(self):
        p = self.p_ring
        for it in [i for i in p.listDataItems()]:
            p.removeItem(it)
        if p.legend is not None:
            p.legend.clear()
        r = self.res2
        sc = self.win.scan
        if r is None or sc is None:
            return
        f = int(self.win.frame)
        pt = int(sc.frame_idx[f]) if f < len(sc.frame_idx) else None
        fs = r.frame_stats.get(pt)
        if fs is None:
            p.setTitle(f"frame {f}: no ring statistics yet (press 'Rings of current frame')")
            return
        p.setTitle(f"rings of frame {f} (on the image ÷ T)")
        p.plot(fs.q, fs.spotty, pen=pg.mkPen("#9467bd", width=1.2), name="spottiness")
        p.plot(fs.q, fs.texture, pen=pg.mkPen("#8c564b", width=1.2), name="texture")
        with np.errstate(all="ignore"):
            rn = fs.ring / np.nanmax(fs.ring)
        p.plot(fs.q, rn, pen=pg.mkPen("#999", width=1), name="ring median (max 1)")
        p.setYRange(0, 1.2)

    # ------------------------------------------------------------------ results
    def _done(self, kind, rid, res):
        if kind == "1d":
            self._busy["1d"] = None
            _, key, nfr, st, fidx = rid
            sc = self.win.scan
            if sc is None or sc.key != key:
                self._update_buttons()
                return
            self.res1 = res
            self.sig1 = (key, nfr, st)
            self._xvals, self._xlabel = self._axis(key, fidx)
            if self._xvals is None:
                self._xvals = np.arange(nfr, dtype=float)
            r = res
            if self.flags2d is not None and self.sig2 is not None and self.sig2[0] == key:
                flags, _ = self.flags2d
                r.set_2d_artefacts(flags, amorph2d.ripple(self.res2, r.q))
            nsh = sum(c.kind == "sharp" for c in r.components)
            self.lbl_status.setText(f"{key}: {nfr} frames analysed in {r.settings.get('seconds', 0):.1f} s; "
                                    f"NMF residual sharp {r.resid.get('sharp', float('nan')):.3f}, "
                                    f"broad {r.resid.get('broad', float('nan')):.3f}; {nsh} sharp and "
                                    f"{len(r.components) - nsh} broad components")
            interlog.action("phase character: done", key, self.lbl_status.text())
            self._draw_1d()
            if self.res2 is not None:
                self._draw_2d()
            # grown meanwhile?
            if self.chk_auto.isChecked() and sc.n_frames != nfr:
                QtCore.QTimer.singleShot(0, self.run_1d)
        elif kind == "2d":
            self._busy["2d"] = None
            _, key, nfr, *_ = rid
            sc = self.win.scan
            if sc is None or sc.key != key:
                self._update_buttons()
                return
            self.res2, self._ctx2d = res
            self.sig2 = (key, nfr)
            flags = amorph2d.artefact_flags(self.res2)
            self.flags2d = (flags, None)
            if self.res1 is not None and self.sig1 is not None and self.sig1[0] == key:
                self.res1.set_2d_artefacts(flags, amorph2d.ripple(self.res2, self.res1.q))
                self._draw_1d()
            self.lbl_status.setText(f"Detector check of {key} done ({self.res2.notes[-1]})")
            interlog.action("phase character: detector check done", key,
                            f"honeycomb {self.res2.honeycomb_rms:.3f}, ripple {self.res2.ripple_rms:.3f}, "
                            f"bands {', '.join(f'{t:.2f}' for t in self.res2.band_T)}")
            self._draw_2d()
            self.update_current()
        elif kind == "frame":
            self._busy["2d"] = None
            if self.res2 is not None:
                self.res2.frame_stats[res.frame] = res
                self._draw_2d()
                self.update_current()
        self._update_buttons()

    def _failed(self, kind, rid, msg):
        self._busy["1d" if kind == "1d" else "2d"] = None
        first = msg.splitlines()[0]
        self.lbl_status.setText(f"{'Analysis' if kind == '1d' else 'Detector check'} failed: {first}")
        interlog.action("phase character: failed", kind, msg)
        self._update_buttons()

    def _progress(self, kind, m):
        self.lbl_status.setText(m)

    # ------------------------------------------------------------------ export
    def save_mask(self):
        if self.res2 is None or self._ctx2d is None:
            return
        base = self.res2.mask_path or "mask.edf"
        out, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save mask with candidates", os.path.splitext(base)[0] + "_plus_candidates.edf", "EDF (*.edf)")
        if not out:
            return
        m = self._ctx2d.get("mask")
        m = np.zeros(self.res2.T.shape, bool) if m is None else (np.asarray(m) != 0)
        m = m | self.res2.hot | self.res2.cold
        amorph2d.write_edf(out, m.astype(np.uint8))
        interlog.action("phase character: mask saved", out, f"{int(m.sum())} pixels")
        self.lbl_status.setText(f"Saved {out} ({int(m.sum())} masked pixels)")

    def export(self):
        sc = self.win.scan
        name = (sc.key if sc is not None else "scan") + "_phase_character.csv"
        out, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export phase character", name, "CSV (*.csv)")
        if not out:
            return
        self.write_csv(out)
        self.lbl_status.setText(f"Saved {out}")

    def write_csv(self, path: str):
        r, d = self.res1, self.res2
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow([f"# xrdlive phase character: {self.sig1[0] if self.sig1 else ''}"])
            if r is not None:
                w.writerow([f"# settings: {r.settings}"])
                x = self._x()
                head = ["frame", self._xlabel, "class", "dominance"] + list(amorph.CLASSES) + \
                       ["artefact", "width_sharp", "width_medium", "width_broad", "background", "total_I"] + \
                       [f"C{j + 1}_{c.kind}" for j, c in enumerate(r.components)]
                if d is not None:
                    head += ["spot_index", "texture_index"]
                w.writerow(head)
                for i in range(len(r.labels)):
                    row = [i, f"{x[i]:.6g}", r.labels[i], f"{r.dominance[i]:.4f}"]
                    row += [f"{r.shares[c][i]:.5f}" for c in amorph.CLASSES]
                    row += [f"{r.shares.get('artefact', np.zeros(len(r.labels)))[i]:.5f}"]
                    row += [f"{r.fractions[k][i]:.5f}" for k in amorph.PARTS] + [f"{r.total[i]:.6g}"]
                    row += [f"{c.W[i]:.6g}" for c in r.components]
                    if d is not None:
                        pt = int(self.win.scan.frame_idx[i]) if self.win.scan is not None else i
                        fs = d.frame_stats.get(pt)
                        row += [f"{fs.spot_index:.4f}", f"{fs.texture_index:.4f}"] if fs else ["", ""]
                    w.writerow(row)
                w.writerow([])
                w.writerow(["# components"] + COMP_COLS[1:])
                for j, c in enumerate(r.components):
                    m = c.matches
                    w.writerow([f"C{j + 1}", c.kind, c.role, f"{c.in_artefacts:.3f}", f"{x[c.peak_frame]:.6g}",
                                f"{m[0].name} {m[0].score:.3f} x{m[0].stretch:.4f}" if m else "",
                                f"{m[1].name} {m[1].score:.3f}" if len(m) > 1 else "",
                                f"{c.crystal_match.name} {c.crystal_match.score:.3f}" if c.crystal_match else "",
                                " ".join(f"{a:.3f}" for a, _ in c.maxima)])
                w.writerow([])
                w.writerow(["# suspected artefacts", *ART_COLS])
                for a in r.artefacts:
                    w.writerow(["", f"{a.q0:.4f}", f"{a.q1:.4f}", a.kind, a.source, "yes" if a.used else "candidate",
                                f"{a.strength:.4f}", a.note])
            if d is not None:
                w.writerow([])
                w.writerow(["# detector check", f"mask {d.mask_path}", f"honeycomb_rms {d.honeycomb_rms:.4f}",
                            f"ripple_rms {d.ripple_rms:.4f}", f"hot {int(d.hot.sum())}", f"cold {int(d.cold.sum())}"])
                w.writerow(["# module rows", *[f"{a}-{b}" for a, b in d.bands]])
                w.writerow(["# T", *[f"{t:.4f}" for t in d.band_T]])
                w.writerow(["q", "coverage", "ref_share", "imprint", "imprint_slow", "ripple"])
                for k in range(len(d.q)):
                    w.writerow([f"{d.q[k]:.5f}", f"{d.coverage[k]:.4f}", f"{d.ref_share[k]:.4f}",
                                f"{d.imprint[k]:.5f}", f"{d.imprint_slow[k]:.5f}", f"{d.ripple[k]:.5f}"])
