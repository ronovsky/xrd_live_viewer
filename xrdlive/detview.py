"""Detector image window: the RAW 2D frame behind the frame shown in the main window.

* Follows the main window's scan and frame (frames are read in a worker thread through the Bliss
  master; the newest request wins, so dragging the slider stays fluent).
* Detector view: the frame with the mask off, as a red overlay, or hiding the masked pixels; log or
  linear; optionally divided by the transmission map T of the last detector check (Phase character
  window), which removes the Soller honeycomb and the attenuation of the upper module rows.
* Next to it the cake (q × χ) and under that the integrated pattern of the header mask and of a loaded
  mask (and the scan's 1D file, scaled), q linked to the main pattern: zooming the pattern zooms both,
  so a feature in 1D can be followed to where it comes from around the ring, and the effect of another
  mask on the integrated pattern is seen directly.
* Rings: the reference phases enabled in the main window (with their per-phase thresholds), the
  suspected artefacts of the Phase character window, and the q under the mouse in the main pattern.
* Hover: pixel, counts, q, χ, d, masked or not, T.
"""
from __future__ import annotations

import os
import threading
import warnings
import traceback
from typing import Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt, QObject, Signal

from . import amorph2d, interlog
from . import samples as smp

MASK_MODES = ("mask off", "mask as red overlay", "hide masked pixels", "compare header vs loaded mask")
M_OFF, M_OVERLAY, M_HIDE, M_COMPARE = range(4)
COMPARE_RGBA = {"header": (255, 0, 0, 120), "loaded": (0, 90, 255, 120), "both": (160, 0, 200, 120)}
SCALES = ("log", "linear")
N_RAYS = 720
EDIT_TOOLS = ("brush: mask", "brush: unmask", "rectangle: mask", "rectangle: unmask", "polygon: mask",
              "polygon: unmask")
UNDO_MAX = 40
FRAME_CACHE = 12     # RAW frames kept in memory for averaging / stepping (≈ 18 MB each)


def raw_source(win, scan):
    """(master path, scan number, detector name) of a scan, or raise ValueError with the reason."""
    sample, dataset, n = smp.parse_key(scan.key)
    st = (getattr(win, "structure", {}) or {}).get(win.sample_of(scan.key)) or {}
    master = (st.get("datasets") or {}).get(dataset) or ""
    if not master:
        raise ValueError("no master file for this scan's dataset (RAW_DATA not found: see the samples panel)")
    if n is None:
        raise ValueError("no scan number in the scan's name")
    return master, int(n), amorph2d.detector_name(scan.key)


class RingTracer:
    """Rings of constant q as pixel polylines: q sampled along N_RAYS rays from the beam centre, then
    inverted per ray (q grows along a ray), so any ring is a vectorised interpolation."""

    def __init__(self, q: np.ndarray, beam_rc):
        n1, n2 = q.shape
        br, bc = beam_rc
        corners = np.array([[0, 0], [0, n2], [n1, 0], [n1, n2]], float)
        rmax = float(np.max(np.hypot(corners[:, 0] - br, corners[:, 1] - bc)))
        self.rad = np.arange(0, rmax, 1.0)
        ang = np.linspace(-np.pi, np.pi, N_RAYS, endpoint=False)
        self.rr = br + np.outer(np.sin(ang), self.rad)
        self.cc = bc + np.outer(np.cos(ang), self.rad)
        ri, ci = np.round(self.rr).astype(int), np.round(self.cc).astype(int)
        inside = (ri >= 0) & (ri < n1) & (ci >= 0) & (ci < n2)
        self.qr = np.full(ri.shape, np.nan, np.float32)
        self.qr[inside] = q[ri[inside], ci[inside]]
        self.inside = inside

    def ring(self, q0: float):
        """(x = column, y = row) arrays of the ring, NaN where it leaves the detector (breaks the line)."""
        xs, ys = np.full(N_RAYS + 1, np.nan), np.full(N_RAYS + 1, np.nan)
        for k in range(N_RAYS):
            qk = self.qr[k]
            ok = np.isfinite(qk)
            if ok.sum() < 2 or not (qk[ok][0] <= q0 <= qk[ok][-1]):
                continue
            j = np.searchsorted(qk[ok], q0)
            idx = np.flatnonzero(ok)
            if j <= 0 or j >= idx.size:
                continue
            a, b = idx[j - 1], idx[j]
            t = (q0 - qk[a]) / max(qk[b] - qk[a], 1e-12)
            ys[k] = self.rr[k, a] + t * (self.rr[k, b] - self.rr[k, a])
            xs[k] = self.cc[k, a] + t * (self.cc[k, b] - self.cc[k, a])
        xs[-1], ys[-1] = xs[0], ys[0]
        return xs + 0.5, ys + 0.5


class _EditItem(pg.GraphicsObject):
    """Invisible item over the detector image that takes mouse drags / clicks while editing the mask."""

    def __init__(self, win):
        super().__init__()
        self.w = win
        self._rect = QtCore.QRectF()

    def set_rect(self, shape):
        self.prepareGeometryChange()
        self._rect = QtCore.QRectF(0, 0, shape[1], shape[0])

    def boundingRect(self):
        return self._rect

    def paint(self, *args):
        pass

    def mouseDragEvent(self, ev):
        if not self.w.editing() or ev.button() != Qt.LeftButton:
            ev.ignore()
            return
        ev.accept()
        p = ev.pos()
        self.w._drag(ev.isStart(), ev.isFinish(), (p.x(), p.y()), bool(ev.modifiers() & Qt.ShiftModifier))

    def mouseClickEvent(self, ev):
        if not self.w.editing() or ev.button() != Qt.LeftButton:
            ev.ignore()
            return
        ev.accept()
        p = ev.pos()
        self.w._click((p.x(), p.y()), ev.double(), bool(ev.modifiers() & Qt.ShiftModifier))


def polygon_mask(shape, pts) -> np.ndarray:
    """Pixels (centres) inside a polygon [(x = column, y = row), …] (even-odd rule)."""
    out = np.zeros(shape, bool)
    if len(pts) < 3:
        return out
    P = np.asarray(pts, float)
    c0, c1 = max(0, int(np.floor(P[:, 0].min()))), min(shape[1], int(np.ceil(P[:, 0].max())) + 1)
    r0, r1 = max(0, int(np.floor(P[:, 1].min()))), min(shape[0], int(np.ceil(P[:, 1].max())) + 1)
    if c1 <= c0 or r1 <= r0:
        return out
    yy, xx = np.mgrid[r0:r1, c0:c1]
    x, y = xx + 0.5, yy + 0.5
    inside = np.zeros(x.shape, bool)
    n = len(P)
    for i in range(n):
        xa, ya = P[i]
        xb, yb = P[(i + 1) % n]
        cond = (ya > y) != (yb > y)
        with np.errstate(all="ignore"):
            xin = (xb - xa) * (y - ya) / (yb - ya) + xa
        inside ^= cond & (x < xin)
    out[r0:r1, c0:c1] = inside
    return out


def disk_mask(shape, cx, cy, r) -> np.ndarray:
    out = np.zeros(shape, bool)
    c0, c1 = max(0, int(cx - r - 1)), min(shape[1], int(cx + r + 2))
    r0, r1 = max(0, int(cy - r - 1)), min(shape[0], int(cy + r + 2))
    if c1 > c0 and r1 > r0:
        yy, xx = np.mgrid[r0:r1, c0:c1]
        out[r0:r1, c0:c1] = (xx + 0.5 - cx) ** 2 + (yy + 0.5 - cy) ** 2 <= r * r
    return out


class _Sig(QObject):
    done = Signal(object, object)
    failed = Signal(object, str)


class DetectorWindow(QtWidgets.QWidget):
    def __init__(self, win):
        super().__init__(win, Qt.Window)
        self.win = win
        s = win.settings
        self.setWindowTitle("Detector image (RAW frame)")
        self.sig = _Sig()
        self.sig.done.connect(self._loaded)
        self.sig.failed.connect(self._load_failed)
        self._busy = False
        self._pending = None
        self._req = None          # (key, frame position) wanted now
        self.cur = None           # dict of the frame shown: key, pos, pt, img, geo
        self._geo_cache = {}      # geometry key -> dict(q, chi, corr, tracer, binner per mask)
        self._mask_cache = {}
        self._frame_cache = {}
        self.own_frame = 0
        self._levels_key = None
        self.ring_items = []
        self.cursor_q = None

        # ---------------------------------------------------------- controls
        top = QtWidgets.QHBoxLayout()
        self.lbl = QtWidgets.QLabel("")
        self.lbl.setTextFormat(Qt.RichText)
        top.addWidget(self.lbl, 1)
        self.cmb_mask = QtWidgets.QComboBox()
        self.cmb_mask.addItems(MASK_MODES)
        self.cmb_mask.setCurrentIndex(int(s.value("dv_mask", 1)))
        self.cmb_mask.setToolTip("The mask named in the frame's pyFAI header (found in calibration/ folders next to "
                                 "the data); pixels with detector flag values are always treated as masked")
        self.cmb_scale = QtWidgets.QComboBox()
        self.cmb_scale.addItems(SCALES)
        self.cmb_scale.setCurrentIndex(int(s.value("dv_scale", 0)))
        self.cmb_which = QtWidgets.QComboBox()
        self.cmb_which.addItems(["header mask", "loaded mask"])
        self.cmb_which.setToolTip("Which mask the overlay, 'hide masked pixels' and the cake use")
        self.btn_loadmask = QtWidgets.QPushButton("Load mask…")
        self.btn_loadmask.setToolTip("Load another mask (.edf) to compare with the one in the header: choose it "
                                     "under 'use', or 'compare header vs loaded mask' (red = header only, blue = "
                                     "loaded only, purple = both)")
        self.btn_loadmask.clicked.connect(self._load_mask_dialog)
        self.cmb_which.currentIndexChanged.connect(lambda *_: self._show())
        self.alt_mask = None
        self.alt_path = s.value("dv_altmask", "", str)
        self.cmb_which.setCurrentIndex(int(s.value("dv_which", 0)))
        self.cmb_which.setEnabled(False)
        self.chk_T = QtWidgets.QCheckBox("÷ T")
        self.chk_T.setToolTip("Divide by the transmission map of the last detector check (Phase character window): "
                              "removes the Soller honeycomb and the attenuation of the upper module rows")
        self.chk_ph = QtWidgets.QCheckBox("phase rings")
        self.chk_ph.setChecked(s.value("dv_ph", True, bool))
        self.chk_ph.setToolTip("Rings of the reference phases enabled in the main window (their min I applies)")
        self.chk_art = QtWidgets.QCheckBox("artefact rings")
        self.chk_art.setChecked(s.value("dv_art", True, bool))
        self.chk_art.setToolTip("Rings at the suspected artefacts of the Phase character window")
        self.chk_link = QtWidgets.QCheckBox("link cake q to the pattern")
        self.chk_link.setChecked(s.value("dv_link", True, bool))
        self.btn_auto = QtWidgets.QPushButton("Auto levels")
        for w_ in (self.cmb_mask, self.btn_loadmask, self.cmb_which, self.cmb_scale, self.chk_T, self.chk_ph, self.chk_art, self.chk_link, self.btn_auto):
            top.addWidget(w_)
        self.cmb_mask.currentIndexChanged.connect(lambda *_: self._show())
        self.cmb_scale.currentIndexChanged.connect(lambda *_: self._show(reset_levels=True))
        self.chk_T.toggled.connect(lambda *_: self._show(reset_levels=True))
        self.chk_ph.toggled.connect(lambda *_: self._draw_rings())
        self.chk_art.toggled.connect(lambda *_: self._draw_rings())
        self.chk_link.toggled.connect(self._link)
        self.btn_auto.clicked.connect(lambda: self._show(reset_levels=True))

        bar = QtWidgets.QHBoxLayout()
        self.chk_linked = QtWidgets.QCheckBox("linked to the main window")
        self.chk_linked.setChecked(s.value("dv_linked", True, bool))
        self.chk_linked.setToolTip("Linked: this slider and the main one move together and the main window's "
                                   "averaging (−/+) is used. Unlinked: browse frames here on your own, with your "
                                   "own averaging, while the main window stays where it is.")
        self.btn_prev = QtWidgets.QToolButton(text="◀")
        self.btn_next = QtWidgets.QToolButton(text="▶")
        self.slider = QtWidgets.QSlider(Qt.Horizontal)
        self.slider.setTracking(True)
        self.lbl_frame = QtWidgets.QLabel("")
        self.lbl_frame.setMinimumWidth(190)
        self.spin_m = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="−", value=int(s.value("dv_avg_m", 0)))
        self.spin_p = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="+", value=int(s.value("dv_avg_p", 0)))
        for sp in (self.spin_m, self.spin_p):
            sp.setToolTip("Average the RAW frames f − m … f + p (unlinked; linked uses the main window's)")
            sp.setKeyboardTracking(False)
            sp.valueChanged.connect(lambda *_: self.update_current())
        bar.addWidget(self.chk_linked)
        bar.addWidget(self.btn_prev)
        bar.addWidget(self.slider, 1)
        bar.addWidget(self.btn_next)
        bar.addWidget(self.lbl_frame)
        bar.addWidget(QtWidgets.QLabel("average"))
        bar.addWidget(self.spin_m)
        bar.addWidget(self.spin_p)
        self.chk_linked.toggled.connect(self._linked_toggled)
        self.slider.valueChanged.connect(self._slider_moved)
        self.btn_prev.clicked.connect(lambda: self.step(-1))
        self.btn_next.clicked.connect(lambda: self.step(1))

        # ---------------------------------------------------------- mask editor
        self.btn_edit = QtWidgets.QPushButton("Edit mask")
        self.btn_edit.setCheckable(True)
        self.btn_edit.setToolTip("Edit a mask on the detector image; the integrated pattern under the cake follows "
                                 "every change (blue = edited mask, red = header mask)")
        self.btn_edit.toggled.connect(self._edit_toggled)
        bar.addWidget(self.btn_edit)
        ed = QtWidgets.QHBoxLayout()
        self.edit_bar = QtWidgets.QWidget()
        self.edit_bar.setLayout(ed)
        ed.setContentsMargins(0, 0, 0, 0)
        self.cmb_start = QtWidgets.QComboBox()
        self.cmb_start.addItems(["start from header mask", "start from loaded mask", "start empty"])
        self.cmb_start.setToolTip("What the edited mask starts as (applied with 'Start')")
        self.btn_start = QtWidgets.QPushButton("Start")
        self.btn_start.clicked.connect(self._start_edit)
        self.cmb_tool = QtWidgets.QComboBox()
        self.cmb_tool.addItems(EDIT_TOOLS)
        self.cmb_tool.setToolTip("Brush: drag; rectangle: drag; polygon: click the corners, double-click to close. "
                                 "Hold Shift to erase with an 'add' tool (and to add with an 'erase' tool).")
        self.spin_brush = QtWidgets.QSpinBox(minimum=1, maximum=200, value=int(s.value("dv_brush", 8)), suffix=" px")
        self.spin_brush.setToolTip("Brush radius")
        self.spin_q0 = QtWidgets.QDoubleSpinBox(minimum=0, maximum=60, decimals=3, value=0.0, suffix=" Å⁻¹")
        self.spin_q1 = QtWidgets.QDoubleSpinBox(minimum=0, maximum=60, decimals=3, value=0.3, suffix=" Å⁻¹")
        self.btn_ring = QtWidgets.QPushButton("Mask q range")
        self.btn_ring.setToolTip("Mask the ring between the two q values (e.g. the beam stop: 0 … 0.3)")
        self.btn_ring.clicked.connect(lambda: self.apply_op("q range", lambda m: m | self._q_between()))
        self.btn_thr = QtWidgets.QToolButton(text="Threshold…")
        self.btn_thr.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        mt = QtWidgets.QMenu(self.btn_thr)
        mt.addAction("Mask pixels with 0 counts (in the shown frames)", lambda: self.apply_op(
            "zero counts", lambda m: m | ((self.cur["img"] <= 0) & ~self.cur["flag"])))
        mt.addAction("Mask pixels above … counts", self._threshold_above)
        mt.addAction("Mask hot / dead candidates of the detector check", self._mask_candidates)
        mt.addAction("Unmask everything except flagged pixels", lambda: self.apply_op("unmask all", lambda m: m & False))
        self.btn_thr.setMenu(mt)
        self.btn_undo = QtWidgets.QToolButton(text="↶")
        self.btn_undo.setToolTip("Undo (Ctrl+Z)")
        self.btn_redo = QtWidgets.QToolButton(text="↷")
        self.btn_redo.setToolTip("Redo (Ctrl+Y)")
        self.btn_undo.clicked.connect(self.undo)
        self.btn_redo.clicked.connect(self.redo)
        QtGui.QShortcut(QtGui.QKeySequence.Undo, self, activated=self.undo)
        QtGui.QShortcut(QtGui.QKeySequence.Redo, self, activated=self.redo)
        self.btn_save_mask = QtWidgets.QPushButton("Save mask as…")
        self.btn_save_mask.clicked.connect(lambda: self.save_mask())
        self.lbl_edit = QtWidgets.QLabel("")
        for w_ in (self.cmb_start, self.btn_start, QtWidgets.QLabel("tool"), self.cmb_tool, self.spin_brush,
                   self.spin_q0, self.spin_q1, self.btn_ring, self.btn_thr, self.btn_undo, self.btn_redo,
                   self.btn_save_mask):
            ed.addWidget(w_)
        ed.addWidget(self.lbl_edit, 1)
        self.edit_bar.setVisible(False)
        self.undo_stack, self.redo_stack = [], []
        self.edit_dirty = False
        self.edit_live = False
        self._poly = []

        # ---------------------------------------------------------- views
        self.split = QtWidgets.QSplitter(Qt.Horizontal)
        self.gw = pg.GraphicsLayoutWidget()
        self.gw.setBackground("w")
        self.p_img = self.gw.addPlot()
        self.p_img.invertY(True)
        self.p_img.setAspectLocked(True)
        self.p_img.setLabel("bottom", "column (pixel)")
        self.p_img.setLabel("left", "row (pixel)")
        self.img = pg.ImageItem()
        self.p_img.addItem(self.img)
        self.ov = pg.ImageItem()
        self.ov.setZValue(5)
        self.p_img.addItem(self.ov)
        self.editor = _EditItem(self)
        self.editor.setZValue(30)
        self.p_img.addItem(self.editor)
        self.preview = pg.PlotDataItem(pen=pg.mkPen((255, 255, 0), width=1.5, style=Qt.DashLine))
        self.preview.setZValue(31)
        self.p_img.addItem(self.preview)
        self.hist = pg.HistogramLUTItem()
        self.hist.setImageItem(self.img)
        self.hist.gradient.loadPreset("viridis")
        self.gw.addItem(self.hist)
        self.cursor_ring = pg.PlotDataItem(pen=pg.mkPen("w", width=1.5, style=Qt.DashLine), connect="finite")
        self.cursor_ring.setZValue(20)
        self.p_img.addItem(self.cursor_ring)
        self.split.addWidget(self.gw)
        self.gw_cake = pg.GraphicsLayoutWidget()
        self.gw_cake.setBackground("w")
        self.p_cake = self.gw_cake.addPlot()
        self.p_cake.setLabel("bottom", "q (Å⁻¹)")
        self.p_cake.setLabel("left", "χ (deg)")
        self.cake = pg.ImageItem()
        self.p_cake.addItem(self.cake)
        self.hist_c = pg.HistogramLUTItem()
        self.hist_c.setImageItem(self.cake)
        self.hist_c.gradient.loadPreset("viridis")
        self.gw_cake.addItem(self.hist_c)
        self.cake_cursor = pg.InfiniteLine(angle=90, pen=pg.mkPen("w", width=1.2, style=Qt.DashLine))
        self.cake_cursor.setZValue(20)
        self.p_cake.addItem(self.cake_cursor)
        # integrated pattern under the cake: what each mask keeps (ring mean of the corrected pixels)
        self.p_int = self.gw_cake.addPlot(row=1, col=0)
        self.p_int.setLabel("bottom", "q (Å⁻¹)")
        self.p_int.setLabel("left", "integrated")
        self.p_int.addLegend(offset=(-5, 5))
        self.p_int.showGrid(x=True, y=True, alpha=0.2)
        self.p_int.setXLink(self.p_cake)
        self.int_cursor = pg.InfiniteLine(angle=90, pen=pg.mkPen((90, 90, 90), width=1, style=Qt.DashLine))
        self.p_int.addItem(self.int_cursor, ignoreBounds=True)
        self.gw_cake.ci.layout.setRowStretchFactor(0, 3)
        self.gw_cake.ci.layout.setRowStretchFactor(1, 2)
        self.split.addWidget(self.gw_cake)
        self.split.setStretchFactor(0, 1)
        self.split.setStretchFactor(1, 1)
        self.lbl_hover = QtWidgets.QLabel(" ")
        self.lbl_hover.setStyleSheet("font-family: Consolas; color:#333")

        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(top)
        lay.addLayout(bar)
        lay.addWidget(self.edit_bar)
        lay.addWidget(self.split, 1)
        lay.addWidget(self.lbl_hover)
        geo = s.value("dv_geometry")
        if geo is not None:
            self.restoreGeometry(geo)
        else:
            self.resize(1600, 900)
        self.p_img.scene().sigMouseMoved.connect(self._hover_img)
        self.p_cake.scene().sigMouseMoved.connect(self._hover_cake)
        win.pw.scene().sigMouseMoved.connect(self._hover_pattern)

    # ------------------------------------------------------------------ plumbing
    def save_settings(self):
        s = self.win.settings
        s.setValue("dv_mask", self.cmb_mask.currentIndex())
        s.setValue("dv_altmask", self.alt_path or "")
        s.setValue("dv_which", self.cmb_which.currentIndex())
        s.setValue("dv_scale", self.cmb_scale.currentIndex())
        s.setValue("dv_ph", self.chk_ph.isChecked())
        s.setValue("dv_art", self.chk_art.isChecked())
        s.setValue("dv_link", self.chk_link.isChecked())
        s.setValue("dv_geometry", self.saveGeometry())
        s.setValue("dv_linked", self.chk_linked.isChecked())
        s.setValue("dv_brush", self.spin_brush.value())
        s.setValue("dv_avg_m", self.spin_m.value())
        s.setValue("dv_avg_p", self.spin_p.value())

    def open(self):
        self.show()
        self.raise_()
        self.activateWindow()
        self._link(self.chk_link.isChecked())
        self.update_current()

    def closeEvent(self, ev):
        if self.edit_dirty and self.alt_mask is not None:
            r = QtWidgets.QMessageBox.question(
                self, "Edited mask", "The edited mask is not saved. Save it?",
                QtWidgets.QMessageBox.Save | QtWidgets.QMessageBox.Discard | QtWidgets.QMessageBox.Cancel)
            if r == QtWidgets.QMessageBox.Cancel or (r == QtWidgets.QMessageBox.Save and not self.save_mask()):
                ev.ignore()
                return
            self.edit_dirty = False
        super().closeEvent(ev)

    def hideEvent(self, ev):
        super().hideEvent(ev)
        self.p_cake.setXLink(None)

    def _link(self, on):
        self.p_cake.setXLink(self.win.p1 if on and self.isVisible() else None)

    def scan_updated(self, scan):
        if self.cur is not None and self.cur["key"] != scan.key:
            self._levels_key = None
            if not self.linked():
                self.own_frame = 0
        self.update_current()

    # ------------------------------------------------------------------ frame bar
    def linked(self) -> bool:
        return self.chk_linked.isChecked()

    def _range(self, f: int, n: int):
        m, p = ((self.win.avg_window()) if self.linked() else (self.spin_m.value(), self.spin_p.value()))
        return max(0, f - m), min(n - 1, f + p)

    def _sync_bar(self, f: int, n: int):
        for w_ in (self.slider, self.spin_m, self.spin_p):
            w_.blockSignals(True)
        self.slider.setMaximum(max(0, n - 1))
        self.slider.setValue(f)
        if self.linked():
            m, p = self.win.avg_window()
            self.spin_m.setValue(m)
            self.spin_p.setValue(p)
        for w_ in (self.slider, self.spin_m, self.spin_p):
            w_.blockSignals(False)
        self.spin_m.setEnabled(not self.linked())
        self.spin_p.setEnabled(not self.linked())

    def _linked_toggled(self, on):
        interlog.action("detector image: linked", "on" if on else "off")
        if not on and self.win.scan is not None:
            self.own_frame = int(self.win.frame)
        self.update_current()

    def _slider_moved(self, v):
        if self.linked():
            self.win.set_frame(int(v))        # the main window drives back through update_current
        else:
            self.own_frame = int(v)
            self.update_current()

    def step(self, d):
        self.slider.setValue(max(0, min(self.slider.maximum(), self.slider.value() + d)))

    def update_current(self):
        """Show the current frame range: the main window's (linked) or this window's own."""
        if not self.isVisible():
            return
        sc = self.win.scan
        if sc is None or sc.n_frames == 0:
            return
        n = sc.n_frames
        f = int(self.win.frame) if self.linked() else min(int(self.own_frame), n - 1)
        if f >= n:
            return
        lo, hi = self._range(f, n)
        self._sync_bar(f, n)
        self.lbl_frame.setText(f"frame {f}" + (f"  (avg {lo}–{hi}, {hi - lo + 1} frames)" if hi > lo else ""))
        want = (sc.key, f, lo, hi)
        if self.cur is not None and (self.cur["key"], self.cur["pos"], self.cur["lo"], self.cur["hi"]) == want:
            return
        self._req = want
        self._start()

    def _start(self):
        if self._busy or self._req is None:
            return
        sc = self.win.scan
        key, f, lo, hi = self._req
        if sc is None or sc.key != key:
            return
        try:
            master, n, det = raw_source(self.win, sc)
            geom = amorph2d.Geometry.from_meta(sc.meta)
        except Exception as e:  # noqa: BLE001
            self.lbl.setText(f"<span style='color:#a00'>{e}</span>")
            return
        pts = [int(sc.frame_idx[i]) for i in range(lo, hi + 1)]
        pt = int(sc.frame_idx[f])
        mref = (sc.masks[f] if f < len(sc.masks) and sc.masks[f] else sc.meta.get("mask_file", ""))
        extra = [self.win.amorphwin.ed_maskdir.text().strip()] if hasattr(self.win, "amorphwin") else []
        src = sc.source.path
        req = dict(key=key, pos=f, lo=lo, hi=hi, pt=pt, pts=pts, master=master, n=n, det=det, geom=geom,
                   mref=mref, src=src)
        self._busy = True
        self.lbl.setText(f"reading frame {f} (point #{pt})" + (f", averaging {len(pts)} frames" if len(pts) > 1 else "")
                         + " …")
        caches = (self._geo_cache, self._mask_cache, self._frame_cache)

        def job():
            try:
                gc, mc, fc = caches
                ck = (master, n, det)
                if fc.get("_key") != ck:
                    fc.clear()
                    fc["_key"] = ck
                need = [p_ for p_ in pts if p_ not in fc]
                if need:
                    fc.update(amorph2d.load_frames(master, n, need, det))
                acc, flag = None, None
                for p_ in pts:
                    a_ = fc[p_]
                    fl = (a_.astype(np.int64) >= amorph2d.FLAG_MIN) if a_.dtype.kind in "ui" else ~np.isfinite(a_)
                    v = np.where(fl, 0.0, a_.astype(np.float64))
                    acc = v if acc is None else acc + v
                    flag = fl if flag is None else (flag | fl)
                img = (acc / len(pts)).astype(np.float32)
                img[flag] = np.nan
                # keep at most FRAME_CACHE frames (≈ 18 MB each): this range's first, then the most recent
                keep = set(pts[:FRAME_CACHE])
                for k_ in [x for x in fc if x != "_key"]:
                    if len(fc) - 1 <= FRAME_CACHE:
                        break
                    if k_ not in keep:
                        fc.pop(k_, None)
                gk = (geom.dist, geom.poni1, geom.poni2, geom.rot1, geom.rot2, geom.rot3, geom.wavelength,
                      tuple(img.shape))
                if gk not in gc:
                    g2 = amorph2d.Geometry(**{**geom.__dict__, "shape": tuple(img.shape)})
                    q, chi, tth, corr = g2.arrays()
                    gc.clear()
                    gc[gk] = dict(q=q, chi=chi, corr=corr, tracer=RingTracer(q, g2.beam_pixel()), binners={})
                g = gc[gk]
                mpath = amorph2d.find_mask(mref, src, extra) or ""
                if mpath not in mc:
                    mc[mpath] = amorph2d.read_edf(mpath).astype(bool) if mpath else None
                mask = mc[mpath]
                if mask is not None and mask.shape != img.shape:
                    mask = None
                bad = flag | (mask if mask is not None else False)
                if mpath not in g["binners"]:
                    g["binners"][mpath] = amorph2d.Binner(g["q"], g["chi"], ~bad, nq=1500, nchi=360)
                B = g["binners"][mpath]
                with np.errstate(all="ignore"):
                    ic = np.where(bad, np.nan, img.astype(np.float64) / g["corr"])
                cake, cnt = B.cake(ic)
                self.sig.done.emit(req, dict(img=img, mask=mask, flag=flag, mpath=mpath, geo=g, cake=cake,
                                             cake_n=cnt, edges=B.edges))
            except Exception as e:  # noqa: BLE001
                self.sig.failed.emit(req, f"{type(e).__name__}: {e}\n{traceback.format_exc(limit=2)}")
        threading.Thread(target=job, daemon=True, name="xrdlive-detview").start()

    def _loaded(self, req, res):
        self._busy = False
        new_scan = self.cur is None or self.cur["key"] != req["key"]
        self.cur = dict(req, **res)
        self._show(reset_levels=new_scan or self._levels_key is None)
        self._draw_rings()
        interlog.log("detector image", req["key"], req["pos"], f"#{req['pt']}", f"avg {req['lo']}-{req['hi']}")
        if self._req is not None and self._req != (req["key"], req["pos"], req["lo"], req["hi"]):
            self._start()

    def _load_failed(self, req, msg):
        self._busy = False
        self.lbl.setText(f"<span style='color:#a00'>Could not read the RAW frame: {msg.splitlines()[0]}</span>")
        interlog.action("detector image failed", req["key"], msg)
        if self._req is not None and self._req != (req["key"], req["pos"], req["lo"], req["hi"]):
            self._start()

    # ------------------------------------------------------------------ drawing
    def _T(self):
        aw = getattr(self.win, "amorphwin", None)
        if aw is None or aw.res2 is None or aw.sig2 is None or self.cur is None or aw.sig2[0] != self.cur["key"]:
            return None
        return aw.res2.T if aw.res2.T.shape == self.cur["img"].shape else None

    def _show(self, reset_levels=False):
        c = self.cur
        if c is None:
            return
        T = self._T()
        self.chk_T.setEnabled(T is not None)
        img = c["img"].astype(np.float32)
        img[c["flag"]] = np.nan
        if self.chk_T.isChecked() and T is not None:
            with np.errstate(all="ignore"):
                img = img / np.where(T > 0.02, T, np.nan)
        mode = self.cmb_mask.currentIndex()
        self._ensure_alt(c["img"].shape)
        have_alt = self.alt_mask is not None
        self.cmb_which.setEnabled(have_alt)
        mask = self.active_mask()
        if mode == M_HIDE and mask is not None:
            img[mask] = np.nan
        log = self.cmb_scale.currentIndex() == 0
        with np.errstate(all="ignore"):
            disp = np.log10(np.clip(img, 0.5, None)) if log else img
        fin = np.isfinite(disp)
        valid = fin & (~mask if mask is not None else True)
        if reset_levels or self._levels_key != (c["key"], log, self.chk_T.isChecked()):
            v = disp[valid] if valid.any() else disp[fin]
            lo, hi = (np.percentile(v, [1, 99.7]) if v.size else (0, 1))
            self._levels = (float(lo), float(hi if hi > lo else lo + 1))
            self._levels_key = (c["key"], log, self.chk_T.isChecked())
        else:
            self._levels = tuple(self.hist.getLevels())
        lo = self._levels[0]
        self.img.setImage(np.where(fin, disp, lo - 1), autoLevels=False, levels=self._levels)
        self.hist.setLevels(*self._levels)
        cmp_txt = ""
        if mode == M_OVERLAY and mask is not None:
            rgba = np.zeros(mask.shape + (4,), np.ubyte)
            rgba[mask] = (255, 0, 0, 110)
            self.ov.setImage(rgba, autoLevels=False)
            self.ov.setVisible(True)
        elif mode == M_COMPARE and have_alt:
            hm = c["mask"] if c["mask"] is not None else np.zeros(c["img"].shape, bool)
            am = self.alt_mask
            rgba = np.zeros(hm.shape + (4,), np.ubyte)
            only_h, only_a, both = hm & ~am, am & ~hm, hm & am
            rgba[only_h], rgba[only_a], rgba[both] = (COMPARE_RGBA["header"], COMPARE_RGBA["loaded"],
                                                      COMPARE_RGBA["both"])
            self.ov.setImage(rgba, autoLevels=False)
            self.ov.setVisible(True)
            self.compare_counts = dict(header_only=int(only_h.sum()), loaded_only=int(only_a.sum()), both=int(both.sum()))
            cmp_txt = (f" · <span style='color:#d00'>header only {only_h.sum():,}</span>, "
                       f"<span style='color:#05f'>loaded only {only_a.sum():,}</span>, "
                       f"<span style='color:#a0c'>both {both.sum():,}</span> px")
        else:
            self.ov.setVisible(False)
            if mode == M_COMPARE:
                cmp_txt = " · <span style='color:#a00'>load a mask to compare</span>"
        # cakes of both masks (÷ T if ticked); the one in use is shown, both are integrated below
        alt_on = self.cmb_which.currentIndex() == 1 and have_alt
        g = c["geo"]
        divT = self.chk_T.isChecked() and T is not None
        if divT or have_alt:
            base = c["img"].astype(np.float64)
            base[c["flag"]] = np.nan
            with np.errstate(all="ignore"):
                ic = (base / np.where(T > 0.02, T, np.nan) if divT else base) / g["corr"]
        if divT:
            cake_h, n_h = g["binners"][c["mpath"]].cake(ic)
        else:
            cake_h, n_h = c["cake"], c["cake_n"]
        cake_a = n_a = None
        if have_alt:
            cake_a, n_a = self._cake_with(c, ic, self.alt_mask)
        cake = cake_a if alt_on else cake_h
        self._draw_integrated(c, cake_h, n_h, cake_a, n_a, log)
        with np.errstate(all="ignore"):
            cd = np.log10(np.clip(cake, 1e-3, None)) if log else cake
        cf = np.isfinite(cd)
        clo, chi_ = (np.percentile(cd[cf], [1, 99.7]) if cf.any() else (0, 1))
        e = c["edges"]
        # cake array is (χ, q): rows = χ → y, columns = q → x
        self.cake.setImage(np.where(cf, cd, clo - 1), autoLevels=False, levels=(clo, chi_))
        self.cake.setRect(QtCore.QRectF(e[0], -180, e[-1] - e[0], 360))
        self.hist_c.setLevels(clo, chi_)
        nm = os.path.basename(c["mpath"]) if c["mpath"] else "none found"
        if have_alt:
            an = os.path.basename(self.alt_path) if self.alt_path else "edited mask"
            if self.alt_path and self.edit_dirty:
                an += " (edited)"
            nm += (f" · loaded: {an}" + (" (in use)" if alt_on else ""))
        avg = f" · mean of frames {c['lo']}–{c['hi']} ({c['hi'] - c['lo'] + 1})" if c["hi"] > c["lo"] else ""
        self.lbl.setText(f"<b>{c['key']}</b> — frame {c['pos']} (point #{c['pt']}){avg} · mask: {nm}"
                         + (" · ÷ T" if self.chk_T.isChecked() and T is not None else "") + cmp_txt)

    @staticmethod
    def _ring(cake, n):
        """Integrated pattern from a cake: count-weighted mean over χ (= ring mean of the pixels)."""
        with np.errstate(all="ignore"):
            num = np.nansum(np.where(n > 0, cake * n, 0.0), axis=0)
            den = n.sum(axis=0)
            return np.where(den > 0, num / den, np.nan)

    def _draw_integrated(self, c, cake_h, n_h, cake_a, n_a, log):
        p = self.p_int
        for it in [i for i in p.listDataItems()]:
            p.removeItem(it)
        if p.legend is not None:
            p.legend.clear()
        e = c["edges"]
        qc = 0.5 * (e[1:] + e[:-1])
        Ih = self._ring(cake_h, n_h)
        self.int_curves = {"header": (qc, Ih)}
        p.setLogMode(False, log)
        def y(v):
            return np.where(v > 0, v, np.nan) if log else v
        p.plot(qc, y(Ih), pen=pg.mkPen((220, 0, 0), width=1.3), name="header mask", connect="finite")
        if cake_a is not None:
            Ia = self._ring(cake_a, n_a)
            self.int_curves["loaded"] = (qc, Ia)
            p.plot(qc, y(Ia), pen=pg.mkPen((0, 90, 255), width=1.3), name="loaded mask", connect="finite")
        # the scan's own 1D file for this frame range, scaled onto the header-mask curve (other normalisation)
        sc = self.win.scan
        if sc is not None and sc.key == c["key"] and c["hi"] < sc.n_frames:
            with np.errstate(all="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                f1 = np.nanmean(sc.I[c["lo"]:c["hi"] + 1], axis=0)
                fi = np.interp(qc, sc.q, f1, left=np.nan, right=np.nan)
                rr = Ih / fi
            ok = np.isfinite(rr) & (rr > 0)
            if ok.sum() > 20:
                k = float(np.nanmedian(rr[ok]))
                self.int_curves["file"] = (qc, fi * k)
                p.plot(qc, y(fi * k), pen=pg.mkPen((90, 90, 90), width=1, style=Qt.DashLine),
                       name="1D file (scaled)", connect="finite")

    # ------------------------------------------------------------------ mask editor
    def editing(self) -> bool:
        return self.btn_edit.isChecked() and self.cur is not None and self.alt_mask is not None and self.edit_live

    def _edit_toggled(self, on):
        self.edit_bar.setVisible(on)
        self.p_img.vb.setMouseEnabled(x=not on, y=not on)
        if on and self.cur is not None and not getattr(self, "edit_live", False):
            self._start_edit()
        self.preview.setData([], [])
        self._poly = []
        self._update_edit_label()

    def _start_edit(self):
        c = self.cur
        if c is None:
            return
        which = self.cmb_start.currentIndex()
        if which == 1 and self.alt_mask is not None:
            m = self.alt_mask.copy()
        elif which == 2 or c["mask"] is None:
            m = np.zeros(c["img"].shape, bool)
        else:
            m = c["mask"].copy()
        self.alt_mask = m
        self.alt_path = ""
        self.edit_live = True
        self.edit_dirty = False
        self.undo_stack, self.redo_stack = [], []
        self.editor.set_rect(m.shape)
        self.cmb_which.setEnabled(True)
        self.cmb_which.setCurrentIndex(1)
        self.cmb_mask.setCurrentIndex(M_COMPARE)         # red = header only, blue = added, purple = both
        interlog.action("mask editor: start", self.cmb_start.currentText(), f"{int(m.sum())} pixels")
        self._show()

    def _push_undo(self):
        self.undo_stack.append(np.packbits(self.alt_mask))
        del self.undo_stack[:-UNDO_MAX]
        self.redo_stack.clear()

    def apply_op(self, what: str, fn):
        """Change the edited mask: fn(mask) → new mask (flagged pixels stay masked in the integration)."""
        if not getattr(self, "edit_live", False):
            self._start_edit()
        if self.alt_mask is None:
            return
        new = np.asarray(fn(self.alt_mask.copy()), bool)
        if np.array_equal(new, self.alt_mask):
            return
        self._push_undo()
        d = int(new.sum()) - int(self.alt_mask.sum())
        self.alt_mask = new
        self.edit_dirty = True
        interlog.action("mask editor", what, f"{d:+d} pixels")
        self._after_edit()

    def _after_edit(self):
        self._alt_tried = True
        self._show()
        self._update_edit_label()

    def undo(self):
        if not self.undo_stack or self.alt_mask is None:
            return
        self.redo_stack.append(np.packbits(self.alt_mask))
        self.alt_mask = np.unpackbits(self.undo_stack.pop(), count=self.alt_mask.size).reshape(self.alt_mask.shape).astype(bool)
        self.edit_dirty = True
        self._after_edit()

    def redo(self):
        if not self.redo_stack or self.alt_mask is None:
            return
        self.undo_stack.append(np.packbits(self.alt_mask))
        self.alt_mask = np.unpackbits(self.redo_stack.pop(), count=self.alt_mask.size).reshape(self.alt_mask.shape).astype(bool)
        self.edit_dirty = True
        self._after_edit()

    def _update_edit_label(self):
        if self.alt_mask is None or not getattr(self, "edit_live", False):
            self.lbl_edit.setText("")
            return
        hm = self.cur["mask"] if self.cur is not None and self.cur["mask"] is not None else None
        extra = ""
        if hm is not None:
            extra = f" · vs header: +{int((self.alt_mask & ~hm).sum()):,} / −{int((hm & ~self.alt_mask).sum()):,}"
        self.lbl_edit.setText(f"edited mask: {int(self.alt_mask.sum()):,} px{extra}"
                              + (" · <b>unsaved</b>" if self.edit_dirty else ""))
        self.lbl_edit.setTextFormat(Qt.RichText)
        self.btn_undo.setEnabled(bool(self.undo_stack))
        self.btn_redo.setEnabled(bool(self.redo_stack))

    def _tool(self, shift: bool):
        t = self.cmb_tool.currentText()
        shape, act = t.split(": ")
        add = (act == "mask") != shift
        return shape, add

    def _drag(self, start, finish, xy, shift):
        shape, add = self._tool(shift)
        if shape == "brush":
            if start:
                self._push_undo()
                self._last = xy
                self._stroke0 = int(self.alt_mask.sum())
            r = float(self.spin_brush.value())
            x0, y0 = getattr(self, "_last", xy)
            n = max(1, int(np.hypot(xy[0] - x0, xy[1] - y0) / max(1.0, r / 2)))
            for t in np.linspace(0, 1, n + 1):
                d = disk_mask(self.alt_mask.shape, x0 + t * (xy[0] - x0), y0 + t * (xy[1] - y0), r)
                if add:
                    self.alt_mask |= d
                else:
                    self.alt_mask &= ~d
            self._last = xy
            self._draw_overlay_only()
            if finish:
                self.edit_dirty = True
                interlog.action("mask editor", "brush " + ("mask" if add else "unmask"),
                                f"{int(self.alt_mask.sum()) - self._stroke0:+d} pixels")
                self._after_edit()
        elif shape == "rectangle":
            if start:
                self._rect0 = xy
            x0, y0 = self._rect0
            self.preview.setData([x0, xy[0], xy[0], x0, x0], [y0, y0, xy[1], xy[1], y0])
            if finish:
                self.preview.setData([], [])
                c0, c1 = sorted((x0, xy[0]))
                r0, r1 = sorted((y0, xy[1]))
                def fn(m, a=add):
                    m[max(0, int(round(r0))):max(0, int(round(r1))), max(0, int(round(c0))):max(0, int(round(c1)))] = a
                    return m
                self.apply_op("rectangle " + ("mask" if add else "unmask"), fn)

    def _click(self, xy, double, shift):
        shape, add = self._tool(shift)
        if shape != "polygon":
            return
        if double and (not self._poly or np.hypot(xy[0] - self._poly[-1][0], xy[1] - self._poly[-1][1]) > 0.5):
            self._poly.append(xy)                      # the double-click's own point closes the polygon
        if double and len(self._poly) >= 3:
            pts = list(self._poly)
            self._poly = []
            self.preview.setData([], [])
            inside = polygon_mask(self.alt_mask.shape, pts)
            self.apply_op("polygon " + ("mask" if add else "unmask"), lambda m: (m | inside) if add else (m & ~inside))
            return
        self._poly.append(xy)
        P = np.asarray(self._poly + [self._poly[0]])
        self.preview.setData(P[:, 0], P[:, 1])

    def _draw_overlay_only(self):
        """Fast overlay refresh while a brush stroke is in progress (integration updates on release)."""
        c = self.cur
        hm = c["mask"] if c["mask"] is not None else np.zeros(c["img"].shape, bool)
        am = self.alt_mask
        rgba = np.zeros(am.shape + (4,), np.ubyte)
        if self.cmb_mask.currentIndex() == M_COMPARE:
            rgba[hm & ~am], rgba[am & ~hm], rgba[hm & am] = (COMPARE_RGBA["header"], COMPARE_RGBA["loaded"],
                                                             COMPARE_RGBA["both"])
        else:
            rgba[am] = (255, 0, 0, 110)
        self.ov.setImage(rgba, autoLevels=False)
        self.ov.setVisible(True)

    def _q_between(self):
        a, b = sorted((self.spin_q0.value(), self.spin_q1.value()))
        q = self.cur["geo"]["q"]
        return (q >= a) & (q <= b)

    def _threshold_above(self):
        v, ok = QtWidgets.QInputDialog.getDouble(self, "Mask bright pixels", "Mask pixels above (counts, shown frames):",
                                                 float(np.nanpercentile(self.cur["img"], 99.99)), 0, 1e12, 1)
        if ok:
            self.mask_above(v)

    def mask_above(self, v: float):
        self.apply_op(f"above {v:g} counts", lambda m: m | (np.nan_to_num(self.cur["img"]) > v))

    def _mask_candidates(self):
        aw = getattr(self.win, "amorphwin", None)
        if aw is None or aw.res2 is None or aw.res2.T.shape != self.cur["img"].shape:
            QtWidgets.QMessageBox.information(self, "Mask", "Run the detector check (Phase character window) first.")
            return
        self.apply_op("hot / dead candidates", lambda m: m | aw.res2.hot | aw.res2.cold)

    def save_mask(self, path: str = "") -> str:
        if self.alt_mask is None:
            return ""
        if not path:
            base = (self.cur or {}).get("mpath") or "mask.edf"
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save mask", os.path.splitext(base)[0] + "_edited.edf",
                                                            "EDF masks (*.edf)")
            if not path:
                return ""
        amorph2d.write_edf(path, self.alt_mask.astype(np.uint8))
        self.alt_path = path
        self.edit_dirty = False
        interlog.action("mask editor: saved", path, f"{int(self.alt_mask.sum())} pixels")
        self._update_edit_label()
        self._show()
        return path

    def active_mask(self):
        """The mask in use: the header's, or the loaded one (when chosen and loaded)."""
        c = self.cur
        if c is None:
            return None
        if self.cmb_which.currentIndex() == 1 and self.alt_mask is not None:
            return self.alt_mask
        return c["mask"]

    def _ensure_alt(self, shape):
        """Load the remembered extra mask once (silently skipped if missing or of another shape)."""
        if self.alt_mask is None and self.alt_path and os.path.isfile(self.alt_path) and not getattr(self, "_alt_tried", False):
            self._alt_tried = True
            try:
                m = amorph2d.read_edf(self.alt_path) != 0
                if m.shape == tuple(shape):
                    self.alt_mask = m
            except Exception:  # noqa: BLE001
                pass

    def load_mask(self, path: str) -> str:
        """Load an extra mask (.edf). Returns '' or the reason it was not used."""
        try:
            m = amorph2d.read_edf(path) != 0
        except Exception as e:  # noqa: BLE001
            return f"cannot read {os.path.basename(path)}: {e}"
        if self.cur is not None and m.shape != self.cur["img"].shape:
            return f"{os.path.basename(path)} is {m.shape[0]} × {m.shape[1]}, the detector {self.cur['img'].shape[0]} × {self.cur['img'].shape[1]}"
        self.alt_mask, self.alt_path = m, path
        self._alt_tried = True
        interlog.action("detector image: mask loaded", path, f"{int(m.sum())} pixels")
        self.cmb_which.setEnabled(True)
        if self.cmb_mask.currentIndex() == M_OFF:
            self.cmb_mask.setCurrentIndex(M_COMPARE)
        self._show()
        return ""

    def _load_mask_dialog(self):
        start = os.path.dirname(self.alt_path or (self.cur or {}).get("mpath", "") or "")
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Load a mask to compare", start, "EDF masks (*.edf);;All files (*)")
        if not path:
            return
        err = self.load_mask(path)
        if err:
            QtWidgets.QMessageBox.warning(self, "Mask", err)

    def _cake_with(self, c, ic, mask):
        """Cake of a corrected image with any mask, from one binner of all unflagged pixels (bincount only:
        fast enough to follow mask edits live)."""
        g = c["geo"]
        k = "_all_unflagged"
        if k not in g["binners"]:
            g["binners"][k] = amorph2d.Binner(g["q"], g["chi"], ~c["flag"], nq=1500, nchi=360)
        B = g["binners"][k]
        v = np.asarray(ic, np.float64).ravel()[B.idx]
        keep = np.isfinite(v) & ~np.asarray(mask, bool).ravel()[B.idx]
        flat = (B.cb * B.nq + B.qb)[keep]
        n = B.nq * B.nchi
        ssum = np.bincount(flat, weights=v[keep], minlength=n).reshape(B.nchi, B.nq)
        cnt = np.bincount(flat, minlength=n).reshape(B.nchi, B.nq)
        with np.errstate(all="ignore"):
            return np.where(cnt > 0, ssum / cnt, np.nan), cnt

    def _alt_binner(self, c):
        g = c["geo"]
        k = "loaded:" + self.alt_path
        if k not in g["binners"]:
            g["binners"][k] = amorph2d.Binner(g["q"], g["chi"], ~(c["flag"] | self.alt_mask), nq=1500, nchi=360)
        return g["binners"][k]

    def _clear_rings(self):
        for p, it in self.ring_items:
            p.removeItem(it)
        self.ring_items = []

    def _draw_rings(self):
        self._clear_rings()
        c = self.cur
        if c is None or not self.isVisible():
            return
        tr = c["geo"]["tracer"]
        qmin, qmax = float(np.nanmin(tr.qr)), float(np.nanmax(tr.qr))
        if self.chk_ph.isChecked():
            for p in self.win._enabled_phases():
                thr = max(self.win.phase_threshold(p.name), 15.0)       # like the heatmap: strong ones
                col = pg.mkColor(p.color)
                for q0, rel in zip(p.q, p.rel):
                    if rel < thr or not (qmin < q0 < qmax):
                        continue
                    x, y = tr.ring(float(q0))
                    it = pg.PlotDataItem(x, y, pen=pg.mkPen(col, width=1.2), connect="finite")
                    it.setZValue(10)
                    self.p_img.addItem(it)
                    self.ring_items.append((self.p_img, it))
                    for pl in (self.p_cake, self.p_int):
                        ln = pg.InfiniteLine(float(q0), angle=90, pen=pg.mkPen(col, width=1, style=Qt.DashLine))
                        pl.addItem(ln, ignoreBounds=True)
                        self.ring_items.append((pl, ln))
        aw = getattr(self.win, "amorphwin", None)
        if self.chk_art.isChecked() and aw is not None and aw.res1 is not None and aw.sig1 and aw.sig1[0] == c["key"]:
            for a in aw._shown_artefacts():
                rgb = self.win.ARTEFACT_COLORS.get(a.kind, (120, 120, 120))
                qc = 0.5 * (a.q0 + a.q1)
                if not (qmin < qc < qmax):
                    continue
                x, y = tr.ring(qc)
                it = pg.PlotDataItem(x, y, pen=pg.mkPen(*rgb, width=1.5 if a.used else 0.8, style=Qt.DotLine),
                                     connect="finite")
                it.setZValue(11)
                self.p_img.addItem(it)
                self.ring_items.append((self.p_img, it))
                for pl in (self.p_cake, self.p_int):
                    rg = pg.LinearRegionItem((a.q0, max(a.q1, a.q0 + 1e-3)), movable=False,
                                             brush=pg.mkBrush(*rgb, 70 if a.used else 30), pen=pg.mkPen(None))
                    pl.addItem(rg, ignoreBounds=True)
                    self.ring_items.append((pl, rg))

    def phases_changed(self):
        if self.isVisible():
            self._draw_rings()

    def show_q(self, q0: Optional[float]):
        """Dashed ring (detector) and line (cake) at q0; None hides them."""
        self.cursor_q = q0
        c = self.cur
        if q0 is None or c is None:
            self.cursor_ring.setData([], [])
            self.cake_cursor.setVisible(False)
            return
        x, y = c["geo"]["tracer"].ring(float(q0))
        self.cursor_ring.setData(x, y)
        self.cake_cursor.setPos(float(q0))
        self.cake_cursor.setVisible(True)
        self.int_cursor.setPos(float(q0))

    # ------------------------------------------------------------------ hover
    def _hover_pattern(self, pos):
        if not self.isVisible() or self.cur is None:
            return
        vb = self.win.vb1
        if not vb.sceneBoundingRect().contains(pos):
            return
        self.show_q(float(vb.mapSceneToView(pos).x()))

    def _hover_img(self, pos):
        c = self.cur
        if c is None or not self.p_img.vb.sceneBoundingRect().contains(pos):
            return
        p = self.p_img.vb.mapSceneToView(pos)
        col, row = int(np.floor(p.x())), int(np.floor(p.y()))
        img = c["img"]
        if not (0 <= row < img.shape[0] and 0 <= col < img.shape[1]):
            self.lbl_hover.setText(" ")
            return
        g = c["geo"]
        qv, chv = float(g["q"][row, col]), float(g["chi"][row, col])
        masked = bool(c["mask"][row, col]) if c["mask"] is not None else False
        alt = (f"  loaded: {'masked' if self.alt_mask[row, col] else 'unmasked'}"
               if self.alt_mask is not None and self.alt_mask.shape == img.shape else "")
        T = self._T()
        tv = f"  T {T[row, col]:.3f}" if T is not None and np.isfinite(T[row, col]) else ""
        flag = "  FLAG" if c["flag"][row, col] else ""
        cv = float(img[row, col])
        cnt = "    flag" if c["flag"][row, col] else (f"{cv:8.0f}" if c["hi"] == c["lo"] else f"{cv:8.1f}")
        self.lbl_hover.setText(f"row {row:4d} col {col:4d}  counts {cnt}"
                               f"  q {qv:7.4f} Å⁻¹  d {2 * np.pi / qv if qv > 0 else 0:7.4f} Å  χ {chv:7.2f}°"
                               f"  header: {'masked' if masked else 'unmasked'}{alt}{flag}{tv}")
        self.show_q(qv)

    def _hover_cake(self, pos):
        c = self.cur
        if c is None or not self.p_cake.vb.sceneBoundingRect().contains(pos):
            return
        p = self.p_cake.vb.mapSceneToView(pos)
        qv, chv = float(p.x()), float(p.y())
        e = c["edges"]
        k = int((qv - e[0]) / (e[1] - e[0])) if e[1] > e[0] else -1
        j = int((chv + 180) / 360 * c["cake"].shape[0])
        val = c["cake"][j, k] if 0 <= j < c["cake"].shape[0] and 0 <= k < c["cake"].shape[1] else np.nan
        self.lbl_hover.setText(f"q {qv:7.4f} Å⁻¹  χ {chv:7.2f}°  mean (solid-angle / polarisation corrected) "
                               f"{val:10.4g}" if np.isfinite(val) else f"q {qv:7.4f} Å⁻¹  χ {chv:7.2f}°  (no pixels)")
        self.show_q(qv)
