"""Detector image window: the RAW 2D frame behind the frame shown in the main window.

* Follows the main window's scan and frame (frames are read in a worker thread through the Bliss
  master; the newest request wins, so dragging the slider stays fluent).
* Detector view: the frame with the mask off, as a red overlay, or hiding the masked pixels; log or
  linear; optionally divided by the transmission map T of the last detector check (Phase character
  window), which removes the Soller honeycomb and the attenuation of the upper module rows.
* Cake view (q × χ) with its q axis linked to the main pattern: zooming the pattern zooms the cake, so a
  feature in the 1D pattern can be followed to where it comes from around the ring.
* Rings: the reference phases enabled in the main window (with their per-phase thresholds), the
  suspected artefacts of the Phase character window, and the q under the mouse in the main pattern.
* Hover: pixel, counts, q, χ, d, masked or not, T.
"""
from __future__ import annotations

import os
import threading
import traceback
from typing import Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets
from PySide6.QtCore import Qt, QObject, Signal

from . import amorph2d, interlog
from . import samples as smp

MASK_MODES = ("mask off", "mask as red overlay", "hide masked pixels")
SCALES = ("log", "linear")
N_RAYS = 720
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
        for w_ in (self.cmb_mask, self.cmb_scale, self.chk_T, self.chk_ph, self.chk_art, self.chk_link, self.btn_auto):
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

        # ---------------------------------------------------------- views
        self.tabs = QtWidgets.QTabWidget()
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
        self.hist = pg.HistogramLUTItem()
        self.hist.setImageItem(self.img)
        self.hist.gradient.loadPreset("viridis")
        self.gw.addItem(self.hist)
        self.cursor_ring = pg.PlotDataItem(pen=pg.mkPen("w", width=1.5, style=Qt.DashLine), connect="finite")
        self.cursor_ring.setZValue(20)
        self.p_img.addItem(self.cursor_ring)
        self.tabs.addTab(self.gw, "Detector")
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
        self.tabs.addTab(self.gw_cake, "Cake (q × χ)")
        self.lbl_hover = QtWidgets.QLabel(" ")
        self.lbl_hover.setStyleSheet("font-family: Consolas; color:#333")

        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(top)
        lay.addLayout(bar)
        lay.addWidget(self.tabs, 1)
        lay.addWidget(self.lbl_hover)
        geo = s.value("dv_geometry")
        if geo is not None:
            self.restoreGeometry(geo)
        else:
            self.resize(1000, 900)
        self.p_img.scene().sigMouseMoved.connect(self._hover_img)
        self.p_cake.scene().sigMouseMoved.connect(self._hover_cake)
        win.pw.scene().sigMouseMoved.connect(self._hover_pattern)

    # ------------------------------------------------------------------ plumbing
    def save_settings(self):
        s = self.win.settings
        s.setValue("dv_mask", self.cmb_mask.currentIndex())
        s.setValue("dv_scale", self.cmb_scale.currentIndex())
        s.setValue("dv_ph", self.chk_ph.isChecked())
        s.setValue("dv_art", self.chk_art.isChecked())
        s.setValue("dv_link", self.chk_link.isChecked())
        s.setValue("dv_geometry", self.saveGeometry())
        s.setValue("dv_linked", self.chk_linked.isChecked())
        s.setValue("dv_avg_m", self.spin_m.value())
        s.setValue("dv_avg_p", self.spin_p.value())

    def open(self):
        self.show()
        self.raise_()
        self.activateWindow()
        self._link(self.chk_link.isChecked())
        self.update_current()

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
                                             edges=B.edges))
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
        mask = c["mask"]
        if mode == 2 and mask is not None:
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
        if mode == 1 and mask is not None:
            rgba = np.zeros(mask.shape + (4,), np.ubyte)
            rgba[mask] = (255, 0, 0, 110)
            self.ov.setImage(rgba, autoLevels=False)
            self.ov.setVisible(True)
        else:
            self.ov.setVisible(False)
        # cake
        cake = c["cake"]
        if self.chk_T.isChecked() and T is not None:
            # recompute on the T-divided image (fast: binner cached)
            g = c["geo"]
            B = g["binners"][c["mpath"]]
            with np.errstate(all="ignore"):
                ic = img.astype(np.float64) / g["corr"]
            cake, _ = B.cake(ic)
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
        avg = f" · mean of frames {c['lo']}–{c['hi']} ({c['hi'] - c['lo'] + 1})" if c["hi"] > c["lo"] else ""
        self.lbl.setText(f"<b>{c['key']}</b> — frame {c['pos']} (point #{c['pt']}){avg} · mask: {nm}"
                         + (" · ÷ T" if self.chk_T.isChecked() and T is not None else ""))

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
                    ln = pg.InfiniteLine(float(q0), angle=90, pen=pg.mkPen(col, width=1, style=Qt.DashLine))
                    self.p_cake.addItem(ln)
                    self.ring_items.append((self.p_cake, ln))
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
                rg = pg.LinearRegionItem((a.q0, max(a.q1, a.q0 + 1e-3)), movable=False,
                                         brush=pg.mkBrush(*rgb, 70 if a.used else 30), pen=pg.mkPen(None))
                self.p_cake.addItem(rg)
                self.ring_items.append((self.p_cake, rg))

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
        T = self._T()
        tv = f"  T {T[row, col]:.3f}" if T is not None and np.isfinite(T[row, col]) else ""
        flag = "  FLAG" if c["flag"][row, col] else ""
        cv = float(img[row, col])
        cnt = "    flag" if c["flag"][row, col] else (f"{cv:8.0f}" if c["hi"] == c["lo"] else f"{cv:8.1f}")
        self.lbl_hover.setText(f"row {row:4d} col {col:4d}  counts {cnt}"
                               f"  q {qv:7.4f} Å⁻¹  d {2 * np.pi / qv if qv > 0 else 0:7.4f} Å  χ {chv:7.2f}°"
                               f"  {'masked' if masked else 'unmasked'}{flag}{tv}")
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
