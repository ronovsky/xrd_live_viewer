"""Scan fit browser: the saved frame-by-frame fits of whole scans, browsed like the main viewer.

A list of the fitted scans of one setup (series) on the left; on the right the Fit view of one
frame (observed, calculated, background, phases, ticks, difference, checks) with a frame slider
under it, and a strip of Rwp against frame (flagged fits in red) to see where the fit breaks down.
The slider moves over all frames of the scan and stops on fitted ones. Each frame's full fit is
read from its gzipped file in the results folder in a worker thread (no file I/O in the GUI
thread) and the last few are kept in memory.
"""
from __future__ import annotations

import os
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from typing import List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import interlog, refine
from .compare import scan_filter, scan_no
from .fitview import FitView
from .widgets import SORT_ROLE, SortTableItem

CACHE_FITS = 48


class _Loaded(QtCore.QObject):
    done = QtCore.Signal(object, object)   # (path, result dict or error string)


class ScanFitView(QtWidgets.QWidget):
    def __init__(self, panel, fitter):
        super().__init__(panel.win, Qt.Window)
        self.panel = panel
        self.win = panel.win
        self.fitter = fitter
        s = self.win.settings
        self.setWindowTitle("Scan fits — frame by frame")
        self._cache: "OrderedDict[str, dict]" = OrderedDict()
        self._want: Optional[str] = None        # path of the frame to show when its file is read
        self._pool = ThreadPoolExecutor(max_workers=1)
        self._sig = _Loaded()
        self._sig.done.connect(self._loaded)
        self._frames: List[int] = []           # fitted frames of the current scan
        self._dirty = False

        # ---- left: series and scans
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        self.cmb_setup = QtWidgets.QComboBox()
        self.cmb_setup.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.cmb_setup.setToolTip("Fits sharing method, phases, q range and options (newest first)")
        self.ed_filter = QtWidgets.QLineEdit()
        self.ed_filter.setPlaceholderText("filter scans, e.g. 101-120 or a name")
        self.ed_filter.setClearButtonEnabled(True)
        self.table = QtWidgets.QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(["Scan", "No.", "Frames", "✖"])
        self.table.horizontalHeaderItem(3).setToolTip("Frames whose fit has a ✖ check")
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.table.verticalHeader().setDefaultSectionSize(22)
        self.table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        for c in (1, 2, 3):
            self.table.horizontalHeader().setSectionResizeMode(c, QtWidgets.QHeaderView.ResizeToContents)
        self.table.setSortingEnabled(True)
        self.chk_follow = QtWidgets.QCheckBox("main viewer follows")
        self.chk_follow.setToolTip("Show the same scan and frame in the main window")
        self.chk_follow.setChecked(s.value("scanview_follow", False, bool))
        ll.addWidget(QtWidgets.QLabel("Series"))
        ll.addWidget(self.cmb_setup)
        ll.addWidget(self.ed_filter)
        ll.addWidget(self.table, 1)
        ll.addWidget(self.chk_follow)
        hint = QtWidgets.QLabel("← → previous / next fitted frame, Home / End first / last. Click the Rwp strip "
                                "to go to a frame. Fits are made in the Refinement tab (Fit scans).")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#666")
        ll.addWidget(hint)

        # ---- right: fit view, Rwp strip, frame bar
        self.view = FitView(self.win, embedded=True)
        self.strip = pg.PlotWidget(background="w")
        self.strip.setFixedHeight(90)
        self.strip.setLabel("left", "Rwp")
        self.strip.getAxis("left").setWidth(50)
        self.strip.showGrid(x=True, y=True, alpha=0.2)
        self.strip.setMouseEnabled(x=False, y=False)
        self.strip.hideButtons()
        self.strip_line = pg.InfiniteLine(0, angle=90, pen=pg.mkPen("#d62020", width=1.5))
        self.strip.scene().sigMouseClicked.connect(self._strip_clicked)
        self.btn_prev = QtWidgets.QToolButton(text="◀")
        self.btn_next = QtWidgets.QToolButton(text="▶")
        self.slider = QtWidgets.QSlider(Qt.Horizontal)
        self.slider.setToolTip("Frame (stops on fitted frames)")
        self.spin = QtWidgets.QSpinBox(prefix="frame ")
        self.lbl_frame = QtWidgets.QLabel("")
        self.lbl_frame.setMinimumWidth(260)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(self.btn_prev)
        bar.addWidget(self.slider, 1)
        bar.addWidget(self.btn_next)
        bar.addWidget(self.spin)
        bar.addWidget(self.lbl_frame)
        right = QtWidgets.QWidget()
        rl = QtWidgets.QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addWidget(self.view, 1)
        rl.addWidget(self.strip)
        rl.addLayout(bar)

        self.split = QtWidgets.QSplitter(Qt.Horizontal)
        self.split.addWidget(left)
        self.split.addWidget(right)
        self.split.setStretchFactor(1, 1)
        self.split.setSizes([300, 1300])
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.addWidget(self.split)
        self.resize(1600, 950)
        for k, w in (("scanview_geom", None), ("scanview_split", self.split)):
            v = s.value(k)
            if v is not None:
                try:
                    (w.restoreState(v) if w is not None else self.restoreGeometry(v))
                except Exception:
                    pass

        self._timer = QtCore.QTimer(self, singleShot=True, interval=500)
        self._timer.timeout.connect(self.refresh)
        fitter.changed.connect(self.schedule)
        self.cmb_setup.currentIndexChanged.connect(lambda *_: self._fill_scans())
        self.ed_filter.textChanged.connect(lambda *_: self._fill_scans())
        self.table.itemSelectionChanged.connect(self._scan_changed)
        self.slider.valueChanged.connect(self._slider_moved)
        self.spin.valueChanged.connect(self._spin_moved)
        self.btn_prev.clicked.connect(lambda: self.step(-1))
        self.btn_next.clicked.connect(lambda: self.step(1))
        for seq, fn in ((Qt.Key_Left, lambda: self.step(-1)), (Qt.Key_Right, lambda: self.step(1)),
                        (Qt.Key_Home, lambda: self.set_frame(self._frames[0]) if self._frames else None),
                        (Qt.Key_End, lambda: self.set_frame(self._frames[-1]) if self._frames else None)):
            sc = QtGui.QShortcut(QtGui.QKeySequence(seq), self)
            sc.setContext(Qt.WindowShortcut)
            sc.activated.connect(fn)

    # ------------------------------------------------------------------ public
    def open(self, sid: Optional[str] = None, key: Optional[str] = None, frame: Optional[int] = None):
        """Show the window; optionally at a series, scan and frame."""
        self.show()
        self.raise_()
        self.activateWindow()
        self.refresh()
        if sid is not None:
            self.show_frame(sid, key, frame)

    def show_frame(self, sid: str, key: Optional[str], frame: Optional[int]):
        i = self.cmb_setup.findData(sid)
        if i >= 0 and i != self.cmb_setup.currentIndex():
            self.cmb_setup.setCurrentIndex(i)
        if key is not None:
            if self.ed_filter.text() and key not in self._shown_keys():
                self.ed_filter.clear()
            self.select_scan(key)
        if frame is not None:
            self.set_frame(int(frame))

    def schedule(self):
        if self.isVisible():
            self._timer.start()
        else:
            self._dirty = True

    def showEvent(self, ev):
        super().showEvent(ev)
        if self._dirty:
            self._dirty = False
            self.refresh()

    def save_settings(self):
        s = self.win.settings
        s.setValue("scanview_geom", self.saveGeometry())
        s.setValue("scanview_split", self.split.saveState())
        s.setValue("scanview_follow", self.chk_follow.isChecked())
        self.view.save_settings()

    def shutdown(self):
        self._pool.shutdown(wait=False, cancel_futures=True)

    # ------------------------------------------------------------------ lists
    def sid(self) -> Optional[str]:
        return self.cmb_setup.currentData()

    def key(self) -> Optional[str]:
        r = self.table.currentRow()
        it = self.table.item(r, 0) if r >= 0 else None
        return it.text() if it is not None else None

    def records(self, key: Optional[str] = None) -> dict:
        return self.fitter.store.get(self.sid() or "", {}).get(key or self.key() or "", {})

    def refresh(self):
        f = self.fitter
        sids = [sid for sid in f.store if f.store[sid]]
        sids.sort(key=lambda sid: -f.setups.get(sid, {}).get("t", 0.0))
        cur = self.cmb_setup.currentData()
        self.cmb_setup.blockSignals(True)
        self.cmb_setup.clear()
        for sid in sids:
            lab = f.setups.get(sid, {}).get("label", sid)
            self.cmb_setup.addItem(f"{lab} — {len(f.store[sid])} scans", sid)
            self.cmb_setup.setItemData(self.cmb_setup.count() - 1, lab, Qt.ToolTipRole)
        i = self.cmb_setup.findData(cur)
        self.cmb_setup.setCurrentIndex(i if i >= 0 else (0 if sids else -1))
        self.cmb_setup.blockSignals(False)
        self._fill_scans()

    def _shown_keys(self) -> List[str]:
        return [self.table.item(r, 0).text() for r in range(self.table.rowCount())]

    def _fill_scans(self):
        data = self.fitter.store.get(self.sid() or "", {})
        keys = [k for k in scan_filter(self.ed_filter.text(), sorted(data)) if self.win.sample_shown(k)]
        cur = self.key() or (self.win.scan.key if self.win.scan is not None else None)
        t = self.table
        t.blockSignals(True)
        t.setSortingEnabled(False)
        t.setRowCount(len(keys))
        for r, k in enumerate(keys):
            recs = data[k]
            no = scan_no(k)
            n_bad = sum(1 for x in recs.values() if not x.get("ok") or x.get("n_bad"))
            for c, (txt, sk) in enumerate(((k, None), (no, float(no) if no.isdigit() else None),
                                           (str(len(recs)), len(recs)), (str(n_bad) if n_bad else "", n_bad))):
                it = SortTableItem(txt)
                if sk is not None:
                    it.setData(SORT_ROLE, float(sk))
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                if c == 3 and n_bad:
                    it.setForeground(QtGui.QColor("#c00"))
                t.setItem(r, c, it)
        t.setSortingEnabled(True)
        if t.horizontalHeader().sortIndicatorSection() < 0 or not getattr(self, "_sorted", False):
            t.sortItems(1, Qt.DescendingOrder)
            self._sorted = True
        t.blockSignals(False)
        if not self.select_scan(cur) and t.rowCount():
            t.selectRow(0)
        self._scan_changed(keep=True)

    def samples_changed(self):
        """Samples ticked in the scan list changed: the list shows their scans only."""
        if self.isVisible():
            self._fill_scans()
        else:
            self._dirty = True

    def select_scan(self, key: Optional[str]) -> bool:
        if not key:
            return False
        for r in range(self.table.rowCount()):
            if self.table.item(r, 0).text() == key:
                if self.table.currentRow() != r:
                    self.table.selectRow(r)
                return True
        return False

    # ------------------------------------------------------------------ frames
    def _scan_changed(self, keep=False):
        recs = self.records()
        frames = sorted(recs)
        same = keep and frames[:len(self._frames)] == self._frames and self._frames
        self._frames = frames
        n = max([int(x.get("n_frames") or 0) for x in recs.values()] + [max(frames) + 1 if frames else 1])
        cur = self.slider.value()
        for w in (self.slider, self.spin):
            w.blockSignals(True)
            w.setRange(0, max(0, n - 1))
            w.blockSignals(False)
        self._draw_strip(recs)
        if not frames:
            self.view.set_result(None, "No fitted frames in this series.")
            self.lbl_frame.setText("")
            return
        if same and cur in recs:
            self._update_label(cur)
            return
        want = cur if cur in recs else None
        if want is None and self.win.scan is not None and self.win.scan.key == self.key():
            want = self.win.frame
        self.set_frame(want if want is not None else frames[0], force=True)

    def nearest(self, v: int) -> Optional[int]:
        if not self._frames:
            return None
        a = np.asarray(self._frames)
        return int(a[np.argmin(np.abs(a - v))])

    def step(self, d: int):
        if not self._frames:
            return
        cur = self.slider.value()
        if d > 0:
            nxt = [f for f in self._frames if f > cur]
            self.set_frame(nxt[0] if nxt else self._frames[-1])
        else:
            prv = [f for f in self._frames if f < cur]
            self.set_frame(prv[-1] if prv else self._frames[0])

    def _slider_moved(self, v):
        self.set_frame(self.nearest(v))

    def _spin_moved(self, v):
        self.set_frame(self.nearest(v))

    def set_frame(self, frame: Optional[int], force=False):
        if frame is None:
            return
        frame = self.nearest(int(frame))
        if frame is None:
            return
        changed = frame != self.slider.value() or force
        for w in (self.slider, self.spin):
            w.blockSignals(True)
            w.setValue(frame)
            w.blockSignals(False)
        self.strip_line.setValue(frame)
        self._update_label(frame)
        if changed or self.view.res is None or self.view.res.get("frame") != frame:
            self._show(self.key(), frame)
            if self.chk_follow.isChecked() and self.key():
                self.panel.trends.goto(self.key(), frame, fits=False)

    def current_frame(self) -> int:
        return self.slider.value()

    def _update_label(self, frame: int):
        recs = self.records()
        rec = recs.get(frame) or {}
        i = self._frames.index(frame) + 1 if frame in self._frames else 0
        rw = f", Rwp {rec['rwp']:.4f}" if rec.get("rwp") is not None else ""
        avg = f" (avg {rec['lo']}–{rec['hi']})" if rec.get("hi", 0) > rec.get("lo", 0) else ""
        self.lbl_frame.setText(f"{i} of {len(self._frames)} fitted{avg}{rw}")

    def _draw_strip(self, recs: dict):
        p = self.strip
        p.clear()
        p.addItem(self.strip_line)
        fr = np.array(sorted(recs), float)
        if not len(fr):
            return
        rw = np.array([recs[int(f)].get("rwp") if recs[int(f)].get("rwp") is not None else np.nan for f in fr], float)
        bad = np.array([bool(not recs[int(f)].get("ok") or recs[int(f)].get("n_bad")) for f in fr])
        p.addItem(pg.PlotDataItem(fr, rw, pen=pg.mkPen("#888", width=1), connect="finite"))
        if (~bad).any():
            p.addItem(pg.ScatterPlotItem(fr[~bad], rw[~bad], size=5, pen=None, brush=pg.mkBrush("#1f4fbf")))
        if bad.any():
            p.addItem(pg.ScatterPlotItem(fr[bad], np.where(np.isfinite(rw[bad]), rw[bad], np.nanmin(rw) if np.isfinite(rw).any() else 0),
                                         size=7, pen=pg.mkPen("#c00"), brush=pg.mkBrush("#c00"), symbol="x"))
        n = self.slider.maximum()
        p.setXRange(-0.5, n + 0.5, padding=0)

    def _strip_clicked(self, ev):
        vb = self.strip.getPlotItem().vb
        if not self.strip.sceneBoundingRect().contains(ev.scenePos()) and not vb.sceneBoundingRect().contains(ev.scenePos()):
            return
        x = vb.mapSceneToView(ev.scenePos()).x()
        self.set_frame(int(round(x)))

    # ------------------------------------------------------------------ loading
    def _show(self, key: Optional[str], frame: int):
        sid = self.sid()
        rec = self.records(key).get(frame)
        if not key or not sid or rec is None:
            return
        if not rec.get("ok"):
            self._want = None
            self.view.set_result(None, f"{key} frame {frame}: fit failed — {rec.get('error', '')}")
            return
        if not rec.get("curves"):
            self._want = None
            self.view.set_result(None, f"{key} frame {frame}: fitted before curves were saved (before v0.18). "
                                       "Fit this scan again with the same settings: only such frames are refitted.")
            return
        path = refine.curves_path(self.panel.results_dir(), key, sid, frame)
        self._want = path
        if path in self._cache:
            self._cache.move_to_end(path)
            self._set(self._cache[path], key, frame)
            return
        self.view.lbl_title.setText(f"{key} frame {frame}: reading…")
        self._pool.submit(self._read, path)

    def _read(self, path: str):
        try:
            res = refine.load_fit(path)
        except Exception as e:      # noqa: BLE001 - shown to the user
            res = f"{type(e).__name__}: {e}"
        self._sig.done.emit(path, res)

    def _loaded(self, path, res):
        if isinstance(res, dict):
            self._cache[path] = res
            while len(self._cache) > CACHE_FITS:
                self._cache.popitem(last=False)
        if path != self._want:
            return
        if isinstance(res, dict):
            self._set(res, res.get("key"), res.get("frame"))
        else:
            self.view.set_result(None, f"cannot read {os.path.basename(path)}: {res}")

    def _set(self, res: dict, key, frame):
        self.view.set_result(res)
        interlog.log("view", "scan fit view", key, f"frame {frame}")
