"""Comparison of diffractograms: frames pinned from any scans, drawn over the current pattern.

A pinned frame keeps its own copy of q and the (gap-filled) raw intensities, so it stays when
another scan is opened and needs no file access. It is processed with the current intensity
mode (raw / normalized / SNIP-subtracted), log setting and SNIP window, like the current frame.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from typing import List

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import processing as proc

PALETTE = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#17becf",
           "#bcbd22", "#7f7f7f", "#393b79", "#ad494a", "#637939", "#8c6d31", "#7b4173", "#3182bd"]
MAX_PINS = 64


@dataclass
class Pinned:
    key: str
    frame: int          # index in the scan (slider position)
    frame_idx: int      # frame number from the file name
    q: np.ndarray
    I: np.ndarray       # gap-filled raw intensity
    color: str
    bg: dict = field(default_factory=dict)  # SNIP window (points) -> background

    @property
    def label(self) -> str:
        return f"{self.key}  frame {self.frame} (#{self.frame_idx:04d})"

    @property
    def short(self) -> str:
        m = re.search(r"_(\d{3,6})_p\d", self.key) or re.search(r"(\d{3,6})(?!.*\d)", self.key)
        return f"{m.group(1) if m else self.key} f{self.frame}"


def parse_frames(text: str, n: int) -> List[int]:
    """'0, 40, 80-120:20, -1' -> frame indices (0-based, -1 = last), clipped to the scan."""
    out = []
    for part in re.split(r"[,\s;]+", text.strip()):
        if not part:
            continue
        m = re.fullmatch(r"(-?\d+)(?:-(\d+)(?::(\d+))?)?", part)
        if not m:
            raise ValueError(f"cannot read {part!r} (use e.g. 0, 40, 80-120:20)")
        a = int(m.group(1))
        if m.group(2) is None:
            out.append(a % n if a < 0 else a)
        else:
            out.extend(range(a, int(m.group(2)) + 1, int(m.group(3) or 1)))
    return [f for f in dict.fromkeys(out) if 0 <= f < n]


class ComparePanel(QtWidgets.QGroupBox):
    """Group box in the control dock of MainWindow `win`; draws in win.p1 and win.p3."""

    def __init__(self, win):
        super().__init__("Compare frames (any scans)")
        self.win = win
        self.pins: List[Pinned] = []
        self.items = []          # PlotDataItems in the pattern, parallel to self.pins
        self.hm_marks = []       # frame markers in the heatmap
        self._step = 0.0
        gl = QtWidgets.QGridLayout(self)
        self.btn_pin = QtWidgets.QPushButton("Pin current frame (P)")
        self.btn_pin.setToolTip("Add the frame shown now to the comparison. It stays when you open another scan.")
        self.ed_frames = QtWidgets.QLineEdit()
        self.ed_frames.setPlaceholderText("frames of this scan, e.g. 0, 40, 80-120:20")
        self.ed_frames.setToolTip("Frame positions as on the slider (0 = first, -1 = last); a-b:step for a series")
        self.btn_add = QtWidgets.QPushButton("Add")
        self.list = QtWidgets.QListWidget()
        self.list.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.list.setToolTip("Untick to hide; double-click to go to that scan and frame")
        self.list.setMinimumHeight(110)
        self.btn_remove = QtWidgets.QPushButton("Remove")
        self.btn_clear = QtWidgets.QPushButton("Clear")
        self.btn_export = QtWidgets.QPushButton("Export…")
        self.btn_export.setToolTip("Save the shown comparison curves (as displayed, without offset) to a text file")
        self.spin_off = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=5.0, value=0.0, singleStep=0.1, decimals=2)
        self.spin_off.setToolTip("Waterfall: shift each pinned curve up by this fraction of the current frame's "
                                 "range in the visible q window (0 = overlaid)")
        self.chk_current = QtWidgets.QCheckBox("show current frame")
        self.chk_current.setChecked(True)
        self.chk_legend = QtWidgets.QCheckBox("legend")
        self.chk_legend.setChecked(True)
        gl.addWidget(self.btn_pin, 0, 0, 1, 3)
        gl.addWidget(self.ed_frames, 1, 0, 1, 2)
        gl.addWidget(self.btn_add, 1, 2)
        gl.addWidget(self.list, 2, 0, 1, 3)
        gl.addWidget(self.btn_remove, 3, 0)
        gl.addWidget(self.btn_clear, 3, 1)
        gl.addWidget(self.btn_export, 3, 2)
        gl.addWidget(QtWidgets.QLabel("offset"), 4, 0)
        gl.addWidget(self.spin_off, 4, 1)
        gl.addWidget(self.chk_legend, 4, 2)
        gl.addWidget(self.chk_current, 5, 0, 1, 3)

        self.legend = pg.LegendItem(offset=(-10, 10), labelTextSize="8pt")
        self.legend.setParentItem(self.win.p1.getViewBox())
        self.legend.setVisible(False)

        self.btn_pin.clicked.connect(self.pin_current)
        self.btn_add.clicked.connect(self.add_frames)
        self.ed_frames.returnPressed.connect(self.add_frames)
        self.btn_remove.clicked.connect(self.remove_selected)
        self.btn_clear.clicked.connect(self.clear)
        self.btn_export.clicked.connect(self.export)
        self.list.itemChanged.connect(lambda *_: self.win._auto_y_full())
        self.list.itemDoubleClicked.connect(self._goto)
        self.spin_off.valueChanged.connect(lambda *_: self.win._auto_y_full())
        self.chk_current.toggled.connect(lambda *_: self.win._auto_y_full())
        self.chk_legend.toggled.connect(lambda *_: self.win._auto_y_full())

    # ------------------------------------------------------------------ pins
    def _next_color(self):
        used = {p.color for p in self.pins}
        for c in PALETTE:
            if c not in used:
                return c
        return PALETTE[len(self.pins) % len(PALETTE)]

    def _add(self, frames):
        w = self.win
        sc = w.scan
        if sc is None:
            return 0
        F = w._filled()
        have = {(p.key, p.frame) for p in self.pins}
        n = 0
        for f in frames:
            if (sc.key, f) in have:
                continue
            if len(self.pins) >= MAX_PINS:
                w.statusBar().showMessage(f"At most {MAX_PINS} pinned frames", 5000)
                break
            p = Pinned(sc.key, f, int(sc.frame_idx[f]), np.array(sc.q, float), np.array(F[f], float),
                       self._next_color())
            self.pins.append(p)
            it = QtWidgets.QListWidgetItem(p.label)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked)
            it.setForeground(QtGui.QColor(p.color))
            it.setToolTip(sc.source.path)
            self.list.blockSignals(True)
            self.list.addItem(it)
            self.list.blockSignals(False)
            curve = pg.PlotDataItem(pen=pg.mkPen(p.color, width=1.2))
            curve.setZValue(9)
            w.p1.addItem(curve, ignoreBounds=True)
            self.items.append(curve)
            n += 1
        w._auto_y_full()
        return n

    def pin_current(self):
        if self.win.scan is not None:
            self._add([self.win.frame])

    def add_frames(self):
        sc = self.win.scan
        if sc is None:
            return
        try:
            frames = parse_frames(self.ed_frames.text(), sc.n_frames)
        except ValueError as e:
            self.win.statusBar().showMessage(str(e), 6000)
            return
        n = self._add(frames)
        self.win.statusBar().showMessage(f"Pinned {n} frame(s) of {sc.key}", 4000)

    def _remove_rows(self, rows):
        for r in sorted(rows, reverse=True):
            self.win.p1.removeItem(self.items[r])
            del self.items[r], self.pins[r]
            self.list.takeItem(r)
        self.win._auto_y_full()

    def remove_selected(self):
        self._remove_rows([self.list.row(i) for i in self.list.selectedItems()])

    def clear(self):
        self._remove_rows(range(len(self.pins)))

    def _goto(self, item):
        p = self.pins[self.list.row(item)]
        w = self.win
        if w.scan is not None and w.scan.key == p.key:
            w.set_frame(p.frame)
        elif p.key in w.sources:
            w._pending_frame = (p.key, p.frame)
            w.open_scan(p.key)
        else:
            w.statusBar().showMessage(f"{p.key} is not in the watched folder any more", 5000)

    def _shown(self):
        return [(p, c) for i, (p, c) in enumerate(zip(self.pins, self.items))
                if self.list.item(i).checkState() == Qt.Checked]

    # ------------------------------------------------------------------ drawing
    def processed(self, p: Pinned) -> np.ndarray:
        w = self.win
        mode = w.cmb_mode.currentIndex()
        y = p.I.copy()
        if mode in (proc.BGSUB, proc.BGSUB_NORM):
            win = proc.window_points(p.q, w.spin_bgwin.value())
            if win not in p.bg:
                p.bg = {win: proc.snip(p.I[None, :], win)[0]}
            y = p.I - p.bg[win]
        if mode in (proc.NORM, proc.BGSUB_NORM):
            m = np.nanmedian(p.I)
            y = y / (m if m > 0 else 1.0)
        return y

    def refresh(self):
        """Redraw the pinned curves (processing, log, waterfall offset), legend and heatmap marks."""
        w = self.win
        shown = self._shown()
        w.curve.setVisible(self.chk_current.isChecked() or not shown)
        x0, x1 = w.vb1.viewRange()[0]
        # waterfall step: fraction of the current frame's range in the visible window
        step = 0.0
        if self.spin_off.value() > 0 and shown:
            ref = None
            if w.P is not None:
                m = (w.scan.q >= x0) & (w.scan.q <= x1)
                ref = w._y(w.P[w.frame][m]) if m.sum() > 1 else None
            if ref is None or not np.isfinite(ref).any():
                p0 = shown[0][0]
                m = (p0.q >= x0) & (p0.q <= x1)
                ref = w._y(self.processed(p0)[m])
            ref = ref[np.isfinite(ref)]
            if ref.size:
                step = self.spin_off.value() * float(ref.max() - ref.min())
        self._step = step
        for i, (p, c) in enumerate(zip(self.pins, self.items)):
            c.setVisible(False)
        for k, (p, c) in enumerate(shown):
            c.setData(p.q, w._y(self.processed(p)) + (k + 1) * step)
            c.setVisible(True)
        # legend
        self.legend.clear()
        if self.chk_legend.isChecked() and shown:
            if w.curve.isVisible() and w.scan is not None:
                self.legend.addItem(w.curve, f"current: {w.scan.key} f{w.frame}")
            for p, c in shown:
                self.legend.addItem(c, p.label)
            self.legend.setVisible(True)
        else:
            self.legend.setVisible(False)
        # heatmap: mark pinned frames of the open scan
        for m in self.hm_marks:
            w.p3.removeItem(m)
        self.hm_marks = []
        if w.scan is not None:
            for p, _ in shown:
                if p.key == w.scan.key:
                    ln = pg.InfiniteLine(pos=p.frame, angle=0, movable=False,
                                         pen=pg.mkPen(p.color, width=1.2, style=Qt.DashLine))
                    ln.setZValue(15)
                    w.p3.addItem(ln, ignoreBounds=True)
                    self.hm_marks.append(ln)

    def y_in_window(self, x0, x1):
        """Displayed y values of the shown pinned curves inside the q window (for auto-Y)."""
        out = []
        for p, c in self._shown():
            x, y = c.getData()
            if x is None or len(x) == 0:
                continue
            m = (x >= x0) & (x <= x1)
            out.append(y[m])
        return out

    def export(self):
        shown = self._shown()
        if not shown:
            return
        start = os.path.join(self.win.settings.value("compare_dir", os.path.expanduser("~"), str), "comparison.txt")
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export comparison", start, "Text (*.txt *.dat *.csv)")
        if not path:
            return
        self.win.settings.setValue("compare_dir", os.path.dirname(path))
        n = max(len(p.q) for p, _ in shown)
        cols, names = [], []
        for p, _ in shown:
            y = self.processed(p)
            for arr, nm in ((p.q, f"q[{p.short}]"), (y, f"I[{p.short}]")):
                col = np.full(n, np.nan)
                col[:len(arr)] = arr
                cols.append(col)
                names.append(nm.replace(" ", "_"))
        mode = self.win.cmb_mode.currentText()
        header = (f"xrdlive comparison, intensity mode: {mode} (no log, no offset)\n"
                  + "\n".join(f"{i + 1}: {p.label}  ({p.short})" for i, (p, _) in enumerate(shown)) + "\n"
                  + "\t".join(names))
        np.savetxt(path, np.column_stack(cols), delimiter="\t", header=header, fmt="%.6g")
        self.win.statusBar().showMessage(f"Saved {len(shown)} curves to {path}", 6000)
