"""Comparison of diffractograms: frames pinned from any scans, drawn over the current pattern.

A pinned frame keeps its own copy of q and the (gap-filled) raw intensities, so it stays when
another scan is opened. It can be an average of a window of frames around it (frame f, m before
and p after: frames f-m … f+p). It is processed with the current intensity mode (raw /
normalized / SNIP-subtracted), log setting and SNIP window, like the current frame.

Data of the open scan come from memory; frames of other scans are read in the backend thread
(only the frames needed). A pin whose window is not complete yet (scan still running) is
completed as the scan grows. An automatic rule can pin chosen frames of every new scan.
"""
from __future__ import annotations

import itertools
import json
import os
import re
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import interlog
from . import processing as proc

PALETTE = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#17becf",
           "#bcbd22", "#7f7f7f", "#393b79", "#ad494a", "#637939", "#8c6d31", "#7b4173", "#3182bd"]
MAX_PINS = 64
MAX_WIN = 500
_ids = itertools.count(1)


def scan_no(key: str) -> str:
    m = re.search(r"_(\d{3,6})_p\d", key) or re.search(r"(\d{3,6})(?!.*\d)", key)
    return m.group(1) if m else key


@dataclass
class Pinned:
    key: str
    frame: int          # centre frame: index in the scan (slider position)
    color: str
    minus: int = 0      # frames averaged before the centre
    plus: int = 0       # frames averaged after the centre
    auto: bool = False  # added by the automatic rule for new scans
    id: int = field(default_factory=lambda: next(_ids))
    q: Optional[np.ndarray] = None
    I: Optional[np.ndarray] = None   # gap-filled raw intensity (mean over the frames used)
    frame_idx: int = 0  # frame number from the file name (centre frame)
    lo: int = -1        # frames actually averaged: lo … hi (n of them)
    hi: int = -1
    n: int = 0
    n_frames: int = 0   # frames the scan had when the data were taken
    gen: int = 0        # bumped when the window changes; older results are dropped
    pending: bool = False
    error: str = ""
    bg: dict = field(default_factory=dict)  # SNIP window (points) -> background

    @property
    def want_lo(self) -> int:
        return max(0, self.frame - self.minus)

    @property
    def want_hi(self) -> int:
        return self.frame + self.plus

    @property
    def averaged(self) -> bool:
        return self.minus > 0 or self.plus > 0

    @property
    def complete(self) -> bool:
        return (self.q is not None and self.lo == self.want_lo and self.hi == self.want_hi
                and self.n == self.want_hi - self.want_lo + 1)

    def set_data(self, q, I, lo, hi, n, n_frames, frame_idx=None):
        self.q, self.I = np.asarray(q, float), np.asarray(I, float)
        self.lo, self.hi, self.n, self.n_frames = int(lo), int(hi), int(n), int(n_frames)
        if frame_idx is not None:
            self.frame_idx = int(frame_idx)
        self.bg = {}
        self.error = ""

    @property
    def window_text(self) -> str:
        if not self.averaged:
            return ""
        return f"avg {self.want_lo}–{self.want_hi} (−{self.minus}/+{self.plus})"

    @property
    def label(self) -> str:
        s = ("[auto] " if self.auto else "") + f"{self.key}  frame {self.frame}"
        if self.q is not None and not self.averaged:
            s += f" (#{self.frame_idx:04d})"
        if self.averaged:
            s += "  " + self.window_text
        if self.q is None:
            s += "  — " + (self.error or ("loading…" if self.pending else "waiting for frames"))
        elif not self.complete:
            s += f"  — have {self.lo}–{self.hi} ({self.n} frames), waiting for more"
        return s

    @property
    def short(self) -> str:
        s = f"{scan_no(self.key)} f{self.frame}"
        if self.averaged:
            s += f"[{self.want_lo}-{self.want_hi}]"
        return s


def parse_frames(text: str, n: Optional[int]) -> List[int]:
    """'0, 40, 80-120:20, -1' -> frame indices (0-based, -1 = last), clipped to a scan of n frames.

    With n = None (frames of scans that do not exist yet) nothing is clipped and negative
    frames are refused.
    """
    out = []
    for part in re.split(r"[,\s;]+", text.strip()):
        if not part:
            continue
        m = re.fullmatch(r"(-?\d+)(?:-(\d+)(?::(\d+))?)?", part)
        if not m:
            raise ValueError(f"cannot read {part!r} (use e.g. 0, 40, 80-120:20)")
        a = int(m.group(1))
        if m.group(2) is None:
            if a < 0 and n is None:
                raise ValueError(f"{part}: counting from the end (-1 = last) needs a finished scan; "
                                 "give frame numbers")
            out.append(a % n if a < 0 else a)
        else:
            out.extend(range(a, int(m.group(2)) + 1, int(m.group(3) or 1)))
    return [f for f in dict.fromkeys(out) if f >= 0 and (n is None or f < n)]


def scan_filter(text: str, keys: Iterable[str]) -> List[str]:
    """Scans matching '101-120, 125, sample_A': numbers and ranges match the scan number,
    anything else is a part of the name (case ignored). Empty text matches all."""
    keys = list(keys)
    parts = [p for p in re.split(r"[,;\s]+", text.strip()) if p]
    if not parts:
        return keys
    nums, words = set(), []
    for p in parts:
        m = re.fullmatch(r"(\d+)(?:-(\d+))?", p)
        if m:
            a, b = int(m.group(1)), int(m.group(2) or m.group(1))
            nums.update(range(min(a, b), max(a, b) + 1))
        else:
            words.append(p.lower())
    out = []
    for k in keys:
        no = scan_no(k)
        if (no.isdigit() and int(no) in nums) or any(w in k.lower() for w in words):
            out.append(k)
    return out


# =========================================================================== dialog
class ApplyDialog(QtWidgets.QDialog):
    """Pin the same frames (and averaging window) in many scans, and optionally in new scans."""

    def __init__(self, parent, sources: Dict, frames: str, minus: int, plus: int, auto: dict):
        super().__init__(parent)
        self.setWindowTitle("Pin frames in other scans")
        self.resize(460, 560)
        self.sources = sources
        lay = QtWidgets.QVBoxLayout(self)
        form = QtWidgets.QGridLayout()
        self.ed_frames = QtWidgets.QLineEdit(frames)
        self.ed_frames.setPlaceholderText("e.g. 15  or  0, 40, 80-120:20")
        self.spin_minus = QtWidgets.QSpinBox(minimum=0, maximum=MAX_WIN, value=minus)
        self.spin_plus = QtWidgets.QSpinBox(minimum=0, maximum=MAX_WIN, value=plus)
        self.spin_minus.setPrefix("−")
        self.spin_plus.setPrefix("+")
        form.addWidget(QtWidgets.QLabel("Frames"), 0, 0)
        form.addWidget(self.ed_frames, 0, 1, 1, 3)
        form.addWidget(QtWidgets.QLabel("Average"), 1, 0)
        form.addWidget(self.spin_minus, 1, 1)
        form.addWidget(self.spin_plus, 1, 2)
        self.lbl_win = QtWidgets.QLabel()
        form.addWidget(self.lbl_win, 1, 3)
        lay.addLayout(form)

        lay.addWidget(QtWidgets.QLabel("Scans (type numbers like 101-120 or part of a name, Enter ticks them):"))
        self.ed_filter = QtWidgets.QLineEdit()
        self.ed_filter.setPlaceholderText("filter: 101-120, 125, sample_A")
        lay.addWidget(self.ed_filter)
        self.list = QtWidgets.QListWidget()
        for k in sorted(sources):
            it = QtWidgets.QListWidgetItem(f"{k}   ({sources[k].n_frames} frames)")
            it.setData(Qt.UserRole, k)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Unchecked)
            self.list.addItem(it)
        lay.addWidget(self.list, 1)
        row = QtWidgets.QHBoxLayout()
        self.btn_tick = QtWidgets.QPushButton("Tick shown")
        self.btn_untick = QtWidgets.QPushButton("Untick all")
        row.addWidget(self.btn_tick)
        row.addWidget(self.btn_untick)
        row.addStretch(1)
        lay.addLayout(row)

        box = QtWidgets.QGroupBox("New scans")
        bl = QtWidgets.QGridLayout(box)
        self.chk_auto = QtWidgets.QCheckBox("Also pin these frames in every new scan, as it comes in")
        self.chk_auto.setChecked(bool(auto.get("on")))
        self.spin_keep = QtWidgets.QSpinBox(minimum=1, maximum=50, value=int(auto.get("keep", 10)))
        self.spin_keep.setSuffix(" newest scans")
        bl.addWidget(self.chk_auto, 0, 0, 1, 2)
        bl.addWidget(QtWidgets.QLabel("keep the pins of the"), 1, 0)
        bl.addWidget(self.spin_keep, 1, 1)
        lay.addWidget(box)

        self.lbl_info = QtWidgets.QLabel()
        self.lbl_info.setWordWrap(True)
        lay.addWidget(self.lbl_info)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.button(QtWidgets.QDialogButtonBox.Ok).setText("Pin")
        bb.accepted.connect(self._accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.bb = bb

        self.ed_filter.textChanged.connect(self._filter)
        self.ed_filter.returnPressed.connect(self.tick_shown)
        self.btn_tick.clicked.connect(self.tick_shown)
        self.btn_untick.clicked.connect(lambda: self._set_all(Qt.Unchecked))
        for sig in (self.ed_frames.textChanged, self.spin_minus.valueChanged, self.spin_plus.valueChanged,
                    self.list.itemChanged, self.chk_auto.toggled):
            sig.connect(lambda *_: self._update_info())
        self._update_info()

    def _filter(self, text):
        keep = set(scan_filter(text, self.sources))
        for i in range(self.list.count()):
            it = self.list.item(i)
            it.setHidden(it.data(Qt.UserRole) not in keep)

    def tick_shown(self):
        self.list.blockSignals(True)
        for i in range(self.list.count()):
            it = self.list.item(i)
            if not it.isHidden():
                it.setCheckState(Qt.Checked)
        self.list.blockSignals(False)
        self._update_info()

    def _set_all(self, state):
        self.list.blockSignals(True)
        for i in range(self.list.count()):
            self.list.item(i).setCheckState(state)
        self.list.blockSignals(False)
        self._update_info()

    def keys(self) -> List[str]:
        return [self.list.item(i).data(Qt.UserRole) for i in range(self.list.count())
                if self.list.item(i).checkState() == Qt.Checked]

    def _update_info(self):
        m, p = self.spin_minus.value(), self.spin_plus.value()
        self.lbl_win.setText("single frame" if m == p == 0 else f"= frames f−{m} … f+{p} ({m + p + 1})")
        try:
            frames = parse_frames(self.ed_frames.text(), None if self.chk_auto.isChecked() else 10 ** 9)
            err = "" if frames else "no frames given"
        except ValueError as e:
            frames, err = [], str(e)
        keys = self.keys()
        if err:
            msg = f"<span style='color:#c00'>{err}</span>"
        else:
            msg = f"{len(keys)} scans ticked × {len(frames)} frame(s)."
            if self.chk_auto.isChecked():
                msg += " New scans will get the same pins automatically."
        self.lbl_info.setText(msg)
        self.bb.button(QtWidgets.QDialogButtonBox.Ok).setEnabled(
            not err and (bool(keys) or self.chk_auto.isChecked()))

    def _accept(self):
        self.accept()

    def result_dict(self) -> dict:
        return dict(frames=self.ed_frames.text().strip(), minus=self.spin_minus.value(),
                    plus=self.spin_plus.value(), keys=self.keys(), auto=self.chk_auto.isChecked(),
                    keep=self.spin_keep.value())


# =========================================================================== panel
class FrameFetcher:
    """Mixin: keeps the data of a list of Pinned (`self.pins`) filled. Frames of the open scan come
    from memory, others from the backend thread; windows not complete yet are completed as the
    scans grow. Hooks: `_target_changed(p)` after a pin got data or state, `_batch_done()`."""

    win = None
    pins: List[Pinned]

    def _target_changed(self, p: Pinned):
        pass

    def _batch_done(self):
        pass

    def _fill(self, pins: List[Pinned]):
        """Get the data of these pins: from memory for the open scan, else from the backend."""
        w = self.win
        jobs = []
        for p in pins:
            if w.scan is not None and p.key == w.scan.key:
                self._compute_local(p)
            else:
                p.pending = True
                jobs.append(dict(id=p.id, gen=p.gen, key=p.key, frame=p.frame, lo=p.want_lo, hi=p.want_hi))
                self._target_changed(p)
        if jobs:
            w.sigFetch.emit(jobs)
        self._batch_done()

    def _compute_local(self, p: Pinned):
        sc = self.win.scan
        F = self.win._filled()
        n = sc.n_frames
        lo, hi = p.want_lo, min(p.want_hi, n - 1)
        if lo <= hi:
            c = p.frame if p.frame < n else lo
            p.set_data(sc.q, F[lo:hi + 1].mean(axis=0), lo, hi, hi - lo + 1, n, sc.frame_idx[c])
        p.n_frames = n
        p.pending = False
        self._target_changed(p)

    def on_fetched(self, results):
        """Backend results (GUI thread)."""
        byid = {p.id: p for p in self.pins}
        for r in results:
            p = byid.get(r["id"])
            if p is None or r["gen"] != p.gen:
                continue
            p.pending = False
            p.n_frames = max(p.n_frames, int(r.get("n_frames", 0)))
            if r.get("ok"):
                if p.q is None or r["n"] >= p.n:
                    p.set_data(r["q"], r["I"], r["lo"], r["hi"], r["n"], r["n_frames"], r.get("frame_idx"))
            elif r.get("error"):
                p.error = r["error"]
            self._target_changed(p)
        self._batch_done()

    def complete_growing(self, srcs: Dict):
        """Folder poll found changes: complete growing pins of other scans."""
        cur = self.win.scan.key if self.win.scan is not None else None
        todo = [p for p in self.pins if not p.complete and not p.pending and p.key != cur
                and p.key in srcs and srcs[p.key].n_frames > p.n_frames]
        if todo:
            self._fill(todo)

    def scan_updated(self, scan):
        """The open scan was (re)loaded: complete its pins that still miss frames."""
        todo = [p for p in self.pins if p.key == scan.key and (not p.complete or p.n_frames == 0)]
        for p in todo:
            self._compute_local(p)
        if todo:
            self._batch_done()


class ComparePanel(QtWidgets.QGroupBox, FrameFetcher):
    """Group box in the control dock of MainWindow `win`; draws in win.p1 and win.p3."""

    def __init__(self, win):
        super().__init__("Compare frames (any scans)")
        self.win = win
        self.pins: List[Pinned] = []
        self.items = []          # PlotDataItems in the pattern, parallel to self.pins
        self.hm_marks = []       # frame markers in the heatmap
        self._step = 0.0
        self._touched = False    # pins added/removed in this session (then the saved list is replaced)
        self._saved_state = None
        self.restore_box = None
        try:
            self.auto = json.loads(win.settings.value("cmp_auto", "{}", str))
        except Exception:
            self.auto = {}
        self.auto = dict(dict(on=False, frames="", minus=0, plus=0, keep=10), **self.auto)

        gl = QtWidgets.QGridLayout(self)
        self.btn_pin = QtWidgets.QPushButton("Pin current frame (P)")
        self.btn_pin.setToolTip("Add the curve shown now to the comparison, averaged as set next to the frame "
                                "slider. It stays when you open another scan.")
        self.ed_frames = QtWidgets.QLineEdit()
        self.ed_frames.setPlaceholderText("frames of this scan, e.g. 0, 40, 80-120:20")
        self.ed_frames.setToolTip("Frame positions as on the slider (0 = first, -1 = last); a-b:step for a series")
        self.btn_add = QtWidgets.QPushButton("Add")
        self.list = QtWidgets.QListWidget()
        self.list.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.list.setToolTip("Untick to hide; double-click to go to that scan and frame; right-click to change "
                             "the averaging of the selected pins and more")
        self.list.setMinimumHeight(60)
        self.list.setContextMenuPolicy(Qt.CustomContextMenu)
        self.btn_remove = QtWidgets.QPushButton("Remove")
        self.btn_clear = QtWidgets.QPushButton("Clear")
        self.btn_export = QtWidgets.QPushButton("Export…")
        self.btn_export.setToolTip("Save the shown comparison curves (as displayed, without offset) to a text file")
        self.btn_apply = QtWidgets.QPushButton("Pin in other scans…")
        self.btn_apply.setToolTip("Pin the selected frames (same frame numbers and averaging window) in many "
                                  "scans at once, e.g. scans 101-120, and optionally in every new scan")
        self.chk_auto = QtWidgets.QCheckBox()
        self.chk_auto.setToolTip("Pin these frames automatically in every new scan as it comes in. "
                                 "Set them with 'Pin in other scans…'.")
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
        gl.addWidget(self.list, 3, 0, 1, 3)
        gl.addWidget(self.btn_remove, 4, 0)
        gl.addWidget(self.btn_clear, 4, 1)
        gl.addWidget(self.btn_export, 4, 2)
        gl.addWidget(self.btn_apply, 5, 0, 1, 3)
        gl.addWidget(self.chk_auto, 6, 0, 1, 3)
        gl.addWidget(QtWidgets.QLabel("offset"), 7, 0)
        gl.addWidget(self.spin_off, 7, 1)
        gl.addWidget(self.chk_legend, 7, 2)
        gl.addWidget(self.chk_current, 8, 0, 1, 3)
        gl.setRowStretch(3, 1)   # the list takes the height when the panel is made taller

        self.legend = pg.LegendItem(offset=(-10, 10), labelTextSize="8pt")
        self.legend.setParentItem(self.win.p1.getViewBox())
        self.legend.setVisible(False)
        self._update_auto_text()

        self.btn_pin.clicked.connect(self.pin_current)
        self.btn_add.clicked.connect(self.add_frames)
        self.ed_frames.returnPressed.connect(self.add_frames)
        self.btn_remove.clicked.connect(self.remove_selected)
        self.btn_clear.clicked.connect(self.clear)
        self.btn_export.clicked.connect(self.export)
        self.btn_apply.clicked.connect(self.open_apply_dialog)
        self.chk_auto.clicked.connect(self._auto_clicked)
        self.list.itemChanged.connect(lambda *_: self.win._auto_y_full())
        self.list.itemDoubleClicked.connect(self._goto)
        self.list.customContextMenuRequested.connect(self._context_menu)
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

    def _new_pin(self, key, frame, minus, plus, auto=False) -> Optional[Pinned]:
        if any(p.key == key and p.frame == frame and p.minus == minus and p.plus == plus for p in self.pins):
            return None
        if len(self.pins) >= MAX_PINS:
            self.win.statusBar().showMessage(f"At most {MAX_PINS} pinned frames", 6000)
            return None
        p = Pinned(key, int(frame), self._next_color(), int(minus), int(plus), auto)
        self.pins.append(p)
        interlog.action("pin", key, f"frame {int(frame)}", f"-{int(minus)}/+{int(plus)}", "auto" if auto else "")
        self._touched = True
        it = QtWidgets.QListWidgetItem()
        it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
        it.setCheckState(Qt.Checked)
        it.setForeground(QtGui.QColor(p.color))
        self.list.blockSignals(True)
        self.list.addItem(it)
        self.list.blockSignals(False)
        curve = pg.PlotDataItem(pen=pg.mkPen(p.color, width=1.2))
        curve.setZValue(9)
        curve.setVisible(False)
        self.win.p1.addItem(curve, ignoreBounds=True)
        self.items.append(curve)
        self._update_item(p)
        return p

    def _row(self, p: Pinned) -> int:
        for i, x in enumerate(self.pins):
            if x is p:
                return i
        return -1

    def _update_item(self, p: Pinned):
        r = self._row(p)
        if r < 0:
            return
        it = self.list.item(r)
        self.list.blockSignals(True)
        it.setText(p.label)
        src = self.win.sources.get(p.key)
        tip = src.path if src is not None else p.key
        if p.q is not None and p.averaged:
            tip += f"\naveraged frames {p.lo}–{p.hi} ({p.n})"
        if p.auto:
            tip += "\nadded automatically for a new scan"
        it.setToolTip(tip)
        self.list.blockSignals(False)

    def _target_changed(self, p: Pinned):
        self._update_item(p)

    def _batch_done(self):
        self.win._auto_y_full()

    def sources_changed(self, srcs: Dict, new_keys):
        """Folder poll found changes: complete growing pins of other scans; auto-pin new scans."""
        self.complete_growing(srcs)
        if new_keys and self.auto.get("on") and self.auto.get("frames"):
            self._auto_pin(sorted(new_keys, key=lambda k: srcs[k].mtime))

    def pin_current(self):
        w = self.win
        if w.scan is not None:
            p = self._new_pin(w.scan.key, w.frame, *w.avg_window())
            if p is not None:
                self._fill([p])

    def add_frames(self):
        sc = self.win.scan
        if sc is None:
            return
        try:
            frames = parse_frames(self.ed_frames.text(), sc.n_frames)
        except ValueError as e:
            self.win.statusBar().showMessage(str(e), 6000)
            return
        new = [p for p in (self._new_pin(sc.key, f, *self.win.avg_window())
                           for f in frames) if p is not None]
        self._fill(new)
        self.win.statusBar().showMessage(f"Pinned {len(new)} frame(s) of {sc.key}", 4000)

    def apply_to_scans(self, frames_text: str, minus: int, plus: int, keys: Iterable[str]) -> int:
        """Pin the same frames (with this window) in each of these scans."""
        new = []
        for k in sorted(keys):
            src = self.win.sources.get(k)
            if src is None or src.n_frames == 0:
                continue
            for f in parse_frames(frames_text, src.n_frames):
                p = self._new_pin(k, f, minus, plus)
                if p is not None:
                    new.append(p)
        self._fill(new)
        self.win.statusBar().showMessage(f"Pinned {len(new)} frame(s) in {len(set(p.key for p in new))} scans", 6000)
        return len(new)

    def _auto_pin(self, keys):
        a = self.auto
        try:
            frames = parse_frames(a["frames"], None)
        except ValueError:
            return
        new = []
        for k in keys:
            for f in frames:
                p = self._new_pin(k, f, int(a["minus"]), int(a["plus"]), auto=True)
                if p is not None:
                    new.append(p)
        # keep the automatic pins of the newest `keep` scans only
        order = list(dict.fromkeys(p.key for p in self.pins if p.auto))
        old = set(order[:max(0, len(order) - int(a.get("keep", 10)))])
        if old:
            self._remove_rows([i for i, p in enumerate(self.pins) if p.auto and p.key in old], redraw=False)
        new = [p for p in new if self._row(p) >= 0]
        self._fill(new)
        if new:
            self.win.statusBar().showMessage(f"Auto-pinned {len(new)} frame(s) of {', '.join(keys)}", 6000)

    def set_auto(self, on: bool, frames: str = None, minus: int = None, plus: int = None, keep: int = None):
        a = self.auto
        a["on"] = bool(on)
        for k, v in (("frames", frames), ("minus", minus), ("plus", plus), ("keep", keep)):
            if v is not None:
                a[k] = v
        self.win.settings.setValue("cmp_auto", json.dumps(a))
        self._update_auto_text()

    def _update_auto_text(self):
        a = self.auto
        if a.get("frames"):
            win = f" avg −{a['minus']}/+{a['plus']}" if (a["minus"] or a["plus"]) else ""
            self.chk_auto.setText(f"auto-pin in new scans: frames {a['frames']}{win}")
        else:
            self.chk_auto.setText("auto-pin in new scans (set with 'Pin in other scans…')")
        self.chk_auto.setChecked(bool(a.get("on")) and bool(a.get("frames")))

    def _auto_clicked(self, on):
        if on and not self.auto.get("frames"):
            self.chk_auto.setChecked(False)
            self.open_apply_dialog(auto=True)
        else:
            self.set_auto(on)

    def _selected_pins(self) -> List[Pinned]:
        return [self.pins[self.list.row(i)] for i in self.list.selectedItems()]

    def open_apply_dialog(self, auto=False):
        sel = self._selected_pins()
        w = self.win
        if sel:
            frames = ", ".join(str(f) for f in sorted({p.frame for p in sel}))
            m, pl = sel[0].minus, sel[0].plus
        elif self.auto.get("frames") and auto:
            frames, m, pl = self.auto["frames"], int(self.auto["minus"]), int(self.auto["plus"])
        else:
            frames = str(w.frame) if w.scan is not None else ""
            m, pl = w.avg_window()
        a = dict(self.auto, on=self.auto.get("on") or auto)
        dlg = ApplyDialog(self, w.sources, frames, m, pl, a)
        if dlg.exec() != QtWidgets.QDialog.Accepted:
            return
        r = dlg.result_dict()
        if r["auto"]:
            self.set_auto(True, r["frames"], r["minus"], r["plus"], r["keep"])
        elif self.auto.get("on"):
            self.set_auto(False)
        if r["keys"]:
            self.apply_to_scans(r["frames"], r["minus"], r["plus"], r["keys"])

    # ------------------------------------------------------------------ averaging window
    def change_window_dialog(self):
        """Right-click 'Change averaging…': set −m/+p of the selected pins."""
        sel = self._selected_pins()
        if not sel:
            return
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle("Averaging of the selected pins")
        lay = QtWidgets.QFormLayout(dlg)
        sm = QtWidgets.QSpinBox(minimum=0, maximum=MAX_WIN, value=sel[0].minus, prefix="−")
        sp = QtWidgets.QSpinBox(minimum=0, maximum=MAX_WIN, value=sel[0].plus, prefix="+")
        lay.addRow(QtWidgets.QLabel(f"{len(sel)} pin(s): average frame f with frames f−m … f+p"))
        lay.addRow("frames before", sm)
        lay.addRow("frames after", sp)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        lay.addRow(bb)
        if dlg.exec() == QtWidgets.QDialog.Accepted:
            self.set_window(sel, sm.value(), sp.value())

    def set_window(self, pins: List[Pinned], minus: int, plus: int):
        """Set the averaging window of these pins (programmatic use and tests)."""
        todo = [p for p in pins if (p.minus, p.plus) != (int(minus), int(plus))]
        for p in todo:
            p.minus, p.plus = int(minus), int(plus)
            p.gen += 1
            p.n = 0
            self._update_item(p)
        self._fill(todo)

    # ------------------------------------------------------------------ list actions
    def _remove_rows(self, rows, redraw=True):
        rows = list(rows)
        if rows:
            self._touched = True
        for r in sorted(set(rows), reverse=True):
            interlog.action("unpin", self.pins[r].key, f"frame {self.pins[r].frame}",
                            f"-{self.pins[r].minus}/+{self.pins[r].plus}")
            self.win.p1.removeItem(self.items[r])
            del self.items[r], self.pins[r]
            self.list.takeItem(r)
        if redraw:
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

    def _context_menu(self, pos):
        item = self.list.itemAt(pos)
        menu = QtWidgets.QMenu(self)
        if item is not None:
            if not item.isSelected():
                self.list.setCurrentItem(item)
            menu.addAction("Go to this frame", lambda: self._goto(item))
            menu.addAction("Change averaging…", self.change_window_dialog)
            menu.addAction("Use the averaging of the frame slider",
                           lambda: self.set_window(self._selected_pins(), *self.win.avg_window()))
            menu.addAction("Single frame (no averaging)", lambda: self.set_window(self._selected_pins(), 0, 0))
            menu.addAction("Pin these frames in other scans…", self.open_apply_dialog)
            menu.addSeparator()
            menu.addAction("Remove", self.remove_selected)
        menu.addAction("Clear all", self.clear)
        saved = self.saved_pins()
        if saved and self._saved_state is None:
            menu.addSeparator()
            menu.addAction(f"Load the {len(saved)} pinned frames of the last session",
                           lambda: self.restore_pins(saved))
        menu.exec(self.list.mapToGlobal(pos))

    # ------------------------------------------------------------------ pins of the last session
    def pins_state(self) -> list:
        return [dict(key=p.key, frame=p.frame, minus=p.minus, plus=p.plus, auto=p.auto, color=p.color,
                     shown=self.list.item(i).checkState() == Qt.Checked)
                for i, p in enumerate(self.pins)]

    def save_pins(self):
        """Remember the pinned frames (scan, frame, window, colour, shown) for the next start.
        The list of the last session is kept until pins are added or removed in this one."""
        if not self._touched:
            return
        st = json.dumps(self.pins_state())
        if st != self._saved_state:
            self.win.settings.setValue("cmp_pins", st)
            self._saved_state = st

    def saved_pins(self) -> list:
        try:
            v = json.loads(self.win.settings.value("cmp_pins", "[]", str))
            return [d for d in v if isinstance(d, dict) and "key" in d and "frame" in d]
        except Exception:
            return []

    def offer_restore(self):
        """At start-up: if the last session had pinned frames, ask whether to load them again
        (non-blocking message box; the list stays saved if the user declines)."""
        saved = self.saved_pins()
        if not saved or self.pins:
            return
        srcs = self.win.sources
        have = [d for d in saved if d["key"] in srcs]
        missing = sorted({d["key"] for d in saved if d["key"] not in srcs})
        scans = sorted({d["key"] for d in have}, key=scan_no)
        if not have:
            self.win.statusBar().showMessage(
                f"{len(saved)} pinned frame(s) of the last session: their scans are not in this folder", 8000)
            return
        names = ", ".join(scan_no(k) for k in scans[:12]) + (" …" if len(scans) > 12 else "")
        text = (f"The last session had {len(saved)} pinned frame(s) in {len(scans) + len(missing)} scan(s).\n"
                f"Load the {len(have)} pinned frame(s) of scans {names} again?")
        if missing:
            text += f"\n\n{len(missing)} scan(s) are not in this folder and are skipped."
        box = QtWidgets.QMessageBox(QtWidgets.QMessageBox.Question, "Pinned frames of the last session",
                                    text, parent=self.win)
        box.setDetailedText("\n".join(
            f"{d['key']}  frame {d['frame']}" + (f"  avg −{d.get('minus', 0)}/+{d.get('plus', 0)}"
                                                 if d.get("minus") or d.get("plus") else "")
            + ("" if d["key"] in srcs else "   (not found)") for d in saved))
        b_yes = box.addButton("Load", QtWidgets.QMessageBox.AcceptRole)
        box.addButton("Not now", QtWidgets.QMessageBox.RejectRole)
        box.setDefaultButton(b_yes)
        box.setWindowModality(Qt.WindowModal)
        box.finished.connect(lambda *_: (box.clickedButton() is b_yes) and self.restore_pins())
        self.restore_box = box
        box.open()

    def restore_pins(self, saved=None) -> int:
        """Pin the frames of the last session again (scans not in the folder are skipped)."""
        saved = self.saved_pins() if saved is None else saved
        new = []
        for d in saved:
            if d["key"] not in self.win.sources:
                continue
            p = self._new_pin(d["key"], int(d["frame"]), int(d.get("minus", 0)), int(d.get("plus", 0)),
                              bool(d.get("auto", False)))
            if p is None:
                continue
            if d.get("color"):
                p.color = d["color"]
                r = self._row(p)
                self.list.item(r).setForeground(QtGui.QColor(p.color))
                self.items[r].setPen(pg.mkPen(p.color, width=1.2))
            if not d.get("shown", True):
                self.list.blockSignals(True)
                self.list.item(self._row(p)).setCheckState(Qt.Unchecked)
                self.list.blockSignals(False)
            new.append(p)
        self._fill(new)
        self.win.statusBar().showMessage(f"Loaded {len(new)} pinned frame(s) of the last session", 6000)
        return len(new)

    def _shown(self):
        return [(p, c) for i, (p, c) in enumerate(zip(self.pins, self.items))
                if self.list.item(i).checkState() == Qt.Checked and p.q is not None]

    # ------------------------------------------------------------------ drawing
    def processed(self, p: Pinned) -> np.ndarray:
        return self.win.process_pattern(p.q, p.I, p.bg)[0]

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
                ref = w._y(w._current()[0][m]) if m.sum() > 1 else None
            if ref is None or not np.isfinite(ref).any():
                p0 = shown[0][0]
                m = (p0.q >= x0) & (p0.q <= x1)
                ref = w._y(self.processed(p0)[m])
            ref = ref[np.isfinite(ref)]
            if ref.size:
                step = self.spin_off.value() * float(ref.max() - ref.min())
        self._step = step
        for c in self.items:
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
        fw = getattr(w, "fitwin", None)
        if fw is not None:
            fw.schedule()   # pinned frames may have changed
        self.save_pins()
        # heatmap: mark pinned frames of the open scan (band = averaged frames)
        for m in self.hm_marks:
            w.p3.removeItem(m)
        self.hm_marks = []
        if w.scan is not None:
            for p, _ in shown:
                if p.key != w.scan.key:
                    continue
                if p.averaged:
                    col = QtGui.QColor(p.color)
                    col.setAlpha(45)
                    band = pg.LinearRegionItem((p.lo - 0.5, p.hi + 0.5), orientation="horizontal",
                                               movable=False, brush=pg.mkBrush(col),
                                               pen=pg.mkPen(p.color, width=0.8))
                    band.setZValue(14)
                    w.p3.addItem(band, ignoreBounds=True)
                    self.hm_marks.append(band)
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
        mode = self.win.mode_text()
        header = (f"xrdlive comparison, intensity mode: {mode} (no log, no offset)\n"
                  + "\n".join(f"{i + 1}: {p.label}  ({p.short})"
                              + (f"  averaged frames {p.lo}-{p.hi} (n={p.n})" if p.averaged else "")
                              for i, (p, _) in enumerate(shown)) + "\n"
                  + "\t".join(names))
        np.savetxt(path, np.column_stack(cols), delimiter="\t", header=header, fmt="%.6g")
        self.win.statusBar().showMessage(f"Saved {len(shown)} curves to {path}", 6000)
