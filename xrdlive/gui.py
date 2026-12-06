"""Main window of the live XRD scan viewer."""
from __future__ import annotations

import html
import json
import os
import time
import warnings
from collections import OrderedDict
from typing import Dict, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import QObject, Qt, QThread, QTimer, Signal, Slot

from . import __version__
from . import interlog
from . import phases as ph
from . import processing as proc
from . import samples as smp
from . import scanio
from .compare import ComparePanel, scan_filter, scan_no
from .seriesfilter import series_label
from .motoraxis import MotorAxis
from .refine_panel import RefinePanel
from .fitwin import FitWindow
from .amorphwin import AmorphWindow
from .detview import DetectorWindow
from . import sonify
from .widgets import (SORT_ROLE, Section, SectionStack, SortTreeItem, adjustable_columns, fit_columns,
                      save_columns, thick_edges)

pg.setConfigOptions(imageAxisOrder="row-major", antialias=False, background="w", foreground="k")

STICK_H = 0.6         # stick height (rows are 1 unit) leaving room for the hkl label above
LABEL_PX = 12         # minimum spacing of vertical hkl labels in the pattern (pixels)
LABEL_PT = 9          # default size of hkl labels (adjustable in the Reference phases panel)
LINE_W = 2.0          # default width of the reference lines in the pattern (adjustable)
FRAME_LINE_MIN = 3.0   # px: the heatmap's frame line is at least this thick (easy to grab)
FRAME_HANDLE = 18      # px: end handles of the frame line; grab zone ± (handle / 2 + half width + 1) ≥ 12 px
HEATMAP_MIN_I = 15.0  # heatmap shows only the strong reference lines (it gets crowded)
AXIS_W = 70  # fixed left-axis width so the 1D plot and the stick strip line up


# =========================================================================== backend
class Backend(QObject):
    """Lives in a worker thread: polls the folder(s) and loads scans."""

    sourcesUpdated = Signal(object)  # dict key -> ScanSource
    scanLoaded = Signal(object)      # scanio.Scan
    message = Signal(str)
    polled = Signal(float, float)    # timestamp, duration
    framesFetched = Signal(object)   # list of averaged frames for the comparison panel
    structureUpdated = Signal(object)  # samples -> positions (samples.build_structure)

    def __init__(self):
        super().__init__()
        self.roots = []
        self.depth = 4
        self.poll_ms = 3000
        self.sources: Dict[str, scanio.ScanSource] = {}
        self.cache: "OrderedDict[str, scanio.Scan]" = OrderedDict()
        self.cache_max = 8
        self.wanted: Optional[str] = None
        self._zip_cache = {}
        self._timer: Optional[QTimer] = None
        self.raw_dirs: list = []
        self.motors = list(smp.DEFAULT_MOTORS)
        self.tol = smp.POS_TOL
        self._master_cache: dict = {}
        self._struct_sig = None

    @Slot()
    def start(self):
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self.poll)
        self._timer.start(0)

    @Slot()
    def stop(self):
        """Called (blocking) from the GUI thread before the worker thread quits."""
        if self._timer is not None:
            self._timer.stop()
            self._timer.deleteLater()
            self._timer = None

    @Slot(object, int, int)
    def configure(self, roots, depth, poll_ms):
        self.roots, self.depth, self.poll_ms = list(roots), int(depth), int(poll_ms)
        if self._timer is not None:
            self._timer.start(0)

    @Slot(object, object, float)
    def configure_structure(self, raw_dirs, motors, tol):
        self.raw_dirs, self.motors, self.tol = list(raw_dirs), list(motors) or list(smp.DEFAULT_MOTORS), float(tol)
        self._struct_sig = None
        if self._timer is not None:
            self._timer.start(0)

    def _update_structure(self, srcs):
        """Samples, datasets and positions (master files read here, in the worker thread)."""
        st = smp.build_structure(srcs, self.raw_dirs, self.motors, self.tol, self._master_cache)
        sig = json.dumps({s: [d["datasets"], d["pos_of"], [p["label"] for p in d["positions"]], d.get("errors"),
                              {k: (i.get("title"), i.get("end_reason")) for k, i in d["infos"].items()}]
                          for s, d in st.items()}, sort_keys=True, default=str)
        if sig != self._struct_sig:
            self._struct_sig = sig
            self.structureUpdated.emit(st)

    @Slot(str)
    def request(self, key):
        self.wanted = key
        self._load(key, force_emit=True)

    @Slot()
    def poll(self):
        t0 = time.time()
        try:
            srcs = scanio.discover(self.roots, self.depth, zip_cache=self._zip_cache)
            if {k: s.signature for k, s in srcs.items()} != {k: s.signature for k, s in self.sources.items()}:
                self.sources = srcs
                self.sourcesUpdated.emit(dict(srcs))
            try:
                self._update_structure(srcs)
            except Exception as e:  # positions are extra: never stop the poll for them
                self.message.emit(f"Sample positions: {e!r}")
            if self.wanted and self.wanted in srcs:
                self._load(self.wanted)
        except Exception as e:  # never let the poll loop die
            self.message.emit(f"Poll error: {e!r}")
        finally:
            self.polled.emit(t0, time.time() - t0)
            if self._timer is not None:
                self._timer.start(self.poll_ms)

    @Slot(object)
    def fetch(self, jobs):
        """Average frame windows of any scans for the comparison panel.

        jobs: list of dicts {id, gen, key, lo, hi}. Only the needed frames are read, unless the
        scan is already cached in memory. Emits framesFetched with one result per job.
        """
        out = []
        by_key = {}
        for j in jobs:
            by_key.setdefault(j["key"], []).append(j)
        for key, js in by_key.items():
            src = self.sources.get(key)
            if src is None:
                out += [dict(j, ok=False, error="scan not found") for j in js]
                continue
            try:
                sc = self.cache.get(key)
                if sc is not None and sc.source.signature == src.signature:
                    q, rows, got = sc.q, sc.I, list(range(sc.n_frames))
                    idxs = list(sc.frame_idx)
                else:
                    want = set()
                    for j in js:
                        want.update(range(j["lo"], j["hi"] + 1))
                    q, rows, got, idxs = scanio.load_frames(src, want)
            except Exception as e:
                out += [dict(j, ok=False, error=str(e)) for j in js]
                continue
            where = {p: i for i, p in enumerate(got)}
            for j in js:
                sel = [p for p in range(j["lo"], j["hi"] + 1) if p in where]
                r = dict(j, ok=bool(sel) and q is not None, n_frames=src.n_frames)
                if r["ok"]:
                    F = proc.fill_nan(rows[[where[p] for p in sel]])
                    r.update(q=np.array(q, float), I=F.mean(axis=0), lo=sel[0], hi=sel[-1], n=len(sel),
                             frame_idx=int(idxs[where.get(j.get("frame"), where[sel[0]])]))
                out.append(r)
        self.framesFetched.emit(out)

    def _load(self, key, force_emit=False):
        src = self.sources.get(key)
        if src is None:
            return
        prev = self.cache.get(key)
        if prev is not None and prev.complete and prev.source.signature == src.signature:
            if force_emit:
                self.scanLoaded.emit(prev)
            return
        try:
            scan = scanio.load_scan(src, prev)
        except Exception as e:
            self.message.emit(f"Could not load {key}: {e}")
            return
        self.cache[key] = scan
        self.cache.move_to_end(key)
        while len(self.cache) > self.cache_max:
            self.cache.popitem(last=False)
        self.scanLoaded.emit(scan)
        n_new = scan.n_frames - (prev.n_frames if prev is not None else 0)
        self.message.emit(f"Loaded {key}: {scan.n_frames} frames (+{n_new}) in {scan.load_time:.2f} s")


# =========================================================================== helpers
def pairs(xs, y0, y1):
    xs = np.asarray(xs, float)
    x = np.repeat(xs, 2)
    if np.ndim(y1) == 0:
        y = np.tile([y0, y1], len(xs)).astype(float)
    else:
        y = np.column_stack([np.full(len(xs), y0), y1]).ravel()
    return x, y


class FrameSlider(QtWidgets.QSlider):
    def __init__(self):
        super().__init__(Qt.Horizontal)
        self.setFocusPolicy(Qt.NoFocus)  # arrow keys are handled by the window
        self.setMinimum(0)
        self.setTracking(True)


# =========================================================================== main window
class MainWindow(QtWidgets.QMainWindow):
    sigConfigure = Signal(object, int, int)
    sigRequest = Signal(str)
    sigFetch = Signal(object)
    sigStructure = Signal(object, object, float)

    def __init__(self, folder: Optional[str] = None, poll_s: Optional[float] = None,
                 depth: Optional[int] = None, phases_path: Optional[str] = None,
                 settings: Optional[QtCore.QSettings] = None, log_dir: Optional[str] = None):
        super().__init__()
        # interaction log (B18): only when a log folder is given (the program entry point does)
        self.ilog = None
        self._log_dir = log_dir
        self._log_folder_arg = folder
        self.settings = settings or QtCore.QSettings("MA7305", "xrdlive")
        if log_dir and self.settings.value("log_on", True, bool):
            self._start_log()
        self.setWindowTitle(f"XRD live viewer {__version__}")
        self.phases_path = phases_path or ph.DEFAULT_PATH
        self.phases = []
        self.phase_checks = {}
        self.phase_min: Dict[str, float] = {}   # per-phase minimum relative intensity of the lines (%)
        self.phase_min_spins = {}
        self.sources: Dict[str, scanio.ScanSource] = {}
        self.structure: Dict[str, dict] = {}   # sample -> datasets, positions (samples.build_structure)
        self.samples_off: set = set()          # samples not shown (new samples are shown)
        # trend series (both trend windows): one per position, positions shown, scans left out per sample
        self.series: dict = dict(split=False, pos_on={}, skip={}, skip_aborted=True)
        self.sample_choices: list = []          # SampleChoice boxes of the fit windows (refreshed here)
        self._skip_cache: dict = {}
        self.current_key: Optional[str] = None
        self.scan: Optional[scanio.Scan] = None
        self.frame = 0
        self.P = None          # processed intensities (nf, nq), linear
        self.BG = None         # background for display (nf, nq) or None
        self.floor = 1.0
        self.bg_cache = {}     # key -> (window_pts, bg (nf, nq))
        self.filled_cache = {}  # key -> (n_frames, filled I)
        self._levels_key = None
        self._updating_line = False
        self._first_sources = True
        self._restore_offered = False   # pins of the last session offered once, when scans are found
        self._pending_frame = None  # (scan key, frame) to show once that scan is loaded
        self._cur_key = None        # cache of the averaged current pattern
        self._cur_val = None

        self._last_frame_log = None
        self._yfit_key = None   # (scan, intensity mode, log) the y range was last fitted for
        self._build_ui()
        self._restore_settings(folder, poll_s, depth)
        self._load_phases()
        if self._log_dir:
            from .uilog import UiWatcher
            self.uiwatch = UiWatcher(self)   # hooks stay; they write only while a log is running
        self.chk_log.toggled.connect(self._log_toggled)
        self._start_backend()
        if self.settings.value("fit_open", False, bool):
            QTimer.singleShot(0, self.fitwin.open)

    # ------------------------------------------------------------------ UI
    def _build_ui(self):
        self.resize(1700, 950)
        central = QtWidgets.QWidget()
        self.setCentralWidget(central)
        vl = QtWidgets.QVBoxLayout(central)
        vl.setContentsMargins(4, 4, 4, 4)

        # --- frame bar
        bar = QtWidgets.QHBoxLayout()
        self.lbl_scan = QtWidgets.QLabel("no scan")
        self.lbl_scan.setStyleSheet("font-weight:600")
        self.lbl_mask = QtWidgets.QLabel("")
        self.lbl_mask.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.lbl_inst = QtWidgets.QLabel("")  # instrument-profile match flag (set by RefinePanel)
        self.btn_prev = QtWidgets.QToolButton(text="◀")
        self.btn_next = QtWidgets.QToolButton(text="▶")
        self.slider = FrameSlider()
        self.lbl_frame = QtWidgets.QLabel("frame –")
        self.lbl_frame.setMinimumWidth(250)
        self.lbl_frame.setFont(QtGui.QFont("Consolas", 10))
        self.btn_play = QtWidgets.QPushButton("Play")
        self.btn_play.setCheckable(True)
        self.spin_fps = QtWidgets.QSpinBox(minimum=1, maximum=60, value=10, suffix=" fps")
        # sound: the pattern as an amplitude spectrum, f = (Hz per Å⁻¹) · q (sonify.py)
        self.chk_sound = QtWidgets.QCheckBox("♪")
        self.chk_sound.setToolTip("Sound with Play: the diffractogram is played as a spectrum (each q at a fixed "
                                  "frequency, f = Hz/Å⁻¹ × q, so a phase always sounds the same). A scan plays frame "
                                  "after frame at the fps set here; a one-frame scan plays 3 s.")
        self.spin_hz = QtWidgets.QSpinBox(minimum=20, maximum=1000, value=int(sonify.HZ_PER_Q), singleStep=10,
                                          suffix=" Hz/Å⁻¹")
        self.spin_hz.setToolTip("Frequency per Å⁻¹ (default 100: Pt 111 at q 2.77 → 277 Hz). Fixed for every "
                                "scan, so a phase keeps its chord whatever q range was measured.")
        self.btn_sound = QtWidgets.QToolButton(text="♪…")
        self.btn_sound.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.btn_sound.setToolTip("Hear the shown frame for 3 s, sound options, save as WAV")
        m_ = QtWidgets.QMenu(self.btn_sound)
        self.act_hear = m_.addAction("Hear this frame (3 s)", self.hear_frame)
        self.act_bg = m_.addAction("With background (not only the peaks)")
        self.act_bg.setCheckable(True)
        m_.addSeparator()
        m_.addAction("Save this frame as WAV…", lambda: self.save_sound(scan=False))
        m_.addAction("Save the scan as WAV…", lambda: self.save_sound(scan=True))
        self.btn_sound.setMenu(m_)
        self.player = sonify.Player(self)
        self._sound_from = None      # frame the scan sound started at
        tip = ("Average the shown frame f with frames f−m … f+p (0 and 0 = single frame).\n"
               "Stays when you change frame or scan; 'Pin current frame' pins the averaged curve;\n"
               "'Fit frame' fits it. The heatmap shows the averaged frames as a band.")
        self.lbl_avg = QtWidgets.QLabel("average")
        self.spin_avg_m = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="−")
        self.spin_avg_p = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="+")
        for wd in (self.lbl_avg, self.spin_avg_m, self.spin_avg_p):
            wd.setToolTip(tip)
        # line 1: scan, mask and instrument flags, averaging, play; line 2: the frame slider (full width)
        for w in (self.lbl_scan, self.lbl_mask, self.lbl_inst):
            bar.addWidget(w)
        bar.addStretch(1)
        for w in (self.lbl_avg, self.spin_avg_m, self.spin_avg_p, self.btn_play, self.spin_fps, self.chk_sound,
                  self.spin_hz, self.btn_sound):
            bar.addWidget(w)
        vl.addLayout(bar)
        bar2 = QtWidgets.QHBoxLayout()
        bar2.addWidget(self.btn_prev)
        bar2.addWidget(self.slider, 1)
        bar2.addWidget(self.btn_next)
        bar2.addWidget(self.lbl_frame)
        self.slider.setMinimumWidth(300)
        vl.addLayout(bar2)
        # line 3: the motors of the open scan (bold: those that differ between the sample's positions)
        self.lbl_motors = QtWidgets.QLabel("")
        self.lbl_motors.setTextFormat(Qt.RichText)
        self.lbl_motors.setWordWrap(True)
        self.lbl_motors.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.lbl_motors.setToolTip("Motors of the open scan, from the Bliss master in RAW_DATA. Bold: motors that "
                                   "differ between the positions of this sample.")
        self.lbl_motors.setVisible(False)
        vl.addWidget(self.lbl_motors)

        # --- plots
        self.split = QtWidgets.QSplitter(Qt.Horizontal)
        vl.addWidget(self.split, 1)

        left = QtWidgets.QSplitter(Qt.Vertical)
        self.pw = pg.PlotWidget()
        self.p1 = self.pw.getPlotItem()
        self.p1.setLabel("bottom", "q", units="Å⁻¹")
        self.p1.setLabel("left", "I")
        self.p1.getAxis("left").setWidth(AXIS_W)
        self.p1.showGrid(x=True, y=True, alpha=0.15)
        self.vb1 = self.p1.getViewBox()
        self.vb1.setMouseMode(pg.ViewBox.RectMode)
        self.vb1.disableAutoRange()
        self.curve_ref = self.p1.plot(pen=pg.mkPen((150, 150, 150), width=1))
        self.curve_bg = self.p1.plot(pen=pg.mkPen((230, 120, 0), width=1, style=Qt.DashLine))
        self.curve = self.p1.plot(pen=pg.mkPen((20, 20, 20), width=1.3))
        self.curve.setZValue(10)
        self.pk_region = pg.LinearRegionItem((2.0, 2.2), orientation="vertical", movable=True,
                                             brush=pg.mkBrush(0, 150, 255, 35), pen=pg.mkPen((0, 120, 220), width=1),
                                             hoverBrush=pg.mkBrush(0, 150, 255, 60))
        self.pk_region.setZValue(-5)
        thick_edges(self.pk_region, (0, 120, 220))
        self.pk_region.setVisible(False)
        self.pk_region.setToolTip("Peak q range for normalization / peak trace: drag it or its edges")
        self.p1.addItem(self.pk_region, ignoreBounds=True)
        self._pk_sync = False
        left.addWidget(self.pw)

        self.sw = pg.PlotWidget()
        self.p2 = self.sw.getPlotItem()
        self.p2.getAxis("left").setWidth(AXIS_W)
        self.p2.hideButtons()
        self.p2.setMouseEnabled(x=True, y=False)
        self.p2.setXLink(self.p1)
        self.p2.getAxis("bottom").setStyle(showValues=False)
        self.p2.setMenuEnabled(False)
        left.addWidget(self.sw)
        left.setStretchFactor(0, 5)
        left.setStretchFactor(1, 1)
        self.split.addWidget(left)

        right = QtWidgets.QWidget()
        hl = QtWidgets.QHBoxLayout(right)
        hl.setContentsMargins(0, 0, 0, 0)
        self.hw = pg.PlotWidget()
        self.p3 = self.hw.getPlotItem()
        self.p3.setLabel("bottom", "q", units="Å⁻¹")
        self.p3.setLabel("left", "frame")
        # second y axis: the scanned motor's position at each frame (from the Bliss master, B19)
        self.motor_axis = MotorAxis("right")
        self.p3.setAxisItems({"right": self.motor_axis})
        self.p3.showAxis("right", False)
        self._motor_shown = None
        self.vb3 = self.p3.getViewBox()
        self.vb3.invertY(True)
        # all frames always visible: the heatmap pans / zooms in q only (y pinned in _fix_heat_y)
        self.vb3.setMouseEnabled(x=True, y=False)
        self.vb3.enableAutoRange(axis=pg.ViewBox.YAxis, enable=False)
        self.p3.setXLink(self.p1)
        self.img = pg.ImageItem()
        self.p3.addItem(self.img)
        self.frame_line = pg.InfiniteLine(angle=0, movable=True, pen=pg.mkPen((255, 40, 40), width=FRAME_LINE_MIN),
                                          hoverPen=pg.mkPen((255, 120, 0), width=FRAME_LINE_MIN + 2))
        # handles at both ends; their size also widens the grab zone along the whole line (pyqtgraph)
        self.frame_line.addMarker(">|", position=0.0, size=FRAME_HANDLE)
        self.frame_line.addMarker("|<", position=1.0, size=FRAME_HANDLE)
        self.frame_line.setCursor(Qt.SizeVerCursor)
        self.frame_line.setZValue(20)
        self.p3.addItem(self.frame_line)
        self.avg_band = pg.LinearRegionItem((0, 0), orientation="horizontal", movable=False,
                                            brush=pg.mkBrush(255, 40, 40, 45), pen=pg.mkPen((255, 40, 40, 120)))
        self.avg_band.setZValue(19)
        self.avg_band.setVisible(False)
        self.p3.addItem(self.avg_band, ignoreBounds=True)
        self.hist = pg.HistogramLUTWidget(image=self.img)
        try:
            self.hist.gradient.loadPreset("viridis")
        except Exception:
            self.img.setColorMap(pg.colormap.get("viridis"))
        self.tw = pg.PlotWidget()
        self.p4 = self.tw.getPlotItem()
        self.p4.hideAxis("left")
        self.p4.setLabel("bottom", "peak")
        self.p4.setMenuEnabled(False)
        self.p4.hideButtons()
        self.p4.showGrid(x=True, y=False, alpha=0.2)
        self.vb4 = self.p4.getViewBox()
        self.vb4.invertY(True)
        self.vb4.setMouseEnabled(x=False, y=False)
        self.p4.setYLink(self.p3)
        self.tw.setFixedWidth(130)
        self.tw.setVisible(False)
        self.curve_trace = self.p4.plot(pen=pg.mkPen((0, 110, 200), width=1.3), connect="finite")
        self.trace_line = pg.InfiniteLine(angle=0, movable=False, pen=pg.mkPen((255, 40, 40), width=1.2))
        self.p4.addItem(self.trace_line, ignoreBounds=True)
        self.trace_vals = None
        hl.addWidget(self.hw, 1)
        hl.addWidget(self.tw)
        hl.addWidget(self.hist)
        self.split.addWidget(right)
        self.split.setStretchFactor(0, 3)
        self.split.setStretchFactor(1, 2)

        # phase line items and hkl labels (created in _draw_phases)
        self.phase_items = []
        self.labels1 = []  # (TextItem, q, rel) in the pattern
        self.labels2 = []  # (TextItem, q, rel, row) in the stick strip

        # --- side panel (dock)
        dock = QtWidgets.QDockWidget("Data & display", self)
        dock.setObjectName("controls")
        dock.setFeatures(QtWidgets.QDockWidget.DockWidgetMovable | QtWidgets.QDockWidget.DockWidgetFloatable)
        self.stack = SectionStack(self.settings, "side_panel")

        g = QtWidgets.QWidget()
        gl = QtWidgets.QGridLayout(g)
        self.ed_folder = QtWidgets.QLineEdit()
        self.ed_folder.setPlaceholderText(r"e.g. \\server\visitor\ma7305\id31\20261201\PROCESSED_DATA")
        self.btn_browse = QtWidgets.QPushButton("…")
        self.btn_browse.setFixedWidth(30)
        self.spin_depth = QtWidgets.QSpinBox(minimum=0, maximum=10, value=4)
        self.spin_poll = QtWidgets.QDoubleSpinBox(minimum=0.5, maximum=600, value=3, suffix=" s", decimals=1)
        self.chk_newest = QtWidgets.QCheckBox("Auto-open newest scan")
        self.chk_follow = QtWidgets.QCheckBox("Follow last frame (live)")
        gl.addWidget(self.ed_folder, 0, 0, 1, 3)
        gl.addWidget(self.btn_browse, 0, 3)
        gl.addWidget(QtWidgets.QLabel("Subfolder depth"), 1, 0)
        gl.addWidget(self.spin_depth, 1, 1)
        gl.addWidget(QtWidgets.QLabel("Poll"), 2, 0)
        gl.addWidget(self.spin_poll, 2, 1)
        gl.addWidget(self.chk_newest, 3, 0, 1, 4)
        gl.addWidget(self.chk_follow, 4, 0, 1, 4)
        self.chk_log = QtWidgets.QCheckBox("Log my interaction")
        self.btn_logdir = QtWidgets.QPushButton("Open log folder")
        if self._log_dir:
            self.chk_log.setChecked(self.ilog is not None)
            self.chk_log.setToolTip("Write clicks, settings, pan/zoom, frames shown and fits (not mouse hover) to "
                                    f"text files in {os.path.abspath(self._log_dir)} (one folder per session)")
            self.btn_logdir.clicked.connect(lambda: QtGui.QDesktopServices.openUrl(
                QtCore.QUrl.fromLocalFile(self.ilog.dir if self.ilog else os.path.abspath(self._log_dir))))
        else:
            self.chk_log.setEnabled(False)
            self.btn_logdir.setEnabled(False)
            self.chk_log.setToolTip("Logging is off for this run (started with --no-log or without a log folder)")
        gl.addWidget(self.chk_log, 5, 0, 1, 2)
        gl.addWidget(self.btn_logdir, 5, 2, 1, 2)
        self.ed_raw = QtWidgets.QLineEdit()
        self.ed_raw.setPlaceholderText("RAW_DATA: auto (next to PROCESSED_DATA)")
        self.ed_raw.setToolTip("Folder(s) with the Bliss master files (RAW_DATA/<sample>/<dataset>/<dataset>.h5), "
                               "';'-separated. Empty: RAW_DATA next to PROCESSED_DATA (also a sample folder "
                               "<sample>_PROCESSED_DATA next to <sample> or <sample>_RAW_DATA). The motor positions "
                               "there group the scans into sample positions.")
        self.ed_motors = QtWidgets.QLineEdit()
        self.ed_motors.setToolTip("Motors that define a sample position (patterns, ','-separated). Scans with the same "
                                  f"scanned motor and range and these motors within ±{smp.POS_TOL:g} are one position.")
        gl.addWidget(QtWidgets.QLabel("RAW data"), 6, 0)
        gl.addWidget(self.ed_raw, 6, 1, 1, 3)
        gl.addWidget(QtWidgets.QLabel("Motors"), 7, 0)
        gl.addWidget(self.ed_motors, 7, 1, 1, 3)
        self.stack.add(Section("Experiment folder (watched)", g, name="folder"))

        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["Scan", "No.", "Frames", "Modified", "Source", "Mask", "Sample", "Pos.", "Command"])
        self.tree.headerItem().setToolTip(7, "Sample position (P1 = the one with the most scans), from the motors in "
                                             "the Bliss master file (or the scan command)")
        self.tree.setRootIsDecorated(False)
        self.tree.setAlternatingRowColors(True)
        self.tree.sortByColumn(3, Qt.DescendingOrder)   # newest first
        self.tree.setSortingEnabled(True)
        self.tree.header().moveSection(7, 2)          # Pos. next to the scan number
        self._tree_cols_set = adjustable_columns(self.tree, self.settings, "tree_cols2")
        self.tree.setMinimumHeight(80)
        self.lst_samples = QtWidgets.QListWidget()
        self.lst_samples.setToolTip("Samples (folders of the experiment). Tick the ones to look at: the scan list, "
                                    "'Fit these scans', automatic fits and pins, and the trends follow. "
                                    "Right-click: only this sample / all.")
        self.lst_samples.setContextMenuPolicy(Qt.CustomContextMenu)
        sw = QtWidgets.QWidget()
        swl = QtWidgets.QVBoxLayout(sw)
        swl.setContentsMargins(0, 0, 0, 0)
        swl.setSpacing(2)
        swl.addWidget(self.lst_samples)
        swl.addWidget(self.tree, 1)
        self.stack.add(Section("Scans", sw, grow=True, name="scans", scroll=False), 3)

        g = QtWidgets.QWidget()
        gl = QtWidgets.QGridLayout(g)
        self.cmb_bg = QtWidgets.QComboBox()
        self.cmb_bg.addItems(proc.BG_MODES)
        self.cmb_bg.setToolTip("Background: none, or subtract the SNIP background (window below)")
        self.cmb_norm = QtWidgets.QComboBox()
        self.cmb_norm.addItems(proc.NORMS)
        self.cmb_norm.setToolTip("Divide each frame by its median, or by the height / area of the peak in the "
                                 "q range below (drag the shaded region in the pattern). Without background "
                                 "subtraction the peak is measured above a straight line joining the ends "
                                 "of the range.")
        self.spin_pk0 = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=60.0, value=2.0, decimals=3,
                                                 singleStep=0.01, suffix=" Å⁻¹")
        self.spin_pk1 = QtWidgets.QDoubleSpinBox(minimum=0.0, maximum=60.0, value=2.2, decimals=3,
                                                 singleStep=0.01, suffix=" Å⁻¹")
        self.btn_pk_view = QtWidgets.QPushButton("= view")
        self.btn_pk_view.setToolTip("Use the visible q window as the peak range")
        self.chk_trace = QtWidgets.QCheckBox("Peak trace next to heatmap")
        self.chk_trace.setToolTip("Height (or area) of the peak in the q range against frame, before "
                                  "normalization")
        self.spin_bgwin = QtWidgets.QDoubleSpinBox(minimum=0.02, maximum=5, value=0.40, singleStep=0.05,
                                                   decimals=2, suffix=" Å⁻¹")
        self.spin_bgwin.setToolTip("SNIP window: features broader than this are treated as background")
        self.chk_autoy = QtWidgets.QCheckBox("Auto-fit Y to visible q window")
        self.chk_autoy.setChecked(True)
        self.chk_log1d = QtWidgets.QCheckBox("log I (pattern)")
        self.chk_loghm = QtWidgets.QCheckBox("log I (heatmap)")
        self.chk_loghm.setChecked(True)
        self.chk_showbg = QtWidgets.QCheckBox("Show SNIP background")
        self.chk_ref = QtWidgets.QCheckBox("Overlay frame")
        self.spin_ref = QtWidgets.QSpinBox(minimum=0, maximum=0)
        gl.addWidget(QtWidgets.QLabel("Background"), 0, 0)
        gl.addWidget(self.cmb_bg, 0, 1, 1, 2)
        gl.addWidget(QtWidgets.QLabel("Bg window"), 1, 0)
        gl.addWidget(self.spin_bgwin, 1, 1)
        gl.addWidget(QtWidgets.QLabel("Normalize"), 2, 0)
        gl.addWidget(self.cmb_norm, 2, 1, 1, 2)
        gl.addWidget(QtWidgets.QLabel("Peak q range"), 3, 0)
        gl.addWidget(self.spin_pk0, 3, 1)
        gl.addWidget(self.spin_pk1, 3, 2)
        gl.addWidget(self.btn_pk_view, 4, 2)
        gl.addWidget(self.chk_trace, 4, 0, 1, 2)
        gl.addWidget(self.chk_autoy, 5, 0, 1, 3)
        gl.addWidget(self.chk_log1d, 6, 0, 1, 2)
        gl.addWidget(self.chk_loghm, 6, 2)
        gl.addWidget(self.chk_showbg, 7, 0, 1, 3)
        gl.addWidget(self.chk_ref, 8, 0)
        gl.addWidget(self.spin_ref, 8, 1)
        self.stack.add(Section("Display", g, name="display"))

        self.compare = ComparePanel(self)
        self.compare.setTitle("")
        self.compare.setFlat(True)
        self.stack.add(Section("Compare frames (any scans)", self.compare, grow=True, name="compare"), 3)
        self.fitwin = FitWindow(self)
        self.btn_fitwin = QtWidgets.QPushButton("Peak fit — FWHM / amplitude vs scan… (F)")
        self.btn_fitwin.setToolTip("Open the analysis window: fit one peak (Gaussian on a linear background) "
                                   "in pinned frames or in chosen frames of many scans, also automatically "
                                   "for every new scan, and plot FWHM and amplitude against the scan number")
        self.btn_fitwin.clicked.connect(lambda: self.fitwin.open())
        self.amorphwin = AmorphWindow(self)
        self.detview = DetectorWindow(self)
        self.btn_amorph = QtWidgets.QPushButton("Phase character — crystalline / amorphous… (A)")
        self.btn_amorph.setToolTip("Open the phase-character window: crystalline, nanocrystalline and amorphous shares "
                                   "of every frame (a depth profile), the components found across the scan with "
                                   "their best stick phases, and a detector check from the RAW 2D frames")
        self.btn_amorph.clicked.connect(lambda: self.amorphwin.open())
        self.btn_detview = QtWidgets.QPushButton("Detector image (2D) — with / without mask… (D)")
        self.btn_detview.setToolTip("Open the RAW 2D frame of the frame shown here (follows the slider): mask off / "
                                    "overlay / hidden, ÷ transmission map, cake (q × χ) linked to the pattern, rings "
                                    "of the reference phases, suspected artefacts and the q under the mouse")
        self.btn_detview.clicked.connect(lambda: self.detview.open())

        g = QtWidgets.QWidget()
        pv = QtWidgets.QVBoxLayout(g)
        pv.setContentsMargins(4, 0, 4, 0)
        self.phase_box = QtWidgets.QWidget()
        self.phase_layout = QtWidgets.QGridLayout(self.phase_box)
        self.phase_layout.setContentsMargins(0, 0, 0, 0)
        pv.addWidget(self.phase_box)
        hb = QtWidgets.QHBoxLayout()
        self.spin_minI = QtWidgets.QDoubleSpinBox(minimum=0, maximum=100, value=5, decimals=1, suffix=" %")
        self.spin_minI.setToolTip("Draw lines only for reflections stronger than this (relative to strongest)")
        self.chk_hmlines = QtWidgets.QCheckBox("on heatmap (≥15 %)")
        self.chk_hkl = QtWidgets.QCheckBox("hkl labels")
        self.chk_hkl.setChecked(True)
        self.chk_hkl.setToolTip("Label reference lines with hkl in the pattern and the stick strip "
                                "(overlapping labels are hidden; zoom in to see more)")
        self.chk_hmlines.setChecked(True)
        self.btn_reload_ph = QtWidgets.QPushButton("Reload")
        self.btn_reload_ph.setToolTip("Re-read phases.json (edit lattice parameters there)")
        hb.addWidget(QtWidgets.QLabel("min I"))
        hb.addWidget(self.spin_minI)
        hb.addWidget(self.chk_hmlines)
        hb.addWidget(self.chk_hkl)
        hb.addWidget(self.btn_reload_ph)
        pv.addLayout(hb)
        hb = QtWidgets.QHBoxLayout()
        self.spin_line_w = QtWidgets.QDoubleSpinBox(minimum=0.5, maximum=8.0, value=LINE_W, singleStep=0.5,
                                                    decimals=1, suffix=" px")
        self.spin_line_w.setToolTip("Width of the reference lines in the pattern (sticks in the strip below "
                                    "scale with it)")
        self.spin_label_pt = QtWidgets.QSpinBox(minimum=5, maximum=24, value=LABEL_PT, suffix=" pt")
        self.spin_label_pt.setToolTip("Text size of the hkl labels in the pattern and the stick strip")
        self.chk_label_bold = QtWidgets.QCheckBox("bold")
        self.chk_label_bold.setToolTip("Bold hkl labels")
        hb.addWidget(QtWidgets.QLabel("line width"))
        hb.addWidget(self.spin_line_w)
        hb.addWidget(QtWidgets.QLabel("hkl size"))
        hb.addWidget(self.spin_label_pt)
        hb.addWidget(self.chk_label_bold)
        hb.addStretch(1)
        pv.addLayout(hb)
        self.stack.add(Section("Reference phases", g, name="phases"), 1)
        fb = QtWidgets.QWidget()
        fl = QtWidgets.QVBoxLayout(fb)
        fl.setContentsMargins(0, 2, 0, 2)
        fl.addWidget(self.btn_fitwin)
        fl.addWidget(self.btn_amorph)
        fl.addWidget(self.btn_detview)
        fb.setMaximumHeight(fb.sizeHint().height())

        panel = QtWidgets.QWidget()
        pl = QtWidgets.QVBoxLayout(panel)
        pl.setContentsMargins(4, 4, 4, 4)
        pl.addWidget(self.stack, 1)
        pl.addWidget(fb)

        # no scroll area around the stack: it always fits the dock (each section scrolls itself),
        # so the handles between sections always have room to move
        dock.setWidget(panel)
        dock.setMinimumWidth(340)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)

        # --- refinement dock (instrument calibration + Le Bail), a tab next to the controls
        rdock = QtWidgets.QDockWidget("Refinement (rietx)", self)
        rdock.setObjectName("refine")
        rdock.setFeatures(QtWidgets.QDockWidget.DockWidgetMovable | QtWidgets.QDockWidget.DockWidgetFloatable)
        self.refine_panel = RefinePanel(self)
        rdock.setWidget(self.refine_panel)
        rdock.setMinimumWidth(340)
        self.addDockWidget(Qt.LeftDockWidgetArea, rdock)
        self.tabifyDockWidget(dock, rdock)
        dock.raise_()
        self.dock_controls, self.dock_refine = dock, rdock

        # --- status bar
        self.status_cursor = QtWidgets.QLabel()
        self.status_cursor.setFont(QtGui.QFont("Consolas", 9))
        self.status_poll = QtWidgets.QLabel()
        self.statusBar().addWidget(self.status_cursor, 1)
        self.statusBar().addPermanentWidget(self.status_poll)

        # --- signals
        self.slider.valueChanged.connect(self.set_frame)
        self.btn_prev.clicked.connect(lambda: self.step(-1))
        self.btn_next.clicked.connect(lambda: self.step(+1))
        self.play_timer = QTimer(self)
        self.play_timer.timeout.connect(self._play_tick)
        self.btn_play.toggled.connect(self._toggle_play)
        self.spin_fps.valueChanged.connect(self._fps_changed)
        self.chk_sound.toggled.connect(lambda on: (self.player.stop() if not on else
                                                   (self._start_scan_sound(self.frame) if self.btn_play.isChecked()
                                                    else None)))
        self.spin_avg_m.valueChanged.connect(lambda *_: self._show_frame())
        self.spin_avg_p.valueChanged.connect(lambda *_: self._show_frame())
        self.btn_browse.clicked.connect(self._browse)
        self.ed_folder.editingFinished.connect(self._configure_backend)
        self.spin_depth.valueChanged.connect(self._configure_backend)
        self.spin_poll.valueChanged.connect(self._configure_backend)
        self.tree.itemSelectionChanged.connect(self._tree_selected)
        self.lst_samples.itemChanged.connect(self._sample_ticked)
        self.lst_samples.customContextMenuRequested.connect(self._samples_menu)
        self.ed_raw.editingFinished.connect(self._configure_structure)
        self.ed_motors.editingFinished.connect(self._configure_structure)
        self.cmb_bg.currentIndexChanged.connect(lambda *_: self._recompute(reset_levels=True))
        self.cmb_norm.currentIndexChanged.connect(lambda *_: self._norm_changed())
        self.spin_pk0.valueChanged.connect(lambda *_: self._pk_spins_changed())
        self.spin_pk1.valueChanged.connect(lambda *_: self._pk_spins_changed())
        self.pk_region.sigRegionChanged.connect(self._pk_region_moved)
        self.pk_region.sigRegionChangeFinished.connect(lambda *_: self._pk_changed())
        self.btn_pk_view.clicked.connect(self._pk_from_view)
        self.chk_trace.toggled.connect(lambda *_: self._norm_changed())
        self.spin_bgwin.valueChanged.connect(lambda *_: self._recompute(reset_levels=True))
        self.chk_loghm.toggled.connect(lambda *_: self._update_heatmap(reset_levels=True))
        self.chk_log1d.toggled.connect(lambda *_: self._show_frame())
        self.chk_showbg.toggled.connect(lambda *_: self._recompute())
        self.chk_ref.toggled.connect(lambda *_: self._show_frame())
        self.spin_ref.valueChanged.connect(lambda *_: self._show_frame())
        self.chk_autoy.toggled.connect(lambda *_: self._auto_y())
        self.spin_minI.valueChanged.connect(lambda *_: self._draw_phases())
        self.chk_hmlines.toggled.connect(lambda *_: self._draw_phases())
        self.chk_hkl.toggled.connect(lambda *_: self._draw_phases())
        self.spin_line_w.valueChanged.connect(lambda *_: self._draw_phases())
        self.spin_label_pt.valueChanged.connect(lambda *_: self._draw_phases())
        self.chk_label_bold.toggled.connect(lambda *_: self._draw_phases())
        self.vb1.sigXRangeChanged.connect(lambda *_: self._layout_labels())
        self.vb1.sigResized.connect(lambda *_: self._layout_labels())
        self.btn_reload_ph.clicked.connect(self._load_phases)
        self.vb1.sigXRangeChanged.connect(lambda *_: self._auto_y())
        self.vb1.sigYRangeChanged.connect(lambda *_: self._update_phase_line_y())
        self.frame_line.sigPositionChanged.connect(self._frame_line_moved)
        self.pw.scene().sigMouseMoved.connect(self._hover_main)
        self.hw.scene().sigMouseMoved.connect(self._hover_heat)
        self.pw.scene().sigMouseClicked.connect(self._click_main)
        self.hw.scene().sigMouseClicked.connect(self._click_heat)

        for key, fn in ((Qt.Key_Right, lambda: self.step(1)), (Qt.Key_Left, lambda: self.step(-1)),
                        (Qt.Key_PageDown, lambda: self.step(10)), (Qt.Key_PageUp, lambda: self.step(-10)),
                        (Qt.Key_Home, lambda: self.set_frame(0)),
                        (Qt.Key_End, lambda: self.set_frame(10 ** 9)),
                        (Qt.Key_Space, lambda: self.btn_play.toggle()),
                        (Qt.Key_P, lambda: self.compare.pin_current()),
                        (Qt.Key_F, lambda: self.fitwin.open()),
                        (Qt.Key_A, lambda: self.amorphwin.open()),
                        (Qt.Key_D, lambda: self.detview.open())):
            sc = QtGui.QShortcut(QtGui.QKeySequence(key), self)
            ks = QtGui.QKeySequence(key).toString()
            sc.activated.connect(lambda fn=fn, ks=ks: (interlog.action("key", ks), fn()))

    # ------------------------------------------------------------------ settings
    def _restore_settings(self, folder, poll_s, depth):
        s = self.settings
        self.ed_folder.setText(folder or s.value("folder", "", str))
        self.spin_depth.setValue(depth if depth is not None else int(s.value("depth", 4)))
        self.spin_poll.setValue(poll_s if poll_s is not None else float(s.value("poll", 3.0)))
        self.chk_newest.setChecked(s.value("newest", True, bool))
        self.chk_follow.setChecked(s.value("follow", False, bool))
        self.ed_raw.setText(s.value("raw_dirs", "", str))
        self.ed_motors.setText(s.value("motors", ", ".join(smp.DEFAULT_MOTORS), str))
        try:
            self.samples_off = set(json.loads(s.value("samples_off", "[]", str)))
        except Exception:
            self.samples_off = set()
        try:
            self.series.update(json.loads(s.value("series", "{}", str)) or {})
        except Exception:
            pass
        if s.value("norm") is not None:
            self.cmb_bg.setCurrentIndex(int(s.value("bgmode", 0)))
            self.cmb_norm.setCurrentIndex(int(s.value("norm", 0)))
        else:  # settings of versions before 0.9: one combined mode
            old = int(s.value("mode", 0))
            self.cmb_bg.setCurrentIndex(1 if old in (2, 3) else 0)
            self.cmb_norm.setCurrentIndex(proc.N_MEDIAN if old in (1, 3) else proc.N_NONE)
        self.spin_pk0.setValue(float(s.value("pk0", 2.0)))
        self.spin_pk1.setValue(float(s.value("pk1", 2.2)))
        self.chk_trace.setChecked(s.value("trace", False, bool))
        self.spin_bgwin.setValue(float(s.value("bgwin", 0.40)))
        self.chk_autoy.setChecked(s.value("autoy", True, bool))
        self.chk_sound.setChecked(s.value("sound", False, bool))
        self.spin_fps.setValue(int(s.value("fps", 10)))
        self.spin_hz.setValue(int(s.value("sound_hz", int(sonify.HZ_PER_Q))))
        self.act_bg.setChecked(s.value("sound_bg", False, bool))
        self.chk_log1d.setChecked(s.value("log1d", False, bool))
        self.chk_loghm.setChecked(s.value("loghm", True, bool))
        self.spin_minI.setValue(float(s.value("minI", 5.0)))
        self.chk_hmlines.setChecked(s.value("hmlines", True, bool))
        self.chk_hkl.setChecked(s.value("hkl", True, bool))
        self.spin_line_w.setValue(float(s.value("ref_line_w", LINE_W)))
        self.spin_label_pt.setValue(int(s.value("hkl_pt", LABEL_PT)))
        self.chk_label_bold.setChecked(s.value("hkl_bold", False, bool))
        self.spin_avg_m.setValue(int(s.value("avg_m", 0)))
        self.spin_avg_p.setValue(int(s.value("avg_p", 0)))
        try:
            self._phase_state = json.loads(s.value("phases_on", "{}", str))
        except Exception:
            self._phase_state = {}
        try:
            self.phase_min = {str(k): float(v) for k, v in json.loads(s.value("phases_minI", "{}", str)).items()}
        except Exception:
            self.phase_min = {}
        xr = s.value("xrange", None)
        try:
            x0, x1 = float(xr[0]), float(xr[1])
        except Exception:
            x0, x1 = 0.5, 10.0
        self.vb1.setXRange(x0, x1, padding=0)
        if s.value("geometry") is not None:
            self.restoreGeometry(s.value("geometry"))
        if s.value("winstate") is not None:
            self.restoreState(s.value("winstate"))
        if s.value("split") is not None:
            self.split.restoreState(s.value("split"))
        self.stack.restore()
        self._notify_samples()   # series boxes of the trend windows show the restored state

    def _save_settings(self):
        s = self.settings
        s.setValue("folder", self.ed_folder.text())
        s.setValue("depth", self.spin_depth.value())
        s.setValue("poll", self.spin_poll.value())
        s.setValue("newest", self.chk_newest.isChecked())
        s.setValue("follow", self.chk_follow.isChecked())
        s.setValue("raw_dirs", self.ed_raw.text())
        s.setValue("motors", self.ed_motors.text())
        s.setValue("samples_off", json.dumps(sorted(self.samples_off)))
        s.setValue("series", json.dumps(self.series))
        s.setValue("bgmode", self.cmb_bg.currentIndex())
        s.setValue("norm", self.cmb_norm.currentIndex())
        s.setValue("pk0", self.spin_pk0.value())
        s.setValue("pk1", self.spin_pk1.value())
        s.setValue("trace", self.chk_trace.isChecked())
        s.setValue("bgwin", self.spin_bgwin.value())
        s.setValue("autoy", self.chk_autoy.isChecked())
        s.setValue("sound", self.chk_sound.isChecked())
        s.setValue("fps", self.spin_fps.value())
        s.setValue("sound_hz", self.spin_hz.value())
        s.setValue("sound_bg", self.act_bg.isChecked())
        s.setValue("log1d", self.chk_log1d.isChecked())
        s.setValue("loghm", self.chk_loghm.isChecked())
        s.setValue("minI", self.spin_minI.value())
        s.setValue("hmlines", self.chk_hmlines.isChecked())
        s.setValue("hkl", self.chk_hkl.isChecked())
        s.setValue("ref_line_w", self.spin_line_w.value())
        s.setValue("hkl_pt", self.spin_label_pt.value())
        s.setValue("hkl_bold", self.chk_label_bold.isChecked())
        s.setValue("avg_m", self.spin_avg_m.value())
        s.setValue("avg_p", self.spin_avg_p.value())
        s.setValue("phases_on", json.dumps({n: c.isChecked() for n, c in self.phase_checks.items()}))
        s.setValue("phases_minI", json.dumps({n: v for n, v in self.phase_min.items() if v > 0}))
        s.setValue("xrange", list(self.vb1.viewRange()[0]))
        s.setValue("geometry", self.saveGeometry())
        s.setValue("winstate", self.saveState())
        s.setValue("split", self.split.saveState())
        save_columns(self.tree, s)
        self.stack.save()
        self.compare.save_pins()
        self.fitwin.save_settings()
        self.amorphwin.save_settings()
        self.detview.save_settings()
        self.refine_panel.save_settings()

    # ------------------------------------------------------------------ interaction log
    def _start_log(self):
        self.ilog = interlog.InteractionLog(
            self._log_dir, header=f"xrdlive {__version__}; folder {self._log_folder_arg or '(last used)'}").install()

    def _log_toggled(self, on):
        self.settings.setValue("log_on", bool(on))
        if on and self.ilog is None and self._log_dir:
            self._start_log()
            interlog.action("logging switched on")
            self.statusBar().showMessage(f"Logging to {self.ilog.dir}", 6000)
        elif not on and self.ilog is not None:
            interlog.action("logging switched off")
            self.ilog.close()
            self.ilog = None
            self.statusBar().showMessage("Logging off", 4000)

    def closeEvent(self, ev):
        self._save_settings()
        self.player.stop()
        self.refine_panel.shutdown()
        QtCore.QMetaObject.invokeMethod(self.backend, "stop", Qt.BlockingQueuedConnection)
        self._wthread.quit()
        self._wthread.wait(5000)
        if self.ilog is not None:
            self.ilog.close()
            self.ilog = None
        super().closeEvent(ev)

    # ------------------------------------------------------------------ backend
    def _start_backend(self):
        self._wthread = QThread(self)
        self.backend = Backend()
        self.backend.moveToThread(self._wthread)
        self._wthread.finished.connect(self.backend.deleteLater)
        self._wthread.started.connect(self.backend.start)
        self.sigConfigure.connect(self.backend.configure, Qt.QueuedConnection)
        self.sigRequest.connect(self.backend.request, Qt.QueuedConnection)
        self.sigFetch.connect(self.backend.fetch, Qt.QueuedConnection)
        self.sigStructure.connect(self.backend.configure_structure, Qt.QueuedConnection)
        # Backend signals are emitted in the worker thread. Connect them only to bound
        # methods of this window, queued, so the slots run in the GUI thread. A lambda
        # here would run in the worker thread and touch widgets from there.
        q = Qt.QueuedConnection
        self.backend.sourcesUpdated.connect(self._sources_updated, q)
        self.backend.scanLoaded.connect(self._scan_loaded, q)
        self.backend.message.connect(self._backend_message, q)
        self.backend.polled.connect(self._polled, q)
        self.backend.framesFetched.connect(self._frames_fetched, q)
        self.backend.structureUpdated.connect(self._structure_updated, q)
        self._wthread.start()
        self._configure_structure()
        self._configure_backend()

    def _configure_structure(self):
        raw = [r.strip().strip('"') for r in self.ed_raw.text().split(";") if r.strip()]
        motors = [m.strip() for m in self.ed_motors.text().replace(";", ",").split(",") if m.strip()]
        interlog.action("positions", "; ".join(raw) or "RAW auto", ", ".join(motors))
        self.sigStructure.emit(raw, motors or list(smp.DEFAULT_MOTORS), smp.POS_TOL)

    def _configure_backend(self):
        roots = [r.strip().strip('"') for r in self.ed_folder.text().split(";") if r.strip()]
        interlog.action("watch", "; ".join(roots), f"depth {self.spin_depth.value()}",
                        f"poll {self.spin_poll.value():g} s")
        self.sigConfigure.emit(roots, self.spin_depth.value(), int(self.spin_poll.value() * 1000))

    def _browse(self):
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Experiment folder", self.ed_folder.text())
        if d:
            self.ed_folder.setText(os.path.normpath(d))
            self._configure_backend()

    @Slot(str)
    def _backend_message(self, m):
        self.statusBar().showMessage(m, 6000)

    @Slot(object)
    def _frames_fetched(self, results):
        self.compare.on_fetched(results)
        self.fitwin.on_fetched(results)

    @Slot(float, float)
    def _polled(self, t, dt):
        n = len(self.sources)
        self.status_poll.setText(f"{n} scans · last poll {time.strftime('%H:%M:%S', time.localtime(t))} ({dt:.2f} s)")

    # ------------------------------------------------------------------ scan list
    @Slot(object)
    def _sources_updated(self, srcs):
        old_keys = set(self.sources)
        self.sources = srcs
        order = sorted(srcs.values(), key=lambda s: s.mtime, reverse=True)
        self.tree.blockSignals(True)
        self.tree.setSortingEnabled(False)
        self.tree.clear()
        sel_item = None
        for s in order:
            no = scan_no(s.key)
            it = SortTreeItem([
                s.key, no, str(s.n_frames),
                time.strftime("%m-%d %H:%M:%S", time.localtime(s.mtime)),
                "zip" if s.kind == "zip" else "folder",
                scanio.mask_basename(s.mask) or "?",
                smp.parse_key(s.key)[0], "", "",
            ])
            it.setToolTip(5, s.mask or "mask not found in header")
            it.setData(0, Qt.UserRole, s.key)
            it.setToolTip(0, s.path)
            if no.isdigit():
                it.setData(1, SORT_ROLE, int(no))
            it.setData(2, SORT_ROLE, s.n_frames)
            it.setData(3, SORT_ROLE, s.mtime)
            it.setTextAlignment(1, Qt.AlignRight)
            it.setTextAlignment(2, Qt.AlignRight)
            self.tree.addTopLevelItem(it)
            if s.key == self.current_key:
                sel_item = it
        self.tree.setSortingEnabled(True)
        if order and not self._tree_cols_set:
            fit_columns(self.tree)   # first time only: afterwards the user's widths are kept
            self._tree_cols_set = True
        if sel_item is not None:
            sel_item.setSelected(True)
            f = sel_item.font(0)
            f.setBold(True)
            sel_item.setFont(0, f)
        self.tree.blockSignals(False)
        self._fill_samples()
        self._apply_structure()
        self._refresh_sample_choices()

        new_keys = set(srcs) - old_keys
        shown_new = {k for k in new_keys if self.sample_shown(k)}
        if self._first_sources:
            interlog.action("scans found", len(srcs))
        elif new_keys:
            interlog.action("new scans", ", ".join(sorted(new_keys)))
        self.compare.sources_changed(srcs, set() if self._first_sources else shown_new)
        # the fit windows filter new scans by their own sample choice (open scan's / one / ticked samples)
        self.fitwin.sources_changed(srcs, set() if self._first_sources else new_keys)
        self.refine_panel.sources_changed(srcs, set() if self._first_sources else new_keys)
        if order:
            shown = [s for s in order if self.sample_shown(s.key)] or order
            newest = shown[0].key
            if self.current_key is None or self.current_key not in srcs:
                self.open_scan(newest)
            elif self.chk_newest.isChecked() and not self._first_sources and newest in shown_new:
                self.open_scan(newest)
        if srcs and not self._restore_offered:
            self._restore_offered = True
            QTimer.singleShot(300, self.compare.offer_restore)   # pins of the last session?
        self._first_sources = False

    # ------------------------------------------------------------------ samples and positions
    def sample_of(self, key: str) -> str:
        return smp.parse_key(key)[0]

    def sample_shown(self, key: str) -> bool:
        return self.sample_of(key) not in self.samples_off

    def sample_names(self):
        """All samples with scans, newest first."""
        last = {}
        for k, s in self.sources.items():
            n = self.sample_of(k)
            last[n] = max(last.get(n, 0.0), s.mtime)
        return sorted(last, key=lambda n: -last[n])

    def _refresh_sample_choices(self):
        for c in self.sample_choices:
            c.refresh()

    def shown_samples(self):
        return sorted({self.sample_of(k) for k in self.sources} - self.samples_off)

    def position_of(self, key: str) -> Optional[dict]:
        """The sample position of a scan ({id, label, n, rare, …}) or None if unknown."""
        st = self.structure.get(self.sample_of(key)) or {}
        pid = (st.get("pos_of") or {}).get(key)
        return next((p for p in st.get("positions") or [] if p["id"] == pid), None) if pid else None

    def scan_info(self, key: str) -> dict:
        return ((self.structure.get(self.sample_of(key)) or {}).get("infos") or {}).get(key) or {}

    @Slot(object)
    def _structure_updated(self, st):
        self.structure = st
        n_pos = {s: len(d.get("positions") or []) for s, d in st.items()}
        interlog.action("sample positions", "; ".join(f"{s}: {n} positions" for s, n in n_pos.items()))
        for s, d in st.items():
            for e in d.get("errors") or []:
                self.statusBar().showMessage(f"{s}: {e}", 8000)
        self._fill_samples()
        self._apply_structure()
        self._update_motor_axis()
        self._update_motor_line()
        self._notify_samples()

    def position_tip(self, p: dict, head: str = "") -> str:
        """Tooltip (HTML) of a sample position: all its motors, those that differ between positions in bold."""
        t = f"<b>{html.escape(head + p['id'])}</b> · {p['n']} scans{' (rare)' if p['rare'] else ''}"
        if p.get("shifted"):
            t += f"<br>scan range shifted between the scans: {html.escape(', '.join(p['shifted']))}"
        body = smp.motor_html(p.get("scanned") or {}, p.get("fixed") or {}, p.get("differ") or (), sep="<br>")
        return t + ("<br>" + body if body else "")

    def _update_motor_line(self):
        """Line under the frame slider: position and motors of the open scan."""
        key = self.scan.key if self.scan is not None else self.current_key
        info = self.scan_info(key) if key else {}
        p = self.position_of(key) if key else None
        body = smp.motor_html(info.get("scanned") or {}, info.get("fixed") or {}, (p or {}).get("differ") or ())
        if not body:
            self.lbl_motors.setText("")
            self.lbl_motors.setVisible(False)
            return
        head = f"<b>{p['id']}</b> ({p['n']} scans): " if p else ""
        self.lbl_motors.setText(f"<span style='font-family:Consolas'>{head}{body}</span>")
        self.lbl_motors.setVisible(True)

    def _update_motor_axis(self):
        """Right axis of the heatmap: the scanned motor at each frame of the open scan (hidden if unknown)."""
        sc = self.scan
        info = self.scan_info(sc.key) if sc is not None else {}
        axes = info.get("axis") or {}
        motor = next((m for m in (info.get("scanned") or {}) if m in axes), next(iter(axes), None))
        vals = None
        if motor is not None:
            pts = axes[motor]
            vals = [pts[int(i)] if 0 <= int(i) < len(pts) else np.nan for i in sc.frame_idx]
        self.motor_axis.set_values(vals)
        on = self.motor_axis.has_values()
        if on:
            unit = (info.get("units") or {}).get(motor, "")
            self.motor_axis.setLabel(f"{motor} ({unit})" if unit else motor)
        self.p3.showAxis("right", on)
        changed = self._motor_shown != (motor if on else None)
        self._motor_shown = motor if on else None
        if changed and sc is not None and sc.n_frames:
            self._show_frame()

    def _motor_text(self, f) -> str:
        if not self._motor_shown or not self.motor_axis.has_values():
            return ""
        v = self.motor_axis.value_at(f)
        return f"  {self._motor_shown} {v:.4f}" if np.isfinite(v) else ""

    def _fill_samples(self):
        """One checkable row per sample (newest first): scans, positions; tooltip lists the positions."""
        by = {}
        for k, s in self.sources.items():
            by.setdefault(self.sample_of(k), []).append(s)
        names = sorted(by, key=lambda n: -max(s.mtime for s in by[n]))
        lw = self.lst_samples
        lw.blockSignals(True)
        lw.clear()
        for n in names:
            d = self.structure.get(n) or {}
            pos = d.get("positions") or []
            main = [p for p in pos if not p["rare"]]
            txt = f"{n}  ({len(by[n])} scans" + (f", {len(main)} positions" if pos else "") + ")"
            errs = d.get("errors") or []
            if errs and not pos:
                txt += "  ⚠ no positions: " + errs[0].split(";")[0]
            it = QtWidgets.QListWidgetItem(txt)
            if errs and not pos:
                it.setForeground(QtGui.QColor("#c00"))
            it.setData(Qt.UserRole, n)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Unchecked if n in self.samples_off else Qt.Checked)
            src = {"motors": "motors of the master file", "title": "scan commands (no motor values found)",
                   "name": "no master file found"}.get(d.get("source", "name"), "")
            esc = html.escape
            tip = [f"<b>{esc(n)}</b>", esc(f"positions from: {src}")]
            tip += [self.position_tip(p).replace("<br>", " · ") for p in pos]
            tip += [esc(f"{ds}: {m or 'no master file'}") for ds, m in (d.get("datasets") or {}).items()]
            tip += [esc(f"⚠ {e}") for e in errs]
            it.setToolTip("<br>".join(tip))
            lw.addItem(it)
        lw.blockSignals(False)
        rh = lw.sizeHintForRow(0) if names else 18
        lw.setFixedHeight(max(1, min(len(names), 4)) * max(rh, 16) + 2 * lw.frameWidth() + 2)
        lw.setVisible(len(names) > 1 or bool(self.structure))

    def _apply_structure(self):
        """Pos. / Command columns of the scan list; rows of samples not ticked are hidden."""
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            key = it.data(0, Qt.UserRole)
            p = self.position_of(key)
            info = self.scan_info(key)
            it.setText(7, p["id"] if p else "")
            if p:
                it.setData(7, SORT_ROLE, int(p["id"][1:]))
                it.setToolTip(7, self.position_tip(p))
                it.setForeground(7, QtGui.QColor("#999" if p["rare"] else "#000"))
            cmd = info.get("title", "")
            if info.get("end_reason") and info["end_reason"] != "SUCCESS":
                cmd += f"  ({info['end_reason'].lower()})"
            it.setText(8, cmd)
            it.setHidden(not self.sample_shown(key))

    def _sample_ticked(self, item):
        n = item.data(Qt.UserRole)
        if item.checkState() == Qt.Checked:
            self.samples_off.discard(n)
        else:
            self.samples_off.add(n)
        interlog.action("sample shown" if n not in self.samples_off else "sample hidden", n)
        self._apply_structure()
        self._notify_samples()

    def _samples_menu(self, pos):
        it = self.lst_samples.itemAt(pos)
        m = QtWidgets.QMenu(self)
        a_only = m.addAction("Only this sample") if it is not None else None
        a_all = m.addAction("All samples")
        a = m.exec(self.lst_samples.mapToGlobal(pos))
        names = [self.lst_samples.item(i).data(Qt.UserRole) for i in range(self.lst_samples.count())]
        if a is None:
            return
        if a == a_only:
            self.samples_off = set(names) - {it.data(Qt.UserRole)}
        elif a == a_all:
            self.samples_off -= set(names)
        self._fill_samples()
        self._apply_structure()
        self._notify_samples()

    def set_samples_shown(self, names):
        """Show exactly these samples (tests, other windows)."""
        allnames = {self.sample_of(k) for k in self.sources}
        self.samples_off = allnames - set(names)
        self._fill_samples()
        self._apply_structure()
        self._notify_samples()

    # ------------------------------------------------------------------ trend series (positions, left-out scans)
    def scan_number(self, key: str):
        return smp.parse_key(key)[2]

    def skip_text(self, sample: str) -> str:
        return (self.series.get("skip") or {}).get(sample, "")

    def set_skip_text(self, sample: str, text: str):
        d = self.series.setdefault("skip", {})
        if text.strip():
            d[sample] = text.strip()
        else:
            d.pop(sample, None)

    def add_skip(self, key: str):
        s, no = self.sample_of(key), self.scan_number(key)
        cur = self.skip_text(s)
        self.set_skip_text(s, f"{cur}, {no}" if cur else str(no))
        interlog.action("leave out scan", key)
        self.series_changed()

    def is_excluded(self, key: str) -> bool:
        """Left out of trends: typed in 'leave out scans' for its sample, or aborted (if that is on)."""
        txt = self.skip_text(self.sample_of(key))
        if txt:
            ck = (txt, key)
            if ck not in self._skip_cache:
                if len(self._skip_cache) > 20000:
                    self._skip_cache.clear()
                self._skip_cache[ck] = bool(scan_filter(txt, [key]))
            if self._skip_cache[ck]:
                return True
        if self.series.get("skip_aborted", True):
            er = self.scan_info(key).get("end_reason", "")
            if er and er != "SUCCESS":
                return True
        return False

    def position_rows(self):
        """[(key, text, shown, rare, tooltip)] for the positions of the ticked samples (for the series boxes)."""
        rows = []
        shown = self.shown_samples()
        multi = len(shown) > 1
        for s in shown:
            for p in (self.structure.get(s) or {}).get("positions") or []:
                k = f"{s}|{p['label']}"
                on = (self.series.get("pos_on") or {}).get(k, not p["rare"])
                rows.append((k, (f"{s}: " if multi else "") + f"{p['id']} · {p['n']} scans · {p['label']}",
                             on, p["rare"], self.position_tip(p, f"{s}: " if multi else "")))
        return rows

    def series_group(self, key: str) -> Optional[str]:
        """Series label of a scan in the trends ('' = the only series, 'P1', '<sample> P2', …), or None
        when it is not shown (sample not ticked, left out, or its position unticked)."""
        if not self.sample_shown(key) or self.is_excluded(key):
            return None
        multi = len(self.shown_samples()) > 1
        s = self.sample_of(key)
        if not self.series.get("split"):
            return series_label(s, None, multi)
        p = self.position_of(key)
        if p is None:
            return series_label(s, "P?", multi)
        if not (self.series.get("pos_on") or {}).get(f"{s}|{p['label']}", not p["rare"]):
            return None
        return series_label(s, p["id"], multi)

    def series_changed(self, origin=None):
        self._notify_samples()

    def _notify_samples(self):
        for w in (getattr(self.refine_panel, "trends", None), getattr(self.refine_panel, "scanview", None),
                  getattr(self, "fitwin", None)):
            fn = getattr(w, "samples_changed", None)
            if fn is not None:
                fn()

    def _tree_selected(self):
        items = self.tree.selectedItems()
        if items:
            self.open_scan(items[0].data(0, Qt.UserRole))

    def open_scan(self, key):
        if key == self.current_key and self.scan is not None:
            return
        old = self.sample_of(self.current_key) if self.current_key else None
        self.current_key = key
        if self.sample_of(key) != old:
            self._refresh_sample_choices()
        interlog.action("open scan", key)
        self.statusBar().showMessage(f"Loading {key} …")
        self.sigRequest.emit(key)
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            f = it.font(0)
            f.setBold(it.data(0, Qt.UserRole) == key)
            it.setFont(0, f)

    @Slot(object)
    def _scan_loaded(self, scan):
        if scan.key != self.current_key:
            return
        same = self.scan is not None and self.scan.key == scan.key
        if not same:
            interlog.action("scan loaded", scan.key, f"{scan.n_frames} frames", scan.source.path)
        elif scan.n_frames != self.scan.n_frames:
            interlog.action("scan grew", scan.key, f"{scan.n_frames} frames")
        self.scan = scan
        self.lbl_scan.setText(scan.key)
        self.lbl_scan.setToolTip(scan.source.path)
        nf = scan.n_frames
        self.slider.blockSignals(True)
        self.slider.setMaximum(nf - 1)
        self.slider.blockSignals(False)
        self.spin_ref.setMaximum(nf - 1)
        self.frame_line.setBounds((0, nf - 1))
        self._recompute(reset_levels=not same)
        if not same:
            self.frame = min(self.frame, nf - 1)
        self._fix_heat_y(nf)
        self._update_motor_axis()
        self._update_motor_line()
        pend = self._pending_frame
        if pend is not None and pend[0] == scan.key:
            self._pending_frame = None
            self.set_frame(min(pend[1], nf - 1), force=True)
        elif self.chk_follow.isChecked():
            self.set_frame(nf - 1)
        else:
            self.set_frame(min(self.frame, nf - 1), force=True)
        self.compare.scan_updated(scan)
        self.fitwin.scan_updated(scan)
        self.amorphwin.scan_updated(scan)
        self.detview.scan_updated(scan)

    # ------------------------------------------------------------------ processing
    def _filled(self):
        s = self.scan
        c = self.filled_cache.get(s.key)
        if c is not None and c[0] == s.n_frames:
            return c[1]
        if c is not None and c[0] < s.n_frames and c[1].shape[1] == s.I.shape[1]:
            F = np.vstack([c[1], proc.fill_nan(s.I[c[0]:])])
        else:
            F = proc.fill_nan(s.I)
        self.filled_cache = {s.key: (s.n_frames, F)}
        return F

    def _background(self, F):
        s = self.scan
        w = proc.window_points(s.q, self.spin_bgwin.value())
        c = self.bg_cache.get(s.key)
        if c is not None and c[0] == w and c[1].shape[0] == F.shape[0]:
            return c[1]
        if c is not None and c[0] == w and c[1].shape[0] < F.shape[0]:
            bg = np.vstack([c[1], proc.snip(F[c[1].shape[0]:], w)])
        else:
            QtWidgets.QApplication.setOverrideCursor(Qt.WaitCursor)
            try:
                bg = proc.snip(F, w)
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        self.bg_cache = {s.key: (w, bg)}
        return bg

    # ------------------------------------------------------------------ intensity modes
    def bg_on(self) -> bool:
        return self.cmb_bg.currentIndex() == 1

    def norm_mode(self) -> int:
        return self.cmb_norm.currentIndex()

    def pk_range(self):
        a, b = self.spin_pk0.value(), self.spin_pk1.value()
        return (min(a, b), max(a, b))

    def mode_key(self):
        """Everything the displayed intensities depend on (for caches)."""
        return (self.bg_on(), self.norm_mode(), self.spin_bgwin.value(),
                self.pk_range() if self.norm_mode() in (proc.N_PEAK, proc.N_AREA) else None)

    def mode_text(self) -> str:
        n = self.norm_mode()
        s = "I − bg (SNIP)" if self.bg_on() else "I"
        if n == proc.N_MEDIAN:
            s = f"({s}) / median" if self.bg_on() else "I / median"
        elif n in (proc.N_PEAK, proc.N_AREA):
            a, b = self.pk_range()
            what = "peak height" if n == proc.N_PEAK else "peak area"
            s = f"({s}) / {what} q {a:g}–{b:g}" if self.bg_on() else f"I / {what} q {a:g}–{b:g}"
        return s

    def set_mode(self, bg: bool, norm: int):
        """Set background and normalization (programmatic use and tests)."""
        for c, v in ((self.cmb_bg, int(bool(bg))), (self.cmb_norm, int(norm))):
            c.blockSignals(True)
            c.setCurrentIndex(v)
            c.blockSignals(False)
        self._norm_changed()

    def _norm_factors(self, q, F, Y):
        return proc.norm_factors(q, F, Y, self.norm_mode(), self.pk_range(), baseline=not self.bg_on())

    def norm_factor_of(self, q, I):
        """Divisor applied to a raw pattern I when no background is subtracted (1 if none)."""
        f = self._norm_factors(q, I[None, :], I[None, :])
        return 1.0 if f is None else float(f[0])

    def _norm_changed(self):
        peak = self.norm_mode() in (proc.N_PEAK, proc.N_AREA)
        self.pk_region.setVisible(peak or self.chk_trace.isChecked())
        self.tw.setVisible(self.chk_trace.isChecked())
        self._recompute(reset_levels=True)

    def _pk_region_moved(self):
        if self._pk_sync:
            return
        a, b = self.pk_region.getRegion()
        self._pk_sync = True
        self.spin_pk0.setValue(a)
        self.spin_pk1.setValue(b)
        self._pk_sync = False

    def _pk_spins_changed(self):
        if self._pk_sync:
            return
        self._pk_sync = True
        self.pk_region.setRegion(self.pk_range())
        self._pk_sync = False
        self._pk_changed()

    def _pk_changed(self):
        if self.norm_mode() in (proc.N_PEAK, proc.N_AREA) or self.chk_trace.isChecked():
            self._recompute(reset_levels=self.norm_mode() in (proc.N_PEAK, proc.N_AREA))

    def _pk_from_view(self):
        a, b = self.vb1.viewRange()[0]
        self._pk_sync = True
        self.spin_pk0.setValue(a)
        self.spin_pk1.setValue(b)
        self.pk_region.setRegion((a, b))
        self._pk_sync = False
        self._pk_changed()

    def _recompute(self, reset_levels=False):
        if self.scan is None:
            return
        q = self.scan.q
        F = self._filled()
        bgon = self.bg_on()
        need_bg = bgon or self.chk_showbg.isChecked()
        bg = self._background(F) if need_bg else None
        Y = F - bg if bgon else F
        BG = bg.copy() if (bg is not None and not bgon) else None
        fac = self._norm_factors(q, F, Y)
        if fac is not None and self.norm_mode() in (proc.N_PEAK, proc.N_AREA):
            k = int((~np.isfinite(fac)).sum())
            if k:
                a, b = self.pk_range()
                self.statusBar().showMessage(f"No peak above the baseline in q {a:g}–{b:g} in {k} of {len(fac)} "
                                             "frames: shown as gaps", 8000)
        if fac is not None:
            with np.errstate(all="ignore"):
                P = Y / fac[:, None]
                if BG is not None:
                    BG /= fac[:, None]
        else:
            P = Y.copy()
        # peak trace: height or area in the range before normalization
        if self.chk_trace.isChecked():
            kind = proc.N_AREA if self.norm_mode() == proc.N_AREA else proc.N_PEAK
            a, b = self.pk_range()
            self.trace_vals = proc.peak_measure(q, Y, a, b, kind, baseline=not bgon)
            self.p4.setLabel("bottom", ("peak area" if kind == proc.N_AREA else "peak height")
                             + (" (I − bg)" if bgon else ""))
            self.curve_trace.setData(self.trace_vals, np.arange(len(self.trace_vals)))
        else:
            self.trace_vals = None
            self.curve_trace.setData([], [])
        self.P, self.BG = P, BG
        self.floor = proc.positive_floor(P)
        self._ylabel = self.mode_text()
        self._update_heatmap(reset_levels)
        self._show_frame()

    # ------------------------------------------------------------------ averaging of the current frame
    def avg_window(self):
        """(m, p): frames averaged before and after the shown frame."""
        return self.spin_avg_m.value(), self.spin_avg_p.value()

    def avg_range(self, f=None):
        """Frames averaged for the shown frame: lo … hi (clipped to the scan)."""
        f = self.frame if f is None else f
        n = self.scan.n_frames if self.scan is not None else 1
        m, p = self.avg_window()
        return max(0, f - m), min(n - 1, f + p)

    def process_pattern(self, q, I, cache, need_bg=False):
        """One gap-filled raw pattern -> (displayed linear y, background in display units or None),
        using background, normalization and SNIP window. `cache` (dict) keeps the SNIP background."""
        bgon = self.bg_on()
        bg = None
        if bgon or need_bg:
            win = proc.window_points(q, self.spin_bgwin.value())
            if win not in cache:
                cache.clear()
                cache[win] = proc.snip(I[None, :], win)[0]
            bg = cache[win]
        y = I - bg if bgon else I.copy()
        bgd = bg.copy() if (bg is not None and not bgon) else None
        fac = self._norm_factors(q, I[None, :], y[None, :])
        if fac is not None:
            with np.errstate(all="ignore"):
                y = y / fac[0]
                if bgd is not None:
                    bgd = bgd / fac[0]
        return y, bgd

    def current_raw(self):
        """Gap-filled raw intensity of the shown frame, averaged over the window."""
        lo, hi = self.avg_range()
        F = self._filled()
        return F[lo:hi + 1].mean(axis=0) if hi > lo else F[self.frame]

    def _current(self):
        """(y, bg) as displayed (linear) for the shown frame: the averaged pattern if a window is set."""
        f = self.frame
        lo, hi = self.avg_range()
        if hi <= lo:
            return self.P[f], (self.BG[f] if self.BG is not None else None)
        s = self.scan
        show_bg = self.chk_showbg.isChecked()
        key = (s.key, s.n_frames, lo, hi, self.mode_key(), show_bg)
        if key != self._cur_key:
            self._cur_val = self.process_pattern(s.q, self.current_raw(), {}, need_bg=show_bg)
            self._cur_key = key
        return self._cur_val

    def _y(self, arr):
        if self.chk_log1d.isChecked():
            return np.log10(np.clip(arr, self.floor, None))
        return arr

    # ------------------------------------------------------------------ heatmap
    def _update_heatmap(self, reset_levels=False):
        if self.P is None:
            return
        q = self.scan.q
        H = self.P
        if self.chk_loghm.isChecked():
            H = np.log10(np.clip(H, self.floor, None))
        H = H.astype(np.float32)
        dq = (q[-1] - q[0]) / (len(q) - 1)
        if np.ptp(np.diff(q)) > 1e-3 * dq:  # non-uniform grid: resample for display
            qu = np.linspace(q[0], q[-1], len(q))
            H = np.array([np.interp(qu, q, r) for r in H], dtype=np.float32)
        key = (self.scan.key, self.mode_key(), self.chk_loghm.isChecked())
        with warnings.catch_warnings():  # frames without the normalization peak are all-NaN rows
            warnings.simplefilter("ignore", RuntimeWarning)
            self._set_image(H, key, reset_levels)
        self.img.setRect(QtCore.QRectF(q[0] - dq / 2, -0.5, q[-1] - q[0] + dq, H.shape[0]))
        self._draw_phases()

    def _set_image(self, H, key, reset_levels):
        if reset_levels or key != self._levels_key:
            finite = H[np.isfinite(H)]
            lv = np.percentile(finite, [1, 99.7]) if finite.size else (0, 1)
            self.img.setImage(H, autoLevels=False, levels=lv)
            self.hist.setLevels(*lv)
            self._levels_key = key
        else:
            self.img.setImage(H, autoLevels=False)

    # ------------------------------------------------------------------ frames
    def set_frame(self, f, force=False):
        if self.scan is None:
            return
        f = int(max(0, min(int(f), self.scan.n_frames - 1)))
        if f == self.frame and not force and self.slider.value() == f:
            return
        self.frame = f
        if self.slider.value() != f:
            self.slider.blockSignals(True)
            self.slider.setValue(f)
            self.slider.blockSignals(False)
        self._updating_line = True
        self.frame_line.setValue(f)
        self._updating_line = False
        self._show_frame()

    def step(self, d):
        self.set_frame(self.frame + d)

    def _toggle_play(self, on):
        self.btn_play.setText("Pause" if on else "Play")
        if on:
            if self.chk_sound.isChecked() and self.scan is not None and self.scan.n_frames == 1:
                self.hear_frame()                         # one frame: 3 s of sound, then Play stops
                QTimer.singleShot(3000, lambda: self.btn_play.setChecked(False))
                return
            self.play_timer.start(int(1000 / self.spin_fps.value()))
            if self.chk_sound.isChecked():
                self._start_scan_sound(self.frame)
        else:
            self.play_timer.stop()
            self.player.stop()
            self._sound_from = None

    def _play_tick(self):
        if self.scan is None:
            return
        nf = self.scan.n_frames
        nxt = (self.frame + 1) % nf
        self.set_frame(nxt)
        if nxt == 0 and self.chk_sound.isChecked() and self._sound_from is not None:
            self._start_scan_sound(0)                     # looped: the sound starts again with the scan

    # ------------------------------------------------------------------ sound
    def _sound_frames(self, f0: int, f1: int):
        """Rows f0 … f1 as shown (raw, gap-filled, with the −/+ averaging of the frame bar)."""
        F = self._filled()
        rows = []
        for f in range(f0, f1 + 1):
            lo, hi = self.avg_range(f)
            rows.append(F[lo:hi + 1].mean(axis=0))
        return np.array(rows)

    def _sound_opts(self):
        return dict(hz_per_q=float(self.spin_hz.value()), background=self.act_bg.isChecked())

    def _play_sound(self, x, what):
        ok = self.player.play(x)
        msg = f"♪ {what}: {x.size / sonify.SR:.1f} s" if ok else f"♪ no sound: {self.player.error}"
        self.statusBar().showMessage(msg, 5000)
        interlog.action("sound", what, msg)
        self._last_sound = x
        return ok

    def hear_frame(self):
        if self.scan is None:
            return None
        row = self._sound_frames(self.frame, self.frame)[0]
        x = sonify.frame_sound(self.scan.q, row, 3.0, **self._sound_opts())
        self._play_sound(x, f"frame {self.frame} (3 s, peak {sonify.dominant_hz(x):.0f} Hz)")
        return x

    def _start_scan_sound(self, f0: int):
        sc = self.scan
        if sc is None:
            return None
        rows = self._sound_frames(f0, sc.n_frames - 1)
        x = sonify.scan_sound(sc.q, rows, self.spin_fps.value(), **self._sound_opts())
        self._sound_from = f0
        self._play_sound(x, f"frames {f0}–{sc.n_frames - 1} at {self.spin_fps.value()} fps")
        return x

    def _fps_changed(self, v):
        self.play_timer.setInterval(int(1000 / v))
        if self.btn_play.isChecked() and self.chk_sound.isChecked() and self._sound_from is not None:
            self._start_scan_sound(self.frame)

    def save_sound(self, scan: bool, path: str = ""):
        if self.scan is None:
            return ""
        if not path:
            name = f"{self.scan.key}_{'scan' if scan else f'frame{self.frame}'}.wav"
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save sound", name, "WAV (*.wav)")
            if not path:
                return ""
        if scan:
            x = sonify.scan_sound(self.scan.q, self._sound_frames(0, self.scan.n_frames - 1), self.spin_fps.value(),
                                  **self._sound_opts())
        else:
            x = sonify.frame_sound(self.scan.q, self._sound_frames(self.frame, self.frame)[0], 3.0, **self._sound_opts())
        sonify.write_wav(path, x)
        interlog.action("sound saved", path, f"{x.size / sonify.SR:.1f} s")
        self.statusBar().showMessage(f"Saved {path}", 5000)
        return path

    def _frame_line_moved(self):
        if not self._updating_line:
            self.set_frame(round(self.frame_line.value()))

    def _show_frame(self):
        if self.P is None:
            return
        s, f = self.scan, self.frame
        q = s.q
        cur, cur_bg = self._current()
        self.curve.setData(q, self._y(cur))
        if self.chk_ref.isChecked():
            r = min(self.spin_ref.value(), s.n_frames - 1)
            self.curve_ref.setData(q, self._y(self.P[r]))
        else:
            self.curve_ref.setData([], [])
        if cur_bg is not None and self.chk_showbg.isChecked():
            self.curve_bg.setData(q, self._y(cur_bg))
        else:
            self.curve_bg.setData([], [])
        lab = ("log₁₀ " if self.chk_log1d.isChecked() else "") + getattr(self, "_ylabel", "I")
        self.p1.setLabel("left", lab)
        tot = np.nansum(s.I[f])
        lo, hi = self.avg_range()
        avg = f"  avg {lo}–{hi}" if hi > lo else ""
        self.lbl_frame.setText(f"frame {f:4d}/{s.n_frames - 1}  #{s.frame_idx[f]:04d}{avg}{self._motor_text(f)}")
        self.avg_band.setVisible(hi > lo)
        self.trace_line.setValue(f)
        if hi > lo:
            self.avg_band.setRegion((lo - 0.5, hi + 0.5))
        self.lbl_frame.setToolTip(f"ΣI = {tot:.4g}")
        fk = (s.key, f, lo, hi)
        if fk != self._last_frame_log:
            self._last_frame_log = fk
            interlog.log("frames", s.key, f, f"#{s.frame_idx[f]:04d}", f"avg {lo}-{hi}",
                         "playing" if self.btn_play.isChecked() else "")
        self._show_mask()
        self.refine_panel.update_active()
        self.refine_panel.show_overlay()
        self.fitwin.update_current()
        self.amorphwin.update_current()
        self.detview.update_current()
        self.refine_panel.trends.update_current()
        self._auto_y()

    def _show_mask(self):
        s = self.scan
        masks = s.mask_set
        cur = s.masks[self.frame] if self.frame < len(s.masks) else ""
        if not masks:
            self.lbl_mask.setText("mask: ? (not in header)")
            self.lbl_mask.setStyleSheet("color:#888")
            self.lbl_mask.setToolTip("")
        elif len(masks) == 1:
            self.lbl_mask.setText(f"mask: {scanio.mask_basename(masks[0])}")
            self.lbl_mask.setStyleSheet("color:#333")
            self.lbl_mask.setToolTip(masks[0])
        else:
            self.lbl_mask.setText(f"mask: {scanio.mask_basename(cur) or '?'}  (⚠ {len(masks)} different masks in scan)")
            self.lbl_mask.setStyleSheet("color:#c00; font-weight:600")
            self.lbl_mask.setToolTip("Masks used in this scan:" + chr(10) + chr(10).join(masks))

    def _auto_y_full(self):
        self._auto_y()

    def _auto_y(self, force=False):
        """Fit the y range to what is shown in the visible q window.

        With *Auto-fit Y* on: always. With it off (y range kept, e.g. zoomed by hand) only when the
        scan, the intensity mode or log changes (the scale can change by 10⁵), or when the current
        curve has left the view entirely (all its points above or all below it)."""
        self.compare.refresh()  # pinned comparison curves follow mode, log and offset
        if self.P is None:
            return
        q = self.scan.q
        x0, x1 = self.vb1.viewRange()[0]
        m = (q >= x0) & (q <= x1)
        if m.sum() < 2:
            return
        cur, cur_bg = self._current()
        ykey = (self.scan.key, self.mode_key(), self.chk_log1d.isChecked())
        if not self.chk_autoy.isChecked() and not force:
            if ykey != self._yfit_key:
                force = True
            else:
                yc = self._y(cur[m])
                yc = yc[np.isfinite(yc)]
                y0, y1 = self.vb1.viewRange()[1]
                if yc.size and (yc.min() > y1 or yc.max() < y0):
                    force = True
                    self.statusBar().showMessage("The curve had left the view: y range refitted "
                                                 "(tick Auto-fit Y to follow every frame)", 4000)
            if not force:
                return
        self._yfit_key = ykey
        ys = [self._y(cur[m])] if self.curve.isVisible() else []
        ys += self.compare.y_in_window(x0, x1)
        if self.chk_ref.isChecked():
            ys.append(self._y(self.P[min(self.spin_ref.value(), self.scan.n_frames - 1)][m]))
        if cur_bg is not None and self.chk_showbg.isChecked():
            ys.append(self._y(cur_bg[m]))
        if not ys:
            return
        y = np.concatenate(ys)
        y = y[np.isfinite(y)]
        if y.size == 0:
            return
        lo, hi = float(y.min()), float(y.max())
        if hi <= lo:
            hi = lo + (abs(lo) * 0.1 or 1.0)
        self.vb1.setYRange(lo, hi, padding=0.04)

    # ------------------------------------------------------------------ phases
    def _load_phases(self):
        try:
            self.phases = ph.load_phases(self.phases_path, qmax=25.0)
        except Exception as e:
            QtWidgets.QMessageBox.warning(self, "Phases", f"Could not read {self.phases_path}:\n{e}")
            return
        state = {n: c.isChecked() for n, c in self.phase_checks.items()} or getattr(self, "_phase_state", {})
        while self.phase_layout.count():
            w = self.phase_layout.takeAt(0).widget()
            if w is not None:
                w.deleteLater()
        self.phase_checks = {}
        self.phase_min_spins = {}
        for i, p in enumerate(self.phases):
            cb = QtWidgets.QCheckBox(p.name)
            cb.setChecked(state.get(p.name, p.enabled))
            cb.setStyleSheet(f"QCheckBox {{ color: {p.color}; font-weight: 600; }}")
            cb.setToolTip(p.description)
            cb.toggled.connect(lambda *_: self._draw_phases())
            sp = QtWidgets.QDoubleSpinBox(minimum=0, maximum=100, decimals=0, singleStep=5, suffix=" %")
            sp.setSpecialValueText("all")
            sp.setKeyboardTracking(False)
            sp.setValue(self.phase_min.get(p.name, 0.0))
            sp.setFixedWidth(64)
            sp.setToolTip(f"{p.name}: hide the reflections weaker than this share of its strongest one (30 % = 0.3), "
                          "in the pattern, the stick strip and the heatmap, with their hkl labels. 'all' = only the "
                          "global min I applies; otherwise the larger of the two.")
            sp.valueChanged.connect(lambda v, n=p.name: self._phase_min_changed(n, v))
            self.phase_layout.addWidget(cb, i // 2, 2 * (i % 2))
            self.phase_layout.addWidget(sp, i // 2, 2 * (i % 2) + 1)
            self.phase_checks[p.name] = cb
            self.phase_min_spins[p.name] = sp
        self.refine_panel.set_phases(self.phases)
        self._draw_phases()

    def _phase_min_changed(self, name: str, v: float):
        self.phase_min[name] = float(v)
        interlog.action("phase min I", name, f"{v:.0f} %")
        self._draw_phases()

    def phase_threshold(self, name: str) -> float:
        """Relative intensity (%) below which a phase's reflections get no line: the larger of the global
        min I and the phase's own setting."""
        return max(self.spin_minI.value(), self.phase_min.get(name, 0.0))

    ARTEFACT_COLORS = {"masked gap": (120, 120, 120), "coverage step": (255, 140, 0),
                       "attenuation step": (230, 80, 0), "frame-invariant": (150, 60, 200), "imprint": (220, 60, 160)}

    def set_artefact_bands(self, bands):
        """Shade suspected detector / mask / integration features: [(q0, q1, kind, used)] in the
        pattern and the heatmap (used ones stronger). Empty list clears."""
        for plot, it in getattr(self, "artefact_items", []):
            plot.removeItem(it)
        self.artefact_items = []
        for q0, q1, kind, used in bands:
            rgb = self.ARTEFACT_COLORS.get(kind, (120, 120, 120))
            for plot in (self.p1, self.p3):
                it = pg.LinearRegionItem((q0, max(q1, q0 + 1e-3)), movable=False,
                                         brush=pg.mkBrush(*rgb, 60 if used else 25), pen=pg.mkPen(None))
                it.setZValue(-20)
                it.setToolTip(f"suspected {kind}: q {q0:.3f}–{q1:.3f} Å⁻¹" + ("" if used else " (candidate)"))
                plot.addItem(it, ignoreBounds=True)
                self.artefact_items.append((plot, it))

    def _enabled_phases(self):
        return [p for p in self.phases if self.phase_checks.get(p.name) and self.phase_checks[p.name].isChecked()]

    def _draw_phases(self):
        for plot, item in self.phase_items:
            plot.removeItem(item)
        self.phase_items = []
        self.labels1, self.labels2 = [], []
        on = self._enabled_phases()
        minI = self.spin_minI.value()
        nf = self.scan.n_frames if self.scan is not None else 1
        ticks = []
        lw = self.spin_line_w.value()
        font = QtGui.QFont("Arial", self.spin_label_pt.value())
        font.setBold(self.chk_label_bold.isChecked())
        for row, p in enumerate(on):
            col = QtGui.QColor(p.color)
            q, rel = p.q, p.rel
            if len(q) == 0:
                continue
            pmin = self.phase_min.get(p.name, 0.0)
            thr = max(minI, pmin)
            strong = rel >= thr
            # main pattern: dashed full-height lines (y updated with the view)
            c = QtGui.QColor(col)
            c.setAlpha(170)
            it = pg.PlotDataItem(*pairs(q[strong], 0, 1), connect="pairs",
                                 pen=pg.mkPen(c, width=lw, style=Qt.DashLine))
            it.setZValue(-5)
            self.p1.addItem(it, ignoreBounds=True)
            self.phase_items.append((self.p1, it))
            # stick strip: one row per phase, height ∝ intensity
            keep = rel >= max(min(minI, 1.0), pmin)
            st = pg.PlotDataItem(*pairs(q[keep], row, row + STICK_H * rel[keep] / 100.0), connect="pairs",
                                 pen=pg.mkPen(col, width=max(2.0, lw + 0.5)))
            self.p2.addItem(st)
            self.phase_items.append((self.p2, st))
            ticks.append((row + 0.4, p.name))
            # hkl labels
            if self.chk_hkl.isChecked():
                for r in p.reflections:
                    if r.rel < thr:
                        continue
                    t1 = pg.TextItem(r.hkl, color=col, angle=90, anchor=(1, 0.5))
                    t1.setFont(font)
                    t1.setZValue(-4)
                    self.p1.addItem(t1, ignoreBounds=True)
                    self.phase_items.append((self.p1, t1))
                    self.labels1.append((t1, r.q, r.rel))
                    t2 = pg.TextItem(r.hkl, color=col, anchor=(0.5, 1))
                    t2.setFont(font)
                    t2.setPos(r.q, row + STICK_H * r.rel / 100.0)
                    self.p2.addItem(t2, ignoreBounds=True)
                    self.phase_items.append((self.p2, t2))
                    self.labels2.append((t2, r.q, r.rel, row))
            # heatmap
            if self.chk_hmlines.isChecked():
                c2 = QtGui.QColor(col)
                c2.setAlpha(200)
                hstrong = rel >= max(thr, HEATMAP_MIN_I)
                hm = pg.PlotDataItem(*pairs(q[hstrong], -0.5, nf - 0.5), connect="pairs",
                                     pen=pg.mkPen(c2, width=lw, style=Qt.DashLine))
                hm.setZValue(5)
                self.p3.addItem(hm, ignoreBounds=True)
                self.phase_items.append((self.p3, hm))
        self.p2.getAxis("left").setTicks([ticks, []])
        self.p2.setYRange(0, max(1, len(on)), padding=0.02)
        self._apply_line_width(lw)
        self._layout_labels()
        if getattr(self, "detview", None) is not None:
            self.detview.phases_changed()

    def _fix_heat_y(self, nf: int):
        """Pin the heatmap's y range to all frames (also when the scan grows): no vertical pan / zoom."""
        self.vb3.setLimits(yMin=-0.5, yMax=nf - 0.5, minYRange=nf, maxYRange=nf)
        self.vb3.setYRange(-0.5, nf - 0.5, padding=0)

    def _apply_line_width(self, lw: float):
        """Frame markers drawn as thick as the reference lines (heatmap: current frame and the
        edges of the −/+ averaging band; peak trace: current frame)."""
        red = (255, 40, 40)
        fw = max(FRAME_LINE_MIN, lw + 1.0)
        self.frame_line.setPen(pg.mkPen(red, width=fw))
        self.frame_line.setHoverPen(pg.mkPen((255, 120, 0), width=fw + 2))
        for ln in self.avg_band.lines:
            ln.setPen(pg.mkPen(red + (170,), width=lw))
        self.trace_line.setPen(pg.mkPen(red, width=lw))

    def _layout_labels(self):
        """Show only hkl labels inside the q window that do not overlap (strongest win)."""
        if not (self.labels1 or self.labels2):
            self._update_phase_line_y()
            return
        x0, x1 = self.vb1.viewRange()[0]
        px_per_q = max(self.vb1.width(), 1) / max(x1 - x0, 1e-9)

        def cull(items, sep_px, key=lambda it: 0):
            kept = {}
            for it in sorted(items, key=lambda it: -it[2]):
                t, qq = it[0], it[1]
                ok = x0 <= qq <= x1
                if ok:
                    lst = kept.setdefault(key(it), [])
                    ok = all(abs(qq - k[1]) * px_per_q >= sep_px(it, k) for k in lst)
                    if ok:
                        lst.append(it)
                t.setVisible(ok)

        pt = self.spin_label_pt.value() * (1.1 if self.chk_label_bold.isChecked() else 1.0)
        sep1 = max(LABEL_PX, 1.45 * pt)     # vertical labels: line height of the font
        cw = 0.5 * pt                       # half the width of one character (px)
        cull(self.labels1, lambda a, b: sep1)
        cull(self.labels2, lambda a, b: cw * (len(a[0].textItem.toPlainText()) + len(b[0].textItem.toPlainText())) + 4,
             key=lambda it: it[3])
        self._update_phase_line_y()

    def _update_phase_line_y(self):
        y0, y1 = self.vb1.viewRange()[1]
        for plot, it in self.phase_items:
            if plot is self.p1 and isinstance(it, pg.PlotDataItem):
                x, _ = it.getData()
                if x is None or len(x) == 0:
                    continue
                it.setData(x, np.tile([y0, y1], len(x) // 2))
        ytop = y1 - 0.01 * (y1 - y0)
        for t, qq, _ in self.labels1:
            if t.isVisible():
                t.setPos(qq, ytop)

    def _nearest_reflection(self, qv, tol):
        best = None
        for p in self._enabled_phases():
            for r in p.reflections:
                d = abs(r.q - qv)
                if (d < tol and r.rel >= max(min(self.spin_minI.value(), 1.0), self.phase_min.get(p.name, 0.0))
                        and (best is None or d < best[0])):
                    best = (d, p, r)
        return best

    # ------------------------------------------------------------------ mouse
    def _hover_main(self, pos):
        if self.scan is None:
            return
        for vb, plot in ((self.vb1, self.p1), (self.p2.getViewBox(), self.p2)):
            if vb.sceneBoundingRect().contains(pos):
                pt = vb.mapSceneToView(pos)
                qv = pt.x()
                xr = vb.viewRange()[0]
                tol = 6 * (xr[1] - xr[0]) / max(vb.width(), 1)
                i = int(np.clip(np.searchsorted(self.scan.q, qv), 0, len(self.scan.q) - 1))
                txt = f"q = {qv:.4f} Å⁻¹   d = {2 * np.pi / qv if qv > 0 else np.inf:.4f} Å   " \
                      f"I = {self._current()[0][i]:.4g}" if self.P is not None else ""
                hit = self._nearest_reflection(qv, tol)
                if hit:
                    _, p, r = hit
                    txt += f"   ▸ {p.name} ({r.hkl})  q = {r.q:.4f}  d = {r.d:.4f} Å  I_rel = {r.rel:.0f}"
                self.status_cursor.setText(txt)
                return

    def _hover_heat(self, pos):
        if self.scan is None or not self.vb3.sceneBoundingRect().contains(pos):
            return
        pt = self.vb3.mapSceneToView(pos)
        f = int(round(pt.y()))
        if 0 <= f < self.scan.n_frames:
            qv = pt.x()
            i = int(np.clip(np.searchsorted(self.scan.q, qv), 0, len(self.scan.q) - 1))
            self.status_cursor.setText(f"frame {f}{self._motor_text(f)}   q = {qv:.4f} Å⁻¹   value = {self.P[f][i]:.4g}   "
                                       "(click to select frame)")

    def _click_heat(self, ev):
        if self.scan is None or ev.button() != Qt.LeftButton:
            return
        pos = ev.scenePos()
        if not self.vb3.sceneBoundingRect().contains(pos):
            return
        if ev.double():
            self._fix_heat_y(self.scan.n_frames)
            self._reset_x()
            return
        self.set_frame(round(self.vb3.mapSceneToView(pos).y()))

    def _click_main(self, ev):
        if ev.double() and self.scan is not None and self.vb1.sceneBoundingRect().contains(ev.scenePos()):
            self._reset_x()
            self._auto_y(force=True)

    def _reset_x(self):
        q = self.scan.q
        self.vb1.setXRange(q[0], q[-1], padding=0.01)
