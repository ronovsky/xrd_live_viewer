"""Le Bail / Rietveld fits of whole scans, frame by frame, and their trends against the scan number.

ScanFitter keeps a queue of scans to fit and runs them one scan at a time in the rietx engine
process (``python -m xrdlive.refine job`` with kind "scan"): the engine reads the scan itself (no
file I/O in the GUI thread), fits the frames in parallel worker processes (each frame from a cold
start, no chaining) and streams one record per frame. Records are kept here by setup (phases,
options, q range, …: results of different setups are never mixed) and saved by the engine in the
results folder; at start the engine reads that folder back (kind "collect").

TrendWindow plots refined parameters against the scan number, one point per scan: by default the
frame where the chosen phase is most abundant (largest scale / amount), or the mean of the frames,
or the last frame; or every frame of one scan.
"""
from __future__ import annotations

import json
import os
import time
from collections import OrderedDict
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import interlog, refine
from .compare import PALETTE, parse_frames, scan_filter, scan_no
from .trendplots import TrendStack
from .seriesfilter import SeriesFilter, group_order, leave_out_menu
from .widgets import SORT_ROLE, SortTableItem, adjustable_columns, fit_columns

GROW_MIN_FRAMES = 5      # a growing scan is refitted once this many new frames are in…
GROW_QUIET_S = 60.0      # …or when it has not grown for this long
SCAN_TIMEOUT_S = 6 * 3600

POINT_MODES = ("per scan: frame with the most of the phase", "per scan: mean of its frames",
               "per scan: last frame", "frames of one scan", "per scan: frame N",
               "per scan: frame N, averaged −/+ frames", "per scan: most of the phase, averaged −/+ frames")
M_MAX, M_MEAN, M_LAST, M_ONE, M_FRAME, M_FRAME_AVG, M_MAX_AVG = range(7)
AMOUNTS = OrderedDict([
    ("area", ("integrated intensity", "∫ phase curve dq: Le Bail and Rietveld")),
    ("area_frac", ("intensity share (%)", "the phase's share of the summed phase intensities")),
    ("scale", ("scale (Rietveld)", "Rietveld scale factor (degenerate in Le Bail: not shown)")),
    ("wf", ("weight fraction (%, Rietveld)", "of the modelled crystalline phases")),
])
PARAMS = OrderedDict([
    ("amount", "amount"), ("a", "a (Å)"), ("c", "c (Å)"), ("size_nm", "size (nm)"),
    ("strain_pct", "microstrain (%)"), ("rwp", "Rwp"),
])
PARAMS_ON = ("amount", "a", "size_nm", "rwp")
HEAT_SCALES = OrderedDict([
    ("lin", ("linear", "Colours linear between the 1st and 99th percentile")),
    ("log", ("log", "Colours ∝ log10(value), from the 99th percentile down by the set number of decades; values "
                    "below that cutoff (and ≤ 0) get the lowest colour. Resolves small values, e.g. a fading phase.")),
    ("logmin", ("log above the minimum", "Colours ∝ log10(value − smallest value of the map), down by the set "
                "number of decades (cutoff); resolves very small changes on top of a large value (a, c, size).")),
])
SYMBOLS = ("o", "s", "t", "d", "+", "x")


def _v(x):
    """(value, esd) or value -> (value, esd) floats (NaN if missing)."""
    if x is None:
        return np.nan, np.nan
    if isinstance(x, (list, tuple)):
        v = x[0] if len(x) else None
        e = x[1] if len(x) > 1 else None
        return (np.nan if v is None else float(v)), (np.nan if e is None else float(e))
    return float(x), np.nan


# ======================================================================= queue + process
class ScanFitter(QtCore.QObject):
    """Queue of scan fits and the store of their per-frame records."""

    changed = QtCore.Signal()          # store or queue changed (redraw)
    status = QtCore.Signal(str)

    def __init__(self, panel):
        super().__init__(panel)
        self.panel = panel
        self.win = panel.win
        self.store: Dict[str, Dict[str, Dict[int, dict]]] = {}   # setup id -> scan key -> frame -> record
        self.setups: Dict[str, dict] = {}                         # setup id -> dict(setup, label, t)
        self.queue: List[dict] = []
        self.proc: Optional[QtCore.QProcess] = None
        self.current: Optional[dict] = None
        self._buf = b""
        self._t0 = 0.0
        self._n = 0
        self.auto_keys: Dict[str, dict] = {}   # scans followed automatically: key -> dict(n, t)
        self.loaded_dir = None

    # ---------------------------------------------------------- store
    def add_record(self, rec: dict):
        sid, key = rec.get("setup_id"), rec.get("key")
        if not sid or not key or rec.get("frame") is None:
            return
        self.store.setdefault(sid, {}).setdefault(key, {})[int(rec["frame"])] = rec

    def done_frames(self, sid: str, key: str) -> List[int]:
        return sorted(self.store.get(sid, {}).get(key, {}))

    def register_setup(self, sid: str, setup: dict, label: Optional[str] = None):
        if sid not in self.setups:
            self.setups[sid] = dict(setup=setup, label=label or refine.setup_label(setup), t=time.time())
        else:
            self.setups[sid]["t"] = time.time()

    def clear_setup(self, sid: str):
        self.store.pop(sid, None)
        self.changed.emit()

    # ---------------------------------------------------------- queue
    def busy(self) -> bool:
        return self.proc is not None

    def queued(self, key: str, sid: str) -> bool:
        return any(j.get("source", {}).get("key") == key and j.get("setup_id") == sid for j in self.queue) or \
            (self.current is not None and self.current.get("source", {}).get("key") == key
             and self.current.get("setup_id") == sid)

    def enqueue(self, job: dict, front=False):
        if job["kind"] == "scan" and self.queued(job["source"]["key"], job["setup_id"]):
            return False
        if front:
            self.queue.insert(0, job)
        else:
            self.queue.append(job)
        self._next()
        return True

    def load_saved(self, results_dir: str):
        if not results_dir or self.loaded_dir == os.path.normcase(os.path.abspath(results_dir)):
            return
        self.loaded_dir = os.path.normcase(os.path.abspath(results_dir))
        self.enqueue(dict(kind="collect", results_dir=results_dir), front=True)

    def stop(self):
        self.queue = []
        self.auto_keys = {}
        if self.proc is not None:
            self.proc.kill()
        self.status.emit("Stopped.")

    def _next(self):
        if self.proc is not None or not self.queue or self.panel.engine is None:
            self._emit_status()
            return
        job = self.queue.pop(0)
        if job["kind"] == "scan":
            # frames done meanwhile (another job, saved results) are not fitted again
            job["skip"] = sorted(set(job.get("skip") or []) | set(self.done_frames(job["setup_id"],
                                                                                  job["source"]["key"])))
        self.current = job
        self._buf = b""
        self._t0 = time.time()
        self._n = 0
        pr = QtCore.QProcess(self)
        env = QtCore.QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONIOENCODING", "utf-8")
        pr.setProcessEnvironment(env)
        pr.setWorkingDirectory(os.path.dirname(refine.PKG_DIR))
        pr.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        pr.readyReadStandardOutput.connect(self._read)
        pr.finished.connect(self._finished)
        pr.errorOccurred.connect(lambda e: self._finished() if e == QtCore.QProcess.FailedToStart else None)
        self.proc = pr
        payload = json.dumps(job).encode("utf-8")
        pr.started.connect(lambda: (pr.write(payload), pr.closeWriteChannel()))
        if job["kind"] == "scan":
            interlog.action("scan fit start", job["source"]["key"], job.get("label", ""),
                            f"{len(job['skip'])} frames done before")
        pr.start(self.panel.engine, ["-m", "xrdlive.refine", "job"])
        self._emit_status()

    def _read(self):
        if self.proc is None:
            return
        self._buf += bytes(self.proc.readAllStandardOutput())
        *lines, self._buf = self._buf.split(b"\n")
        got = False
        for ln in lines:
            t = ln.decode("utf-8", "replace").strip()
            if t.startswith(refine.FRAME_TAG):
                try:
                    rec = json.loads(t[len(refine.FRAME_TAG):])
                except ValueError:
                    continue
                self.add_record(rec)
                self._n += 1
                got = True
            elif t.startswith(refine.RESULT_TAG):
                try:
                    self._result = json.loads(t[len(refine.RESULT_TAG):])
                except ValueError:
                    pass
        if got:
            self.changed.emit()
            self._emit_status()

    def _finished(self, *_):
        if self.proc is None:
            return
        self._read()
        res = getattr(self, "_result", None)
        self._result = None
        job = self.current or {}
        if job.get("kind") == "collect" and res and res.get("ok"):
            for sid, d in (res.get("setups") or {}).items():
                if d.get("setup"):
                    self.register_setup(sid, d["setup"], d.get("label"))
                    self.setups[sid]["t"] = 0.0   # saved: older than anything fitted now
            self.status.emit(f"Loaded {res.get('n', 0)} saved frame fits from {res.get('results_dir', '')}")
        elif job.get("kind") == "scan":
            key = job["source"]["key"]
            if res and res.get("ok"):
                msg = (f"{key}: {res['fitted']} frames fitted" + (f", {res['failed']} failed" if res["failed"] else "")
                       + (f", {res['held']} refitted with weak phases held" if res.get("held") else "")
                       + f" in {res['seconds']:.0f} s")
            else:
                msg = f"{key}: scan fit failed" + (f": {res.get('error')}" if res else " (stopped)")
            interlog.action("scan fit done", msg)
            self.status.emit(msg)
        self.proc.deleteLater()
        self.proc = None
        self.current = None
        self.changed.emit()
        QtCore.QTimer.singleShot(0, self._next)

    def _emit_status(self):
        if self.current is None:
            if self.queue:
                self.status.emit(f"{len(self.queue)} scan(s) waiting")
            return
        if self.current["kind"] == "collect":
            self.status.emit(f"Reading saved fits… {self._n}")
            return
        key = self.current["source"]["key"]
        n_all = len(self.current["source"]["members"]) if self.current.get("frames") is None \
            else len(self.current["frames"])
        todo = max(0, n_all - len(self.current.get("skip") or []))
        dt = time.time() - self._t0
        rate = f", {dt / self._n:.1f} s/frame" if self._n else ""
        more = f"; {len(self.queue)} more scan(s) waiting" if self.queue else ""
        self.status.emit(f"Fitting {key}: {self._n}/{todo} frames ({dt:.0f} s{rate}){more}")

    # ---------------------------------------------------------- new / growing scans
    def sources_changed(self, srcs: Dict, new_keys, auto_on: bool, make_job):
        now = time.time()
        if auto_on:
            for k in new_keys:
                self.auto_keys.setdefault(k, dict(n_seen=0, n_done=0, t=now))
        for k, a in list(self.auto_keys.items()):
            src = srcs.get(k)
            if src is None:
                continue
            if src.n_frames != a["n_seen"]:
                a["n_seen"], a["t"] = src.n_frames, now
            grown = a["n_seen"] - a.get("n_done", 0)
            if grown > 0 and (grown >= GROW_MIN_FRAMES or now - a["t"] > GROW_QUIET_S):
                job = make_job(src)
                if job is not None and self.enqueue(job):
                    a["n_done"] = a["n_seen"]

    def poll_quiet(self, srcs: Dict, make_job):
        """Called on a timer: refit followed scans that stopped growing with frames left over."""
        self.sources_changed(srcs, set(), False, make_job)


# ======================================================================= window
class TrendWindow(QtWidgets.QWidget):
    def __init__(self, panel, fitter: ScanFitter):
        super().__init__(panel.win, Qt.Window)
        self.panel = panel
        self.win = panel.win
        self.fitter = fitter
        s = self.win.settings
        self.setWindowTitle("Refinement trends — parameters vs scan")
        self._dirty = False
        self._select_next = None

        ctl = QtWidgets.QWidget()
        cl = QtWidgets.QVBoxLayout(ctl)
        cl.setContentsMargins(0, 0, 0, 0)
        g = QtWidgets.QGroupBox("Series")
        gl = QtWidgets.QGridLayout(g)
        self.cmb_setup = QtWidgets.QComboBox()
        self.cmb_setup.setToolTip("Fits sharing method, phases, q range and options. Different setups are "
                                  "never mixed; the newest is chosen first.")
        self.cmb_setup.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.cmb_phase = QtWidgets.QComboBox()
        self.cmb_phase.setToolTip("The phase whose amount picks the frame of each scan")
        self.cmb_mode = QtWidgets.QComboBox()
        self.cmb_mode.addItems(POINT_MODES)
        self.cmb_mode.setCurrentIndex(int(s.value("trend_mode", 0)))
        self.cmb_mode.setToolTip("Which frame stands for a scan. Default: the frame where the chosen phase is "
                                 "most abundant (largest amount below).")
        self.cmb_scan = QtWidgets.QComboBox()
        self.cmb_scan.setToolTip("Scan shown frame by frame")
        self.cmb_amount = QtWidgets.QComboBox()
        for k, (lab, tip) in AMOUNTS.items():
            self.cmb_amount.addItem(lab, k)
            self.cmb_amount.setItemData(self.cmb_amount.count() - 1, tip, Qt.ToolTipRole)
        self.cmb_amount.setToolTip("Measure of the phase amount (plotted and used to pick the frame)")
        self.chk_all = QtWidgets.QCheckBox("all phases (at the chosen frame)")
        self.chk_all.setChecked(s.value("trend_all", False, bool))
        self.chk_hide = QtWidgets.QCheckBox("hide fits with problems")
        self.chk_hide.setToolTip("Fits with a ✖ check or a flag on the phase are drawn hollow; tick to leave "
                                 "them out (also when choosing the frame)")
        self.chk_hide.setChecked(s.value("trend_hide", False, bool))
        gl.addWidget(QtWidgets.QLabel("setup"), 0, 0)
        gl.addWidget(self.cmb_setup, 0, 1)
        gl.addWidget(QtWidgets.QLabel("phase"), 1, 0)
        gl.addWidget(self.cmb_phase, 1, 1)
        gl.addWidget(QtWidgets.QLabel("amount"), 2, 0)
        gl.addWidget(self.cmb_amount, 2, 1)
        gl.addWidget(QtWidgets.QLabel("point"), 3, 0)
        gl.addWidget(self.cmb_mode, 3, 1)
        self.spin_frame = QtWidgets.QSpinBox(minimum=-1, maximum=99999, prefix="frame ",
                                             value=int(s.value("trend_frame", 0)))
        self.spin_frame.setToolTip("Frame (slider position) taken in every scan; −1 = the last one")
        self.spin_am = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="avg −", value=int(s.value("trend_am", 1)))
        self.spin_ap = QtWidgets.QSpinBox(minimum=0, maximum=500, prefix="+", value=int(s.value("trend_ap", 1)))
        for sp in (self.spin_am, self.spin_ap):
            sp.setToolTip("Refined values of the fitted frames from N−minus to N+plus are averaged "
                          "(mean ± standard error); frames not fitted in that window are left out")
        fr = QtWidgets.QHBoxLayout()
        fr.addWidget(self.spin_frame)
        fr.addWidget(self.spin_am)
        fr.addWidget(self.spin_ap)
        gl.addWidget(QtWidgets.QLabel("frame"), 4, 0)
        gl.addLayout(fr, 4, 1)
        gl.addWidget(QtWidgets.QLabel("scan"), 5, 0)
        gl.addWidget(self.cmb_scan, 5, 1)
        gl.addWidget(self.chk_all, 6, 0, 1, 2)
        gl.addWidget(self.chk_hide, 7, 0, 1, 2)
        self.btn_refit = QtWidgets.QPushButton("Refit all these scans with the current settings")
        self.btn_refit.setToolTip("Queue every scan of this series again with the phases, per-phase options, q "
                                  "range and frames now set in the Refinement tab. Different settings make a new "
                                  "series; frames already fitted with the same settings are skipped.")
        gl.addWidget(self.btn_refit, 8, 0, 1, 2)
        cl.addWidget(g)
        self.series_box = SeriesFilter(self.win, self.redraw)
        cl.addWidget(self.series_box)

        g = QtWidgets.QGroupBox("Plots")
        gl = QtWidgets.QGridLayout(g)
        self.chk_par = {}
        try:
            on = set(json.loads(s.value("trend_params", json.dumps(PARAMS_ON), str)))
        except Exception:
            on = set(PARAMS_ON)
        for i, (k, lab) in enumerate(PARAMS.items()):
            c = QtWidgets.QCheckBox(lab)
            c.setChecked(k in on)
            c.toggled.connect(lambda *_: self.redraw())
            gl.addWidget(c, i // 2, i % 2)
            self.chk_par[k] = c
        self.chk_heat = QtWidgets.QCheckBox("heatmap: frame (y) × scan number (x)")
        self.chk_heat.setToolTip("One heatmap per ticked parameter, for the chosen phase and every fitted frame "
                                 "of every scan (blank = not fitted, or hidden as a fit with problems). "
                                 "Click a cell to show that scan and frame.")
        self.chk_heat.setChecked(s.value("trend_heat", False, bool))
        self.chk_heat.toggled.connect(lambda *_: self.redraw())
        gl.addWidget(self.chk_heat, (len(PARAMS) + 1) // 2, 0, 1, 2)
        self.cmb_hscale = QtWidgets.QComboBox()
        for k, (lab, tip) in HEAT_SCALES.items():
            self.cmb_hscale.addItem(lab, k)
            self.cmb_hscale.setItemData(self.cmb_hscale.count() - 1, tip, Qt.ToolTipRole)
        self.cmb_hscale.setToolTip("Colour scale of the heatmaps (hover an entry for details)")
        self.cmb_hscale.setCurrentIndex(max(0, self.cmb_hscale.findData(s.value("trend_hscale", "lin", str))))
        self.spin_dec = QtWidgets.QDoubleSpinBox(minimum=0.5, maximum=8, singleStep=0.5, decimals=1,
                                                 value=float(s.value("trend_hdec", 3.0)), suffix=" decades")
        self.spin_dec.setToolTip("Log colour range: the cutoff is this many decades below the 99th percentile "
                                 "(of the value, or of the value above the minimum); everything below it gets "
                                 "the lowest colour")
        hs = QtWidgets.QHBoxLayout()
        hs.addWidget(QtWidgets.QLabel("colours"))
        hs.addWidget(self.cmb_hscale, 1)
        hs.addWidget(self.spin_dec)
        gl.addLayout(hs, (len(PARAMS) + 1) // 2 + 1, 0, 1, 2)
        self.cmb_hscale.currentIndexChanged.connect(lambda *_: (self._hscale_enable(), self.redraw()))
        self.spin_dec.valueChanged.connect(lambda *_: self.redraw())
        self._hscale_enable()
        cl.addWidget(g)

        self.btn_fits = QtWidgets.QPushButton("Show the fits frame by frame…")
        self.btn_fits.setToolTip("Scan list, frame slider and the Fit view of each fitted frame of this series")
        cl.addWidget(self.btn_fits)
        self.btn_export = QtWidgets.QPushButton("Export all frames of this setup…")
        self.btn_clear = QtWidgets.QPushButton("Forget this setup's results")
        self.btn_clear.setToolTip("Removes them from the window (the saved files stay in the results folder)")
        cl.addWidget(self.btn_export)
        cl.addWidget(self.btn_clear)
        hint = QtWidgets.QLabel("Click a point or double-click a row to show that scan and frame (right-click a "
                                "point: leave the scan out). The dashed orange line marks the scan shown in the "
                                "main window. Fits run from the Refinement tab (Fit scans).")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#666")
        cl.addWidget(hint)
        cl.addStretch(1)

        self.stack = TrendStack(PARAMS, s, "trend")
        self.stack.styleChanged.connect(self.redraw)
        self.plots: Dict[str, pg.PlotItem] = self.stack.plots
        self.legend = self.stack.legend

        self.table = QtWidgets.QTableWidget(0, 0)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setAlternatingRowColors(True)
        self.table.verticalHeader().setDefaultSectionSize(22)
        self.table.setSortingEnabled(True)
        self._cols_set = adjustable_columns(self.table, s, "trend_cols")

        self.gw_heat = pg.GraphicsLayoutWidget()
        self.gw_heat.setBackground("w")
        self.heat_plots: Dict[str, pg.PlotItem] = {}
        self.heat_imgs: Dict[str, tuple] = {}     # param -> (ImageItem, array, x0)
        self._heat_keys: Dict[int, str] = {}      # scan number -> scan key (last matrix)
        self.heat_keys_by: Dict[str, dict] = {}   # plot key -> {scan number: scan key}
        self.heat_cols: Dict[str, object] = {}    # plot key -> scan number of each column
        self.gw_heat.scene().sigMouseClicked.connect(self._heat_clicked)
        self.gw_heat.scene().sigMouseMoved.connect(self._heat_moved)
        self.plot_stack = QtWidgets.QStackedWidget()
        self.plot_stack.addWidget(self.stack)
        self.plot_stack.addWidget(self.gw_heat)
        right = QtWidgets.QSplitter(Qt.Vertical)
        right.addWidget(self.plot_stack)
        right.addWidget(self.table)
        right.setStretchFactor(0, 3)
        right.setStretchFactor(1, 1)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(ctl)
        scroll.setMinimumWidth(300)
        self.split = QtWidgets.QSplitter(Qt.Horizontal)
        self.split.addWidget(scroll)
        self.split.addWidget(right)
        self.split.setStretchFactor(1, 1)
        self.split.setSizes([330, 900])
        self.split_v = right
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.addWidget(self.split)
        self.lbl_status = QtWidgets.QLabel("")
        self.lbl_status.setWordWrap(True)
        lay.addWidget(self.lbl_status)
        self.resize(1250, 850)
        for k, w in (("trend_geom", None), ("trend_split", self.split), ("trend_split_v", self.split_v)):
            v = s.value(k)
            if v is not None:
                try:
                    (w.restoreState(v) if w is not None else self.restoreGeometry(v))
                except Exception:
                    pass
        self._want_phase = s.value("trend_phase", "", str)
        self._want_amount = s.value("trend_amount", "", str)

        self._timer = QtCore.QTimer(self, singleShot=True, interval=300)
        self._timer.timeout.connect(self.refresh)
        fitter.changed.connect(self.schedule)
        fitter.status.connect(self.lbl_status.setText)
        self.cmb_setup.currentIndexChanged.connect(lambda *_: self._setup_changed())
        for w in (self.cmb_phase, self.cmb_mode, self.cmb_scan, self.cmb_amount):
            w.currentIndexChanged.connect(lambda *_: self.redraw())
        self.cmb_mode.currentIndexChanged.connect(lambda *_: self._mode_enable())
        for sp in (self.spin_frame, self.spin_am, self.spin_ap):
            sp.valueChanged.connect(lambda *_: self.redraw())
        self.btn_refit.clicked.connect(self.refit_all)
        self.chk_all.toggled.connect(lambda *_: self.redraw())
        self.chk_hide.toggled.connect(lambda *_: self.redraw())
        self.btn_export.clicked.connect(self.export)
        self.btn_fits.clicked.connect(self.open_fits)
        self.btn_clear.clicked.connect(self._clear)
        self.table.itemDoubleClicked.connect(self._row_goto)
        self._mode_enable()

    # ------------------------------------------------------------------ public
    def open(self):
        self.show()
        self.raise_()
        self.activateWindow()
        self.refresh()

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
        s.setValue("trend_geom", self.saveGeometry())
        s.setValue("trend_split", self.split.saveState())
        s.setValue("trend_split_v", self.split_v.saveState())
        s.setValue("trend_mode", self.cmb_mode.currentIndex())
        s.setValue("trend_heat", self.chk_heat.isChecked())
        s.setValue("trend_hscale", self.cmb_hscale.currentData())
        s.setValue("trend_hdec", self.spin_dec.value())
        s.setValue("trend_frame", self.spin_frame.value())
        s.setValue("trend_am", self.spin_am.value())
        s.setValue("trend_ap", self.spin_ap.value())
        s.setValue("trend_all", self.chk_all.isChecked())
        s.setValue("trend_hide", self.chk_hide.isChecked())
        s.setValue("trend_params", json.dumps([k for k, c in self.chk_par.items() if c.isChecked()]))
        s.setValue("trend_phase", self.cmb_phase.currentText())
        s.setValue("trend_amount", self.cmb_amount.currentData() or "")
        self.stack.save_settings()

    # ------------------------------------------------------------------ combos
    def refresh(self):
        """Refill the setup list (newest first) and redraw."""
        f = self.fitter
        sids = [sid for sid in f.store if f.store[sid]]
        sids.sort(key=lambda sid: -f.setups.get(sid, {}).get("t", 0.0))
        cur = self.cmb_setup.currentData()
        if self._select_next in sids:     # a refit: show its series as soon as it has results
            cur, self._select_next = self._select_next, None
        self.cmb_setup.blockSignals(True)
        self.cmb_setup.clear()
        for sid in sids:
            n_sc = len(f.store[sid])
            n_fr = sum(len(v) for v in f.store[sid].values())
            lab = f.setups.get(sid, {}).get("label", sid)
            self.cmb_setup.addItem(f"{lab} — {n_sc} scans, {n_fr} frames", sid)
            self.cmb_setup.setItemData(self.cmb_setup.count() - 1, lab, Qt.ToolTipRole)
        i = self.cmb_setup.findData(cur)
        self.cmb_setup.setCurrentIndex(i if i >= 0 else (0 if sids else -1))
        self.cmb_setup.blockSignals(False)
        self._setup_changed(keep=True)

    def sid(self) -> Optional[str]:
        return self.cmb_setup.currentData()

    def setup(self) -> dict:
        return (self.fitter.setups.get(self.sid() or "", {}) or {}).get("setup") or {}

    def _setup_changed(self, keep=False):
        sid = self.sid()
        data = self.fitter.store.get(sid or "", {})
        phases = list(self.setup().get("phases") or [])
        if not phases:
            for recs in data.values():
                for r in recs.values():
                    for n in r.get("phases") or {}:
                        if n not in phases:
                            phases.append(n)
        for cmb, items, want in ((self.cmb_phase, phases, self.cmb_phase.currentText() or self._want_phase),):
            cmb.blockSignals(True)
            cmb.clear()
            cmb.addItems(items)
            i = cmb.findText(want)
            cmb.setCurrentIndex(i if i >= 0 else 0)
            cmb.blockSignals(False)
        # scans for the frame-by-frame mode, newest first; the open scan preselected
        keys = sorted((k for k in data if self.win.sample_shown(k)), key=lambda k: (scan_no(k), k), reverse=True)
        cur = self.cmb_scan.currentText() or (self.win.scan.key if self.win.scan is not None else "")
        self.cmb_scan.blockSignals(True)
        self.cmb_scan.clear()
        self.cmb_scan.addItems(keys)
        i = self.cmb_scan.findText(cur)
        self.cmb_scan.setCurrentIndex(i if i >= 0 else 0)
        self.cmb_scan.blockSignals(False)
        # amount default: scale for Rietveld, integrated intensity for Le Bail
        riet = (self.setup().get("options") or {}).get("method") == "rietveld"
        if not keep or self.cmb_amount.currentIndex() < 0:
            want = self._want_amount or ("scale" if riet else "area")
            if not riet and want in ("scale", "wf"):
                want = "area"
            self.cmb_amount.blockSignals(True)
            self.cmb_amount.setCurrentIndex(max(0, self.cmb_amount.findData(want)))
            self.cmb_amount.blockSignals(False)
        self.redraw()

    def _mode_enable(self):
        m = self.cmb_mode.currentIndex()
        self.cmb_scan.setEnabled(m == M_ONE)
        self.spin_frame.setEnabled(m in (M_FRAME, M_FRAME_AVG))
        self.spin_am.setEnabled(m in (M_FRAME_AVG, M_MAX_AVG))
        self.spin_ap.setEnabled(m in (M_FRAME_AVG, M_MAX_AVG))

    def samples_changed(self):
        """Samples ticked in the scan list, positions or left-out scans changed (any window)."""
        self.series_box.refresh()
        if self.isVisible():
            self._setup_changed(keep=True)
        else:
            self._dirty = True

    def keys_shown(self) -> List[str]:
        """Scans of the series that are in the trends (ticked sample, not left out, position shown)."""
        return [k for k in self.fitter.store.get(self.sid() or "", {}) if self.win.series_group(k) is not None]

    def refit_all(self):
        keys = sorted(self.keys_shown())
        if keys:
            self.panel.refit_scans(keys)

    # ------------------------------------------------------------------ values
    def amount(self, rec: dict, phase: str):
        d = (rec.get("phases") or {}).get(phase) or {}
        k = self.cmb_amount.currentData() or "area"
        v, e = _v(d.get(k))
        if k in ("wf", "area_frac"):
            v, e = 100 * v, 100 * e
        if k == "scale" and rec.get("method") != "rietveld":
            return np.nan, np.nan
        return v, e

    def value(self, rec: dict, phase: str, key: str):
        if key == "amount":
            return self.amount(rec, phase)
        if key == "rwp":
            return _v(rec.get("rwp"))
        d = (rec.get("phases") or {}).get(phase) or {}
        if key in ("a", "c", "size_nm", "strain_pct") and (rec.get("held") or {}).get(phase) is not None:
            return np.nan, np.nan    # held at the strongest frame's values: not measured in this frame
        if key in ("size_nm", "strain_pct"):
            v, _ = _v(d.get(key))
            _, e = _v(d.get(key.split("_")[0] + "_esd"))
            return v, e
        return _v(d.get(key))

    @staticmethod
    def bad(rec: dict, phase: str) -> bool:
        if not rec.get("ok"):
            return True
        d = (rec.get("phases") or {}).get(phase) or {}
        return bool(rec.get("n_bad")) or bool(d.get("flags"))

    def points(self):
        """[(x, key, frame, record or None (mean), {phase: {param: (v, e)}}, bad, series)] for the current
        choices; series = label of the scan's series ('' if there is one only; see win.series_group)."""
        data = self.fitter.store.get(self.sid() or "", {})
        ref = self.cmb_phase.currentText()
        mode = self.cmb_mode.currentIndex()
        hide = self.chk_hide.isChecked()
        names = [self.cmb_phase.itemText(i) for i in range(self.cmb_phase.count())] if self.chk_all.isChecked() \
            else [ref]
        out = []

        def vals(rec):
            return {n: {k: self.value(rec, n, k) for k in PARAMS} for n in names}

        def mean(recs):
            v = {}
            for n in names:
                v[n] = {}
                for k in PARAMS:
                    arr = np.array([self.value(r, n, k)[0] for r in recs], float)
                    m = np.isfinite(arr)
                    v[n][k] = ((float(np.mean(arr[m])), float(np.std(arr[m]) / np.sqrt(m.sum())) if m.sum() > 1
                                else np.nan) if m.any() else (np.nan, np.nan))
            return v

        def window(good, centre):
            lo, hi = centre - self.spin_am.value(), centre + self.spin_ap.value()
            return [r for r in good if lo <= int(r["frame"]) <= hi]

        if mode == M_ONE:
            key = self.cmb_scan.currentText()
            for fr, rec in sorted((data.get(key) or {}).items()):
                if hide and self.bad(rec, ref):
                    continue
                out.append((float(fr), key, fr, rec, vals(rec), self.bad(rec, ref), ""))
            return out
        for key, recs in data.items():
            no = scan_no(key)
            if not no.isdigit():
                continue
            grp = self.win.series_group(key)
            if grp is None:
                continue
            good = [r for r in recs.values() if r.get("ok") and not (hide and self.bad(r, ref))]
            if not good:
                continue
            if mode in (M_MAX, M_MAX_AVG):
                am = [self.amount(r, ref)[0] for r in good]
                if not np.any(np.isfinite(am)):
                    continue
                centre = int(good[int(np.nanargmax(am))]["frame"])
            elif mode == M_LAST:
                centre = max(int(r["frame"]) for r in good)
            elif mode in (M_FRAME, M_FRAME_AVG):
                n_fr = max(int(r.get("n_frames") or 0) for r in good)
                centre = self.spin_frame.value() if self.spin_frame.value() >= 0 else n_fr - 1
            else:
                centre = None
            if mode == M_MEAN:
                sel = good
                centre = int(np.median([r["frame"] for r in good]))
            elif mode in (M_FRAME_AVG, M_MAX_AVG):
                sel = window(good, centre)
            else:
                sel = [r for r in good if int(r["frame"]) == centre]
            if not sel:
                continue   # that frame (window) was not fitted in this scan
            if len(sel) == 1:
                out.append((float(no), key, centre, sel[0], vals(sel[0]), self.bad(sel[0], ref), grp))
            else:
                out.append((float(no), key, centre, None, mean(sel), any(self.bad(r, ref) for r in sel), grp))
        out.sort(key=lambda t: t[0])
        return out

    # ------------------------------------------------------------------ drawing
    def redraw(self):
        if not self.isVisible():
            self._dirty = True
            return
        heat = self.chk_heat.isChecked()
        self.plot_stack.setCurrentIndex(1 if heat else 0)
        if heat:
            self.draw_heatmaps()
        self.stack.clear()
        pts = self.points()
        shown = [k for k, c in self.chk_par.items() if c.isChecked()]
        am_lab = self.cmb_amount.currentText() or "amount"
        self.stack.panels["amount"].set_title(am_lab)
        self.stack.set_shown(shown, "frame" if self.cmb_mode.currentIndex() == M_ONE else "scan number")
        self.update_current()
        mode_x = self.cmb_mode.currentIndex() == M_ONE
        refit = getattr(self, "_mode_x", None) not in (None, mode_x)
        self._mode_x = mode_x
        st = self.stack.style
        cols = {p.name: p.color for p in getattr(self.win, "phases", []) or []}
        names = list(pts[0][4]) if pts else []
        groups = group_order([t[6] for t in pts])
        many = len(groups) > 1
        for gi, grp in enumerate(groups):
            gp = [t for t in pts if t[6] == grp]
            x = np.array([t[0] for t in gp], float)
            bad = np.array([t[5] for t in gp], bool)
            data = [(t[1], t[2]) for t in gp]
            for j, n in enumerate(names):
                # several series: colour = series, symbol = phase; one series: colour = phase
                col = PALETTE[gi % len(PALETTE)] if many else (cols.get(n) or PALETTE[j % len(PALETTE)])
                sym = SYMBOLS[j % len(SYMBOLS)] if many else "o"
                for k in shown:
                    if k == "rwp" and j > 0:
                        continue
                    pnl = self.stack.panels[k]
                    yv = np.array([t[4][n][k][0] for t in gp], float)
                    y, eb, et = pnl.transform(yv, [t[4][n][k][1] for t in gp])
                    m = np.isfinite(y)
                    if not m.any():
                        continue
                    p = self.plots[k]
                    c2 = "#444" if (k == "rwp" and not many) else col
                    pen = st.pen(c2)
                    if pen is not None and m.sum() > 1:
                        p.addItem(pg.PlotDataItem(*st.line_xy(x[m], y[m]), pen=pen))
                    if st.errors and np.any((eb[m] > 0) | (et[m] > 0)):
                        p.addItem(pg.ErrorBarItem(x=x[m], y=y[m], top=et[m], bottom=eb[m], beam=0.25,
                                                  pen=pg.mkPen(c2, width=1)))
                    brushes = [pg.mkBrush(None) if b else pg.mkBrush(c2) for b in bad[m]]
                    pdata = [(d[0], d[1], v) for d, v, mm in zip(data, yv, m) if mm]
                    sc = pg.ScatterPlotItem(x=x[m], y=y[m], data=pdata, size=st.size,
                                            symbol=st.symbol(sym), pen=pg.mkPen(c2, width=1.2), brush=brushes,
                                            hoverable=True, hoverSize=st.size + 4, tip=self._tip)
                    sc.sigClicked.connect(self._clicked)
                    p.addItem(sc)
                    if k == shown[0] and k != "rwp":
                        lab = " ".join(x_ for x_ in (grp, n if (len(names) > 1 or not many) else "") if x_)
                        self.legend.addItem(sc, lab or n)
        if refit:      # x changed meaning (scan number <-> frame): show all of it
            self.stack.fit_all()
        self._fill_table(pts, names)
        n_fr = sum(len(v) for v in self.fitter.store.get(self.sid() or "", {}).values())
        if not self.fitter.busy():
            self.lbl_status.setText(f"{len(pts)} point(s) from {n_fr} fitted frame(s). Hollow = a problem "
                                    "(✖ check or a flag on the phase).")

    def heat_matrix(self, key_param: str, group: Optional[str] = None, fill_x: bool = False):
        """(values frames × scans, fitted frame of each cell, first scan number, scan number of each
        column) for the chosen phase and the scans of one series (`group`; None = all shown).

        When only some frames were fitted (e.g. every 5th), each fitted frame fills the rows up to halfway
        to its fitted neighbours, so a sampled scan reads as a continuous map; cells outside the fitted
        frames stay empty (NaN, frame −1). fill_x (one series per position): each scan also fills the
        columns up to halfway to the next scan of its series (the other positions' scans in between)."""
        data = self.fitter.store.get(self.sid() or "", {})
        ref = self.cmb_phase.currentText()
        hide = self.chk_hide.isChecked()
        self._heat_keys = {}
        cells = []
        for key, recs in data.items():
            no = scan_no(key)
            if not no.isdigit():
                continue
            grp = self.win.series_group(key)
            if grp is None or (group is not None and grp != group):
                continue
            self._heat_keys[int(no)] = key
            for fr, r in recs.items():
                if not r.get("ok") or (hide and self.bad(r, ref)):
                    continue
                v = self.value(r, ref, key_param)[0]
                if np.isfinite(v):
                    cells.append((int(no), int(fr), v))
        if not cells:
            return None, None, 0, None
        nos = [c[0] for c in cells]
        x0, x1 = min(nos), max(nos)
        ny = max(max(c[1] for c in cells) + 1,
                 max(int(r.get("n_frames") or 0) for recs in data.values() for r in recs.values()))
        arr = np.full((ny, x1 - x0 + 1), np.nan)
        src = np.full(arr.shape, -1, int)
        cols: Dict[int, list] = {}
        for no, fr, v in cells:
            cols.setdefault(no - x0, []).append((fr, v))
        for c, fv in cols.items():
            fv.sort()
            frs = [f for f, _ in fv]
            for i, (f, v) in enumerate(fv):
                lo = f if i == 0 else (frs[i - 1] + f) // 2 + 1
                hi = f if i == len(fv) - 1 else (f + frs[i + 1]) // 2
                if i == 0 and len(fv) > 1:
                    lo = max(0, f - (frs[1] - f) // 2)
                if i == len(fv) - 1 and len(fv) > 1:
                    hi = min(ny - 1, f + (f - frs[-2]) // 2)
                arr[lo:hi + 1, c] = v
                src[lo:hi + 1, c] = f
        colno = np.full(arr.shape[1], -1, int)
        filled = sorted(cols)
        for c in filled:
            colno[c] = x0 + c
        if fill_x and len(filled) > 1:
            for i, c in enumerate(filled):
                lo = c if i == 0 else (filled[i - 1] + c) // 2 + 1
                hi = c if i == len(filled) - 1 else (c + filled[i + 1]) // 2
                for cc in range(lo, hi + 1):
                    if cc != c:
                        arr[:, cc], src[:, cc], colno[cc] = arr[:, c], src[:, c], colno[c]
        return arr, src, x0, colno

    def heat_groups(self) -> List[str]:
        data = self.fitter.store.get(self.sid() or "", {})
        return group_order([g for g in (self.win.series_group(k) for k in data) if g is not None])

    def draw_heatmaps(self):
        """One heatmap per ticked parameter (rows) and series (columns: positions / samples)."""
        self.gw_heat.clear()
        self.heat_plots, self.heat_imgs = {}, {}
        self.heat_keys_by, self.heat_cols = {}, {}
        shown = [k for k, c in self.chk_par.items() if c.isChecked()]
        ref = self.cmb_phase.currentText()
        cmap = pg.colormap.get("viridis")
        groups = self.heat_groups() or [""]
        split = len(groups) > 1 or bool(self.win.series.get("split"))
        first = None
        xr, yr = [], []     # extents of all maps: the linked plots get their union (not the last map's)
        for i, (k, grp) in enumerate((k, g) for k in shown for g in groups):
            pk = k if len(groups) == 1 else f"{k}|{grp}"
            arr, src, x0, colno = self.heat_matrix(k, grp if (len(groups) > 1 or grp) else None, fill_x=split)
            p = self.gw_heat.addPlot(row=i // len(groups), col=i % len(groups))
            lab = (self.cmb_amount.currentText() if k == "amount" else PARAMS[k])
            p.setTitle(" ".join(x for x in (grp, ref if k != "rwp" else "", lab) if x), size="9pt")
            p.setLabel("left", "frame")
            p.invertY(True)
            p.getAxis("left").setWidth(50)
            if first is None:
                first = p
            else:
                p.setXLink(first)
                p.setYLink(first)
            if i // len(groups) == len(shown) - 1:
                p.setLabel("bottom", "scan number")
            self.heat_plots[pk] = p
            self.heat_keys_by[pk] = dict(self._heat_keys)
            self.heat_cols[pk] = colno
            if arr is None:
                t = pg.TextItem("no values (not refined for this phase, or nothing fitted)", color="#888",
                                anchor=(0.5, 0.5))
                p.addItem(t)
                continue
            disp, lo, hi, base = self.heat_scale(arr)
            if base is not None:
                p.setTitle(p.titleLabel.text + (f"  (log, above {base:.6g})" if base else "  (log)"), size="9pt")
            img = pg.ImageItem(disp)
            img.setColorMap(cmap)
            img.setLevels((lo, hi))
            img.setRect(QtCore.QRectF(x0 - 0.5, -0.5, arr.shape[1], arr.shape[0]))
            p.addItem(img)
            xr += [x0 - 0.5, x0 + arr.shape[1] - 0.5]
            yr += [-0.5, arr.shape[0] - 0.5]
            bar = pg.ColorBarItem(values=(lo, hi), colorMap=cmap, interactive=True, width=12)
            if base is not None:
                bar.axis.setLogMode(True)     # tick labels in real units (of the value above `base`)
            bar.setImageItem(img, insert_in=p)
            self.heat_imgs[pk] = (img, arr, x0, src)
        if first is not None and xr:
            first.setXRange(min(xr), max(xr), padding=0.02)
            first.setYRange(min(yr), max(yr), padding=0)
        if not shown:
            self.gw_heat.addLabel("Tick at least one parameter under Plots.")

    def _hscale_enable(self):
        self.spin_dec.setEnabled(self.cmb_hscale.currentData() != "lin")

    def heat_scale(self, arr):
        """(image data, colour levels lo, hi, base) for the chosen colour scale. Linear: the values, levels at
        the 1st–99th percentile, base None. Log: log10(max(value − base, cutoff)) with base 0 ('log') or the
        map's minimum ('log above the minimum'), the cutoff the set decades below the 99th percentile of
        value − base; NaN cells stay blank. Falls back to linear when nothing is above base."""
        fin = arr[np.isfinite(arr)]
        mode = self.cmb_hscale.currentData() or "lin"
        if mode != "lin" and fin.size:
            base = float(fin.min()) if mode == "logmin" else 0.0
            d = arr - base
            pos_ = d[np.isfinite(d) & (d > 0)]
            if pos_.size:
                top = float(np.percentile(pos_, 99))
                cut = top / 10 ** self.spin_dec.value()
                with np.errstate(all="ignore"):
                    disp = np.where(np.isfinite(d), np.log10(np.clip(d, cut, None)), np.nan)
                return disp, np.log10(cut), np.log10(top), base
        lo, hi = (np.percentile(fin, 1), np.percentile(fin, 99)) if fin.size else (0.0, 1.0)
        if not hi > lo:
            lo, hi = lo - 0.5 * (abs(lo) or 1), hi + 0.5 * (abs(hi) or 1)
        return arr, lo, hi, None

    def _heat_at(self, pos):
        for k, p in self.heat_plots.items():
            if p.sceneBoundingRect().contains(pos) and k in self.heat_imgs:
                pt = p.vb.mapSceneToView(pos)
                img, arr, x0, src = self.heat_imgs[k]
                x, row = int(round(pt.x())), int(round(pt.y()))
                if 0 <= row < arr.shape[0] and 0 <= x - x0 < arr.shape[1]:
                    c = x - x0
                    cn = self.heat_cols.get(k)
                    no = int(cn[c]) if cn is not None and cn[c] >= 0 else x
                    f = int(src[row, c])
                    return k, no, (f if f >= 0 else row), arr[row, c]
        return None

    def _heat_moved(self, pos):
        hit = self._heat_at(pos)
        if hit is not None:
            k, no, fr, v = hit
            key = self.heat_keys_by.get(k, {}).get(no, "")
            self.lbl_status.setText(f"scan {no} ({key}) frame {fr}: " + ("not fitted / hidden" if not np.isfinite(v)
                                                                         else f"{v:.5g}"))

    def _heat_clicked(self, ev):
        hit = self._heat_at(ev.scenePos())
        if hit is None:
            return
        key = self.heat_keys_by.get(hit[0], {}).get(hit[1])
        if key is None:
            return
        if ev.button() == Qt.RightButton:
            ev.accept()
            leave_out_menu(self.win, key, self, QtGui.QCursor.pos())
        elif np.isfinite(hit[3]):
            self.goto(key, hit[2])

    def update_current(self):
        """Mark the scan (frame, in the frames-of-one-scan mode) shown in the main window."""
        if not hasattr(self, "stack") or not self.isVisible():
            return
        sc = self.win.scan
        x = None
        if sc is not None:
            if self.cmb_mode.currentIndex() == M_ONE:
                x = float(self.win.frame) if sc.key == self.cmb_scan.currentText() else None
            else:
                no = scan_no(sc.key)
                x = float(no) if no.isdigit() else None
        self.stack.set_marker(x)

    @staticmethod
    def _tip(x, y, data):
        return f"{data[0]}\nframe {data[1]}\ny = {data[2]:.5g}\n(click to show; right-click: leave the scan out)"

    def _clicked(self, _plot, points, *ev):
        if len(points):
            key, frame = points[0].data()[:2]
            if ev and hasattr(ev[0], "button") and ev[0].button() == Qt.RightButton:
                leave_out_menu(self.win, key, self, QtGui.QCursor.pos())
                return
            self.goto(key, frame)

    def open_fits(self, key=None, frame=None):
        if key is None:
            key = self.cmb_scan.currentText() or (self.win.scan.key if self.win.scan is not None else None)
        self.panel.scanview.open(self.sid(), key, frame)

    def goto(self, key, frame, fits=True):
        """Show that scan and frame in the main window (and in the scan fit browser when it is open)."""
        sv = getattr(self.panel, "scanview", None)
        if fits and sv is not None and sv.isVisible():
            sv.show_frame(self.sid(), key, frame)
        w = self.win
        if w.scan is not None and w.scan.key == key:
            w.set_frame(int(frame))
        elif key in w.sources:
            w._pending_frame = (key, int(frame))
            w.open_scan(key)

    def _fill_table(self, pts, names):
        cols = ["Scan", "No.", "Series", "Frame", "Rwp", "Problems"]
        for n in names:
            cols += [f"{n} {self.cmb_amount.currentText()}", f"{n} a", f"{n} c", f"{n} size (nm)", f"{n} strain (%)"]
        t = self.table
        t.setSortingEnabled(False)
        t.setColumnCount(len(cols))
        t.setHorizontalHeaderLabels(cols)
        t.setRowCount(len(pts))
        for i, (x, key, fr, rec, v, bad, *rest) in enumerate(pts):
            no = scan_no(key)
            probs = "; ".join((rec or {}).get("problems") or []) if rec else ("mean of frames around" + (" (some flagged)" if bad else ""))
            row = [(key, None), (no, float(no) if no.isdigit() else None), ((rest[0] if rest else "") or "", None),
                   (str(fr), fr),
                   (f"{v[names[0]]['rwp'][0]:.4f}" if names and np.isfinite(v[names[0]]["rwp"][0]) else "",
                    v[names[0]]["rwp"][0] if names else None), (probs, None)]
            for n in names:
                for k in ("amount", "a", "c", "size_nm", "strain_pct"):
                    val, err = v[n][k]
                    txt = "" if not np.isfinite(val) else (f"{val:.5g}" + (f" ± {err:.2g}" if np.isfinite(err) and err else ""))
                    row.append((txt, val if np.isfinite(val) else None))
            for j, (txt, key_) in enumerate(row):
                it = SortTableItem(txt)
                if key_ is not None:
                    it.setData(SORT_ROLE, float(key_))
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                if j == 0:
                    it.setData(Qt.UserRole, (key, fr))
                if bad:
                    it.setForeground(QtGui.QColor("#999"))
                t.setItem(i, j, it)
        t.setSortingEnabled(True)
        if pts and not self._cols_set:
            fit_columns(t)
            self._cols_set = True

    def _row_goto(self, item):
        it = self.table.item(item.row(), 0)
        if it is not None and it.data(Qt.UserRole):
            self.goto(*it.data(Qt.UserRole))

    # ------------------------------------------------------------------ actions
    def _clear(self):
        sid = self.sid()
        if sid:
            self.fitter.clear_setup(sid)
            self.refresh()

    def export(self):
        sid = self.sid()
        data = self.fitter.store.get(sid or "", {})
        if not data:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export refinement results", "refinement_trends.tsv",
                                                        "Tab-separated (*.tsv *.txt)")
        if not path:
            return
        names = [self.cmb_phase.itemText(i) for i in range(self.cmb_phase.count())]
        head = ["scan", "scan_no", "frame", "frame_idx", "avg_lo", "avg_hi", "ok", "rwp", "gof", "n_bad", "n_warn"]
        for n in names:
            for k in ("scale", "area", "area_frac", "wf", "a", "c", "size_nm", "strain_pct"):
                head += [f"{n}_{k}", f"{n}_{k}_esd"]
        lines = [f"# xrdlive refinement: {self.fitter.setups.get(sid, {}).get('label', sid)}",
                 "# setup: " + json.dumps(self.setup()), "\t".join(head)]
        for key in sorted(data, key=lambda k: (scan_no(k), k)):
            for fr, r in sorted(data[key].items()):
                row = [key, scan_no(key), fr, r.get("frame_idx", ""), r.get("lo", ""), r.get("hi", ""), r.get("ok"),
                       r.get("rwp", ""), r.get("gof", ""), r.get("n_bad", ""), r.get("n_warn", "")]
                for n in names:
                    d = (r.get("phases") or {}).get(n) or {}
                    for k in ("scale", "area", "area_frac", "wf", "a", "c", "size_nm", "strain_pct"):
                        if k in ("size_nm", "strain_pct"):
                            v, e = _v(d.get(k))[0], _v(d.get(k.split("_")[0] + "_esd"))[0]
                        else:
                            v, e = _v(d.get(k))
                        row += [v, e]
                lines.append("\t".join("" if (isinstance(v, float) and not np.isfinite(v)) else
                                       (f"{v:.6g}" if isinstance(v, float) else str(v)) for v in row))
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        self.lbl_status.setText(f"Saved {len(lines) - 3} rows to {os.path.basename(path)}")
        interlog.action("export refinement trends", path, f"{len(lines) - 3} rows")
