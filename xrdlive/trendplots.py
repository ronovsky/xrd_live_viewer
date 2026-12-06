"""A stack of trend plots: shared (linkable) x, an independent y per plot, adjustable point / line style.

Used by the Refinement trends window (R16). Each plot is a panel with a slim header (name, y range
fields, *auto*, *log*, *fit*) above the plot; panels sit in a vertical splitter, so any plot can be made
taller. Mouse, in a plot: wheel = zoom x (all plots when *link x* is on), Shift / Ctrl + wheel or wheel
over the y axis = zoom y of that plot only, drag = pan, drag on the y axis = pan y, double-click = fit
y of that plot to the data in view.
"""
from __future__ import annotations

import json
from collections import OrderedDict
from dataclasses import asdict, dataclass
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets
from PySide6.QtCore import Qt

MARKERS = OrderedDict([("auto", None), ("circle", "o"), ("square", "s"), ("triangle", "t"),
                       ("diamond", "d"), ("star", "star"), ("plus", "+"), ("cross", "x")])
MARKER_TIPS = {"auto": "circle; with several series each phase gets its own shape"}
LINES = OrderedDict([("solid", Qt.SolidLine), ("dashed", Qt.DashLine), ("dotted", Qt.DotLine),
                     ("dash-dot", Qt.DashDotLine), ("steps", Qt.SolidLine), ("none", Qt.NoPen)])
HEADER_CSS = ("QWidget#trendHeader{background:#f4f5f7;border-bottom:1px solid #dfe1e5;}"
              "QLabel#trendTitle{font-weight:600;color:#222;}"
              "QToolButton{padding:1px 6px;border:1px solid transparent;border-radius:3px;color:#444;}"
              "QToolButton:hover{border-color:#c4c7cc;background:#fff;}"
              "QToolButton:checked{background:#dbe7fb;border-color:#9bb8ec;color:#123;}"
              "QLineEdit{border:1px solid #d0d3d8;border-radius:3px;padding:0 3px;background:#fff;}")
MOUSE_HELP = ("Wheel: zoom x (all plots when 'link x' is on) · Shift/Ctrl + wheel, or wheel over the y axis: "
              "zoom y of this plot · drag: pan · drag the y axis: pan y · double-click: fit y")
MIN_PANEL_H = 90


@dataclass
class Style:
    marker: str = "auto"
    size: float = 7.0
    line: str = "solid"
    width: float = 1.0
    errors: bool = True

    @classmethod
    def load(cls, text: str) -> "Style":
        try:
            d = json.loads(text) if text else {}
            st = cls(**{k: v for k, v in d.items() if k in cls.__dataclass_fields__})
        except Exception:  # noqa: BLE001
            st = cls()
        if st.marker not in MARKERS:
            st.marker = "auto"
        if st.line not in LINES:
            st.line = "solid"
        return st

    def dump(self) -> str:
        return json.dumps(asdict(self))

    def symbol(self, auto: str) -> str:
        return MARKERS.get(self.marker) or auto

    def pen(self, colour) -> Optional[object]:
        """Pen of the connecting line (None = no line)."""
        if self.line == "none" or self.width <= 0:
            return None
        return pg.mkPen(colour, width=self.width, style=LINES[self.line])

    def line_xy(self, x, y):
        """x, y of the connecting line (a staircase for 'steps': each value held until the next point)."""
        if self.line != "steps" or len(x) < 2:
            return x, y
        return np.repeat(x, 2)[1:], np.repeat(y, 2)[:-1]


class TrendViewBox(pg.ViewBox):
    """Wheel zooms x only; Shift / Ctrl + wheel zooms y only; double-click fits y."""

    def __init__(self, panel):
        super().__init__()
        self.panel = panel
        self.setAutoVisible(y=True)

    def wheelEvent(self, ev, axis=None):
        if axis is None:
            axis = 1 if ev.modifiers() & (Qt.ShiftModifier | Qt.ControlModifier) else 0
        super().wheelEvent(ev, axis)

    def mouseClickEvent(self, ev):
        if ev.button() == Qt.LeftButton and ev.double():
            ev.accept()
            self.panel.fit_y()
            return
        super().mouseClickEvent(ev)


class TrendPanel(QtWidgets.QWidget):
    """One parameter: header (name, y range, auto / log / fit) and the plot.

    Log y is done here (points and error bars are not log-aware in pyqtgraph): the owner plots
    `transform(y, e)` and the axis labels the decades."""

    logChanged = QtCore.Signal()

    def __init__(self, key: str, title: str, parent=None):
        super().__init__(parent)
        self.key = key
        self._log = False
        head = QtWidgets.QWidget(objectName="trendHeader")
        head.setStyleSheet(HEADER_CSS)
        hl = QtWidgets.QHBoxLayout(head)
        hl.setContentsMargins(8, 2, 4, 2)
        hl.setSpacing(4)
        self.lbl = QtWidgets.QLabel(title, objectName="trendTitle")
        hl.addWidget(self.lbl)
        hl.addStretch(1)
        hl.addWidget(QtWidgets.QLabel("y"))
        self.ed_lo = QtWidgets.QLineEdit(placeholderText="min")
        self.ed_hi = QtWidgets.QLineEdit(placeholderText="max")
        for ed in (self.ed_lo, self.ed_hi):
            ed.setFixedWidth(66)
            ed.setToolTip("Type a y limit and press Enter (empty = fit to the data)")
            ed.editingFinished.connect(self._typed)
        hl.addWidget(self.ed_lo)
        hl.addWidget(QtWidgets.QLabel("–"))
        hl.addWidget(self.ed_hi)
        self.btn_auto = QtWidgets.QToolButton(text="auto", checkable=True, checked=True)
        self.btn_auto.setToolTip("y follows the data in view (switched off when you zoom or pan y)")
        self.btn_auto.toggled.connect(self._auto_toggled)
        self.btn_log = QtWidgets.QToolButton(text="log", checkable=True)
        self.btn_log.setToolTip("Logarithmic y axis (values ≤ 0 are not drawn)")
        self.btn_log.toggled.connect(self.set_log)
        self.btn_fit = QtWidgets.QToolButton(text="fit")
        self.btn_fit.setToolTip("Fit y to the data in view (double-click in the plot does the same)")
        self.btn_fit.clicked.connect(self.fit_y)
        for b in (self.btn_auto, self.btn_log, self.btn_fit):
            hl.addWidget(b)
        self.vb = TrendViewBox(self)
        self.pw = pg.PlotWidget(viewBox=self.vb, background="w")
        self.pw.setToolTip(MOUSE_HELP)
        self.plot: pg.PlotItem = self.pw.getPlotItem()
        self.plot.showGrid(x=True, y=True, alpha=0.25)
        self.plot.getAxis("left").setWidth(64)
        self.plot.hideButtons()
        self.plot.setMenuEnabled(True)
        self.marker = pg.InfiniteLine(angle=90, movable=False,
                                      pen=pg.mkPen("#e8590c", width=1.2, style=Qt.DashLine))
        self.marker.setZValue(-5)
        self.marker.setVisible(False)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(head)
        lay.addWidget(self.pw, 1)
        self.setMinimumHeight(MIN_PANEL_H)
        self.vb.sigYRangeChanged.connect(lambda *_: self._show_range())
        self.vb.sigStateChanged.connect(lambda *_: self._sync_auto())

    # y range ---------------------------------------------------------------
    def y_range(self):
        lo, hi = self.vb.viewRange()[1]
        return (10 ** lo, 10 ** hi) if self._log else (lo, hi)

    def set_y_range(self, lo: float, hi: float):
        if self._log:
            if lo <= 0 or hi <= 0:
                return
            lo, hi = np.log10(lo), np.log10(hi)
        self.vb.setYRange(lo, hi, padding=0)

    def fit_y(self):
        self.vb.enableAutoRange(y=True)
        self.btn_auto.setChecked(True)

    def auto_y(self) -> bool:
        return self.vb.state["autoRange"][1] is not False

    def _auto_toggled(self, on):
        if on and not self.auto_y():
            self.vb.enableAutoRange(y=True)
        elif not on and self.auto_y():
            self.vb.disableAutoRange(pg.ViewBox.YAxis)

    def _sync_auto(self):
        a = self.auto_y()
        if self.btn_auto.isChecked() != a:
            self.btn_auto.blockSignals(True)
            self.btn_auto.setChecked(a)
            self.btn_auto.blockSignals(False)

    def _show_range(self):
        lo, hi = self.y_range()
        for ed, v in ((self.ed_lo, lo), (self.ed_hi, hi)):
            if not ed.hasFocus():
                ed.setText(f"{v:.5g}")

    def _typed(self):
        txt = (self.ed_lo.text().strip(), self.ed_hi.text().strip())
        if not all(txt):
            self.fit_y()
            return
        try:
            lo, hi = (float(t.replace(",", ".")) for t in txt)
        except ValueError:
            self._show_range()
            return
        if lo > hi:
            lo, hi = hi, lo
        if hi > lo:
            self.set_y_range(lo, hi)

    def set_log(self, on: bool):
        self._log = bool(on)
        if self.btn_log.isChecked() != self._log:
            self.btn_log.setChecked(self._log)
            return
        self.plot.getAxis("left").setLogMode(self._log)
        self.fit_y()
        self.logChanged.emit()

    def transform(self, y, e):
        """(y, lower bar, upper bar) in plot coordinates: as given, or log10 with values ≤ 0 → NaN."""
        y = np.asarray(y, float)
        e = np.nan_to_num(np.asarray(e, float), nan=0.0)
        if not self._log:
            return y, e, e
        with np.errstate(all="ignore"):
            ly = np.where(y > 0, np.log10(np.where(y > 0, y, 1.0)), np.nan)
            top = np.log10(y + e) - ly
            lo = y - e
            bot = np.where(lo > 0, ly - np.log10(np.where(lo > 0, lo, 1.0)), top)
        return ly, np.nan_to_num(bot), np.nan_to_num(top)

    def set_title(self, title: str):
        self.lbl.setText(title)
        self.plot.setLabel("left", title)


class TrendStack(QtWidgets.QWidget):
    """Toolbar (marker, size, line, width, error bars, link x, fit all, save image) over the panels."""

    styleChanged = QtCore.Signal()

    def __init__(self, params: "OrderedDict[str, str]", settings, prefix: str = "trend", parent=None):
        super().__init__(parent)
        self.settings = settings
        self.prefix = prefix
        self.style = Style.load(settings.value(f"{prefix}_style", "", str))
        bar = QtWidgets.QHBoxLayout()
        bar.setContentsMargins(4, 2, 4, 2)
        bar.setSpacing(6)

        self.cmb_marker = QtWidgets.QComboBox()
        for k in MARKERS:
            self.cmb_marker.addItem(k)
            if k in MARKER_TIPS:
                self.cmb_marker.setItemData(self.cmb_marker.count() - 1, MARKER_TIPS[k], Qt.ToolTipRole)
        self.cmb_marker.setCurrentText(self.style.marker)
        self.spin_size = QtWidgets.QDoubleSpinBox(minimum=2, maximum=30, singleStep=1, decimals=0,
                                                  value=self.style.size, suffix=" px")
        self.spin_size.setToolTip("Point size")
        self.cmb_line = QtWidgets.QComboBox()
        self.cmb_line.addItems(list(LINES))
        self.cmb_line.setCurrentText(self.style.line)
        self.cmb_line.setToolTip("Line between the points: style, or a staircase (steps), or none")
        self.spin_width = QtWidgets.QDoubleSpinBox(minimum=0.5, maximum=8, singleStep=0.5, decimals=1,
                                                   value=max(0.5, self.style.width), suffix=" px")
        self.spin_width.setToolTip("Line thickness")
        self.chk_err = QtWidgets.QCheckBox("error bars", checked=self.style.errors)
        self.chk_err.setToolTip("± esd (or ± standard error of an average)")
        self.chk_link = QtWidgets.QCheckBox("link x", checked=settings.value(f"{prefix}_linkx", True, bool))
        self.chk_link.setToolTip("Zoom and pan x in all plots together (y always stays per plot)")
        self.btn_fit = QtWidgets.QPushButton("Fit all")
        self.btn_fit.setToolTip("Fit x and y of every plot to its data")
        self.btn_img = QtWidgets.QPushButton("Save image…")
        self.btn_img.setToolTip("PNG of the plots as shown")
        # style controls in a drop-down form (changes apply at once, the form stays open)
        form = QtWidgets.QWidget()
        fl = QtWidgets.QFormLayout(form)
        fl.setContentsMargins(10, 8, 10, 8)
        fl.addRow("point shape", self.cmb_marker)
        fl.addRow("point size", self.spin_size)
        fl.addRow("line", self.cmb_line)
        fl.addRow("line thickness", self.spin_width)
        fl.addRow("", self.chk_err)
        menu = QtWidgets.QMenu(self)
        act = QtWidgets.QWidgetAction(menu)
        act.setDefaultWidget(form)
        menu.addAction(act)
        self.btn_style = QtWidgets.QToolButton(text="Points && lines ▾")
        self.btn_style.setToolTip("Point shape and size, line style (incl. steps / none) and thickness, error bars")
        self.btn_style.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.btn_style.setMenu(menu)
        self.style_form = form
        bar.addWidget(self.btn_style)
        bar.addStretch(1)
        for w in (self.chk_link, self.btn_fit, self.btn_img):
            bar.addWidget(w)

        self.split = QtWidgets.QSplitter(Qt.Vertical)
        self.split.setChildrenCollapsible(False)
        self.split.setHandleWidth(5)
        self.panels: Dict[str, TrendPanel] = OrderedDict()
        self.plots: Dict[str, pg.PlotItem] = OrderedDict()
        try:
            logs = set(json.loads(settings.value(f"{prefix}_logy", "[]", str)))
        except Exception:  # noqa: BLE001
            logs = set()
        for k, t in params.items():
            pnl = TrendPanel(k, t)
            pnl.set_title(t)
            pnl.logChanged.connect(self.styleChanged)
            if k in logs:
                pnl.set_log(True)
            self.panels[k] = pnl
            self.plots[k] = pnl.plot
            self.split.addWidget(pnl)
        st = settings.value(f"{prefix}_plot_split")
        if st is not None:
            try:
                self.split.restoreState(st)
            except Exception:  # noqa: BLE001
                pass
        self.legend = pg.LegendItem(offset=(-10, 5), labelTextSize="8pt")
        self._shown: List[str] = list(params)
        self._marker_x: Optional[float] = None
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(bar)
        lay.addWidget(self.split, 1)
        help_ = QtWidgets.QLabel(MOUSE_HELP)
        help_.setWordWrap(True)
        help_.setStyleSheet("color:#777;font-size:8pt;padding:0 4px")
        lay.addWidget(help_)

        self.cmb_marker.currentTextChanged.connect(self._style_edited)
        self.cmb_line.currentTextChanged.connect(self._style_edited)
        self.spin_size.valueChanged.connect(self._style_edited)
        self.spin_width.valueChanged.connect(self._style_edited)
        self.chk_err.toggled.connect(self._style_edited)
        self.cmb_line.currentTextChanged.connect(lambda t: self.spin_width.setEnabled(t != "none"))
        self.spin_width.setEnabled(self.style.line != "none")
        self.chk_link.toggled.connect(lambda *_: self._link())
        self.btn_fit.clicked.connect(self.fit_all)
        self.btn_img.clicked.connect(self.save_image_dialog)
        self.set_shown(self._shown)

    # style -----------------------------------------------------------------
    def _style_edited(self, *_):
        self.style = Style(marker=self.cmb_marker.currentText(), size=float(self.spin_size.value()),
                           line=self.cmb_line.currentText(), width=float(self.spin_width.value()),
                           errors=self.chk_err.isChecked())
        self.styleChanged.emit()

    def save_settings(self):
        s = self.settings
        s.setValue(f"{self.prefix}_style", self.style.dump())
        s.setValue(f"{self.prefix}_linkx", self.chk_link.isChecked())
        s.setValue(f"{self.prefix}_logy", json.dumps([k for k, p in self.panels.items() if p._log]))
        s.setValue(f"{self.prefix}_plot_split", self.split.saveState())

    # layout ----------------------------------------------------------------
    def shown(self) -> List[str]:
        return list(self._shown)

    def set_shown(self, keys: List[str], x_label: str = ""):
        self._shown = [k for k in self.panels if k in keys]
        for k, p in self.panels.items():
            vis = k in self._shown
            p.setVisible(vis)
            p.plot.setVisible(vis)
            p.plot.setLabel("bottom", x_label if (self._shown and k == self._shown[-1]) else "")
        self._x_label = x_label
        first = self.panels[self._shown[0]].vb if self._shown else None
        if first is not None and self.legend.parentItem() is not first:
            self.legend.setParentItem(first)
        self._link()

    def _link(self):
        """Link x to the first shown plot; when linked, x tick labels only under the bottom plot."""
        anchor = self.panels[self._shown[0]].plot if self._shown else None
        linked = self.chk_link.isChecked()
        for k, p in self.panels.items():
            if linked and anchor is not None and k in self._shown and p.plot is not anchor:
                p.plot.setXLink(anchor)
            else:
                p.plot.setXLink(None)
            ax = p.plot.getAxis("bottom")
            bottom = bool(self._shown) and k == self._shown[-1]
            ax.setStyle(showValues=bottom or not linked)
            ax.setHeight(None if (bottom or not linked) else 6)

    def fit_all(self):
        for k in self._shown:
            p = self.panels[k]
            p.vb.enableAutoRange()
            p.btn_auto.setChecked(True)

    # content ---------------------------------------------------------------
    def clear(self):
        """Remove the data (view ranges, y modes and the current-scan marker stay)."""
        for p in self.panels.values():
            p.plot.clear()
            p.plot.addItem(p.marker, ignoreBounds=True)
        self.legend.clear()

    def set_marker(self, x: Optional[float]):
        """Dashed line at x in every plot (the scan / frame shown in the main window); None hides it."""
        self._marker_x = x
        for p in self.panels.values():
            if x is None or not np.isfinite(x):
                p.marker.setVisible(False)
            else:
                p.marker.setValue(float(x))
                p.marker.setVisible(True)

    def save_image(self, path: str) -> str:
        self.split.grab().save(path)
        return path

    def save_image_dialog(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save the trend plots", "trends.png",
                                                        "PNG image (*.png)")
        if path:
            self.save_image(path)
