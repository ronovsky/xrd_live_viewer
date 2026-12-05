"""Limits set by hand for the Le Bail / Rietveld fit: per phase a start or fixed value and min / max
bounds for a, c, size, strain, scale and B, and for the zero shift.

Fit or fix stays where it is chosen (phase table, fit options): a fitted parameter starts at Value and
stays within Min–Max; a fixed one is held at Value. Empty cells keep the defaults (cell ±2 % around the
start value, size ≥ 2 nm, strain ≤ 2 %, the rest free). The limits live in the panel
(``panel.limits``, {phase: {key: {"value", "min", "max"}}}) and go into the fit options.
"""
from __future__ import annotations

from typing import Dict, List, Optional

from PySide6 import QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import interlog, refine

PARAM_LABEL = {"a": "a", "c": "c", "size": "size", "strain": "microstrain", "scale": "scale (Rietveld)",
               "biso": "B, all atoms (Rietveld)", "zero": "zero shift"}
MODE_OF = {"a": "cell", "c": "cell", "size": "size", "strain": "strain", "biso": "biso"}
COLS = ["Phase", "Parameter", "Fit / fix", "Value", "Min", "Max", "Default", "Last fit"]
C_VALUE, C_MIN, C_MAX = 3, 4, 5
FIELDS = {C_VALUE: "value", C_MIN: "min", C_MAX: "max"}


def _num(txt: str) -> Optional[float]:
    t = (txt or "").strip().replace(",", ".")
    if not t:
        return None
    try:
        return float(t)
    except ValueError:
        return None


def _fmt(v) -> str:
    return "" if v is None else f"{v:.6g}"


class LimitsDialog(QtWidgets.QDialog):
    def __init__(self, panel):
        super().__init__(panel.win)
        self.panel = panel
        self.setWindowTitle("Fit limits (Le Bail / Rietveld)")
        self.setModal(False)
        self.resize(820, 520)
        self._filling = False
        info = QtWidgets.QLabel(
            "Fit or fix is chosen in the phase table (Cell, Size, Strain, B) and the fit options. "
            "A fitted parameter starts at <b>Value</b> and stays within <b>Min</b>–<b>Max</b>; a fixed one is "
            "held at <b>Value</b> (size / strain fixed without a value: no broadening). Empty = default. "
            "Units: Å, nm, %, Å², °2θ.")
        info.setWordWrap(True)
        self.table = QtWidgets.QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(22)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.btn_take = QtWidgets.QPushButton("Values from the last fit")
        self.btn_take.setToolTip("Copy the last frame fit's values into Value (selected rows, or all rows)")
        self.spin_pm = QtWidgets.QDoubleSpinBox(minimum=0.01, maximum=500, value=5.0, decimals=2, suffix=" %",
                                                prefix="± ")
        self.btn_bounds = QtWidgets.QPushButton("Set Min / Max around Value")
        self.btn_bounds.setToolTip("Min = Value·(1 − x), Max = Value·(1 + x) (selected rows, or all rows with a "
                                   "value other than 0)")
        self.btn_clear = QtWidgets.QPushButton("Clear selected")
        self.btn_clear_all = QtWidgets.QPushButton("Clear all")
        self.btn_close = QtWidgets.QPushButton("Close")
        bl = QtWidgets.QHBoxLayout()
        for w in (self.btn_take, self.spin_pm, self.btn_bounds, self.btn_clear, self.btn_clear_all):
            bl.addWidget(w)
        bl.addStretch(1)
        bl.addWidget(self.btn_close)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(info)
        lay.addWidget(self.table, 1)
        lay.addLayout(bl)
        self.table.itemChanged.connect(self._edited)
        self.btn_take.clicked.connect(self.take_last_fit)
        self.btn_bounds.clicked.connect(self.bounds_around)
        self.btn_clear.clicked.connect(lambda: self.clear(selected=True))
        self.btn_clear_all.clicked.connect(lambda: self.clear(selected=False))
        self.btn_close.clicked.connect(self.close)

    # ------------------------------------------------------------------ rows
    def rows(self) -> List[tuple]:
        """(phase, key) for the ticked phases, then the zero shift."""
        out = []
        for n in self.panel.fit_phases():
            keys = ["a"] + (["c"] if self.panel.cell_kind(n) != "cubic" else []) + ["size", "strain", "scale", "biso"]
            out += [(n, k) for k in keys]
        return out + [(refine.INSTRUMENT, "zero")]

    def refresh(self):
        self._filling = True
        t = self.table
        rows = self.rows()
        t.setRowCount(len(rows))
        riet = self.panel.options().get("method") == "rietveld"
        last = self.last_values()
        for r, (n, k) in enumerate(rows):
            d = (self.panel.limits.get(n) or {}).get(k) or {}
            unit = refine.LIMIT_UNITS[k]
            mode = self.mode_text(n, k)
            vals = [("instrument" if n == refine.INSTRUMENT else n), f"{PARAM_LABEL[k]}" + (f" ({unit})" if unit else ""),
                    mode, _fmt(d.get("value")), _fmt(d.get("min")), _fmt(d.get("max")), self.default_text(n, k),
                    _fmt(last.get((n, k)))]
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if c not in FIELDS:
                    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                    it.setForeground(QtGui.QColor("#555"))
                it.setData(Qt.UserRole, (n, k))
                if k in ("scale", "biso") and not riet:
                    it.setForeground(QtGui.QColor("#aaa"))
                t.setItem(r, c, it)
        t.resizeColumnsToContents()
        self._filling = False

    def mode_text(self, n, k) -> str:
        if k == "zero":
            return self.panel.opt["zero"].currentText()
        if k == "scale":
            return "fit"
        m = refine.phase_options(self.panel.options(), n).get(MODE_OF[k])
        return str(m)

    def default_text(self, n, k) -> str:
        tol = 0.02
        if k in ("a", "c"):
            c = self.panel.cell_of(n)
            v = (c[0] if k == "a" else (c[2] if len(c) == 6 else None)) if c else None
            return f"±{tol:.0%} of {v:g}" if v else f"±{tol:.0%}"
        return {"size": "≥ 2 nm", "strain": f"≤ {100 * refine.STRAIN_MAX:g} %", "scale": "≥ 0",
                "biso": "phases.json", "zero": "calibration"}.get(k, "")

    def last_values(self) -> Dict[tuple, float]:
        f = self.panel.fit or {}
        out = {}
        for n, d in (f.get("phases") or {}).items():
            for k, src in (("a", "a"), ("c", "c"), ("scale", "scale")):
                v = d.get(src)
                if v and v[0] is not None:
                    out[(n, k)] = float(v[0])
            if d.get("size_nm"):
                out[(n, "size")] = float(d["size_nm"])
            if d.get("strain_pct") is not None:
                out[(n, "strain")] = float(d["strain_pct"])
            bs = [b[0] for b in (d.get("biso") or []) if b and b[0] is not None]
            if bs:
                out[(n, "biso")] = float(sum(bs) / len(bs))
        z = (f.get("stats") or {}).get("zero")
        if z is not None:
            out[(refine.INSTRUMENT, "zero")] = float(z)
        return out

    # ------------------------------------------------------------------ edits
    def _set(self, n, k, field, v: Optional[float]):
        lim = self.panel.limits.setdefault(n, {})
        d = lim.setdefault(k, {})
        if v is None:
            d.pop(field, None)
        else:
            d[field] = float(v)
        if not d:
            lim.pop(k, None)
        if not lim:
            self.panel.limits.pop(n, None)

    def _edited(self, it):
        if self._filling or it.column() not in FIELDS:
            return
        n, k = it.data(Qt.UserRole)
        v = _num(it.text())
        if it.text().strip() and v is None:
            it.setForeground(QtGui.QColor("#c00"))
            return
        it.setForeground(QtGui.QColor("#000"))
        self._set(n, k, FIELDS[it.column()], v)
        interlog.action("fit limit", n, k, FIELDS[it.column()], it.text().strip() or "default")
        self.panel.limits_changed()

    def _target_rows(self) -> List[int]:
        sel = sorted({i.row() for i in self.table.selectedItems()})
        return sel or list(range(self.table.rowCount()))

    def take_last_fit(self):
        last = self.last_values()
        for r in self._target_rows():
            n, k = self.table.item(r, 0).data(Qt.UserRole)
            if (n, k) in last:
                self._set(n, k, "value", last[(n, k)])
        self.panel.limits_changed()
        self.refresh()

    def bounds_around(self):
        x = self.spin_pm.value() / 100.0
        for r in self._target_rows():
            n, k = self.table.item(r, 0).data(Qt.UserRole)
            v = ((self.panel.limits.get(n) or {}).get(k) or {}).get("value")
            if v is None or abs(v) < 1e-12:
                continue
            lo, hi = sorted((v * (1 - x), v * (1 + x)))
            self._set(n, k, "min", lo)
            self._set(n, k, "max", hi)
        self.panel.limits_changed()
        self.refresh()

    def clear(self, selected: bool):
        rows = sorted({i.row() for i in self.table.selectedItems()}) if selected else range(self.table.rowCount())
        for r in rows:
            n, k = self.table.item(r, 0).data(Qt.UserRole)
            (self.panel.limits.get(n) or {}).pop(k, None)
            if n in self.panel.limits and not self.panel.limits[n]:
                self.panel.limits.pop(n)
        self.panel.limits_changed()
        self.refresh()

    def showEvent(self, ev):
        super().showEvent(ev)
        self.refresh()
