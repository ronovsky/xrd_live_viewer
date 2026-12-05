"""Second axis of the heatmap: the scanned motor's position for each frame (row).

The heatmap's rows are frames (slider positions); this axis puts ticks at round values of the motor
(e.g. h1tz in mm) at the rows where the motor had them, interpolated between the measured points. A
motor that does not move monotonically (back-and-forth scans) gets ticks at round frame numbers labelled
with the motor value there.
"""
from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pyqtgraph as pg


class MotorAxis(pg.AxisItem):
    def __init__(self, orientation: str = "right", **kw):
        super().__init__(orientation, **kw)
        self.enableAutoSIPrefix(False)
        self._rows: Optional[np.ndarray] = None
        self._vals: Optional[np.ndarray] = None
        self._mono = 0          # +1 increasing, -1 decreasing, 0 neither
        self._row_ticks = False

    def set_values(self, values: Optional[Sequence[float]]):
        """Motor value per row (row i = frame i); None / fewer than 2 finite values = no mapping."""
        v = None if values is None else np.asarray(values, float)
        ok = np.isfinite(v) if v is not None else None
        if v is None or ok.sum() < 2:
            self._rows = self._vals = None
        else:
            self._rows, self._vals = np.arange(len(v), dtype=float)[ok], v[ok]
            d = np.diff(self._vals)
            self._mono = 1 if np.all(d > 0) else (-1 if np.all(d < 0) else 0)
        self.picture = None
        self.update()

    def has_values(self) -> bool:
        return self._rows is not None

    def value_at(self, row: float) -> float:
        if self._rows is None:
            return float("nan")
        return float(np.interp(row, self._rows, self._vals))

    def row_of(self, value: float) -> float:
        if self._mono > 0:
            return float(np.interp(value, self._vals, self._rows))
        return float(np.interp(value, self._vals[::-1], self._rows[::-1]))

    def tickValues(self, minVal, maxVal, size):
        if self._rows is None:
            return []
        lo, hi = sorted((minVal, maxVal))
        lo, hi = max(lo, self._rows[0]), min(hi, self._rows[-1])
        if hi <= lo:
            return []
        if self._mono == 0:
            self._row_ticks = True
            return super().tickValues(lo, hi, size)
        self._row_ticks = False
        vlo, vhi = sorted((self.value_at(lo), self.value_at(hi)))
        out = []
        for spacing, vals in super().tickValues(vlo, vhi, size):
            rows = [self.row_of(x) for x in vals if vlo - 1e-12 <= x <= vhi + 1e-12]
            out.append((spacing, rows))
        return out

    def tickStrings(self, values, scale, spacing):
        if self._rows is None:
            return []
        vs = [self.value_at(r) for r in values]
        if self._row_ticks or not spacing or spacing <= 0:
            span = float(np.ptp(self._vals)) if self._vals is not None else 1.0
            dec = max(0, 3 - int(np.floor(np.log10(span or 1.0))))
        else:
            dec = max(0, -int(np.floor(np.log10(spacing) + 1e-9)))
        return [f"{v:.{dec}f}" for v in vs]
