"""Series controls shared by the trend windows (peak fit, Le Bail / Rietveld trends).

One series per sample position (P1, P2, … from the master files, B19), which positions to show, scans to
leave out (typed per sample, e.g. ``4, 5, 54, 60-62``; right-click a point adds one) and *leave out
aborted scans*. The state lives in the main window (``win.series``) so both windows show the same and a
change in one redraws the other; it is remembered.
"""
from __future__ import annotations

from typing import Callable, List, Optional

from PySide6 import QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import interlog


class SeriesFilter(QtWidgets.QGroupBox):
    """Group box with the shared series options; `changed` is called after the user changes one."""

    def __init__(self, win, changed: Callable[[], None], title: str = "Positions and scans"):
        super().__init__(title)
        self.win = win
        self._changed = changed
        self._filling = False
        gl = QtWidgets.QGridLayout(self)
        self.chk_split = QtWidgets.QCheckBox("one series per sample position")
        self.chk_split.setToolTip("Scans measured at the same sample position (P1, P2, … from the motors in the master "
                                  "file; P1 = most scans) form their own series: a curve each, a heatmap each")
        self.lst_pos = QtWidgets.QListWidget()
        self.lst_pos.setToolTip("Positions shown (rare ones, e.g. alignment scans, start unticked). Positions of the "
                                "samples ticked in the scan list.")
        self.ed_skip = QtWidgets.QLineEdit()
        self.ed_skip.setPlaceholderText("leave out scans, e.g. 4, 5, 54, 60-62")
        self.ed_skip.setToolTip("Scan numbers / ranges left out of the trends, heatmaps and tables (per sample; with "
                                "several samples ticked the text applies to each). Right-click a point: leave it out.")
        self.chk_aborted = QtWidgets.QCheckBox("leave out aborted scans")
        self.chk_aborted.setToolTip("Scans whose Bliss end reason is not SUCCESS (e.g. USER_ABORT)")
        gl.addWidget(self.chk_split, 0, 0, 1, 2)
        gl.addWidget(self.lst_pos, 1, 0, 1, 2)
        gl.addWidget(self.ed_skip, 2, 0, 1, 2)
        gl.addWidget(self.chk_aborted, 3, 0, 1, 2)
        self.chk_split.toggled.connect(self._split_toggled)
        self.lst_pos.itemChanged.connect(self._pos_ticked)
        self.ed_skip.editingFinished.connect(self._skip_edited)
        self.chk_aborted.toggled.connect(self._aborted_toggled)
        self.refresh()

    # ------------------------------------------------------------------ state → widgets
    def refresh(self):
        st = self.win.series
        self._filling = True
        self.chk_split.setChecked(bool(st.get("split")))
        self.chk_aborted.setChecked(bool(st.get("skip_aborted", True)))
        shown = self.win.shown_samples()
        texts = {self.win.skip_text(s) for s in shown}
        if len(texts) <= 1:
            self.ed_skip.setText(next(iter(texts), ""))
            self.ed_skip.setPlaceholderText("leave out scans, e.g. 4, 5, 54, 60-62")
        else:
            self.ed_skip.setText("")
            self.ed_skip.setPlaceholderText("differs per sample: typing here sets it for all ticked samples")
        lw = self.lst_pos
        lw.clear()
        rows = self.win.position_rows()
        for key, text, on, rare in rows:
            it = QtWidgets.QListWidgetItem(text)
            it.setData(Qt.UserRole, key)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if on else Qt.Unchecked)
            it.setToolTip(text)
            if rare:
                it.setForeground(QtGui.QColor("#888"))
            lw.addItem(it)
        rh = lw.sizeHintForRow(0) if rows else 18
        lw.setFixedHeight(max(1, min(len(rows), 5)) * max(rh, 16) + 2 * lw.frameWidth() + 2)
        lw.setVisible(bool(rows))
        lw.setEnabled(bool(st.get("split")))
        self._filling = False

    # ------------------------------------------------------------------ widgets → state
    def _done(self):
        self.win.series_changed(origin=self)
        self._changed()

    def _split_toggled(self, on):
        if self._filling:
            return
        self.win.series["split"] = bool(on)
        self.lst_pos.setEnabled(bool(on))
        interlog.action("series per position", "on" if on else "off")
        self._done()

    def _pos_ticked(self, it):
        if self._filling:
            return
        self.win.series.setdefault("pos_on", {})[it.data(Qt.UserRole)] = it.checkState() == Qt.Checked
        interlog.action("position shown" if it.checkState() == Qt.Checked else "position hidden", it.text())
        self._done()

    def _skip_edited(self):
        if self._filling:
            return
        txt = self.ed_skip.text().strip()
        for s in self.win.shown_samples():
            self.win.set_skip_text(s, txt)
        interlog.action("leave out scans", txt or "none")
        self._done()

    def _aborted_toggled(self, on):
        if self._filling:
            return
        self.win.series["skip_aborted"] = bool(on)
        self._done()


def leave_out_menu(win, key: str, parent, pos) -> bool:
    """Context menu on a trend point: leave its scan out. Returns True if it was left out."""
    m = QtWidgets.QMenu(parent)
    no = win.scan_number(key)
    a = m.addAction(f"Leave out scan {no} ({win.sample_of(key)})")
    if m.exec(pos) == a:
        win.add_skip(key)
        return True
    return False


def group_order(labels: List[str]) -> List[str]:
    """Series labels in a stable order: by sample, then P1, P2, … (unknown last)."""
    def k(lab: str):
        smp, _, pid = lab.rpartition(" ")
        n = int(pid[1:]) if pid.startswith("P") and pid[1:].isdigit() else 10 ** 6
        return (smp, n, lab)
    return sorted(set(labels), key=k)


def series_label(sample: Optional[str], pid: Optional[str], multi_sample: bool) -> str:
    parts = ([sample] if (multi_sample and sample) else []) + ([pid] if pid else [])
    return " ".join(parts)
