"""Small shared widgets: tables whose columns the user can resize, move, hide and sort."""
from __future__ import annotations

from PySide6 import QtWidgets
from PySide6.QtCore import Qt

SORT_ROLE = Qt.UserRole + 1   # numeric sort key of a cell (if set)


class SortTreeItem(QtWidgets.QTreeWidgetItem):
    """Tree row that sorts numerically on columns that carry a SORT_ROLE value."""

    def __lt__(self, other):
        c = self.treeWidget().sortColumn() if self.treeWidget() else 0
        a, b = self.data(c, SORT_ROLE), other.data(c, SORT_ROLE)
        if a is not None and b is not None:
            try:
                return float(a) < float(b)
            except (TypeError, ValueError):
                pass
        return self.text(c).lower() < other.text(c).lower()


class SortTableItem(QtWidgets.QTableWidgetItem):
    """Table cell that sorts numerically when it carries a SORT_ROLE value (NaN last)."""

    def __lt__(self, other):
        a, b = self.data(SORT_ROLE), other.data(SORT_ROLE)
        if a is not None and b is not None:
            try:
                a, b = float(a), float(b)
                if a != a:
                    return False
                if b != b:
                    return True
                return a < b
            except (TypeError, ValueError):
                pass
        return self.text().lower() < other.text().lower()


def adjustable_columns(view, settings, key: str):
    """Make the header of a QTreeWidget / QTableWidget user-adjustable and remembered.

    Drag column edges to resize, drag headers to reorder, click a header to sort, right-click the
    header to hide / show columns, fit them to their contents or reset. The layout is stored in
    `settings` under `key` (call save_columns on exit). Returns True if a saved layout was restored.
    """
    h = view.header() if isinstance(view, QtWidgets.QTreeView) else view.horizontalHeader()
    h.setSectionsMovable(True)
    h.setSectionsClickable(True)
    h.setSectionResizeMode(QtWidgets.QHeaderView.Interactive)
    h.setStretchLastSection(True)
    h.setMinimumSectionSize(28)
    h.setContextMenuPolicy(Qt.CustomContextMenu)
    h.setToolTip("Drag edges to resize, drag a header to move the column, click to sort; "
                 "right-click to hide/show columns or fit them to the contents")
    view._col_key = key
    view._col_default = h.saveState()

    def model():
        return view.model()

    def name(i):
        return str(model().headerData(i, Qt.Horizontal) or f"column {i + 1}")

    def menu(pos):
        m = QtWidgets.QMenu(view)
        for i in range(h.count()):
            a = m.addAction(name(i))
            a.setCheckable(True)
            a.setChecked(not h.isSectionHidden(i))
            a.toggled.connect(lambda on, i=i: _set_hidden(h, i, not on))
        m.addSeparator()
        m.addAction("Fit columns to contents", lambda: fit_columns(view))
        m.addAction("Reset columns", lambda: (h.restoreState(view._col_default),
                                              [h.showSection(i) for i in range(h.count())],
                                              fit_columns(view)))
        m.exec(h.mapToGlobal(pos))

    h.customContextMenuRequested.connect(menu)
    st = settings.value(key)
    if st is not None:
        try:
            return bool(h.restoreState(st))
        except Exception:
            return False
    return False


def _set_hidden(h, i, hide):
    visible = [j for j in range(h.count()) if not h.isSectionHidden(j)]
    if hide and visible == [i]:
        return  # keep at least one column
    h.setSectionHidden(i, hide)


def fit_columns(view):
    n = view.columnCount()
    for i in range(n):
        view.resizeColumnToContents(i)


def save_columns(view, settings):
    h = view.header() if isinstance(view, QtWidgets.QTreeView) else view.horizontalHeader()
    settings.setValue(view._col_key, h.saveState())


QWIDGETSIZE_MAX = (1 << 24) - 1


class Section(QtWidgets.QWidget):
    """A titled panel that collapses to its header when the header is clicked.

    Meant to sit in a SectionStack (a vertical splitter), where its height is set by dragging the
    handle below it. The body sits in its own scroll area (unless `scroll=False`, for bodies that
    scroll themselves, like lists), so a section can be made smaller than its contents and the stack
    always fits its dock. `grow` bodies (lists, tables) take extra height; others keep their natural
    height and leave the extra space empty below.
    """

    MIN_BODY = 44   # px of body a section can be shrunk to

    def __init__(self, title: str, body: QtWidgets.QWidget, grow: bool = False, name: str = "",
                 scroll: bool = True):
        super().__init__()
        self.name = name or title
        self.body = body
        self.grow = grow
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(1)
        self.btn = QtWidgets.QToolButton()
        self.btn.setText(title)
        self.btn.setCheckable(True)
        self.btn.setChecked(True)
        self.btn.setArrowType(Qt.DownArrow)
        self.btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.btn.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
        self.btn.setStyleSheet("QToolButton { border: none; font-weight: 600; text-align: left; }")
        self.btn.setToolTip("Click to collapse / expand; drag the handle below a panel to change its height")
        lay.addWidget(self.btn)
        inner = body
        if not grow:
            inner = QtWidgets.QWidget()
            il = QtWidgets.QVBoxLayout(inner)
            il.setContentsMargins(0, 0, 0, 0)
            il.addWidget(body)
            il.addStretch(1)
        if scroll:
            sa = QtWidgets.QScrollArea()
            sa.setWidgetResizable(True)
            sa.setFrameShape(QtWidgets.QFrame.NoFrame)
            sa.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
            sa.setWidget(inner)
            sa.setMinimumHeight(self.MIN_BODY)
            inner = sa
        self.content = inner
        lay.addWidget(inner, 1)
        self.btn.toggled.connect(self.set_expanded)
        self.on_toggle = None   # callback(section, expanded) set by SectionStack

    def natural_height(self) -> int:
        """Height that shows the whole body without scrolling."""
        return self.header_height() + self.body.sizeHint().height() + 4

    def header_height(self) -> int:
        return self.btn.sizeHint().height() + 2

    def is_expanded(self) -> bool:
        return self.btn.isChecked()

    def set_expanded(self, on: bool):
        on = bool(on)
        if self.btn.isChecked() != on:
            self.btn.setChecked(on)   # re-enters through toggled
            return
        self.btn.setArrowType(Qt.DownArrow if on else Qt.RightArrow)
        self.content.setVisible(on)
        self.setMaximumHeight(QWIDGETSIZE_MAX if on else self.header_height())
        if self.on_toggle:
            self.on_toggle(self, on)


class SectionStack(QtWidgets.QSplitter):
    """Vertical splitter of Sections: drag the handles to set heights, click headers to collapse.

    Heights and collapsed sections are stored in `settings` under `key` (call save()).
    """

    def __init__(self, settings, key: str, parent=None):
        super().__init__(Qt.Vertical, parent)
        self.settings, self.key = settings, key
        self.setChildrenCollapsible(False)
        self.setHandleWidth(7)
        self.setStyleSheet("QSplitter::handle:vertical { background: palette(mid); margin: 2px 30px; "
                           "border-radius: 1px; }")
        self.sections = []
        self._restoring = False
        self._defaults_pending = False   # follow default_sizes() until the user sets heights
        self.splitterMoved.connect(lambda *_: setattr(self, "_defaults_pending", False))

    def add(self, sec, stretch: int = 0):
        sec.on_toggle = self._toggled
        self.addWidget(sec)
        self.setStretchFactor(self.count() - 1, stretch)
        sec._stretch = stretch
        if isinstance(sec, Section):
            self.sections.append(sec)
        return sec

    def _takers(self, exclude):
        """Indices of open sections that can take / give height, growing ones first."""
        out = []
        for k in range(self.count()):
            w = self.widget(k)
            if w is exclude or (isinstance(w, Section) and not w.is_expanded()):
                continue
            out.append(k)
        return sorted(out, key=lambda k: -getattr(self.widget(k), "_stretch", 0))

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        if self._defaults_pending and self.height() > 100:
            self.default_sizes()

    def _toggled(self, sec, on):
        if self._restoring:
            return
        self._defaults_pending = False
        i = self.indexOf(sec)
        sizes = self.sizes()
        if not on:
            # hand the freed height to the open sections that grow (in proportion to their stretch)
            free = sizes[i] - sec.header_height()
            sizes[i] = sec.header_height()
            takers = [k for k in self._takers(sec) if getattr(self.widget(k), "_stretch", 0) > 0]                 or self._takers(sec)[:1]
            tot = sum(max(1, getattr(self.widget(k), "_stretch", 0)) for k in takers)
            for k in takers:
                sizes[k] += free * max(1, getattr(self.widget(k), "_stretch", 0)) // max(1, tot)
            self.setSizes(sizes)
            return
        # give the re-opened section its natural height, taken from the tallest open sections
        want = sec.natural_height() if not sec.grow else max(sec.natural_height() // 2, 150)
        need = want - sizes[i]
        for k in sorted(self._takers(sec), key=lambda k: -sizes[k]):
            if need <= 0:
                break
            floor = self.widget(k).minimumSizeHint().height()
            take = min(need, max(0, sizes[k] - floor))
            sizes[k] -= take
            sizes[i] += take
            need -= take
        self.setSizes(sizes)

    def default_sizes(self):
        """Natural height for the fixed sections, the rest to the growing ones (by stretch, each at
        least max(150 px, 22 % of the stack)); if that does not fit, the fixed sections are shrunk
        (they scroll)."""
        h = self.height()
        ws = [self.widget(k) for k in range(self.count())]
        nat = []
        for w in ws:
            if isinstance(w, Section) and not w.is_expanded():
                nat.append(w.header_height())
            elif isinstance(w, Section) and w.grow:
                nat.append(None)
            else:
                nat.append(w.natural_height() if isinstance(w, Section) else w.sizeHint().height())
        grow = [k for k, v in enumerate(nat) if v is None]
        fixed = sum(v for v in nat if v is not None)
        need = max(150, int(0.22 * h)) * len(grow)
        if fixed + need > h and fixed > 0:
            # shrink the open fixed sections proportionally (not below their minimum)
            scale = max(0.0, (h - need)) / fixed
            for k, v in enumerate(nat):
                if v is not None and isinstance(ws[k], Section) and ws[k].is_expanded():
                    nat[k] = max(ws[k].minimumSizeHint().height(), int(v * scale))
            fixed = sum(v for v in nat if v is not None)
        rest = max(0, h - fixed)
        tot = sum(max(1, getattr(ws[k], "_stretch", 1)) for k in grow) or 1
        for k in grow:
            nat[k] = rest * max(1, getattr(ws[k], "_stretch", 1)) // tot
        self.setSizes(nat)

    def restore(self):
        """Re-apply the stored collapsed sections and heights (again once the window is laid out);
        without stored heights, default_sizes() once the window is laid out."""
        import json
        from PySide6.QtCore import QTimer
        try:
            closed = set(json.loads(self.settings.value(self.key + "_closed", "[]", str)))
        except Exception:
            closed = set()
        try:
            sizes = [int(v) for v in json.loads(self.settings.value(self.key + "_sizes", "[]", str))]
        except Exception:
            sizes = []
        self._restoring = True
        try:
            for s in self.sections:
                s.set_expanded(s.name not in closed)
        finally:
            self._restoring = False
        if len(sizes) == self.count():
            self.setSizes(sizes)
            QTimer.singleShot(0, lambda: self.setSizes(sizes))
        else:
            self._defaults_pending = True
            QTimer.singleShot(0, self.default_sizes)

    def save(self):
        import json
        self.settings.setValue(self.key + "_sizes", json.dumps(self.sizes()))
        self.settings.setValue(self.key + "_closed",
                               json.dumps([s.name for s in self.sections if not s.is_expanded()]))


def thick_edges(region, color, width: float = 3.0, grab_px: float = 8.0):
    """Make the edges of a pyqtgraph LinearRegionItem thick and easy to grab.

    The edge lines are drawn `width` px wide (+2 px while hovered) and react to the mouse within
    about grab_px + width/2 px on either side. pyqtgraph sizes an InfiniteLine's mouse area from its
    largest marker; we set that size without drawing a marker.
    """
    import pyqtgraph as pg
    for ln in region.lines:
        ln.setPen(pg.mkPen(color, width=width))
        ln.setHoverPen(pg.mkPen(color, width=width + 2))
        ln._maxMarkerSize = float(grab_px)
        ln.prepareGeometryChange()
        ln._boundingRect = None
        ln.setCursor(Qt.SizeHorCursor if ln.angle == 90 else Qt.SizeVerCursor)
    return region
