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
