"""Qt side of the interaction log: hooks every control of the viewer (also ones created later,
e.g. dialogs, menus, phase check boxes) and the plot ranges, and sends lines to interlog."""
from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from . import interlog

W = QtWidgets
_HOOKED = "_xrdlive_logged"


def _name(w) -> str:
    n = w.objectName()
    txt = ""
    if isinstance(w, W.QAbstractButton):
        txt = w.text().replace("&", "")
    elif isinstance(w, W.QGroupBox):
        txt = w.title()
    if n and txt:
        return f"{n} '{txt}'"
    if n:
        return n
    if txt:
        return f"'{txt}'"
    # unnamed: class + the nearest named / titled parent
    p = w.parentWidget()
    while p is not None:
        pn = p.objectName() or (p.title() if isinstance(p, W.QGroupBox) else "") or \
            (p.windowTitle() if p.isWindow() else "")
        if pn:
            return f"{type(w).__name__} in {pn}"
        p = p.parentWidget()
    return type(w).__name__


class UiWatcher(QtCore.QObject):
    """Install with UiWatcher(main_window); logs only while interlog is enabled."""

    def __init__(self, win):
        super().__init__(win)
        self.win = win
        for owner, prefix in ((win, ""), (getattr(win, "compare", None), "compare."),
                              (getattr(win, "fitwin", None), "fit."),
                              (getattr(win, "refine_panel", None), "refine.")):
            if owner is None:
                continue
            for k, v in list(vars(owner).items()):
                if isinstance(v, W.QWidget) and not v.objectName() and not k.startswith("_"):
                    v.setObjectName(prefix + k)
        self.skip = {getattr(win, "slider", None)}       # the frame slider → frames stream
        app = W.QApplication.instance()
        app.installEventFilter(self)
        for w in app.allWidgets():
            self.hook(w)
        self.hook_views()
        win.statusBar().messageChanged.connect(lambda m: m and interlog.action("status", m))

    # ------------------------------------------------------------------ views (pan / zoom)
    def hook_views(self):
        w = self.win
        views = [("pattern", getattr(w, "vb1", None)), ("heatmap", getattr(w, "vb3", None)),
                 ("sticks", w.p2.getViewBox() if hasattr(w, "p2") else None),
                 ("peak trace", w.p4.getViewBox() if hasattr(w, "p4") else None)]
        fw = getattr(w, "fitwin", None)
        for nm in ("pa", "pf", "pc"):
            p = getattr(fw, nm, None) if fw is not None else None
            if p is not None:
                views.append((f"fit.{nm}", p.getViewBox() if hasattr(p, "getViewBox") else p))
        for nm, vb in views:
            if vb is not None and hasattr(vb, "sigRangeChanged"):
                # pyqtgraph emits (viewbox, [[x0, x1], [y0, y1]], changed axes)
                vb.sigRangeChanged.connect(lambda *a, nm=nm: interlog.log(
                    "view", nm, *[float(v) for v in (*a[1][0], *a[1][1])]))

    # ------------------------------------------------------------------ controls
    def eventFilter(self, obj, ev):
        t = ev.type()
        if t == QtCore.QEvent.Polish:
            if isinstance(obj, W.QWidget):
                self.hook(obj)
        elif t == QtCore.QEvent.Show and isinstance(obj, W.QDialog) and obj.isWindow():
            if isinstance(obj, W.QMessageBox):
                interlog.action("dialog", obj.windowTitle(), obj.text())
            else:
                interlog.action("dialog", obj.windowTitle() or type(obj).__name__)
        return False

    def hook(self, w):
        if w in self.skip or w.property(_HOOKED):
            return
        A = interlog.action
        if isinstance(w, W.QAbstractButton):
            w.clicked.connect(lambda checked=False, w=w: A(
                "click", _name(w), ("on" if checked else "off") if w.isCheckable() else ""))
        elif isinstance(w, W.QComboBox):
            w.currentIndexChanged.connect(lambda i, w=w: A("set", _name(w), w.currentText()))
        elif isinstance(w, (W.QSpinBox, W.QDoubleSpinBox)):
            w.valueChanged.connect(lambda v, w=w: A("set", _name(w), v))
        elif isinstance(w, W.QLineEdit):
            if isinstance(w.parentWidget(), (W.QAbstractSpinBox, W.QComboBox)):
                return
            w.editingFinished.connect(lambda w=w: A("set", _name(w), w.text()))
        elif isinstance(w, W.QAbstractSlider) and not isinstance(w, W.QScrollBar):
            w.valueChanged.connect(lambda v, w=w: A("set", _name(w), v))
        elif isinstance(w, W.QListWidget):
            w.itemChanged.connect(lambda it, w=w: A(
                "list item", _name(w), it.text(), "shown" if it.checkState() else "hidden"))
            w.itemDoubleClicked.connect(lambda it, w=w: A("double-click", _name(w), it.text()))
        elif isinstance(w, W.QTableWidget):
            w.cellDoubleClicked.connect(lambda r, c, w=w: A(
                "double-click", _name(w), f"row {r}", w.item(r, 0).text() if w.item(r, 0) else ""))
        elif isinstance(w, W.QTreeWidget):
            w.itemDoubleClicked.connect(lambda it, c, w=w: A("double-click", _name(w), it.text(0)))
        elif isinstance(w, W.QMenu):
            w.triggered.connect(lambda a: A("menu", a.text().replace("&", "")))
        elif isinstance(w, W.QTabBar):
            w.currentChanged.connect(lambda i, w=w: A("tab", w.tabText(i)))
        else:
            return
        w.setProperty(_HOOKED, True)
