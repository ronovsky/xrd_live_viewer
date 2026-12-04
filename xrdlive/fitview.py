"""Fit view: one Le Bail result drawn so that it can be judged by eye.

Observed points, calculated pattern, background, each phase's own curve (filled above the
background in the phase colour), reflection ticks per phase with hkl labels on the strong lines,
observed peaks that no reflection explains (▼), calculated peaks the data do not show (○), the
regions that carry most of the misfit (shaded), the difference curve, a box with the cell, size,
strain and Rwp, and beside it the quality checks, the model comparison (ΔBIC) and rietx's own
reading. Everything comes from the result dict of a fit job (no file I/O).
"""
from __future__ import annotations

import html
from typing import Dict, Optional

import numpy as np
import pyqtgraph as pg
from PySide6 import QtGui, QtWidgets
from PySide6.QtCore import Qt

PALETTE = ["#1f77b4", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#ff7f0e"]
ICON = {"ok": ("✔", "#11772d"), "warn": ("⚠", "#b36b00"), "bad": ("✖", "#c00"), "info": ("ℹ", "#555")}
LABEL_MIN = 0.04       # hkl label on a reflection whose phase curve reaches ≥ 4 % of the strongest peak
LABELS_PER_PHASE = 12
REGION_SHARE = 0.05    # shade misfit regions that carry ≥ 5 % of χ²


def _arr(v):
    return np.array([np.nan if x is None else x for x in (v or [])], float)


def _pm(v, e, fmt="{:.4f}"):
    if v is None:
        return "—"
    return fmt.format(v) + (f" ± {fmt.format(e)}" if e else "")


class FitView(QtWidgets.QWidget):
    def __init__(self, win, embedded: bool = False):
        """embedded: a child widget (the scan fit browser) instead of its own window."""
        if embedded:
            super().__init__()
        else:
            super().__init__(win, Qt.Window)
        self.win = win
        self.embedded = embedded
        self.res: Optional[dict] = None
        self.setWindowTitle("Fit view (Le Bail / Rietveld)")
        s = win.settings
        geo = None if embedded else s.value("fitview_geom")
        if geo is not None:
            self.restoreGeometry(geo)
        elif not embedded:
            self.resize(1400, 850)

        self.glw = pg.GraphicsLayoutWidget()
        self.glw.setBackground("w")
        self.p_main = self.glw.addPlot(row=0, col=0)
        self.p_tick = self.glw.addPlot(row=1, col=0)
        self.p_diff = self.glw.addPlot(row=2, col=0)
        lay = self.glw.ci.layout
        lay.setRowStretchFactor(0, 6)
        lay.setRowStretchFactor(1, 1)
        lay.setRowStretchFactor(2, 2)
        for p in (self.p_tick, self.p_diff):
            p.setXLink(self.p_main)
        self.p_main.setLabel("left", "Intensity (counts)")
        self.p_diff.setLabel("left", "obs − calc")
        self.p_diff.setLabel("bottom", "q (Å⁻¹)")
        self.p_tick.hideAxis("left")
        self.p_tick.hideAxis("bottom")
        self.p_tick.setMouseEnabled(x=True, y=False)
        self.p_main.hideAxis("bottom")
        self.p_main.showGrid(x=True, y=False, alpha=0.15)
        self.p_diff.showGrid(x=True, y=True, alpha=0.15)
        self.legend = self.p_main.addLegend(offset=(10, 10), labelTextSize="9pt")
        self.box = None
        self.p_main.vb.sigRangeChanged.connect(self._place_box)
        # embedded (frames shown one after another): a zoom is kept from frame to frame, y follows the
        # visible q window; double-click resets
        self._zoomed = False
        self.p_main.vb.sigRangeChangedManually.connect(lambda *_: setattr(self, "_zoomed", True))
        self.glw.scene().sigMouseClicked.connect(self._dbl)

        self.chk_phases = QtWidgets.QCheckBox("phases filled")
        self.chk_phases.setChecked(s.value("fitview_phases", True, bool))
        self.chk_hkl = QtWidgets.QCheckBox("hkl labels")
        self.chk_hkl.setChecked(s.value("fitview_hkl", True, bool))
        self.chk_marks = QtWidgets.QCheckBox("misfit marks")
        self.chk_marks.setChecked(s.value("fitview_marks", True, bool))
        self.chk_marks.setToolTip("▼ observed peak that no reflection explains, ○ calculated peak not seen in the "
                                  "data, shaded: regions carrying ≥ 5 % of χ²")
        self.chk_sqrt = QtWidgets.QCheckBox("√ intensity")
        self.chk_sqrt.setToolTip("Square-root intensity axis: weak phases and the background become visible")
        self.chk_sqrt.setChecked(s.value("fitview_sqrt", False, bool))
        for c in (self.chk_phases, self.chk_hkl, self.chk_marks, self.chk_sqrt):
            c.toggled.connect(lambda *_: self.redraw())
        self.lbl_title = QtWidgets.QLabel("")
        self.lbl_title.setStyleSheet("font-weight:600")
        top = QtWidgets.QHBoxLayout()
        top.addWidget(self.lbl_title, 1)
        for c in (self.chk_phases, self.chk_hkl, self.chk_marks, self.chk_sqrt):
            top.addWidget(c)
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.addLayout(top)
        ll.addWidget(self.glw, 1)

        self.txt = QtWidgets.QTextBrowser()
        self.txt.setOpenExternalLinks(False)
        split = QtWidgets.QSplitter(Qt.Horizontal)
        split.addWidget(left)
        split.addWidget(self.txt)
        split.setStretchFactor(0, 3)
        split.setStretchFactor(1, 1)
        split.setSizes([1000, 400])
        self.split = split
        lay2 = QtWidgets.QVBoxLayout(self)
        lay2.setContentsMargins(4, 4, 4, 4)
        lay2.addWidget(split)

    # ------------------------------------------------------------------ public
    def open(self):
        self.show()
        self.raise_()
        self.activateWindow()

    def save_settings(self):
        s = self.win.settings
        if not self.embedded:
            s.setValue("fitview_geom", self.saveGeometry())
        for k, c in (("phases", self.chk_phases), ("hkl", self.chk_hkl), ("marks", self.chk_marks),
                     ("sqrt", self.chk_sqrt)):
            s.setValue(f"fitview_{k}", c.isChecked())

    def set_result(self, res: Optional[dict], message: str = ""):
        """Show a fit result; None clears the view and shows `message` instead."""
        self.res = res
        self.redraw()
        if res is None:
            self.lbl_title.setText(message)
            self.txt.setHtml(f"<p>{html.escape(message)}</p>")
            return
        self.txt.setHtml(self.report_html(res))

    # ------------------------------------------------------------------ colours
    def phase_colors(self, names) -> Dict[str, str]:
        known = {p.name: p.color for p in getattr(self.win, "phases", []) or []}
        out = {}
        for i, n in enumerate(names):
            c = (self.res or {}).get("phases", {}).get(n, {}).get("color") or known.get(n) or PALETTE[i % len(PALETTE)]
            out[n] = c
        return out

    # ------------------------------------------------------------------ drawing
    def _dbl(self, ev):
        if ev.double():
            self._zoomed = False
            self.redraw()

    def redraw(self):
        xr = self.p_main.vb.viewRange()[0]
        for p in (self.p_main, self.p_tick, self.p_diff):
            p.clear()
        self.legend.clear()
        r = self.res
        if r is None:
            return
        avg = f", frames {r['lo']}–{r['hi']}" if r.get("hi", 0) > r.get("lo", 0) else ""
        meth = "Rietveld" if r.get("method") == "rietveld" else "Le Bail"
        if not self.embedded:
            self.setWindowTitle(f"{meth} fit — view")
        self.lbl_title.setText(f"{r.get('key', '')} frame {r.get('frame', '')}{avg}: {meth} "
                               f"{', '.join(r.get('phases', {}))}  —  Rwp {r['rwp']:.4f}")
        q = _arr(r["q"])
        obs, calc, bg = _arr(r["y_obs"]), _arr(r["y_calc"]), _arr(r["y_bg"])
        sq = self.chk_sqrt.isChecked()
        tf = (lambda y: np.sign(y) * np.sqrt(np.abs(y))) if sq else (lambda y: y)  # noqa: E731
        self.p_main.setLabel("left", "√ Intensity" if sq else "Intensity (counts)")
        names = list(r.get("phases", {}))
        cols = self.phase_colors(names)
        curves = {n: _arr(v) for n, v in (r.get("phase_curves") or {}).items()}

        # phases: filled from the background up to background + phase
        if self.chk_phases.isChecked():
            for n in names:
                pc = curves.get(n)
                if pc is None or len(pc) != len(q):
                    continue
                col = QtGui.QColor(cols[n])
                c_lo = pg.PlotDataItem(q, tf(bg), pen=pg.mkPen(None))
                c_hi = pg.PlotDataItem(q, tf(bg + pc), pen=pg.mkPen(col, width=1.2), name=n)
                fill = QtGui.QColor(col)
                fill.setAlpha(70)
                fb = pg.FillBetweenItem(c_lo, c_hi, brush=pg.mkBrush(fill))
                self.p_main.addItem(c_lo)
                self.p_main.addItem(fb)
                self.p_main.addItem(c_hi)
        self.p_main.addItem(pg.PlotDataItem(q, tf(bg), pen=pg.mkPen("#2a9d2a", width=1.6), name="background"))
        self.p_main.addItem(pg.PlotDataItem(q, tf(obs), pen=None, symbol="o", symbolSize=3.5,
                                            symbolPen=None, symbolBrush=pg.mkBrush(0, 0, 0, 200), name="observed"))
        self.p_main.addItem(pg.PlotDataItem(q, tf(calc), pen=pg.mkPen("#d62020", width=1.4), name="calculated"))

        # reflection ticks, one row per phase, and hkl labels on the strong ones
        ticks = r.get("ticks") or {}
        net_max = float(np.nanmax(calc - bg)) if len(q) else 1.0
        for row, n in enumerate(names):
            t = ticks.get(n) or {}
            tq = np.array(t.get("q") or [], float)
            col = cols.get(n, "#000")
            y0 = -row
            if len(tq):
                xs = np.repeat(tq, 2)
                ys = np.tile([y0 - 0.35, y0 + 0.35], len(tq))
                self.p_tick.addItem(pg.PlotDataItem(xs, ys, connect="pairs", pen=pg.mkPen(col, width=1.6)))
            lab = pg.TextItem(n, color=col, anchor=(0, 0.5))
            lab.setPos(float(q[0]) if len(q) else 0.0, y0)
            self.p_tick.addItem(lab)
            if self.chk_hkl.isChecked() and len(tq) and n in curves and len(curves[n]) == len(q):
                pc = curves[n]
                h = np.interp(tq, q, pc)
                hkl = t.get("hkl") or [""] * len(tq)
                order = [i for i in np.argsort(-h) if h[i] >= LABEL_MIN * net_max][:LABELS_PER_PHASE]
                for i in order:
                    j = int(np.clip(np.searchsorted(q, tq[i]), 0, len(q) - 1))
                    lo, hi = max(0, j - 3), min(len(q), j + 4)
                    ytop = float(np.nanmax(np.r_[obs[lo:hi], calc[lo:hi]]))
                    ti = pg.TextItem(str(hkl[i]) if i < len(hkl) else "", color=col, anchor=(0.5, 1.1))
                    f = QtGui.QFont()
                    f.setPointSize(8)
                    f.setBold(True)
                    ti.setFont(f)
                    ti.setPos(float(tq[i]), float(tf(np.array([ytop]))[0]))
                    self.p_main.addItem(ti)
        self.p_tick.setYRange(-len(names) + 0.4, 0.6, padding=0)

        # misfit evidence
        diff = obs - calc
        if self.chk_marks.isChecked():
            for g in r.get("regions") or []:
                if (g.get("share") or 0) >= REGION_SHARE:
                    for p in (self.p_main, self.p_diff):
                        reg = pg.LinearRegionItem((g["q0"], g["q1"]), movable=False,
                                                  brush=pg.mkBrush(255, 160, 0, 40), pen=pg.mkPen(None))
                        reg.setZValue(-10)
                        p.addItem(reg)
            for key, sym, color in (("unmatched", "t", "#c00"), ("unmatched_calc", "o", "#b36b00")):
                us = r.get(key) or []
                if not us:
                    continue
                ux = np.array([u["q"] for u in us], float)
                uy = tf(np.interp(ux, q, np.fmax(obs, calc)))
                size = [14 if (u.get("rel") or 0) >= 0.02 else 9 for u in us]
                self.p_main.addItem(pg.ScatterPlotItem(ux, uy * 1.04 if not sq else uy + 0.02 * np.nanmax(tf(obs)),
                                                       symbol=sym, size=size, pen=pg.mkPen(color, width=1.5),
                                                       brush=pg.mkBrush(color) if sym == "t" else None))
        self.p_diff.addItem(pg.PlotDataItem(q, diff, pen=pg.mkPen("#1f4fbf", width=1)))
        self.p_diff.addItem(pg.InfiniteLine(0, angle=0, pen=pg.mkPen("#888", style=Qt.DashLine)))
        sig = _arr(r.get("sigma")) if r.get("sigma") else None
        if sig is not None and len(sig) == len(q):
            for s_ in (3, -3):
                self.p_diff.addItem(pg.PlotDataItem(q, s_ * sig, pen=pg.mkPen("#bbb", width=0.8)))

        # info box (cell, size, strain, Rwp) like a figure caption
        lines = [f"<b>Rwp {r['rwp']:.4f}</b>"]
        st = r.get("stats") or {}
        if st.get("gof") is not None:
            lines[0] += f" &nbsp; GoF {st['gof']:.2f} &nbsp; DW {st.get('dw') or 0:.2f}"
        for n, d in r.get("phases", {}).items():
            a, c = d.get("a"), d.get("c")
            cell = f"a = {a[0]:.4f}" if a and a[0] is not None else ""
            if c and c[0] is not None and a and abs(c[0] - a[0]) > 1e-9:
                cell += f", c = {c[0]:.4f}"
            extra = []
            if d.get("size_nm"):
                extra.append(f"D {d['size_nm']:.1f} nm")
            if d.get("strain_pct") is not None:
                extra.append(f"ε {d['strain_pct']:.2f} %")
            if d.get("wf"):
                extra.append(f"{100 * d['wf'][0]:.1f} wt %")
            lines.append(f"<span style='color:{cols.get(n, '#000')}'><b>{html.escape(n)}</b></span> {cell} Å"
                         + (" · " + " · ".join(extra) if extra else ""))
        box = pg.TextItem(html="<div style='background:rgba(255,255,255,210); padding:4px; font-size:9pt'>"
                               + "<br>".join(lines) + "</div>", anchor=(1, 0), border=pg.mkPen("#999"))
        self.p_main.addItem(box, ignoreBounds=True)
        self.box = box
        if self.embedded and self._zoomed:
            self.p_main.setXRange(*xr, padding=0)
            for p in (self.p_main, self.p_diff):
                p.vb.setAutoVisible(y=True)
                p.vb.enableAutoRange(axis="y")
        else:
            self.p_main.enableAutoRange()
            self.p_diff.enableAutoRange()
            self.p_main.autoRange()
        self._place_box()

    def _place_box(self, *_):
        box = getattr(self, "box", None)
        if box is None or box.scene() is None:
            return
        (x0, x1), (y0, y1) = self.p_main.vb.viewRange()
        box.setPos(x1 - 0.01 * (x1 - x0), y1 - 0.02 * (y1 - y0))

    # ------------------------------------------------------------------ text
    @staticmethod
    def report_html(r: dict) -> str:
        e = html.escape
        out = []
        checks = r.get("checks") or []
        worst = "ok"
        for lev, _ in checks:
            if lev == "bad" or (lev == "warn" and worst != "bad"):
                worst = lev
        verdict = {"ok": ("✔ No problem found (still look at the fit)", "#11772d"),
                   "warn": ("⚠ Usable with care: see the warnings", "#b36b00"),
                   "bad": ("✖ Not a good fit: see the problems", "#c00")}[worst]
        out.append(f"<h3 style='color:{verdict[1]}'>{verdict[0]}</h3>")
        meth = r.get("method", "lebail")
        out.append("<p><b>" + ("Rietveld</b>: intensities from the crystal structures (weight fractions)."
                               if meth == "rietveld" else
                               "Le Bail</b>: free intensity per reflection (cells and widths; no phase amounts).")
                   + "</p>")
        out.append("<table cellspacing=0 cellpadding=2>")
        for lev, txt in checks:
            ic, col = ICON.get(lev, ("•", "#000"))
            out.append(f"<tr><td valign=top style='color:{col}'><b>{ic}</b></td><td>{e(txt)}</td></tr>")
        out.append("</table>")
        # per-phase numbers with esd and significance
        out.append("<h4>Phases</h4><table cellspacing=0 cellpadding=2>"
                   "<tr><th align=left>phase</th><th align=left>a (Å)</th><th align=left>c (Å)</th>"
                   "<th align=left>size (nm)</th><th align=left>strain (%)</th><th align=left>wt %</th>"
                   "<th align=left>B (Å²)</th><th align=left>support</th></tr>")
        for n, d in (r.get("phases") or {}).items():
            a, c = d.get("a") or [None, None], d.get("c") or [None, None]
            cs = _pm(c[0], c[1]) if (c[0] is not None and a[0] is not None and abs(c[0] - a[0]) > 1e-9) else ""
            size = _pm(d.get("size_nm"), d.get("size_esd"), "{:.1f}") if d.get("size_nm") else "—"
            if d.get("size_z") is not None:
                size += f" ({d['size_z']:.1f}σ)"
            strain = _pm(d.get("strain_pct"), d.get("strain_esd"), "{:.3f}") if d.get("strain_pct") is not None else "—"
            if d.get("strain_z") is not None:
                strain += f" ({d['strain_z']:.1f}σ)"
            sup = f"{d['support']:.0f}σ" if d.get("support") is not None else ""
            wf = d.get("wf")
            wft = _pm(100 * wf[0], 100 * wf[1] if wf[1] else None, "{:.1f}") if wf else "—"
            bt = ", ".join(_pm(v, e_, "{:.2f}") for v, e_ in (d.get("biso") or [])) or "—"
            col = "#c00" if d.get("flags") else "#000"
            out.append(f"<tr style='color:{col}'><td><b>{e(n)}</b></td><td>{_pm(a[0], a[1])}</td><td>{cs}</td>"
                       f"<td>{size}</td><td>{strain}</td><td>{wft}</td><td>{bt}</td><td>{sup}</td></tr>")
            if d.get("texture"):
                out.append("<tr><td></td><td colspan=7><small>texture " + ", ".join(
                    f"{e(k)} {_pm(v, e_, '{:+.3f}')}" for k, (v, e_) in d["texture"].items()) + "</small></td></tr>")
            for fl in d.get("flags") or []:
                out.append(f"<tr style='color:#c00'><td></td><td colspan=7>{e(fl)}</td></tr>")
        out.append("</table>")
        # model comparison
        cands = r.get("candidates") or []
        if len(cands) > 1:
            out.append("<h4>Models compared (size × strain)</h4><table cellspacing=0 cellpadding=2>"
                       "<tr><th align=left>size</th><th align=left>strain</th><th align=left>Rwp</th>"
                       "<th align=left>ΔBIC</th></tr>")
            for c in cands:
                b = "font-weight:700" if c.get("chosen") else ""
                rw = f"{c['rwp']:.4f}" if c.get("rwp") is not None else e(c.get("error") or "failed")
                db = f"{c['dbic']:.1f}" if c.get("dbic") is not None else ""
                out.append(f"<tr style='{b}'><td>{'fit' if c['size'] else 'off'}</td>"
                           f"<td>{'fit' if c['strain'] else 'off'}</td><td>{rw}</td><td>{db}"
                           f"{' ← chosen' if c.get('chosen') else ''}</td></tr>")
            out.append("</table><small>ΔBIC on effective points (N/f², f = esd inflation). "
                       "ΔBIC &gt; 10: clearly worse.</small>")
        out.append(f"<p><b>Model choice:</b> {e(r.get('choice') or '')}<br>"
                   f"<b>Background:</b> {e(r.get('background_note') or '')}</p>")
        opts = r.get("options") or {}
        if opts:
            out.append("<p><b>Options:</b> " + ", ".join(f"{k} {e(str(v))}" for k, v in opts.items()) + "</p>")
        st = r.get("stats") or {}
        if st:
            keys = (("rwp", "Rwp", "{:.4f}"), ("rexp", "Rexp", "{:.4f}"), ("gof", "GoF", "{:.2f}"),
                    ("dw", "Durbin–Watson", "{:.3f}"), ("esd_inflation", "esd inflation", "{:.2f}"),
                    ("n_points", "points", "{}"), ("n_free", "free parameters", "{}"), ("bg_terms", "background terms", "{}"),
                    ("off_share", "χ² share between peaks", "{:.2f}"), ("zero", "zero shift (°2θ)", "{:+.4f}"))
            out.append("<h4>Statistics (never alone)</h4><table cellspacing=0 cellpadding=1>")
            for k, lab, fmt in keys:
                if st.get(k) is not None:
                    try:
                        out.append(f"<tr><td>{lab}</td><td>{fmt.format(st[k])}</td></tr>")
                    except (TypeError, ValueError):
                        pass
            out.append("</table>")
        if r.get("suggestions"):
            out.append("<h4>rietx suggests</h4><ul>" + "".join(f"<li>{e(s)}</li>" for s in r["suggestions"]) + "</ul>")
        if r.get("summary"):
            out.append("<h4>rietx reading</h4><pre style='font-size:8pt'>" + e(r["summary"]) + "</pre>")
        return "".join(out)
