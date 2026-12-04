"""Single-peak fitting: a Gaussian on a straight background fixed by the ends of the q range.

The background is the line through (mean q, mean I) of the first `n_end` and the last `n_end`
points of the range, so noise in single end points does not tilt it. The Gaussian
A·exp(−(q−q0)²/(2s²)) is then fitted to I − background by Levenberg–Marquardt (numpy only).
Uncertainties come from the covariance matrix scaled by the reduced χ² (the data have no
reliable σ after averaging and gap filling), i.e. they reflect the scatter around the fit.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np

FWHM_K = 2.0 * np.sqrt(2.0 * np.log(2.0))   # FWHM = FWHM_K · s
SQRT_2PI = np.sqrt(2.0 * np.pi)


@dataclass
class PeakFit:
    ok: bool
    msg: str = ""
    center: float = np.nan
    d_center: float = np.nan
    fwhm: float = np.nan
    d_fwhm: float = np.nan
    amp: float = np.nan        # height of the Gaussian above the background
    d_amp: float = np.nan
    area: float = np.nan       # A · s · √(2π)
    d_area: float = np.nan
    slope: float = 0.0         # background: slope · q + offset
    offset: float = 0.0
    redchi: float = np.nan
    n: int = 0                 # points in the range
    q0: float = np.nan         # range used
    q1: float = np.nan

    def background(self, q):
        return self.slope * np.asarray(q, float) + self.offset

    def model(self, q):
        """Background + Gaussian (NaN outside the fitted range)."""
        q = np.asarray(q, float)
        y = self.background(q)
        if np.isfinite(self.amp) and np.isfinite(self.fwhm) and self.fwhm > 0:
            s = self.fwhm / FWHM_K
            y = y + self.amp * np.exp(-0.5 * ((q - self.center) / s) ** 2)
        return np.where((q >= self.q0) & (q <= self.q1), y, np.nan)


def endpoint_line(x: np.ndarray, y: np.ndarray, n_end: int) -> Tuple[float, float]:
    """(slope, offset) of the line through the means of the first and last n_end points."""
    k = int(max(1, min(n_end, len(x) // 2)))
    xa, xb = x[:k].mean(), x[-k:].mean()
    ya, yb = np.nanmean(y[:k]), np.nanmean(y[-k:])
    slope = (yb - ya) / (xb - xa) if xb != xa else 0.0
    return float(slope), float(ya - slope * xa)


def _gauss_jac(p, x):
    A, c, s = p
    u = (x - c) / s
    e = np.exp(-0.5 * u * u)
    g = A * e
    J = np.column_stack([e, g * u / s, g * u * u / s])
    return g, J


def _lm(x, y, p0, max_iter=200):
    p = np.array(p0, float)
    g, J = _gauss_jac(p, x)
    r = y - g
    rss = float(r @ r)
    lam = 1e-3
    for _ in range(max_iter):
        JTJ = J.T @ J
        grad = J.T @ r
        D = np.diag(np.diag(JTJ)) + 1e-12 * np.eye(3)
        try:
            step = np.linalg.solve(JTJ + lam * D, grad)
        except np.linalg.LinAlgError:
            break
        pn = p + step
        pn[2] = abs(pn[2])
        gn, Jn = _gauss_jac(pn, x)
        rn = y - gn
        rssn = float(rn @ rn)
        if np.isfinite(rssn) and rssn < rss:
            done = (rss - rssn) <= 1e-10 * rss and np.all(np.abs(step) <= 1e-8 * (np.abs(p) + 1e-12))
            p, g, J, r, rss = pn, gn, Jn, rn, rssn
            lam = max(lam / 10.0, 1e-12)
            if done:
                break
        else:
            lam *= 10.0
            if lam > 1e12:
                break
    return p, J, rss


def fit_gaussian(q, I, q0: float, q1: float, n_end: int = 5) -> PeakFit:
    """Fit one Gaussian on a linear background (from the range ends) in q0…q1."""
    a, b = (q0, q1) if q0 <= q1 else (q1, q0)
    q = np.asarray(q, float)
    I = np.asarray(I, float)
    m = (q >= a) & (q <= b) & np.isfinite(I)
    res = PeakFit(False, q0=a, q1=b, n=int(m.sum()))
    n_end = int(max(1, n_end))
    if m.sum() < 2 * n_end + 4:
        res.msg = f"too few points in the range ({int(m.sum())}; need ≥ {2 * n_end + 4})"
        return res
    x, y = q[m], I[m]
    res.slope, res.offset = endpoint_line(x, y, n_end)
    r = y - res.background(x)
    inner = r[n_end:-n_end]
    i = n_end + int(np.argmax(inner))
    A0 = float(r[i])
    if not A0 > 0:
        res.msg = "no peak above the background"
        return res
    dq = float(np.median(np.diff(x)))
    above = int((r > A0 / 2).sum())
    s0 = max(dq, above * dq / FWHM_K)
    with np.errstate(all="ignore"):
        p, J, rss = _lm(x, r, (A0, float(x[i]), s0))
    A, c, s = p
    dof = max(1, len(x) - 3)
    res.redchi = rss / dof
    try:
        cov = np.linalg.inv(J.T @ J) * res.redchi
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        cov, err = None, np.full(3, np.nan)
    res.amp, res.center, res.fwhm = float(A), float(c), float(FWHM_K * s)
    res.d_amp, res.d_center, res.d_fwhm = float(err[0]), float(err[1]), float(FWHM_K * err[2])
    res.area = float(A * s * SQRT_2PI)
    if cov is not None:
        gr = np.array([s, 0.0, A]) * SQRT_2PI
        res.d_area = float(np.sqrt(max(0.0, gr @ cov @ gr)))
    if not np.all(np.isfinite(p)) or s <= 0:
        res.msg = "fit failed"
    elif A <= 0:
        res.msg = "no peak (fit went below the background)"
    elif not (a <= c <= b):
        res.msg = "peak centre outside the range"
    elif res.fwhm > 2 * (b - a):
        res.msg = "peak wider than the range"
    elif res.fwhm < 3 * dq:
        res.msg = "peak narrower than 3 points (noise?)"
    elif not A > 3 * res.d_amp:
        res.msg = "no significant peak (amplitude < 3 × its error)"
    else:
        res.ok = True
        res.msg = "ok"
    return res
