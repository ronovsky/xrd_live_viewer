"""Display-side processing: NaN filling, SNIP background, normalisation."""
from __future__ import annotations

import numpy as np

BG_MODES = ("none", "SNIP (subtract)")
NORMS = (
    "none",
    "÷ frame median",
    "÷ peak height in q range",
    "÷ peak area in q range",
)
N_NONE, N_MEDIAN, N_PEAK, N_AREA = range(4)


def peak_measure(q: np.ndarray, Y: np.ndarray, q0: float, q1: float, kind: int = N_PEAK,
                 baseline: bool = True) -> np.ndarray:
    """Height (N_PEAK) or area (N_AREA) of the peak in q0…q1 for each row of Y (nf, nq) or (nq,).

    baseline=True subtracts a straight line through the ends of the range (mean of a few points at
    each end), so a drifting background does not count. Rows without data give NaN.
    """
    Y2 = np.atleast_2d(np.asarray(Y, float))
    a, b = min(q0, q1), max(q0, q1)
    m = (q >= a) & (q <= b)
    if m.sum() < 3:
        out = np.full(Y2.shape[0], np.nan)
        return out[0] if np.ndim(Y) == 1 else out
    x = q[m]
    seg = Y2[:, m]
    if baseline:
        k = max(1, min(3, len(x) // 5))
        xa, xb = x[:k].mean(), x[-k:].mean()
        ya, yb = np.nanmean(seg[:, :k], axis=1), np.nanmean(seg[:, -k:], axis=1)
        seg = seg - (ya[:, None] + (yb - ya)[:, None] * (x - xa) / (xb - xa))
    with np.errstate(all="ignore"):
        if kind == N_AREA:
            v = np.trapezoid(np.nan_to_num(seg), x, axis=1) if hasattr(np, "trapezoid") \
                else np.trapz(np.nan_to_num(seg), x, axis=1)
            v[~np.isfinite(seg).any(axis=1)] = np.nan
        else:
            v = np.full(seg.shape[0], np.nan)
            ok = np.isfinite(seg).any(axis=1)
            v[ok] = np.nanmax(seg[ok], axis=1)
    return v[0] if np.ndim(Y) == 1 else v


def norm_factors(q, F, Y, norm: int, q_range=(0.0, 0.0), baseline=True):
    """Per-row divisors for normalization, or None for no normalization.

    F: gap-filled raw rows (median); Y: rows before normalization (raw or background-subtracted,
    for the peak). Rows whose peak is missing (≤ 0) get NaN, so they are shown as gaps.
    """
    if norm == N_MEDIAN:
        f = np.nanmedian(np.atleast_2d(F), axis=1)
        f[~(f > 0)] = 1.0
        return f
    if norm in (N_PEAK, N_AREA):
        f = np.atleast_1d(peak_measure(q, np.atleast_2d(Y), q_range[0], q_range[1], norm, baseline))
        f[~(f > 0)] = np.nan
        return f
    return None


def fill_nan(I: np.ndarray) -> np.ndarray:
    """Linearly interpolate NaNs along q for each frame (masked detector bins)."""
    I = np.array(I, dtype=np.float64, copy=True)
    x = np.arange(I.shape[-1])
    for row in np.atleast_2d(I):
        bad = ~np.isfinite(row)
        if bad.any() and (~bad).sum() >= 2:
            row[bad] = np.interp(x[bad], x[~bad], row[~bad])
        elif bad.all():
            row[:] = 0.0
    return I


def snip(I: np.ndarray, window_pts: int) -> np.ndarray:
    """SNIP background (Morhac 1997) with the LLS transform, vectorised over frames.

    I: (nf, nq) or (nq,) array without NaNs. window_pts: half-width in points.
    """
    single = I.ndim == 1
    y = np.atleast_2d(np.clip(I, 0, None)).astype(np.float64)
    v = np.log(np.log(np.sqrt(y + 1.0) + 1.0) + 1.0)
    n = v.shape[1]
    m = int(max(1, min(window_pts, (n - 1) // 2)))
    for p in range(1, m + 1):
        mid = 0.5 * (v[:, : n - 2 * p] + v[:, 2 * p:])
        np.minimum(v[:, p: n - p], mid, out=v[:, p: n - p])
    bg = (np.exp(np.exp(v) - 1.0) - 1.0) ** 2 - 1.0
    return bg[0] if single else bg


def window_points(q: np.ndarray, window_q: float) -> int:
    dq = float(np.median(np.diff(q)))
    return max(1, int(round(window_q / dq)))


def positive_floor(P: np.ndarray) -> float:
    """Small positive value used to clip before log10."""
    pos = P[np.isfinite(P) & (P > 0)]
    if pos.size == 0:
        return 1e-12
    return float(np.percentile(pos, 0.5))
