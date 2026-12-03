"""Display-side processing: NaN filling, SNIP background, normalisation."""
from __future__ import annotations

import numpy as np

MODES = (
    "Raw",
    "Normalized (÷ frame median)",
    "Background-subtracted (SNIP)",
    "Bg-subtracted + normalized",
)
RAW, NORM, BGSUB, BGSUB_NORM = range(4)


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
