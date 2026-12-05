"""Amorphous / nanocrystalline / crystalline character of the frames of a scan (1D, numpy only).

Two independent ideas:

1. **Width split (per frame).** Nested SNIP backgrounds with growing windows sort every point of a
   pattern by how broad the feature under it is:

       sharp  = I  - B1    narrower than ~w1   crystalline Bragg peaks
       nano   = B1 - B2    between w1 and w2   nanocrystalline peaks (Scherrer: 3 nm Pt ≈ 0.19 Å⁻¹ FWHM)
       halo   = B2 - B3    between w2 and w3   amorphous halos (ionomer, carbon, water, polymers)
       smooth = B3         broader still       Compton, air and cell scatter, slopes

   SNIP knows nothing about phases. It clips the top of any strongly curved broad feature, so the
   first background is taken on the pattern divided by a heavily smoothed copy of itself (nearly flat),
   then multiplied back: a big halo is no longer shaved into "sharp".

2. **Grouping (across the scan).** Non-negative matrix factorisation X ≈ W·H of the sharp part and of
   the broad (nano + halo) part. Points that rise and fall together along the scan (a depth profile)
   end up in the same component H_k; W[:, k] is its profile. Phases that always occur together in the
   same layer come out as one component.

Components are compared with the stick phases (Pearson correlation of square roots, best over a q
stretch for parallax / displacement and over the peak width); broad components also report the
positions of their maxima, since amorphous halos have no sticks.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .processing import fill_nan, snip

PARTS = ("sharp", "nano", "halo", "smooth")
PART_LABELS = {"sharp": "sharp (Bragg)", "nano": "medium (nano peaks / narrow halos)",
               "halo": "broad (halos)", "smooth": "background"}
CLASSES = ("crystalline", "nanocrystalline", "amorphous")   # dominant of sharp / nano / halo
DEFAULT_WINDOWS = (0.035, 0.2, 1.5)    # SNIP half-windows (Å⁻¹) between the four parts
DEFAULT_QRANGE = (0.5, 12.0)
FLAT_SMOOTH_Q = 0.12                  # σ (Å⁻¹) of the smoothing used to flatten before the first SNIP
NANO_SCORE = 0.7                      # broad component matching a crystalline phase (q 2–10) this well → nano


# ------------------------------------------------------------------ width split
def gauss_smooth(X: np.ndarray, sig_pts: float) -> np.ndarray:
    """Gaussian smoothing along the last axis (edges padded with the end values)."""
    X2 = np.atleast_2d(np.asarray(X, float))
    sig_pts = max(float(sig_pts), 0.5)
    h = int(np.ceil(4 * sig_pts))
    k = np.exp(-0.5 * (np.arange(-h, h + 1) / sig_pts) ** 2)
    k /= k.sum()
    Xp = np.pad(X2, ((0, 0), (h, h)), mode="edge")
    out = np.array([np.convolve(r, k, mode="valid") for r in Xp])
    return out if np.ndim(X) == 2 else out[0]


def window_pts(q: np.ndarray, w: float) -> int:
    return max(1, int(round(w / float(np.median(np.diff(q))))))


def width_split(q: np.ndarray, I: np.ndarray, windows: Sequence[float] = DEFAULT_WINDOWS) -> Dict[str, np.ndarray]:
    """Split frames (nf, nq) or one frame (nq,) into sharp / nano / halo / smooth (+ "total").

    NaNs (masked bins) are interpolated first. sharp + nano + halo + smooth == total.
    """
    single = np.ndim(I) == 1
    X = fill_nan(np.atleast_2d(I))
    w1, w2, w3 = sorted(float(w) for w in windows)
    p1, p2, p3 = window_pts(q, w1), window_pts(q, w2), window_pts(q, w3)
    G = np.clip(gauss_smooth(X, window_pts(q, FLAT_SMOOTH_Q)), 1e-12, None)
    pos = X > 0
    Xr = np.where(pos, X, 0.0) / G
    B1 = np.minimum(snip(Xr, p1) * G, X)
    B1 = np.where(pos, B1, X)
    B2 = np.minimum(snip(B1, p2), B1)
    B3 = np.minimum(snip(B2, p3), B2)
    out = {"sharp": X - B1, "nano": B1 - B2, "halo": B2 - B3, "smooth": B3, "total": X}
    return {k: v[0] for k, v in out.items()} if single else out


def _integ(q, Y, m):
    x = q[m]
    Y = np.atleast_2d(Y)[:, m]
    return np.trapezoid(Y, x, axis=1) if hasattr(np, "trapezoid") else np.trapz(Y, x, axis=1)


def fractions(q: np.ndarray, parts: Dict[str, np.ndarray], q_range=DEFAULT_QRANGE) -> Tuple[Dict[str, np.ndarray], np.ndarray]:
    """Share of the integrated intensity in q_range that falls in each part, per frame; and the total."""
    m = (q >= q_range[0]) & (q <= q_range[1])
    if m.sum() < 3:
        raise ValueError("q range has fewer than 3 points")
    tot = _integ(q, parts["total"], m)
    with np.errstate(all="ignore"):
        fr = {k: _integ(q, np.clip(parts[k], 0, None), m) / tot for k in PARTS}
    return fr, tot


def classify(shares: Dict[str, np.ndarray], margin: float = 0.15) -> Tuple[List[str], np.ndarray]:
    """Qualitative flag per frame: the dominant of the CLASSES shares (crystalline, nanocrystalline,
    amorphous; the smooth background is left out).

    Returns (labels, dominance): dominance is the dominant class's share of the three. When the top
    two are within `margin` of each other the frame is "mixed: a + b" (dominant first).
    """
    S = np.vstack([np.asarray(shares[c], float) for c in CLASSES])
    with np.errstate(all="ignore"):
        S = S / S.sum(axis=0, keepdims=True)
    labels, dom = [], np.full(S.shape[1], np.nan)
    for j in range(S.shape[1]):
        col = S[:, j]
        if not np.all(np.isfinite(col)):
            labels.append("?")
            continue
        o = np.argsort(col)[::-1]
        dom[j] = col[o[0]]
        if col[o[0]] - col[o[1]] < margin:
            labels.append(f"mixed: {CLASSES[o[0]]} + {CLASSES[o[1]]}")
        else:
            labels.append(CLASSES[o[0]])
    return labels, dom


def width_shares(fr: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """Classes from the width split alone (medium widths counted as nanocrystalline)."""
    return {"crystalline": fr["sharp"], "nanocrystalline": fr["nano"], "amorphous": fr["halo"]}


# ------------------------------------------------------------------ NMF
def nmf(X: np.ndarray, k: int, n_iter: int = 2000, tol: float = 1e-6, eps: float = 1e-12):
    """X (nf, nq) ≥ 0 ≈ W (nf, k) · H (k, nq), Lee–Seung multiplicative updates (Frobenius).

    Deterministic start from the absolute singular vectors (NNDSVD-like). Each row of H is scaled to a
    maximum of 1, so W carries the amount. Components are ordered by where their profile peaks.
    Returns (W, H, relative residual ‖X − WH‖ / ‖X‖).
    """
    X = np.clip(np.nan_to_num(np.asarray(X, float)), 0, None)
    nf = X.shape[0]
    k = int(max(1, min(k, nf, X.shape[1])))
    scale = X.max() or 1.0
    Xs = X / scale
    U, S, Vt = np.linalg.svd(Xs, full_matrices=False)
    W = np.abs(U[:, :k]) * np.sqrt(S[:k]) + 1e-3 * Xs.mean() + eps
    H = np.abs(Vt[:k]) * np.sqrt(S[:k])[:, None] + 1e-3 * Xs.mean() + eps
    nx = np.linalg.norm(Xs) or 1.0
    last = np.inf
    for it in range(n_iter):
        H *= (W.T @ Xs) / (W.T @ W @ H + eps)
        W *= (Xs @ H.T) / (W @ (H @ H.T) + eps)
        if it % 50 == 49:
            r = np.linalg.norm(Xs - W @ H) / nx
            if last - r < tol * max(r, eps):
                break
            last = r
    resid = float(np.linalg.norm(Xs - W @ H) / nx)
    s = H.max(axis=1) + eps
    H = H / s[:, None]
    W = W * s[None, :] * scale
    order = np.argsort(np.argmax(W, axis=0), kind="stable")
    return W[:, order], H[order], resid


# ------------------------------------------------------------------ naming
def stick_curve(q: np.ndarray, sq: np.ndarray, si: np.ndarray, sigma: float) -> np.ndarray:
    """Sticks (positions sq, intensities si) broadened by Gaussians of σ, on the grid q (any spacing)."""
    q = np.asarray(q, float)
    lo, hi = q.min() - 6 * sigma, q.max() + 6 * sigma
    keep = (sq > lo) & (sq < hi)
    if not keep.any():
        return np.zeros_like(q)
    step = min(sigma / 4, float(np.min(np.diff(q))) if q.size > 1 else sigma / 4)
    grid = np.arange(lo, hi + step, step)
    h = np.zeros(grid.size)
    pos = (sq[keep] - lo) / step
    i0 = np.clip(np.floor(pos).astype(int), 0, grid.size - 2)
    fr = pos - i0
    np.add.at(h, i0, si[keep] * (1 - fr))
    np.add.at(h, i0 + 1, si[keep] * fr)
    hw = int(np.ceil(5 * sigma / step))
    k = np.exp(-0.5 * (np.arange(-hw, hw + 1) * step / sigma) ** 2)
    return np.interp(q, grid, np.convolve(h, k, mode="same"))


@dataclass
class Match:
    name: str
    score: float      # Pearson correlation (−1 … 1)
    stretch: float    # q scale applied to the sticks
    sigma: float      # Gaussian σ of the sticks (Å⁻¹)
    polymer: bool = False


def match_phases(q, comp, phases, q_range=(1.0, 10.0), stretch=np.linspace(0.97, 1.03, 61),
                 sigmas=(0.012,), top: int = 3) -> List[Match]:
    """Best stick phases for one component (sorted best first).

    Pearson rather than cosine: phases with dense sticks (big cells) broadened into a near-continuum
    would otherwise match any positive curve. A stretch s moves every stick to s·q: the broadened stick
    curve is computed once on a fine grid and read at q / s (σ changes by < 3 %, ignored).
    """
    q = np.asarray(q, float)
    m = (q >= q_range[0]) & (q <= q_range[1])
    if m.sum() < 10:
        return []
    x = q[m]
    c = np.sqrt(np.clip(comp[m], 0, None))
    c = c - c.mean()
    nc = np.linalg.norm(c)
    if nc == 0:
        return []
    c /= nc
    st = np.asarray(stretch, float)
    X = x[None, :] / st[:, None]
    fine = np.linspace(X.min(), X.max(), max(4 * x.size, 2000))
    out = []
    for p in phases:
        sq, si = np.asarray(p.q, float), np.asarray(p.rel, float)
        if sq.size == 0:
            continue
        best = Match(p.name, -1.0, 1.0, float(sigmas[0]), bool(getattr(p, "polymer", False)))
        for sg in sigmas:
            C = stick_curve(fine, sq, si, sg)
            if not C.any():
                continue
            Y = np.sqrt(np.clip(np.interp(X.ravel(), fine, C).reshape(X.shape), 0, None))
            Y -= Y.mean(axis=1, keepdims=True)
            ny = np.linalg.norm(Y, axis=1)
            with np.errstate(all="ignore"):
                sc = np.where(ny > 0, (Y @ c) / ny, -1.0)
            j = int(np.argmax(sc))
            if sc[j] > best.score:
                best = Match(p.name, float(sc[j]), float(st[j]), float(sg), best.polymer)
        out.append(best)
    out.sort(key=lambda r: -r.score)
    return out[:top]


def maxima(q, y, q_range=(0.3, 8.0), min_rel=0.15, smooth_pts: float = 2.0) -> List[Tuple[float, float]]:
    """Positions and heights of the local maxima of a (smoothed) curve, strongest first."""
    m = (q >= q_range[0]) & (q <= q_range[1])
    if m.sum() < 5:
        return []
    x, v = q[m], gauss_smooth(y[m], smooth_pts)
    i = np.where((v[1:-1] > v[:-2]) & (v[1:-1] >= v[2:]))[0] + 1
    if i.size == 0:
        return []
    i = i[v[i] > min_rel * v.max()]
    # merge maxima closer than 0.05 Å⁻¹ (noise on one bump)
    keep: List[int] = []
    for j in sorted(i, key=lambda j: -v[j]):
        if all(abs(x[j] - x[k]) > 0.05 for k in keep):
            keep.append(j)
    return [(float(x[j]), float(v[j])) for j in keep]


# ------------------------------------------------------------------ whole scan
@dataclass
class Component:
    kind: str                      # "sharp" or "broad"
    H: np.ndarray                  # pattern (max 1)
    W: np.ndarray                  # amount per frame
    peak_frame: int
    matches: List[Match] = field(default_factory=list)
    maxima: List[Tuple[float, float]] = field(default_factory=list)
    crystal_like: bool = False     # broad: matches a crystalline (non-polymer) phase in q 2–10 (score ≥ NANO_SCORE)
    area: float = 0.0              # ∫H dq in the q range of the fractions
    crystal_match: Optional[Match] = None   # broad: best crystalline phase in q 2–10
    role: str = ""                 # sharp: "crystalline" / "sharp, unassigned"; broad: "crystalline (peak bases)",
                                   # "nanocrystalline", "amorphous"

    @property
    def best(self) -> Optional[Match]:
        return self.matches[0] if self.matches else None


@dataclass
class ScanResult:
    q: np.ndarray
    parts: Dict[str, np.ndarray]
    fractions: Dict[str, np.ndarray]
    total: np.ndarray
    shares: Dict[str, np.ndarray]     # crystalline / nanocrystalline / amorphous (share of ∫I)
    labels: List[str]
    dominance: np.ndarray
    components: List[Component]
    resid: Dict[str, float]
    settings: dict


def crystal_like(match: Optional[Match], min_score: float = NANO_SCORE) -> bool:
    """A broad component is crystal-like when its best crystalline (non-polymer) phase, matched in
    q 2–10 Å⁻¹ where amorphous halos are weak, scores at least `min_score`."""
    return match is not None and match.score >= min_score


def analyse(q, I, phases=(), windows=DEFAULT_WINDOWS, q_range=DEFAULT_QRANGE, k_sharp: int = 5,
            k_broad: int = 5, q_max: Optional[float] = 14.0, n_iter: int = 2000, margin: float = 0.15,
            nano_score: float = NANO_SCORE) -> ScanResult:
    """Width split, NMF of the sharp and broad parts, naming, and the per-frame classes.

    crystalline     = sharp part + broad components that are the bases of a sharp component's phase
    nanocrystalline = medium + broad parts × share of the broad NMF model from other crystal-like components
    amorphous       = medium + broad parts × the rest (halos, polymers, turbostratic carbon)
    Without broad components (one frame, k_broad = 0) the width classes are used directly.
    """
    q = np.asarray(q, float)
    I = np.atleast_2d(np.asarray(I, float))
    if q_max:
        keep = q <= q_max
        q, I = q[keep], I[:, keep]
    parts = width_split(q, I, windows)
    fr, tot = fractions(q, parts, q_range)
    comps: List[Component] = []
    resid = {}
    nf = I.shape[0]
    stretch = np.linspace(0.97, 1.03, 61)
    mq = (q >= q_range[0]) & (q <= q_range[1])
    allp = list(phases)
    crystalline = [p for p in allp if not getattr(p, "polymer", False)]
    sharp_names = set()
    broad_W, broad_role = [], []
    for kind, X, k in (("sharp", np.clip(parts["sharp"], 0, None), k_sharp),
                       ("broad", np.clip(parts["nano"] + parts["halo"], 0, None), k_broad)):
        if k <= 0 or nf < 2:
            continue
        W, H, r = nmf(X, min(k, nf), n_iter)
        resid[kind] = r
        for i in range(H.shape[0]):
            area = float(_integ(q, H[i][None, :], mq)[0])
            if kind == "sharp":
                mt = match_phases(q, H[i], allp, (1.0, min(10.0, q[-1])), stretch, (0.012,), top=4)
                mx = maxima(q, H[i], (0.3, min(8.0, q[-1])), 0.2, 1.0)[:6]
                named = bool(mt) and mt[0].score >= 0.6 and not mt[0].polymer
                # an unassigned sharp component can be the honeycomb ripple on a strong halo (detector check)
                c = Component(kind, H[i], W[:, i], int(np.argmax(W[:, i])), mt, mx, False, area, None,
                              "crystalline" if named else "sharp, unassigned")
                if named:
                    sharp_names.add(mt[0].name)
            else:
                mt = match_phases(q, H[i], allp, (1.5, min(10.0, q[-1])), stretch, (0.02, 0.04, 0.07, 0.1), top=4)
                cm = match_phases(q, H[i], crystalline, (2.0, min(10.0, q[-1])), stretch, (0.02, 0.04, 0.07, 0.1), top=1)
                cm = cm[0] if cm else None
                mx = maxima(q, H[i], (0.3, min(8.0, q[-1])), 0.15, 3.0)[:6]
                like = crystal_like(cm, nano_score)
                c = Component(kind, H[i], W[:, i], int(np.argmax(W[:, i])), mt, mx, like, area, cm, "")
                broad_W.append(W[:, i] * area)
            comps.append(c)
    for c in comps:
        if c.kind == "broad":
            if c.crystal_like and c.crystal_match.name in sharp_names:
                c.role = "crystalline (peak bases)"      # broad bases of the same phase's sharp peaks
            else:
                c.role = "nanocrystalline" if c.crystal_like else "amorphous"
            broad_role.append(c.role)
    broad = fr["nano"] + fr["halo"]
    if broad_W:
        Wa = np.vstack(broad_W)                       # (k, nf) contribution of each component
        tot_w = Wa.sum(axis=0)
        with np.errstate(all="ignore"):
            sh = {r: np.nan_to_num(Wa[np.array([x == r for x in broad_role])].sum(axis=0) / tot_w)
                  for r in ("crystalline (peak bases)", "nanocrystalline", "amorphous")}
        shares = {"crystalline": fr["sharp"] + broad * sh["crystalline (peak bases)"],
                  "nanocrystalline": broad * sh["nanocrystalline"], "amorphous": broad * sh["amorphous"]}
    else:
        shares = width_shares(fr)
    labels, dom = classify(shares, margin)
    return ScanResult(q, parts, fr, tot, shares, labels, dom, comps, resid,
                      dict(windows=tuple(windows), q_range=tuple(q_range), k_sharp=k_sharp, k_broad=k_broad,
                           q_max=q_max, margin=margin, nano_score=nano_score))
