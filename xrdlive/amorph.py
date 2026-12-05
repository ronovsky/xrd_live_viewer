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
    role: str = ""                 # sharp: "crystalline" / "sharp, unassigned" / ARTEFACT_ROLE; broad:
                                   # "crystalline (peak bases)", "nanocrystalline", "amorphous"
    base_role: str = ""            # role before artefact flags
    in_artefacts: float = 0.0      # share of the component's intensity inside flagged q intervals

    @property
    def best(self) -> Optional[Match]:
        return self.matches[0] if self.matches else None


ARTEFACT_ROLE = "likely artefact (mask / integration)"


@dataclass
class Artefact:
    """A q interval where the pattern likely carries a detector / mask / integration feature."""
    q0: float
    q1: float
    kind: str          # "frame-invariant" (1D), "masked gap", "coverage step", "attenuation step", "imprint"
    strength: float    # relative size (fraction of the local intensity, or of the coverage / share step)
    source: str        # "1D" or "2D"
    note: str = ""
    used: bool = True  # counts for the artefact share and the component roles (1D candidates only when
                       # a 2D flag confirms them)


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
    base_shares: Dict[str, np.ndarray] = field(default_factory=dict)   # before artefact flags
    artefacts: List[Artefact] = field(default_factory=list)
    raw_I: Optional[np.ndarray] = field(default=None, repr=False)
    ripple: Optional[np.ndarray] = field(default=None, repr=False)      # 2D imprint ripple on q (relative)
    artefact_parts: Optional[np.ndarray] = field(default=None, repr=False)  # (nf, nq) sharp intensity taken as artefact

    def set_2d_artefacts(self, flags2d: Sequence[Artefact], ripple: Optional[np.ndarray] = None) -> None:
        """Combine with the 2D flags and imprint ripple of a detector check (confirming 1D candidates
        where a 2D event or a strong imprint feature overlaps them) and re-apply."""
        own = [a for a in self.artefacts if a.source == "1D"]
        confirm(own, flags2d)
        self.ripple = ripple
        apply_artefacts(self, own + list(flags2d))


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
    for c in comps:
        c.base_role = c.role
    labels, dom = classify(shares, margin)
    res = ScanResult(q, parts, fr, tot, shares, labels, dom, comps, resid,
                     dict(windows=tuple(windows), q_range=tuple(q_range), k_sharp=k_sharp, k_broad=k_broad,
                          q_max=q_max, margin=margin, nano_score=nano_score),
                     {k: v.copy() for k, v in shares.items()}, [])
    res.raw_I = I
    apply_artefacts(res, masked_bins(q, I) + invariant_features(q, parts))
    return res


# ------------------------------------------------------------------ artefacts
def intervals(q: np.ndarray, flag: np.ndarray, min_pts: int = 2, pad: float = 0.0, join: float = 0.0):
    """[(q0, q1, i0, i1)] runs of True in flag (at least min_pts points), padded and joined."""
    runs = []
    f = np.concatenate([[False], np.asarray(flag, bool), [False]])
    d = np.flatnonzero(np.diff(f.astype(int)))
    for a, b in zip(d[::2], d[1::2]):
        if b - a >= min_pts:
            runs.append([float(q[a]) - pad, float(q[b - 1]) + pad, a, b])
    out = []
    for r in runs:
        if out and r[0] - out[-1][1] <= join:
            out[-1][1], out[-1][3] = r[1], r[3]
        else:
            out.append(r)
    return [tuple(r) for r in out]


def masked_bins(q, I, min_frac: float = 0.5) -> List[Artefact]:
    """Bins empty (NaN / ≤ 0 written by pyFAI) in at least min_frac of the frames: masked gaps, certain."""
    I = np.atleast_2d(np.asarray(I, float))
    empty = ~(np.isfinite(I) & (I > 0))
    frac = empty.mean(axis=0)
    out = []
    for q0, q1, a, b in intervals(q, frac >= min_frac, 1, pad=0.5 * float(np.median(np.diff(q))), join=0.01):
        out.append(Artefact(q0, q1, "masked gap", float(frac[a:b].max()), "1D", "no pixels in these bins"))
    return out


def confirm(arts: Sequence[Artefact], by: Sequence[Artefact], tol: float = 0.01) -> None:
    """Mark 1D frame-invariant candidates as used where a 2D flag overlaps them (within tol)."""
    for a in arts:
        if a.kind == "frame-invariant":
            hit = [b for b in by if b.q0 - tol <= a.q1 and a.q0 <= b.q1 + tol]
            a.used = bool(hit)
            a.note = ("confirmed by 2D: " + ", ".join(sorted({b.kind for b in hit}))) if hit else \
                "same share in every frame: detector, or scatter present at every position (cell)"


def invariant_features(q, parts, min_rel: float = 0.05, max_spread: float = 0.25, min_frames: int = 5) -> List[Artefact]:
    """Sharp features that are the same fraction of the pattern in every frame (1D test).

    A sample feature changes along a scan (layers come and go); a detector-fixed one (a mask edge, a
    module gap, the Soller honeycomb crossing the ring, a flat-field error) multiplies every frame the
    same way, so sharp / I is the same in all frames. Flagged: median over frames of sharp / I ≥ min_rel
    and its spread (MAD) ≤ max_spread × median. Needs ≥ min_frames frames.
    """
    X, S = np.atleast_2d(parts["total"]), np.atleast_2d(parts["sharp"])
    if X.shape[0] < min_frames:
        return []
    with np.errstate(all="ignore"):
        r = np.clip(S, 0, None) / X
    med = np.nanmedian(r, axis=0)
    mad = np.nanmedian(np.abs(r - med), axis=0)
    flag = (med >= min_rel) & (mad <= max_spread * med)
    out = []
    for q0, q1, a, b in intervals(q, flag, 2, pad=0.5 * float(np.median(np.diff(q))), join=0.02):
        out.append(Artefact(q0, q1, "frame-invariant", float(np.nanmax(med[a:b])), "1D",
                            "same share in every frame: detector, or scatter present at every position (cell)",
                            used=False))
    return out


def apply_artefacts(res: ScanResult, artefacts: Sequence[Artefact], min_inside: float = 0.5) -> None:
    """Attach artefact intervals: an "artefact" share (the sharp part inside them, taken out of
    crystalline), sharp components mostly inside them and not confidently named → ARTEFACT_ROLE,
    and the classes again. Replaces earlier artefacts."""
    q = res.q
    res.artefacts = sorted(artefacts, key=lambda a: a.q0)
    inside = np.zeros(q.size, bool)
    for a in res.artefacts:
        if a.used:
            inside |= (q >= a.q0) & (q <= a.q1)
    qa, qb = res.settings.get("q_range", DEFAULT_QRANGE)
    m = (q >= qa) & (q <= qb)
    S = np.clip(res.parts["sharp"], 0, None)
    A = S * inside
    if res.ripple is not None and np.any(res.ripple):
        # ripple predicted for each frame: its baseline (I − sharp) × the imprint's positive ripple; the
        # sharp intensity it explains is artefact (outside the flagged intervals, already counted)
        P = np.clip(res.parts["total"] - S, 0, None) * np.clip(res.ripple, 0, None)[None, :]
        A = np.where(inside, S, np.minimum(S, P))
    res.artefact_parts = A
    art = _integ(q, A, m) / res.total
    sh = {k: v.copy() for k, v in res.base_shares.items()}
    sh["crystalline"] = np.clip(sh["crystalline"] - art, 0, None)
    sh["artefact"] = art
    res.shares = sh
    # per q: share of the sharp intensity (summed over frames) that is artefact
    tmpl = A.sum(axis=0) / np.maximum(S.sum(axis=0), 1e-30) if A.any() else np.zeros(q.size)
    for c in res.components:
        c.role = c.base_role
        tot = float(np.sum(c.H[m]))
        c.in_artefacts = float(np.sum((c.H * np.clip(tmpl, 0, 1))[m]) / tot) if tot > 0 else 0.0
        if c.kind == "sharp" and c.base_role != "crystalline" and c.in_artefacts >= min_inside:
            c.role = ARTEFACT_ROLE
    res.labels, res.dominance = classify(sh, res.settings.get("margin", 0.15))

