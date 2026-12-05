"""Reference phases: reflection positions (q) and approximate relative intensities.

Intensities are computed kinematically from the structure in phases.json:

    I(q) ∝ Σ_{hkl at q} |F_hkl|² / q²

F uses Cromer–Mann atomic form factors and an isotropic B per atom. The 1/q²
factor is the Lorentz factor for an azimuthally averaged Debye–Scherrer ring at
small angles (high-energy X-rays); polarisation is ignored. These are *guide
sticks* for phase identification, not a refinement.

Phases can alternatively be given as a list of explicit sticks (d, I, hkl),
e.g. for poorly ordered materials such as turbostratic carbon.
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np

# International Tables Vol. C, Table 6.1.1.4: a1 b1 a2 b2 a3 b3 a4 b4 c
CROMER_MANN = {
    "H":  (0.489918, 20.6593, 0.262003, 7.74039, 0.196767, 49.5519, 0.049879, 2.20159, 0.001305),
    "C":  (2.31000, 20.8439, 1.02000, 10.2075, 1.58860, 0.568700, 0.865000, 51.6512, 0.215600),
    "O":  (3.04850, 13.2771, 2.28680, 5.70110, 1.54630, 0.323900, 0.867000, 32.9089, 0.250800),
    "F":  (3.53920, 10.2825, 2.64120, 4.29440, 1.51700, 0.261500, 1.02430, 26.1476, 0.277600),
    "K":  (8.21860, 12.7949, 7.43980, 0.774800, 1.05190, 213.187, 0.865900, 41.6841, 1.42280),
    "Ti": (9.75950, 7.85080, 7.35580, 0.500000, 1.69910, 35.6338, 1.90210, 116.105, 1.28070),
    "Ce": (21.1671, 2.81219, 19.7695, 0.226836, 11.8513, 17.6083, 3.33049, 127.113, 1.86264),
    "Ir": (27.3049, 1.60275, 16.7296, 8.86553, 15.6115, 0.417916, 5.83377, 24.3223, 11.4722),
    "Pt": (27.0059, 1.51293, 17.7639, 8.81174, 15.7131, 0.424593, 5.78370, 38.6103, 11.6883),
}

CENTERING = {
    "P": [(0, 0, 0)],
    "I": [(0, 0, 0), (0.5, 0.5, 0.5)],
    "F": [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)],
    "C": [(0, 0, 0), (0.5, 0.5, 0)],
    "A": [(0, 0, 0), (0, 0.5, 0.5)],
    "B": [(0, 0, 0), (0.5, 0, 0.5)],
}

DEFAULT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "phases.json")


def form_factor(el: str, s: np.ndarray) -> np.ndarray:
    c = CROMER_MANN[el]
    s2 = s * s
    return (c[0] * np.exp(-c[1] * s2) + c[2] * np.exp(-c[3] * s2)
            + c[4] * np.exp(-c[5] * s2) + c[6] * np.exp(-c[7] * s2) + c[8])


@dataclass
class Reflection:
    q: float
    d: float
    rel: float       # relative intensity, strongest = 100
    hkl: str


@dataclass
class Phase:
    name: str
    color: str
    enabled: bool
    description: str = ""
    reflections: List[Reflection] = field(default_factory=list)
    polymer: bool = False    # sticks-only or marked "polymer": weakly ordered (not a crystalline reference)

    @property
    def q(self) -> np.ndarray:
        return np.array([r.q for r in self.reflections])

    @property
    def rel(self) -> np.ndarray:
        return np.array([r.rel for r in self.reflections])


def reciprocal_metric(a, b, c, al, be, ga) -> np.ndarray:
    al, be, ga = np.deg2rad([al, be, ga])
    G = np.array([
        [a * a, a * b * np.cos(ga), a * c * np.cos(be)],
        [a * b * np.cos(ga), b * b, b * c * np.cos(al)],
        [a * c * np.cos(be), b * c * np.cos(al), c * c],
    ])
    return np.linalg.inv(G)


def expand_atoms(atoms, centering: str = "P"):
    """atoms: [[el, x, y, z, occ, B], ...] -> unique positions after centering."""
    out = []
    for el, x, y, z, *rest in atoms:
        occ = rest[0] if len(rest) > 0 else 1.0
        B = rest[1] if len(rest) > 1 else 0.5
        for t in CENTERING[centering.upper()]:
            p = np.mod(np.array([x, y, z], float) + t, 1.0)
            if not any(e == el and np.allclose(np.mod(p - pp + 0.5, 1) - 0.5, 0, atol=1e-4) for e, pp, _, _ in out):
                out.append((el, p, occ, B))
    return out


def _hkl_label(hkls: np.ndarray) -> str:
    def score(h):
        return (int(np.all(h >= 0)), int(h[0] >= h[1]), int(h[1] >= h[2]), *h)
    best = max(hkls, key=score)
    return "".join(str(int(v)) if v >= 0 else f"-{-int(v)}" for v in best) if max(abs(best)) < 10 \
        else " ".join(str(int(v)) for v in best)


def compute_reflections(cell, atoms, centering="P", qmax=20.0, qmin=0.2) -> List[Reflection]:
    a, b, c, al, be, ga = cell
    Gs = reciprocal_metric(a, b, c, al, be, ga)
    hmax = [int(np.ceil(qmax / (2 * np.pi) * x)) + 1 for x in (a, b, c)]
    rng = [np.arange(-m, m + 1) for m in hmax]
    H = np.stack(np.meshgrid(*rng, indexing="ij"), -1).reshape(-1, 3)
    H = H[np.any(H != 0, axis=1)]
    q = 2 * np.pi * np.sqrt(np.einsum("ni,ij,nj->n", H, Gs, H))
    keep = (q <= qmax) & (q >= qmin)
    H, q = H[keep], q[keep]
    s = q / (4 * np.pi)
    F = np.zeros(len(q), complex)
    for el, p, occ, B in expand_atoms(atoms, centering):
        F += occ * form_factor(el, s) * np.exp(-B * s * s) * np.exp(2j * np.pi * (H @ p))
    I = (np.abs(F) ** 2) / q ** 2
    # group symmetry-equivalent (and accidentally overlapping) reflections by q
    qr = np.round(q, 4)
    uq, inv = np.unique(qr, return_inverse=True)
    Isum = np.bincount(inv, weights=I)
    out = []
    Imax = Isum.max() if len(Isum) else 1.0
    for i, qq in enumerate(uq):
        if Isum[i] < 1e-6 * Imax:
            continue  # systematic absence
        members = H[inv == i]
        out.append(Reflection(float(qq), float(2 * np.pi / qq), float(Isum[i]), _hkl_label(members)))
    if out:
        m = max(r.rel for r in out)
        for r in out:
            r.rel = 100.0 * r.rel / m
    return out


def load_phases(path: Optional[str] = None, qmax: float = 20.0) -> List[Phase]:
    path = path or DEFAULT_PATH
    with open(path, "r", encoding="utf-8") as f:
        db = json.load(f)
    phases = []
    for p in db["phases"]:
        if "sticks" in p:
            refl = [Reflection(2 * np.pi / s["d"], s["d"], float(s.get("I", 100)), str(s.get("hkl", "")))
                    for s in p["sticks"] if 2 * np.pi / s["d"] <= qmax]
        else:
            cell = p["cell"]
            if len(cell) == 1:
                cell = [cell[0]] * 3 + [90, 90, 90]
            refl = compute_reflections(cell, p["atoms"], p.get("centering", "P"), qmax)
        phases.append(Phase(p["name"], p.get("color", "#444444"), bool(p.get("enabled", False)),
                            p.get("description", ""), refl, bool(p.get("polymer", "sticks" in p))))
    return phases
