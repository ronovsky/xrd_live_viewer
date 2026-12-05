"""Fast phase estimation with rietx (rietx.org): instrument calibration and Le Bail fits.

Optional: needs ``pip install -r requirements-refine.txt`` (rietx, Python >= 3.11).
The viewer works without it.

Instrument profiles
-------------------
The instrumental peak shape (TCHZ U, V, W, X, Y) and zero shift are refined on an integrated
line-position standard (CeO2 by default) with its certified lattice parameter held fixed, in
Le Bail mode, so intensity errors of the standard (grain statistics, absorption) cannot leak
into the widths.

Each calibration is saved as one JSON file in a profile folder (one folder per experiment),
together with what it is valid for: wavelength, mask, detector distance, and the time it was
measured (``valid_from``, the standard file's modification time; editable). A scan gets the
profile that matches its own header (same wavelength, mask and distance) and was measured
most recently before the scan. If no calibration matches, a built-in default (ID31, 80 keV,
725 mm, DT mask) is used and flagged.

Command line
------------
    python -m xrdlive.refine calibrate CEO2.xye [--standard CeO2] [--out DIR] [--plot]
    python -m xrdlive.refine profiles [--profiles DIR] [--for SCAN_OR_XYE]
    python -m xrdlive.refine lebail SCAN --frame N --phases Pt,Ir --q 4.3,5.6 [--median 7] [--plot]
"""
from __future__ import annotations

import argparse
import datetime as _dt
import contextlib
import json
import os
import sys
import tempfile
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import scanio

import importlib.util

# rietx is imported lazily (require_rietx): the viewer imports this module only to read and
# match instrument profiles, which must work without rietx and without its start-up cost.
rx = None
HAVE_RIETX = importlib.util.find_spec("rietx") is not None
RIETX_VERSION = ""
RIETX_ERROR = "" if HAVE_RIETX else "rietx not found"
RESULT_TAG = "XRDLIVE_RESULT "  # prefix of the result line printed by the `job` subcommand

PKG_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PROFILE_PATH = os.path.join(PKG_DIR, "default_instrument.json")
DEFAULT_PROFILE_DIR = os.path.join(os.path.dirname(PKG_DIR), "instrument_profiles")
PROFILE_FORMAT = 1

# certified line-position standards (cell held fixed during calibration)
STANDARDS = {
    "CeO2": dict(space_group="F m -3 m", a=5.411651, ref="NIST SRM 674b, a = 5.411651 Å",
                 asym=[["Ce", 0, 0, 0, 1, 0.3], ["O", 0.25, 0.25, 0.25, 1, 0.6]]),
    "LaB6": dict(space_group="P m -3 m", a=4.156826, ref="NIST SRM 660c, a = 4.156826 Å",
                 asym=[["La", 0, 0, 0, 1, 0.4], ["B", 0.1975, 0.5, 0.5, 1, 0.5]]),
    "Si": dict(space_group="F d -3 m :1", a=5.431144, ref="NIST SRM 640f, a = 5.431144 Å",
               asym=[["Si", 0, 0, 0, 1, 0.5]]),
}

WL_TOL = 2e-4      # relative wavelength tolerance for "same configuration"
DIST_TOL_M = 2e-3  # detector distance tolerance


def require_rietx():
    global rx, HAVE_RIETX, RIETX_VERSION, RIETX_ERROR
    if rx is not None:
        return
    try:
        import rietx
    except Exception as e:  # pragma: no cover - depends on the environment
        HAVE_RIETX, RIETX_ERROR = False, repr(e)
        raise RuntimeError("rietx is not installed in this Python (needs Python >= 3.11 and "
                           "'pip install -r requirements-refine.txt'). Import error: " + RIETX_ERROR)
    rx = rietx
    RIETX_VERSION = getattr(rx, "__version__", "?")


def engine_python() -> Optional[str]:
    """Python interpreter that can run rietx jobs: this one if it has rietx (one environment, made by
    install.bat since v0.23), else an older second environment .venv-refine. None if neither."""
    if HAVE_RIETX:
        return sys.executable
    root = os.path.dirname(PKG_DIR)
    for p in (os.path.join(root, ".venv-refine", "Scripts", "python.exe"),
              os.path.join(root, ".venv-refine", "bin", "python")):
        if os.path.isfile(p):
            return p
    return None


def refinable_phases(path: Optional[str] = None) -> List[str]:
    """Names of phases in phases.json that have a structure (space_group + asym)."""
    from .phases import DEFAULT_PATH
    with open(path or DEFAULT_PATH, encoding="utf-8") as f:
        return [p["name"] for p in json.load(f)["phases"] if "space_group" in p and "asym" in p]


def fwhm_deg(widths: dict, tth) -> np.ndarray:
    """Instrumental FWHM (degrees 2θ) from TCHZ U V W X Y (rietx: Γ_G² = U tan²θ + V tanθ + W,
    Γ_L = X/cosθ + Y tanθ), combined with Thompson–Cox–Hastings."""
    th = np.radians(np.asarray(tth, float) / 2)
    t, c = np.tan(th), np.cos(th)
    g = np.sqrt(np.clip(widths.get("u", 0) * t * t + widths.get("v", 0) * t + widths.get("w", 0), 0, None))
    lo = np.clip(widths.get("x", 0) / c + widths.get("y", 0) * t, 0, None)
    return (g ** 5 + 2.69269 * g ** 4 * lo + 2.42843 * g ** 3 * lo ** 2 + 4.47163 * g ** 2 * lo ** 3
            + 0.07842 * g * lo ** 4 + lo ** 5) ** 0.2


def fwhm_q(widths: dict, q, wl: float) -> np.ndarray:
    """Instrumental FWHM in Å⁻¹ at q (Å⁻¹)."""
    tth = q_to_tth(q, wl)
    return 2 * np.pi / wl * np.cos(np.radians(tth / 2)) * np.radians(fwhm_deg(widths, tth))


# --------------------------------------------------------------------------- conversions
def q_to_tth(q, wl):
    return np.degrees(2 * np.arcsin(np.clip(np.asarray(q) * wl / (4 * np.pi), -1, 1)))


def tth_to_q(tth, wl):
    return 4 * np.pi * np.sin(np.radians(np.asarray(tth) / 2)) / wl


def _iso(t: float) -> str:
    return _dt.datetime.fromtimestamp(t).isoformat(timespec="seconds")


def _from_iso(s: str) -> float:
    return _dt.datetime.fromisoformat(s).timestamp()


# --------------------------------------------------------------------------- structures
def cif_text(name: str, space_group: str, cell: Sequence[float], asym) -> str:
    a, b, c, al, be, ga = cell
    # CIF 1.1 block names are ASCII (α-Ti, δ-TiH2 failed); the phase keeps its real name after reading
    block = "".join(ch if (ch.isascii() and (ch.isalnum() or ch in "_-")) else "_" for ch in name) or "phase"
    t = (f"data_{block}\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n"
         f"_cell_angle_alpha {al}\n_cell_angle_beta {be}\n_cell_angle_gamma {ga}\n"
         f"_symmetry_space_group_name_H-M '{space_group}'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n"
         "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_B_iso_or_equiv\n")
    for i, (el, x, y, z, *rest) in enumerate(asym):
        occ = rest[0] if rest else 1.0
        B = rest[1] if len(rest) > 1 else 0.5
        t += f"{el}{i + 1} {el} {x} {y} {z} {occ} {B}\n"
    return t


def make_structure(entries: Sequence[dict]):
    """rietx Structure from phases.json entries (or STANDARDS-like dicts with name/space_group/cell/asym)."""
    require_rietx()
    phases = []
    with tempfile.TemporaryDirectory() as d:
        for e in entries:
            if "asym" not in e or "space_group" not in e:
                raise ValueError(f"phase {e.get('name')!r} has no space_group/asym: cannot be refined")
            cell = e["cell"] if len(e["cell"]) == 6 else [e["cell"][0]] * 3 + [90, 90, 90]
            p = os.path.join(d, "p.cif")
            with open(p, "w", encoding="utf-8") as f:
                f.write(cif_text(e["name"], e["space_group"], cell, e["asym"]))
            ph = rx.Structure.from_cif(p).phases[0]
            ph.name = e["name"]
            phases.append(ph)
    return rx.Structure(phases=phases)


def phase_entries(names: Sequence[str], path: Optional[str] = None) -> List[dict]:
    from .phases import DEFAULT_PATH
    with open(path or DEFAULT_PATH, encoding="utf-8") as f:
        db = {p["name"]: p for p in json.load(f)["phases"]}
    missing = [n for n in names if n not in db]
    if missing:
        raise KeyError(f"unknown phase(s) {missing}; known: {list(db)}")
    return [db[n] for n in names]


# --------------------------------------------------------------------------- patterns
def new_instrument(wl: float):
    """Debye–Scherrer instrument for pyFAI-integrated data.

    polarization = 1 (flat): pyFAI already corrected polarization. Anomalous dispersion is off:
    rietx's f'/f'' table stops at 70 keV (to be supplied as overrides later, see JOURNAL).
    """
    require_rietx()
    inst = rx.Instrument.debye_scherrer(wavelength=wl, polarization=1.0)
    inst.source.dispersion = None
    return inst


def make_pattern(q, I, sigma, wl, q_range=None, median: int = 0):
    """rietx PatternData on a 2θ axis (rietx reads only 2θ/TOF) from q-space arrays."""
    require_rietx()
    q = np.asarray(q, float)
    I = np.asarray(I, float).copy()
    s = np.asarray(sigma, float) if sigma is not None else np.sqrt(np.clip(I, 1, None))
    good = np.isfinite(I) & (I > 0)
    if median and median > 1:
        from scipy.ndimage import median_filter
        I[~good] = np.interp(np.flatnonzero(~good), np.flatnonzero(good), I[good])
        I = median_filter(I, int(median))
    m = good & np.isfinite(s) & (s > 0)
    if q_range:
        m &= (q >= q_range[0]) & (q <= q_range[1])
    return rx.PatternData(two_theta=q_to_tth(q[m], wl).tolist(), intensity=I[m].tolist(), sigma=s[m].tolist())


# --------------------------------------------------------------------------- profiles
@dataclass
class InstrumentProfile:
    name: str
    wavelength_A: float
    mask: str = ""
    distance_m: Optional[float] = None
    valid_from: str = ""
    standard: str = ""
    source_file: str = ""
    q_range: Tuple[float, float] = (0.0, 0.0)
    rwp: Optional[float] = None
    widths: dict = field(default_factory=dict)  # u v w x y zero (for display)
    notes: str = ""
    is_default: bool = False
    path: str = ""
    rietx: dict = field(default_factory=dict)   # rietx save_instrument_profile document

    @property
    def energy_keV(self) -> float:
        return 12.398419843320026 / self.wavelength_A

    @property
    def t_valid(self) -> float:
        try:
            return _from_iso(self.valid_from)
        except Exception:
            return 0.0

    def save(self, path: str):
        d = {k: v for k, v in self.__dict__.items() if k not in ("path", "is_default")}
        d = {"xrdlive_instrument_profile": PROFILE_FORMAT, **d}
        with open(path, "w", encoding="utf-8") as f:
            json.dump(d, f, indent=1)
        self.path = path

    @classmethod
    def load(cls, path: str, is_default: bool = False) -> "InstrumentProfile":
        with open(path, encoding="utf-8") as f:
            d = json.load(f)
        d.pop("xrdlive_instrument_profile", None)
        d["q_range"] = tuple(d.get("q_range", (0, 0)))
        known = {k: v for k, v in d.items() if k in cls.__dataclass_fields__}
        return cls(**known, is_default=is_default, path=path)

    def to_instrument(self, wl: Optional[float] = None):
        """rietx Instrument with this profile (wavelength replaced by `wl` if given)."""
        require_rietx()
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "inst.json")
            with open(p, "w", encoding="utf-8") as f:
                json.dump(self.rietx, f)
            inst = rx.load_instrument_profile(p)
        inst.source.dispersion = None
        if wl is not None:
            inst.source.lines[0].wavelength.value = float(wl)
        return inst

    def describe(self) -> str:
        w = self.widths
        return (f"{self.name}: λ {self.wavelength_A:.5f} Å ({self.energy_keV:.2f} keV), mask "
                f"{scanio.mask_basename(self.mask) or '?'}, D {self.distance_m * 1e3 if self.distance_m else float('nan'):.1f} mm, "
                f"valid from {self.valid_from or '?'}, {self.standard or ''} Rwp {self.rwp if self.rwp is not None else float('nan'):.3f}; "
                f"U {w.get('u', 0):.4g} V {w.get('v', 0):.4g} W {w.get('w', 0):.4g} X {w.get('x', 0):.4g} Y {w.get('y', 0):.4g} "
                f"zero {w.get('zero', 0):.4g}°" + (" [built-in default]" if self.is_default else ""))


def load_profiles(dirs: Sequence[str] = (DEFAULT_PROFILE_DIR,), include_default: bool = True) -> List[InstrumentProfile]:
    out = []
    for d in dirs:
        if not d or not os.path.isdir(d):
            continue
        for fn in sorted(os.listdir(d)):
            if fn.lower().endswith(".json"):
                try:
                    out.append(InstrumentProfile.load(os.path.join(d, fn)))
                except Exception:
                    continue
    if include_default and os.path.isfile(DEFAULT_PROFILE_PATH):
        out.append(InstrumentProfile.load(DEFAULT_PROFILE_PATH, is_default=True))
    return out


#: a calibration whose refinement failed (not CeO₂, wrong file, diverged) must never be chosen
#: automatically: Rwp above this, or a zero shift beyond CAL_ZERO_MAX (° 2θ)
CAL_RWP_MAX = 0.35
CAL_ZERO_MAX = 0.5


def calibration_problem(p: InstrumentProfile) -> str:
    """'' for a usable calibration, else why it failed (the built-in default is never 'failed')."""
    if p is None or p.is_default:
        return ""
    probs = []
    if p.rwp is not None and np.isfinite(p.rwp) and p.rwp > CAL_RWP_MAX:
        probs.append(f"Rwp {p.rwp:.2f} > {CAL_RWP_MAX:g}")
    z = (p.widths or {}).get("zero")
    if z is not None and np.isfinite(z) and abs(z) > CAL_ZERO_MAX:
        probs.append(f"zero shift {z:+.2f}° 2θ")
    return ("failed calibration (" + ", ".join(probs) + ")") if probs else ""


def mismatch(p: InstrumentProfile, meta: dict) -> List[str]:
    """Reasons why profile `p` does not match a pattern with header `meta` (empty = compatible).
    A failed calibration (calibration_problem) never matches."""
    why = []
    bad = calibration_problem(p)
    if bad:
        why.append(bad)
    wl = scanio.wavelength_A(meta)
    if wl and abs(wl - p.wavelength_A) / wl > WL_TOL:
        why.append(f"wavelength {p.wavelength_A:.5f} ≠ {wl:.5f} Å")
    mk = scanio.mask_basename(scanio.mask_from_meta(meta))
    if mk and p.mask and scanio.mask_basename(p.mask) != mk:
        why.append(f"mask {scanio.mask_basename(p.mask)} ≠ {mk}")
    dist = scanio.detector_distance_m(meta)
    if dist and p.distance_m and abs(dist - p.distance_m) > DIST_TOL_M:
        why.append(f"distance {p.distance_m * 1e3:.1f} ≠ {dist * 1e3:.1f} mm")
    return why


def select_profile(profiles: Sequence[InstrumentProfile], meta: dict, when: float) -> Tuple[Optional[InstrumentProfile], str]:
    """Pick the calibration for a pattern with header `meta` measured at time `when` (epoch s).

    Rule: among calibrations with the same wavelength, mask and distance, take the latest one
    measured before the pattern; if all were measured after it, the earliest; otherwise the
    built-in default (flagged with the mismatch).
    """
    real = [p for p in profiles if not p.is_default]
    ok = [p for p in real if not mismatch(p, meta)]
    # failed calibrations that would otherwise match: skipped, and said so
    failed = [p for p in real if calibration_problem(p)
              and all(r.startswith("failed calibration") for r in mismatch(p, meta))]
    skip = (f"; skipped {len(failed)} failed calibration(s): "
            + ", ".join(f"{p.name} ({calibration_problem(p)[20:-1]})" for p in failed)) if failed else ""
    if ok:
        before = [p for p in ok if p.t_valid <= when]
        if before:
            p = max(before, key=lambda p: p.t_valid)
            return p, f"calibration {p.name} (measured {p.valid_from}, before this pattern){skip}"
        p = min(ok, key=lambda p: p.t_valid)
        return p, f"calibration {p.name} (measured {p.valid_from}, AFTER this pattern: no earlier one matches){skip}"
    defaults = [p for p in profiles if p.is_default]
    if defaults:
        d = defaults[0]
        why = mismatch(d, meta)
        note = "built-in default" + (f" — does not match: {'; '.join(why)}; widths unreliable" if why else "")
        if real:
            note += f" (no calibration matches; e.g. {real[0].name}: {'; '.join(mismatch(real[0], meta))})"
        return d, note + skip
    return None, "no instrument profile available"


# --------------------------------------------------------------------------- calibration
@dataclass
class FitOutput:
    status: str
    rwp: float
    seconds: float
    q: np.ndarray
    y_obs: np.ndarray
    y_calc: np.ndarray
    y_bg: np.ndarray
    diagnostics: List[str]
    params: Dict[str, Tuple[float, Optional[float]]] = field(default_factory=dict)
    phases: Dict[str, dict] = field(default_factory=dict)
    profile_note: str = ""
    # Le Bail extras (empty for calibrations)
    phase_curves: Dict[str, np.ndarray] = field(default_factory=dict)
    ticks: Dict[str, dict] = field(default_factory=dict)
    stats: dict = field(default_factory=dict)
    summary: str = ""
    regions: List[dict] = field(default_factory=list)
    unmatched: List[dict] = field(default_factory=list)
    unmatched_calc: List[dict] = field(default_factory=list)
    diag_rows: List[dict] = field(default_factory=list)
    candidates: List[dict] = field(default_factory=list)
    choice: str = ""
    checks: List[Tuple[str, str]] = field(default_factory=list)
    background_note: str = ""
    rietx_verdict: str = ""
    suggestions: List[str] = field(default_factory=list)
    method: str = "lebail"
    fractions: Dict[str, tuple] = field(default_factory=dict)   # Rietveld: name -> (weight fraction, esd)
    edges: List[dict] = field(default_factory=list)              # background vs data at the range ends


def _diag_lines(r) -> List[str]:
    return [str(d).split("\n")[0] for d in (r.diagnostics or [])]


def _output(ref, r, wl, t0) -> FitOutput:
    x = np.asarray(r.two_theta, float)
    params = {}
    for row in ref.parameters():
        params[row.path] = (float(row.value), getattr(row, "esd", None))
    return FitOutput(r.status, float(r.statistics.rwp), time.time() - t0, tth_to_q(x, wl),
                     np.asarray(r.y_obs, float), np.asarray(r.y_calc, float), np.asarray(r.y_background, float),
                     _diag_lines(r), params)


def calibrate(path: str, standard: str = "CeO2", q_range=(1.5, 12.0), out_dir: str = DEFAULT_PROFILE_DIR,
              name: Optional[str] = None, a: Optional[float] = None,
              valid_from: Optional[str] = None) -> Tuple[InstrumentProfile, FitOutput]:
    """Refine the instrument profile on an integrated standard and save it to `out_dir`."""
    require_rietx()
    with open(path, "rb") as f:
        arr, meta = scanio.parse_xy_bytes(f.read())
    wl = scanio.wavelength_A(meta)
    if not wl:
        raise ValueError(f"{path}: no wavelength in the header")
    q = scanio._to_q(arr[:, 0], meta)
    sigma = arr[:, 2] if arr.shape[1] > 2 else None
    std = dict(STANDARDS[standard])
    acell = a or std["a"]
    st = make_structure([dict(name=standard, space_group=std["space_group"], cell=[acell] * 3 + [90, 90, 90],
                              asym=std["asym"])])
    data = make_pattern(q, arr[:, 1], sigma, wl, q_range)
    ref = rx.Refinement(st, new_instrument(wl), history=False)
    ref.hold("phases.*.cell.*")
    t0 = time.time()
    r = ref.fit(data, mode="lebail", plan="profile_only", telemetry=False)
    out = _output(ref, r, wl, t0)
    fi = ref.fitted_instrument
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "inst.json")
        rx.save_instrument_profile(fi, p)
        with open(p, encoding="utf-8") as f:
            rdoc = json.load(f)
    prof = {k: float(v["value"]) for k, v in fi.profile.model_dump().items() if isinstance(v, dict)}
    prof["zero"] = float(fi.zero_shift.value)
    # Gaussian width must stay positive over the calibrated range (U, V, W are strongly correlated
    # at the small angles of high-energy data, so negative U with positive V is possible)
    tth = q_to_tth(np.linspace(*q_range, 50), wl)
    tan = np.tan(np.radians(tth / 2))
    g2 = prof["u"] * tan ** 2 + prof["v"] * tan + prof["w"]
    notes = "" if np.all(g2 > 0) else "WARNING: Gaussian FWHM² ≤ 0 somewhere in the calibrated range"
    stem = os.path.splitext(os.path.basename(path))[0]
    ip = InstrumentProfile(
        name=name or f"{stem}_{standard}", wavelength_A=wl, mask=scanio.mask_from_meta(meta),
        distance_m=scanio.detector_distance_m(meta),
        valid_from=valid_from or _iso(os.path.getmtime(path)),
        standard=f"{standard} ({std['ref']}{'' if a is None else f'; a set to {a}'})", source_file=os.path.abspath(path),
        q_range=tuple(q_range), rwp=out.rwp, widths=prof, notes=notes, rietx=rdoc)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        ip.save(os.path.join(out_dir, ip.name + ".json"))
    return ip, out


# --------------------------------------------------------------------------- Le Bail
def size_nm_from_lor(lor_size_deg: float, wl: float) -> Optional[float]:
    """Scherrer size (K = 0.9) from rietx lor_size (FWHM coefficient of 1/cosθ, degrees 2θ)."""
    if not lor_size_deg or lor_size_deg <= 0:
        return None
    return 0.9 * wl / np.radians(lor_size_deg) / 10.0


#: fit options of the Le Bail job. Terms: "fit" (refined), "fix" (held at the start value: size and
#: strain then add no broadening), "auto" (fitted with and without; kept only if it lowers the BIC
#: and is > 3 esd, the contract's rule 4). Background: "auto" = rietx's own Chebyshev order choice
#: (BIC on the channels between peaks + Durbin–Watson stop), or a number of Chebyshev terms.
#: method: "lebail" (free intensity per reflection: cells and widths only) or "rietveld" (intensities
#: from the structure: also weight fractions; B factors and texture as chosen).
FIT_DEFAULTS = dict(method="lebail", cell="fit", size="auto", strain="auto", zero="fix", bg="auto", bg_terms=8,
                    seed_bg=True, biso="fix", texture="none")
#: Le Bail: reflections generated only up to this far (Å⁻¹) beyond the fitted q range. rietx uses
#: 0.5° 2θ, sized for lab data; at 120 keV that is ≈ 0.5 Å⁻¹ (≈ 25 peak widths), so reflections with
#: only a tail in the range get free Le Bail intensities and trade with the background at the end of
#: the range (the background "dives" there). Rietveld keeps rietx's margin: there those intensities
#: are fixed by the structure.
LEBAIL_MARGIN_Q = 0.05
STRAIN_MAX = 0.02     # microstrain bound (Δd/d): beyond it the "phase" is a broad hump standing in for background
EDGE_FLOOR = 0.7      # background at a range end below 70 % of the local data floor = it dives there
SIGNIF = 3.0          # a refined term must be > SIGNIF esd to be called measured
RWP_IMMATURE = 0.35   # rietx: above this the fit is "immature" (model or start wrong)
DW_SYSTEMATIC = 1.0   # Durbin–Watson below this = the residual is a structure, not noise
UNMATCHED_REL = 0.02  # an unexplained peak counts if ≥ 2 % of the strongest net peak
OFF_SHARE = 0.2       # misfit between the peaks counts if it carries > 20 % of χ²
DBIC_CLEAR = 10.0    # ΔBIC above this = "clearly better" (Kass & Raftery: very strong)


def _effective_bic(st, f: float) -> float:
    """BIC on effective points N_eff = N/f² (f = esd inflation for serial correlation), as in the
    IrOx journal: neighbouring channels of an integrated pattern are not independent. The misfit
    term N_eff·ln(χ²/N) does not trust the absolute σ (pyFAI σ are often far too small)."""
    n, k = st.n_points, st.n_free_parameters
    chi2_tot = float(st.chi2) * max(1, n - k)
    n_eff = max(2.0, n / max(1.0, f) ** 2)
    return n_eff * np.log(max(chi2_tot, 1e-300) / n) + k * np.log(n_eff)


def _background(data, wl, opts, tth_lim):
    """(rietx background, description)."""
    if str(opts.get("bg", "auto")) == "auto":
        ch = rx.auto_background(data, kind="chebyshev", wavelength=wl, two_theta_limits=tth_lim, seed=True)
        return ch.background, f"auto: {len(ch.background.coefficients)} Chebyshev terms (rietx BIC + Durbin–Watson)"
    n = int(max(1, int(opts.get("bg_terms", 8))))
    bg = rx.BackgroundChebyshev(coefficients=[rx.Parameter(value=0.0) for _ in range(n)])
    if opts.get("seed_bg", True):
        bg.coefficients[0].value = float(np.percentile(np.asarray(data.intensity, float), 20))
    return bg, f"{n} Chebyshev terms (set by hand)"


PHASE_KEYS = ("cell", "size", "strain", "biso", "texture")


def phase_options(opts: dict, name: str) -> dict:
    """Options of one phase: the global ones, overridden by options["phase_opts"][name] ("=" = global)."""
    own = {k: v for k, v in ((opts.get("phase_opts") or {}).get(name) or {}).items()
           if k in PHASE_KEYS and v not in (None, "", "=")}
    return {k: own.get(k, opts.get(k, FIT_DEFAULTS.get(k))) for k in PHASE_KEYS}


def _refined_terms(phases, opts, size_on, strain_on) -> Dict[str, dict]:
    """Per phase, whether size and strain are refined in this candidate: "fit" always, "fix" never,
    "auto" as the candidate's switch (all "auto" phases together, so ≤ 4 candidates)."""
    out = {}
    for e in phases:
        po = phase_options(opts, e["name"])
        out[e["name"]] = dict(size=po["size"] == "fit" or (po["size"] == "auto" and size_on),
                              strain=po["strain"] == "fit" or (po["strain"] == "auto" and strain_on))
    return out


#: limits set by hand (options["limits"]): {phase: {key: {"value", "min", "max"}}, INSTRUMENT: {"zero": …}}
#: in the units shown to the user. value = start value of a fitted parameter, or the value a fixed one is
#: held at (fit / fix is the phase option); min / max = bounds of a fitted one. Empty = default:
#: cell ±cell_tol around the start value, size ≥ min_size_nm, strain ≤ STRAIN_MAX, the rest free.
LIMIT_KEYS = ("a", "c", "size", "strain", "scale", "biso")
LIMIT_UNITS = {"a": "Å", "c": "Å", "size": "nm", "strain": "%", "scale": "", "biso": "Å²", "zero": "°2θ"}
INSTRUMENT = "_instrument"


def phase_limits(opts: Optional[dict], name: str) -> Dict[str, dict]:
    """Limits of one phase (or INSTRUMENT) as {key: {value/min/max: float}}; empty entries dropped."""
    raw = ((opts or {}).get("limits") or {}).get(name) or {}
    out = {}
    for k, d in raw.items():
        if k not in LIMIT_KEYS + ("zero",) or not isinstance(d, dict):
            continue
        dd = {}
        for kk in ("value", "min", "max"):
            try:
                v = float(d.get(kk))
            except (TypeError, ValueError):
                continue
            if np.isfinite(v):
                dd[kk] = v
        if dd:
            out[k] = dd
    return out


def clean_limits(opts: Optional[dict], names: Sequence[str]) -> dict:
    """options["limits"] reduced to the given phases (and the instrument), empty entries dropped."""
    out = {n: phase_limits(opts, n) for n in list(names) + [INSTRUMENT]}
    return {n: v for n, v in out.items() if v}


def _cell_kind(e: dict) -> str:
    c = list(e.get("cell") or [])
    if len(c) == 1 or (len(c) == 6 and abs(c[0] - c[1]) < 1e-9 and abs(c[0] - c[2]) < 1e-9):
        return "cubic"
    if len(c) == 6 and abs(c[0] - c[1]) < 1e-9:
        return "uniaxial"      # tetragonal / hexagonal: a = b, c free
    return "other"


def limit_ranges(e: dict, lim: Dict[str, dict], cell_tol: float, min_size_nm: float) -> Dict[str, tuple]:
    """Effective bounds in user units per key: (lo, hi, lo_by_user, hi_by_user); None = open."""
    out = {}
    cell = list(e.get("cell") or [1.0])
    for k, start in (("a", cell[0]), ("c", cell[2] if len(cell) == 6 else None)):
        if start is None or (k == "c" and _cell_kind(e) == "cubic"):
            continue
        d = lim.get(k, {})
        v = d.get("value", start)
        out[k] = (d.get("min", v * (1 - cell_tol)), d.get("max", v * (1 + cell_tol)), "min" in d, "max" in d)
    d = lim.get("size", {})
    out["size"] = (d.get("min", min_size_nm), d.get("max"), "min" in d, "max" in d)
    d = lim.get("strain", {})
    out["strain"] = (d.get("min"), d.get("max", 100 * STRAIN_MAX), "min" in d, "max" in d)
    for k in ("scale", "biso"):
        d = lim.get(k, {})
        out[k] = (d.get("min"), d.get("max"), "min" in d, "max" in d)
    return out


def at_bound(v, lo, hi) -> Optional[str]:
    """'lower' / 'upper' when v sits on a bound (1 % of the range, or 2 % of a one-sided bound)."""
    if v is None or not np.isfinite(v):
        return None
    span = (hi - lo) if (lo is not None and hi is not None) else None
    for side, b in (("lower", lo), ("upper", hi)):
        if b is None:
            continue
        tol = 0.01 * span if span else 0.02 * max(abs(b), 1e-12)
        if (side == "lower" and v <= b + tol) or (side == "upper" and v >= b - tol):
            return side
    return None


def _lor_from_size(d_nm: float, wl: float) -> float:
    return float(np.degrees(0.9 * wl / (d_nm * 10.0)))


def _lor_from_strain(pct: float) -> float:
    return float(pct) / 100.0 * 360.0 / np.pi


def _set_par(par, value=None, lo=None, hi=None):
    """Set bounds and value (clipped into the bounds); rietx validates each assignment, so the bounds
    are opened first."""
    lo = float(par.min) if lo is None else float(lo)
    hi = float(par.max) if hi is None else float(hi)
    v = float(par.value) if value is None else float(value)
    v = min(max(v, lo), hi)
    par.min, par.max = -np.inf, np.inf
    par.value = v
    par.min, par.max = lo, hi


def _apply_limits(ph, e, lim, po, tm, wl, cell_tol, lor_max):
    """Put the hand-set limits of one phase on its rietx parameters (after the default guard rails)."""
    kind = _cell_kind(e)
    comps = {"a": ("a", "b", "c") if kind == "cubic" else (("a", "b") if kind == "uniaxial" else ("a",)),
             "c": () if kind == "cubic" else ("c",)}
    for key, cs in comps.items():
        d = lim.get(key)
        if not d:
            continue
        for comp in cs:
            par = getattr(ph.cell, comp)
            v = d.get("value", par.value)
            _set_par(par, v, d.get("min", v * (1 - cell_tol)), d.get("max", v * (1 + cell_tol)))
    d = lim.get("size")
    if d:
        lo = _lor_from_size(d["max"], wl) if d.get("max") else 0.0
        hi = _lor_from_size(d["min"], wl) if d.get("min") else lor_max
        if tm["size"]:
            _set_par(ph.lor_size, _lor_from_size(d["value"], wl) if d.get("value") else lo, lo, hi)
        elif po["size"] == "fix" and d.get("value"):
            _set_par(ph.lor_size, _lor_from_size(d["value"], wl), 0.0, np.inf)   # held: that size's broadening
    d = lim.get("strain")
    if d:
        lo = _lor_from_strain(d["min"]) if d.get("min") else 0.0
        hi = _lor_from_strain(d["max"]) if d.get("max") is not None else STRAIN_MAX * 360.0 / np.pi
        if tm["strain"]:
            _set_par(ph.lor_strain, _lor_from_strain(d["value"]) if d.get("value") is not None else lo, lo, hi)
        elif po["strain"] == "fix" and d.get("value"):
            _set_par(ph.lor_strain, _lor_from_strain(d["value"]), 0.0, np.inf)
    d = lim.get("scale")
    if d:
        _set_par(ph.scale, d.get("value"), d.get("min"), d.get("max"))
    d = lim.get("biso")
    if d:
        for at in ph.atoms:
            _set_par(at.biso, d.get("value"), d.get("min"), d.get("max"))


def _fit_once(phases, profile, wl, data, bg, opts, size_on, strain_on, cell_tol, lor_max):
    rietveld = opts.get("method") == "rietveld"
    st = make_structure(phases)
    pos = [phase_options(opts, e["name"]) for e in phases]
    terms = _refined_terms(phases, opts, size_on, strain_on)
    if rietveld:
        from rietx.params.vector import lowest_texture_order
        for ph, po in zip(st.phases, pos):  # spherical harmonics, at least the lowest order the Laue class allows
            if po["texture"] not in (None, "none"):
                want = int(str(po["texture"]).replace("sh", "") or 4)
                ph.texture = rx.SphericalHarmonicTexture(order=max(want, lowest_texture_order(ph.space_group)))
    # guard rails for unattended per-frame fits: a weak phase must not wander to another phase's
    # peaks or turn into a broad hump that soaks up the background (set before Refinement copies st)
    for ph in st.phases:
        for k in ("a", "b", "c"):
            par = getattr(ph.cell, k)
            par.min, par.max = par.value * (1 - cell_tol), par.value * (1 + cell_tol)
        ph.lor_size.max = lor_max
        ph.lor_size.min = 0.0
        ph.lor_strain.min = 0.0
        ph.lor_strain.max = STRAIN_MAX * 360.0 / np.pi  # rietx: FWHM = X·tanθ in °2θ, X = 2ε·180/π
    for ph, e, po in zip(st.phases, phases, pos):
        _apply_limits(ph, e, phase_limits(opts, e["name"]), po, terms[e["name"]], wl, cell_tol, lor_max)
    inst = profile.to_instrument(wl)
    inst.background = bg.model_copy(deep=True)
    zl = phase_limits(opts, INSTRUMENT).get("zero")
    if zl:
        _set_par(inst.zero_shift, zl.get("value"), zl.get("min"), zl.get("max"))
    ref = rx.Refinement(st, inst, history=False)
    hold = ["instrument.profile.*"]
    if opts.get("zero") != "fit":
        hold.append("instrument.zero_shift")
    hold += [f"phases.{i}.cell.*" for i, po in enumerate(pos) if po["cell"] == "fix"]
    ref.hold(hold)
    base = ["phases.*.scale", "instrument.background.*"]
    stages = [rx.Stage(name="scale_bg", turn_on=base)]
    cell = [f"phases.{i}.cell.*" for i, po in enumerate(pos) if po["cell"] != "fix"]
    if cell:
        stages.append(rx.Stage(name="cell", turn_on=base + cell))
    extra = [f"phases.{i}.lor_size" for i, e in enumerate(phases) if terms[e["name"]]["size"]] \
        + [f"phases.{i}.lor_strain" for i, e in enumerate(phases) if terms[e["name"]]["strain"]] \
        + (["instrument.zero_shift"] if opts.get("zero") == "fit" else [])
    if extra:
        stages.append(rx.Stage(name="broadening", turn_on=base + cell + extra))
    if rietveld:
        struct = [f"phases.{i}.atoms.*.biso" for i, po in enumerate(pos) if po["biso"] == "fit"] \
            + [f"phases.{i}.texture.*" for i, po in enumerate(pos) if po["texture"] not in (None, "none")]
        if struct:
            stages.append(rx.Stage(name="structure", turn_on=base + cell + extra + struct))
    r = ref.fit(data, mode="rietveld" if rietveld else "lebail", plan=rx.RefinementPlan(stages=stages),
                telemetry=False)
    return ref, r


@contextlib.contextmanager
def _reflection_margin(q_hi, wl, q_margin):
    """Generate reflections only up to `q_margin` Å⁻¹ beyond q_hi, the end of the fitted range
    (None: rietx's own 0.5° 2θ). rietx reads the module constant whenever it compiles a model."""
    from rietx.model import forward as fw
    old = fw.REFLECTION_MARGIN_DEG
    if q_margin is not None:
        fw.REFLECTION_MARGIN_DEG = max(float(q_to_tth(q_hi + q_margin, wl) - q_to_tth(q_hi, wl)), 1e-3)
    try:
        yield
    finally:
        fw.REFLECTION_MARGIN_DEG = old


def _choices(v):
    return {"fit": [True], "fix": [False]}.get(v, [True, False])


def lebail(q, I, sigma, meta: dict, phases: Sequence[dict], profile: InstrumentProfile,
           q_range=None, median: int = 0, refine_size: bool = True, note: str = "",
           cell_tol: float = 0.02, min_size_nm: float = 2.0, options: Optional[dict] = None) -> FitOutput:
    """Le Bail or Rietveld fit of one pattern (options["method"]); see _fit_pattern."""
    require_rietx()
    method = (options or {}).get("method", FIT_DEFAULTS["method"])
    wl = scanio.wavelength_A(meta) or profile.wavelength_A
    qv = np.asarray(q, float)
    q_hi = float(np.nanmax(qv) if not q_range else min(q_range[1], np.nanmax(qv)))
    with _reflection_margin(q_hi, wl, LEBAIL_MARGIN_Q if method == "lebail" else None):
        return _fit_pattern(q, I, sigma, meta, phases, profile, q_range, median, refine_size, note,
                            cell_tol, min_size_nm, options)


def _fit_pattern(q, I, sigma, meta: dict, phases: Sequence[dict], profile: InstrumentProfile,
                 q_range=None, median: int = 0, refine_size: bool = True, note: str = "",
                 cell_tol: float = 0.02, min_size_nm: float = 2.0, options: Optional[dict] = None) -> FitOutput:
    """Fit of one pattern with the instrument profile held fixed.

    Le Bail: each reflection's intensity is free (cells and widths; no phase amounts).
    Rietveld: intensities from the structure (adds weight fractions; B factors, texture by option).

    Per phase: Le Bail intensities, cell, and (by `options`) the Lorentzian size and strain
    broadening on top of the instrument; optionally the zero shift. With "auto" terms every
    combination is fitted and compared (effective BIC, > 3 esd rule). The result carries the
    background and each phase's curve, the reflection positions, rietx's misfit regions and
    unmatched peaks, and a list of quality checks (`checks`).
    """
    require_rietx()
    opts = dict(FIT_DEFAULTS, **(options or {}))
    if not refine_size and "size" not in (options or {}):
        opts["size"] = "fix"
    wl = scanio.wavelength_A(meta) or profile.wavelength_A
    lor_max = float(np.degrees(0.9 * wl / (min_size_nm * 10.0)))
    data = make_pattern(q, I, sigma, wl, q_range, median)
    tth = np.asarray(data.two_theta, float)
    bg, bg_note = _background(data, wl, opts, (float(tth.min()), float(tth.max())))
    t0 = time.time()
    runs = []
    pos = {e["name"]: phase_options(opts, e["name"]) for e in phases}
    auto = {k: [n for n, po in pos.items() if po[k] == "auto"] for k in ("size", "strain")}
    for size_on in ([True, False] if auto["size"] else [False]):
        for strain_on in ([True, False] if auto["strain"] else [False]):
            try:
                ref, r = _fit_once(phases, profile, wl, data, bg, opts, size_on, strain_on, cell_tol, lor_max)
            except Exception as e:  # one failing candidate must not lose the others
                runs.append(dict(size=size_on, strain=strain_on, error=f"{type(e).__name__}: {e}"))
                continue
            runs.append(dict(size=size_on, strain=strain_on, ref=ref, r=r))
    ok_runs = [x for x in runs if "r" in x]
    if not ok_runs:
        raise RuntimeError("every fit failed: " + "; ".join(x["error"] for x in runs))
    f = max(float(x["r"].statistics.esd_inflation or 1.0) for x in ok_runs)
    for x in ok_runs:
        x["bic"] = _effective_bic(x["r"].statistics, f)
        x["micro"] = _micro(x["ref"], x["r"])
        x["terms"] = _refined_terms(phases, opts, x["size"], x["strain"])
    best = min(x["bic"] for x in ok_runs)
    for x in ok_runs:
        x["dbic"] = x["bic"] - best

    # choice: lowest BIC. An "auto" term that is not > 3 esd in some of its "auto" phases is dropped when
    # the same model without it is not clearly worse (ΔBIC < DBIC_CLEAR); if the BIC clearly needs it, it
    # is kept and flagged (the IrOx journal's "required by ΔBIC, < 3 esd")
    def weak(x, kind):
        return any(t["kind"] == kind and not t["significant"]
                   for n, m in x["micro"].items() if n in auto[kind] for t in m)

    chosen = min(ok_runs, key=lambda x: x["bic"])
    why = "lowest BIC"
    for kind in ("strain", "size"):
        if auto[kind] and chosen[kind] and weak(chosen, kind):
            alt = [x for x in ok_runs if x[kind] is False
                   and all(x[k2] == chosen[k2] for k2 in ("size", "strain") if k2 != kind)]
            if alt and alt[0]["bic"] - chosen["bic"] < DBIC_CLEAR:
                chosen = alt[0]
                why = f"{kind} dropped: < {SIGNIF:g} esd and not needed by the BIC (ΔBIC < {DBIC_CLEAR:g})"
            elif alt:
                why = (f"lowest BIC; {kind} kept: < {SIGNIF:g} esd in a phase but the BIC needs it "
                       f"(ΔBIC {alt[0]['bic'] - chosen['bic']:.0f} without it)")
    ref, r = chosen["ref"], chosen["r"]
    out = _output(ref, r, wl, t0)
    out.profile_note = note
    out.method = opts.get("method", "lebail")
    _enrich(out, ref, r, wl, phases, opts, chosen, cell_tol, min_size_nm, lor_max)
    out.background_note = bg_note
    out.candidates = [dict(size=x["size"], strain=x["strain"], error=x.get("error"),
                           rwp=float(x["r"].statistics.rwp) if "r" in x else None,
                           bic=x.get("bic"), dbic=x.get("dbic"), chosen=x is chosen) for x in runs]
    out.choice = why if len(ok_runs) > 1 else "single model (nothing on auto)"
    out.checks = assess(out)
    zl = phase_limits(opts, INSTRUMENT).get("zero")
    if zl and opts.get("zero") == "fit":
        side = at_bound(out.stats.get("zero"), zl.get("min"), zl.get("max"))
        if side:
            out.checks.append(("warn", f"zero shift at your {side} bound "
                                       f"{zl.get('min') if side == 'lower' else zl.get('max'):.6g} °2θ"))
    return out


def _micro(ref, r):
    """Size (nm) and strain (%) per phase from rietx's microstructure reading, with significance."""
    try:
        rep = ref.report()
        ms = rep.microstructure
    except Exception:
        return {}
    out = {}
    for m in ms or []:
        rows = []
        for t in m.terms:
            if t.path.endswith(("gauss_size", "gauss_strain")) and t.unavailable == "at_zero":
                continue
            v, e = t.value, t.esd
            sig = (v / e) if (v is not None and e) else None
            if t.kind == "size":
                val, err = (v / 10.0 if v else None), (e / 10.0 if e else None)  # Å → nm
            else:
                val, err = (v * 100 if v is not None else None), (e * 100 if e else None)  # → %
            rows.append(dict(kind=t.kind, path=t.path, value=val, esd=err, z=sig, unavailable=t.unavailable,
                             significant=bool(sig is not None and sig > SIGNIF)))
        out[m.phase_name] = rows
    return out


def _enrich(out, ref, r, wl, phases, opts, chosen, cell_tol, min_size_nm, lor_max):
    """Curves per phase, ticks, misfit evidence, statistics and per-phase results."""
    tq = lambda x: tth_to_q(np.asarray(x, float), wl)  # noqa: E731
    try:
        vals = dict(ref._answer["values"])
        _, bgc, parts = ref._model.evaluate_parts(vals)
        out.phase_curves = {e["name"]: np.asarray(p, float) for e, p in zip(phases, parts)}
        out.y_bg = np.asarray(bgc, float)
        support = ref._model.phase_support(vals)
    except Exception:
        out.phase_curves, support = {}, [None] * len(phases)
    out.ticks = {}
    for n, pos in (r.ticks or {}).items():
        hk = (r.tick_hkl or {}).get(n) or []
        out.ticks[n] = dict(q=[float(v) for v in tq(pos)], hkl=["".join(str(i) for i in h) if isinstance(h, (list, tuple))
                                                              else str(h) for h in hk])
    st = r.statistics
    out.stats = dict(rwp=st.rwp, rp=st.rp, rexp=st.rexp, gof=st.gof, chi2_red=st.chi2, dw=st.durbin_watson,
                     esd_inflation=st.esd_inflation, n_points=st.n_points, n_free=st.n_free_parameters,
                     bg_terms=len(ref.fitted_instrument.background.coefficients),
                     bg_min=float(np.nanmin(out.y_bg)), sigma_median=float(np.nanmedian(np.asarray(r.sigma, float))),
                     zero=float(ref.fitted_instrument.zero_shift.value))
    try:
        rep = ref.report()
        out.summary = ref.summary(report=rep)
        out.regions = [dict(q0=float(tq(g.two_theta_lo)), q1=float(tq(g.two_theta_hi)), share=float(g.chi2_share),
                            dmax=float(g.max_abs_delta_over_sigma)) for g in rep.regions]
        # observed peaks no reflection explains; height relative to the strongest net peak so that a
        # tiny σ (pyFAI) does not turn ripples into "peaks"; peaks on a modelled flank are excluded
        net_max = float(np.nanmax(out.y_obs - out.y_bg)) or 1.0
        sig_med = out.stats.get("sigma_median") or 0.0
        out.unmatched = [dict(q=float(tq(u.two_theta)), h=float(u.height_over_sigma),
                              rel=float(u.height_over_sigma * sig_med / net_max))
                         for u in rep.unmatched if u.kind == "unmatched_obs"
                         and not (getattr(u, "flank", None) is not None and getattr(u.flank, "on_flank", False))]
        # calculated peaks the data do not show (a phase absent, or its cell wrong)
        out.unmatched_calc = [dict(q=float(tq(u.two_theta)), h=float(u.height_over_sigma),
                                   rel=float(u.height_over_sigma * sig_med / net_max))
                              for u in rep.unmatched if u.kind == "unmatched_calc"
                              and not (getattr(u, "flank", None) is not None and getattr(u.flank, "on_flank", False))]
        be = rep.background
        out.stats.update(off_chi2_red=getattr(be, "off_region_chi2_reduced", None),
                         off_dw=getattr(be, "off_region_durbin_watson", None),
                         off_share=getattr(be, "off_region_chi2_share", None))
        out.rietx_verdict = rep.abstained_reason or ""
        out.suggestions = [f"{a.kind}: {a.rationale.split('.')[0]}" for a in (rep.suggested_actions or [])][:6]
    except Exception as e:
        out.summary = f"(rietx report failed: {e})"
    out.diag_rows = [dict(level=str(getattr(d, "level", "")), code=str(getattr(d, "code", "")),
                          where=str(getattr(d, "where", "") or ""), message=str(getattr(d, "message", "")).split("\n")[0])
                     for d in (r.diagnostics or [])]
    micro = chosen.get("micro") or {}
    terms = chosen.get("terms") or {}
    for i, e in enumerate(phases):
        pre = f"phases.{i}."
        po = phase_options(opts, e["name"])
        tm = terms.get(e["name"], {})
        s_on, e_on = bool(tm.get("size")), bool(tm.get("strain"))
        cell = {k: out.params.get(pre + f"cell.{k}") for k in ("a", "b", "c")}
        lor = out.params.get(pre + "lor_size", (0.0, None))
        lim = phase_limits(opts, e["name"])
        rng = limit_ranges(e, lim, cell_tol, min_size_nm)
        flags = []
        mrows = micro.get(e["name"], [])
        size = next((t for t in mrows if t["path"].endswith("lor_size")), None)
        strain = next((t for t in mrows if t["path"].endswith("lor_strain")), None)
        size_v = (size or {}).get("value") if s_on else None
        if s_on and size_v is None and lor[0] and lor[0] > 0:
            size_v = size_nm_from_lor(lor[0], wl)
        strain_v = (strain or {}).get("value") if e_on else None
        if e_on and strain_v is None:
            lst = out.params.get(pre + "lor_strain", (0.0, None))[0]
            strain_v = 100 * lst * np.pi / 360.0 if lst is not None else None
        sc = out.params.get(pre + "scale")
        checks = [(k, (cell[k] or [None])[0], po["cell"] != "fix") for k in ("a", "c") if k in rng]
        checks += [("size", size_v, s_on), ("strain", strain_v, e_on), ("scale", (sc or [None])[0], True)]
        if out.method == "rietveld" and po["biso"] == "fit":
            checks += [("biso", out.params[k][0], True) for k in sorted(out.params)
                       if k.startswith(pre + "atoms.") and k.endswith(".biso")]
        for k, v, refined in checks:
            lo, hi, ulo, uhi = rng[k]
            side = at_bound(v, lo, hi) if refined else None
            if side is None:
                continue
            user = ulo if side == "lower" else uhi
            b = lo if side == "lower" else hi
            unit = LIMIT_UNITS[k]
            if user:
                flags.append(f"{k} at your {side} bound {b:.6g}{(' ' + unit) if unit else ''}")
            elif k in ("a", "c"):
                flags.append(f"cell {k} at the ±{cell_tol:.0%} bound")
            elif k == "size":
                flags.append(f"size at the {min_size_nm:g} nm floor (peaks as broad as allowed)")
            elif k == "strain" and side == "upper":
                flags.append(f"strain at the {100 * STRAIN_MAX:g} % bound (a broad hump, not this phase's peaks)")
        sup = support[i] if i < len(support) else None
        if sup is not None and sup < SIGNIF:
            flags.append(f"phase not seen (support {sup:.1f} σ < {SIGNIF:g})")
        fixed = {}
        if not s_on and po["size"] == "fix" and lim.get("size", {}).get("value"):
            fixed["size"] = lim["size"]["value"]
        if not e_on and po["strain"] == "fix" and lim.get("strain", {}).get("value"):
            fixed["strain"] = lim["strain"]["value"]
        out.phases[e["name"]] = dict(
            a=cell["a"], b=cell["b"], c=cell["c"], lor_size=lor,
            size_nm=(size or {}).get("value") if s_on else fixed.get("size"),
            size_esd=(size or {}).get("esd") if s_on else None,
            size_z=(size or {}).get("z") if s_on else None,
            strain_pct=(strain or {}).get("value") if e_on else fixed.get("strain"),
            strain_esd=(strain or {}).get("esd") if e_on else None,
            strain_z=(strain or {}).get("z") if e_on else None,
            support=None if sup is None else float(sup),
            a_start=e["cell"][0], flags=flags, reliable=not flags, fixed=fixed,
            limits=lim,
            color=e.get("color", ""), options=po, scale=out.params.get(pre + "scale"),
            # integrated intensity of the phase's own curve (∫ dq above the background): the amount
            # measure that exists in Le Bail too (there the scale is degenerate with the intensities)
            area=(float(np.trapezoid(out.phase_curves[e["name"]], out.q)) if e["name"] in out.phase_curves
                  else None))
        if out.method == "rietveld":
            d = out.phases[e["name"]]
            d["biso"] = [out.params[k] for k in sorted(out.params) if k.startswith(pre + "atoms.") and k.endswith(".biso")]
            d["texture"] = {k[len(pre) + 8:]: out.params[k] for k in sorted(out.params) if k.startswith(pre + "texture.")}
    tot = sum(d["area"] for d in out.phases.values() if d.get("area"))
    for d in out.phases.values():
        d["area_frac"] = (d["area"] / tot) if (tot and d.get("area") is not None) else None
    # Rietveld: weight fractions of the modelled crystalline phases (Hill & Howard, Z·M·V)
    if out.method == "rietveld" and getattr(r, "qpa", None) is not None:
        for row in r.qpa.phases or []:
            esd = getattr(row, "weight_fraction_stderr", None)
            out.fractions[row.name] = (float(row.weight_fraction), None if esd is None else float(esd))
            if row.name in out.phases:
                out.phases[row.name]["wf"] = out.fractions[row.name]
    # the background at the two ends of the range against the local floor of the data
    n = len(out.q)
    if n > 40:
        k = max(5, n // 40)
        for side, sl, i in (("low", slice(0, 4 * k), 0), ("high", slice(n - 4 * k, n), n - 1)):
            floor = float(np.nanpercentile(out.y_obs[sl], 5))
            if floor > 0:
                bg_end = float(np.nanmean(out.y_bg[sl][:k] if side == "low" else out.y_bg[sl][-k:]))
                calc_end = float(out.y_calc[i]) or 1.0
                out.edges.append(dict(side=side, q=float(out.q[i]), ratio=bg_end / floor,
                                      phase_share=float((out.y_calc[i] - out.y_bg[i]) / calc_end)))


def assess(out: FitOutput) -> List[Tuple[str, str]]:
    """Quality checks of a Le Bail fit, as (level, text) with level ok / warn / bad / info.

    From the IrOx analysis contract and journal: statistics never alone; residual structure
    (Durbin–Watson, systematic misfit between peaks); unexplained peaks; parameters at bounds;
    refined terms > 3 esd or held; background below zero (trades with the phase); correlations of
    size with the background; phase support; model choice by BIC; and always a visual check.
    """
    c = []
    s = out.stats or {}
    c.append(("info", "Look at the fit (Fit view): line positions, widths and tops, the background "
                      "between peaks and the difference curve. Statistics alone are not evidence."))
    rwp, gof = s.get("rwp"), s.get("gof")
    if rwp is not None:
        if rwp > RWP_IMMATURE:
            c.append(("bad", f"Rwp {rwp:.3f} > {RWP_IMMATURE}: the model does not describe the pattern "
                             "(missing phase, wrong range or start). Values below are not reliable."))
        else:
            c.append(("ok", f"Rwp {rwp:.3f}, Rexp {s.get('rexp', 0):.3f}, GoF {gof:.2f} (reported, never used alone)"))
    strong = sorted([u for u in out.unmatched if u.get("rel", 1) >= UNMATCHED_REL], key=lambda u: -u["rel"])
    if strong:
        qs = ", ".join(f"{u['q']:.3f} ({100 * u['rel']:.0f} %)" for u in strong[:8])
        c.append(("bad", f"{len(strong)} observed peak(s) ≥ {100 * UNMATCHED_REL:g} % of the strongest match no "
                         f"reflection (q = {qs} Å⁻¹): a phase is missing from the model or the q range includes "
                         "something else."))
    weak_n = len(out.unmatched) - len(strong)
    ghost = sorted([u for u in out.unmatched_calc if u.get("rel", 1) >= UNMATCHED_REL], key=lambda u: -u["rel"])
    if ghost:
        qs = ", ".join(f"{u['q']:.3f}" for u in ghost[:8])
        why = ("Le Bail intensities there should go to zero" if out.method != "rietveld" else
               "or its structure, B factors or texture do not fit the intensities")
        c.append(("warn", f"{len(ghost)} calculated peak(s) not seen in the data (q = {qs} Å⁻¹): a phase that is "
                          f"not there, or its cell is wrong; {why}."))
    if weak_n:
        c.append(("info", f"{weak_n} smaller unexplained bump(s) (< {100 * UNMATCHED_REL:g} % of the strongest "
                          "peak): marked in the Fit view."))
    dw = s.get("dw")
    offr, offdw = s.get("off_chi2_red"), s.get("off_dw")
    if offr is not None and (s.get("off_share") or 0) > OFF_SHARE and (offdw or 0) < DW_SYSTEMATIC:
        c.append(("warn", f"Between the peaks the residual is systematic ({100 * s['off_share']:.0f} % of χ², "
                          f"DW {offdw:.2f}): "
                          f"background too stiff ({s.get('bg_terms')} terms) or a broad component (amorphous, "
                          "Kapton, liquid) is missing."))
    elif dw is not None and dw < DW_SYSTEMATIC:
        c.append(("warn", f"Durbin–Watson {dw:.2f} (2 = noise): the residual has structure; "
                          f"esds were inflated ×{s.get('esd_inflation', 1):.1f} for it."))
    if s.get("bg_min") is not None and s.get("sigma_median"):
        if s["bg_min"] < -3 * s["sigma_median"]:
            c.append(("warn", "The background goes below zero: it trades with the phase intensities "
                              "(fewer background terms or a narrower q range)."))
    for n, d in out.phases.items():
        for fl in d.get("flags", []):
            c.append(("bad", f"{n}: {fl}"))
        for key, lab, unit in (("size", "size", "nm"), ("strain", "microstrain", "%")):
            v, z = d.get(f"{key}_nm" if key == "size" else f"{key}_pct"), d.get(f"{key}_z")
            if v is not None and z is not None and z < SIGNIF:
                c.append(("warn", f"{n}: {lab} {v:.3g} {unit} is only {z:.1f} esd: not determined; fix it."))
    corr = [r for r in out.diag_rows if r["code"] == "HIGH_CORRELATION" and "phases." in r["where"]
            and "background" in r["where"]]
    if corr:
        c.append(("warn", "Phase broadening correlates with the background "
                          f"({len(corr)} pairs): size/strain depend on the background model."))
    for r in out.diag_rows:
        if r["code"] in ("CELL_RUNAWAY", "SIZE_UNUSUALLY_SMALL", "FLOOR_HIT", "CEILING_HIT", "BOUND_HIT"):
            c.append(("warn", f"rietx {r['code']} at {r['where']}"))
        elif r["level"].lower().endswith("error"):
            c.append(("bad", f"rietx {r['code']}: {r['message'][:120]}"))
    if len(out.candidates) > 1:
        c.append(("info", f"Model choice: {out.choice}. ΔBIC (effective points) per model in the table."))
    if not [x for x in c if x[0] in ("bad", "warn")]:
        c.append(("ok", "No automatic check failed. Confirm visually."))
    for ed in out.edges:
        if ed["ratio"] < EDGE_FLOOR:
            c.append(("warn", f"At the {ed['side']} end of the range (q {ed['q']:.2f}) the background drops to "
                              f"{100 * ed['ratio']:.0f} % of the data floor and the phases take "
                              f"{100 * max(ed['phase_share'], 0):.0f} % there: background and peak tails trade at the "
                              "edge. End the range between peaks, use fewer background terms, or fix the size."))
    if out.method == "rietveld":
        for n_, d in out.phases.items():
            for v, e in d.get("biso") or []:
                if v < 0 or v > 5:
                    c.append(("warn", f"{n_}: B = {v:.2f} Å² is unphysical (expected 0–5): it absorbs absorption, "
                                      "texture or a wrong structure; fix B."))
                    break
        if out.fractions:
            fr = ", ".join(f"{n_} {100 * v:.1f}" + (f" ± {100 * e:.1f}" if e else "") + " %"
                           for n_, (v, e) in out.fractions.items())
            c.append(("info", f"Weight fractions {fr}: of the modelled crystalline phases only (amorphous and "
                              "unmodelled phases not counted); texture and microabsorption bias them."))
        else:
            zero = [n_ for n_, d in out.phases.items() if not (d.get("scale") or [0])[0]]
            c.append(("warn", "No weight fractions: " + (
                f"the scale of {', '.join(zero)} went to 0 (phase not in this frame, or its structure / cell does "
                "not fit the peaks)" if zero else "rietx returned no quantitative phase analysis")))
    c = [x for x in c if not x[1].startswith("Model choice")] + [x for x in c if x[1].startswith("Model choice")]
    return c


# --------------------------------------------------------------------------- GUI jobs
def _arr(a):
    return [None if not np.isfinite(v) else float(v) for v in np.asarray(a, float)]


def _jsonable(x):
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


# --------------------------------------------------------------------------- whole scans
FRAME_TAG = "XRDLIVE_FRAME "     # one per-frame record per line, streamed by the "scan" / "collect" jobs
RESULTS_SUFFIX = ".jsonl"
DEFAULT_RESULTS_DIR = os.path.join(os.path.dirname(PKG_DIR), "refine_results")


def setup_of(phases: Sequence[str], options: dict, q_range, median: int, profile_path: Optional[str],
             hold_weak: float = 0.0) -> dict:
    """What a series of frame fits shares (results with different setups are never mixed).
    hold_weak > 0: second pass holding weak phases at the scan's strongest frame (see fit_scan)."""
    o = dict(FIT_DEFAULTS, **(options or {}))
    po = {n: {k: v for k, v in (o.get("phase_opts") or {}).get(n, {}).items() if v not in (None, "", "=")}
          for n in phases}
    o["phase_opts"] = {n: v for n, v in po.items() if v}
    lim = clean_limits(o, phases)
    o.pop("limits", None)
    if lim:
        o["limits"] = lim
    d = dict(phases=list(phases), options=o, q_range=[float(q_range[0]), float(q_range[1])],
             median=int(median or 0), profile=os.path.basename(profile_path) if profile_path else "auto")
    if hold_weak and hold_weak > 0:
        d["hold_weak"] = round(float(hold_weak), 4)
    return d


def setup_id(setup: dict) -> str:
    import hashlib
    return hashlib.sha1(json.dumps(setup, sort_keys=True).encode("utf-8")).hexdigest()[:10]


def setup_label(setup: dict) -> str:
    o = setup["options"]
    meth = "Rietveld" if o.get("method") == "rietveld" else "Le Bail"
    q0, q1 = setup["q_range"]
    extra = []
    for k in ("cell", "size", "strain"):
        if o.get(k) != FIT_DEFAULTS[k]:
            extra.append(f"{k} {o[k]}")
    if o.get("bg") != "auto":
        extra.append(f"bg {o.get('bg_terms')}")
    if o.get("phase_opts"):
        extra.append("per-phase options")
    if o.get("limits"):
        extra.append("limits")
    if setup.get("hold_weak"):
        extra.append(f"weak phases held below {100 * setup['hold_weak']:g} %")
    return f"{meth} {'+'.join(setup['phases'])}, q {q0:g}–{q1:g}" + (f" ({', '.join(extra)})" if extra else "")


def source_to_dict(src) -> dict:
    return dict(key=src.key, kind=src.kind, path=src.path, members=[list(m) for m in src.members],
                signature=list(src.signature) if isinstance(src.signature, (list, tuple)) else [],
                mtime=src.mtime, mask=src.mask)


def source_from_dict(d: dict):
    return scanio.ScanSource(key=d["key"], kind=d["kind"], path=d["path"],
                             members=[(int(i), m) for i, m in d["members"]], signature=tuple(d.get("signature") or ()),
                             mtime=float(d.get("mtime") or 0.0), mask=d.get("mask", ""))


def result_dict(out: FitOutput, pr, note, why, q_in, sig, options) -> dict:
    """Everything the Fit view draws (curves, ticks, checks, statistics, per-phase numbers)."""
    phases = {}
    for n, d in out.phases.items():
        phases[n] = {k: (list(v) if isinstance(v, tuple) else v) for k, v in d.items()}
    return dict(status=out.status, rwp=out.rwp, seconds=out.seconds,
                profile_path=pr.path, profile_name=pr.name, profile_note=note, mismatch=why,
                q=_arr(out.q), y_obs=_arr(out.y_obs), y_calc=_arr(out.y_calc), y_bg=_arr(out.y_bg),
                phases=phases, diagnostics=[d for d in out.diagnostics if d.startswith(("warning", "error"))],
                phase_curves={n: _arr(v) for n, v in out.phase_curves.items()}, ticks=out.ticks,
                stats=_jsonable(out.stats), summary=out.summary, regions=out.regions, unmatched=out.unmatched,
                unmatched_calc=out.unmatched_calc, diag_rows=out.diag_rows, candidates=_jsonable(out.candidates),
                choice=out.choice, checks=[list(c) for c in out.checks], background_note=out.background_note,
                rietx_verdict=out.rietx_verdict, suggestions=out.suggestions, method=out.method,
                fractions={k: list(v) for k, v in out.fractions.items()}, edges=out.edges,
                options=dict(FIT_DEFAULTS, **(options or {})),
                sigma=_arr(np.interp(out.q, np.asarray(q_in, float),
                                     np.asarray(sig, float))) if sig is not None else None)


CURVES_SUFFIX = ".fits"   # folder next to the results file: one gzipped JSON per fitted frame


def curves_path(results_dir: str, key: str, sid: str, frame: int) -> str:
    """Saved full fit (as drawn in the Fit view) of one frame of a scan fit."""
    return os.path.join(results_dir, f"{key}__{sid}{CURVES_SUFFIX}", f"{int(frame):05d}.json.gz")


def _round_floats(x, sig=6):
    if isinstance(x, float):
        return float(f"{x:.{sig}g}")
    if isinstance(x, dict):
        return {k: _round_floats(v, sig) for k, v in x.items()}
    if isinstance(x, list):
        return [_round_floats(v, sig) for v in x]
    return x


def save_fit(path: str, res: dict):
    import gzip
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".part"
    with gzip.open(tmp, "wt", encoding="utf-8", compresslevel=6) as f:
        json.dump(_round_floats(res), f, separators=(",", ":"))
    os.replace(tmp, path)


def load_fit(path: str) -> dict:
    import gzip
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def frame_record(out: FitOutput, **ctx) -> dict:
    """Compact per-frame result for trends (no curves)."""
    keep = ("a", "c", "scale", "area", "area_frac", "wf", "size_nm", "size_esd", "strain_pct", "strain_esd",
            "support", "flags")
    phases = {}
    for n, d in out.phases.items():
        phases[n] = {k: (list(v) if isinstance(v, tuple) else v) for k, v in d.items() if k in keep}
    lev = [c[0] for c in out.checks]
    st = out.stats or {}
    return dict(ok=True, status=out.status, rwp=out.rwp, gof=st.get("gof"), dw=st.get("dw"),
                method=out.method, phases=_jsonable(phases), n_bad=lev.count("bad"), n_warn=lev.count("warn"),
                problems=[t for lv, t in out.checks if lv == "bad"][:4], seconds=round(out.seconds, 2), **ctx)


def _scan_task(args) -> dict:
    """Fit one frame (runs in a worker process)."""
    import warnings as _w
    _w.simplefilter("ignore")
    (q, I, sig, meta, ents, pr, note, why, setup, ctx, cpath) = args
    try:
        out = lebail(q, I, sig, meta, ents, pr, tuple(setup["q_range"]), setup["median"], True, note,
                     options=setup["options"])
        curves = False
        if cpath:
            try:
                full = result_dict(out, pr, note, why, q, sig, setup["options"])
                full.update(ok=True, kind="lebail", key=ctx["key"], frame=ctx["frame"], lo=ctx["lo"], hi=ctx["hi"])
                save_fit(cpath, full)
                curves = True
            except Exception:
                curves = False
        return frame_record(out, profile_name=pr.name, mismatch=why, curves=curves, **ctx)
    except Exception as e:
        return dict(ok=False, error=f"{type(e).__name__}: {e}", **ctx)


def fit_scan(job: dict, emit) -> dict:
    """Fit frames of one scan, each on its own (cold start, no chaining between frames).

    job: source (source_to_dict), frames (slider positions; None = all), skip (positions done),
    minus/plus (averaging window per frame), phases, phases_path, options, q_range, median,
    profile_path or profile_dirs, setup + setup_id, results_dir, workers. Each record goes to
    `emit` and is appended to <results_dir>/<scan>__<setup id>.jsonl.
    """
    require_rietx()
    t0 = time.time()
    src = source_from_dict(job["source"])
    sc = scanio.load_scan(src)
    nf = sc.n_frames
    frames = list(range(nf)) if job.get("frames") is None else [p for p in job["frames"] if 0 <= p < nf]
    skip = set(job.get("skip") or [])
    if job.get("results_dir"):   # frames fitted before curves were saved (< v0.18) are fitted again
        skip = {p for p in skip if os.path.exists(curves_path(job["results_dir"], src.key, job["setup_id"], p))}
    frames = [p for p in frames if p not in skip]
    ents = phase_entries(job["phases"], job.get("phases_path"))
    setup, sid = job["setup"], job["setup_id"]
    m_, p_ = int(job.get("minus") or 0), int(job.get("plus") or 0)
    meta0 = {k: v for k, v in (sc.meta or {}).items() if isinstance(v, (str, int, float))}
    tasks = []
    for p in frames:
        lo, hi = max(0, p - m_), min(nf - 1, p + p_)
        with np.errstate(all="ignore"), _quiet():
            I = np.nan_to_num(np.nanmean(np.asarray(sc.I[lo:hi + 1], float), axis=0), nan=0.0)
            s2 = np.asarray(sc.sigma[lo:hi + 1], float) ** 2
            sig = np.nan_to_num(np.sqrt(np.nansum(s2, axis=0)) / (hi - lo + 1), nan=0.0)
        meta = dict(meta0)
        if p < len(sc.masks) and sc.masks[p]:
            meta["mask_file"] = sc.masks[p]
        pr, note, why = profile_for(meta, src.mtime, job.get("profile_path"),
                                    job.get("profile_dirs") or [DEFAULT_PROFILE_DIR])
        ctx = dict(key=src.key, frame=p, frame_idx=int(sc.frame_idx[p]), lo=lo, hi=hi, n_frames=nf,
                   setup_id=sid, time=time.time())
        if pr is None:
            emit(dict(ok=False, error=note, **ctx))
            continue
        cpath = curves_path(job["results_dir"], src.key, sid, p) if job.get("results_dir") else ""
        tasks.append((np.asarray(sc.q, float), I, sig, meta, ents, pr, note, why, setup, ctx, cpath))
    path = None
    if job.get("results_dir"):
        os.makedirs(job["results_dir"], exist_ok=True)
        path = os.path.join(job["results_dir"], f"{src.key}__{sid}{RESULTS_SUFFIX}")
        if not os.path.exists(path):
            with open(path, "w", encoding="utf-8") as f:
                f.write(json.dumps(dict(header=True, key=src.key, setup_id=sid, setup=setup,
                                        label=setup_label(setup))) + "\n")
    n_ok = n_fail = 0

    def done(rec):
        nonlocal n_ok, n_fail
        rec.update(setup_id=sid)
        n_ok += bool(rec.get("ok"))
        n_fail += not rec.get("ok")
        if path:
            with open(path, "a", encoding="utf-8") as f:
                f.write(json.dumps(rec) + "\n")
        emit(rec)

    def run(ts):
        workers = max(1, min(int(job.get("workers") or 1), len(ts)))
        if not ts:
            return
        if workers == 1:
            for t in ts:
                done(_scan_task(t))
        else:
            from concurrent.futures import ProcessPoolExecutor, as_completed
            with ProcessPoolExecutor(max_workers=workers) as ex:
                for fu in as_completed([ex.submit(_scan_task, t) for t in ts]):
                    done(fu.result())

    run(tasks)
    n_held = 0
    hw = float(setup.get("hold_weak") or 0.0)
    if hw > 0 and path and tasks:
        # second pass: a phase much weaker than at its strongest frame of the scan is refitted with
        # its cell, size and strain held at that frame's values (amount free): no runaway parameters
        plan = weak_plan(read_records(path), hw)
        by_frame = {t[9]["frame"]: t for t in tasks}
        again = []
        for fr, held in sorted(plan.items()):
            if fr not in by_frame:
                continue
            t = list(by_frame[fr])
            t[8] = held_setup(setup, held)
            t[9] = dict(t[9], held={n: h["frame"] for n, h in held.items()}, time=time.time())
            again.append(tuple(t))
        n_held = len(again)
        run(again)
    return dict(ok=True, kind="scan", key=src.key, n_frames=nf, fitted=n_ok - n_held, failed=n_fail,
                skipped=len(skip), held=n_held, seconds=time.time() - t0, results=path or "", setup_id=sid)


def read_records(path: str) -> Dict[int, dict]:
    """Latest record per frame of a results file (later lines replace earlier ones)."""
    out = {}
    try:
        with open(path, encoding="utf-8") as f:
            for line in f:
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if not r.get("header") and "frame" in r:
                    out[int(r["frame"])] = r
    except OSError:
        pass
    return out


def weak_plan(recs: Dict[int, dict], frac: float) -> Dict[int, Dict[str, dict]]:
    """Frames to refit with weak phases held: {frame: {phase: reference record values}}.

    Reference of a phase = its strongest frame (largest integrated intensity) among the fitted frames,
    if the phase is seen there (support ≥ SIGNIF). Weak = intensity below frac × the reference's, or
    not seen (support < SIGNIF). Frames already refitted with that phase held are not planned again.
    """
    ok = {fr: r for fr, r in recs.items() if r.get("ok")}
    names = sorted({n for r in ok.values() for n in (r.get("phases") or {})})
    plan: Dict[int, Dict[str, dict]] = {}
    for n in names:
        amt = {fr: (r["phases"].get(n) or {}).get("area") for fr, r in ok.items()}
        amt = {fr: a for fr, a in amt.items() if a is not None and np.isfinite(a)}
        if not amt:
            continue
        ref = max(amt, key=amt.get)
        rd = ok[ref]["phases"][n]
        if (rd.get("support") or 0) < SIGNIF or amt[ref] <= 0:
            continue
        for fr, a in amt.items():
            d = ok[fr]["phases"][n]
            if fr == ref or (ok[fr].get("held") or {}).get(n) is not None:
                continue
            if a < frac * amt[ref] or (d.get("support") is not None and d["support"] < SIGNIF):
                plan.setdefault(fr, {})[n] = dict(frame=ref, a=(rd.get("a") or [None])[0],
                                                  c=(rd.get("c") or [None])[0], size=rd.get("size_nm"),
                                                  strain=rd.get("strain_pct"))
    return plan


def held_setup(setup: dict, held: Dict[str, dict]) -> dict:
    """Setup copy whose options hold these phases' cell, size and strain at the given values."""
    s2 = json.loads(json.dumps(setup))
    o = s2["options"]
    po, lim = o.setdefault("phase_opts", {}), o.setdefault("limits", {})
    for n, h in held.items():
        po[n] = dict(po.get(n) or {}, cell="fix", size="fix", strain="fix")
        if o.get("method") == "rietveld":
            po[n]["biso"] = "fix"
        ln = dict(lim.get(n) or {})
        for k, v in (("a", h.get("a")), ("c", h.get("c")), ("size", h.get("size")), ("strain", h.get("strain"))):
            if v is not None:
                ln[k] = {"value": float(v)}
            else:
                ln.pop(k, None) if k in ("size", "strain") else None
        lim[n] = ln
    return s2


def collect_results(results_dir: str, emit) -> dict:
    """Stream every saved frame record of a results folder (header lines carry the setups)."""
    n = 0
    setups = {}
    if results_dir and os.path.isdir(results_dir):
        for fn in sorted(os.listdir(results_dir)):
            if not fn.endswith(RESULTS_SUFFIX):
                continue
            try:
                with open(os.path.join(results_dir, fn), encoding="utf-8") as f:
                    for line in f:
                        try:
                            rec = json.loads(line)
                        except ValueError:
                            continue  # a line cut by an interrupted write
                        if rec.get("header"):
                            setups[rec["setup_id"]] = dict(setup=rec.get("setup"), label=rec.get("label", ""))
                            continue
                        emit(rec)
                        n += 1
            except OSError:
                continue
    return dict(ok=True, kind="collect", n=n, setups=setups, results_dir=results_dir)


@contextlib.contextmanager
def _quiet():
    import warnings as _w
    with _w.catch_warnings():
        _w.simplefilter("ignore", RuntimeWarning)
        yield


def profile_for(meta: dict, when: float, profile_path: Optional[str], dirs: Sequence[str]):
    """Profile for a pattern: the user's choice (flagged if it does not match the header) or the
    automatic rule R4. Returns (profile, note, mismatches)."""
    if profile_path:
        pr = InstrumentProfile.load(profile_path, is_default=os.path.abspath(profile_path) == os.path.abspath(DEFAULT_PROFILE_PATH))
        why = mismatch(pr, meta)
        note = f"selected by user: {pr.name}" + (f" — DOES NOT MATCH the scan: {'; '.join(why)}" if why else "")
        return pr, note, why
    pr, note = select_profile(load_profiles(dirs), meta, when)
    return pr, note, (mismatch(pr, meta) if pr is not None else [])


def run_job(job: dict) -> dict:
    """One GUI request (JSON in, JSON out), run in a separate process by the viewer.

    kind "calibrate": path, standard, q_range, out_dir, valid_from → profile path and summary.
    kind "lebail": q, I, sigma, meta, when, phases (names), phases_path, profile_path (or None =
    automatic), profile_dirs, q_range, median, refine_size → fit curves and per-phase results.
    """
    kind = job.get("kind")
    if kind in ("scan", "collect"):
        def emit(rec):
            sys.stdout.write(FRAME_TAG + json.dumps(_jsonable(rec)) + "\n")
            sys.stdout.flush()
        return fit_scan(job, emit) if kind == "scan" else collect_results(job.get("results_dir", ""), emit)
    if kind == "calibrate":
        ip, out = calibrate(job["path"], job.get("standard", "CeO2"), tuple(job.get("q_range") or (1.5, 12.0)),
                            job.get("out_dir") or DEFAULT_PROFILE_DIR, None, job.get("a"), job.get("valid_from"))
        png = ""
        if job.get("plot"):
            try:
                png = os.path.splitext(ip.path)[0] + ".png"
                _plot(out, f"{ip.name}: {job.get('standard', 'CeO2')} calibration", png)
            except Exception:
                png = ""
        return dict(ok=True, kind=kind, profile_path=ip.path, plot=png, describe=ip.describe(), status=out.status,
                    rwp=out.rwp, seconds=out.seconds, notes=ip.notes,
                    q=_arr(out.q), y_obs=_arr(out.y_obs), y_calc=_arr(out.y_calc), y_bg=_arr(out.y_bg),
                    diagnostics=[d for d in out.diagnostics if d.startswith(("warning", "error"))])
    if kind == "lebail":
        meta = job.get("meta") or {}
        pr, note, why = profile_for(meta, float(job.get("when") or time.time()), job.get("profile_path"),
                                    job.get("profile_dirs") or [DEFAULT_PROFILE_DIR])
        if pr is None:
            return dict(ok=False, kind=kind, error=note)
        ents = phase_entries(job["phases"], job.get("phases_path"))
        sig = job.get("sigma")
        out = lebail(np.asarray(job["q"], float), np.asarray(job["I"], float),
                     None if sig is None else np.asarray(sig, float), meta, ents, pr,
                     tuple(job["q_range"]) if job.get("q_range") else None, int(job.get("median") or 0),
                     bool(job.get("refine_size", True)), note, options=job.get("options"))
        return dict(ok=True, kind=kind, **result_dict(out, pr, note, why, job["q"], sig, job.get("options")))
    raise ValueError(f"unknown job kind {kind!r}")


# --------------------------------------------------------------------------- CLI
def _plot(out: FitOutput, title: str, path: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(14, 8), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
    ax[0].plot(out.q, out.y_obs, "k.", ms=2.5, label="obs")
    ax[0].plot(out.q, out.y_calc, "r-", lw=0.9, label="calc")
    ax[0].plot(out.q, out.y_bg, "g-", lw=0.6, label="background")
    ax[0].legend()
    ax[0].set_title(f"{title} — {out.status}, Rwp {out.rwp:.4f}, {out.seconds:.1f} s")
    ax[1].plot(out.q, out.y_obs - out.y_calc, "b-", lw=0.6)
    ax[1].set_xlabel("q (Å⁻¹)")
    fig.tight_layout()
    fig.savefig(path, dpi=80)
    plt.close(fig)


def _load_frame(path: str, frame: int):
    srcs = scanio.discover([path], 0)
    if not srcs and os.path.isfile(path):
        srcs = scanio.discover([os.path.dirname(path)], 0)
        stem = scanio.split_frame(os.path.splitext(os.path.basename(path))[0])[0]
        srcs = {k: v for k, v in srcs.items() if k == stem}
    if not srcs:
        raise FileNotFoundError(path)
    src = sorted(srcs.values(), key=lambda s: -s.mtime)[0]
    old = scanio.MIN_AGE_S
    scanio.MIN_AGE_S = 0
    try:
        sc = scanio.load_scan(src)
    finally:
        scanio.MIN_AGE_S = old
    member = dict(src.members).get(int(sc.frame_idx[frame]))
    meta = scanio.read_header(src, member)
    when = os.path.getmtime(src.path if src.kind == "zip" else member)
    return sc, meta, when


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m xrdlive.refine", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("calibrate", help="instrument profile from an integrated standard (.xye)")
    c.add_argument("file")
    c.add_argument("--standard", default="CeO2", choices=list(STANDARDS))
    c.add_argument("--a", type=float, default=None, help="override the standard's lattice parameter (Å)")
    c.add_argument("--q", default="1.5,12", help="q range qmin,qmax (Å⁻¹)")
    c.add_argument("--out", default=DEFAULT_PROFILE_DIR, help="profile folder (one per experiment)")
    c.add_argument("--name", default=None)
    c.add_argument("--plot", action="store_true")
    c.add_argument("--valid-from", default=None,
                   help="when the standard was measured, e.g. 2026-12-01T18:30 (default: file modification time)")
    p = sub.add_parser("profiles", help="list profiles; with --for, show which one a pattern gets")
    p.add_argument("--profiles", default=DEFAULT_PROFILE_DIR)
    p.add_argument("--for", dest="for_", default=None, help="scan zip/folder or .xye")
    p.add_argument("--frame", type=int, default=0)
    lb = sub.add_parser("lebail", help="Le Bail fit of one frame with the matching instrument profile")
    lb.add_argument("scan", help="scan .zip, folder, or one .xye")
    lb.add_argument("--frame", type=int, default=0)
    lb.add_argument("--phases", default="Pt,Ir")
    lb.add_argument("--q", default=None, help="q range qmin,qmax (Å⁻¹)")
    lb.add_argument("--median", type=int, default=0, help="median filter width (points) against single-grain spots")
    lb.add_argument("--no-size", action="store_true")
    for k in ("cell", "size", "strain", "zero"):
        lb.add_argument(f"--{k}", default=None, choices=["fit", "fix", "auto"], help=f"{k}: fit, fix or auto")
    lb.add_argument("--bg", default=None, help="background: auto or the number of Chebyshev terms")
    lb.add_argument("--method", choices=("lebail", "rietveld"), default=None,
                    help="lebail (free intensities: cells, widths) or rietveld (structure: also weight fractions)")
    lb.add_argument("--biso", choices=("fix", "fit"), default=None, help="Rietveld: B factors")
    lb.add_argument("--texture", choices=("none", "sh4", "sh6"), default=None,
                    help="Rietveld: spherical-harmonics texture (order 4 or 6, at least the lowest the phase allows)")
    lb.add_argument("--profiles", default=DEFAULT_PROFILE_DIR)
    lb.add_argument("--plot", default=None, help="save a PNG of the fit")
    sub.add_parser("job", help="(used by the viewer) read one JSON job on stdin, print the JSON result")
    a = ap.parse_args(argv)

    if a.cmd == "job":
        import traceback
        try:
            res = run_job(json.loads(sys.stdin.read()))
        except Exception as e:
            res = dict(ok=False, error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc())
        sys.stdout.write("\n" + RESULT_TAG + json.dumps(res) + "\n")
        sys.stdout.flush()
        return
    if a.cmd == "calibrate":
        qr = tuple(float(v) for v in a.q.split(","))
        if a.valid_from:
            _from_iso(a.valid_from)  # validate format early
        ip, out = calibrate(a.file, a.standard, qr, a.out, a.name, a.a, a.valid_from)
        print(ip.describe())
        print(f"status {out.status}, Rwp {out.rwp:.4f}, {out.seconds:.1f} s -> {ip.path}")
        if calibration_problem(ip):
            print(f"✖ {calibration_problem(ip)}: is this the standard's pattern? It is never chosen automatically.")
        if ip.notes:
            print(ip.notes)
        for d in out.diagnostics:
            if d.startswith("warning") or d.startswith("error"):
                print("  ", d[:200])
        if a.plot:
            png = os.path.splitext(ip.path)[0] + ".png"
            _plot(out, f"{ip.name}: {a.standard} calibration", png)
            print("plot:", png)
    elif a.cmd == "profiles":
        profs = load_profiles([a.profiles])
        for pr in profs:
            bad = calibration_problem(pr)
            print(("✖ " + bad + ": " if bad else "") + pr.describe())
        if a.for_:
            sc, meta, when = _load_frame(a.for_, a.frame)
            pr, why = select_profile(profs, meta, when)
            print(f"\n{sc.key} frame {a.frame} ({_iso(when)}): {why}")
    elif a.cmd == "lebail":
        sc, meta, when = _load_frame(a.scan, a.frame)
        profs = load_profiles([a.profiles])
        pr, why = select_profile(profs, meta, when)
        if pr is None:
            sys.exit(why)
        print("instrument:", why)
        ents = phase_entries([s.strip() for s in a.phases.split(",") if s.strip()])
        qr = tuple(float(v) for v in a.q.split(",")) if a.q else None
        opts = {k: getattr(a, k) for k in ("cell", "size", "strain", "zero", "method", "biso", "texture")
                if getattr(a, k)}
        if a.bg:
            opts.update(bg="auto") if a.bg == "auto" else opts.update(bg="n", bg_terms=int(a.bg))
        out = lebail(sc.q, sc.I[a.frame], sc.sigma[a.frame], meta, ents, pr, qr, a.median, not a.no_size, why,
                     options=opts)
        print(f"{sc.key} frame {a.frame}: {out.method}, {out.status}, Rwp {out.rwp:.4f}, {out.seconds:.1f} s")
        for n, (v, e) in out.fractions.items():
            print(f"  weight fraction {n}: {100 * v:.2f}" + (f" ± {100 * e:.2f}" if e else "") + " %")
        for n, d in out.phases.items():
            if d.get("biso"):
                print(f"  {n} B: " + ", ".join(f"{v:.3f}±{(e or 0):.3f}" for v, e in d["biso"])
                      + ("   texture " + ", ".join(f"{k} {v:+.3f}" for k, (v, e) in d["texture"].items())
                         if d.get("texture") else ""))
        for n, d in out.phases.items():
            cell = "  ".join(f"{k} {v[0]:.5f}±{(v[1] or 0):.5f}" for k, v in (("a", d["a"]), ("c", d["c"])) if v)
            size = f"size ≈ {d['size_nm']:.1f} nm" if d["size_nm"] else "size: not refined / not resolved"
            if d.get("strain_pct") is not None:
                size += f"   strain {d['strain_pct']:.3f} % ({d.get('strain_z') or 0:.1f} esd)"
            flag = "   UNRELIABLE: " + "; ".join(d["flags"]) if d["flags"] else ""
            print(f"  {n:16s} {cell}   {size}   (start a {d['a_start']}){flag}")
        print("background:", out.background_note, "| model choice:", out.choice)
        for cnd in out.candidates:
            print(f"   size {'on ' if cnd['size'] else 'off'} strain {'on ' if cnd['strain'] else 'off'}: "
                  f"Rwp {cnd['rwp'] or float('nan'):.4f}  ΔBIC {cnd['dbic'] if cnd['dbic'] is not None else float('nan'):.1f}"
                  + ("   ← chosen" if cnd["chosen"] else ""))
        if out.unmatched:
            print("unexplained peaks (q, h/σ, % of strongest):",
                  ", ".join(f"{u['q']:.3f}/{u['h']:.0f}/{100 * u['rel']:.1f}" for u in
                            sorted(out.unmatched, key=lambda u: -u["rel"])))
        print("checks:")
        for lev, txt in out.checks:
            print(f"  [{lev}] {txt}")
        if a.plot:
            meth = "Rietveld" if out.method == "rietveld" else "Le Bail"
            _plot(out, f"{sc.key} frame {a.frame}: {meth} {a.phases}", a.plot)
            print("plot:", a.plot)


if __name__ == "__main__":
    main()
