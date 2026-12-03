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
    """Python interpreter that can run rietx jobs: this one if it has rietx, else the
    repository's .venv-refine (made by install_refine.bat). None if neither."""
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
    t = (f"data_{name.replace(' ', '_')}\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n"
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


def mismatch(p: InstrumentProfile, meta: dict) -> List[str]:
    """Reasons why profile `p` does not match a pattern with header `meta` (empty = compatible)."""
    why = []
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
    if ok:
        before = [p for p in ok if p.t_valid <= when]
        if before:
            p = max(before, key=lambda p: p.t_valid)
            return p, f"calibration {p.name} (measured {p.valid_from}, before this pattern)"
        p = min(ok, key=lambda p: p.t_valid)
        return p, f"calibration {p.name} (measured {p.valid_from}, AFTER this pattern: no earlier one matches)"
    defaults = [p for p in profiles if p.is_default]
    if defaults:
        d = defaults[0]
        why = mismatch(d, meta)
        note = "built-in default" + (f" — does not match: {'; '.join(why)}; widths unreliable" if why else "")
        if real:
            note += f" (no calibration matches; e.g. {real[0].name}: {'; '.join(mismatch(real[0], meta))})"
        return d, note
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


def lebail(q, I, sigma, meta: dict, phases: Sequence[dict], profile: InstrumentProfile,
           q_range=None, median: int = 0, refine_size: bool = True, note: str = "",
           cell_tol: float = 0.02, min_size_nm: float = 2.0) -> FitOutput:
    """Le Bail fit of one pattern with the instrument profile held fixed.

    Refines per phase: scale (Le Bail intensities), cell, and — if `refine_size` — the Lorentzian
    size broadening on top of the instrument. Zero shift is the calibration's (held): a sample not at
    the calibrant position shows up as a lattice-parameter offset.
    """
    require_rietx()
    wl = scanio.wavelength_A(meta) or profile.wavelength_A
    st = make_structure(phases)
    # guard rails for unattended per-frame fits: a weak phase must not wander to another phase's
    # peaks or turn into a broad hump that soaks up the background (set before Refinement copies st)
    lor_max = float(np.degrees(0.9 * wl / (min_size_nm * 10.0)))
    for ph in st.phases:
        for k in ("a", "b", "c"):
            par = getattr(ph.cell, k)
            par.min, par.max = par.value * (1 - cell_tol), par.value * (1 + cell_tol)
        ph.lor_size.max = lor_max
    ref = rx.Refinement(st, profile.to_instrument(wl), history=False)
    ref.hold(["instrument.profile.*", "instrument.zero_shift"])
    base = ["phases.*.scale", "instrument.background.*"]
    stages = [rx.Stage(name="scale_bg", turn_on=base),
              rx.Stage(name="cell", turn_on=base + ["phases.*.cell.*"])]
    if refine_size:
        stages.append(rx.Stage(name="size", turn_on=base + ["phases.*.cell.*", "phases.*.lor_size"]))
    data = make_pattern(q, I, sigma, wl, q_range, median)
    t0 = time.time()
    r = ref.fit(data, mode="lebail", plan=rx.RefinementPlan(stages=stages), telemetry=False)
    out = _output(ref, r, wl, t0)
    out.profile_note = note
    for i, e in enumerate(phases):
        pre = f"phases.{i}."
        cell = {k: out.params.get(pre + f"cell.{k}") for k in ("a", "b", "c")}
        lor = out.params.get(pre + "lor_size", (0.0, None))
        flags = []
        for k in ("a", "c"):
            v = cell[k]
            start = e["cell"][0] if k == "a" or len(e["cell"]) == 1 else e["cell"][2]
            if v and abs(v[0] / start - 1) > 0.98 * cell_tol:
                flags.append(f"cell {k} at the ±{cell_tol:.0%} bound")
        if refine_size and lor[0] >= 0.98 * lor_max:
            flags.append(f"size at the {min_size_nm:g} nm floor (peaks as broad as allowed)")
        out.phases[e["name"]] = dict(
            a=cell["a"], b=cell["b"], c=cell["c"], lor_size=lor,
            size_nm=size_nm_from_lor(lor[0], wl),
            a_start=e["cell"][0], flags=flags, reliable=not flags)
    return out


# --------------------------------------------------------------------------- GUI jobs
def _arr(a):
    return [None if not np.isfinite(v) else float(v) for v in np.asarray(a, float)]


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
                     bool(job.get("refine_size", True)), note)
        phases = {}
        for n, d in out.phases.items():
            phases[n] = {k: (list(v) if isinstance(v, tuple) else v) for k, v in d.items()}
        return dict(ok=True, kind=kind, status=out.status, rwp=out.rwp, seconds=out.seconds,
                    profile_path=pr.path, profile_name=pr.name, profile_note=note, mismatch=why,
                    q=_arr(out.q), y_obs=_arr(out.y_obs), y_calc=_arr(out.y_calc), y_bg=_arr(out.y_bg),
                    phases=phases, diagnostics=[d for d in out.diagnostics if d.startswith(("warning", "error"))])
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
            print(pr.describe())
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
        out = lebail(sc.q, sc.I[a.frame], sc.sigma[a.frame], meta, ents, pr, qr, a.median, not a.no_size, why)
        print(f"{sc.key} frame {a.frame}: {out.status}, Rwp {out.rwp:.4f}, {out.seconds:.1f} s")
        for n, d in out.phases.items():
            cell = "  ".join(f"{k} {v[0]:.5f}±{(v[1] or 0):.5f}" for k, v in (("a", d["a"]), ("c", d["c"])) if v)
            size = f"size ≈ {d['size_nm']:.1f} nm" if d["size_nm"] else "size: not resolved (instrument-limited)"
            flag = "   UNRELIABLE: " + "; ".join(d["flags"]) if d["flags"] else ""
            print(f"  {n:16s} {cell}   {size}   (start a {d['a_start']}){flag}")
        for d in out.diagnostics:
            if d.startswith("warning") or d.startswith("error"):
                print("  ", d[:200])
        if a.plot:
            _plot(out, f"{sc.key} frame {a.frame}: Le Bail {a.phases}", a.plot)
            print("plot:", a.plot)


if __name__ == "__main__":
    main()
