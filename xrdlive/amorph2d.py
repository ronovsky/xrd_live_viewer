"""Detector check from the RAW 2D frames of a scan (numpy + h5py; hdf5plugin for the Pilatus4 files).

What the 1D pattern cannot tell:

* **Transmission map T(pixel).** For every sampled frame, each pixel (solid-angle and polarisation
  corrected) is divided by the median of its q ring taken in the *reference band* (the detector module
  row holding the beam centre, not shadowed by the stack's current collectors and end plates). The
  per-pixel median over the frames is T. Sample features change from frame to frame and drop out;
  what is fixed to the detector and the cell stays: the Soller honeycomb, the attenuation of the upper
  module rows, flat-field errors, unmasked hot or dead pixels.
* **What the 1D pattern carries.** For an isotropic signal the integrated 1D intensity is multiplied by
  the ring mean of T: its slow part (attenuation share changing with q) and its ripple (honeycomb
  walls crossing rings) are reported separately. The ripple lands in the "sharp" part of the width
  split and can make a smooth halo look partly crystalline.
* **Per band:** median T of each module row, i.e. how much the upper rows are attenuated.
* **Mask candidates:** hot = T more than 3 × the median of its 5 × 5 neighbourhood; dead = zero counts in
  every sampled frame while the neighbourhood has ≥ 5 counts per frame.
* **Sample in 2D (per frame, on the image divided by T):** spottiness (short-range scatter around the
  ring beyond Poisson: few large crystallites) and texture (smooth modulation around the ring), and a
  spot index at the Bragg rings of the frame.

Geometry follows pyFAI (poni: dist, poni1, poni2, rot1–3; flat detector, regular pixel grid; the
Pilatus4 module-calibration file is not used, so positions can be off by a fraction of a pixel).
Reading files is I/O: call `load_frames` and `check` from a worker thread.
"""
from __future__ import annotations

import os
import re
import warnings
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .processing import snip

FLAG_MIN = 2 ** 31          # Pilatus / lima flag values (gaps, dead pixels) in uint32 frames
N_QBINS = 2000
N_CHI = 360
MIN_RING_PIXELS = 500       # rings with fewer valid pixels are left out of the imprint


# ------------------------------------------------------------------ geometry
@dataclass
class Geometry:
    dist: float
    poni1: float
    poni2: float
    rot1: float
    rot2: float
    rot3: float
    wavelength: float          # m
    pixel1: float = 150e-6
    pixel2: float = 150e-6
    shape: Tuple[int, int] = (2180, 2073)

    @classmethod
    def from_meta(cls, meta: dict) -> "Geometry":
        """From the pyFAI header of an .xye frame (keys poni.dist, poni.detector_config.pixel1 …)."""
        def g(k, default=None):
            v = meta.get("poni." + k, meta.get(k))
            if v is None:
                if default is None:
                    raise KeyError(f"no {k} in the header")
                return default
            return float(v)
        shp = meta.get("poni.detector_config.max_shape", "")
        nums = [int(x) for x in re.findall(r"\d+", str(shp))]
        shape = (nums[0], nums[1]) if len(nums) >= 2 else (2180, 2073)
        return cls(g("dist"), g("poni1"), g("poni2"), g("rot1", 0.0), g("rot2", 0.0), g("rot3", 0.0),
                   g("wavelength"), g("detector_config.pixel1", 150e-6), g("detector_config.pixel2", 150e-6), shape)

    def lab_xyz(self):
        """Pixel-centre positions in the pyFAI lab frame (t1, t2, t3), metres, shape = detector shape."""
        n1, n2 = self.shape
        d1 = (np.arange(n1) + 0.5) * self.pixel1 - self.poni1
        d2 = (np.arange(n2) + 0.5) * self.pixel2 - self.poni2
        p1, p2 = np.meshgrid(d1, d2, indexing="ij")
        L = self.dist
        c1, s1 = np.cos(self.rot1), np.sin(self.rot1)
        c2, s2 = np.cos(self.rot2), np.sin(self.rot2)
        c3, s3 = np.cos(self.rot3), np.sin(self.rot3)
        t1 = p1 * c2 * c3 + p2 * (c3 * s1 * s2 - c1 * s3) - L * (c1 * c3 * s2 + s1 * s3)
        t2 = p1 * c2 * s3 + p2 * (c1 * c3 + s1 * s2 * s3) - L * (-(c3 * s1) + c1 * s2 * s3)
        t3 = p1 * s2 - p2 * c2 * s1 + L * c1 * c2
        return t1, t2, t3

    def arrays(self):
        """(q in Å⁻¹, chi in degrees, 2θ in rad, correction = solid angle × polarisation(0.97))."""
        t1, t2, t3 = self.lab_xyz()
        r2 = t1 * t1 + t2 * t2
        tth = np.arctan2(np.sqrt(r2), t3)
        chi = np.arctan2(t1, t2)
        q = 4e-10 * np.pi / self.wavelength * np.sin(tth / 2)
        # solid angle relative to the poni (pyFAI: (dist / |t|)^3 for a flat detector, rotation aware)
        nrm = np.sqrt(r2 + t3 * t3)
        sa = (self.dist / nrm) ** 3
        # polarisation as pyFAI: 0.5 (1 + cos²2θ − f cos(2χ) sin²2θ), f = 0.97 (horizontal)
        f = 0.97
        pol = 0.5 * (1 + np.cos(tth) ** 2 - f * np.cos(2 * chi) * np.sin(tth) ** 2)
        return q.astype(np.float32), np.degrees(chi).astype(np.float32), tth.astype(np.float32), (sa * pol).astype(np.float32)

    def beam_pixel(self) -> Tuple[float, float]:
        """(row, column) where the direct beam hits the detector (rot1/rot2 tilt included)."""
        # point with t1 = t2 = 0 on the detector plane (small-angle exact for rot3 = 0)
        r1 = (self.poni1 + self.dist * np.tan(self.rot2) / np.cos(self.rot1)) / self.pixel1 - 0.5
        r2 = (self.poni2 - self.dist * np.tan(self.rot1)) / self.pixel2 - 0.5
        return float(r1), float(r2)


# ------------------------------------------------------------------ files
def read_edf(path: str) -> np.ndarray:
    """Minimal ESRF data format reader (single image, header in braces)."""
    with open(path, "rb") as f:
        raw = f.read()
    end = raw.find(b"}")
    if not raw.lstrip().startswith(b"{") or end < 0:
        raise ValueError(f"{path}: not an EDF file")
    hdr_txt = raw[: end + 1].decode("latin-1")
    hdr = dict((k.strip(), v.strip()) for k, v in re.findall(r"([^;{}=\n]+)=([^;]*);", hdr_txt))
    start = end + 1
    while start < len(raw) and raw[start:start + 1] in (b"\n", b"\r"):
        start += 1
    n2, n1 = int(hdr["Dim_1"]), int(hdr["Dim_2"])
    dt = {"UnsignedByte": "u1", "SignedByte": "i1", "UnsignedShort": "u2", "SignedShort": "i2",
          "UnsignedInteger": "u4", "SignedInteger": "i4", "UnsignedLong": "u4", "SignedLong": "i4",
          "FloatValue": "f4", "Float": "f4", "DoubleValue": "f8", "Double": "f8",
          "Unsigned8": "u1", "Signed8": "i1", "Unsigned16": "u2", "Signed16": "i2",
          "Unsigned32": "u4", "Signed32": "i4", "Unsigned64": "u8", "Signed64": "i8"}[hdr.get("DataType", "UnsignedByte")]
    order = "<" if hdr.get("ByteOrder", "LowByteFirst").lower().startswith("low") else ">"
    size = int(hdr.get("Size", n1 * n2 * np.dtype(dt).itemsize))
    data = raw[len(raw) - size:] if len(raw) - start != size else raw[start:start + size]
    return np.frombuffer(data, dtype=order + dt).reshape(n1, n2).copy()


def write_edf(path: str, a: np.ndarray) -> None:
    """Write a 2D uint8 / int / float image as a single-frame EDF (readable by pyFAI / fabio)."""
    a = np.ascontiguousarray(a)
    names = {np.dtype("u1"): "UnsignedByte", np.dtype("i4"): "SignedInteger",
             np.dtype("u4"): "UnsignedInteger", np.dtype("f4"): "FloatValue", np.dtype("f8"): "DoubleValue"}
    if a.dtype not in names:
        a = a.astype(np.float32 if a.dtype.kind == "f" else np.int32)
    body = a.astype(a.dtype.newbyteorder("<")).tobytes()
    head = (f"{{\nHeaderID = EH:000001:000000:000000 ;\nImage = 1 ;\nByteOrder = LowByteFirst ;\n"
            f"DataType = {names[a.dtype]} ;\nDim_1 = {a.shape[1]} ;\nDim_2 = {a.shape[0]} ;\nSize = {len(body)} ;\n")
    pad = (-(len(head) + 2)) % 512
    hdr = (head + " " * pad + "}\n").encode("latin-1")
    with open(path, "wb") as f:
        f.write(hdr + body)


def mask_search_dirs(scan_path: str, extra: Sequence[str] = ()) -> List[str]:
    """Folders where a mask named in a header may be found on this computer.

    The header holds the beamline path (…/PROCESSED_DATA/calibration/x.edf). Look in the folders set by
    hand, next to the scan, in a "calibration" folder in PROCESSED_DATA and in up to five parents of
    the scan (laptop copies keep calibration/ next to RAW_DATA and PROCESSED_DATA).
    """
    out = [d for d in extra if d]
    d = os.path.abspath(scan_path if os.path.isdir(scan_path) else os.path.dirname(scan_path))
    out.append(d)
    for _ in range(6):
        out.append(os.path.join(d, "calibration"))
        if os.path.basename(d).upper() == "PROCESSED_DATA":
            out.append(os.path.join(d, "calibration"))
        nd = os.path.dirname(d)
        if nd == d:
            break
        d = nd
    seen, res = set(), []
    for x in out:
        k = os.path.normcase(os.path.abspath(x))
        if k not in seen:
            seen.add(k)
            res.append(x)
    return res


def find_mask(mask_ref: str, scan_path: str, extra: Sequence[str] = ()) -> Optional[str]:
    """Local file of the mask named in the header (fabio:///…/name.edf), or None."""
    if not mask_ref:
        return None
    p = re.sub(r"^\w+://", "", mask_ref).split("?")[0].split("::")[0]
    if os.path.isfile(p):
        return p
    name = os.path.basename(p.replace("\\", "/"))
    for d in mask_search_dirs(scan_path, extra):
        c = os.path.join(d, name)
        if os.path.isfile(c):
            return c
    return None


def detector_name(scan_key: str) -> str:
    """Lima detector name from a scan name (…_0001_p4_lima1 → p4_lima1)."""
    m = re.search(r"_(p\d+_lima\d+|[a-z0-9]+_lima\d*)$", scan_key)
    return m.group(1) if m else "p4_lima1"


def load_frames(master: str, scan_no: int, frames: Iterable[int], detector: str = "p4_lima1") -> Dict[int, np.ndarray]:
    """Read frames (point indices) of scan `scan_no` through the Bliss master (external links to lima)."""
    try:
        import hdf5plugin  # noqa: F401 - registers bitshuffle / LZ4 filters
    except ImportError:
        pass
    import h5py
    out = {}
    with h5py.File(master, "r", locking=False) as f:
        ds = f[f"{scan_no}.1/measurement/{detector}"]
        n = ds.shape[0]
        for i in sorted(set(int(x) for x in frames)):
            if 0 <= i < n:
                try:
                    out[i] = np.asarray(ds[i])
                except OSError as e:
                    if any(s in str(e).lower() for s in ("filter", "can't read data", "can't open directory")):
                        raise RuntimeError("the RAW frames are compressed (bitshuffle/LZ4): install hdf5plugin "
                                           "(.venv\\Scripts\\python -m pip install hdf5plugin)") from e
                    raise
    return out


def n_frames(master: str, scan_no: int, detector: str = "p4_lima1") -> int:
    import h5py
    with h5py.File(master, "r", locking=False) as f:
        return int(f[f"{scan_no}.1/measurement/{detector}"].shape[0])


# ------------------------------------------------------------------ binning
class Binner:
    """Precomputed q / χ bins of the valid pixels: ring medians and cakes with bincount and one sort."""

    def __init__(self, q: np.ndarray, chi: np.ndarray, valid: np.ndarray, q_range=None, nq: int = N_QBINS,
                 nchi: int = N_CHI):
        self.shape = q.shape
        self.valid = valid & np.isfinite(q)
        qv = q[self.valid]
        a, b = (float(qv.min()), float(qv.max())) if q_range is None else q_range
        self.edges = np.linspace(a, b, nq + 1)
        self.centers = 0.5 * (self.edges[1:] + self.edges[:-1])
        self.nq, self.nchi = nq, nchi
        self.idx = np.flatnonzero(self.valid)
        qb = np.clip(((qv - a) / (b - a) * nq).astype(np.int64), 0, nq - 1)
        inr = (qv >= a) & (qv <= b)
        self.idx, qb = self.idx[inr], qb[inr]
        self.qb = qb
        cb = ((chi.ravel()[self.idx] + 180.0) / 360.0 * nchi).astype(np.int64) % nchi
        self.cb = cb
        self.counts = np.bincount(qb, minlength=nq)
        self.order = np.argsort(qb, kind="stable")
        self.starts = np.concatenate([[0], np.cumsum(self.counts)])

    def values(self, img: np.ndarray) -> np.ndarray:
        return np.asarray(img, np.float64).ravel()[self.idx]

    def ring_median(self, img: np.ndarray, sel: Optional[np.ndarray] = None) -> np.ndarray:
        """Median of each q ring (NaN where empty). sel: boolean over the binned pixels to use."""
        v = self.values(img)
        qb = self.qb
        if sel is not None:
            v, qb = v[sel], qb[sel]
        ok = np.isfinite(v)
        v, qb = v[ok], qb[ok]
        out = np.full(self.nq, np.nan)
        if v.size == 0:
            return out
        lo, hi = v.min(), v.max()
        span = (hi - lo) or 1.0
        key = qb + 0.999 * (v - lo) / span
        s = np.sort(key)
        cnt = np.bincount(qb, minlength=self.nq)
        st = np.concatenate([[0], np.cumsum(cnt)])
        has = cnt > 0
        mid_lo = st[:-1] + (cnt - 1) // 2
        mid_hi = st[:-1] + cnt // 2
        vals = 0.5 * (s[np.clip(mid_lo, 0, s.size - 1)] + s[np.clip(mid_hi, 0, s.size - 1)])
        out[has] = ((vals - np.arange(self.nq)) / 0.999 * span + lo)[has]
        return out

    def ring_mean(self, img: np.ndarray) -> np.ndarray:
        v = self.values(img)
        ok = np.isfinite(v)
        s = np.bincount(self.qb[ok], weights=v[ok], minlength=self.nq)
        c = np.bincount(self.qb[ok], minlength=self.nq)
        with np.errstate(all="ignore"):
            return np.where(c > 0, s / c, np.nan)

    def cake(self, img: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Mean intensity per (χ, q) bin and its pixel count; NaN where empty."""
        v = self.values(img)
        ok = np.isfinite(v)
        flat = self.cb[ok] * self.nq + self.qb[ok]
        s = np.bincount(flat, weights=v[ok], minlength=self.nq * self.nchi).reshape(self.nchi, self.nq)
        c = np.bincount(flat, minlength=self.nq * self.nchi).reshape(self.nchi, self.nq)
        with np.errstate(all="ignore"):
            return np.where(c > 0, s / c, np.nan), c


def module_bands(mask: np.ndarray, min_rows: int = 40, gap_frac: float = 0.8) -> List[Tuple[int, int]]:
    """Detector module rows: runs of image rows that are not (nearly) fully masked. [(first, last+1)]."""
    gap = mask.mean(axis=1) >= gap_frac
    bands, start = [], None
    for r, g in enumerate(gap):
        if not g and start is None:
            start = r
        elif g and start is not None:
            if r - start >= min_rows:
                bands.append((start, r))
            start = None
    if start is not None and len(gap) - start >= min_rows:
        bands.append((start, len(gap)))
    return bands


def box_mean(a: np.ndarray, w: np.ndarray, half: int) -> np.ndarray:
    """Weighted box mean (2·half+1 square) of a, ignoring pixels with weight 0 (integral images)."""
    def integ(x):
        c = np.cumsum(np.cumsum(np.pad(x, ((1, 0), (1, 0))), axis=0), axis=1)
        return c
    A, Wt = integ(np.where(w > 0, a, 0.0) * w), integ(w.astype(np.float64))
    n1, n2 = a.shape
    r0 = np.clip(np.arange(n1) - half, 0, n1)
    r1 = np.clip(np.arange(n1) + half + 1, 0, n1)
    c0 = np.clip(np.arange(n2) - half, 0, n2)
    c1 = np.clip(np.arange(n2) + half + 1, 0, n2)
    def boxsum(I):
        return I[r1][:, c1] - I[r0][:, c1] - I[r1][:, c0] + I[r0][:, c0]
    with np.errstate(all="ignore"):
        return boxsum(A) / boxsum(Wt)


def local_median(a: np.ndarray, half: int = 2, rows: int = 128) -> np.ndarray:
    """(2·half+1)² median filter ignoring NaN, in row chunks (memory stays small)."""
    a = np.asarray(a, np.float32)
    n1, n2 = a.shape
    p = np.pad(a, half, mode="constant", constant_values=np.nan)
    out = np.empty_like(a)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for r0 in range(0, n1, rows):
            r1 = min(n1, r0 + rows)
            blk = np.lib.stride_tricks.sliding_window_view(p[r0:r1 + 2 * half], (2 * half + 1, 2 * half + 1))
            out[r0:r1] = np.nanmedian(blk.reshape(r1 - r0, n2, -1), axis=-1)
    return out


# ------------------------------------------------------------------ the check
@dataclass
class FrameStats:
    frame: int
    q: np.ndarray
    ring: np.ndarray           # ring median of the T-corrected image
    spotty: np.ndarray         # per q: excess short-range scatter around the ring / median
    texture: np.ndarray        # per q: smooth azimuthal modulation / median
    spot_index: float          # spottiness at the Bragg rings (median over ring bins above background)
    texture_index: float


@dataclass
class CheckResult:
    q: np.ndarray                         # ring bin centres
    coverage: np.ndarray                  # fraction of the full circle with valid pixels
    ref_share: np.ndarray                 # share of the ring's valid pixels in the reference band(s)
    imprint: np.ndarray                   # ring mean of T: factor on an isotropic 1D signal
    imprint_slow: np.ndarray
    ripple: np.ndarray                    # imprint / slow − 1
    ripple_rms: float                     # in 1…12 Å⁻¹ (or the data range)
    honeycomb_rms: float                  # rms of T / (41 px box mean of T) − 1
    bands: List[Tuple[int, int]]
    ref_bands: List[int]
    band_T: List[float]                   # median T per band
    band_T_q: np.ndarray                  # (n_bands, n coarse q) median T
    q_coarse: np.ndarray
    T: np.ndarray                         # float32 map, NaN where not valid
    hot: np.ndarray                       # bool map of always-high pixels (candidates for the mask)
    cold: np.ndarray
    mask_path: str
    mask_fraction: float
    frames_used: List[int]
    frame_stats: Dict[int, FrameStats] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    binner: Optional[Binner] = field(default=None, repr=False)      # for frame_stats of more frames
    corr: Optional[np.ndarray] = field(default=None, repr=False)


def _azimuthal_stats(cake: np.ndarray, counts: np.ndarray, ring: np.ndarray, raw_scale: np.ndarray, win: int = 15):
    """Spottiness and texture per q from a cake (χ, q) of T-corrected intensities.

    raw_scale: per q, raw counts per unit of corrected intensity (for the Poisson level of a bin mean).
    """
    nchi, nq = cake.shape
    with np.errstate(all="ignore"):
        ext = np.concatenate([cake[-win:], cake, cake[:win]])
        # running median over 2·win+1 χ bins (≈ 30° for 360 bins)
        st = np.lib.stride_tricks.sliding_window_view(ext, 2 * win + 1, axis=0)  # (nchi, nq, 2win+1)
        smooth = np.nanmedian(st, axis=-1)
        med = np.nanmedian(cake, axis=0)
        texture = np.nanstd(smooth, axis=0) / med
        r = cake - smooth
        mad = 1.4826 * np.nanmedian(np.abs(r), axis=0)
        # Poisson σ of a bin mean, in corrected units: sqrt(I·scale / n) / scale
        n = np.where(counts > 0, counts, np.nan)
        pois = np.nanmedian(np.sqrt(np.clip(cake, 0, None) / (raw_scale[None, :] * n)), axis=0)
        spotty = np.sqrt(np.clip(mad ** 2 - pois ** 2, 0, None)) / med
    return spotty, texture


def check(frames: Dict[int, np.ndarray], geom: Geometry, mask: Optional[np.ndarray], mask_path: str = "",
          n_ref_bands: int = 1, stats_frames: Sequence[int] = (), q_range=None,
          t_quantile: float = 0.3, hot_factor: float = 3.0, progress=None) -> CheckResult:
    """Detector / integration check and per-frame 2D statistics (see module docstring).

    T is the `t_quantile` quantile over the frames of pixel / reference ring median (not the median:
    textured or spotty rings present in many frames only ever add intensity), renormalised so that the
    reference band's ring median of T is 1.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return _check(frames, geom, mask, mask_path, n_ref_bands, stats_frames, q_range, t_quantile, hot_factor,
                      progress)


def _check(frames, geom, mask, mask_path, n_ref_bands, stats_frames, q_range, t_quantile, hot_factor, progress):
    notes: List[str] = []
    imgs = {i: np.asarray(a) for i, a in frames.items()}
    if not imgs:
        raise ValueError("no frames")
    shape = next(iter(imgs.values())).shape
    if tuple(shape) != tuple(geom.shape):
        notes.append(f"frame shape {shape} differs from the header's {geom.shape}: geometry uses the frame")
        geom = Geometry(**{**geom.__dict__, "shape": tuple(shape)})
    if mask is None:
        mask = np.zeros(shape, bool)
        notes.append("no mask file found: only flagged pixel values are masked")
    else:
        mask = np.asarray(mask) != 0
        if mask.shape != tuple(shape):
            notes.append(f"mask shape {mask.shape} ≠ frame shape {shape}: mask not used")
            mask = np.zeros(shape, bool)
    flag = np.zeros(shape, bool)
    for a in imgs.values():
        if a.dtype.kind in "ui":
            flag |= a.astype(np.int64) >= FLAG_MIN
        flag |= ~np.isfinite(a) if a.dtype.kind == "f" else False
    if (flag & ~mask).any():
        notes.append(f"{int((flag & ~mask).sum())} pixels carry flag values but are not in the mask")
    q, chi, tth, corr = geom.arrays()
    valid = ~mask & ~flag & (corr > 0)
    if q_range is not None:
        valid &= (q >= q_range[0]) & (q <= q_range[1])
    B = Binner(q, chi, valid)
    if progress:
        progress("binning ready")

    # reference band(s): the module row(s) holding the beam centre and those just above it
    bands = module_bands(mask)
    if not bands:
        bands = [(0, shape[0])]
        notes.append("no module gaps found in the mask: the whole detector is one band")
    br, _ = geom.beam_pixel()
    dist_to = [0 if a <= br < b else min(abs(br - a), abs(br - b)) for a, b in bands]
    first = int(np.argmin(dist_to))
    # "above" = towards smaller image rows when the beam is low in the image
    step = -1 if br > shape[0] / 2 else 1
    ref = [first + step * k for k in range(max(1, n_ref_bands)) if 0 <= first + step * k < len(bands)]
    in_ref_rows = np.zeros(shape[0], bool)
    for k in ref:
        in_ref_rows[bands[k][0]:bands[k][1]] = True
    ref_sel = in_ref_rows[B.idx // shape[1]]

    # transmission map
    keys = sorted(imgs)
    R = np.empty((len(keys), B.idx.size), np.float32)
    corr_v = corr.ravel()[B.idx].astype(np.float64)
    refmeds = {}
    for j, i in enumerate(keys):
        v = imgs[i].ravel()[B.idx].astype(np.float64) / corr_v
        img_c = np.full(q.size, np.nan)
        img_c[B.idx] = v
        rm = B.ring_median(img_c.reshape(shape), ref_sel)
        refmeds[i] = rm
        with np.errstate(all="ignore"):
            R[j] = v / rm[B.qb]
        if progress:
            progress(f"frame {i}: ratio to reference band")
    with np.errstate(all="ignore"):
        if len(keys) > 1:
            # NaN only where a ring has no reference pixels (the same in every frame): sort them last
            np.nan_to_num(R, copy=False, nan=np.inf)
            kth = int(np.floor(t_quantile * (len(keys) - 1)))
            Tv = np.partition(R, kth, axis=0)[kth].astype(np.float64)
            Tv[~np.isfinite(Tv)] = np.nan
        else:
            Tv = R[0].astype(np.float64)
    del R
    tmp = np.full(q.size, np.nan)
    tmp[B.idx] = Tv
    norm = B.ring_median(tmp.reshape(shape), ref_sel)
    with np.errstate(all="ignore"):
        Tv = Tv / norm[B.qb]
    T = np.full(q.size, np.nan, np.float32)
    T[B.idx] = Tv
    T = T.reshape(shape)

    # mask candidates: pixels far from their neighbours in T (a pixel hot or dead in every frame is part
    # of T by construction; the honeycomb varies over ~12 px and survives a 5 × 5 median)
    Tloc = local_median(T, 2)
    with np.errstate(all="ignore"):
        hot = np.isfinite(T) & (T > hot_factor * Tloc) & (Tloc > 0)
    # dead: zero in every frame while the neighbourhood counts ≥ 5 per frame (honeycomb walls and
    # low-count regions are not dead)
    stack_max = np.zeros(shape, np.float64)
    stack_mean = np.zeros(shape, np.float64)
    for a_ in imgs.values():
        af = a_.astype(np.float64)
        np.maximum(stack_max, af, out=stack_max)
        stack_mean += af / len(imgs)
    loc_counts = local_median(np.where(valid, stack_mean, np.nan), 2)
    cold = valid & (stack_max == 0) & (loc_counts >= 5)
    if len(keys) < 3:
        notes.append("fewer than 3 frames: hot / cold candidates are uncertain")

    # honeycomb: fine structure of T relative to its 41 px box mean (within each module row)
    Tf = np.where(np.isfinite(T), T, 0.0)
    wts = np.isfinite(T) & ~hot & ~cold
    Tb = np.full(shape, np.nan)
    for a, b in bands:          # per module row: the attenuation steps between rows are not honeycomb
        Tb[a:b] = box_mean(Tf[a:b], wts[a:b], 20)
    with np.errstate(all="ignore"):
        hp = T / Tb - 1
    hpv = hp[wts & np.isfinite(hp)]
    honeycomb = float(np.sqrt(np.mean(np.clip(hpv, -1, 1) ** 2))) if hpv.size else float("nan")

    # 1D imprint
    imprint = B.ring_mean(T)
    imprint[B.counts < MIN_RING_PIXELS] = np.nan
    good = np.isfinite(imprint)
    slow = np.full_like(imprint, np.nan)
    if good.sum() > 10:
        from .amorph import gauss_smooth
        xi = np.interp(np.arange(B.nq), np.flatnonzero(good), imprint[good])
        dq = B.centers[1] - B.centers[0]
        slow_all = gauss_smooth(xi, 0.3 / dq)
        slow[good] = slow_all[good]
    with np.errstate(all="ignore"):
        ripple = imprint / slow - 1
    qa, qb_ = (1.0, 12.0)
    sel = good & (B.centers >= qa) & (B.centers <= qb_)
    ripple_rms = float(np.sqrt(np.nanmean(ripple[sel] ** 2))) if sel.any() else float("nan")

    # coverage: share of the χ bins of each ring that hold valid pixels
    cb_valid = np.zeros((B.nchi, B.nq), bool)
    cb_valid[B.cb, B.qb] = True
    coverage = cb_valid.mean(axis=0)
    cref = np.bincount(B.qb[ref_sel], minlength=B.nq)
    with np.errstate(all="ignore"):
        ref_share = np.where(B.counts > 0, cref / B.counts, np.nan)

    # per band T (overall and vs coarse q)
    qc_edges = np.linspace(B.edges[0], B.edges[-1], 15)
    qc = 0.5 * (qc_edges[1:] + qc_edges[:-1])
    band_T, band_T_q = [], np.full((len(bands), len(qc)), np.nan)
    rowidx = B.idx // shape[1]
    qv = q.ravel()[B.idx]
    for k, (a, b) in enumerate(bands):
        sb = (rowidx >= a) & (rowidx < b) & np.isfinite(Tv)
        band_T.append(float(np.median(Tv[sb])) if sb.any() else float("nan"))
        for m in range(len(qc)):
            s2 = sb & (qv >= qc_edges[m]) & (qv < qc_edges[m + 1])
            if s2.sum() > 200:
                band_T_q[k, m] = float(np.median(Tv[s2]))

    res = CheckResult(B.centers, coverage, ref_share, imprint, slow, ripple, ripple_rms, honeycomb, bands, ref,
                      band_T, band_T_q, qc, T, hot, cold, mask_path, float(mask.mean()), keys, {}, notes, B, corr)

    # per-frame sample statistics on the T-corrected image
    for i in stats_frames:
        if i not in imgs:
            continue
        res.frame_stats[i] = frame_stats(i, imgs[i], B, corr, T)
        if progress:
            progress(f"frame {i}: azimuthal statistics")
    return res


RIPPLE_MAX = 0.25    # narrow imprint features larger than this are taken for sample rings in T


def ripple(r: "CheckResult", q_target: Optional[np.ndarray] = None, sigma_q: float = 0.05) -> np.ndarray:
    """Narrow relative structure of the 1D imprint (imprint ÷ its σ 0.05 Å⁻¹ smoothing − 1), the
    multiplicative ripple every 1D frame carries; |values| > RIPPLE_MAX set to 0 (sample rings in T)."""
    from .amorph import gauss_smooth
    q = r.q
    imp = r.imprint
    ok = np.isfinite(imp)
    rel = np.zeros(q.size)
    if ok.sum() > 20:
        dq = float(q[1] - q[0])
        x = np.interp(np.arange(q.size), np.flatnonzero(ok), imp[ok])
        sm = gauss_smooth(x, max(1.0, sigma_q / dq))
        with np.errstate(all="ignore"):
            rel = np.where(ok, x / sm - 1, 0.0)
        rel[np.abs(rel) > RIPPLE_MAX] = 0.0
    rel = np.nan_to_num(rel)
    if q_target is None:
        return rel
    return np.interp(q_target, q, rel, left=0.0, right=0.0)


def artefact_flags(r: "CheckResult", imprint_min: float = 0.06, imprint_max: float = RIPPLE_MAX,
                   cov_step: float = 0.05, ref_step: float = 0.08):
    """q intervals where the 1D pattern likely carries a detector / mask / integration feature.

    masked gap        rings with no valid pixels, or with < 30 % of the coverage around them
    coverage step     the share of the ring on the detector jumps (a module gap or the detector edge is
                      entered or left): the 1D pattern gets a kink or step there
    attenuation step  the share of the ring in the unshadowed reference rows jumps: intensity steps
    imprint           the strongest narrow features of the 1D imprint (ring mean of T), imprint_min…
                      imprint_max: honeycomb walls / flat-field crossing the rings (larger ones are taken
                      for sample rings in T). Listed only: the imprint's share is counted through
                      `ripple` (the whole ripple, not intervals)
    """
    from .amorph import Artefact, gauss_smooth, intervals
    q = r.q
    dq = float(q[1] - q[0])
    out = []
    pad = 0.5 * dq

    def add(flag, kind, val, note, min_pts=1):
        for q0, q1, a, b in intervals(q, flag, min_pts, pad=pad, join=2 * dq):
            v = np.nanmax(np.abs(val[a:b])) if np.any(np.isfinite(val[a:b])) else 1.0
            out.append(Artefact(q0, q1, kind, float(v), "2D", note))
    cov = np.nan_to_num(r.coverage)
    has = cov > 0
    if has.any():
        lo, hi = np.flatnonzero(has)[[0, -1]]
        inner = np.zeros_like(has)
        inner[lo:hi + 1] = True
        loc = gauss_smooth(cov, max(1.0, 0.1 / dq))
        gap = inner & ((cov == 0) | (cov < 0.3 * loc))
        add(gap, "masked gap", 1 - cov / np.where(loc > 0, loc, 1), "ring (nearly) without valid pixels")
        k = 2
        dc = np.zeros_like(cov)
        dc[k:-k] = cov[2 * k:] - cov[:-2 * k]
        add(inner & ~gap & (np.abs(dc) > cov_step), "coverage step", dc,
            "share of the ring on the detector changes (module gap / detector edge)")
    rs = np.nan_to_num(r.ref_share)
    dr = np.zeros_like(rs)
    dr[2:-2] = rs[4:] - rs[:-4]
    add(np.abs(dr) > ref_step, "attenuation step", dr, "share of the ring in the unshadowed rows changes")
    imp = r.imprint
    ok = np.isfinite(imp)
    if ok.sum() > 20:
        x = np.interp(np.arange(q.size), np.flatnonzero(ok), imp[ok])
        sm = gauss_smooth(x, max(1.0, 0.05 / dq))
        with np.errstate(all="ignore"):
            rel = np.where(ok, x / sm - 1, np.nan)
        a_ = np.abs(np.nan_to_num(rel))
        n0 = len(out)
        add(ok & (a_ >= imprint_min) & (a_ <= imprint_max), "imprint", rel,
            "honeycomb / flat-field structure crossing the ring (ring mean of T)")
        for a in out[n0:]:
            a.used = False
    return sorted(out, key=lambda a: a.q0)


def frame_stats(i: int, img: np.ndarray, B: Binner, corr: np.ndarray, T: np.ndarray) -> FrameStats:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return _frame_stats(i, img, B, corr, T)


def _frame_stats(i, img, B, corr, T):
    with np.errstate(all="ignore"):
        Tsafe = np.where(np.isfinite(T) & (T > 0.05), T, np.nan)
        ic = np.asarray(img, np.float64) / corr / Tsafe
    cake, cnt = B.cake(ic)
    ring = np.nanmedian(np.where(cnt > 0, cake, np.nan), axis=0)
    # raw counts per corrected unit, per q (median of corr·T over the ring)
    scale = B.ring_median(np.asarray(corr, np.float64) * Tsafe)
    spotty, texture = _azimuthal_stats(cake, cnt, ring, np.where(np.isfinite(scale) & (scale > 0), scale, 1.0))
    # Bragg rings of this frame: ring median well above its own SNIP background
    ok = np.isfinite(ring)
    idx = np.zeros_like(ok)
    if ok.sum() > 20:
        x = np.interp(np.arange(B.nq), np.flatnonzero(ok), ring[ok])
        dq = B.centers[1] - B.centers[0]
        bg = snip(np.clip(x, 0, None), max(1, int(round(0.08 / dq))))
        with np.errstate(all="ignore"):
            idx = ok & (x > 1.2 * bg) & np.isfinite(spotty)
    spot = float(np.nanmedian(spotty[idx])) if idx.any() else float("nan")
    tex = float(np.nanmedian(texture[idx])) if idx.any() else float("nan")
    return FrameStats(i, B.centers, ring, spotty, texture, spot, tex)


def sample_frames(n: int, k: int = 9, extra: Sequence[int] = ()) -> List[int]:
    """k frames spread evenly over a scan of n frames, plus `extra`."""
    base = np.unique(np.round(np.linspace(0, n - 1, min(k, n))).astype(int)).tolist() if n else []
    return sorted(set(base) | {int(e) for e in extra if 0 <= int(e) < n})
