"""Discovery and loading of integrated 1D diffraction scans.

A *scan* is a set of 1D patterns (frames) that share a filename prefix and
differ only by a trailing frame index, e.g.

    02_ex_situ_MEAs_0001_0160_p4_lima1_0000.xye
    02_ex_situ_MEAs_0001_0160_p4_lima1_0001.xye
    ...

Frames can live either loose in a directory (the scan may still be growing
while it is being measured) or packed in a .zip archive.
"""
from __future__ import annotations

import os
import re
import time
import zipfile
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

DATA_EXT = (".xye", ".xy", ".dat")
FRAME_RE = re.compile(r"^(?P<prefix>.+?)_(?P<idx>\d{3,6})$")
SCANNO_RE = re.compile(r"_(\d{4})_p\d+")
MIN_AGE_S = 1.0  # loose files younger than this may still be being written


# --------------------------------------------------------------------------- sources
@dataclass
class ScanSource:
    """Where a scan's frames are, without having read them."""

    key: str                      # unique id: the filename prefix
    kind: str                     # "dir" or "zip"
    path: str                     # directory or zip file
    members: List[Tuple[int, str]]  # (frame index, file path or zip member name), sorted
    signature: tuple              # changes whenever the scan changes on disk
    mtime: float                  # newest modification time (for "newest scan")
    mask: str = ""                # mask file used for integration (from the first frame's header)

    @property
    def n_frames(self) -> int:
        return len(self.members)

    @property
    def short_name(self) -> str:
        return self.key


def split_frame(stem: str) -> Tuple[str, int]:
    m = FRAME_RE.match(stem)
    if m:
        return m.group("prefix"), int(m.group("idx"))
    return stem, 0


def scan_number(prefix: str) -> Optional[str]:
    m = SCANNO_RE.search(prefix)
    return m.group(1) if m else None


def _walk(root: str, max_depth: int) -> Iterable[Tuple[str, List[os.DirEntry]]]:
    """os.walk with a depth limit, tolerant of unreadable / vanishing dirs."""
    stack = [(root, 0)]
    while stack:
        d, depth = stack.pop()
        try:
            with os.scandir(d) as it:
                entries = list(it)
        except OSError:
            continue
        files = []
        for e in entries:
            try:
                if e.is_dir(follow_symlinks=False):
                    if depth < max_depth and not e.name.startswith((".", "__")):
                        stack.append((e.path, depth + 1))
                elif e.is_file():
                    files.append(e)
            except OSError:
                continue
        yield d, files


def _zip_sources(entry: os.DirEntry, zip_cache: dict) -> List[ScanSource]:
    st = entry.stat()
    ck = (entry.path, st.st_size, st.st_mtime)
    if ck in zip_cache:
        return zip_cache[ck]
    try:
        with zipfile.ZipFile(entry.path) as z:
            names = z.namelist()
    except (zipfile.BadZipFile, OSError):
        return []  # probably still being written; try again on next poll
    groups: Dict[str, List[Tuple[int, str]]] = {}
    for n in names:
        base = n.rsplit("/", 1)[-1]
        stem, ext = os.path.splitext(base)
        if ext.lower() not in DATA_EXT:
            continue
        prefix, idx = split_frame(stem)
        groups.setdefault(prefix, []).append((idx, n))
    out = []
    for prefix, mem in groups.items():
        mem.sort()
        out.append(ScanSource(prefix, "zip", entry.path, mem,
                              ("zip", entry.path, st.st_size, st.st_mtime, len(mem)), st.st_mtime))
    # forget older entries for the same file
    for k in [k for k in zip_cache if k[0] == entry.path]:
        del zip_cache[k]
    zip_cache[ck] = out
    return out


def wavelength_A(meta: dict) -> Optional[float]:
    """Wavelength in Å from a pyFAI header ('poni.wavelength = …' or a JSON '"wavelength": …' block)."""
    for k in ("poni.wavelength", "wavelength"):
        v = meta.get(k)
        if v not in (None, "", "None"):
            try:
                w = float(v)
                return w * 1e10 if w < 1e-6 else w  # metres -> Å
            except ValueError:
                pass
    raw = meta.get("_header", "")
    m = re.search(r'"wavelength"\s*:\s*([0-9.eE+-]+)', raw)
    if m:
        w = float(m.group(1))
        return w * 1e10 if w < 1e-6 else w
    return None


def detector_distance_m(meta: dict) -> Optional[float]:
    for k in ("poni.dist", "dist"):
        try:
            return float(meta[k])
        except (KeyError, ValueError):
            pass
    m = re.search(r'"dist"\s*:\s*([0-9.eE+-]+)', meta.get("_header", ""))
    return float(m.group(1)) if m else None


def mask_from_meta(meta: dict) -> str:
    """Mask file named in a pyFAI header ('none' if integrated without a mask, '' if unknown)."""
    if "mask_file" not in meta:
        return ""
    v = meta["mask_file"].strip()
    if v.lower() in ("none", "", "null"):
        return "none"
    for pre in ("fabio://", "file://"):
        if v.lower().startswith(pre):
            v = v[len(pre):]
    return v


def mask_basename(mask: str) -> str:
    return mask.replace("\\", "/").rsplit("/", 1)[-1] if mask else ""


def read_header(src: ScanSource, member: Optional[str] = None, max_bytes: int = 16384) -> dict:
    """Parse only the '# key = value' header of one frame (the first by default)."""
    member = member or src.members[0][1]
    if src.kind == "zip":
        with zipfile.ZipFile(src.path) as z, z.open(member) as f:
            b = f.read(max_bytes)
    else:
        with open(member, "rb") as f:
            b = f.read(max_bytes)
    meta = {}
    for line in b.splitlines():
        s = line.strip()
        if not s:
            continue
        if s[:1] not in (b"#", b"!", b";"):
            break
        t = s[1:].decode("latin-1", "replace")
        if "=" in t:
            k, v = t.split("=", 1)
            meta[k.strip()] = v.strip()
    return meta


def _attach_masks(found: Dict[str, ScanSource], cache: dict) -> None:
    for src in found.values():
        if not src.members:
            continue
        ck = ("hdr", src.kind, src.path, src.members[0][1])
        if ck not in cache:
            try:
                meta = read_header(src)
            except (OSError, KeyError, zipfile.BadZipFile):
                continue
            if not meta:  # file just created, header not written yet
                continue
            cache[ck] = mask_from_meta(meta)
        src.mask = cache[ck]


def discover(roots: Iterable[str], max_depth: int = 4, include_zip: bool = True,
             zip_cache: Optional[dict] = None) -> Dict[str, ScanSource]:
    """Find all scans under the given root folders (non-recursive into zips' contents beyond listing)."""
    if zip_cache is None:
        zip_cache = {}
    found: Dict[str, ScanSource] = {}

    def add(src: ScanSource):
        old = found.get(src.key)
        # same scan seen twice (e.g. a zip next to its extracted folder): keep the
        # bigger one; on a tie prefer the loose folder because it can still grow.
        if old is None or (src.n_frames, src.kind == "dir") > (old.n_frames, old.kind == "dir"):
            found[src.key] = src

    for root in roots:
        if not root:
            continue
        if os.path.isfile(root) and root.lower().endswith(".zip"):
            # a single zip given directly
            class _E:  # minimal DirEntry stand-in
                path = root
                def stat(self):
                    return os.stat(root)
            for s in _zip_sources(_E(), zip_cache):
                add(s)
            continue
        for d, files in _walk(root, max_depth):
            groups: Dict[str, list] = {}
            for e in files:
                stem, ext = os.path.splitext(e.name)
                ext = ext.lower()
                if ext in DATA_EXT:
                    try:
                        st = e.stat()
                    except OSError:
                        continue
                    prefix, idx = split_frame(stem)
                    groups.setdefault(prefix, []).append((idx, e.path, st.st_mtime, st.st_size))
                elif ext == ".zip" and include_zip:
                    try:
                        for s in _zip_sources(e, zip_cache):
                            add(s)
                    except OSError:
                        continue
            for prefix, items in groups.items():
                items.sort()
                mt = max(i[2] for i in items)
                sig = ("dir", d, len(items), mt, sum(i[3] for i in items))
                add(ScanSource(prefix, "dir", d, [(i[0], i[1]) for i in items], sig, mt))
    _attach_masks(found, zip_cache)
    return found


# --------------------------------------------------------------------------- parsing
def parse_xy_bytes(b: bytes) -> Tuple[np.ndarray, dict]:
    """Parse a pyFAI-style text pattern: '# key = value' header + whitespace columns."""
    meta = {}
    data_lines = []
    header = []
    for line in b.splitlines():
        s = line.strip()
        if not s:
            continue
        if s[:1] in (b"#", b"!", b";"):
            t = s[1:].decode("latin-1", "replace")
            header.append(t)
            if "=" in t:
                k, v = t.split("=", 1)
                meta[k.strip()] = v.strip()
            continue
        data_lines.append(s)
    meta["_header"] = "\n".join(header)
    if not data_lines:
        raise ValueError("no data")
    ncol = len(data_lines[0].split())
    arr = np.array(b" ".join(data_lines).split(), dtype=float)
    if arr.size % ncol:
        raise ValueError("ragged data (file still being written?)")
    return arr.reshape(-1, ncol), meta


def _to_q(x: np.ndarray, meta: dict) -> np.ndarray:
    unit = meta.get("unit", "q_A^-1").lower()
    if unit.startswith("q_a"):
        return x
    if unit.startswith("q_nm"):
        return x / 10.0
    if unit.startswith("2th"):
        wl = wavelength_A(meta) or float("nan")
        if not np.isfinite(wl):
            raise ValueError("2theta data without wavelength in header")
        tth = np.deg2rad(x) if "deg" in unit else x
        return 4 * np.pi / wl * np.sin(tth / 2)
    return x  # unknown: assume q in Å^-1


# --------------------------------------------------------------------------- scans
@dataclass
class Scan:
    key: str
    source: ScanSource
    q: np.ndarray                     # (nq,) in Å^-1
    I: np.ndarray                     # (nf, nq) float32, masked points = NaN
    sigma: np.ndarray                 # (nf, nq) float32
    frame_idx: np.ndarray             # (nf,) frame numbers from the filenames
    loaded: set = field(default_factory=set)  # member names already read
    complete: bool = True             # False if some frames were unreadable (still writing)
    meta: dict = field(default_factory=dict)
    load_time: float = 0.0
    masks: List[str] = field(default_factory=list)  # mask file per frame (from each header)

    @property
    def mask_set(self) -> List[str]:
        return sorted(set(m for m in self.masks if m))

    @property
    def n_frames(self) -> int:
        return self.I.shape[0]


def _read_member(src: ScanSource, member: str, zf: Optional[zipfile.ZipFile]) -> bytes:
    if src.kind == "zip":
        return zf.read(member)
    with open(member, "rb") as f:
        return f.read()


def load_frames(src: ScanSource, positions: Iterable[int]):
    """Read only the frames at these positions of src.members (slider positions).

    Returns (q, I (k, nq) float32 with NaN for empty bins, positions read, frame numbers).
    Frames that cannot be read yet (still being written) are left out. q is None if none were read.
    """
    pos = [p for p in sorted(set(int(p) for p in positions)) if 0 <= p < len(src.members)]
    zf = zipfile.ZipFile(src.path) if src.kind == "zip" and pos else None
    q_ref, rows, got, idxs = None, [], [], []
    try:
        now = time.time()
        for p in pos:
            idx, m = src.members[p]
            try:
                if src.kind == "dir" and now - os.path.getmtime(m) < MIN_AGE_S:
                    continue
                arr, md = parse_xy_bytes(_read_member(src, m, zf))
                q = _to_q(arr[:, 0], md)
                nb = md.get("nbpt_rad", "")
                if nb.isdigit() and int(nb) != len(q):
                    raise ValueError("truncated file")
            except (ValueError, OSError, KeyError, zipfile.BadZipFile):
                continue
            if q_ref is None:
                q_ref = q
            elif q.shape != q_ref.shape:
                if len(q) < len(q_ref):
                    continue
                arr = np.column_stack([q_ref, np.interp(q_ref, q, arr[:, 1])])
            I = arr[:, 1].astype(np.float32)
            I[I <= 0] = np.nan
            rows.append(I)
            got.append(p)
            idxs.append(idx)
    finally:
        if zf is not None:
            zf.close()
    I_all = np.vstack(rows) if rows else np.zeros((0, 0), np.float32)
    return (None if q_ref is None else np.asarray(q_ref, float)), I_all, got, idxs


def load_scan(src: ScanSource, prev: Optional[Scan] = None) -> Scan:
    """Load a scan; if `prev` is given, only frames not yet in `prev` are read."""
    t0 = time.time()
    if prev is not None and (prev.source.kind != src.kind or prev.source.path != src.path):
        prev = None
    todo = [(i, m) for i, m in src.members if prev is None or m not in prev.loaded]
    zf = zipfile.ZipFile(src.path) if src.kind == "zip" and todo else None
    q_ref = prev.q if prev is not None else None
    meta = dict(prev.meta) if prev is not None else {}
    new_I, new_s, new_idx, new_names, new_masks = [], [], [], [], []
    complete = True
    try:
        now = time.time()
        for idx, m in todo:
            try:
                if src.kind == "dir" and now - os.path.getmtime(m) < MIN_AGE_S:
                    complete = False
                    continue
                arr, md = parse_xy_bytes(_read_member(src, m, zf))
                q = _to_q(arr[:, 0], md)
                nb = md.get("nbpt_rad", "")
                if nb.isdigit() and int(nb) != len(q):
                    raise ValueError("truncated file")
            except (ValueError, OSError, KeyError, zipfile.BadZipFile):
                complete = False
                continue
            if q_ref is None:
                q_ref, meta = q, md
            elif q.shape != q_ref.shape:
                # half-written file or different binning: retry later if it is the newest one
                if len(q) < len(q_ref):
                    complete = False
                    continue
                arr = np.column_stack([q_ref] + [np.interp(q_ref, q, arr[:, c]) for c in range(1, arr.shape[1])])
            I = arr[:, 1].astype(np.float32)
            s = (arr[:, 2] if arr.shape[1] > 2 else np.sqrt(np.clip(arr[:, 1], 0, None))).astype(np.float32)
            I[I <= 0] = np.nan  # pyFAI writes masked / empty bins as 0
            new_I.append(I)
            new_s.append(s)
            new_idx.append(idx)
            new_names.append(m)
            new_masks.append(mask_from_meta(md))
    finally:
        if zf is not None:
            zf.close()

    if prev is not None:
        I_all = np.vstack([prev.I] + new_I) if new_I else prev.I
        s_all = np.vstack([prev.sigma] + new_s) if new_s else prev.sigma
        idx_all = np.concatenate([prev.frame_idx, np.array(new_idx, dtype=int)])
        loaded = set(prev.loaded) | set(new_names)
        masks_all = list(prev.masks) + new_masks
    else:
        if not new_I:
            raise ValueError(f"no readable frames in {src.path}")
        I_all, s_all = np.vstack(new_I), np.vstack(new_s)
        idx_all = np.array(new_idx, dtype=int)
        loaded = set(new_names)
        masks_all = new_masks
    order = np.argsort(idx_all, kind="stable")
    if np.any(order != np.arange(len(order))):
        I_all, s_all, idx_all = I_all[order], s_all[order], idx_all[order]
        masks_all = [masks_all[i] for i in order]
    return Scan(src.key, src, np.asarray(q_ref, dtype=float), I_all, s_all, idx_all,
                loaded, complete, meta, time.time() - t0, masks_all)
