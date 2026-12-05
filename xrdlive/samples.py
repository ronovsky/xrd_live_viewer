"""Experiment structure: samples, datasets, scans and the sample positions they were measured at.

ESRF / Bliss layout (PROCESSED_DATA mirrors RAW_DATA):

    PROCESSED_DATA/<sample>/<sample>_<dataset>/export/<sample>_<dataset>_<scan>_p4_lima1.zip
    RAW_DATA/<sample>/<sample>_<dataset>/<sample>_<dataset>.h5      (Bliss master: one entry "N.1" per scan)

The sample, dataset and scan number come from the scan's name. The motor positions come from the
master file of the dataset in RAW_DATA (``N.1/instrument/positioners``: a number for a motor that did
not move, an array for a scanned one). The PROCESSED_DATA copy of the master only links to RAW_DATA;
when that link does not resolve here, RAW_DATA is looked for next to PROCESSED_DATA (also a sample
folder renamed ``<sample>_PROCESSED_DATA`` next to ``<sample>`` / ``<sample>_RAW_DATA``) and in the
folders set by hand. Without motor values the scan titles (``ascan h1tz -3.578 -3.278 60 5``) still
give the scanned motor and its range.

A *position* is a set of scans with the same scanned motor(s) and the same fixed motor values (within a
tolerance), over the motors that matter (default h1*, sa*, n*, fty, ftz, fzh). The scanned ranges must be
as wide (within the tolerance) and overlap: a range moved by less than its width (re-centred on the same
layer) is the same position, a range moved further (another layer) is not.
Positions are numbered by how many scans they have (P1 = most): repeated measurements come first,
alignment scans (one or two instances) last.

Reading HDF5 is file I/O: call it from a worker thread.
"""
from __future__ import annotations

import fnmatch
import json
import os
import re
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

KEY_RE = re.compile(r"^(?P<sample>.+?)_(?P<dataset>\d{4})_(?P<scan>\d{4,5})_p\d")
DEFAULT_MOTORS = ("h1*", "sa*", "n*", "fty", "ftz", "fzh")
POS_TOL = 0.005          # mm / deg: motors closer than this are at the same position
MIN_REPEATS = 3          # positions with fewer scans are "rare" (alignment, aborted, tests)
SCAN_CMDS_REL = ("dscan", "d2scan", "d3scan", "dmesh", "lineup")


def parse_key(key: str) -> Tuple[str, str, Optional[int]]:
    """(sample, dataset, scan number) from a scan name like 06_x_0001_0042_p4_lima1."""
    m = KEY_RE.match(key)
    if m:
        return m.group("sample"), m.group("dataset"), int(m.group("scan"))
    m = re.match(r"^(.*?)_(\d{3,6})(?:_.*)?$", key)
    if m:
        return m.group(1), "", int(m.group(2))
    return key, "", None


def dataset_dir(path: str) -> str:
    """Folder of the dataset a scan file / folder belongs to (the parent of export/)."""
    d = path if os.path.isdir(path) else os.path.dirname(path)
    if os.path.basename(d).lower() == "export":
        d = os.path.dirname(d)
    return d


def master_candidates(dsdir: str, sample: str, dataset: str, raw_dirs: Sequence[str] = ()) -> List[str]:
    """Where the Bliss master of a dataset may be, best first (RAW_DATA before the PROCESSED copy)."""
    ds_name = os.path.basename(dsdir.rstrip("\\/")) or (f"{sample}_{dataset}" if dataset else sample)
    fname = ds_name + ".h5"
    out = []
    parts = os.path.normpath(dsdir).split(os.sep)
    for i, p in enumerate(parts):
        alts = []
        if p == "PROCESSED_DATA":
            alts = ["RAW_DATA"]
        elif p.endswith("_PROCESSED_DATA"):
            stem = p[: -len("_PROCESSED_DATA")]
            alts = [stem + "_RAW_DATA", stem]
        for a in alts:
            q = parts[:i] + [a] + parts[i + 1:]
            out.append(os.sep.join(q + [fname]))
    for r in raw_dirs or ():
        if r:
            out += [os.path.join(r, sample, ds_name, fname), os.path.join(r, ds_name, fname)]
    out.append(os.path.join(dsdir, fname))     # PROCESSED copy (its links work at the beamline)
    seen, uniq = set(), []
    for p in out:
        k = os.path.normcase(os.path.abspath(p))
        if k not in seen:
            seen.add(k)
            uniq.append(p)
    return uniq


def find_master(dsdir: str, sample: str, dataset: str, raw_dirs: Sequence[str] = ()) -> Optional[str]:
    for p in master_candidates(dsdir, sample, dataset, raw_dirs):
        if os.path.isfile(p):
            return p
    return None


def _num(tok: str) -> Optional[float]:
    try:
        return float(tok)
    except ValueError:
        return None


def parse_title(title: str) -> dict:
    """Bliss scan command: {'cmd', 'motors': {name: (start, stop)}, 'intervals', 'count_time', 'relative'}."""
    toks = (title or "").split()
    out = dict(cmd=toks[0] if toks else "", motors={}, intervals=None, count_time=None,
               relative=bool(toks) and toks[0] in SCAN_CMDS_REL)
    i = 1
    nums = []
    while i < len(toks):
        t = toks[i]
        if _num(t) is None and i + 2 < len(toks) and _num(toks[i + 1]) is not None and _num(toks[i + 2]) is not None:
            out["motors"][t] = (_num(toks[i + 1]), _num(toks[i + 2]))
            i += 3
            if out["cmd"].endswith("mesh") and i < len(toks) and _num(toks[i]) is not None:
                i += 1     # mesh: points per motor follow each motor
            continue
        if _num(t) is not None:
            nums.append(_num(t))
        i += 1
    if nums:
        out["count_time"] = nums[-1]
        if len(nums) >= 2:
            out["intervals"] = int(nums[-2]) if float(nums[-2]).is_integer() else None
    return out


def _decode(v) -> str:
    if isinstance(v, bytes):
        return v.decode("utf-8", "replace")
    if isinstance(v, np.ndarray) and v.shape == ():
        return _decode(v[()])
    return str(v)


def read_master(path: str, motors: Sequence[str] = DEFAULT_MOTORS) -> Dict[int, dict]:
    """Per scan of a Bliss master: title, start, end reason, the scanned motors and their range
    (requested range from the title for absolute scans, actual first value for relative ones) and the
    fixed motors matching `motors`. Missing motor values (an unresolved link) → from the title only."""
    import h5py
    out: Dict[int, dict] = {}
    with h5py.File(path, "r", locking=False) as f:
        for name in f.keys():
            m = re.match(r"^(\d+)\.(\d+)$", name)
            if not m or m.group(2) != "1":
                continue
            e = f[name]
            info = dict(scan=int(m.group(1)), title="", start="", end_reason="", scanned={}, fixed={},
                        source="title", npts=None, axis={}, units={})
            for k, dst in (("title", "title"), ("start_time", "start"), ("end_reason", "end_reason")):
                try:
                    info[dst] = _decode(e[k][()])
                except Exception:
                    pass
            t = parse_title(info["title"])
            info["cmd"], info["count_time"] = t["cmd"], t["count_time"]
            pos = None
            try:
                pos = e["instrument/positioners"]
                names = list(pos.keys())
            except Exception:
                names = []
            if names:
                info["source"] = "motors"
                for n in names:
                    scanned = n in t["motors"]
                    if not scanned and not any(fnmatch.fnmatchcase(n, p) for p in motors):
                        continue
                    try:
                        v = pos[n][()]
                    except Exception:
                        continue
                    if isinstance(v, (bytes, str)):
                        continue
                    a = np.atleast_1d(np.asarray(v, float))
                    if a.size == 0 or not np.all(np.isfinite(a[:1])):
                        continue
                    if a.size > 1 or scanned:
                        info["npts"] = max(info["npts"] or 0, int(a.size))
                        info["axis"][n] = [round(float(x), 7) for x in a]      # value at each scan point
                        try:
                            u = pos[n].attrs.get("units", "")
                            info["units"][n] = u.decode() if isinstance(u, bytes) else str(u)
                        except Exception:
                            pass
                        if n in t["motors"]:
                            s0, s1 = t["motors"][n]
                            if t["relative"]:
                                s0, s1 = float(a[0]), float(a[0]) + (s1 - s0)
                        else:
                            s0, s1 = float(a[0]), float(a[-1])
                        info["scanned"][n] = (float(s0), float(s1))
                    else:
                        info["fixed"][n] = float(a[0])
            else:
                for n, (s0, s1) in t["motors"].items():
                    info["scanned"][n] = (float(s0), float(s1))
                    if t["intervals"] and not t["relative"] and not t["cmd"].endswith("mesh"):
                        info["axis"][n] = [float(x) for x in np.linspace(s0, s1, t["intervals"] + 1)]
            out[info["scan"]] = info
    return out


def helper_python() -> Optional[str]:
    """The older second environment (.venv-refine, before v0.23), which may have h5py when the viewer's
    own .venv was made with Python 3.15 (no h5py package): kept so such an install still works."""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for p in (os.path.join(root, ".venv-refine", "Scripts", "python.exe"),
              os.path.join(root, ".venv-refine", "bin", "python")):
        if os.path.isfile(p) and os.path.abspath(p) != os.path.abspath(sys.executable):
            return p
    return None


def read_master_any(path: str, motors: Sequence[str] = DEFAULT_MOTORS, timeout: float = 120.0) -> Dict[int, dict]:
    """read_master here if h5py imports, else in .venv-refine's Python (`python -m xrdlive.samples`)."""
    try:
        import h5py  # noqa: F401
    except ImportError:
        py = helper_python()
        if py is None:
            raise ImportError("h5py is not installed: run install.bat once (one environment with h5py and "
                              "rietx, Python 3.11–3.14)")
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        r = subprocess.run([py, "-m", "xrdlive.samples", path, ",".join(motors)], capture_output=True, text=True,
                           encoding="utf-8", timeout=timeout, creationflags=flags,
                           cwd=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
        if r.returncode != 0:
            tail = (r.stderr or r.stdout or "").strip().splitlines()[-1:] or ["?"]
            if "No module named 'h5py'" in tail[0]:
                raise ImportError("h5py is not installed: run install.bat once (one environment with h5py and "
                                  "rietx, Python 3.11–3.14)")
            raise RuntimeError(f"reading the master in .venv-refine failed: {tail[0]}")
        return {int(k): v for k, v in json.loads(r.stdout).items()}
    return read_master(path, motors)


def _same(a: dict, b: dict, tol: float) -> bool:
    if set(a["scanned"]) != set(b["scanned"]):
        return False
    for n, (s0, s1) in a["scanned"].items():
        t0, t1 = b["scanned"][n]
        if abs(abs(s1 - s0) - abs(t1 - t0)) > tol:                      # not as wide
            return False
        if min(max(s0, s1), max(t0, t1)) - max(min(s0, s1), min(t0, t1)) <= tol:   # no overlap
            if abs(s0 - t0) > tol or abs(s1 - t1) > tol:                # (zero-width ranges: same start)
                return False
    for n in set(a["fixed"]) & set(b["fixed"]):
        if abs(a["fixed"][n] - b["fixed"][n]) > tol:
            return False
    return True


def fmt_value(v: float) -> str:
    """A motor value as the beamline shows it: up to 4 decimals, no trailing zeros."""
    t = f"{v:.4f}".rstrip("0").rstrip(".")
    return "0" if t in ("-0", "") else t


def _range(rs: Sequence[Tuple[float, float]]) -> Tuple[float, float]:
    """Union of scan ranges in the direction of the first."""
    lo, hi = min(min(r) for r in rs), max(max(r) for r in rs)
    return (lo, hi) if rs[0][0] <= rs[0][1] else (hi, lo)


def group_positions(infos: Dict[object, dict], tol: float = POS_TOL) -> List[dict]:
    """Group scans (key -> info from read_master) into positions, most scans first.

    Returns [{id: "P1", keys: [...], scanned, fixed, n, rare, label, shifted, differ}]: `scanned` is the
    union of the scans' ranges (`shifted` names motors whose range moved between the scans), `fixed` the
    first scan's values, `differ` the motors (scanned or fixed) that differ between positions. The label
    names only the scanned motors and those in `differ`."""
    groups: List[dict] = []
    for key, info in sorted(infos.items(), key=lambda kv: (kv[1].get("dataset", ""), kv[1].get("scan") or 0)):
        for g in groups:
            if _same(g["ref"], info, tol):
                g["keys"].append(key)
                g["infos"].append(info)
                break
        else:
            groups.append(dict(ref=info, keys=[key], infos=[info]))
    groups.sort(key=lambda g: (-len(g["keys"]), str(g["keys"][0])))
    for g in groups:
        g["scanned"] = {n: _range([i["scanned"][n] for i in g["infos"]]) for n in g["ref"]["scanned"]}
        g["shifted"] = sorted(n for n in g["ref"]["scanned"]
                              if any(abs(i["scanned"][n][0] - g["ref"]["scanned"][n][0]) > tol for i in g["infos"]))
    # motors whose fixed value or scanned range differs between positions
    allm = sorted({n for g in groups for n in g["ref"]["fixed"]})
    differ = [n for n in allm
              if np.ptp([g["ref"]["fixed"][n] for g in groups if n in g["ref"]["fixed"]] or [0.0]) > tol]
    alls = sorted({n for g in groups for n in g["scanned"]})
    differ_s = [n for n in alls
                if len(groups) > 1 and any(n not in g["scanned"] for g in groups)
                or np.ptp([g["scanned"][n][0] for g in groups if n in g["scanned"]] or [0.0]) > tol
                or np.ptp([g["scanned"][n][1] for g in groups if n in g["scanned"]] or [0.0]) > tol]
    out = []
    for i, g in enumerate(groups):
        ref = g["ref"]
        parts = [f"{n} {s0:.4g}→{s1:.4g}" + (" (shifted)" if n in g["shifted"] else "")
                 for n, (s0, s1) in sorted(g["scanned"].items())]
        parts += [f"{n} {ref['fixed'][n]:.4g}" for n in differ if n in ref["fixed"]]
        if not ref["scanned"] and not parts:
            parts = [ref.get("cmd") or "no motor"]
        out.append(dict(id=f"P{i + 1}", keys=list(g["keys"]), scanned=dict(g["scanned"]),
                        fixed=dict(ref["fixed"]), n=len(g["keys"]), rare=len(g["keys"]) < MIN_REPEATS,
                        shifted=list(g["shifted"]), differ=differ_s + differ, label=" · ".join(parts)))
    return out


def motor_parts(scanned: Dict[str, Sequence[float]], fixed: Dict[str, float],
                differ: Sequence[str] = ()) -> List[Tuple[str, bool]]:
    """[(text, changes between positions)] for all motors of a scan or position: scanned motors first,
    then the motors that differ between positions, then the rest (alphabetical within each)."""
    dset = set(differ)
    out = [(f"{n} {fmt_value(r[0])}→{fmt_value(r[1])}", n in dset) for n, r in sorted(scanned.items())]
    rest = [n for n in sorted(fixed) if n not in scanned]
    out += [(f"{n} {fmt_value(fixed[n])}", True) for n in rest if n in dset]
    out += [(f"{n} {fmt_value(fixed[n])}", False) for n in rest if n not in dset]
    return out


def motor_html(scanned: Dict[str, Sequence[float]], fixed: Dict[str, float], differ: Sequence[str] = (),
               sep: str = " · ") -> str:
    """motor_parts as HTML: the motors that change between positions in bold."""
    import html
    return sep.join(f"<b>{html.escape(t)}</b>" if b else html.escape(t) for t, b in motor_parts(scanned, fixed, differ))


def scan_infos_from_names(keys: Sequence[str]) -> Dict[str, dict]:
    """Minimal infos when there is no master file: sample / dataset / scan from the names only."""
    out = {}
    for k in keys:
        s, d, n = parse_key(k)
        out[k] = dict(sample=s, dataset=d, scan=n, title="", scanned={}, fixed={}, source="name")
    return out


def build_structure(sources: Dict[str, object], raw_dirs: Sequence[str] = (), motors: Sequence[str] = DEFAULT_MOTORS,
                    tol: float = POS_TOL, cache: Optional[dict] = None) -> Dict[str, dict]:
    """Samples of the discovered scans with their positions.

    {sample: {"keys": [...], "datasets": {dataset: master path or ""}, "infos": {key: info},
              "positions": [...], "pos_of": {key: "P1"}, "source": "motors" | "title" | "name"}}
    `cache` (dict kept by the caller) holds the masters read so far by (path, mtime).
    """
    cache = {} if cache is None else cache
    by_ds: Dict[tuple, List[str]] = {}
    for k, src in sources.items():
        s, d, n = parse_key(k)
        by_ds.setdefault((s, d, dataset_dir(getattr(src, "path", ""))), []).append(k)
    out: Dict[str, dict] = {}
    for (s, d, dsdir), keys in sorted(by_ds.items()):
        smp = out.setdefault(s, dict(keys=[], datasets={}, infos={}, positions=[], pos_of={}, source="name"))
        smp["keys"] += keys
        path = find_master(dsdir, s, d, raw_dirs) if dsdir else None
        smp["datasets"][d] = path or ""
        if dsdir and not path:
            smp.setdefault("errors", []).append(
                f"dataset {d}: no master file; looked for " + "; ".join(master_candidates(dsdir, s, d, raw_dirs)))
        scans = {}
        if path:
            try:
                mt = os.path.getmtime(path)
                ck = (os.path.normcase(os.path.abspath(path)), mt, tuple(motors))
                if ck not in cache:
                    for old in [c for c in cache if c[0] == ck[0]]:
                        cache.pop(old, None)
                    cache[ck] = read_master_any(path, motors)
                scans = cache[ck]
            except ImportError as e:
                smp.setdefault("errors", []).append(str(e) or "h5py is not installed")
            except Exception as e:     # noqa: BLE001 - a master being written may be unreadable for a moment
                smp.setdefault("errors", []).append(f"{os.path.basename(path)}: {type(e).__name__}: {e}")
        for k in keys:
            _, _, n = parse_key(k)
            info = dict(scans.get(n) or dict(scan=n, title="", scanned={}, fixed={}, source="name"))
            info.update(sample=s, dataset=d)
            smp["infos"][k] = info
    for s, smp in out.items():
        srcs = {i.get("source") for i in smp["infos"].values()}
        smp["source"] = "motors" if "motors" in srcs else ("title" if "title" in srcs else "name")
        known = {k: i for k, i in smp["infos"].items() if i.get("source") != "name"}
        smp["positions"] = group_positions(known, tol) if known else []
        smp["pos_of"] = {k: p["id"] for p in smp["positions"] for k in p["keys"]}
    return out


if __name__ == "__main__":
    # helper for viewers whose Python has no h5py: print a master's scans as JSON
    out = read_master(sys.argv[1], [m for m in (sys.argv[2] if len(sys.argv) > 2 else "").split(",") if m]
                      or DEFAULT_MOTORS)
    sys.stdout.write(json.dumps({str(k): v for k, v in out.items()}))
