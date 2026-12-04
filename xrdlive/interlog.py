"""Interaction log: what the user did, written to text files in the background.

One folder per session, `<log dir>/<YYYY-MM-DD_HHMMSS>/`, holding one file per stream and day:

    actions_<date>.log   clicks, settings, typed values, menus, shortcuts, scans opened/loaded/grown,
                         pins, exports, calibrations and Le Bail fits, status-bar messages, dialogs,
                         errors (tracebacks)
    view_<date>.log      every change of the visible x/y range of a plot (pan, zoom, auto range)
    frames_<date>.log    every frame shown (scan, frame, file index, averaging window)
    fits_<date>.log      every peak fit computed in the peak-fit window

Line format (tab-separated): `2026-12-04 14:12:03.123 <TAB> <what> <TAB> <details…>`.
Mouse hover is not logged.

Lines are queued by the GUI thread (no file I/O there) and written by a daemon thread about once a
second. Files of a finished day, and all files of earlier sessions, are gzip-compressed. When the log
folder holds more than `max_mb`, the oldest sessions are deleted (the running one never).
"""
from __future__ import annotations

import gzip
import os
import platform
import queue
import shutil
import sys
import threading
import time
import traceback
from typing import Optional

STREAMS = ("actions", "view", "frames", "fits")
DEFAULT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "logs")
FLUSH_S = 1.0

_current: Optional["InteractionLog"] = None


def log(stream: str, what: str, *details):
    """Queue one line on the running log (no-op when logging is off)."""
    lg = _current
    if lg is not None:
        lg.put(stream, what, *details)


def action(what: str, *details):
    log("actions", what, *details)


def enabled() -> bool:
    return _current is not None


def _fmt_t(t: float) -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t)) + f".{int((t % 1) * 1000):03d}"


def _clean(x) -> str:
    s = x if isinstance(x, str) else (f"{x:.6g}" if isinstance(x, float) else str(x))
    return s.replace("\t", " ").replace("\r", " ").replace("\n", " ⏎ ")


def _gzip(path: str):
    try:
        with open(path, "rb") as fi, gzip.open(path + ".gz", "wb") as fo:
            shutil.copyfileobj(fi, fo)
        os.remove(path)
    except OSError:
        pass


class InteractionLog:
    def __init__(self, base_dir: Optional[str] = None, max_mb: float = 2000.0, header: str = ""):
        self.base = os.path.abspath(base_dir or DEFAULT_DIR)
        t = time.time()
        name = time.strftime("%Y-%m-%d_%H%M%S", time.localtime(t))
        self.dir = os.path.join(self.base, name)
        k = 1
        while os.path.exists(self.dir):
            k += 1
            self.dir = os.path.join(self.base, f"{name}_{k}")
        self.max_mb = max_mb
        self.q: "queue.Queue" = queue.Queue()
        self.files = {}          # stream -> (date, file object, path)
        self.n_lines = 0
        self._stop = threading.Event()
        self._prev_hook = None
        self.th = threading.Thread(target=self._run, name="xrdlive-log", daemon=True)
        self.th.start()
        self.put("actions", "session start", header or "", f"python {platform.python_version()}",
                 f"{platform.system()} {platform.release()}", f"log folder {self.dir}")

    # ------------------------------------------------------------------ public
    def put(self, stream: str, what: str, *details):
        self.q.put((time.time(), stream, what, details))

    def install(self):
        """Make this the log used by log()/action(), and log uncaught exceptions."""
        global _current
        _current = self
        self._prev_hook = sys.excepthook

        def hook(tp, val, tb):
            self.put("actions", "ERROR", "".join(traceback.format_exception(tp, val, tb)))
            (self._prev_hook or sys.__excepthook__)(tp, val, tb)

        sys.excepthook = hook
        return self

    def close(self):
        global _current
        if _current is self:
            _current = None
            if self._prev_hook is not None:
                sys.excepthook = self._prev_hook
        self.put("actions", "session end", f"{self.n_lines + 1} lines")
        self._stop.set()
        self.th.join(5.0)

    def flush(self, timeout: float = 5.0):
        """Wait until everything queued so far is on disk (for tests)."""
        ev = threading.Event()
        self.q.put(ev)
        ev.wait(timeout)

    # ------------------------------------------------------------------ writer thread
    def _run(self):
        try:
            os.makedirs(self.dir, exist_ok=True)
            self._housekeeping()
        except OSError:
            pass
        while True:
            batch = []
            try:
                batch.append(self.q.get(timeout=FLUSH_S))
                while True:
                    batch.append(self.q.get_nowait())
            except queue.Empty:
                pass
            waiters = [b for b in batch if isinstance(b, threading.Event)]
            self._write([b for b in batch if not isinstance(b, threading.Event)])
            for ev in waiters:
                ev.set()
            if self._stop.is_set() and self.q.empty():
                break
        for _, f, _ in self.files.values():
            try:
                f.close()
            except OSError:
                pass

    def _file(self, stream: str, t: float):
        day = time.strftime("%Y-%m-%d", time.localtime(t))
        cur = self.files.get(stream)
        if cur is not None and cur[0] == day:
            return cur[1]
        if cur is not None:          # a new day: close and compress yesterday's file
            cur[1].close()
            _gzip(cur[2])
        path = os.path.join(self.dir, f"{stream}_{day}.log")
        f = open(path, "a", encoding="utf-8", newline="\n")
        self.files[stream] = (day, f, path)
        return f

    def _write(self, batch):
        if not batch:
            return
        used = set()
        for t, stream, what, details in batch:
            try:
                f = self._file(stream, t)
                f.write("\t".join([_fmt_t(t), _clean(what)] + [_clean(d) for d in details]) + "\n")
                used.add(f)
                self.n_lines += 1
            except OSError:
                pass
        for f in used:
            try:
                f.flush()
            except OSError:
                pass

    def _housekeeping(self):
        """Compress the .log files of earlier sessions; drop the oldest sessions above max_mb."""
        try:
            sessions = sorted(d for d in os.listdir(self.base)
                              if os.path.isdir(os.path.join(self.base, d)) and d != os.path.basename(self.dir))
        except OSError:
            return
        sizes = {}
        for d in sessions:
            p = os.path.join(self.base, d)
            tot = 0
            for fn in os.listdir(p):
                fp = os.path.join(p, fn)
                if fn.endswith(".log"):
                    _gzip(fp)
                    fp += ".gz"
                try:
                    tot += os.path.getsize(fp)
                except OSError:
                    pass
            sizes[d] = tot
        total = sum(sizes.values())
        for d in sessions:            # oldest first
            if total <= self.max_mb * 1e6:
                break
            shutil.rmtree(os.path.join(self.base, d), ignore_errors=True)
            total -= sizes[d]
