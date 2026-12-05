"""Diffraction patterns as sound: the pattern is used as the amplitude spectrum of the sound.

Choices made so that it sounds acceptable and comparable:

* **Fixed scale: f = k · q** (k = *Hz per Å⁻¹*, default 100 Hz/Å⁻¹, so Pt 111 at q 2.774 is 277 Hz). A
  linear map keeps the ratios between reflections, so a phase has the same "chord" (timbre) in every
  scan; a wider measured q range only adds higher partials, and the pitch never depends on the range.
* **Background removed** (SNIP, 0.3 Å⁻¹ window) by default: the smooth background and broad halos would
  otherwise be a loud low rumble / hiss over the peaks. *with background* keeps them.
* **Square-root amplitude**: intensities span decades; √I keeps weak reflections audible without the
  strongest peak drowning everything (loudness perception is compressive too).
* **Band limits** 30 Hz … 16 kHz; reflections mapped outside are left out.
* **Random phases** (fixed per frame, reproducible): a peak of width Δq becomes a narrow band of
  k·Δq Hz, a slightly shimmering tone; sharp crystalline peaks sound like clean tones, broad nano peaks
  and halos (with background on) like coloured noise.
* **Fades** of 20 ms at the ends; peak level −3 dBFS. A scan is one sound with a segment per frame
  (overlap-added Hann windows, 1 / fps s apart) and one normalisation for the whole scan, so louder frames
  sound louder.
"""
from __future__ import annotations

import wave
from typing import Optional

import numpy as np

from .processing import fill_nan, snip

SR = 44100
HZ_PER_Q = 100.0
F_MIN, F_MAX = 30.0, 16000.0
BG_WINDOW_Q = 0.3
FADE_S = 0.02
PEAK = 10 ** (-3 / 20)


def amplitude(q, I, background: bool = False) -> np.ndarray:
    """Spectral amplitude from a pattern (or frames): √ of the background-subtracted (or raw) intensity."""
    Y = fill_nan(np.atleast_2d(np.asarray(I, float)))
    if not background:
        dq = float(np.median(np.diff(q)))
        Y = Y - np.minimum(snip(Y, max(1, int(round(BG_WINDOW_Q / dq)))), Y)
    else:
        Y = Y - np.nanmin(Y, axis=1, keepdims=True)
    A = np.sqrt(np.clip(Y, 0, None))
    return A[0] if np.ndim(I) == 1 else A


def _segment(q, A, n: int, sr: int, hz_per_q: float, seed: int) -> np.ndarray:
    """n samples whose amplitude spectrum is A(q) at f = hz_per_q · q (random phases)."""
    f = np.fft.rfftfreq(n, 1.0 / sr)
    qq = f / hz_per_q
    amp = np.interp(qq, q, A, left=0.0, right=0.0)
    amp[(f < F_MIN) | (f > F_MAX)] = 0.0
    ph = np.random.default_rng(seed).uniform(0, 2 * np.pi, f.size)
    return np.fft.irfft(amp * np.exp(1j * ph), n)


def _fade(x: np.ndarray, sr: int) -> np.ndarray:
    k = min(int(FADE_S * sr), x.size // 2)
    if k > 1:
        r = np.linspace(0, 1, k)
        x[:k] *= r
        x[-k:] *= r[::-1]
    return x


def _norm(x: np.ndarray) -> np.ndarray:
    m = float(np.max(np.abs(x))) if x.size else 0.0
    return (x * (PEAK / m)).astype(np.float32) if m > 0 else x.astype(np.float32)


def frame_sound(q, I, duration: float = 3.0, hz_per_q: float = HZ_PER_Q, background: bool = False,
                sr: int = SR, seed: int = 0) -> np.ndarray:
    """One pattern as a sound of `duration` seconds (float32, −3 dBFS peak)."""
    A = amplitude(q, I, background)
    x = _segment(np.asarray(q, float), A, int(round(duration * sr)), sr, hz_per_q, seed)
    return _norm(_fade(x, sr))


def scan_sound(q, frames, fps: float, hz_per_q: float = HZ_PER_Q, background: bool = False,
               sr: int = SR) -> np.ndarray:
    """Frames as one sound, 1 / fps s per frame (Hann-windowed segments of 2 / fps s, overlap-added)."""
    q = np.asarray(q, float)
    A = amplitude(q, frames, background)
    A = np.atleast_2d(A)
    hop = max(64, int(round(sr / fps)))
    n = 2 * hop
    win = np.hanning(n)
    out = np.zeros(hop * (A.shape[0] + 1))
    for i, a in enumerate(A):
        out[i * hop:i * hop + n] += win * _segment(q, a, n, sr, hz_per_q, seed=i)
    out = out[hop // 2: hop // 2 + hop * A.shape[0]]
    return _norm(_fade(out, sr))


def to_pcm16(x: np.ndarray) -> bytes:
    return (np.clip(x, -1, 1) * 32767).astype("<i2").tobytes()


def write_wav(path: str, x: np.ndarray, sr: int = SR) -> None:
    with wave.open(path, "wb") as w:
        w.setnchannels(1)
        w.setsampwidth(2)
        w.setframerate(sr)
        w.writeframes(to_pcm16(x))


def dominant_hz(x: np.ndarray, sr: int = SR) -> float:
    """Frequency of the strongest spectral line (for tests and the status text)."""
    s = np.abs(np.fft.rfft(x))
    return float(np.fft.rfftfreq(x.size, 1.0 / sr)[int(np.argmax(s))])


class Player:
    """Plays float32 mono sound through Qt Multimedia (part of PySide6); silent if no output device."""

    def __init__(self, parent=None):
        self.parent = parent
        self.sink = None
        self.buf = None
        self.error: Optional[str] = None

    def available(self) -> bool:
        try:
            from PySide6.QtMultimedia import QMediaDevices
            return not QMediaDevices.defaultAudioOutput().isNull()
        except Exception as e:  # noqa: BLE001
            self.error = str(e)
            return False

    def play(self, x: np.ndarray, sr: int = SR) -> bool:
        self.stop()
        try:
            from PySide6.QtCore import QBuffer, QByteArray, QIODevice
            from PySide6.QtMultimedia import QAudioFormat, QAudioSink, QMediaDevices
        except Exception as e:  # noqa: BLE001
            self.error = f"Qt Multimedia not available: {e}"
            return False
        dev = QMediaDevices.defaultAudioOutput()
        if dev.isNull():
            self.error = "no audio output device"
            return False
        fmt = QAudioFormat()
        fmt.setSampleRate(sr)
        fmt.setChannelCount(1)
        fmt.setSampleFormat(QAudioFormat.SampleFormat.Int16)
        self.data = QByteArray(to_pcm16(x))
        self.buf = QBuffer(self.parent)
        self.buf.setData(self.data)
        self.buf.open(QIODevice.ReadOnly)
        self.sink = QAudioSink(dev, fmt, self.parent)
        self.sink.start(self.buf)
        self.error = None
        return True

    def stop(self):
        if self.sink is not None:
            try:
                self.sink.stop()
            except Exception:  # noqa: BLE001
                pass
            self.sink.deleteLater()
            self.sink = None
        if self.buf is not None:
            self.buf.close()
            self.buf = None
