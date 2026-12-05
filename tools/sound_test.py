"""GUI test of the sound of the Play button (B23). Playback is replaced by a recorder (no noise).

    python tools/sound_test.py SCAN.zip [one_frame.xye]
"""
import os
import sys
import tempfile
import time
import wave

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from xrdlive import sonify  # noqa: E402
from xrdlive.gui import MainWindow  # noqa: E402


def wait(cond, timeout, app):
    t0 = time.time()
    while not cond():
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        if time.time() - t0 > timeout:
            return False
        time.sleep(0.02)
    return True


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    scan = sys.argv[1]
    one = sys.argv[2] if len(sys.argv) > 2 else None
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = tempfile.mkdtemp(prefix="xrdlive_snd_")
    fails = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    def make(folder):
        st = QtCore.QSettings(os.path.join(tmp, f"s{len([f for f in os.listdir(tmp) if f.endswith('.ini')])}.ini"),
                              QtCore.QSettings.IniFormat)
        w = MainWindow(folder, 1.0, 0, None, settings=st)
        w.show()
        played = []
        w.player.play = lambda x, sr=sonify.SR: (played.append(x), True)[1]
        w.player.stop = lambda: played.append("stop")
        return w, played

    w, played = make(scan)
    check(wait(lambda: w.scan is not None, 60, app), "scan loaded")
    nf = w.scan.n_frames
    check(not w.chk_sound.isChecked() and w.spin_hz.value() == 100, "sound off by default, 100 Hz/Å⁻¹")
    w.set_frame(10)
    x = w.hear_frame()
    check(x is not None and x.size == 3 * sonify.SR and played and played[-1] is x, "hear this frame: 3 s")
    w.chk_sound.setChecked(True)
    w.spin_fps.setValue(20)
    w.set_frame(nf - 30)
    played.clear()
    w.btn_play.setChecked(True)
    app.processEvents()
    snd = [p for p in played if not isinstance(p, str)]
    check(snd and abs(snd[-1].size - 30 * sonify.SR / 20) <= 40,
          f"Play with ♪: frames {nf - 30}–{nf - 1} at 20 fps → {snd[-1].size / sonify.SR:.2f} s" if snd else "no sound")
    check(wait(lambda: w.frame < 5, 10, app), "playback wrapped to frame 0")
    snd = [p for p in played if not isinstance(p, str)]
    check(len(snd) >= 2 and abs(snd[-1].size - nf * sonify.SR / 20) <= 60, "the sound starts again with the scan")
    w.btn_play.setChecked(False)
    check(played[-1] == "stop", "Pause stops the sound")
    # fixed pitch scale: twice the Hz per Å⁻¹ doubles the strongest line
    w.set_frame(10)
    f1 = sonify.dominant_hz(w.hear_frame())
    w.spin_hz.setValue(200)
    f2 = sonify.dominant_hz(w.hear_frame())
    check(abs(f2 / f1 - 2) < 0.02, f"Hz/Å⁻¹ 100 → 200: strongest line {f1:.0f} → {f2:.0f} Hz")
    w.spin_hz.setValue(100)
    p1 = w.save_sound(False, os.path.join(tmp, "f.wav"))
    p2 = w.save_sound(True, os.path.join(tmp, "s.wav"))
    with wave.open(p1) as a, wave.open(p2) as b:
        check(a.getnframes() == 3 * sonify.SR and abs(b.getnframes() - nf * sonify.SR / 20) <= 60,
              "WAV export of the frame (3 s) and of the scan")
    w.close()
    w.settings.sync()
    w2 = MainWindow(scan, 1.0, 0, None, settings=QtCore.QSettings(os.path.join(tmp, "s0.ini"), QtCore.QSettings.IniFormat))
    check(w2.chk_sound.isChecked() and w2.spin_fps.value() == 20, "♪ remembered")
    w2.close()
    if one:
        import shutil
        d1 = os.path.join(tmp, "one")
        os.makedirs(d1)
        shutil.copy(one, d1)
        w3, played3 = make(d1)
        check(wait(lambda: w3.scan is not None and w3.scan.n_frames == 1, 60, app), "one-frame scan loaded")
        w3.chk_sound.setChecked(True)
        w3.btn_play.setChecked(True)
        app.processEvents()
        s3 = [p for p in played3 if not isinstance(p, str)]
        check(s3 and s3[-1].size == 3 * sonify.SR, "one frame: Play plays 3 s")
        check(wait(lambda: not w3.btn_play.isChecked(), 6, app), "Play stops after the 3 s")
        w3.close()
    print("ALL OK" if not fails else f"FAILED: {len(fails)}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
