"""Simulate a running measurement: copy frames out of a scan .zip into a folder
one by one (each file written in two halves, like a slow network writer).

    python tools/simulate_live.py SCAN.zip OUT_DIR [--dt 0.5] [--n 40]

Point the viewer at OUT_DIR (with "Follow last frame" on) to test live updates.
"""
import argparse
import os
import time
import zipfile


def run(zip_path, out_dir, dt=0.5, n=None, prefix_override=None):
    os.makedirs(out_dir, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        names = sorted(m for m in z.namelist() if m.lower().endswith(".xye"))[:n]
        for i, m in enumerate(names):
            data = z.read(m)
            base = os.path.basename(m)
            if prefix_override:
                base = prefix_override + base[base.rfind("_"):]
            p = os.path.join(out_dir, base)
            with open(p, "wb") as f:
                f.write(data[: len(data) // 2])
                f.flush()
                time.sleep(dt / 2)
                f.write(data[len(data) // 2:])
            time.sleep(dt / 2)
            print(f"wrote {i + 1}/{len(names)} {base}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("zip")
    ap.add_argument("out")
    ap.add_argument("--dt", type=float, default=0.5)
    ap.add_argument("--n", type=int, default=None)
    a = ap.parse_args()
    run(a.zip, a.out, a.dt, a.n)
