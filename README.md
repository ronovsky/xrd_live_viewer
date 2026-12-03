# xrdlive: live XRD scan viewer

Watches an experiment folder and shows new azimuthally integrated XRD scans
(pyFAI `.xye` frames, loose or zipped) as they come in. For each scan you get:

* the 1D pattern of one frame, chosen with a slider, with the y-axis fitted to the
  visible q window, so a changing background never pushes the curve off-screen;
* a frame × q heatmap next to it (click it to jump to a frame);
* toggleable, hkl-labelled reference lines and a stick strip for Pt, Ir, IrO₂ (rutile and hollandite), Ti phases
  (α, β, TiO₂ rutile and anatase, TiH₂) and carbon (graphite, diamond, turbostratic C).

See [CONTRACT.md](CONTRACT.md) for exact behaviour and [JOURNAL.md](JOURNAL.md) for
the design notes and change history.

## Install (Windows)

You need Python 3.10 or newer (`py --version`) and git.

```powershell
git clone <repo-url> xrd_live_viewer
cd xrd_live_viewer
.\install.bat
```

`install.bat` creates a `.venv` folder and installs numpy, PySide6 and pyqtgraph.

## Run

```powershell
.\run_viewer.bat "\\server\visitor\ma7305\id31\20261201\PROCESSED_DATA"
```

You can also run it with no argument and choose the folder in the app (`…` button).
The app remembers the last folder and settings. Other options:

```powershell
.\run_viewer.bat FOLDER --poll 2 --depth 3 --phases my_phases.json
```

Several folders can be given separated by `;`, and a single `.zip` also works.

## Using it

| Action | How |
|---|---|
| Step frames | slider, ◀ ▶, ← →, PgUp/PgDn (±10), Home/End |
| Play | Space or *Play* (set fps next to it) |
| Zoom q | drag a box in the pattern; the heatmap follows. Double-click resets |
| Pick frame in heatmap | click, or drag the red line |
| Background drift | keep *Auto-fit Y* on; for frame-to-frame comparison use *Normalized* or *Bg-subtracted (SNIP)* |
| Phase info | lines carry hkl labels (toggle *hkl labels*; zoom in to see more); hovering shows phase, hkl, d and I_rel |
| Lattice parameters | edit `xrdlive/phases.json`, then press *Reload* |
| Live measurement | tick *Follow last frame*; *Auto-open newest scan* switches to new scans |
| Integration mask | shown next to the scan name and in the *Mask* column; turns red if a scan mixes masks |
| Colour scale | drag the levels in the histogram to the right of the heatmap |

## Phase fitting with rietx (optional, command line)

Needs Python 3.11 or newer. Install once, into a separate `.venv-refine`:

```powershell
.\install_refine.bat
```

**1. Calibrate the instrument** from an integrated CeO₂ pattern of this experiment. Its header
provides the energy, mask and distance. Do this again whenever the setup changes.

```powershell
.venv-refine\Scripts\python -m xrdlive.refine calibrate "\\path\to\CeO2_0000.xye" --plot --out "\\path\to\experiment\instrument_profiles"
```

**2. Check which calibration a scan will use.** It must match the scan's wavelength, mask and
distance, and be the latest one measured before the scan; otherwise a built-in default is used,
with the reason printed.

```powershell
.venv-refine\Scripts\python -m xrdlive.refine profiles --profiles "\\path\to\experiment\instrument_profiles" --for "\\path\to\scan.zip"
```

**3. Le Bail fit of one frame.** Results flagged UNRELIABLE hit the ±2 % cell or 2 nm size limits.

```powershell
.venv-refine\Scripts\python -m xrdlive.refine lebail "\\path\to\scan.zip" --frame 80 --phases Pt,Ir --q 4.3,5.6 --median 7 --plot fit.png --profiles "\\path\to\experiment\instrument_profiles"
```

Details: [CONTRACT.md §6](CONTRACT.md).

## Update

```powershell
git pull
```

## Tests

```powershell
.venv\Scripts\python tests\test_core.py
```

```powershell
.venv\Scripts\python tools\smoke_test.py "C:\path\to\scan.zip"
```

```powershell
.venv\Scripts\python tools\live_test.py "C:\path\to\scan.zip"
```

`tools/simulate_live.py SCAN.zip OUT_DIR` writes frames into `OUT_DIR` one by one,
so you can try live mode away from the beamline.
