# xrdlive: live XRD scan viewer

Watches an experiment folder and shows new azimuthally integrated XRD scans
(pyFAI `.xye` frames, loose or zipped) as they come in. For each scan you get:

* the 1D pattern of one frame, chosen with a slider, with the y-axis fitted to the
  visible q window, so a changing background never pushes the curve off-screen;
* a frame × q heatmap next to it (click it to jump to a frame);
* toggleable, hkl-labelled reference lines and a stick strip for CeO₂, Pt, Ir, IrO₂ (rutile and hollandite), Ti phases
  (α, β, TiO₂ rutile and anatase, TiH₂) carbon (graphite, diamond, turbostratic C) and polymers (Kapton, PEEK, PTFE, Nafion, PVDF, PE, PP).

See [CONTRACT.md](CONTRACT.md) for exact behaviour and [JOURNAL.md](JOURNAL.md) for
the design notes and change history.

## Install (Windows)

You need Python 3.11–3.14 (`py -0` lists them) and git. Python 3.15 alone is not enough: rietx (gemmi) and h5py have no Windows packages for it yet; install 3.14 next to it with `py install 3.14` (or `winget install -e --id Python.Python.3.14`).

```powershell
git clone <repo-url> xrd_live_viewer
cd xrd_live_viewer
.\install.bat
```

`install.bat` picks a Python 3.14 … 3.11 and creates **one** `.venv` with everything: the viewer (numpy, PySide6, pyqtgraph), h5py (sample positions) and rietx (Le Bail / Rietveld fits). A `.venv` made earlier with another Python (e.g. 3.15) is replaced; the old second environment `.venv-refine` is no longer needed and can be deleted. After a `git pull`, `run_viewer.bat` installs packages that were added.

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
| Background drift | keep *Auto-fit Y* on; for frame-to-frame comparison use *Background: SNIP* and/or *Normalize* |
| Follow one peak | *Normalize: ÷ peak height (or area) in q range*, drag the blue region onto the peak (or zoom to it and press *= view*). Every frame and pin then has that peak at 1, unaffected by Ti. Tick *Peak trace next to heatmap* to see its height (area) against frame |
| Phase info | lines carry hkl labels (toggle *hkl labels*; zoom in to see more); hovering shows phase, hkl, d and I_rel |
| Fewer lines for one phase | The box next to each phase under *Reference phases*: e.g. 30 % hides that phase's reflections weaker than 0.3 of its strongest one, in the pattern, the stick strip and the heatmap (the global *min I* still applies to all) |
| Line / label style | *line width* and *hkl size* (+ *bold*) under *Reference phases* |
| Interaction log | everything you do (clicks, settings, pan/zoom, frames shown, fits, scans, errors; not mouse hover) goes to `logs/<session>/` as `actions`, `view`, `frames`, `fits` text files; *Log my interaction* (Experiment folder) or `--no-log` to switch off, *Open log folder*, `--log-dir D` to put them elsewhere |
| Side panel | click a section header (*Display*, *Compare frames*, …) to collapse it; drag the handle between sections to change their heights (the pin list grows with its section); same in the *Refinement* tab; remembered |
| Lattice parameters | edit `xrdlive/phases.json`, then press *Reload* |
| Live measurement | tick *Follow last frame*; *Auto-open newest scan* switches to new scans |
| Integration mask | shown next to the scan name and in the *Mask* column; turns red if a scan mixes masks |
| Compare diffractograms | *Compare frames*: *Pin current frame* (or P) in any scan, or type frames of the open scan (`0, 40, 80-120:20`) and *Add*. Open other scans and pin more. *offset* makes a waterfall, double-click jumps to a frame, *Export…* saves the curves |
| Average frames | Set *average* −m / +p next to the frame slider (e.g. −2/+3 at frame 15 shows the mean of frames 13–18; the heatmap shows a band). It stays while you browse frames and scans; *Pin current frame* pins the averaged curve and *Fit frame* fits it. Right-click a pin to change its own averaging |
| Same frames in many scans | Select pins, *Pin in other scans…*, type `101-120` in the filter, Enter, *Pin* |
| Same frames in every new scan | In that dialog tick *Also pin these frames in every new scan*; the *auto-pin* checkbox in the panel turns it on and off |
| Samples | The list above the scans has one row per sample folder. Tick the ones to look at (right-click: *Only this sample*); the scan list, automatic pins and auto-open follow. |
| Trends per position | In *Peak fit…* and *Trends…*, box *Positions and scans*: tick *one series per sample position* for a curve (and heatmap) per position (P1 = most scans) and tick which positions to show. *leave out scans* (e.g. `4, 54, 60-62`), or right-click a point / heatmap cell → *Leave out scan*. Aborted scans are left out by default. |
| Motor axis | With a master file, the heatmap has a second y axis on the right: the scanned motor (e.g. h1tz in mm) at each frame; the frame label shows its value too. |
| Sample positions | Read from the Bliss master file in RAW_DATA (found next to PROCESSED_DATA, or set *RAW data* in *Experiment folder*). Scans at the same position (same scanned motor and range, same h1\*, sa\*, n\*, fty, ftz, fzh) get the same *Pos.*: P1 has the most scans; alignment scans are grey. Hover a sample for its positions. |
| Scan list columns | *No.* shows the scan number. Drag column edges to resize, drag headers to reorder, click a header to sort, right-click the header to hide/show columns or fit them. The layout is remembered |
| Crystalline / amorphous along a scan | *Phase character…* (or A) on the open scan: the crystalline, nanocrystalline and amorphous shares of every frame against the scanned motor (a depth profile), the components found across the scan with their best phases, the current frame split by peak width. *Detector check* reads RAW frames through the master: Soller honeycomb, attenuation of the upper module rows, the ripple it leaves in 1D, hot / dead pixels (*Save mask + candidates…*), spottiness and texture of the rings. *Export CSV…* |
| Edit a mask | Detector image (D) → *Edit mask*: start from the header mask (or the loaded one, or empty), brush / rectangle / polygon to mask or unmask (Shift inverts), *Mask q range* (beam stop), *Threshold…* (zero / bright pixels, hot / dead candidates), ↶ ↷; the integrated pattern under the cake follows every change (blue = edited, red = header). *Save mask as…* EDF |
| Hear the pattern | Tick *♪* next to *Play*: the scan is played as sound at the set fps (one frame: 3 s); each q has a fixed pitch (*Hz/Å⁻¹*, default 100: Pt 111 = 277 Hz), so a phase always sounds the same. *♪…*: hear this frame, include the background, save as WAV |
| Mask / integration artefacts | In *Phase character…*, tab *Artefacts*: q ranges that are likely detector features (masked gaps, rings crossing module gaps or the detector edge, rings leaving the unshadowed rows, the Soller honeycomb ripple), shaded in the pattern and heatmap; run *Detector check* to confirm the 1D candidates and to count the ripple. Double-click a row to go there |
| The 2D image of a frame | *Detector image (2D)…* (or D): the RAW frame of the frame you look at, with its own slider, *linked to the main window* or not, and *average −m / +p* of RAW frames; mask off / red overlay / hidden, or *Load mask…* another .edf and *compare header vs loaded mask* (red / blue / purple) or *use* it, log or linear, ÷ T after a detector check; *cake (q × χ) and, under it, the integrated pattern with the header mask and the loaded mask (and the 1D file), q linked to the pattern; rings of the enabled phases, of the suspected artefacts and at the q under the mouse |
| Peak FWHM / amplitude vs scan | *Peak fit…* (or F) opens the analysis window. Set the q range (type it, drag the orange region, or *= view*), the number of end points averaged for the linear background, then tick *fit all pinned frames* and/or give frames (e.g. `15`, average −2/+3) and scans (`101-120`) and press *Fit these scans*. Tick *fit every new scan automatically* to keep it running. Amplitude, FWHM and centre are plotted against scan number with error bars; click a point to open that frame; *Export table…* |
| Pins after a restart | The pinned frames are remembered. At the next start the viewer asks whether to load them again (*Load* / *Not now*); *Not now* keeps them for the right-click menu of the pin list |
| Colour scale | drag the levels in the histogram to the right of the heatmap |

## Phase fitting with rietx

rietx is installed by `install.bat` into the same `.venv` (`install_refine.bat` now just runs `install.bat`).

### In the viewer: the *Refinement (rietx)* tab

The tab sits next to *Data & display*. The viewer runs rietx in a separate process (same `.venv`) in the background.

| What | How |
|---|---|
| Failed calibrations | A calibration with Rwp > 0.35 (or a zero shift beyond ±0.5°) is marked ✖ and never chosen automatically: was it really the CeO₂ pattern? |
| Calibrate on CeO₂ | *Calibrate from standard file…*, then choose the integrated CeO₂ `.xye`. The result is saved in the *Profiles* folder (set one per experiment) and used. |
| Use a given CeO₂ calibration | *Use*: choose it from the list. *Automatic* takes the one matching the scan's mask, wavelength and distance. |
| Check the mask | The frame bar shows `instrument: ✔ CeO2 matches` or, in red, `⚠ CeO2 mask/setup ≠ scan`. The CeO₂ and the scans should be integrated with the same mask; otherwise widths and sizes are approximate. |
| Instrument parameters | Printed in the tab: λ, distance, mask, U V W X Y, zero, Rwp, instrumental FWHM. |
| Fit a frame | Tick the phases (*= shown phases* copies the reference-line toggles), set the q range (*= view* takes the zoomed window), then *Fit frame*. The frame shown is fitted (averaged over the frame-bar window if set). Results in red are UNRELIABLE. The fit (red) and its background (green) are drawn over the pattern. |
| Le Bail or Rietveld | *Method*: Le Bail (free peak intensities: cells, size, strain) or Rietveld (intensities from the crystal structures: also weight fractions; B factors and texture can be fitted). |
| Fit options | Cell fit/fix; Size and Microstrain auto/fit/fix (*auto*: fitted with and without, kept only if > 3 esd or clearly needed by the BIC); Zero shift fix/fit; Background *auto* (rietx picks the number of Chebyshev terms) or a set number. |
| Per-phase options | In the phase table: each phase's own Cell, Size, Strain, B, Texture; '=' follows the fit options. |
| Limits | *Limits…*: per phase a start / fixed **Value** and **Min** / **Max** for a, c, size, strain, scale, B, and for the zero shift. Fit a frame where the phase is strong, *Values from the last fit*, then fix or *Set Min / Max around Value* (± x %). A fit ending on your bound is flagged. |
| Weak phases in scan fits | Tick *hold weak phases at the scan's strongest frame below x %*: frames where a phase has faded are refitted with its cell, size and strain fixed at its strongest frame (amount still fitted), so they cannot run away. |
| Fit whole scans | *Fit scans frame by frame*: *Fit this scan*; or choose the **sample** in the box left of the scan field (*open scan's sample*, a sample by name, or all ticked samples), type its scans (e.g. `1-20`, empty = all) and *Fit these scans*; or *fit every new scan automatically* (new scans of that sample; also refits a scan as it grows; its settings are frozen when you tick it, so you can try other settings or browse another sample meanwhile — untick and tick again to update). Frames: empty = all, or e.g. `0-180:5`; *workers* fit frames in parallel. Every frame fit is saved in the results folder and read back at the next start. |
| Trends | *Trends…*: amount (scale, intensity, wt %), a, c, size, strain and Rwp against the scan number. One point per scan: by default the frame with the most of the chosen phase; or the mean, the last frame, frame N, frame N or the maximum averaged with −/+ neighbouring frames, or every frame of one scan. *Refit all these scans with the current settings* redoes the series with what is set in the tab now. *Heatmap* shows each ticked parameter as a map of frame (y) against scan number (x); click a cell to show that frame. Click a point to show that frame. Each plot has its own y: Shift + wheel (or the wheel over its y axis) zooms it, or type min / max in its header; *auto*, *log*, *fit* (or double-click). The wheel zooms x in all plots (*link x*). *Points & lines ▾* sets point shape and size, line style (incl. steps / none) and thickness, error bars, and saves a PNG. A dashed orange line marks the scan open in the main window. Heatmap *colours*: linear, log, or *log above the minimum* (resolves very small changes on top of a large value, e.g. a); *decades* sets the cutoff below the top. |
| Fits of whole scans | *Fits…* (or *Show the fits frame by frame…* in Trends): the fitted scans in a list and, for the chosen one, the Fit view of each frame with a frame slider (◀ ▶, ← → step over the fitted frames) and a strip of Rwp against frame (✖ fits in red; click to go there). A zoom is kept while you move through the frames. Frames fitted before v0.18 have no saved curves: fit the scan again with the same settings and only those are redone. |
| Judge the fit | *Fit view…* (opens after each fit): observed, calculated, background and each phase filled, reflection ticks with hkl, ▼ peaks no phase explains, ○ calculated peaks not in the data, difference curve, and the checks (✔ ⚠ ✖) with the model comparison. Look at the fit first; the statistics are never enough alone. |

### Command line

**1. Calibrate the instrument** from an integrated CeO₂ pattern of this experiment. Its header
provides the energy, mask and distance. Do this again whenever the setup changes.

```powershell
.venv\Scripts\python -m xrdlive.refine calibrate "\\path\to\CeO2_0000.xye" --plot --out "\\path\to\experiment\instrument_profiles"
```

**2. Check which calibration a scan will use.** It must match the scan's wavelength, mask and
distance, and be the latest one measured before the scan; otherwise a built-in default is used,
with the reason printed.

```powershell
.venv\Scripts\python -m xrdlive.refine profiles --profiles "\\path\to\experiment\instrument_profiles" --for "\\path\to\scan.zip"
```

**3. Le Bail fit of one frame.** Results flagged UNRELIABLE hit the ±2 % cell or 2 nm size limits. Options: `--method lebail|rietveld --cell fit|fix --size auto|fit|fix --strain auto|fit|fix --zero fix|fit --bg auto|N` (Rietveld: `--biso fix|fit --texture none|sh4|sh6`); the quality checks are printed at the end.

```powershell
.venv\Scripts\python -m xrdlive.refine lebail "\\path\to\scan.zip" --frame 80 --phases Pt,Ir --q 4.3,5.6 --median 7 --plot fit.png --profiles "\\path\to\experiment\instrument_profiles"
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

```powershell
.venv\Scripts\python tools\refine_gui_test.py "C:\path\to\scan.zip" "C:\path\to\CeO2.xye" 80
```

```powershell
.venv\Scripts\python tools\scanfit_test.py "C:\path\to\scan.zip"
```

```powershell
.venv\Scripts\python tools\samples_test.py "C:\path\to\PROCESSED_DATA\sample" "C:\path\to\other_scan.zip"
```

```powershell
.venv\Scripts\python tools\phasemin_test.py "C:\path\to\scan.zip"
```

```powershell
.venv\Scripts\python tools\amorph_test.py "C:\path\to\PROCESSED_DATA\06_electrolyzer_Pt_and_Ir_120kV"
```

```powershell
.venv\Scripts\python tools\detview_test.py "C:\path\to\PROCESSED_DATA\06_electrolyzer_Pt_and_Ir_120kV"
```

```powershell
.venv\Scripts\python tools\maskedit_test.py "C:\path\to\PROCESSED_DATA\06_electrolyzer_Pt_and_Ir_120kV"
```

```powershell
.venv\Scripts\python tools\sound_test.py "C:\path\to\scan.zip" "C:\path\to\one_frame.xye"
```

```powershell
.venv\Scripts\python tools\trendplots_test.py "C:\path\to\scan1.zip" "C:\path\to\scan2.zip" "C:\path\to\scan3.zip"
```

```powershell
.venv\Scripts\python tools\series_test.py "C:\path\to\PROCESSED_DATA\sample" "C:\path\to\other_scan.zip" "C:\path\to\calibration"
```

`tools/simulate_live.py SCAN.zip OUT_DIR` writes frames into `OUT_DIR` one by one,
so you can try live mode away from the beamline.
