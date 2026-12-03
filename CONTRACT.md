# xrdlive — contract

What the program promises, what it expects, and what it deliberately does not do.
Each change to behaviour must update this file **and** add an entry to `JOURNAL.md`.

Version covered: **0.3.0** (2026-12-03)

---

## 1. Purpose

A Windows desktop viewer that watches an experiment folder, picks up new
azimuthally integrated XRD scans automatically (including scans that are still
being measured), and shows each scan as

* a 1D pattern I(q) for one frame, chosen with a slider, and
* a frame × q heatmap of the whole scan, side by side,

with toggleable reference lines for the catalyst / PTL / carbon phases expected
in PEM-electrolyser MEAs.

## 2. Inputs

| Item | Requirement |
|---|---|
| Frame files | Text patterns `*.xye`, `*.xy` or `*.dat`; header lines start with `#`; ≥ 2 numeric columns (x, I[, σ]). pyFAI `# key = value` headers are read. |
| x unit | `q_A^-1` (default), `q_nm^-1`, or `2th_deg`/`2th_rad` (then `poni.wavelength` must be in the header). Everything is shown in q (Å⁻¹). |
| Frame naming | `<prefix>_<index>.<ext>`, index = 3–6 digits. All files with the same `<prefix>` form one scan; frames are ordered by index. A file without an index is a one-frame scan. |
| Containers | Frames may be loose in a folder **or** inside a `.zip` (as delivered, e.g. `02_ex_situ_MEAs_0001_0160_p4_lima1.zip`). A zip may hold several scans. |
| Folder | One or more root folders (`;`-separated) searched down to *depth* subfolder levels (default 4). A `.zip` path may be given directly instead of a folder. |
| Masked bins | Intensity ≤ 0 (pyFAI dummy) is treated as missing and linearly interpolated **for display**. Raw data are never modified on disk. |
| Phase DB | `xrdlive/phases.json` (or `--phases FILE`): lattice + atoms, or explicit d-spacing sticks. |

## 3. Behaviour

**B1 — Discovery.** The folder is polled every *poll* seconds (default 3 s) in a
background thread. The GUI never blocks on the file system. Polling (not OS file
notifications) is used on purpose: it also works on SMB/NFS shares.

**B2 — Duplicates.** If the same `<prefix>` is found more than once (e.g. a zip
next to its extracted folder), the copy with more frames wins; on a tie the loose
folder wins because it can still grow.

**B3 — Scan list.** Newest first (by file modification time), with frame count,
time and source type. Clicking opens a scan.

**B4 — Auto-open newest.** With *Auto-open newest scan* on, a scan that appears
after start-up is opened automatically. At start-up, the newest scan is opened.

**B5 — Live growth.** The open scan is re-checked on every poll; only new frames
are read (incremental). A frame is accepted only when it is complete:
loose file older than 1 s (`MIN_AGE_S`), row count matching pyFAI `nbpt_rad` when
present, and the same number of points as the scan's first frame. Rejected frames are
retried on the next poll. With *Follow last frame* on, the slider jumps to the newest
frame on each update.

**B6 — Frame navigation.** Slider, ◀/▶, ←/→ (±1), PgUp/PgDn (±10), Home/End,
Space = play/pause, click or drag the red line in the heatmap.

**B7 — y-range follows the data (background drift).** With *Auto-fit Y to visible q
window* on (default), the y-range is recomputed on every frame change and
every q-zoom/pan as min…max (+4 % padding) of the displayed curve(s) **inside the
visible q window only**. Invariant: *the displayed curve of the current frame is
never outside the plot in the visible q window* (checked in `tools/smoke_test.py`
for every frame × every intensity mode).

**B8 — Intensity modes** (apply to both the pattern and the heatmap):
1. Raw.
2. Normalized: each frame ÷ its own median over all q.
3. Background-subtracted: I − SNIP background (LLS-transformed SNIP, window set in Å⁻¹, default 0.40).
4. Bg-subtracted + normalized: (I − SNIP) ÷ frame median.

Optional: log₁₀ of the pattern and/or the heatmap (non-positive values are clipped to
a small positive floor), SNIP background overlay (modes 1–2), and an overlay of any other
frame of the same scan (grey) for comparison.

**B9 — Heatmap.** Frame (vertical, frame 0 at top) × q; same processing as the
pattern; q axis linked to the pattern; colour levels from the 1st–99.7th percentile,
adjustable in the histogram widget; levels are kept while a live scan grows.

**B10 — Reference phases.** One toggle per phase. Enabled phases are drawn as
(a) dashed full-height lines in the pattern for reflections with I_rel ≥ *min I*
(default 5 %), (b) one row per phase in the stick strip under the pattern, with stick
height ∝ I_rel, and (c) dashed lines in the heatmap for I_rel ≥ max(*min I*, 15 %).
Hovering shows q, d, I and the nearest reflection (phase, hkl, d, I_rel).
With *hkl labels* on (default), every reflection with I_rel ≥ *min I* is labelled with its hkl, in the
phase colour: vertically at the top of the pattern and above each stick in the strip. Only labels inside
the visible q window are shown. Overlapping labels are hidden, the stronger reflection winning (pattern:
across all phases, ≥ 12 px apart; strip: per phase row), so zooming in reveals more. When reflections
of one phase coincide (e.g. cubic 333/511), the label is the representative index.
Default phases: Pt, Ir, IrO₂ (rutile) on; IrO₂ hollandite, α-Ti, β-Ti, TiO₂ rutile, TiO₂ anatase,
δ-TiH₂, graphite-2H, diamond, turbostratic C off.
IrO₂ hollandite is K₀.₂₅IrO₂ in a tetragonal I4/m approximation of its slightly monoclinic cell, with
generic hollandite atom positions: its positions are approximate to ≈0.3 % in d, its intensities more so.

**B11 — Reference intensities** are kinematic guide values:
I ∝ Σ|F|²/q² (Cromer–Mann form factors, isotropic B, Lorentz factor of an
azimuthally averaged ring at small angle, no polarisation, no texture, no
peak overlap). Positions are exact for the lattice parameters in `phases.json`.
They are for identification, not quantification.

**B13 — Integration mask.** Every scan shows the mask file it was integrated with, read from the
pyFAI header line `# mask_file = …` (the `fabio://` prefix is dropped). The scan list has a *Mask*
column (file name; full path in the tooltip), taken from the first frame's header. The frame bar shows
the mask next to the scan name. The mask of every frame is read when the scan loads; if a scan mixes
masks, the frame bar turns red, shows the current frame's mask, and lists all masks in its tooltip.
`none` = integrated without a mask; `?` = no `mask_file` line in the header.

**B14 — Threading.** All widget updates run in the GUI thread. Backend signals reach the window only
through queued connections to bound slots. The worker's poll timer is stopped inside the worker thread
before the app exits. The smoke and live tests fail if Qt reports any cross-thread warning.

**B12 — Persistence.** Folder, options, enabled phases, q range and window layout are
stored with `QSettings` (Windows registry, `HKCU\Software\MA7305\xrdlive`).

## 4. Performance budget

| Operation | Budget | Measured 0.1.0 (151 × 5000 scan, laptop) |
|---|---|---|
| Frame change (any mode) | < 30 ms | ≈ 1 ms |
| Load a 151-frame zip | < 3 s | 0.7 s |
| SNIP of a full scan | < 2 s | < 1 s |
| Memory per scan | — | ≈ 6 MB (float32 I + σ); the backend keeps the last 8 scans |

## 5. Non-goals (0.1.0)

* No reading of raw detector images or HDF5/NeXus integration results.
* No re-integration, no calibration.
* No fitting in the GUI yet; command-line Le Bail only (see §6).
* (Clarified) Data arrive both as loose `.xye` and as `.zip`; both are first-class inputs (§2, B2).
* No editing of phases inside the GUI (edit `phases.json`, press *Reload*).

## 6. Phase estimation (Le Bail) with rietx: command line, 0.3.0

Module `xrdlive/refine.py`, command `python -m xrdlive.refine …`. Not yet in the GUI.

**R1 — Optional dependency.** Engine: **rietx** (rietx.org, MIT), installed with
`install_refine.bat` into a separate `.venv-refine` (needs Python ≥ 3.11). The viewer never imports
rietx and works without it. `refine.py` imports it lazily and fails with an explanation if missing.

**R2 — Data hand-over.** rietx reads only 2θ/TOF axes, so patterns are passed in memory as
2θ = 2·asin(qλ/4π), with λ from the header. Our files are never given to rietx's file reader.
The instrument is Debye–Scherrer with polarization K = 1 (pyFAI already corrected it) and **no
anomalous dispersion** (rietx's f′/f″ table ends at 70 keV, and 80 keV is just above the Ir and Pt
K edges). Positions and widths are unaffected; Rietveld intensities and weight fractions will be
until f′/f″ are supplied.

**R3 — Instrument calibration.** `calibrate STANDARD.xye [--standard CeO2|LaB6|Si]` refines the
instrument profile (TCHZ U V W X Y), zero shift and background on an integrated standard, in
Le Bail mode with the certified cell held fixed (CeO₂: NIST SRM 674b, a = 5.411651 Å). Intensity
errors of the standard therefore cannot bias the widths. The result is saved as one JSON file in a
profile folder (default `instrument_profiles/`; one folder per experiment via `--out`), holding the
wavelength, mask, detector distance, `valid_from` (the standard file's modification time, or
`--valid-from`), q range, Rwp, the widths and the full rietx instrument document. Calibration
also checks that the Gaussian FWHM² stays positive over the calibrated range.

**R4 — Which profile a pattern gets** (`select_profile`):
1. Compatible = same wavelength (±0.02 %), same mask file name, same detector distance (±2 mm),
   all read from the pattern's own header.
2. Among compatible calibrations: the latest with `valid_from` ≤ the pattern's time. If all were
   measured after it, the earliest, flagged "AFTER this pattern".
3. None compatible: the built-in default (`xrdlive/default_instrument.json`: ID31, 80 keV, 725 mm,
   Soller + DT mask, from the MA7305 CeO₂), flagged with the reason it does not match.
The choice and the reason are always reported with a fit. Changes within an experiment are handled
by adding a new calibration: it takes over for every later pattern with the same configuration.

**R5 — Le Bail fit** (`lebail SCAN --frame N --phases Pt,Ir [--q qmin,qmax] [--median n]`):
the instrument profile and zero shift are held. Stages: scale + background → + cells →
+ Lorentzian size broadening per phase. Reported per phase: a, c (± esd), Scherrer size
(K = 0.9; "not resolved" when instrument-limited), and Rwp. A sample not at the calibrant position
shows up as a lattice-parameter offset (the zero shift is not refined).

**R6 — Guard rails for unattended fits.** Cells are bounded to ±2 % of the starting values
(`phases.json`) and size to ≥ 2 nm. A phase ending on a bound is reported **UNRELIABLE** with the
reason. Validated: CeO₂ fitted with its own calibration, started 0.2 % off, returns
a = 5.41166 ± 0.00014 Å (certified 5.41165), reliable.

**R7 — Phases** come from `phases.json` (`space_group` + `asym`, the asymmetric unit). Sticks-only
phases (turbostratic C) cannot be refined.

Planned (not implemented): Rietveld weight fractions (needs f′/f″ from xraylib); GUI "Refine frame"
(overlay calc/difference) and "Refine scan" (sequential, warm-started, in a worker thread, with
per-phase traces vs frame next to the heatmap).

## 7. Acceptance checks

| Check | Command |
|---|---|
| Unit tests (phases, SNIP, parsing, partial writes, mask header, profile selection R4) | `python tests/test_core.py` or `python -m pytest -q` |
| Calibration and Le Bail (R3, R5, R6), with rietx | `.venv-refine\Scripts\python -m xrdlive.refine calibrate <CeO2.xye> --plot`, then `lebail …` |
| GUI smoke test on real data, y-window invariant B7 | `python tools/smoke_test.py <folder or zip> [screenshot dir]` |
| Live growth, partial files, auto-open newest (B4, B5) | `python tools/live_test.py <scan.zip>` |
