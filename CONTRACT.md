# xrdlive — contract

What the program promises, what it expects, and what it deliberately does not do.
Each change to behaviour must update this file **and** add an entry to `JOURNAL.md`.

Version covered: **0.33.0** (2026-12-06)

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
| Phase DB | `xrdlive/phases.json` (or `--phases FILE`): lattice + atoms, or explicit d-spacing sticks. `"polymer": true` (and every sticks-only phase) marks a weakly ordered phase (B21). |
| RAW frames (B21 only) | Bliss master in RAW_DATA (B19) with `N.1/measurement/<detector>`; compressed Pilatus4 data need `hdf5plugin`. |

## 3. Behaviour

**B1 — Discovery.** The folder is polled every *poll* seconds (default 3 s) in a
background thread. The GUI never blocks on the file system. Polling (not OS file
notifications) is used on purpose: it also works on SMB/NFS shares.

**B2 — Duplicates.** If the same `<prefix>` is found more than once (e.g. a zip
next to its extracted folder), the copy with more frames wins; on a tie the loose
folder wins because it can still grow.

**B3 — Scan list.** Columns: scan name, scan number (*No.*, the number in the name), *Pos.* (sample
position, B19), frame count, modification time, source type, mask, *Sample*, *Command* (the Bliss scan
command, "(user_abort)" etc. when the scan did not end with SUCCESS). Newest first by default. Clicking opens a scan. Columns are
user-adjustable: drag an edge to resize, drag a header to move the column, click a header to sort
(*No.*, *Frames* and *Modified* sort numerically/by time), right-click the header to hide or show
columns, *Fit columns to contents* or *Reset columns*. Widths, order, hidden columns and the sort are
kept when the folder poll refreshes the list and between sessions; columns are fitted to their
contents only the first time.

**B4 — Auto-open newest.** With *Auto-open newest scan* on, a scan that appears
after start-up is opened automatically. At start-up, the newest scan is opened.

**B5 — Live growth.** The open scan is re-checked on every poll; only new frames
are read (incremental). A frame is accepted only when it is complete:
loose file older than 1 s (`MIN_AGE_S`), row count matching pyFAI `nbpt_rad` when
present, and the same number of points as the scan's first frame. Rejected frames are
retried on the next poll. With *Follow last frame* on, the slider jumps to the newest
frame on each update.

**B6 — Frame navigation.** The frame bar has two lines: scan name, mask and instrument flags,
averaging (B6a) and Play on the first; ◀, the frame slider (full width) ▶ and the frame label on the
second, so long labels never squeeze the slider. Slider, ◀/▶, ←/→ (±1), PgUp/PgDn (±10), Home/End,
Space = play/pause, click or drag the red line in the heatmap. The heatmap always shows all frames: it pans
and zooms in q only (mouse and wheel; its y range is pinned to −0.5 … n − 0.5, also while a scan grows and
after a double-click). Its frame line is max(3 px, *line width* + 1) thick with 18 px handles at both
ends, which make it grabbable within ≈ ± 12 px.

**B6a — Averaging the shown frame.** *average −m / +p* next to the frame slider (default 0/0 = single
frame) shows, instead of frame f, the mean of the gap-filled raw frames f−m … f+p of the open scan,
clipped to the scan. The averaged pattern is then processed like a single frame (B8: background and
normalization computed on the averaged pattern). The window stays when the frame or scan changes, is
saved between sessions, and the frame label reads `avg lo–hi`. The heatmap stays one row per frame and
shows the averaged frames as a red band around the frame line. Auto-Y (B7), the background curve, the
cursor readout, *Pin current frame* (B15) and *Fit frame* (R11) all use the averaged pattern.

**B7 — y-range follows the data (background drift).** With *Auto-fit Y to visible q
window* on (default), the y-range is recomputed on every frame change and
every q-zoom/pan as min…max (+4 % padding) of the displayed curve(s) **inside the
visible q window only**. Invariant: *the displayed curve of the current frame is
never outside the plot in the visible q window* (checked in `tools/smoke_test.py`
for every frame × every intensity mode).
With *Auto-fit Y* off, the y range is kept (e.g. zoomed by hand) but refitted once when the scan, the
intensity mode (background, normalization, its range) or log changes, and when the current curve has
left the view entirely (all its points in the q window above or all below it; status-bar note).
Invariant: *the current curve never disappears from the plot*, also with *Auto-fit Y* off
(`tools/yrange_test.py`: 8 modes × frames). Double-click in the pattern resets q and refits y.

**B8 — Intensity modes.** Two independent choices, applied to the pattern, the heatmap, pinned
frames (B15), auto-Y and export. All 8 combinations work.
* *Background*: none, or I − SNIP background (LLS-transformed SNIP, window in Å⁻¹, default 0.40).
* *Normalize*: each frame divided by
  1. nothing;
  2. its median over all q of the raw intensity (as before; strongly affected by large phases
     such as the Ti of the cell);
  3. the **height of the peak in the peak q range**;
  4. the **area of that peak**.

  For 3 and 4 the peak is measured on the frame before normalization. Without background
  subtraction it is measured above a straight baseline through the ends of the range (mean of up to 3
  points at each end), so background drift does not count; with SNIP subtraction no extra baseline is
  used. Frames where the peak is ≤ 0 are not normalized but shown as gaps (NaN); the status bar says
  how many. The chosen peak is then 1 in every frame and pin.
* *Peak q range*: two spin boxes, the shaded blue region in the pattern (drag it or its edges, drawn
  3 px wide and grabbed within ≈ ±11 px; shown
  when normalizing to a peak or when the trace is on), and *= view* (visible q window). Changing it
  recomputes when the drag ends.
* *Peak trace next to heatmap*: a narrow plot right of the heatmap, frames linked to the heatmap,
  showing the peak height (or the area, when normalizing to the area) per frame of the open scan
  **before** normalization (after background subtraction if it is on), with the current frame marked.
* The y-axis label states the processing, e.g. `(I − bg (SNIP)) / peak height q 4.4–4.65`.
* Settings from before 0.9 (one combined mode) are converted.

Optional: log₁₀ of the pattern and/or the heatmap (non-positive values are clipped to
a small positive floor), SNIP background overlay (without background subtraction), and an overlay of
any other frame of the same scan (grey) for comparison.

**B9 — Heatmap.** Frame (vertical, frame 0 at top) × q; same processing as the
pattern; q axis linked to the pattern; colour levels from the 1st–99.7th percentile,
adjustable in the histogram widget; levels are kept while a live scan grows.

**B10 — Reference phases.** One toggle per phase. Enabled phases are drawn as
(a) dashed full-height lines in the pattern for reflections with I_rel ≥ *min I*
(default 5 %), (b) one row per phase in the stick strip under the pattern, with stick
height ∝ I_rel, and (c) dashed lines in the heatmap for I_rel ≥ max(*min I*, 15 %).
Hovering shows q, d, I and the nearest reflection (phase, hkl, d, I_rel).
*Per-phase min I:* a box next to each phase toggle (0–100 %, "all" = 0, remembered per phase name). A
phase's lines use the larger of the global *min I* and its own value: in the pattern (lines and hkl labels),
the stick strip (sticks and labels; otherwise sticks ≥ min(*min I*, 1 %) are drawn), the heatmap
(≥ max(that, 15 %)) and the hover's nearest reflection. Kept over *Reload*.
With *hkl labels* on (default), every reflection with I_rel ≥ *min I* is labelled with its hkl, in the
phase colour: vertically at the top of the pattern and above each stick in the strip. Only labels inside
the visible q window are shown. Overlapping labels are hidden, the stronger reflection winning (pattern:
across all phases, ≥ max(12 px, 1.45 × label size) apart; strip: per phase row, by text width), so
zooming in reveals more. When reflections of one phase coincide (e.g. cubic 333/511), the label is the
representative index. *line width* (default 2 px, 0.5–8) sets the width of the dashed lines in the
pattern, the reference lines in the heatmap, the edges of the heatmap's −/+ averaging band and the frame
line of the peak trace (the heatmap's own frame line: max(3, width + 1) px, B6) (strip sticks: max(2, width + 0.5) px); *hkl size* (default 9 pt,
5–24) and *bold* set the label font in the pattern and the strip. All three are remembered.
Default phases: Pt, Ir, IrO₂ (rutile) on; CeO₂ (the calibrant, a = 5.411651 Å), IrO₂ hollandite, α-Ti, β-Ti, TiO₂ rutile, TiO₂ anatase,
δ-TiH₂, graphite-2H, diamond, turbostratic C, and the polymers Kapton (PI), PEEK, PTFE, Nafion (PFSA),
PVDF (α), PE, PP (iPP α) off. Polymer lines are guides: positions from literature cells (Kapton,
Nafion: approximate band positions incl. amorphous halos labelled `halo`), intensities typical, except
PE (computed from the Bunn structure, C only). Of the polymers only PE can be fitted (it has a structure).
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

**B17 — Side panel layout.** The *Data & display* panel is a stack of sections: *Experiment folder*,
*Scans*, *Display*, *Compare frames (any scans)* and *Reference phases*, followed by the *Peak fit* button.
Clicking a section header collapses it to the header (▸) or opens it again (▾); dragging the handle
between two sections sets their heights. Height freed by collapsing goes to the open sections that grow
(scan list, pin list); a re-opened section gets back at least its natural height. The scan list and
the pin list fill the height of their sections, so a taller *Compare frames* section shows more pins.
Every section can be made as small as its header + ≈ 44 px: its contents then scroll inside the
section, so the stack always fits the dock (no scrolling of the whole panel) and the handles always
have room to move. Default heights (until the user moves a handle or collapses a section): natural
height for *Experiment folder*, *Display*, *Reference phases*; the rest to *Scans* and *Compare frames*,
each at least max(150 px, 22 % of the panel); in a short dock the fixed sections are shrunk first.
Collapsed sections and heights are remembered (QSettings `side_panel_sizes`, `side_panel_closed`; the
layouts of 0.12.x are not reused).
The *Refinement (rietx)* tab works the same way with two sections, *Instrument* and *Le Bail fit of
the current frame*; their text boxes fill the section height (QSettings `refine_panel_*`).

**B18 — Interaction log.** `python -m xrdlive` logs what the user does to text files in
`logs/<YYYY-MM-DD_HHMMSS>/` next to the program (`--log-dir D` elsewhere, `--no-log` off; `logs/` is not
in the repository). *Log my interaction* in *Experiment folder* switches it off and on while running
(remembered, QSettings `log_on`; switching on starts a new session folder); *Open log folder* opens it.
With `--no-log` both are disabled. Lines are `date time.ms <TAB> what <TAB> details…`, one file per
stream and day:
* `actions_<date>.log`: session start (version, folder, Python, OS) and end; every click (buttons, check
  boxes with on/off, section headers), value set in a combo / spin box / text field, menu entry, tab,
  keyboard shortcut, pin list tick and double-click; folder watched; scans found / new / opened / loaded
  / grown; pins added and removed; peak-fit export; calibrations and Le Bail fits (result or error);
  status-bar messages; dialogs shown (title, text); uncaught exceptions with traceback.
* `view_<date>.log`: every change of the x / y range of the pattern, heatmap, stick strip, peak trace and
  the three plots of the peak-fit window (pan, zoom, auto range), at the rate they happen.
* `frames_<date>.log`: every frame shown (scan, frame, file index, averaging window, playing).
* `fits_<date>.log`: every peak fit computed in the peak-fit window (target, range, settings, result).
Mouse hover is not logged. Lines are queued by the GUI thread (≈ 4 µs each) and written by a separate
thread about once a second; at the next start, the files of earlier sessions are gzip-compressed and,
above 2 GB in all, the oldest sessions are deleted. Files of a day that has ended are compressed during
the session. The test windows of `tools/` do not log (no log folder given).

**B15 — Frame comparison.** *Compare frames (any scans)* in the control panel collects frames from
any number of scans:
* **Adding frames.** *Pin current frame* (key P) adds the curve shown now, with the averaging window
  of B6a. The frames field adds several frames of the open scan, using slider positions:
  `0, 40, 80-120:20, -1` (-1 = last), each with that window. Duplicates (same scan, frame and window)
  are ignored, and at most 64 frames can be pinned.
* **Storage.** A pinned frame keeps a copy of its q grid and gap-filled raw intensities. It stays when
  another scan is opened. Frames of the open scan are taken from memory. Frames of other scans are read
  in the backend thread, reading only the frames needed (a scan already in the backend cache is used
  from memory).
* **Averaging window.** Each pinned frame f keeps the window −m/+p it was pinned with (0/0 = single
  frame): its curve is the mean of the gap-filled frames f−m … f+p (clipped at frame 0), processed
  like B6a. The window of selected pins is changed from the list's right-click menu: *Change
  averaging…*, *Use the averaging of the frame slider*, *Single frame*. The list entry and
  legend say "avg 13–18 (−2/+3)". If the scan does not have all frames of the window yet, the frames
  present are averaged and the entry says "have 13–15 (3 frames), waiting for more". The pin is
  completed when the scan grows: the open scan on each reload, other scans when the folder poll sees
  more frames. A pin with no frame of its window yet says "waiting for frames" and is not drawn.
  Pins with the same frame and different windows can coexist.
* **Pin in other scans.** *Pin in other scans…* (also in the list's right-click menu) opens a dialog
  prefilled with the frames and window of the selected pins (or the current frame and the B6a window). The
  user ticks scans. Typing in the filter (`101-120, 125` matches scan numbers, other text matches part
  of the name) shows only matching scans, and Enter or *Tick shown* ticks them. *Pin* adds the frames
  with the window to every ticked scan; frames beyond the end of a scan are skipped.
* **Automatic pins for new scans.** In the same dialog, *Also pin these frames in every new scan*
  stores a rule (frames, window, number of scans to keep). Every scan that appears while the viewer
  runs (not those present at start-up) gets these pins, completed as its frames arrive. Only the
  automatic pins of the newest N scans are kept (default 10); older automatic pins are removed. The
  checkbox *auto-pin in new scans: frames … avg −m/+p* in the panel switches the rule on and off. The
  rule is saved between sessions. Counting from the end (-1) is refused for this rule.
* **Drawing.** Each pinned frame is drawn in the pattern in its own colour (legend with scan and frame).
  It is processed like the current frame: intensity mode (B8; SNIP computed per pinned frame with the
  current window), log. Scans with different q grids or wavelengths are compared in q.
* **Visibility and offset.** A pinned frame can be hidden by unticking it. The current frame can be
  hidden. *offset* > 0 stacks the pinned curves as a waterfall, each shifted by offset × the y range of
  the current frame in the visible q window.
* **Auto-Y.** B7 includes every shown curve, so none leaves the plot.
* **Heatmap and navigation.** Pinned frames of the open scan are marked in the heatmap with dashed lines
  in their colour; averaged frames are shown as a shaded band. Double-clicking an entry opens that scan
  at the centre frame.
* **Export.** *Export…* writes the shown pinned curves (current mode, without log and offset) as
  tab-separated q/I column pairs with a header listing the frames and the frames averaged.
* **Pins of the last session.** The pinned frames (scan, frame, averaging window, automatic flag,
  colour, shown/hidden) are saved whenever they change and on exit; their data are not saved. When the
  next session finds its scans, a message asks "Load the N pinned frame(s) of scans … again?" (details
  list every pin; scans not in the folder are named and skipped). *Load* pins them again, reading the
  frames as in *Storage*; *Not now* loads nothing and keeps the saved list, which can still be loaded
  from the pin list's right-click menu until pins are added or removed in this session (then the saved
  list is replaced by the current one). If none of the scans is in the folder, only the status bar says
  so.

**B16 — Peak fit and analysis window.** *Peak fit — FWHM / amplitude vs scan…* (key F) opens a
separate window. It stays alive when closed, so automatic fits continue in the background.
* **Model.** One Gaussian A·exp(−(q−q₀)²/2s²) on a straight background in the q range. The background is
  fixed beforehand: the line through (mean q, mean I) of the first *n* and the last *n* points of the
  range (*background end points*, default 5), so single noisy end points do not tilt it. A, q₀, s are
  fitted by Levenberg–Marquardt (numpy). Reported: centre q₀, FWHM = 2√(2 ln 2)·s, amplitude A (height
  above the background), area A·s·√(2π), each with a 1σ error from the covariance scaled by the reduced
  χ² (the background's own uncertainty is not included), and χ²ᵣ.
* **Status.** "ok" only if the fit converged, A > 0, the centre lies in the range, FWHM ≥ 3 point
  spacings and ≤ 2 × range, and A > 3 × its error; otherwise a reason ("no peak …", "no significant
  peak …", "peak narrower than 3 points (noise?)", "peak centre outside the range", "too few points").
  Fits that are not ok are greyed in the table and left out of the plots unless *also failed /
  insignificant fits* is ticked (hollow symbols).
* **q range.** Two fields (typed), synced with an orange region in the pattern (drag it or its edges,
  3 px wide, grabbed within ≈ ±11 px);
  *= view* takes the visible q window, *= norm. range* copies the B8 peak range. The region is shown
  while the window is open.
* **Data fitted.** *raw intensity (averaged frames)* (default: the gap-filled mean of the frames, as
  measured; independent of the display) or *as displayed* (after B8 background and normalization,
  no log).
* **Current frame.** With *show the fit of the current frame* the shown (B6a-averaged) frame is fitted
  on every change and the model and its background line are drawn over the pattern (scaled by the
  normalization factor when raw intensity is fitted; not drawn over SNIP-subtracted data in raw mode).
  The result is printed in the window.
* **Targets.** *fit all pinned frames* fits every frame of the B15 list (with its averaging window),
  including automatic pins, as their data arrive. *Frames of many scans*: frames (`15`, `0, 50, -1`)
  with an averaging window −m/+p (*= current* takes the current frame and the B6a window) and a scan
  filter (as in B15; empty = all scans): *Fit these scans* reads only those frames (backend thread) and
  fits them. *fit every new scan automatically* applies the same frames and window to each scan that
  appears while the viewer runs; frames not measured yet are fitted when they arrive (partial windows
  are fitted and marked "partial", then refitted when complete). A frame set present both as a pin and
  as a scan fit is listed once. Up to 3000 scan fits; *Clear scan fits* / right-click removes them.
* **Plots.** Amplitude (or area), FWHM and (optional) centre against the scan number, with ±1σ error
  bars, one series per frame window ("frame 15 (−2/+3)"), x axes linked. Hover shows scan and frame;
  clicking a point opens that scan at that frame.
* **Table.** Scan, No., frames, from (pin / scan), centre, FWHM, amplitude, area with errors, χ²ᵣ, status.
  Columns are adjustable as in B3 (resize, move, sort numerically, hide; remembered). Double-click
  goes to the frame. *Export table…* writes all rows as tab-separated text with a header stating the
  range, end points and data fitted.
* **Refitting.** Changing the range (on drag end), end points or data fitted refits everything; with
  *as displayed*, so does changing B8. Fitting only happens while the window is shown; data for scan
  fits are collected also while it is closed.
* **Saved.** Range, end points, options, frames/window/filter, the automatic rule, window geometry and
  column layout. The fitted results themselves are not kept between sessions.

**B19 — Samples and sample positions.** Every scan belongs to a sample, from its name
`<sample>_<dataset>_<scan>_p…` (ESRF layout `PROCESSED_DATA/<sample>/<sample>_<dataset>/export/…`). Above
the scan list, *Samples* has one checkable row per sample (newest first: "name (n scans, k positions)";
the tooltip lists the positions and the master files); right-click: *Only this sample* / *All samples*.
Scans of samples not ticked are hidden from the scan list and left out of automatic pins of new scans
and of *Auto-open newest scan*. *Fit these scans* (Refinement tab, peak fit window) has its own **sample**
choice next to the scan field, because scan numbers restart in every sample: *open scan's sample*
(default: the sample of the scan shown in the main window), one sample by name, or *all samples ticked in
the scan list*; the scan filter (`1-20`, empty = all) applies to that choice only, and automatic fits of new
scans take only that choice's new scans. The status line names the sample.
When a sample gets no positions, its row says why, in red ("⚠ no positions: …": no master file found —
the tooltip lists every path tried —, h5py not installed, or the read error), not only in the status bar.
`run_viewer.bat` installs packages missing from `requirements.txt` after a `git pull` (binary only), and
says to run `install.bat` once if the `.venv` uses an unsupported Python. h5py is in the one environment;
for an older install whose `.venv` has no h5py, the master files are read through `.venv-refine`'s Python
if it exists (`python -m xrdlive.samples MASTER MOTORS` → JSON, worker thread, no console window); else
the sample's row says "h5py is not installed: run install.bat once".
Layout: at the beamline `…/RAW_DATA/<sample>/…` and `…/PROCESSED_DATA/<sample>/…` side by side (tested
with the master in such a tree: found in RAW_DATA, and the PROCESSED copy's links resolve). New samples are ticked; the unticked ones
are remembered (`samples_off`).
The worker thread reads the Bliss master of each dataset (h5py, read-only, no file locking: it may be
being written; re-read when its modification time changes): `RAW_DATA/<sample>/<dataset>/<dataset>.h5`,
found by replacing `PROCESSED_DATA` with `RAW_DATA` in the path, or for a sample folder
`<sample>_PROCESSED_DATA` the folder `<sample>_RAW_DATA` or `<sample>` next to it, or in the *RAW data*
folders set by hand (`raw_dirs`), else the PROCESSED copy (whose links resolve at the beamline). Per scan:
title, start, end reason; from `instrument/positioners` the scanned motor(s) (arrays; range = requested
range from the title for absolute scans, from the first value for relative ones) and the fixed motors
matching *Motors* (default `h1*, sa*, n*, fty, ftz, fzh`). Without motor values the scan command gives the
scanned motor and range. A **position** is a set of scans with the same scanned motors, common fixed
motors within ±0.005 (mm / deg), and scanned ranges as wide (±0.005) that overlap: a range moved by less
than its width (re-centred on the same layer) is the same position, one moved further (another layer) is
not. Positions are numbered P1, P2, … by number of scans (ties: first scan), positions with < 3 scans are
*rare* (alignment, aborted; grey in the list). The label names the scanned motor and the union of the
ranges ("(shifted)" when they moved between the scans) and only the fixed motors that differ between
positions. Example (06_electrolyzer_Pt_and_Ir_120kV): P1 26 scans (1, 3, 6, 8, …, 16, 17, …), P2 24 (5, 7,
…), P3 scans 2 and 4 at the other side (h1tz range shifted by 0.2; 4 aborted), P4 scan 54 (wide alignment scan).
*All motors of a position:* the tooltips of the *Pos.* column, of the sample rows and of the position rows
of the series boxes (B20) list every motor read for the position (scanned range, then the fixed values; up
to 4 decimals), the motors that differ between the sample's positions (fixed value or scanned range) in
**bold** and first. A line under the frame slider shows the same for the open scan (its own values,
"P1 (26 scans): h1tz −3.578→−3.278 · **h1tx 6.6818** · … · fty −500.053 · …"); it is hidden for scans
without motor values.
*Motor axis:* when the scan's master gives the scanned motor, the heatmap has a second y axis on the
right with that motor's position ("h1tz (mm)", unit from the master), ticks at round motor values placed
at the rows where the motor had them (the value at each scan point from `positioners`, interpolated
between rows; frame = point `#idx`; a motor that does not move monotonically gets ticks at round frame
numbers labelled with its value). Without motor values per point (title only: an absolute scan gives
`linspace(start, stop, intervals + 1)`) or for scans without a master the axis is hidden. The frame label
and the heatmap hover text add the motor value ("h1tz −3.5780").

**B20 — Trend series per position; left-out scans** (peak fit window B16 and Refinement trends R16; the
same state in both, `series`, remembered). A *Positions and scans* box in each window:
*one series per sample position* — scans form a series per position (B19; "P1", "P2"; with several samples
ticked "<sample> P1"; without position information "P?"); a list of the positions of the ticked samples
(which to show; rare positions start unticked; used when split); *leave out scans* (numbers / ranges /
name parts as in the scan filter, stored per sample; with several samples ticked the typed text is set
for each); *leave out aborted scans* (end reason ≠ SUCCESS; default on). Right-click a trend point or a
heatmap cell: *Leave out scan N*. Scans of samples not ticked in the scan list are never in a series.
Peak fit: a series per frame window and position ("frame 30 · P1"). Refinement trends: a curve per
position (and phase: with several series the colour is the series and the symbol the phase), a *Series*
column in the table; heatmaps one per parameter (rows) and series (columns), x linked; with series split
each scan also fills the columns up to halfway to the next scan of its series (the other positions'
scans in between). *Refit all these scans* takes the scans shown. The scan fit browser (R17) lists the
ticked samples' scans.

**B21 — Phase character: crystalline / nanocrystalline / amorphous** (*Phase character…*, key A;
`xrdlive/amorph.py`, `amorph2d.py`, window `amorphwin.py`). Qualitative flags and semi-quantitative
trends along the open scan (a depth profile through the MEA), plus a detector check from the RAW frames.
Both run in a worker thread; results belong to one scan (dropped when another scan opens; with *again
when the scan changes or grows* the 1D part reruns for new frames). Opening the window analyses the open
scan once.
*Width split (per frame, 1D):* nested SNIP backgrounds with half-windows w₁ < w₂ < w₃ (default 0.035,
0.2, 1.5 Å⁻¹) split I(q) ≤ 14 Å⁻¹ into **sharp** (I − B₁: Bragg peaks), **medium** (B₁ − B₂: nanocrystalline
peaks *and* narrow halos), **broad** (B₂ − B₃: halos) and **background** (B₃), which add up to I. B₁ is taken
on I divided by a Gaussian-smoothed copy (σ 0.12 Å⁻¹) and multiplied back, so a strong halo is not shaved
into "sharp". Shares are integrals over a q range (default 0.5–12 Å⁻¹). Width alone cannot separate a 3 nm
Pt peak (FWHM ≈ 0.19 Å⁻¹) from a narrow ionomer halo (≈ 0.35 Å⁻¹): the medium part holds both.
*Components (across the scan):* non-negative matrix factorisation (Lee–Seung, deterministic SVD start) of
the sharp part (k sharp, default 5) and of medium + broad (k broad, default 5): points that rise and fall
together along the scan form one component with a depth profile. Each component is compared with every
phase of `phases.json`: Pearson correlation of square roots against Gaussian-broadened sticks, best over a
q stretch 0.97–1.03 (parallax / displacement) and, for broad components, σ 0.02–0.1 Å⁻¹; q 1–10 (sharp) or
1.5–10 Å⁻¹ (broad). Broad components also list the positions of their maxima (halos have no sticks).
*Roles and classes:* a sharp component is *crystalline* when its best phase is crystalline with score
≥ 0.6, else *sharp, unassigned* (can be the Soller ripple on a strong halo, see below). A broad component
is matched again against crystalline phases only (not sticks-only phases nor `"polymer": true`) in
q 2–10 Å⁻¹; with score ≥ *nano if match ≥* (default 0.7) it is *crystalline (peak bases)* when that phase
also has a crystalline sharp component, else *nanocrystalline*; otherwise *amorphous*. Per frame:
crystalline = sharp share + broad share × (peak-bases components' part of the broad NMF model);
nanocrystalline and amorphous likewise. The flag is the dominant class, or "mixed: a + b" when the top two
are within 0.15 (as shares of the three). Phases that always occur together (catalyst particles and
ionomer) form one component and take its role.
*Window:* tab *Profile* (the three classes, the width shares dotted, component amounts, the 2D ring indices
— all against the scanned motor from the master, else the frame — with a cursor at the current frame);
*Frame* (the current frame with the cumulative parts); *Components* (patterns and a table: part, role,
where it peaks, best and second match with score and q stretch, best crystalline match, maxima); text with
the current frame's class and shares; *Export CSV…* (per frame: class, shares, width parts, component
amounts, ring indices; components; detector check).
*Detector check (2D, "Detector check"):* reads *frames* (default 9, spread over the scan, + the current one)
through the Bliss master (`N.1/measurement/<detector>`, external links to the lima files; needs h5py and
hdf5plugin for the compressed Pilatus4 data). Geometry from the frame's pyFAI header (poni, regular pixel
grid, rotations as pyFAI; agrees with pyFAI to < 3·10⁻⁶ Å⁻¹), solid angle and polarisation (0.97) as pyFAI.
Mask: the file named in the header, looked for in the *mask folder*, next to the scan and in
`calibration/` folders of PROCESSED_DATA and up to five parents; flagged pixel values (≥ 2³¹) are masked
too. Module rows are the runs of image rows between (≥ 80 %) masked gap rows; the reference is the row
holding the beam centre (*reference rows*: that many, going up), the part not shadowed by the stack's
current collectors and end plates. Transmission map T = per pixel the 30 % quantile over the frames of
(pixel ÷ median of its q ring in the reference rows), renormalised to a reference ring median of 1;
sample features change from frame to frame and drop out, while the Soller honeycomb, the attenuation of
the upper rows, flat-field errors and bad pixels stay (the attenuation also depends on where along the
beam a layer scatters, so T is an average). Reported: honeycomb = rms of T ÷ its 41-px box mean − 1 within
each module row ("present" above 0.08); the **1D imprint** = ring mean of T (what an isotropic 1D signal is
multiplied by), its slow part (σ 0.3 Å⁻¹) and the ripple rms in 1–12 Å⁻¹ (rings with < 500 pixels left
out); median T per module row (overall and in 14 q bins; rows whose q the reference rows do not reach are
"—"); azimuthal coverage and the reference rows' share of each ring; hot pixels (T > 3 × its 5 × 5 median)
and dead pixels (zero in every frame while the neighbourhood counts ≥ 5); the map with them marked.
*Save mask + candidates…* writes the header's mask OR the candidates as a new EDF. The imprint is a
diagnostic, not a correction (textured rings and the line-source geometry make it sample-dependent).
*Rings (2D, per frame, on the image ÷ T):* per q bin of a 1200 × 360 cake, spottiness = short-range
scatter around the ring beyond Poisson (robust, after a 31-bin running median) ÷ ring median, texture =
spread of that running median ÷ ring median; per frame a spot index and a texture index = their medians
over the frame's Bragg rings (ring median > 1.2 × its SNIP background). Computed for the frames read by the
check; *Rings of current frame* adds the current frame.
*Suspected artefacts (mask / integration):* q intervals, each with kind, source, size and whether it is
*counted*. From 1D (always): **masked gap** = bins empty (≤ 0) in ≥ half the frames (counted);
**frame-invariant** = sharp features that are the same share of the pattern in every frame (median over
frames of sharp ÷ I ≥ 5 %, MAD ≤ 25 % of it, ≥ 5 frames) — a candidate only: detector-fixed, *or* scatter
present at every position of the scan (cell windows, a layer spanning the scan). From the detector check:
**masked gap** (rings without valid pixels or < 30 % of the coverage around them), **coverage step** (the
ring's share on the detector changes by > 0.05 within ±2 bins: a module gap or the detector edge),
**attenuation step** (the ring's share in the reference rows changes by > 0.08) — counted; **imprint**
(narrow features of the 1D imprint of 6–25 %; listed, not counted: the imprint is counted as a whole, see
below). A frame-invariant candidate overlapping a 2D flag (±0.01 Å⁻¹) becomes counted ("confirmed by 2D").
The detector check also gives the *ripple* = imprint ÷ its σ 0.05 Å⁻¹ smoothing − 1 (2000 ring bins;
|values| > 0.25 set to 0: taken for textured sample rings in T). Per frame, the **suspected artefact**
share = the sharp intensity inside counted intervals + outside them the sharp intensity explained by the
predicted ripple, min(sharp, (I − sharp) × max(ripple, 0)); it is taken out of *crystalline* (the classes
are recomputed). Each component gets its artefact share (sharp intensity summed over frames, per q); a
sharp component not confidently named with ≥ 50 % becomes *likely artefact (mask / integration)*.
Shown in: the *Artefacts* tab (table; *show candidates*; *mark in the main pattern and heatmap* — shaded
bands, counted stronger, candidates faint, colour per kind; double-click zooms the main pattern there
and draws the ring in the detector image), the profile ("suspected artefact"), the Frame tab (bands and
I − suspected artefact), the components table and the CSV. Results without a detector check use the 1D
flags only (the text says so).

**B22 — Detector image** (*Detector image (2D) — with / without mask…*, key D; `xrdlive/detview.py`). A
window with the RAW frame behind the frame shown in the main window; it follows the scan and the slider
(frames read through the Bliss master in a worker thread; while one is read, only the newest request is
kept, so dragging stays fluent; the first frame of a geometry also builds q, χ and the ring tables, ≈ 1–2 s).
*Frame bar:* ◀ slider ▶, the frame label and *average −m / +p*. **Linked to the main window** (default,
remembered): this slider and the main one move together (either drives the other) and the main window's
averaging (B6a) is used (the boxes show it, greyed). Unlinked: the window keeps its own frame and its own
−m / +p (remembered) and ignores the main slider; linking again jumps to the main frame. *Averaging:* the
mean of the RAW frames f − m … f + p (clipped to the scan); a pixel flagged in any of them is hidden; the
last 12 frames read stay in memory (≈ 18 MB each), so stepping and overlapping windows reread little. The
cake and ÷ T use the averaged image; the title says "mean of frames lo–hi (n)" and the hover shows the
mean counts.
One window, side by side: left the detector image, right the cake and under it the integrated pattern
(splitter between them). *Detector image:* the frame (flag values ≥ 2³¹ hidden) with **mask off**, **mask as red overlay** or **hide
masked pixels**; log or linear; **÷ T** (enabled once the Phase character window has a detector check of
this scan: removes the honeycomb and the upper rows' attenuation); a histogram / colour-level widget
(levels from the 1–99.7 percentiles of the unmasked pixels when the scan, scale or ÷ T changes; *Auto
levels*). *Cake (q × χ):* mean of the solid-angle / polarisation corrected unmasked pixels in
1500 q × 360 χ bins (÷ T too when ticked), with the mask chosen under *use*; *link cake q to the pattern*
(default on) ties its q axis to the main pattern. *Integrated pattern* (under the cake, same q axis): the
count-weighted mean over χ of the cake (= ring mean of the pixels) with the **header mask** (red) and,
when one is loaded, the **loaded mask** (blue) — what the other mask would keep — plus the scan's 1D file
for the same frames, scaled onto the header curve by the median ratio (grey dashed; other normalisation).
Log or linear with the image; phase lines, artefact bands and the cursor line as in the cake. Rings: **phase rings** of the reference phases enabled in the main window with I_rel ≥
max(their threshold B10, 15 %) (lines in the cake), **artefact rings** at the suspected artefacts of B21
(bands in the cake), and a dashed ring (and cake line) at the q under the mouse in the main pattern, the
detector image or the cake. Rings are traced on 720 rays from the beam centre (within a pixel of the
exact q). Hover text: row, column, counts, q, d, χ, masked or not, flag, T. Mask: the file in the
frame's header, found as in B21. Mask, scale, rings and link are remembered.
*Second mask for comparison:* *Load mask…* reads another EDF mask (refused, with the reason, when its size
differs from the detector). *use* chooses which mask the red overlay, *hide masked pixels* and the cake use
(header mask / loaded mask). The fourth mask mode, **compare header vs loaded mask**, shows the frame
unmasked with header-only pixels red, loaded-only blue and pixels in both purple, and their counts in the
title; the hover names both masks' state. The loaded mask's path and the choice are remembered (reloaded
when the window next shows a frame of the same size).

**B24 — Mask editor** (detector image window, *Edit mask*). Edits a mask on the detector image while the
integrated pattern under the cake follows every change. *Start* (also on the first *Edit mask*) copies the
**header mask**, the **loaded mask** or **nothing** into the edited mask, which becomes the loaded mask in
use, shown in the compare view (red = header only, blue = only in the edited mask, purple = both). While
editing the image does not pan (wheel zoom still works). Tools: **brush** mask / unmask (drag; radius
1–200 px, remembered; strokes interpolated), **rectangle** mask / unmask (drag, dashed preview),
**polygon** mask / unmask (click the corners, double-click to close; preview); **Shift** inverts the tool
(erase with a mask tool, add with an unmask tool). **Mask q range** (ring between two q values, e.g. the
beam stop). *Threshold…*: pixels with 0 counts in the shown frames; pixels above N counts; the hot / dead
candidates of the detector check (B21); unmask everything. Flagged pixels (≥ 2³¹) stay out of the
integration whatever the mask says. Undo / redo (↶ ↷, Ctrl+Z / Ctrl+Y, 40 steps). The status line gives
the masked pixel count, the difference to the header mask (+ added / − removed) and *unsaved*. The cakes
and integrated patterns of any mask come from one binner of all unflagged pixels with the mask as weights
(≈ 0.2 s per change on 4.5 Mpx; brush strokes refresh the overlay while dragging and the integration on
release). *Save mask as…* writes an EDF (uint8, 1 = masked; default name `<header mask>_edited.edf`), which
then is the remembered loaded mask. Closing the window with unsaved edits asks Save / Discard / Cancel.

**B23 — Sound** (frame bar: *♪*, *Hz/Å⁻¹*, *♪…* menu; `xrdlive/sonify.py`). The diffractogram is
played as an amplitude spectrum: frequency f = k · q with a fixed k (*Hz/Å⁻¹*, default 100, 20–1000;
Pt 111 → 277 Hz), so a phase keeps its chord whatever q range was measured (more range = more partials).
Amplitude = √(I − SNIP background, 0.3 Å⁻¹ window), or √(I − min) with *With background*; 30 Hz–16 kHz;
random phases (fixed per frame); 20 ms fades; peak −3 dBFS. The pattern is the shown one (raw, gap-filled,
with the −/+ averaging of the frame bar). *♪* ticked + *Play*: a scan plays from the current frame to its
end, one segment of 1 / fps s per frame (Hann-windowed segments of 2 / fps s overlap-added, one
normalisation for the whole sound so louder frames sound louder), in step with the slider; when the
playback wraps to frame 0 the sound starts again; *Pause* stops it; changing fps restarts it from the
current frame. A one-frame scan plays 3 s and *Play* releases after 3 s. *♪… → Hear this frame* plays the
current frame for 3 s; *Save this frame / the scan as WAV…* (44.1 kHz, 16-bit mono). Output through Qt
Multimedia (PySide6); without an output device the status bar says so. ♪, Hz/Å⁻¹, With background and
fps are remembered.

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
* Fitting is one frame at a time (GUI *Fit frame* or command line); no sequential whole-scan fits yet (see §6).
* (Clarified) Data arrive both as loose `.xye` and as `.zip`; both are first-class inputs (§2, B2).
* No editing of phases inside the GUI (edit `phases.json`, press *Reload*).

## 6. Phase estimation (Le Bail) with rietx

Module `xrdlive/refine.py` (command line `python -m xrdlive.refine …`, since 0.3.0) and the
*Refinement (rietx)* tab of the viewer (`xrdlive/refine_panel.py`, since 0.4.0, R8–R11).

**R1 — Optional dependency.** Engine: **rietx** (rietx.org, MIT), installed with
`install.bat` into the program's one `.venv` (since 0.23; Python 3.11–3.14, picked with `py`: gemmi and h5py
have no 3.15 wheels yet; a `.venv` on another Python is replaced). `install_refine.bat` runs `install.bat`. The viewer never imports
rietx and works without it. `refine.py` imports it lazily (only when a fit or calibration runs) and
fails with an explanation if missing.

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
4. A **failed calibration** (Rwp > 0.35, or |zero shift| > 0.5° 2θ: not the standard's pattern, or the
   refinement diverged) is never compatible: the note says "skipped n failed calibration(s): name (Rwp …)".
   It can still be chosen by hand, flagged in red ("failed calibration (…)"); it is marked ✖ in the *Use*
   list and in `profiles`, and a calibration job that produces one says so.
The choice and the reason are always reported with a fit. Changes within an experiment are handled
by adding a new calibration: it takes over for every later pattern with the same configuration.

**R5 — Le Bail fit** (`lebail SCAN --frame N --phases Pt,Ir [--q qmin,qmax] [--median n]
[--cell fit|fix] [--size auto|fit|fix] [--strain auto|fit|fix] [--zero fix|fit] [--bg auto|N]
[--method lebail|rietveld] [--biso fix|fit] [--texture none|sh4|sh6]`).
This is a **Le Bail** fit, not Rietveld: each reflection's intensity is free, so it gives positions
(cells) and widths (size, strain) but no phase fractions. The instrument profile is held (calibration,
R3). Stages: scale + background → + cells → + broadening (size, strain, zero as chosen). Options
(defaults in brackets): cell [fit] / fix; size and microstrain [auto] / fit / fix (Lorentzian
1/cosθ and tanθ terms on top of the instrument); zero [fix] / fit; background [auto] = number of
Chebyshev terms chosen by rietx (BIC and Durbin–Watson between the peaks) or N terms set by hand,
seeded at the 20th percentile of the data [on].
*Auto* terms: every size × strain combination is fitted and compared by BIC on effective points
(N_eff = N/f², f = esd inflation from serial correlation; misfit term N_eff·ln(χ²/N), which does not
trust the absolute σ). The lowest BIC wins; an auto term that is < 3 esd in some phase is dropped if
the model without it is not clearly worse (ΔBIC < 10), otherwise kept and flagged.
Reported per phase: a, c (± esd), size (nm) and strain (%) with esd and significance (σ), and the
phase's support (σ); plus Rwp, Rexp, GoF, Durbin–Watson, esd inflation, background terms, zero.
A sample not at the calibrant position shows up as a lattice-parameter offset unless zero is fitted.
Microstrain is bounded at 2 % (Δd/d); a phase ending there is flagged (a broad hump, not its peaks).
Le Bail generates reflections only up to 0.05 Å⁻¹ beyond the fitted range (rietx's own margin, 0.5°
2θ, is ≈ 0.5 Å⁻¹ at 120 keV: reflections with only a tail in the range got free intensities and traded
with the background at the range end, which then dived).

**R5b — Rietveld** (`method = rietveld`): the same stages with intensities from the structures in
`phases.json` (atoms, occupancies, B); then, as chosen, B per atom (fix/fit) and spherical-harmonics
texture per phase (order 4 or 6, at least the lowest the Laue class allows) in a last "structure"
stage. rietx's reflection margin is kept (tail intensities are fixed by the structure). Reported in
addition: weight fractions with esd (Hill & Howard, Z·M·V; of the modelled crystalline phases only),
B per atom, texture coefficients. Checks add: B < 0 or > 5 Å² (unphysical); the weight-fraction caveat;
no weight fractions when every modelled phase's scale went to 0 (names them: not in the frame, or structure / cell wrong).

**R5a — Quality checks** (`checks`, from the IrOx analysis contract and journal). A fit is judged by
looking at it first; statistics are reported, never used alone. Levels ✔ ok / ⚠ warn / ✖ bad / ℹ info:
✖ Rwp > 0.35 (model does not describe the pattern); ✖ observed peaks ≥ 2 % of the strongest net peak
that no reflection explains (missing phase; peaks on a modelled flank excluded, smaller ones listed as
info); ⚠ calculated peaks ≥ 2 % not in the data (phase absent or cell wrong); ⚠ systematic residual
between the peaks (> 20 % of χ² there and Durbin–Watson < 1: background too stiff or a broad
component missing), else ⚠ Durbin–Watson < 1 overall (esds inflated for it); ⚠ background below
−3σ (it trades with the phase intensities); ✖/⚠ per-phase flags (cell at the ±2 % bound, size at the
2 nm floor, phase support < 3σ); ⚠ size or strain refined but < 3 esd ("not determined; fix it");
⚠ phase–background correlation; rietx's own warnings (cell runaway, unusually small size, floor hit)
and errors; ⚠ background at a range end below 70 % of the local data floor (5th percentile of the last
10 % of points: background and peak tails trade at the edge); ℹ how the model was chosen (last). The
verdict is the worst level.

**R6 — Guard rails for unattended fits.** Cells are bounded to ±2 % of the starting values
(`phases.json`, or the value set by hand, R18), size to ≥ 2 nm and microstrain to ≤ 2 %. A phase ending on
a bound (these or a bound set by hand) is reported **UNRELIABLE** with the reason. Validated: CeO₂ fitted with its own calibration, started 0.2 % off, returns
a = 5.41166 ± 0.00014 Å (certified 5.41165), reliable.

**R7 — Phases** come from `phases.json` (`space_group` + `asym`, the asymmetric unit). Sticks-only
phases (turbostratic C) cannot be refined.

**R8 — Engine process (GUI).** The viewer runs every calibration and fit as a separate process,
`<engine> -m xrdlive.refine job`, with the job as JSON on stdin and the result as one
`XRDLIVE_RESULT {json}` line on stdout. Engine = this Python if it has rietx (the normal case: one
environment), else an older second environment `.venv-refine`. Without an engine the tab still shows profiles and the match flag; *Calibrate* and *Fit
frame* are disabled with the reason. One job at a time; a job is killed after 300 s. The GUI never
waits for a job.

**R9 — Choosing the calibration (GUI).** *Use*: *Automatic* (rule R4, re-evaluated for every frame)
or any calibration in the profile folder (default `instrument_profiles/` in the repository; set per
experiment), the built-in default, or a profile `.json` chosen from elsewhere. *Calibrate from standard
file…* takes an integrated standard (`.xye`, standard chosen next to it: CeO₂/LaB₆/Si). If that file was
already calibrated, the user chooses between reusing it and calibrating again. Otherwise it is
calibrated (R3), saved with a PNG of the fit into the profile folder, and selected. A calibration
chosen by hand is used **even if it does not match** the scan; this is flagged (R10).

**R10 — Match flag.** The calibration in use is compared with the current frame's header: mask
file name (the frame's own mask), wavelength (±0.02 %) and detector distance (±2 mm). The frame bar
shows `instrument: ✔ CeO2 matches` (green) or `instrument: ⚠ CeO2 mask/setup ≠ scan` (red, details in
the tooltip). The tab states that the standard and the scans should be integrated with the same mask
(and λ, distance), and that otherwise widths and sizes are only approximate. Fit results repeat the
mismatch.

**R11 — Instrument parameters and fit (GUI).** The tab prints the calibration in use: name,
standard, source file, profile file, λ/energy, distance, mask, measurement time, q range, Rwp,
U V W X Y and zero, and the instrumental FWHM (Å⁻¹) at q = 2, 5, 10 Å⁻¹ (TCHZ:
Γ_G² = U tan²θ + V tanθ + W, Γ_L = X/cosθ + Y tanθ, Thompson–Cox–Hastings sum).
*Fit frame* runs R5/R6 on the current frame's raw intensities, or with averaging set (B6a) on the
mean of frames lo–hi (σ = √Σσ² / n), with: phases ticked in the fit list
(the reference phases that have a structure, i.e. all except sticks-only ones; *= shown phases*
copies the reference-line toggles), q range (*= view* copies the visible window), median filter and
the size option. The result lists Rwp, per phase a, c (± esd) and size, UNRELIABLE flags in red,
and rietx warnings. The calculated pattern (red) and the fitted background (green, dashed) are drawn
over the pattern while that frame, with the same averaging window, is shown without background
subtraction, divided by the same normalization as the pattern (median, peak height or area). The
result names the frames averaged. Which pattern is fitted: the frame shown, averaged over the
frame-bar window, cut to the q range, median-filtered; nothing else is selected automatically.

**R12 — Fit options (GUI).** *Fit options* in the fit section: Method (Le Bail / Rietveld; *Fit frame* names it), B factors and
Texture (Rietveld only, disabled for Le Bail), Cell (fit/fix), Size and Microstrain
(auto/fit/fix), Zero shift (fix/fit), Background (auto / set + number of terms, *seed*); passed to the
job as `options`, remembered (`ref_options`; a 0.13 "size off" setting becomes Size = fix). The result
line counts problems and warnings and is coloured by the verdict; the result text adds the strain
and wt % columns, the checks with ✔ ⚠ ✖, the model choice and the background used.

**R13 — Fit view (GUI).** *Fit view…* (and, with *open after a fit*, after every fit) opens a window
with: observed points, calculated (red), background (green), each phase's own curve filled from the
background in its phase colour, a row of reflection ticks per phase with hkl labels on reflections
reaching ≥ 4 % of the strongest peak (≤ 12 per phase), ▼ observed peaks no reflection explains,
○ calculated peaks not in the data, shaded regions carrying ≥ 5 % of χ², the difference curve with
±3σ, a box with Rwp, GoF, DW and per phase a, c, size D, strain ε and (Rietveld) wt %. The method is
named in the title and the report; the phase table adds wt %, B and texture coefficients. Beside it: the verdict, the
checks, per-phase values with esd and σ, the models compared (Rwp, ΔBIC), model choice, background,
options, statistics, rietx's suggestions and its text reading. Toggles: phases filled, hkl labels,
misfit marks, √ intensity; remembered with the window geometry.

**R14 — Per-phase options.** The phase list of the Refinement tab is a table: per refinable phase a
tick (fit it) and its own Cell, Size, Strain, B and Texture (B, Texture: Rietveld only). '=' follows the
*Fit options* (all phases); another value is used for that phase only (`options["phase_opts"]`,
remembered as `ref_phase_opts`). *Auto* size / strain: all phases on auto are switched on and off
together, so at most 4 models are compared; the 3-esd rule looks only at the auto phases. Every phase
also reports `scale`, `area` (∫ its own curve dq above the background: an amount that exists in
Le Bail, where the scale is degenerate with the intensities) and `area_frac` (share of Σ area).

**R15 — Fitting whole scans.** Section *Fit scans frame by frame*: frames (empty = all, or `a-b:step`),
averaging −/+ per frame, workers; *Fit this scan*, *Fit these scans* (scan numbers / names, empty = all),
*fit every new scan automatically*, *Stop*, results folder (default `refine_results/` in the
repository; one per experiment). A scan job (`job` kind "scan") goes to the engine with the scan's
source (no file I/O in the GUI thread): the engine reads the scan, fits each frame on its own from a
cold start (no chaining between frames), with the phases, options, q range, median and profile of the
tab at the time the scan was queued (the *setup*), on `workers` processes, and streams one
`XRDLIVE_FRAME {json}` record per frame (cells, size, strain, scale, area, wt %, Rwp, GoF, DW, counts of
✖ / ⚠ checks, first problems). Records are appended to `<results>/<scan>__<setup id>.jsonl` (first
line: the setup) and kept in memory by setup id; results of different setups are never mixed. The full
fit of each frame (everything the Fit view draws: curves per phase, ticks, checks, statistics; floats to
6 significant digits) is saved by the worker as `<results>/<scan>__<setup id>.fits/<frame>.json.gz`
(~50 kB) and the record says so (`curves`). Frames already fitted with a setup are skipped, unless their
curves file is missing (fitted before v0.18): those are fitted again. Scans are fitted one at a time, in queue order; one
calibration / single-frame fit can run beside it. Ticking *automatic* **freezes** the settings it uses
(phases, options, limits, q range, median, profile, frames, averaging, hold, workers, and the sample:
*open scan's sample* becomes the sample open at that moment; remembered as `ref_auto_snap`); the tab can
then be changed freely without touching the automatic series; untick and tick again to take the current
settings. With *automatic*, every new scan is queued; a scan
still being measured is queued again whenever ≥ 5 new frames are in, or when it has not grown for 60 s.
At start (and when the results folder changes) the engine reads the folder back (`job` kind "collect").

**R16 — Trends window** (*Trends…*): refined parameters against the scan number, like the peak-fit
window. Setup (newest first, with numbers of scans and frames), reference phase, amount measure
(integrated intensity, intensity share, scale (Rietveld), weight fraction (Rietveld); default scale for
Rietveld, integrated intensity for Le Bail), point per scan: **the frame with the most of the reference
phase** (largest amount; default), the mean of the frames (± standard error), the last frame, every
frame of one scan (x = frame), frame N of every scan (−1 = last), frame N averaged over its fitted
neighbours N−m…N+p, or the frame with the most of the phase averaged likewise (averages: mean ± standard
error of the refined values of the fitted frames in the window; a scan without a fitted frame there has
no point). Plots (each on/off): amount, a, c, size, microstrain, Rwp, with esd bars;
the reference phase or all phases (at the chosen frame) in their phase colours. A fit with a ✖ check or
a flag on the phase is hollow; *hide fits with problems* leaves them out (also from the frame choice).
Table of the points; click a point or double-click a row to show that scan and frame. *Export* writes
every frame of the setup (TSV with esd); *Forget* removes a setup from the window (files stay).
*Refit all these scans with the current settings* queues every scan of the shown series again with the
phases, per-phase options, q range and frames now set in the tab (R15); the new series is shown as soon
as it has results. Same settings = same setup: only frames not fitted yet are done.
*Heatmap: frame (y) × scan number (x)* replaces the trend plots by one heatmap per ticked parameter for
the chosen phase (viridis, levels at the 1st–99th percentile, adjustable colour bar; frame 0 at the top
as in the main heatmap; x linked). Every fitted frame of every scan of the series is a cell; when only
some frames were fitted, each fills the rows up to halfway to its fitted neighbours; cells not fitted
(or hidden as fits with problems) stay blank. The status line shows scan, frame and value under the
mouse; a click shows that scan and its fitted frame.
*Trend plots* (since 0.32.0): each plot is a panel in a vertical splitter (drag to make one taller) with
a header: name, y min / max fields (type + Enter; empty = fit), *auto* (y follows the data in the x range
shown; off as soon as y is zoomed or panned), *log* (log y; values ≤ 0 not drawn, bars asymmetric,
hover shows the real value) and *fit*. Mouse: wheel = zoom x; Shift / Ctrl + wheel or wheel over the y
axis = zoom y of that plot only; drag = pan; drag on the y axis = pan y; double-click = fit y. A manual y
range is kept over redraws. Toolbar: *Points & lines ▾* (a drop-down form, changes apply at once): points (auto = circle, or a shape per phase with several series;
circle, square, triangle, diamond, star, plus, cross), size (px), line (solid, dashed, dotted, dash-dot,
steps, none), thickness (px), *error bars*, *link x* (default on: x zoom / pan in all plots, x tick labels
only under the bottom plot; off: each plot on its own), *Fit all*, *Save image…* (PNG). A dashed orange
line marks the scan shown in the main window (the frame, in the frames-of-one-scan mode); switching
between scan number and frame on x fits x. Heatmaps of several series (positions) open on the union of
their scan ranges (before 0.32.0 on the last map's range only). Heatmap *colours* (0.33.0): *linear*
(1st–99th percentile), *log* (log10 of the value) or *log above the minimum* (log10 of value − the map's
smallest value: very small changes on a large value); the log scales span the set number of *decades*
(default 3) below the 99th percentile; that is the cutoff, lower values (and ≤ 0) get the lowest colour.
The colour bar is labelled in real units, the title says "(log)" / "(log, above <min>)", the status line
shows the real value; blank cells stay blank. Remembered. Style, log y per plot, link x and plot heights are remembered.

**R17 — Scan fit browser** (*Fits…* in the Refinement tab, *Show the fits frame by frame…* in Trends):
the saved fits of whole scans browsed like the main viewer. Left: series (setup, newest first), a scan
filter (numbers / ranges / names) and the list of fitted scans of that series (scan, number, frames
fitted, frames with a ✖ check or a failed fit; newest first, sortable); it opens on the scan shown in
the main window (or the one asked for). Right: the Fit view (R12) of one frame, a strip of Rwp against
frame (✖ / failed frames as red crosses; click = go to that frame; red line = current frame) and a frame
bar: slider and spin box over all frames of the scan that stop on the nearest fitted frame, ◀ ▶ (and
← →) for the previous / next fitted frame, Home / End, and "i of n fitted, (avg lo–hi), Rwp". A zoom
of the pattern is kept from frame to frame (y follows the visible window); double-click resets. The
file of a frame is read in a worker thread; the last 48 are kept in memory. A failed frame shows its
error; a frame without curves says to fit the scan again with the same settings. *main viewer follows*
shows the same scan and frame in the main window. While the browser is open, a click in the Trends
window (point, row, heatmap cell) shows that frame in it too. The list updates as fits come in.

**R18 — Limits set by hand** (*Limits…* under the fit options; `options["limits"]`, remembered as
`ref_limits`). A table with a row per ticked phase and parameter: a, c (not for cubic phases), size
(nm), microstrain (%), scale and B of all atoms (Rietveld), and one for the zero shift (°2θ). Columns: fit /
fix (shown; chosen in the phase table and the fit options), **Value**, **Min**, **Max**, the default, and the
last frame fit's value. A fitted parameter starts at Value and stays within Min–Max; a fixed one is held at
Value (size / strain fixed without a value: no broadening; a fixed size or strain with a value is reported
with "(fixed)"). Empty cells keep the defaults (R6; cubic a sets a = b = c, hexagonal / tetragonal a sets
a = b). *Values from the last fit* copies the last frame fit into Value (selected rows or all);
*Set Min / Max around Value* puts bounds of ± x % around it; *Clear*. The button shows how many limits
are set. A fitted parameter ending on a bound set by hand is flagged "… at your lower / upper bound …"
(zero shift: a warning check). Limits are part of the setup (R15): changing them starts a new series.
*Hold weak phases at the scan's strongest frame below x %* (scan fits, part of the setup): after the
frames of a scan job are fitted, the engine reads the scan's saved records; per phase the reference is
its strongest frame (largest integrated intensity) if the phase is seen there (≥ 3σ); every frame of the
job where the phase's intensity is below x % of the reference's, or the phase is not seen, is fitted
again with that phase's cell, size and strain (and B in Rietveld) fixed at the reference's values and
its amount free. The record replaces the first one and says `held: {phase: reference frame}`; trends
and heatmaps show no cell / size / strain for a held phase in that frame (its amount is kept).

Planned (not implemented): f′/f″ above 70 keV (off: small at 120 keV); warm-started sequential fits
(rietx `refine_sequential`) as an alternative to cold per-frame fits; trend panel next to the heatmap.

## 7. Acceptance checks

| Check | Command |
|---|---|
| Unit tests (phases, SNIP, parsing, partial writes, mask header, profile selection R4, manual profile + mismatch, FWHM, peak normalization, Gaussian peak fit B16, scan-number sort, width split / NMF / stick matching / classes / geometry / EDF / ring median / detector check / artefacts 1D and 2D B21, ring tracing B22, sound pitch scale / lengths / loudness / WAV B23, polygon / disk masks B24) | `python tests/test_core.py` or `python -m pytest -q` |
| Calibration and Le Bail (R3, R5, R6), with rietx | `.venv\Scripts\python -m xrdlive.refine calibrate <CeO2.xye> --plot`, then `lebail …` |
| Refinement tab: calibration, match flag, manual mismatched profile, fit + overlay, fit of an averaged frame, Rietveld weight fractions (or the reason there are none) (R8–R11) | `python tools/refine_gui_test.py <scan.zip> <CeO2.xye> [frame]` |
| Intensity modes B8 (8 combinations, peak normalization, range dragging, peak trace), averaging of the shown frame B6a and frame comparison B15 (several scans, modes, waterfall, export, go-to, averaging windows, pinning in other scans, auto-pins for new scans, completion of growing scans, slider on its own line, pins of the last session: prompt, Load, Not now) | `python tools/compare_test.py <folder with ≥ 2 scans>` |
| Scan list columns B3 (No. column, resize/move/hide/sort, kept over polls and restarts) and peak fit B16 (range typed and dragged, current-frame overlay in raw / displayed modes, pins, frames of all scans with a window, end-point count, automatic fit of a new scan, plots with error bars vs scan number, go-to, table sorting, export, settings) | `python tools/fit_test.py <folder with ≥ 2 scans> [q0 q1 scan-no]` |
| Side panel sections B17 (default heights, fits a short dock, handles move, collapse, pin list grows, Refinement tab sections, remembered), thick region edges and reference-line width / hkl label size B10, heatmap height fixed (q-only pan / zoom) and frame line ≥ 3 px with a ≥ ± 12 px grab zone B6 | `python tools/layout_test.py <scan.zip or folder> [screenshot.png]` |
| Y range B7 with Auto-fit Y on and off (8 modes × frames: the curve never leaves the view) | `python tools/yrange_test.py <scan.zip>` |
| Interaction log B18 (all four streams, no hover, session folder, earlier sessions gzipped, end line, cost per line, switching off / on in the GUI) | `python tools/log_test.py <scan.zip>` |
| GUI smoke test on real data, y-window invariant B7 | `python tools/smoke_test.py <folder or zip> [screenshot dir]` |
| Live growth, partial files, auto-open newest (B4, B5) | `python tools/live_test.py <scan.zip>` |
| Trend plots R16 (wheel x zoom linked, Shift+wheel / y-axis wheel y zoom of one plot, auto off on y zoom, typed y range kept over redraws, fit, log y with real values on hover, link x off, Fit all, marker / size / line style / width / steps / none / error bars, current-scan marker incl. frames mode, Save image, log heatmap colours with cutoff (levels, blanks, real value on hover), remembered) | `python tools/trendplots_test.py <scan1.zip> <scan2.zip> <scan3.zip> [screenshot.png]` |
| Trend series per position and left-out scans B20 (peak fit and Refinement trends: split, positions shown, typed and right-click leave-out, aborted scans, heatmap grid with columns filled per position, two samples) | `python tools/series_test.py <PROCESSED sample folder> <other scan.zip> <profile folder>` |
| Per-phase min I B10 (lines, heatmap, stick strip, hkl labels, hover follow the phase's threshold; larger of global and per-phase; per phase; kept over Reload and a restart) | `python tools/phasemin_test.py <scan.zip>` |
| Mask editor B24 (starts from the header mask in the compare view, no panning while editing, q range empties the edited integration there, brush stroke, Shift erases, rectangle, polygon, undo / redo, thresholds, live integration, save and read back, remembered) | `python tools/maskedit_test.py <PROCESSED sample-06 folder> [scan]` |
| Sound B23 (hear a frame 3 s, Play with ♪ over a scan at the fps, restart on wrap, Pause stops, Hz/Å⁻¹ doubles the pitch, WAV of frame and scan, remembered, one-frame scan plays 3 s and Play releases) | `python tools/sound_test.py <scan.zip> [one-frame .xye]` |
| Detector image B22 and artefacts B21 (RAW frame of the shown frame, mask from the header, ring contrast as in the 1D pattern, mask off / overlay / hidden, phase rings within a pixel, cake q linked to the pattern, cursor ring, slider dragged 10→24 ends on 24, own slider linked both ways, RAW averaging −2/+2 = mean of the 5 frames, unlinked own frame and averaging, relinked, second mask: wrong size refused, compare counts, loaded mask hides its pixels and changes the cake, integrated header / loaded / file curves (header follows the file), ÷ T after a detector check, artefact rings and bands, Artefacts tab, masked gap at 6.51, double-click goes there) | `python tools/detview_test.py <PROCESSED sample-06 folder> [scan] [screenshot dir]` |
| Phase character B21 (Ti layers as sharp components, Pt catalyst layer nanocrystalline, Ti peak bases crystalline, ionomer halo amorphous, crystalline → amorphous depth profile on the motor axis, frame cursor, detector check: mask found, honeycomb, module-row attenuation, ripple, ring statistics on demand, spottier Ti frame, EDF round trip, CSV, results dropped on another scan) | `python tools/amorph_test.py <PROCESSED sample-06 folder> [scan] [screenshot dir]` |
| Samples and positions B19 (positions from the RAW master, shifted ranges merged, motor tooltips and line under the slider, Pos. / Command columns, samples list, hiding, per-sample *Fit these scans*, peak fit and new-scan hooks, remembered) | `python tools/samples_test.py <PROCESSED sample folder> <other scan.zip>` |
