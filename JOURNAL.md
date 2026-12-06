# xrdlive — journal

Newest entries first. Record decisions, their reasons, test results and open questions.

---

## 2026-12-06 — v0.33.0: log colour scales with a cutoff for the trend heatmaps

**Request.** A logarithmic colour map with a cutoff to resolve very small changes.

**Decisions.** Two log scales, because "small" means two things: *log* (log10 of the value) resolves small
values (a fading phase's amount), but not a small change on a large value (a = 3.92 Å ± 0.001: the log
barely varies); *log above the minimum* takes log10(value − map minimum), which spreads those changes over
the colours. Cutoff = N decades (default 3) below the 99th percentile (robust to one outlier); below it
→ lowest colour. Only the image data are transformed: the stored matrix, hover and click keep real
values; the colour bar axis is in log mode, so its labels are real units (of value − min).

**Tests.** trendplots_test ALL OK (new: levels span exactly the decades, no new blanks, real value on
hover, linear disables the decades, remembered). series_test, scanfit_test, test_core OK.

---

## 2026-12-06 — v0.32.0: Refinement trends plots: y per plot, linked x, point / line style

**Request.** Zoom each trend plot's y on its own (x may stay synced); adjustable point size, line shape
and thickness; generally friendlier.

**Decisions.** New `xrdlive/trendplots.py` (TrendStack / TrendPanel / Style), reusable for the peak-fit
window later. The plots moved from one GraphicsLayoutWidget into panels in a vertical splitter, each with
a slim header (name, y min / max fields, auto / log / fit), so y is visible and settable per plot and any
plot can be made taller. Wheel = x (linked across plots) because x is shared; Shift / Ctrl + wheel and the
y-axis wheel = y of that plot; double-click fits y. *auto* y follows the data inside the shown x range
(autoVisible), so zooming x rescales y unless y was set by hand. Log y is done by the window (pyqtgraph's
scatter and error bars ignore log mode): log10 values, asymmetric bars, the real value in the tooltip.
A *Points & lines ▾* drop-down (point shape / size, line style incl. steps and none / thickness, error
bars; live) keeps the toolbar narrow (inline, it forced the window ≥ 1430 px wide); link x, Fit all, Save
image beside it. With x linked only the bottom plot has x tick labels (≈ 25 px more height per plot). New: a
dashed line at the scan shown in the main window; x refits when x switches between scan number and frame;
the legend sits in the first shown plot (it was always in *amount*, invisible when that was unticked).
Bug found by series_test: linked heatmaps of several positions were set to each map's x range in turn, so
the last map's range won and P1's scans 1–3 were off-screen (the old test only passed because the probe
point fell on the axis area); now the union of all maps. The frontend-design skill was not loadable in this session; the layout follows the app's existing style.

**Tests.** trendplots_test (new, synthetic fit records on 3 real scans) ALL OK. Full suite in `.venv` OK
(all 18; series_test's peak-fit check "one series per position" failed once and passed on the rerun:
flaky, peak-fit window not changed here). Not tried with a real mouse (wheel events simulated offscreen).

---

## 2026-12-06 — v0.31.0: mask editor with live integration

**Request.** Edit and save the mask, with live changes (planned in v0.30.0).

**Decisions.** In the detector image window: *Edit mask* shows an editing bar; the edited mask is the
"loaded" mask in use, so the compare view (red header only / blue added / purple both) and the blue
integrated curve show it with no new display mode. Tools: brush, rectangle, polygon (each mask / unmask,
Shift inverts), q range (beam stop), thresholds (zero counts, above N, the detector check's hot / dead
candidates, unmask all), undo / redo (bit-packed copies, 40 steps), save as EDF (then the remembered loaded
mask), Save / Discard / Cancel on closing with unsaved edits. Live integration: building a binner per mask
costs ≈ 0.6 s (sort of 4.5 M pixels); now one binner of all unflagged pixels and the mask as bincount
weights: 0.23 s per change (q-range op on sample 06), so every operation updates the integrated pattern;
during a brush stroke only the overlay is redrawn, the integration on release. A double-click adds its own
point before closing a polygon (the test without the preceding single click caught that).

**Tests.** test_core 40 OK (new: polygon / disk masks). maskedit_test (new) ALL OK on sample 06 scan 1:
q 0–0.6 empties the edited integration below 0.55 Å⁻¹; brush +561 px; Shift erases; rectangle 100 × 60;
polygon unmasks inside, keeps outside; undo / redo; saved 435 876 px read back identical; remembered.
detview_test OK. Full suite in `.venv` OK (all 17). Not tried with a real mouse (offscreen: drags simulated
through the editor's handlers).

---

## 2026-12-06 — v0.30.0: detector image + cake + integrated pattern in one view; sound for Play

**Request.** (1) Put the detector image and the cake in one window and add, under the cake, the integrated
diffractogram, or what the other mask would keep. (2) Later: edit and save the mask, with live changes.
(3) Sound: the diffractogram as a spectrum; q fixed to Hz regardless of the measured range (Pt fcc always
the same, only with more / fewer harmonics); one frame → 3 s; a scan → frame after frame at the fps.

**(1)** Splitter: detector image | cake over integrated pattern (q linked with the cake and, if ticked, the
main pattern). Integrated = count-weighted χ mean of the cake = ring mean of the corrected pixels, for
the header mask and the loaded mask; the scan's 1D file (same frames) scaled onto it by the median ratio,
as a check. Sample 06 scan 1 frame 24: log correlation header-mask integration vs file 0.984 (q 1.5–10).

**(3) Sound decisions** (sonify.py): f = k·q, k fixed (default 100 Hz/Å⁻¹: q 0.5–14 → 50–1400 Hz, the
range the ear follows best; changeable 20–1000); linear so the ratios — the phase's "chord" — never
change. Background (SNIP 0.3 Å⁻¹) removed by default, else the smooth background and halos are a loud
rumble; √I against the dynamic range; band 30 Hz–16 kHz; random phases fixed per frame (peaks of width
Δq become k·Δq-wide bands: slightly shimmering tones); 20 ms fades, −3 dBFS. Scan = overlap-added
Hann segments, one normalisation (loudness follows intensity), started from the current frame, restarted
on wrap and on fps change. Qt Multimedia (already in PySide6) instead of a new package. fps is now
remembered (it sets the sound tempo; it was not before). Synthetic Pt: strongest line 277.3 Hz for any q
range (100 × q(111) = 277.4); Ti frame of scan 1: 282 Hz (101 at 2.82). Synthesis 0.05 s (3 s frame),
0.13 s (61-frame scan).

**(2) Mask editing — open, for a next step.** Planned in the detector window: brush / rectangle / polygon
add and erase on the mask (pixel or module-gap aware), threshold tools (hot / zero pixels, the 2D check's
candidates), undo, and the integrated pattern under the cake recomputed live (binner rebuilt only for the
changed pixels' bins), then *Save mask as…* EDF.

**Tests.** test_core 39 OK (new: sound pitch scale for two q ranges, Hz/Å⁻¹ ×2, scan length and loudness,
background silence, WAV). sound_test (new, playback recorded, no noise): all OK incl. one-frame scan
(0165 .xye) plays 3 s and Play releases. detview_test: integrated curves added. Full suite in `.venv` OK (all 16).
Sound not listened to by me; the WAVs of scan 1 (frame 2 Ti, frame 45 membrane, the scan at 10 fps) and of
synthetic Pt are in `MA7305/amorph_proto/`.

---

## 2026-12-05 — v0.29.0: detector image: load another mask (.edf) for comparison

**Request.** Load a different mask in .edf format on the detector image for comparison.

**Decisions.** *Load mask…* next to the mask mode; *use* = header mask / loaded mask for the overlay,
hiding and the cake (the cake's binner for the loaded mask is built once, ≈ 0.5 s, then cached); a fourth
mode *compare header vs loaded mask*: unmasked frame, red = header only, blue = loaded only, purple = both,
with pixel counts in the title (first load switches "mask off" to compare). A mask of another size is
refused with its size. The path is remembered and reloaded on the next frame of the same size. One loaded
mask at a time (load again to replace it).

**Tests.** detview_test: 10 × 10 EDF refused; `calibration/mask_soller_MR.edf` (the CeO₂ honeycomb mask)
vs the header's 20261201_mask_no_Soller_MM: header only 18 980, loaded only 2 127 069, both 402 379 px,
counts equal to the direct comparison; *use loaded* hides exactly its pixels and changes the cake. Full
suite in `.venv` OK (all 15).

---

## 2026-12-05 — v0.28.0: detector image: own slider (linked or not) and averaging of RAW frames

**Request.** Average RAW frames in the detector image (D) window and give it a slider that can be linked
to the main window or not. (Also asked: how hard is sound for the Play button, and how can a 1D pattern
or a scan become sound — answered in the conversation, not implemented.)

**Decisions.** A frame bar under the options: *linked to the main window* (default), ◀ slider ▶, label,
*average −m / +p*. Linked = one shared position: moving either slider moves both, and the main window's
−/+ averaging is used (boxes greyed, showing it) so the 2D image is exactly what the 1D pattern averages.
Unlinked = own frame and own averaging; the main window is not touched. A request is now a frame range;
the worker sums the RAW frames (flags of any frame hide the pixel) and keeps the last 12 frames in memory,
so stepping by one rereads one frame. Newest request still wins.

**Tests.** detview_test (new checks): sliders linked both ways; main −2/+2 → RAW frames 28–32 averaged and
equal to the mean of the five frames read directly; unlinked: main to 5 leaves it at 30, own slider 40 and
+1 → 40–41 with the main at 5; linked again → 5. Full suite in `.venv` OK (all 15).

---

## 2026-12-05 — v0.27.1: heatmap height fixed; thicker, easier-to-grab frame line

**Request.** The heatmap should keep its height (no moving it up / down, only left / right), and its
frame line should be thicker so it is easier to grab.

**Decisions.** The heatmap's view box takes mouse pan / zoom in x only and has y limits of exactly all
frames (−0.5 … n − 0.5, min = max y range = n), set on every scan load (a growing scan stays fully shown)
and on double-click; auto-range in y is off. The peak trace was already y-locked and linked. Frame line:
max(3 px, line width + 1), hover +2 px, a vertical-resize cursor, and handles at both ends: pyqtgraph's
grab zone of an InfiniteLine is ± (largest marker / 2 + half pen width + 1) px, so 18 px handles give
≈ ± 12–14 px along the whole line (12 px handles gave only ± 10 px).

**Tests.** layout_test (new checks): q-only mouse; scaleBy / translateBy / setYRange in y leave the range at
(−0.5, 100.5) for scan 0181; x still pans; grab zone ± 14 px at line width 4; frame line 3 px at line
width 1; frame line 5 px at line width 4 (the band edges stay 4). Full suite in `.venv` OK (all 15).

---

## 2026-12-05 — v0.27.0: suspected mask / integration artefacts; detector image window

**Request.** (1) Can the phase-character module flag features most likely caused by the mask / the
integration of the 2D detector? (2) Open and show the 2D image of the shown scan with and without the mask
— "not sure what exactly; suggest the most user-friendly, fluent solution". (3) Delete `.venv-refine`
(done: 1.0 GB; nothing in the repository needs it).

**Artefacts (B21).** First try: per-q 2D flags wherever the imprint (ring mean of T) has narrow structure
→ 112 intervals covering most of q, Ti rings included (textured rings contaminate T), and 16 % of a Ti
frame called artefact. The honeycomb ripple is everywhere (7–8 % rms), so intervals are the wrong tool for
it. Now: discrete events as intervals (masked gaps, coverage steps where a ring enters / leaves a module gap
or the detector edge, attenuation steps where it leaves the unshadowed rows) and the ripple *predicted* for
each frame, baseline × positive imprint ripple, counting only the sharp intensity it explains. 1D-only test
("same share of the pattern in every frame"): on scan 54 (6 mm overview) it hits exactly the gaps 2.1,
3.45, 6.5, 9.3, 12.6 Å⁻¹, but on scans 1 and 2 it also hits real scatter present at every depth (a Ti plate
spanning the scan, the 0.33 Å⁻¹ peak), so it is a candidate until a 2D event confirms it. Component
artefact share: first the frame median of artefact ÷ sharp (absent components looked 100 % artefact), now
intensity-weighted (Σ frames). Scan 1 with the detector check: suspected artefact 1.1–1.5 % of a frame's
intensity; Ti components 8–12 %, the two unassigned sharp components 29 % and 35 % (kept unassigned, the
share shown); gap 6.51 Å⁻¹ counted from the 1D data alone.

**Detector image (B22), the proposal implemented.** One window that follows the main slider (no extra
choosing): the RAW frame with the mask off / as a red overlay / hidden, log or linear, ÷ T once a detector
check exists; a cake tab whose q axis is linked to the main pattern, so zooming a feature in 1D shows where
around the ring it comes from; rings for the enabled phases, the suspected artefacts and the q under the
mouse (pattern, image or cake); hover readout of pixel / counts / q / χ / masked / T. Frames are read in a
thread with only the newest request kept, so dragging the slider stays fluent (35 ms per frame; first
frame ≈ 1.6 s for the geometry and ring tables). Rings are traced on 720 rays from the beam centre (fast for
any number of rings; pyqtgraph's isocurve would be slow on 4.5 Mpx); they lie within a pixel of their q
(1 px ≈ 0.0125 Å⁻¹ at q 2.8, 225 px from the beam). Not done: averaging several RAW frames like the main
window's −/+ window (shows the frame at the slider).

**Tests.** test_core 38 OK (new: 1D invariant / gap / confirmation / ripple, 2D steps and ripple, ring
tracer). detview_test (new) ALL OK on sample 06 scan 1 (ring contrast 23.2 image vs 22.9 1D at 2.82 Å⁻¹;
79 688 masked pixels with counts shown with the mask off). amorph_test ALL OK (profile now 7 curves, 1D
artefacts before the check). smoke, live, compare, fit, layout, yrange, log, scanfit, samples, series,
refine_gui, phasemin OK — all in `.venv`. Not checked on a real screen (offscreen only).

---

## 2026-12-05 — v0.26.0: per-phase minimum intensity of the reference lines; refine_gui_test failure explained

**Request.** (1) Why were the tests run with `.venv-refine` (discontinued in v0.23)? (2) Look into the
refine_gui_test failure. (3) Per phase, hide all reflections weaker than a set share x of the strongest
(e.g. 0.3), in the pattern and in the heatmap.

**`.venv-refine`.** v0.23 made `.venv` the one environment, but this laptop's `.venv` had never been
re-installed since: it had no rietx and no scipy, while the old `.venv-refine` still had them, so the
v0.25 tool tests used it. Fixed by installing requirements.txt into `.venv` (rietx 1.13.0, gemmi, scipy,
matplotlib, hdf5plugin); all tests below ran in `.venv`. `.venv-refine` is no longer used here and can be
deleted (install.bat says so; the code's fallback to it stays for installs not yet redone).

**refine_gui_test "weight fractions".** Not a code regression: v0.15.0 code (worktree) gives the same
result. The Rietveld step fitted Pt + Ir on scan 0181 frame 80, which has no Pt or Ir peaks (background
with the Soller ripple; Ti layers are at frames 20–50): with intensities fixed by the structure both
scales go to 0 ("phase not seen"), so rietx has nothing for a weight fraction. Le Bail only "found" them
because free intensities fit noise (cells at the ±2 % bound, size at the 2 nm floor, flagged). The pass in
v0.15 was a tiny non-zero scale. Changes: the checks now say "No weight fractions: the scale of Pt, Ir went
to 0 (phase not in this frame, or its structure / cell does not fit the peaks)"; the test accepts that on
such a frame, checks the message, and then fits α-Ti + Pt on the scan's strongest Ti frame (46): Pt 1.4 %,
α-Ti 98.6 %, sum 1.

**Per-phase min I (B10).** A box next to every phase toggle (0–100 %, "all" = off). The phase's lines use
the larger of the global *min I* and its own value in the pattern, the stick strip (also hides the weak
sticks there), the heatmap (≥ 15 % still), hkl labels and the hover. Remembered per phase name
(`phases_minI`), kept over *Reload*. In % like the global *min I*; the tooltip says 30 % = 0.3.

**Tests (all in `.venv`).** test_core 35 OK; phasemin_test (new) ALL OK; refine_gui_test (0181 frame 80
+ 00_ceria_with_Soller_DT CeO₂) OK; amorph, smoke, live, compare, fit, layout (phase grid now 4 columns),
yrange, log, scanfit, samples, series OK. Not checked on a real screen (offscreen only).

---

## 2026-12-05 — v0.25.0: phase character window (crystalline / nanocrystalline / amorphous) and 2D detector check

**Request.** A module to identify amorphous and crystalline phases in a scan: a qualitative flag and
semi-quantitative trends along a depth profile through the MEA (Nafion, carbon GDL, maybe MPL, nano Pt,
Ir, IrO₂, IrOₓ, α-Ti; Ti appears several times through sample parallax), no reference measurements (air
and cell scatter may count as amorphous), and the 2D RAW frames used where it helps, especially to spot
mask / integration problems. The user confirmed sample 06 was measured with the Soller collimator and
that the honeycomb mask (made from a CeO₂ capillary, a point source) is deliberately not used for MEA
stacks (a line source); the upper module rows are attenuated by the current collectors and end plates.

**How phases are grouped.** SNIP only sorts each point by the width of the feature under it; it knows
nothing about phases. The grouping comes from the scan: points of one phase rise and fall together along
the depth profile, which NMF of the frame stack turns into components with profiles; stick matching names
them.

**Decisions (prototype on sample 06 scan 1 first, `MA7305/amorph_proto/`, outside the repository).**
- *Width split:* B₁ on the pattern ÷ a smoothed copy (σ 0.12 Å⁻¹): plain SNIP shaved ~15 % off the top of
  the 2·10⁷ ionomer halo at 1.05 Å⁻¹ into "sharp". First window 0.035 Å⁻¹ (Ti Bragg FWHM here
  0.027–0.034 Å⁻¹): 0.05 put 36 % of a FWHM-0.15 nano peak into "sharp", 0.035 puts 15 % while keeping
  88–97 % of a Bragg peak. Width alone cannot separate nano Pt (FWHM ≈ 0.19) from the narrow ionomer halo
  (≈ 0.35–0.4): every setting tried (also a flattened second stage) put 50–75 % of that halo into
  "medium". So the parts are named sharp / medium / broad / background, and nano vs amorphous comes from
  the components.
- *Classes from components:* broad components matched against crystalline phases only, q 2–10 Å⁻¹
  (halos weak there): Ti peak bases 0.90, catalyst layer Pt 0.86 (Ir 0.85: indistinguishable at that
  width), GDL graphite 0.64, membrane 0.53 → threshold 0.7. A broad component of a phase that also has a
  sharp component is the peak bases (Ti through a thick plate) → crystalline. Matching all phases with
  σ 0.1 let polymer sticks (PE, PTFE, Kapton) win on any halo, and cosine similarity let dense phases
  (hollandite, 1232 reflections) match everything → Pearson correlation. `"polymer": true` in phases.json
  (PE; sticks-only phases count as polymer).
- *Speed:* stick matching per phase × stretch × σ took 32 s per scan; the broadened stick curve is now
  computed once and read at q / s → 3 s for the whole analysis of 61 frames.
- *2D:* geometry in numpy (pyFAI formulas; checked against pyFAI 2026.9 on Python 3.12: |Δq| < 3·10⁻⁶ Å⁻¹,
  identical solid angle × polarisation), EDF reader / writer (identical to fabio), frames through the
  master (35 ms per frame). Transmission map T relative to the module row with the beam: the median over
  frames picked up textured Ti rings, a 30 % quantile less so (np.nanquantile took 190 s → np.partition,
  9 s). The 1D imprint of T is shown as a diagnostic only: dividing 1D frames by it distorted the Ti
  peaks (the attenuation depends on where along the beam a layer scatters). Hot pixels: a pixel hot in
  every frame is part of T, so hot = T > 3 × its 5 × 5 median; "T < median / 3" flagged 515 honeycomb-wall
  and low-count pixels, so dead = zero in every frame with neighbours ≥ 5 counts (3 hot, 2 dead remain).
  Honeycomb rms within each module row (the attenuation steps between rows read as 0.06 on a flat field).
- Dependencies: hdf5plugin (requirements, run_viewer.bat checks it); scipy not needed (numpy only).

**Sample 06, scan 1 (h1tz −3.578 → −3.278).** Sharp components: three α-Ti (different 100/002/101 ratios:
texture; q stretch ×1.000–1.003, small parallax), graphite 002 at the top, two unassigned (low-q peak and
the halo ripple). Broad: Ti bases, Pt nanocrystalline at frame ≈ 30, ionomer halo 1.05 Å⁻¹ amorphous,
carbon 1.84 amorphous. Classes: frames 0–21 crystalline, 24 mixed, 27–60 amorphous; nanocrystalline share
peaks at 0.10 at frame ≈ 30 under the ionomer. Detector: mask 20261201_mask_no_Soller_MM found in
`calibration/`, honeycomb rms 0.31 (present), 1D ripple 7–8 % rms, module rows (top → bottom) —, —, 0.26,
0.33, 0.46, 0.55, 0.64, 1 (top two beyond the reference row's q), spot index Ti frame 0.23 vs membrane
frame 0.05.

**Tests.** test_core 35 OK (new: width split, NMF, stretched Pt match, classes, geometry, EDF + mask
lookup, exact ring median, synthetic detector check with honeycomb, attenuated rows, hot and dead pixel,
flat field). amorph_test (new) ALL OK on sample 06 scan 1. smoke, live, compare, fit, layout, yrange, log,
scanfit (0181), samples and series (sample 06 in PROCESSED_DATA/, other scan 0181, calibration/) OK.
refine_gui_test (0181 frame 80 + 00_ceria_with_Soller_DT CeO₂): mask flag OK, then "weight fractions"
FAILS — the same failure with v0.24.0 (changes stashed), in `.venv-refine` on this laptop; not caused by
this change, to be looked at. Not checked on a real screen (offscreen tests have no fonts).

---

## 2026-12-05 — v0.24.0: shifted scan ranges are one position; all motors on hover and under the slider

**Request.** Show all relevant motor positions when hovering over positions, the ones changing between
positions in bold, and a line with them under the slider. Checking sample 06 first, the user asked to merge
P3 (scan 2, h1tz −3.44→−3.14) and P4 (scan 4, −3.64→−3.34): same spot, the range moved by 0.2.

**Decision.** Scanned ranges no longer have to match within ±0.005: same width (±0.005) and overlapping is
enough, so a re-centred range on the same layer is one position, while a range moved by more than its
width (another layer) stays separate. The position keeps the union of the ranges and its label says
"(shifted)". Each position now carries `differ` (motors whose fixed value or scanned range differs between
positions) and `shifted`. `samples.motor_parts` / `motor_html` format all motors: scanned first, then the
changing ones (bold), then the rest. Tooltips of the Pos. column, sample rows and series position rows
use it (rich text); a new line under the frame slider shows the open scan's own values.
Labels of merged positions change, so their tick in the series boxes falls back to the default once.

**Tests.** Sample 06: P1 26, P2 24, P3 2 (scans 2, 4, shifted), P4 1 (54); differ = h1tz, h1tx, h1ty, nai,
sampx, sampy. test_core 27 OK (new: shifted/other layer/wider ranges, motor_parts order). samples_test OK
(new checks: P3 merge, Pos. tooltip bold/plain motors, motor line under the slider, hidden without motors).
series_test OK (4 positions in the series box). live, compare, layout, log, yrange, smoke OK; fit_test
(scans 0179, 0181) and scanfit_test (0181) OK. Not checked on a real screen (offscreen tests only).

---

## 2026-12-05 — v0.23.0: one environment for the whole program

**Request.** One environment instead of `.venv` (viewer) + `.venv-refine` (rietx, and since v0.22.3 h5py).

**Decision.** The split existed only because `py -3` made the viewer's `.venv` with the newest Python
(3.15), for which gemmi (rietx) and h5py have no Windows wheels. Every dependency has 3.14 wheels, so
`install.bat` now picks Python 3.14 … 3.11 (as install_refine.bat did), replaces a `.venv` made with
another Python, and installs everything from one requirements.txt (gemmi and h5py binary-only: nothing
is compiled). The fit engine stays a separate process (stoppable, timeout) but runs the same `.venv`
Python. install_refine.bat calls install.bat; requirements-refine.txt includes requirements.txt.
run_viewer.bat installs added packages, or says to run install.bat on an unsupported Python. The
`.venv-refine` fallbacks (engine, master reading) stay for installs not yet redone.

**Tests.** install.bat in a fresh copy of the repo: `.venv` on Python 3.14.8, "viewer, h5py, rietx 1.13.0
OK"; with a `.venv` made by Python 3.10 it is replaced. In that environment: samples_test OK (positions
read directly), refine_gui_test OK with the engine = the same `.venv` Python. All other tests OK.

---

## 2026-12-05 — v0.22.3: sample positions on Python 3.15 (h5py read through .venv-refine)

**Report.** With v0.22.2 run_viewer.bat tried to install h5py on the user's PC and failed: the viewer
runs on Python 3.15, h5py has no Windows wheel for 3.15, pip fell back to building from source and found
no HDF5 library ("Could not find module 'hdf5.dll'").

**Decisions.**
- Same answer as for rietx (gemmi): use the refinement environment (.venv-refine, Python 3.11–3.14, where
  h5py wheels exist). When `import h5py` fails, `samples.read_master_any` runs
  `.venv-refine python -m xrdlive.samples MASTER MOTORS`, which prints the scans as JSON (0.9 s for sample
  06's 105 MB master); from the backend thread, without a console window.
- requirements.txt: `h5py; python_version < "3.15"` (install.bat no longer tries to compile it);
  requirements-refine.txt and install_refine.bat install h5py (binary only); run_viewer.bat installs only
  binary packages, skips h5py on 3.15 and adds h5py to an existing .venv-refine.

**Tests.** test_core: no h5py and no .venv-refine → "install the refinement environment". samples_test:
with h5py blocked in the viewer's Python, the master read through .venv-refine equals the direct read
(fixed motors, scanned range, per-point axis). All other tests OK.

---

## 2026-12-05 — v0.22.2: say why a sample has no positions; run_viewer installs missing packages

**Report.** v0.22.1 did not assign positions on the user's PC.

**Finding.** Reproduced with a Python without h5py: the master is found but cannot be read; positions
stay empty and the only sign was an 8 s status-bar message. h5py came into requirements.txt in v0.20;
`git pull` does not install it, and run_viewer.bat did not check.

**Decisions.** run_viewer.bat checks the imports and runs `pip install -r requirements.txt` when one is
missing. The samples list shows the reason in red on the sample's row ("⚠ no positions: h5py is not
installed…", "no master file", or the read error) with every master path tried in the tooltip.

**Tests.** test_core: no master → reason lists the RAW_DATA path tried; h5py missing → "h5py is not
installed". samples_test: a sample without master shows "⚠ no positions". All other tests OK.

---

## 2026-12-05 — v0.22.1: automatic scan fits use settings frozen when ticked

**Request.** Fit one sample automatically while browsing / trying fits on another: changing the tab's
phases or range must not change the automatic series.

**Decision.** Ticking *fit every new scan automatically* takes a snapshot of every scan-fit setting
(the same dict a job is made from) and the automatic and grow-refit jobs use it; *open scan's sample* is
resolved to the sample open at that moment, so browsing another sample does not move the automatic fits.
Untick / tick again = take the current settings; the snapshot is remembered between sessions.

**Tests.** scanfit_test: after ticking, Ir unticked and q max changed: the automatic job keeps Pt+Ir,
q 2–9 and the same setup id, a manual job gets the new setup. All other tests OK.

---

## 2026-12-05 — v0.22.0: failed calibrations never chosen; sample choice for "Fit these scans"

**Requests.** (1) Guard against failed calibrations: `calibration/…_0142_p4_lima1_0000_CeO2.json` (Rwp 0.77,
U 426, zero −7.3°) would have been chosen automatically for 80 keV scans. (2) On the server the layout is
`…/RAW_DATA/<sample>` next to `…/PROCESSED_DATA/<sample>` (the laptop copy differs). (3) It was not
visible how *Fit these scans* is limited to one sample.

**Decisions.**
- A calibration with Rwp > 0.35 (rietx's "immature" level) or |zero| > 0.5° 2θ is failed; `mismatch` lists
  it as a reason, so the automatic rule never takes it and says it was skipped; by hand it is flagged red,
  marked ✖ in the list and in `profiles`; a calibration job reports it. Not deleted: the user decides.
- The server layout was already handled (`PROCESSED_DATA` → `RAW_DATA` in the path, tried first); now
  tested on a copy of the real master in a `visitor/ma7305/id31/20261201/{RAW,PROCESSED}_DATA/<sample>/…`
  tree: found in RAW_DATA, same positions, and the PROCESSED copy's own links resolve (read through it).
- v0.20 limited *Fit these scans* silently to the samples ticked in the scan list. Now an explicit
  **sample** box sits next to the scan field (Refinement and peak fit): *open scan's sample* (default),
  a sample by name, or *all ticked samples*; scan numbers restart per sample, so "1-3" means scans 1–3 of
  that sample. Automatic fits of new scans follow the same box (the open scan's sample follows a new
  sample when *Auto-open newest scan* switches to it). The status line names the sample.

**Tests.** test_core: failed calibration skipped (note names it), default when it is the only one,
flagged by hand. samples_test: server layout (above); sample box lists open / both samples / ticked;
"181" in sample 06 → nothing; "1-3" → 3 scans of 06; open scan's sample follows the scan; empty filter →
its 53 scans; peak fit with sample 01electrolyzer → its 1 scan, ticked → 53; new scans of the other sample
not fitted. All other tests OK.

---

## 2026-12-05 — v0.21.1: Rietveld on sample 06 (120 keV); plot title names the method

**Request.** Test the Rietveld refinement on 06_electrolyzer_Pt_and_Ir_120kV with the new 120 keV CeO₂
calibration (calibration/CeO2_120keV_integrated, profile `04_electrolyzer_Pt_GDE_0001_0142_p4_lima1_q_0000_CeO2`).

**Calibration.** The 120 keV profile matches sample 06 (λ 0.10332 Å, mask 20261201_mask_no_Soller_MM,
distance 0.7305 m; Rwp 0.080) and is chosen automatically. The same folder also holds
`04_electrolyzer_Pt_GDE_0001_0142_p4_lima1_0000_CeO2.json` (λ 0.155 Å = 80 keV, Rwp 0.77, U = 426, zero
−7.3°): a calibration on a pattern that is not CeO₂, or a failed one. It would be chosen automatically for
80 keV scans with that mask and distance measured after 2026-12-04 18:50: it should be removed or not
used (reported to the user; not deleted here).

**Results, scan 3 frame 30, q 2–9, median 5** (CLI, `--profiles ../calibration`):
- Pt + Ir + α-Ti, Le Bail: Rwp 0.057, Pt a 3.900, Ir pushed to +2 % (3.916): both phases on the same fcc
  peaks. Rietveld: Rwp 0.045, Pt at +2 % and 2 nm (a broad hump), Ir 3.912 takes the fcc peaks; weight
  fractions (Pt 17, Ir 26, Ti 57 %) meaningless.
- Pt + α-Ti with Pt's a allowed 3.83–3.93 (limits, R18): Le Bail Rwp 0.050, Pt a 3.9275 ± 0.0057, 4.8 nm;
  Rietveld Rwp 0.048, Pt a 3.9228, 3.1 nm, Ti a 2.9503 / c 4.6965, wt Pt 40 %, Ti 60 % (of the modelled
  crystalline phases; Ti is spotty, see below). No flags. At this frame Ir is not seen as a separate
  crystalline fcc phase; one fcc phase at the Pt cell explains the peaks better.
- Remaining: a single-grain spot at q 2.68 (α-Ti 002, coarse PTL grains: median 9 halves its effect,
  Rwp 0.042), and two unexplained peaks at q 2.09 / 2.14 Å⁻¹ (d 3.00 / 2.93 Å, ~4 % of the strongest)
  not explained by Pt, Ir, α-Ti.
- The CLI plot title said "Le Bail" for Rietveld fits: it now names the method.

**Tests.** All tests OK (refine.py change is in the CLI only).

---

## 2026-12-05 — v0.21.0: trends and heatmaps per sample position; leave out scans

**Request.** Peak fit and Le Bail / Rietveld trends should reflect alternating positions: with scans
alternating between positions, one trend / heatmap per position. Scans that crash should be removable
from the trends by typing them.

**Decisions.**
- One shared state (main window: split, positions shown, left-out text per sample, aborted on/off) and
  the same *Positions and scans* box in both windows, so they never disagree; a change redraws both.
- A series is the position (B19), named with the sample only when several samples are ticked; rare
  positions (alignment, aborted) start unticked. The scan list's sample ticks always apply.
- Left-out scans are typed per sample in the scan-filter syntax (ranges and names work), plus a
  right-click on a point / heatmap cell; aborted scans (Bliss end reason) are left out by default, since
  their frames do not cover the range.
- Plots: with several series, colour = series and symbol = phase (colour = phase otherwise, as before).
  Heatmaps: a grid, parameters × series, x linked. A position's scans are every second (or n-th)
  column; each scan fills the columns up to halfway to its series' next scan, as the frames already do
  between sampled frames, and hover / click resolve to the scan that fills the cell.
- *Refit all these scans* refits what the trends show (left-out scans and hidden samples are not refitted).

**Tests.** series_test (new, sample 06 + another sample): peak fits of 53 scans: one series without the
aborted scan 4; per position P1 / P2 with exactly those positions' scans; P3 when ticked; "5, 7" left out
in both windows; one legend entry per series. Le Bail scan fits of scans 1–3, 5–7 (frames 20-40:10, 4
workers, 43 s): series P1 = 1, 3, 6 and P2 = 5, 7 (P3 = scan 2 unticked); heatmaps a|P1, a|P2, amount|P1,
amount|P2; P1 columns from scans 1, 1, 3, 3, 6, 6; the cell at scan 4, frame 30 → scan 3; leaving out 3 →
P1 = 1, 6 and "3" shown in the peak fit window; another sample only → no points; two samples → series
named with the sample. All other tests OK.

---

## 2026-12-05 — v0.20.1: scanned motor as a second axis of the heatmap

**Request.** A second y axis next to the heatmap with the motor positions (of the motor that was scanned).

**Decisions.** The master already gives the scanned motor's value at every point
(`positioners/h1tz`, 61 values, unit attribute "mm"; the aborted scan 4 has its 40). These are kept per
scan; heatmap row f = scan point `frame_idx[f]`. The axis (pyqtgraph AxisItem subclass) asks for "nice"
ticks in motor units over the visible rows and maps them back to rows by interpolation, so the labels are
round motor values, not frame numbers with odd decimals; for a non-monotonic motor it falls back to frame
ticks labelled with the motor value. Hidden when nothing is known (loose zips). The frame label and heatmap
hover show the value as well.

**Tests.** samples_test: scan 3 of sample 06 shows "h1tz (mm)", −3.5780 at frame 0 and −3.2780 at
frame 60, ticks −3.5, −3.4, −3.3 at the matching rows, frame label "h1tz −3.5780"; a scan without a
master has no motor axis. All other tests OK.

---

## 2026-12-05 — v0.20.0: samples and sample positions; fits per sample

**Request.** The data should reflect the structure of the experiment: choose the sample(s) to look at;
find the measurement positions automatically from the motors (h1*, sa*, n*, fty, ftz, fzh) in the
master .h5 and sort the scans to them, the frequent positions first (alignment scans are few). "Fit
scans" in the Refinement tab fitted the given scan numbers in every sample.

**Findings.** The `<dataset>.h5` in PROCESSED_DATA holds only titles, times and end reasons; its
`instrument` group is an external link to `../../../RAW_DATA/<sample>/<dataset>/<dataset>.h5`, which
did not resolve on the analysis PC. The RAW master (here renamed: `06_…_PROCESSED_DATA` next to the RAW
sample folder `06_…`) has `N.1/instrument/positioners`: a number per fixed motor, an array for the
scanned one. Sample 06: positions alternate (P1 at h1tx 6.68 / nai −0.29, P2 at h1tx 6.61 / nai −0.58,
different z ranges), but not strictly every second scan (16 and 17 are both P1, 29 is missing), and
scan 2 was at h1tx −6.61 (sampx −9.09) like the aborted scan 4: a separate position. So grouping by
motors, not by a period. sampx / sampy follow h1tx / h1ty; keeping them costs nothing.

**Decisions.**
- Sample, dataset and scan come from the name (works for loose zips too); the master is looked for
  next to PROCESSED_DATA (replace `PROCESSED_DATA` → `RAW_DATA`; `<sample>_PROCESSED_DATA` → `<sample>_RAW_DATA`
  or `<sample>`), in RAW folders set by hand, then the PROCESSED copy (links work at the beamline).
- Read in the backend thread with h5py (`locking=False`: Bliss writes the file during the experiment),
  cached by modification time (sample 06: 0.4 s per read). h5py added to requirements.txt.
- Position = same scanned motors and requested range (from the title: an aborted scan keeps its
  requested range) and the same fixed motors, ±0.005 mm / deg; greedy grouping in scan order. Sorted by
  number of scans; < 3 scans = rare. Count time is not part of a position (scan 5 is P2 at 1 s).
- Samples list: new samples ticked (nothing hidden unexpectedly), unticked ones remembered. Unticked
  samples are hidden from the scan list and left out of *Fit these scans* (both windows), automatic fits
  and pins of new scans, and auto-open.

**Tests.** test_core: names, titles, master candidates, grouping (tolerance, rare, labels with only the
differing motors). samples_test (new): sample 06 + another sample: positions [26, 24, 1, 1, 1] from the
motors, P1 = 1, 3, 6, 8, …, 16, 17, Pos. column (3 → P1, 5 → P2, 2 → P3), Command "(user_abort)" for 4,
samples list, hiding, "181" finds nothing in the ticked sample, "1-3" queues 1, 2, 3 of sample 06 only,
peak fit takes the ticked sample's 53 scans, new scans of a hidden sample are not passed on, remembered.
All other tests OK.

---

## 2026-12-05 — v0.19.0: limits set by hand; weak phases held in scan fits

**Request.** Bounds (and fixed values) for the fitted / fixed parameters of the Le Bail / Rietveld fit:
a Ti phase "explodes" when its amount goes down, where it should stay about the same.

**Decisions.**
- Limits are values, not new modes: fit / fix stays in the phase table; the *Limits…* table adds Value
  (start of a fitted parameter or the value a fixed one is held at), Min and Max, in the user's units (Å,
  nm, %, Å², °2θ), converted to rietx's lor_size / lor_strain (°2θ) in the engine. Empty = the old guard
  rails, now centred on the typed value. A fixed size / strain with a value keeps that broadening (before,
  "fix" meant none).
- rietx validates every assignment: bounds are opened, the value set (clipped), then the bounds set
  (setting min first failed with "value 0 outside bounds" and the GUI kept showing the previous fit).
- The fit flags a parameter on a bound set by hand ("size at your lower bound 30 nm"), like the guard rails.
- For the "it should have stayed the same" case a bound alone is not enough when the phase is nearly
  gone (it then sits on the bound). Scan fits get a second pass: per phase the strongest frame of the scan
  is the reference, and frames where the phase is below x % of it (or not seen) are refitted with its cell,
  size and strain fixed there, amount free. Those frames then carry no cell / size / strain for that phase
  in the trends (NaN, not the copied value: it was not measured there). Held frames are not planned again;
  a frame that becomes the strongest later does not trigger refits of earlier jobs.
- Limits and the hold are part of the setup id: a new series, never mixed with the old.

**Tests.** test_core: limit parsing, effective ranges (cubic / hexagonal), bound detection, setup ids,
weak-phase plan and held setup. refine_gui_test: limits table (11 rows, no c for cubic), value from the
last fit, Pt a fixed at 3.9300 → 3.93 exactly, Ir size in 30–40 nm → 30.0 and flagged "at your lower bound".
scanfit_test: hold below 50 % → frame 60 refitted with Pt held at frame 50 (cell equal, no esd), trends
show no Pt a there but its amount. All other tests OK.

---

## 2026-12-05 — v0.18.1: heatmap lines as thick as the pattern lines

**Request.** In the viewer heatmap, lines should be as thick as in the diffractogram, including the
current-frame line and the −/+ averaging lines.

**Decision.** One width for all of them: the *line width* setting (default 2 px) now also sets the
heatmap's reference lines (were 1 px), its current-frame line (was 1.5 px), the edges of the averaging
band (were 1 px) and the peak trace's frame line (was 1.2 px). The hover highlight of the frame line is
1.5 px wider.

**Tests.** layout_test: at 4 px the heatmap reference lines, frame line, trace line and both band edges
are 4 px. All other tests OK.

---

## 2026-12-05 — v0.18.0: browse the fits of whole scans frame by frame

**Request.** The Fit view of whole-scan fits should work like the main viewer: a slider to move between
frames and the scans in a list to switch between them.

**Decisions.** Scan jobs only kept the numbers per frame, so there was nothing to draw. Each worker now
saves the full result dict (the same one a single-frame fit gives the Fit view, shared as
`refine.result_dict`) as one gzipped JSON per frame in `<scan>__<setup>.fits/` next to the results file,
floats rounded to 6 digits: ~50 kB per frame (101 frames ≈ 5 MB per scan and setup). One file per frame
keeps appends safe with parallel workers and lets the browser read just the frame shown, in a worker
thread (no file I/O in the GUI thread), with a small cache so sliding back and forth is instant. Frames
fitted before this version have no curves: the engine fits them again on the next run with the same
setup instead of skipping them (the rest stays skipped). The browser is its own window (series, scan
list with ✖ counts, the Fit view embedded, an Rwp-vs-frame strip to spot where a fit breaks down, frame
slider snapping to fitted frames); FitView gained an embedded mode that keeps a zoom between frames.
Clicks in the Trends window also move the browser when it is open; "main viewer follows" is optional
(off: moving through fits should not reload big scans in the main window by default).

**Tests.** scanfit_test: curves file per frame (52 kB) with phase curves, ticks and checks; a deleted
curves file → that frame alone fitted again; browser opens on the open scan, frame 50 shown with
Pt/Ir/observed/calculated/background, slider at 44 stops on 40, ▶ stops at the last fitted frame,
"3 of 3 fitted", zoom kept from frame to frame, Rwp strip with 3 frames. All other tests OK.

---

## 2026-12-05 — v0.17.0: heatmap of fitted parameters (frame × scan)

**Request.** A plotting option showing the selected fitted parameters as a heatmap with the frame on y
and the scan number on x.

**Decisions.** One heatmap per ticked parameter (same checkboxes as the trend plots) for the chosen
phase and amount measure, in place of the trend plots (toggle). Columns at the scan number (gaps in
the numbering stay blank), frame 0 at the top as in the main heatmap, viridis with 1–99 % levels (one
bad frame must not flatten the map) and an adjustable colour bar. Scans fitted every n-th frame:
each fitted frame fills up to halfway to its neighbours, otherwise a 0-180:5 series would be four
empty rows out of five; the cell keeps its fitted frame for hover and click. "Hide fits with problems"
blanks those cells.

**Tests.** scanfit_test: heatmaps for the ticked parameters (no map for size, held in that series:
"no values" shown), matrix 101 frames × 1 scan, frame 50 = Pt a, row 45 → fitted frame 40, row 46 → 50,
row 30 empty, mouse at row 52 → frame 50, toggling back to the plots. All other tests OK.

---

## 2026-12-05 — v0.16.1: trend points at frame N / averaged windows; refit all scans

**Request.** More choices for the point standing for a scan in the trends (a specific frame, that frame
with ± frames averaged, the maximum with ± frames averaged) and refitting all scans with the current
per-phase settings.

**Decisions.** "Specific scan number" read as a specific frame (slider position) of every scan, since
the point chooses the frame per scan. Averaging here is of the refined values of fitted frames in the
window (mean ± standard error), not of the patterns (that is the −/+ averaging of the scan fit itself);
frames not fitted in the window are left out, and a scan with none has no point. *Refit all these scans*
queues the series' scans with the tab's current setup (a new series when anything changed) and shows
the new series once it has results.

**Tests.** scanfit_test adds: frame N = 50 → that record; frame 45 (not fitted) → no point; frame 50
−10/+10 → mean of 40, 50, 60 with s.e.; most Pt (frame 60) −10/+10 → mean of 50, 60; refit with Pt
size fixed → second series of 3 frames, sizes not refined, shown first; a new window reads 6 saved
fits back. All other tests OK.

---

## 2026-12-04 — v0.16.0: fit whole scans, trends vs scan number, per-phase options

**Request.** Fit the whole scan frame by frame and every incoming scan from the Refinement tab; show
the trends of scale, crystallite size, lattice parameter (and microstrain) against the scan number,
like the peak-fit window, by default at the frame with the largest fraction of the chosen phase; fit
options adjustable per phase.

**Decisions.**
* *Where the work runs.* A scan job goes to the rietx engine with the scan's source; the engine reads
  the scan itself (no file I/O in the GUI thread, no 180-frame payload through stdin) and fits frames
  on a process pool (`workers`, default min(4, cores/2)); records are streamed one per line, so the
  trends grow while a scan is fitted. Each frame starts cold (IrOx rule: no chaining between patterns).
* *Setups.* Everything that changes a result (method, phases, options incl. per-phase, q range,
  median, chosen profile) is hashed into a setup id; series of different setups are never mixed and
  frames done with a setup are skipped. Results are saved per scan and setup as JSON lines and read
  back by the engine at start (one record per line, so an interrupted write costs one frame).
* *Amount of a phase.* In Le Bail the phase scale is degenerate with the free intensities (held at 1),
  so the "most of the phase" frame is chosen by the integrated intensity of the phase's own curve
  (∫ dq above the background); in Rietveld by the scale (or wt %, intensity, selectable).
* *Per-phase auto.* All phases on *auto* switch together (≤ 4 models), keeping the model comparison
  cheap enough for per-frame use; per-phase "fit"/"fix" are exact.
* *Growing scans* (automatic mode): refitted every ≥ 5 new frames or after 60 s without growth; only
  the new frames are fitted.

**Tests.** New `tools/scanfit_test.py` (scan 0181, Pt+Ir, frames 40–60:10, 2 workers): per-phase
options passed and used (Ir cell held, Pt strain refined), 3 frames fitted in 5 s, saved file, rerun
skips all, trend window one point per scan at the frame with most Pt (frame 60), frames-of-one-scan
3 points, all phases, mean, automatic queue for a new scan, a new window reads the 3 saved fits back,
per-phase options remembered: OK. layout_test updated for the third Refinement section. test_core 22
passed; smoke, live, compare, fit, layout, log, yrange, refine_gui: OK.

---

## 2026-12-04 — v0.15.0: Rietveld option; background diving at the range end fixed

**Reports.** Photo of scan 05_electrolyzer_Pt_GDE 0055 frames 13–15, Pt, q 2–10: the background
dives at the high-q end (auto background; setting the number of terms did not help). Request:
Rietveld (structure factors) as an alternative to Le Bail in the Refinement tab.

**Cause of the dive.** rietx generates reflections up to 0.5° 2θ beyond the fitted range
(`REFLECTION_MARGIN_DEG`, chosen for lab Cu data). At 120 keV (λ ≈ 0.103 Å) that is ≈ 0.53 Å⁻¹, so with
the range ending at q 10, Pt 620 (q 10.14) and 533 (q 10.52) are in the model with only a tail in the
range. In Le Bail their intensities are free; with broad (6 nm) Lorentzian tails they and the last
Chebyshev terms trade, and the background dives while the phase fills the gap (visible as the blue
fill at the end of the photo). The number of terms only moves the trade around.
Measured (0055 not on this machine): scan 0181 frame 50, Pt/Ir/IrO₂/α-Ti, q 2–10, 11 terms:
background at the end 57 % of the data floor, phases 144 % of the calculated intensity there; with
reflections only up to 0.05 Å⁻¹ beyond the range: 110 %, 8 %. MEA scan 0199, 6 terms: 29 % → 93 %.
*Fix:* Le Bail uses a 0.05 Å⁻¹ margin (rietx's module constant set for the fit, restored after);
Rietveld keeps rietx's (tail intensities fixed by the structure). New check: background at either
end below 70 % of the local data floor. If it still fires: end the range between peaks, fewer terms,
or fix the size.
*Also found:* with nothing to stop it, microstrain ran to 8–10 % on scan 0199 (a weak Pt signal on a
large broad background): a "phase" that is a broad hump. Bounded at 2 % and flagged at the bound.

**Rietveld.** rietx mode "rietveld" with our stages (scale + background → cell → broadening →
"structure": B per atom and/or spherical-harmonics texture, by option). Weight fractions from rietx's
QPA (Z·M·V, with esd). Tests: CeO₂ standard, B fitted: a 5.41200 Å, Rwp 0.143 (Le Bail 0.092),
B(Ce) −0.24 Å² flagged as unphysical — an intensity fall-off with q not in the model (to look at:
polarization/solid-angle normalisation of the integration, absorption). MEA 0199 Pt with SH4 texture:
Rwp 0.021, B −0.3 ± 8 (undetermined, flagged). Scan 0181 frame 50, four phases, SH4: Rwp 0.41, Ir not
seen, IrO₂ cell at bound, wt % Pt 2.9 ± 1.8, IrO₂ 3.0 ± 2.1, α-Ti 94 ± 2.5 — not usable (fit
immature), as the checks say. Weight fractions only count the modelled crystalline phases.

**Tests.** test_core 22 passed; smoke, live, compare, fit, layout, log, yrange OK; refine_gui_test
adds: B/texture disabled for Le Bail; Rietveld with texture → weight fractions summing to 1, texture
per phase, Rietveld named in result and Fit view: OK.

---

## 2026-12-04 — v0.14.0: Le Bail fit options, quality checks, Fit view

**Request.** Show the refined pattern with background and phases deconvolved (like the IrOx figure) to
judge the fit; take the evaluation criteria from the IrOx contract/journal because the fits are "off";
tick options to fit/fix size, microstrain, number of background terms, or choose them automatically.

**Why the fits were off.** The background was 4 unseeded Chebyshev terms: on scan 0181 frame 50
(q 2–9, Pt+Ir) Rwp 0.71; seeding alone 0.58; rietx's automatic background (16 terms there) and more
phases (Pt, Ir, IrO₂, α-Ti) 0.41. The rest is phases missing from the model (unexplained peaks, the
sharp peak at q ≈ 3.63) and a very narrow, few-point strongest peak.

**Evaluation criteria taken from the IrOx contract/journal** (now `refine.assess`, CONTRACT R5a):
look at the fit first, statistics never alone; a term stays free only if it converged, is off its
bounds and > 3 esd, else it is held; residual serial correlation (Durbin–Watson) inflates esds and
BIC must use effective points N/f²; "needed by ΔBIC but < 3 esd" is reported, not hidden; a
background below zero trades with the phase; unexplained peaks = missing phase; size correlates with
the background; overfitting is judged on held-out data (not done here); every pattern starts cold,
no chaining.

**Decisions.**
* Size / strain *auto*: all combinations fitted; effective-BIC choice with the 3-esd rule. First BIC
  (χ²/f²) trusted the pyFAI σ, which are far too small on CeO₂ (GoF 106): it always wanted every term.
  Replaced by N_eff·ln(χ²/N) + k·ln N_eff. First version of the 3-esd rule dropped a term even when
  the BIC rose by 4558; now dropped only if ΔBIC < 10, else kept and flagged.
* Unexplained peaks: rietx reports h/σ; with tiny σ ripples counted (85 on CeO₂). Now: peaks on a
  modelled flank excluded, and only those ≥ 2 % of the strongest net peak are ✖; smaller ones ℹ.
  Calculated peaks absent from the data are reported too (⚠).
* Systematic between-peak residual: rietx's off-peak χ²_red is also σ-scaled (411 on a good CeO₂
  fit); now requires > 20 % of χ² between the peaks and DW < 1.
* Phase curves from `model.evaluate_parts` (setting a scale to 0 does not remove a Le Bail phase).
* CIF block names made ASCII (α-Ti and δ-TiH₂ failed to parse).

**Results.** CeO₂ standard (q 1.5–12): Rwp 0.092; size and strain off chosen (ΔBIC 0–7, none needed);
checks: ✔ Rwp, ℹ 37 small bumps, ⚠ DW 0.29 (esd ×2.8) — consistent with a good calibrant fit.
Scan 0181 frame 50, Pt/Ir/IrO₂/α-Ti, q 2–9: ✖ Rwp 0.41, ⚠ 6 calculated peaks not seen, ⚠ background
below zero, ⚠ Pt and Ir strain < 3 esd (kept: ΔBIC 106 without strain) — matches what the plot shows.

**Tests.** test_core 22 passed; smoke, live, compare, fit, layout, log, yrange OK; refine_gui_test
extended (phase curves, ticks, checks, 4 candidates, Fit view opened with all curves, fixed options →
one model with 6 background terms, options remembered): OK. compare/fit/refine GUI tests now ignore
Windows' "precise timer … downgrading" notice (not a threading problem).

---

## 2026-12-04 — v0.13.0: side panel fits the dock, pattern stays in view, thick region edges, log switch

**Reports from the beamline (photo of 0.12.1).** Only two scans visible in the scan list and the
section handles did nothing; the pattern drifted out of view when walking through frames ("since the
normalization"); the blue / orange range edges are hard to grab; logging needs an off switch.

**Findings and decisions.**
* *Side panel.* The stack sat in a scroll area; on that screen the open sections needed more than the
  dock height, so every section was at its minimum, the panel scrolled and the handles had no slack.
  Now each section scrolls its own contents (minimum header + 44 px), the dock has no outer scroll
  area, so the stack always fits and handles always move. Default heights give *Scans* and *Compare
  frames* ≥ max(150 px, 22 %) each, shrinking the fixed sections first; they follow the window size
  until the user sets heights. Settings keys renamed (`side_panel_*`, `refine_panel_*`) so the cramped
  0.12 layouts are not restored. Section contents scroll horizontally when wider than the dock.
* *Pattern out of view.* In the photo *Auto-fit Y* was off. Reproduced on scan 0181: with it off the
  y range never changed, so after switching normalization or background (scale changes up to 10⁵) the
  curve was entirely outside (0 % of points in view), and raw intensities can walk out over the frames.
  With *Auto-fit Y* on all 8 modes were fine. Now, with it off, y is refitted when the scan / mode / log
  changes or the curve has left the view entirely; a hand zoom on part of the curve is kept.
  Double-click in the pattern also refits y.
* *Region edges.* `widgets.thick_edges`: 3 px edges (5 px hovered), mouse area ≈ ±11 px (pyqtgraph sizes
  an InfiniteLine's mouse area from its marker size; set without drawing a marker), resize cursor.
* *Logging switch.* *Log my interaction* + *Open log folder* in *Experiment folder*; off closes the
  session (last line "logging switched off"), on starts a new session folder; remembered.

**Tests.** New `tools/yrange_test.py`: Auto-Y on ≥ 1.00 of the curve in view in all modes; off: the
least fraction in view is 0.09–0.99 (was 0.00). `layout_test.py`: default Scans 184 px / Compare 183 px
(window 1000 px), panel fits the dock, handle moves +80 px in a 650 px window with all sections open,
region edges 3 px / ±11 px. `log_test.py`: off/on switching, nothing logged while off, remembered.
Unit (22), smoke, live, compare, fit, refine GUI pass; `python -m xrdlive` starts and logs. Not checked
on a real screen.

---

## 2026-12-04 — v0.12.1: Refinement tab sections collapsible

**Request.** Make the Refinement (rietx) tab collapsible like the Data & display panel.

**Decisions.** Its two group boxes became `Section`s in a `SectionStack` (`refine_split`): *Instrument*
and *Le Bail fit of the current frame*. Both grow (stretch 1:1); the instrument and fit text boxes fill
their section (minimum 70 px, was a fixed 170 px), so collapsing one gives the other's result box the
whole tab. Collapsed state and heights are remembered.

**Tests.** `layout_test.py`: collapsing *Instrument* grows the Le Bail result box 143 → 553 px; collapsed
state remembered after a restart. `refine_gui_test.py`, unit (22), `log_test.py`, `smoke_test.py`,
`live_test.py`, `compare_test.py`, `fit_test.py` pass. Not checked on a real screen.

---

## 2026-12-04 — v0.12.0: interaction log

**Request.** Log all user interaction (except mouse hover), pan / zoom and frame changes in their own files.

**Decisions.**
* `xrdlive/interlog.py` (Qt-free writer) + `xrdlive/uilog.py` (Qt hooks). Four streams, one file per
  stream and day, in one folder per session: `actions`, `view`, `frames`, `fits`. Tab-separated text
  with millisecond time stamps, so the streams can be lined up with each other and the data.
* Controls are hooked generically through an application event filter on Polish (every widget, also
  ones created later: dialogs, menus, phase check boxes); widgets are named by their attribute name
  (`chk_log1d`, `compare.list`, `fit.spin_q0`, …) plus their text. Named events are added where a generic
  hook says too little: scans found / opened / loaded / grown, pins, fits, calibration, Le Bail, export.
  Status-bar messages and uncaught exceptions are logged too.
* No file I/O in the GUI thread: lines go to a queue, a daemon thread writes them about once a second.
* Size: ≈ 40–90 B per line. Estimate for a busy beamtime day 15–30 MB, ≈ 2–3 MB gzipped. Earlier
  sessions are gzipped at start; above 2 GB the oldest sessions are deleted.
* On by default from `python -m xrdlive` / `run_viewer.bat`; MainWindow logs only when given a log folder,
  so the test tools do not write logs.

**Tests.** New `tools/log_test.py` (scan 0181): 2241 lines, 92 kB in a short scripted session (42 B/line);
all expected actions, frames (with averaging window), view ranges (named plots) and fits found; no hover;
earlier session gzipped; 3.5 µs per queued line in the GUI thread; session end on close. All other tests
pass (unit 22, layout, smoke, live, compare, fit, refine GUI).

---

## 2026-12-04 — v0.12.0: adjustable reference lines and hkl labels, collapsible side panel sections

**Request.** Make the hkl lines and their labels in the diffractogram thicker and adjustable. Make the
side panels (*Display*, *Compare frames*, …) collapsible with adjustable heights; the pin list showed only
3 rows and should grow with its panel.

**Decisions.**
* *line width* (default 2 px, was 1) and *hkl size* (default 9 pt, was 7) plus *bold* in *Reference
  phases*. Strip sticks follow the width (≥ 2 px); heatmap lines stay 1 px so they do not hide data.
  The overlap culling of labels scales with the font (pattern: max(12 px, 1.45 × pt)).
* The dock content is a vertical splitter of `Section`s (`widgets.Section`, `widgets.SectionStack`):
  header button collapses to the header, splitter handles set heights. Height freed by collapsing goes to
  the growing sections (scan list, pin list, by stretch 3:3:1 with phases); re-opening takes back the
  natural height from the tallest open sections. Sizes are stored as a JSON list (not
  `QSplitter.saveState`, which was overridden at the first layout) and re-applied after the first layout.
* The pin list's grid row stretches; its minimum height dropped to 60 px so the panel can be made small.
* The Peak fit button stays below the stack (not collapsible).
* The Refinement tab is unchanged.

**Tests.** New `tools/layout_test.py` (real scan 0181): Display collapses 270 → 19 px and re-opens to 270 px;
with folder/display/phases collapsed the Compare section grows 288 → 459 px; dragging the handle grows
the pin list 60 → 451 px (4 → 32 rows); line width 2 → 4 px and labels 9 → 14 pt bold applied in pattern
and strip; 6 pt labels show 27 instead of 18; collapsed sections, heights and style remembered after a
restart. Unit tests (22), `smoke_test.py`, `live_test.py`, `compare_test.py`, `fit_test.py`,
`refine_gui_test.py` pass. Not checked on a real screen (offscreen only).

---

## 2026-12-04 — v0.11.0: frame slider on its own line, pins of the last session

**Request.** The frame slider was unusable (squeezed by the labels on the same line): put it on a new
line. Remember the pinned frames with their details and, at the next start, ask whether to preload them.

**Decisions.**
* Frame bar split in two lines: scan / mask / instrument flags, averaging and Play; then ◀ slider ▶ and
  the frame label. The slider gets all the remaining width (≥ 300 px).
* Pins are stored in QSettings `cmp_pins` (JSON: scan key, frame, −m/+p, auto, colour, shown) on every
  change and on exit; intensities are not stored (they are re-read, only the needed frames). The saved
  list is overwritten only after pins are added or removed in this session, so starting the viewer and
  declining does not lose it.
* The question is a non-blocking (window-modal) message box opened once, 0.3 s after the first non-empty
  scan list, so the window is up and live data keep coming while it waits. Scans missing from the
  folder are named and skipped. *Not now* leaves a *Load the N pinned frames of the last session*
  entry in the pin list's right-click menu.
* Scan fits of the peak-fit window are not restored (the automatic rule and settings are).

**Tests.** `compare_test.py` new checks pass: slider width 1424 of 2144 px; restart asks about the 2 pins;
*Load* brings back the same scans, frames, windows, colours, hidden state, and the window 2–5 averages
4 frames; *Not now* loads nothing and keeps the list. Unit tests (22), `fit_test.py`, `smoke_test.py`,
`live_test.py`, `refine_gui_test.py` pass.

---

## 2026-12-04 — v0.10.0: scan-number column, adjustable columns, peak fit window

**Request.** Scan number as the second column of the scan list; columns easily adjustable. Peak
fitting: a Gaussian on a linear background set by the ends of the q range, the ends averaged over an
adjustable number of points (noisy data); automatically on all incoming scans or on the pinned
frames; q range draggable or typed; a separate analysis window plotting FWHM and amplitude with
error bars against scan number.

**Decisions.**
* Scan list: new *No.* column (`compare.scan_no`). All columns interactive (resize, move, sort, hide via
  header right-click, fit, reset), saved with `QHeaderView.saveState`. The list used to resize columns to
  their contents on every poll, which would undo the user's widths: now only the first time. Rows sort
  numerically through a sort-role (`widgets.SortTreeItem`).
* Fit model (`peakfit.py`): the background is not fitted but fixed from the means of *n* end points per
  side, as asked. Only A, q₀, s are fitted, with a small numpy Levenberg–Marquardt: the viewer venv has
  no scipy and three parameters do not need it. Errors are covariance × χ²ᵣ (averaged, gap-filled data
  have no trustworthy σ). Fits are marked not ok when there is no significant peak (A ≤ 3σ_A), when the
  peak is narrower than 3 points (noise spikes) or its centre leaves the range; they are greyed and not
  plotted by default.
* What is fitted: by default raw intensity (averaged frames), so FWHM/amplitude do not change when the
  display mode changes; *as displayed* is an option (e.g. amplitude after SNIP).
* "All incoming scans" means: chosen frames (with an averaging window) of every new scan, one value per
  scan → plots against scan number. The frame collection of pins was moved into a mixin
  (`compare.FrameFetcher`) used by both the comparison panel and the fit window, so scan fits get the
  same behaviour: only needed frames read in the backend, partial windows completed as scans grow.
  Scan fits do not appear as pins (no clutter in the pattern). Backend results are routed to both by id.
* The window stays alive while closed so its data keep coming; the fitting itself runs only while it
  is shown (cheap: ~1 ms per fit).
* The current frame's fit is drawn over the pattern (orange) to judge the range and end points.

**Tests.**
* Unit tests: `test_gaussian_peak_fit` (recovery of centre/FWHM/area, error pulls ≈ 1 over 60 noisy
  patterns, end-point line, dip / too few points refused, model outside range NaN) and
  `test_scan_numbers_sort_numerically`; 22 pass in both venvs.
* Cross-check against `scipy.optimize.curve_fit` (same fixed background) on scan 0181, frames 40/75/90
  averaged ±2 at 4.40–4.65 Å⁻¹: identical A, q₀, FWHM and errors to the printed digits.
* New `tools/fit_test.py` on the MA7305 folder (13 scans), all checks pass: No. column, numeric sort,
  widths/hidden/moved columns survive a poll and a restart; range typed ↔ region; current fit drawn
  (raw scaled onto ÷ peak display; not over SNIP); pinned frame fitted; frame 50 ±2 fitted in all 10
  scans that have it; plots with error bars at scan numbers; end-point change refits; *as displayed*
  with ÷ peak height gives amplitude ≈ 1 (median 0.91); automatic fit of a new scan; go-to; table
  sorts numerically; export; settings restored; no Qt thread warnings.
* `compare_test.py` (after the FrameFetcher refactor), `smoke_test.py`, `live_test.py`,
  `refine_gui_test.py` pass. The smoke test now prints UTF-8 (it failed on a Windows console code page).
* On pure noise about 1 in 7 fits still passes the "ok" checks (the fit picks the largest noise bump);
  a real peak 3× the noise is found every time. Scan 0206 has no peak at 4.40–4.65 and is reported so.

**Not tested.** The real on-screen window (offscreen only), a scan really growing on disk with
waiting fits (same code path as pins, simulated).

---

## 2026-12-04 — v0.9.0: normalization to a peak in a q range, peak trace

**Feedback (user's colleague).** Normalizing to the scan median is dominated by Ti; add normalization
to the maximum of a peak in a chosen range, to follow the evolution at one place.

**Design (agreed with the user).**
* The 4 fixed intensity modes became two choices: *Background* (none / SNIP) × *Normalize* (none /
  median / peak height in q range / peak area in q range). Old settings are converted.
* Peak height without SNIP is taken above a straight baseline through the range ends (mean of ≤ 3
  points per end): otherwise the drifting background would be normalized away together with the peak.
  With SNIP the background is already gone, so no baseline. Area integrates the same net signal
  (trapezoid) and is the more robust choice for weak peaks.
* Frames without the peak (≤ 0) become gaps instead of being divided by ~0; the status bar counts them.
* The range is a draggable region in the pattern, synced with two spin boxes and *= view*; recompute
  on drag end only.
* Bonus (agreed): a peak trace plot between heatmap and colour bar, y linked to the heatmap, showing
  height/area before normalization with a marker for the current frame.
* One processing path: `processing.norm_factors` / `peak_measure` serve the heatmap, the current
  (averaged) frame, the pins and the refinement overlay (which is now drawn with any normalization,
  divided by the same factor).

**Tests.**
* New unit test `test_peak_normalization` (sloping background + Gaussian: height, area, no-peak gap,
  1-D input, range order, out-of-range); 20 pass in both venvs.
* `compare_test.py` (40 checks pass): auto-Y in all 8 modes; with ÷ peak height the peak is 1 in the
  current frame, every pin and every heatmap row; bg + ÷ area gives area 1; dragging the region sets
  the range; trace = area per frame before normalization; range and trace hide when off.
* `smoke_test.py` over all 8 modes on scan 0181 (range 4.40–4.65, Pt/Ir 220): 0 frames outside the
  y-window, ≤ 2.1 ms/frame; 23 of 101 frames have no net peak there with SNIP (shown as gaps).
* Refinement GUI and live tests pass. A pyqtgraph all-NaN warning from gap rows and a nanmean warning
  from masked bins in the fit are silenced.

---

## 2026-12-04 — v0.8.0: averaging is a setting of the shown frame

**Feedback (user's colleague).** The single current frame was always drawn over the averaged pin of
the same frame. Averaging should be general: set it once, click through frames and scans, compare,
and pin what you see.

**Design.**
* *average −m / +p* moved from the compare box to the frame bar, next to the slider. The black curve
  is the mean of frames f−m … f+p of the open scan; the setting survives frame and scan changes and
  sessions. The heatmap stays raw (one row per frame) with a red band for the averaged frames; the
  frame label says `avg lo–hi`.
* Averaging is done on gap-filled raw frames, then the mode is applied to the mean (median of the
  mean, SNIP of the mean). Pins are processed the same way (shared `MainWindow.process_pattern`), so a
  pin made from the averaged view is identical to it. The averaged view is cached per (scan, frames,
  mode, SNIP window).
* *Pin current frame* and *Add* pin with the window of the frame bar. A pin's own window is changed by
  right-click (*Change averaging…*, *Use the averaging of the frame slider*, *Single frame*). This
  removes the v0.7.0 coupling where selecting a pin silently changed the window for the next pins.
* *Fit frame* fits the averaged frame (mean intensity, σ = √Σσ²/n). The result says "average of
  frames lo–hi"; the overlay is drawn only while the same frames are averaged. Agreed with the user.

**Tests.**
* `compare_test.py`: new checks pass: current curve = mean of frames 3–8; band and label shown;
  auto-Y in all 4 modes with averaging; pin takes the averaged curve; averaging survives a scan
  change; 0/0 restores a single frame. All 34 checks pass.
* `refine_gui_test.py`: a single-frame fit is hidden when averaging is on; fit of frames 79–81 runs,
  reports them and draws its overlay. All checks pass.
* Unit tests (19, both venvs), smoke (0 frames outside the y-window) and live tests pass.

---

## 2026-12-04 — v0.7.0: averaged pins, same frames in many scans, auto-pins for new scans

**Request.** Show a pinned frame as an average with ± limits (frame 15, +3 −2 → mean of frames 13–18),
per pin. Apply the same frames to many scans (e.g. 101–120) without typing them for each. Optionally
show them by default for each new incoming scan. Make it user friendly.

**Design.**
* **One window control.** Two spin boxes, *average* −m/+p, under the frames field. They act on the
  selected pins (immediately) and on the next pins; selecting a pin loads its window. One control,
  no separate "apply" step. 0/0 is a single frame.
* **Reading other scans.** Pins can now refer to scans that are not open. A new backend job
  (`Backend.fetch`, worker thread) reads only the frames of the window with the new
  `scanio.load_frames` (a 20-scan batch reads ~6 frames per scan, not whole scans), averages them and
  returns q and the mean. The GUI keeps no file I/O.
* **Incomplete windows.** A live scan may not have frame 18 yet. The pin averages what is there, says
  so in its label and is completed when the scan grows (reload of the open scan, or poll of the others).
  A generation counter drops results of a window that has since changed.
* **Batch dialog.** *Pin in other scans…* is prefilled from the selection, so the usual path is: select
  the pin, open the dialog, type `101-120`, Enter, *Pin*. The filter understands scan-number ranges and
  name parts.
* **Automatic rule.** Ticking *Also pin these frames in every new scan* in the dialog stores the rule;
  a checkbox in the panel shows it and switches it on/off. Only the automatic pins of the newest N
  scans (default 10) are kept, so a long experiment does not reach the 64-pin limit.
* **Kept out:** colour gradients for scan series, saving pins between sessions, averaging the current
  (unpinned) frame.

**Tests.**
* `tools/compare_test.py` (MA7305 folder, 13 scans) extended; all 28 checks pass:
  * window on a pin of the open scan equals the mean of the filled frames, heatmap band;
  * window set through the spin boxes on a selected pin of another scan; the backend average equals
    the one from a full load;
  * dialog filter by scan numbers ticks the right scans;
  * frame 2 (−2/+3) pinned in 3 other scans, data arrive;
  * a simulated new scan gets the automatic pin (frames 2–4);
  * window past the last frame: partial, marked waiting; a grown scan triggers a re-read;
  * no Qt threading warnings.
* New unit test `test_frame_windows_and_scan_filter`, `load_frames` checked in the I/O test; 19 pass in
  both venvs. Smoke, live and refinement GUI tests pass.
* Not tested with a scan actually growing on disk while pins wait (the re-read trigger is tested
  by simulation).

---

## 2026-12-04 — v0.6.0: compare frames from several scans

**Request.** Add multiple specific frames from multiple specific scans to compare the diffractograms.

**Design.**
* **Pinning from the open scan.** The user opens a scan, goes to the frame and pins it (button or P). A
  frames field adds a list or series of the open scan (`0, 40, 80-120:20`). Pinning copies q and the
  gap-filled raw intensity of that frame (≈ 40 kB each), so pinned frames survive scan changes and the
  backend's 8-scan cache. The GUI never reads files for them, keeping the rule that file I/O stays in
  the worker.
* **Shared processing.** Pinned curves follow the display: intensity mode, SNIP window (background cached
  per pinned frame and window) and log. Comparing normalized or background-subtracted frames of
  different scans is then one click.
* **Waterfall.** The step is a fraction of the current frame's range in the visible q window, so it
  scales with the zoom and mode. Auto-Y includes all shown curves.
* **Kept out:** persistence of pins across sessions (it would need re-reading files at start-up), and
  picking frames of scans that are not open (one click to open them).

**Tests.**
* New `tools/compare_test.py` on the MA7305 folder (13 scans), all checks pass:
  * pin 4 frames of one scan by range, open another and pin its current frame (duplicate ignored);
  * curves drawn and heatmap mark shown;
  * auto-Y holds all curves in all 4 modes;
  * waterfall offset, untick and hide current;
  * export (unticked left out);
  * double-click opens the other scan at the pinned frame;
  * clear;
  * no Qt threading warnings.
* New unit test `test_parse_frames`; 18 pass in both venvs.
* Smoke, live and refinement GUI tests pass.

## 2026-12-03 — v0.5.1: CeO₂ reference phase

* Added at the request of the user: fluorite Fm-3m, a = 5.411651 Å (NIST SRM 674b, the calibrant value
  used by `refine.py`). Ce at 4a, O at 8c. Off by default.
* Added Cromer–Mann coefficients for Ce (Int. Tables C 6.1.1.4).
* Computed sticks (q, I_rel): 111 2.011 (100), 200 2.322 (30), 220 3.284 (61), 311 3.851 (52),
  222 4.022 (10), 400 4.644 (10), 331 5.061 (22). The 200 line is weak because Ce and O scatter
  out of phase there.
* Has `space_group` and `asym`, so it can be ticked in the Le Bail fit list: for example, to check a
  CeO₂ pattern with its own calibration, or CeO₂ contamination.
* Test `test_ceo2`; 17 tests pass.

## 2026-12-03 — v0.5.0: polymer reference phases

**Request.** Add Kapton, PEEK, PTFE and some other polymers.

**Added** (all off by default):

| Phase | Source of positions | Main lines, d (Å) / q (Å⁻¹) | Confidence |
|---|---|---|---|
| Kapton (PI), PMDA-ODA | (00l) of the chain repeat c ≈ 32 Å (Kazaryan orthorhombic model a 6.31, b 3.97 Å), plus two amorphous halos | 16.0 / 0.39 (002), 5.33 / 1.18 (006), halos 4.8 / 1.31 and 3.55 / 1.77 | **approximate**: I found no Kapton WAXS peak list; check against an empty-cell (Kapton-only) frame and edit `phases.json` |
| PEEK | Pbcn, a 7.78, b 5.92, c 10.0 Å (middle of the literature ranges a 7.75–7.80, b 5.86–5.94, c 9.86–10.06) | 110 4.71 / 1.33, 111 4.26, 200 3.89, 211 3.09 | good positions, typical intensities |
| PTFE | phase IV (19–30 °C), hexagonal a 5.66, c 19.5 Å | 100 4.90 / 1.28 (dominant), weak 110, 200, 107, 108, 210 | good; below 19 °C phase II, 100 at ≈ 4.87 Å |
| Nafion (PFSA) | PTFE-like 100 on an amorphous halo, second halo | 4.95 / 1.27, halo 5.6 / 1.12, halo 2.3 / 2.73 | approximate; shifts with hydration; ionomer peak below the q range |
| PVDF (α) | P2/c, a 4.96, b 9.64, c 4.62 Å | 100 5.01, 020 4.82, 110 4.44, 021 3.35 | good positions, typical intensities |
| PE | Pnam, a 7.40, b 4.93, c 2.54 Å, Bunn C positions (H ignored, B = 3 Å²) | 110 4.10 / 1.53, 200 3.70 (I ≈ 36 % of 110, computed) | good; **fittable** (space group + asym given) |
| PP (iPP α) | P2₁/c, a 6.65, b 20.96, c 6.50 Å, β 99.3° | 110 6.27, 040 5.23, 130 4.78, 111 4.18, −131 4.05 | good positions, typical intensities |

**Decisions.**
* Except PE, the polymers are *sticks* phases (explicit d, I, hkl). Polymer helices need many atoms, and the
  peaks are broad, semicrystalline and texture-prone, so a computed |F|² would not be more trustworthy than
  typical observed intensities. As sticks phases they are not in the fit list.
* Amorphous halos are given as sticks labelled `halo`, so a broad hump can be recognised.
* `rietx` accepts `P n a m` (tested with `make_structure`).
* Note for the open question on unidentified peaks: Nafion's second halo (q ≈ 2.73) is broad. The sharp peak
  at q ≈ 2.72 in 0178 is therefore probably not Nafion.

**Tests.** New `test_polymers`: PE 110 strongest at 4.10 Å, 200 at 20–50 %, Pnam absences; PTFE 100 at
4.90 Å; all seven present. 16 tests pass.

## 2026-12-03 — v0.4.1: install_refine.bat picks Python 3.11–3.14

**Problem (beamline PC, Python 3.15).** `install_refine.bat` failed building gemmi from source: CMake
found no C/C++ compiler (`nmake` missing). rietx imports gemmi at its core (CIF and scattering
modules), so it cannot be skipped. Checked with `pip download --only-binary=:all: --platform
win_amd64`: on 3.15 only gemmi is missing (scipy, matplotlib and rietx-kernels (abi3) have wheels);
gemmi 0.7.5 has wheels for 3.13 and 3.14.

**Fix.** The batch file asks `py` for 3.14, 3.13, 3.12, 3.11 (in that order) and builds `.venv-refine`
with the first one found. An existing `.venv-refine` made with another Python is removed first. If
none is found, it stops with install instructions (`py install 3.14` or
`winget install -e --id Python.Python.3.14`). Wheels only for gemmi (`--only-binary=gemmi`), so it
fails fast instead of compiling. PySide6 is no longer installed into `.venv-refine` (the jobs do not
need it). The viewer keeps its own `.venv` on 3.15. The two environments are independent, because
the GUI runs rietx as a separate process (v0.4.0).

Tested locally: picks 3.14, keeps the existing 3.14 venv, prints `rietx 1.13.0 OK`.

## 2026-12-03 — v0.4.0: Refinement tab in the viewer (calibration choice, mask flag, Le Bail fit)

**User requests.**
1. Flag in the GUI that the masks of the CeO₂ and of the scans should match: data are sometimes
   integrated with different masks.
2. Since they won't always match, let the user choose the CeO₂ file whose parameters are used.
3. Show the instrumental parameters in the GUI.
4. Choose the fit phases from the reference phases.

**Design.**
* **Separate engine process** (`python -m xrdlive.refine job`, JSON on stdin, one tagged result line
  on stdout), started with QProcess.
  * The beamline viewer runs on Python 3.15, possibly without rietx wheels, while `.venv-refine` has
    rietx. A subprocess works for both cases, never blocks or crashes the GUI, and adds no threads.
  * Cost: about 1–2 s of rietx import per job. Fits take 2.5–3 s in total, calibration 3–4 s.
  * `refine.py` now imports rietx lazily: the viewer imports it only for profile reading and
    matching (tested: `refine.rx is None` after import).
* **Choice of calibration.**
  * *Automatic* (rule R4) is the default and is re-evaluated per frame.
  * A calibration chosen by hand is used even when it does not match, because that is the requested
    workaround. It is flagged in red in the frame bar and in the tab, and the mismatch is repeated in
    the fit result.
  * *Calibrate from standard file…* calibrates a CeO₂ `.xye` (or reuses an existing calibration of the
    same file, after asking) and saves it with a PNG of the fit. A `.json` profile can also be chosen.
* **The flag compares the current frame's own mask**, not only the first frame's, since a scan can mix
  masks (B13).
* **Instrumental FWHM** is printed at q = 2, 5, 10 Å⁻¹. The TCHZ convention was checked in rietx's
  `model/profiles/caglioti.py` (Γ_G² = U tan²θ + V tanθ + W, Γ_L = X/cosθ + Y tanθ).
  * With the MA7305 CeO₂: 0.0138, 0.0189 and 0.0238 Å⁻¹.
  * Caveat: Y < 0 makes Γ_L turn negative above 2θ ≈ 32°, outside our q range (2θ ≤ 27°).
* **Fit list** = reference phases that have a structure (all except turbostratic C).
  * Separate from the display toggles, so lines can be shown for orientation without fitting them.
  * *= shown phases* copies the display toggles.
  * The fit uses the frame's raw intensities.
* **Overlay** only on the fitted frame and only in Raw/Normalized modes. A fit to raw data cannot be
  drawn honestly over a SNIP-subtracted curve.

**Bug found by the new test.** The job context (`phases` = list of names) overwrote the result's
per-phase dict; it was renamed to `phase_names`.

**Tests.**
* `tools/refine_gui_test.py` (new, off-screen) passes on 0181 frame 80 and 0163 frame 60. It checks:
  * automatic default;
  * calibration job (Rwp 0.0997) and parameter display;
  * green flag on a matching mask;
  * red flag and fit annotation with a hand-chosen profile whose mask differs;
  * fit list excludes sticks-only phases;
  * fit + overlay, overlay hidden on other frames;
  * no Qt threading warnings.
* Unit tests: 15 pass in `.venv` and in `.venv-refine` (new test: manual profile/mismatch, FWHM
  limits, lazy import).
* Smoke and live tests pass.
* The fits of these frames are still flagged UNRELIABLE (Ir at the 2 nm floor), as in v0.3.0. This
  is the data, not the GUI.

## 2026-12-03 — v0.3.0: rietx Le Bail prototype, per-experiment instrument profiles

**User requirements.** Instrumental parameters must be derived per experiment and can change
within one. There must be defaults. Calibration is from an integrated CeO₂ `.xye` that carries the
same header information (energy, mask, geometry) as the sample scans.

**rietx 1.13.0 facts found by testing** (Python 3.14, `.venv-refine`):
* It refuses 80 keV with anomalous dispersion on ("outside the tabulated 3–70 keV band for Ce").
  We set `source.dispersion = None` (f = f₀). 80 keV is just above the Ir (76.1) and Pt (78.4 keV)
  K edges, so this must be fixed before Rietveld weight fractions are trusted. Plan: supply f′/f″
  per element as `Dispersion.overrides` from xraylib (already installed in the Python 3.12 used for
  the CeO₂ energy study).
* Phases built via `Structure.from_cif`; we generate the CIF from `phases.json`
  (`space_group` + `asym` added to every crystalline phase).
* Presets `lab_calibrate`/`lab_sample_refine` are Rietveld-only and model lab axial divergence.
  We instead calibrate in **Le Bail** mode with the standard's cell held (`profile_only`, then
  `hold("phases.*.cell.*")`). This frees only the instrument: zero, U V W X Y, background.
* Sample fits use a custom `RefinementPlan` (scale+bg → +cell → +`lor_size`) with
  `hold(["instrument.profile.*", "instrument.zero_shift"])`.
* Parameter bounds must be set on the `Structure` **before** `Refinement(...)` is created
  (it copies the model). Setting them afterwards is silently ignored.

**CeO₂ calibration (this experiment).** No integrated CeO₂ was in the project, only images
(`00_ceria/00_ceria_with_Soller/00_ceria_with_Soller.h5`, scan 1.1). I integrated it with
pyFAI 2026.9.0 (Python 3.12), using `20261201_json_withSoller_DT.json` + the DT mask, 5000 pts, q,
polarization 0.97, solid angle, Poisson errors. The header was written in beamline style
(copied from a scan with the same configuration):
`00_ceria/integrated/00_ceria_with_Soller_DT_0001_p4_lima1_0000.xye`.
Calibration on q 1.5–12 Å⁻¹: Rwp 0.100, 0.6 s, U −0.0151, V 0.0098, W 3.6e-5, X 0.0062,
Y −0.0226 (deg-based TCHZ), zero −0.0043°. With intensities instead (`lab_calibrate`, Rietveld)
Rwp was 0.147 and Ce B went negative. The misfit is intensity only (grain statistics/absorption),
which is why calibration is done in Le Bail mode. Negative U with positive V is a U/V correlation
at the small angles of 80 keV; the Gaussian FWHM² stays positive over the range (checked on save).
This calibration is also the **built-in default** (`xrdlive/default_instrument.json`).

**Self-check.** CeO₂ Le Bail with that profile, cell free and started 0.2 % off:
a = 5.41166 ± 0.00014 Å vs certified 5.41165, no size broadening, 0.5 s.

**Sample tests: no clean catalyst frame found yet.**
* 0178 frame 14: dominated by coarse-grained α-Ti (101) etc. Pt/Ir ran away. Frames must be
  chosen with Pt/Ir (220), which no Ti line overlaps, not (111).
* 0160 frame 42 (ex-situ MEA): no crystalline Pt/Ir above noise.
* 0178 frame 98: many sharp peaks matching none of the loaded phases (q ≈ 2.72, 3.55, 4.15, 4.95,
  6.5 Å⁻¹): some other cell component. **Open question for the user.**
* 0163 frame 60 and 0181 frame 80 (catalyst-layer frames of the earlier 220 analysis), q 4.3–4.9,
  7-point median filter: Pt/Ir (220) not resolvable from the structured background. Without bounds
  Pt drifted +2.9 % and the peaks broadened to 3–4 nm to fit background. Hence the **guard rails**
  (CONTRACT R6): cells ±2 %, size ≥ 2 nm, a phase on a bound is flagged UNRELIABLE. With them,
  0181/80 is correctly reported unreliable for both phases, and CeO₂ is still reliable.

**Profile selection** (CONTRACT R4) is unit-tested: latest matching calibration before the
pattern, otherwise earliest after (flagged), otherwise default (flagged with the mismatch:
wavelength, mask or distance).

**Next.** (1) The user names frames with clear Pt/Ir/IrO₂ and identifies the unknown phase.
(2) f′/f″ overrides from xraylib, then Rietveld weight fractions. (3) GUI: "Refine frame"
overlay, "Refine scan" sequential in a worker thread, traces vs frame. (4) Check whether
rietx-kernels has a wheel for Python 3.15 (beamline PC); otherwise `RIETX_COMPILED=0`.

## 2026-12-03 — v0.2.0: IrO₂ hollandite phase; hkl labels

* **IrO₂ hollandite** added (off by default, colour dark gold). Literature: K_xIrO₂ (x ≈ 0.25) is
  monoclinic I2/m, a = 10.0206, b = 3.15268, c = 10.0535 Å, β = 90.113° (Bestaoui, Deniard, Brec,
  J. Solid State Chem. 1995). Atom positions were not available, so the phase uses the tetragonal
  I4/m approximation a = (a+c)/2 = 10.037 Å, c = 3.1527 Å, generic hollandite (α-MnO₂-type)
  positions, and K on 2b with occupancy 1. Result: strongest 211 (d 2.580), 310 (3.174),
  521, 411, 200 (5.02), 110 (7.10). **Caution:** hollandite 211 (2.580 Å) and rutile IrO₂ 101
  (2.583 Å) coincide. The low-q 110/200 lines and 310 are what tell the two phases apart.
  If a CIF with refined positions becomes available, replace the entry.
  Added the K Cromer–Mann coefficients.
* **hkl labels** in the pattern (vertical, top of plot) and above the sticks in the strip, with
  overlap culling (strongest first) recomputed on zoom/pan/resize (CONTRACT B10). Stick height
  reduced to 0.6 of a row to make room. Toggle: *hkl labels*.
* Tests: 12/12 unit tests (new: hollandite I-centring and strongest lines). Smoke test passes
  (1.3 ms/frame with labels, y-window invariant 0 violations, 0 Qt threading warnings).
  At q 1–8 with 6 phases on: 30 of 101 labels shown; zoomed to q 2.2–3.0: all 9 shown.

## 2026-12-03 — v0.1.2: fix cross-thread status-bar update (first run on the beamline PC)

* First run on the beamline PC (Python 3.15, PySide6 6.12.1) printed
  `QObject: Cannot create children for a parent that is in a different thread (Parent is QStatusBar)`
  and `Timers cannot be stopped from another thread`.
* Cause: the backend's `message` signal was connected to a **lambda**. A lambda has no owning
  QObject, so PySide runs it in the emitting (worker) thread, and `statusBar().showMessage()`
  then created its timer from the worker thread. The same warning reproduced here on the old
  code. The earlier test runs had not reported it.
* Fix: all backend signals now go to bound `@Slot` methods with `Qt.QueuedConnection`. On close,
  the worker's QTimer is stopped inside the worker thread (blocking invoke of `Backend.stop`),
  and the backend is deleted when its thread finishes.
* Tests: `tools/smoke_test.py` and `tools/live_test.py` now install a Qt message handler and
  fail on any cross-thread warning, including during shutdown. Both pass with 0 warnings;
  unit tests 11/11.

## 2026-12-03 — v0.1.1: mask file shown per scan

* User request: each scan should show which mask file was used for its integration.
* Taken from the pyFAI header (`# mask_file = fabio:///…/20261201_mask_with_Soller_DT.edf`).
  For the scan list, only the first frame's header is read once per scan during discovery
  (first 16 kB, cached), so polling stays cheap. When a scan loads, the mask of every frame
  is kept. If masks differ within a scan, the frame bar turns red and lists them (CONTRACT B13).
* Tests: new `test_mask_from_header` (11/11 pass). The smoke test on the MA7305 folder shows
  `20261201_mask_with_Soller_DT.edf` for all 8 scans, with the y-window invariant still at 0
  violations. The live test passes.
* Repo published: https://github.com/ronovsky/xrd_live_viewer (private).

## 2026-12-03 — clarifications from the user; Rietx assessed

* **Data at the beamline arrive as both loose `.xye` and `.zip`.** Both were already supported
  (B2: when a scan exists in both forms, the copy with more frames wins and a tie goes to the folder).
  Nothing changed.
* **"Rietx" = rietx.org** (`pip install rietx`, MIT, github.com/yue-here/rietx). Facts relevant
  to us, from its docs:
  * Python ≥ 3.11 and a compiled kernel wheel for Windows x64. Dependencies: numpy, scipy,
    pydantic, gemmi, spglib, matplotlib.
  * Rietveld, Le Bail and Pawley through `Refinement.fit(data, mode=...)`. Sequential fits that
    warm-start from the previous pattern (`refine_sequential`) suit our frame series.
  * **The x axis must be 2θ (deg) or TOF.** A q-axis `.xye` with no unit line would be silently
    read as 2θ. So we will hand it a `rx.PatternData(two_theta=..., intensity=..., sigma=...)`
    built in memory, with 2θ = 2·asin(qλ/4π) and λ = 0.154980 Å (from the pyFAI header), and
    `rx.Instrument.debye_scherrer(wavelength=λ)`. We will never pass it our files directly.
  * Structures come from CIF (gemmi). We need CIFs for Pt, Ir, IrO₂ and the Ti/C phases (COD), or
    must build `Structure` objects from `phases.json`.
  * Published timings are 0.4–9 s per fit. That is fine on demand for one frame, but too slow
    per frame while sliding. Plan: run in a worker thread, on demand (current frame) or as a
    background sequential run over the scan.
  * To check after install: the exact `mode="lebail"` string, the `refine_sequential` signature,
    and whether the kernels are thread-safe.
* Next: add an optional `requirements-refine.txt` (rietx) and `xrdlive/refine.py` as sketched in
  CONTRACT §6. The viewer itself keeps working without rietx and with Python 3.10.

## 2026-12-03 — v0.1.0, first version

**Goal.** Replace the one-off static Plotly HTML files made earlier in the MA7305
project (`scans_0160_0178_0179_0181_plot.html` etc.) with a program that runs on the
Windows PC that can see the experimental data, picks up new scans by itself, and
keeps the same look: frame slider, toggleable phase lines, plus a heatmap.

**Data looked at.** `02_ex_situ_MEAs_0001_0160_p4_lima1.zip`: 151 pyFAI frames
(`*_0000.xye … *_0150.xye`), 5000 points, q = 0.228–18.91 Å⁻¹ (uniform),
λ = 0.15498 Å (80 keV), mask = `20261201_mask_with_Soller_DT.edf`; masked bins are written
as I = 0. Background level changes ~10× along the scan (median I at q≈10 Å⁻¹ goes from
8.4e6 at frame 0 to 1.1e8 at frame 80 and back). This is why a fixed y-range loses the
curve when sliding.

**Decisions.**
* *Native Qt app (PySide6 + pyqtgraph)* rather than a Plotly/Dash web app: slider redraw in
  ~1 ms, real background thread for polling, easy to extend with a refinement worker.
  Installs with pip only (no compiler).
* *Polling instead of file-system events* — the data sit on a network share at the
  beamline; SMB change notifications are unreliable. Poll interval adjustable (default 3 s).
* *Background-drift fix* = three complementary tools:
  1. y auto-fit to the data inside the **visible q window** of the current frame (default on);
  2. per-frame normalisation by the frame median;
  3. SNIP background subtraction (window in Å⁻¹, default 0.40).
  (1) alone solves "the curve drifts out of the window"; (2)/(3) make frames comparable
  and make the heatmap readable when the overall level changes 10×.
* *Partial writes*: loose frames younger than 1 s are not read yet; a file whose row count
  ≠ pyFAI `nbpt_rad`, or ≠ the first frame's, is rejected and retried next poll.
* *Reference phases* computed from structures (Cromer–Mann f, |F|²/q²) rather than typed
  tables, so lattice parameters can be tuned in `phases.json` (strain, alloying,
  thermal expansion) and the same structures can feed a later Le Bail/Rietveld step.
  Checked: fcc / diamond / anatase 4₁ / hcp extinctions, strongest lines of rutile (110,
  101, 211), anatase (101), graphite (002), α-Ti (101).
* Phase set: Pt, Ir, IrO₂ rutile; α-Ti, β-Ti, TiO₂ rutile, TiO₂ anatase, δ-TiH₂ (hydride
  embrittlement of Ti PTLs); graphite-2H, diamond, turbostratic carbon (approx. broad
  bands, given as d-spacings).

**Tests (all pass).**
* `tests/test_core.py`: 10 unit tests.
* `tools/smoke_test.py` on the MA7305 folder: 8 scans found (7 zips + 1 loose frame), scan
  0160 opened, 151 frames × 4 modes stepped, ≈1.1 ms/frame, **0 frames with the curve
  outside the y-window** in q = 4.2–5.0 Å⁻¹.
* `tools/live_test.py`: frames copied in two halves every 0.2 s; viewer showed 2 → 25 frames
  while following the last frame, no truncated frame accepted; a second scan dropped in
  was opened automatically.

**Open questions / next steps.**
* "Rietx" for Le Bail / Rietveld — which package exactly is meant? (Alternatives if
  needed: GSAS-II scripting API, a lightweight numpy Le Bail with pseudo-Voigt profiles
  for Pt/Ir/IrO₂ only.)
* Are scans at the beamline also available as loose `.xye` while measuring, or only as
  zips at the end? (Both are supported; live following needs loose files.)
* Possible additions: export of the current frame / heatmap, PTFE and Nafion reference
  bands, per-phase lattice-parameter "strain" sliders, frame × peak-area traces.
