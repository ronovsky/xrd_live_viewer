# xrdlive — journal

Newest entries first. Record decisions, their reasons, test results and open questions.

---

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
