"""Unit tests (no GUI).  Run:  python -m pytest -q   (or  python tests/test_core.py)"""
import os
import sys
import tempfile
import types
import zipfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from xrdlive import phases as ph  # noqa: E402
from xrdlive import processing as proc  # noqa: E402
from xrdlive import scanio  # noqa: E402

HEADER = "# unit = q_A^-1\n# nbpt_rad = {n}\n# poni.wavelength = 1.5498e-11\n"


def _frame_text(q, I):
    return HEADER.format(n=len(q)) + "\n".join(f"{a:.8e} {b:.8e} {np.sqrt(max(b, 0)):.8e}" for a, b in zip(q, I)) + "\n"


def _refl(name):
    p = {x.name: x for x in ph.load_phases(qmax=12)}[name]
    return {r.hkl: r for r in p.reflections}


# ------------------------------------------------------------------ phases
def test_fcc_extinctions_and_positions():
    r = _refl("Pt")
    assert "100" not in r and "110" not in r and "210" not in r
    assert set(["111", "200", "220", "311", "222"]) <= set(r)
    assert abs(r["220"].q - 4.5297) < 2e-3          # 2π·√8 / 3.9231
    assert r["111"].rel == 100


def test_rutile_strongest():
    r = _refl("IrO2")
    top = sorted(r.values(), key=lambda x: -x.rel)[:3]
    assert {t.hkl for t in top} == {"110", "101", "211"}
    r = _refl("TiO2 rutile")
    assert max(r.values(), key=lambda x: x.rel).hkl == "110"


def test_parse_frames():
    from xrdlive.compare import parse_frames
    assert parse_frames("0, 40, 80-120:20, -1", 151) == [0, 40, 80, 100, 120, 150]
    assert parse_frames("5 5;7  200", 10) == [5, 7]          # duplicates dropped, out of range clipped
    assert parse_frames("3-6", 10) == [3, 4, 5, 6]
    try:
        parse_frames("a-b", 10)
        assert False
    except ValueError:
        pass


def test_ceo2():
    r = _refl("CeO2")
    top = sorted(r.values(), key=lambda x: -x.rel)
    assert top[0].hkl == "111" and abs(top[0].q - 2 * np.pi * np.sqrt(3) / 5.411651) < 2e-3
    assert "100" not in r and "110" not in r
    assert 15 < r["200"].rel < 50 and 30 < r["220"].rel < 80   # fluorite: 200 weak (Ce − 2O), 220 strong


def test_polymers():
    pe = _refl("PE")
    top = sorted(pe.values(), key=lambda x: -x.rel)
    assert top[0].hkl == "110" and abs(top[0].d - 4.10) < 0.02    # PE 110 at 4.10 Å
    assert top[1].hkl == "200" and 20 < top[1].rel < 50           # 200 ≈ 30 % of 110
    assert "100" not in pe and "010" not in pe                    # Pnam absences
    assert abs(_refl("PTFE")["100"].d - 4.90) < 1e-6
    names = {p.name for p in ph.load_phases()}
    assert {"Kapton (PI)", "PEEK", "PTFE", "Nafion (PFSA)", "PVDF (α)", "PE", "PP (iPP α)"} <= names


def test_hollandite_iro2():
    r = _refl("IrO2 hollandite")
    top = [x.hkl for x in sorted(r.values(), key=lambda x: -x.rel)[:2]]
    assert top == ["211", "310"]
    assert "110" in r and "200" in r and "100" not in r and "001" not in r  # I-centring
    assert abs(r["110"].d - 10.037 / np.sqrt(2)) < 1e-3


def test_anatase_screw_axis():
    r = _refl("TiO2 anatase")
    assert "002" not in r and "004" in r
    assert max(r.values(), key=lambda x: x.rel).hkl == "101"


def test_diamond_and_graphite():
    r = _refl("Diamond")
    assert "200" not in r and "222" not in r and "111" in r
    g = _refl("Graphite-2H")
    assert max(g.values(), key=lambda x: x.rel).hkl == "002"
    assert "001" not in g


def test_hcp_ti():
    r = _refl("α-Ti")
    assert max(r.values(), key=lambda x: x.rel).hkl == "101"
    assert "001" not in r


# ------------------------------------------------------------------ processing
def test_snip_recovers_peak_on_sloped_background():
    q = np.linspace(0.5, 10, 3000)
    bg = 1e6 * np.exp(-q / 3) + 2e5
    peak = 3e5 * np.exp(-0.5 * ((q - 4.5) / 0.02) ** 2)
    est = proc.snip(bg + peak, proc.window_points(q, 0.4))
    resid = (bg + peak) - est
    assert abs(resid.max() - 3e5) / 3e5 < 0.1
    assert np.abs(resid[np.abs(q - 4.5) > 0.5]).max() < 0.02 * bg.min()


def test_fill_nan():
    a = np.array([[1, np.nan, 3, 4.0]])
    assert np.allclose(proc.fill_nan(a), [[1, 2, 3, 4]])


# ------------------------------------------------------------------ io
def test_discover_and_load_dir_and_zip():
    d = tempfile.mkdtemp()
    q = np.linspace(0.2, 19, 500)
    os.makedirs(os.path.join(d, "live"))
    for i in range(5):
        with open(os.path.join(d, "live", f"sampleA_0001_0007_p4_lima1_{i:04d}.xye"), "w") as f:
            f.write(_frame_text(q, 100 + i + 0 * q))
    zp = os.path.join(d, "sampleB_0001_0008_p4_lima1.zip")
    with zipfile.ZipFile(zp, "w") as z:
        for i in (2, 0, 1):  # out of order on purpose
            z.writestr(f"sampleB_0001_0008_p4_lima1_{i:04d}.xye", _frame_text(q, 10 * (i + 1) + 0 * q))
    srcs = scanio.discover([d], max_depth=2)
    assert set(srcs) == {"sampleA_0001_0007_p4_lima1", "sampleB_0001_0008_p4_lima1"}
    old = scanio.MIN_AGE_S
    scanio.MIN_AGE_S = 0
    try:
        a = scanio.load_scan(srcs["sampleA_0001_0007_p4_lima1"])
    finally:
        scanio.MIN_AGE_S = old
    assert a.I.shape == (5, 500) and np.allclose(a.I[:, 0], [100, 101, 102, 103, 104])
    b = scanio.load_scan(srcs["sampleB_0001_0008_p4_lima1"])
    assert list(b.frame_idx) == [0, 1, 2] and np.allclose(b.I[:, 0], [10, 20, 30])
    # only some frames (comparison of other scans)
    qq, I, got, idx = scanio.load_frames(srcs["sampleB_0001_0008_p4_lima1"], [2, 1, 9])
    assert got == [1, 2] and idx == [1, 2] and np.allclose(I[:, 0], [20, 30]) and np.allclose(qq, b.q)


def test_peak_normalization():
    from xrdlive import processing as proc
    q = np.linspace(1, 4, 601)
    g = 50 * np.exp(-0.5 * ((q - 2.5) / 0.02) ** 2)
    Y = np.vstack([10 + 3 * q + g, 20 - q + 2 * g, 5 + 0 * q])   # sloping backgrounds; last: no peak
    h = proc.peak_measure(q, Y, 2.3, 2.7, proc.N_PEAK)
    assert abs(h[0] - 50) < 0.5 and abs(h[1] - 100) < 1 and abs(h[2]) < 1e-9
    a = proc.peak_measure(q, Y, 2.3, 2.7, proc.N_AREA)
    assert abs(a[0] - 50 * 0.02 * np.sqrt(2 * np.pi)) < 0.05
    assert abs(proc.peak_measure(q, g, 2.3, 2.7, proc.N_PEAK, baseline=False) - 50) < 1e-9   # 1-D input
    f = proc.norm_factors(q, Y, Y, proc.N_PEAK, (2.7, 2.3))     # range order does not matter
    assert abs(f[0] - h[0]) < 1e-9 and np.isnan(f[2])          # no peak -> gap, not inflated
    assert proc.norm_factors(q, Y, Y, proc.N_NONE) is None
    assert np.allclose(proc.norm_factors(q, Y, Y, proc.N_MEDIAN), np.median(Y, axis=1))
    assert np.isnan(proc.peak_measure(q, Y, 5, 6)).all()       # range outside the data


def test_frame_windows_and_scan_filter():
    from xrdlive.compare import Pinned, parse_frames, scan_filter
    assert parse_frames("15, 40-60:10", None) == [15, 40, 50, 60]      # no clipping for future scans
    try:
        parse_frames("-1", None)
        assert False
    except ValueError:
        pass
    p = Pinned("x_0100_p4", 15, "#000", minus=2, plus=3)
    assert (p.want_lo, p.want_hi, p.averaged, p.complete) == (13, 18, True, False)
    p.set_data(np.arange(3), np.ones(3), 13, 16, 4, 17)
    assert not p.complete and "waiting" in p.label
    p.set_data(np.arange(3), np.ones(3), 13, 18, 6, 30)
    assert p.complete and p.short == "0100 f15[13-18]"
    assert Pinned("a_0001_p4", 1, "#000", minus=5).want_lo == 0
    keys = [f"s_0001_{n:04d}_p4_lima1" for n in (99, 100, 101, 110, 120, 121)] + ["other_scan"]
    assert scan_filter("101-120", keys) == keys[2:5]
    assert scan_filter("99, other", keys) == [keys[0], keys[-1]]
    assert scan_filter("", keys) == keys


def test_truncated_file_is_retried():
    d = tempfile.mkdtemp()
    q = np.linspace(0.2, 19, 400)
    full = _frame_text(q, 5 + 0 * q)
    p0 = os.path.join(d, "x_0001_0009_p4_lima1_0000.xye")
    p1 = os.path.join(d, "x_0001_0009_p4_lima1_0001.xye")
    open(p0, "w").write(full)
    open(p1, "w").write(full[: len(full) // 2].rsplit("\n", 1)[0] + "\n")  # clean cut at a line end
    old = scanio.MIN_AGE_S
    scanio.MIN_AGE_S = 0
    try:
        s = scanio.load_scan(scanio.discover([d], 0)["x_0001_0009_p4_lima1"])
        assert s.n_frames == 1 and not s.complete
        open(p1, "w").write(full)
        s2 = scanio.load_scan(scanio.discover([d], 0)["x_0001_0009_p4_lima1"], s)
        assert s2.n_frames == 2 and s2.complete
    finally:
        scanio.MIN_AGE_S = old


def test_mask_from_header():
    d = tempfile.mkdtemp()
    q = np.linspace(0.2, 19, 100)
    hdr = "# mask_file = fabio:///data/visitor/ma7305/calibration/{m}" + chr(10)
    zp = os.path.join(d, "m_0001_0010_p4_lima1.zip")
    with zipfile.ZipFile(zp, "w") as z:
        for i, m in enumerate(["maskA.edf", "maskA.edf", "maskB.edf"]):
            z.writestr(f"m_0001_0010_p4_lima1_{i:04d}.xye", hdr.format(m=m) + _frame_text(q, 1 + 0 * q))
    src = scanio.discover([d], 0)["m_0001_0010_p4_lima1"]
    assert src.mask == "/data/visitor/ma7305/calibration/maskA.edf"
    assert scanio.mask_basename(src.mask) == "maskA.edf"
    s = scanio.load_scan(src)
    assert [scanio.mask_basename(m) for m in s.masks] == ["maskA.edf", "maskA.edf", "maskB.edf"]
    assert len(s.mask_set) == 2
    assert scanio.mask_from_meta({"mask_file": "None"}) == "none"
    assert scanio.mask_from_meta({}) == ""


def _prof(name, valid_from, wl=0.15498, mask="/x/maskA.edf", dist=0.725, default=False):
    from xrdlive.refine import InstrumentProfile
    return InstrumentProfile(name=name, wavelength_A=wl, mask=mask, distance_m=dist, valid_from=valid_from,
                             is_default=default)


def test_profile_selection_rules():
    from xrdlive.refine import _from_iso, select_profile
    meta = {"poni.wavelength": "1.5498e-11", "mask_file": "fabio:///data/maskA.edf", "poni.dist": "0.7251"}
    profs = [_prof("cal_morning", "2026-12-01T08:00:00"), _prof("cal_evening", "2026-12-01T20:00:00"),
             _prof("other_mask", "2026-12-01T12:00:00", mask="/x/maskB.edf"),
             _prof("other_energy", "2026-12-01T13:00:00", wl=0.2066),
             _prof("default", "", default=True)]
    p, why = select_profile(profs, meta, _from_iso("2026-12-01T15:00:00"))
    assert p.name == "cal_morning" and "before" in why          # latest matching one before the scan
    p, _ = select_profile(profs, meta, _from_iso("2026-12-02T09:00:00"))
    assert p.name == "cal_evening"
    p, why = select_profile(profs, meta, _from_iso("2026-12-01T07:00:00"))
    assert p.name == "cal_morning" and "AFTER" in why           # nothing earlier: earliest, flagged
    meta2 = dict(meta, mask_file="fabio:///data/maskC.edf")
    p, why = select_profile(profs, meta2, _from_iso("2026-12-01T15:00:00"))
    assert p.is_default and "mask" in why                       # no match: default, with the reason
    meta3 = dict(meta, **{"poni.dist": "0.9"})
    p, why = select_profile(profs, meta3, _from_iso("2026-12-01T15:00:00"))
    assert p.is_default and "distance" in why
    # a failed calibration (not CeO2, diverged) is never chosen automatically, and the note says so
    from xrdlive.refine import calibration_problem, mismatch
    bad = _prof("cal_noon_failed", "2026-12-01T12:30:00")
    bad.rwp, bad.widths = 0.77, {"u": 426.0, "zero": -7.3}
    assert "Rwp 0.77" in calibration_problem(bad) and "zero shift" in calibration_problem(bad)
    assert calibration_problem(profs[0]) == "" and calibration_problem(profs[-1]) == ""
    p, why = select_profile(profs + [bad], meta, _from_iso("2026-12-01T15:00:00"))
    assert p.name == "cal_morning" and "skipped 1 failed" in why and "cal_noon_failed" in why
    p, why = select_profile([bad, profs[-1]], meta, _from_iso("2026-12-01T15:00:00"))
    assert p.is_default and "failed calibration" in why
    assert any(r.startswith("failed calibration") for r in mismatch(bad, meta))   # flagged when chosen by hand


def test_manual_profile_and_widths(tmp_path=None):
    import tempfile
    from xrdlive import refine
    meta = {"poni.wavelength": "1.5498e-11", "mask_file": "fabio:///data/maskA.edf", "poni.dist": "0.725"}
    d = tmp_path or tempfile.mkdtemp()
    p = _prof("cal_maskB", "2026-12-01T08:00:00", mask="/x/maskB.edf")
    path = os.path.join(str(d), "cal_maskB.json")
    p.save(path)
    pr, note, why = refine.profile_for(meta, 0.0, path, [])
    assert pr.name == "cal_maskB" and why and why[0].startswith("mask") and "DOES NOT MATCH" in note
    pr, note, why = refine.profile_for(dict(meta, mask_file="/y/maskB.edf"), 0.0, path, [])
    assert not why and "DOES NOT MATCH" not in note
    # TCHZ FWHM: pure Gaussian W only -> sqrt(W) degrees at any angle; pure X -> X/cosθ
    assert abs(refine.fwhm_deg({"w": 1e-4}, 10.0) - 1e-2) < 1e-9
    assert abs(refine.fwhm_deg({"x": 0.01}, 20.0) - 0.01 / np.cos(np.radians(10))) < 1e-9
    assert "Pt" in refine.refinable_phases() and "C turbostratic" not in refine.refinable_phases()
    assert refine.rx is None  # importing refine must not import rietx (viewer start-up)


def test_header_styles_wavelength():
    _, m1 = scanio.parse_xy_bytes(b"# poni.wavelength = 1.5498e-11\n# poni.dist = 0.725\n1 2\n2 3\n")
    _, m2 = scanio.parse_xy_bytes(b'# {\n#  "dist": 0.725,\n#  "wavelength": 1.5498e-11\n# }\n1 2\n2 3\n')
    for m in (m1, m2):
        assert abs(scanio.wavelength_A(m) - 0.15498) < 1e-6 and abs(scanio.detector_distance_m(m) - 0.725) < 1e-9


def test_two_theta_conversion():
    arr, md = scanio.parse_xy_bytes(b"# unit = 2th_deg\n# poni.wavelength = 1.5406e-10\n10 1\n20 2\n")
    q = scanio._to_q(arr[:, 0], md)
    assert abs(q[0] - 4 * np.pi / 1.5406 * np.sin(np.deg2rad(5))) < 1e-9



def test_gaussian_peak_fit():
    from xrdlive.peakfit import FWHM_K, endpoint_line, fit_gaussian
    rng = np.random.default_rng(3)
    q = np.linspace(2, 3, 401)
    s = 0.04 / FWHM_K
    bg = 100 + 20 * (q - 2)
    pulls = []
    for _ in range(60):
        I = bg + 50 * np.exp(-0.5 * ((q - 2.47) / s) ** 2) + rng.normal(0, 3, q.size)
        r = fit_gaussian(q, I, 2.65, 2.3, n_end=5)          # range order does not matter
        assert r.ok, r.msg
        assert abs(r.center - 2.47) < 5 * r.d_center and abs(r.fwhm - 0.04) < 5 * r.d_fwhm
        assert abs(r.area - 50 * s * np.sqrt(2 * np.pi)) < 5 * r.d_area
        pulls.append((r.amp - 50) / r.d_amp)
    assert 0.6 < np.std(pulls) < 1.6                         # errors match the scatter
    # background = line through the mean of n_end points at each end
    x = np.array([0., 1, 2, 3, 4, 5]); y = np.array([1., 3, 0, 0, 5, 7])
    sl, of = endpoint_line(x, y, 2)
    assert abs((sl * 0.5 + of) - 2) < 1e-12 and abs((sl * 4.5 + of) - 6) < 1e-12
    # no peak, a dip, too few points
    flat = 100 + rng.normal(0, 0.01, q.size)
    assert not fit_gaussian(q, flat - 30 * np.exp(-0.5 * ((q - 2.47) / s) ** 2), 2.3, 2.65).ok
    assert "too few" in fit_gaussian(q, flat, 2.40, 2.41, n_end=5).msg
    r = fit_gaussian(q, bg + 50 * np.exp(-0.5 * ((q - 2.47) / s) ** 2), 2.3, 2.65)
    m = (q >= 2.3) & (q <= 2.65)
    assert np.allclose(r.model(q)[m], (bg + 50 * np.exp(-0.5 * ((q - 2.47) / s) ** 2))[m], atol=0.5)
    assert np.isnan(r.model(np.array([2.0]))[0])


def test_scan_numbers_sort_numerically():
    from xrdlive.compare import scan_no
    assert scan_no("02_ex_situ_MEAs_0001_0206_p4_lima1") == "0206"
    keys = ["a_0001_1000_p4_x", "a_0001_0999_p4_x", "a_0001_0181_p4_x"]
    assert sorted(keys, key=lambda k: int(scan_no(k))) == keys[::-1]


def test_fit_limits_ranges_and_bounds():
    from xrdlive import refine
    pt = {"name": "Pt", "cell": [3.9231]}
    ti = {"name": "Ti", "cell": [2.9505, 2.9505, 4.6826, 90, 90, 120]}
    opts = {"limits": {"Pt": {"a": {"value": 3.93, "min": "", "max": "3.95"}, "size": {"min": 10, "max": None}},
                       "Ti": {"c": {"value": "4.70"}, "junk": {"value": 1}}, "Ir": {"a": {}},
                       refine.INSTRUMENT: {"zero": {"min": -0.01, "max": 0.01}}}}
    assert refine.phase_limits(opts, "Pt") == {"a": {"value": 3.93, "max": 3.95}, "size": {"min": 10.0}}
    assert refine.phase_limits(opts, "Ti") == {"c": {"value": 4.70}}
    assert set(refine.clean_limits(opts, ["Pt", "Ir"])) == {"Pt", refine.INSTRUMENT}
    r = refine.limit_ranges(pt, refine.phase_limits(opts, "Pt"), 0.02, 2.0)
    assert "c" not in r and abs(r["a"][0] - 3.93 * 0.98) < 1e-12 and r["a"][1] == 3.95 and r["a"][3] and not r["a"][2]
    assert r["size"] == (10.0, None, True, False) and r["strain"][1] == 2.0
    rt = refine.limit_ranges(ti, refine.phase_limits(opts, "Ti"), 0.02, 2.0)
    assert abs(rt["c"][1] - 4.70 * 1.02) < 1e-12 and abs(rt["a"][0] - 2.9505 * 0.98) < 1e-12
    assert refine._cell_kind(pt) == "cubic" and refine._cell_kind(ti) == "uniaxial"
    assert refine.at_bound(3.95, 3.85, 3.95) == "upper" and refine.at_bound(3.86, 3.85, 3.95) is None
    assert refine.at_bound(10.1, 10.0, None) == "lower" and refine.at_bound(30.0, 10.0, None) is None
    assert refine.at_bound(None, 0, 1) is None
    # limits are part of the setup (a new series when they change); hold_weak too
    s1 = refine.setup_of(["Pt"], opts, (2, 9), 0, None)
    s2 = refine.setup_of(["Pt"], {}, (2, 9), 0, None)
    s3 = refine.setup_of(["Pt"], opts, (2, 9), 0, None, hold_weak=0.25)
    assert s1["options"]["limits"]["Pt"]["a"]["value"] == 3.93 and "limits" not in s2["options"]
    assert len({refine.setup_id(s) for s in (s1, s2, s3)}) == 3 and s3["hold_weak"] == 0.25
    assert "limits" in refine.setup_label(s1) and "held below 25 %" in refine.setup_label(s3)


def test_weak_phase_plan():
    from xrdlive import refine
    def rec(fr, area, sup, a=3.92, size=20.0, held=None):
        return dict(ok=True, frame=fr, held=held or {}, phases={"Ti": dict(area=area, support=sup, a=[a, 1e-4],
                                                                              c=[4.68, 1e-4], size_nm=size)})
    recs = {0: rec(0, 100.0, 40.0, a=2.951), 1: rec(1, 60.0, 30.0), 2: rec(2, 10.0, 8.0), 3: rec(3, 50.0, 2.0),
            4: rec(4, 5.0, 4.0, held={"Ti": 0}), 5: dict(ok=False, frame=5)}
    plan = refine.weak_plan(recs, 0.25)
    assert sorted(plan) == [2, 3]                    # 10 % of the max, and not seen (2σ); 4 already held
    assert plan[2]["Ti"]["frame"] == 0 and plan[2]["Ti"]["a"] == 2.951 and plan[2]["Ti"]["size"] == 20.0
    setup = refine.setup_of(["Ti"], {"method": "lebail"}, (2, 9), 0, None, hold_weak=0.25)
    hs = refine.held_setup(setup, plan[2])
    o = hs["options"]
    assert o["phase_opts"]["Ti"] == {"cell": "fix", "size": "fix", "strain": "fix"}
    assert o["limits"]["Ti"]["a"] == {"value": 2.951} and o["limits"]["Ti"]["size"] == {"value": 20.0}
    assert "limits" not in setup["options"]          # the original setup is not changed
    # nothing planned when the phase is not seen even at its strongest frame
    assert refine.weak_plan({0: rec(0, 100.0, 2.0), 1: rec(1, 1.0, 1.0)}, 0.25) == {}


def test_sample_structure_from_names_and_titles():
    import os
    from xrdlive import samples as smp
    assert smp.parse_key("06_electrolyzer_Pt_and_Ir_120kV_0001_0042_p4_lima1") == ("06_electrolyzer_Pt_and_Ir_120kV", "0001", 42)
    assert smp.parse_key("04_electrolyzer_Pt_GDE_0001_0142_p4_lima1_q") == ("04_electrolyzer_Pt_GDE", "0001", 142)
    assert smp.parse_key("01electrolyzer_0001_0181_p4_lima1") == ("01electrolyzer", "0001", 181)
    t = smp.parse_title("ascan h1tz -3.5780 -3.2780 60 5")
    assert t["cmd"] == "ascan" and t["motors"] == {"h1tz": (-3.578, -3.278)} and t["intervals"] == 60 and t["count_time"] == 5
    t = smp.parse_title("a2scan h1tx 0 1 h1ty 2 3 10 0.5")
    assert t["motors"] == {"h1tx": (0.0, 1.0), "h1ty": (2.0, 3.0)} and t["count_time"] == 0.5
    assert smp.parse_title("ct 10")["motors"] == {} and smp.parse_title("dscan sax -1 1 20 1")["relative"]
    d = os.path.join("E", "PROCESSED_DATA", "s1", "s1_0001")
    c = smp.master_candidates(d, "s1", "0001")
    assert c[0] == os.path.join("E", "RAW_DATA", "s1", "s1_0001", "s1_0001.h5") and c[-1] == os.path.join(d, "s1_0001.h5")
    d = os.path.join("E", "s1_PROCESSED_DATA", "s1_0001")
    c = smp.master_candidates(d, "s1", "0001", ["R"])
    assert os.path.join("E", "s1_RAW_DATA", "s1_0001", "s1_0001.h5") in c and os.path.join("E", "s1", "s1_0001", "s1_0001.h5") in c
    assert os.path.join("R", "s1", "s1_0001", "s1_0001.h5") in c
    assert smp.dataset_dir(os.path.join("E", "s1_0001", "export", "x.zip")) == os.path.join("E", "s1_0001")


def test_sample_positions_grouping():
    from xrdlive import samples as smp
    def info(n, z0, x, **kw):
        return dict(scan=n, scanned={"h1tz": (z0, z0 + 0.3)}, fixed=dict(dict(h1tx=x, h1ty=-7.9), **kw))
    inf = {f"k{n}": info(n, -3.578 if n % 2 else -3.44, 6.68 if n % 2 else 6.61) for n in range(1, 13)}
    inf["k3"]["fixed"]["h1tx"] += 0.003              # within the tolerance
    inf["k20"] = info(20, -3.44, -6.61)              # the other side: one scan
    inf["k21"] = dict(scan=21, scanned={"h1tz": (-6.4, -0.4)}, fixed=dict(h1tx=6.68, h1ty=-7.9))
    inf["k22"] = info(22, -3.578, 6.68, h1ty=-7.0)   # h1ty differs
    pos = smp.group_positions(inf)
    assert [p["n"] for p in pos] == [6, 6, 1, 1, 1] and [p["rare"] for p in pos] == [False, False, True, True, True]
    assert pos[0]["id"] == "P1" and "k3" in pos[0]["keys"] and pos[0]["keys"][0] == "k1"
    assert "h1tz -3.578→-3.278" in pos[0]["label"] and "h1tx 6.68" in pos[0]["label"] and "h1ty" in pos[0]["label"]
    # no motors at all (title only, same command): one position
    t = {f"t{n}": dict(scan=n, scanned={"h1tz": (-3.5, -3.2)}, fixed={}) for n in range(4)}
    assert [p["n"] for p in smp.group_positions(t)] == [4]
    # range moved by less than its width (re-centred): same position; further (another layer): not
    sh = {f"s{n}": dict(scan=n, scanned={"h1tz": (z, z + 0.3)}, fixed=dict(h1tx=1.0))
          for n, z in enumerate((-3.44, -3.64, -3.44, -4.0))}
    sh["s9"] = dict(scan=9, scanned={"h1tz": (-3.44, -2.84)}, fixed=dict(h1tx=1.0))   # wider: not
    pos = smp.group_positions(sh)
    assert [p["n"] for p in pos] == [3, 1, 1] and pos[0]["shifted"] == ["h1tz"]
    assert pos[0]["scanned"]["h1tz"][0] == -3.64 and abs(pos[0]["scanned"]["h1tz"][1] + 3.14) < 1e-9
    assert pos[0]["differ"] == ["h1tz"]
    # motors for display: scanned first, then the changing ones (bold), then the rest
    parts = smp.motor_parts({"h1tz": (-3.578, -3.278)}, dict(fty=-500.053, h1tx=6.6818, nth=0.0), ["h1tx"])
    assert parts == [("h1tz -3.578→-3.278", False), ("h1tx 6.6818", True), ("fty -500.053", False), ("nth 0", False)]
    assert smp.motor_html({}, dict(a=1.5, b=2.0), ["b"]) == "<b>b 2</b> · a 1.5"


def test_sample_structure_reports_why_no_positions():
    import os
    import tempfile
    import types
    from xrdlive import samples as smp
    d = tempfile.mkdtemp()
    ds = os.path.join(d, "PROCESSED_DATA", "s1", "s1_0001")
    os.makedirs(os.path.join(ds, "export"))
    src = {"s1_0001_0003_p4_lima1": types.SimpleNamespace(path=os.path.join(ds, "export", "s1_0001_0003_p4_lima1.zip"))}
    st = smp.build_structure(src)["s1"]
    assert not st["positions"] and "no master file; looked for" in st["errors"][0]
    assert os.path.join("RAW_DATA", "s1", "s1_0001", "s1_0001.h5") in st["errors"][0]
    open(os.path.join(ds, "s1_0001.h5"), "wb").close()     # found, but no h5py here and no .venv-refine
    import sys
    saved, real_helper = sys.modules.get("h5py"), smp.helper_python
    sys.modules["h5py"] = None                              # import h5py → ImportError
    smp.helper_python = lambda: None
    try:
        st = smp.build_structure(src)["s1"]
    finally:
        smp.helper_python = real_helper
        if saved is None:
            sys.modules.pop("h5py", None)
        else:
            sys.modules["h5py"] = saved
    assert not st["positions"] and "h5py is not installed" in st["errors"][0] and "install.bat" in st["errors"][0]


# ------------------------------------------------------------------ phase character (amorph, amorph2d)
def _g(q, q0, fwhm, a):
    s = fwhm / 2.3548
    return a * np.exp(-0.5 * ((q - q0) / s) ** 2)


def test_width_split_sorts_by_width():
    from xrdlive import amorph as am
    q = np.arange(0.2, 14.0, 0.005)
    bg = 200 + 5 * q
    narrow, nano, halo = _g(q, 3.0, 0.025, 3000), _g(q, 5.0, 0.15, 400), _g(q, 1.6, 1.0, 600)
    P = am.width_split(q, bg + narrow + nano + halo)
    assert np.allclose(sum(P[k] for k in am.PARTS), P["total"])
    area = lambda y, a, b: np.trapezoid(y[(q > a) & (q < b)], q[(q > a) & (q < b)])  # noqa: E731
    assert abs(area(P["sharp"], 2.9, 3.1) / area(narrow, 2.9, 3.1) - 1) < 0.15      # the Bragg peak is sharp
    assert area(P["sharp"], 4.5, 5.5) < 0.2 * area(nano, 4.5, 5.5)                    # the nano peak is not
    assert area(P["nano"], 4.5, 5.5) > 0.6 * area(nano, 4.5, 5.5)
    assert area(P["halo"] + P["nano"], 0.6, 2.6) > 0.7 * area(halo, 0.6, 2.6)         # the halo is broad
    assert area(P["sharp"], 0.6, 2.6) < 0.05 * area(halo, 0.6, 2.6)                   # not shaved into sharp


def test_nmf_recovers_two_layers():
    from xrdlive import amorph as am
    q = np.arange(0.5, 10, 0.01)
    A, B = _g(q, 2.0, 0.05, 1) + _g(q, 4.0, 0.05, 0.5), _g(q, 3.0, 0.05, 1) + _g(q, 6.0, 0.05, 0.7)
    z = np.linspace(0, 1, 30)
    wa, wb = np.clip(1 - 2 * z, 0, None), np.clip(2 * z - 0.6, 0, None)
    X = np.outer(wa, A) + np.outer(wb, B)
    W, H, r = am.nmf(X, 2)
    assert r < 1e-3
    cc = [max(np.corrcoef(h, A)[0, 1], np.corrcoef(h, B)[0, 1]) for h in H]
    assert min(cc) > 0.999
    assert np.argmax(W[:, 0]) < np.argmax(W[:, 1])           # ordered by where they peak


def test_match_phases_finds_stretched_pt():
    from xrdlive import amorph as am
    phs = {p.name: p for p in ph.load_phases(qmax=12)}
    q = np.arange(0.5, 12, 0.005)
    comp = am.stick_curve(q, phs["Pt"].q * 1.012, phs["Pt"].rel, 0.012)
    m = am.match_phases(q, comp, list(phs.values()), top=3)
    assert m[0].name == "Pt" and abs(m[0].stretch - 1.012) < 0.0015 and m[0].score > 0.95
    assert not m[0].polymer and phs["Nafion (PFSA)"].polymer and phs["PE"].polymer


def test_classify_mixed_and_dominant():
    from xrdlive import amorph as am
    sh = {"crystalline": np.array([0.6, 0.3, 0.05]), "nanocrystalline": np.array([0.1, 0.25, 0.05]),
          "amorphous": np.array([0.1, 0.05, 0.5])}
    lab, dom = am.classify(sh, 0.15)
    assert lab == ["crystalline", "mixed: crystalline + nanocrystalline", "amorphous"]
    assert abs(dom[0] - 0.75) < 1e-9


def test_geometry_matches_simple_case():
    from xrdlive.amorph2d import Geometry
    g = Geometry(0.5, 0.0300, 0.0300, 0.0, 0.0, 0.0, 1.0e-11, 1e-4, 1e-4, (600, 600))
    q, chi, tth, corr = g.arrays()
    i, j = 299, 499                                    # pixel centre 0.05 m right of the poni (0.03 m)
    r = np.hypot((i + 0.5) * 1e-4 - 0.03, (j + 0.5) * 1e-4 - 0.03)
    t = np.arctan(r / 0.5)
    assert abs(tth[i, j] - t) < 1e-6
    assert abs(q[i, j] - 4e-10 * np.pi / 1e-11 * np.sin(t / 2)) < 1e-4
    br, bc = g.beam_pixel()
    assert abs(br - 299.5) < 1e-9 and abs(bc - 299.5) < 1e-9


def test_edf_roundtrip_and_mask_lookup():
    from xrdlive import amorph2d as a2
    d = tempfile.mkdtemp()
    m = np.zeros((7, 11), np.uint8)
    m[2, 3] = m[6, 10] = 1
    os.makedirs(os.path.join(d, "calibration"))
    p = os.path.join(d, "calibration", "mask_x.edf")
    a2.write_edf(p, m)
    assert np.array_equal(a2.read_edf(p), m)
    scan = os.path.join(d, "PROCESSED_DATA", "s", "s_0001", "export", "s_0001_0001_p4_lima1.zip")
    os.makedirs(os.path.dirname(scan))
    found = a2.find_mask("fabio:///data/visitor/x/PROCESSED_DATA/calibration/mask_x.edf", scan)
    assert found and os.path.samefile(found, p)
    assert a2.find_mask("fabio:///nowhere/other.edf", scan) is None
    assert a2.detector_name("06_x_0001_0042_p4_lima1") == "p4_lima1"


def test_ring_median_is_exact():
    from xrdlive.amorph2d import Binner
    rng = np.random.default_rng(1)
    q = rng.uniform(0, 10, (50, 60)).astype(np.float32)
    chi = rng.uniform(-180, 180, (50, 60)).astype(np.float32)
    valid = rng.random((50, 60)) > 0.1
    img = rng.normal(100, 20, (50, 60))
    B = Binner(q, chi, valid, (0, 10), nq=8, nchi=12)
    med = B.ring_median(img)
    for k in range(8):
        sel = valid & (q >= B.edges[k]) & ((q < B.edges[k + 1]) if k < 7 else (q <= B.edges[k + 1]))
        assert abs(med[k] - np.median(img[sel])) < 1e-6 * abs(med[k])


def test_detector_check_finds_honeycomb_and_attenuation():
    from xrdlive import amorph2d as a2
    n1, n2 = 300, 640       # wide: the bottom (reference) band reaches the q of the top band
    g = a2.Geometry(0.3, 0.0285, 0.032, 0.0, 0.0, 0.0, 1.0e-11, 1e-4, 1e-4, (n1, n2))   # beam near the bottom row
    q, chi, tth, corr = g.arrays()
    mask = np.zeros((n1, n2), np.uint8)
    for r0 in (95, 195):                          # module gaps → bands 0–95, 100–195, 200–300
        mask[r0:r0 + 5] = 1
    yy, xx = np.mgrid[0:n1, 0:n2]
    honey = 1 + 0.3 * np.cos(2 * np.pi * xx / 12) * np.cos(2 * np.pi * yy / 12)
    att = np.where(yy < 200, 0.5, 1.0)            # upper bands shadowed
    rng = np.random.default_rng(3)
    frames = {}
    for i in range(6):                            # an isotropic sample changing from frame to frame
        Iq = 1000 * (1 + 0.5 * np.sin(q * (2 + i)) ** 2) + 300
        frames[i] = rng.poisson(Iq * corr * honey * att).astype(np.uint32)
    frames[2][150, 330] = 10 ** 6                 # one hot pixel in most frames
    for i in (0, 1, 3, 4, 5):
        frames[i][150, 330] = 10 ** 6
        frames[i][160, 300] = 0                   # dead
    frames[2][160, 300] = 0
    r = a2.check(frames, g, mask, "m.edf", stats_frames=[0])
    assert [b for b in r.bands] == [(0, 95), (100, 195), (200, 300)] and r.ref_bands == [2]
    assert abs(r.band_T[0] - 0.5) < 0.05 and abs(r.band_T[1] - 0.5) < 0.05 and abs(r.band_T[2] - 1) < 0.02
    assert r.honeycomb_rms > 0.1
    assert r.hot[150, 330] and r.hot.sum() < 5
    assert r.cold[160, 300] and r.cold.sum() < 5
    fs = r.frame_stats[0]
    assert np.nanmedian(fs.spotty) < 0.05          # isotropic: not spotty once T is divided out
    flat = {i: rng.poisson(1000 * corr * att).astype(np.uint32) for i in range(4)}
    assert a2.check(flat, g, mask).honeycomb_rms < 0.06


def test_artefacts_1d_invariant_gap_and_ripple():
    from xrdlive import amorph as am
    q = np.arange(0.5, 10, 0.005)
    rng = np.random.default_rng(0)
    frames = []
    for i in range(12):                                   # a layer that comes and goes + a fixed detector bump
        base = 1000 + 50 * q
        layer = _g(q, 3.0, 0.025, 4000.0 if 3 <= i <= 6 else 0.0)
        I = (base + layer) * (1 + 0.15 * np.exp(-0.5 * ((q - 6.0) / 0.006) ** 2))
        frames.append(rng.normal(I, 2))
    I = np.array(frames)
    I[:, (q > 8.0) & (q < 8.02)] = np.nan                  # masked bins
    P = am.width_split(q, I)
    inv = am.invariant_features(q, P)
    assert any(a.q0 < 6.0 < a.q1 for a in inv) and not any(a.q0 < 3.0 < a.q1 for a in inv)
    assert all(not a.used for a in inv)                    # candidates until 2D confirms
    gaps = am.masked_bins(q, I)
    assert len(gaps) == 1 and gaps[0].q0 < 8.01 < gaps[0].q1 and gaps[0].used
    r = am.analyse(q, I, (), k_sharp=2, k_broad=1, q_max=None, q_range=(1, 9.5))
    assert "artefact" in r.shares and np.all(r.shares["artefact"] < 0.01)    # candidates not counted
    flag2d = am.Artefact(5.99, 6.01, "coverage step", 0.1, "2D")
    r.set_2d_artefacts([flag2d])
    assert any(a.kind == "frame-invariant" and a.used and "confirmed" in a.note for a in r.artefacts)
    assert np.all(r.shares["artefact"] > 0)
    assert np.allclose(r.shares["crystalline"] + r.shares["artefact"], r.base_shares["crystalline"])
    # the ripple predicted from a 2D imprint explains sharp intensity outside the intervals too
    rip = 0.1 * np.exp(-0.5 * ((q - 7.0) / 0.006) ** 2)
    r.set_2d_artefacts([], rip)
    assert r.artefact_parts is not None and r.artefact_parts[:, np.abs(q - 7.0) < 0.003].sum() >= 0


def test_artefact_flags_2d_steps():
    from xrdlive import amorph2d as a2
    q = np.linspace(0.2, 10, 2000)
    cov = np.where(q < 4, 0.9, 0.6)
    cov[(q > 6) & (q < 6.05)] = 0.0
    ref = np.where(q < 3, 1.0, 0.4)
    imp = 1 + 0.1 * np.exp(-0.5 * ((q - 8) / 0.01) ** 2)
    r = types.SimpleNamespace(q=q, coverage=cov, ref_share=ref, imprint=imp)
    f = a2.artefact_flags(r)
    kinds = {a.kind: a for a in f}
    assert any(a.kind == "coverage step" and a.q0 < 4 < a.q1 for a in f)
    assert any(a.kind == "masked gap" and a.q0 < 6.02 < a.q1 for a in f)
    assert any(a.kind == "attenuation step" and a.q0 < 3 < a.q1 for a in f)
    assert any(a.kind == "imprint" and a.q0 < 8 < a.q1 and not a.used for a in f)
    rip = a2.ripple(r, q)
    assert abs(rip[np.argmin(abs(q - 8))] - 0.1) < 0.03 and abs(rip[np.argmin(abs(q - 5))]) < 0.01
    assert "masked gap" in kinds


def test_ring_tracer_follows_q():
    from xrdlive import amorph2d as a2
    from xrdlive.detview import RingTracer
    g = a2.Geometry(0.4, 0.035, 0.02, 0.003, 0.002, 0.0, 1.0e-11, 1e-4, 1e-4, (400, 350))
    q, chi, tth, corr = g.arrays()
    tr = RingTracer(q, g.beam_pixel())
    x, y = tr.ring(4.0)
    ok = np.isfinite(x)
    assert ok.sum() > 50
    qq = q[np.clip(np.floor(y[ok]).astype(int), 0, 399), np.clip(np.floor(x[ok]).astype(int), 0, 349)]
    dq = float(np.max(np.diff(np.sort(q.ravel()))[:1] + 0.02))   # ~ one pixel of q
    assert np.max(np.abs(qq - 4.0)) < dq


def test_sound_fixed_hz_per_q_and_lengths():
    from xrdlive import sonify as so
    from xrdlive.amorph import stick_curve
    pt = {p.name: p for p in ph.load_phases(qmax=20)}["Pt"]
    for q in (np.arange(0.5, 8, 0.005), np.arange(1.5, 20, 0.004)):      # different measured ranges
        I = stick_curve(q, pt.q, pt.rel, 0.01) + 5
        x = so.frame_sound(q, I, 3.0)
        assert x.size == 3 * so.SR and abs(np.max(np.abs(x)) - so.PEAK) < 1e-3
        assert abs(so.dominant_hz(x) - 100 * pt.q[np.argmax(pt.rel)]) < 1.0      # Pt 111 → 277 Hz, always
    x2 = so.frame_sound(q, I, 1.0, hz_per_q=200)
    assert abs(so.dominant_hz(x2) - 200 * pt.q[np.argmax(pt.rel)]) < 2.0
    frames = np.vstack([I, 0.5 * I, 2 * I, I])
    y = so.scan_sound(q, frames, fps=8)
    assert abs(y.size - 4 * so.SR / 8) <= 4                               # one hop = round(SR / fps)
    hop = so.SR // 8
    seg = [np.sqrt(np.mean(y[i * hop + hop // 4:(i + 1) * hop - hop // 4] ** 2)) for i in range(4)]
    assert seg[2] > seg[1]                                                 # louder frame, louder sound
    flat = so.amplitude(q, np.full(q.size, 100.0))
    assert np.max(flat) < 1e-6                                             # background removed: silence
    d = tempfile.mkdtemp()
    so.write_wav(os.path.join(d, "a.wav"), x2)
    import wave
    with wave.open(os.path.join(d, "a.wav")) as w:
        assert w.getframerate() == so.SR and w.getnframes() == x2.size and w.getsampwidth() == 2


def test_mask_editor_shapes():
    from xrdlive.detview import disk_mask, polygon_mask
    sq = polygon_mask((20, 30), [(5, 2), (15, 2), (15, 12), (5, 12)])      # x = column, y = row
    assert sq.sum() == 100 and sq[2:12, 5:15].all()
    tri = polygon_mask((50, 50), [(0, 0), (40, 0), (0, 40)])
    assert abs(tri.sum() - 800) < 40 and tri[1, 1] and not tri[39, 39]
    d = disk_mask((40, 40), 20, 20, 5)
    assert abs(d.sum() - np.pi * 25) < 8 and d[19, 19] and not d[0, 0]
    assert polygon_mask((10, 10), [(1, 1), (2, 2)]).sum() == 0


if __name__ == "__main__":
    n = 0
    for k, f in list(globals().items()):
        if k.startswith("test_") and callable(f):
            f()
            n += 1
            print("ok", k)
    print(f"{n} tests passed")
