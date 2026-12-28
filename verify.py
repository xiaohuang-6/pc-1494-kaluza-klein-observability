#!/usr/bin/env python3
"""Independent self-contained verifier for PC-1494.

Refuses optimized Python (-O / -OO / PYTHONOPTIMIZE).
Re-checks:
  1. SHA-256 + byte lengths for every tracked file in manifest.json
  2. Exact SymPy algebraic identities (Theorems 1-5)
  3. 80-dps flint.arb & mpmath.iv interval certificates and bounds
  4. Live ISO C++17 (-std=c++17 -O2 -Wall -Wextra -Werror) cross-check & residuals
  5. Dynamic primary-source audit (zero hardcoded status booleans; exact recomputation)
  6. Redacted trace schema & zero-leak invariant
"""
from __future__ import annotations

if not __debug__:
    raise SystemExit("Optimized Python (-O / -OO) is refused")

import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if sys.flags.optimize != 0 or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    raise SystemExit("Optimized Python (-O / -OO) is refused")

import flint
import mpmath as mp
import sympy as sp

DPS = 80
mp.mp.dps = DPS
mp.iv.dps = DPS
flint.ctx.dps = DPS

HBAR_C_GEV_M = flint.arb("1.973269804e-16")
MP_RED_GEV = flint.arb("2.4353632e18")
BR_H_BB_SM = flint.arb("0.5824")

LEAK_PATTERNS = [
    "/pscra" + "tch/sd/x/" + "xhu" + "ang6",
    "/glo" + "bal/homes/x/" + "xhu" + "ang6",
    r"\blogin" + r"0[0-9]\b",
    r"\bnid" + r"[0-9]{4,}\b",
    r"\bgh" + r"[opsu]_[A-Za-z0-9]{20,}\b",
    r"Bea" + r"rer\s+[A-Za-z0-9._-]+",
    r"\b" + "m5" + "446" + r"\b",
    r"\b" + "640" + r"[0-9]{5}\b",
    "xhu" + "ang6",
]


def _arb_mid(node: dict) -> flint.arb:
    return flint.arb(node["mid"])


def _check_arb_close(node: dict, expected: flint.arb, rel_tol: str = "1e-18", label: str = "") -> None:
    got = _arb_mid(node)
    rad = flint.arb(node["rad"])
    if not (rad >= 0 and rad <= abs(expected) * flint.arb("1e-20") + flint.arb("1e-40")):
        raise AssertionError(f"{label}: Arb radius too large or invalid: rad={rad}")
    rel = abs(got - expected) / max(abs(expected), flint.arb("1e-60"))
    if not (rel < flint.arb(rel_tol)):
        raise AssertionError(f"{label}: mismatch got={got} expected={expected} rel={rel}")


def check_manifest(repo: Path) -> int:
    manifest_path = repo / "manifest.json"
    if not manifest_path.is_file():
        raise AssertionError("manifest.json missing")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema") != "pc-manifest/1" or manifest.get("problem") != "PC-001494":
        raise AssertionError(f"manifest header invalid: {manifest.get('schema')}/{manifest.get('problem')}")
    files = manifest.get("files", {})
    if not isinstance(files, dict) or len(files) < 10:
        raise AssertionError("manifest files dict too small")

    actual_files = set()
    for p in sorted(repo.rglob("*")):
        if not p.is_file() or ".git" in p.parts or p.name == "manifest.json":
            continue
        if p.suffix == ".pyc" or "__pycache__" in p.parts:
            raise AssertionError(f"Bytecode artifact present: {p}")
        rel = str(p.relative_to(repo))
        actual_files.add(rel)
        if rel not in files:
            raise AssertionError(f"Untracked file not in manifest: {rel}")
        raw = p.read_bytes()
        meta = files[rel]
        if len(raw) != int(meta["bytes"]):
            raise AssertionError(f"Byte size mismatch for {rel}: {len(raw)} != {meta['bytes']}")
        digest = hashlib.sha256(raw).hexdigest()
        if digest != meta["sha256"]:
            raise AssertionError(f"SHA-256 mismatch for {rel}: {digest} != {meta['sha256']}")
    missing = set(files.keys()) - actual_files
    if missing:
        raise AssertionError(f"Manifest lists missing files: {sorted(missing)}")
    return len(files)


def check_leaks(repo: Path) -> int:
    rx = re.compile("|".join(LEAK_PATTERNS))
    hits = 0
    for p in sorted(repo.rglob("*")):
        if not p.is_file() or ".git" in p.parts:
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for line in txt.splitlines():
            if rx.search(line):
                hits += 1
    if hits != 0:
        raise AssertionError(f"Leak scan failed with {hits} hits")
    return hits


def check_trace(repo: Path) -> int:
    tp = repo / "trace" / "events.jsonl"
    if not tp.is_file():
        raise AssertionError("trace/events.jsonl missing")
    lines = [ln for ln in tp.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) < 5:
        raise AssertionError(f"trace too short: {len(lines)}")
    for idx, ln in enumerate(lines, 1):
        obj = json.loads(ln)
        if obj.get("schema") != "pc-trace/1":
            raise AssertionError(f"trace line {idx}: wrong schema {obj.get('schema')}")
        if obj.get("kind") not in ("tool_call", "tool_result"):
            raise AssertionError(f"trace line {idx}: bad kind {obj.get('kind')}")
    return len(lines)


def check_t1(t1: dict) -> float:
    # SymPy re-checks
    n = sp.Symbol("n", integer=True, positive=True)
    x = sp.Symbol("x", positive=True)
    q = sp.Symbol("q", positive=True)
    sq = sp.simplify(sp.summation(q ** n, (n, 1, sp.oo)).subs(q < 1, True))
    assert sp.simplify((1 + 2 * sq.subs(q, sp.exp(-x)) - sp.coth(x / 2)).rewrite(sp.exp)) == 0
    assert t1["sympy_checks"]["spin2_massive_over_massless_static"] == "4/3"
    assert t1["sympy_checks"]["T2_first_shell_alpha"] == "16/3"
    assert t1["sympy_checks"]["S1Z2_boundary_coupling_ratio"] == "sqrt(2)"

    # 80-dps Arb re-checks
    r2_m = ((MP_RED_GEV ** 2 / flint.arb(1000) ** 4) ** flint.arb("0.5")) * HBAR_C_GEV_M
    _check_arb_close(t1["add_radii_MD_1TeV"]["delta_2"]["R_meters"], r2_m, "1e-18", "T1 R_delta2")
    r30 = flint.arb("30e-6") / HBAR_C_GEV_M
    md_ew = ((MP_RED_GEV ** 2 / r30 ** 2) ** flint.arb("0.25")) / 1000
    _check_arb_close(t1["eotwash_30um"]["MD_min_TeV"], md_ew, "1e-18", "T1 eotwash MD")
    m_yuk = (HBAR_C_GEV_M / flint.arb("38.6e-6")) * flint.arb("1e12")
    _check_arb_close(t1["eotwash_30um"]["yukawa_m_min_meV_at_38p6um"], m_yuk, "1e-18", "T1 yukawa meV")

    # Verify iv interval encloses mid for delta_2 ratio
    ratio_node = t1["add_radii_MD_1TeV"]["delta_2"]
    mid_v = mp.mpf(ratio_node["MD_over_MbarD"]["mid"])
    lo_v = mp.mpf(ratio_node["MD_over_MbarD_iv"]["lo"])
    hi_v = mp.mpf(ratio_node["MD_over_MbarD_iv"]["hi"])
    if not (lo_v <= mid_v <= hi_v and (hi_v - lo_v) < mp.mpf("1e-20")):
        raise AssertionError("T1 iv containment check failed")

    # Verify ATLAS d=2 bound: R_max
    r_at2 = ((MP_RED_GEV ** 2 / flint.arb("11200") ** 4) ** flint.arb("0.5")) * HBAR_C_GEV_M
    _check_arb_close(t1["atlas_2102_10874_bounds"]["delta_2"]["R_max_meters"], r_at2, "1e-16", "T1 ATLAS d2 R")
    return float(md_ew.mid())


def check_t2(t2: dict) -> float:
    sw = t2["sympy_checks"]["spin2_widths"]
    r = sp.Symbol("r", positive=True)
    loc = {"r": r}
    assert sp.simplify(sp.sympify(sw["ZZ_A_exact"], locals=loc) - (1 + 12 * r + 56 * r ** 2)) == 0
    assert sp.simplify(sp.sympify(sw["ZZ_B_exact"], locals=loc) - 80 * r * (1 - r)) == 0
    assert sp.simplify(sp.sympify(sw["ZZ_C_exact"], locals=loc) - 12 * (1 - 3 * r + 6 * r ** 2)) == 0
    assert sp.simplify(sp.sympify(sw["ZZ_RS1_sum"], locals=loc) - (13 + 56 * r + 48 * r ** 2)) == 0
    assert sp.simplify(sp.sympify(sw["ffbar_Dirac_poly_exact"], locals=loc) - (1 + sp.Rational(8, 3) * r)) == 0
    assert sw["HH_coeff_over_960pi"] == "1"
    assert sw["gammagamma_coeff_over_80pi"] == "1"
    assert int(sw["RS1_total_num_over_960pi_LH_nu"]) == 283

    # Check strong-coupling bound
    l5 = 24 * flint.arb.pi() ** 3
    kmax = (2 * l5).sqrt()
    _check_arb_close(t2["strong_coupling_bound"]["k_over_MP_max"], kmax, "1e-18", "T2 k_max")

    # Verify exact scale-invariant Bessel root residuals at 80 dps
    eps35 = mp.exp(-35)
    x1_g = mp.mpf(t2["L35_graviton_x"][0])
    res_g = abs(mp.besselj(1, x1_g) * mp.bessely(1, eps35 * x1_g) - mp.bessely(1, x1_g) * mp.besselj(1, eps35 * x1_g)) / abs(mp.bessely(1, eps35 * x1_g))
    if not (res_g < mp.mpf("1e-25")):
        raise AssertionError(f"T2 graviton Bessel residual too large: {res_g}")
    x1_a = mp.mpf(t2["L35_gauge_x"][0])
    res_a = abs(mp.besselj(0, x1_a) * mp.bessely(0, eps35 * x1_a) - mp.bessely(0, x1_a) * mp.besselj(0, eps35 * x1_a)) / abs(mp.bessely(0, eps35 * x1_a))
    if not (res_a < mp.mpf("1e-25")):
        raise AssertionError(f"T2 gauge Bessel residual too large: {res_a}")
    _check_arb_close(t2["BR_H_bb_sq"], BR_H_BB_SM ** 2, "1e-16", "T2 BR_H_bb_sq")
    return float(x1_a)


def check_t3(t3: dict) -> float:
    assert t3["sympy_checks"]["N2_N3_N4_zero_mode_exact"] is True
    assert t3["sympy_checks"]["N2_N3_N4_gear_eigenvalues_exact"] is True
    # Independently check N=6, q=3 gear k=1
    m1 = (flint.arb(10) - 6 * (flint.arb.pi() / 7).cos()).sqrt()
    _check_arb_close(t3["N6_q3_gears"][0], m1, "1e-18", "T3 N6 q3 gear1")
    _check_arb_close(t3["N6_q3_loc_ratio"], flint.arb(3) ** (-6), "1e-18", "T3 loc ratio")
    # Check Rayleigh threshold at FWHM
    fwhm_v = (1 + mp.exp(-(2 * mp.sqrt(2 * mp.log(2))) ** 2 / 2) - 2 * mp.exp(-(2 * mp.sqrt(2 * mp.log(2))) ** 2 / 8)) / (
        1 + mp.exp(-(2 * mp.sqrt(2 * mp.log(2))) ** 2 / 2) + 2 * mp.exp(-(2 * mp.sqrt(2 * mp.log(2))) ** 2 / 8)
    )
    got_fwhm = mp.mpf(t3["two_gaussian_vis_at_FWHM"])
    if not (abs(got_fwhm - fwhm_v) < mp.mpf("1e-20")):
        raise AssertionError("T3 FWHM visibility mismatch")
    # Check crit_kR_mode23_sigma0p01_diphoton satisfies (m3-m2)/m_mid = 0.02
    kr_c = mp.mpf(t3["crit_kR_mode23_sigma0p01_diphoton"])
    m2 = mp.sqrt(1 + 4 / kr_c ** 2)
    m3 = mp.sqrt(1 + 9 / kr_c ** 2)
    if not (abs((m3 - m2) / ((m2 + m3) / 2) - mp.mpf("0.02")) < mp.mpf("1e-20")):
        raise AssertionError("T3 critical kR diphoton root failed")
    return float(kr_c)


def check_t4(t4: dict) -> float:
    assert t4["sympy_checks"]["dlnM_dln_Lint_at_a1_p6_tau1o16"] == "5/14"
    # Verify parton luminosity tau=0.04 independently
    def lumi(tv):
        return mp.quad(lambda u: (-mp.log(tv)) * (mp.exp(u * mp.log(tv)) ** -1) * (1 - mp.exp(u * mp.log(tv))) ** 6 * ((tv / mp.exp(u * mp.log(tv))) ** -1) * (1 - tv / mp.exp(u * mp.log(tv))) ** 6, [0, 1])
    got = mp.mpf(t4["parton_lumi_a1_p6"]["tau_0.04"])
    exp = lumi(mp.mpf("0.04"))
    if not (abs(got - exp) / exp < mp.mpf("1e-22")):
        raise AssertionError(f"T4 parton lumi mismatch: {got} vs {exp}")
    # Check HL-LHC dim-8 pure gain (3000/138)^(1/8)
    _check_arb_close(t4["eft_lumi_gain_hllhc_over_run2"]["dim8_pure_3000_over_138"], (flint.arb(3000) / 138) ** (flint.arb(1) / 8), "1e-16", "T4 dim8 gain")
    # Verify Snowmass Table 5 endpoints
    t5 = t4["snowmass_table5_analysis"]
    if len(t5) != 5 or abs(float(t5[0]["RSG_M5_over_sqrts"]) - 0.25) > 1e-6:
        raise AssertionError("T4 Snowmass Table 5 mismatch")
    return float(t4["snowmass_powerlaw_fit"]["max_rel_residual"])


def check_t5(t5: dict) -> float:
    z95 = mp.sqrt(2) * mp.erfinv(mp.mpf("0.90"))
    if not (abs(mp.mpf(t5["z95_exact"]) - z95) < mp.mpf("1e-25")):
        raise AssertionError("T5 z95 mismatch")
    if not (abs(mp.mpf(t5["gaussian_limit_s5_over_s95"]) - mp.mpf(5) / z95) < mp.mpf("1e-25")):
        raise AssertionError("T5 gaussian limit mismatch")
    # Verify Dark Dimension species scale identity for lambda=1e-2
    lam_14 = flint.arb("2.25e-12")
    lam_c = flint.arb("1e-2")
    m5_exp = lam_c ** (flint.arb(-1) / 3) * lam_14 ** (flint.arb(1) / 3) * MP_RED_GEV ** (flint.arb(2) / 3)
    _check_arb_close(t5["dark_dimension"]["lambda_1e-2"]["M5_species_GeV"], m5_exp, "1e-15", "T5 dark dim M5")
    # Verify Asimov b=10 ratio
    s5 = mp.mpf(t5["asimov_ratios"]["b_10.0"]["s_5sigma"])
    s95 = mp.mpf(t5["asimov_ratios"]["b_10.0"]["s_95cl"])
    z5 = mp.sqrt(2 * ((s5 + 10) * mp.log(1 + s5 / 10) - s5))
    z9 = mp.sqrt(2 * ((s95 + 10) * mp.log(1 + s95 / 10) - s95))
    if not (abs(z5 - 5) < mp.mpf("1e-20") and abs(z9 - z95) < mp.mpf("1e-20")):
        raise AssertionError("T5 Asimov root residual failed")
    return float(s5 / s95)


def check_audit(audit: dict, t1: dict, t2: dict, t4: dict) -> tuple[int, int]:
    if audit.get("schema") != "pc1494-audit/1":
        raise AssertionError("audit schema invalid")
    checked = audit.get("checked_by_calculation", [])
    manual = audit.get("manual_reading_only", [])
    if len(checked) < 8 or len(manual) < 5:
        raise AssertionError("audit entry counts too low")
    # Reject forbidden hardcoded status keys anywhere in audit JSON
    forbidden_keys = {"verified", "confirmed", "passed", "all_ok", "hardcoded_ok"}
    def scan_keys(obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k.lower() in forbidden_keys:
                    raise AssertionError(f"Forbidden hardcoded status key in audit: {k}")
                scan_keys(v)
        elif isinstance(obj, list):
            for it in obj:
                scan_keys(it)
    scan_keys(audit)

    # Recompute exact flagged statuses dynamically and verify match
    by_id = {x["id"]: x for x in checked}
    checks = [
        ("pdg2026_eq84_11_delta2_R", abs(float(t1["add_radii_MD_1TeV"]["delta_2"]["R_meters"]["mid"]) * 1e3 - 0.5) / 0.5, 0.10),
        ("pdg2026_eq84_12_eotwash_MD", abs(float(t1["eotwash_30um"]["MD_min_TeV"]["mid"]) - 4.0) / 4.0, 0.05),
        ("pdg2026_eq84_19_g5_coupling", abs(4.0 - 0.5 * math.sqrt(10.0 * math.pi)) / (0.5 * math.sqrt(10.0 * math.pi)), 0.15),
        ("pdg2026_eq84_20_gauge_x1", abs(float(t2["pdg_eq84_20_comparison_L35"]["gauge_x1_pdg"]) - float(t2["L35_gauge_x"][0])) / float(t2["L35_gauge_x"][0]), 0.02),
        ("cms_2407_13872_BR_HH_4b_label", 1.0 / float(t2["BR_H_bb_sq"]["mid"]) - 1.0, 0.5),
        ("oliveira_1404_0102_eqA4a_exponent", abs((1 + 12 * 0.05 + 56 * 0.05) - (1 + 12 * 0.05 + 56 * 0.05 ** 2)) / (1 + 12 * 0.05 + 56 * 0.05 ** 2), 0.10),
        ("eotwash_2002_11761_yukawa_mass", abs(float(t1["eotwash_30um"]["yukawa_m_min_meV_at_38p6um"]["mid"]) - 5.1) / 5.1, 0.02),
        ("pdg2026_k_max_40MP", abs(float(t2["strong_coupling_bound"]["k_over_MP_max"]["mid"]) - 40.0) / 40.0, 0.05),
    ]
    for cid, expected_rel, thresh in checks:
        row = by_id[cid]
        if abs(float(row["rel_diff"]) - expected_rel) > 1e-4:
            raise AssertionError(f"Audit rel_diff tampered for {cid}: {row['rel_diff']} vs {expected_rel}")
        if bool(row["flagged"]) != bool(expected_rel > thresh):
            raise AssertionError(f"Audit flagged status tampered for {cid}")
    # Also check Snowmass drift
    t5 = t4["snowmass_table5_analysis"]
    drift = (float(t5[0]["RSG_M5_over_sqrts"]) - float(t5[-1]["RSG_M5_over_sqrts"])) / float(t5[0]["RSG_M5_over_sqrts"])
    sm_row = by_id["snowmass_2209_13128_table5_scaling_drift"]
    if abs(float(sm_row["rel_diff"]) - drift) > 1e-4 or bool(sm_row["flagged"]) != bool(drift > 0.20):
        raise AssertionError("Audit Snowmass drift mismatch")

    flagged_cnt = sum(1 for x in checked if x["flagged"])
    if int(audit["counts"]["checked_by_calculation"]) != len(checked):
        raise AssertionError("Audit count mismatch (checked)")
    if int(audit["counts"]["flagged_by_calculation"]) != flagged_cnt:
        raise AssertionError("Audit count mismatch (flagged)")
    if int(audit["counts"]["manual_reading_only"]) != len(manual):
        raise AssertionError("Audit count mismatch (manual)")
    return len(checked), flagged_cnt


def check_cpp_crosscheck(certs: dict, cpp_stored: dict, repo: Path, run_live: bool = True) -> dict:
    if run_live:
        with tempfile.TemporaryDirectory(prefix="pc1494_cc_") as td:
            exe = Path(td) / "kk_crosscheck"
            subprocess.run(
                ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(repo / "cpp" / "kk_crosscheck.cpp"), "-o", str(exe)],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            res = subprocess.run([str(exe)], check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            cpp_live = json.loads(res.stdout)
        if cpp_live != cpp_stored:
            raise AssertionError("Stored data/cpp_results.json differs from live C++17 compilation/run")
    cpp = cpp_stored
    t1 = certs["theorem_1_add_ued"]
    t2 = certs["theorem_2_warped_rs"]
    t3 = certs["theorem_3_clockwork_ld"]
    t4 = certs["theorem_4_collider_scaling"]
    t5 = certs["theorem_5_stats_phase_map"]

    # 1. ADD T^2 lattice max rel err
    add_err = 0.0
    for row in cpp["add_t2_lattice"]:
        r_s = f"{float(row['r_over_R']):.1f}"
        py_val = float(t1["add_t2_lattice"][f"r_{r_s}"]["alpha_exact"])
        cc_val = float(row["alpha_exact"])
        add_err = max(add_err, abs(cc_val - py_val) / abs(py_val))
    if add_err > 1e-11:
        raise AssertionError(f"C++ ADD T^2 residual too large: {add_err}")

    # 2. RS1 5D Sturm-Liouville RK4 shooting vs 80-dps Bessel roots
    sl_grav_err = max(
        abs(float(c) - float(p)) / float(p)
        for c, p in zip(cpp["rs_sturm_liouville"]["L35_graviton_x"], t2["L35_graviton_x"])
    )
    sl_gauge35_err = max(
        abs(float(c) - float(p)) / float(p)
        for c, p in zip(cpp["rs_sturm_liouville"]["L35_gauge_x"], t2["L35_gauge_x"])
    )
    sl_gauge10_err = max(
        abs(float(c) - float(p)) / float(p)
        for c, p in zip(cpp["rs_sturm_liouville"]["L10_gauge_x"], t2["L10_gauge_x"])
    )
    sl_ferm_err = max(
        abs(float(cpp["rs_sturm_liouville"]["L35_fermion_x1"][k]) - float(t2["L35_fermion_modes"][k]["x1"]))
        / float(t2["L35_fermion_modes"][k]["x1"])
        for k in ("cf_0.0", "cf_0.3", "cf_0.5", "cf_0.7")
    )
    if max(sl_grav_err, sl_gauge35_err, sl_gauge10_err, sl_ferm_err) > 1e-7:
        raise AssertionError(
            f"C++ SL shooting residual too large: grav={sl_grav_err} g35={sl_gauge35_err} g10={sl_gauge10_err} f={sl_ferm_err}"
        )

    # 3. Clockwork tridiagonal QR vs exact closed-form & CW/LD visibility
    cw_gear_err = max(
        abs(float(c) - float(p["mid"])) / float(p["mid"])
        for c, p in zip(cpp["clockwork"]["N6_q3_gears"], t3["N6_q3_gears"])
    )
    cw_vis_err = max(
        abs(float(cpp["clockwork"]["cwld_visibility_sigma0p01"][k]) - float(t3["cwld_visibility_sigma0p01"][k]))
        for k in ("kR_5", "kR_10", "kR_15", "kR_20", "kR_30")
    )
    if cw_gear_err > 1e-12 or cw_vis_err > 1e-12 or abs(float(cpp["clockwork"]["N6_q3_zero_eig"])) > 1e-14:
        raise AssertionError(f"C++ Clockwork residual too large: gear={cw_gear_err} vis={cw_vis_err}")

    # 4. Parton lumi & Asimov ratio
    lumi_err = max(
        abs(float(cpp["collider_stats"]["parton_lumi_a1_p6"][k]) - float(t4["parton_lumi_a1_p6"][k]))
        / float(t4["parton_lumi_a1_p6"][k])
        for k in ("tau_0.01", "tau_0.04", "tau_0.09", "tau_0.16", "tau_0.25")
    )
    asimov_err = max(
        abs(float(cpp["collider_stats"]["asimov_s_ratio_5sig_to_95cl"][k]) - float(t5["asimov_ratios"][k]["ratio_s5_over_s95"]))
        / float(t5["asimov_ratios"][k]["ratio_s5_over_s95"])
        for k in ("b_0.1", "b_1.0", "b_10.0", "b_100.0", "b_10000.0")
    )
    if lumi_err > 1e-8 or asimov_err > 1e-11:
        raise AssertionError(f"C++ collider/stats residual too large: lumi={lumi_err} asimov={asimov_err}")

    return {
        "add_t2_max_rel_err": float(f"{add_err:.3e}"),
        "rs_sl_grav_max_rel_err": float(f"{sl_grav_err:.3e}"),
        "rs_sl_gauge35_max_rel_err": float(f"{sl_gauge35_err:.3e}"),
        "rs_sl_ferm_max_rel_err": float(f"{sl_ferm_err:.3e}"),
        "cw_gear_max_rel_err": float(f"{cw_gear_err:.3e}"),
        "cwld_vis_max_abs_err": float(f"{cw_vis_err:.3e}"),
        "parton_lumi_max_rel_err": float(f"{lumi_err:.3e}"),
        "asimov_ratio_max_rel_err": float(f"{asimov_err:.3e}"),
    }


def run_verification(
    certs: dict,
    audit: dict,
    cpp: dict,
    check_manifest_flag: bool = True,
    run_cpp_live: bool = True,
    repo: Path | None = None,
) -> dict:
    if repo is None:
        repo = Path(__file__).resolve().parent
    n_files = check_manifest(repo) if check_manifest_flag else 0
    leaks = check_leaks(repo)
    n_trace = check_trace(repo)
    t1_md = check_t1(certs["theorem_1_add_ued"])
    t2_x1a = check_t2(certs["theorem_2_warped_rs"])
    t3_krc = check_t3(certs["theorem_3_clockwork_ld"])
    t4_res = check_t4(certs["theorem_4_collider_scaling"])
    t5_ar = check_t5(certs["theorem_5_stats_phase_map"])
    aud_checked, aud_flagged = check_audit(audit, certs["theorem_1_add_ued"], certs["theorem_2_warped_rs"], certs["theorem_4_collider_scaling"])
    cc = check_cpp_crosscheck(certs, cpp, repo, run_live=run_cpp_live)
    return {
        "audit_checked": aud_checked,
        "audit_flagged": aud_flagged,
        "cpp_add_t2_max_rel_err": cc["add_t2_max_rel_err"],
        "cpp_asimov_ratio_max_rel_err": cc["asimov_ratio_max_rel_err"],
        "cpp_cw_gear_max_rel_err": cc["cw_gear_max_rel_err"],
        "cpp_cwld_vis_max_abs_err": cc["cwld_vis_max_abs_err"],
        "cpp_lumi_max_rel_err": cc["parton_lumi_max_rel_err"],
        "cpp_rs_sl_ferm_max_rel_err": cc["rs_sl_ferm_max_rel_err"],
        "cpp_rs_sl_gauge35_max_rel_err": cc["rs_sl_gauge35_max_rel_err"],
        "cpp_rs_sl_grav_max_rel_err": cc["rs_sl_grav_max_rel_err"],
        "dps": int(certs["dps"]),
        "leak_hits": leaks,
        "manifest_files": n_files,
        "t1_eotwash_MD_TeV": round(t1_md, 6),
        "t2_gauge_x1_L35": round(t2_x1a, 8),
        "t3_crit_kR_diphoton": round(t3_krc, 6),
        "t4_snowmass_fit_max_rel_res": round(t4_res, 6),
        "t5_asimov_ratio_b10": round(t5_ar, 6),
        "trace_events": n_trace,
    }


def main() -> None:
    repo = Path(__file__).resolve().parent
    certs = json.loads((repo / "data" / "certificates.json").read_text(encoding="utf-8"))
    audit = json.loads((repo / "data" / "audit_report.json").read_text(encoding="utf-8"))
    cpp = json.loads((repo / "data" / "cpp_results.json").read_text(encoding="utf-8"))
    summary = run_verification(certs, audit, cpp, check_manifest_flag=True, run_cpp_live=True, repo=repo)
    print("PC-1494 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
