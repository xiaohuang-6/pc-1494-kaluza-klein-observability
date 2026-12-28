#!/usr/bin/env python3
"""24 adversarial tamper tests for PC-1494 verify.py (all must be rejected)."""
from __future__ import annotations

if not __debug__:
    raise SystemExit("Optimized Python (-O / -OO) is refused")

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent


def _run_verify(workdir: Path, extra_args: list[str] | None = None, env_over: dict | None = None) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("PYTHONOPTIMIZE", None)
    if env_over:
        env.update(env_over)
    cmd = [sys.executable, "-B"] + (extra_args or []) + [str(workdir / "verify.py")]
    return subprocess.run(cmd, cwd=str(workdir), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def _copy_repo(dst: Path) -> None:
    shutil.copytree(REPO, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))


def _edit_json(path: Path, fn) -> None:
    d = json.loads(path.read_text(encoding="utf-8"))
    fn(d)
    path.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main() -> None:
    # Each entry: (name, mutator_fn, use_manifest_check)
    tests = []

    def add_cert(name, fn):
        tests.append((name, lambda w: _edit_json(w / "data/certificates.json", fn), False))

    def add_audit(name, fn):
        tests.append((name, lambda w: _edit_json(w / "data/audit_report.json", fn), False))

    def add_cpp(name, fn):
        tests.append((name, lambda w: _edit_json(w / "data/cpp_results.json", fn), False))

    def add_fs(name, fn):
        tests.append((name, fn, True))

    # 1-4: Theorem 1 tampers
    add_cert("01_t1_r_delta2_shift", lambda d: d["theorem_1_add_ued"]["add_radii_MD_1TeV"]["delta_2"]["R_meters"].__setitem__("mid", "0.00050"))
    add_cert("02_t1_eotwash_md_shift", lambda d: d["theorem_1_add_ued"]["eotwash_30um"]["MD_min_TeV"].__setitem__("mid", "4.5"))
    add_cert("03_t1_arb_rad_bloated", lambda d: d["theorem_1_add_ued"]["eotwash_30um"]["yukawa_m_min_meV_at_38p6um"].__setitem__("rad", "1e-5"))
    add_cert("04_t1_iv_not_containing_mid", lambda d: d["theorem_1_add_ued"]["add_radii_MD_1TeV"]["delta_2"]["MD_over_MbarD_iv"].__setitem__("lo", "2.6"))

    # 5-8: Theorem 2 tampers
    add_cert("05_t2_spin2_A_poly_typo", lambda d: d["theorem_2_warped_rs"]["sympy_checks"]["spin2_widths"].__setitem__("ZZ_A_exact", "56*r + 12*r + 1"))
    add_cert("06_t2_fermion_poly_sign", lambda d: d["theorem_2_warped_rs"]["sympy_checks"]["spin2_widths"].__setitem__("ffbar_Dirac_poly_exact", "1 - 8*r/3"))
    add_cert("07_t2_graviton_bessel_root", lambda d: d["theorem_2_warped_rs"]["L35_graviton_x"].__setitem__(0, "3.831706"))
    add_cert("08_t2_kmax_wrong", lambda d: d["theorem_2_warped_rs"]["strong_coupling_bound"]["k_over_MP_max"].__setitem__("mid", "40.0"))

    # 9-11: Theorem 3 tampers
    add_cert("09_t3_cw_gear_shift", lambda d: d["theorem_3_clockwork_ld"]["N6_q3_gears"][0].__setitem__("mid", "2.1"))
    add_cert("10_t3_fwhm_vis_shift", lambda d: d["theorem_3_clockwork_ld"].__setitem__("two_gaussian_vis_at_FWHM", "0.5"))
    add_cert("11_t3_crit_kR_shift", lambda d: d["theorem_3_clockwork_ld"].__setitem__("crit_kR_mode23_sigma0p01_diphoton", "15.0"))

    # 12-13: Theorem 4 tampers
    add_cert("12_t4_lumi_shift", lambda d: d["theorem_4_collider_scaling"]["parton_lumi_a1_p6"].__setitem__("tau_0.04", "1.0"))
    add_cert("13_t4_dim8_gain_shift", lambda d: d["theorem_4_collider_scaling"]["eft_lumi_gain_hllhc_over_run2"]["dim8_pure_3000_over_138"].__setitem__("mid", "2.0"))

    # 14-15: Theorem 5 tampers
    add_cert("14_t5_dark_dim_m5_shift", lambda d: d["theorem_5_stats_phase_map"]["dark_dimension"]["lambda_1e-2"]["M5_species_GeV"].__setitem__("mid", "1e11"))
    add_cert("15_t5_asimov_b10_shift", lambda d: d["theorem_5_stats_phase_map"]["asimov_ratios"]["b_10.0"].__setitem__("s_5sigma", "12.0"))

    # 16-18: Dynamic audit tampers (including fake verified:true injection)
    add_audit("16_audit_inject_verified_bool", lambda d: d["checked_by_calculation"][0].__setitem__("verified", True))
    add_audit("17_audit_flip_flagged_bool", lambda d: d["checked_by_calculation"][2].__setitem__("flagged", False))
    add_audit("18_audit_tamper_reldiff", lambda d: d["checked_by_calculation"][4].__setitem__("rel_diff", 0.01))

    # 19-20: C++ results tampers
    add_cpp("19_cpp_add_t2_shift", lambda d: d["add_t2_lattice"][0].__setitem__("alpha_exact", "1.0e+02"))
    add_cpp("20_cpp_sl_gauge_shift", lambda d: d["rs_sturm_liouville"]["L35_gauge_x"].__setitem__(0, "2.356"))

    # 21-22: Manifest / FS tampers
    add_fs("21_manifest_sha256_tamper", lambda w: (w / "proof.md").write_text((w / "proof.md").read_text(encoding="utf-8") + "\n<!-- tampered -->\n", encoding="utf-8"))
    add_fs("22_untracked_extra_file", lambda w: (w / "data/rogue.txt").write_text("rogue\n", encoding="utf-8"))
    add_fs("23_trace_schema_tamper", lambda w: (w / "trace/events.jsonl").write_text('{"schema":"bad"}\n', encoding="utf-8"))

    # 24: PYTHONOPTIMIZE=1 + -O refusal via verify.py and verify.sh
    passed = 0
    with tempfile.TemporaryDirectory(prefix="pc1494_tamper_") as base_tmp:
        base = Path(base_tmp)
        for name, mut, use_manifest in tests:
            wd = base / name
            _copy_repo(wd)
            mut(wd)
            if use_manifest:
                proc = _run_verify(wd)
            else:
                # Invoke run_verification with check_manifest_flag=False and run_cpp_live=False
                # so the math/audit/residual validator itself MUST reject the tamper!
                code = (
                    "import json, sys; from pathlib import Path; sys.path.insert(0, '.'); import verify as V; "
                    "c=json.loads(Path('data/certificates.json').read_text()); "
                    "a=json.loads(Path('data/audit_report.json').read_text()); "
                    "p=json.loads(Path('data/cpp_results.json').read_text()); "
                    "V.run_verification(c, a, p, check_manifest_flag=False, run_cpp_live=False, repo=Path('.'))"
                )
                proc = subprocess.run([sys.executable, "-B", "-c", code], cwd=str(wd), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if proc.returncode == 0:
                raise SystemExit(f"TAMPER TEST FAILED (unexpectedly accepted): {name}")
            passed += 1
            print(f"  REJECTED {name} (rc={proc.returncode})")

        # Test 24: python3 -O refusal
        wd24 = base / "24_python_O_refused"
        _copy_repo(wd24)
        p_o = _run_verify(wd24, extra_args=["-O"])
        p_opt = _run_verify(wd24, env_over={"PYTHONOPTIMIZE": "1"})
        p_sh = subprocess.run(["bash", "verify.sh"], cwd=str(wd24), env={**os.environ, "PYTHONOPTIMIZE": "1"}, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if p_o.returncode == 0 or p_opt.returncode == 0 or p_sh.returncode == 0:
            raise SystemExit(f"TAMPER TEST FAILED: optimized Python not refused (rc={p_o.returncode},{p_opt.returncode},{p_sh.returncode})")
        passed += 1
        print(f"  REJECTED 24_python_O_and_PYTHONOPTIMIZE (rc={p_o.returncode},{p_opt.returncode},{p_sh.returncode})")

    print(f"TAMPER_TESTS_PASSED={passed}/{len(tests) + 1}")


if __name__ == "__main__":
    main()
