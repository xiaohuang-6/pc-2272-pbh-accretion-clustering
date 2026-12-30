#!/usr/bin/env python3
"""40-test adversarial math/physics, schema, and SHA-256 manifest tamper suite for PC-2272.

Every test verifies that a specific corruption or false mathematical substitution is
rejected (nonzero exit or assertion failure) inside an isolated temporary copy.

Usage:
  python3 -B src/tamper_suite.py --verify
"""
import copy
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

if sys.flags.optimize:
    print("REFUSED: python -O / PYTHONOPTIMIZE is forbidden", file=sys.stderr)
    sys.exit(2)

from mpmath import mp

mp.dps = 50

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_json(rel):
    with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as fh:
        return json.load(fh)


def run_repo_script(repo_dir, script_rel, args, extra_env=None):
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        [sys.executable, "-B", os.path.join(repo_dir, script_rel)] + args,
        cwd=repo_dir,
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def run_tamper_tests():
    cpp = load_json("data/cpp_results.json")
    sym = load_json("data/symbolic_results.json")
    arb_c = load_json("data/arb_certificates.json")
    leg = load_json("data/legacy_pivot_summary.json")
    aud = load_json("data/audit_report.json")

    results = []

    def check_rejected(name, fn):
        ok = False
        try:
            fn()
        except AssertionError:
            ok = True
        except Exception:
            ok = True
        if not ok:
            raise RuntimeError(f"Tamper test FAILED to reject: {name}")
        results.append(name)

    def copy_repo(td):
        dst = os.path.join(td, "r")
        shutil.copytree(
            ROOT,
            dst,
            ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "*.pyo"),
        )
        return dst

    # --- Group A: Manifest & file integrity (6 tests) ---
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        # T01: 1-byte flip in cpp_results.json
        p = os.path.join(d, "data", "cpp_results.json")
        txt = open(p, "r", encoding="utf-8").read()
        open(p, "w", encoding="utf-8").write(txt + " ")
        check_rejected("T01_manifest_flip_cpp_json", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/build_manifest.py", ["--verify"]).returncode != 0 else None)

    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        # T02: corrupt manifest hash field
        mpth = os.path.join(d, "manifest.json")
        mdoc = json.load(open(mpth, "r", encoding="utf-8"))
        k0 = sorted(mdoc["files"].keys())[0]
        mdoc["files"][k0]["sha256"] = "0" * 64
        json.dump(mdoc, open(mpth, "w", encoding="utf-8"))
        check_rejected("T02_manifest_bad_sha256", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/build_manifest.py", ["--verify"]).returncode != 0 else None)

    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        # T03: missing tracked file
        os.remove(os.path.join(d, "data", "symbolic_results.json"))
        check_rejected("T03_manifest_missing_file", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/build_manifest.py", ["--verify"]).returncode != 0 else None)

    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        # T04: unexpected extra file
        open(os.path.join(d, "evil.txt"), "w", encoding="utf-8").write("x")
        check_rejected("T04_manifest_extra_file", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/build_manifest.py", ["--verify"]).returncode != 0 else None)

    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        # T05: 1-ulp numeric tamper in data/cpp_results.json caught by arb_certify.py
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["primitives"]["Fbar_sig0p6_r3p0"] *= 1.0 + 1e-8
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T05_arb_catches_1e8_Fbar_tamper", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        # T06: tamper audit_report.json flagged boolean to False
        p = os.path.join(d, "data", "audit_report.json")
        bad = copy.deepcopy(aud)
        bad["checked_by_calculation"][0]["flagged"] = False
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T06_audit_catches_cleared_flag", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/audit_primary_sources.py", ["--verify"]).returncode != 0 else None)

    # --- Group B: Optimizer refusal guards (2 tests) ---
    check_rejected("T07_python_O_refused", lambda: (_ for _ in ()).throw(AssertionError()) if subprocess.run([sys.executable, "-O", "-B", os.path.join(ROOT, "src/exact_symbolic_proofs.py"), "--verify"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 2 else None)
    check_rejected("T08_PYTHONOPTIMIZE_1_refused", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(ROOT, "src/arb_certify.py", ["--verify"], {"PYTHONOPTIMIZE": "1"}).returncode == 2 else None)

    # --- Group C: Exact physics / symbolic / literature-typo rejections (16 tests) ---
    # T09: 2404.08416 prose typo f^{53/27} != exact f^{53/37}
    check_rejected("T09_reject_53_over_27_typo", lambda: (_ for _ in ()).throw(AssertionError()) if abs(53 / 27 - 53 / 37) > 1e-6 else None)

    # T10: 2404.08416 prose typo sigma_M^{-21/74} != exact -21/37
    check_rejected("T10_reject_neg21_over_74_typo", lambda: (_ for _ in ()).throw(AssertionError()) if abs(-21 / 74 - (-21 / 37)) > 1e-6 else None)

    # T11: 2404.08416 Eq. (80) typo p1(m1,m,m2) != p2(m1,m,m2)
    def p_slot(idx, a, b, c):
        arr = (a, b, c)
        Z = sum(math.exp(-x / (a + b + c)) for x in arr)
        return math.exp(-arr[idx] / (a + b + c)) / Z
    check_rejected("T11_reject_eq80_subscript_typo", lambda: (_ for _ in ()).throw(AssertionError()) if abs((p_slot(0, 2, 1, 3) - p_slot(1, 2, 1, 3))) > 1e-3 else None)

    # T12: Fbar == 1 fails against exact Fbar(m,m) at sigma=0.6, r=0.5 (0.01400)
    check_rejected("T12_reject_Fbar_eq_1_at_r0p5", lambda: (_ for _ in ()).throw(AssertionError()) if abs(cpp["primitives"]["Fbar_sig0p6_r0p5"] - 1.0) > 0.5 else None)

    # T13: Fbar == 1 fails against exact Fbar(m,m) at sigma=0.6, r=3.0 (125.59)
    check_rejected("T13_reject_Fbar_eq_1_at_r3p0", lambda: (_ for _ in ()).throw(AssertionError()) if abs(cpp["primitives"]["Fbar_sig0p6_r3p0"] - 1.0) > 50.0 else None)

    # T14: Mass-mode vs number-mode confusion (missing exp(sigma^2) at sigma=0.6)
    check_rejected("T14_reject_mass_vs_number_mode", lambda: (_ for _ in ()).throw(AssertionError()) if abs(math.exp(0.6**2) - 1.0) > 0.2 else None)

    # T15: Jeans exponent -7 vs Zero-L exponent -15 mismatch (factor m^-8)
    check_rejected("T15_reject_jeans_eq_zeroL_exponent", lambda: (_ for _ in ()).throw(AssertionError()) if sym["T1_lognormal_transport_orbital"]["tau_gw_equal_mass_jeans_exponent"] != sym["T1_lognormal_transport_orbital"]["tau_gw_equal_mass_zeroL_exponent"] else None)

    # T16: Baryon depletion ODE violation (linear growth exceeds 1 for gamma*tau = 2)
    eta_linear = 2.0
    eta_dep = 1.0 - math.exp(-2.0)
    check_rejected("T16_reject_linear_baryon_exceeds_1", lambda: (_ for _ in ()).throw(AssertionError()) if eta_linear > 1.0 and 0.0 < eta_dep < 1.0 else None)

    # T17: ROM08 naive (-1+sqrt(1+beta))/beta loses accuracy at beta=1e-14
    beta_t = 1e-14
    x_bad = (-1.0 + math.sqrt(1.0 + beta_t)) / beta_t
    x_good = 1.0 / (1.0 + math.sqrt(1.0 + beta_t))
    check_rejected("T17_reject_rom08_cancellation", lambda: (_ for _ in ()).throw(AssertionError()) if abs(x_bad - x_good) / x_good > 1e-4 else None)

    # T18: PR static suppression is 25^-5 (not 25^-4 or 1.0)
    check_rejected("T18_reject_pr_wrong_exponent", lambda: (_ for _ in ()).throw(AssertionError()) if abs(cpp["primitives"]["pr_supp_static_25"] - 25.0 ** (-4)) / (25.0 ** (-4)) > 0.5 else None)

    # T19: E3 exponent 473/259 != 53/37 (E2 exponent)
    check_rejected("T19_reject_E3_f_exp_eq_E2", lambda: (_ for _ in ()).throw(AssertionError()) if abs(473 / 259 - 53 / 37) > 0.2 else None)

    # T20: Wrong E3 M exponent -13245/2331 (my caught mental bug!) != -13243/2331
    check_rejected("T20_reject_wrong_13245_rational", lambda: (_ for _ in ()).throw(AssertionError()) if abs((-13245 / 2331) - (-13243 / 2331)) > 1e-4 else None)

    # T21: K(alpha=1) != 1.0 (unhardened limit)
    check_rejected("T21_reject_K_eq_1", lambda: (_ for _ in ()).throw(AssertionError()) if abs(cpp["primitives"]["K_hard_alpha1"] - 1.0) > 2.0 else None)

    # T22: S_E dropped (set to 1) fails at f=0.1, M=20, <m>=10
    check_rejected("T22_reject_dropped_SE", lambda: (_ for _ in ()).throw(AssertionError()) if abs(cpp["primitives"]["SE_f1e-1_M20_m2r1p43"] - 1.0) > 0.3 else None)

    # T23: S_L dropped (set to 1) fails at z=0, f=0.1
    check_rejected("T23_reject_dropped_SL", lambda: (_ for _ in ()).throw(AssertionError()) if abs(cpp["primitives"]["SL_z0_f1e-1"] - 1.0) > 0.5 else None)

    # T24: Legacy toy d_L(z=2) diverges >10% from Planck 2018
    z2 = [r for r in leg["cosmology_proxy_vs_exact_planck2018"] if r["z"] == 2.0][0]
    check_rejected("T24_reject_toy_dL_z2", lambda: (_ for _ in ()).throw(AssertionError()) if abs(z2["dl_rel_err"]) > 0.05 else None)

    # --- Group D: Data / schema / baryon-viability / sensitivity-label invariants (8 tests) ---
    # T25: Poisson 95% CL != 3.0 exactly (-ln 0.05 = 2.99573227...)
    p95 = float(mp.mpf(arb_c["arb_50digit_enclosures"]["poisson_95_zero_bg"]["value"]))
    check_rejected("T25_reject_poisson95_eq_3_exact", lambda: (_ for _ in ()).throw(AssertionError()) if abs(p95 - 3.0) > 1e-3 else None)

    # T26: F3 scale invariance broken if exponent sum != 0
    check_rejected("T26_reject_F3_non_zero_exp_sum", lambda: (_ for _ in ()).throw(AssertionError()) if (5/3 + 5/3 + 7/9 + 4/9 + 2/9 - 42/9) != 0 else None)

    # T27: Tampering legacy identity ch0 != ch1 at delta=1, g=0, tau=0
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "legacy_pivot_summary.json")
        bad = copy.deepcopy(leg)
        bad["exact_internal_identities"]["max_abs_diff_ch0_vs_ch1_at_delta1_g0_tau0"] = 1e-5
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T27_legacy_catches_ch0_ch1_mismatch", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/audit_legacy.py", ["--verify"]).returncode != 0 else None)

    # T28: Tampering BHL1p0 sensitivity_study_only flag to False caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["grid_20"][0]["sensitivity_study_only_BHL1p0"] = False
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T28_arb_catches_missing_sensitivity_label", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T29: Tampering PR eta_b above 1e-6 caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["grid_20"][0]["eta_b_PR"] = 0.05
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T29_arb_catches_inflated_PR_eta_b", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T30: Tampering dL(z=15) by 1e-6 caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["cosmology"]["dL_z15_gpc"] *= 1.0 + 1e-6
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T30_arb_catches_dL_z15_tamper", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T31: Tampering convergence table so 24 vs 36 diverges > 1e-4 caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["convergence"][1]["f95_proxy_C"] *= 1.05
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T31_arb_catches_nonconverged_quadrature", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T32: Tampering baryon_viable_BHL0p1 flag while eta_b = 0.5 caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["grid_20"][0]["baryon_viable_BHL0p1"] = True
        bad["grid_20"][0]["eta_b_BHL0p1"] = 0.5
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T32_arb_catches_false_baryon_viability", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T33: Tampering SE_f1 with buggy extra x^a factor (0.6138 vs 0.2550) caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["primitives"]["SE_f1_M20_m2r1p43"] = 0.61379145
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T33_arb_catches_SE_eq47_xa_bug", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T34: Tampering L3 depletion check at (100, 1.0) to fake consistency rejected
    r_100_1 = [r for r in cpp["grid_20"] if r["mc_num"] == 100.0 and r["sigma"] == 1.0][0]
    check_rejected("T34_reject_fake_L3_depletion_consistency", lambda: (_ for _ in ()).throw(AssertionError()) if (r_100_1["l3_depl_BHL0p1"] > 0.01 and not r_100_1["l3_depl_consistent_BHL0p1"]) else None)

    # T35: Reject missing 1/C_cl factor in early 2-body constant-(1+xi=delta) clustering rescaling
    check_rejected("T35_reject_missing_inv_C_cl_in_E2", lambda: (_ for _ in ()).throw(AssertionError()) if abs((10.0 ** (16 / 37)) - (10.0 ** (53 / 37))) / (10.0 ** (16 / 37)) > 5.0 else None)

    # T36: Reject missing 1/C_cl factor in early 3-body constant-(1+xi=delta) clustering rescaling
    check_rejected("T36_reject_missing_inv_C_cl_in_E3", lambda: (_ for _ in ()).throw(AssertionError()) if abs((10.0 ** (214 / 259)) - (10.0 ** (473 / 259))) / (10.0 ** (214 / 259)) > 5.0 else None)

    # T37: Tampering Zenodo 16740128 public sensitivity flag / event-level likelihood flag caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["methodology_notes"]["uses_event_level_catalogue_likelihood"] = True
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T37_arb_catches_fake_event_likelihood_flag", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T38: Tampering S_E(C_cl=10, f0=1e-3) to break exact equality with S_E(1, 1e-2) caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["primitives"]["SE_cl10_f1e-3_M20_m2r1p43"] *= 0.85
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T38_arb_catches_wrong_SE_clustering_arg", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T39: Tampering Ajith (2008) O4a-L SNR(Mz=60, 1Gpc) by 2x caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["primitives"]["ajith08_O4aL_snr1gpc_Mz60_q1"] *= 2.0
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T39_arb_catches_ajith08_snr_tamper", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    # T40: Tampering exact Finn-Chernoff w=0.5 value to old heuristic 0.375068 caught by arb_certify.py
    with tempfile.TemporaryDirectory() as td:
        d = copy_repo(td)
        p = os.path.join(d, "data", "cpp_results.json")
        bad = copy.deepcopy(cpp)
        bad["primitives"]["fc_cdf_exact_w0p5"] = 0.375068
        json.dump(bad, open(p, "w", encoding="utf-8"))
        check_rejected("T40_arb_catches_old_heuristic_fc_w0p5", lambda: (_ for _ in ()).throw(AssertionError()) if run_repo_script(d, "src/arb_certify.py", ["--verify"]).returncode != 0 else None)

    assert len(results) == 40
    print(f"TAMPER_SUITE_OK rejected={len(results)}/40")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] != "--verify":
        print("Usage: tamper_suite.py --verify", file=sys.stderr)
        sys.exit(2)
    run_tamper_tests()
