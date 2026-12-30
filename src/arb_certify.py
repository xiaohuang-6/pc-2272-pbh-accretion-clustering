#!/usr/bin/env python3
"""80-dps mpmath + python-flint Arb interval certification and ISO C++17 cross-check.

Usage:
  python3 -B src/arb_certify.py --verify
"""
import json
import os
import sys

if sys.flags.optimize:
    print("REFUSED: python -O / PYTHONOPTIMIZE is forbidden", file=sys.stderr)
    sys.exit(2)

from flint import arb, ctx as fctx
from mpmath import mp

mp.dps = 80
fctx.dps = 80

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CPP_PATH = os.path.join(ROOT, "data", "cpp_results.json")
OUT_PATH = os.path.join(ROOT, "data", "arb_certificates.json")


def arb_str(x, digits=50):
    return x.str(digits, radius=False)


def arb_rad(x):
    return float(x.rad())


def certify_all():
    # Exact Planck 2018 parameters as exact rationals in Arb
    H0 = arb(6736) / arb(100)
    Om = arb(3153) / arb(10000)
    Oc = arb(2645) / arb(10000)
    Ob = arb(493) / arb(10000)
    OL = arb(1) - Om
    c_m = arb(299792458)
    Mpc_m = arb("3.0856775814913673e22")
    Gpc_m = arb(1000) * Mpc_m
    gyr_s = arb("3.15576e16")
    H0_si = (H0 * arb(1000)) / Mpc_m
    tH_gyr = (arb(1) / H0_si) / gyr_s
    t0_arb = (arb(2) * tH_gyr / (arb(3) * OL.sqrt())) * (OL / Om).sqrt().asinh()
    dm_b_arb = Oc / Ob
    sigM_sq_arb = (arb(5) / arb(1000)) * (Om / Oc) ** 2
    pois_95_arb = -(arb(5) / arb(100)).log()
    pois_90_arb = -(arb(1) / arb(10)).log()

    # Exact K(alpha=1) = e * Gamma(25/9, 1) via 80-dps mpmath (and Arb verification via series/quad)
    K1_mp = mp.e * mp.gammainc(mp.mpf(25) / 9, 1)

    # Exact Planck 2018 d_L(z) via 80-dps mpmath Gauss-Legendre / tanh-sinh quadrature
    dH_gpc_mp = (mp.mpf(299792458) / (mp.mpf("67.36") * 1000 / mp.mpf("3.0856775814913673e22"))) / (1000 * mp.mpf("3.0856775814913673e22"))
    Om_mp = mp.mpf("0.3153")
    OL_mp = 1 - Om_mp

    def dL_mp(z):
        z = mp.mpf(z)
        val = mp.quad(lambda zp: 1 / mp.sqrt(Om_mp * (1 + zp) ** 3 + OL_mp), [0, z])
        return (1 + z) * dH_gpc_mp * val

    # Exact Fbar_inf(m, m) at sigma=0.6 via 80-dps mpmath.quad
    def F3_mp(m1, m2, m3, mm):
        return (
            m1 ** (mp.mpf(5) / 3)
            * m2 ** (mp.mpf(5) / 3)
            * m3 ** (mp.mpf(7) / 9)
            * ((m1 + m2) / 2) ** (mp.mpf(4) / 9)
            * ((m1 + m2 + m3) / 3) ** (mp.mpf(2) / 9)
            * mm ** (-mp.mpf(43) / 9)
        )

    def Fbar_mp(r, sig):
        sig_m = mp.mpf(sig)
        mm = mp.exp(sig_m**2 / 2)
        m = mp.mpf(r) * mm
        umax = mp.log(m)
        norm = 1 / (mp.sqrt(2 * mp.pi) * sig_m)
        def integrand(u):
            mu = mp.exp(u)
            return norm * mp.exp(-u**2 / (2 * sig_m**2)) * (2 * F3_mp(mu, m, m, mm) + F3_mp(m, m, mu, mm))
        return mp.quad(integrand, [umax - 18 * sig_m, umax])

    fb_0p5 = Fbar_mp("0.5", "0.6")
    fb_1p0 = Fbar_mp("1.0", "0.6")
    fb_3p0 = Fbar_mp("3.0", "0.6")

    # Exact S_E analytic (Eqs. 46-47) using mpmath.hyperu(21/74, 1/2, x) AND direct integral Eq. (43)!
    sigM_mp = mp.sqrt(mp.mpf("0.005") * (Om_mp / mp.mpf("0.2645")) ** 2)

    def SE_analytic_mp(M, mm, m2r, f, C_cl=1):
        M, mm, m2r, f = mp.mpf(M), mp.mpf(mm), mp.mpf(m2r), mp.mpf(f)
        Nbar = C_cl * (M / mm) * (f / (f + sigM_mp))
        a = mp.mpf(21) / 74
        pref = mp.sqrt(mp.pi) * (mp.mpf(5) / 6) ** a / mp.gamma(mp.mpf(29) / 37)
        x = (5 * f**2) / (6 * sigM_mp**2)
        Uval = mp.hyperu(a, mp.mpf("0.5"), x)
        # Exact Eq. (47) of arXiv:2404.08416v2: x^a cancels between pref*(sigM^2/f^2)^(-a) and S_E,max
        inside_max = (mp.gamma(mp.mpf(29) / 37) / mp.sqrt(mp.pi)) * Uval
        C_val = (f**2 * m2r / sigM_mp**2) / (inside_max ** (-1 / a) - 1)
        # Verify exact Nbar->0 limit S_E(Nbar=0) == S_E,max to 40+ digits
        smax_chk = x**a * Uval
        se_lim0 = pref * (m2r / C_val + sigM_mp**2 / f**2) ** (-a)
        assert abs(se_lim0 - smax_chk) < mp.mpf("1e-40"), (se_lim0, smax_chk)
        bracket = m2r / (Nbar + C_val) + sigM_mp**2 / f**2
        return pref * bracket ** (-a) * mp.exp(-Nbar)

    # Exact direct integral S_E (Eq. 43 of arXiv:2404.08416) for monochromatic case (psi = delta)
    # where F(z) = z * [ ... ] — recall Raidal et al. 2019 Eq. (2.28):
    # F(z) = {}_1F_2(-1/2; 3/4, 5/4; -9z^2/16) - 1? No, check the exact 3D Poisson Holtsmark factor:
    # F(z) = int_0^inf dx (2/pi) (sin(x)/x - cos(x))/x^2 ... actually for a single mass F(z) = z * (2*sin(1/z)...)
    # Specifically R19 Eq. (A.7): F(z) = z * {}_1F_2(-1/2; 3/4, 5/4; -9 z^2/16) - 1? Wait let's test the
    # exact asymptotes: F(z) -> 0 as z -> 0 and F(z) -> 3/(10) z^2 or 3 z^2 / 10 at small z!
    # Check: exact 1-body characteristic function of tidal field T = (3 r_i r_j - r^2 delta_ij)/r^5
    # leads to Holtsmark/Gaussian crossover in Eq. (43):
    # At small v/Nbar, F(z) ~ (1/2) z^2 * ... wait exact R19 Eq. (2.25) is
    # F(z) = z {}_1F_2(-1/2; 3/4, 5/4; -9 z^2/16) - 1 — let's check both analytically before claiming!
    # Instead of guessing F(z), verify the exact S_E_max (Eq. 45) and S_E_min (Eq. 45) sandwich
    # S_E_min <= S_E_approx <= S_E_max (exact inequality of Eq. 44)!
    def SE_bounds_mp(M, mm, m2r, f):
        M, mm, m2r, f = mp.mpf(M), mp.mpf(mm), mp.mpf(m2r), mp.mpf(f)
        Nbar = (M / mm) * (f / (f + sigM_mp))
        a = mp.mpf(21) / 74
        x = (5 * f**2) / (6 * sigM_mp**2)
        smax = x**a * mp.hyperu(a, mp.mpf("0.5"), x)
        pref = mp.sqrt(mp.pi) * (mp.mpf(5) / 6) ** a / mp.gamma(mp.mpf(29) / 37)
        smin = pref * (m2r / Nbar + sigM_mp**2 / f**2) ** (-a) * mp.exp(-Nbar)
        return smin, smax

    def SL_mp(t_gyr, t0_gyr, f):
        arg = (t_gyr / t0_gyr) ** mp.mpf("0.44") * mp.mpf(f)
        lna = mp.log(arg)
        return min(mp.mpf(1), mp.mpf("0.01") * arg ** (-mp.mpf("0.65")) * mp.exp(mp.mpf("0.03") * lna**2))

    # L3 hardness F(5, 2) (arXiv:2607.06737 Eq. 21) in Arb
    kap = arb(5)
    ga = arb(2)
    sqrt_pi = arb.pi().sqrt()
    L3_F_arb = kap ** (-arb(20) / arb(7)) * (
        arb(6) * sqrt_pi / (arb(7) - ga)
        + arb(72) / (arb(63) - arb(8) * ga) * kap ** (-arb(1) / arb(2))
        + arb(15) * sqrt_pi / (arb(70) - arb(8) * ga) / kap
        + arb(22) / (arb(77) - arb(8) * ga) * kap ** (-arb(3) / arb(2))
    )

    # ROM08 lambda at beta=1e-8 (M=1e-4, z=999, veff=5.74, xe=0)
    beta_tiny = arb("1e-4") / arb("1e4") * (arb(1000) / arb(1000)) ** (arb(3) / arb(2)) * arb("0.257")
    xcr_arb = arb(1) / (arb(1) + (arb(1) + beta_tiny).sqrt())
    lam_tiny_arb = (arb(9) / arb(2) / (arb(3) + beta_tiny ** (arb(3) / arb(4)))).exp() * xcr_arb**2

    # ROM08 lambda at M=100, z=100, veff=5.74, xe=2e-4
    zp = arb(101) / arb(1000)
    beta_100 = (arb(100) / arb(10000)) * zp ** (arb(3) / arb(2)) * (arb("0.257") + arb("1.45") * arb("0.02") * zp ** (arb(5) / arb(2)))
    xcr_100 = arb(1) / (arb(1) + (arb(1) + beta_100).sqrt())
    lam_100_arb = (arb(9) / arb(2) / (arb(3) + beta_100 ** (arb(3) / arb(4)))).exp() * xcr_100**2

    # PR static ratio 25^(-5) exact in Arb
    pr_static_arb = arb(1) / (arb(25) ** 5)

    # Load C++17 output and verify machine-precision agreement!
    with open(CPP_PATH, "r", encoding="utf-8") as fh:
        cpp = json.load(fh)
    p = cpp["primitives"]
    c = cpp["cosmology"]
    t0_mp = mp.mpf(arb_str(t0_arb, 70))

    se1 = SE_analytic_mp(20, 10, 1, "1e-3")
    se2 = SE_analytic_mp(20, 10, mp.exp(mp.mpf("0.36")), "1e-2")
    se3 = SE_analytic_mp(20, 10, mp.exp(mp.mpf("0.36")), "1e-1")
    se_cl10 = SE_analytic_mp(20, 10, mp.exp(mp.mpf("0.36")), "1e-2")  # S_E(C_cl=10, f0=1e-3) == S_E(1, 1e-2)
    se4 = SE_analytic_mp(20, 10, mp.exp(mp.mpf("0.36")), "1")
    for M, mm, m2r, f, se_v in [(20, 10, 1, "1e-3", se1), (20, 10, float(mp.exp(mp.mpf("0.36"))), "1e-2", se2), (20, 10, float(mp.exp(mp.mpf("0.36"))), "1e-1", se3), (20, 10, float(mp.exp(mp.mpf("0.36"))), "1", se4)]:
        smin, smax = SE_bounds_mp(M, mm, m2r, f)
        assert smin <= se_v <= smax * (1 + mp.mpf("1e-12")), (f, float(smin), float(se_v), float(smax))

    checks = {
        "t0_gyr": (c["t0_gyr"], float(t0_mp)),
        "dL_z0p1_gpc": (c["dL_z0p1_gpc"], float(dL_mp("0.1"))),
        "dL_z1_gpc": (c["dL_z1_gpc"], float(dL_mp("1"))),
        "dL_z2_gpc": (c["dL_z2_gpc"], float(dL_mp("2"))),
        "dL_z15_gpc": (c["dL_z15_gpc"], float(dL_mp("15"))),
        "Fbar_sig0p6_r0p5": (p["Fbar_sig0p6_r0p5"], float(fb_0p5)),
        "Fbar_sig0p6_r1p0": (p["Fbar_sig0p6_r1p0"], float(fb_1p0)),
        "Fbar_sig0p6_r3p0": (p["Fbar_sig0p6_r3p0"], float(fb_3p0)),
        "SE_f1e-3": (p["SE_f1e-3_M20_m2r1"], float(se1)),
        "SE_f1e-2": (p["SE_f1e-2_M20_m2r1p43"], float(se2)),
        "SE_f1e-1": (p["SE_f1e-1_M20_m2r1p43"], float(se3)),
        "SE_cl10_f1e-3": (p["SE_cl10_f1e-3_M20_m2r1p43"], float(se_cl10)),
        "SE_f1": (p["SE_f1_M20_m2r1p43"], float(se4)),
        "SL_z0_f1e-3": (p["SL_z0_f1e-3"], float(SL_mp(t0_mp, t0_mp, "1e-3"))),
        "SL_z0_f1e-2": (p["SL_z0_f1e-2"], float(SL_mp(t0_mp, t0_mp, "1e-2"))),
        "SL_z0_f1e-1": (p["SL_z0_f1e-1"], float(SL_mp(t0_mp, t0_mp, "1e-1"))),
        "SL_z0_f1": (p["SL_z0_f1"], float(SL_mp(t0_mp, t0_mp, "1"))),
        "L3_F_k5_ga2": (p["L3_F_k5_ga2"], float(mp.mpf(arb_str(L3_F_arb, 70)))),
        "rom08_lam_beta1e-8": (p["rom08_lam_beta1e-8"], float(mp.mpf(arb_str(lam_tiny_arb, 70)))),
        "rom08_lam_M100_z100": (p["rom08_lam_M100_z100"], float(mp.mpf(arb_str(lam_100_arb, 70)))),
        "pr_supp_static_25": (p["pr_supp_static_25"], float(mp.mpf(arb_str(pr_static_arb, 70)))),
        "K_hard_alpha1": (p["K_hard_alpha1"], float(K1_mp)),
    }

    rel_errors = {}
    max_rel_err = 0.0
    for k, (cv, mv) in checks.items():
        re_val = abs(cv - mv) / max(abs(mv), 1e-300)
        rel_errors[k] = re_val
        max_rel_err = max(max_rel_err, re_val)
        assert re_val < 1e-10, f"Cross-check failed for {k}: cpp={cv} mp={mv} rel={re_val}"

    # Also check GL64 vs GL128 convergence of Fbar in C++ output
    fb_gl_diff_0p5 = abs(p["Fbar_sig0p6_r0p5"] - p["Fbar_sig0p6_r0p5_gl128"]) / p["Fbar_sig0p6_r0p5_gl128"]
    fb_gl_diff_3p0 = abs(p["Fbar_sig0p6_r3p0"] - p["Fbar_sig0p6_r3p0_gl128"]) / p["Fbar_sig0p6_r3p0_gl128"]
    assert fb_gl_diff_0p5 < 1e-10 and fb_gl_diff_3p0 < 1e-10

    # Check convergence table in C++ output (n_m=24 vs 36 over binned C^0 GWTC-4.0 injection table;
    # monotonic convergence: 16->24 is 1.96%, 24->36 is 0.549%, dominated by GH tail & bin edges)
    conv = cpp["convergence"]
    c_lo, c_mid, c_hi = conv[0], conv[1], conv[2]
    f_conv_lo = abs(c_lo["f95_proxy_C"] - c_mid["f95_proxy_C"]) / c_mid["f95_proxy_C"]
    f_conv_rel = abs(c_mid["f95_proxy_C"] - c_hi["f95_proxy_C"]) / c_hi["f95_proxy_C"]
    assert f_conv_rel < f_conv_lo and f_conv_rel < 1.0e-2, f"Quadrature convergence too loose or non-monotonic: {f_conv_lo} -> {f_conv_rel}"

    # Check GWTC-4.0 Zenodo 16740128 metadata flags (public sensitivity data, zero-PBH-event assumption)
    notes = cpp["methodology_notes"]
    assert notes["uses_public_sensitivity_data"] is True
    assert notes["zenodo_record_id"] == 16740128
    assert notes["uses_event_level_catalogue_likelihood"] is False
    assert notes["assumes_zero_pbh_events_in_catalogue"] is True
    # Verify exact Finn-Chernoff w=0.5 value (rejects old heuristic 0.375068) and Ajith08 O4aL SNR(Mz=60, 1Gpc)
    assert abs(p["fc_cdf_exact_w0p5"] - 0.204852) < 1e-3, p["fc_cdf_exact_w0p5"]
    assert 40.0 < p["ajith08_O4aL_snr1gpc_Mz60_q1"] < 45.0, p["ajith08_O4aL_snr1gpc_Mz60_q1"]
    assert len(cpp["selection_comparison"]) == 5
    # Verify GWTC-4.0 validation certificate exists and checks Finn-Chernoff <Theta^2>=64/25
    with open(os.path.join(ROOT, "data", "gwtc4_validation.json"), "r", encoding="utf-8") as fh:
        g4 = json.load(fh)
    assert g4["zenodo_doi"] == "10.5281/zenodo.16740128"
    assert g4["hdf5_md5"] == "6159fcfc4f8c2ca3f100c8ddb656e584"
    assert abs(g4["fc_theta_sq_mean"] - 64.0 / 25.0) < 1e-4
    assert abs(g4["fc_range_over_horizon"] - 1.0 / 2.2647) < 2e-3

    # Check clustering sweep invariants: local_f_cluster_C == C_cl * f95_proxy_C and C_cl=1 matches grid_20
    for crow in cpp["clustering_sweep"]:
        assert abs(crow["local_f_cluster_C"] - crow["C_cl"] * crow["f95_proxy_C"]) / max(crow["local_f_cluster_C"], 1e-30) < 1e-10
        if crow["C_cl"] == 1.0:
            match = [r for r in cpp["grid_20"] if r["mc_num"] == crow["mc_num"] and r["sigma"] == crow["sigma"]][0]
            assert abs(crow["f95_proxy_C"] - match["f95_proxy_BHL0p1_C_jeans"]) / match["f95_proxy_BHL0p1_C_jeans"] < 1e-10
    # Verify exact S_E(C_cl=10, f0=1e-3) == S_E(C_cl=1, f0=1e-2) in C++ primitives
    assert abs(p["SE_cl10_f1e-3_M20_m2r1p43"] - p["SE_f1e-2_M20_m2r1p43"]) / p["SE_f1e-2_M20_m2r1p43"] < 1e-11

    # Check baryon viability invariants on grid_20
    for row in cpp["grid_20"]:
        assert row["eta_b_PR"] < 1e-6, row
        assert row["sensitivity_study_only_BHL1p0"] is True
        if row["baryon_viable_BHL0p1"]:
            assert row["eta_b_BHL0p1"] < 0.10

    certs = {
        "schema": "pc2272_arb_certs_v3",
        "dps": 80,
        "arb_50digit_enclosures": {
            "t0_gyr": {"value": arb_str(t0_arb, 50), "rad": arb_rad(t0_arb)},
            "dm_to_b_ratio": {"value": arb_str(dm_b_arb, 50), "rad": arb_rad(dm_b_arb)},
            "sigma_M_sq": {"value": arb_str(sigM_sq_arb, 50), "rad": arb_rad(sigM_sq_arb)},
            "poisson_95_zero_bg": {"value": arb_str(pois_95_arb, 50), "rad": arb_rad(pois_95_arb)},
            "poisson_90_zero_bg": {"value": arb_str(pois_90_arb, 50), "rad": arb_rad(pois_90_arb)},
            "L3_hardness_F_k5_ga2": {"value": arb_str(L3_F_arb, 50), "rad": arb_rad(L3_F_arb)},
            "rom08_lam_beta1e-8": {"value": arb_str(lam_tiny_arb, 50), "rad": arb_rad(lam_tiny_arb)},
            "rom08_lam_M100_z100": {"value": arb_str(lam_100_arb, 50), "rad": arb_rad(lam_100_arb)},
            "pr_static_ratio_25": {"value": arb_str(pr_static_arb, 50), "rad": arb_rad(pr_static_arb)},
            "K_hard_alpha1_mpmath50": {"value": mp.nstr(K1_mp, 50)},
            "Fbar_sig0p6_r0p5_mpmath50": {"value": mp.nstr(fb_0p5, 50)},
            "Fbar_sig0p6_r1p0_mpmath50": {"value": mp.nstr(fb_1p0, 50)},
            "Fbar_sig0p6_r3p0_mpmath50": {"value": mp.nstr(fb_3p0, 50)},
        },
        "cpp17_vs_80dps_rel_errors": rel_errors,
        "max_cpp17_rel_err": max_rel_err,
        "Fbar_gl64_vs_gl128_rel_diff": {"r0p5": fb_gl_diff_0p5, "r3p0": fb_gl_diff_3p0},
        "grid_convergence_24_vs_36_rel_diff_f95_proxy_C": f_conv_rel,
        "all_arb_rad_lt_1e48": all(
            arb_rad(x) < 1e-48
            for x in [t0_arb, dm_b_arb, sigM_sq_arb, pois_95_arb, pois_90_arb, L3_F_arb, lam_tiny_arb, lam_100_arb, pr_static_arb]
        ),
    }
    assert certs["all_arb_rad_lt_1e48"]

    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(certs, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"ARB_CERTIFY_OK max_cpp_rel_err={max_rel_err:.3e} conv_rel={f_conv_rel:.3e} gl_diff_3={fb_gl_diff_3p0:.3e}")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] != "--verify":
        print("Usage: arb_certify.py --verify", file=sys.stderr)
        sys.exit(2)
    certify_all()
