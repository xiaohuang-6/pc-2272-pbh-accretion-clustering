#!/usr/bin/env python3
"""Read-only audit of the legacy 2,048-cell exploratory PC-2272 MC archive.

Modes:
  --extract <jobs_dir>   Read jobs_dir/results_{0..3}.json (read-only) and emit
                         data/legacy_pivot_summary.json (self-contained, no paths).
  --verify               Verify data/legacy_pivot_summary.json internal invariants
                         without touching any external directory.
"""
import json
import math
import os
import sys

if sys.flags.optimize:
    print("REFUSED: python -O / PYTHONOPTIMIZE is forbidden", file=sys.stderr)
    sys.exit(2)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(ROOT, "data", "legacy_pivot_summary.json")


def exact_lcdm_age_gyr(z, H0_kms_mpc=67.36, Omega_m=0.3153):
    """Exact flat Lambda-CDM cosmic age in Gyr (1 Gyr = 3.15576e16 s)."""
    Mpc_km = 3.0856775814913673e19
    gyr_s = 3.15576e16
    Omega_L = 1.0 - Omega_m
    t_H_gyr = (Mpc_km / H0_kms_mpc) / gyr_s
    return (2.0 / (3.0 * t_H_gyr ** -1 * math.sqrt(Omega_L))) * math.asinh(
        math.sqrt(Omega_L / Omega_m) * (1.0 + z) ** (-1.5)
    )


def exact_lcdm_dl_gpc(z, H0_kms_mpc=67.36, Omega_m=0.3153, n_quad=512):
    """Exact flat Lambda-CDM luminosity distance in Gpc via Gauss-Legendre."""
    import numpy as np
    c_kms = 299792.458
    dH_gpc = (c_kms / H0_kms_mpc) / 1000.0
    Omega_L = 1.0 - Omega_m
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    zp = 0.5 * z * (nodes + 1.0)
    wp = 0.5 * z * weights
    invE = 1.0 / np.sqrt(Omega_m * (1.0 + zp) ** 3 + Omega_L)
    return (1.0 + z) * dH_gpc * float(np.sum(wp * invE))


def extract(jobs_dir):
    rows_by_task = {}
    sample_sizes = {}
    for t in range(4):
        p = os.path.join(jobs_dir, f"results_{t}.json")
        with open(p, "r", encoding="utf-8") as fh:
            d = json.load(fh)
        assert d["pc"] == 2272, f"Unexpected pc id {d['pc']}"
        assert len(d["rows"]) == 512, f"Unexpected row count {len(d['rows'])}"
        rows_by_task[t] = d["rows"]
        sample_sizes[str(t)] = d["sample_size_per_cell"]

    # Grid parameters
    fs = sorted({r["f"] for r in rows_by_task[0]})
    sigs = sorted({r["sigma"] for r in rows_by_task[0]})
    growths = sorted({r["growth"] for r in rows_by_task[0]})
    overdensities = [rows_by_task[t][0]["overdensity"] for t in range(4)]
    enc_depths = [rows_by_task[t][0]["encounter_depth"] for t in range(4)]

    # Global bin health statistics
    total_bins = 0
    zero_weight_bins = 0
    zero_ch0_z0 = 0
    zero_ch1_z0 = 0
    zero_ch2_z0 = 0
    low_neff_ch0_z0 = 0
    neff_ch0_z0_list = []

    # Exact identity check: task 0 (delta=1, tau=0), growth=0 => ch0 == ch1, ch2 == 0
    max_abs_diff_g0_tau0 = 0.0
    max_ch2_tau0 = 0.0

    # Collect z=[0,0.1] ratio stats for growth>0 or tau>0
    sample_slice = []
    # Also compute baryon-fraction check of the legacy solve.cpp growth rule
    # u = m * exp(min(1, acc*m/30))
    import numpy as np
    rng_grid_x, rng_grid_w = np.polynomial.hermite.hermgauss(128)
    baryon_check = []
    Omega_c = 0.2645  # Planck 2018 TT,TE,EE+lowE+lensing base
    Omega_b = 0.0493
    dm_to_b = Omega_c / Omega_b
    for sig in [sigs[0], sigs[2], sigs[5], sigs[7]]:
        m0 = 15.0 * np.exp(math.sqrt(2.0) * sig * rng_grid_x)
        w0 = rng_grid_w / math.sqrt(math.pi)
        mean0 = float(np.sum(w0 * m0))
        for acc in [0.08, 0.24, 0.56]:
            m1 = m0 * np.exp(np.minimum(1.0, acc * m0 / 30.0))
            mean1 = float(np.sum(w0 * m1))
            frac_gain = mean1 / mean0 - 1.0
            eta_at_f1 = dm_to_b * 1.0 * frac_gain
            eta_at_f01 = dm_to_b * 0.1 * frac_gain
            baryon_check.append({
                "sigma": round(sig, 6),
                "growth_param": acc,
                "mean_mass_ratio": round(mean1 / mean0, 8),
                "eta_b_at_f_1": round(eta_at_f1, 6),
                "eta_b_at_f_0p1": round(eta_at_f01, 6),
                "violates_baryons_at_f_1": bool(eta_at_f1 > 1.0),
            })

    # Benchmark toy vs exact cosmology in solve.cpp
    cosmo_audit = []
    for z in [0.05, 0.1, 0.3, 0.6, 1.0, 2.0, 4.0, 8.0, 15.0, 30.0]:
        t_toy = 11.69 * math.asinh(1.474 * (1.0 + z) ** (-1.5))
        t_ex = exact_lcdm_age_gyr(z)
        dl_toy = 4.44 * z * (1.0 + 0.75 * z) / (1.0 + 0.28 * z)
        dl_ex = exact_lcdm_dl_gpc(z)
        cosmo_audit.append({
            "z": z,
            "age_toy_gyr": round(t_toy, 8),
            "age_exact_gyr": round(t_ex, 8),
            "age_rel_err": round((t_toy - t_ex) / t_ex, 8),
            "dl_toy_gpc": round(dl_toy, 8),
            "dl_exact_gpc": round(dl_ex, 8),
            "dl_rel_err": round((dl_toy - dl_ex) / dl_ex, 8),
        })

    # Scan all 61,440 bins
    ratio_ch12_over_ch0_all_f_gt_0p01 = []
    ch2_nonzero_bins = 0
    for t in range(4):
        for r in rows_by_task[t]:
            bmap = {(b[0], b[1]): b for b in r["bins"]}
            if t == 0 and r["growth"] == 0.0:
                for zlow in [0, 0.1, 0.3, 0.6, 1, 2, 4, 8, 15, 30]:
                    b0 = bmap[(0, zlow)]
                    b1 = bmap[(1, zlow)]
                    b2 = bmap[(2, zlow)]
                    for idx in (3, 4, 5, 6, 7, 8, 9, 10, 11):
                        max_abs_diff_g0_tau0 = max(max_abs_diff_g0_tau0, abs(b0[idx] - b1[idx]))
                    max_ch2_tau0 = max(max_ch2_tau0, abs(b2[3]))
            for b in r["bins"]:
                total_bins += 1
                ch, zl, zh, w, wsq = b[0], b[1], b[2], b[3], b[4]
                if w == 0.0:
                    zero_weight_bins += 1
                if ch == 2 and w > 0.0:
                    ch2_nonzero_bins += 1
                if zl == 0.0:
                    if ch == 0:
                        if w == 0.0:
                            zero_ch0_z0 += 1
                        else:
                            neff = (w * w) / wsq
                            neff_ch0_z0_list.append(neff)
                            if neff < 100.0:
                                low_neff_ch0_z0 += 1
                    elif ch == 1 and w == 0.0:
                        zero_ch1_z0 += 1
                    elif ch == 2 and w == 0.0:
                        zero_ch2_z0 += 1
            # Extract representative slice for f=fs[3] (~5.18e-3), sigma=sigs[2] (~0.543)
            if abs(r["f"] - fs[3]) < 1e-7 and abs(r["sigma"] - sigs[2]) < 1e-5 and r["growth"] in (0.0, 0.24, 0.56):
                b0 = bmap[(0, 0)]
                b1 = bmap[(1, 0)]
                b2 = bmap[(2, 0)]
                R0, R1, R2 = b0[5], b1[5], b2[5]
                neff0 = (b0[3] ** 2 / b0[4]) if b0[4] > 0 else 0.0
                sample_slice.append({
                    "task": t,
                    "overdensity": r["overdensity"],
                    "encounter_depth": r["encounter_depth"],
                    "growth": r["growth"],
                    "w0": b0[3],
                    "w1": b1[3],
                    "w2": b2[3],
                    "neff0": round(neff0, 4),
                    "R0": R0,
                    "R1": R1,
                    "R2": R2,
                    "ratio_12_to_0": (R1 + R2) / R0 if R0 > 0 else None,
                    "poisson_rel_sigma_ratio": (
                        math.sqrt(1.0 / b0[3] + 1.0 / max(b1[3] + b2[3], 1e-30))
                        if b0[3] > 0 and (b1[3] + b2[3]) > 0
                        else None
                    ),
                })
            # Collect z=[0,0.1] ratio for high-N_eff cells (f >= 0.019, w0 >= 25)
            b0 = bmap[(0, 0)]
            b1 = bmap[(1, 0)]
            b2 = bmap[(2, 0)]
            if r["f"] >= 0.019 and b0[3] >= 25.0 and r["growth"] == 0.56:
                ratio_ch12_over_ch0_all_f_gt_0p01.append((b1[5] + b2[5]) / b0[5])

    neff_ch0_z0_list.sort()
    n_neff = len(neff_ch0_z0_list)
    med_neff = neff_ch0_z0_list[n_neff // 2]
    p10_neff = neff_ch0_z0_list[n_neff // 10]
    p90_neff = neff_ch0_z0_list[(9 * n_neff) // 10]

    # Check growth=0, tau=0 across ALL cells of task 0 for ch2==0
    task0_max_ch2 = max(
        b[3] for r in rows_by_task[0] for b in r["bins"] if b[0] == 2
    )

    summary = {
        "schema": "pc2272_legacy_pivot_audit_v1",
        "source_description": "Read-only audit of 4-task exploratory C++ MC archive (2,048 parameter cells, 61,440 channel-redshift bins, N=500,000 draws/cell, median M_c=15 M_sun)",
        "n_tasks": 4,
        "n_cells_per_task": 512,
        "n_cells_total": 2048,
        "sample_size_per_cell": sample_sizes,
        "total_bins": total_bins,
        "zero_weight_bins": zero_weight_bins,
        "zero_weight_fraction": round(zero_weight_bins / total_bins, 8),
        "z0_0p1_stats": {
            "total_cells": 2048,
            "zero_ch0": zero_ch0_z0,
            "zero_ch1": zero_ch1_z0,
            "zero_ch2": zero_ch2_z0,
            "ch0_neff_lt_100": low_neff_ch0_z0,
            "ch0_neff_p10_nonzero": round(p10_neff, 4),
            "ch0_neff_median_nonzero": round(med_neff, 4),
            "ch0_neff_p90_nonzero": round(p90_neff, 4),
            "ch0_neff_max": round(neff_ch0_z0_list[-1], 4),
            "ch2_nonzero_bins_global": ch2_nonzero_bins,
        },
        "grid": {
            "median_msun": 15.0,
            "f_values": fs,
            "sigma_values": sigs,
            "growth_values": growths,
            "overdensities": overdensities,
            "encounter_depths": enc_depths,
            "redshift_edges": [0, 0.1, 0.3, 0.6, 1, 2, 4, 8, 15, 30, 100],
        },
        "exact_internal_identities": {
            "max_abs_diff_ch0_vs_ch1_at_delta1_g0_tau0": max_abs_diff_g0_tau0,
            "max_ch2_weight_at_delta1_g0_tau0": max_ch2_tau0,
            "task0_max_ch2_weight_all_cells": task0_max_ch2,
        },
        "representative_slice_f_0p005179_sigma_0p5429_z_0_0p1": sample_slice,
        "high_f_g0p56_ratio_stats": {
            "count": len(ratio_ch12_over_ch0_all_f_gt_0p01),
            "min": round(min(ratio_ch12_over_ch0_all_f_gt_0p01), 6),
            "median": round(sorted(ratio_ch12_over_ch0_all_f_gt_0p01)[len(ratio_ch12_over_ch0_all_f_gt_0p01) // 2], 6),
            "max": round(max(ratio_ch12_over_ch0_all_f_gt_0p01), 6),
        },
        "baryon_viability_check_of_legacy_growth_rule": baryon_check,
        "cosmology_proxy_vs_exact_planck2018": cosmo_audit,
        "identified_structural_deficits": [
            "No early PBH/matter-perturbation suppression factor S_1(m1,m2;f,sigma_M) or cluster disruption factor S_2(t;f,C_cl).",
            "No early three-body binary formation channel with exact mass-composition factor Fbar(m1,m2) (arXiv:2404.08416 Eqs. 75 & 80).",
            "Arbitrary impulsive growth u=m*exp(min(1, acc*m/30)) at fixed t=0.001 Gyr (~z=30) with no BHL ODE, no Park-Ricotti radiative feedback, and no cosmic-baryon depletion check (violates eta_b<=1 at f=1 for sigma>=0.543, acc>=0.24).",
            "Adiabatic-like rescaling a*(m+n)/(u+v) at fixed j omits zero-angular-momentum BHL shrinking a(1-e^2) propto mu^-2 M^-1 (arXiv:2003.12589), altering the Peters delay exponent under mass growth.",
            "No matched/separable comparison and no GW catalog likelihood or inferred bound on f(M_c, sigma).",
            "Severe Poisson shot noise in local z=[0,0.1] bins: 19.83% of all 61,440 bins have zero weight, and typical nonzero local bins have N_eff~tens (10-30% relative noise).",
            "Rational luminosity-distance proxy d_L(z)=4.44*z*(1+0.75z)/(1+0.28z) diverges substantially from exact flat Lambda-CDM at z>=2 (quantified in cosmology_proxy_vs_exact_planck2018).",
        ],
    }

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"WROTE {OUT_PATH} ({os.path.getsize(OUT_PATH)} bytes)")
    print(f"ZERO_BINS={zero_weight_bins}/{total_bins} ({100*zero_weight_bins/total_bins:.2f}%)")
    print(f"CH0_Z0_ZERO={zero_ch0_z0}/2048 MED_NEFF={med_neff:.2f} LT100={low_neff_ch0_z0}/2048")
    print(f"MAX_DIFF_G0_TAU0={max_abs_diff_g0_tau0} TASK0_MAX_CH2={task0_max_ch2}")
    print(f"BARYON_VIOLATIONS_F1={sum(1 for x in baryon_check if x['violates_baryons_at_f_1'])}/{len(baryon_check)}")
    print(f"DL_ERR_Z2={cosmo_audit[5]['dl_rel_err']:.4f} DL_ERR_Z15={cosmo_audit[8]['dl_rel_err']:.4f}")


def verify():
    with open(OUT_PATH, "r", encoding="utf-8") as fh:
        d = json.load(fh)
    assert d["schema"] == "pc2272_legacy_pivot_audit_v1"
    assert d["n_cells_total"] == 2048
    assert d["total_bins"] == 61440
    assert d["exact_internal_identities"]["max_abs_diff_ch0_vs_ch1_at_delta1_g0_tau0"] == 0.0
    assert d["exact_internal_identities"]["task0_max_ch2_weight_all_cells"] == 0.0
    assert abs(d["zero_weight_fraction"] - d["zero_weight_bins"] / 61440.0) < 1e-7
    assert d["z0_0p1_stats"]["zero_ch0"] > 0
    assert any(x["violates_baryons_at_f_1"] for x in d["baryon_viability_check_of_legacy_growth_rule"])
    # Verify exact Planck 2018 d_L(z) at z=1, 2, 15 matches stored values
    for row in d["cosmology_proxy_vs_exact_planck2018"]:
        t_ex = exact_lcdm_age_gyr(row["z"])
        dl_ex = exact_lcdm_dl_gpc(row["z"])
        assert abs(t_ex - row["age_exact_gyr"]) < 1e-6, (row["z"], t_ex, row["age_exact_gyr"])
        assert abs(dl_ex - row["dl_exact_gpc"]) < 1e-6, (row["z"], dl_ex, row["dl_exact_gpc"])
    print(
        f"LEGACY_AUDIT_OK cells={d['n_cells_total']} bins={d['total_bins']} "
        f"zero={d['zero_weight_bins']} ({100*d['zero_weight_fraction']:.2f}%) "
        f"id_err={d['exact_internal_identities']['max_abs_diff_ch0_vs_ch1_at_delta1_g0_tau0']}"
    )


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--extract":
        extract(sys.argv[2])
    elif len(sys.argv) == 2 and sys.argv[1] == "--verify":
        verify()
    else:
        print("Usage: audit_legacy.py --extract <jobs_dir> | --verify", file=sys.stderr)
        sys.exit(2)
