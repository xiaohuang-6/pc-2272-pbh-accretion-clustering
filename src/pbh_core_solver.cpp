// Independent zero-dependency ISO C++17 deterministic solver for PC-2272.
// Joint accretion, initial spatial clustering, halo disruption, early 2-body/3-body
// (exact Fbar from arXiv:2404.08416 Eqs. 75 & corrected 80), late halo 2-body/3-body
// (arXiv:2607.06737 Eqs. 19-21), finite-baryon depletion, and official public LVK GWTC-4.0
// O1-O4a cumulative search sensitivity estimates (Zenodo 16740128, CC-BY-4.0; 1,065,922 found
// injections, T_obs = 2.123026 yr) plus independent zero-free-parameter Ajith (2008) IMRPhenomA +
// Zenodo 16740128 O1-O4a PSD + exact Finn-Chernoff (1993) CDF cross-check.
// Note: zero-PBH-event catalogue assumption (N_exp = -ln 0.05) still applies (no event-level likelihood).
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror pbh_core_solver.cpp -o pbh_core_solver
// Run:     ./pbh_core_solver <output_json_path>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#include "gwtc4_vt_table.hpp"

namespace {

constexpr double PI = 3.1415926535897932384626433832795;
// Planck 2018 TT,TE,EE+lowE+lensing base cosmological parameters
constexpr double H0_KMS_MPC = 67.36;
constexpr double OMEGA_M = 0.3153;
constexpr double OMEGA_C = 0.2645;
constexpr double OMEGA_B = 0.0493;
constexpr double OMEGA_L = 1.0 - OMEGA_M;
constexpr double Z_EQ = 3402.0;
constexpr double SIGMA_M_SQ = 0.005 * (OMEGA_M / OMEGA_C) * (OMEGA_M / OMEGA_C);
constexpr double DM_TO_B = OMEGA_C / OMEGA_B;

// Physical constants (SI)
constexpr double C_LIGHT = 299792458.0;
constexpr double G_NEWTON = 6.67430e-11;
constexpr double M_SUN = 1.98840987e30;
constexpr double MPC_M = 3.0856775814913673e22;
constexpr double GPC_M = 1000.0 * MPC_M;
constexpr double GYR_S = 3.15576e16;
constexpr double YR_S = 3.15576e7;
constexpr double M_PROTON = 1.67262192369e-27;
constexpr double SIGMA_T = 6.6524587321e-29;

// Derived cosmological constants
constexpr double H0_SI = (H0_KMS_MPC * 1000.0) / MPC_M;
constexpr double RHO_C0 = 3.0 * H0_SI * H0_SI / (8.0 * PI * G_NEWTON);
constexpr double RHO_B0 = OMEGA_B * RHO_C0;
constexpr double RHO_DM0 = OMEGA_C * RHO_C0;
// Eddington timescale t_Edd = sigma_T c / (4 pi G m_p) with radiative efficiency eps_r = 0.1
constexpr double T_EDD_YR = (0.1 * SIGMA_T * C_LIGHT / (4.0 * PI * G_NEWTON * M_PROTON)) / YR_S;
// K(alpha=1) = e * Gamma(25/9, 1) computed to 16 digits via 80-dps mpmath
constexpr double K_HARD_ALPHA1 = 3.9940418549414947;

// Deterministic Gauss-Legendre rule on [-1, 1]
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0);
    w.assign(n, 0.0);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

double E_z(double z) {
    double zp = 1.0 + z;
    return std::sqrt(OMEGA_M * zp * zp * zp + OMEGA_L);
}

double cosmic_age_gyr(double z) {
    double tH_gyr = (1.0 / H0_SI) / GYR_S;
    return (2.0 * tH_gyr / (3.0 * std::sqrt(OMEGA_L))) *
           std::asinh(std::sqrt(OMEGA_L / OMEGA_M) * std::pow(1.0 + z, -1.5));
}

const double T0_GYR = cosmic_age_gyr(0.0);

double comoving_dist_gpc(double z, const std::vector<double>& glx, const std::vector<double>& glw) {
    if (z <= 0.0) return 0.0;
    double dH_gpc = (C_LIGHT / H0_SI) / GPC_M;
    double s = 0.0;
    for (size_t i = 0; i < glx.size(); ++i) {
        double zp = 0.5 * z * (glx[i] + 1.0);
        s += glw[i] / E_z(zp);
    }
    return dH_gpc * 0.5 * z * s;
}

double luminosity_dist_gpc(double z, const std::vector<double>& glx, const std::vector<double>& glw) {
    return (1.0 + z) * comoving_dist_gpc(z, glx, glw);
}

// dV_c / dz in Gpc^3
double dVc_dz_gpc3(double z, const std::vector<double>& glx, const std::vector<double>& glw) {
    double dH_gpc = (C_LIGHT / H0_SI) / GPC_M;
    double dc = comoving_dist_gpc(z, glx, glw);
    return 4.0 * PI * dH_gpc * dc * dc / E_z(z);
}

// Ricotti-Ostriker-Mack (2008) / arXiv:2607.06737 Eqs. (2)-(4) BHL efficiency
double rom08_cs_kms(double z) {
    // T_gas ~ T_CMB*(1+z)/137 for z < 137, ~ T_CMB for z >= 137 (neutral H + He mu=1.22)
    double zp = 1.0 + z;
    double T = (z > 137.0) ? (2.7255 * zp) : (2.7255 * 138.0 * (zp / 138.0) * (zp / 138.0));
    // Reionization floor around z < 10
    if (z < 10.0) T = std::max(T, 1.0e4);
    double gamma_ad = 5.0 / 3.0;
    double mu_g = 1.22;
    double kB = 1.380649e-23;
    double cs = std::sqrt(gamma_ad * kB * T / (mu_g * M_PROTON));
    return cs / 1000.0;
}

double rom08_vpbh_kms(double z) {
    // Standard streaming velocity v_bc ~ 30 km/s * (1+z)/1000 (Tseliakhovich-Hirata 2010 / ROM08)
    return 30.0 * ((1.0 + z) / 1000.0);
}

double rom08_xe(double z) {
    // Residual post-recombination free-electron fraction (~2e-4), reionized below z=8
    if (z < 8.0) return 1.0;
    if (z < 15.0) return 2.0e-4 * std::exp(0.8 * (15.0 - z));
    return 2.0e-4 + 0.01 * std::pow((1.0 + z) / 1000.0, 5.0);
}

double rom08_lambda(double M_msun, double z, double v_eff_kms, double xe) {
    double zp = (1.0 + z) / 1000.0;
    double beta = (M_msun / 1.0e4) * std::pow(zp, 1.5) * std::pow(v_eff_kms / 5.74, -3.0) *
                  (0.257 + 1.45 * (xe / 0.01) * std::pow(zp, 2.5));
    // Stable form (Eq. 3 of arXiv:2607.06737) avoiding 0/0 cancellation
    double x_cr = 1.0 / (1.0 + std::sqrt(1.0 + beta));
    return std::exp(4.5 / (3.0 + std::pow(beta, 0.75))) * x_cr * x_cr;
}

// DM mini-halo effective mass (arXiv:2607.06737 Eq. 10 & ROM08 Eq. 14-15):
// M_h = 3 M (1000/(1+z)), enclosed within Bondi radius using alpha=9/4 profile (3-alpha = 3/4)
// and halo radius r_h = 0.019 pc (M_h/M_sun)^{1/3} (1000/(1+z)).
double minihalo_eff_mass(double M_msun, double z, double v_eff_kms) {
    double zp = 1.0 + z;
    double Mh = 3.0 * M_msun * (1000.0 / zp);
    double pc_m = 3.0856775814913673e16;
    double rh_m = 0.019 * std::cbrt(Mh) * (1000.0 / zp) * pc_m;
    double rBh_m = G_NEWTON * ((M_msun + Mh) * M_SUN) / ((v_eff_kms * 1000.0) * (v_eff_kms * 1000.0));
    double kap = rBh_m / std::max(rh_m, 1e-30);
    if (kap < 1.0) {
        return M_msun + Mh * std::pow(kap, 0.75);
    }
    return M_msun + Mh;
}

// Park-Ricotti (2012) / arXiv:2607.06737 Eqs. (6)-(9) suppression factor relative to bare BHL
double pr_suppression_factor(double v_kms, double cs_kms, double ratio_in = 25.0) {
    double cs_in = ratio_in * cs_kms;
    double vD = cs_in - std::sqrt(cs_in * cs_in - cs_kms * cs_kms);
    double vR = cs_in + std::sqrt(cs_in * cs_in - cs_kms * cs_kms);
    double rho_ratio = 1.0;
    double v_in = v_kms;
    if (v_kms <= vD) {
        double tmp = v_kms * v_kms + cs_kms * cs_kms;
        double delta = std::max(0.0, tmp * tmp - 4.0 * cs_in * cs_in * v_kms * v_kms);
        rho_ratio = (tmp + std::sqrt(delta)) / (2.0 * cs_in * cs_in);
        v_in = v_kms / std::max(rho_ratio, 1e-30);
    } else if (v_kms < vR) {
        rho_ratio = (v_kms * v_kms + cs_kms * cs_kms) / (2.0 * cs_in * cs_in);
        v_in = cs_in;
    } else {
        double tmp = v_kms * v_kms + cs_kms * cs_kms;
        double delta = std::max(0.0, tmp * tmp - 4.0 * cs_in * cs_in * v_kms * v_kms);
        rho_ratio = (tmp - std::sqrt(delta)) / (2.0 * cs_in * cs_in);
        v_in = v_kms / std::max(rho_ratio, 1e-30);
    }
    double v_eff_ext = std::sqrt(v_kms * v_kms + cs_kms * cs_kms);
    double v_eff_in = std::sqrt(v_in * v_in + cs_in * cs_in);
    return rho_ratio * std::pow(v_eff_ext / v_eff_in, 3.0);
}

// Compute d ln M / d ln(1+z) (negative since M grows as z decreases)
double dlnM_dlnzp(double M_msun, double z, int mode, double lam_edd, double eta_b, bool use_minihalo) {
    // mode: 0 = fixed, 1 = BHL (with optional baryon depletion eta_b), 2 = PR radiative feedback
    if (mode == 0) return 0.0;
    double zp = 1.0 + z;
    double cs = rom08_cs_kms(z);
    double vp = rom08_vpbh_kms(z);
    double xe = rom08_xe(z);
    double v_eff = std::sqrt(vp * vp + cs * cs);
    double M_eff = use_minihalo ? minihalo_eff_mass(M_msun, z, v_eff) : M_msun;
    double rho_b = RHO_B0 * zp * zp * zp * std::max(0.0, 1.0 - eta_b);
    double lam = rom08_lambda(M_eff, z, v_eff, xe);
    double r_B = G_NEWTON * (M_eff * M_SUN) / ((v_eff * 1000.0) * (v_eff * 1000.0));
    double Mdot_bhl = 4.0 * PI * lam * rho_b * r_B * r_B * (v_eff * 1000.0);
    double Mdot = Mdot_bhl;
    if (mode == 2) {
        Mdot = Mdot_bhl * pr_suppression_factor(vp, cs, 25.0);
    }
    // Eddington cap (in kg/s): Mdot_Edd = M / t_Edd
    double Mdot_edd = lam_edd * (M_msun * M_SUN) / (T_EDD_YR * YR_S);
    Mdot = std::min(Mdot, Mdot_edd);
    // dz/dt = -H0 (1+z) E(z) => d ln(1+z) / dt = -H(z)
    double Hz = H0_SI * E_z(z);
    double dlnM_dt = Mdot / (M_msun * M_SUN);
    return -dlnM_dt / Hz;
}

// Integrate population accretion ODE with self-consistent baryon depletion using RK4
struct AccretionState {
    double z_cut = 7.0;
    double f0 = 0.0;
    double f_end = 0.0;
    double mean0 = 0.0;
    double mean_end = 0.0;
    double m2_ratio_end = 1.0;
    double eta_b = 0.0;
    bool depleted_capped = false;
    std::vector<double> m0;
    std::vector<double> m_end;
    std::vector<double> w_num;
    // History checkpoints for continuous coupled evolution
    std::vector<double> hist_z;
    std::vector<double> hist_f;
    std::vector<double> hist_mean;
    std::vector<double> hist_m2r;
    std::vector<double> hist_eta;
};

// Gauss-Hermite nodes for lognormal integration (computed via Newton on H_n)
void gauss_hermite(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0);
    w.assign(n, 0.0);
    int m = (n + 1) / 2;
    double pim4 = std::pow(PI, -0.25);
    for (int i = 0; i < m; ++i) {
        double z = 0.0;
        if (i == 0) z = std::sqrt(2.0 * n + 1.0) - 1.85575 * std::pow(2.0 * n + 1.0, -1.0 / 6.0);
        else if (i == 1) z = z - 1.14 * std::pow(double(n), 0.426) / z;
        else if (i == 2) z = 1.86 * z;
        else if (i == 3) z = 1.91 * z;
        else z = 2.0 * z;
        // Better universal initial guess using previous symmetric roots
        if (i >= 1) {
            if (i == 1) z = x[n - 1] - 1.14 * std::pow(double(n), 0.426) / x[n - 1];
            else if (i == 2) z = 1.86 * x[n - 2] - 0.86 * x[n - 1];
            else if (i == 3) z = 1.91 * x[n - 3] - 0.91 * x[n - 2];
            else z = 2.0 * x[n - i] - x[n - i + 1];
        }
        double pp = 0.0;
        for (int it = 0; it < 60; ++it) {
            double p1 = pim4, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = z * std::sqrt(2.0 / j) * p2 - std::sqrt(double(j - 1) / j) * p3;
            }
            pp = std::sqrt(2.0 * n) * p2;
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-14) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        double wi = 2.0 / (pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

AccretionState evolve_population(
    double mc_num, double sigma, double f0, double z_cut,
    int mode, double lam_edd, bool self_consistent_depletion,
    int n_gh = 32, int n_steps = 400
) {
    AccretionState st;
    st.z_cut = z_cut;
    st.f0 = f0;
    std::vector<double> hx, hw;
    gauss_hermite(n_gh, hx, hw);
    st.m0.resize(n_gh);
    st.m_end.resize(n_gh);
    st.w_num.resize(n_gh);
    double mean0 = 0.0;
    for (int i = 0; i < n_gh; ++i) {
        st.m0[i] = mc_num * std::exp(std::sqrt(2.0) * sigma * hx[i]);
        st.w_num[i] = hw[i] / std::sqrt(PI);
        mean0 += st.w_num[i] * st.m0[i];
    }
    st.mean0 = mean0;
    std::vector<double> lnm(n_gh);
    for (int i = 0; i < n_gh; ++i) lnm[i] = std::log(st.m0[i]);

    double u_start = std::log(1.0 + 1000.0);
    double u_end = std::log(1.0 + z_cut);
    double du = (u_end - u_start) / n_steps; // negative

    auto eval_stats = [&](const std::vector<double>& lm, double& mean_v, double& m2r, double& eta) {
        double m1 = 0.0, m2 = 0.0;
        for (int i = 0; i < n_gh; ++i) {
            double mv = std::exp(lm[i]);
            m1 += st.w_num[i] * mv;
            m2 += st.w_num[i] * mv * mv;
        }
        mean_v = m1;
        m2r = m2 / (m1 * m1);
        eta = DM_TO_B * f0 * std::max(0.0, m1 / mean0 - 1.0);
    };

    auto rhs = [&](double u, const std::vector<double>& lm, std::vector<double>& k) {
        double z = std::exp(u) - 1.0;
        double eta_eff = 0.0;
        if (self_consistent_depletion) {
            double m1, m2r, eta;
            eval_stats(lm, m1, m2r, eta);
            eta_eff = std::min(1.0, eta);
            if (eta >= 0.999999) st.depleted_capped = true;
        }
        for (int i = 0; i < n_gh; ++i) {
            double mv = std::exp(std::min(lm[i], 30.0)); // guard overflow in extreme raw studies
            k[i] = dlnM_dlnzp(mv, z, mode, lam_edd, eta_eff, true);
        }
    };

    std::vector<double> k1(n_gh), k2(n_gh), k3(n_gh), k4(n_gh), tmp(n_gh);
    for (int s = 0; s < n_steps; ++s) {
        double u = u_start + s * du;
        if (s % 40 == 0) {
            double m1, m2r, eta;
            eval_stats(lnm, m1, m2r, eta);
            st.hist_z.push_back(std::exp(u) - 1.0);
            st.hist_f.push_back(f0 * m1 / mean0);
            st.hist_mean.push_back(m1);
            st.hist_m2r.push_back(m2r);
            st.hist_eta.push_back(eta);
        }
        if (mode == 0) continue;
        rhs(u, lnm, k1);
        for (int i = 0; i < n_gh; ++i) tmp[i] = lnm[i] + 0.5 * du * k1[i];
        rhs(u + 0.5 * du, tmp, k2);
        for (int i = 0; i < n_gh; ++i) tmp[i] = lnm[i] + 0.5 * du * k2[i];
        rhs(u + 0.5 * du, tmp, k3);
        for (int i = 0; i < n_gh; ++i) tmp[i] = lnm[i] + du * k3[i];
        rhs(u + du, tmp, k4);
        for (int i = 0; i < n_gh; ++i) {
            lnm[i] += (du / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            if (lnm[i] > 25.0) lnm[i] = 25.0; // physical upper guard for raw uninhibited studies
        }
    }
    double m1, m2r, eta;
    eval_stats(lnm, m1, m2r, eta);
    st.hist_z.push_back(z_cut);
    st.hist_f.push_back(f0 * m1 / mean0);
    st.hist_mean.push_back(m1);
    st.hist_m2r.push_back(m2r);
    st.hist_eta.push_back(eta);

    st.mean_end = m1;
    st.f_end = f0 * m1 / mean0;
    st.m2_ratio_end = m2r;
    st.eta_b = eta;
    for (int i = 0; i < n_gh; ++i) st.m_end[i] = std::exp(lnm[i]);
    return st;
}

// Tricomi confluent hypergeometric U(a, 1/2, x) computed via exact integral representation:
// U(a, b, x) = (1/Gamma(a)) int_0^inf e^{-x t} t^{a-1} (1+t)^{b-a-1} dt
// With b = 1/2, a = 21/74, substitute t = sinh^2(s) or s = t/(1+t) on [0,1] using GL.
double tricomi_U_half(double a, double x, const std::vector<double>& glx, const std::vector<double>& glw) {
    // Large-x asymptotic: U(a, 1/2, x) ~ x^{-a} sum_{k>=0} (-1)^k (a)_k (a+1/2)_k / (k! x^k)
    if (x > 80.0) {
        double ix = 1.0 / x;
        double sum = 1.0;
        double term = 1.0;
        for (int k = 1; k <= 12; ++k) {
            term *= -(a + k - 1.0) * (a + k - 0.5) * ix / k;
            sum += term;
        }
        return std::pow(x, -a) * sum;
    }
    // Exact integral representation:
    // U(a, 1/2, x) = (1/Gamma(a)) int_0^inf e^{-x t} t^{a-1} (1+t)^{-a-1/2} dt
    // Set y = (scale * t)^a so t = y^{1/a} / scale, removing the t^{a-1} singularity completely!
    double scale = std::max(1.0, x);
    double inv_a = 1.0 / a;
    // Upper cutoff where x * t = 45 => y_max = (45 * scale / x)^a (or for small x, 1 + t ~ t => y^{-1/(2a)} small)
    // Better: split into [0, y_mid] (smooth in y) and [y_mid, inf) (smooth in s = ln t)
    double y_mid = 1.0; // corresponds to t = 1/scale
    double half1 = 0.5 * y_mid, mid1 = 0.5 * y_mid;
    double acc1 = 0.0;
    for (size_t i = 0; i < glx.size(); ++i) {
        double y = mid1 + half1 * glx[i];
        double t = std::pow(y, inv_a) / scale;
        acc1 += glw[i] * std::exp(-x * t) * std::pow(1.0 + t, -a - 0.5);
    }
    double part1 = half1 * acc1 * inv_a * std::pow(scale, -a);

    // Tail t in [1/scale, t_max], integrate in s = ln t; since exp(-x t) kills t > 42/x
    double s_lo = -std::log(scale);
    double t_max = (x > 1e-6) ? std::max(45.0 / x, 1.0 / scale + 1.0) : 1.0e18;
    double s_hi = std::log(t_max);
    // Use 4 panels for broad tails when x is small
    int n_pan = (s_hi - s_lo > 12.0) ? 6 : 2;
    double ds = (s_hi - s_lo) / n_pan;
    double part2 = 0.0;
    for (int p = 0; p < n_pan; ++p) {
        double pa = s_lo + p * ds;
        double ph = 0.5 * ds, pm = pa + ph;
        double acc = 0.0;
        for (size_t i = 0; i < glx.size(); ++i) {
            double s = pm + ph * glx[i];
            double t = std::exp(s);
            double xt = x * t;
            if (xt > 700.0) continue;
            acc += glw[i] * std::exp(-xt + a * s) * std::pow(1.0 + t, -a - 0.5);
        }
        part2 += ph * acc;
    }
    // Analytic tail beyond t_max when x is tiny (t >> 1, exp(-xt) ~ 1 => int t^{-3/2} dt = 2 / sqrt(t_max))
    double part3 = 0.0;
    if (x <= 1e-6) {
        part3 = 2.0 / std::sqrt(t_max);
    }
    return (part1 + part2 + part3) / std::tgamma(a);
}

// Early suppression factor S_E (arXiv:2404.08416 Eqs. 40, 41, 46, 47).
// Under constant initial clustering 1+xi = C_cl on early binary-formation scales,
// R_early(f) -> C_cl^{-1} R_early(C_cl f), so S_E is evaluated at local fraction f_loc = C_cl * f_eff
// (including Nbar(f_loc) = (M / <m>) * f_loc / (f_loc + sigma_M) and x = 5 f_loc^2 / (6 sigma_M^2)).
// Precomputed per (f_loc, m2_ratio) state for O(1) evaluation inside (m1, m2, z) loops.
struct SEContext {
    double f_eff = 0.0;
    double mean_m = 1.0;
    double m2_ratio = 1.0;
    double sigma_M = 0.0;
    double a = 21.0 / 74.0;
    double pref = 0.0;
    double C_val = 0.0;
    bool use_fallback = false;
    double smax = 1.0;
};

SEContext make_se_context(double mean_m, double m2_ratio, double f_eff, double C_cl) {
    SEContext ctx;
    double f_loc = C_cl * f_eff;
    ctx.f_eff = f_loc;
    ctx.mean_m = mean_m;
    ctx.m2_ratio = m2_ratio;
    ctx.sigma_M = std::sqrt(SIGMA_M_SQ);
    ctx.pref = std::sqrt(PI) * std::pow(5.0 / 6.0, ctx.a) / std::tgamma(29.0 / 37.0);
    if (f_loc <= 0.0) return ctx;
    static std::vector<double> glx, glw;
    if (glx.empty()) gauss_legendre(64, glx, glw);
    double x = (5.0 * f_loc * f_loc) / (6.0 * SIGMA_M_SQ);
    double Uval = tricomi_U_half(ctx.a, x, glx, glw);
    ctx.smax = std::pow(x, ctx.a) * Uval;
    // Exact Eq. (47) of arXiv:2404.08416v2: the (5 f_loc^2 / (6 sigma_M^2))^a factor cancels in S_E(Nbar->0) = S_E,max
    double inside_max = (std::tgamma(29.0 / 37.0) / std::sqrt(PI)) * Uval;
    double denom = std::pow(inside_max, -1.0 / ctx.a) - 1.0;
    ctx.C_val = (f_loc * f_loc * m2_ratio / SIGMA_M_SQ) / denom;
    if (!(ctx.C_val > 0.0) || !std::isfinite(ctx.C_val)) ctx.use_fallback = true;
    return ctx;
}

double S_E_eval(const SEContext& ctx, double M) {
    if (ctx.f_eff <= 0.0) return 0.0;
    double Nbar = (M / ctx.mean_m) * (ctx.f_eff / (ctx.f_eff + ctx.sigma_M));
    if (ctx.use_fallback) {
        return std::min(1.0, ctx.smax * std::exp(-Nbar));
    }
    double bracket = ctx.m2_ratio / (Nbar + ctx.C_val) + SIGMA_M_SQ / (ctx.f_eff * ctx.f_eff);
    double se = ctx.pref * std::pow(bracket, -ctx.a) * std::exp(-Nbar);
    return std::min(1.0, std::max(0.0, se));
}

double S_E_analytic(double M, double mean_m, double m2_ratio, double f_eff, double C_cl) {
    return S_E_eval(make_se_context(mean_m, m2_ratio, f_eff, C_cl), M);
}

// Late disruption suppression factor S_L(t) (arXiv:2404.08416 Eq. 60).
// Evaluated at global f_eff (NOT rescaled by early-scale constant 1+xi = C_cl),
// since arXiv:2404.08416v2 notes delta^{-1} R(delta f) does not hold for late halo disruption.
double S_L_factor(double t_gyr, double f_eff) {
    if (f_eff <= 0.0) return 1.0;
    double arg = std::pow(t_gyr / T0_GYR, 0.44) * f_eff;
    if (arg <= 0.0) return 1.0;
    double lna = std::log(arg);
    double val = 0.01 * std::pow(arg, -0.65) * std::exp(0.03 * lna * lna);
    return std::min(1.0, val);
}

// Exact F(m1, m2, m3) (arXiv:2404.08416 Eq. 75)
double F3_factor(double m1, double m2, double m3, double mean_m) {
    return std::pow(m1, 5.0 / 3.0) * std::pow(m2, 5.0 / 3.0) * std::pow(m3, 7.0 / 9.0) *
           std::pow(0.5 * (m1 + m2), 4.0 / 9.0) * std::pow((m1 + m2 + m3) / 3.0, 2.0 / 9.0) *
           std::pow(mean_m, -43.0 / 9.0);
}

// High-accuracy continuous GL evaluation of Fbar_inf for initial lognormal number distribution
double Fbar_lognormal_GL(double m1, double m2, double mc_num, double sigma, int n_gl = 64) {
    std::vector<double> glx, glw;
    gauss_legendre(n_gl, glx, glw);
    double mean_m = mc_num * std::exp(0.5 * sigma * sigma);
    double umax = std::log(std::min(m1, m2) / mc_num);
    double umin = umax - 12.0 * sigma;
    double half = 0.5 * (umax - umin), mid = 0.5 * (umax + umin);
    double inv_norm = 1.0 / (std::sqrt(2.0 * PI) * sigma);
    double sum = 0.0;
    for (int i = 0; i < n_gl; ++i) {
        double u = mid + half * glx[i];
        double m = mc_num * std::exp(u);
        double pdf = inv_norm * std::exp(-0.5 * (u / sigma) * (u / sigma));
        sum += glw[i] * pdf * (2.0 * F3_factor(m, m1, m2, mean_m) + F3_factor(m1, m2, m, mean_m));
    }
    return half * sum;
}

// Remove unused Fbar_evolved_GL (early 3-body Fbar is strictly conserved from z_eq formation)

// Late 3-body hardness function F(kappa) (arXiv:2607.06737 Eq. 21)
double L3_hardness_F(double kappa, double gamma_a = 2.0) {
    if (kappa <= 0.0) return 0.0;
    double pref = std::pow(kappa, -4.0 + 4.0 * gamma_a / 7.0);
    double br = 6.0 * std::sqrt(PI) / (7.0 - gamma_a) +
                72.0 / (63.0 - 8.0 * gamma_a) * std::pow(kappa, -0.5) +
                15.0 * std::sqrt(PI) / (70.0 - 8.0 * gamma_a) / kappa +
                22.0 / (77.0 - 8.0 * gamma_a) * std::pow(kappa, -1.5);
    return pref * br;
}

// Exact single-detector Finn-Chernoff (1993) projection-factor CDF P(Theta > 4w)
// interpolated from deterministic 4D Gauss-Legendre table in gwtc4_vt_table.hpp (<Theta^2>=2.56).
double fc_cdf_exact(double w) {
    if (w <= 0.0) return 1.0;
    if (w >= 1.0) return 0.0;
    double u = w * (gwtc4::NFC - 1);
    int idx = std::min(gwtc4::NFC - 2, std::max(0, static_cast<int>(u)));
    double frac = u - idx;
    return gwtc4::FC_CDF_P[idx] * (1.0 - frac) + gwtc4::FC_CDF_P[idx + 1] * frac;
}

// Ajith et al. (2008, PRD 77, 104017 / arXiv:0710.2335) IMRPhenomA non-spinning amplitude
// integrated against official Zenodo 16740128 (CC-BY-4.0) 128-bin harmonic-mean PSDs (dL = 1 Gpc).
double ajith08_snr_1gpc(const std::array<double, gwtc4::NPSD>& psd, double Mz, double eta, double f_lo = 20.0) {
    constexpr double MTSUN_S = 4.925490947641267e-6;
    constexpr double MPC_S = 3.0856775814913673e22 / 299792458.0;
    double Ms = Mz * MTSUN_S;
    double ds = 1000.0 * MPC_S;
    double fm = (0.29740 * eta * eta + 0.044810 * eta + 0.095560) / (PI * Ms);
    double fr = (0.59411 * eta * eta + 0.089794 * eta + 0.19111) / (PI * Ms);
    double sg = (0.50801 * eta * eta + 0.077515 * eta + 0.022369) / (PI * Ms);
    double fc = (0.84845 * eta * eta + 0.12848 * eta + 0.27299) / (PI * Ms);
    if (fc <= f_lo) return 0.0;
    double C = (std::pow(Ms, 5.0 / 6.0) * std::pow(fm, -7.0 / 6.0) / (ds * std::pow(PI, 2.0 / 3.0))) *
               std::sqrt(5.0 * eta / 24.0);
    double w_norm = (0.5 * PI * sg) * std::pow(fr / fm, -2.0 / 3.0);
    double sum = 0.0;
    double prev_f = 0.0, prev_y = 0.0;
    bool has_prev = false;
    for (int i = 0; i < gwtc4::NPSD; ++i) {
        double f = gwtc4::PSD_FREQ_HZ[i];
        if (f < f_lo) continue;
        double amp = 0.0;
        if (f < fm) amp = std::pow(f / fm, -7.0 / 6.0);
        else if (f < fr) amp = std::pow(f / fm, -2.0 / 3.0);
        else if (f < fc) {
            double df = f - fr;
            amp = w_norm * (sg / (2.0 * PI)) / (df * df + 0.25 * sg * sg);
        }
        double h = C * amp;
        double y = (h * h) / psd[i];
        if (has_prev) sum += 0.5 * (y + prev_y) * (f - prev_f);
        prev_f = f;
        prev_y = y;
        has_prev = true;
    }
    return std::sqrt(std::max(0.0, 4.0 * sum));
}

// Combined O1-O4a HL network detection probability from Zenodo 16740128 PSDs + Ajith (2008) + exact FC CDF.
// Returns effective time-weighted detection probability (multiplied by T_obs_yr inside N_exp integral).
double pdet_ajith08_o1234a_weighted(double m1, double m2, double z, double dl_gpc, double snr_thr = 10.0) {
    if (dl_gpc <= 0.0) return 1.0;
    double Mz = (1.0 + z) * (m1 + m2);
    double eta = (m1 * m2) / ((m1 + m2) * (m1 + m2));
    auto run_pd = [&](const std::array<double, gwtc4::NPSD>& pl, const std::array<double, gwtc4::NPSD>& ph) {
        double sl = ajith08_snr_1gpc(pl, Mz, eta);
        double sh = ajith08_snr_1gpc(ph, Mz, eta);
        double snet = std::hypot(sl, sh);
        if (snet <= 1e-30) return 0.0;
        return fc_cdf_exact(snr_thr * dl_gpc / snet);
    };
    double vt_sum =
        gwtc4::RUN_T_YR[0] * run_pd(gwtc4::PSD_O1_L, gwtc4::PSD_O1_H) +
        gwtc4::RUN_T_YR[1] * run_pd(gwtc4::PSD_O2_L, gwtc4::PSD_O2_H) +
        gwtc4::RUN_T_YR[2] * run_pd(gwtc4::PSD_O3_L, gwtc4::PSD_O3_H) +
        gwtc4::RUN_T_YR[3] * run_pd(gwtc4::PSD_O4a_L, gwtc4::PSD_O4a_H);
    return vt_sum; // units: yr * probability (multiply by dVc/dz/(1+z) * R(z))
}

// Empirical GWTC-4.0 (Zenodo 16740128, CC-BY-4.0) 3D Delta(VT)(M_tot, q, z_slice) lookup [Gpc^3 yr].
// sel_mode: 0 = GWTC4_INJ (primary, all spins eq.25, zero outside [1,1000] Msun),
//           1 = GWTC4_LOWSPIN (|s1|,|s2|<0.25),
//           2 = GWTC4_INJ_EXTRAP (Newtonian M_c^{5/2} inspiral extrapolation strictly below M_tot=2 Msun).
double gwtc4_dvt_lookup(double m1, double m2, int z_slice, int sel_mode, double& zbar_out) {
    double ma = std::max(m1, m2);
    double mb = std::min(m1, m2);
    double M = ma + mb;
    double q = mb / ma;
    const auto& tbl = (sel_mode == 1) ? gwtc4::DVT_LOWSPIN_GPC3YR : gwtc4::DVT_GPC3YR;

    auto bin_val = [&](int i, int j, int k) {
        return tbl[i * gwtc4::NQ * gwtc4::NZ + j * gwtc4::NZ + k];
    };
    auto zbar_val = [&](int i, int j, int k) {
        return gwtc4::ZBAR[i * gwtc4::NQ * gwtc4::NZ + j * gwtc4::NZ + k];
    };

    // Strict injection support check for modes 0 and 1
    if (sel_mode != 2) {
        if (mb < 1.0 || ma > 1000.0 || M < gwtc4::M_EDGES[0] || M >= gwtc4::M_EDGES[gwtc4::NM] || q < gwtc4::Q_EDGES[0]) {
            zbar_out = 0.5 * (gwtc4::Z_EDGES[z_slice] + gwtc4::Z_EDGES[z_slice + 1]);
            return 0.0;
        }
    } else {
        if (ma > 1000.0 || M >= gwtc4::M_EDGES[gwtc4::NM] || q < gwtc4::Q_EDGES[0]) {
            zbar_out = 0.5 * (gwtc4::Z_EDGES[z_slice] + gwtc4::Z_EDGES[z_slice + 1]);
            return 0.0;
        }
        // Newtonian inspiral extrapolation M_c^{5/2} strictly below M_tot = 2.0 Msun
        if (M < gwtc4::M_EDGES[0] || mb < 1.0) {
            if (M < 4.0) {
                int j = 0;
                while (j + 1 < gwtc4::NQ && q >= gwtc4::Q_EDGES[j + 1]) ++j;
                double v0 = bin_val(0, j, z_slice);
                if (v0 <= 0.0) {
                    // Fallback to highest q bin if extreme q bin has 0 found at M~2
                    for (int jj = gwtc4::NQ - 1; jj >= 0; --jj) {
                        if (bin_val(0, jj, z_slice) > 0.0) {
                            v0 = bin_val(0, jj, z_slice);
                            j = jj;
                            break;
                        }
                    }
                }
                zbar_out = zbar_val(0, j, z_slice);
                double M_ref = std::sqrt(gwtc4::M_EDGES[0] * gwtc4::M_EDGES[1]);
                double mc = std::pow(ma * mb, 0.6) / std::pow(M, 0.2);
                double q_ref = 0.5 * (gwtc4::Q_EDGES[j] + std::min(1.0, gwtc4::Q_EDGES[j + 1]));
                double m1_r = M_ref / (1.0 + q_ref), m2_r = M_ref * q_ref / (1.0 + q_ref);
                double mc_ref = std::pow(m1_r * m2_r, 0.6) / std::pow(M_ref, 0.2);
                return v0 * std::pow(mc / mc_ref, 2.5);
            }
            zbar_out = 0.5 * (gwtc4::Z_EDGES[z_slice] + gwtc4::Z_EDGES[z_slice + 1]);
            return 0.0;
        }
    }

    int j = 0;
    while (j + 1 < gwtc4::NQ && q >= gwtc4::Q_EDGES[j + 1]) ++j;
    double lM = std::log(M);
    int i0 = 0;
    while (i0 + 1 < gwtc4::NM && M >= gwtc4::M_EDGES[i0 + 1]) ++i0;
    zbar_out = zbar_val(i0, j, z_slice);

    // Smooth log-linear interpolation in ln(M) and linear interpolation in q between adjacent bin centers
    // (eliminates discrete bin-edge jumps in Gauss-Hermite quadrature when both neighbors are positive).
    auto interp_M = [&](int jj) {
        double v_cur = bin_val(i0, jj, z_slice);
        double lc_cur = 0.5 * (std::log(gwtc4::M_EDGES[i0]) + std::log(gwtc4::M_EDGES[i0 + 1]));
        int i_nb = (lM < lc_cur) ? (i0 - 1) : (i0 + 1);
        if (i_nb >= 0 && i_nb < gwtc4::NM) {
            double v_nb = bin_val(i_nb, jj, z_slice);
            if (v_cur > 0.0 && v_nb > 0.0) {
                double lc_nb = 0.5 * (std::log(gwtc4::M_EDGES[i_nb]) + std::log(gwtc4::M_EDGES[i_nb + 1]));
                double t = std::clamp((lM - lc_cur) / (lc_nb - lc_cur), 0.0, 1.0);
                return std::exp((1.0 - t) * std::log(v_cur) + t * std::log(v_nb));
            }
        }
        return v_cur;
    };
    double vm_cur = interp_M(j);
    double qc_cur = 0.5 * (gwtc4::Q_EDGES[j] + std::min(1.0, gwtc4::Q_EDGES[j + 1]));
    int j_nb = (q < qc_cur) ? (j - 1) : (j + 1);
    if (j_nb >= 0 && j_nb < gwtc4::NQ) {
        double vm_nb = interp_M(j_nb);
        if (vm_cur > 0.0 && vm_nb > 0.0) {
            double qc_nb = 0.5 * (gwtc4::Q_EDGES[j_nb] + std::min(1.0, gwtc4::Q_EDGES[j_nb + 1]));
            double s = std::clamp((q - qc_cur) / (qc_nb - qc_cur), 0.0, 1.0);
            return (1.0 - s) * vm_cur + s * vm_nb;
        }
    }
    return vm_cur;
}

// Compute expected detections N_exp assuming zero PBH events in the catalogue (N_exp = -ln 0.05)
// using official public GWTC-4.0 (Zenodo 16740128) sensitivity data (modes 0-2) or PSD+Ajith08+FC (mode 3).
struct ModelMetrics {
    double N_exp_total = 0.0;
    double N_exp_E2 = 0.0;
    double N_exp_E3 = 0.0;
    double N_exp_L2 = 0.0;
    double N_exp_L3 = 0.0;
    double R0_total = 0.0;
    double R0_E2 = 0.0;
    double R0_E3 = 0.0;
    double R0_L2 = 0.0;
    double R0_L3 = 0.0;
    double f_end = 0.0;
    double mean_end = 0.0;
    double eta_b = 0.0;
    double l3_depletion_frac = 0.0;
    double hardening_boost_mean = 1.0;
    double out_of_support_rate_frac = 0.0;
};

// Model types:
//   0 = Fixed mass (no accretion, constant 1+xi=C_cl applied to early channels via C_cl^-1 R(C_cl f))
//   1 = Raw separable (no baryon depletion, no hardening, frozen S_E/S_L at f0)
//   2 = Matched separable (same baryon depletion, same hardening, frozen S_E/S_L at f0 & initial mass)
//   3 = Coupled Jeans (same depletion, Jeans aM=const hardening, evolved S_E/S_L/Fbar/late)
//   4 = Coupled ZeroL (same depletion, zero-L a mu^2 M=const hardening, evolved S_E/S_L/Fbar/late)
// sel_mode:
//   0 = GWTC4_INJ (primary, Zenodo 16740128 CC-BY-4.0)
//   1 = GWTC4_LOWSPIN (|s1|,|s2|<0.25)
//   2 = GWTC4_INJ_EXTRAP (M_c^{5/2} extrapolation below M_tot=2 Msun)
//   3 = AJITH08_PSD_FC (zero-free-parameter Zenodo 16740128 PSDs + Ajith 2008 + exact FC CDF)
ModelMetrics evaluate_model(
    double mc_num, double sigma, double f0,
    int model_type, int acc_mode, double lam_edd, double z_cut, double C_cl,
    bool use_Fbar, bool include_late, int n_m = 28, int n_z = 20, int n_ode = 400, int sel_mode = 0
) {
    ModelMetrics out;
    bool self_dep = (model_type != 1);
    int eff_acc = (model_type == 0) ? 0 : acc_mode;
    AccretionState st = evolve_population(mc_num, sigma, f0, z_cut, eff_acc, lam_edd, self_dep, n_m, n_ode);
    out.f_end = st.f_end;
    out.mean_end = st.mean_end;
    out.eta_b = st.eta_b;

    // Initial u0 nodes for Fbar interpolation
    std::vector<double> hx, hw;
    gauss_hermite(n_m, hx, hw);
    std::vector<double> u0(n_m);
    for (int i = 0; i < n_m; ++i) u0[i] = std::sqrt(2.0) * sigma * hx[i];

    // Early binaries are formed at matter-radiation equality (z~3402), BEFORE post-recombination
    // accretion. Therefore:
    //  - Early binary number density, S_E, and early 3-body Fbar are conserved from initial (f0, m0, sigma).
    //  - Accretion shifts the observed merger masses (m1, m2) in p_det, hardens early orbits by H_tau,
    //    and in Model_C (coupled) feeds back onto late halo disruption S_L(t; f_end) [whereas matched
    //    separable Model_S_mat keeps S_L frozen at initial f0 while matching baryon depletion & hardening].
    //  - Late virialized-halo channels (L2, L3) form after accretion and depend on evolved (f_end, m_end, psi_end).
    std::vector<std::vector<double>> Fbar(n_m, std::vector<double>(n_m, 1.0));
    if (use_Fbar) {
        static double last_sig = -1.0;
        static int last_nm = -1;
        static std::vector<std::vector<double>> cached_fb;
        if (last_sig != sigma || last_nm != n_m) {
            cached_fb.assign(n_m, std::vector<double>(n_m, 1.0));
            for (int i = 0; i < n_m; ++i) {
                for (int j = i; j < n_m; ++j) {
                    double val = Fbar_lognormal_GL(st.m0[i], st.m0[j], mc_num, sigma, 32);
                    cached_fb[i][j] = val;
                    cached_fb[j][i] = val;
                }
            }
            last_sig = sigma;
            last_nm = n_m;
        }
        Fbar = cached_fb;
    }

    // Initial mass-fraction weights psi0_i (conserved binary-number Jacobian for early channels)
    std::vector<double> psi0_i(n_m);
    // Evolved mass-fraction weights psi_end_i (for late halo channels formed after accretion)
    std::vector<double> psi_end_i(n_m);
    for (int i = 0; i < n_m; ++i) {
        psi0_i[i] = st.w_num[i] * st.m0[i] / st.mean0;
        double mv = (model_type == 0) ? st.m0[i] : st.m_end[i];
        double mm = (model_type == 0) ? st.mean0 : st.mean_end;
        psi_end_i[i] = st.w_num[i] * mv / mm;
    }

    static std::vector<double> glx_z, glw_z, glx_d, glw_d;
    if ((int)glx_z.size() != n_z) gauss_legendre(n_z, glx_z, glw_z);
    if (glx_d.empty()) gauss_legendre(64, glx_d, glw_d);

    double z_max = 3.0;
    double half_z = 0.5 * z_max, mid_z = 0.5 * z_max;

    double f_late = (model_type == 0) ? f0 : st.f_end;
    double m_late = (model_type == 0) ? st.mean0 : st.mean_end;
    // S_L uses evolved f_end in coupled models (3, 4), frozen f0 in fixed/separable models (0, 1, 2)
    double f_SL = (model_type == 3 || model_type == 4) ? st.f_end : f0;
    // S_E always uses initial (f0, mean0, exp(sigma^2)) at matter-radiation equality
    double f_SE = f0;
    double m_SE = st.mean0;
    double m2r_SE = std::exp(sigma * sigma);

    // Mean orbital hardening factor on E2 rate: H_tau^(3/37)
    double boost_sum = 0.0, w_boost = 0.0;
    for (int i = 0; i < n_m; ++i) {
        double rm = st.m_end[i] / st.m0[i];
        double hb = (model_type == 4) ? std::pow(rm, 15.0) : std::pow(rm, 7.0);
        boost_sum += st.w_num[i] * std::pow(hb, 3.0 / 37.0);
        w_boost += st.w_num[i];
    }
    out.hardening_boost_mean = boost_sum / w_boost;

    // Precompute SEContext using initial (mean0, exp(sigma^2)), local fraction C_cl * f0 (per arXiv:2404.08416v2
    // constant 1+xi = C_cl rescaling R_early(f) -> C_cl^-1 R_early(C_cl f)), and initial pair mass M0.
    // Global cosmic baryon depletion eta_b in evolve_population uses global f0 (not C_cl * f0).
    SEContext se_ctx = make_se_context(m_SE, m2r_SE, f_SE, C_cl);
    std::vector<std::vector<double>> se_mat(n_m, std::vector<double>(n_m, 0.0));
    for (int i = 0; i < n_m; ++i) {
        for (int j = i; j < n_m; ++j) {
            double sv = S_E_eval(se_ctx, st.m0[i] + st.m0[j]);
            se_mat[i][j] = sv;
            se_mat[j][i] = sv;
        }
    }

    // Evaluate z=0 differential rates and (for sel_mode==3) PSD+Ajith08+FC N_exp integrand at redshift z
    double oos_rate = 0.0;
    auto rates_at_z = [&](double z, bool track_oos, double& rE2, double& rE3, double& rL2, double& rL3, double& n_det_integrand, double& detE2, double& detE3, double& detL2, double& detL3) {
        double t_gyr = cosmic_age_gyr(z);
        double tr = t_gyr / T0_GYR;
        // S_L is NOT rescaled by early-scale constant 1+xi = C_cl (arXiv:2404.08416v2)
        double sl = S_L_factor(t_gyr, f_SL);
        double dl_z = (z > 0.0 && sel_mode == 3) ? luminosity_dist_gpc(z, glx_d, glw_d) : 0.0;
        double dvdz = (z > 0.0 && sel_mode == 3) ? (dVc_dz_gpc3(z, glx_d, glw_d) / (1.0 + z)) : 0.0;
        double e2 = 0.0, e3 = 0.0, l2 = 0.0, l3 = 0.0;
        double d_e2 = 0.0, d_e3 = 0.0, d_l2 = 0.0, d_l3 = 0.0;
        double f3_pref = 7.9e4 * (1.0 / (28.0 / 9.0 - 1.0)) * K_HARD_ALPHA1;
        // Constant 1+xi = C_cl early-binary rescaling (arXiv:2404.08416v2): R_early(f) -> C_cl^-1 * R_early(C_cl * f)
        // Gives C_cl^(16/37) * f0^(53/37) for E2^(0) and C_cl^(214/259) * f0^(473/259) for E3 (gamma=1).
        double c_e2_pref = 1.6e6 * (1.0 / C_cl) * std::pow(C_cl * f0, 53.0 / 37.0) * std::pow(tr, -34.0 / 37.0) * sl;
        double c_e3_pref = f3_pref * (1.0 / C_cl) * std::pow(C_cl * f0, 473.0 / 259.0) * std::pow(tr, -6.0 / 7.0) * std::pow(st.mean0, -27.0 / 37.0);
        // Late halo channels form after accretion => use evolved f_late, m_late, psi_end_i.
        // Late virialized-halo density enhancements delta_eff are NOT multiplied by early constant C_cl.
        double d_eff2 = 1.0e5;
        double d_eff3 = 1.0e7;
        double c_l2_pref = 3.4e-6 * f_late * f_late * d_eff2;
        double c_l3_pref = 1.3e-16 * std::exp(-6.0) * f_late * f_late * f_late * d_eff3 * d_eff3 * std::pow(tr, 2.0 / 7.0);

        for (int i = 0; i < n_m; ++i) {
            double m10 = st.m0[i];
            double m1 = (model_type == 0) ? m10 : st.m_end[i];
            double rm1 = m1 / m10;
            for (int j = 0; j < n_m; ++j) {
                double m20 = st.m0[j];
                double m2 = (model_type == 0) ? m20 : st.m_end[j];
                double rm2 = m2 / m20;
                double M0 = m10 + m20;
                double eta0 = (m10 * m20) / (M0 * M0);
                double M = m1 + m2;
                double eta = (m1 * m2) / (M * M);
                double pw0 = psi0_i[i] * psi0_i[j];
                double pwL = psi_end_i[i] * psi_end_i[j];

                double h_fac_e2 = 1.0;
                double h_fac_e3 = 1.0;
                if (model_type == 2 || model_type == 3) {
                    double Htau = (rm1 * rm2) * std::pow(M / M0, 5.0);
                    h_fac_e2 = std::pow(Htau, 3.0 / 37.0);
                    h_fac_e3 = std::pow(Htau, 1.0 / 7.0);
                } else if (model_type == 4) {
                    double Htau = std::pow(rm1 * rm2, 9.0) * std::pow(M / M0, -3.0);
                    h_fac_e2 = std::pow(Htau, 3.0 / 37.0);
                    h_fac_e3 = std::pow(Htau, 1.0 / 7.0);
                }

                // Early 2-body (formation params at z_eq * hardening * late disruption S_L)
                double se = se_mat[i][j];
                double re2 = c_e2_pref * std::pow(eta0, -34.0 / 37.0) * std::pow(M0, -32.0 / 37.0) * se * h_fac_e2 * pw0;

                // Early 3-body (formation params at z_eq * exact Fbar * hardening)
                double re3 = c_e3_pref * std::pow(M0 / (2.0 * st.mean0), -13243.0 / 2331.0) *
                             std::pow(4.0 * eta0, -10.0 / 7.0) * Fbar[i][j] * h_fac_e3 * pw0;
                if (!std::isfinite(re3)) re3 = 0.0;

                // Late virialized halo channels (arXiv:2607.06737 Eqs. 19-21, evolved population)
                double rl2 = 0.0, rl3 = 0.0;
                if (include_late) {
                    rl2 = c_l2_pref * std::pow(eta, -5.0 / 7.0) * pwL;
                    double kappa = (m_late / (2.0 * eta * M)) * 5.0;
                    rl3 = c_l3_pref * std::pow(eta, -5.0 / 7.0) *
                          std::pow(M, 19.0 / 7.0) * L3_hardness_F(kappa, 2.0) * pwL;
                }

                e2 += re2;
                e3 += re3;
                l2 += rl2;
                l3 += rl3;
                if (track_oos) {
                    double ma = std::max(m1, m2), mb = std::min(m1, m2);
                    if (mb < 1.0 || ma > 1000.0 || M < gwtc4::M_EDGES[0] || M >= gwtc4::M_EDGES[gwtc4::NM] || mb / ma < gwtc4::Q_EDGES[0]) {
                        oos_rate += (re2 + re3 + rl2 + rl3);
                    }
                }

                if (z > 0.0 && sel_mode == 3) {
                    // Independent zero-free-parameter Ajith08 + Zenodo 16740128 PSDs + exact FC CDF
                    double vt_fac = dvdz * pdet_ajith08_o1234a_weighted(m1, m2, z, dl_z, 10.0);
                    if (vt_fac > 0.0) {
                        d_e2 += vt_fac * re2;
                        d_e3 += vt_fac * re3;
                        d_l2 += vt_fac * rl2;
                        d_l3 += vt_fac * rl3;
                    }
                }
            }
        }
        rE2 = e2; rE3 = e3; rL2 = l2; rL3 = l3;
        detE2 = d_e2; detE3 = d_e3; detL2 = d_l2; detL3 = d_l3;
        n_det_integrand = d_e2 + d_e3 + d_l2 + d_l3;
    };

    double dummy = 0.0;
    rates_at_z(0.0, true, out.R0_E2, out.R0_E3, out.R0_L2, out.R0_L3, dummy, dummy, dummy, dummy, dummy);
    out.R0_total = out.R0_E2 + out.R0_E3 + out.R0_L2 + out.R0_L3;
    out.out_of_support_rate_frac = (out.R0_total > 0.0) ? (oos_rate / out.R0_total) : 0.0;

    if (sel_mode == 3) {
        // Integrate N_exp over z in [0, 3.0] via Gauss-Legendre for PSD+Ajith08+FC cross-check
        for (int k = 0; k < n_z; ++k) {
            double z = mid_z + half_z * glx_z[k];
            double r2, r3, rl2, rl3, nt, d2, d3, dl2, dl3;
            rates_at_z(z, false, r2, r3, rl2, rl3, nt, d2, d3, dl2, dl3);
            double w = half_z * glw_z[k];
            out.N_exp_E2 += w * d2;
            out.N_exp_E3 += w * d3;
            out.N_exp_L2 += w * dl2;
            out.N_exp_L3 += w * dl3;
        }
    } else {
        // Exact sum over the 6 GWTC-4.0 (Zenodo 16740128) redshift slices using per-bin weighted mean zbar
        double f3_pref = 7.9e4 * (1.0 / (28.0 / 9.0 - 1.0)) * K_HARD_ALPHA1;
        double d_eff2 = 1.0e5, d_eff3 = 1.0e7;
        double c_l2_pref = 3.4e-6 * f_late * f_late * d_eff2;
        double c_e2_base = 1.6e6 * (1.0 / C_cl) * std::pow(C_cl * f0, 53.0 / 37.0);
        double c_e3_base = f3_pref * (1.0 / C_cl) * std::pow(C_cl * f0, 473.0 / 259.0) * std::pow(st.mean0, -27.0 / 37.0);
        double c_l3_base = 1.3e-16 * std::exp(-6.0) * f_late * f_late * f_late * d_eff3 * d_eff3;

        for (int i = 0; i < n_m; ++i) {
            double m10 = st.m0[i];
            double m1 = (model_type == 0) ? m10 : st.m_end[i];
            double rm1 = m1 / m10;
            for (int j = 0; j < n_m; ++j) {
                double m20 = st.m0[j];
                double m2 = (model_type == 0) ? m20 : st.m_end[j];
                double rm2 = m2 / m20;
                double M0 = m10 + m20;
                double eta0 = (m10 * m20) / (M0 * M0);
                double M = m1 + m2;
                double eta = (m1 * m2) / (M * M);
                double pw0 = psi0_i[i] * psi0_i[j];
                double pwL = psi_end_i[i] * psi_end_i[j];

                double h_fac_e2 = 1.0, h_fac_e3 = 1.0;
                if (model_type == 2 || model_type == 3) {
                    double Htau = (rm1 * rm2) * std::pow(M / M0, 5.0);
                    h_fac_e2 = std::pow(Htau, 3.0 / 37.0);
                    h_fac_e3 = std::pow(Htau, 1.0 / 7.0);
                } else if (model_type == 4) {
                    double Htau = std::pow(rm1 * rm2, 9.0) * std::pow(M / M0, -3.0);
                    h_fac_e2 = std::pow(Htau, 3.0 / 37.0);
                    h_fac_e3 = std::pow(Htau, 1.0 / 7.0);
                }

                double re2_0 = c_e2_base * std::pow(eta0, -34.0 / 37.0) * std::pow(M0, -32.0 / 37.0) * se_mat[i][j] * h_fac_e2 * pw0;
                double re3_0 = c_e3_base * std::pow(M0 / (2.0 * st.mean0), -13243.0 / 2331.0) *
                               std::pow(4.0 * eta0, -10.0 / 7.0) * Fbar[i][j] * h_fac_e3 * pw0;
                if (!std::isfinite(re3_0)) re3_0 = 0.0;
                double rl2_0 = include_late ? (c_l2_pref * std::pow(eta, -5.0 / 7.0) * pwL) : 0.0;
                double rl3_0 = 0.0;
                if (include_late) {
                    double kappa = (m_late / (2.0 * eta * M)) * 5.0;
                    rl3_0 = c_l3_base * std::pow(eta, -5.0 / 7.0) * std::pow(M, 19.0 / 7.0) * L3_hardness_F(kappa, 2.0) * pwL;
                }

                for (int k = 0; k < gwtc4::NZ; ++k) {
                    double zb = 0.0;
                    double dvt = gwtc4_dvt_lookup(m1, m2, k, sel_mode, zb);
                    if (dvt <= 0.0) continue;
                    double t_gyr = cosmic_age_gyr(zb);
                    double tr = t_gyr / T0_GYR;
                    double sl = S_L_factor(t_gyr, f_SL);
                    out.N_exp_E2 += dvt * re2_0 * std::pow(tr, -34.0 / 37.0) * sl;
                    out.N_exp_E3 += dvt * re3_0 * std::pow(tr, -6.0 / 7.0);
                    out.N_exp_L2 += dvt * rl2_0;
                    out.N_exp_L3 += dvt * rl3_0 * std::pow(tr, 2.0 / 7.0);
                }
            }
        }
    }
    out.N_exp_total = out.N_exp_E2 + out.N_exp_E3 + out.N_exp_L2 + out.N_exp_L3;

    // Number depletion check: R_L3(0) * t0 / n_PBH (comoving n_PBH = f_late * rho_DM0 / m_late = f0 * rho_DM0 / mean0)
    double n_pbh_gpc3 = (f_late * (RHO_DM0 * GPC_M * GPC_M * GPC_M / M_SUN)) / m_late;
    out.l3_depletion_frac = (n_pbh_gpc3 > 0.0) ? (out.R0_L3 * T0_GYR * 1.0e9 / n_pbh_gpc3) : 0.0;
    return out;
}

// Solve proxy N_exp(f0) = target (e.g., -ln(0.05) = 2.99573227 assuming zero PBH events in the
// catalogue with no catalogue data used, or 3.0 for sensitivity contour)
// via bisection in log10(f0) over [-11, 0]. Returns 1.0 if even f0=1 produces < target.
ModelMetrics solve_f_bound(
    double mc_num, double sigma, double target_N,
    int model_type, int acc_mode, double lam_edd, double z_cut, double C_cl,
    bool use_Fbar, bool include_late, double& f_out, bool& capped_at_1,
    int n_m = 20, int n_z = 16, int n_ode = 200, int sel_mode = 0
) {
    ModelMetrics hi = evaluate_model(mc_num, sigma, 1.0, model_type, acc_mode, lam_edd, z_cut, C_cl, use_Fbar, include_late, n_m, n_z, n_ode, sel_mode);
    if (hi.N_exp_total < target_N) {
        f_out = 1.0;
        capped_at_1 = true;
        return hi;
    }
    capped_at_1 = false;
    double lo_log = -11.0, hi_log = 0.0;
    ModelMetrics mlo = evaluate_model(mc_num, sigma, std::pow(10.0, lo_log), model_type, acc_mode, lam_edd, z_cut, C_cl, use_Fbar, include_late, n_m, n_z, n_ode, sel_mode);
    if (mlo.N_exp_total >= target_N) {
        f_out = std::pow(10.0, lo_log);
        return mlo;
    }
    ModelMetrics mid_m;
    for (int it = 0; it < 34; ++it) {
        double mid_log = 0.5 * (lo_log + hi_log);
        double f_mid = std::pow(10.0, mid_log);
        mid_m = evaluate_model(mc_num, sigma, f_mid, model_type, acc_mode, lam_edd, z_cut, C_cl, use_Fbar, include_late, n_m, n_z, n_ode, sel_mode);
        if (mid_m.N_exp_total >= target_N) {
            hi_log = mid_log;
        } else {
            lo_log = mid_log;
        }
        if (hi_log - lo_log < 1e-5) break;
    }
    f_out = std::pow(10.0, 0.5 * (lo_log + hi_log));
    return evaluate_model(mc_num, sigma, f_out, model_type, acc_mode, lam_edd, z_cut, C_cl, use_Fbar, include_late, n_m, n_z, n_ode, sel_mode);
}

std::string fmt(double v) {
    if (!std::isfinite(v)) return "null";
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <output_json_path>\n";
        return 2;
    }
    std::vector<double> glx64, glw64;
    gauss_legendre(64, glx64, glw64);

    std::ostringstream o;
    o << "{\n";
    o << "  \"schema\": \"pc2272_cpp17_results_v3\",\n";
    o << "  \"methodology_notes\": {\n";
    o << "    \"selection_source\": \"Official public LVK GWTC-4.0 Cumulative Search Sensitivity Estimates (Zenodo 16740128, DOI: 10.5281/zenodo.16740128, CC-BY-4.0), mixture-semi_o1_o2-real_o3_o4a-cartesian_spins_20250503134659UTC.hdf (MD5 6159fcfc4f8c2ca3f100c8ddb656e584), T_obs = 2.123026 yr, 1,065,922 found injections (O1+O2 semianalytic SNR_net > 10 OR O3+O4a real FAR < 1/yr). Zero hand-chosen taper constants.\",\n";
    o << "    \"uses_public_sensitivity_data\": true,\n";
    o << "    \"zenodo_record_id\": 16740128,\n";
    o << "    \"uses_event_level_catalogue_likelihood\": false,\n";
    o << "    \"assumes_zero_pbh_events_in_catalogue\": true,\n";
    o << "    \"f95_proxy_meaning\": \"Upper-bound estimates using public GWTC-4.0 O1-O4a injection sensitivity assuming zero PBH events in the GWTC-4.0 catalogue (N_exp = -ln(0.05) = 2.995732273553991); no event-level ABH+PBH hierarchical likelihood is fitted.\",\n";
    o << "    \"clustering_prescription\": \"Constant 1+xi = C_cl on early binary-formation scales per arXiv:2404.08416v2: R_E2^(0)(f) -> C_cl^-1 R_E2^(0)(C_cl f), S_E(f) -> S_E(C_cl f) (with Nbar=(M/<m>)*C_cl*f/(C_cl*f+sigma_M)), and R_E3(f) -> C_cl^-1 R_E3(C_cl f). Late halo disruption S_L(t; f_SL), late virialized-halo channels L2/L3 (d_eff2=1e5, d_eff3=1e7), and global baryon depletion eta_b(f0) are NOT rescaled by C_cl.\"\n";
    o << "  },\n";
    o << "  \"cosmology\": {\n";
    o << "    \"H0_kms_mpc\": " << fmt(H0_KMS_MPC) << ",\n";
    o << "    \"Omega_m\": " << fmt(OMEGA_M) << ",\n";
    o << "    \"Omega_c\": " << fmt(OMEGA_C) << ",\n";
    o << "    \"Omega_b\": " << fmt(OMEGA_B) << ",\n";
    o << "    \"Omega_L\": " << fmt(OMEGA_L) << ",\n";
    o << "    \"sigma_M_sq\": " << fmt(SIGMA_M_SQ) << ",\n";
    o << "    \"t0_gyr\": " << fmt(T0_GYR) << ",\n";
    o << "    \"dL_z0p1_gpc\": " << fmt(luminosity_dist_gpc(0.1, glx64, glw64)) << ",\n";
    o << "    \"dL_z1_gpc\": " << fmt(luminosity_dist_gpc(1.0, glx64, glw64)) << ",\n";
    o << "    \"dL_z2_gpc\": " << fmt(luminosity_dist_gpc(2.0, glx64, glw64)) << ",\n";
    o << "    \"dL_z15_gpc\": " << fmt(luminosity_dist_gpc(15.0, glx64, glw64)) << "\n";
    o << "  },\n";

    // 1. Primitive cross-check block for 80-dps Python/Arb verification
    o << "  \"primitives\": {\n";
    o << "    \"Fbar_sig0p6_r0p5\": " << fmt(Fbar_lognormal_GL(0.5 * std::exp(0.18), 0.5 * std::exp(0.18), 1.0, 0.6, 64)) << ",\n";
    o << "    \"Fbar_sig0p6_r1p0\": " << fmt(Fbar_lognormal_GL(1.0 * std::exp(0.18), 1.0 * std::exp(0.18), 1.0, 0.6, 64)) << ",\n";
    o << "    \"Fbar_sig0p6_r3p0\": " << fmt(Fbar_lognormal_GL(3.0 * std::exp(0.18), 3.0 * std::exp(0.18), 1.0, 0.6, 64)) << ",\n";
    o << "    \"Fbar_sig0p6_r0p5_gl128\": " << fmt(Fbar_lognormal_GL(0.5 * std::exp(0.18), 0.5 * std::exp(0.18), 1.0, 0.6, 128)) << ",\n";
    o << "    \"Fbar_sig0p6_r3p0_gl128\": " << fmt(Fbar_lognormal_GL(3.0 * std::exp(0.18), 3.0 * std::exp(0.18), 1.0, 0.6, 128)) << ",\n";
    o << "    \"SE_f1e-3_M20_m2r1\": " << fmt(S_E_analytic(20.0, 10.0, 1.0, 1e-3, 1.0)) << ",\n";
    o << "    \"SE_f1e-2_M20_m2r1p43\": " << fmt(S_E_analytic(20.0, 10.0, std::exp(0.36), 1e-2, 1.0)) << ",\n";
    o << "    \"SE_f1e-1_M20_m2r1p43\": " << fmt(S_E_analytic(20.0, 10.0, std::exp(0.36), 1e-1, 1.0)) << ",\n";
    o << "    \"SE_cl10_f1e-3_M20_m2r1p43\": " << fmt(S_E_analytic(20.0, 10.0, std::exp(0.36), 1e-3, 10.0)) << ",\n";
    o << "    \"SE_f1_M20_m2r1p43\": " << fmt(S_E_analytic(20.0, 10.0, std::exp(0.36), 1.0, 1.0)) << ",\n";
    o << "    \"SL_z0_f1e-3\": " << fmt(S_L_factor(T0_GYR, 1e-3)) << ",\n";
    o << "    \"SL_z0_f1e-2\": " << fmt(S_L_factor(T0_GYR, 1e-2)) << ",\n";
    o << "    \"SL_z0_f1e-1\": " << fmt(S_L_factor(T0_GYR, 1e-1)) << ",\n";
    o << "    \"SL_z0_f1\": " << fmt(S_L_factor(T0_GYR, 1.0)) << ",\n";
    o << "    \"L3_F_k5_ga2\": " << fmt(L3_hardness_F(5.0, 2.0)) << ",\n";
    o << "    \"rom08_lam_beta1e-8\": " << fmt(rom08_lambda(1e-4, 999.0, 5.74, 0.0)) << ",\n";
    o << "    \"rom08_lam_M100_z100\": " << fmt(rom08_lambda(100.0, 100.0, 5.74, 2e-4)) << ",\n";
    o << "    \"pr_supp_static_25\": " << fmt(pr_suppression_factor(0.0, 1.0, 25.0)) << ",\n";
    o << "    \"K_hard_alpha1\": " << fmt(K_HARD_ALPHA1) << ",\n";
    o << "    \"ajith08_O4aL_snr1gpc_Mz60_q1\": " << fmt(ajith08_snr_1gpc(gwtc4::PSD_O4a_L, 60.0, 0.25, 20.0)) << ",\n";
    o << "    \"fc_cdf_exact_w0p5\": " << fmt(fc_cdf_exact(0.5)) << "\n";
    o << "  },\n";

    // 2. Main 20-point grid: M_c in {1, 3, 10, 30, 100}, sigma in {0.05, 0.3, 0.6, 1.0}
    // Regimes: PR (baryon-viable), BHL_0p10 (baryon-viable), BHL_1p0_dep (depletion-capped sensitivity study)
    const double target_95 = -std::log(0.05); // 2.99573227355...
    const std::vector<double> mcs = {1.0, 3.0, 10.0, 30.0, 100.0};
    const std::vector<double> sigs = {0.05, 0.3, 0.6, 1.0};

    o << "  \"grid_20\": [\n";
    bool first_g = true;
    for (double mc : mcs) {
        for (double sig : sigs) {
            if (!first_g) o << ",\n";
            first_g = false;
            double f0_fix, f_pr_c, f_pr_sm, f_b01_c, f_b01_sm, f_b01_zl, f_b1_c, f_b1_sm;
            bool c_fix, c_prc, c_prsm, c_b01c, c_b01sm, c_b01zl, c_b1c, c_b1sm;

            auto m_fix = solve_f_bound(mc, sig, target_95, 0, 0, 0.1, 7.0, 1.0, true, true, f0_fix, c_fix);
            auto m_prc = solve_f_bound(mc, sig, target_95, 3, 2, 1.0, 7.0, 1.0, true, true, f_pr_c, c_prc);
            (void)solve_f_bound(mc, sig, target_95, 2, 2, 1.0, 7.0, 1.0, true, true, f_pr_sm, c_prsm);

            auto m_b01c = solve_f_bound(mc, sig, target_95, 3, 1, 0.10, 7.0, 1.0, true, true, f_b01_c, c_b01c);
            (void)solve_f_bound(mc, sig, target_95, 2, 1, 0.10, 7.0, 1.0, true, true, f_b01_sm, c_b01sm);
            (void)solve_f_bound(mc, sig, target_95, 4, 1, 0.10, 7.0, 1.0, true, true, f_b01_zl, c_b01zl);

            // Extreme sensitivity study (lambda_Edd = 1.0, depletion-regulated)
            auto m_b1c = solve_f_bound(mc, sig, 3.0, 3, 1, 1.0, 7.0, 1.0, true, true, f_b1_c, c_b1c);
            (void)solve_f_bound(mc, sig, 3.0, 2, 1, 1.0, 7.0, 1.0, true, true, f_b1_sm, c_b1sm);

            double e3_share_b01 = (m_b01c.R0_total > 0.0) ? (m_b01c.R0_E3 / m_b01c.R0_total) : 0.0;
            double e3_share_b1 = (m_b1c.R0_total > 0.0) ? (m_b1c.R0_E3 / m_b1c.R0_total) : 0.0;
            double late_share_b01 = (m_b01c.R0_total > 0.0) ? ((m_b01c.R0_L2 + m_b01c.R0_L3) / m_b01c.R0_total) : 0.0;

            o << "    {\"mc_num\": " << fmt(mc) << ", \"sigma\": " << fmt(sig)
              << ", \"mean0\": " << fmt(mc * std::exp(0.5 * sig * sig))
              << ", \"f95_proxy_fixed\": " << fmt(f0_fix) << ", \"cap_fix\": " << (c_fix ? "true" : "false")
              << ", \"f95_proxy_PR_C\": " << fmt(f_pr_c) << ", \"f95_proxy_PR_Smat\": " << fmt(f_pr_sm)
              << ", \"ratio_PR_C_over_fix\": " << fmt(f_pr_c / f0_fix)
              << ", \"eta_b_PR\": " << fmt(m_prc.eta_b)
              << ", \"f95_proxy_BHL0p1_C_jeans\": " << fmt(f_b01_c)
              << ", \"f95_proxy_BHL0p1_Smat\": " << fmt(f_b01_sm)
              << ", \"f95_proxy_BHL0p1_C_zeroL\": " << fmt(f_b01_zl)
              << ", \"ratio_BHL0p1_jeans_over_fix\": " << fmt(f_b01_c / f0_fix)
              << ", \"ratio_BHL0p1_jeans_over_Smat\": " << fmt(f_b01_c / f_b01_sm)
              << ", \"ratio_BHL0p1_zeroL_over_jeans\": " << fmt(f_b01_zl / f_b01_c)
              << ", \"eta_b_BHL0p1\": " << fmt(m_b01c.eta_b)
              << ", \"baryon_viable_BHL0p1\": " << (m_b01c.eta_b < 0.10 ? "true" : "false")
              << ", \"e3_share_BHL0p1\": " << fmt(e3_share_b01)
              << ", \"late_share_BHL0p1\": " << fmt(late_share_b01)
              << ", \"l3_depl_BHL0p1\": " << fmt(m_b01c.l3_depletion_frac)
              << ", \"l3_depl_consistent_BHL0p1\": " << (m_b01c.l3_depletion_frac < 0.01 ? "true" : "false")
              << ", \"mean_end_BHL0p1\": " << fmt(m_b01c.mean_end)
              << ", \"f3_proxy_BHL1p0_dep_C\": " << fmt(f_b1_c)
              << ", \"f3_proxy_BHL1p0_dep_Smat\": " << fmt(f_b1_sm)
              << ", \"ratio_BHL1p0_dep_over_fix\": " << fmt(f_b1_c / f0_fix)
              << ", \"ratio_BHL1p0_dep_over_Smat\": " << fmt(f_b1_c / f_b1_sm)
              << ", \"eta_b_BHL1p0_dep\": " << fmt(m_b1c.eta_b)
              << ", \"e3_share_BHL1p0_dep\": " << fmt(e3_share_b1)
              << ", \"sensitivity_study_only_BHL1p0\": true"
              << ", \"e3_share_fixed\": " << fmt(m_fix.R0_E3 / m_fix.R0_total)
              << ", \"oos_rate_frac_fixed\": " << fmt(m_fix.out_of_support_rate_frac)
              << ", \"oos_rate_frac_BHL0p1\": " << fmt(m_b01c.out_of_support_rate_frac)
              << "}";
        }
    }
    o << "\n  ],\n";

    // 3. Initial spatial clustering sweep C_cl in {1, 3, 10, 30} at (1, 0.6), (10, 0.6), and (30, 0.6)
    o << "  \"clustering_sweep\": [\n";
    bool first_c = true;
    const std::vector<double> ccls = {1.0, 3.0, 10.0, 30.0};
    for (double mc : {1.0, 10.0, 30.0}) {
        for (double ccl : ccls) {
            if (!first_c) o << ",\n";
            first_c = false;
            double f_fix, f_c, f_sm;
            bool cf, cc, cs;
            auto mf = solve_f_bound(mc, 0.6, target_95, 0, 0, 0.1, 7.0, ccl, true, true, f_fix, cf);
            auto m_c = solve_f_bound(mc, 0.6, target_95, 3, 1, 0.10, 7.0, ccl, true, true, f_c, cc);
            (void)solve_f_bound(mc, 0.6, target_95, 2, 1, 0.10, 7.0, ccl, true, true, f_sm, cs);
            o << "    {\"mc_num\": " << fmt(mc) << ", \"sigma\": 0.6, \"C_cl\": " << fmt(ccl)
              << ", \"f95_proxy_fixed\": " << fmt(f_fix) << ", \"f95_proxy_C\": " << fmt(f_c)
              << ", \"f95_proxy_Smat\": " << fmt(f_sm)
              << ", \"local_f_cluster_C\": " << fmt(ccl * f_c)
              << ", \"ratio_C_over_fix\": " << fmt(f_c / f_fix)
              << ", \"ratio_C_over_Smat\": " << fmt(f_c / f_sm)
              << ", \"eta_b_C\": " << fmt(m_c.eta_b)
              << ", \"R0_E2_fixed\": " << fmt(mf.R0_E2)
              << ", \"R0_E3_fixed\": " << fmt(mf.R0_E3)
              << ", \"R0_E2_C\": " << fmt(m_c.R0_E2)
              << ", \"R0_E3_C\": " << fmt(m_c.R0_E3)
              << ", \"R0_L3_C\": " << fmt(m_c.R0_L3)
              << ", \"late_share_C\": " << fmt((m_c.R0_L2 + m_c.R0_L3) / m_c.R0_total)
              << "}";
        }
    }
    o << "\n  ],\n";

    // 4. Continuous lambda_Edd scan at (1, 0.6), (10, 0.6), (30, 0.6), (100, 0.6) locating <10% baryon boundary
    o << "  \"lambda_edd_scan\": [\n";
    bool first_l = true;
    const std::vector<double> lams = {0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.50, 1.00};
    for (double mc : {1.0, 10.0, 30.0, 100.0}) {
        for (double le : lams) {
            if (!first_l) o << ",\n";
            first_l = false;
            double f_c, f_sm;
            bool cc, cs;
            auto m_c = solve_f_bound(mc, 0.6, target_95, 3, 1, le, 7.0, 1.0, true, true, f_c, cc);
            (void)solve_f_bound(mc, 0.6, target_95, 2, 1, le, 7.0, 1.0, true, true, f_sm, cs);
            o << "    {\"mc_num\": " << fmt(mc) << ", \"sigma\": 0.6, \"lambda_edd\": " << fmt(le)
              << ", \"f_C\": " << fmt(f_c) << ", \"f_Smat\": " << fmt(f_sm)
              << ", \"eta_b\": " << fmt(m_c.eta_b)
              << ", \"mean_end\": " << fmt(m_c.mean_end)
              << ", \"viable_10pct\": " << (m_c.eta_b < 0.10 ? "true" : "false")
              << "}";
        }
    }
    o << "\n  ],\n";

    // 5. Fbar=1 vs exact Fbar ablation & raw separable comparison at key points
    o << "  \"ablations\": [\n";
    bool first_a = true;
    for (auto [mc, sig] : std::vector<std::pair<double, double>>{{1.0, 0.6}, {10.0, 0.6}, {30.0, 0.6}, {30.0, 1.0}, {100.0, 0.6}, {100.0, 1.0}}) {
        if (!first_a) o << ",\n";
        first_a = false;
        double f_fix, f_c_F, f_c_1, f_sraw, f_smat, f_zl, f_early_only;
        bool b1, b2, b3, b4, b5, b6, b8;
        auto m_fix = solve_f_bound(mc, sig, target_95, 0, 0, 0.1, 7.0, 1.0, true, true, f_fix, b1);
        auto m_cF = solve_f_bound(mc, sig, target_95, 3, 1, 0.10, 7.0, 1.0, true, true, f_c_F, b2);
        auto m_c1 = solve_f_bound(mc, sig, target_95, 3, 1, 0.10, 7.0, 1.0, false, true, f_c_1, b3);
        auto m_sr = solve_f_bound(mc, sig, target_95, 1, 1, 0.10, 10.0, 1.0, true, true, f_sraw, b4);
        (void)solve_f_bound(mc, sig, target_95, 2, 1, 0.10, 7.0, 1.0, true, true, f_smat, b5);
        auto m_zl = solve_f_bound(mc, sig, target_95, 4, 1, 0.10, 7.0, 1.0, true, true, f_zl, b6);
        auto m_eo = solve_f_bound(mc, sig, target_95, 3, 1, 0.10, 7.0, 1.0, true, false, f_early_only, b8);
        // Also test z_cut = 15 for sensitivity
        double f_z15; bool b7;
        auto m_z15 = solve_f_bound(mc, sig, target_95, 3, 1, 0.10, 15.0, 1.0, true, true, f_z15, b7);
        (void)m_eo;
        o << "    {\"mc_num\": " << fmt(mc) << ", \"sigma\": " << fmt(sig)
          << ", \"f_fixed\": " << fmt(f_fix)
          << ", \"f_C_Fbar\": " << fmt(f_c_F) << ", \"f_C_Fbar1\": " << fmt(f_c_1)
          << ", \"f_C_early_only\": " << fmt(f_early_only)
          << ", \"f_Sraw_z10\": " << fmt(f_sraw) << ", \"eta_b_Sraw_z10\": " << fmt(m_sr.eta_b)
          << ", \"f_Smat_z7\": " << fmt(f_smat) << ", \"f_C_zeroL\": " << fmt(f_zl)
          << ", \"f_C_z15\": " << fmt(f_z15)
          << ", \"e3_share_Fbar\": " << fmt(m_cF.R0_E3 / m_cF.R0_total)
          << ", \"e3_share_Fbar1\": " << fmt(m_c1.R0_E3 / m_c1.R0_total)
          << ", \"l3_depl_with_late\": " << fmt(m_cF.l3_depletion_frac)
          << ", \"hardening_boost_jeans\": " << fmt(m_cF.hardening_boost_mean)
          << ", \"hardening_boost_zeroL\": " << fmt(m_zl.hardening_boost_mean)
          << ", \"mean_end_z7\": " << fmt(m_cF.mean_end)
          << ", \"mean_end_z15\": " << fmt(m_z15.mean_end)
          << ", \"fixed_R0_E3_share\": " << fmt(m_fix.R0_E3 / m_fix.R0_total)
          << "}";
    }
    o << "\n  ],\n";

    // 6. Quadrature & ODE step-doubling convergence certificate at (10, 0.6)
    o << "  \"convergence\": [\n";
    const std::array<std::array<int, 3>, 3> cfgs = {{{16, 12, 100}, {24, 20, 200}, {36, 28, 400}}};
    for (size_t i = 0; i < cfgs.size(); ++i) {
        if (i > 0) o << ",\n";
        int nm = cfgs[i][0], nz = cfgs[i][1], no = cfgs[i][2];
        double fc; bool cap;
        auto m = solve_f_bound(10.0, 0.6, target_95, 3, 1, 0.10, 7.0, 1.0, true, true, fc, cap, nm, nz, no, 0);
        o << "    {\"n_m\": " << nm << ", \"n_z\": " << nz << ", \"n_ode\": " << no
          << ", \"f95_proxy_C\": " << fmt(fc) << ", \"R0_total\": " << fmt(m.R0_total)
          << ", \"mean_end\": " << fmt(m.mean_end) << ", \"eta_b\": " << fmt(m.eta_b) << "}";
    }
    o << "\n  ],\n";

    // 7. Selection-model sensitivity cross-check at sigma=0.6:
    //    GWTC4_INJ (primary real injections) vs GWTC4_LOWSPIN vs GWTC4_INJ_EXTRAP vs AJITH08_PSD_FC (zero-free-param PSD+FC)
    o << "  \"selection_comparison\": [\n";
    bool first_s = true;
    for (double mc : {1.0, 3.0, 10.0, 30.0, 100.0}) {
        if (!first_s) o << ",\n";
        first_s = false;
        double f_fix[4], f_c[4], f_sm[4];
        bool cap;
        for (int sm = 0; sm < 4; ++sm) {
            (void)solve_f_bound(mc, 0.6, target_95, 0, 0, 0.10, 7.0, 1.0, true, true, f_fix[sm], cap, 20, 14, 200, sm);
            (void)solve_f_bound(mc, 0.6, target_95, 3, 1, 0.10, 7.0, 1.0, true, true, f_c[sm], cap, 20, 14, 200, sm);
            (void)solve_f_bound(mc, 0.6, target_95, 2, 1, 0.10, 7.0, 1.0, true, true, f_sm[sm], cap, 20, 14, 200, sm);
        }
        o << "    {\"mc_num\": " << fmt(mc) << ", \"sigma\": 0.6"
          << ", \"gwtc4_inj_f_fix\": " << fmt(f_fix[0]) << ", \"gwtc4_inj_f_C\": " << fmt(f_c[0])
          << ", \"gwtc4_inj_C_over_fix\": " << fmt(f_c[0] / f_fix[0]) << ", \"gwtc4_inj_C_over_Smat\": " << fmt(f_c[0] / f_sm[0])
          << ", \"lowspin_f_C\": " << fmt(f_c[1]) << ", \"lowspin_C_over_fix\": " << fmt(f_c[1] / f_fix[1]) << ", \"lowspin_C_over_Smat\": " << fmt(f_c[1] / f_sm[1])
          << ", \"extrap_f_C\": " << fmt(f_c[2]) << ", \"extrap_C_over_fix\": " << fmt(f_c[2] / f_fix[2]) << ", \"extrap_C_over_Smat\": " << fmt(f_c[2] / f_sm[2])
          << ", \"ajith08_psd_fc_f_fix\": " << fmt(f_fix[3]) << ", \"ajith08_psd_fc_f_C\": " << fmt(f_c[3])
          << ", \"ajith08_psd_fc_C_over_fix\": " << fmt(f_c[3] / f_fix[3]) << ", \"ajith08_psd_fc_C_over_Smat\": " << fmt(f_c[3] / f_sm[3])
          << "}";
    }
    o << "\n  ]\n";
    o << "}\n";

    std::ofstream fh(argv[1], std::ios::binary);
    if (!fh) {
        std::cerr << "Failed to open output file: " << argv[1] << "\n";
        return 1;
    }
    fh << o.str();
    fh.close();
    std::cout << "CPP17_SOLVER_OK bytes=" << o.str().size() << "\n";
    return 0;
}
