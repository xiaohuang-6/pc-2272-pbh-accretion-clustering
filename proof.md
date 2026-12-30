# Joint Accretion and Clustering Corrections to Merger-Rate Bounds on Extended Primordial Black-Hole Populations (`PC-2272`)

**Status:** Certified **partial result** (no checking program exists; `has_checker: false`).  
**Problem:** [PC-2272](https://openrsi.foundation/openrsi-physics/commons/p/PC-002272/) (*Cosmology · Dark matter*).

---

## 1. Scope and Problem Alignment

We quantify how post-recombination baryonic accretion, initial spatial clustering, Poisson-seeded halo disruption, early two- and three-body binary channels (with the exact mass-composition factor $\bar{\mathcal{F}}(m_1, m_2)$), and late virialized-halo binary channels jointly shift the inferred upper bound on the initial primordial black-hole (PBH) dark-matter fraction $f_0(M_{c,N}, \sigma)$ for a lognormal initial **number** distribution.

We do **not** claim to solve the full cosmological $N$-body/hydrodynamics problem, nor do we model coupled accretion-disk spin/eccentricity evolution, CMB/21-cm radiative-efficiency coupling for sub-Eddington outflows, GWTC-5/GWTC-6 inference, or an **event-level ABH+PBH hierarchical catalogue likelihood**. Replacing the superseded heuristic `p_det_finn_chernoff_dl` (which used a hand-chosen `M_z / 160` taper constant), our gravitational-wave selection model now directly uses the official public **LVK GWTC-4.0 Cumulative Search Sensitivity Estimates** (`Zenodo 16740128`, CC-BY-4.0, `1,065,922` found injections, `T_obs = 2.123026 yr`, zero hand-chosen taper constants), cross-checked against an independent zero-free-parameter **`Ajith (2008)` IMRPhenomA + Zenodo `16740128` O1–O4a PSDs + exact `Finn–Chernoff (1993)` CDF** pipeline. All `f95_proxy` values still assume **zero PBH events in the GWTC-4.0 catalogue** (`N_exp = -ln 0.05 ≈ 2.9957`, `uses_event_level_catalogue_likelihood: false`, `assumes_zero_pbh_events_in_catalogue: true`).

### Relationship to Earlier Submissions

Querying `OpenRSI-Foundation/physics-commons` (`--state all`) identified open `needs-changes` submission `#8385` for `PC-2272`. Independently of `#8385`, our submission contributes: (i) exact symbolic proofs of orbital angular-momentum invariants under Jeans ($\dot{\mathbf{v}}_i = 0$) versus zero-angular-momentum center-of-mass ($\dot{\mathbf{p}}_i = 0$) accretion, quantifying an exact $m^{-8}$ Peters-delay discrepancy; (ii) a zero-shot-noise deterministic ISO C++17 quadrature solver with exact early-binary conservation at $z_{\mathrm{eq}} = 3402$, self-consistent finite-baryon depletion feedback, and embedded CC-BY-4.0 public LVK GWTC-4.0 sensitivity tables (`Zenodo 16740128`) cross-checked with `Ajith (2008)` + O1–O4a PSDs + exact `Finn–Chernoff (1993)` CDF; (iii) a constant-$(1+\xi=C_{\mathrm{cl}})$ initial spatial clustering sweep $C_{\mathrm{cl}} \in \{1, 3, 10, 30\}$ following `arXiv:2404.08416v2` ($R_{\mathrm{early}}(f) \to C_{\mathrm{cl}}^{-1} R_{\mathrm{early}}(C_{\mathrm{cl}} f)$); (iv) a 50-digit Arb / 80-dps `mpmath` certification cross-checked to `4.190e-12` across 22 analytic/ODE primitives (plus 2 GWTC-4.0/Ajith08/exact-FC checks = 24 primitives); (v) a read-only audit of a legacy 2,048-cell / 61,440-bin exploratory Monte Carlo archive; (vi) a dynamic primary-source printed-PDF audit surfacing three typos in `arXiv:2404.08416v2` (visually verified on rendered PNGs); and (vii) a 40-test adversarial tamper suite.

---

## 2. Exact Symbolic Theorems (`src/exact_symbolic_proofs.py`)

All identities below are verified live by `SymPy 1.14.0` (`data/symbolic_results.json`).

### Theorem 1 — Lognormal Convention, Finite-Baryon Depletion, and Orbital Invariants

1. **Number vs mass lognormal convention.** For a lognormal **number** distribution $p_N(\ln m)\,d\ln m = \mathcal{N}(\ln M_{c,N}, \sigma^2)\,d\ln m$, the $k$-th moment is $\langle m^k\rangle_N = M_{c,N}^k e^{k^2\sigma^2/2}$, so $\langle m^2\rangle_N / \langle m\rangle_N^2 = e^{\sigma^2}$. The corresponding mass-fraction distribution $\psi_M(m) = (m/\langle m\rangle_N) p_N(m)$ is lognormal with mode
   $$m_c^{\mathrm{mass}} = M_{c,N} e^{\sigma^2}, \qquad \langle m\rangle = m_c^{\mathrm{mass}} e^{-\sigma^2/2},$$
   reconciling the `PC-2272` statement with Eq. (1) of `arXiv:2605.15749v2` (`exp(sigma^2) = 1.4333` at $\sigma=0.6$ and `2.7183` at $\sigma=1.0$).

2. **Global finite-baryon depletion viability.** Defining the cosmic baryon-consumption fraction $\eta_b(z) = (\Omega_c / \Omega_b) f_0 (\langle m(z)\rangle / \langle m_0\rangle - 1)$ with Planck 2018 $\Omega_c/\Omega_b = 0.2645/0.0493 = 5.3651115618661257\ldots$, evolving the effective ambient density as $\rho_b^{\mathrm{eff}}(z) = \rho_b(z)[1 - \eta_b(z)]$ yields the canonical saturation ODE $\mathrm{d}\eta_b/\mathrm{d}\tau = \gamma(1 - \eta_b)$, whose unique solution is
   $$\eta_b(\tau) = 1 - (1 - \eta_0) e^{-\gamma\tau}.$$
   For $0 \le \eta_0 < 1$ and $\gamma > 0$, $0 \le \eta_b(\tau) < 1$ holds globally with $\dot{\eta}_b > 0$ and $\lim_{\tau\to\infty}\eta_b(\tau) = 1$, matching linear growth $\gamma\tau - \frac{1}{2}\gamma^2\tau^2 + \frac{1}{6}\gamma^3\tau^3 + O(\tau^4)$ at small optical depth.

3. **Exact binary orbital-evolution invariants under accretion.** Let $M = m_1 + m_2$ and $\mu = m_1 m_2 / M$, with orbit-averaged virial relations $\langle T\rangle = -E = G m_1 m_2/(2a)$ and $\langle V\rangle = 2E$.
   - *Jeans / isotropic BH-frame accretion ($\dot{\mathbf{v}}_i = 0$):* $\dot{T}/T = \dot{\mu}/\mu$, yielding $\dot{a}/a = -\dot{M}/M$ ($a M = \mathrm{const}$), $\dot{j}^2 = 0$ ($e = \mathrm{const}$), and Peters delay scaling $\tau_{\mathrm{GW}} \propto a^4 j^7 / (m_1 m_2 M) \propto m^{-7}$ for equal-mass growth $m \mapsto \lambda m$.
   - *Zero-angular-momentum COM-frame accretion ($\dot{\mathbf{p}}_i = 0$, $\dot{\mathbf{L}} = 0$):* $T = p^2/(2m_1) + p^2/(2m_2)$ gives $\dot{T}/T = -\dot{\mu}/\mu$, yielding $\dot{a}/a = -\dot{M}/M - 2\dot{\mu}/\mu$ ($a \mu^2 M = \mathrm{const}$), $\dot{j}^2 = 0$ ($e = \mathrm{const}$), general unequal-mass delay ratio
     $$\frac{\tau_{\mathrm{GW}}}{\tau_{\mathrm{GW},0}} = \left(\frac{M}{M_0}\right)^3 \left(\frac{m_1 m_2}{m_{10} m_{20}}\right)^{-9},$$
     and equal-mass scaling $\tau_{\mathrm{GW}} \propto m^{-15}$. The ratio between the two prescriptions is identically $\lambda^{-8}$ (`256x` at $2\times$ mass growth).

### Theorem 2 — Early Binary Rates, Exact $\bar{\mathcal{F}}$, ROM08 & Park–Ricotti Limits

1. **Scale invariance and Eq. (80) symmetrization (`arXiv:2404.08416v2`).** The three-body factor
   $$\mathcal{F}(m_1, m_2, m_3) = m_1^{5/3} m_2^{5/3} m_3^{7/9} \left(\frac{m_1+m_2}{2}\right)^{4/9} \left(\frac{m_1+m_2+m_3}{3}\right)^{2/9} \langle m\rangle^{-43/9}$$
   has exact exponent sum $0$ (scale-invariant), exact $(m_1, m_2)$ symmetry, and equals $1$ in the monochromatic limit. With ejection weights $p_i(m_1, m_2, m_3) \propto \exp(-\lambda m_i/(m_1+m_2+m_3))$, permutation symmetry requires $p_2(m_1, m, m_2) = p_1(m, m_1, m_2)$, so Eq. (80) becomes
   $$\bar{\mathcal{F}}(m_1, m_2) = \int \frac{\mathrm{d}n(m)}{n}\Bigl[2 p_1(m, m_1, m_2)\mathcal{F}(m, m_1, m_2) + p_3(m_1, m_2, m)\mathcal{F}(m_1, m_2, m)\Bigr].$$
   In the lightest-ejected limit ($\lambda \to \infty$), the integral runs over $0 < m < \min(m_1, m_2)$ with $2\mathcal{F}(m, m_1, m_2) + \mathcal{F}(m_1, m_2, m)$. The printed Eq. (80) writes $p_1(m_1, m, m_2)$ instead of $p_2(m_1, m, m_2)$, producing a nonzero discrepancy `-0.0598975787423` at $(m, m_1, m_2)=(1, 2, 3), \lambda=1$ (`AUD-03`).

2. **Exact early two-body and three-body exponents.** In the small-$f_{\mathrm{PBH}} \ll \sigma_M$ regime, $S_{E,\max}(x) = x^{21/74} U(21/74, 1/2, x)$ ($x = 5 f^2 / (6\sigma_M^2)$) gives $R_{\mathrm{E2}} \propto f^{53/37} (f/\sigma_M)^{21/37} = f^2 \sigma_M^{-21/37}$ (catching printed prose typos `53/27` and `-21/74` on p. 17 of `arXiv:2404.08416v2`, `AUD-01`/`AUD-02`). At $\gamma = 1$, exact early three-body exponents are $f^{473/259}$, $(t/t_0)^{-6/7}$, $(\langle m\rangle/M_\odot)^{-27/37}$, $(M/2\langle m\rangle)^{-13243/2331}$, and $(4\eta)^{-10/7}$ (at $\gamma=2$, $f^{617/259}$).

3. **ROM08 identity and Park–Ricotti suppression.** SymPy proves $(1+\sqrt{1+\beta})^{-1} \equiv (-1+\sqrt{1+\beta})/\beta$ with $\lim_{\beta\to\infty}\beta\lambda(\beta) = 1$ (linear Eddington-like transition). For Park–Ricotti ionization fronts (`arXiv:2607.06737v2` Eqs. (6)–(9)), $v_D, v_R = c_s^{\mathrm{in}} \mp \sqrt{(c_s^{\mathrm{in}})^2 - c_s^2}$ are exact roots of $\Delta = 0$, and in the static limit ($v_{\mathrm{PBH}} = 0$), $\rho_B^{\mathrm{in}}/\rho_B = (c_s/c_s^{\mathrm{in}})^2$ and
   $$\frac{\dot{M}_{\mathrm{PR}}}{\dot{M}_{\mathrm{BHL}}} = \left(\frac{c_s}{c_s^{\mathrm{in}}}\right)^5 = 25^{-5} = \frac{1}{9{,}765{,}625} = 1.024 \times 10^{-7}.$$

4. **Late three-body hardness exponent.** In Eq. (21) of `arXiv:2607.06737v2` with $\gamma_a = 2$, the prefactor scales as $\kappa^{-20/7}$, which multiplies $M^{19/7}$ in Eq. (20) to yield an upper-tail growth $\propto M^{39/7} \eta^{20/7}$.

### Theorems 3 & 4 — Crossover Scaling and Constant-$(1+\xi=\delta)$ Early-Binary Clustering Rescaling

Under mass shift $m \mapsto \mu m$ producing detection-volume scaling $N_{\mathrm{exp}} = A f^\alpha \mu^{p(M_c)}$, the upper-bound ratio is $f_{\mathrm{acc}}/f_0 = \mu^{-p/\alpha}$ with $\partial_p(f_{\mathrm{acc}}/f_0) = -(\ln\mu/\alpha)\mu^{-p/\alpha} < 0$: accretion tightens limits where $p(M_c) > 0$ (below the GW sensitivity peak) and weakens limits where $p(M_c) < 0$ (above the peak).

For constant initial clustering $1 + \xi(\vec{x}) = \delta = C_{\mathrm{cl}}$ on early binary-formation scales (`arXiv:2404.08416v2`), cosmic volume conservation (local density $\delta\bar{n}$ occupying filling fraction $\delta^{-1}$) yields $R_{\mathrm{early}}^{\mathrm{cl}}(f_0) = \delta^{-1} R_{\mathrm{early}}(\delta f_0)$, replacing the superseded `C^(53/37) exp(-kappa C)` toy ansatz removed in revision 2:
- **Unsuppressed early two-body:** $\delta^{-1}(\delta f_0)^{53/37} = \delta^{16/37} f_0^{53/37}$.
- **Small local-fraction regime ($\delta f_0 \ll \sigma_M$):** $S_E(\delta f_0) \propto (\delta f_0/\sigma_M)^{21/37}$, giving $\delta^{-1} R_{\mathrm{E2}}(\delta f_0) \propto \delta^{1} f_0^{2} \sigma_M^{-21/37}$ (strictly linear in $\delta$, not $\delta^{53/37}$).
- **Large local-fraction saturation of $\bar{N}$:** Eq. (40) gives $\bar{N}(\delta f_0) = (M/\langle m\rangle)\,\delta f_0 / (\delta f_0 + \sigma_M) \to M/\langle m\rangle$ as $\delta \to \infty$, so $S_E(\delta f_0)$ approaches a positive constant and the constant-$\delta$ early rate does **not** undergo exponential turnover to zero (unlike scale-dependent clustering generating small halos, e.g. `arXiv:2604.19316v1`, or an unbounded linear-$\delta$ toy exponent).
- **Early three-body scaling:** $\delta^{-1} R_{\mathrm{E3}}(\delta f_0) \propto \delta^{\frac{144\gamma}{259}+\frac{10}{37}} f_0^{\frac{144\gamma}{259}+\frac{47}{37}}$, giving $\delta^{214/259}$ at $\gamma = 1$ and $\delta^{358/259}$ at $\gamma = 2$; since $214/259 \approx 0.8263 > 16/37 \approx 0.4324$, early three-body mergers grow strictly faster with constant $\delta$ than early two-body mergers.

---

## 3. High-Precision Arb Certification & C++17 Cross-Check (`data/arb_certificates.json`)

Computed at 80 decimal digits with `python-flint 0.9.0` Arb ball enclosures (`rad < 1e-48`) and `mpmath 1.4.1`:

| Quantity | 50-digit value (Arb / mpmath) | Arb rad | C++17 rel. err |
| --- | --- | --- | --- |
| $t_0$ (Gyr, Planck 2018) | `13.800724695098769293811878931188326873232582862822` | `2.76e-79` | `8.92e-14` |
| $\Omega_c / \Omega_b$ | `5.3651115618661257606490872210953346855983772819473` | `2.63e-80` | — |
| $\sigma_M^2$ | `0.0071050410768972380744780071540624854828277486143917` | `1.08e-82` | — |
| $-\ln(0.05)$ (zero-bg Poisson threshold) | `2.9957322735539909934352235761425407756766016229890` | `5.53e-81` | — |
| $\mathcal{K}(\alpha=1) = e\Gamma(25/9, 1)$ | `3.9940418549414948443815392951210213565382659305916` | mpmath | `3.74e-13` |
| $\bar{\mathcal{F}}_\infty(m,m)$ ($\sigma=0.6, r=0.5$) | `0.013999981759387336510904403452503247180494279613351` | mpmath | `9.05e-13` |
| $\bar{\mathcal{F}}_\infty(m,m)$ ($\sigma=0.6, r=1.0$) | `0.95167160370617897174978619373572449101747388428591` | mpmath | `1.88e-13` |
| $\bar{\mathcal{F}}_\infty(m,m)$ ($\sigma=0.6, r=3.0$) | `125.58883833593502426560466217467748840566464239211` | mpmath | `5.17e-13` |
| $\mathcal{F}_{L3}(\kappa=5, \gamma_a=2)$ | `0.029627738117148109823306909450782747034137038996332` | `9.78e-82` | `1.62e-12` |
| $\lambda_{\mathrm{ROM}}(\beta=10^{-8})$ | `1.1204220639353056991292680899047524777350923288045` | `2.08e-80` | `4.19e-12` |
| $25^{-5}$ (PR static ratio) | `1.0240000000000000000000000000000000000000000000000e-7` | `1.26e-88` | `0.00e+00` |

Across all 22 analytic/ODE primitives (including `dL(z)` at $z \in \{0.1, 1, 2, 15\}$, `S_E` Eq. (46)–(47) at $f \in \{10^{-3}, 10^{-2}, 10^{-1}, 1\}$, the exact clustering identity `S_E(C_cl=10, f0=1e-3) == S_E(C_cl=1, f0=1e-2) = 0.336426876877` with rel. err. `1.252e-13`, and `S_L` at $z=0$), the maximum ISO C++17 relative error is **`4.190e-12`**; in addition, `arb_certify.py` verifies `fc_cdf_exact_w0p5 = 0.20485207` (rejecting the superseded heuristic `0.375068`, tamper test `T40`), `ajith08_O4aL_snr1gpc_Mz60_q1 = 42.3149` (tamper test `T39`), and exact Finn–Chernoff moments $\langle\Theta^2\rangle = 2.56000000$ ($64/25$) and $\langle w^3\rangle^{1/3} = 0.441545$ ($1/2.26477$). `GL64` vs `GL128` for $\bar{\mathcal{F}}$ agrees to **`0.000e+00`**. Over the empirical `C^0` bilinearly interpolated `20 x 5 x 6` GWTC-4.0 injection table (with hard support cutoff `1 <= m2 <= m1 <= 1000 M_sun`), `f95_proxy_C` at `(10, 0.6)` converges **monotonically** from `n_m=16, n_z=12, n_ode=100` (`1.92129e-4`) to `24, 20, 200` (`1.88439e-4`, `1.96%` step) to `36, 28, 400` (`1.87411e-4`, **`0.549%`** step; `mean_end`: `29.222 -> 29.779 -> 29.874`).

---

## 4. GWTC-4.0 Public Sensitivity Replacement & Population Results (`data/cpp_results.json`)

**Revision-2 correction — replacing the superseded hand-chosen taper:**
In revision 2, independent review demonstrated that our earlier heuristic `p_det_finn_chernoff_dl` depended strongly on its hand-chosen `M_z / 160` taper constant (`160 -> 300 M_sun` flipped `C/fix` at `(30, 0.6)` from `1.48` to `0.95` and moved `C/Smat` at `100 M_sun` from `2.25` to `1.00`). We have completely removed that heuristic and replaced it with **official public LVK GWTC-4.0 Cumulative Search Sensitivity Estimates** (`Zenodo 16740128`, `DOI: 10.5281/zenodo.16740128`, CC-BY-4.0):
- **HDF5 catalogue:** `mixture-semi_o1_o2-real_o3_o4a-cartesian_spins_20250503134659UTC.hdf` (MD5 `6159fcfc4f8c2ca3f100c8ddb656e584`, `T_obs = 66,997,600.0 s = 2.123026 yr`, `total_generated = 1,130,738,485`, `1,065,922` found injections: `369,995` semianalytic O1+O2 `SNR_net > 10` OR `221,324` real O3 / `474,603` real O4a `FAR < 1/yr` across 9 searches: `o3_cwb`, `o3_gstlal`, `o3_mbta`, `o3_pycbc_bbh`, `o3_pycbc_hyperbank`, `o4a_cwb-bbh`, `o4a_gstlal`, `o4a_mbta`, `o4a_pycbc`).
- **Spin prior reweighting:** Primary mode `GWTC4_INJ` applies the truncated Gaussian spin prior $p(s) \propto e^{-2s^2}$ on `[0, 1]` (`arXiv:2508.10638` Eq. (25)); `GWTC4_LOWSPIN` restricts to isotropic uniform $|s_1|, |s_2| < 0.25$ for a PBH low-spin check.
- **Binned table (`src/gwtc4_vt_table.hpp`):** `20` log-spaced $M_{\mathrm{tot}} \in [2, 1200]\,M_\odot$ bins $\times$ `5` $q \in [0.05, 0.20, 0.40, 0.60, 0.80, 1.0001]$ bins $\times$ `6` $z$ slices `[0, 0.15, 0.30, 0.50, 0.80, 1.30, 3.00]`, normalized by the exact analytically clipped $(m_1, m_2)$ area inside $1 \le m_2 \le m_1 \le 1000\,M_\odot$, with smooth log-linear interpolation in $\ln M_{\mathrm{tot}}$ and linear interpolation in $q$ between positive adjacent bin centers (zero outside `[1, 1000] M_sun` for `GWTC4_INJ` and `GWTC4_LOWSPIN`; `GWTC4_INJ_EXTRAP` applies Newtonian $M_c^{5/2}$ inspiral extrapolation strictly below $M_{\mathrm{tot}} = 2\,M_\odot$ or $m_2 < 1\,M_\odot$ for $M_{\mathrm{tot}} < 4\,M_\odot$).
- **Independent zero-free-parameter PSD cross-check (`AJITH08_PSD_FC`):** Embeds 128-bin harmonic-mean official `Zenodo 16740128` O1/O2/O3/O4a Livingston and Hanford PSDs (`psd-O1-L.csv.gz`, `psd-O1-H.cvs.gz` [upstream Zenodo filename spelling], `psd-O2-{L,H}.csv.gz`, `psd-O3-{L,H}.csv.gz`, `psd-O4-2023_09_v1-{L,H}.txt.gz`), `Ajith et al. (2008)` (`arXiv:0710.2335`) Eqs. (41)–(46) & Table 1 non-spinning IMRPhenomA waveforms, and a 101-point exact `Finn–Chernoff (1993)` single-detector projection-factor CDF ($\langle\Theta^2\rangle = 2.56000000 = 64/25$, $\langle w^3\rangle^{1/3} = 0.441545$).

### 4.1 GWTC-4.0 Injections vs Independent `Ajith (2008)` + PSD + Exact FC (`data/gwtc4_validation.json`)

For equal-mass-bin pairs ($q \in [0.8, 1.0]$), real injections peak at $M_{\mathrm{tot}} \approx 150\,M_\odot$ (`49.545 Gpc^3 yr`, nearly `3x` higher in mass than the superseded heuristic's `M_z / 160` taper). The `ajith08/inj` ratio is `1.60–1.81` across `4.4–150 M_sun` (expected single-threshold ideal HL SNR vs real pipeline duty cycles/vetoes), rises to `3.26–4.09` at `285–392 M_sun` (glitch backgrounds and real high-mass search sensitivity loss), and drops to `0.231` at `1023 M_sun` where spinning/higher-mode injections extend beyond the non-spinning IMRPhenomA ringdown cutoff:

| $M_{\mathrm{mid}}$ ($M_\odot$) | $n_{\mathrm{found}}$ | `VT_inj` ($\mathrm{Gpc}^3\,\mathrm{yr}$) | `VT_lowspin` | `VT_ajith08` | `ajith/inj` |
| --- | --- | --- | --- | --- | --- |
| 2.3 | 2,404 | `0.007` | `0.014` | `0.018` | `2.598` |
| 3.2 | 10,383 | `0.019` | `0.026` | `0.041` | `2.189` |
| 4.4 | 26,530 | `0.054` | `0.058` | `0.090` | `1.664` |
| 6.1 | 5,900 | `0.122` | `0.122` | `0.195` | `1.600` |
| 8.4 | 4,654 | `0.261` | `0.271` | `0.421` | `1.615` |
| 11.6 | 4,143 | `0.528` | `0.545` | `0.899` | `1.704` |
| 16.0 | 4,374 | `1.064` | `1.067` | `1.908` | `1.793` |
| 22.0 | 7,918 | `2.234` | `2.417` | `3.987` | `1.785` |
| 30.3 | 15,230 | `4.520` | `4.599` | `8.179` | `1.809` |
| 41.7 | 31,968 | `9.541` | `9.895` | `16.111` | `1.689` |
| 57.5 | 62,921 | `17.979` | `17.818` | `29.790` | `1.657` |
| 79.2 | 112,413 | `30.505` | `29.802` | `50.644` | `1.660` |
| 109.0 | 117,959 | `43.502` | `42.236` | `74.468` | `1.712` |
| 150.1 | 61,224 | `49.545` | `49.075` | `89.878` | `1.814` |
| 206.6 | 24,584 | `37.743` | `36.884` | `89.737` | `2.378` |
| 284.5 | 7,176 | `21.411` | `19.708` | `69.683` | `3.255` |
| 391.7 | 1,673 | `10.017` | `10.145` | `40.959` | `4.089` |
| 539.4 | 620 | `4.358` | `5.335` | `16.554` | `3.799` |
| 742.7 | 156 | `1.219` | `1.393` | `2.811` | `2.306` |
| 1022.7 | 36 | `0.265` | `0.208` | `0.061` | `0.231` |

### 4.2 Physics Model Specification & Zero-PBH-Event Assumption

- Early binary number density, $S_E(C_{\mathrm{cl}} f_0, \langle m_0\rangle, e^{\sigma^2})$, and $\bar{\mathcal{F}}(m_{10}, m_{20})$ are conserved from $z_{\mathrm{eq}} = 3402$. Under constant initial clustering $1 + \xi = C_{\mathrm{cl}}$ (`arXiv:2404.08416v2`), early channels rescale as $R_{\mathrm{E2}}^{(0)} \to C_{\mathrm{cl}}^{-1} R_{\mathrm{E2}}^{(0)}(C_{\mathrm{cl}} f_0)$, $S_E \to S_E(C_{\mathrm{cl}} f_0)$, and $R_{\mathrm{E3}} \to C_{\mathrm{cl}}^{-1} R_{\mathrm{E3}}(C_{\mathrm{cl}} f_0)$. Late halo disruption $S_L(t; f_{\mathrm{SL}})$, late virialized-halo channels `L2`/`L3` ($\delta_{\mathrm{eff},2}=10^5$, $\delta_{\mathrm{eff},3}=10^7$), and global cosmic baryon depletion $\eta_b(f_0)$ are **not** rescaled by early constant $C_{\mathrm{cl}}$.
- Post-recombination accretion uses the ROM08 / `arXiv:2607.06737v2` Eq. (10) DM mini-halo mass $M_h = 3 M (1000/(1+z))$ with $\alpha=9/4$ enclosed-mass smoothing inside $r_h = 0.019\,\mathrm{pc}\,(M_h/M_\odot)^{1/3}(1000/(1+z))$, integrated by RK4 from $z=1000$ to $z_{\mathrm{cut}} = 7$ with self-consistent baryon depletion $\rho_b^{\mathrm{eff}} = \rho_b[1-\eta_b(z)]$.
- Observed masses $(m_1, m_2)$ entering the GWTC-4.0 sensitivity lookup are the accreted masses; early rates are multiplied by $H_\tau^{3/37}$ (`E2`) and $H_\tau^{1/7}$ (`E3`); late virialized-halo channels (`arXiv:2607.06737v2` Eqs. (19)–(21)) use $(f_{\mathrm{end}}, \langle m_{\mathrm{end}}\rangle, \psi_{\mathrm{end}})$.
- **Matched separable (`S_mat`)** uses identical baryon depletion, Jeans hardening, $z_{\mathrm{cut}} = 7$, and evolved masses in $\Delta(VT)$ and late channels, while holding $S_L$ frozen at initial $f_0$. **Coupled (`C_jeans`)** co-evolves $S_L(t; f_{\mathrm{end}})$. **Coupled Zero-L (`C_zeroL`)** uses exact zero-angular-momentum COM hardening ($a\mu^2 M = \mathrm{const}$).
- **Remaining statistical assumption (`uses_event_level_catalogue_likelihood: false`, `assumes_zero_pbh_events_in_catalogue: true`):** Every `f95_proxy` value solves $N_{\mathrm{exp}}(f_0) = -\ln 0.05 \approx 2.9957$ using the public GWTC-4.0 O1–O4a sensitivity data under the conservative assumption of zero PBH events in the catalogue; no event-level ABH+PBH hierarchical likelihood is fitted.

### 4.3 Main 20-Point Grid ($M_{c,N} \in \{1, 3, 10, 30, 100\}\,M_\odot$, $\sigma \in \{0.05, 0.30, 0.60, 1.00\}$, $C_{\mathrm{cl}} = 1$)

All `PR` runs yield $\eta_b \le 2.12 \times 10^{-7}$ and `f95_proxy_PR_C / f95_proxy_fixed = 1.0000` (within `1.2e-5` bisection tolerance). Under the real GWTC-4.0 sensitivity curve, `BHL_0p10` ($\lambda_{\mathrm{Edd}}=0.10$) is baryon-viable ($\eta_b < 10\%$) at **20/20** points (`max eta_b = 2.39%` at `(100, 1.0)`), and the crossover moves cleanly from the superseded `10–30 M_sun` artifact to **`30–100 M_sun`**. `oos_fix / oos_C` gives the exact $z=0$ unbinned merger-rate fraction falling outside the GWTC-4.0 `[1, 1000] M_sun` injection support. `BHL_1p0_dep` ($\lambda_{\mathrm{Edd}}=1.0$, $N_{\mathrm{exp}}=3$ contour) is strictly an **extreme-accretion model sensitivity study** (NOT observational bounds).

| $M_{c,N}$ | $\sigma$ | $f_{95,\mathrm{proxy}}^{\mathrm{fixed}}$ | $f_{95,\mathrm{proxy}}^{\mathrm{C}}$ (`BHL_0p10`) | `C/fix` | `C/Smat` | `zeroL/J` | $\eta_b$ (`0.1`) | Viable? | $f_{\mathrm{E3}}$ | `oos_fix / oos_C` | `L3 ok?` | $f_{3,\mathrm{proxy}}^{\mathrm{C}}$ (`BHL_1p0` sens.) | $\eta_b$ (`1.0`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.0 | 0.05 | `2.758e-02` | `4.604e-03` | `0.1669` | `1.3062` | `0.8052` | `9.13e-03` | Y | `0.0411` | `0.707` / `7.38e-06` | Y | `3.923e-03` | `0.0093` |
| 1.0 | 0.30 | `1.704e-02` | `2.943e-03` | `0.1727` | `1.0667` | `0.8126` | `6.73e-03` | Y | `0.0201` | `0.685` / `0.333` | Y | `9.561e-04` | `0.0064` |
| 1.0 | 0.60 | `4.734e-03` | `1.449e-03` | `0.3061` | `1.0000` | `0.8286` | `4.55e-03` | Y | `0.0123` | `0.626` / `0.278` | Y | `2.700e-04` | `0.0769` |
| 1.0 | 1.00 | `1.862e-03` | `6.011e-04` | `0.3228` | `1.0000` | `0.7706` | `2.84e-03` | Y | `0.0080` | `0.552` / `0.531` | Y | `2.371e-03` | `1.0000` |
| 3.0 | 0.05 | `1.874e-03` | `6.735e-04` | `0.3595` | `1.0000` | `0.7910` | `3.57e-03` | Y | `0.0413` | `0.000` / `0.000` | Y | `3.614e-05` | `0.0090` |
| 3.0 | 0.30 | `1.736e-03` | `6.107e-04` | `0.3518` | `1.0000` | `0.7849` | `3.34e-03` | Y | `0.0283` | `1.57e-04` / `4.48e-06` | Y | `9.708e-05` | `0.0501` |
| 3.0 | 0.60 | `1.373e-03` | `4.359e-04` | `0.3174` | `1.0000` | `0.7672` | `2.60e-03` | Y | `0.0192` | `0.017` / `0.020` | Y | `5.575e-04` | `0.9745` |
| 3.0 | 1.00 | `8.143e-04` | `2.831e-04` | `0.3477` | `1.0000` | `0.7467` | `1.96e-03` | Y | `0.0116` | `0.103` / `0.176` | Y | `2.023e-03` | `1.0000` |
| 10.0 | 0.05 | `7.549e-04` | `1.969e-04` | `0.2609` | `1.0000` | `0.7350` | `1.50e-03` | Y | `0.0631` | `0.000` / `0.000` | Y | `3.136e-03` | `1.0000` |
| 10.0 | 0.30 | `7.065e-04` | `1.903e-04` | `0.2694` | `1.0000` | `0.7351` | `1.47e-03` | Y | `0.0428` | `2.73e-12` / `4.21e-10` | Y | `2.080e-03` | `1.0000` |
| 10.0 | 0.60 | `5.688e-04` | `1.882e-04` | `0.3309` | `1.0000` | `0.7333` | `1.50e-03` | Y | `0.0275` | `4.88e-04` / `0.003` | Y | `1.715e-03` | `1.0000` |
| 10.0 | 1.00 | `4.606e-04` | `2.405e-04` | `0.5222` | `1.0000` | `0.7308` | `2.04e-03` | Y | `0.0148` | `0.064` / `0.116` | Y | `2.764e-03` | `1.0000` |
| 30.0 | 0.05 | `3.256e-04` | `1.482e-04` | `0.4552` | `1.0000` | `0.7108` | `1.30e-03` | Y | `0.0783` | `0.000` / `0.000` | Y | `9.409e-03` | `1.0000` |
| 30.0 | 0.30 | `3.263e-04` | `1.768e-04` | `0.5418` | `1.0000` | `0.7167` | `1.56e-03` | Y | `0.0514` | `2.75e-12` / `1.46e-10` | Y | `7.399e-03` | `1.0000` |
| 30.0 | 0.60 | `3.482e-04` | `2.497e-04` | `0.7173` | `1.0000` | `0.7207` | `2.24e-03` | Y | `0.0311` | `3.98e-04` / `0.002` | Y | `5.327e-03` | `1.0000` |
| 30.0 | 1.00 | `4.835e-04` | `4.496e-04` | `0.9299` | `1.0000` | `0.7234` | `4.15e-03` | Y | `0.0103` | `0.061` / `0.441` | Y | `5.536e-03` | `1.0000` |
| 100.0 | 0.05 | `3.741e-04` | `9.911e-04` | `2.6492` | `1.0000` | `0.7006` | `9.36e-03` | Y | `0.0696` | `0.000` / `0.000` | Y | `3.589e-02` | `1.0000` |
| 100.0 | 0.30 | `4.391e-04` | `1.087e-03` | `2.4763` | `1.0000` | `0.7092` | `1.03e-02` | Y | `0.0461` | `2.73e-12` / `9.65e-04` | Y | `2.852e-02` | `1.0000` |
| 100.0 | 0.60 | `6.125e-04` | `1.314e-03` | `2.1455` | `1.0000` | `0.7145` | `1.25e-02` | Y | `0.0291` | `0.002` / `0.134` | Y | `2.089e-02` | `1.0000` |
| 100.0 | 1.00 | `1.086e-03` | `2.462e-03` | `2.2675` | `1.2633` | `0.5697` | `2.39e-02` | Y | `0.0000` | `0.184` / `1.000` | N | `2.032e-02` | `1.0000` |

### 4.4 Four-Way Selection Model Comparison ($\sigma = 0.6$)

| $M_{c,N}$ | `inj f_fix` | `inj f_C` | `inj C/fix` | `lowspin C/fix` | `extrap C/fix` | `ajith08 C/fix` | `C/Smat` (`inj / lowS / ext / aj08`) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1.0 | `4.734e-03` | `1.449e-03` | `0.3061` | `0.3758` | `0.3907` | `0.4165` | `1.0000` / `1.0000` / `1.0000` / `1.0000` |
| 3.0 | `1.373e-03` | `4.359e-04` | `0.3174` | `0.3234` | `0.3174` | `0.2979` | `1.0000` / `1.0000` / `1.0000` / `1.0000` |
| 10.0 | `5.688e-04` | `1.882e-04` | `0.3309` | `0.3387` | `0.3309` | `0.3290` | `1.0000` / `1.0000` / `1.0000` / `1.0000` |
| 30.0 | `3.482e-04` | `2.497e-04` | `0.7173` | `0.7316` | `0.7173` | `0.6354` | `1.0000` / `1.0000` / `1.0000` / `1.0000` |
| 100.0 | `6.125e-04` | `1.314e-03` | `2.1455` | `2.1466` | `2.1455` | `2.0194` | `1.0000` / `1.0010` / `1.0000` / `1.0000` |

### 4.5 Exact $\bar{\mathcal{F}}$, Depletion, Clustering, and $\lambda_{\mathrm{Edd}}$-Boundary Diagnostics

- **$\bar{\mathcal{F}}$ ablation:** Omitting $\bar{\mathcal{F}}$ (`Fbar = 1`) shifts `(30, 1.0)` from `4.496e-4` to `1.895e-4` (`2.37x` spurious tightening, `e3_share` jumps `1.03% -> 88.53%`), `(100, 0.6)` from `1.314e-3` to `6.240e-4` (`2.11x`, `2.91% -> 32.05%`), and `(100, 1.0)` from `2.462e-3` to `1.498e-4` (`16.44x`, `0.0016% -> 19.18%`).
- **Late 3-body depletion warning:** At `(100, 1.0)`, `arXiv:2607.06737v2` Eq. (20) yields `R_L3 * t0 / n_PBH = 0.0589 > 0.01` (flagged `l3_depl_consistent_BHL0p1 = false`; `late_share = 0.99945` and `oos_rate_frac_BHL0p1 = 0.9997` because the $M^{39/7}$ upper tail lies above the `1000 M_sun` injection edge; removing late channels gives `2.4624e-3` vs `2.4624e-3`).
- **Initial clustering sweep ($C_{\mathrm{cl}} \in \{1, 3, 10, 30\}$, $\sigma=0.6$, exact constant-$1+\xi=C_{\mathrm{cl}}$ rescaling $R_{\mathrm{early}}(f) \to C_{\mathrm{cl}}^{-1} R_{\mathrm{early}}(C_{\mathrm{cl}} f)$ with $S_E(C_{\mathrm{cl}} f_0)$, unrescaled $S_L(f_{\mathrm{SL}})$, unrescaled `L2`/`L3`, and unrescaled global $\eta_b(f_0)$):** Across all 12 points, `local_f_cluster_C = C_cl * f95_proxy_C <= 9.52e-3` and `C/Smat = 1.0000`. At $M_{c,N}=10\,M_\odot$, `f95_proxy_C` tightens as $\sim C_{\mathrm{cl}}^{-1/2}$ (`5.37x` across $C_{\mathrm{cl}}=1\to 30$, vs $\sqrt{30}=5.48$); at $30\,M_\odot$, `5.38x`; at $1\,M_\odot$, `4.57x`:

| $M_{c,N}$ | $C_{\mathrm{cl}}$ | $f_{95,\mathrm{proxy}}^{\mathrm{fixed}}$ | $f_{95,\mathrm{proxy}}^{\mathrm{C}}$ | $C_{\mathrm{cl}} f_{95,\mathrm{proxy}}^{\mathrm{C}}$ | `C/fix` | `C/Smat` | $\eta_b^{\mathrm{C}}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1.0 | 1 | `4.734e-03` | `1.449e-03` | `1.449e-03` | `0.3061` | `1.0000` | `4.55e-03` |
| 1.0 | 3 | `2.595e-03` | `8.608e-04` | `2.582e-03` | `0.3317` | `1.0000` | `2.70e-03` |
| 1.0 | 10 | `1.687e-03` | `4.991e-04` | `4.991e-03` | `0.2959` | `1.0000` | `1.57e-03` |
| 1.0 | 30 | `1.325e-03` | `3.173e-04` | `9.519e-03` | `0.2394` | `1.0000` | `9.96e-04` |
| 10.0 | 1 | `5.688e-04` | `1.882e-04` | `1.882e-04` | `0.3309` | `1.0000` | `1.50e-03` |
| 10.0 | 3 | `3.317e-04` | `1.091e-04` | `3.274e-04` | `0.3291` | `1.0000` | `8.71e-04` |
| 10.0 | 10 | `1.851e-04` | `6.018e-05` | `6.018e-04` | `0.3252` | `1.0000` | `4.80e-04` |
| 10.0 | 30 | `1.101e-04` | `3.507e-05` | `1.052e-03` | `0.3186` | `1.0000` | `2.80e-04` |
| 30.0 | 1 | `3.482e-04` | `2.497e-04` | `2.497e-04` | `0.7173` | `1.0000` | `2.24e-03` |
| 30.0 | 3 | `2.021e-04` | `1.448e-04` | `4.343e-04` | `0.7162` | `1.0000` | `1.30e-03` |
| 30.0 | 10 | `1.118e-04` | `7.977e-05` | `7.977e-04` | `0.7137` | `1.0000` | `7.16e-04` |
| 30.0 | 30 | `6.550e-05` | `4.646e-05` | `1.394e-03` | `0.7093` | `1.0000` | `4.17e-04` |

- **Baryon-viability boundary ($\eta_b < 10\%$ at $\sigma = 0.6$):** $\lambda_{\mathrm{Edd}} \le 1.00$ at $1\,M_\odot$ (`7.68%` at `1.0`), $\le 0.30$ at $10\,M_\odot$ (`0.95%` vs `48.5%` at `0.50`), $\le 0.20$ at $30\,M_\odot$ (`1.29%` vs `32.8%` at `0.30`), and $\le 0.12$ at $100\,M_\odot$ (`2.93%` vs `12.6%` at `0.15`).
- **Extreme-accretion sensitivity study (`BHL_1p0_dep`, $\lambda_{\mathrm{Edd}}=1.0$):** Baryon-exhausted ($\eta_b \ge 0.999$) at **14/20** points, and $\eta_b > 0.10$ at **15/20** points (`(3, 0.6)` at `0.9745`); flagged `sensitivity_study_only_BHL1p0 = true`.

---

## 5. Legacy 2,048-Cell Pivot Archive Audit (`data/legacy_pivot_summary.json`)

Read-only audit of the 4-task exploratory MC archive (2,048 parameter cells, 61,440 channel-redshift bins, 500,000 draws/cell, $M_c = 15\,M_\odot$) verified exact internal identity `max_abs_diff(ch0, ch1) = 0.0` and `ch2 = 0` at `delta=1, g=0, tau=0`, while exposing:
- `12,186 / 61,440` (**`19.83%`**) zero-weight bins; `283 / 2,048` zero `ch=0` bins at $z \in [0, 0.1]$ with median nonzero `N_eff = 78.00` (`965 / 2,048` with `N_eff < 100`).
- `9 / 12` checked `(sigma, growth)` combinations violating $\eta_b \le 1$ at $f = 1$ under the impulsive growth rule $u = m \exp(\min(1, g m / 30))$.
- `-10.73%` error in the rational luminosity-distance proxy $d_L(z) = 4.44 z (1+0.75z)/(1+0.28z)$ at $z=2$ (`14.231` vs exact `15.942 Gpc`).
- Omitted $S_E, S_L, \bar{\mathcal{F}}$, zero-angular-momentum hardening, and GW likelihood inference.

---

## 6. Primary-Source Audit (`data/audit_report.json`)

Twelve programmatic checks (`checked_by_calculation`, **7 flagged**, zero hardcoded booleans) plus 22 manual literature entries (`manual_reading_only`) covering all three card sources (`arXiv:2601.06024v2`, `arXiv:2506.06648v4`, `arXiv:2607.06737v2`), `arXiv:2404.08416v2`, `arXiv:2605.15749v2`, `arXiv:2604.19316v1`, `arXiv:2512.12227v1`, `arXiv:2508.18083v2`, and foundational papers, now supplemented by the official LVK GWTC-4.0 Cumulative Search Sensitivity Estimates (`Zenodo 16740128`, CC-BY-4.0), Essick (2025) `arXiv:2508.10638` Eqs. (23)–(26) (spin prior), and Ajith et al. (2008) `arXiv:0710.2335` Eqs. (41)–(46) & Table 1. Visual PNG inspection of `arXiv:2404.08416v2` pp. 15–17, 24–25 and `arXiv:2605.15749v2` pp. 5–6 directly confirmed `AUD-01` (`53/27`), `AUD-02` (`-21/74`), `AUD-03` (`p_1(m_1,m,m_2)` in Eq. (80)), and caught an extra $x^a$ factor in our own early draft of Eq. (47).
