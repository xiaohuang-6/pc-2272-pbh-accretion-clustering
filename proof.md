# Joint Accretion and Clustering Corrections to Merger-Rate Bounds on Extended Primordial Black-Hole Populations (`PC-2272`)

**Status:** Certified **partial result** (no checking program exists; `has_checker: false`).  
**Problem:** [PC-2272](https://openrsi.foundation/openrsi-physics/commons/p/PC-002272/) (*Cosmology · Dark matter*).

---

## 1. Scope and Problem Alignment

We quantify how post-recombination baryonic accretion, initial spatial clustering, Poisson-seeded halo disruption, early two- and three-body binary channels (with the exact mass-composition factor $\bar{\mathcal{F}}(m_1, m_2)$), and late virialized-halo binary channels jointly shift the inferred upper bound on the initial primordial black-hole (PBH) dark-matter fraction $f_0(M_{c,N}, \sigma)$ for a lognormal initial **number** distribution.

We do **not** claim to solve the full cosmological $N$-body/hydrodynamics problem, nor do we apply the proprietary LVK injection campaign, coupled accretion-disk spin/eccentricity evolution, CMB/21-cm radiative-efficiency coupling for sub-Eddington outflows, or GWTC-5/GWTC-6 inference. Our gravitational-wave selection model is a transparent, reproducible analytic Finn–Chernoff proxy calibrated to the published O4a envelope (`arXiv:2605.15749v2` Fig. 1).

### Relationship to Earlier Submissions

Querying `OpenRSI-Foundation/physics-commons` (`--state all`) identified open `needs-changes` submission `#8385` for `PC-2272`. Independently of `#8385`, our submission contributes: (i) exact symbolic proofs of orbital angular-momentum invariants under Jeans ($\dot{\mathbf{v}}_i = 0$) versus zero-angular-momentum center-of-mass ($\dot{\mathbf{p}}_i = 0$) accretion, quantifying an exact $m^{-8}$ Peters-delay discrepancy; (ii) a zero-shot-noise deterministic ISO C++17 quadrature solver with exact early-binary conservation at $z_{\mathrm{eq}} = 3402$ and self-consistent finite-baryon depletion feedback; (iii) an initial spatial clustering sweep $C_{\mathrm{cl}} \in \{1, 3, 10, 30\}$; (iv) a 50-digit Arb / 80-dps `mpmath` certification cross-checked to `4.190e-12`; (v) a read-only audit of a legacy 2,048-cell / 61,440-bin exploratory Monte Carlo archive; (vi) a dynamic primary-source printed-PDF audit surfacing three typos in `arXiv:2404.08416v2` (visually verified on rendered PNGs); and (vii) a 34-test adversarial tamper suite.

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

### Theorems 3 & 4 — Crossover Scaling and Clustering Non-Monotonicity

Under mass shift $m \mapsto \mu m$ producing detection-volume scaling $N_{\mathrm{exp}} = A f^\alpha \mu^{p(M_c)}$, the upper-bound ratio is $f_{\mathrm{acc}}/f_0 = \mu^{-p/\alpha}$ with $\partial_p(f_{\mathrm{acc}}/f_0) = -(\ln\mu/\alpha)\mu^{-p/\alpha} < 0$: accretion tightens limits where $p(M_c) > 0$ (below the LVK sensitivity peak) and weakens limits where $p(M_c) < 0$ (above the peak). For initial clustering $C_{\mathrm{cl}}$ under the prototype $R(C) = C^{53/37} e^{-\kappa C}$, there is a unique maximum at $C^* = 53/(37\kappa)$ with $\mathrm{d}^2\ln R/\mathrm{d}C^2|_{C^*} = -(37/53)\kappa^2 < 0$, matching the weak-enhancement / strong-suppression transition reported in `arXiv:2604.19316v1`.

---

## 3. High-Precision Arb Certification & C++17 Cross-Check (`data/arb_certificates.json`)

Computed at 80 decimal digits with `python-flint 0.9.0` Arb ball enclosures (`rad < 1e-48`) and `mpmath 1.4.1`:

| Quantity | 50-digit value (Arb / mpmath) | Arb rad | C++17 rel. err |
| --- | --- | --- | --- |
| $t_0$ (Gyr, Planck 2018) | `13.800724695098769293811878931188326873232582862822` | `2.76e-79` | `8.92e-14` |
| $\Omega_c / \Omega_b$ | `5.3651115618661257606490872210953346855983772819473` | `2.63e-80` | — |
| $\sigma_M^2$ | `0.0071050410768972380744780071540624854828277486143917` | `1.08e-82` | — |
| $-\ln(0.05)$ (95% CL, $b=0$) | `2.9957322735539909934352235761425407756766016229890` | `5.53e-81` | — |
| $\mathcal{K}(\alpha=1) = e\Gamma(25/9, 1)$ | `3.9940418549414948443815392951210213565382659305916` | mpmath | `3.74e-13` |
| $\bar{\mathcal{F}}_\infty(m,m)$ ($\sigma=0.6, r=0.5$) | `0.013999981759387336510904403452503247180494279613351` | mpmath | `9.05e-13` |
| $\bar{\mathcal{F}}_\infty(m,m)$ ($\sigma=0.6, r=1.0$) | `0.95167160370617897174978619373572449101747388428591` | mpmath | `1.88e-13` |
| $\bar{\mathcal{F}}_\infty(m,m)$ ($\sigma=0.6, r=3.0$) | `125.58883833593502426560466217467748840566464239211` | mpmath | `5.17e-13` |
| $\mathcal{F}_{L3}(\kappa=5, \gamma_a=2)$ | `0.029627738117148109823306909450782747034137038996332` | `9.78e-82` | `1.62e-12` |
| $\lambda_{\mathrm{ROM}}(\beta=10^{-8})$ | `1.1204220639353056991292680899047524777350923288045` | `2.08e-80` | `4.19e-12` |
| $25^{-5}$ (PR static ratio) | `1.0240000000000000000000000000000000000000000000000e-7` | `1.26e-88` | `0.00e+00` |

Across all 21 checked primitives (including `dL(z)` at $z \in \{0.1, 1, 2, 15\}$, `S_E` Eq. (46)–(47) at $f \in \{10^{-3}, 10^{-2}, 10^{-1}, 1\}$, and `S_L` at $z=0$), the maximum ISO C++17 relative error is **`4.190e-12`**, `GL64` vs `GL128` for $\bar{\mathcal{F}}$ agrees to **`0.000e+00`**, and `f95_C` at `(10, 0.6)` converges from `n_m=24, n_z=20, n_ode=200` (`1.85557e-4`) to `n_m=36, n_z=28, n_ode=400` (`1.85241e-4`) within **`0.170%`**.

---

## 4. Main Population Results (`data/cpp_results.json`)

**Model specification (exact early-binary conservation at $z_{\mathrm{eq}} = 3402$):**
- Early binary number density, $S_E(f_0, \langle m_0\rangle, e^{\sigma^2})$, and $\bar{\mathcal{F}}(m_{10}, m_{20})$ are conserved from $z_{\mathrm{eq}}$.
- Post-recombination accretion uses the ROM08 / `arXiv:2607.06737v2` Eq. (10) DM mini-halo mass $M_h = 3 M (1000/(1+z))$ with $\alpha=9/4$ enclosed-mass smoothing inside $r_h = 0.019\,\mathrm{pc}\,(M_h/M_\odot)^{1/3}(1000/(1+z))$, integrated by RK4 from $z=1000$ to $z_{\mathrm{cut}} = 7$ with self-consistent baryon depletion $\rho_b^{\mathrm{eff}} = \rho_b[1-\eta_b(z)]$.
- Observed masses $(m_1, m_2)$ in $p_{\mathrm{det}}$ are the accreted masses; early rates are multiplied by $H_\tau^{3/37}$ (`E2`) and $H_\tau^{1/7}$ (`E3`); late virialized-halo channels (`arXiv:2607.06737v2` Eqs. (19)–(21)) use the evolved population $(f_{\mathrm{end}}, \langle m_{\mathrm{end}}\rangle, \psi_{\mathrm{end}})$.
- **Matched separable (`S_mat`)** uses identical baryon depletion, identical Jeans hardening, identical $z_{\mathrm{cut}} = 7$, and evolved masses in $p_{\mathrm{det}}$ and late channels, while holding $S_L$ frozen at initial $f_0$. **Coupled (`C_jeans`)** co-evolves $S_L(t; f_{\mathrm{end}})$. **Coupled Zero-L (`C_zeroL`)** uses exact zero-angular-momentum COM hardening ($a\mu^2 M = \mathrm{const}$).

### 4.1 Main 20-Point Grid ($M_{c,N} \in \{1, 3, 10, 30, 100\}\,M_\odot$, $\sigma \in \{0.05, 0.30, 0.60, 1.00\}$)

All `PR` runs yield `f95_C / f95_fixed = 1.0000` ($\eta_b < 10^{-6}$). Below, `BHL_0p10` ($\lambda_{\mathrm{Edd}}=0.10$, 95% CL, $N_{\mathrm{exp}} = -\ln 0.05$) is strictly baryon-viable ($\eta_b < 10\%$) at **16/20** points (`M_c <= 30 M_sun`, flagged `Y`); `BHL_1p0_dep` ($\lambda_{\mathrm{Edd}}=1.0$, $N_{\mathrm{exp}} = 3$ contour) is labeled strictly as an **extreme-accretion model sensitivity study** (NOT 95% CL bounds).

| $M_{c,N}$ | $\sigma$ | $f_{95}^{\mathrm{fixed}}$ | $f_{95}^{\mathrm{C}}$ (`BHL_0p10`) | `C/fix` | `C/Smat` | `zeroL/J` | $\eta_b$ (`0.1`) | Viable? | $f_{\mathrm{E3}}$ | $f_{\mathrm{late}}$ | `L3 ok?` | $f_3^{\mathrm{C}}$ (`BHL_1p0` sens.) | $\eta_b$ (`1.0`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.0 | 0.05 | `6.852e-3` | `3.234e-3` | `0.4720` | `1.0976` | `0.8160` | `6.42e-3` | Y | `0.0305` | `1.02e-7` | Y | `2.385e-3` | `0.0057` |
| 1.0 | 0.30 | `5.109e-3` | `1.705e-3` | `0.3337` | `1.0000` | `0.8711` | `3.90e-3` | Y | `0.0185` | `9.56e-8` | Y | `5.549e-4` | `0.0037` |
| 1.0 | 0.60 | `2.357e-3` | `9.171e-4` | `0.3891` | `1.0000` | `0.8324` | `2.88e-3` | Y | `0.0131` | `1.47e-7` | Y | `4.285e-4` | `0.1181` |
| 1.0 | 1.00 | `1.067e-3` | `3.602e-4` | `0.3376` | `1.0000` | `0.7856` | `1.70e-3` | Y | `0.0086` | `6.45e-7` | Y | `3.750e-3` | `1.0000` |
| 3.0 | 0.05 | `1.325e-3` | `4.490e-4` | `0.3389` | `1.0000` | `0.7910` | `2.38e-3` | Y | `0.0439` | `3.37e-7` | Y | `2.071e-4` | `0.0514` |
| 3.0 | 0.30 | `1.227e-3` | `3.907e-4` | `0.3183` | `1.0000` | `0.7847` | `2.14e-3` | Y | `0.0304` | `3.81e-7` | Y | `3.551e-4` | `0.1824` |
| 3.0 | 0.60 | `8.763e-4` | `2.652e-4` | `0.3027` | `1.0000` | `0.7708` | `1.58e-3` | Y | `0.0208` | `5.30e-7` | Y | `1.111e-3` | `0.9978` |
| 3.0 | 1.00 | `4.953e-4` | `2.187e-4` | `0.4415` | `1.0000` | `0.7608` | `1.52e-3` | Y | `0.0121` | `7.06e-6` | Y | `3.195e-3` | `1.0000` |
| 10.0 | 0.05 | `4.840e-4` | `1.429e-4` | `0.2953` | `1.0000` | `0.7347` | `1.09e-3` | Y | `0.0664` | `1.23e-6` | Y | `6.025e-3` | `1.0000` |
| 10.0 | 0.30 | `4.419e-4` | `1.509e-4` | `0.3414` | `1.0000` | `0.7379` | `1.17e-3` | Y | `0.0444` | `1.37e-6` | Y | `4.025e-3` | `1.0000` |
| 10.0 | 0.60 | `3.640e-4` | `1.851e-4` | `0.5085` | `1.0000` | `0.7413` | `1.48e-3` | Y | `0.0275` | `1.84e-6` | Y | `2.984e-3` | `1.0000` |
| 10.0 | 1.00 | `3.857e-4` | `3.029e-4` | `0.7854` | `1.0000` | `0.7441` | `2.57e-3` | Y | `0.0143` | `8.97e-4` | Y | `4.687e-3` | `1.0000` |
| 30.0 | 0.05 | `2.741e-4` | `4.107e-4` | `1.4986` | `1.0000` | `0.7130` | `3.61e-3` | Y | `0.0669` | `3.63e-6` | Y | `1.892e-2` | `1.0000` |
| 30.0 | 0.30 | `2.988e-4` | `4.465e-4` | `1.4942` | `1.0000` | `0.7214` | `3.95e-3` | Y | `0.0444` | `4.05e-6` | Y | `1.402e-2` | `1.0000` |
| 30.0 | 0.60 | `3.820e-4` | `5.650e-4` | `1.4791` | `1.0000` | `0.7281` | `5.07e-3` | Y | `0.0274` | `7.84e-6` | Y | `9.006e-3` | `1.0000` |
| 30.0 | 1.00 | `6.391e-4` | `9.288e-4` | `1.4534` | `1.0000` | `0.7342` | `8.57e-3` | Y | `0.0067` | `5.38e-1` | Y | `8.454e-3` | `1.0000` |
| 100.0 | 0.05 | `1.258e-3` | `1.970e-2` | `15.6575` | `1.8480` | `0.5050` | `0.1860` | N | `0.4332` | `6.20e-4` | Y | `7.786e-2` | `1.0000` |
| 100.0 | 0.30 | `1.369e-3` | `2.732e-2` | `19.9571` | `2.0767` | `0.4978` | `0.2585` | N | `0.4161` | `3.84e-3` | Y | `5.804e-2` | `1.0000` |
| 100.0 | 0.60 | `1.657e-3` | `2.647e-2` | `15.9734` | `2.2518` | `0.5123` | `0.2521` | N | `0.2700` | `1.56e-1` | Y | `3.949e-2` | `1.0000` |
| 100.0 | 1.00 | `2.584e-3` | `3.047e-2` | `11.7905` | `2.2878` | `0.5276` | `0.2951` | N | `0.0000` | `1.0000` | N | `3.361e-2` | `1.0000` |

### 4.2 Exact $\bar{\mathcal{F}}$, Depletion, Clustering, and $\lambda_{\mathrm{Edd}}$-Boundary Diagnostics

- **$\bar{\mathcal{F}}$ ablation:** Omitting $\bar{\mathcal{F}}$ (`Fbar = 1`) shifts `(30, 1.0)` from `9.288e-4` to `1.628e-4` (`5.71x` spurious tightening, `e3_share` jumps `0.67% -> 89.05%`), `(100, 0.6)` from `2.647e-2` to `2.186e-3` (`12.11x` spurious tightening), and `(100, 1.0)` from `3.047e-2` to `1.897e-4` (`160.65x`).
- **Late 3-body depletion warning:** At `(100, 1.0)`, `arXiv:2607.06737v2` Eq. (20) yields `R_L3 * t0 / n_PBH = 8.66 > 1` (flagged `l3_depl_consistent_BHL0p1 = false`); removing late channels changes `f95_C` negligibly (`3.047e-2` vs `3.048e-2`) only because $p_{\mathrm{det}}$ suppresses the extreme-mass tail in the LVK band, whereas the $z=0$ unbinned rate is unphysically dominated by that tail.
- **Initial clustering sweep ($C_{\mathrm{cl}} \in \{1, 3, 10, 30\}, \sigma=0.6$):** At $M_{c,N} = 10\,M_\odot$, `f95_C` tightens monotonically from `1.851e-4` (`C=1`) to `1.508e-5` (`C=30`), while `C/Smat` remains `1.0000` because $f_{\mathrm{end}} C_{\mathrm{cl}}$ stays below the $S_L < 1$ threshold; at $M_{c,N}=1\,M_\odot, C_{\mathrm{cl}}=30$, `C/Smat` activates at `1.0112`.
- **Baryon-viability boundary ($\eta_b < 10\%$ at $\sigma = 0.6$):** $\lambda_{\mathrm{Edd}} \le 0.50$ at $1\,M_\odot$ (`0.38%` vs `11.8%` at `1.0`), $\le 0.30$ at $10\,M_\odot$ (`3.03%` vs `99.8%` at `0.50`), $\le 0.15$ at $30\,M_\odot$ (`1.59%` vs `11.9%` at `0.20`), and $\le 0.05$ at $100\,M_\odot$ (`1.43%` vs `25.2%` at `0.10`).

---

## 5. Legacy 2,048-Cell Pivot Archive Audit (`data/legacy_pivot_summary.json`)

Read-only audit of the 4-task exploratory MC archive (2,048 parameter cells, 61,440 channel-redshift bins, 500,000 draws/cell, $M_c = 15\,M_\odot$) verified exact internal identity `max_abs_diff(ch0, ch1) = 0.0` and `ch2 = 0` at `delta=1, g=0, tau=0`, while exposing:
- `12,186 / 61,440` (**`19.83%`**) zero-weight bins; `283 / 2,048` zero `ch=0` bins at $z \in [0, 0.1]$ with median nonzero `N_eff = 78.00` (`965 / 2,048` with `N_eff < 100`).
- `9 / 12` checked `(sigma, growth)` combinations violating $\eta_b \le 1$ at $f = 1$ under the impulsive growth rule $u = m \exp(\min(1, g m / 30))$.
- `-10.73%` error in the rational luminosity-distance proxy $d_L(z) = 4.44 z (1+0.75z)/(1+0.28z)$ at $z=2$ (`14.231` vs exact `15.942 Gpc`).
- Omitted $S_E, S_L, \bar{\mathcal{F}}$, zero-angular-momentum hardening, and GW likelihood inference.

---

## 6. Primary-Source Audit (`data/audit_report.json`)

Twelve programmatic checks (`checked_by_calculation`, **7 flagged**, zero hardcoded booleans) plus 22 manual literature entries (`manual_reading_only`) covering all three card sources (`arXiv:2601.06024v2`, `arXiv:2506.06648v4`, `arXiv:2607.06737v2`), `arXiv:2404.08416v2`, `arXiv:2605.15749v2`, `arXiv:2604.19316v1`, `arXiv:2512.12227v1`, `arXiv:2508.18083v2`, and foundational papers. Visual PNG inspection of `arXiv:2404.08416v2` pp. 15–17, 24–25 and `arXiv:2605.15749v2` pp. 5–6 directly confirmed `AUD-01` (`53/27`), `AUD-02` (`-21/74`), `AUD-03` (`p_1(m_1,m,m_2)` in Eq. (80)), and caught an extra $x^a$ factor in our own early draft of Eq. (47) (fixed before final runs).
