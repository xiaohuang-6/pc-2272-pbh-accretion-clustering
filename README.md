# Joint Accretion and Clustering Corrections to Merger-Rate Bounds on Extended Primordial Black-Hole Populations — Certified Partial Result (`PC-2272`)

This repository contains a self-contained, deterministic, triple-verified (`SymPy 1.14.0`, 80-dps `mpmath 1.4.1` / `python-flint 0.9.0` Arb ball enclosures, and zero-warning ISO C++17) **partial result** for [PC-2272](https://openrsi.foundation/openrsi-physics/commons/p/PC-002272/).

## Scope & Honest Limitations

We do **not** claim a full cosmological hydrodynamical $N$-body simulation, coupled eccentricity/spin evolution under accretion disks, CMB/21-cm radiative-efficiency coupling for sub-Eddington outflows, or an official proprietary LVK injection-based hierarchical likelihood (nor GWTC-5/GWTC-6 inference). What we deliver is:

1. **Exact symbolic theorems (`src/exact_symbolic_proofs.py`, `data/symbolic_results.json`)** covering lognormal number-vs-mass convention conversion, finite-baryon depletion ODE global viability, exact orbital angular-momentum invariants under Jeans ($\dot{\mathbf{v}}_i = 0$) vs zero-angular-momentum COM ($\dot{\mathbf{p}}_i = 0$) accretion, exact $\mathcal{F}(m_1,m_2,m_3)$ homogeneity and Eq. (80) symmetrization, ROM08 & Park–Ricotti asymptotic theorems, the non-monotonic crossover theorem for inferred bounds, and initial clustering $C_{\mathrm{cl}}$ non-monotonicity.
2. **Deterministic zero-shot-noise ISO C++17 coupled population solver (`src/pbh_core_solver.cpp`, `data/cpp_results.json`)** comparing five models on identical Planck 2018 cosmology, exact early binary conservation at $z_{\mathrm{eq}} = 3402$, exact early three-body mass-composition factor $\bar{\mathcal{F}}(m_1, m_2)$ (`arXiv:2404.08416v2` Eqs. (75) and corrected Eq. (80), lightest BH ejected), exact ROM08 / `arXiv:2607.06737v2` Eq. (10) DM mini-halo growth with $r_h$ smoothing, finite-baryon depletion feedback, initial spatial clustering sweep $C_{\mathrm{cl}} \in \{1, 3, 10, 30\}$, continuous $\lambda_{\mathrm{Edd}} \in [0.02, 1.0]$ scan, late virialized-halo 2-body/3-body channels (`arXiv:2607.06737v2` Eqs. (19)–(21)) with explicit depletion consistency check, and a calibrated analytic O1–O4a Finn–Chernoff selection proxy.
3. **80-dps `mpmath` / 50-digit Arb interval certification & machine-precision C++17 cross-check (`src/arb_certify.py`, `data/arb_certificates.json`)**, agreeing to `max_rel_err = 4.190e-12` across all 21 primitives (with `GL64` vs `GL128` difference `0.000e+00` and grid convergence `0.17%`).
4. **Read-only audit of the legacy 2,048-cell / 61,440-bin exploratory MC archive (`src/audit_legacy.py`, `data/legacy_pivot_summary.json`)**.
5. **Dynamic primary-source printed-PDF / HTML audit (`src/audit_primary_sources.py`, `data/audit_report.json`)** covering 12 programmatic checks (7 flagged, zero hardcoded booleans) and 22 manual literature entries, including visual PNG verification of `arXiv:2404.08416v2` pp. 15–17, 24–25 and `arXiv:2605.15749v2` pp. 5–6.
6. **34-test adversarial tamper suite (`src/tamper_suite.py`)**, SHA-256 manifest (`manifest.json`), and one-command verifier (`./verify.sh`).

## Key Findings

- **Baryon-viable Park–Ricotti feedback (`PR`, $c_s^{\mathrm{in}}/c_s = 25$):** Static suppression $(c_s/c_s^{\mathrm{in}})^5 = 25^{-5} = 1.024 \times 10^{-7}$ yields $\eta_b < 10^{-6}$ and `f95_C / f95_fixed = 1.0000` at all 20/20 grid points ($M_{c,N} \in \{1, 3, 10, 30, 100\}\,M_\odot$, $\sigma \in \{0.05, 0.30, 0.60, 1.00\}$).
- **Sub-Eddington BHL (`BHL_0p10`, $\lambda_{\mathrm{Edd}} = 0.10$, $z_{\mathrm{cut}} = 7$):** Baryon-viable ($\eta_b < 10\%$) at **16/20** points ($M_{c,N} \le 30\,M_\odot$: $\eta_b = 0.109\%\text{–}0.857\%$), and `0.186–0.295` at $M_{c,N} = 100\,M_\odot$ (flagged `baryon_viable_BHL0p1 = false`). Relative to fixed mass, `f95_C / f95_fixed` spans `0.2953x` at `(10, 0.05)` and `0.3027x` at `(3, 0.60)` through a crossover between $10$ and $30\,M_\odot$ (`1.4791x` at `(30, 0.60)`) up to `11.79x–19.96x` at $100\,M_\odot$. Against the like-for-like matched separable baseline (`Model_S_mat`: identical baryon depletion, Jeans hardening, $z_{\mathrm{cut}}=7$, conserved $S_E/\bar{\mathcal{F}}$ at $z_{\mathrm{eq}}$, frozen $S_L(f_0)$), coupling via $S_L(f_{\mathrm{end}})$ produces `1.0000x` at 15/20 sparse-cluster points, `1.0976x` at `(1, 0.05)`, and `1.8480x–2.2878x` weakening at all 4 $M_{c,N}=100\,M_\odot$ points.
- **Orbital angular-momentum prescription (`Zero-L` vs `Jeans`):** Exact derivation gives $\tau_{\mathrm{GW}} \propto m^{-7}$ (Jeans, $aM=\mathrm{const}$) vs $\tau_{\mathrm{GW}} \propto m^{-15}$ (zero-angular-momentum COM, $a\mu^2 M=\mathrm{const}$), an $m^{-8}$ ratio that tightens `f95` across all 20/20 points (`0.4978x–0.8711x`).
- **Exact $\bar{\mathcal{F}}(m_1, m_2)$ ablation:** Omitting $\bar{\mathcal{F}}$ causes `5.71x` spurious tightening at `(30, 1.0)` (inflating early 3-body share from `0.67%` to `89.05%`), `12.11x` at `(100, 0.6)`, and `160.65x` at `(100, 1.0)`.
- **Late 3-body depletion warning (`arXiv:2607.06737v2` Eq. (20)):** At `(100, 1.0)`, the $M^{39/7}$ upper tail yields $\mathcal{R}_{L3} t_0 / n_{\mathrm{PBH}} = 8.66 > 1$ (flagged `l3_depl_consistent_BHL0p1 = false`).
- **Extreme-accretion sensitivity study (`BHL_1p0_dep`, $\lambda_{\mathrm{Edd}} = 1.0$, $N_{\mathrm{exp}} = 3$ contour — NOT 95% CL bounds):** Baryon-exhausted ($\eta_b \ge 0.999$) at **14/20** points (and $\eta_b > 0.10$ at **17/20** points, with `(3, 0.6)` at `0.9978`, `(3, 0.3)` at `0.1824`, and `(1, 0.6)` at `0.1181`); explicitly flagged `sensitivity_study_only_BHL1p0 = true`.
- **Reproducibility:** Run `./verify.sh` (requires `python3` with `sympy`, `mpmath`, `flint`, and `g++ >= 11`). All compiled binaries go to a temporary directory, leaving the repository clean (`PYC_COUNT=0`, `LEAK_HITS=0`, `34/34` tamper tests rejected).

## Layout

- `proof.md` — Complete theorem statements, derivations, tables, audit notes, and honest limitations.
- `src/exact_symbolic_proofs.py` — SymPy 1.14.0 proofs (Theorems T1–T4).
- `src/pbh_core_solver.cpp` — Zero-dependency ISO C++17 deterministic solver.
- `src/arb_certify.py` — 80-dps `mpmath` / 50-digit Arb certification and C++17 cross-check.
- `src/audit_legacy.py` — Read-only audit of the 2,048-cell / 61,440-bin exploratory MC archive.
- `src/audit_primary_sources.py` — Dynamic 12-check primary-source audit (7 flagged) + 22 manual entries.
- `src/tamper_suite.py` — 34-test adversarial math/physics/manifest tamper suite.
- `src/build_manifest.py` — SHA-256 manifest builder and verifier.
- `data/*.json` — Deterministic machine-readable outputs.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log; `log.md` — chronological notes.
- `verify.sh` — Full end-to-end verification script.
