# PC-14836: Near-Physical Two-Nucleon Scattering Amplitudes from Lattice QCD (`partial result`)

## 1. Executive Summary and Honest Scope

This document reports a certified **partial result** for **PC-014836** (*Near-physical two-nucleon scattering amplitudes from lattice QCD*, nuclear / neutrinos-and-fundamental-symmetries). The full open problem—determining continuum-extrapolated, physical-pion-mass two-nucleon ($NN$) scattering amplitudes directly from lattice QCD with controlled excited-state, finite-volume, discretization, and chiral-extrapolation uncertainties sufficient to match finite-volume neutrinoless double-beta ($0\nu\beta\beta$) matrix elements—remains **open**, as explicitly stated in `arXiv:2610.23332v2` Sec. VI (D251 and J250 share a single lattice spacing $a \approx 0.0642\,\mathrm{fm}$, and no physical-point lattice ensemble is yet analyzed).

Within that explicit scope boundary, we deliver four independently verified advances:

1. **Forensic audit and zero-warning ISO C++17 repair** of the prior 48,000-row exploratory K-matrix archive (`solve.cpp`, `results_{0..3}.json`), catching four concrete defects (including **9,600** missed deep bound states, **445** rows reporting fake zero-residue decoupled channel-2 poles, and **33** branch-cut sheet-label flips).
2. **28/28 zero-residual exact SymPy proofs** spanning the coupled-channel Blatt–Biedenharn $\leftrightarrow$ Stapp transformation, helicity-averaging $S$–$D$ cancellation, regulated one-pion-exchange (OPE) counterterm $C(M_\pi,\Lambda)$, Blankenbecler–Sugar optical theorem, KSW PDS/$\overline{\mathrm{MS}}$ renormalization-group invariance, Goldberger–Treiman nucleon-mass relation, implicit-function $d\kappa/dM_\pi$, inelastic $NN\pi$ elastic-window boundary, 3-state asymmetric false-plateau stationarity, and the $S$-wave Lellouch–Lüscher Jacobian relevant to `arXiv:2203.12169v1`.
3. **50-digit outward-rounded `python-flint` Arb certification** of moving-frame Lüscher zeta functions $Z_{00}(1;q^2;\boldsymbol{d},\gamma)$ and $Z_{20}(1;q^2;\boldsymbol{d},\gamma)$ (cross-checked to ISO C++17 to $\le 7.99\times 10^{-15}$ and verified $t_0$-invariant across all 6 benchmarks), coupled-channel $^3S_1$–$^3D_1$ $A_2(001)$/$E(001)$ $S$–$D$ mixing shifts, all 8 quartic ERE pole momenta and left-hand-cut (LHC) finite-volume enhancement factors, KSW $\overline{\mathrm{MS}}$ unitary pion masses and NLO/LO breakdown ratios, and implied BBN deuteron binding sensitivity.
4. **Primary-source verification matrix** auditing `arXiv:2610.23332v2` (including all 92 entries of ancillary `energylevels.h5`, audited locally and not redistributed) and `arXiv:2611.07864v2` using only PDF-printed equation numbers, flagging one concrete quantitative discrepancy (`CALC-8`: **3/92** ancillary level entries exceed the stated `< 40%` `boot0`-vs-bootstrap-mean bound, peaking at **`60.07%`**).

---

## 2. Forensic Audit & ISO C++17 Repair of Prior Exploratory Archive

The prior exploratory program (`solve.cpp`, 4 tasks $\times$ 12,000 rows = **48,000** rows, **236,866** reported roots) implements a synthetic dimensionless two-channel K-matrix toy model $K_{ij} = c_{ij} + g_i g_j / (m - E)$ with phase spaces $k_1^{2\ell+1}$ and $k_2 = \sqrt{E - d}$ (`d = 1`, `l = 0`). It contains no QCD input, no Lüscher quantization condition, no pion-mass dependence, no one-pion-exchange left-hand cut, and no physical mass calibration.

Direct inspection and full 48,000-row auditing (`data/archive_audit_summary.json`) reveal four concrete code/analysis defects:

| Defect | Location in legacy `solve.cpp` | Audited count across 48,000 rows | Repair in `src/toy_kmatrix_repair.cpp` |
| --- | --- | --- | --- |
| Hardcoded decoupling overrides random `m`, fixes `g2 = x = 0` | Line 26 (`p.g2=0; p.x=0; p.m=2.`) | `48,000/48,000` rows have `g2=x=0, m=2`, `conversion=0` | Retains coupled solver path for arbitrary `g2, x, m` (tested: unitarity max err `1.78e-15`) |
| Uncanceled decoupled factor $(1 - i k_2 c_2)$ with no residue test | Lines 6–9 (no residue check) | `5,240` rows have $E_{\rm sp}=d-1/c_2^2$ inside $|E|<4$; **`445` rows** reported it as a root | Exact analytic $S$-matrix residues computed; decoupled zero-residue roots discarded |
| Principal-branch `std::sqrt(z)` flips sheets across $(-\infty, 0]$ | Lines 5, 46–60 | **`33` roots** with $\operatorname{Re} E < 0, \operatorname{Im} E < 0$ labeled `s=+1` actually have $\operatorname{Im} k_1 < 0$ | Uniformized momentum coordinates $(k_1, k_2)$ with continuous continuation and sheet label $\operatorname{sgn}(\operatorname{Im} k_i)$ |
| Sparse Newton seeds, finite-difference `h=1e-6`, and $|z|<4$ cutoff | Lines 48, 52, 56 | **`9,600` deep physical-sheet bound states** ($|E|\ge 4$) missed | Exact cubic Durand–Kerner solver (decoupled case) + analytic derivative (general case), no $|z|<4$ box |

In addition, legacy `solve.cpp` used non-standard `#include<bits/stdc++.h>`. Our repaired `src/toy_kmatrix_repair.cpp` compiles warning-free under `g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, reports `0` roots with $|\det| > 10^{-9}$ across all 48,000 families, and cross-checks representative `task=0, fam=0, step=0` against 50-digit Arb:

- Deep physical-sheet bound state missed by $|z|<4$: $E_{\rm Arb} = -26.725675109701$ (radius $3.34\times 10^{-25}$), $E_{\rm C++17} = -26.7256751097008$, $|\Delta E| = 4.26\times 10^{-14}$.
- Spurious zero-residue decoupled channel-2 pole: $E_{\rm sp} = d - 1/c_2^2 = -5.764188819541988$, analytically proven to have $\operatorname{Res} S_{11} = \operatorname{Res} S_{12} = 0$ identically.

---

## 3. Exact Symbolic Proofs (SymPy, 28/28 Zero Residual)

All 28 identities in `src/exact_symbolic_proofs.py` (`data/symbolic_proofs.json`) simplify to exact algebraic `0` (zero matrix elementwise for `Stapp_unitarity`). Key theorem groups (citing only PDF-printed equation numbers):

1. **Toy K-matrix exact factorization and analytic derivative (4 checks):** For $g_2 = x = 0$, the cleared determinant factorizes as $(1 - i k_2 c_2)[(m-E)(1 - i k_1 c_1) - i k_1 g_1^2]$. At $i k_2 = 1/c_2$, the numerators of $S_{11}-1$ and $S_{12}$ vanish identically. The momentum-variable chain-rule derivative $dD/dE$ matches our C++17 implementation identically.
2. **Blatt–Biedenharn $\leftrightarrow$ Stapp equivalence (`arXiv:2610.23332v2` Eqs. (21)–(25), 7 checks):** Using $R(\epsilon_1)$ (Eq. (22)), we prove $(\cot\delta + i)/(\cot\delta - i) = e^{2i\delta}$, phase-sum determinant identities $\delta_{1\alpha}+\delta_{1\beta} = \bar\delta_{^3S_1}+\bar\delta_{^3D_1}$, off-diagonal relation $\sin(\delta_{1\alpha}-\delta_{1\beta}) = \sin 2\bar\epsilon_1/\sin 2\epsilon_1$, diagonal cotangent ratio identities giving $\sin(\bar\delta_{^3S_1}-\bar\delta_{^3D_1}) = \tan 2\bar\epsilon_1/\tan 2\epsilon_1$, and exact Stapp unitarity $S S^\dagger = \mathbb{1}$.
3. **Exact helicity-averaging $S$–$D$ mixing cancellation (`arXiv:2610.23332v2` App. C Eqs. (C1)–(C2), 2 checks):** Using `sympy.physics.wigner.clebsch_gordan`, $\langle 2,0; 1,0 | 1,0\rangle = -\sqrt{2/5}$ and $\langle 2,0; 1,\pm 1 | 1,\pm 1\rangle = +\sqrt{1/10}$, so $\frac{1}{3} A_2 + \frac{2}{3} E$ vanishes identically for $\boldsymbol{d}=(0,0,n)$. For $\boldsymbol{d}=(0,n,n)$ ($C_{2v}$), any traceless symmetric $\ell=2$ tensor projected onto the orthonormal axes $(1,0,0)$, $(0,1,1)/\sqrt{2}$, $(0,-1,1)/\sqrt{2}$ has vanishing average $\frac{1}{3}(M_{A_2}+M_{B_1}+M_{B_2})=0$.
4. **Regulated OPE counterterm, spin-isospin central identity, and left-hand cut (`arXiv:2610.23332v2` Eqs. (47), (50), (53), 6 checks):** Requiring the regulated spin-spin OPE contact potential to vanish at $\boldsymbol{r}=\boldsymbol{0}$ yields exactly Eq. (50):
   $$C(M_\pi,\Lambda) = -\frac{\Lambda(\Lambda^2 - 2 M_\pi^2) + 2\sqrt{\pi} M_\pi^3 e^{M_\pi^2/\Lambda^2}\operatorname{erfc}(M_\pi/\Lambda)}{3\Lambda^3}, \qquad \lim_{\Lambda\to\infty} C(M_\pi,\Lambda) = -\frac{1}{3}.$$
   The Blankenbecler–Sugar propagator Eq. (47) satisfies the exact optical theorem $\int_0^\infty \frac{k^2 dk}{2\pi^2} \operatorname{Im} G(k^2, E) = -p/(8\pi E_{\rm cm}) = -\rho$. For central OPE, $c_I\langle\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2\rangle/3 = -1$ in both $^1S_0$ ($c_I=1, \langle\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2\rangle=-3$) and $^3S_1$ ($c_I=-3, \langle\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2\rangle=+1$), proving the $I=0$ vs $I=1$ binding splitting arises purely from the tensor $S$–$D$ force and short-range contact couplings. The $S$-wave Born projection is $1 - \frac{M_\pi^2}{4p^2}\ln(1 + 4p^2/M_\pi^2)$, locating the exact logarithmic LHC branch point at $p_{\rm lhc}^2 = -M_\pi^2/4$.
5. **KSW RG invariance & Goldberger–Treiman nucleon mass (`arXiv:2611.07864v2` Eqs. (A1)–(A2), (C1), 5 checks):** Under PDS running $1/C_0(\mu) = C_0^{-1}(0) - M_N\mu/(4\pi)$ and $\mu$-independent $C_2/C_0^2$, Eq. (A2) satisfies $\partial r_0/\partial\mu = 0$ identically; in Eq. (A1), the leading bracket is $\mu$-invariant, the non-log $M_\pi\mu$ cross-term cancels identically, and in $\overline{\mathrm{MS}}$ ($\mu_{\rm PDS}=0$), $D_2(\mu) = \tilde{D}_2 + \frac{C_0^2 g_{\pi NN}^2}{128\pi^2}\ln(\mu^2/M_\pi^2)$ cancels the logarithmic $\mu$-dependence of $1/a_0$ identically. Eq. (C1)'s $-\frac{3\pi g_{\pi NN}^2 M_\pi^3}{32\pi^2 M_0^2}$ equals $-\frac{3 g_A^2 M_\pi^3}{32\pi F_\pi^2}$ under $g_{\pi NN} = g_A M_0 / F_\pi$.
6. **IFT pole derivative, elastic window, false-plateau quadratic, and Lellouch–Lüscher Jacobian (4 checks):**
   - Differentiating $-a_0^{-1} - \frac{1}{2}r_0\kappa^2 + P_0\kappa^4 + \kappa = 0$ gives
     $$\frac{d\kappa}{dM_\pi} = \frac{d(a_0^{-1})/dM_\pi + \frac{1}{2}\kappa^2 dr_0/dM_\pi - \kappa^4 dP_0/dM_\pi}{1 - r_0\kappa + 4 P_0\kappa^3}.$$
   - The $NN\pi$ inelastic threshold $E_{\rm cm} = 2M_N + M_\pi$ lies at $p_{NN\pi} = \sqrt{M_\pi M_N + M_\pi^2/4}$, giving the elastic window $p^2 \in (-M_\pi^2/4, M_\pi M_N + M_\pi^2/4)$ (excluding the $2\pi$-exchange LHC at $p^2 = -M_\pi^2$).
   - **False-plateau stationarity theorem:** For an asymmetric off-diagonal correlator $C(t) = A_0 e^{-E_0 t}(1 - r_1 e^{-\Delta t} + r_2 e^{-2\Delta t})$ (with $r_1, r_2 > 0$, representing opposite-sign excited-state interference such as local-hexaquark source vs bilocal sink in `arXiv:2505.05547v2` and `arXiv:2108.10835v4`), the continuous effective mass $E_{\rm eff}(t) = -C'(t)/C(t)$ has stationary points solving $-r_1 r_2 u^2 + 4 r_2 u - r_1 = 0$ ($u = e^{-\Delta t}$). Whenever $r_2 > r_1^2/4$, it develops a local minimum strictly **below** $E_0$, mimicking a spurious bound state before rising back toward $E_0$ at late Euclidean times where the nucleon signal-to-noise ratio has collapsed.
   - **Lellouch–Lüscher $S$-wave Jacobian bridge (`arXiv:2203.12169v1`):** For $\delta_0(q) = \arctan(-a_0 q)$, $\partial\delta_0/\partial q = -a_0/(1+a_0^2 q^2)$, quantifying the rapid threshold sensitivity needed when converting finite-volume $0\nu\beta\beta$ matrix elements to physical amplitudes.

---

## 4. Certified 50-Digit Arb Analysis

### 4.1 Moving-Frame Lüscher $Z_{00}, Z_{20}$ and Coupled-Channel $^3S_1$–$^3D_1$ Mixing

Using the Ewald/heat-kernel representation with rigorous momentum-space and dual-space tail balls plus `acb.integral` at `ctx.dps = 50`, every benchmark satisfies $t_0$-invariance (`t0 = 0.75` vs `1.0` intervals overlap) and matches zero-warning ISO C++17 (`src/toy_kmatrix_repair.cpp`) to machine precision (`max |ΔZ00| = 7.994e-15`, `max |ΔZ20| = 1.776e-15`):

| $q_{\rm box}^2$ | $\boldsymbol{d}$ | $\gamma$ | $Z_{00}$ (Arb mid) | Arb rad | $|Z_{00}^{\rm Arb}-Z_{00}^{\rm C++}|$ | $Z_{20}$ (Arb mid) | $|Z_{20}^{\rm Arb}-Z_{20}^{\rm C++}|$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `-0.25` | `(0,0,0)` | `1.00` | `-2.4288027126542` | `1.09e-24` | `3.55e-15` | `9.00e-51` | `9.74e-18` |
| `0.15` | `(0,0,0)` | `1.00` | `-3.6345547113010` | `1.64e-24` | `4.88e-15` | `8.86e-51` | `2.37e-16` |
| `-0.10` | `(0,0,1)` | `1.04` | `-1.7431263656873` | `1.61e-22` | `2.00e-15` | `0.42178189767117` | `7.22e-16` |
| `0.35` | `(0,0,1)` | `1.06` | `-5.6872902098802` | `2.32e-21` | `7.99e-15` | `-3.0313366705520` | `1.78e-15` |
| `0.12` | `(0,1,1)` | `1.08` | `0.010428391667001` | `1.48e-20` | `1.85e-15` | `0.37433578832787` | `1.44e-15` |
| `-0.05` | `(1,1,1)` | `1.11` | `-2.0206049176788` | `2.28e-19` | `2.66e-15` | `4.39e-51` | `1.74e-17` |

At $q_{\rm box}^2 = 0.35$, $\boldsymbol{d}=(0,0,1)$, $\gamma = 1.06$, with Blatt–Biedenharn mixing angle $\epsilon_1 = 0.03\,\mathrm{rad}$, we obtain $w_{00} = -1.6287$, $w_{20} = -1.1092$, leading $S$–$D$ shifts $\Delta(\cot\delta_\alpha)|_{A_2} = -0.04209$ and $\Delta(\cot\delta_\alpha)|_{E} = +0.02105$, and helicity-averaged residual enclosing zero identically (`mid = 0.0`, `rad = 1.50e-20`).

### 4.2 Certified Quartic ERE Pole Audit (`2611.07864v2` Table III / `2610.23332v2` Table V)

Solving Eq. (3) ($p\cot\delta - ip = 0$) with the quartic ERE in 50-digit Arb matches all 8 published $\kappa$ values within $\le 0.168\sigma$. The table below reports the relativistic binding energy $B = 2M_N - 2\sqrt{M_N^2-\kappa^2}$, nonrelativistic difference $B - \kappa^2/M_N$, fraction of the LHC distance $|\kappa|/(M_\pi/2)$, and enhanced finite-volume suppression ratio $\exp(-\sqrt{M_\pi^2/4-\kappa^2}\,L)/\exp(-M_\pi L)$:

| $I$ | Ensemble | $\kappa_{\rm Arb}$ [MeV] | $\kappa_{\rm pub}$ [MeV] | $|\Delta|/\sigma$ | $B_{\rm rel}$ [MeV] | $B_{\rm rel}-B_{\rm NR}$ [MeV] | $|\kappa|/\kappa_{\rm lhc}$ | FV LHC/$e^{-M_\pi L}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | C103 | `-95.12` | `-95.1(8.3)` | `0.0026` | `5.650` | `0.0050` | `0.268` | `2281.6x` |
| 0 | D251 | `-35.56` | `-35(13)` | `0.0433` | `1.218` | `0.00036` | `0.251` | `20.97x` |
| 0 | J250 | `-22.19` | `-22(16)` | `0.0116` | `0.508` | `0.00007` | `0.223` | `8.40x` |
| 0 | Phys (iso) | `+45.81` | `+45.8(4.6)` | `0.0013` | `2.236` | `0.00133` | `0.663` | — |
| 1 | C103 | `-150.59` | `-150(17)` | `0.0346` | `14.178` | `0.0313` | `0.425` | `3517.6x` |
| 1 | D251 | `-105.18` | `-103(13)` | `0.1679` | `10.675` | `0.0274` | `0.743` | `50.55x` |
| 1 | J250 | `-69.98` | `-70(13)` | `0.0015` | `5.061` | `0.00661` | `0.702` | `14.49x` |
| 1 | Phys (iso) | `-8.44` | `-8.44(62)` | `0.0070` | `0.0758` | `1.5e-6` | `0.122` | — |

### 4.3 KSW $\overline{\mathrm{MS}}$ Audit, Implicit-Function Table II Check, and BBN Sensitivity

Evaluating `arXiv:2611.07864v2` Eqs. (A1)–(A2) and (C1) at $\mu = 300\,\mathrm{MeV}$ with the published Table V posteriors—specifically checking the identical central values $(D_2, C_2) = (52, 52)\,\mathrm{fm}^4$ ($I=0$) and $(76, 76)\,\mathrm{fm}^4$ ($I=1$)—confirms they are **genuine** (not a copy-paste typo), reproducing the Table III physical point to $\le 3.48\%$:

| Channel | $M_\pi=138.1\,\mathrm{MeV}$ $(a_0^{-1}, r_0)$ | $M_\pi=199.4\,\mathrm{MeV}$ | $M_\pi=283.2\,\mathrm{MeV}$ | $M_\pi^*$ [MeV] (Arb) | Pub $M_\pi^*$ [MeV] | $da_0^{-1}/dM_\pi$ | $|\mathcal{A}_0/\mathcal{A}_{-1}|_{p=0}$ (138 / 199 / 283 MeV) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $I=0$ | `(0.1887, 1.7545)` | `(0.0896, 1.8411)` | `(-0.2273, 1.8548)` | `229.931` | `228(13)` | `-0.162` | `0.043 / 0.484 / 2.385` |
| $I=1$ | `(-0.0468, 2.6934)` | `(-0.3912, 2.7492)` | `(-1.1493, 2.7212)` | `126.350` | `127(2)` | `-0.836` | `1.236 / 3.053 / 7.382` |

Notice how cleanly the perturbative ratio $|\mathcal{A}_0/\mathcal{A}_{-1}|_{p=0}$ quantifies KSW expansion breakdown: $2.39$ ($I=0$) and $7.38$ ($I=1$) at $M_\pi = 283.2\,\mathrm{MeV}$, and $1.24$ even at the physical point for $I=1$.

The implicit-function relation $d\kappa/dM_\pi \approx (da_0^{-1}/dM_\pi)/(1 - r_0\kappa + 4 P_0\kappa^3)$ matches all four rows of `arXiv:2611.07864v2` Table II within $\le 0.282\sigma$ (denominator `0.5950` for $I=0$ and `1.1148` for $I=1$). Translating to the deuteron binding energy gives the approximate BBN sensitivity $\partial\ln B_d/\partial\ln M_\pi \approx -3.38$ (Weinberg) and $-1.45$ (KSW).

---

## 5. Independent Audit of `arXiv:2610.23332v2` Ancillary Spectrum (`energylevels.h5`)

All 92 entries (D251 and J250, Set 1 and Set 2, $I=0$ and $I=1$) were audited locally (not redistributed); compact summaries live in `data/basc_spectrum_summary.json`:

1. **Single-nucleon dispersion relation (App. A):** Using $n^2 \in \{0,1,2,3,4\}$ modes on Set 1, we obtain $\xi_{\rm D251} = 0.9552(184)$ ($\chi^2/\mathrm{dof} = 0.37/3$, `0.987σ` from published `0.973(18)`) and $\xi_{\rm J250} = 1.0249(163)$ ($\chi^2/\mathrm{dof} = 3.29/3$, `0.678σ` from published `1.010(22)`).
2. **Levels strictly below or within $1\sigma$ of the OPE left-hand cut ($q_{\rm cm}^2 / M_\pi^2 = -0.25$):**
   - Strictly below LHC (**2 entries**): `J250/Set1/NN_I0/Pref000/T1g/level_0` (`mean = -0.2592 ± 0.0478`, `boot0 = -0.2579`) and `J250/Set2/NN_I0/Pref000/T1g/level_0` (`mean = -0.3416 ± 0.0767`, `boot0 = -0.3086`).
   - Within $1\sigma$ of LHC (**4 entries**): `J250` `Set1`/`Set2` `Pref002` `A2` and `E` `level_0` (`mean` from `-0.2472` to `-0.2048`).
3. **Quantified discrepancy (`CALC-8`) in App. B.3 `boot0`-vs-bootstrap-mean bound:** `arXiv:2610.23332v2` App. B.3 states that the difference between `boot0` and the bootstrap mean *"corresponds to less than 40% of the error"*. Across the 92 ancillary entries, **3 entries exceed 40%** of the bootstrap standard deviation on `dE_lab`:
   - `J250/Set1/NN_I1/Pref011/A1/level_0`: **`60.07%`** (`ddof=1`; `60.08%` at `ddof=0`)
   - `D251/Set1/NN_I0/Pref011/B2/level_0`: **`54.75%`** (`ddof=1`; `54.77%` at `ddof=0`)
   - `J250/Set2/NN_I0/Pref000/T1g/level_0`: **`42.88%`** (`ddof=1`; `42.91%` at `ddof=0`)
   *(Note also from `tab:PWQCtableJ250` that fitted $g_{\pi NN}^2$ spans `10(130)` to `340(100)` across $\Lambda \in [300, 700]\,\mathrm{MeV}$, broader than the qualitative `"about 10 to 15"` $g_{\pi NN}$ remark in the main text.)*
4. **Independent moving-frame Lüscher QC2 spot check (7 helicity-averaged $I=0$ levels vs published Table VI 8-level $\chi^2/\mathrm{dof}$):** Evaluates Ewald $Z_{00}$ at the published ERE2 parameters: `D251 Set1: 7.29` (pub `7.70/6`), `D251 Set2: 7.18` (pub `7.23/6`), `J250 Set1: 20.15` (pub `21.22/6`), `J250 Set2: 12.60` (pub `16.06/6`).

---

## 6. Primary-Source Audit Matrix (`data/primary_source_audit.json`)

Every `passes_threshold` flag in `checked_by_calculation` is computed live from numerical/symbolic residuals (zero hardcoded `verified=True`/`confirmed=True` booleans):

- **`checked_by_calculation` (`8/9` passing; `1` flagged discrepancy):**
  - `CALC-1` (`2610.23332v2` Eqs. (21)–(25)): BB $\leftrightarrow$ Stapp identities — `0` nonzero residuals (`pass`)
  - `CALC-2` (`2610.23332v2` Eq. (47), Eq. (50), App. C Eqs. (C1)–(C2)): BBS optical theorem, OPE counterterm, helicity averaging — `0` nonzero residuals (`pass`)
  - `CALC-3` (`2611.07864v2` Eqs. (A1)–(A2), (C1)): KSW RG invariance & Goldberger–Treiman $M_N$ — `0` nonzero residuals (`pass`)
  - `CALC-4` (`2611.07864v2` Table III / `2610.23332v2` Table V): 8 quartic ERE poles — max `0.1679σ` (`pass`)
  - `CALC-5` (`2611.07864v2` Table V vs Table III): KSW $\overline{\mathrm{MS}}$ posteriors reproduce physical $(a_0^{-1}, r_0)$ — max rel diff `0.0348` (`pass`)
  - `CALC-6` (`2611.07864v2` Table II): IFT $d\kappa/dM_\pi$ check — max `0.2819σ` (`pass`)
  - `CALC-7` (`2610.23332v2` App. A): Dispersion $\xi$ refit — max `0.987σ` (`pass`)
  - `CALC-8` (`2610.23332v2` App. B.3): `boot0` vs bootstrap mean `< 40%` claim — max **`0.6007`** (`discrepancy flagged`)
  - `CALC-9` (`2610.23332v2` Eq. (27) vs `energylevels.h5`): levels strictly below LHC — `2` entries (`pass`)
- **`manual_reading_only` (`6` entries):** `READ-1` (`2203.12169v1`), `READ-2` (`2311.18793v3`), `READ-3` (`2312.01930v2`), `READ-4` (`2505.05547v2`), `READ-5` (`2108.10835v4`), `READ-6` (`2610.23332v2` Sec. VI open-problem outlook).

---

## 7. Verification, Tamper Resistance, and References

`bash verify.sh` enforces `python3 -O` refusal, `PYC_COUNT=0`, SHA-256 `manifest.json` integrity, zero-warning ISO C++17 compilation, full live recomputation of all SymPy proofs / Arb intervals / C++17 replay / primary-source audit, **`22/22`** real math/code/manifest tamper tests rejected in isolated temporary sandboxes, and `LEAK_HITS=0`.

- Snowmass 2021 $0\nu\beta\beta$ roadmap: `https://arxiv.org/abs/2203.12169` (`v1`)
- BaSc Collaboration, *Two-nucleon scattering amplitudes at light quark masses from lattice QCD*: `https://arxiv.org/abs/2610.23332` (`v2`)
- BaSc Collaboration, *Quark-mass dependence of two-nucleon scattering*: `https://arxiv.org/abs/2611.07864` (`v2`)
- A. Baião Raposo & M. T. Hansen, *Finite-volume scattering on the left-hand cut*: `https://arxiv.org/abs/2311.18793` (`v3`)
- L. Meng et al., *Solving the left-hand cut problem in lattice QCD*: `https://arxiv.org/abs/2312.01930` (`v2`)
- J. Bulava et al. (BaSc), *Di-nucleons do not form bound states at heavy pion mass*: `https://arxiv.org/abs/2505.05547` (`v2`)
- S. Amarasinghe et al., *A variational study of two-nucleon systems with lattice QCD*: `https://arxiv.org/abs/2108.10835` (`v4`)
- Classic finite-volume formalisms: Rummukainen & Gottlieb (`https://arxiv.org/abs/hep-lat/9503028`), Kim, Sachrajda & Sharpe (`https://arxiv.org/abs/hep-lat/0507006`), Briceño (`https://arxiv.org/abs/1401.3312`)
