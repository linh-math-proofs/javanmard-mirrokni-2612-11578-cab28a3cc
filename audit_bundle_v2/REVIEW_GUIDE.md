# Review Guide: Standalone Elementary (`sqrt`/`ln`-Only) Audit Bundle v2 for Conjecture 3.11

This bundle provides a self-contained, zero-trust, outward-rounded ball-arithmetic verification of every computer-assisted inequality in the v2 simplified proof (`REFACTORED_PROOF.md`) of **Conjecture 3.11 (`conj:tsallis_half`)** of A. Javanmard, V. Mirrokni, and D. P. Woodruff (*A Proof of the Symmetric $q$-Stability Conjecture for Boolean Functions on $[1/2, 9]$*, `arXiv:2612.11578v1`):

> For every integer $n \ge 1$, every correlation $\rho \in [-1, 1]$ ($d := (1 - |\rho|)/2$), and every Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$ of arbitrary mean $c := \mathbb{E}[g] \in [0, 1]$,
> $$b_T(\mathbb{E}[g]) - \mathbb{E}\bigl[b_T(T_\rho g)\bigr] \;\le\; b_T(1/2) - b_T(d), \qquad b_T(p) := 2\bigl(\sqrt{p} + \sqrt{1-p} - 1\bigr),$$
> with equality for $0 < |\rho| < 1$ if and only if $g$ is a dictator or anti-dictator.

**Key v2 Simplification:** All proof-critical verification scripts (`verify_all.py`, `cert_upper.py`, `cert_lower.py`) use **only** the Python standard library and real `python-flint` (`flint.arb` and `flint.arb_poly`). There are **zero** `numpy`/`scipy` imports, **zero** `flint.acb` complex arithmetic, **zero** numerical integration (`acb.integral`), **zero** Gaussian special functions (`erf`, `erfinv`, $\Phi^{-1}$), **zero** trigonometric functions or $\pi$, **zero** floating-point soundness checks, and **zero** hardcoded absolute paths. This elementary-function boundary is enforced at runtime by Part 0's Python AST self-audit.

---

## 1. Explicit 3-Tier Trust Boundary

A referee auditing this proof trusts strictly three clearly separated tiers:

### Tier 1 — Software & Arithmetic Kernel
- Python 3 (standard library `fractions.Fraction`, `ast`, `hashlib`, `json`) and `python-flint` / FLINT–Arb (`flint.arb` real outward-rounded ball arithmetic and `flint.arb_poly` exact polynomial Taylor shifts).
- Every JSON certificate is parsed exclusively into exact rationals (`Fraction` or integer numerator/denominator pairs) and converted to `flint.arb` via outward-rounded division; every certified inequality checks the sound conservative ball inequality (`val > 0` / `val < y`, never midpoint-only).

### Tier 2 — Cited Theorems & Classical Inequalities
1. **Two explicitly cited theorems from `arXiv:2612.11578v1`:**
   - **Balanced order-$1/2$ Tsallis stability & equality characterization** (Theorems 1.1–1.2 of `arXiv:2612.11578v1`; formally verified in Lean as `SymmetricQStability.yuHalfFullBounded` and `SymmetricQStability.yuHalfFullBoundedEq` in `google-research/symmetric-q-stability-lean`): settles $c = 1/2$ for all $\rho \in [-1, 1]$ with dictator/anti-dictator uniqueness on $0 < |\rho| < 1$.
   - **High-correlation arbitrary-mean Tsallis inequality** (Theorem 3.10 of `arXiv:2612.11578v1`): settles $|\rho| \in [9/10, 1]$ for all Boolean $g$ of arbitrary mean $c \in [0, 1]$, with dictator/anti-dictator uniqueness on $9/10 \le |\rho| < 1$.
2. **Human-readable reductions & classical analysis shelf (`REFACTORED_PROOF.md`):**
   - Boundary cases ($\rho = 0$, $|\rho| = 1$, $c \in \{0, 1\}$), sign symmetry ($\rho \leftrightarrow -\rho$), complementation ($g \leftrightarrow 1 - g$), and monotone compression (Lemma 4.4 of `arXiv:2612.11578v1`).
   - Bonami–Beckner forward hypercontractivity, Borell reverse hypercontractivity, Harris–FKG correlation inequality, Bobkov–Chang two-point level-1 Fourier induction, Reverse Minkowski concavity, and Ornstein–Uhlenbeck downward semigroup continuation from $\rho_0 = 493/1000$.

### Tier 3 — Auditable Verifier Code & Rational Certificates (This Bundle)
- `verify_all.py`, `cert_upper.py`, `cert_lower.py`, and the two exact-rational JSON certificate files `certs/upper_11_cells.json` (11 upper-half cells) and `certs/midband_elem_19.json` (19 zero-split 2D dual boxes).
- Every certificate is re-verified from scratch on every run; no precomputed numerical claim in the JSON files is ever trusted.
- `verify_obstructions.py` is an optional, non-essential companion script verifying witnesses for the 5 explanatory obstruction remarks (it is not imported by `verify_all.py`).

---

## 2. One-to-One Lemma-to-Code Mapping (`REFACTORED_PROOF.md` → Bundle)

| `REFACTORED_PROOF.md` Section / Result | Domain Covered | Verifier Module & Function | Certificate / Data Source |
| :--- | :--- | :--- | :--- |
| **AST Elementary-Ops Self-Audit** | All 3 proof-critical `.py` files | `verify_all.py :: audit_elementary_ast()` | Runtime AST inspection (Part 0) |
| **§1.2 / Lemma 1.1** Unified elementary envelope $B_{\mathrm{elem}}(c)$, $B_{\mathrm{elem}}^2 \le c(1-c)$, and $2 a_m^2 B_{\mathrm{elem}}(\frac{1-m}{2})^2 \le \frac{\sqrt{2}}{8}(1 - \frac{m}{5})$ | All $(a, b) \in [0, 1]^2$, all $c \in [0, 1]$, all $m \in (0, 1/2]$ | `cert_lower.py :: certify_unified_B_elem()` | Inline analytic (Eq. (3) + $\sinh^2$ + corner) + `58` near-diag + `1,670` 2D Taylor `arb` leaves (Part A) |
| **§1.3 & §2.2** Exact rational regime overlaps & pure rectangular lower-half partition | $r_{\min} = \frac{599}{500}$ ($\rho_+ > \frac{9}{10}$), $r_{\max} = \frac{547}{400}$ ($\rho_- < \rho_0 = \frac{493}{1000}$), $\rho_{\mathrm{bot}} = \frac{1}{8}$, $c_A = \frac{23}{500}$, $c_1 = \frac{1}{4}$ | `verify_all.py :: certify_exact_stitching()` | `certs/upper_11_cells.json`, `certs/midband_elem_19.json` (Part B) |
| **§2 / Prop. 2.1** Upper-Half Anchor (2 decks: 3 unshifted $b_4$ + 8 shifted $b_6$, `(S1)–(S7)`, Dedekind $M(3)=20, M(5)=7,581$) | $r \in [\frac{599}{500}, \frac{547}{400}]$ ($\rho \in [0.49295245, 0.90033187]$), all $c \in (0, 1/2)$ | `cert_upper.py :: certify_upper()` (`verify_s1`..`verify_s7`, `TM3`, `DD3`, `DD2`) | `certs/upper_11_cells.json` (11 contiguous cells, 2 kernels) (Part C) |
| **§3.1 / Lemma 3.2** 3 Rademacher majorant polynomials $P_0, P_1, P_2$ | All $z \in [0, \infty)$ | `cert_lower.py :: certify_part_D()` (Stage D1) | `cert_lower.py :: DEG6_3_BANK` (3 exact rational polys) |
| **§3.1 / Lemma 3.3** Integral-free convexity proof $\partial_z^2 \Psi_{s_1}(z; m) \ge 0 \implies \Psi_{s_1}(z; m) \ge 0$ | All $m \in [0, 1/2]$, $z \in (-1, 1)$ | `cert_lower.py :: certify_stage_d2_convexity_ultra()` (Stage D2) | Inline algebraic concavity + `353` 1D `arb` leaves + Reverse-Minkowski tail |
| **§3.2 / Prop. 3.4** Central-bias analytic strip (Subcases A, B, C) | $\rho \in (0, 1/20]$, $m \in [0, 1/2]$ | `cert_lower.py :: certify_part_D()` (Stage D3) | Inline `arb` + `certify_phi_rho_2term` |
| **§3.2 / Prop. 3.4** Central-bias 7 contiguous $\rho$-cells | $\rho \in [1/20, 1/2]$, $m \in [0, 1/2]$ | `cert_lower.py :: certify_part_D()` (Stage D4) | `cert_lower.py :: SMALLM_7_CELLS` (7 cells, `1,179` leaves) |
| **§4.1** Band A direct Borell $q = 1/2$ RHC | $\rho \in (0, 1/2]$, $c \in (0, 23/500]$ | `cert_lower.py :: certify_part_E()` (Stage E1) | Analytic $(0, 1/50]$ + `3,925` 1D `arb` leaves on $[1/50, 1/2]$ |
| **§4.2** Bottom Strip single closed-form $C_4(m) = \frac{11}{250}\frac{m^2 - 6/25}{(1-m)^{7/2}}$ (convexity + 1D $(4, 2)$-HC contradiction) | $\rho \in (0, 1/8]$, $c \in [23/500, 1/4]$ ($m \in [1/2, 227/250]$) | `cert_lower.py :: certify_stage_e2_closed_form()` (Stage E2) | Reverse-Minkowski tail $|z| \ge \frac{1023}{1024}$ + `52,611` 2D convexity + `79` 1D energy leaves |
| **§4.3 / Eq. (11)** 4-term pure algebraic antiderivative $0 < F_{\mathrm{alg}}'(t) < \sqrt{\varphi'(t)}$ | All $t \in (-1, 1)$ | `cert_lower.py :: certify_F_alg_derivative_bound()` (Stage E3) | Quartic $p = u^4$ chart, `924` 1D `arb` leaves |
| **§4.3 / Lemma 4.1 & Prop. 4.2** Zero-split 2D Even–Odd Pair LP Duals ($\gamma_o \in \{1, 3/2\}$) & exact gapless tiling | $\rho \in [1/8, 493/1000]$, $c \in [23/500, 1/4]$ | `cert_lower.py :: certify_part_E()` (`certify_L_pos_triangle`, `verify_zero_split_box_margin`, `self_test_grad_hess`) | `certs/midband_elem_19.json` (`19` boxes / `42` atomic cells / `2` infeas + `17` energy across `100` $\mu$-subs: `92` $\gamma_o = 1$ + `8` $\gamma_o = 3/2$) |
| **Independent Sanity Check (Part F)** Direct hypercube FWHT evaluation (zero shared proof code) | All $M(4) = 168$ monotone $n = 4$ functions $\times$ 8 $\rho$-values + $n = 5$ witnesses | `verify_all.py :: verify_boolean_sanity()` | Pure `flint.arb` FWHT (`1,344` + `15` checks) |
| **Companion Obstructions (non-essential)** 5 obstruction witnesses | Concrete counterexamples to naive reductions | `verify_obstructions.py :: verify_all_obstructions()` | Standalone `flint.arb` checks |

---

## 3. Paper-to-Code Notation Dictionary

| Paper Symbol (`REFACTORED_PROOF.md`) | Code Identifier | Module | Definition / Role |
| :--- | :--- | :--- | :--- |
| $s_1(p) = \sqrt{p} + \sqrt{1-p} - 1$ | `s1_pt(p)` / `s1_arb(p)` | `cert_lower.py`, `verify_all.py` | Half of order-$1/2$ Tsallis entropy $b_T(p) = 2 s_1(p)$ |
| $D(t) = \sqrt{\frac{1+t}{2}} + \sqrt{\frac{1-t}{2}}$ | `D_signed_arb(t)` | `cert_lower.py` | Signed entropy profile on $[-1, 1]$ |
| $D_2(t) = \sqrt{2}\,D(t)$ | `D2_arb(t)` | `cert_lower.py` | Rescaled profile in Supermodular Decoupling |
| $\varphi(t) = -D'(t)$, $b(t) = a_t = \sqrt{\varphi'(t)}$ | `phi_signed_arb(t)`, `phi_prime_signed_arb(t)`, `b_derivs_arb(z)` | `cert_lower.py` | Slope and square-root curvature of $D$ |
| $v(\rho) = D(0) - D(|\rho|)$ | `v_drop_arb(rho)` | `cert_lower.py` | Dictator Tsallis drop $s_1(1/2) - s_1(d)$ |
| $K_{\mathrm{flow}}(\rho) = \rho\varphi(\rho)$ | `K_flow_arb(rho)` | `cert_lower.py` | Dictator Dirichlet energy cap at crossing |
| $B_{\mathrm{elem}}(c)$ | `B_elem_pt`, `B_elem_iv`, `B_elem_left_derivs` | `cert_lower.py` | Elementary global 2-point Level-1 envelope |
| $F_{\mathrm{alg}}(2p - 1)$ | `F_alg_of_p_pt(pf)` | `cert_lower.py` | 4-term algebraic antiderivative ($0 < F_{\mathrm{alg}}' < \sqrt{\varphi'}$) |
| $C_4(m) = \frac{11}{250}\frac{m^2 - 6/25}{(1-m)^{7/2}}$ | `k_c4`, `m0_sq`, `c4_lo`, `c4_hi` | `cert_lower.py` | Closed-form bottom-strip quartic weight |
| $s_\rho = \sqrt{1 - \rho^2}$, $r = \sqrt{1 + s_\rho}$ | `s_r`, `r0`, `r1` | `cert_upper.py` | Upper-half parameterization |
| $G_{\mathrm{mid}}(p)$, $\beta$, $\widetilde{S}$ | `G_mid_arb`, `beta`, `Sigma1`/`Sigma2`/`S_tilde` | `cert_upper.py` | Linear-shifted asymmetric profile surrogate |
| $b_4(y), b_6(y)$ | `get_omega_trapezoids("b4" | "b6")` | `cert_upper.py` | Monotone minimal-influence ceilings |
| $\widehat{B}(y) = (1 - y^2) P(y)$ | `P_c`, `B_c`, `coefs_1e9` | `cert_upper.py` | Degree-22/26/28 inductive profile polynomial |
| $\gamma_o, t, \alpha, b_o, \mathrm{pen}$ | `go`, `tv`, `alpha`, `bo`, `pen` | `cert_lower.py` | Odd-energy weight and Young-inequality penalty in Stage E3 |

---

## 4. Exact Rational Parameter Summary

- **Elementary Level-1 Envelope $B_{\mathrm{elem}}(c)$:** $\gamma = \frac{7}{8}$, $\delta = \frac{2}{3}$, $b_{\mathrm{small}} = \frac{1}{10}$, $s_0 = \frac{1}{100}$, $\delta_B = \frac{1}{100}$, $\kappa_{\mathrm{elem}} = B_s'(1/2) = \frac{7}{24}$.
- **Upper-Half Anchor (11 cells, 2 decks, 2 kernels):**
  - Range: $r \in [\frac{599}{500}, \frac{547}{400}]$ ($\rho \in [0.49295245\dots, 0.90033187\dots]$).
  - Right overlap: $(r_{\min}^2 - 1)^2 = \frac{11837657601}{62500000000} < \frac{19}{100} = 1 - (\frac{9}{10})^2$.
  - Left overlap past $\rho_0 = \frac{493}{1000}$: $(r_{\max}^2 - 1)^2 = \frac{19379145681}{25600000000} > \frac{756951}{1000000} = 1 - (\frac{493}{1000})^2$.
  - Deck A (`3` cells, $b_4$, $\beta = 0$, $\deg P = 20$): kernel $(L_G, U_G, V_G) = (\frac{327}{500}, -\frac{6}{25}, \frac{113}{1000})$, $r$-knots $[\frac{599}{500}, \frac{5}{4}, \frac{161}{125}, \frac{131}{100}]$.
  - Deck C (`8` cells, $b_6$, $\beta = \frac{3}{200}$, $\deg P \in \{24, 26\}$): kernel $(L_G, U_G, V_G) = (\frac{319}{500}, -\frac{43}{200}, \frac{17}{200})$, $r$-knots $[\frac{131}{100}, \frac{661}{500}, \frac{667}{500}, \frac{2697}{2000}, \frac{1357}{1000}, \frac{6807}{5000}, \frac{273}{200}, \frac{2733}{2000}, \frac{547}{400}]$.
- **Lower-Half Rectangular Partition on $(0, \frac{493}{1000}] \times (0, \frac{1}{2})$:**
  - Anchor $\rho_0 = \frac{493}{1000}$, bottom split $\rho_{\mathrm{bot}} = \frac{1}{8}$, Band A threshold $c_A = \frac{23}{500}$ ($m_A = \frac{227}{250}$), central-bias boundary $c_1 = \frac{1}{4}$ ($m_1 = \frac{1}{2}$).
  - Central-bias 7 $\rho$-cells on $[\frac{1}{20}, \frac{1}{2}]$: knots $[\frac{1}{20}, \frac{1}{10}, \frac{9}{40}, \frac{7}{20}, \frac{71}{160}, \frac{151}{320}, \frac{311}{640}, \frac{1}{2}]$.
  - Closed-form quartic weight: $C_4(m) = \frac{11}{250}\frac{m^2 - 6/25}{(1 - m)^{7/2}}$ on $m \in [\frac{1}{2}, \frac{227}{250}]$, tail cutoff $|z| \ge \frac{1023}{1024}$.
  - 4-term algebraic antiderivative $F_{\mathrm{alg}}$: $(w_1, w_2, w_3) = (\frac{1323}{10000}, -\frac{3845}{10000}, \frac{303}{50000})$.
  - Midband 2D duals (`certs/midband_elem_19.json`): `19` zero-split $(\rho, c)$ boxes (`42` atomic cells): `2` crossing-infeasibility boxes + `17` energy boxes across `100` $\mu$-subintervals (`92` with $\gamma_o = 1$, `8` with $\gamma_o = \frac{3}{2}, t = 1, \alpha = \frac{9}{5}$).
