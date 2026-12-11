# Review Guide: Standalone `flint.arb` Audit Bundle for Conjecture `\ref{conj:tsallis_half}`

This bundle provides a self-contained, zero-trust numerical and exact-rational verification of every computer-assisted inequality in the proof of **Conjecture `\ref{conj:tsallis_half}`** of A. Javanmard, V. Mirrokni, and D. P. Woodruff (*A Proof of the Symmetric $q$-Stability Conjecture for Boolean Functions on $[1/2, 9]$*, `arXiv:2612.11578v1`):

> For every integer $n \ge 1$, every correlation $\rho \in [-1, 1]$ ($d := (1 - |\rho|)/2$), and every Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$ of arbitrary mean $c := \mathbb{E}[g] \in [0, 1]$,
> $$b(\mathbb{E}[g]) - \mathbb{E}\bigl[b(T_\rho g)\bigr] \;\le\; b(1/2) - b(d), \qquad b(p) := 2\bigl(\sqrt{p} + \sqrt{1-p} - 1\bigr),$$
> with equality for $0 < |\rho| < 1$ if and only if $g$ is a dictator or anti-dictator.

All verification code uses **only** the Python standard library and `python-flint` (`flint.arb` / `flint.acb` outward-rounded ball arithmetic and `flint.arb_poly`). There are zero `numpy` or `scipy` dependencies, zero floating-point certification checks, zero grid-sampling assumptions, and zero external file paths.

---

## 1. Exact Trust Base

A human referee reviewing this proof trusts **only** the following four components:

1. **Software kernel:** Python 3 and `python-flint` / FLINT–Arb (`arb`, `acb`, `arb_poly`), which implement outward-rounded real/complex ball arithmetic and certified contour quadrature (`acb.integral`).
2. **Two explicitly cited theorems from `arXiv:2612.11578v1`:**
   - **Balanced order-$1/2$ stability & equality characterization** (Theorems 1.1–1.2 of `arXiv:2612.11578v1`; Lean-verified as `SymmetricQStability.yuHalfFullBounded` and `SymmetricQStability.yuHalfFullBoundedEq` in `google-research/symmetric-q-stability-lean`): settles $c = 1/2$ for all $\rho \in [-1, 1]$ with dictator/anti-dictator uniqueness on $0 < |\rho| < 1$.
   - **High-correlation arbitrary-mean Tsallis inequality** (Theorem `\ref{thm:tsallis_high_rho}` of `arXiv:2612.11578v1`): settles $|\rho| \in [9/10, 1]$ for all Boolean $g$ of arbitrary mean $c \in [0, 1]$, with dictator/anti-dictator uniqueness on $9/10 \le |\rho| < 1$.
3. **Human-readable reductions in `PROOF.md`:**
   - Boundary cases ($\rho = 0$, $|\rho| = 1$, $c \in \{0, 1\}$), sign symmetry ($\rho \leftrightarrow -\rho$), complementation ($g \leftrightarrow 1 - g$), and monotone compression (`lem:compression` of `arXiv:2612.11578v1`), reducing the conjecture to strict inequality for monotone Boolean $g$ with $c \in (0, 1/2)$ and $\rho \in (0, 9/10)$.
   - Classical inequalities: Bonami–Beckner hypercontractivity, Borell reverse hypercontractivity, 1-step/2-step Minkowski RHC & FHC, Harris–FKG correlation inequality, 2-point level-1 Fourier induction, and Ornstein–Uhlenbeck downward semigroup continuation from $\rho_0 = 5255/10000 = 0.5255$.
4. **The verifier scripts in this bundle** (`verify_all.py`, `cert_upper.py`, `cert_small_m.py`, `cert_midband.py`), which check every certificate file from scratch without trusting any precomputed numerical claim.

---

## 2. One-to-One Mapping from `PROOF.md` to Bundle Artifacts

| `PROOF.md` Section / Result | Domain Covered | Verifier Module & Function | Certificate / Data Source |
| :--- | :--- | :--- | :--- |
| **§1.2** Reductions & Stitching | Exact rational overlaps at $\rho = 0.90$, $\rho_0 = 0.5255$, $\rho = 0.526, 0.57$, and $m_1(\rho) \leftrightarrow c_1(\rho)$ | `verify_all.py :: certify_exact_stitching()` | `certs/upper_decks.json` |
| **§2 / Prop. 2.1** Upper-Half Anchor (Decks A–D, `(S1)–(S7)`, $b_4/b_5/b_6$, Dedekind $M(3)=20, M(4)=168, M(5)=7581$) | $\rho \in [0.52478898,\, 0.90033187]$, all $c \in (0, 1/2)$ | `cert_upper.py :: certify_upper()` (`verify_s1`..`verify_s7`, `TM3`, `DD3`, `DD2`) | `certs/upper_decks.json` (19 exact-rational cells) |
| **§4.1 / Lemma 4.1** Global 2-point envelope $\Psi_1(c)$ & $\Psi_1(p)^2 \le p(1-p)$ | All $(a, b) \in [0, 1]^2$, all $p \in [0, 1/2]$ | `verify_all.py :: certify_global_psi1()` | Inline analytic + 2nd-order Taylor `arb` cover |
| **§4.2–4.3 / Lemma 4.3** Degree-6/4 Rademacher polynomial bank $P_0, \dots, P_5$ | All $z \in [0, \infty)$ | `cert_small_m.py :: certify_stage1()` | `cert_small_m.py :: DEG6_BANK` (6 exact rational polys) |
| **§4.3 (Stage 2)** Concavity $\Psi_1'' < 0$, $\Psi_1 \Psi_1'' < -1$, Part-A margin | All $c \in (0, 1/2)$ | `cert_small_m.py :: certify_stage2()` | Inline analytic + `arb` bisection |
| **§4.3 (Stage 3)** 1D parity-energy bound $\Psi_{s_1}(d; m) \ge c_2^{\mathrm{lb}}(m) V_m(d)^2$ | $m \in [0, 0.54]$, $d \in [-1, 1]$ | `cert_small_m.py :: certify_stage3()` | `cert_small_m.py :: PSI_S1_BANDS` (8 bands) |
| **§4.3 (Stage 4)** Analytic bottom strip (Subcases A, B, C) | $\rho \in (0, 0.05]$, $m \in [0, 0.54]$ | `cert_small_m.py :: certify_stage4()` | Inline `arb` + `certify_phi_rho_2term` |
| **§4.3 (Stage 5) / Prop. 4.4** Small-$m$ closure (zero Band C) | $\rho \in [0.05, 0.57]$, $m \in [0, m_1(\rho)]$ | `cert_small_m.py :: certify_stage5()` | `cert_small_m.py :: STAGE5_CELLS` (31 contiguous $\rho$-cells) |
| **§5.1 / Lemma 5.1** Global 2-point envelope $B(c)$ ($\sinh$ analytic + near-diag + 2D Taylor) | All $(a, b) \in [0, 1]^2$ | `verify_all.py :: certify_global_B()` | Inline analytic + 2nd-order Taylor `arb` cover |
| **§5.2** Band A (Direct Borell RHC $q = 1/2$, incl. analytic $\rho \to 0^+$) | $\rho \in (0, 0.526]$, $c \in (0, c_A(\rho)]$ | `cert_midband.py :: certify_stage2_bandA()` | `BAND_A_SCHEDULE` (6 compact bands + $(0, 0.02]$) |
| **§5.3** Zero-LP 1D analytic bottom strip ($C_4$ & $C_3$ hypercontractivity) | $\rho \in (0, 0.12]$, $c \in [0.046, 0.230]$ | `cert_midband.py :: certify_stage3_bottom_strip()` | `STAGE3_SLICES` (24 exact rational $m$-slices) |
| **§5.4 / Prop. 5.2** 2D Even–Odd Pair LP Duals & gapless tiling | $\rho \in [0.12, 0.526]$, $c \in [c_A(\rho), c_1(\rho)]$, all $0 \le a_2 \le a_1 \le c$ | `cert_midband.py :: certify_stage4_2d_duals()` (`verify_exact_tiling`, `certify_W1_box_arb`, `certify_L_pos_triangle`, `verify_box_dual_margin`) | `certs/midband_duals.json` (446 boxes / 519 atomic cells / 2,498 duals) |
| **Sanity Check (Part F)** Direct hypercube evaluation (zero shared proof code) | All $M(4) = 168$ monotone $n=4$ functions + $n=5$ $\mathrm{Maj}_5, \mathrm{AND}_5$, anti-dictator | `verify_all.py :: verify_boolean_sanity()` | Pure `flint.arb` FWHT evaluation |

---

## 3. Key Subtle Invariants Verified During Audit

For referees inspecting the code directly, four non-obvious proof mechanisms merit explicit documentation:

1. **Linear-shifted `(S5)` monotonicity and $\beta = 0$ $s_\rho$-concavity (`cert_upper.py`):**
   - Adding $+\beta p$ leaves $D_{\mathrm{mid}}$ unchanged and increases the surplus denominator $S - \Lambda D_{\mathrm{req}} \ge 0$, so the exact `(S5)` monotonicity condition $1 - \frac{\max(\alpha, 1-\alpha)}{\Lambda} - \frac{r_1^2 - 1}{L_G}\sqrt{\mu/\Lambda} > 0$ still guarantees $\partial_{e_j}\bigl(\sqrt{D_{\mathrm{req}} S} - (r+1)\sqrt{\mu}\,W\bigr) < 0$.
   - For Deck A ($\beta = 0$), $\gamma(r) = (1+r)(1 - \frac{r-1}{L_G} C) = (1 + \sqrt{1 + s_\rho}) - \frac{C}{L_G} s_\rho$ satisfies $\frac{d^2\gamma}{ds_\rho^2} = -\frac{1}{4(1+s_\rho)^{3/2}} < 0$ for *every* sign of $C \in \mathbb{R}$, so checking $r \in \{r_0, r_1\}$ rigorously certifies all $r \in [r_0, r_1]$.
2. **Single-vector `FH1` Fourier–Hellinger bound (`cert_midband.py :: certify_W1_box_arb`):**
   - Rather than bounding $g_0$ and $g_1$ against separate normalized linear forms, `FH1` tests both subcubes against the **same** unit linear form $X' = \sum_{i \ge 2} u_i x_i$ with $u_i := \widehat{g}(\{i\}) / \sqrt{W_1'(g)}$ ($W_1'(g) := W_1(g) - a_1^2$). This preserves $\max_{i \ge 2} u_i^2 \le a_2^2 / W_1'(g)$ with no factor-of-4 loss while $\sqrt{W_1'(g)} = \frac{1}{2}(\mathbb{E}[g_0 X'] + \mathbb{E}[g_1 X'])$.
3. **Pointwise monotonicity of the $k = 1$ cosine-tail lobe (`cert_midband.py :: delta_FH_smooth_arb`):**
   - Before completing the square, the $k = 1$ lobe integrand is bounded by $\frac{1}{\pi(\pi + x)^2} \cdot b e^{-A(x)/b^2}$ with $A(x) = \frac{x^2 + \sigma^2(\pi+x)^2}{2} > 0$. Because $\frac{d}{db}(b e^{-A/b^2}) = (1 + 2A/b^2)e^{-A/b^2} > 0$ pointwise for every $x \in [-\pi/2, \pi/2]$, the integral is maximized at $b = \sqrt{\beta_{\mathrm{cap}}}$, where completing the square yields the certified 6-bin Gaussian $\Phi$-enclosure.
4. **Record/replay $C^\infty$ surrogate in 5D joint certification (`cert_midband.py :: verify_2coord_joint_5d`):**
   - Whenever a 5D box touches a boundary $p_{ij} = 0$ in 2-step FHC, `fhc_pow_ub_ad5` replaces $\max(0, x)^{1/p}$ by its $C^\infty$ tangent line $T(x) = (1 - 1/p) x_0^{1/p} + (1/p) x_0^{1/p - 1} x$ at a fixed positive point $x_0 > 0$ (which upper-bounds $x^{1/p}$ for all $x \ge 0$), records the exact branch choice during the box-gradient pass, and replays the *identical* $C^\infty$ formula on the point pass. Thus the mean-value theorem applies identically to the surrogate across the entire 5D box, while at every feasible point $M_{\mathrm{true}} \ge M_{\mathrm{surr}} > 0$.

---

## 4. One-Command Reproduction

Requires Python 3.10+ with `python-flint` installed (no other third-party packages). From inside `audit_bundle/`:

```bash
sha256sum -c SHA256SUMS.txt && python3 verify_all.py
```

Expected result: every file passes `OK` under `sha256sum -c`, and `verify_all.py` exits with code `0`, printing `ALL PARTS A-F PASSED 100% RIGOROUSLY` (typically ~3–5 minutes on a single CPU core).
