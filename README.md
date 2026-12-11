# The Arbitrary-Mean Order-1/2 Tsallis Mutual Information Inequality on the Boolean Cube

[![Zenodo Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25080909.svg)](https://doi.org/10.5281/zenodo.25080909)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

**Author:** Linh V. H. Le (Unaffiliated, USA · ORCID [0009-0009-4743-5806](https://orcid.org/0009-0009-4743-5806))  
**Permanent Archive (Concept DOI):** [https://doi.org/10.5281/zenodo.25080909](https://doi.org/10.5281/zenodo.25080909)  
**Documents:** [OVERVIEW.pdf](OVERVIEW.pdf) (1-page overview) · [RESEARCH_NOTE.pdf](RESEARCH_NOTE.pdf) (10-page full proof) · [HOW_TO_VERIFY.md](HOW_TO_VERIFY.md) · [REVIEW_GUIDE.md](REVIEW_GUIDE.md) · [CHANGELOG.md](CHANGELOG.md)

---

## Main Results (`RESEARCH_NOTE.pdf`)

This repository resolves **Conjecture 3.11** (`conj:tsallis_half`) of A. Javanmard, V. Mirrokni, and D. P. Woodruff (*A Proof of the Symmetric $q$-Stability Conjecture for Boolean Functions on $[1/2, 9]$*, [`arXiv:2612.11578v1`](https://arxiv.org/abs/2612.11578)) and establishes the full unbalanced Courtade–Kumar inequality as a direct corollary.

**Theorem 1 (Arbitrary-Mean Order-$1/2$ Tsallis Mutual Information Inequality).**  
Let $n \ge 1$ be an integer, let $\rho \in [-1, 1]$ with $d = (1 - |\rho|)/2$, and let $g \colon \{-1, 1\}^n \to \{0, 1\}$ be any Boolean function of arbitrary mean $c = \mathbb{E}[g] \in [0, 1]$. Writing $b_T(p) = 2s_1(p) = 2(\sqrt{p} + \sqrt{1-p} - 1)$ and $T_\rho$ for the Bonami–Beckner noise operator,
$$b_T(c) - \mathbb{E}\bigl[b_T(T_\rho g)\bigr] \;\le\; b_T(1/2) - b_T(d), \qquad\text{equivalently}\qquad s_1(c) - \mathbb{E}\bigl[s_1(T_\rho g)\bigr] \;\le\; s_1(1/2) - s_1(d).$$
For $0 < |\rho| < 1$, equality holds if and only if $g$ is a dictator ($g(x) = (1 + x_i)/2$) or an anti-dictator ($g(x) = (1 - x_i)/2$) for some $i \in \{1, \dots, n\}$. For $\rho = 0$, both sides vanish for every $g$; for $|\rho| = 1$, equality holds if and only if $g$ is balanced ($c = 1/2$).

**Corollary 2 (Unbalanced Courtade–Kumar Inequality).**  
For every $n \ge 1$, every $\rho \in [-1, 1]$, and every Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$,
$$h_2(\mathbb{E}[g]) - \mathbb{E}\bigl[h_2(T_\rho g)\bigr] \;\le\; 1 - h_2\!\left(\frac{1 - |\rho|}{2}\right),$$
with equality on $0 < |\rho| < 1$ if and only if $g$ is a dictator or an anti-dictator.

---

## Quick Verify (3 Commands)

Requires Python 3.10+ and `python-flint` (zero `numpy`, zero `scipy`, zero other third-party dependencies). From the repository root:

```bash
tar --zstd -xf tsallis_half_audit_bundle_v2.tar.zst && cd audit_bundle_v2
sha256sum -c SHA256SUMS.txt
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py --check-sha256
```

- `sha256sum -c SHA256SUMS.txt` confirms `8/8 OK` in `< 0.1s`.
- `python3 verify_all.py --check-sha256` replays Parts 0 and A–F continuously in outward-rounded real `flint.arb` ball arithmetic from exact rational certificates (`90.07s` clean-room single-core replay; prints `ALL PARTS 0 & A-F PASSED 100% RIGOROUSLY`).
- Optional companion check for Remark 12 (5 certified structural obstruction witnesses):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_obstructions.py
  ```
  Exits `0` in `0.21s` (`ALL 5 OBSTRUCTION WITNESSES VERIFIED RIGOROUSLY`).

See [HOW_TO_VERIFY.md](HOW_TO_VERIFY.md) for full environment setup and [REVIEW_GUIDE.md](REVIEW_GUIDE.md) for the explicit 3-tier trust boundary and notation dictionary.

---

## Paper-to-Code Mapping (`RESEARCH_NOTE.pdf` → `audit_bundle_v2/`)

Every numbered theorem, corollary, lemma, proposition, and remark in `RESEARCH_NOTE.pdf` maps directly to its analytic proof or standalone `flint.arb` verifier function:

| `RESEARCH_NOTE.pdf` Result | Mathematical Scope & Domain | Analytic / Code Location | Certificate / Audit Scope |
| :--- | :--- | :--- | :--- |
| **AST Elementary-Ops Self-Audit** (§1) | Runtime syntax audit of all 3 proof-critical verifier files | `audit_bundle_v2/verify_all.py :: audit_elementary_ast()` | Part 0: stdlib + `flint.arb`/`arb_poly` only (`sqrt`/`ln` only) |
| **Theorem 1** (§1, §5.4) | Full arbitrary-mean order-$1/2$ Tsallis bound & dictator uniqueness | Analytic assembly of §2–§5 + Theorems 1.1–1.2, 3.10 & Lemma 4.4 of `arXiv:2612.11578v1`; sanity check in `verify_all.py :: verify_boolean_sanity()` | Part B exact rational stitching + Part F direct hypercube FWHT (`1,344 + 15` checks) |
| **Corollary 2** (§1) | Full unbalanced Courtade–Kumar inequality | Analytic from Theorem 1 + Lemma 3.8 of `arXiv:2612.11578v1` | Analytic (relative convexity of $h_2$ over $s_1$) |
| **Lemma 3** (§2) | Unified elementary level-$1$ Fourier envelope $B_{\mathrm{elem}}(c)$, $B_{\mathrm{elem}}^2 \le c(1-c)$, kink bound | `audit_bundle_v2/cert_lower.py :: certify_unified_B_elem()` | Part A: analytic cubic/$\sinh^2$/corner + `58` near-diag + `1,670` 2D Taylor `arb` leaves |
| **Proposition 4** (§2) | Downward Ornstein–Uhlenbeck continuation, algebraic Dirichlet comparison, zero-integral $\partial_z^2 \Psi_{s_1}$ criterion, monotonicity of $Q_1, Q_2$ | Analytic proof in §2 (`RESEARCH_NOTE.pdf`); used across `cert_lower.py` | Purely analytic (zero numerical quadrature) |
| **Proposition 5** (§3) | Upper-half anchor on $r \in [\frac{599}{500}, \frac{547}{400}]$ ($\rho \in [0.49295, 0.90033]$, overlapping $9/10$ and $\rho_0 = 493/1000$) | `audit_bundle_v2/cert_upper.py :: certify_upper()` (`verify_s1`–`verify_s7`, `TM3`, `DD3`, `DD2`) | Part C: `certs/upper_11_cells.json` (`11` cells, `2` decks: `3` $b_4$ + `8` shifted $b_6$, `75.66s`) |
| **Lemma 6** (§4) | Coordinate-$1$ splitting & supermodular decoupling of $\Phi_\rho(U, V)$ | Analytic proof in §4; invoked in `cert_lower.py :: certify_part_D()` | Purely analytic (`D_2'' < 0` supermodularity) |
| **Lemma 7** (§4) | Degree-$6$ Rademacher majorant bound for $\sqrt{W_1(f)}$ | `audit_bundle_v2/cert_lower.py :: certify_part_D()` (Stage D1) | `cert_lower.py :: DEG6_3_BANK` (`3` exact rational degree-$6$ polynomials $P_0, P_1, P_2$) |
| **Lemma 8** (§4) | Reverse-Minkowski boundary bound ($t \ge 8$) & global $\partial_z^2 \Psi_{s_1}(z; m) \ge 0$ on $[0, 1/2] \times (-1, 1)$ | `audit_bundle_v2/cert_lower.py :: certify_stage_d2_convexity_ultra()` (Stage D2) | Analytic $b^{-5/2}, b^{-2}, b^{-4/3}$ concavity + `353` 1D `arb` leaves |
| **Proposition 9** (§4) | Central bias $(0, 1/2] \times [1/4, 1/2)$ closed via analytic strip $(0, 1/20]$ + $7$ $\rho$-cells | `audit_bundle_v2/cert_lower.py :: certify_part_D()` (Stages D3–D4) | `cert_lower.py :: SMALLM_7_CELLS` (`7` contiguous cells, `1,179` adaptive `arb` leaves) |
| **Lemma 10** (§5.3) | Two-line Harris–FKG even-Parseval cap $\mathbb{E}[A^2] \le c^2 + \frac{1}{2}\rho^4 c(1-c)$ | Analytic proof in §5.3; enforced as moment constraint in `cert_lower.py :: certify_part_E()` | Purely analytic (Harris–FKG + Parseval) |
| **Proposition 11** (§5.1–§5.3) | Large imbalance $(0, 493/1000] \times (0, 1/4]$: Band A ($c \le 23/500$), closed-form $C_4(m)$ on $(0, 1/8]$, algebraic $F_{\mathrm{alg}}$ + $19$ zero-split 2D dual boxes | `audit_bundle_v2/cert_lower.py :: certify_part_E()`, `certify_stage_e2_closed_form()`, `certify_F_alg_derivative_bound()` | Part E: Band A (`3,925` leaves), single $C_4(m)$ (`52,611 + 79` leaves), $F_{\mathrm{alg}}$ (`924` leaves), `certs/midband_elem_19.json` (`19` boxes / `42` atomic cells / `2` infeas + `17` energy across `100` $\mu$-subintervals: `92` $\gamma_o = 1$ + `8` $\gamma_o = 3/2$) |
| **Remark 12** (§5.4) | Five certified structural obstructions (biased semigroup, finite geodesic length, balanced lift, discrete-vs-Gaussian gap, 1D-vs-2D parity gap) | `audit_bundle_v2/verify_obstructions.py :: verify_all_obstructions()` | Optional standalone `flint.arb` witnesses (`0.21s`, not imported by `verify_all.py`) |

---

## Verification Summary (v2 Elementary Standard)

| Property | v2 Status |
| :--- | :--- |
| **Arithmetic Kernel** | Real `python-flint` (`flint.arb` / `flint.arb_poly`) outward-rounded ball arithmetic + Python stdlib only |
| **Elementary-Ops Boundary** | Runtime AST-audited: **zero** `flint.acb`, **zero** numerical quadrature (`acb.integral`), **zero** `erf`/`erfinv`/`Phi^{-1}`, **zero** `pi`/`sin`/`cos`, **zero** `numpy`/`scipy`, **zero** floating-point grid trust |
| **Proof Assistant** | **No Lean proof is claimed** (computer-assisted real ball-arithmetic proof) |
| **Frozen Archive** | `tsallis_half_audit_bundle_v2.tar.zst` (`53,294` bytes / `52.0 KiB`) |
| **Archive SHA-256** | `e8648a39efa58618c3738dd2b0080e4c698981c115c866a056adfe48a7813e77` |
| **Clean-Room Replay** | `90.07s` wall time (`8/8` SHA-256 OK, exit code `0`, single core); `0.21s` optional obstruction check |
| **Upper-Half Certificate** | `11` contiguous cells across `2` decks (`3` unshifted $b_4$ + `8` shifted $b_6$ with $\beta = 3/200$), covering $\rho \in [0.49295, 0.90033]$ |
| **Lower-Half Partition** | Pure axis-aligned rectangular partition of $(0, 493/1000] \times (0, 1/2)$: `7` central-bias cells, direct Borell Band A, single closed-form $C_4(m)$ bottom strip, `19` zero-split 2D midband boxes (`100` $\mu$-subintervals) |

---

## Repository Contents

- `OVERVIEW.pdf` / `OVERVIEW.tex` — 1-page research overview with the exact rectangular partition diagram.
- `RESEARCH_NOTE.pdf` / `RESEARCH_NOTE.tex` — 10-page self-contained proof manuscript (AMS `amsart`).
- `tsallis_half_audit_bundle_v2.tar.zst` — Frozen v2 verification archive (`52.0 KiB`, SHA-256 `e8648a39efa58618c3738dd2b0080e4c698981c115c866a056adfe48a7813e77`).
- `audit_bundle_v2/` — Unpacked byte-identical v2 verification bundle (`verify_all.py`, `cert_upper.py`, `cert_lower.py`, `verify_obstructions.py`, `certs/upper_11_cells.json`, `certs/midband_elem_19.json`, `SHA256SUMS.txt`, and clean-room `receipts/`).
- `HOW_TO_VERIFY.md`, `REVIEW_GUIDE.md`, `CHANGELOG.md`, `CITATION.cff`, `LICENSE` — Verification instructions, referee guide, v1-to-v2 changelog, citation metadata, and Apache-2.0 license.

---

## Verification and Acknowledgments

The language models Gemini 4 Carbon and Gemini 4 Neon did the heavy lifting on both the proof and the prose; the author claims no mastery of the subject. Standalone verification scripts are archived at https://doi.org/10.5281/zenodo.25080909.
