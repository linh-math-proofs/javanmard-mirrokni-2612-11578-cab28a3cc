# Arbitrary-Mean Order-1/2 Tsallis, Symmetric Phi-Entropy, and Courtade-Kumar Stability on the Boolean Cube and Gaussian Space

[![Zenodo Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25080909.svg)](https://doi.org/10.5281/zenodo.25080909)
[![arXiv](https://img.shields.io/badge/arXiv-2612.19222-b31b1b.svg)](https://arxiv.org/abs/2612.19222)
[![Hexagon](https://img.shields.io/badge/Hexagon-2612.02013-2563eb.svg)](https://hexagonmath.org/abs/2612.02013)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

**Author:** Linh V. H. Le (Unaffiliated, USA · ORCID [0009-0009-4743-5806](https://orcid.org/0009-0009-4743-5806))  
**Permanent Archive (Concept DOI):** [https://doi.org/10.5281/zenodo.25080909](https://doi.org/10.5281/zenodo.25080909)  
**Documents:** [OVERVIEW.pdf](OVERVIEW.pdf) (1-page overview) · [RESEARCH_NOTE.pdf](RESEARCH_NOTE.pdf) (21-page full proof) · [HOW_TO_VERIFY.md](HOW_TO_VERIFY.md) · [CHANGELOG.md](CHANGELOG.md)

![Overview](OVERVIEW.png)

---

## Abstract (`v4`)

We resolve Conjecture 3.11 of Javanmard, Mirrokni, and Woodruff (arXiv:2612.11578v1) and extend it to arbitrary bounded functions, a broad cone of symmetric Phi-entropies, and Gaussian space. For every dimension n >= 0, correlation rho in [-1, 1] with flip rate d = (1 - |rho|)/2, Bonami-Beckner noise operator T_rho, and bounded function g : {-1, 1}^n -> [0, 1] of arbitrary mean c = E[g], the order-1/2 Tsallis entropy b_T(p) = 2(sqrt(p) + sqrt(1 - p) - 1) satisfies b_T(c) - E[b_T(T_rho g)] <= b_T(1/2) - b_T(d), with equality on 0 < |rho| < 1 if and only if n >= 1 and g is a dictator or an anti-dictator. Every symmetric continuous function H on [0, 1] with H(0) = 0 that is strictly increasing and convex as a function of b_T inherits the same bounded inequality and exact equality characterization without requiring concavity of H; we classify five canonical families completely, establishing Tsallis stability on [1/2, 9/2] (recovering the unbalanced Courtade-Kumar inequality at q = 1), sharp Arimoto stability on [1/2, ∞], Renyi stability on [(sqrt(22) - 2)/4, ∞] (including all non-concave orders q > 2 and min-entropy), and binary Jensen-Shannon and Vincze-Le Cam stability, together with a quantitative Hellinger refinement and Gaussian Mehler transfer with strict non-attainment. The proof is completely self-contained from four classical inequalities (Bonami-Beckner, Borell, Harris-FKG, and Bobkov-Chang), imports zero 2026 results, uses only algebra, square roots, and logarithms, and collapses the entire parameter plane into one universal pure-square-root high-correlation band, one affine-in-r bivariate upper-half sheet, and a pure one-dimensional lower half.

---

## Quick Verify (3 Commands)

Requires Python 3.10+ and `python-flint` (**zero** `numpy`, **zero** `scipy`, **zero** `sympy`, **zero** external 2026 imports, **zero** Lower-Half JSON tables — enforced at runtime by the Part 0 AST self-audit):

```bash
tar --zstd -xf tsallis_half_audit_bundle_v4.tar.zst && cd audit_bundle_v4
sha256sum -c SHA256SUMS.txt
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_v4.py
```

- `sha256sum -c SHA256SUMS.txt` confirms `7/7 OK` in `< 0.1s`.
- `python3 verify_v4.py` replays Parts `0, A, B, H, C, D, E, F` continuously in outward-rounded real `flint.arb` ball arithmetic (**`52.33s`** clean-room single-core replay, `87,085` total leaves, exit code `0`).

See [HOW_TO_VERIFY.md](HOW_TO_VERIFY.md) for environment setup and [audit_bundle_v4/receipts/verify_v4.txt](audit_bundle_v4/receipts/verify_v4.txt) for the unmodified clean-room replay log.

---

## Verification Summary (`v4` Elementary Standard)

| Property | `v4` Status |
| :--- | :--- |
| **Arithmetic Kernel** | Real `python-flint` (`flint.arb` / `flint.arb_poly`) outward-rounded ball arithmetic + Python stdlib only |
| **Elementary-Ops Boundary** | Runtime AST-audited across all `5` verifier files (`6,959` LOC): strictly `sqrt`/`ln` only (`w3_r1_cert_high_rho_sqrt.py` strictly pure-`sqrt` with zero `log`/`exp`), zero `flint.acb`, zero quadrature, zero special functions, zero floating-point grid trust |
| **Proof Assistant** | No Lean proof is claimed (computer-assisted real ball-arithmetic proof) |
| **Frozen Archive** | `tsallis_half_audit_bundle_v4.tar.zst` (`61,576` bytes / `60.1 KiB`) |
| **Archive SHA-256** | `cc0cdb7085bbd0fb8a06db5ae83a1373ed5b289a13655a74e3c05fc60ec51da8` |
| **Clean-Room Replay** | `52.33s` wall time (`7/7` SHA-256 OK, `87,085` leaves, exit code `0`, single core) |
| **Parameter-Plane Cover** | `1` universal pure-`sqrt` high-correlation band (`H_univ`) + `1` upper-half bivariate sheet (`S-0480-fast`, `48` integers) + `1`-zone pure-1D lower half (`0` 2D boxes, `0` lower-half JSON files) |
