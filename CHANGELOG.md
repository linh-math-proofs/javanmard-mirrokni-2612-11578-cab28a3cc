# Changelog

## v2.0.0 — 2026-12-11

Complete structural simplification of both the analytic proof (`RESEARCH_NOTE.pdf`, 10 pages; `OVERVIEW.pdf`, 1 page) and the standalone `python-flint` (`flint.arb`) verification bundle (`tsallis_half_audit_bundle_v2.tar.zst`), preserving the exact Theorem 1 and Corollary 2 statements while eliminating all non-elementary functions, numerical quadrature, and influence-split casework:

- **100% Elementary Arithmetic Boundary (`sqrt`/`ln` Only):** Eliminated all complex arithmetic (`flint.acb`), numerical integration (`acb.integral`), Gaussian special functions (`erf`, `erfinv`, $\Phi^{-1}$), trigonometric functions, and $\pi$. Runtime AST self-audit (Part 0) enforces this boundary across all three proof-critical verifier files.
- **Unified Elementary Level-1 Envelope (Lemma 3):** Replaced the Gaussian-derived level-$1$ envelope with a single elementary formula $B_{\mathrm{elem}}(c) = x\sqrt{1 + 2L - \frac{7}{8}\ln(1 + \frac{2}{3}L)}$ obeying $-B_{\mathrm{elem}} B_{\mathrm{elem}}'' > 1$ via a three-line positive cubic.
- **Upper-Half Anchor Compression (`19 → 11` cells, `4 → 2` decks):** Extended linear-shifted induction down to $\rho_- = 0.49295 < \rho_0 = 493/1000$ across just `11` contiguous rational cells in `2` decks (`3` unshifted $b_4$ cells + `8` shifted $b_6$ cells with $\beta = 3/200$), replacing v1's `19` cells across `4` decks anchored at $\rho_0 = 0.5255$.
- **Zero-Integral Convexity & Central-Bias Compression (`31 → 7` cells):** Proved $\partial_z^2 \Psi_{s_1}(z; m) \ge 0$ globally on $[0, 1/2] \times (-1, 1)$ via Reverse-Minkowski concavity without ever evaluating the hyperelliptic antiderivative $F$, compressing the central-bias partition from `31` cells to an analytic strip $(0, 1/20]$ plus `7` contiguous $\rho$-cells and `3` exact degree-$6$ Rademacher majorants.
- **Closed-Form Bottom Strip (`24 → 0` slice table):** Replaced v1's `24`-slice bottom-strip table with a single closed-form positive weight $C_4(m) = \frac{11}{250}\frac{m^2 - 6/25}{(1 - m)^{7/2}}$ certified continuously via $\partial_z^2[\Psi_{s_1} + C_4(m)(z - m)^4] \ge 0$ and $(4, 2)$ Bonami–Beckner hypercontractivity.
- **Zero-Split Midband Duals (`446 → 19` boxes):** Introduced a 4-term algebraic lower antiderivative $F_{\mathrm{alg}}$ and a two-line Harris–FKG even-Parseval cap $\mathbb{E}[A^2] \le c^2 + \frac{1}{2}\rho^4 c(1-c)$ (Lemma 10), eliminating all influence-splitting on the midband and compressing `446` boxes into `19` pure $(\rho, c)$ two-dimensional antipodal pair LP dual boxes (`42` atomic cells across `100` $\mu$-subintervals: `92` with $\gamma_o = 1$ and `8` with $\gamma_o = 3/2$).
- **Five Certified Structural Obstructions (Remark 12):** Added standalone `flint.arb` witness verification (`verify_obstructions.py`, `0.21s`) for five concrete obstructions explaining why uniform-cube hypercontractivity and 2D antipodal parity separation are essential.
- **Speed & Size:** Clean-room single-core replay cut from `221s` to `90.07s`; frozen archive shrunk `2.6×` from `136 KiB` (`138,633` B) to `52.0 KiB` (`53,294` B, SHA-256 `e8648a39efa58618c3738dd2b0080e4c698981c115c866a056adfe48a7813e77`).

## v1.0.0 — 2026-12-10

Initial public release (`https://doi.org/10.5281/zenodo.25080910`, Concept DOI `10.5281/zenodo.25080909`) settling Conjecture 3.11 of `arXiv:2612.11578v1` and unbalanced Courtade–Kumar with `python-flint` ball-arithmetic verification (`tsallis_half_audit_bundle_v1.tar.zst`, `221s` replay).
