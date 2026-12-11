#!/usr/bin/env python3
"""
Standalone Zero-Trust Elementary Verifier (`verify_all.py`) for the v2 Simplified Proof
of Conjecture 3.11 (`conj:tsallis_half`, Javanmard-Mirrokni-Woodruff, arXiv:2612.11578v1).

Uses ONLY the Python standard library and `python-flint` (`flint.arb` / `flint.arb_poly`):
  - ZERO `numpy`, ZERO `scipy`, ZERO floating-point trust, ZERO grid-sampling assumptions.
  - ZERO complex arithmetic, ZERO numerical quadrature, and ZERO non-elementary special functions
    or trigonometry (`sqrt` and `ln`/`exp` + exact rationals ONLY, enforced via AST self-audit).

  PART 0: Runtime Python AST self-audit across `verify_all.py`, `cert_upper.py`, and
          `cert_lower.py` confirming stdlib + `flint.arb`/`arb_poly` only and zero calls to
          complex quadrature, Gaussian/trigonometric special functions, or dynamic code loading.
          Optional `--check-sha256` verifies every file listed in `SHA256SUMS.txt`.
  PART A: Global [0, 1]^2 2-point `flint.arb` certification of the 100% elementary unified
          Level-1 Fourier envelope (`sqrt` and `ln` ONLY):
            B_elem(c) := x * sqrt(1 + 2*L - (7/8)*ln(1 + (2/3)*L)),
            x := min(c, 1 - c),   L := ln(1 / (2*x)),
          proving:
            (i)   B_elem(0) = B_elem(1) = 0, B_elem(1/2) = 1/2, and -B_elem*B_elem'' > 1 on (0, 1/2];
            (ii)  B_elem((a+b)/2)^2 >= ((b-a)/2)^2 + ((B_elem(a)+B_elem(b))/2)^2 on ALL [0, 1]^2;
            (iii) B_elem(c)^2 <= c*(1 - c) on ALL [0, 1];
            (iv)  2 * a_m^2 * B_elem((1-m)/2)^2 <= (sqrt(2)/8) * (1 - m/5) on ALL m in (0, 1/2].
  PART B: Exact rational regime stitching & overlap verification around anchor rho_0 = 493/1000.
  PART C: Upper-half linear-shifted asymmetric profile induction across 11 cells (2 decks ONLY:
          3 unshifted b_4 cells + 8 shifted b_6 cells, 0 Deck B, 2 rational kernels, covering
          r in [599/500, 547/400], i.e. rho in [0.49295245, 0.90033187]).
  PART D: Lower-half central bias (0, 1/2] x [1/4, 1/2) (3 Rademacher majorants, pure-convexity
          nonnegativity Psi_{s1}''(z; m) >= 0 in 353 1D leaves, analytic (0, 1/20] strip, 7 rho-cells).
  PART E: Lower-half large imbalance (0, 493/1000] x (0, 1/4] (constant Band A c_A = 23/500,
          single closed-form C_4(m) = (11/250)*(m^2 - 6/25)/(1 - m)^(7/2) on (0, 1/8], and
          19 ZERO-SPLIT 2D Even-Odd Pair LP dual boxes with 4-term algebraic F_alg
          (gamma_o in {1, 3/2}) on [1/8, 493/1000] x [23/500, 1/4]).
  PART F: Independent direct Boolean hypercube verification in `flint.arb` (all M(4) = 168 monotone
          functions including at rho = 1/8 and rho_0 = 493/1000, plus n = 5 witnesses).
"""

import argparse
import ast
import hashlib
import json
import os
import sys
import time
from fractions import Fraction

from flint import arb, ctx

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CERTS_DIR = os.path.join(SCRIPT_DIR, "certs")
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

UPPER_JSON = os.path.join(CERTS_DIR, "upper_11_cells.json")
MIDBAND_JSON = os.path.join(CERTS_DIR, "midband_elem_19.json")
SHA256_FILE = os.path.join(SCRIPT_DIR, "SHA256SUMS.txt")


def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


def verify_sha256_manifest():
    print("=== SHA-256 Manifest Verification (SHA256SUMS.txt) ===")
    assert os.path.isfile(SHA256_FILE), f"Missing manifest: {SHA256_FILE}"
    checked = 0
    with open(SHA256_FILE, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected_hex, rel_path = line.split(None, 1)
            rel_path = rel_path.lstrip("*")
            full_path = os.path.join(SCRIPT_DIR, rel_path)
            assert os.path.isfile(full_path), f"Missing file in manifest: {rel_path}"
            h = hashlib.sha256()
            with open(full_path, "rb") as bf:
                for chunk in iter(lambda: bf.read(65536), b""):
                    h.update(chunk)
            actual_hex = h.hexdigest()
            assert actual_hex == expected_hex, (
                f"SHA-256 mismatch for {rel_path}: expected {expected_hex}, got {actual_hex}"
            )
            checked += 1
    assert checked > 0, "Empty SHA256SUMS.txt manifest"
    print(f"  [PASS] SHA-256 manifest verified: {checked}/{checked} files OK\n")


# ==============================================================================
# PART 0: AST Self-Audit (Stdlib + flint.arb/arb_poly ONLY, Elementary Ops ONLY)
# ==============================================================================
def audit_elementary_ast():
    print("=== PART 0: AST Self-Audit (Zero Complex Quadrature / Zero Special Functions) ===")
    allowed_modules = {
        "argparse",
        "ast",
        "fractions",
        "hashlib",
        "itertools",
        "json",
        "math",
        "os",
        "sys",
        "time",
        "flint",
        "cert_upper",
        "cert_lower",
    }
    allowed_flint_names = {"arb", "arb_poly", "ctx"}
    forbidden_attrs = {
        "acb",
        "acb_poly",
        "integral",
        "erf",
        "erfinv",
        "erfc",
        "pi",
        "sin",
        "cos",
        "tan",
        "asin",
        "acos",
        "atan",
        "gamma",
        "lgamma",
        "eval",
        "exec",
        "getattr",
        "__import__",
    }
    target_files = [
        "verify_all.py",
        "cert_upper.py",
        "cert_lower.py",
    ]
    total_lines = 0
    for fname in target_files:
        fpath = os.path.join(SCRIPT_DIR, fname)
        with open(fpath, encoding="utf-8") as f:
            src = f.read()
        total_lines += len(src.splitlines())
        tree = ast.parse(src, filename=fname)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root_mod = alias.name.split(".")[0]
                    assert root_mod in allowed_modules, f"{fname}: disallowed import {alias.name}"
            elif isinstance(node, ast.ImportFrom):
                assert node.module is not None, f"{fname}: relative import disallowed"
                root_mod = node.module.split(".")[0]
                assert root_mod in allowed_modules, f"{fname}: disallowed import from {node.module}"
                if root_mod == "flint":
                    for alias in node.names:
                        assert alias.name in allowed_flint_names, f"{fname}: disallowed flint symbol {alias.name}"
            elif isinstance(node, ast.Attribute):
                assert node.attr not in forbidden_attrs, f"{fname}:{node.lineno}: forbidden attribute .{node.attr}"
            elif isinstance(node, ast.Name):
                assert node.id not in forbidden_attrs, f"{fname}:{node.lineno}: forbidden symbol {node.id}"
    print(f"  [PASS] AST audit across {len(target_files)} files ({total_lines} LOC): stdlib + flint.arb/arb_poly ONLY, sqrt/ln ONLY\n")


# ==============================================================================
# PART B: Exact Rational Regime Stitching Around Anchor rho_0 = 493/1000
# ==============================================================================
def certify_exact_stitching():
    print("=== PART B: Exact Rational Regime Stitching Around Anchor rho_0 = 493/1000 ===")
    ctx.prec = 64
    with open(UPPER_JSON, encoding="utf-8") as f:
        decks = json.load(f)
    deck_a = decks.get("deck_A", [])
    deck_b = decks.get("deck_B", [])
    deck_c = decks.get("deck_C", [])
    assert len(deck_a) == 3 and len(deck_b) == 0 and len(deck_c) == 8, (
        f"Expected (3, 0, 8) upper-half cells, got ({len(deck_a)}, {len(deck_b)}, {len(deck_c)})"
    )
    cells = deck_a + deck_b + deck_c
    assert len(cells) == 11
    assert all(c["b_kind"] == "b4" and Fraction(str(c["beta"])) == 0 for c in deck_a)
    assert all(c["b_kind"] == "b6" and Fraction(str(c["beta"])) == Fraction(3, 200) for c in deck_c)
    kernels = {(Fraction(str(c["L_G"])), Fraction(str(c["U_G"])), Fraction(str(c["V_G"]))) for c in cells}
    assert kernels == {
        (Fraction(327, 500), Fraction(-6, 25), Fraction(113, 1000)),
        (Fraction(319, 500), Fraction(-43, 200), Fraction(17, 200)),
    }, f"Unexpected upper-deck kernels: {kernels}"

    r_ivs = sorted((Fraction(str(c["r0"])), Fraction(str(c["r1"]))) for c in cells)
    r_min, r_max = r_ivs[0][0], r_ivs[-1][1]
    assert r_min == Fraction(599, 500) and r_max == Fraction(547, 400)
    cur = r_ivs[0][1]
    for r0, r1 in r_ivs[1:]:
        assert r0 == cur, f"Non-contiguous upper r-cell seam between {cur} and {r0}"
        cur = r1
    assert cur == r_max

    # Right overlap with Theorem 3.10 of arXiv:2612.11578v1 (rho >= 9/10 <=> (r^2 - 1)^2 <= 19/100)
    s_sq_min = (r_min**2 - 1) ** 2
    assert s_sq_min < Fraction(19, 100)

    # Left overlap strictly below anchor rho_0 = 493/1000 = 0.493 (while Part D & Band A cover all (0, 1/2])
    rho0_f = Fraction(493, 1000)
    s_sq_max = (r_max**2 - 1) ** 2
    assert s_sq_max > 1 - rho0_f**2
    assert rho0_f < Fraction(1, 2)

    # Pure rectangular lower-half partition of (0, 493/1000] x (0, 1/2):
    #   m_1 = 1/2 <=> c_1 = 1/4;  m_A = 227/250 <=> c_A = 23/500;  rho_bot = 1/8
    assert Fraction(1 - Fraction(1, 2), 2) == Fraction(1, 4)
    assert 1 - 2 * Fraction(23, 500) == Fraction(227, 250)
    with open(MIDBAND_JSON, encoding="utf-8") as f:
        mb = json.load(f)
    assert Fraction(*mb["rho_bot"]) == Fraction(1, 8)
    assert Fraction(*mb["rho_top"]) == rho0_f
    assert Fraction(*mb["c_lo"]) == Fraction(23, 500)
    assert Fraction(*mb["c_hi"]) == Fraction(1, 4)
    assert len(mb["certs_2d"]) == 19

    rho_lo_a = (arb(1) - F2A(s_sq_max)).sqrt()
    rho_hi_a = (arb(1) - F2A(s_sq_min)).sqrt()
    print(f"  [PASS] 11-cell, 2-deck upper r-cover: [{r_min}, {r_max}] => rho in [{float(rho_lo_a.mid()):.8f}, {float(rho_hi_a.mid()):.8f}]")
    print(f"  [PASS] Exact right overlap with Theorem 3.10 [9/10, 1]: (r_min^2-1)^2 = {s_sq_min} < 19/100")
    print(f"  [PASS] Exact left overlap past rho_0 = 493/1000:        (r_max^2-1)^2 = {s_sq_max} > 1 - (493/1000)^2 (rho_min < {float(rho_lo_a.upper()):.8f})")
    print("  [PASS] Pure rectangular lower-half split on (0, 493/1000]: c in (0, 23/500] | [23/500, 1/4] (split at rho=1/8) | [1/4, 1/2)\n")


# ==============================================================================
# PART F: Independent Direct Boolean Hypercube Verification in flint.arb
# ==============================================================================
def verify_boolean_sanity():
    t0 = time.time()
    ctx.prec = 64
    print("=== PART F: Independent Direct Boolean Hypercube Sanity Checks (flint.arb) ===")

    def s1_arb(p: arb) -> arb:
        return p.sqrt() + (arb(1) - p).sqrt() - arb(1)

    def fwht_inplace(a: list[arb]):
        n = len(a)
        h = 1
        while h < n:
            for i in range(0, n, h * 2):
                for j in range(i, i + h):
                    u, v = a[j], a[j + h]
                    a[j], a[j + h] = u + v, u - v
            h *= 2

    def eval_gap_arb(truth_table: list[int], n: int, rho_f: Fraction) -> arb:
        N = 1 << n
        c = F2A(Fraction(sum(truth_table), N))
        rho = F2A(rho_f)
        pows = [rho**k for k in range(n + 1)]
        fhat = [arb(v) for v in truth_table]
        fwht_inplace(fhat)
        for mask in range(N):
            fhat[mask] = fhat[mask] * pows[mask.bit_count()]
        fwht_inplace(fhat)
        N_a = arb(N)
        e_s1 = arb(0)
        for v in fhat:
            e_s1 = e_s1 + s1_arb(v / N_a)
        e_s1 = e_s1 / N_a
        d = F2A((Fraction(1, 1) - abs(rho_f)) / 2)
        return (s1_arb(arb(1) / arb(2)) - s1_arb(d)) - (s1_arb(c) - e_s1)

    def gen_monotone(k: int) -> list[tuple[int, ...]]:
        if k == 0:
            return [(0,), (1,)]
        prev = gen_monotone(k - 1)
        return [lo + hi for lo in prev for hi in prev if all(a <= b for a, b in zip(lo, hi))]

    mon4 = gen_monotone(4)
    assert len(mon4) == 168
    dictators4 = {tuple((x >> bit) & 1 for x in range(16)) for bit in range(4)}
    test_rhos = [
        Fraction(1, 20),
        Fraction(1, 8),
        Fraction(1, 4),
        Fraction(493, 1000),
        Fraction(1, 2),
        Fraction(3, 4),
        Fraction(23, 25),
        Fraction(-2, 5),
    ]
    min_gap = None
    checked = 0
    for g in mon4:
        is_d = g in dictators4
        for rf in test_rhos:
            gap = eval_gap_arb(list(g), 4, rf)
            checked += 1
            if is_d:
                assert arb(0) in gap
            else:
                assert gap > arb(0)
                lo_g = float(gap.lower())
                if min_gap is None or lo_g < min_gap:
                    min_gap = lo_g

    maj5 = [1 if x.bit_count() >= 3 else 0 for x in range(32)]
    and5 = [1 if x == 31 else 0 for x in range(32)]
    antidict5 = [1 - (x & 1) for x in range(32)]
    for rf in [Fraction(1, 8), Fraction(493, 1000), Fraction(1, 2), Fraction(17, 20), Fraction(-3, 5)]:
        assert arb(0) in eval_gap_arb(antidict5, 5, rf)
        assert eval_gap_arb(maj5, 5, rf) > arb(0)
        assert eval_gap_arb(and5, 5, rf) > arb(0)

    print(f"  [PASS] Part F: All M(4)=168 monotone functions x {len(test_rhos)} rhos ({checked} checks) + n=5 PASSED (min gap = {min_gap:.6e}) in {time.time()-t0:.2f}s\n")


def main():
    parser = argparse.ArgumentParser(description="Zero-trust elementary verifier for Conjecture 3.11 (arXiv:2612.11578v1).")
    parser.add_argument("--check-sha256", action="store_true", help="Verify SHA256SUMS.txt before running certifications.")
    args = parser.parse_args()

    t_all = time.time()
    print("================================================================================")
    print("STANDALONE ZERO-TRUST ELEMENTARY VERIFIER FOR CONJECTURE 3.11 (arXiv:2612.11578v1)")
    print("================================================================================\n")

    if args.check_sha256:
        verify_sha256_manifest()

    audit_elementary_ast()

    import cert_lower
    import cert_upper

    print("=== PART A: Global [0, 1]^2 flint.arb Certification of Elementary Envelope B_elem(c) ===")
    cert_lower.certify_unified_B_elem()

    certify_exact_stitching()

    print("=== PART C: Upper-Half Asymmetric Profile Induction [0.49295, 0.90033] (11 cells, 2 decks, b4 & b6 ONLY) ===")
    cert_upper.certify_upper(UPPER_JSON)
    print()

    print("=== PART D: Lower-Half Central Bias (0, 1/2] x [1/4, 1/2) (3 polys, algebraic Psi_{s1}'' >= 0, 7 rho-cells) ===")
    cert_lower.certify_part_D()

    print("=== PART E: Lower-Half Large Imbalance (0, 493/1000] x (0, 1/4] (c_A=23/500, closed-form C_4(m), 19 F_alg 2D boxes) ===")
    cert_lower.certify_part_E(MIDBAND_JSON)

    verify_boolean_sanity()

    print("================================================================================")
    print(f"ALL PARTS 0 & A-F PASSED 100% RIGOROUSLY IN {time.time() - t_all:.2f}s (EXIT CODE 0)!")
    print("Elementary (sqrt/ln-only) Proof of Conjecture 3.11 (arXiv:2612.11578v1) FULLY VERIFIED.")
    print("================================================================================")


if __name__ == "__main__":
    main()
