#!/usr/bin/env python3
"""
Standalone Zero-Trust Elementary Verifier (`verify_v4.py`) for `versions/v4.md`:
Self-Contained Arbitrary-Mean Symmetric Phi-Entropy, Order-q Tsallis [1/2, 9/2], Sharp Arimoto
[1/2, infty], Non-Concave Renyi [(sqrt(22)-2)/4, infty], Jensen-Shannon, Vincze-Le Cam, and
Courtade-Kumar Stability for Bounded & Gaussian Functions (Resolving and Strengthening
Conjecture 3.11 of arXiv:2612.11578v1).

Uses ONLY the Python standard library and `python-flint` (`flint.arb` / `flint.arb_poly`):
  - ZERO `numpy`, ZERO `scipy`, ZERO `sympy`, ZERO floating-point trust, ZERO grid-sampling assumptions.
  - ZERO complex arithmetic (`acb`), ZERO numerical quadrature, ZERO special/trigonometric functions
    (`sqrt` and `ln`/`exp` + exact rationals ONLY, and 100% PURE-`sqrt` ONLY on [9/10, 1),
     enforced via Part 0 runtime AST self-audit across all 5 verifier files).
  - ZERO external 2026 imports (100% self-contained from 4 classical inequalities: Bonami-Beckner,
    Borell, Harris-FKG, and Bobkov-Chang — eliminating Reverse Minkowski as well).
  - ZERO 2D Midband LP boxes, ZERO mu-subintervals, ZERO Lower-Half JSON files.
  - ZERO `arb` subdivision leaves across ALL SEVEN algebraic/antiderivative/curvature/2D-convexity
    lemmas (Rademacher SOS, Lemma 4.3, Band A, 4-term F*_4' < b, global phi_rho, Stage D5 convexity,
    and Stage E2 convexity).

Architecture Summary (`v3 -> v4` Ultra-Collapse):
  - PART 0: Runtime Python AST self-audit across all 5 verifier modules + 128-bit FD self-audits.
  - PART A: Ultra-compressed global [0, 1]^2 certification of B_elem(c) (1,728 -> 410 leaves).
  - PART B: Exact rational regime stitching (1 high-rho band, 1 upper sheet, 1 single Midband zone),
            exact rational/algebraic cone classifications (Tsallis [1/2, 9/2], Arimoto [1/2, infty],
            Renyi [q_R, infty], Jensen-Shannon Padé [1/1], Vincze-Le Cam), and exact counterexamples
            outside the cone (AND_2 at Tsallis q = 6; Maj_3 at Arimoto & Renyi q = 1/4).
  - PART H: 1 SINGLE universal pure-`sqrt` high-correlation band `H_univ` on [9/10, 1) via affine
            p_2(s) = 237/1000 + (23/100)*s (4 -> 1 band; 910,231 -> 15,733 leaves; 329.7s -> ~22.3s).
  - PART C: 1 SINGLE affine-in-r bivariate polynomial sheet `S-0480-fast` (`w2_r2_upper_1sheet_0480.json`,
            1 sheet, 1 deck b_6, 1 kernel, 48 integer coefficients over 10^6) on [599/500, 5481/4000]
            (rho in [0.47942096, 0.90033187]), including strictness at balanced c = 1/2.
  - PART D: ZERO-CELL Central Bias on (0, 1/2] x [7/40, 1/2] (0-leaf SOS, 0-leaf Lemma 4.3,
            0-leaf global phi_rho [392 -> 0], 160-leaf Stage D4 [3,326 -> 160], 0-leaf Stage D5
            convexity [190 -> 0] + 4-leaf AD1 energy [64 -> 4]).
  - PART E: ZERO-BOX Large Imbalance on (0, 12/25] x (0, 7/40] (0-leaf Band A, 0-leaf Stage E2
            convexity [885 -> 0] + 20-leaf AD1 energy [245 -> 20], and Single-Zone Pure-1D Midband
            with 0-leaf 4-term F*_4 [6,702 -> 0] + 0-param Zone A+ + 16 integers over den = 500
            in y = 1/sqrt(c) - 3 [36 ints / 10^5 across 2 zones -> 16 ints / 500 in 1 zone]).
  - PART F: Direct `flint.arb` hypercube checks across M(4) = 168 monotone Boolean functions,
            n = 5 witnesses, bounded [0, 1]-valued functions, and all 5 named Phi-entropy families
            in C_{s_1}^+ (Tsallis [1/2, 9/2], Arimoto [1/2, infty], non-concave Renyi [q_R, infty],
            Jensen-Shannon H_JS, Vincze-Le Cam H_VL).
"""

import ast
import json
import os
import sys
import time
from fractions import Fraction

from flint import arb, ctx

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

UPPER_1SHEET_0480_JSON = os.path.join(SCRIPT_DIR, "w2_r2_upper_1sheet_0480.json")

ARB_0 = arb(0)
ARB_1 = arb(1)
ARB_2 = arb(2)
ARB_HALF = ARB_1 / ARB_2


def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


# ==============================================================================
# PART 0: Runtime Python AST Self-Audit Across All 5 Verifier Files
# ==============================================================================
def audit_all_verifier_asts():
    print("=== PART 0: Runtime Python AST Self-Audit (Stdlib + flint.arb/arb_poly ONLY, sqrt/ln ONLY) ===")
    allowed_modules = {
        "argparse",
        "ast",
        "fractions",
        "itertools",
        "json",
        "math",
        "os",
        "sys",
        "time",
        "flint",
        "w3_r1_cert_high_rho_sqrt",
        "w2_r2_cert_upper",
        "w3_r3_cert_central_bottom_v4",
        "w3_r2_cert_pure1d_v4",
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
    target_paths = [
        os.path.join(SCRIPT_DIR, "verify_v4.py"),
        os.path.join(SCRIPT_DIR, "w3_r1_cert_high_rho_sqrt.py"),
        os.path.join(SCRIPT_DIR, "w2_r2_cert_upper.py"),
        os.path.join(SCRIPT_DIR, "w3_r3_cert_central_bottom_v4.py"),
        os.path.join(SCRIPT_DIR, "w3_r2_cert_pure1d_v4.py"),
    ]
    total_lines = 0
    for fpath in target_paths:
        fname = os.path.basename(fpath)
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
    print(
        f"  [PASS] AST audit across {len(target_paths)} verifier files ({total_lines} LOC): "
        "stdlib + flint.arb/arb_poly ONLY, sqrt/ln ONLY (0 external solver/CAS dependencies)\n",
        flush=True,
    )


# ==============================================================================
# PART B: Exact Rational Stitching, Symmetric Phi-Entropy Cone Identities & Witnesses
# ==============================================================================
def certify_exact_stitching_and_identities_v4(P1D, H3):
    print("=== PART B: Exact Rational Stitching (1-Band High-rho + 1-Sheet Upper + 1-Zone Midband) & Cone Identities ===")
    ctx.prec = 128

    # 1. Single universal pure-sqrt high-correlation band `H_univ` on d in (0, 1/20] (|rho| in [9/10, 1)):
    bands = H3.BANDS_1
    assert len(bands) == 1
    b_name, d_lo, d_hi, mu0_f, lam0_f, p20_f, p21_f = bands[0]
    assert b_name == "H_univ" and d_lo == Fraction(0, 1) and d_hi == Fraction(1, 20)
    assert (mu0_f, lam0_f, p20_f, p21_f) == (
        Fraction(161, 200),
        Fraction(203, 250),
        Fraction(237, 1000),
        Fraction(23, 100),
    )
    assert Fraction(1, 1) - 2 * d_hi == Fraction(9, 10)
    assert H3.DELTA_HI_FR**2 == Fraction(784, 15625) > d_hi

    # 2. Single upper-half bivariate sheet `S-0480-fast` on [599/500, 5481/4000]:
    with open(UPPER_1SHEET_0480_JSON) as f:
        up = json.load(f)
    sheets = up["sheets"]
    assert len(sheets) == 1
    sh = sheets[0]
    assert sh["b_kind"] == "b6" and int(sh["deg_r"]) == 1 and int(sh["deg_m"]) == 24
    assert int(sh["coef_den"]) == 1000000
    r_min = Fraction(str(sh["r0"]))
    r_max = Fraction(str(sh["r1"]))
    assert r_min == Fraction(599, 500) and r_max == Fraction(5481, 4000)

    s_sq_min = (r_min**2 - 1) ** 2
    s_sq_max = (r_max**2 - 1) ** 2
    rho0_f = Fraction(12, 25)
    assert s_sq_min < Fraction(19, 100), "Right overlap with [9/10, 1) failed"
    assert s_sq_max > 1 - rho0_f**2, "Left overlap past rho_0 = 12/25 failed"
    assert rho0_f < Fraction(1, 2)

    # 3. Lower-half 0-box, single-zone rectangular cover on (0, 12/25] x (0, 1/2]:
    c_A = Fraction(23, 500)
    c_Ap = Fraction(67, 1000)
    c_1 = Fraction(7, 40)
    rho_bot = Fraction(7, 25)
    assert (1 - Fraction(13, 20)) / 2 == c_1
    assert Fraction(0, 1) < c_A < c_Ap < c_1 < Fraction(1, 4) < Fraction(1, 2)
    assert Fraction(0, 1) < rho_bot < rho0_f < Fraction(1, 2)
    # Single Zone B y = 1/sqrt(c) - 3 in [-61/100, 108/125] exact enclosure & 0-leaf discriminants:
    assert Fraction(1, 1) / (Fraction(-61, 100) + 3) ** 2 == Fraction(10000, 57121) > c_1
    assert Fraction(1, 1) / (Fraction(108, 125) + 3) ** 2 == Fraction(15625, 233289) < c_Ap
    assert 968**2 - 4 * 296 * 804 == -14912 < 0
    assert 170**2 - 4 * 27 * 301 == -3608 < 0

    # 4. Tsallis q = 9/2 (alpha = -7) exact rational factorization & AND_2 (q = 6, rho = 1/5) counterexample:
    t2_p1 = [Fraction(1, 1), Fraction(0, 1), Fraction(1, 1)]
    cyc7 = [Fraction(1, 1)] * 7
    t_m1 = [Fraction(-1, 1), Fraction(1, 1)]
    t_p1 = [Fraction(1, 1), Fraction(1, 1)]
    t7_m1 = P1D.qpoly_mul(t_m1, cyc7)
    assert t7_m1 == [Fraction(-1, 1)] + [Fraction(0, 1)] * 6 + [Fraction(1, 1)]
    lhs_q92 = P1D.qpoly_sub(
        P1D.qpoly_sub(
            P1D.qpoly_scale(Fraction(7, 1), P1D.qpoly_mul([Fraction(0, 1)] * 7 + [Fraction(1, 1)], t2_p1)),
            P1D.qpoly_mul(cyc7, t2_p1),
        ),
        P1D.qpoly_scale(Fraction(8, 1), P1D.qpoly_mul([Fraction(0, 1), Fraction(0, 1), Fraction(1, 1)], t7_m1)),
    )
    rhs_q92 = P1D.qpoly_scale(
        Fraction(-1, 1),
        P1D.qpoly_mul(
            P1D.qpoly_pow(t_m1, 4),
            P1D.qpoly_mul(t_p1, [Fraction(1, 1), Fraction(4, 1), Fraction(4, 1), Fraction(4, 1), Fraction(1, 1)]),
        ),
    )
    assert lhs_q92 == rhs_q92, "Exact rational factorization at Tsallis q = 9/2 failed"

    def H6_q(p: Fraction) -> Fraction:
        return (1 - p**6 - (1 - p) ** 6) / 5

    lhs_and2 = H6_q(Fraction(1, 4)) - (
        Fraction(1, 4) * H6_q(Fraction(9, 25))
        + Fraction(1, 2) * H6_q(Fraction(6, 25))
        + Fraction(1, 4) * H6_q(Fraction(4, 25))
    )
    gap_and2 = (H6_q(Fraction(1, 2)) - H6_q(Fraction(2, 5))) - lhs_and2
    assert gap_and2 == Fraction(-2136813251, 2500000000000) and gap_and2 < 0

    # 5. Arimoto q in [1/2, infty] endpoint factorization Phi_A(t, 1/2) = -t(t-1)/((t+1)(t^2+1))
    #    & pure-sqrt Maj_3 counterexample at q = 1/4, rho = 499/500 (d = 1/1000):
    t2_m1 = [Fraction(-1, 1), Fraction(0, 1), Fraction(1, 1)]
    lhs_ar = P1D.qpoly_sub(
        P1D.qpoly_sub(P1D.qpoly_mul(t2_p1, t2_p1), P1D.qpoly_mul(t_p1, t2_p1)),
        P1D.qpoly_mul([Fraction(0, 1), Fraction(0, 1), Fraction(1, 1)], t2_m1),
    )
    assert lhs_ar == P1D.qpoly_mul([Fraction(0, 1), Fraction(-1, 1)], P1D.qpoly_pow(t_m1, 2))  # -t*(t - 1)^2 over (t^2-1)(t^2+1)

    def p_quarter_sum4_sqrt(p: arb) -> arb:
        # (p^{1/4} + (1 - p)^{1/4})^4 using ONLY .sqrt()!
        s = p.sqrt().sqrt() + (ARB_1 - p).sqrt().sqrt()
        s2 = s * s
        return s2 * s2

    def A_quarter_sqrt(p: arb) -> arb:
        return (ARB_1 / arb(3)) * (p_quarter_sum4_sqrt(p) - ARB_1)

    # For balanced Maj_3 at d = 1/1000: T_rho Maj_3 takes d^2*(3 - 2d) on weight 0 (prob 1/8, sym weight 3)
    # and 2*d - d^2*(3 - 2d) ... exact value at Hamming weight 1: (1-d)^2*(1-d) + ... wait:
    # Let's compute T_rho Maj_3 exactly from (1-d)^3 + 3*(1-d)^2*d = 1 - 3*d^2 + 2*d^3 (weight 3, prob 2/8 sym)
    # and (1-d)^2*d + 2*(1-d)*d^2 + (1-d)^2*(1-d)? Wait: Maj_3 = 1 iff weight >= 2.
    # At x = (1,1,1) (prob 1/8): P(weight(y)>=2) = (1-d)^3 + 3*(1-d)^2*d = 1 - 3*d^2 + 2*d^3.
    # At x = (1,1,-1) (prob 3/8): y_1,y_2=1 w.p. 1-d, y_3=1 w.p. d => (1-d)^2*d + (1-d)^2*(1-d) + 2*(1-d)*d*d = (1-d)^2 + 2*d^2*(1-d) = 1 - 2*d + 3*d^2 - 2*d^3.
    d_ar_f = Fraction(1, 1000)
    p_w3_f = 1 - 3 * d_ar_f**2 + 2 * d_ar_f**3
    p_w2_f = 1 - 2 * d_ar_f + 3 * d_ar_f**2 - 2 * d_ar_f**3
    e_A14_maj3 = (arb(2) * A_quarter_sqrt(F2A(p_w3_f)) + arb(6) * A_quarter_sqrt(F2A(p_w2_f))) / arb(8)
    gap_A14_maj3 = e_A14_maj3 - A_quarter_sqrt(F2A(d_ar_f))  # Dictator - Maj_3 drop = E[A_q(T_rho Maj_3)] - A_q(d)
    assert gap_A14_maj3 < ARB_0, f"Expected Maj_3 to violate Arimoto q=1/4 at d=1/1000, got {gap_A14_maj3}"

    # 6. Renyi q_R = (sqrt(22) - 2)/4 exact threshold & elementary Case 1/Case 2 bounds (sqrt & exp/log ONLY):
    qR = (arb(22).sqrt() - ARB_2) / arb(4)
    assert ARB_0 in (arb(8) * qR * qR + arb(8) * qR - arb(9))
    assert F2A(Fraction(67, 100)) < qR < F2A(Fraction(17, 25))
    c4_plus_1_15 = -F2A(Fraction(119, 720)) + (qR**4) / arb(3) + F2A(Fraction(1, 15))
    assert c4_plus_1_15 < ARB_0, "Renyi Case 1 u in (0, 1] bound failed"
    e1 = ARB_1.exp()
    eqR = qR.exp()
    cosh1 = (e1 + ARB_1 / e1) * ARB_HALF
    coshqR = (eqR + ARB_1 / eqR) * ARB_HALF
    assert (cosh1 / coshqR) > (ARB_1 / (ARB_2.sqrt() * qR)), "Renyi Case 2 B'(u) < 0 bound failed"
    e2 = ARB_2.exp()
    e2qR = (ARB_2 * qR).exp()
    B_at_1 = ARB_HALF * (e2 - ARB_1) / (e2 + ARB_1) - qR * (e2qR - ARB_1) / (e2qR + ARB_1)
    assert B_at_1 < ARB_0, "Renyi Case 2 B(1) < 0 bound failed"

    # Renyi Maj_3 counterexample at q = 1/4, d = 1/100 (rho = 49/50) using ONLY sqrt and log:
    def R_quarter_sqrt_ln(p: arb) -> arb:
        s = p.sqrt().sqrt() + (ARB_1 - p).sqrt().sqrt()
        return (arb(4) / arb(3)) * s.log()

    d_re_f = Fraction(1, 100)
    pw3_re = 1 - 3 * d_re_f**2 + 2 * d_re_f**3
    pw2_re = 1 - 2 * d_re_f + 3 * d_re_f**2 - 2 * d_re_f**3
    gap_R14_maj3 = (arb(2) * R_quarter_sqrt_ln(F2A(pw3_re)) + arb(6) * R_quarter_sqrt_ln(F2A(pw2_re))) / arb(8) - R_quarter_sqrt_ln(F2A(d_re_f))
    assert gap_R14_maj3 < ARB_0, "Expected Maj_3 to violate Renyi q=1/4 at d=1/100"

    # 7. Jensen-Shannon H_JS Padé [1/1] exact rational factorization (0 arb leaves) & Vincze-Le Cam H_VL:
    t4_m1 = [Fraction(-1), Fraction(0), Fraction(0), Fraction(0), Fraction(1)]
    t4_6t2_1 = [Fraction(1), Fraction(0), Fraction(6), Fraction(0), Fraction(1)]
    t2_m_t_1 = [Fraction(1), Fraction(-1), Fraction(1)]
    t2_p3 = [Fraction(3), Fraction(0), Fraction(1)]
    p3t2_1 = [Fraction(1), Fraction(0), Fraction(3)]
    p3t4_2t2_3 = [Fraction(3), Fraction(0), Fraction(2), Fraction(0), Fraction(3)]
    den_B_over_A = P1D.qpoly_mul(t_p1, P1D.qpoly_mul(t2_m_t_1, P1D.qpoly_mul(t2_p3, p3t2_1)))
    num_B_over_A = P1D.qpoly_scale(Fraction(2), P1D.qpoly_mul(t_m1, P1D.qpoly_mul(t2_p1, p3t4_2t2_3)))
    lhs_js = P1D.qpoly_sub(
        P1D.qpoly_mul(P1D.qpoly_scale(Fraction(2), t4_m1), den_B_over_A),
        P1D.qpoly_mul(num_B_over_A, t4_6t2_1),
    )
    rhs_js = P1D.qpoly_mul(
        [Fraction(0), Fraction(2)],
        P1D.qpoly_mul(
            P1D.qpoly_pow(t_m1, 5),
            P1D.qpoly_mul(t2_p1, [Fraction(3), Fraction(2), Fraction(3)]),
        ),
    )
    assert lhs_js == rhs_js, "Jensen-Shannon Padé [1/1] exact factorization failed"

    rho_lo_a = (ARB_1 - F2A(s_sq_max)).sqrt()
    rho_hi_a = (ARB_1 - F2A(s_sq_min)).sqrt()
    print("  [PASS] 1-band universal pure-sqrt high-rho cover H_univ on d in (0, 1/20] => |rho| in [9/10, 1)")
    print(f"  [PASS] 1-sheet upper r-cover [{r_min}, {r_max}] => rho in [{float(rho_lo_a.mid()):.8f}, {float(rho_hi_a.mid()):.8f}]")
    print(f"  [PASS] Exact right/left overlaps: (r_min^2-1)^2 = {s_sq_min} < 19/100; (r_max^2-1)^2 = {s_sq_max} > 481/625")
    print("  [PASS] 0-box, 1-zone lower-half cover on (0, 12/25] x (0, 1/2]: Band A | Bottom | Pure-1D (A+ & 16-int/500 Zone B) | Central")
    print("  [PASS] Exact C_{s_1}^+ cone identities (Tsallis q=9/2, Arimoto q=1/2, Renyi q_R=(sqrt(22)-2)/4, H_JS Padé) & Maj_3/AND_2 counterexamples\n", flush=True)


# ==============================================================================
# PART F: Direct Boolean, Bounded [0, 1]-Valued & C_{s_1}^+ Named-Entropy Checks
# ==============================================================================
def verify_boolean_bounded_and_cone_sanity():
    t0 = time.time()
    ctx.prec = 96
    print("=== PART F: Direct Boolean, Bounded [0, 1]-Valued & C_{s_1}^+ Cone Sanity Checks (flint.arb) ===")

    qR = (arb(22).sqrt() - ARB_2) / arb(4)
    LN2 = ARB_2.log()
    LN3 = arb(3).log()

    def s1_a(p: arb) -> arb:
        return p.sqrt() + (ARB_1 - p).sqrt() - ARB_1

    def H1_a(p: arb) -> arb:
        if p == ARB_0 or p == ARB_1:
            return ARB_0
        return -(p * p.log() + (ARB_1 - p) * (ARB_1 - p).log())

    def Hq_a(p: arb, q_f: Fraction) -> arb:
        if p == ARB_0 or p == ARB_1:
            return ARB_0
        if q_f == Fraction(1, 1):
            return H1_a(p)
        q_a = F2A(q_f)
        return (ARB_1 - (p**q_a) - ((ARB_1 - p) ** q_a)) / (q_a - ARB_1)

    def Aq_a(p: arb, q_spec) -> arb:
        if p == ARB_0 or p == ARB_1:
            return ARB_0
        if q_spec == "inf":
            return p.min(ARB_1 - p)
        if q_spec == Fraction(1, 1):
            return H1_a(p)
        q_a = F2A(q_spec)
        return (q_a / (q_a - ARB_1)) * (ARB_1 - ((p**q_a + (ARB_1 - p) ** q_a) ** (ARB_1 / q_a)))

    def Rq_a(p: arb, q_spec) -> arb:
        if p == ARB_0 or p == ARB_1:
            return ARB_0
        if q_spec == "inf":
            return -(p.max(ARB_1 - p)).log()
        if q_spec == Fraction(1, 1):
            return H1_a(p)
        q_a = qR if q_spec == "qR" else F2A(q_spec)
        return ((p**q_a + (ARB_1 - p) ** q_a).log()) / (ARB_1 - q_a)

    def H_JS_a(p: arb) -> arb:
        return ARB_HALF * H1_a(p) + (arb(3) / ARB_2) * LN2 - (arb(3) / arb(4)) * LN3 - H1_a((ARB_2 * p + ARB_1) / arb(4))

    def H_VL_a(p: arb) -> arb:
        u = arb(4) * p * (ARB_1 - p)
        return (arb(8) * u) / (arb(3) * (arb(3) + u))

    def fwht_inplace(a: list[arb]):
        n = len(a)
        h = 1
        while h < n:
            for i in range(0, n, h * 2):
                for j in range(i, i + h):
                    u, v = a[j], a[j + h]
                    a[j], a[j + h] = u + v, u - v
            h *= 2

    def eval_gaps_arb(vals: list[arb], n: int, rho_f: Fraction):
        N = 1 << n
        N_a = arb(N)
        c = sum(vals, ARB_0) / N_a
        rho = F2A(rho_f)
        pows = [rho**k for k in range(n + 1)]
        fhat = list(vals)
        fwht_inplace(fhat)
        for mask in range(N):
            fhat[mask] = fhat[mask] * pows[mask.bit_count()]
        fwht_inplace(fhat)
        t_vals = [v / N_a for v in fhat]
        e_s1 = sum((s1_a(p) for p in t_vals), ARB_0) / N_a
        d = F2A((Fraction(1, 1) - abs(rho_f)) / 2)
        gap_s1 = (s1_a(ARB_HALF) - s1_a(d)) - (s1_a(c) - e_s1)
        return gap_s1, c, t_vals, d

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
        Fraction(7, 25),
        Fraction(12, 25),
        Fraction(1, 2),
        Fraction(3, 4),
        Fraction(9, 10),
        Fraction(49, 50),
        Fraction(-2, 5),
    ]
    min_gap = None
    checked = 0
    for g in mon4:
        is_d = g in dictators4
        g_arb = [arb(v) for v in g]
        for rf in test_rhos:
            gap, _, _, _ = eval_gaps_arb(g_arb, 4, rf)
            checked += 1
            if is_d:
                assert ARB_0 in gap
            else:
                assert gap > ARB_0
                lo_g = float(gap.lower())
                if min_gap is None or lo_g < min_gap:
                    min_gap = lo_g

    maj5 = [arb(1 if x.bit_count() >= 3 else 0) for x in range(32)]
    and5 = [arb(1 if x == 31 else 0) for x in range(32)]
    antidict5 = [arb(1 - (x & 1)) for x in range(32)]
    for rf in [Fraction(7, 25), Fraction(12, 25), Fraction(1, 2), Fraction(9, 10), Fraction(-3, 5)]:
        assert ARB_0 in eval_gaps_arb(antidict5, 5, rf)[0]
        assert eval_gaps_arb(maj5, 5, rf)[0] > ARB_0
        assert eval_gaps_arb(and5, 5, rf)[0] > ARB_0

    def eval_bounded_kernel_gaps(vals: list[arb], n: int, rho_f: Fraction):
        N = 1 << n
        N_a = arb(N)
        c = sum(vals, ARB_0) / N_a
        p_same = F2A((Fraction(1, 1) + rho_f) / 2)
        p_diff = F2A((Fraction(1, 1) - rho_f) / 2)
        t_vals = []
        for x in range(N):
            acc = ARB_0
            for y in range(N):
                dh = (x ^ y).bit_count()
                w = (p_same ** (n - dh)) * (p_diff**dh)
                acc = acc + w * vals[y]
            t_vals.append(acc)
        e_s1 = sum((s1_a(p) for p in t_vals), ARB_0) / N_a
        d = F2A((Fraction(1, 1) - abs(rho_f)) / 2)
        gap_s1 = (s1_a(ARB_HALF) - s1_a(d)) - (s1_a(c) - e_s1)
        return gap_s1, c, t_vals, d

    g_n0 = [arb(1) / arb(3)]
    assert ARB_0 in eval_bounded_kernel_gaps(g_n0, 0, Fraction(0, 1))[0]
    assert eval_bounded_kernel_gaps(g_n0, 0, Fraction(3, 5))[0] > ARB_0
    assert eval_bounded_kernel_gaps(g_n0, 0, Fraction(1, 1))[0] > ARB_0

    g_frac1 = [arb(1) / arb(3), ARB_0, ARB_1, ARB_0]
    g_irrat = [ARB_1 / arb(5).sqrt(), ARB_HALF, ARB_0, ARB_1]
    g_and2 = [ARB_0, ARB_0, ARB_0, ARB_1]

    ent_families = (
        [("Tsallis", q_f, lambda p, q=q_f: Hq_a(p, q)) for q_f in (
            Fraction(1, 2), Fraction(3, 4), Fraction(1, 1), Fraction(3, 2), Fraction(2, 1), Fraction(3, 1), Fraction(9, 2),
        )]
        + [("Arimoto", q_s, lambda p, q=q_s: Aq_a(p, q)) for q_s in (
            Fraction(1, 2), Fraction(1, 1), Fraction(2, 1), Fraction(10, 1), "inf",
        )]
        + [("Renyi", q_s, lambda p, q=q_s: Rq_a(p, q)) for q_s in (
            "qR", Fraction(1, 1), Fraction(2, 1), Fraction(3, 1), Fraction(5, 1), "inf",
        )]
        + [
            ("JensenShannon", "JS", H_JS_a),
            ("VinczeLeCam", "VL", H_VL_a),
        ]
    )

    cone_checks = 0
    for g_b in (g_frac1, g_irrat, g_and2):
        assert ARB_0 in eval_bounded_kernel_gaps(g_b, 2, Fraction(0, 1))[0]
        assert eval_bounded_kernel_gaps(g_b, 2, Fraction(1, 1))[0] > ARB_0
        assert eval_bounded_kernel_gaps(g_b, 2, Fraction(-1, 1))[0] > ARB_0
        for rf in [Fraction(1, 10), Fraction(7, 25), Fraction(12, 25), Fraction(4, 5), Fraction(19, 20), Fraction(-7, 10)]:
            gap_s1, c, t_vals, d = eval_bounded_kernel_gaps(g_b, 2, rf)
            assert gap_s1 > ARB_0
            for fam_name, q_tag, H_fn in ent_families:
                e_h = sum((H_fn(p) for p in t_vals), ARB_0) / arb(4)
                gap_h = (H_fn(ARB_HALF) - H_fn(d)) - (H_fn(c) - e_h)
                assert gap_h > ARB_0, f"{fam_name}({q_tag}) failed at rho={rf}"
                cone_checks += 1

    print(
        f"  [PASS] Part F: M(4)=168 x {len(test_rhos)} rhos ({checked} checks, min gap = {min_gap:.6e}) + "
        f"n=5 + bounded [0,1]-valued + {cone_checks} C_{{s_1}}^+ named-entropy checks PASSED in {time.time()-t0:.2f}s\n",
        flush=True,
    )


def main():
    t_all = time.time()
    print("=" * 88)
    print("STANDALONE ZERO-TRUST SELF-CONTAINED VERIFIER FOR `versions/v4.md` (1 BAND, 1 SHEET, 1 ZONE, 0 BOXES)")
    print("=" * 88 + "\n", flush=True)

    audit_all_verifier_asts()

    import w2_r2_cert_upper as U2
    import w3_r1_cert_high_rho_sqrt as H3
    import w3_r2_cert_pure1d_v4 as P1D
    import w3_r3_cert_central_bottom_v4 as R3

    loc_h3 = H3.audit_self_ast()
    print(f"  [PASS] Strict Pure-sqrt AST Self-Audit on w3_r1_cert_high_rho_sqrt.py ({loc_h3} LOC: ZERO log/exp)\n", flush=True)

    print("=== PART 0b: 128-bit Finite-Difference Derivative & Hessian Self-Audits ===", flush=True)
    R3.self_audit_derivatives_128bit()
    P1D.self_audit_ad2_128bit()
    print()

    print("=== PART A: Global [0, 1]^2 flint.arb Certification of Elementary Envelope B_elem(c) ===", flush=True)
    R3.certify_part_A()

    certify_exact_stitching_and_identities_v4(P1D, H3)

    print("=== PART H: Self-Contained Pure-sqrt 1-Band Universal [9/10, 1) Certification (H_univ) ===", flush=True)
    t_h = time.time()
    phi1_I1_hi, phi1_I2_hi = H3.run_check0()
    K_EFF_A = H3.run_profile_and_deficit()
    H3.run_check1(K_EFF_A)
    H3.run_check3()
    n_c4 = H3.run_check4()
    n_c2 = H3.run_check2(phi1_I1_hi, phi1_I2_hi)
    print(f"  [PASS] Part H ([9/10, 1) pure-sqrt 1-band H_univ, {n_c2+n_c4} Check2+4 leaves) certified in {time.time()-t_h:.2f}s\n", flush=True)

    print("=== PART C: 1-Sheet Upper-Half Bivariate Induction `S-0480-fast` [0.47942, 0.90033] (1 Sheet, 48 Coeffs) ===", flush=True)
    U2.certify_upper_sheets(UPPER_1SHEET_0480_JSON, "12/25")
    print()

    print("=== PART D: Zero-Cell Central Bias (0, 1/2] x [7/40, 1/2] (0-Leaf SOS, Lemma 4.3, phi_rho & D5 Conv) ===", flush=True)
    poly_tuple = R3.certify_stage_d1_single_rademacher_sos()
    P1D.certify_lemma33_case3_zero_leaf()
    R3.certify_global_phi_rho_zero_leaf()
    R3.certify_stage_d3_analytic_strip(poly_tuple)
    R3.certify_stage_d4_zero_cell_ultra(poly_tuple)
    R3.certify_stage_d5_zero_leaf_conv(Fraction(13, 20), Fraction(103, 100), Fraction(76, 25), "c_1=7/40 (m_1=13/20)")
    print()

    print("=== PART E: ZERO-BOX Large Imbalance (0, 12/25] x (0, 7/40] (0-Leaf Band A, E2 Conv & F*_4, 1-Zone Midband) ===", flush=True)
    P1D.certify_bandA_zero_leaf()
    R3.certify_stage_e2_zero_leaf_conv(Fraction(51, 50), Fraction(147, 50), Fraction(1, 14), Fraction(7, 25), "Stage E2 (rho_bot=7/25)")
    P1D.certify_pure1d_midband_all()
    print()

    verify_boolean_bounded_and_cone_sanity()

    print("=" * 88)
    print(f"ALL PARTS 0, A, B, H, C, D, E, F OF `versions/v4.md` PASSED 100% RIGOROUSLY IN {time.time() - t_all:.2f}s (EXIT CODE 0)!")
    print("100% Self-Contained (0 External 2026 Imports), 1 Band + 1 Sheet + 1 Zone + 0 2D Boxes, C_{s_1}^+ Cone VERIFIED.")
    print("=" * 88, flush=True)


if __name__ == "__main__":
    main()
