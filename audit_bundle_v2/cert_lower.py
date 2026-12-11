"""
Standalone Zero-Trust `python-flint` (`flint.arb`) Certifier for the 100% Elementary Simplified Lower-Half Proof
(`cert_lower.py`):

  - ZERO `flint.acb` / ZERO complex quadrature `acb.integral` ANYWHERE!
  - ZERO `erf` / `erfinv` / `Phi^{-1}` / `pi` / `sin` / `cos` ANYWHERE (`sqrt` and `log` ONLY)!
  - Unified Elementary Level-1 Envelope:
        B_elem(c) := x * sqrt(1 + 2*L - (7/8)*ln(1 + (2/3)*L)),   x = min(c, 1-c),  L = ln(1/(2x)).
  - PART D (Central Bias m in (0, 1/2], i.e. c in [1/4, 1/2), on ALL rho in (0, 1/2]):
      * Stage D1: 3 exact-rational Rademacher majorant polynomials P_0, P_1, P_2 on [0, inf).
      * Stage D2: Ultra-clean algebraic convexity proof Psi_{s1}''(z; m) >= 0 on ALL [0, 1/2] x (-1, 1)
                  (353 1D arb leaves in < 0.01s, ZERO 2D subdivision, ZERO integrals!).
      * Stage D3: Analytic bottom strip rho in (0, 1/20], m in [0, 1/2] using B_elem.
      * Stage D4: Continuous cover of [1/20, 1/2] x [0, 1/2] across ONLY 7 contiguous rho-cells.
  - PART E (Large Imbalance m in [1/2, 1), i.e. c in (0, 1/4], on ALL rho in (0, 493/1000]):
      * Stage E1 (Band A): Direct Borell q = 1/2 RHC at single global threshold c_A = 23/500 = 0.046.
      * Stage E2 (Bottom Strip): Single closed-form C_4(m) = (11/250)*(m^2 - 6/25)/(1 - m)^(7/2)
                  certifying BOTH global algebraic convexity d^2/dz^2 [Psi_{s1} + C_4(m)*(z-m)^4] >= 0
                  and 1D energy contradiction across ALL rho in (0, 1/8], c in [23/500, 1/4] (ZERO slice table!).
      * Stage E3 (Midband Rectangle [1/8, 493/1000] x [23/500, 1/4]):
                  4-term pure algebraic F_alg(2p - 1) satisfying 0 < F_alg'(t) < sqrt(phi'(t)) on (-1, 1)
                  + exact gapless tiling & continuous `flint.arb` certification of 19 zero-split
                  2D Even-Odd Pair LP dual boxes (gamma_o in {1, 3/2})!

Standard library + `flint.arb` ONLY (zero numpy, zero scipy, zero float-grid trust).
"""

import json
import os
import time
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 64

SQRT2 = arb(2).sqrt()
ARB_0 = arb(0)
ARB_1 = arb(1)
ARB_2 = arb(2)
ARB_HALF = arb(1) / arb(2)


def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


def P2F(pair) -> Fraction:
    return Fraction(int(pair[0]), int(pair[1]))


def P2A(pair) -> arb:
    return arb(int(pair[0])) / arb(int(pair[1]))


def iv(a, b) -> arb:
    assert isinstance(a, (int, Fraction, arb)), f"Disallowed non-exact endpoint type: {type(a)}"
    assert isinstance(b, (int, Fraction, arb)), f"Disallowed non-exact endpoint type: {type(b)}"
    if isinstance(a, Fraction):
        a = F2A(a)
    if isinstance(b, Fraction):
        b = F2A(b)
    if not isinstance(a, arb):
        a = arb(a)
    if not isinstance(b, arb):
        b = arb(b)
    return a.union(b)


def must_pos(x: arb, msg: str):
    if not (x > 0):
        raise AssertionError(f"CERTIFICATION FAILED ({msg}): got {x}")


def must_lt(x: arb, y: arb, msg: str):
    if not (x < y):
        raise AssertionError(f"CERTIFICATION FAILED ({msg}): {x} not < {y}")


# ==============================================================================
# 1. Unified Elementary Level-1 Envelope B_elem(c) (`sqrt` and `log` ONLY!)
# ==============================================================================
GAM_F = Fraction(7, 8)
DEL_F = Fraction(2, 3)
GAM_A = F2A(GAM_F)
DEL_A = F2A(DEL_F)

B_elem_cache = {}
B_elem_p_cache = {}


def B_elem_pt(fr: Fraction) -> arb:
    c = fr if fr <= Fraction(1, 2) else (Fraction(1, 1) - fr)
    res = B_elem_cache.get(c)
    if res is not None:
        return res
    if c == 0:
        val = ARB_0
    elif c == Fraction(1, 2):
        val = ARB_HALF
    else:
        xa = F2A(c)
        L = (ARB_1 / (ARB_2 * xa)).log()
        val = xa * (ARB_1 + ARB_2 * L - GAM_A * (ARB_1 + DEL_A * L).log()).sqrt()
    B_elem_cache[c] = val
    return val


def B_elem_prime_left_pt(fr: Fraction) -> arb:
    """Exact derivative B_elem'(c) on c in (0, 1/2] (strictly decreasing on (0, 1/2]!)."""
    assert Fraction(0, 1) < fr <= Fraction(1, 2)
    res = B_elem_p_cache.get(fr)
    if res is not None:
        return res
    if fr == Fraction(1, 2):
        val = F2A(Fraction(7, 24))
    else:
        xa = F2A(fr)
        L = (ARB_1 / (ARB_2 * xa)).log()
        w = ARB_1 + DEL_A * L
        V = ARB_1 + ARB_2 * L - GAM_A * w.log()
        S = V.sqrt()
        Vp = ARB_2 - (GAM_A * DEL_A) / w
        val = S - Vp / (ARB_2 * S)
    B_elem_p_cache[fr] = val
    return val


def B_elem_iv(af: Fraction, bf: Fraction) -> arb:
    half = Fraction(1, 2)
    if bf <= half:
        return B_elem_pt(af).union(B_elem_pt(bf))
    if af >= half:
        return B_elem_pt(bf).union(B_elem_pt(af))
    return B_elem_pt(af).union(B_elem_pt(bf)).union(ARB_HALF)


def B_elem_iv_max(af: Fraction, bf: Fraction) -> arb:
    half = Fraction(1, 2)
    if bf <= half:
        return B_elem_pt(bf)
    if af >= half:
        return B_elem_pt(af)
    return ARB_HALF


def B_elem_left_derivs(x: arb):
    """Exact (B_s, B_s', B_s'', B_s''') for the smooth left branch x * sqrt(1 + 2L - (7/8)*ln(1 + (2/3)*L)) on (0, 55/100]."""
    gam = arb(7) / arb(8)
    dlt = arb(2) / arb(3)
    L = (ARB_1 / (ARB_2 * x)).log()
    w = ARB_1 + dlt * L
    inv_w = ARB_1 / w
    V = ARB_1 + ARB_2 * L - gam * w.log()
    Vp = ARB_2 - gam * dlt * inv_w
    Vpp = gam * (dlt * dlt) * (inv_w * inv_w)
    V3 = -ARB_2 * gam * (dlt**3) * (inv_w**3)

    S = V.sqrt()
    inv_S = ARB_1 / S
    Sp = Vp * inv_S * ARB_HALF
    Spp = (Vpp * inv_S - (Vp * Vp) * (inv_S**3) * ARB_HALF) * ARB_HALF
    S3 = (
        V3 * inv_S
        - (arb(3) / arb(2)) * Vp * Vpp * (inv_S**3)
        + (arb(3) / arb(4)) * (Vp**3) * (inv_S**5)
    ) * ARB_HALF

    inv_x = ARB_1 / x
    Bs = x * S
    Bsp = S - Sp
    Bspp = -(Sp - Spp) * inv_x
    Bs3 = (Sp - S3) * (inv_x * inv_x)
    return Bs, Bsp, Bspp, Bs3


def certify_unified_B_elem():
    """
    Global [0, 1]^2 zero-trust `flint.arb` certification of the 100% elementary (`sqrt` and `ln` ONLY)
    unified Level-1 Fourier envelope:
        B_elem(c) := x * sqrt(1 + 2*L - (7/8)*ln(1 + (2/3)*L)),   x = min(c, 1 - c),  L = ln(1/(2x)),
    proving:
      (i)   B_elem(0) = B_elem(1) = 0, B_elem(1/2) = 1/2, and -B_elem(x)*B_elem''(x) > 1 on ALL (0, 1/2];
      (ii)  B_elem((a+b)/2)^2 >= ((b-a)/2)^2 + ((B_elem(a)+B_elem(b))/2)^2 on ALL [0, 1]^2;
      (iii) B_elem(c)^2 <= c*(1 - c) on ALL [0, 1];
      (iv)  2 * a_m^2 * B_elem((1-m)/2)^2 <= (sqrt(2)/8) * (1 - m/5) on ALL m in (0, 1/2].
    """
    t0 = time.time()
    ctx.prec = 64

    # 0. 128-bit finite-difference self-audit of B_elem_left_derivs:
    old_p = ctx.prec
    ctx.prec = 128
    x_fd = arb(7) / arb(25)
    eps = arb(1) / arb(10**8)
    _, bp0, bpp0, b30 = B_elem_left_derivs(x_fd)
    b_p, bp_p, bpp_p, _ = B_elem_left_derivs(x_fd + eps)
    b_m, bp_m, bpp_m, _ = B_elem_left_derivs(x_fd - eps)
    assert abs((b_p - b_m) / (ARB_2 * eps) - bp0) < arb("1e-13"), "B_elem' FD mismatch"
    assert abs((bp_p - bp_m) / (ARB_2 * eps) - bpp0) < arb("1e-12"), "B_elem'' FD mismatch"
    assert abs((bpp_p - bpp_m) / (ARB_2 * eps) - b30) < arb("1e-11"), "B_elem''' FD mismatch"
    ctx.prec = old_p

    def B_left_iv_derivs(c_lo: Fraction, c_hi: Fraction):
        assert Fraction(0, 1) < c_lo <= c_hi <= Fraction(55, 100)
        return B_elem_left_derivs(iv(c_lo, c_hi))

    # 1. Analytic Small-b Region: 0 <= a < b <= b_small := 1/10
    #    - Global identity with y = (2/3)*L >= 0 (w = 1 + y) and Pade ln(1+y) >= 2y/(2+y):
    #        576 w^2 (2 + y) V(L) (-B_elem(x)*B_elem''(x) - 1) >= 72 y^3 + 246 y^2 + 115 y + 18 >= 18 > 0,
    #      proving -B_elem(x)*B_elem''(x) > 1 (and B_elem''(x) < 0) on ALL x in (0, 1/2].
    #    - On x in (0, 1/10] (L >= ln 5), V'(L) in [17/12, 2) and V''(L) > 0 give
    #        B_elem'(x) > sqrt(V(ln 5)) - 1/sqrt(V(ln 5)) > 1 + 1/V(ln 5) > -B_elem(x)*B_elem''(x),
    #      so sinh((1/2) ln(B(b)/B(a))) > (1/2) int_a^b (B'/B) > (1/2) int_a^b (-B'') = (B'(a)-B'(b))/2,
    #      proving J_q''(t) > 0 for J_q(t) = B(q)^2 - t^2 - ((B(q-t)+B(q+t))/2)^2 on 0 <= a < b <= 1/10!
    b_small_f = Fraction(1, 10)
    L_b0 = (ARB_1 / (ARB_2 * F2A(b_small_f))).log()
    V_b0 = ARB_1 + ARB_2 * L_b0 - GAM_A * (ARB_1 + DEL_A * L_b0).log()
    must_pos((V_b0.sqrt() - ARB_1 / V_b0.sqrt()) - (ARB_1 + ARB_1 / V_b0), "Small-b B_elem' > -B_elem*B_elem''")

    # 2. Analytic Corner (0, 1) Region: s := a + (1 - b) in (0, 1/100]
    #    Since B_elem'(x) > 1 and B_elem'(x) > -B_elem(x)*B_elem''(x) on (0, 1/10],
    #    d^2/dx^2 [B_elem(x)^2] = 2*(B_elem'(x)^2 + B_elem(x)*B_elem''(x)) > 0 on (0, 1/10],
    #    so B_elem(x)^2 is strictly convex on [0, 1/10] with B_elem(0)^2 = 0; thus for s in (0, 1/100],
    #    ((B_elem(a) + B_elem(1-b))/2)^2 <= B_elem(s/2)^2 <= (B_elem(s0/2)^2 / s0) * s.
    s0_f = Fraction(1, 100)
    s0 = F2A(s0_f)
    rhs_corner_slope = (B_elem_pt(s0_f / 2) ** 2) / s0

    _, bp_at_half, _, _ = B_elem_left_derivs(ARB_HALF)
    _, _, bpp_near_half, _ = B_left_iv_derivs(Fraction(495, 1000), Fraction(1, 2))
    M2 = abs(bpp_near_half)
    must_pos(ARB_HALF - (bp_at_half * ARB_HALF) * s0 - (M2 / arb(8)) * (s0 * s0), "B_elem corner lower bound > 0")
    c_lin = (ARB_1 - bp_at_half) * ARB_HALF
    c_quad = arb(1) / arb(4) + M2 / arb(8) - (bp_at_half * bp_at_half) / arb(4)
    lhs_corner_slope = c_lin - c_quad * s0
    must_lt(rhs_corner_slope, lhs_corner_slope, "B_elem (0, 1)-corner analytic slope")

    # 3. Near-Diagonal Strip: 0 < b - a <= 1/100 on a in [9/100, 1/2]
    _, bp_past_half, _, _ = B_left_iv_derivs(Fraction(1, 2), Fraction(51, 100))
    must_pos(bp_past_half, "B_elem_left' > 0 on [1/2, 51/100]")
    delta_B = Fraction(1, 100)
    diag_leaves = 0

    def check_B_diag(xa: Fraction, xb: Fraction, depth: int = 0):
        nonlocal diag_leaves
        b_iv, bp_iv, bpp_iv, b3_iv = B_left_iv_derivs(xa, xb + delta_B)
        xm = F2A((xa + xb + delta_B) / 2)
        rad = F2A((xb + delta_B - xa) / 2)
        bm, _, bppm, _ = B_elem_left_derivs(xm)
        d_negbb = -(bp_iv * bpp_iv + b_iv * b3_iv)
        min_negbb = (-bm * bppm) - abs(d_negbb) * rad
        dlt_a = F2A(delta_B)
        err_cross = (arb(1) / arb(4)) * abs(bp_iv) * abs(b3_iv) * (dlt_a * dlt_a)
        err_uprime = (abs(bpp_iv) * (dlt_a * ARB_HALF)) ** 2
        if (min_negbb - ARB_1 - err_cross - err_uprime) > 0:
            diag_leaves += 1
            return
        if depth >= 14:
            raise AssertionError(f"B_elem near-diag failed on [{xa}, {xb}]")
        xm_f = (xa + xb) / 2
        check_B_diag(xa, xm_f, depth + 1)
        check_B_diag(xm_f, xb, depth + 1)

    check_B_diag(Fraction(9, 100), Fraction(1, 2))

    # 4. Compact Interior Remainder via 2nd-Order Taylor (plus 1D b-centered form along a == 0)
    leaves_2d = 0

    def check_2d_B(a0: Fraction, a1: Fraction, b0_c: Fraction, b1_c: Fraction, depth: int = 0):
        nonlocal leaves_2d
        if a0 >= b1_c or a0 + b0_c >= 1 or b1_c <= b_small_f or a1 + (1 - b0_c) <= s0_f:
            return
        if a0 >= Fraction(9, 100) and (b1_c - a0) <= delta_B:
            return
        if b0_c < Fraction(1, 2) < b1_c:
            check_2d_B(a0, a1, b0_c, Fraction(1, 2), depth + 1)
            check_2d_B(a0, a1, Fraction(1, 2), b1_c, depth + 1)
            return

        # On the domain a + b <= 1, q = (a + b)/2 lies in [m_lo, 1/2], so B_elem(q) >= B_elem(m_lo):
        m_lo = (a0 + b0_c) / 2
        assert m_lo < Fraction(1, 2)
        if (B_elem_pt(m_lo) ** 2 - (F2A(b1_c - a0) * ARB_HALF) ** 2 - ((B_elem_iv_max(a0, a1) + B_elem_iv_max(b0_c, b1_c)) * ARB_HALF) ** 2) > 0:
            leaves_2d += 1
            return

        if a0 == 0 and b1_c < 1 and (a1 + b1_c) <= 1:
            bm_f = (b0_c + b1_c) / 2
            bm = F2A(bm_f)
            rb = F2A((b1_c - b0_c) / 2)
            p_a1 = B_elem_pt(a1)
            H_mid = B_elem_pt(bm_f / 2) ** 2 - (bm * ARB_HALF) ** 2 - ((p_a1 + B_elem_pt(bm_f)) * ARB_HALF) ** 2
            pm2, ppm2, _, _ = B_left_iv_derivs(b0_c / 2, b1_c / 2)
            if b1_c <= Fraction(1, 2):
                pb, ppb, _, _ = B_left_iv_derivs(b0_c, b1_c)
            else:
                pb, ppb_n, _, _ = B_left_iv_derivs(1 - b1_c, 1 - b0_c)
                ppb = -ppb_n
            dH_db = pm2 * ppm2 - iv(b0_c, b1_c) * ARB_HALF - ((p_a1 + pb) * ARB_HALF) * ppb
            if (H_mid - abs(dH_db) * rb) > 0:
                leaves_2d += 1
                return

        if a0 > 0 and b1_c < 1 and (a1 + b1_c) <= 1:
            am_f, bm_f = (a0 + a1) / 2, (b0_c + b1_c) / 2
            mm_f = (am_f + bm_f) / 2
            am, bm = F2A(am_f), F2A(bm_f)
            ra, rb = F2A((a1 - a0) / 2), F2A((b1_c - b0_c) / 2)
            pm, ppm, _, _ = B_elem_left_derivs(F2A(mm_f))
            pa, ppa, _, _ = B_elem_left_derivs(am)
            if b1_c <= Fraction(1, 2):
                pb, ppb, _, _ = B_elem_left_derivs(bm)
            else:
                pb, ppb_n, _, _ = B_elem_left_derivs(ARB_1 - bm)
                ppb = -ppb_n
            g_mid = pm * pm - ((bm - am) * ARB_HALF) ** 2 - ((pa + pb) * ARB_HALF) ** 2
            ga_m = pm * ppm + (bm - am) * ARB_HALF - ((pa + pb) * ARB_HALF) * ppa
            gb_m = pm * ppm - (bm - am) * ARB_HALF - ((pa + pb) * ARB_HALF) * ppb
            p_m, pp_m, ppp_m, _ = B_left_iv_derivs((a0 + b0_c) / 2, (a1 + b1_c) / 2)
            p_a, pp_a, ppp_a, _ = B_left_iv_derivs(a0, a1)
            if b1_c <= Fraction(1, 2):
                p_b, pp_b, ppp_b, _ = B_left_iv_derivs(b0_c, b1_c)
            else:
                p_b, pp_b_n, ppp_b, _ = B_left_iv_derivs(1 - b1_c, 1 - b0_c)
                pp_b = -pp_b_n
            H_aa = ARB_HALF * (pp_m * pp_m + p_m * ppp_m - ARB_1 - pp_a * pp_a) - ((p_a + p_b) * ARB_HALF) * ppp_a
            H_bb = ARB_HALF * (pp_m * pp_m + p_m * ppp_m - ARB_1 - pp_b * pp_b) - ((p_a + p_b) * ARB_HALF) * ppp_b
            H_ab = ARB_HALF * (pp_m * pp_m + p_m * ppp_m + ARB_1 - pp_a * pp_b)
            rem = ARB_HALF * (abs(H_aa) * (ra * ra) + ARB_2 * abs(H_ab) * ra * rb + abs(H_bb) * (rb * rb))
            if (g_mid - abs(ga_m) * ra - abs(gb_m) * rb - rem) > 0:
                leaves_2d += 1
                return

        if depth >= 26:
            raise AssertionError(f"B_elem 2D failed on a=[{float(a0):.6f},{float(a1):.6f}], b=[{float(b0_c):.6f},{float(b1_c):.6f}]")
        if (a1 - a0) >= (b1_c - b0_c):
            am_f = (a0 + a1) / 2
            check_2d_B(a0, am_f, b0_c, b1_c, depth + 1)
            check_2d_B(am_f, a1, b0_c, b1_c, depth + 1)
        else:
            bm_f = (b0_c + b1_c) / 2
            check_2d_B(a0, a1, b0_c, bm_f, depth + 1)
            check_2d_B(a0, a1, bm_f, b1_c, depth + 1)

    check_2d_B(Fraction(0, 1), Fraction(1, 2), b_small_f, Fraction(1, 1))

    # 5. Certify B_elem(c)^2 <= c*(1 - c) on ALL [0, 1/2]:
    must_lt(ARB_2 * rhs_corner_slope, arb(199) / arb(200), "B_elem^2 <= c(1-c) on (0, 1/200]")
    _, bp_iv_nh, _, _ = B_left_iv_derivs(Fraction(495, 1000), Fraction(1, 2))
    bp_min_nh = arb(bp_iv_nh.lower())
    must_lt((arb(1) / arb(4) + (abs(bp_iv_nh) ** 2) / arb(4)) * s0, bp_min_nh * ARB_HALF, "B_elem^2 <= c(1-c) near 1/2")

    def chk_le_var(pa: Fraction, pb: Fraction, dep=0):
        if B_elem_pt(pb) ** 2 < F2A(pa) * (ARB_1 - F2A(pa)):
            return
        if dep >= 14:
            raise AssertionError(f"B_elem^2 <= c(1-c) failed on [{pa}, {pb}]")
        pm = (pa + pb) / 2
        chk_le_var(pa, pm, dep + 1)
        chk_le_var(pm, pb, dep + 1)

    chk_le_var(Fraction(1, 200), Fraction(495, 1000))

    # 6. Certify balanced-side linear kink margin 2 * a_m^2 * B_elem((1-m)/2)^2 <= (sqrt(2)/8) * (1 - m/5) on m in (0, 1/2]:
    must_pos(bp_min_nh, "B_elem' > 0 on [495/1000, 1/2]")
    must_lt(bp_min_nh * s0, ARB_1, "bp_min_nh * s0 < 1 => (1 - b*u)^2 <= 1")
    u_iv = iv(0, s0_f)
    d4_max = (arb(945) / arb(16)) * ((ARB_1 - u_iv) ** (arb(-11) / arb(2)) + (ARB_1 + u_iv) ** (arb(-11) / arb(2)))
    coef_u2 = arb(15) / arb(8) + (d4_max / arb(48)) * (s0 * s0)
    must_lt(arb(1) / arb(5), ARB_2 * bp_min_nh - (bp_min_nh * bp_min_nh + coef_u2) * s0, "B_elem linear kink near m=0")

    def chk_partA_kink(ca: Fraction, cb: Fraction, dep=0):
        c_iv = iv(ca, cb)
        lhs = (c_iv ** (arb(-3) / arb(2)) + (ARB_1 - c_iv) ** (arb(-3) / arb(2))) * (B_elem_pt(cb) ** 2)
        rhs = SQRT2 * (ARB_1 - (arb(1) / arb(5)) * (ARB_1 - ARB_2 * F2A(ca)))
        if lhs < rhs:
            return
        if dep >= 14:
            raise AssertionError(f"B_elem linear kink failed on [{ca}, {cb}]: {lhs} vs {rhs}")
        cm = (ca + cb) / 2
        chk_partA_kink(ca, cm, dep + 1)
        chk_partA_kink(cm, cb, dep + 1)

    chk_partA_kink(Fraction(1, 4), Fraction(495, 1000))

    print(
        f"  [PASS] Part A: Elementary B_elem(c) (`sqrt` & `ln` ONLY!) certified on ALL [0, 1]^2\n"
        f"                 (small-b + corner + diag={diag_leaves} + 2d={leaves_2d} arb leaves) + B_elem^2<=c(1-c) + kink (1-m/5) in {time.time() - t0:.2f}s\n"
    )


# ==============================================================================
# 2. Core Tsallis & 4-Term Pure Algebraic Antiderivative F_alg(2p - 1)
# ==============================================================================
W1_ALG_F = Fraction(1323, 10000)
W2_ALG_F = Fraction(-3845, 10000)
W3_ALG_F = Fraction(303, 50000)
W1_ALG = F2A(W1_ALG_F)
W2_ALG = F2A(W2_ALG_F)
W3_ALG = F2A(W3_ALG_F)


def F_alg_of_p_pt(pf: Fraction) -> arb:
    """
    Pure elementary algebraic antiderivative at p in [0, 1] (t = 2p - 1 in [-1, 1]):
        F_alg(2p - 1) = 2*(p^(1/4) - (1-p)^(1/4)) + w1*(p^(7/4) - (1-p)^(7/4)) + w2*(2p-1) + w3*(2p-1)^3.
    """
    w1, w2, w3 = F2A(W1_ALG_F), F2A(W2_ALG_F), F2A(W3_ALG_F)
    p = F2A(pf)
    q = ARB_1 - p
    t = ARB_2 * p - ARB_1
    p14 = ARB_0 if pf.numerator == 0 else p.sqrt().sqrt()
    q14 = ARB_0 if pf.numerator == pf.denominator else q.sqrt().sqrt()
    p74 = p * (p14 * p14 * p14)
    q74 = q * (q14 * q14 * q14)
    return ARB_2 * (p14 - q14) + w1 * (p74 - q74) + w2 * t + w3 * (t * t * t)


def certify_F_alg_derivative_bound():
    """
    Certify 0 < F_alg'(t) < sqrt(phi'(t)) for ALL t in (-1, 1) in pure 1D `flint.arb`!
    By symmetry F_alg(-t) = -F_alg(t), WLOG p = (1+t)/2 in (0, 1/2], i.e. u = p^(1/4) in (0, 17/20].
    Multiplying 0 < F_alg'(2u^4 - 1) < sqrt(phi'(2u^4 - 1)) by 4*u^3 > 0 removes the u = 0 singularity:
        0 < 1 + u^3 * br(u) < sqrt(1 + u^6 * (1 - u^4)^(-3/2))   for all u in (0, 17/20],
    with br(0) = 1 + (7/2)*w1 + 4*(w2 + 3*w3) < 0 handling u -> 0^+ analytically!
    """
    leaves = 0

    def chk(ua: Fraction, ub: Fraction, dep=0):
        nonlocal leaves
        u = iv(ua, ub)
        u2 = u * u
        u3 = u2 * u
        u4 = u2 * u2
        om4 = ARB_1 - u4
        t = ARB_2 * u4 - ARB_1
        br = (om4 ** (arb(-3) / arb(4))) + (arb(7) / arb(2)) * W1_ALG * (u3 + (om4 ** (arb(3) / arb(4)))) + arb(4) * (W2_ALG + arb(3) * W3_ALG * (t * t))
        lhs = ARB_1 + u3 * br
        if br < 0 and lhs > 0:
            leaves += 1
            return
        rhs = (ARB_1 + (u3 * u3) * (om4 ** (arb(-3) / arb(2)))).sqrt()
        if lhs > 0 and (rhs - lhs) > 0:
            leaves += 1
            return
        if dep >= 16:
            raise AssertionError(f"F_alg derivative bound failed on u=[{ua},{ub}]: rhs-lhs={rhs-lhs}")
        um = (ua + ub) / 2
        chk(ua, um, dep + 1)
        chk(um, ub, dep + 1)

    must_pos(F2A(Fraction(17, 20)) ** 4 - ARB_HALF, "(17/20)^4 > 1/2")
    chk(Fraction(0, 1), Fraction(17, 20))
    return leaves


def s1_pt(p: arb) -> arb:
    return p.sqrt() + (ARB_1 - p).sqrt() - ARB_1


def D2_arb(t: arb) -> arb:
    return (ARB_1 + t).sqrt() + (ARB_1 - t).sqrt()


def D2_prime_abs_arb(t: arb) -> arb:
    return ARB_HALF * ((ARB_1 - t).rsqrt() - (ARB_1 + t).rsqrt())


def D2_dd_abs_arb(t: arb) -> arb:
    return (arb(1) / arb(4)) * ((ARB_1 - t) ** (arb(-3) / arb(2)) + (ARB_1 + t) ** (arb(-3) / arb(2)))


def D_signed_arb(t: arb) -> arb:
    return ((ARB_1 + t) * ARB_HALF).sqrt() + ((ARB_1 - t) * ARB_HALF).sqrt()


def phi_signed_arb(t: arb) -> arb:
    return (arb(1) / arb(4)) * (((ARB_1 - t) * ARB_HALF).rsqrt() - ((ARB_1 + t) * ARB_HALF).rsqrt())


def phi_prime_signed_arb(t: arb) -> arb:
    return (arb(1) / arb(16)) * (((ARB_1 - t) * ARB_HALF) ** (arb(-3) / arb(2)) + ((ARB_1 + t) * ARB_HALF) ** (arb(-3) / arb(2)))


def phi_derivs(t: arb):
    u = (ARB_1 - t) * ARB_HALF
    v = (ARB_1 + t) * ARB_HALF
    p1 = (arb(1) / arb(16)) * (u ** (arb(-3) / arb(2)) + v ** (arb(-3) / arb(2)))
    p2 = (arb(3) / arb(64)) * (u ** (arb(-5) / arb(2)) - v ** (arb(-5) / arb(2)))
    p3 = (arb(15) / arb(256)) * (u ** (arb(-7) / arb(2)) + v ** (arb(-7) / arb(2)))
    p4 = (arb(105) / arb(1024)) * (u ** (arb(-9) / arb(2)) - v ** (arb(-9) / arb(2)))
    return p1, p2, p3, p4


def b_derivs_arb(z: arb):
    """Exact algebraic b(z) = sqrt(phi'(z)) and its derivatives b', b'', b''' on (-1, 1)."""
    p1, p2, p3, p4 = phi_derivs(z)
    b = p1.sqrt()
    inv_b = ARB_1 / b
    bp = ARB_HALF * p2 * inv_b
    bpp = ARB_HALF * p3 * inv_b - (arb(1) / arb(4)) * (p2 * p2) * (inv_b**3)
    b3 = ARB_HALF * p4 * inv_b - (arb(3) / arb(4)) * p2 * p3 * (inv_b**3) + (arb(3) / arb(8)) * (p2**3) * (inv_b**5)
    return b, bp, bpp, b3


def v_drop_arb(rho: arb) -> arb:
    return SQRT2 - D_signed_arb(rho)


def K_flow_arb(rho: arb) -> arb:
    return rho * phi_signed_arb(rho)


# ==============================================================================
# PART D: Central Bias m in (0, 1/2] on ALL rho in (0, 1/2]
# ==============================================================================
DEG6_3_BANK = [
    (Fraction(33, 100), Fraction(33350, 100000), Fraction(81552, 100000), Fraction(-13635, 100000), Fraction(993, 100000)),
    (Fraction(60, 100), Fraction(60050, 100000), Fraction(46870, 100000), Fraction(-3310, 100000), Fraction(120, 100000)),
    (Fraction(90, 100), Fraction(90060, 100000), Fraction(26620, 100000), Fraction(370, 100000), Fraction(0, 1)),
]

SMALLM_7_CELLS = [
    (Fraction(1, 20), Fraction(1, 10), Fraction(31, 100), Fraction(59, 200)),
    (Fraction(1, 10), Fraction(9, 40), Fraction(33, 100), Fraction(29, 100)),
    (Fraction(9, 40), Fraction(7, 20), Fraction(197, 500), Fraction(1, 4)),
    (Fraction(7, 20), Fraction(71, 160), Fraction(227, 500), Fraction(41, 200)),
    (Fraction(71, 160), Fraction(151, 320), Fraction(49, 100), Fraction(9, 50)),
    (Fraction(151, 320), Fraction(311, 640), Fraction(64, 125), Fraction(33, 200)),
    (Fraction(311, 640), Fraction(1, 2), Fraction(267, 500), Fraction(3, 20)),
]


def certify_stage_d2_convexity_ultra():
    """
    Ultra-clean zero-integral proof of Psi_{s1}(z; m) >= 0 on ALL [0, 1/2] x (-1, 1) via Psi''(z; m) >= 0:
      1. Parity z -> -z reduces z in (-1, 1) to z in [0, 1) since Psi''(-|z|; m) - Psi''(|z|; m) = 4 m b(m) b'(|z|) >= 0.
      2. (m, z) in [0, 1/2]^2: concavity of b(z)^(-5/2) gives 5 Psi''/b(m)^2 >= (s-1)^2 (4s^5+8s^4+12s^3+s^2-10s-5) >= 0 (s > 7/8).
      3. z in [1/2, 3/5]: concavity of b(z)^(-2) gives Psi''/b(m)^2 >= (t - 1)^3 >= 0 (t >= 1).
      4. z in [3/5, 63/64]: d/dz Psi'' > 0 certified in 1D arb; z in [63/64, 1): Reverse-Minkowski concavity of b(z)^(-4/3)!
    """
    leaves_1d = 0

    def chk_r52(ra: Fraction, rb: Fraction, dep=0):
        nonlocal leaves_1d
        r = iv(ra, rb)
        r2 = r * r
        r3 = r2 * r
        r5 = r3 * r2
        r7 = r5 * r2
        r10 = r5 * r5
        if (arb(20) * r7 + arb(54) * r5 + arb(20) * r3 - arb(7) * r10 - arb(7)) > 0:
            leaves_1d += 1
            return
        if dep >= 10:
            raise AssertionError(f"r52 failed on [{ra},{rb}]")
        rm = (ra + rb) / 2
        chk_r52(ra, rm, dep + 1)
        chk_r52(rm, rb, dep + 1)

    must_pos(arb(1) / arb(3) - F2A(Fraction(57, 100)) ** 2, "(57/100)^2 < 1/3")
    chk_r52(Fraction(57, 100), Fraction(1, 1))

    b0, _, _, _ = b_derivs_arb(ARB_0)
    b_half, bp_half, _, _ = b_derivs_arb(ARB_HALF)
    must_pos(b0 / b_half - F2A(Fraction(49, 64)), "b(0)/b(1/2) > 49/64")
    s0 = F2A(Fraction(7, 8))
    must_pos(arb(4) * (s0**5) + arb(8) * (s0**4) + arb(12) * (s0**3) + (s0**2) - arb(10) * s0 - arb(5), "Q_{5/2}(7/8) > 0")
    must_pos(arb(5) - arb(3) * bp_half / (b_half * b_half), "3 b'(1/2)/b(1/2)^2 < 5")

    def chk_outer_1d(za: Fraction, zb: Fraction, dep=0):
        nonlocal leaves_1d
        z = iv(za, zb)
        b, bp, bpp, _ = b_derivs_arb(z)
        if (bpp - arb(5) * b * bp) > 0 and ((z - ARB_HALF) * bpp - arb(3) * (b / b_half - ARB_1) * bp) > 0:
            leaves_1d += 1
            return
        if dep >= 12:
            raise AssertionError(f"outer 1D failed on [{za},{zb}]")
        zm = (za + zb) / 2
        chk_outer_1d(za, zm, dep + 1)
        chk_outer_1d(zm, zb, dep + 1)

    chk_outer_1d(Fraction(3, 5), Fraction(63, 64))
    b_tail, _, _, _ = b_derivs_arb(F2A(Fraction(63, 64)))
    must_pos(b_tail - arb(8) * b_half, "b(63/64) > 8*b(1/2)")
    return leaves_1d


def certify_phi_rho_2term(rho_lo_f: Fraction, rho_hi_f: Fraction, c2_f: Fraction, c10_f: Fraction):
    assert Fraction(0, 1) <= rho_lo_f <= rho_hi_f < Fraction(1, 1)
    assert c2_f >= 0 and c10_f >= 0
    c2, c10 = F2A(c2_f), F2A(c10_f)

    def chk_curv(ra: Fraction, rb: Fraction, du: Fraction, dep=0) -> bool:
        r_iv = iv(ra, rb)
        u_box = iv(0, du)
        t1 = r_iv + (ARB_1 - r_iv) * u_box
        t2 = r_iv - (ARB_1 + r_iv) * u_box
        neg_half_dd = (arb(1) / arb(4)) * (((ARB_1 - r_iv) ** 2) * D2_dd_abs_arb(t1) + ((ARB_1 + r_iv) ** 2) * D2_dd_abs_arb(t2))
        if neg_half_dd < c2:
            return True
        if dep >= 10:
            return False
        rm = (ra + rb) / 2
        return chk_curv(ra, rm, du, dep + 1) and chk_curv(rm, rb, du, dep + 1)

    delta_u = None
    for cand in [Fraction(1, 5), Fraction(1, 10), Fraction(1, 20), Fraction(1, 50), Fraction(1, 100), Fraction(1, 200)]:
        if chk_curv(rho_lo_f, rho_hi_f, cand):
            delta_u = cand
            break
    assert delta_u is not None, f"c2={c2_f} failed local curvature on [{rho_lo_f}, {rho_hi_f}]"

    def check_box(ra: Fraction, rb: Fraction, ua: Fraction, ub: Fraction, depth: int = 0):
        r, u = iv(ra, rb), iv(ua, ub)
        t1_lo = F2A(ra) + (ARB_1 - F2A(rb)) * F2A(ua)
        t1_hi = (F2A(rb) + (ARB_1 - F2A(ra)) * F2A(ub)).min(ARB_1)
        t2_lo = (F2A(ra) - (ARB_1 + F2A(rb)) * F2A(ub)).max(arb(-1))
        t2_hi = F2A(rb) - (ARB_1 + F2A(ra)) * F2A(ua)

        def D2_enc(a, b):
            if b <= 0:
                return D2_arb(a).union(D2_arb(b))
            if a >= 0:
                return D2_arb(b).union(D2_arb(a))
            return D2_arb(a).union(D2_arb(b)).union(ARB_2)

        phi_enc = ARB_HALF * (D2_enc(t1_lo, t1_hi) + D2_enc(t2_lo, t2_hi)) - D2_arb(r)
        val = phi_enc - (r * D2_prime_abs_arb(r)) * u + c2 * (u**2) + c10 * (u**10)
        if val > 0:
            return
        if ub < 1:
            rm, um = F2A((ra + rb) / 2), F2A((ua + ub) / 2)
            rad_r, rad_u = F2A((rb - ra) / 2), F2A((ub - ua) / 2)
            f_mid = (
                ARB_HALF * (D2_arb(rm + (ARB_1 - rm) * um) + D2_arb(rm - (ARB_1 + rm) * um))
                - D2_arb(rm)
                - (rm * D2_prime_abs_arb(rm)) * um
                + c2 * (um**2)
                + c10 * (um**10)
            )
            if f_mid > 0:
                t1_iv = r + (ARB_1 - r) * u
                t2_iv = r - (ARB_1 + r) * u

                def D2_p(t):
                    return ARB_HALF * ((ARB_1 + t).rsqrt() - (ARB_1 - t).rsqrt())

                d1, d2 = D2_p(t1_iv), D2_p(t2_iv)
                df_du = ARB_HALF * ((ARB_1 - r) * d1 - (ARB_1 + r) * d2) - r * D2_prime_abs_arb(r) + ARB_2 * c2 * u + arb(10) * c10 * (u**9)
                df_dr = ARB_HALF * ((ARB_1 - u) * d1 + (ARB_1 - u) * d2) + D2_prime_abs_arb(r) - (D2_prime_abs_arb(r) + r * D2_dd_abs_arb(r)) * u
                if (f_mid - abs(df_dr) * rad_r - abs(df_du) * rad_u) > 0:
                    return
        if depth >= 16:
            raise AssertionError(f"phi_rho 2-term failed on r=[{ra},{rb}], u=[{ua},{ub}]: {val}")
        if (ub - ua) >= (rb - ra):
            um = (ua + ub) / 2
            check_box(ra, rb, ua, um, depth + 1)
            check_box(ra, rb, um, ub, depth + 1)
        else:
            rm = (ra + rb) / 2
            check_box(ra, rm, ua, ub, depth + 1)
            check_box(rm, rb, ua, ub, depth + 1)

    check_box(rho_lo_f, rho_hi_f, delta_u, Fraction(1, 1))


def certify_part_D():
    t0 = time.time()
    ctx.prec = 64

    # Stage D1: 3 Rademacher majorant polynomials on [0, inf)
    bank_arb = []
    Z_TAIL = arb(10)
    for idx, (sf, f0, f2, f4, f6) in enumerate(DEG6_3_BANK):
        s, c0, c2, c4, c6 = F2A(sf), F2A(f0), F2A(f2), F2A(f4), F2A(f6)
        assert c6 >= 0 and c0 > 0 and c2 > 0
        must_pos(c6 * (Z_TAIL**2) + c4 if c6 > 0 else c4, f"P_{idx} tail")
        must_pos(c2 * Z_TAIL - ARB_1, f"P_{idx} c2*10-1")
        must_pos(Z_TAIL - s, f"P_{idx} 10>s")

        def chk_p(af: Fraction, bf: Fraction, dep=0):
            if af < sf < bf:
                chk_p(af, sf, dep + 1)
                chk_p(sf, bf, dep + 1)
                return
            z = iv(af, bf)
            zm, rad = F2A((af + bf) / 2), F2A((bf - af) / 2)
            pm = c0 + c2 * (zm**2) + c4 * (zm**4) + c6 * (zm**6)
            dp = ARB_2 * c2 * z + arb(4) * c4 * (z**3) + arb(6) * c6 * (z**5)
            diff = ((pm - s) - abs(dp) * rad) if bf <= sf else ((pm - zm) - abs(dp - ARB_1) * rad)
            if diff > 0:
                return
            if dep >= 18:
                raise AssertionError(f"P_{idx} failed on [{af}, {bf}]")
            mid = (af + bf) / 2
            chk_p(af, mid, dep + 1)
            chk_p(mid, bf, dep + 1)

        chk_p(Fraction(0, 1), Fraction(10, 1))
        bank_arb.append((s, c0 + c2 + arb(3) * c4 + arb(15) * c6, arb(-2) * c4 - arb(30) * c6, arb(16) * c6))
    print(f"  [PASS] Stage D1: {len(bank_arb)} Rademacher majorant polynomials certified on [0, inf)")

    # Stage D2: Ultra-clean algebraic convexity Psi_{s1}''(z; m) >= 0 on ALL [0, 1/2] x (-1, 1) (ZERO integrals!)
    t_d2 = time.time()
    d2_leaves = certify_stage_d2_convexity_ultra()
    print(f"  [PASS] Stage D2: Global nonnegativity Psi_{{s1}}(z; m) >= 0 certified via pure convexity ({d2_leaves} 1D leaves, ZERO integrals!) in {time.time()-t_d2:.4f}s")

    # Stage D3: Analytic Bottom Strip rho in (0, 1/20], m in [0, 1/2] using B_elem!
    certify_phi_rho_2term(Fraction(0, 1), Fraction(1, 20), Fraction(3, 5), Fraction(0, 1))
    r_bot = iv(0, Fraction(1, 20))
    _, _, p3_r, p4_r = phi_derivs(r_bot)
    must_pos(-p3_r - r_bot * p4_r + arb(24) * (arb(38) / arb(100)) * (SQRT2 / arb(8)), "D3 3v-K")
    a2_half = phi_prime_signed_arb(ARB_HALF)
    must_lt(a2_half / ARB_2, arb(45) / arb(100), "D3 a_m^2/2 < 0.45 on [0, 1/2]")
    _, _, p3_ms, _ = phi_derivs(iv(0, Fraction(1, 100)))
    must_lt(p3_ms / ARB_2, (SQRT2 / arb(4)) * ARB_2, "D3 small m a_m^2")
    # Subcase A (4*rho^2 <= m <= 1/2): Part A kink 2*a_m^2*B_elem((1-m)/2)^2 <= (sqrt(2)/8)*(1 - m/5)
    extra_rho4 = (arb(45) / arb(100)) * arb(8) / SQRT2 * (arb(1) / arb(20)) ** 2
    must_lt(arb(38) / arb(100) + extra_rho4, arb(4) / arb(5), "D3 Subcase A")
    # Subcase B (0 <= m <= 4*rho^2, alpha >= 0.60*rho^2):
    #   (i) alpha in (0, 1/50]: on x in (0, 1/100], L >= ln(50) => V(L) >= 7 => B_elem'(x) > sqrt(7) - 1/sqrt(7) > 2
    #       while -B_elem*B_elem'' < 1 + 1/7 < 4, so d^2/dx^2 [B_elem(x)^2] = 2*(B_elem'^2 + B_elem*B_elem'') > 0!
    #       By convexity of B_elem(x)^2 on [0, 1/100] with B_elem(0)^2 = 0, B_elem(alpha/2)^2 <= (B_elem(1/100)^2 / (1/100)) * (alpha/2)!
    x0_f = Fraction(1, 100)
    L_x0 = (ARB_1 / (ARB_2 * F2A(x0_f))).log()
    V_x0 = ARB_1 + ARB_2 * L_x0 - GAM_A * (ARB_1 + DEL_A * L_x0).log()
    must_pos(V_x0 - arb(7), "D3 V(ln 50) > 7 => B_elem(x)^2 strictly convex on [0, 1/100]")
    C_lin_half = (B_elem_pt(x0_f) ** 2) / (ARB_2 * F2A(x0_f))
    must_lt(F2A(Fraction(1, 50)) + arb(4) * C_lin_half, ARB_HALF, "D3 Subcase B small alpha <= 1 - 1.5*alpha")

    def chk_al_mid(aa: Fraction, ab: Fraction, dep=0):
        if ((ARB_1 - F2A(aa)) ** 2 + arb(4) * (B_elem_pt(ab / 2) ** 2)) < arb(99) / arb(100):
            return
        if dep >= 12:
            raise AssertionError(f"D3 mid alpha failed on [{aa},{ab}]")
        am = (aa + ab) / 2
        chk_al_mid(aa, am, dep + 1)
        chk_al_mid(am, ab, dep + 1)

    chk_al_mid(Fraction(1, 50), Fraction(9, 20))
    _, B0_0, B4_0, B6_0 = bank_arb[0]
    g2_0 = (arb(11) / arb(20)) ** 2 / (arb(9) / arb(10))
    must_lt(B0_0 + (B4_0 + B6_0 * g2_0).max(ARB_0) * g2_0, (arb(9) / arb(10)).sqrt(), "D3 Subcase B large alpha")
    must_lt(arb(99) / arb(100), ARB_1 - (arb(9) / arb(10)) * (arb(1) / arb(20)) ** 2, "D3 0.99")
    must_lt(arb(38) / arb(100), arb(9) / arb(10) - arb(33) * (arb(1) / arb(20)) ** 2, "D3 Subcase B margin")
    # Subcase C (0 <= m <= alpha <= 0.60*rho^2):
    x_max = (arb(3) / arb(5)) * (arb(1) / arb(20)) ** 2
    fac = ((arb(10) / arb(3)) * x_max * (-x_max.log())).exp()
    must_lt((arb(9) / arb(25)) * fac, ARB_HALF, "D3 Subcase C")
    print("  [PASS] Stage D3: Analytic bottom strip rho in (0, 1/20], m in [0, 1/2] certified with B_elem")

    # Stage D4: Continuous cover of [1/20, 1/2] x [0, 1/2] across ONLY 7 contiguous rho-cells!
    t_d4 = time.time()
    assert SMALLM_7_CELLS[0][0] == Fraction(1, 20) and SMALLM_7_CELLS[-1][1] == Fraction(1, 2)
    for i in range(len(SMALLM_7_CELLS)):
        assert SMALLM_7_CELLS[i][0] < SMALLM_7_CELLS[i][1]
        if i > 0:
            assert SMALLM_7_CELLS[i - 1][1] == SMALLM_7_CELLS[i][0]

    tot_leaves = 0
    for rl_f, rh_f, c2_f, c10_f in SMALLM_7_CELLS:
        certify_phi_rho_2term(rl_f, rh_f, c2_f, c10_f)
        r_lo, r_hi = F2A(rl_f), F2A(rh_f)
        c2, c10 = F2A(c2_f), F2A(c10_f)
        Q1_lb = (arb(3) * v_drop_arb(r_hi) - K_flow_arb(r_hi)) / (r_hi**2)
        slope_lo = r_lo * D2_prime_abs_arb(r_lo)

        def E_U2_ub(ph_f: Fraction) -> arb:
            if ph_f == 0:
                return ARB_0
            ph = F2A(ph_f)
            bb = ph ** (ARB_2 / (ARB_1 + r_hi**2))
            if ph_f <= Fraction(1, 2):
                w1 = B_elem_pt(ph_f) ** 2
                pars = (ph**2) + (r_hi**4) * ph * (ARB_1 - ph) + (r_hi**2) * (ARB_1 - r_hi**2) * w1
                return bb.min(pars)
            return bb

        def nd_pos_zero(ph: arb) -> bool:
            if ph <= 0:
                return True
            e2 = ph ** ((ARB_1 - r_hi**2) / (ARB_1 + r_hi**2))
            e10 = ph ** ((arb(9) * (ARB_1 - r_hi**2)) / (ARB_1 + arb(9) * r_hi**2))
            return bool((slope_lo - c2 * e2 - c10 * e10) > 0)

        def nd_lb(pl_f: Fraction, ph_f: Fraction) -> arb:
            if ph_f == 0:
                return ARB_0
            ph = F2A(ph_f)
            return slope_lo * F2A(pl_f) - c2 * E_U2_ub(ph_f) - c10 * (ph ** (arb(10) / (ARB_1 + arb(9) * r_hi**2)))

        def cover_ma(ml_f: Fraction, mh_f: Fraction, al_f: Fraction, ah_f: Fraction, dep=0):
            nonlocal tot_leaves
            if ah_f < ml_f:
                return
            if al_f < ml_f:
                al_f = ml_f
            ml, mh, al = F2A(ml_f), F2A(mh_f), F2A(al_f)
            a2_h = phi_prime_signed_arb(mh)
            num_W1 = Q1_lb / (ARB_HALF * a2_h) - (r_hi**4) * (ARB_1 - ml**2)
            must_pos(num_W1, f"W1_crit num > 0 on [{rl_f},{rh_f}]")
            w_crit = num_W1 / (ARB_1 - r_lo**4)

            if arb(4) * (B_elem_pt((Fraction(1, 1) - ml_f) / 2) ** 2) < w_crit:
                tot_leaves += 1
                return
            af_hi = ARB_1 - al
            g2 = ((af_hi**2) / w_crit).min(ARB_1)
            sqW = w_crit.sqrt()
            if any((B0 + (B4 + B6 * g2).max(ARB_0) * g2 - ml * s) < sqW for (s, B0, B4, B6) in bank_arb):
                tot_leaves += 1
                return
            pp_lo_f, pp_hi_f = (al_f + ml_f) / 2, min(Fraction(1, 1), (ah_f + mh_f) / 2)
            pm_lo_f, pm_hi_f = max(Fraction(0, 1), (al_f - mh_f) / 2), max(Fraction(0, 1), (ah_f - ml_f) / 2)
            b_pp = ARB_0 if pp_hi_f == 0 else B_elem_iv_max(pp_lo_f, pp_hi_f)
            b_pm = ARB_0 if pm_hi_f == 0 else B_elem_iv_max(pm_lo_f, pm_hi_f)
            if ((af_hi**2) + (b_pp + b_pm) ** 2) < w_crit:
                tot_leaves += 1
                return
            if pp_hi_f > 0 and nd_pos_zero(F2A(pp_hi_f)):
                tot_leaves += 1
                return
            lb_p = nd_lb(pp_lo_f, pp_hi_f)
            lb_m = ARB_0 if (pm_hi_f == 0 or (pm_lo_f == 0 and nd_pos_zero(F2A(pm_hi_f)))) else nd_lb(pm_lo_f, pm_hi_f)
            if (lb_p + lb_m + (ARB_2 - D2_arb(ml))) > 0:
                tot_leaves += 1
                return
            if dep >= 18:
                raise AssertionError(f"Part D4 failed on r=[{rl_f},{rh_f}], m=[{ml_f},{mh_f}], al=[{al_f},{ah_f}]")
            if (ah_f - al_f) >= (mh_f - ml_f):
                am_f = (al_f + ah_f) / 2
                cover_ma(ml_f, mh_f, al_f, am_f, dep + 1)
                cover_ma(ml_f, mh_f, am_f, ah_f, dep + 1)
            else:
                mm_f = (ml_f + mh_f) / 2
                cover_ma(ml_f, mm_f, al_f, ah_f, dep + 1)
                cover_ma(mm_f, mh_f, al_f, ah_f, dep + 1)

        cover_ma(Fraction(0, 1), Fraction(1, 2), Fraction(0, 1), Fraction(1, 1))
    print(f"  [PASS] Stage D4: All 7 contiguous rho-cells on [1/20, 1/2] x [0, 1/2] certified ({tot_leaves} arb leaves) in {time.time()-t_d4:.2f}s (Part D total {time.time()-t0:.2f}s)\n")


# ==============================================================================
# PART E: Large Imbalance m in [1/2, 1) (c in (0, 1/4]) on ALL rho in (0, 493/1000]
# ==============================================================================
RHC_QS_F = [Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)]
FHC_QS_F = [Fraction(2, 1), Fraction(3, 1), Fraction(4, 1)]
RHC_QS_A = [F2A(q) for q in RHC_QS_F]
FHC_QS_A = [F2A(q) for q in FHC_QS_F]


def certify_stage_e2_closed_form():
    """
    Zero-integral, zero-slice-table certification of Stage E2 across ALL rho in (0, 1/8], c in [23/500, 1/4]
    (m in [1/2, 227/250]) using ONE closed-form analytic function:
        C_4(m) := (11/250) * (m^2 - 6/25) / (1 - m)^(7/2).
    """
    t0 = time.time()
    k_c4 = F2A(Fraction(11, 250))
    m0_sq = F2A(Fraction(6, 25))

    # 1. Reverse-Minkowski boundary tail check on |z| in [1023/1024, 1) for all m in [1/2, 227/250]:
    b_m_max, _, _, _ = b_derivs_arb(F2A(Fraction(227, 250)))
    b_tail_lb = (arb(1) / arb(4)) * (F2A(Fraction(1, 2048)) ** (arb(-3) / arb(4)))
    must_pos(b_tail_lb - arb(8) * b_m_max, "E2 Reverse-Minkowski tail t >= 8")

    # 2. Pure algebraic convexity d^2/dz^2 [Psi_{s1}(z; m) + C_4(m)*(z - m)^4] >= 0 on [1/2, 227/250] x [-1023/1024, 1023/1024]:
    conv_leaves = 0

    def chk_conv(ma: Fraction, mb: Fraction, za: Fraction, zb: Fraction, dep=0):
        nonlocal conv_leaves
        m_iv, z_iv = iv(ma, mb), iv(za, zb)
        bm, bmp, _, _ = b_derivs_arb(m_iv)
        bz, bzp, bz2, bz3 = b_derivs_arb(z_iv)
        # C_4(m) is strictly increasing on [1/2, 227/250], so C_4(ma) is an exact lower bound on [ma, mb]!
        ma_a = F2A(ma)
        c4_lo = k_c4 * (ma_a * ma_a - m0_sq) * ((ARB_1 - ma_a) ** (arb(-7) / arb(2)))

        if abs((za + zb) / 2 - (ma + mb) / 2) <= Fraction(1, 16) and (zb - za) <= Fraction(1, 8) and (mb - ma) <= Fraction(1, 8):
            zh = iv(min(ma, za), max(mb, zb))
            bh, bhp, bhpp, bh3 = b_derivs_arb(zh)
            g2_iv = arb(8) * bm * bhpp + ARB_2 * bm * (zh - m_iv) * bh3 - arb(6) * (bhp * bhp + bh * bhpp) + arb(24) * c4_lo
            if g2_iv > 0:
                conv_leaves += 1
                return

        mm_f, zm_f = (ma + mb) / 2, (za + zb) / 2
        rm_a, rz_a = F2A((mb - ma) / 2), F2A((zb - za) / 2)
        bm0, _, _, _ = b_derivs_arb(F2A(mm_f))
        bz0, bzp0, _, _ = b_derivs_arb(F2A(zm_f))
        dzm0 = F2A(zm_f - mm_f)
        g_mid = arb(4) * bm0 * bz0 + ARB_2 * bm0 * dzm0 * bzp0 - bm0 * bm0 - arb(3) * (bz0 * bz0) + arb(12) * c4_lo * (dzm0 * dzm0)
        if g_mid > 0:
            dzm = z_iv - m_iv
            dg_dz = arb(6) * bzp * (bm - bz) + ARB_2 * bm * dzm * bz2 + arb(24) * c4_lo * dzm
            dg_dm = bmp * (arb(4) * bz + ARB_2 * dzm * bzp - ARB_2 * bm) - ARB_2 * bm * bzp - arb(24) * c4_lo * dzm
            if (g_mid - abs(dg_dz) * rz_a - abs(dg_dm) * rm_a) > 0:
                conv_leaves += 1
                return

        if dep >= 18:
            raise AssertionError(f"E2 convexity failed on m=[{float(ma):.4f},{float(mb):.4f}], z=[{float(za):.4f},{float(zb):.4f}]")
        if (zb - za) >= (mb - ma):
            zm = (za + zb) / 2
            chk_conv(ma, mb, za, zm, dep + 1)
            chk_conv(ma, mb, zm, zb, dep + 1)
        else:
            mm = (ma + mb) / 2
            chk_conv(ma, mm, za, zb, dep + 1)
            chk_conv(mm, mb, za, zb, dep + 1)

    z_knots = [Fraction(-1023, 1024), Fraction(-31, 32), Fraction(-7, 8)] + [Fraction(k, 16) for k in range(-12, 13)] + [Fraction(7, 8), Fraction(31, 32), Fraction(1023, 1024)]
    for km in range(8):
        ma = Fraction(1, 2) + km * (Fraction(227, 250) - Fraction(1, 2)) / 8
        mb = Fraction(1, 2) + (km + 1) * (Fraction(227, 250) - Fraction(1, 2)) / 8
        for za_k, zb_k in zip(z_knots[:-1], z_knots[1:]):
            chk_conv(ma, mb, za_k, zb_k)

    # 3. 1D energy contradiction across ALL rho in (0, 1/8], m in [1/2, 227/250] using B_elem(c)!
    rb = F2A(Fraction(1, 8))
    Q1_top = (arb(3) * v_drop_arb(rb) - K_flow_arb(rb)) / (rb * rb)
    en_leaves = 0

    def chk_en(ma: Fraction, mb: Fraction, dep=0):
        nonlocal en_leaves
        cb_f = (Fraction(1, 1) - ma) / 2
        W1_hi = B_elem_pt(cb_f) ** 2
        mb_a = F2A(mb)
        a2_hi = phi_prime_signed_arb(mb_a)
        om2_hi = ARB_1 - F2A(ma) ** 2
        cb_a = F2A(cb_f)
        vt_hi = cb_a * (ARB_1 - cb_a)
        c4_hi = k_c4 * (mb_a * mb_a - m0_sq) * ((ARB_1 - mb_a) ** (arb(-7) / arb(2)))
        marg = Q1_top - ARB_HALF * a2_hi * (arb(4) * W1_hi + (rb**4) * om2_hi) - arb(16) * c4_hi * (rb * rb) * ((arb(3) * W1_hi + arb(9) * (rb * rb) * vt_hi) ** 2)
        if marg > 0:
            en_leaves += 1
            return
        if dep >= 14:
            raise AssertionError(f"E2 1D energy failed on m=[{ma},{mb}]: {marg}")
        mm = (ma + mb) / 2
        chk_en(ma, mm, dep + 1)
        chk_en(mm, mb, dep + 1)

    chk_en(Fraction(1, 2), Fraction(227, 250))
    return conv_leaves, en_leaves, time.time() - t0


# ==============================================================================
# Stage E3: Zero-`acb.integral` 2D Even-Odd Pair Dual Certifier with F_alg & B_elem
# ==============================================================================
P_PT_CACHE = {}


def get_p_pt_data(pf: Fraction):
    key = (pf.numerator, pf.denominator)
    d = P_PT_CACHE.get(key)
    if d is not None:
        return d
    p = F2A(pf)
    omp = ARB_1 - p
    s1v = s1_pt(p)
    Fv = F_alg_of_p_pt(pf)
    if pf.numerator == 0:
        p14 = p12 = p34 = p2 = p3 = p4 = ARB_0
    else:
        p12 = p.sqrt()
        p14 = p12.sqrt()
        p34 = p12 * p14
        p2 = p * p
        p3 = p2 * p
        p4 = p2 * p2
    if pf.numerator == pf.denominator:
        q14 = q12 = q34 = q2 = q3 = q4 = ARB_0
    else:
        q12 = omp.sqrt()
        q14 = q12.sqrt()
        q34 = q12 * q14
        q2 = omp * omp
        q3 = q2 * omp
        q4 = q2 * q2
    d = (p, s1v, Fv, (p14, q14, p12, q12, p34, q34), (p2, q2, p3, q3, p4, q4))
    P_PT_CACHE[key] = d
    return d


def eval_L_pt(pf: Fraction, qf: Fraction, r_lo_sq: arb, obj_spec, lam0: arb, lam1: arb, lam2: arb, nu_active) -> arb:
    dp, dq = get_p_pt_data(pf), get_p_pt_data(qf)
    p, q = dp[0], dq[0]
    P_avg, P_odd = (p + q) * ARB_HALF, (p - q) * ARB_HALF
    S_avg = (dp[1] + dq[1]) * ARB_HALF
    need_F = (obj_spec[0] in ("F_cap", "energy")) or any(i >= 17 for (i, _) in nu_active)
    if need_F:
        F_even, F_odd = (dp[2] + dq[2]) * ARB_HALF, (dp[2] - dq[2]) * ARB_HALF
    if obj_spec[0] == "infeas":
        val = S_avg - lam0 - lam1 * P_avg
    elif obj_spec[0] == "F_cap":
        val = obj_spec[1] * F_even - lam0 - lam1 * P_avg - lam2 * S_avg
    else:
        ma, mb, go, bo, alpha = obj_spec[1]
        val = ARB_2 * (F_even - ma) * (F_even - mb) + go * (F_odd * F_odd) - lam0 - lam1 * P_avg - lam2 * S_avg
        if bo != 0:
            diff_o = F_odd - alpha * P_odd
            val = val - bo * (diff_o * diff_o)
    P_avg_sq, P_odd_sq = P_avg * P_avg, P_odd * P_odd
    for idx, w in nu_active:
        if idx == 0:
            phi_v = P_odd_sq
        elif idx == 1:
            phi_v = P_avg_sq + P_odd_sq
        elif idx == 2:
            phi_v = P_avg_sq
        elif idx == 3:
            phi_v = r_lo_sq * P_avg_sq + P_odd_sq
        elif idx == 4:
            phi_v = P_avg_sq - P_odd_sq
        elif idx <= 10:
            phi_v = -ARB_HALF * (dp[3][idx - 5] + dq[3][idx - 5])
        elif idx <= 16:
            phi_v = ARB_HALF * (dp[4][idx - 11] + dq[4][idx - 11])
        elif idx == 17:
            phi_v = F_even
        else:
            phi_v = -F_even
        val = val + w * phi_v
    return val


IV_GRAD_CACHE = {}


def get_coord_derivs(xa: Fraction, xb: Fraction, mode: int):
    key = (xa.numerator, xa.denominator, xb.numerator, xb.denominator, mode)
    res = IV_GRAD_CACHE.get(key)
    if res is not None:
        return res
    w1, w2, w3 = F2A(W1_ALG_F), F2A(W2_ALG_F), F2A(W3_ALG_F)
    da, db = get_p_pt_data(xa), get_p_pt_data(xb)
    same = xa == xb
    x_iv = da[0] if same else da[0].union(db[0])
    if mode == 0:
        dx = ARB_1
        omx = ARB_1 - x_iv
        t_iv = ARB_2 * x_iv - ARB_1
        dF = (
            ARB_HALF * (x_iv ** (arb(-3) / arb(4)) + omx ** (arb(-3) / arb(4)))
            + (arb(7) / arb(4)) * w1 * (x_iv ** (arb(3) / arb(4)) + omx ** (arb(3) / arb(4)))
            + ARB_2 * w2
            + arb(6) * w3 * (t_iv * t_iv)
        )
        ds1 = ARB_HALF * (x_iv.rsqrt() - omx.rsqrt())
        dr = (
            (arb(1) / arb(4)) * (x_iv ** (arb(-3) / arb(4))),
            -(arb(1) / arb(4)) * (omx ** (arb(-3) / arb(4))),
            ARB_HALF * x_iv.rsqrt(),
            -ARB_HALF * omx.rsqrt(),
            (arb(3) / arb(4)) * (x_iv ** (arb(-1) / arb(4))),
            -(arb(3) / arb(4)) * (omx ** (arb(-1) / arb(4))),
        )
        df = (ARB_2 * x_iv, -ARB_2 * omx, arb(3) * (x_iv * x_iv), -arb(3) * (omx * omx), arb(4) * (x_iv**3), -arb(4) * (omx**3))
    elif mode == 1:
        u = ARB_0.union(db[3][0]) if xa.numerator == 0 else (da[3][0] if same else da[3][0].union(db[3][0]))
        u2 = u * u
        u3 = u2 * u
        u4 = u2 * u2
        om4 = ARB_1 - u4
        t_iv = ARB_2 * u4 - ARB_1
        dx = arb(4) * u3
        dF = (
            ARB_2 * (ARB_1 + u3 * (om4 ** (arb(-3) / arb(4))))
            + arb(7) * w1 * u3 * (u3 + (om4 ** (arb(3) / arb(4))))
            + arb(4) * u3 * (ARB_2 * w2 + arb(6) * w3 * (t_iv * t_iv))
        )
        ds1 = ARB_2 * u - ARB_2 * u3 * om4.rsqrt()
        dr = (ARB_1, -u3 * (om4 ** (arb(-3) / arb(4))), ARB_2 * u, -ARB_2 * u3 * om4.rsqrt(), arb(3) * u2, -arb(3) * u3 * (om4 ** (arb(-1) / arb(4))))
        df = (arb(8) * u3 * u4, -arb(8) * u3 * om4, arb(12) * u3 * (u4 * u4), -arb(12) * u3 * (om4 * om4), arb(16) * u3 * (u4**3), -arb(16) * u3 * (om4**3))
    else:
        v = ARB_0.union(da[3][1]) if xb.numerator == xb.denominator else (da[3][1] if same else da[3][1].union(db[3][1]))
        v2 = v * v
        v3 = v2 * v
        v4 = v2 * v2
        om4 = ARB_1 - v4
        t_iv = ARB_1 - ARB_2 * v4
        dx = -arb(4) * v3
        dF = (
            -ARB_2 * (ARB_1 + v3 * (om4 ** (arb(-3) / arb(4))))
            - arb(7) * w1 * v3 * (v3 + (om4 ** (arb(3) / arb(4))))
            - arb(4) * v3 * (ARB_2 * w2 + arb(6) * w3 * (t_iv * t_iv))
        )
        ds1 = ARB_2 * v - ARB_2 * v3 * om4.rsqrt()
        dr = (-v3 * (om4 ** (arb(-3) / arb(4))), ARB_1, -ARB_2 * v3 * om4.rsqrt(), ARB_2 * v, -arb(3) * v3 * (om4 ** (arb(-1) / arb(4))), arb(3) * v2)
        df = (-arb(8) * v3 * om4, arb(8) * v3 * v4, -arb(12) * v3 * (om4 * om4), arb(12) * v3 * (v4 * v4), -arb(16) * v3 * (om4**3), arb(16) * v3 * (v4**3))
    res = (dx, dF, ds1, dr, df)
    IV_GRAD_CACHE[key] = res
    return res


def eval_L_grad_box(pa: Fraction, pb: Fraction, qa: Fraction, qb: Fraction, r_lo_sq: arb, obj_spec, lam1: arb, lam2: arb, nu_active, mp: int = 0, mq: int = 0):
    da = get_p_pt_data(pa)
    same_p = pa == pb
    db = da if same_p else get_p_pt_data(pb)
    ea = get_p_pt_data(qa)
    same_q = qa == qb
    eb = ea if same_q else get_p_pt_data(qb)
    p = da[0] if same_p else da[0].union(db[0])
    q = ea[0] if same_q else ea[0].union(eb[0])
    P_avg, P_odd = (p + q) * ARB_HALF, (p - q) * ARB_HALF
    need_F = (obj_spec[0] in ("F_cap", "energy")) or any(i >= 17 for (i, _) in nu_active)
    if need_F:
        Fp = da[2] if same_p else da[2].union(db[2])
        Fq = ea[2] if same_q else ea[2].union(eb[2])
        F_even, F_odd = (Fp + Fq) * ARB_HALF, (Fp - Fq) * ARB_HALF
    dxp, dFp, ds1p, drp, dfp = get_coord_derivs(pa, pb, mp)
    dxq, dFq, ds1q, drq, dfq = get_coord_derivs(qa, qb, mq)
    d_Pavg, d_Podd, d_Feven, d_Fodd, d_Savg = -lam1, ARB_0, ARB_0, ARB_0, -lam2
    if obj_spec[0] == "infeas":
        d_Savg = d_Savg + ARB_1
    elif obj_spec[0] == "F_cap":
        d_Feven = d_Feven + obj_spec[1]
    else:
        ma, mb, go, bo, alpha = obj_spec[1]
        d_Feven = d_Feven + ARB_2 * (ARB_2 * F_even - ma - mb)
        d_Fodd = d_Fodd + ARB_2 * go * F_odd
        if bo != 0:
            diff_o = F_odd - alpha * P_odd
            d_Fodd = d_Fodd - ARB_2 * bo * diff_o
            d_Podd = d_Podd + ARB_2 * bo * alpha * diff_o
    gp_sep = gq_sep = ARB_0
    for idx, w in nu_active:
        if idx == 0:
            d_Podd = d_Podd + ARB_2 * w * P_odd
        elif idx == 1:
            d_Pavg = d_Pavg + ARB_2 * w * P_avg
            d_Podd = d_Podd + ARB_2 * w * P_odd
        elif idx == 2:
            d_Pavg = d_Pavg + ARB_2 * w * P_avg
        elif idx == 3:
            d_Pavg = d_Pavg + ARB_2 * w * r_lo_sq * P_avg
            d_Podd = d_Podd + ARB_2 * w * P_odd
        elif idx == 4:
            d_Pavg = d_Pavg + ARB_2 * w * P_avg
            d_Podd = d_Podd - ARB_2 * w * P_odd
        elif idx <= 10:
            k = idx - 5
            hw = w * ARB_HALF
            gp_sep = gp_sep - hw * drp[k]
            gq_sep = gq_sep - hw * drq[k]
        elif idx <= 16:
            k = idx - 11
            hw = w * ARB_HALF
            gp_sep = gp_sep + hw * dfp[k]
            gq_sep = gq_sep + hw * dfq[k]
        elif idx == 17:
            d_Feven = d_Feven + w
        else:
            d_Feven = d_Feven - w
    gp = ARB_HALF * ((d_Pavg + d_Podd) * dxp + (d_Feven + d_Fodd) * dFp + d_Savg * ds1p) + gp_sep
    gq = ARB_HALF * ((d_Pavg - d_Podd) * dxq + (d_Feven - d_Fodd) * dFq + d_Savg * ds1q) + gq_sep
    return gp, gq


def get_iv_hess(pa: Fraction, pb: Fraction):
    w1, w2, w3 = F2A(W1_ALG_F), F2A(W2_ALG_F), F2A(W3_ALG_F)
    da, db = get_p_pt_data(pa), get_p_pt_data(pb)
    p = da[0] if pa == pb else da[0].union(db[0])
    om = ARB_1 - p
    Fp = da[2] if pa == pb else da[2].union(db[2])
    t_iv = ARB_2 * p - ARB_1
    dFp = (
        ARB_HALF * (p ** (arb(-3) / arb(4)) + om ** (arb(-3) / arb(4)))
        + (arb(7) / arb(4)) * w1 * (p ** (arb(3) / arb(4)) + om ** (arb(3) / arb(4)))
        + ARB_2 * w2
        + arb(6) * w3 * (t_iv * t_iv)
    )
    ddFp = (
        -(arb(3) / arb(8)) * (p ** (arb(-7) / arb(4)) - om ** (arb(-7) / arb(4)))
        + (arb(21) / arb(16)) * w1 * (p ** (arb(-1) / arb(4)) - om ** (arb(-1) / arb(4)))
        + arb(24) * w3 * t_iv
    )
    dds1p = -(arb(1) / arb(4)) * (p ** (arb(-3) / arb(2)) + om ** (arb(-3) / arb(2)))
    ddrhc = (p ** (RHC_QS_A[0] - ARB_2), om ** (RHC_QS_A[0] - ARB_2), p ** (RHC_QS_A[1] - ARB_2), om ** (RHC_QS_A[1] - ARB_2), p ** (RHC_QS_A[2] - ARB_2), om ** (RHC_QS_A[2] - ARB_2))
    ddfhc = (ARB_1, ARB_1, p, om, p * p, om * om)
    return p, Fp, dFp, ddFp, dds1p, ddrhc, ddfhc


def eval_L_hess_box(pa: Fraction, pb: Fraction, qa: Fraction, qb: Fraction, r_lo_sq: arb, obj_spec, lam1: arb, lam2: arb, nu_active):
    p, Fp, dFp, ddFp, dds1p, ddrhc_p, ddfhc_p = get_iv_hess(pa, pb)
    q, Fq, dFq, ddFq, dds1q, ddrhc_q, ddfhc_q = get_iv_hess(qa, qb)
    P_odd = (p - q) * ARB_HALF
    need_F = (obj_spec[0] in ("F_cap", "energy")) or any(i >= 17 for (i, _) in nu_active)
    if need_F:
        F_even, F_odd = (Fp + Fq) * ARB_HALF, (Fp - Fq) * ARB_HALF
    c_Savg = -lam2 + (ARB_1 if obj_spec[0] == "infeas" else ARB_0)
    hpp, hqq, hpq = (c_Savg * ARB_HALF) * dds1p, (c_Savg * ARB_HALF) * dds1q, ARB_0
    c_Feven = c_Fodd = ARB_0
    if obj_spec[0] == "F_cap":
        c_Feven = c_Feven + obj_spec[1]
    elif obj_spec[0] == "energy":
        ma, mb, go, bo, alpha = obj_spec[1]
        c_Feven = c_Feven + ARB_2 * (ARB_2 * F_even - ma - mb)
        hpp, hqq, hpq = hpp + dFp * dFp, hqq + dFq * dFq, hpq + dFp * dFq
        c_Fodd = c_Fodd + ARB_2 * go * F_odd
        g2 = go * ARB_HALF
        hpp, hqq, hpq = hpp + g2 * (dFp * dFp), hqq + g2 * (dFq * dFq), hpq - g2 * (dFp * dFq)
        if bo != 0:
            diff_o = F_odd - alpha * P_odd
            c_Fodd = c_Fodd - ARB_2 * bo * diff_o
            up, uq, b2 = dFp - alpha, -dFq + alpha, bo * ARB_HALF
            hpp, hqq, hpq = hpp - b2 * (up * up), hqq - b2 * (uq * uq), hpq - b2 * (up * uq)
    for idx, w in nu_active:
        if idx == 0:
            w2 = w * ARB_HALF
            hpp, hqq, hpq = hpp + w2, hqq + w2, hpq - w2
        elif idx == 1:
            hpp, hqq = hpp + w, hqq + w
        elif idx == 2:
            w2 = w * ARB_HALF
            hpp, hqq, hpq = hpp + w2, hqq + w2, hpq + w2
        elif idx == 3:
            wp, wm = ARB_HALF * (ARB_1 + r_lo_sq) * w, ARB_HALF * (r_lo_sq - ARB_1) * w
            hpp, hqq, hpq = hpp + wp, hqq + wp, hpq + wm
        elif idx == 4:
            hpq = hpq + w
        elif idx <= 10:
            k = idx - 5
            qe = RHC_QS_A[k // 2]
            fac = -(w * ARB_HALF) * qe * (qe - ARB_1)
            hpp, hqq = hpp + fac * ddrhc_p[k], hqq + fac * ddrhc_q[k]
        elif idx <= 16:
            k = idx - 11
            qe = FHC_QS_A[k // 2]
            fac = (w * ARB_HALF) * qe * (qe - ARB_1)
            hpp, hqq = hpp + fac * ddfhc_p[k], hqq + fac * ddfhc_q[k]
        elif idx == 17:
            c_Feven = c_Feven + w
        else:
            c_Feven = c_Feven - w
    if need_F:
        hpp = hpp + ARB_HALF * (c_Feven + c_Fodd) * ddFp
        hqq = hqq + ARB_HALF * (c_Feven - c_Fodd) * ddFq
    return hpp, hpq, hqq


SMOOTH_MID_CACHE = {}


def smooth_mid_rad_cached(xa: Fraction, xb: Fraction):
    key = (xa.numerator, xa.denominator, xb.numerator, xb.denominator)
    res = SMOOTH_MID_CACHE.get(key)
    if res is not None:
        return res
    lin_mid = (xa + xb) / 2
    lin_rad = F2A((xb - xa) / 2)
    if xb.numerator * 8 <= xb.denominator:
        ua = ARB_0 if xa.numerator == 0 else F2A(xa) ** (arb(1) / arb(4))
        ub = F2A(xb) ** (arb(1) / arb(4))
        if xa.numerator == 0:
            xm_f = xb / 16
        else:
            um_fl = 0.5 * (float(xa) ** 0.25 + float(xb) ** 0.25)
            xm_f = None
            for denom in (64, 256, 1024, 4096, 16384, 65536, 1048576, 16777216, 268435456):
                cand = Fraction(round(um_fl * denom), denom) ** 4
                if xa < cand < xb:
                    xm_f = cand
                    break
            if xm_f is None:
                xm_f = lin_mid
        um = F2A(xm_f) ** (arb(1) / arb(4))
        rad = (ub - um).max(um - ua)
        res = (1, xm_f, rad, float(rad.mid()), lin_mid, lin_rad)
    elif xa.numerator * 8 >= 7 * xa.denominator:
        va = ARB_0 if xb.numerator == xb.denominator else (ARB_1 - F2A(xb)) ** (arb(1) / arb(4))
        vb = (ARB_1 - F2A(xa)) ** (arb(1) / arb(4))
        if xb.numerator == xb.denominator:
            xm_f = Fraction(1, 1) - (Fraction(1, 1) - xa) / 16
        else:
            vm_fl = 0.5 * ((1.0 - float(xb)) ** 0.25 + (1.0 - float(xa)) ** 0.25)
            xm_f = None
            for denom in (64, 256, 1024, 4096, 16384, 65536, 1048576, 16777216, 268435456):
                cand = Fraction(1, 1) - Fraction(round(vm_fl * denom), denom) ** 4
                if xa < cand < xb:
                    xm_f = cand
                    break
            if xm_f is None:
                xm_f = lin_mid
        vm = (ARB_1 - F2A(xm_f)) ** (arb(1) / arb(4))
        rad = (vb - vm).max(vm - va)
        res = (2, xm_f, rad, float(rad.mid()), lin_mid, lin_rad)
    else:
        res = (0, lin_mid, lin_rad, float(lin_rad.mid()), lin_mid, lin_rad)
    SMOOTH_MID_CACHE[key] = res
    return res


def certify_L_pos_triangle(r_lo_sq: arb, obj_spec, lam0: arb, lam1: arb, lam2: arb, nu_active, label: str):
    grid = [Fraction(k, 8) for k in range(9)]

    def chk(pa: Fraction, pb: Fraction, qa: Fraction, qb: Fraction, depth: int = 0):
        if pa > qb:
            return
        mp, pm_f, rp, rp_m, pm_l, rp_l = smooth_mid_rad_cached(pa, pb)
        mq, qm_f, rq, rq_m, qm_l, rq_l = smooth_mid_rad_cached(qa, qb)
        f_mid = eval_L_pt(pm_f, qm_f, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
        if f_mid > 0:
            gp, gq = eval_L_grad_box(pa, pb, qa, qb, r_lo_sq, obj_spec, lam1, lam2, nu_active, mp, mq)
            if (f_mid - abs(gp) * rp - abs(gq) * rq) > 0:
                return
            if pa.numerator > 0 and pb.numerator < pb.denominator and qa.numerator > 0 and qb.numerator < qb.denominator and depth >= 3:
                fm_l = f_mid if (mp == 0 and mq == 0) else eval_L_pt(pm_l, qm_l, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
                if fm_l > 0:
                    gp_m, gq_m = eval_L_grad_box(pm_l, pm_l, qm_l, qm_l, r_lo_sq, obj_spec, lam1, lam2, nu_active, 0, 0)
                    hpp, hpq, hqq = eval_L_hess_box(pa, pb, qa, qb, r_lo_sq, obj_spec, lam1, lam2, nu_active)
                    abs_pq = abs(hpq)
                    rem2 = ARB_HALF * (ARB_0.max(-hpp) * (rp_l * rp_l) + ARB_2 * abs_pq * rp_l * rq_l + ARB_0.max(-hqq) * (rq_l * rq_l))
                    if (fm_l - abs(gp_m) * rp_l - abs(gq_m) * rq_l - rem2) > 0:
                        return
                    if hpp > 0 and hqq > 0:
                        a_lo, c_lo, b_hi = arb(hpp.lower()), arb(hqq.lower()), arb(abs_pq.upper())
                        if (a_lo * c_lo - b_hi * b_hi) > 0:
                            lmin = ARB_HALF * (a_lo + c_lo - ((a_lo - c_lo) ** 2 + arb(4) * (b_hi * b_hi)).sqrt())
                            if lmin > 0 and (fm_l - (gp_m * gp_m + gq_m * gq_m) / (ARB_2 * lmin)) > 0:
                                return
        if depth >= 36:
            raise AssertionError(f"2D L > 0 FAILED ({label}) on p=[{float(pa):.5f},{float(pb):.5f}], q=[{float(qa):.5f},{float(qb):.5f}]")
        if rp_m >= rq_m:
            chk(pa, pm_f, qa, qb, depth + 1)
            chk(pm_f, pb, qa, qb, depth + 1)
        else:
            chk(pa, pb, qa, qm_f, depth + 1)
            chk(pa, pb, qm_f, qb, depth + 1)

    for i in range(8):
        for j in range(i, 8):
            chk(grid[i], grid[i + 1], grid[j], grid[j + 1])


class AD2:
    __slots__ = ("v", "dr", "dc")

    def __init__(self, v: arb, dr: arb = ARB_0, dc: arb = ARB_0):
        self.v, self.dr, self.dc = v, dr, dc

    def __add__(self, o):
        return AD2(self.v + o.v, self.dr + o.dr, self.dc + o.dc) if isinstance(o, AD2) else AD2(self.v + o, self.dr, self.dc)

    def __radd__(self, o):
        return AD2(o + self.v, self.dr, self.dc)

    def __sub__(self, o):
        return AD2(self.v - o.v, self.dr - o.dr, self.dc - o.dc) if isinstance(o, AD2) else AD2(self.v - o, self.dr, self.dc)

    def __rsub__(self, o):
        return AD2(o - self.v, -self.dr, -self.dc)

    def __neg__(self):
        return AD2(-self.v, -self.dr, -self.dc)

    def __mul__(self, o):
        if isinstance(o, AD2):
            return AD2(self.v * o.v, self.dr * o.v + self.v * o.dr, self.dc * o.v + self.v * o.dc)
        return AD2(self.v * o, self.dr * o, self.dc * o)

    def __rmul__(self, o):
        return AD2(o * self.v, o * self.dr, o * self.dc)

    def __truediv__(self, o):
        if isinstance(o, AD2):
            inv = ARB_1 / o.v
            q = self.v * inv
            return AD2(q, (self.dr - q * o.dr) * inv, (self.dc - q * o.dc) * inv)
        inv = ARB_1 / o
        return AD2(self.v * inv, self.dr * inv, self.dc * inv)

    def __rtruediv__(self, o):
        return AD2(o) / self

    def sqrt(self):
        sv = self.v.sqrt()
        inv2 = ARB_1 / (ARB_2 * sv)
        return AD2(sv, self.dr * inv2, self.dc * inv2)

    def pow_ad(self, e):
        lv = self.v.log()
        val = (e.v * lv).exp()
        inv = ARB_1 / self.v
        return AD2(val, val * (e.dr * lv + e.v * self.dr * inv), val * (e.dc * lv + e.v * self.dc * inv))


def verify_zero_split_box_margin(r_lo_f: Fraction, r_hi_f: Fraction, c_lo_f: Fraction, c_hi_f: Fraction, r_lo_sq: arb, mode: str, lam0: arb, lam1: arb, lam2: arb, nu_active, extra, label: str):
    assert Fraction(0, 1) < r_lo_f < r_hi_f < Fraction(1, 1), f"Invalid rho box [{r_lo_f}, {r_hi_f}]"
    assert Fraction(0, 1) < c_lo_f < c_hi_f <= Fraction(1, 2), f"Invalid c box [{c_lo_f}, {c_hi_f}]"

    def B_elem_sq_ad(ca_f: Fraction, cb_f: Fraction, is_pt: bool) -> AD2:
        if is_pt:
            bv = B_elem_pt(ca_f)
            bp = B_elem_prime_left_pt(ca_f)
        else:
            bv = B_elem_iv(ca_f, cb_f)
            # Since B_elem'' < 0 on (0, 1/2], B_elem' is strictly decreasing on (0, 1/2]!
            bp = B_elem_prime_left_pt(cb_f).union(B_elem_prime_left_pt(ca_f))
        return AD2(bv * bv, ARB_0, ARB_2 * bv * bp)

    def chk_rc(ra: Fraction, rb: Fraction, ca: Fraction, cb: Fraction, dep: int = 0):
        rm_f, cm_f = (ra + rb) / 2, (ca + cb) / 2
        dr_hw, dc_hw = F2A((rb - ra) / 2), F2A((cb - ca) / 2)
        r_mid, c_mid = AD2(F2A(rm_f), ARB_1, ARB_0), AD2(F2A(cm_f), ARB_0, ARB_1)
        r_box, c_box = AD2(iv(ra, rb), ARB_1, ARB_0), AD2(iv(ca, cb), ARB_0, ARB_1)
        W1_mid, W1_box = B_elem_sq_ad(cm_f, cm_f, True), B_elem_sq_ad(ca, cb, False)

        def eval_rhs_margin(r_ad: AD2, c_ad: AD2, W1_ad: AD2) -> AD2:
            r2 = r_ad * r_ad
            r4 = r2 * r2
            r6 = r2 * r4
            vt = c_ad * (ARB_1 - c_ad)
            s_targ = (c_ad.sqrt() + (ARB_1 - c_ad).sqrt() - ARB_1) - (SQRT2 - ((ARB_1 + r_ad) * ARB_HALF).sqrt() - ((ARB_1 - r_ad) * ARB_HALF).sqrt())
            if mode == "infeas":
                val = lam0 + lam1 * c_ad - s_targ
            elif mode == "F_cap":
                val = lam0 + lam1 * c_ad + lam2 * s_targ - extra["bound"]
            else:
                ma, mb, pen_coef = extra["ma"], extra["mb"], extra["pen_coef"]
                kf = r_ad * (arb(1) / arb(4)) * (ARB_1 / ((ARB_1 - r_ad) * ARB_HALF).sqrt() - ARB_1 / ((ARB_1 + r_ad) * ARB_HALF).sqrt())
                val = lam0 + lam1 * c_ad + lam2 * s_targ - ARB_HALF * ((mb - ma) ** 2) - pen_coef * r2 * W1_ad - kf
            for i, w in nu_active:
                if i == 0:
                    val = val - w * ((r2 - r6) * W1_ad + ARB_HALF * r6 * c_ad)
                elif i == 1:
                    val = val - w * (c_ad * c_ad + (r2 - r4) * W1_ad + r4 * vt)
                elif i == 2:
                    val = val - w * (c_ad * c_ad + ARB_HALF * r4 * vt)
                elif i == 3:
                    val = val - w * (r_lo_sq * (c_ad * c_ad) + (r2 - r6) * W1_ad + r6 * vt)
                elif i == 4:
                    val = val - w * (c_ad * c_ad)
                elif i <= 10:
                    qe = RHC_QS_A[(i - 5) // 2]
                    pq = ARB_1 + (qe - ARB_1) * r2
                    ce = c_ad if (i - 5) % 2 == 0 else (ARB_1 - c_ad)
                    val = val + w * ce.pow_ad(AD2(qe) / pq)
                elif i <= 16:
                    qe = FHC_QS_A[(i - 11) // 2]
                    pq = ARB_1 + (qe - ARB_1) * r2
                    ce = c_ad if (i - 11) % 2 == 0 else (ARB_1 - c_ad)
                    val = val - w * ce.pow_ad(AD2(qe) / pq)
                elif i == 17:
                    val = val - w * extra["mb"]
                else:
                    val = val + w * extra["ma"]
            return val

        sm_m = eval_rhs_margin(r_mid, c_mid, W1_mid)
        sm_b = eval_rhs_margin(r_box, c_box, W1_box)
        if (sm_m.v - abs(sm_b.dr) * dr_hw - abs(sm_b.dc) * dc_hw) > 0:
            return
        if dep >= 26:
            raise AssertionError(f"Zero-split box margin FAILED ({label}) on r=[{float(ra):.4f},{float(rb):.4f}], c=[{float(ca):.4f},{float(cb):.4f}]")
        if (rb - ra) >= (cb - ca):
            rm = (ra + rb) / 2
            chk_rc(ra, rm, ca, cb, dep + 1)
            chk_rc(rm, rb, ca, cb, dep + 1)
        else:
            cm = (ca + cb) / 2
            chk_rc(ra, rb, ca, cm, dep + 1)
            chk_rc(ra, rb, cm, cb, dep + 1)

    chk_rc(r_lo_f, r_hi_f, c_lo_f, c_hi_f)


def self_test_grad_hess():
    """128-bit finite-difference self-audit of F_alg eval_L_grad_box (all 3 modes!) and eval_L_hess_box!"""
    old_p = ctx.prec
    ctx.prec = 128
    P_PT_CACHE.clear()
    IV_GRAD_CACHE.clear()
    r_lo_sq = F2A(Fraction(9, 100))
    nu_all = [(i, F2A(Fraction(i + 1, 17))) for i in range(19)]
    spec = ("energy", (F2A(Fraction(-1, 5)), F2A(Fraction(1, 5)), F2A(Fraction(3, 2)), F2A(Fraction(1, 1)), F2A(Fraction(3, 2))))
    l0, l1, l2 = F2A(Fraction(1, 3)), F2A(Fraction(-1, 2)), F2A(Fraction(2, 5))
    eps = Fraction(1, 10**8)
    ea = F2A(eps)

    # Test interior gradient & Hessian (mode 0):
    pf, qf = Fraction(3, 16), Fraction(5, 8)
    gp, gq = eval_L_grad_box(pf, pf, qf, qf, r_lo_sq, spec, l1, l2, nu_all, 0, 0)
    hpp, hpq, hqq = eval_L_hess_box(pf, pf, qf, qf, r_lo_sq, spec, l1, l2, nu_all)
    f0 = eval_L_pt(pf, qf, r_lo_sq, spec, l0, l1, l2, nu_all)
    fp_p = eval_L_pt(pf + eps, qf, r_lo_sq, spec, l0, l1, l2, nu_all)
    fp_m = eval_L_pt(pf - eps, qf, r_lo_sq, spec, l0, l1, l2, nu_all)
    fq_p = eval_L_pt(pf, qf + eps, r_lo_sq, spec, l0, l1, l2, nu_all)
    fq_m = eval_L_pt(pf, qf - eps, r_lo_sq, spec, l0, l1, l2, nu_all)
    fpp = eval_L_pt(pf + eps, qf + eps, r_lo_sq, spec, l0, l1, l2, nu_all)
    fpm = eval_L_pt(pf + eps, qf - eps, r_lo_sq, spec, l0, l1, l2, nu_all)
    fmp = eval_L_pt(pf - eps, qf + eps, r_lo_sq, spec, l0, l1, l2, nu_all)
    fmm = eval_L_pt(pf - eps, qf - eps, r_lo_sq, spec, l0, l1, l2, nu_all)
    assert abs((fp_p - fp_m) / (ARB_2 * ea) - gp) < arb("1e-12"), "gp mode0 mismatch"
    assert abs((fq_p - fq_m) / (ARB_2 * ea) - gq) < arb("1e-12"), "gq mode0 mismatch"
    assert abs((fp_p - ARB_2 * f0 + fp_m) / (ea * ea) - hpp) < arb("1e-8"), "hpp mismatch"
    assert abs((fq_p - ARB_2 * f0 + fq_m) / (ea * ea) - hqq) < arb("1e-8"), "hqq mismatch"
    assert abs((fpp - fpm - fmp + fmm) / (arb(4) * ea * ea) - hpq) < arb("1e-8"), "hpq mismatch"

    # Test quartic mode 1 (p = u^4) and mode 2 (1 - q = v^4):
    u0, v0 = Fraction(1, 3), Fraction(1, 3)
    p1 = u0**4
    q2 = Fraction(1, 1) - v0**4
    gp1, gq2 = eval_L_grad_box(p1, p1, q2, q2, r_lo_sq, spec, l1, l2, nu_all, 1, 2)
    eu = Fraction(1, 10**7)
    f_up = eval_L_pt((u0 + eu) ** 4, q2, r_lo_sq, spec, l0, l1, l2, nu_all)
    f_um = eval_L_pt((u0 - eu) ** 4, q2, r_lo_sq, spec, l0, l1, l2, nu_all)
    f_vp = eval_L_pt(p1, Fraction(1, 1) - (v0 + eu) ** 4, r_lo_sq, spec, l0, l1, l2, nu_all)
    f_vm = eval_L_pt(p1, Fraction(1, 1) - (v0 - eu) ** 4, r_lo_sq, spec, l0, l1, l2, nu_all)
    assert abs((f_up - f_um) / (ARB_2 * F2A(eu)) - gp1) < arb("1e-10"), "gp mode1 mismatch"
    assert abs((f_vp - f_vm) / (ARB_2 * F2A(eu)) - gq2) < arb("1e-10"), "gq mode2 mismatch"

    # Test B_elem_prime_left_pt against finite difference:
    cf = Fraction(3, 25)
    bp_fd = (B_elem_pt(cf + eps) - B_elem_pt(cf - eps)) / (ARB_2 * ea)
    assert abs(bp_fd - B_elem_prime_left_pt(cf)) < arb("1e-12"), "B_elem' mismatch"

    ctx.prec = old_p
    P_PT_CACHE.clear()
    IV_GRAD_CACHE.clear()
    B_elem_cache.clear()
    B_elem_p_cache.clear()


def certify_part_E(midband_json_path: str):
    t0 = time.time()
    ctx.prec = 64
    self_test_grad_hess()

    # Stage E1 (Band A): Direct Borell q = 1/2 RHC on ALL rho in (0, 1/2], c in (0, 23/500]
    cA_f = Fraction(23, 500)
    cA = F2A(cA_f)
    x0 = F2A(Fraction(1, 50)) ** 2
    must_lt(cA, (-ARB_2).exp(), "E1 0.046 < e^{-2}")
    rhs_0 = (cA.sqrt() * (-cA.log()) + (ARB_1 - cA).sqrt() * (-(ARB_1 - cA).log())) / (ARB_2 * (ARB_2 - x0))
    must_lt(rhs_0, SQRT2 / arb(8), "E1 analytic (0, 1/50]")

    n_bA = 0

    def chk_bA(ra: Fraction, rb: Fraction, dep=0):
        nonlocal n_bA
        r_hi = F2A(rb)
        exp_hi = ARB_1 / (ARB_2 - r_hi * r_hi)
        g_hi = (cA.sqrt() - cA**exp_hi) + ((ARB_1 - cA).sqrt() - (ARB_1 - cA) ** exp_hi)
        if v_drop_arb(F2A(ra)) - g_hi > 0:
            n_bA += 1
            return
        if dep >= 16:
            raise AssertionError(f"Band A failed on [{ra}, {rb}]")
        rm = (ra + rb) / 2
        chk_bA(ra, rm, dep + 1)
        chk_bA(rm, rb, dep + 1)

    chk_bA(Fraction(1, 50), Fraction(1, 2))
    print(f"  [PASS] Stage E1 (Band A): Direct Borell q=1/2 RHC certified on ALL (0, 1/2] x (0, 23/500] ({n_bA} 1D leaves)")

    # Stage E2 (Bottom Strip): ALL rho in (0, 1/8], c in [23/500, 1/4] via SINGLE closed-form C_4(m) (ZERO slices, ZERO integrals!)
    conv_l, en_l, dt_e2 = certify_stage_e2_closed_form()
    print(f"  [PASS] Stage E2 (Bottom Strip): ALL (0, 1/8] x [23/500, 1/4] certified via SINGLE closed-form C_4(m) ({conv_l}+{en_l} leaves, ZERO integrals!) in {dt_e2:.2f}s")

    # Stage E3 (Midband Rectangle [1/8, 493/1000] x [23/500, 1/4]): 4-term algebraic F_alg + ZERO-SPLIT 2D Duals!
    t_e3 = time.time()
    f_leaves = certify_F_alg_derivative_bound()
    with open(midband_json_path) as f:
        data = json.load(f)
    r_bot_f = P2F(data["rho_bot"])
    r_top_f = P2F(data["rho_top"])
    assert r_bot_f == Fraction(1, 8) and r_top_f == Fraction(493, 1000)
    assert P2F(data["c_lo"]) == Fraction(23, 500) and P2F(data["c_hi"]) == Fraction(1, 4)
    certs = data["certs_2d"]

    rs = sorted(set([r_bot_f, r_top_f] + [P2F(x["rho"][0]) for x in certs] + [P2F(x["rho"][1]) for x in certs]))
    cs = sorted(set([Fraction(23, 500), Fraction(1, 4)] + [P2F(x["c"][0]) for x in certs] + [P2F(x["c"][1]) for x in certs]))
    parsed = [(P2F(x["rho"][0]), P2F(x["rho"][1]), P2F(x["c"][0]), P2F(x["c"][1])) for x in certs]
    atomic = 0
    for ir in range(len(rs) - 1):
        if rs[ir] < r_bot_f or rs[ir + 1] > r_top_f:
            continue
        for ic in range(len(cs) - 1):
            if cs[ic] < Fraction(23, 500) or cs[ic + 1] > Fraction(1, 4):
                continue
            assert any(rl <= rs[ir] and rs[ir + 1] <= rh and cl <= cs[ic] and cs[ic + 1] <= ch for (rl, rh, cl, ch) in parsed), (
                f"Tiling gap at r=[{rs[ir]},{rs[ir+1]}], c=[{cs[ic]},{cs[ic+1]}]"
            )
            atomic += 1

    n_inf = n_en = n_subs = n_go1 = n_go_gt1 = 0
    for idx_c, cert in enumerate(certs):
        assert cert.get("a1") is None and cert.get("a2") is None, "Expected 100% zero-split 2D duals!"
        r_lo_f, r_hi_f = P2F(cert["rho"][0]), P2F(cert["rho"][1])
        c_lo_f, c_hi_f = P2F(cert["c"][0]), P2F(cert["c"][1])
        assert r_bot_f <= r_lo_f < r_hi_f <= r_top_f, f"Box #{idx_c} rho out of bounds"
        assert Fraction(23, 500) <= c_lo_f < c_hi_f <= Fraction(1, 4), f"Box #{idx_c} c out of bounds"
        r_lo_sq = F2A(r_lo_f) ** 2
        lbl = f"box#{idx_c} r=[{float(r_lo_f):.4f},{float(r_hi_f):.4f}] c=[{float(c_lo_f):.4f},{float(c_hi_f):.4f}]"
        if cert["kind"] == "2d_infeas":
            assert len(cert["nu"]) == 17, f"{lbl}: expected 17 infeas duals"
            l0, l1 = P2A(cert["lam0"]), P2A(cert["lam1"])
            for p in cert["nu"]:
                assert isinstance(p[0], int) and isinstance(p[1], int) and p[0] >= 0 and p[1] > 0
            nua = [(i, P2A(p)) for i, p in enumerate(cert["nu"]) if p[0] != 0]
            certify_L_pos_triangle(r_lo_sq, ("infeas",), l0, l1, ARB_0, nua, lbl + " infeas")
            verify_zero_split_box_margin(r_lo_f, r_hi_f, c_lo_f, c_hi_f, r_lo_sq, "infeas", l0, l1, ARB_0, nua, {}, lbl + " infeas")
            n_inf += 1
        else:
            assert cert["kind"] == "2d_energy", f"{lbl}: unknown cert kind {cert['kind']}"
            mu_lo_f, neg_mu_hi_f = P2F(cert["mu_lo"]), P2F(cert["neg_mu_hi"])
            assert mu_lo_f < -neg_mu_hi_f, f"{lbl}: empty mu interval"
            for sgn, key, bnd in [(ARB_1, "cap_lo", mu_lo_f), (-ARB_1, "cap_hi", neg_mu_hi_f)]:
                cap = cert[key]
                assert len(cap["nu"]) == 17, f"{lbl} {key}: expected 17 cap duals"
                l0, l1, l2 = P2A(cap["lam0"]), P2A(cap["lam1"]), P2A(cap["lam2"])
                for p in cap["nu"]:
                    assert isinstance(p[0], int) and isinstance(p[1], int) and p[0] >= 0 and p[1] > 0
                nua = [(i, P2A(p)) for i, p in enumerate(cap["nu"]) if p[0] != 0]
                certify_L_pos_triangle(r_lo_sq, ("F_cap", sgn), l0, l1, l2, nua, f"{lbl} {key}")
                verify_zero_split_box_margin(r_lo_f, r_hi_f, c_lo_f, c_hi_f, r_lo_sq, "F_cap", l0, l1, l2, nua, {"bound": F2A(bnd)}, f"{lbl} {key}")
            subs = cert["subs"]
            assert len(subs) >= 1 and P2F(subs[0]["ma"]) == mu_lo_f and P2F(subs[-1]["mb"]) == -neg_mu_hi_f
            for k in range(len(subs) - 1):
                assert P2F(subs[k]["mb"]) == P2F(subs[k + 1]["ma"])
            for k, sub in enumerate(subs):
                assert P2F(sub["ma"]) < P2F(sub["mb"]), f"{lbl} sub{k}: non-positive mu-width"
                assert len(sub["nu"]) == 19, f"{lbl} sub{k}: expected 19 energy duals"
                ma, mb = P2A(sub["ma"]), P2A(sub["mb"])
                for p in sub["nu"]:
                    assert isinstance(p[0], int) and isinstance(p[1], int) and p[0] >= 0 and p[1] > 0
                nua = [(i, P2A(p)) for i, p in enumerate(sub["nu"]) if p[0] != 0]
                go_f, tv_f = P2F(sub["gamma_o"]), P2F(sub["t_val"])
                assert go_f >= Fraction(1, 1) and go_f <= Fraction(3, 1) and tv_f > 0
                if go_f == Fraction(1, 1):
                    n_go1 += 1
                else:
                    n_go_gt1 += 1
                go, tv, alpha = F2A(go_f), F2A(tv_f), P2A(sub["alpha"])
                bo = ARB_0 if go_f == Fraction(1, 1) else (go - ARB_1) * (ARB_1 + ARB_1 / tv)
                pen = ARB_0 if go_f == Fraction(1, 1) else (go - ARB_1) * (ARB_1 + tv) * (alpha * alpha)
                l0, l1, l2 = P2A(sub["lam0"]), P2A(sub["lam1"]), P2A(sub["lam2"])
                certify_L_pos_triangle(r_lo_sq, ("energy", (ma, mb, go, bo, alpha)), l0, l1, l2, nua, f"{lbl} sub{k}")
                verify_zero_split_box_margin(r_lo_f, r_hi_f, c_lo_f, c_hi_f, r_lo_sq, "energy", l0, l1, l2, nua, {"ma": ma, "mb": mb, "pen_coef": pen}, f"{lbl} sub{k}")
                n_subs += 1
            n_en += 1

    print(
        f"  [PASS] Stage E3 (Midband [1/8, 493/1000] x [23/500, 1/4]): F_alg'<sqrt(phi') ({f_leaves} 1D leaves) + "
        f"Exact tiling ({atomic} atomic cells) + ALL {len(certs)} ZERO-SPLIT 2D boxes "
        f"({n_inf} infeas, {n_en} energy, {n_subs} mu-subs: {n_go1} gamma_o=1 + {n_go_gt1} gamma_o>1) "
        f"certified in {time.time()-t_e3:.2f}s (Part E total {time.time()-t0:.2f}s)\n"
    )


def main():
    t_all = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    midband_path = os.path.join(here, "certs", "midband_elem_19.json")
    print("================================================================================")
    print("STANDALONE ZERO-TRUST ELEMENTARY LOWER-HALF CERTIFIER (sqrt & ln ONLY)")
    print("================================================================================\n")
    print("=== PART A: Global [0, 1]^2 flint.arb Certification of Elementary Envelope B_elem(c) ===")
    certify_unified_B_elem()
    print("=== PART D: Lower-Half Central Bias (0, 1/2] x (0, 1/2] (3 polys, Psi_{s1} >= 0, 7 rho-cells) ===")
    certify_part_D()
    print("=== PART E: Lower-Half Large Imbalance (0, 493/1000] x (0, 1/4] (c_A=23/500, closed-form C_4(m), 19 zero-split 2D boxes) ===")
    certify_part_E(midband_path)
    print("================================================================================")
    print(f"LOWER-HALF ELEMENTARY PROOF PASSED 100% RIGOROUSLY IN {time.time() - t_all:.2f}s (EXIT CODE 0)!")
    print("================================================================================")


if __name__ == "__main__":
    main()
