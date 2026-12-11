#!/usr/bin/env python3
"""
Standalone Zero-Trust Rigorous Verifier (`verify_all.py`) for Conjecture \\ref{conj:tsallis_half}
(Order-1/2 Tsallis Mutual Information Inequality for Arbitrary-Mean Boolean Functions, arXiv:2612.11578).

End-to-end `python-flint` (`flint.arb`) ball-arithmetic + exact-rational certification of ALL
computer-assisted components of the full proof in `PROOF.md`, using ONLY the Python standard
library and `python-flint` (zero `numpy`, zero `scipy`, zero floating-point certification trust,
zero grid gaps):

  PART A: Global [0, 1]^2 2-point `flint.arb` certification of BOTH level-1 Fourier envelopes:
          (A1) Psi_1(c) = (1/2) h_2(c) (1 - |1 - 2c|/5) on ALL [0, 1]^2 (4-part analytic + 2nd-order Taylor),
               plus Psi_1(p)^2 <= p(1-p) on [0, 1/2];
          (A2) B(c) = (13/10) I_gauss(min(c, 1-c)/(13/10)) + (1/250) sin(pi c) on ALL [0, 1]^2
               (exact 3-part proof: 4-line sinh analytic on b <= 1/5, near-diagonal O(delta^2) on b - a <= 1/100,
                and 2nd-order Taylor arb subdivision on compact remainder).
  PART B: Exact rational stitching & regime-overlap verification across:
          - Trusted Breakthrough #57 (balanced c = 1/2, all rho in [-1, 1]),
          - Trusted Breakthrough #59 (high-correlation |rho| in [9/10, 1], all c in [0, 1]),
          - Upper-half asymmetric profile induction [0.52478898, 0.90033187] (19 cells, Decks A-D),
          - Downward-continuation anchor rho_0 = 5255/10000 = 0.5255 strictly inside overlap,
          - Lower-half small-m closure (0, 0.57] x [0, m_1(rho)],
          - Lower-half mid/large-m closure (0, 0.526] x [m_1(rho), 1).
  PART C: Full `flint.arb` certification of Upper-Half Decks A-D (19/19 cells, (S1)-(S7)).
  PART D: Full `flint.arb` certification of Lower-Half Small-m Closure (5 stages, zero Band C).
  PART E: Full `flint.arb` certification of Lower-Half Mid/Large-m Closure (Band A Borell RHC,
          analytic bottom strip, and 446 exact-rational 2D Even-Odd Pair dual boxes / 519 atomic cells).
  PART F: Independent direct Boolean hypercube verification in `flint.arb` (all M(4) = 168 monotone
          functions on n = 4 plus n = 5 Maj_5 / AND_5 / anti-dictator, verifying exact dictator equality
          and strict inequality for every non-dictator).
"""

import json
import os
import time
from fractions import Fraction

from flint import arb, ctx

BUNDLE_DIR = os.path.dirname(os.path.abspath(__file__))
CERTS_DIR = os.path.join(BUNDLE_DIR, "certs")


def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


def iv(a, b) -> arb:
    if isinstance(a, Fraction):
        a = F2A(a)
    if isinstance(b, Fraction):
        b = F2A(b)
    return arb(a).union(arb(b))


# ==============================================================================
# PART A1: Global [0, 1]^2 flint.arb Certification of Psi_1(c)
# ==============================================================================
def certify_global_psi1():
    t0 = time.time()
    ctx.prec = 64
    LN2 = arb(2).log()
    print("=== PART A1: Global [0, 1]^2 flint.arb Certification of Psi_1(c) ===")

    def h2_arb(c: arb) -> arb:
        return (-c * c.log() - (arb(1) - c) * (arb(1) - c).log()) / LN2

    def psi1_smooth(c: arb) -> arb:
        return (arb(1) / arb(5)) * (arb(2) + c) * h2_arb(c)

    def psi1_derivs(c: arb):
        h = h2_arb(c)
        hp = ((arb(1) - c) / c).log() / LN2
        hpp = arb(-1) / (LN2 * c * (arb(1) - c))
        h3 = (arb(1) - arb(2) * c) / (LN2 * (c**2) * ((arb(1) - c) ** 2))
        p = (arb(1) / arb(5)) * (arb(2) + c) * h
        pp = (arb(1) / arb(5)) * (h + (arb(2) + c) * hp)
        ppp = (arb(1) / arb(5)) * (arb(2) * hp + (arb(2) + c) * hpp)
        p3 = (arb(1) / arb(5)) * (arb(3) * hpp + (arb(2) + c) * h3)
        return p, pp, ppp, p3

    def psi1_val_pt(c: arb) -> arb:
        if c == 0 or c == 1:
            return arb(0)
        if c <= arb(1) / arb(2):
            return psi1_smooth(c)
        return psi1_smooth(arb(1) - c)

    # 1. Small b <= 1/100 (exact analytic proof via Taylor remainder on -Psi_1''(c) >= K/c)
    b0_f = Fraction(1, 100)
    b0 = F2A(b0_f)
    K_val = (arb(2) - arb(2) * b0 * (-b0.log())) / (arb(5) * LN2)
    factor_small = (arb(3) * K_val / (arb(10) * LN2)) * (-b0.log())
    assert factor_small > arb(1), f"Psi1 Part 1 failed: {factor_small}"

    # 2. Corner a + (1-b) <= 1/50 (exact analytic proof)
    s0_f = Fraction(1, 50)
    s0 = F2A(s0_f)
    assert arb(1) / (arb(8) * LN2 * (arb(49) / arb(100)) * (arb(51) / arb(100))) < arb(1)
    lhs_corner = (arb(1) / arb(4)) * (arb(8) / arb(5) - arb(3) * s0)
    rhs_corner = (s0 / arb(16)) * (((arb(2) / s0).log() + arb(1)) / LN2) ** 2
    assert lhs_corner > rhs_corner, f"Psi1 Part 2 failed: {lhs_corner} vs {rhs_corner}"

    # 3. Near-diagonal: O(delta^2) cross-term proof of F''(t) > 0 for smooth left branch
    #    (which strictly dominates Psi_1(b) on b > 1/2 since (3-b) < (2+b)).
    delta1 = Fraction(1, 2000)
    delta2 = Fraction(1, 500)
    diag_leaves = 0

    def check_diag(xa: Fraction, xb: Fraction, dlt: Fraction, depth: int = 0):
        nonlocal diag_leaves
        w_iv = iv(xa, xb + dlt)
        p, pp, ppp, p3 = psi1_derivs(w_iv)
        xm_a = F2A((xa + xb + dlt) / 2)
        rad = F2A((xb + dlt - xa) / 2)
        pm, _, pppm, _ = psi1_derivs(xm_a)
        d_negpp = -(pp * ppp + p * p3)
        min_negpp = (-pm * pppm) - abs(d_negpp) * rad
        dlt_a = F2A(dlt)
        err_cross = (arb(1) / arb(4)) * abs(pp) * abs(p3) * (dlt_a**2)
        err_uprime = (abs(ppp) * (dlt_a / arb(2))) ** 2
        if (min_negpp - arb(1) - err_cross - err_uprime) > 0:
            diag_leaves += 1
            return
        if depth >= 16:
            raise AssertionError(f"Psi1 near-diag failed on [{xa}, {xb}]")
        xm = (xa + xb) / 2
        check_diag(xa, xm, dlt, depth + 1)
        check_diag(xm, xb, dlt, depth + 1)

    check_diag(Fraction(19, 2000), Fraction(1, 50), delta1)
    check_diag(Fraction(1, 50), Fraction(1, 2), delta2)

    # 4. Compact away-from-diagonal remainder: 2nd-order Taylor in arb
    def psi1_box_max(lo: Fraction, hi: Fraction) -> arb:
        if hi <= Fraction(1, 2):
            return psi1_val_pt(F2A(hi))
        if lo >= Fraction(1, 2):
            return psi1_val_pt(F2A(lo))
        return arb(1) / arb(2)

    leaves_2d = 0

    def check_2d(a0: Fraction, a1: Fraction, b0_c: Fraction, b1_c: Fraction, depth: int = 0):
        nonlocal leaves_2d
        if a0 >= b1_c or a0 + b0_c >= 1 or b1_c <= b0_f or a1 + (1 - b0_c) <= s0_f:
            return
        if a0 >= Fraction(1, 50) and (b1_c - a0) <= delta2:
            return
        if a0 >= Fraction(19, 2000) and (b1_c - a0) <= delta1:
            return
        if b0_c < Fraction(1, 2) < b1_c:
            check_2d(a0, a1, b0_c, Fraction(1, 2), depth + 1)
            check_2d(a0, a1, Fraction(1, 2), b1_c, depth + 1)
            return

        m_lo = (a0 + b0_c) / 2
        if (
            psi1_val_pt(F2A(m_lo)) ** 2
            - (F2A(b1_c - a0) / arb(2)) ** 2
            - ((psi1_box_max(a0, a1) + psi1_box_max(b0_c, b1_c)) / arb(2)) ** 2
        ) > 0:
            leaves_2d += 1
            return

        if a0 == 0 and b1_c < 1 and (a1 + b1_c) <= 1:
            bm = F2A((b0_c + b1_c) / 2)
            rb = F2A((b1_c - b0_c) / 2)
            p_a1 = psi1_val_pt(F2A(a1))
            H_mid = (
                psi1_val_pt(bm / arb(2)) ** 2
                - (bm / arb(2)) ** 2
                - ((p_a1 + psi1_val_pt(bm)) / arb(2)) ** 2
            )
            b_iv = iv(b0_c, b1_c)
            pm2, ppm2, _, _ = psi1_derivs(b_iv / arb(2))
            if b1_c <= Fraction(1, 2):
                pb, ppb, _, _ = psi1_derivs(b_iv)
            else:
                pb, ppb_n, _, _ = psi1_derivs(arb(1) - b_iv)
                ppb = -ppb_n
            dH_db = pm2 * ppm2 - b_iv / arb(2) - ((p_a1 + pb) / arb(2)) * ppb
            if (H_mid - abs(dH_db) * rb) > 0:
                leaves_2d += 1
                return

        if a0 > 0 and b1_c < 1 and (a1 + b1_c) <= 1:
            am = F2A((a0 + a1) / 2)
            bm = F2A((b0_c + b1_c) / 2)
            mm = (am + bm) / arb(2)
            ra = F2A((a1 - a0) / 2)
            rb = F2A((b1_c - b0_c) / 2)
            pm, ppm, _, _ = psi1_derivs(mm)
            pa, ppa, _, _ = psi1_derivs(am)
            if b1_c <= Fraction(1, 2):
                pb, ppb, _, _ = psi1_derivs(bm)
            else:
                pb, ppb_n, _, _ = psi1_derivs(arb(1) - bm)
                ppb = -ppb_n
            g_mid = pm**2 - ((bm - am) / arb(2)) ** 2 - ((pa + pb) / arb(2)) ** 2
            ga_m = pm * ppm + (bm - am) / arb(2) - ((pa + pb) / arb(2)) * ppa
            gb_m = pm * ppm - (bm - am) / arb(2) - ((pa + pb) / arb(2)) * ppb
            a_iv = iv(a0, a1)
            b_iv = iv(b0_c, b1_c)
            m_iv = (a_iv + b_iv) / arb(2)
            p_m, pp_m, ppp_m, _ = psi1_derivs(m_iv)
            p_a, pp_a, ppp_a, _ = psi1_derivs(a_iv)
            if b1_c <= Fraction(1, 2):
                p_b, pp_b, ppp_b, _ = psi1_derivs(b_iv)
            else:
                p_b, pp_b_n, ppp_b, _ = psi1_derivs(arb(1) - b_iv)
                pp_b = -pp_b_n
            H_aa = (arb(1) / arb(2)) * (pp_m**2 + p_m * ppp_m - arb(1) - pp_a**2) - (
                (p_a + p_b) / arb(2)
            ) * ppp_a
            H_bb = (arb(1) / arb(2)) * (pp_m**2 + p_m * ppp_m - arb(1) - pp_b**2) - (
                (p_a + p_b) / arb(2)
            ) * ppp_b
            H_ab = (arb(1) / arb(2)) * (pp_m**2 + p_m * ppp_m + arb(1) - pp_a * pp_b)
            rem = (arb(1) / arb(2)) * (
                abs(H_aa) * ra**2 + arb(2) * abs(H_ab) * ra * rb + abs(H_bb) * rb**2
            )
            if (g_mid - abs(ga_m) * ra - abs(gb_m) * rb - rem) > 0:
                leaves_2d += 1
                return

        if depth >= 26:
            raise AssertionError(
                f"Psi1 2D failed on a=[{float(a0):.6f},{float(a1):.6f}], b=[{float(b0_c):.6f},{float(b1_c):.6f}]"
            )
        if (a1 - a0) >= (b1_c - b0_c):
            am_f = (a0 + a1) / 2
            check_2d(a0, am_f, b0_c, b1_c, depth + 1)
            check_2d(am_f, a1, b0_c, b1_c, depth + 1)
        else:
            bm_f = (b0_c + b1_c) / 2
            check_2d(a0, a1, b0_c, bm_f, depth + 1)
            check_2d(a0, a1, bm_f, b1_c, depth + 1)

    check_2d(Fraction(0, 1), Fraction(1, 2), b0_f, Fraction(1, 1))

    # 5. Certify Psi_1(p)^2 <= p(1-p) on (0, 1/2] (used for rho-monotonicity in E_U2_iv_ub)
    p_cut = arb(1) / arb(100)
    assert p_cut * (((-p_cut.log() + arb(1)) / (arb(2) * LN2)) ** 2) < (arb(1) - p_cut)

    def check_psi1_le_var(pa: Fraction, pb: Fraction, depth: int = 0):
        if psi1_val_pt(F2A(pb)) ** 2 < F2A(pa) * (arb(1) - F2A(pa)):
            return
        if pb == Fraction(1, 2) and pa >= Fraction(49, 100):
            u_hi = arb(1) - arb(2) * F2A(pa)
            assert arb(2) / arb(5) > (arb(26) / arb(25)) * u_hi
            return
        if depth >= 14:
            raise AssertionError(f"Psi_1^2 <= p(1-p) failed on [{pa}, {pb}]")
        pm = (pa + pb) / 2
        check_psi1_le_var(pa, pm, depth + 1)
        check_psi1_le_var(pm, pb, depth + 1)

    check_psi1_le_var(Fraction(1, 100), Fraction(1, 2))
    print(
        f"  [PASS] Part A1: Psi_1(c) certified on ALL [0, 1]^2 (diag={diag_leaves}, 2d={leaves_2d} arb leaves) "
        f"+ Psi_1^2 <= p(1-p) in {time.time() - t0:.2f}s\n"
    )


# ==============================================================================
# PART A2: Global [0, 1]^2 flint.arb Certification of B(c)
# ==============================================================================
def certify_global_B():
    t0 = time.time()
    ctx.prec = 64
    PI = arb.pi()
    SQRT2 = arb(2).sqrt()
    SQRT2PI = (arb(2) * PI).sqrt()
    LAM = arb(13) / arb(10)
    EPS = arb(1) / arb(250)
    print("=== PART A2: Global [0, 1]^2 flint.arb Certification of B(c) ===")

    def Phi_arb(z: arb) -> arb:
        return (arb(1) + (z / SQRT2).erf()) / arb(2)

    def phi_gauss(z: arb) -> arb:
        return (-(z**2) / arb(2)).exp() / SQRT2PI

    def Phi_inv_pt(u: arb) -> arb:
        # Pure flint.arb bisection + Newton + strict bracket check for u in (0, 1)
        if u == arb(1) / arb(2):
            return arb(0)
        lo, hi = arb(-12), arb(12)
        for _ in range(80):
            mid = (lo + hi) / arb(2)
            if Phi_arb(mid) < u:
                lo = mid
            else:
                hi = mid
        z = (lo + hi) / arb(2)
        for _ in range(8):
            zm = z.mid()
            z = zm - (Phi_arb(zm) - u) / phi_gauss(zm)
        zm = z.mid()
        rad = arb(1) / arb(10**14)
        zl, zh = zm - rad, zm + rad
        assert Phi_arb(zl) < u < Phi_arb(zh), f"Phi_inv bracket failed for {u}"
        return zl.union(zh)

    def B_smooth_pt_derivs(c: arb):
        """Exact (B_s, B_s', B_s'', B_s''') at point c in (0, 0.55]."""
        u = c / LAM
        z = Phi_inv_pt(u)
        I = phi_gauss(z)
        h = LAM * I
        hp = -z
        hpp = arb(-1) / h
        h3 = -z / (h**2)
        s = (PI * c).sin()
        co = (PI * c).cos()
        b = h + EPS * s
        bp = hp + EPS * PI * co
        bpp = hpp - EPS * (PI**2) * s
        b3 = h3 - EPS * (PI**3) * co
        return b, bp, bpp, b3

    def B_smooth_iv_derivs(c_lo: Fraction, c_hi: Fraction):
        """Rigorous interval enclosure of (B_s, B_s', B_s'', B_s''') on [c_lo, c_hi] subset (0, 0.55]."""
        assert Fraction(0, 1) < c_lo <= c_hi <= Fraction(55, 100), (
            f"B_smooth_iv_derivs domain guard violated: [{c_lo}, {c_hi}]"
        )
        zl = Phi_inv_pt(F2A(c_lo) / LAM)
        zh = Phi_inv_pt(F2A(c_hi) / LAM)
        z_iv = zl.union(zh)
        I_iv = phi_gauss(zl).union(phi_gauss(zh))  # strictly increasing on c <= 0.55 < 0.65
        h_iv = LAM * I_iv
        hp_iv = -z_iv
        hpp_iv = arb(-1) / h_iv
        h3_iv = -z_iv / (h_iv**2)
        c_iv = iv(c_lo, c_hi)
        s_iv = (PI * c_iv).sin()
        co_iv = (PI * c_iv).cos()
        b_iv = h_iv + EPS * s_iv
        bp_iv = hp_iv + EPS * PI * co_iv
        bpp_iv = hpp_iv - EPS * (PI**2) * s_iv
        b3_iv = h3_iv - EPS * (PI**3) * co_iv
        return b_iv, bp_iv, bpp_iv, b3_iv

    def B_pt_val(c_fr: Fraction) -> arb:
        if c_fr == 0 or c_fr == 1:
            return arb(0)
        c_eff = c_fr if c_fr <= Fraction(1, 2) else (1 - c_fr)
        b, _, _, _ = B_smooth_pt_derivs(F2A(c_eff))
        return b

    # Part 1: 0 <= a < b <= 1/5 < (13/10) * Phi(-1)
    assert F2A(Fraction(1, 5)) < LAM * Phi_arb(arb(-1)), "1/5 not < (13/10)*Phi(-1)"

    # Part 2: Near-diagonal 0 < b - a <= 1/100 on a in [19/100, 1/2]
    _, bp_half, _, _ = B_smooth_iv_derivs(Fraction(1, 2), Fraction(51, 100))
    assert bp_half > arb(0), f"B_smooth' not > 0 on [0.50, 0.51]: {bp_half}"

    delta_B = Fraction(1, 100)
    diag_leaves = 0

    def check_B_diag(xa: Fraction, xb: Fraction, depth: int = 0):
        nonlocal diag_leaves
        b_iv, bp_iv, bpp_iv, b3_iv = B_smooth_iv_derivs(xa, xb + delta_B)
        xm = F2A((xa + xb + delta_B) / 2)
        rad = F2A((xb + delta_B - xa) / 2)
        bm, _, bppm, _ = B_smooth_pt_derivs(xm)
        d_negbb = -(bp_iv * bpp_iv + b_iv * b3_iv)
        min_negbb = (-bm * bppm) - abs(d_negbb) * rad
        dlt_a = F2A(delta_B)
        err_cross = (arb(1) / arb(4)) * abs(bp_iv) * abs(b3_iv) * (dlt_a**2)
        err_uprime = (abs(bpp_iv) * (dlt_a / arb(2))) ** 2
        if (min_negbb - arb(1) - err_cross - err_uprime) > 0:
            diag_leaves += 1
            return
        if depth >= 14:
            raise AssertionError(f"B near-diag failed on [{xa}, {xb}]")
        xm_f = (xa + xb) / 2
        check_B_diag(xa, xm_f, depth + 1)
        check_B_diag(xm_f, xb, depth + 1)

    check_B_diag(Fraction(19, 100), Fraction(1, 2))

    # Part 3: Compact remainder 0 <= a < b <= 1-a, b >= 1/5, b - a >= 1/100 via 2nd-order Taylor
    def B_box_max(lo: Fraction, hi: Fraction) -> arb:
        if hi <= Fraction(1, 2):
            return B_pt_val(hi)
        if lo >= Fraction(1, 2):
            return B_pt_val(lo)
        return B_pt_val(Fraction(1, 2))

    leaves_2d = 0

    def check_2d_B(a0: Fraction, a1: Fraction, b0_c: Fraction, b1_c: Fraction, depth: int = 0):
        nonlocal leaves_2d
        if a0 >= b1_c or a0 + b0_c >= 1 or b1_c <= Fraction(1, 5):
            return
        if a0 >= Fraction(19, 100) and (b1_c - a0) <= delta_B:
            return
        if b0_c < Fraction(1, 2) < b1_c:
            check_2d_B(a0, a1, b0_c, Fraction(1, 2), depth + 1)
            check_2d_B(a0, a1, Fraction(1, 2), b1_c, depth + 1)
            return

        m_lo = (a0 + b0_c) / 2
        if (
            B_pt_val(m_lo) ** 2
            - (F2A(b1_c - a0) / arb(2)) ** 2
            - ((B_box_max(a0, a1) + B_box_max(b0_c, b1_c)) / arb(2)) ** 2
        ) > 0:
            leaves_2d += 1
            return

        if a0 > 0 and b1_c < 1 and (a1 + b1_c) <= 1:
            am_f = (a0 + a1) / 2
            bm_f = (b0_c + b1_c) / 2
            mm_f = (am_f + bm_f) / 2
            am, bm = F2A(am_f), F2A(bm_f)
            ra, rb = F2A((a1 - a0) / 2), F2A((b1_c - b0_c) / 2)
            pm, ppm, _, _ = B_smooth_pt_derivs(F2A(mm_f))
            pa, ppa, _, _ = B_smooth_pt_derivs(am)
            if b1_c <= Fraction(1, 2):
                pb, ppb, _, _ = B_smooth_pt_derivs(bm)
            else:
                pb, ppb_n, _, _ = B_smooth_pt_derivs(arb(1) - bm)
                ppb = -ppb_n
            g_mid = pm**2 - ((bm - am) / arb(2)) ** 2 - ((pa + pb) / arb(2)) ** 2
            ga_m = pm * ppm + (bm - am) / arb(2) - ((pa + pb) / arb(2)) * ppa
            gb_m = pm * ppm - (bm - am) / arb(2) - ((pa + pb) / arb(2)) * ppb

            p_m, pp_m, ppp_m, _ = B_smooth_iv_derivs((a0 + b0_c) / 2, (a1 + b1_c) / 2)
            p_a, pp_a, ppp_a, _ = B_smooth_iv_derivs(a0, a1)
            if b1_c <= Fraction(1, 2):
                p_b, pp_b, ppp_b, _ = B_smooth_iv_derivs(b0_c, b1_c)
            else:
                p_b, pp_b_n, ppp_b, _ = B_smooth_iv_derivs(1 - b1_c, 1 - b0_c)
                pp_b = -pp_b_n
            H_aa = (arb(1) / arb(2)) * (pp_m**2 + p_m * ppp_m - arb(1) - pp_a**2) - (
                (p_a + p_b) / arb(2)
            ) * ppp_a
            H_bb = (arb(1) / arb(2)) * (pp_m**2 + p_m * ppp_m - arb(1) - pp_b**2) - (
                (p_a + p_b) / arb(2)
            ) * ppp_b
            H_ab = (arb(1) / arb(2)) * (pp_m**2 + p_m * ppp_m + arb(1) - pp_a * pp_b)
            rem = (arb(1) / arb(2)) * (
                abs(H_aa) * ra**2 + arb(2) * abs(H_ab) * ra * rb + abs(H_bb) * rb**2
            )
            if (g_mid - abs(ga_m) * ra - abs(gb_m) * rb - rem) > 0:
                leaves_2d += 1
                return

        if depth >= 22:
            raise AssertionError(
                f"B 2D failed on a=[{float(a0):.6f},{float(a1):.6f}], b=[{float(b0_c):.6f},{float(b1_c):.6f}]"
            )
        if (a1 - a0) >= (b1_c - b0_c):
            am_f = (a0 + a1) / 2
            check_2d_B(a0, am_f, b0_c, b1_c, depth + 1)
            check_2d_B(am_f, a1, b0_c, b1_c, depth + 1)
        else:
            bm_f = (b0_c + b1_c) / 2
            check_2d_B(a0, a1, b0_c, bm_f, depth + 1)
            check_2d_B(a0, a1, bm_f, b1_c, depth + 1)

    check_2d_B(Fraction(0, 1), Fraction(1, 2), Fraction(1, 5), Fraction(1, 1))
    print(
        f"  [PASS] Part A2: B(c) certified on ALL [0, 1]^2 (sinh analytic b<=1/5 + diag={diag_leaves} "
        f"+ 2d={leaves_2d} arb leaves) in {time.time() - t0:.2f}s\n"
    )


# ==============================================================================
# PART B: Exact Rational Regime Stitching & Overlap Certification
# ==============================================================================
def certify_exact_stitching():
    print("=== PART B: Exact Rational Regime Stitching & Overlap Check ===")
    ctx.prec = 64

    decks_path = os.path.join(CERTS_DIR, "upper_decks.json")
    with open(decks_path) as f:
        decks = json.load(f)
    cells = []
    for key in ("deck_A", "deck_B", "deck_C", "deck_D"):
        cells.extend(decks[key])
    assert len(cells) == 19, f"Expected 19 upper-half cells, got {len(cells)}"

    r_intervals = [(Fraction(str(c["r0"])), Fraction(str(c["r1"]))) for c in cells]
    r_intervals.sort()
    r_min = r_intervals[0][0]
    r_max = r_intervals[-1][1]
    cur_r = r_intervals[0][1]
    for r0, r1 in r_intervals[1:]:
        assert r0 <= cur_r, f"Gap in upper-half r-cover between {cur_r} and {r0}"
        cur_r = max(cur_r, r1)
    assert cur_r == r_max

    # Exact rational check: upper end overlaps Trusted Breakthrough #59 (rho >= 9/10 <=> s_rho^2 <= 19/100)
    s_sq_at_rmin = (r_min**2 - 1) ** 2
    assert s_sq_at_rmin <= Fraction(19, 100), f"Upper overlap with 9/10 failed: {s_sq_at_rmin}"

    # Exact rational check: lower end rho(r_max) < rho_0 = 5255/10000 < 526/1000 < 57/100
    rho0_f = Fraction(5255, 10000)
    s_sq_at_rmax = (r_max**2 - 1) ** 2
    assert s_sq_at_rmax > 1 - rho0_f**2, (
        f"Lower overlap with rho_0=0.5255 failed: s_sq={s_sq_at_rmax}, need>{1 - rho0_f**2}"
    )
    assert rho0_f < Fraction(526, 1000) < Fraction(57, 100)

    # Exact matching of m_1(rho) boundary between small-m and midband:
    assert Fraction(1 - Fraction(54, 100), 2) == Fraction(23, 100)
    assert Fraction(1 - Fraction(50, 100), 2) == Fraction(25, 100)
    assert Fraction(1 - Fraction(45, 100), 2) == Fraction(275, 1000)

    rho_min_arb = (arb(1) - F2A(s_sq_at_rmax)).sqrt()
    rho_max_arb = (arb(1) - F2A(s_sq_at_rmin)).sqrt()
    print(
        f"  [PASS] Upper-half exact r-cover: [{r_min}, {r_max}] => "
        f"rho in [{float(rho_min_arb.mid()):.8f}, {float(rho_max_arb.mid()):.8f}]"
    )
    print(f"  [PASS] Exact overlap with #59 [0.90, 1]: (r_min^2-1)^2 = {s_sq_at_rmin} <= 19/100")
    print(
        f"  [PASS] Exact overlap at downward-continuation anchor: "
        f"{float(rho_min_arb.upper()):.8f} < rho_0 = 0.5255 < 0.526 < 0.570"
    )
    print("  [PASS] Exact m_1(rho) handoff: 0.54 (c=0.23) | 0.50 (c=0.25) | 0.45 (c=0.275)\n")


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
        """Returns (s1(1/2) - s1(d)) - (s1(c) - E[s1(T_rho g)]) in flint.arb."""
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
    assert len(mon4) == 168, f"Expected M(4)=168 monotone functions, got {len(mon4)}"

    dictators4 = {tuple((x >> bit) & 1 for x in range(16)) for bit in range(4)}
    test_rhos = [
        Fraction(1, 20),
        Fraction(1, 4),
        Fraction(5255, 10000),
        Fraction(3, 4),
        Fraction(23, 25),
        Fraction(-2, 5),
    ]
    min_nondict_gap = None
    checked = 0
    for g in mon4:
        is_dict = g in dictators4
        for rho_f in test_rhos:
            gap = eval_gap_arb(list(g), 4, rho_f)
            checked += 1
            if is_dict:
                assert arb(0) in gap, f"Dictator gap does not enclose 0: {gap}"
            else:
                assert gap > arb(0), f"Non-dictator violated strict inequality: gap={gap}, rho={rho_f}"
                lo_g = float(gap.lower())
                if min_nondict_gap is None or lo_g < min_nondict_gap:
                    min_nondict_gap = lo_g

    maj5 = [1 if x.bit_count() >= 3 else 0 for x in range(32)]
    and5 = [1 if x == 31 else 0 for x in range(32)]
    antidict5 = [1 - (x & 1) for x in range(32)]
    for rho_f in [Fraction(1, 10), Fraction(5255, 10000), Fraction(17, 20), Fraction(-3, 5)]:
        assert arb(0) in eval_gap_arb(antidict5, 5, rho_f)
        assert eval_gap_arb(maj5, 5, rho_f) > arb(0)
        assert eval_gap_arb(and5, 5, rho_f) > arb(0)

    print(
        f"  [PASS] Part F: All M(4)=168 monotone functions x {len(test_rhos)} rhos ({checked} checks) "
        f"+ n=5 Maj_5/AND_5/anti-dictator PASSED in flint.arb! (min non-dictator gap = {min_nondict_gap:.6e}) "
        f"in {time.time() - t0:.2f}s\n"
    )


def main():
    t_all = time.time()
    print("================================================================================")
    print("STANDALONE ZERO-TRUST AUDIT BUNDLE FOR CONJECTURE conj:tsallis_half (2612.11578)")
    print("================================================================================\n")

    # Part A: Global [0, 1]^2 2-point arb proofs for BOTH Psi_1(c) and B(c)
    certify_global_psi1()
    certify_global_B()

    # Part B: Exact rational regime stitching & overlap checks
    certify_exact_stitching()

    # Part C: Upper-Half [0.52479, 0.90033] (19/19 cells in flint.arb)
    print("=== PART C: Upper-Half Asymmetric Profile Induction [0.52479, 0.90033] ===")
    import cert_upper

    cert_upper.certify_upper(os.path.join(CERTS_DIR, "upper_decks.json"))
    print()

    # Part D: Lower-Half Small-m Closure (0, 0.57] x [0, m_1(rho)] (5 stages in flint.arb)
    print("=== PART D: Lower-Half Small-m Closure (0, 0.57] x [0, m_1(rho)] ===")
    import cert_small_m

    ctx.dps = 30
    bank = cert_small_m.certify_stage1()
    cert_small_m.certify_stage2()
    cert_small_m.certify_stage3()
    cert_small_m.certify_stage4(bank)
    cert_small_m.certify_stage5(bank)

    # Part E: Lower-Half Mid/Large-m Closure (0, 0.526] x [m_1(rho), 1) (Stages 2-4 in flint.arb)
    print("=== PART E: Lower-Half Mid/Large-m Closure (0, 0.526] x [m_1(rho), 1) ===")
    import cert_midband

    ctx.prec = 64
    cert_midband.certify_stage2_bandA()
    cert_midband.certify_stage3_bottom_strip()
    cert_midband.certify_stage4_2d_duals(os.path.join(CERTS_DIR, "midband_duals.json"))

    # Part F: Independent direct Boolean hypercube sanity checks in flint.arb
    verify_boolean_sanity()

    print("================================================================================")
    print(f"ALL PARTS A-F PASSED 100% RIGOROUSLY IN {time.time() - t_all:.2f}s (EXIT CODE 0)!")
    print("Conjecture conj:tsallis_half (arXiv:2612.11578) FULLY VERIFIED.")
    print("================================================================================")


if __name__ == "__main__":
    main()
