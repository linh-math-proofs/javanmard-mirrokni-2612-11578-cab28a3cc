"""
100% Rigorous python-flint (arb) Interval-Arithmetic Verifier for Upper-Half Anchor Decks
of Conjecture conj:tsallis_half (arXiv:2612.11578).

ZERO float-grid trust. Every single condition (S1)-(S7), kernel positivity, exact rational
linkage, and contiguous coverage from rho_min up to >= 9/10 is certified across the ENTIRE
continuous domain via outward-rounded ball arithmetic (flint.arb, 64-bit precision) and
exact nonsingular corner factorizations.
"""
import argparse
import itertools
import json
import math
import os
import time
from fractions import Fraction
from flint import arb, arb_poly, ctx

ctx.prec = 64

# =============================================================================
# 1st-Order Rigorous Taylor Model (TM3) in arb for O(w^2) Enclosures
# =============================================================================

class TM3:
    """
    Rigorous 1st-order Taylor model in 3 variables on symmetric centered intervals (r0, r1, r2):
      f(x) in c0 + g0*(x0 - m0) + g1*(x1 - m1) + g2*(x2 - m2) + rem
    Uses exact algebraic remainder identities for inv() and sqrt():
      1/(c + d) = 1/c - d/c^2 + d^2/(c^2*(c + d))
      sqrt(c + d) = s + d/(2s) - d^2/(2s*(sqrt(c + d) + s)^2)
    """
    __slots__ = ("c0", "g0", "g1", "g2", "rem", "r0", "r1", "r2")
    def __init__(self, c0, g0, g1, g2, rem, r0, r1, r2):
        self.c0 = c0; self.g0 = g0; self.g1 = g1; self.g2 = g2
        self.rem = rem; self.r0 = r0; self.r1 = r1; self.r2 = r2

    @staticmethod
    def var(m: arb, rads, idx: int):
        z = arb(0); o = arb(1)
        r0, r1, r2 = rads
        if idx == 0: return TM3(m, o, z, z, z, r0, r1, r2)
        if idx == 1: return TM3(m, z, o, z, z, r0, r1, r2)
        return TM3(m, z, z, o, z, r0, r1, r2)

    def delta(self) -> arb:
        return self.g0 * self.r0 + self.g1 * self.r1 + self.g2 * self.r2 + self.rem

    def bound(self) -> arb:
        return self.c0 + self.delta()

    def __add__(self, o):
        if isinstance(o, TM3):
            return TM3(self.c0 + o.c0, self.g0 + o.g0, self.g1 + o.g1, self.g2 + o.g2,
                       self.rem + o.rem, self.r0, self.r1, self.r2)
        if isinstance(o, (arb, int, float)):
            return TM3(self.c0 + o, self.g0, self.g1, self.g2, self.rem, self.r0, self.r1, self.r2)
        return NotImplemented

    def __radd__(self, o):
        if isinstance(o, (arb, int, float)):
            return TM3(self.c0 + o, self.g0, self.g1, self.g2, self.rem, self.r0, self.r1, self.r2)
        return NotImplemented

    def __sub__(self, o):
        if isinstance(o, TM3):
            return TM3(self.c0 - o.c0, self.g0 - o.g0, self.g1 - o.g1, self.g2 - o.g2,
                       self.rem - o.rem, self.r0, self.r1, self.r2)
        if isinstance(o, (arb, int, float)):
            return TM3(self.c0 - o, self.g0, self.g1, self.g2, self.rem, self.r0, self.r1, self.r2)
        return NotImplemented

    def __rsub__(self, o):
        if isinstance(o, (arb, int, float)):
            return TM3(o - self.c0, -self.g0, -self.g1, -self.g2, -self.rem, self.r0, self.r1, self.r2)
        return NotImplemented

    def __neg__(self):
        return TM3(-self.c0, -self.g0, -self.g1, -self.g2, -self.rem, self.r0, self.r1, self.r2)

    def __mul__(self, o):
        if isinstance(o, TM3):
            dA = self.delta()
            dB = o.delta()
            rem = self.c0 * o.rem + o.c0 * self.rem + dA * dB
            return TM3(
                self.c0 * o.c0,
                self.c0 * o.g0 + o.c0 * self.g0,
                self.c0 * o.g1 + o.c0 * self.g1,
                self.c0 * o.g2 + o.c0 * self.g2,
                rem, self.r0, self.r1, self.r2,
            )
        if isinstance(o, (arb, int, float)):
            return TM3(self.c0 * o, self.g0 * o, self.g1 * o, self.g2 * o, self.rem * o,
                       self.r0, self.r1, self.r2)
        return NotImplemented

    def __rmul__(self, o):
        if isinstance(o, (arb, int, float)):
            return TM3(self.c0 * o, self.g0 * o, self.g1 * o, self.g2 * o, self.rem * o,
                       self.r0, self.r1, self.r2)
        return NotImplemented

    def inv(self):
        d = self.delta()
        R = self.c0 + d
        ic = arb(1) / self.c0
        ic2 = ic * ic
        rem = -self.rem * ic2 + (d * d) * ic2 / R
        return TM3(ic, -self.g0 * ic2, -self.g1 * ic2, -self.g2 * ic2, rem, self.r0, self.r1, self.r2)

    def __truediv__(self, o):
        if isinstance(o, TM3):
            return self * o.inv()
        if isinstance(o, (arb, int, float)):
            return self * (arb(1) / o)
        return NotImplemented

    def __rtruediv__(self, o):
        if isinstance(o, (arb, int, float)):
            return o * self.inv()
        return NotImplemented

    def sqrt(self):
        d = self.delta()
        R = self.c0 + d
        s = self.c0.sqrt()
        sR = R.sqrt()
        inv2s = arb(1) / (arb(2) * s)
        ss = sR + s
        rem = self.rem * inv2s - (d * d) * inv2s / (ss * ss)
        return TM3(s, self.g0 * inv2s, self.g1 * inv2s, self.g2 * inv2s, rem, self.r0, self.r1, self.r2)

# =============================================================================
# Exact Rational -> arb Conversion Helpers
# =============================================================================

def to_frac(val):
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, str):
        return Fraction(val)
    # Use str(val) so JSON decimal literals like 1.3545 become exact rationals 13545/10000
    return Fraction(str(val))

def frac_to_arb(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)

def make_interval(lo: Fraction, hi: Fraction) -> arb:
    """Exact rigorous arb ball enclosing [lo, hi]."""
    mid_f = (lo + hi) / 2
    rad_f = (hi - lo) / 2
    a_lo = frac_to_arb(lo)
    a_hi = frac_to_arb(hi)
    # Build ball directly from [a_lo, a_hi] via union (arb.union guarantees enclosure)
    return a_lo.union(a_hi)

def arb_gt_zero(x: arb) -> bool:
    return bool(x > 0)

def arb_ge_zero(x: arb) -> bool:
    return bool(x >= 0)

def arb_le_zero(x: arb) -> bool:
    return bool(x <= 0)

def arb_lt_zero(x: arb) -> bool:
    return bool(x < 0)

# =============================================================================
# Divided-Difference 7-Tuple (DD3) and 3-Tuple (DD2) Algebras in arb
# =============================================================================

class DD3:
    """Exact 3-node divided-difference tuple (v0, v1, v2; d01, d02, d12; d012) in arb."""
    __slots__ = ("v0", "v1", "v2", "d01", "d02", "d12", "d012")
    def __init__(self, v0, v1, v2, d01, d02, d12, d012):
        self.v0 = v0; self.v1 = v1; self.v2 = v2
        self.d01 = d01; self.d02 = d02; self.d12 = d12
        self.d012 = d012

    @staticmethod
    def const(c: arb):
        z = arb(0)
        return DD3(c, c, c, z, z, z, z)

    def __add__(self, other):
        if isinstance(other, DD3):
            return DD3(self.v0 + other.v0, self.v1 + other.v1, self.v2 + other.v2,
                       self.d01 + other.d01, self.d02 + other.d02, self.d12 + other.d12,
                       self.d012 + other.d012)
        return DD3(self.v0 + other, self.v1 + other, self.v2 + other,
                   self.d01, self.d02, self.d12, self.d012)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if isinstance(other, DD3):
            return DD3(self.v0 - other.v0, self.v1 - other.v1, self.v2 - other.v2,
                       self.d01 - other.d01, self.d02 - other.d02, self.d12 - other.d12,
                       self.d012 - other.d012)
        return DD3(self.v0 - other, self.v1 - other, self.v2 - other,
                   self.d01, self.d02, self.d12, self.d012)

    def __rsub__(self, other):
        return DD3(other - self.v0, other - self.v1, other - self.v2,
                   -self.d01, -self.d02, -self.d12, -self.d012)

    def __neg__(self):
        return DD3(-self.v0, -self.v1, -self.v2, -self.d01, -self.d02, -self.d12, -self.d012)

    def __mul__(self, other):
        if isinstance(other, DD3):
            return DD3(
                self.v0 * other.v0,
                self.v1 * other.v1,
                self.v2 * other.v2,
                self.v0 * other.d01 + self.d01 * other.v1,
                self.v0 * other.d02 + self.d02 * other.v2,
                self.v1 * other.d12 + self.d12 * other.v2,
                self.v0 * other.d012 + self.d01 * other.d12 + self.d012 * other.v2,
            )
        return DD3(self.v0 * other, self.v1 * other, self.v2 * other,
                   self.d01 * other, self.d02 * other, self.d12 * other, self.d012 * other)

    def __rmul__(self, other):
        return self.__mul__(other)

    def inv(self):
        r0 = arb(1) / self.v0
        r1 = arb(1) / self.v1
        r2 = arb(1) / self.v2
        d01 = -self.d01 * r0 * r1
        d02 = -self.d02 * r0 * r2
        d12 = -self.d12 * r1 * r2
        d012 = -r0 * (self.d01 * d12 + self.d012 * r2)
        return DD3(r0, r1, r2, d01, d02, d12, d012)

    def sqrt(self):
        s0 = self.v0.sqrt()
        s1 = self.v1.sqrt()
        s2 = self.v2.sqrt()
        d01 = self.d01 / (s0 + s1)
        d02 = self.d02 / (s0 + s2)
        d12 = self.d12 / (s1 + s2)
        d012 = (self.d012 - d01 * d12) / (s0 + s2)
        return DD3(s0, s1, s2, d01, d02, d12, d012)


class DD2:
    """Exact 2-node divided-difference tuple (v0, v1; d01) in arb."""
    __slots__ = ("v0", "v1", "d01")
    def __init__(self, v0, v1, d01):
        self.v0 = v0; self.v1 = v1; self.d01 = d01

    def __add__(self, other):
        if isinstance(other, DD2):
            return DD2(self.v0 + other.v0, self.v1 + other.v1, self.d01 + other.d01)
        return DD2(self.v0 + other, self.v1 + other, self.d01)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if isinstance(other, DD2):
            return DD2(self.v0 - other.v0, self.v1 - other.v1, self.d01 - other.d01)
        return DD2(self.v0 - other, self.v1 - other, self.d01)

    def __rsub__(self, other):
        return DD2(other - self.v0, other - self.v1, -self.d01)

    def __mul__(self, other):
        if isinstance(other, DD2):
            return DD2(self.v0 * other.v0, self.v1 * other.v1,
                       self.v0 * other.d01 + self.d01 * other.v1)
        return DD2(self.v0 * other, self.v1 * other, self.d01 * other)

    def __rmul__(self, other):
        return self.__mul__(other)

    def inv(self):
        r0 = arb(1) / self.v0
        r1 = arb(1) / self.v1
        return DD2(r0, r1, -self.d01 * r0 * r1)

    def sqrt(self):
        s0 = self.v0.sqrt()
        s1 = self.v1.sqrt()
        return DD2(s0, s1, self.d01 / (s0 + s1))

# =============================================================================
# Kernel Positivity Check
# =============================================================================

def verify_kernel_positivity(L_G: arb, U_G: arb, V_G: arb) -> bool:
    """Certify lambda_G(h) = L_G + U_G*h + V_G*h^2 > 0 for all h in [0, 1]."""
    n = 16
    for k in range(n):
        h = make_interval(Fraction(k, n), Fraction(k + 1, n))
        lam = L_G + h * (U_G + V_G * h)
        if not arb_gt_zero(lam):
            return False
    return True

# =============================================================================
# (S1) Rigorous 3-Box Divided-Difference Branch-and-Bound in arb
# =============================================================================

def eval_case1(u: arb, v: arb, d: arb, alpha: arb, Lam: arb, mu: arb,
               L_G: arb, U_G: arb, V_G: arb, beta: arb):
    """
    Case 1: p0 = v^2 u^2, p1 = v^2 on (u, v, d) in [0, 1] x [0, 13/16] x [d0, d1].
    Returns (Z1, E1_tilde), certifying K_mid = Z1/v > 0 and Delta_mid = v * E1_tilde > 0.
    """
    one = arb(1)
    two = arb(2)
    g0 = two * L_G
    u2 = u * u
    om_u = one - u2
    w_sq = u2 + d * om_u
    t_sq = one - d * om_u
    w_s = w_sq.sqrt()
    t_s = t_sq.sqrt()
    v2 = v * v
    s2 = arb(4) * d * (one - d)

    def phi_at_mid(m_sq: arb, m_s: arb):
        # Nodes (u^2, m_sq, 1); sqb = sqrt(b)
        d01 = one / (u + m_s)
        d02 = one / (u + one)
        d12 = one / (m_s + one)
        d012 = -(d01 * d12) / (u + one)
        sqb = DD3(u, m_s, one, d01, d02, d12, d012)
        b_dd = DD3(u2, m_sq, one, one, one, one, arb(0))
        y_dd = v * sqb
        g2_dd = one - v2 * b_dd  # Exact 1 - y^2 = 1 - v^2 b (zero squaring blowup!)
        g_dd = g2_dd.sqrt()
        yg_dd = y_dd * g_dd
        h_dd = two * yg_dd
        lam_dd = L_G + h_dd * (U_G + V_G * h_dd)
        eta_dd = (one + h_dd * lam_dd).inv()
        inv_1pg = (one + g_dd).inv()
        glam_dd = g_dd * lam_dd
        # M_mid(y) = eta * [-2 + 2*L_G*y/(1+g) - 4*g^2*(U_G + 2*V_G*y*g) + 2*(y + g*lam)/(1+g) + 4*L_G*g*lam]
        M_dd = eta_dd * (
            arb(-2)
            + (two * L_G) * (y_dd * inv_1pg)
            - arb(4) * g2_dd * (U_G + (two * V_G) * yg_dd)
            + two * ((y_dd + glam_dd) * inv_1pg)
            + (arb(4) * L_G) * glam_dd
        )
        phi_dd = (b_dd * sqb) * M_dd
        return phi_dd, M_dd

    phi_w, M_w = phi_at_mid(w_sq, w_s)
    phi_t, _ = phi_at_mid(t_sq, t_s)

    Z1 = (phi_w.d012 + phi_t.d012) / arb(8)
    F1 = phi_w.d02
    g0b = g0 + beta
    Sigma1 = alpha * (g0b - v * M_w.v2) + (one - alpha) * u2 * (g0b - (v * u) * M_w.v0)
    E1 = Z1 * Sigma1 + (Lam * s2 * v * (om_u * om_u)) * (Z1 * Z1) - (mu / (g0 * g0)) * v * (F1 * F1)
    return Z1, E1


def eval_case2(u: arb, v: arb, d: arb, alpha: arb, Lam: arb, mu: arb,
               L_G: arb, U_G: arb, V_G: arb, beta: arb, has_beta: bool):
    """
    Case 2: p0 = 1 - v^2, p1 = 1 - v^2 u^2 on (u, v, d) in [0, 1] x [0, 13/16] x [d0, d1].
    If beta == 0: returns (Z2, E2) where Delta_mid = v^{-2} E2.
    If beta > 0:  returns (Z2, E2_tilde) where Delta_mid = v^{-3} E2_tilde.
    """
    one = arb(1)
    two = arb(2)
    g0 = two * L_G
    u2 = u * u
    om_u = one - u2
    w_sq = u2 + d * om_u
    t_sq = one - d * om_u
    w_s = w_sq.sqrt()
    t_s = t_sq.sqrt()
    v2 = v * v
    s2 = arb(4) * d * (one - d)

    def chi_at_mid(m_sq: arb, m_s: arb):
        d01 = one / (u + m_s)
        d02 = one / (u + one)
        d12 = one / (m_s + one)
        d012 = -(d01 * d12) / (u + one)
        sqb = DD3(u, m_s, one, d01, d02, d12, d012)
        b_dd = DD3(u2, m_sq, one, one, one, one, arb(0))
        y_dd = v * sqb
        g2_dd = one - v2 * b_dd
        g_dd = g2_dd.sqrt()
        h_dd = two * (y_dd * g_dd)
        lam_dd = L_G + h_dd * (U_G + V_G * h_dd)
        eta_dd = (one + h_dd * lam_dd).inv()
        a_dd = one - y_dd * (one + g_dd).inv()
        R_dd = two * (g_dd * a_dd) * (g_dd + y_dd * lam_dd) * eta_dd
        chi_dd = sqb * R_dd
        return chi_dd, R_dd

    chi_w, R_w = chi_at_mid(w_sq, w_s)
    chi_t, _ = chi_at_mid(t_sq, t_s)

    Z2 = -(chi_w.d012 + chi_t.d012) / arb(8)
    F2 = chi_w.d02
    Sigma2 = alpha * u * R_w.v0 + (one - alpha) * R_w.v2
    th_num = v + F2 / g0
    if not has_beta:
        E2 = Z2 * (Sigma2 + (Lam * s2 * (om_u * om_u)) * Z2) - mu * (th_num * th_num)
    else:
        p_lin = one - v2 * (alpha * u2 + (one - alpha))
        E2 = Z2 * (v * Sigma2 + beta * p_lin + (Lam * s2 * v * (om_u * om_u)) * Z2) - mu * v * (th_num * th_num)
    return Z2, E2


def eval_case3(l, u, d, alpha: arb, Lam: arb, mu: arb,
               L_G: arb, U_G: arb, V_G: arb, beta: arb):
    """
    Case 3: p0 = l^2, p1 = 1 - u^2 on (l, u, d) in [0, 19/32]^2 x [d0, d1].
    Uses exact divided-difference cancellation of d in D_mid = (1/2) d z Y_3,
    K_mid = Y_3 / (8(1-d)z), eliminating small-d cancellation at high rho!
    Returns (Y_3, E_3) certifying Y_3 > 0 (hence D_mid > 0) and Delta_mid = E_3 > 0.
    """
    one = arb(1)
    two = arb(2)
    g0 = two * L_G
    l2 = l * l
    u2 = u * u
    z = one - l2 - u2
    dz = d * z
    lp = (l2 + dz).sqrt()
    up = (u2 + dz).sqrt()
    s2 = arb(4) * d * (one - d)

    def eval_N_dd(a0, a1):
        y = DD2(a0, a1, one)
        g = (one - y * y).sqrt()
        h = two * (y * g)
        lam = L_G + h * (U_G + V_G * h)
        eta = (one + h * lam).inv()
        a_y = one - y * (one + g).inv()
        return two * a_y * (y + g * lam) * eta

    def eval_R_dd(a0, a1):
        y = DD2(a0, a1, one)
        g = (one - y * y).sqrt()
        h = two * (y * g)
        lam = L_G + h * (U_G + V_G * h)
        eta = (one + h * lam).inv()
        a_y = one - y * (one + g).inv()
        return two * (g * a_y) * (g + y * lam) * eta

    N_dd = eval_N_dd(l, lp)
    R_dd = eval_R_dd(u, up)

    Y3 = N_dd.v1 + (l2 * N_dd.d01) / (l + lp) + (R_dd.v1 + u * R_dd.d01) / (u + up)
    K_mid = Y3 / (arb(8) * (one - d) * z)
    uRu = u * R_dd.v0
    l2Nl = l2 * N_dd.v0
    Theta = one - (uRu - l2Nl) / (g0 * z)
    S_tilde = alpha * uRu + (one - alpha) * l2Nl + beta * (alpha * (one - u2) + (one - alpha) * l2)
    E3 = K_mid * (S_tilde + (Lam * s2 * (z * z)) * K_mid) - mu * (Theta * Theta)
    return Y3, E3


def verify_s1_box(eval_fn, box_init, max_leaves=150000):
    """
    Adaptive 3D 1st-order Taylor-model (TM3) branch-and-bound in arb certifying
    both components (c1, c2) > 0 on box_init = [(a0, b0), (a1, b1), (a2, b2)] of Fractions.
    """
    stack = [box_init]
    leaves = 0
    min_c1 = float("inf")
    min_c2 = float("inf")
    while stack:
        box = stack.pop()
        m0 = frac_to_arb((box[0][0] + box[0][1]) / 2)
        m1 = frac_to_arb((box[1][0] + box[1][1]) / 2)
        m2 = frac_to_arb((box[2][0] + box[2][1]) / 2)
        r0 = make_interval(box[0][0], box[0][1]) - m0
        r1 = make_interval(box[1][0], box[1][1]) - m1
        r2 = make_interval(box[2][0], box[2][1]) - m2
        rads = (r0, r1, r2)

        t1, t2 = eval_fn(TM3.var(m0, rads, 0), TM3.var(m1, rads, 1), TM3.var(m2, rads, 2))
        b1 = t1.bound()
        b2 = t2.bound()
        ok1 = arb_gt_zero(b1)
        ok2 = arb_gt_zero(b2)
        if ok1 and ok2:
            leaves += 1
            lo1 = float(b1.lower()); lo2 = float(b2.lower())
            if lo1 < min_c1: min_c1 = lo1
            if lo2 < min_c2: min_c2 = lo2
            continue

        # Fail-fast midpoint check
        if arb_le_zero(t1.c0) or arb_le_zero(t2.c0):
            return False, leaves, (float(t1.c0.mid()), float(t2.c0.mid())), box

        if leaves + len(stack) > max_leaves:
            return False, leaves, (min_c1, min_c2), box

        tf = t2 if not ok2 else t1
        e0 = float(abs(tf.g0 * r0).upper())
        e1 = float(abs(tf.g1 * r1).upper())
        e2 = float(abs(tf.g2 * r2).upper())
        w = [float(box[i][1] - box[i][0]) for i in range(3)]
        if math.isfinite(e0) and math.isfinite(e1) and math.isfinite(e2):
            # Linear error + small width tie-breaker for stationary points
            s0 = e0 + 0.02 * w[0]
            s1 = e1 + 0.02 * w[1]
            s2 = e2 + 0.02 * w[2]
            dim = 0
            best_s = s0
            if s1 > best_s:
                dim = 1; best_s = s1
            if s2 > best_s:
                dim = 2
        else:
            dim = 0
            if w[1] > w[dim]: dim = 1
            if w[2] > w[dim]: dim = 2

        a, b = box[dim]
        mid = (a + b) / 2
        left = list(box); left[dim] = (a, mid)
        right = list(box); right[dim] = (mid, b)
        stack.append(right)
        stack.append(left)
    return True, leaves, (min_c1, min_c2), None


def verify_s1(cell_arb, cell_frac):
    d0, d1 = cell_frac["d0"], cell_frac["d1"]
    alpha, Lam, mu = cell_arb["alpha"], cell_arb["Lam"], cell_arb["mu"]
    L_G, U_G, V_G, beta = cell_arb["L_G"], cell_arb["U_G"], cell_arb["V_G"], cell_arb["beta"]
    has_beta = cell_frac["beta"] > 0

    box12 = [(Fraction(0), Fraction(1)), (Fraction(0), Fraction(13, 16)), (d0, d1)]
    box3 = [(Fraction(0), Fraction(19, 32)), (Fraction(0), Fraction(19, 32)), (d0, d1)]

    ok1, l1, m1, fail1 = verify_s1_box(
        lambda u, v, d: eval_case1(u, v, d, alpha, Lam, mu, L_G, U_G, V_G, beta),
        box12
    )
    if not ok1:
        return False, {"case": 1, "leaves": l1, "min": m1, "fail_box": str(fail1)}

    ok2, l2, m2, fail2 = verify_s1_box(
        lambda u, v, d: eval_case2(u, v, d, alpha, Lam, mu, L_G, U_G, V_G, beta, has_beta),
        box12
    )
    if not ok2:
        return False, {"case": 2, "leaves": l2, "min": m2, "fail_box": str(fail2)}

    ok3, l3, m3, fail3 = verify_s1_box(
        lambda l, u, d: eval_case3(l, u, d, alpha, Lam, mu, L_G, U_G, V_G, beta),
        box3
    )
    if not ok3:
        return False, {"case": 3, "leaves": l3, "min": m3, "fail_box": str(fail3)}

    return True, {
        "leaves": l1 + l2 + l3,
        "leaves_split": (l1, l2, l3),
        "min_Z": min(m1[0], m2[0], m3[0]),
        "min_E": min(m1[1], m2[1], m3[1]),
    }

# =============================================================================
# Polynomial Representation & Exact Cancellation-Free Taylor Derivatives
# =============================================================================

def horner_arb(coeffs, x: arb) -> arb:
    """Evaluate sum_{k=0}^{n} coeffs[k] * x^k via Horner."""
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc

def build_B_poly_derivs(coefs_1e9):
    """
    Given integer c_1, ..., c_d (scaled by 10^9) for P(m) = 1 + sum c_j m^j,
    build exact arb_poly objects for P(m), P'(m), and B(m) = (1 - m^2) P(m),
    plus precomputed binomial table for exact midpoint-shifted evaluation in (S3).
    """
    scale = arb(10**9)
    P_c = [arb(1)] + [arb(c) / scale for c in coefs_1e9]
    Pp_c = [arb(j) * P_c[j] for j in range(1, len(P_c))]

    degP = len(P_c) - 1
    degB = degP + 2
    B_c = [arb(0)] * (degB + 1)
    for j, c in enumerate(P_c):
        B_c[j] = B_c[j] + c
        B_c[j + 2] = B_c[j + 2] - c

    B_poly = arb_poly(B_c)
    binom = [[arb(0)] * (degB + 1) for _ in range(degB + 1)]
    for n in range(degB + 1):
        binom[n][0] = arb(1)
        for k in range(1, n + 1):
            binom[n][k] = binom[n - 1][k - 1] + binom[n - 1][k]

    return P_c, Pp_c, B_c, (B_poly, binom, degB)

def eval_B_C_A_pair(B_data, m0: arb, dm: arb, x_I: arb, x_0: arb):
    """
    Compute BOTH box (m0+dm, x_I) and midpoint (m0, x_0) values of
    (B, C, A, dB_dm, dC_dm, dC_dx, dA_dm, dA_dx) using ONE single arb_poly Taylor shift at m0!
    At dm = 0, a_j(m0) is simply s[j] (zero nested loop!).
    """
    B_poly, binom, n = B_data
    B_sh = B_poly(arb_poly([m0, arb(1)]))
    s = [B_sh[k] for k in range(n + 1)]

    # Midpoint evaluation at (m0, x_0): a_vals_0 = s!
    x0_2 = x_0 * x_0
    B0_0 = s[0]
    C_0 = arb(0)
    top_odd = n if n % 2 == 1 else n - 1
    for j in range(top_odd, 0, -2):
        C_0 = C_0 * x0_2 + s[j]
    A_0 = arb(0)
    top_even = n if n % 2 == 0 else n - 1
    for j in range(top_even, 1, -2):
        A_0 = A_0 * x0_2 + s[j]
    A_0 = -A_0

    # Box evaluation at (m0 + dm, x_I)
    a_vals = []
    for j in range(n + 1):
        acc = arb(0)
        for k in range(n, j - 1, -1):
            acc = acc * dm + binom[k][j] * s[k]
        a_vals.append(acc)

    x2 = x_I * x_I
    B0 = a_vals[0]
    dB_dm = a_vals[1]

    C = arb(0); dC_dm = arb(0); dC_dx_div_x = arb(0)
    for j in range(top_odd, 0, -2):
        C = C * x2 + a_vals[j]
        term_dm = arb(j + 1) * a_vals[j + 1] if j + 1 <= n else arb(0)
        dC_dm = dC_dm * x2 + term_dm
        if j >= 3:
            dC_dx_div_x = dC_dx_div_x * x2 + arb(j - 1) * a_vals[j]
    dC_dx = x_I * dC_dx_div_x

    A = arb(0); dA_dm = arb(0); dA_dx_div_x = arb(0)
    for j in range(top_even, 1, -2):
        A = A * x2 + a_vals[j]
        term_dm = arb(j + 1) * a_vals[j + 1] if j + 1 <= n else arb(0)
        dA_dm = dA_dm * x2 + term_dm
        if j >= 4:
            dA_dx_div_x = dA_dx_div_x * x2 + arb(j - 2) * a_vals[j]
    A = -A
    dA_dm = -dA_dm
    dA_dx = -x_I * dA_dx_div_x

    return (B0_0, C_0, A_0), (B0, C, A, dB_dm, dC_dm, dC_dx, dA_dm, dA_dx)

# =============================================================================
# (S2) Rigorous Verification of P(m) > 0 on [-1, 1]
# =============================================================================

def verify_s2(P_c, Pp_c):
    P_poly = arb_poly(P_c)
    stack = [(Fraction(-1), Fraction(1))]
    leaves = 0
    min_P = float("inf")
    while stack:
        a, b = stack.pop()
        m_I = make_interval(a, b)
        mid = frac_to_arb((a + b) / 2)
        dm = m_I - mid
        P_sh = P_poly(arb_poly([mid, arb(1)]))
        P_val = P_sh(dm)
        if arb_gt_zero(P_val):
            leaves += 1
            min_P = min(min_P, float(P_val.lower()))
            continue
        p0 = P_sh[0]
        if arb_le_zero(p0) or leaves + len(stack) > 5000:
            return False, leaves, float(p0.mid())
        m = (a + b) / 2
        stack.append((m, b))
        stack.append((a, m))
    return True, leaves, min_P

# =============================================================================
# (S3) Rigorous Verification on ALL (r, m, x) in [r0, r1] x Omega
# =============================================================================

def get_omega_trapezoids(b_kind: str):
    """
    Exact rational piecewise-linear boundary of Omega = {(m, x) : m in [-1,1], 0 <= x <= b(m)}.
    Returns list of (mL, mR, u0, u1) where b(m) = u0 + u1 * m on [mL, mR].
    """
    if b_kind == "b4":
        knots = [
            (Fraction(-1), Fraction(0)),
            (Fraction(-7, 8), Fraction(1, 8)),
            (Fraction(-3, 8), Fraction(3, 8)),
            (Fraction(3, 8), Fraction(3, 8)),
            (Fraction(7, 8), Fraction(1, 8)),
            (Fraction(1), Fraction(0)),
        ]
    elif b_kind == "b5":
        knots = [
            (Fraction(-1), Fraction(0)),
            (Fraction(-15, 16), Fraction(1, 16)),
            (Fraction(-5, 8), Fraction(1, 4)),
            (Fraction(0), Fraction(3, 8)),
            (Fraction(5, 8), Fraction(1, 4)),
            (Fraction(15, 16), Fraction(1, 16)),
            (Fraction(1), Fraction(0)),
        ]
    elif b_kind == "b6":
        knots = [
            (Fraction(-1), Fraction(0)),
            (Fraction(-31, 32), Fraction(1, 32)),
            (Fraction(-25, 32), Fraction(5, 32)),
            (Fraction(-5, 16), Fraction(5, 16)),
            (Fraction(5, 16), Fraction(5, 16)),
            (Fraction(25, 32), Fraction(5, 32)),
            (Fraction(31, 32), Fraction(1, 32)),
            (Fraction(1), Fraction(0)),
        ]
    else:
        raise ValueError(f"Unknown b_kind: {b_kind}")
    traps = []
    for (mL, yL), (mR, yR) in zip(knots[:-1], knots[1:]):
        u1 = (yR - yL) / (mR - mL)
        u0 = yL - u1 * mL
        traps.append((mL, mR, u0, u1))
    return traps


def verify_s3(a_polys, cell_arb, cell_frac, b_kind: str):
    """
    Certify on ALL (r, m, x) in [r0, r1] x Omega:
      (a) 1 - ((r1 - 1)/L_G) * C_mid(m, x) > 0
      (b) Either A_mid(m, x) <= 0, OR
          mu*(1+r)^2*(1 - ((r-1)/L_G)*C_mid)^2 - A_mid * Q(r, m, x) > 0.
    For beta == 0: by exact s_rho-concavity of (1+r)*(1 - ((r-1)/L_G)*C_mid),
      checking r in {r0, r1} rigorously proves ALL r in [r0, r1].
    For beta > 0: directly certifies over the continuous 3D domain [r0, r1] x Omega
      with arb interval r_I and mean-value enclosure in (r, s, t)!
    """
    r0_f, r1_f = cell_frac["r0"], cell_frac["r1"]
    r0_a, r1_a = cell_arb["r0"], cell_arb["r1"]
    alpha, Lam, mu = cell_arb["alpha"], cell_arb["Lam"], cell_arb["mu"]
    L_G, beta = cell_arb["L_G"], cell_arb["beta"]
    has_beta = cell_frac["beta"] > 0
    two_a_m1 = arb(2) * alpha - arb(1)
    lam_m1 = Lam - arb(1)
    k1 = (r1_a - arb(1)) / L_G
    half = arb(1) / arb(2)

    def eval_F_val(r: arb, m: arb, x: arb, B0: arb, C: arb, A: arb):
        rm1 = r - arb(1)
        rp1 = r + arb(1)
        gam = rp1 * (arb(1) - (rm1 / L_G) * C)
        rhs = mu * (gam * gam)
        p_lin = half * (arb(1) + m + two_a_m1 * x)
        Q = B0 + (beta / rm1) * p_lin + two_a_m1 * x * C + lam_m1 * (x * x) * A
        return rhs - A * Q

    def eval_F_grad(r: arb, m: arb, x: arb, box_vals):
        B0, C, A, dB_dm, dC_dm, dC_dx, dA_dm, dA_dx = box_vals
        rm1 = r - arb(1)
        rp1 = r + arb(1)
        k = rm1 / L_G
        gam = rp1 * (arb(1) - k * C)
        p_lin = half * (arb(1) + m + two_a_m1 * x)
        inv_rm1 = arb(1) / rm1
        Q = B0 + beta * inv_rm1 * p_lin + two_a_m1 * x * C + lam_m1 * (x * x) * A

        dQ_dm = dB_dm + (beta * inv_rm1 * half) + two_a_m1 * x * dC_dm + lam_m1 * (x * x) * dA_dm
        dQ_dx = (beta * inv_rm1 * half * two_a_m1) + two_a_m1 * (C + x * dC_dx) + lam_m1 * (arb(2) * x * A + (x * x) * dA_dx)

        drhs_dC = arb(2) * mu * gam * rp1 * (-k)
        dF_dm = drhs_dC * dC_dm - (dA_dm * Q + A * dQ_dm)
        dF_dx = drhs_dC * dC_dx - (dA_dx * Q + A * dQ_dx)

        dgam_dr = arb(1) - (arb(2) * r * C) / L_G
        drhs_dr = arb(2) * mu * gam * dgam_dr
        dQ_dr = -beta * (inv_rm1 * inv_rm1) * p_lin
        dF_dr = drhs_dr - A * dQ_dr
        return dF_dr, dF_dm, dF_dx

    traps = get_omega_trapezoids(b_kind)
    total_leaves = 0
    min_s3 = float("inf")
    min_pos1 = float("inf")

    for (mL, mR, u0, u1) in traps:
        dm_span = frac_to_arb(mR - mL)
        u0_a, u1_a = frac_to_arb(u0), frac_to_arb(u1)
        mL_a = frac_to_arb(mL)

        if has_beta:
            stack = [(r0_f, r1_f, Fraction(0), Fraction(1), Fraction(0), Fraction(1))]
        else:
            stack = [(None, None, Fraction(0), Fraction(1), Fraction(0), Fraction(1))]

        while stack:
            r_lo, r_hi, s_lo, s_hi, t_lo, t_hi = stack.pop()
            s_I = make_interval(s_lo, s_hi)
            t_I = make_interval(t_lo, t_hi)
            s_mid = frac_to_arb((s_lo + s_hi) / 2)
            t_mid = frac_to_arb((t_lo + t_hi) / 2)
            ds = s_I - s_mid
            dt = t_I - t_mid

            m_I = mL_a + dm_span * s_I
            b_I = u0_a + u1_a * m_I
            x_I = t_I * b_I

            m_0 = mL_a + dm_span * s_mid
            dm_I = dm_span * ds
            b_0 = u0_a + u1_a * m_0
            x_0 = t_mid * b_0

            # SINGLE polynomial Taylor shift per leaf!
            (B0_0, C_0, A_0), box_vals = eval_B_C_A_pair(a_polys, m_0, dm_I, x_I, x_0)
            _, _, _, _, dC_dm, dC_dx, dA_dm, dA_dx = box_vals

            dx_ds = dm_span * u1_a * t_I
            pos1_0 = arb(1) - k1 * C_0
            dp1_dm = -k1 * dC_dm
            dp1_dx = -k1 * dC_dx
            pos1_enc = pos1_0 + (dm_span * dp1_dm + dx_ds * dp1_dx) * ds + (b_I * dp1_dx) * dt

            if not has_beta:
                ok_box = False
                if arb_gt_zero(pos1_enc):
                    A_enc = A_0 + (dm_span * dA_dm + dx_ds * dA_dx) * ds + (b_I * dA_dx) * dt
                    if arb_le_zero(A_enc):
                        total_leaves += 1
                        min_pos1 = min(min_pos1, float(pos1_enc.lower()))
                        continue
                    F0_0 = eval_F_val(r0_a, m_0, x_0, B0_0, C_0, A_0)
                    F1_0 = eval_F_val(r1_a, m_0, x_0, B0_0, C_0, A_0)
                    _, dF0_dm, dF0_dx = eval_F_grad(r0_a, m_I, x_I, box_vals)
                    _, dF1_dm, dF1_dx = eval_F_grad(r1_a, m_I, x_I, box_vals)
                    F0_enc = F0_0 + (dm_span * dF0_dm + dx_ds * dF0_dx) * ds + (b_I * dF0_dx) * dt
                    F1_enc = F1_0 + (dm_span * dF1_dm + dx_ds * dF1_dx) * ds + (b_I * dF1_dx) * dt
                    if arb_gt_zero(F0_enc) and arb_gt_zero(F1_enc):
                        total_leaves += 1
                        min_pos1 = min(min_pos1, float(pos1_enc.lower()))
                        min_s3 = min(min_s3, float(F0_enc.lower()), float(F1_enc.lower()))
                        continue
                else:
                    F0_0 = eval_F_val(r0_a, m_0, x_0, B0_0, C_0, A_0)
                    F1_0 = eval_F_val(r1_a, m_0, x_0, B0_0, C_0, A_0)

                if arb_le_zero(pos1_0):
                    return False, {"leaves": total_leaves, "reason": "1-kC <= 0 at mid", "m": float(m_0.mid()), "x": float(x_0.mid())}
                if arb_gt_zero(A_0) and (arb_le_zero(F0_0) or arb_le_zero(F1_0)):
                    return False, {"leaves": total_leaves, "reason": "S3 <= 0 at mid", "m": float(m_0.mid()), "x": float(x_0.mid()),
                                   "F0": float(F0_0.mid()), "F1": float(F1_0.mid())}
                if total_leaves + len(stack) > 60000:
                    return False, {"leaves": total_leaves, "reason": "max_leaves"}
                if (s_hi - s_lo) >= (t_hi - t_lo):
                    sm = (s_lo + s_hi) / 2
                    stack.append((None, None, sm, s_hi, t_lo, t_hi))
                    stack.append((None, None, s_lo, sm, t_lo, t_hi))
                else:
                    tm = (t_lo + t_hi) / 2
                    stack.append((None, None, s_lo, s_hi, tm, t_hi))
                    stack.append((None, None, s_lo, s_hi, t_lo, tm))
            else:
                r_I = make_interval(r_lo, r_hi)
                r_mid = frac_to_arb((r_lo + r_hi) / 2)
                dr = r_I - r_mid

                F_0 = eval_F_val(r_mid, m_0, x_0, B0_0, C_0, A_0)
                dF_dr, dF_dm, dF_dx = eval_F_grad(r_I, m_I, x_I, box_vals)

                if arb_gt_zero(pos1_enc):
                    A_enc = A_0 + (dm_span * dA_dm + dx_ds * dA_dx) * ds + (b_I * dA_dx) * dt
                    if arb_le_zero(A_enc):
                        total_leaves += 1
                        min_pos1 = min(min_pos1, float(pos1_enc.lower()))
                        continue
                    F_enc = F_0 + dF_dr * dr + (dm_span * dF_dm + dx_ds * dF_dx) * ds + (b_I * dF_dx) * dt
                    if arb_gt_zero(F_enc):
                        total_leaves += 1
                        min_pos1 = min(min_pos1, float(pos1_enc.lower()))
                        min_s3 = min(min_s3, float(F_enc.lower()))
                        continue

                if arb_le_zero(pos1_0):
                    return False, {"leaves": total_leaves, "reason": "1-kC <= 0 at mid", "m": float(m_0.mid()), "x": float(x_0.mid())}
                if arb_gt_zero(A_0) and arb_le_zero(F_0):
                    return False, {"leaves": total_leaves, "reason": "S3 <= 0 at mid", "r": float(r_mid.mid()),
                                   "m": float(m_0.mid()), "x": float(x_0.mid()), "F": float(F_0.mid())}
                if total_leaves + len(stack) > 80000:
                    return False, {"leaves": total_leaves, "reason": "max_leaves"}

                wr = float(abs(dF_dr * dr).upper())
                ws = float(abs((dm_span * dF_dm + dx_ds * dF_dx) * ds).upper()) + 0.005 * float(s_hi - s_lo)
                wt = float(abs((b_I * dF_dx) * dt).upper()) + 0.005 * float(t_hi - t_lo)
                if not (math.isfinite(wr) and math.isfinite(ws) and math.isfinite(wt)):
                    wr = float(r_hi - r_lo) / float(r1_f - r0_f) * 0.25
                    ws = float(s_hi - s_lo)
                    wt = float(t_hi - t_lo)
                if wr >= ws and wr >= wt:
                    rm = (r_lo + r_hi) / 2
                    stack.append((rm, r_hi, s_lo, s_hi, t_lo, t_hi))
                    stack.append((r_lo, rm, s_lo, s_hi, t_lo, t_hi))
                elif ws >= wt:
                    sm = (s_lo + s_hi) / 2
                    stack.append((r_lo, r_hi, sm, s_hi, t_lo, t_hi))
                    stack.append((r_lo, r_hi, s_lo, sm, t_lo, t_hi))
                else:
                    tm = (t_lo + t_hi) / 2
                    stack.append((r_lo, r_hi, s_lo, s_hi, tm, t_hi))
                    stack.append((r_lo, r_hi, s_lo, s_hi, t_lo, tm))

    return True, {"leaves": total_leaves, "min_s3": min_s3, "min_1mkC": min_pos1}

# =============================================================================
# (S4) Exact Monotone Function Orbit Generation & arb Interval Certification
# =============================================================================

_ORBIT_CACHE = {}

def get_monotone_orbits(n: int):
    """
    Generate ALL M(n) monotone Boolean functions on {0,1}^n, verify exact Dedekind count,
    partition non-constant non-dictator functions into S_n orbits, and compress each orbit's
    Hamming-distance weight histograms for fast exact arb evaluation of E[G_mid(T_rho g)].
    """
    if n in _ORBIT_CACHE:
        return _ORBIT_CACHE[n]

    def gen_mono_bits(k):
        if k == 0:
            return [0, 1]
        sub = gen_mono_bits(k - 1)
        shift = 1 << (k - 1)
        return [f0 | (f1 << shift) for f0 in sub for f1 in sub if (f0 & f1) == f0]

    N = 1 << n
    mono_bits = gen_mono_bits(n)
    expected_dedekind = {3: 20, 4: 168, 5: 7581}[n]
    assert len(mono_bits) == expected_dedekind, f"M({n})={len(mono_bits)} != {expected_dedekind}"

    perms = []
    for p in itertools.permutations(range(n)):
        perm = []
        for i in range(N):
            j = 0
            for k in range(n):
                bit = (i >> (n - 1 - p[k])) & 1
                j = (j << 1) | bit
            perm.append(j)
        perms.append(perm)

    seen = set()
    orbits = []
    const_count = 0
    dict_count = 0
    for fn in mono_bits:
        if fn in seen:
            continue
        orb = set()
        for perm in perms:
            v = 0
            for idx, src in enumerate(perm):
                if (fn >> src) & 1:
                    v |= (1 << idx)
            orb.add(v)
        seen.update(orb)
        wt = fn.bit_count()
        nact = 0
        for k in range(n):
            bit = 1 << (n - 1 - k)
            if any(((fn >> i) & 1) != ((fn >> (i ^ bit)) & 1) for i in range(N)):
                nact += 1
        if wt == 0 or wt == N:
            const_count += len(orb)
            continue
        if nact <= 1:
            dict_count += len(orb)
            continue
        # Build vertex histogram of Hamming-distance counts to 1-inputs
        ones = [j for j in range(N) if (fn >> j) & 1]
        hist = {}
        for i in range(N):
            counts = [0] * (n + 1)
            for j in ones:
                counts[bin(i ^ j).count("1")] += 1
            key = tuple(counts)
            hist[key] = hist.get(key, 0) + 1
        m_frac = Fraction(2 * wt - N, N)
        orbits.append({
            "wt": wt,
            "m_frac": m_frac,
            "m_arb": frac_to_arb(m_frac),
            "nact": nact,
            "orb_size": len(orb),
            "hist": list(hist.items()),
        })

    assert const_count == 2 and dict_count == n
    assert sum(o["orb_size"] for o in orbits) == expected_dedekind - 2 - n
    _ORBIT_CACHE[n] = (expected_dedekind, orbits)
    return _ORBIT_CACHE[n]


def G_mid_arb(p: arb, L_G: arb, U_G: arb, V_G: arb) -> arb:
    one = arb(1)
    two = arb(2)
    om_p = one - p
    s1_p = p.sqrt() + om_p.sqrt() - one
    h = two * (p * om_p).sqrt()
    lam = L_G + h * (U_G + V_G * h)
    return s1_p * (one + (two * p - one) / (one + h * lam))


def verify_s4(B_c, cell_arb, cell_frac, b_kind: str):
    n = {"b4": 3, "b5": 4, "b6": 5}[b_kind]
    N_arb = arb(1 << n)
    dedekind_cnt, orbits = get_monotone_orbits(n)
    r0_f, r1_f = cell_frac["r0"], cell_frac["r1"]
    L_G, U_G, V_G = cell_arb["L_G"], cell_arb["U_G"], cell_arb["V_G"]
    one = arb(1)
    half = one / arb(2)

    total_pieces = 0
    min_gap = float("inf")

    for orb in orbits:
        B_m = horner_arb(B_c, orb["m_arb"])
        hist = orb["hist"]
        stack = [(r0_f, r1_f)]
        while stack:
            ra, rb = stack.pop()
            r_I = make_interval(ra, rb)
            s_r = r_I * r_I - one
            rho = (one - s_r * s_r).sqrt()
            d = (one - rho) * half
            om_d = one - d
            # Precompute powers d^k * (1-d)^{n-k}
            pows = [(d ** k) * (om_d ** (n - k)) for k in range(n + 1)]
            total_G = arb(0)
            for counts, mult in hist:
                p_val = arb(0)
                for k, cnt in enumerate(counts):
                    if cnt:
                        p_val = p_val + arb(cnt) * pows[k]
                total_G = total_G + arb(mult) * G_mid_arb(p_val, L_G, U_G, V_G)
            gap = total_G / N_arb - (r_I - one) * B_m
            if arb_gt_zero(gap):
                total_pieces += 1
                min_gap = min(min_gap, float(gap.lower()))
                continue
            # Midpoint check
            rm = frac_to_arb((ra + rb) / 2)
            s_rm = rm * rm - one
            dm = (one - (one - s_rm * s_rm).sqrt()) * half
            om_dm = one - dm
            pows_m = [(dm ** k) * (om_dm ** (n - k)) for k in range(n + 1)]
            tot_m = arb(0)
            for counts, mult in hist:
                p_val = sum((arb(cnt) * pows_m[k] for k, cnt in enumerate(counts) if cnt), arb(0))
                tot_m = tot_m + arb(mult) * G_mid_arb(p_val, L_G, U_G, V_G)
            gap_m = tot_m / N_arb - (rm - one) * B_m
            if arb_le_zero(gap_m) or total_pieces + len(stack) > 50000:
                return False, {"n": n, "wt": orb["wt"], "gap_mid": float(gap_m.mid()), "pieces": total_pieces}
            mid_f = (ra + rb) / 2
            stack.append((mid_f, rb))
            stack.append((ra, mid_f))

    return True, {"dedekind": dedekind_cnt, "orbits": len(orbits), "pieces": total_pieces, "min_gap": min_gap}

# =============================================================================
# (S7) Rigorous Cancellation-Free Verification on ALL m in (0, 1]
# =============================================================================

def verify_s7(coefs_1e9, r1_a: arb):
    """
    Certify (r1 - 1) * (1 - B_even(m)) < s1(1/2) - s1((1+m)/2) for ALL m in (0, 1].
    Factoring out m^2 and substituting v = sqrt(1 - m^2) in [0, 1] (so u = m^2 = 1 - v^2):
      1 / ((sqrt(2) + sqrt(1 + v)) * (1 + v)) - (r1 - 1) * Q_even(1 - v^2) > 0
    for ALL v in [0, 1], where Q_even(u) = (1 - B_even(sqrt(u))) / u is an exact polynomial!
    """
    scale = arb(10**9)
    # P_even(u) = 1 + sum_{k>=1} c_{2k} u^k
    # B_even(u) = (1 - u) P_even(u) = 1 - u * Q_even(u)
    # Q_even(u) = (1 - B_even(u)) / u = (1 - c_2) + (c_2 - c_4) u + ... + c_{2K} u^K
    even_c = [arb(1)] + [arb(coefs_1e9[2 * k - 1]) / scale for k in range(1, len(coefs_1e9) // 2 + 1)]
    K = len(even_c) - 1
    Q_c = [even_c[k] - even_c[k + 1] for k in range(K)] + [even_c[K]]
    Q_poly = arb_poly(Q_c)

    sd1 = r1_a - arb(1)
    sq2 = arb(2).sqrt()
    one = arb(1)

    stack = [(Fraction(0), Fraction(1))]
    leaves = 0
    min_val = float("inf")
    while stack:
        a, b = stack.pop()
        v_I = make_interval(a, b)
        vm = frac_to_arb((a + b) / 2)
        u_I = one - v_I * v_I
        um = one - vm * vm
        du = u_I - um
        # Exact Taylor-shifted Q_even(um + du) eliminates monomial cancellation!
        Q_sh = Q_poly(arb_poly([um, arb(1)]))
        lhs = one / ((sq2 + (one + v_I).sqrt()) * (one + v_I))
        val = lhs - sd1 * Q_sh(du)
        if arb_gt_zero(val):
            leaves += 1
            min_val = min(min_val, float(val.lower()))
            continue
        lhs_m = one / ((sq2 + (one + vm).sqrt()) * (one + vm))
        val_m = lhs_m - sd1 * Q_sh[0]
        if arb_le_zero(val_m) or leaves + len(stack) > 5000:
            return False, leaves, float(val_m.mid())
        mid_f = (a + b) / 2
        stack.append((mid_f, b))
        stack.append((a, mid_f))

    return True, leaves, min_val

# =============================================================================
# Full Cell & Deck Verifier
# =============================================================================

def verify_cell_rigorous(cell):
    t0 = time.time()
    cid = cell["cell_id"]
    b_kind = cell["b_kind"]

    cell_frac = {
        "r0": to_frac(cell["r0"]),
        "r1": to_frac(cell["r1"]),
        "d0": Fraction(cell["d0_num"], cell["d_den"]),
        "d1": Fraction(cell["d1_num"], cell["d_den"]),
        "alpha": to_frac(cell["alpha"]),
        "Lam": to_frac(cell["Lam"]),
        "mu": to_frac(cell["mu"]),
        "L_G": to_frac(cell["L_G"]),
        "U_G": to_frac(cell["U_G"]),
        "V_G": to_frac(cell["V_G"]),
        "beta": to_frac(cell["beta"]),
    }
    cell_arb = {k: frac_to_arb(v) for k, v in cell_frac.items()}
    assert Fraction(0) <= cell_frac["alpha"] <= Fraction(1), f"{cid}: alpha out of [0,1]"
    assert cell_frac["Lam"] > 0 and cell_frac["mu"] > 0 and cell_frac["beta"] >= 0, f"{cid}: invalid params"

    # 0. Kernel positivity
    kern_ok = verify_kernel_positivity(cell_arb["L_G"], cell_arb["U_G"], cell_arb["V_G"])

    # (S6) Exact rational linkage
    r0, r1 = cell_frac["r0"], cell_frac["r1"]
    d0, d1 = cell_frac["d0"], cell_frac["d1"]
    s6_ok = (
        Fraction(1) < r0 < r1
        and (r1 * r1 - 1) ** 2 < Fraction(1)
        and Fraction(0) < d0 < d1 < Fraction(1, 2)
        and 4 * d0 * (1 - d0) <= (r0 * r0 - 1) ** 2
        and (r1 * r1 - 1) ** 2 <= 4 * d1 * (1 - d1)
    )

    # (S5) Rigorous arb check
    max_a = max(cell_frac["alpha"], Fraction(1) - cell_frac["alpha"])
    s5_val = (
        arb(1)
        - frac_to_arb(max_a) / cell_arb["Lam"]
        - ((cell_arb["r1"] ** 2 - arb(1)) / cell_arb["L_G"]) * (cell_arb["mu"] / cell_arb["Lam"]).sqrt()
    )
    s5_ok = arb_gt_zero(s5_val)

    # Build polynomial derivatives
    P_c, Pp_c, B_c, a_polys = build_B_poly_derivs(cell["coefs_1e9"])

    # (S1)
    s1_ok, s1_info = verify_s1(cell_arb, cell_frac)

    # (S2)
    s2_ok, s2_leaves, s2_min = verify_s2(P_c, Pp_c)

    # (S3)
    s3_ok, s3_info = verify_s3(a_polys, cell_arb, cell_frac, b_kind)

    # (S4)
    s4_ok, s4_info = verify_s4(B_c, cell_arb, cell_frac, b_kind)

    # (S7)
    s7_ok, s7_leaves, s7_min = verify_s7(cell["coefs_1e9"], cell_arb["r1"])

    all_ok = kern_ok and s6_ok and s5_ok and s1_ok and s2_ok and s3_ok and s4_ok and s7_ok
    dt = time.time() - t0

    # Rigorous rho bounds
    s_lo = cell_arb["r0"] ** 2 - arb(1)
    s_hi = cell_arb["r1"] ** 2 - arb(1)
    rho_hi = (arb(1) - s_lo * s_lo).sqrt()
    rho_lo = (arb(1) - s_hi * s_hi).sqrt()

    status = "PASS" if all_ok else "FAIL"
    print(
        f"[{status}] {cid:4s} ({b_kind}, b={float(cell_frac['beta']):.3f}) "
        f"r=[{float(r0):.4f},{float(r1):.4f}] rho=[{float(rho_lo.mid()):.5f},{float(rho_hi.mid()):.5f}] "
        f"({dt:4.2f}s) | "
        f"S1:{'OK' if s1_ok else 'FAIL'}({s1_info.get('leaves',0)}L) "
        f"S2:{'OK' if s2_ok else 'FAIL'}({s2_min:+.3f}) "
        f"S3:{'OK' if s3_ok else 'FAIL'}({s3_info.get('leaves',0)}L,{s3_info.get('min_s3',0):+.2e}) "
        f"S4:{'OK' if s4_ok else 'FAIL'}({s4_info.get('pieces',0)}P,{s4_info.get('min_gap',0):+.2e}) "
        f"S5:{float(s5_val.lower()):+.4f} S6:{s6_ok} "
        f"S7:{'OK' if s7_ok else 'FAIL'}({s7_min:+.2e})",
        flush=True,
    )
    if not all_ok:
        print(f"   DETAIL FAIL {cid}: kern={kern_ok} s1={s1_info} s2={(s2_ok,s2_min)} s3={s3_info} s4={s4_info} s5={s5_ok} s6={s6_ok} s7={(s7_ok,s7_min)}", flush=True)
    return all_ok, r0, r1, rho_lo, rho_hi


def certify_upper(json_path: str | None = None):
    ctx.prec = 64
    if json_path is None:
        json_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs", "upper_11_cells.json")

    t_start = time.time()
    with open(json_path) as f:
        decks = json.load(f)

    # Flatten all cells across decks in order
    all_cells = []
    for k in sorted(decks.keys()):
        if isinstance(decks[k], list):
            all_cells.extend(decks[k])

    print(f"=== RIGOROUS python-flint (arb, prec={ctx.prec}) VERIFICATION ===")
    print(f"Input: {os.path.basename(json_path)} ({len(all_cells)} cells)\n")

    passed = 0
    intervals = []
    for cell in all_cells:
        ok, r0, r1, rho_lo, rho_hi = verify_cell_rigorous(cell)
        if ok:
            passed += 1
        intervals.append((r0, r1, rho_lo, rho_hi, cell["cell_id"]))

    # Sort by r0 and verify exact contiguous rational coverage up to >= 9/10!
    intervals.sort(key=lambda x: x[0])
    r_min = intervals[0][0]
    r_max = intervals[0][1]
    rho_min_arb = intervals[0][2]
    rho_max_arb = intervals[0][3]
    contiguous = True
    for r0, r1, rho_lo, rho_hi, cid in intervals[1:]:
        if r0 > r_max:
            print(f"GAP DETECTED before {cid}: {r_max} < {r0}")
            contiguous = False
        if r1 > r_max:
            r_max = r1
            rho_min_arb = rho_lo

    # Exact rational check that rho_hi >= 9/10 <=> (r_min^2 - 1)^2 <= 1 - (9/10)^2 = 19/100
    meets_9_10 = (r_min * r_min - 1) ** 2 <= Fraction(19, 100)

    total_time = time.time() - t_start
    print("\n================ GLOBAL CERTIFICATION SUMMARY ================")
    print(f"Cells PASSED (rigorous arb): {passed}/{len(all_cells)}")
    print(f"Exact rational r-interval:   [{r_min}, {r_max}] (contiguous={contiguous})")
    print(f"Meets rho >= 9/10 (exact Q): {meets_9_10}  ((r_min^2-1)^2 = {(r_min*r_min-1)**2} <= 19/100)")
    print(f"Certified rho_hi (arb):      {rho_max_arb}")
    print(f"Certified rho_min (arb):     {rho_min_arb}  (rigorous upper bound: {float(rho_min_arb.upper()):.8f})")
    print(f"Total runtime:               {total_time:.2f}s")

    assert passed == len(all_cells) and contiguous and meets_9_10, "Upper-half certification failed!"
    print("VERDICT: 100% RIGOROUSLY CERTIFIED (ZERO FLOAT-GRID GAPS)!")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--json",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs", "upper_11_cells.json"),
    )
    args = parser.parse_args()
    certify_upper(args.json)


if __name__ == "__main__":
    main()
