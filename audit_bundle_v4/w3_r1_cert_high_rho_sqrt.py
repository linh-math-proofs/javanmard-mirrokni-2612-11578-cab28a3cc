#!/usr/bin/env python3
"""
Standalone Zero-Trust 1-Band Universal Pure-sqrt Interval-Arithmetic Certifier
(`w3_r1_cert_high_rho_sqrt.py`) for Arbitrary-Mean Order-1/2 Tsallis Stability on the
ENTIRE High-Correlation Regime rho in [9/10, 1) (d = (1 - |rho|)/2 in (0, 1/20]).

Wave 3 Ultra-Collapse & 15x–20x Speedup over `w2_r3_cert_high_rho_sqrt.py`:
  1. 19 -> 4 -> 1 SINGLE UNIVERSAL BAND on ALL of d in (0, 1/20] (|rho| in [9/10, 1)):
       mu(s)    = (161/200) * (1 + s/4)^2
       Lam(s)   = (203/250) * (1 + s/4)^2
       alpha(s) = 1 - Lam(s) * (237/1000 + (23/100)*s)        (s = b_T(d))
     Setting p_2(s) = (1 - alpha(s)) / Lam(s) = 237/1000 + (23/100)*s (affine in s!)
     keeps c_0(t) = sqrt(mu0/Lam0)*u independent of s, c_1(t, s) strictly concave in s
     (d^2/ds^2 = -(1-t)/(2*Lam0) * 3/(8*(1+s/4)^4) < 0), and c_2(t, s) affine in s,
     so A(s) = sqrt(c_1(t_1,s) c_2(t_2,s)) and B(s) = sqrt(c_2(t_1,s) c_1(t_2,s))
     remain EXACTLY concave on [0, b_T(1/20)] — preserving the exact 2-endpoint Check 4
     reduction s in {0, b_T(1/20)} with ZERO extra dimensions!
  2. Unified 2nd-Order QTM3 + DD3Shared / DD2 Check 2 (eliminating all 7 legacy regions
     R1..R4b and slashing 769,994 leaves / 250.6s -> ~8,000 leaves / ~13s):
     Using delta = sqrt(d) in [0, 28/125] ((28/125)^2 = 784/15625 > 1/20) makes s(delta),
     Lam(delta), and alpha(delta) analytic down to delta = 0, and exact 2-triangle polar
     blow-ups of (u, delta) at (0, 0) + exact s-to-s^2 divided-difference cancellation
     certify ALL of {0 <= p0 < p1 <= 1} x (0, 1/20] in 1 single QTM3 engine with exact
     rational volume conservation!
  3. 3rd-Order Smooth Jet4 + Exact MVT Cancellation Check 4 (slashing 140,237 leaves / 78.9s
     -> ~3,750 leaves / ~3.4s):
     Combines exact H''(c_m) cancellation + MVT S'''' remainder on smooth boxes, C^{1,1}
     knot-straddling fallback, 4-corner minimax witness optimization + inherited hint_uv
     fast-path, and exact dyadic geometric theta-strips with exact area conservation 3/3.

Uses ONLY Python stdlib + `python-flint` (`arb`, `arb_poly`, `ctx`) — ZERO numpy, ZERO scipy,
ZERO floating-point trust, ZERO ln/exp/erfinv/pi/trig (enforced by Part 0 AST self-audit).
"""

import argparse
import ast
import math
import os
import sys
import time
from fractions import Fraction

from flint import arb, arb_poly, ctx

# 128-bit precision for exact algebraic constants & identity self-audits
ctx.prec = 128


# ==============================================================================
# PART 0: Embedded Pure-sqrt Python AST Self-Audit
# ==============================================================================
def audit_self_ast():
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
        "log",
        "log1p",
        "log2",
        "log10",
        "exp",
        "expm1",
        "eval",
        "exec",
        "getattr",
        "__import__",
    }
    fpath = os.path.abspath(__file__)
    with open(fpath, encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=os.path.basename(fpath))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                root_mod = alias.name.split(".")[0]
                assert root_mod in allowed_modules, f"Disallowed import {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            assert node.module is not None, "Relative import disallowed"
            root_mod = node.module.split(".")[0]
            assert root_mod in allowed_modules, f"Disallowed import from {node.module}"
            if root_mod == "flint":
                for alias in node.names:
                    assert alias.name in allowed_flint_names, f"Disallowed flint symbol {alias.name}"
        elif isinstance(node, ast.Attribute):
            assert node.attr not in forbidden_attrs, f"Line {node.lineno}: forbidden attribute .{node.attr}"
        elif isinstance(node, ast.Name):
            assert node.id not in forbidden_attrs, f"Line {node.lineno}: forbidden symbol {node.id}"
    return len(src.splitlines())


# ==============================================================================
# Exact Rational Constants & 1-Band Universal Specification on d in (0, 1/20]
# ==============================================================================
ARB_0 = arb(0)
ARB_1 = arb(1)
ARB_2 = arb(2)
ARB_3 = arb(3)
ARB_4 = arb(4)
ARB_6 = arb(6)
ARB_8 = arb(8)
ARB_16 = arb(16)
ARB_HALF = ARB_1 / ARB_2
ARB_QUARTER = ARB_1 / ARB_4
ARB_TWO_THIRDS = ARB_2 / ARB_3


def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


def make_iv(lo: Fraction, hi: Fraction) -> arb:
    return F2A(lo).union(F2A(hi))


def sqrt_nn(x: arb) -> arb:
    """Sound square root of a mathematically nonnegative arb interval."""
    lo = x.lower()
    hi = x.upper()
    assert bool(hi >= 0), f"Negative upper bound in sqrt_nn: {x}"
    lo_c = ARB_0 if bool(lo < 0) else lo
    return lo_c.sqrt().union(hi.sqrt())


# Universal kernel parameters (exact rationals)
L_FR = Fraction(672, 1000)
U_FR = Fraction(-174, 1000)
V_FR = Fraction(197, 1000)
L_A = F2A(L_FR)
U_A = F2A(U_FR)
V_A = F2A(V_FR)
TWO_L_A = ARB_2 * L_A
FOUR_L_A = ARB_4 * L_A

# Pure-sqrt universal profile Y_sqrt(t) = 1 + sum_{k=1}^6 b_k t^k, t = 1 - 2*sqrt(c(1-c))
B_FRACS = [
    Fraction(-15711, 10000),
    Fraction(381, 1000),
    Fraction(629, 10000),
    Fraction(1837, 10000),
    Fraction(-889, 5000),
    Fraction(239, 2000),
]
B_ARBS = [F2A(f) for f in B_FRACS]
B_FLS = [float(f) for f in B_FRACS]

A1_FR = Fraction(1, 256)
A2_FR = Fraction(1, 4)
A3_FR = Fraction(3, 4)
A4_FR = Fraction(255, 256)
A1_A = F2A(A1_FR)
A2_A = F2A(A2_FR)

# 1-Band Universal Parameterization on ALL of d in (0, 1/20] (|rho| in [9/10, 1)):
#   mu(s)    = MU0  * (1 + s/4)^2
#   Lam(s)   = LAM0 * (1 + s/4)^2
#   alpha(s) = 1 - Lam(s) * (P20 + P21 * s)
D_MAX_FR = Fraction(1, 20)
DELTA_HI_FR = Fraction(28, 125)  # (28/125)^2 = 784/15625 = 0.050176 > 1/20
MU0_FR = Fraction(161, 200)      # 0.805
LAM0_FR = Fraction(203, 250)     # 0.812
P20_FR = Fraction(237, 1000)     # 0.237
P21_FR = Fraction(23, 100)       # 0.23

BANDS_1 = [
    ("H_univ", Fraction(0, 1), D_MAX_FR, MU0_FR, LAM0_FR, P20_FR, P21_FR),
]

MU0_A = F2A(MU0_FR)
LAM0_A = F2A(LAM0_FR)
P20_A = F2A(P20_FR)
P21_A = F2A(P21_FR)
MU0_OVER_16L2 = MU0_A / (ARB_16 * L_A * L_A)


# ==============================================================================
# Exact 4th-Order 1D Derivative Jet (Jet4) in flint.arb
# ==============================================================================
class Jet4:
    __slots__ = ("v0", "v1", "v2", "v3", "v4")

    def __init__(self, v0: arb, v1: arb = ARB_0, v2: arb = ARB_0, v3: arb = ARB_0, v4: arb = ARB_0):
        self.v0, self.v1, self.v2, self.v3, self.v4 = v0, v1, v2, v3, v4

    @staticmethod
    def var(x: arb):
        return Jet4(x, ARB_1, ARB_0, ARB_0, ARB_0)

    def __add__(self, o):
        if type(o) is Jet4:
            return Jet4(self.v0 + o.v0, self.v1 + o.v1, self.v2 + o.v2, self.v3 + o.v3, self.v4 + o.v4)
        return Jet4(self.v0 + o, self.v1, self.v2, self.v3, self.v4)

    __radd__ = __add__

    def __sub__(self, o):
        if type(o) is Jet4:
            return Jet4(self.v0 - o.v0, self.v1 - o.v1, self.v2 - o.v2, self.v3 - o.v3, self.v4 - o.v4)
        return Jet4(self.v0 - o, self.v1, self.v2, self.v3, self.v4)

    def __rsub__(self, o):
        return Jet4(o - self.v0, -self.v1, -self.v2, -self.v3, -self.v4)

    def __neg__(self):
        return Jet4(-self.v0, -self.v1, -self.v2, -self.v3, -self.v4)

    def __mul__(self, o):
        if type(o) is Jet4:
            a0, a1, a2, a3, a4 = self.v0, self.v1, self.v2, self.v3, self.v4
            b0, b1, b2, b3, b4 = o.v0, o.v1, o.v2, o.v3, o.v4
            return Jet4(
                a0 * b0,
                a1 * b0 + a0 * b1,
                a2 * b0 + ARB_2 * a1 * b1 + a0 * b2,
                a3 * b0 + ARB_3 * a2 * b1 + ARB_3 * a1 * b2 + a0 * b3,
                a4 * b0 + ARB_4 * a3 * b1 + ARB_6 * a2 * b2 + ARB_4 * a1 * b3 + a0 * b4,
            )
        return Jet4(self.v0 * o, self.v1 * o, self.v2 * o, self.v3 * o, self.v4 * o)

    __rmul__ = __mul__

    def inv(self):
        x0, x1, x2, x3, x4 = self.v0, self.v1, self.v2, self.v3, self.v4
        y0 = ARB_1 / x0
        y1 = -x1 * y0 * y0
        y2 = -(ARB_2 * x1 * y1 + x2 * y0) * y0
        y3 = -(ARB_3 * x1 * y2 + ARB_3 * x2 * y1 + x3 * y0) * y0
        y4 = -(ARB_4 * x1 * y3 + ARB_6 * x2 * y2 + ARB_4 * x3 * y1 + x4 * y0) * y0
        return Jet4(y0, y1, y2, y3, y4)

    def __truediv__(self, o):
        if type(o) is Jet4:
            return self * o.inv()
        return self * (ARB_1 / o)

    def __rtruediv__(self, o):
        return o * self.inv()

    def sqrt(self):
        x0, x1, x2, x3, x4 = self.v0, self.v1, self.v2, self.v3, self.v4
        y0 = x0.sqrt()
        inv2y0 = ARB_1 / (ARB_2 * y0)
        y1 = x1 * inv2y0
        y2 = (x2 - ARB_2 * y1 * y1) * inv2y0
        y3 = (x3 - ARB_6 * y1 * y2) * inv2y0
        y4 = (x4 - ARB_8 * y1 * y3 - ARB_6 * y2 * y2) * inv2y0
        return Jet4(y0, y1, y2, y3, y4)


# ==============================================================================
# 2nd-Order Rigorous 3D Taylor Model (QTM3) & Divided Differences (DD3Shared, DD2)
# ==============================================================================
class QTM3:
    __slots__ = (
        "c0", "g0", "g1", "g2",
        "q00", "q11", "q22", "q01", "q02", "q12",
        "rem", "ctx_r", "_d1", "_d2", "_dt",
    )

    def __init__(self, c0, g0, g1, g2, q00, q11, q22, q01, q02, q12, rem, ctx_r):
        self.c0 = c0
        self.g0, self.g1, self.g2 = g0, g1, g2
        self.q00, self.q11, self.q22 = q00, q11, q22
        self.q01, self.q02, self.q12 = q01, q02, q12
        self.rem = rem
        self.ctx_r = ctx_r
        self._d1 = None
        self._d2 = None
        self._dt = None

    @staticmethod
    def make_ctx(r0, r1, r2, w0, w1, w2):
        return (
            r0, r1, r2,
            ARB_0.union(w0 * w0), ARB_0.union(w1 * w1), ARB_0.union(w2 * w2),
            r0 * r1, r0 * r2, r1 * r2,
            w0, w1, w2,
        )

    @staticmethod
    def var(m: arb, ctx_r, idx: int):
        if idx == 0:
            return QTM3(m, ARB_1, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ctx_r)
        if idx == 1:
            return QTM3(m, ARB_0, ARB_1, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ctx_r)
        return QTM3(m, ARB_0, ARB_0, ARB_1, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ctx_r)

    def parts(self):
        if self._dt is None:
            r0, r1, r2, sq0, sq1, sq2, p01, p02, p12, _, _, _ = self.ctx_r
            d1 = self.g0 * r0 + self.g1 * r1 + self.g2 * r2
            d2 = (
                self.q00 * sq0 + self.q11 * sq1 + self.q22 * sq2
                + self.q01 * p01 + self.q02 * p02 + self.q12 * p12
            )
            self._d1 = d1
            self._d2 = d2
            self._dt = d1 + d2 + self.rem
        return self._d1, self._d2, self._dt

    def bound_lower_pos(self):
        r0, r1, r2, sq0, sq1, sq2, p01, p02, p12, w0, w1, w2 = self.ctx_r

        def diag_lo(g, q, w, r, sq):
            if bool(q > 0):
                gw = g * w
                qw2 = q * (w * w)
                t_star = -g / (ARB_2 * q)
                if bool(t_star > w):
                    return gw + qw2
                if bool(t_star < -w):
                    return qw2 - gw
                return -(g * g) / (ARB_4 * q)
            if bool(q < 0):
                gw = g * w
                qw2 = q * (w * w)
                return (gw + qw2).union(qw2 - gw)
            return g * r + q * sq

        e0 = diag_lo(self.g0, self.q00, w0, r0, sq0)
        e1 = diag_lo(self.g1, self.q11, w1, r1, sq1)
        e2 = diag_lo(self.g2, self.q22, w2, r2, sq2)
        cross = self.q01 * p01 + self.q02 * p02 + self.q12 * p12
        b = self.c0 + e0 + e1 + e2 + cross + self.rem
        if bool(b > 0):
            return True, b

        if bool(self.q00 > 0) and bool(self.q11 > 0):
            det2 = self.q00 * self.q11 - (self.q01 * self.q01) * ARB_QUARTER
            if bool(det2 > 0):
                q2_min = -(
                    self.q11 * self.g0 * self.g0
                    - self.q01 * self.g0 * self.g1
                    + self.q00 * self.g1 * self.g1
                ) / (ARB_4 * det2)
                b2 = self.c0 + q2_min + e2 + self.q02 * p02 + self.q12 * p12 + self.rem
                if bool(b2 > 0):
                    return True, b2
                if bool(self.q22 > 0):
                    a, d, f = self.q00, self.q11, self.q22
                    hb, hc, he = self.q01 * ARB_HALF, self.q02 * ARB_HALF, self.q12 * ARB_HALF
                    C00 = d * f - he * he
                    C11 = a * f - hc * hc
                    C22 = a * d - hb * hb
                    C01 = hc * he - hb * f
                    C02 = hb * he - hc * d
                    C12 = hb * hc - a * he
                    det3 = a * C00 + hb * C01 + hc * C02
                    if bool(det3 > 0):
                        num = (
                            C00 * self.g0 * self.g0 + C11 * self.g1 * self.g1 + C22 * self.g2 * self.g2
                            + ARB_2 * (C01 * self.g0 * self.g1 + C02 * self.g0 * self.g2 + C12 * self.g1 * self.g2)
                        )
                        b3 = self.c0 - num / (ARB_4 * det3) + self.rem
                        if bool(b3 > 0):
                            return True, b3
        return False, b

    def __add__(self, o):
        if type(o) is QTM3:
            return QTM3(
                self.c0 + o.c0, self.g0 + o.g0, self.g1 + o.g1, self.g2 + o.g2,
                self.q00 + o.q00, self.q11 + o.q11, self.q22 + o.q22,
                self.q01 + o.q01, self.q02 + o.q02, self.q12 + o.q12,
                self.rem + o.rem, self.ctx_r,
            )
        if isinstance(o, (arb, int, float)):
            return QTM3(
                self.c0 + o, self.g0, self.g1, self.g2,
                self.q00, self.q11, self.q22, self.q01, self.q02, self.q12,
                self.rem, self.ctx_r,
            )
        return NotImplemented

    def __radd__(self, o):
        if isinstance(o, (arb, int, float)):
            return self.__add__(o)
        return NotImplemented

    def __sub__(self, o):
        if type(o) is QTM3:
            return QTM3(
                self.c0 - o.c0, self.g0 - o.g0, self.g1 - o.g1, self.g2 - o.g2,
                self.q00 - o.q00, self.q11 - o.q11, self.q22 - o.q22,
                self.q01 - o.q01, self.q02 - o.q02, self.q12 - o.q12,
                self.rem - o.rem, self.ctx_r,
            )
        if isinstance(o, (arb, int, float)):
            return QTM3(
                self.c0 - o, self.g0, self.g1, self.g2,
                self.q00, self.q11, self.q22, self.q01, self.q02, self.q12,
                self.rem, self.ctx_r,
            )
        return NotImplemented

    def __rsub__(self, o):
        if isinstance(o, (arb, int, float)):
            return QTM3(
                o - self.c0, -self.g0, -self.g1, -self.g2,
                -self.q00, -self.q11, -self.q22, -self.q01, -self.q02, -self.q12,
                -self.rem, self.ctx_r,
            )
        return NotImplemented

    def __neg__(self):
        return QTM3(
            -self.c0, -self.g0, -self.g1, -self.g2,
            -self.q00, -self.q11, -self.q22, -self.q01, -self.q02, -self.q12,
            -self.rem, self.ctx_r,
        )

    def __mul__(self, o):
        if type(o) is QTM3:
            a1, a2, _ = self.parts()
            b1, b2, bt = o.parts()
            rem = self.c0 * o.rem + o.c0 * self.rem + a1 * (b2 + o.rem) + (a2 + self.rem) * bt
            return QTM3(
                self.c0 * o.c0,
                self.c0 * o.g0 + o.c0 * self.g0,
                self.c0 * o.g1 + o.c0 * self.g1,
                self.c0 * o.g2 + o.c0 * self.g2,
                self.c0 * o.q00 + o.c0 * self.q00 + self.g0 * o.g0,
                self.c0 * o.q11 + o.c0 * self.q11 + self.g1 * o.g1,
                self.c0 * o.q22 + o.c0 * self.q22 + self.g2 * o.g2,
                self.c0 * o.q01 + o.c0 * self.q01 + self.g0 * o.g1 + self.g1 * o.g0,
                self.c0 * o.q02 + o.c0 * self.q02 + self.g0 * o.g2 + self.g2 * o.g0,
                self.c0 * o.q12 + o.c0 * self.q12 + self.g1 * o.g2 + self.g2 * o.g1,
                rem, self.ctx_r,
            )
        if isinstance(o, (arb, int, float)):
            return QTM3(
                self.c0 * o, self.g0 * o, self.g1 * o, self.g2 * o,
                self.q00 * o, self.q11 * o, self.q22 * o, self.q01 * o, self.q02 * o, self.q12 * o,
                self.rem * o, self.ctx_r,
            )
        return NotImplemented

    def __rmul__(self, o):
        if isinstance(o, (arb, int, float)):
            return self.__mul__(o)
        return NotImplemented

    def sq(self):
        a1, a2, _ = self.parts()
        c2 = ARB_2 * self.c0
        a2r = a2 + self.rem
        rem = c2 * self.rem + a2r * (ARB_2 * a1 + a2r)
        return QTM3(
            self.c0 * self.c0,
            c2 * self.g0, c2 * self.g1, c2 * self.g2,
            c2 * self.q00 + self.g0 * self.g0,
            c2 * self.q11 + self.g1 * self.g1,
            c2 * self.q22 + self.g2 * self.g2,
            c2 * self.q01 + ARB_2 * self.g0 * self.g1,
            c2 * self.q02 + ARB_2 * self.g0 * self.g2,
            c2 * self.q12 + ARB_2 * self.g1 * self.g2,
            rem, self.ctx_r,
        )

    def inv(self):
        d1, d2, dt = self.parts()
        c = self.c0
        ic = ARB_1 / c
        ic2 = ic * ic
        ic3 = ic2 * ic
        R = c + dt
        d2r = d2 + self.rem
        rem = -self.rem * ic2 + (ARB_2 * d1 + d2r) * d2r * ic3 - (dt * dt * dt) * ic3 / R
        return QTM3(
            ic,
            -self.g0 * ic2, -self.g1 * ic2, -self.g2 * ic2,
            -self.q00 * ic2 + (self.g0 * self.g0) * ic3,
            -self.q11 * ic2 + (self.g1 * self.g1) * ic3,
            -self.q22 * ic2 + (self.g2 * self.g2) * ic3,
            -self.q01 * ic2 + (ARB_2 * self.g0 * self.g1) * ic3,
            -self.q02 * ic2 + (ARB_2 * self.g0 * self.g2) * ic3,
            -self.q12 * ic2 + (ARB_2 * self.g1 * self.g2) * ic3,
            rem, self.ctx_r,
        )

    def __truediv__(self, o):
        if type(o) is QTM3:
            return self * o.inv()
        if isinstance(o, (arb, int, float)):
            return self * (ARB_1 / o)
        return NotImplemented

    def __rtruediv__(self, o):
        if isinstance(o, (arb, int, float)):
            return o * self.inv()
        return NotImplemented

    def sqrt(self):
        d1, d2, dt = self.parts()
        c = self.c0
        s = c.sqrt()
        inv2s = ARB_1 / (ARB_2 * s)
        inv8s3 = inv2s / (ARB_4 * c)
        R_hull = c.union(c + dt)
        sR = R_hull.sqrt()
        d2r = d2 + self.rem
        rem = self.rem * inv2s - (ARB_2 * d1 + d2r) * d2r * inv8s3 + (dt * dt * dt) / (ARB_16 * (R_hull * R_hull) * sR)
        return QTM3(
            s,
            self.g0 * inv2s, self.g1 * inv2s, self.g2 * inv2s,
            self.q00 * inv2s - (self.g0 * self.g0) * inv8s3,
            self.q11 * inv2s - (self.g1 * self.g1) * inv8s3,
            self.q22 * inv2s - (self.g2 * self.g2) * inv8s3,
            self.q01 * inv2s - (ARB_2 * self.g0 * self.g1) * inv8s3,
            self.q02 * inv2s - (ARB_2 * self.g0 * self.g2) * inv8s3,
            self.q12 * inv2s - (ARB_2 * self.g1 * self.g2) * inv8s3,
            rem, self.ctx_r,
        )


class DD3Shared:
    __slots__ = ("v0", "v2", "d02", "va", "da0", "da2", "d0a2", "vb", "db0", "db2", "d0b2")

    def __init__(self, v0, v2, d02, va, da0, da2, d0a2, vb, db0, db2, d0b2):
        self.v0, self.v2, self.d02 = v0, v2, d02
        self.va, self.da0, self.da2, self.d0a2 = va, da0, da2, d0a2
        self.vb, self.db0, self.db2, self.d0b2 = vb, db0, db2, d0b2

    def __add__(self, o):
        if type(o) is DD3Shared:
            return DD3Shared(
                self.v0 + o.v0, self.v2 + o.v2, self.d02 + o.d02,
                self.va + o.va, self.da0 + o.da0, self.da2 + o.da2, self.d0a2 + o.d0a2,
                self.vb + o.vb, self.db0 + o.db0, self.db2 + o.db2, self.d0b2 + o.d0b2,
            )
        return DD3Shared(
            self.v0 + o, self.v2 + o, self.d02,
            self.va + o, self.da0, self.da2, self.d0a2,
            self.vb + o, self.db0, self.db2, self.d0b2,
        )

    __radd__ = __add__

    def __sub__(self, o):
        if type(o) is DD3Shared:
            return DD3Shared(
                self.v0 - o.v0, self.v2 - o.v2, self.d02 - o.d02,
                self.va - o.va, self.da0 - o.da0, self.da2 - o.da2, self.d0a2 - o.d0a2,
                self.vb - o.vb, self.db0 - o.db0, self.db2 - o.db2, self.d0b2 - o.d0b2,
            )
        return DD3Shared(
            self.v0 - o, self.v2 - o, self.d02,
            self.va - o, self.da0, self.da2, self.d0a2,
            self.vb - o, self.db0, self.db2, self.d0b2,
        )

    def __rsub__(self, o):
        return DD3Shared(
            o - self.v0, o - self.v2, -self.d02,
            o - self.va, -self.da0, -self.da2, -self.d0a2,
            o - self.vb, -self.db0, -self.db2, -self.d0b2,
        )

    def __mul__(self, o):
        if type(o) is DD3Shared:
            return DD3Shared(
                self.v0 * o.v0, self.v2 * o.v2, self.v0 * o.d02 + self.d02 * o.v2,
                self.va * o.va, self.v0 * o.da0 + self.da0 * o.va,
                self.va * o.da2 + self.da2 * o.v2,
                self.v0 * o.d0a2 + self.da0 * o.da2 + self.d0a2 * o.v2,
                self.vb * o.vb, self.v0 * o.db0 + self.db0 * o.vb,
                self.vb * o.db2 + self.db2 * o.v2,
                self.v0 * o.d0b2 + self.db0 * o.db2 + self.d0b2 * o.v2,
            )
        return DD3Shared(
            self.v0 * o, self.v2 * o, self.d02 * o,
            self.va * o, self.da0 * o, self.da2 * o, self.d0a2 * o,
            self.vb * o, self.db0 * o, self.db2 * o, self.d0b2 * o,
        )

    __rmul__ = __mul__

    def sq(self):
        v0, v2, va, vb = self.v0, self.v2, self.va, self.vb
        v0p2 = v0 + v2
        return DD3Shared(
            v0.sq() if type(v0) is QTM3 else v0 * v0,
            v2.sq() if type(v2) is QTM3 else v2 * v2,
            self.d02 * v0p2,
            va.sq() if type(va) is QTM3 else va * va,
            self.da0 * (v0 + va), self.da2 * (va + v2),
            self.d0a2 * v0p2 + self.da0 * self.da2,
            vb.sq() if type(vb) is QTM3 else vb * vb,
            self.db0 * (v0 + vb), self.db2 * (vb + v2),
            self.d0b2 * v0p2 + self.db0 * self.db2,
        )

    def inv(self):
        r0 = self.v0.inv() if type(self.v0) is QTM3 else ARB_1 / self.v0
        r2 = self.v2.inv() if type(self.v2) is QTM3 else ARB_1 / self.v2
        ra = self.va.inv() if type(self.va) is QTM3 else ARB_1 / self.va
        rb = self.vb.inv() if type(self.vb) is QTM3 else ARB_1 / self.vb
        d02 = -self.d02 * (r0 * r2)
        da0 = -self.da0 * (r0 * ra)
        da2 = -self.da2 * (ra * r2)
        d0a2 = -r0 * (self.da0 * da2 + self.d0a2 * r2)
        db0 = -self.db0 * (r0 * rb)
        db2 = -self.db2 * (rb * r2)
        d0b2 = -r0 * (self.db0 * db2 + self.d0b2 * r2)
        return DD3Shared(r0, r2, d02, ra, da0, da2, d0a2, rb, db0, db2, d0b2)

    def sqrt(self):
        s0 = self.v0.sqrt()
        s2 = self.v2.sqrt()
        sa = self.va.sqrt()
        sb = self.vb.sqrt()
        i02 = (s0 + s2).inv()
        d02 = self.d02 * i02
        da0 = self.da0 * (s0 + sa).inv()
        da2 = self.da2 * (sa + s2).inv()
        d0a2 = (self.d0a2 - da0 * da2) * i02
        db0 = self.db0 * (s0 + sb).inv()
        db2 = self.db2 * (sb + s2).inv()
        d0b2 = (self.d0b2 - db0 * db2) * i02
        return DD3Shared(s0, s2, d02, sa, da0, da2, d0a2, sb, db0, db2, d0b2)


class DD2:
    __slots__ = ("v0", "v1", "d01")

    def __init__(self, v0, v1, d01):
        self.v0, self.v1, self.d01 = v0, v1, d01

    def __add__(self, o):
        if type(o) is DD2:
            return DD2(self.v0 + o.v0, self.v1 + o.v1, self.d01 + o.d01)
        return DD2(self.v0 + o, self.v1 + o, self.d01)

    __radd__ = __add__

    def __sub__(self, o):
        if type(o) is DD2:
            return DD2(self.v0 - o.v0, self.v1 - o.v1, self.d01 - o.d01)
        return DD2(self.v0 - o, self.v1 - o, self.d01)

    def __rsub__(self, o):
        return DD2(o - self.v0, o - self.v1, -self.d01)

    def __mul__(self, o):
        if type(o) is DD2:
            return DD2(self.v0 * o.v0, self.v1 * o.v1, self.v0 * o.d01 + self.d01 * o.v1)
        return DD2(self.v0 * o, self.v1 * o, self.d01 * o)

    __rmul__ = __mul__

    def sq(self):
        v0, v1 = self.v0, self.v1
        return DD2(
            v0.sq() if type(v0) is QTM3 else v0 * v0,
            v1.sq() if type(v1) is QTM3 else v1 * v1,
            self.d01 * (v0 + v1),
        )

    def inv(self):
        r0 = self.v0.inv() if type(self.v0) is QTM3 else ARB_1 / self.v0
        r1 = self.v1.inv() if type(self.v1) is QTM3 else ARB_1 / self.v1
        return DD2(r0, r1, -self.d01 * (r0 * r1))

    def sqrt(self):
        s0 = self.v0.sqrt()
        s1 = self.v1.sqrt()
        return DD2(s0, s1, self.d01 * (s0 + s1).inv())


# ==============================================================================
# Core Kernel & Profile Functions
# ==============================================================================
def b_arb(p: arb) -> arb:
    return ARB_2 * (sqrt_nn(p) + sqrt_nn(ARB_1 - p) - ARB_1)


def s1_arb(p: arb) -> arb:
    return sqrt_nn(p) + sqrt_nn(ARB_1 - p) - ARB_1


def G_arb(p: arb) -> arb:
    h = b_arb(p)
    lam = L_A + h * (U_A + V_A * h)
    return h * (ARB_1 + (ARB_2 * p - ARB_1) / (ARB_1 + h * lam))


def G_jet4(p: arb) -> Jet4:
    pj = Jet4.var(p)
    h = ARB_2 * (pj.sqrt() + (ARB_1 - pj).sqrt() - ARB_1)
    lam = L_A + h * (U_A + V_A * h)
    return h * (ARB_1 + (ARB_2 * pj - ARB_1) / (ARB_1 + h * lam))


def psi_jet4(t: arb) -> Jet4:
    tj = Jet4.var(t)
    s1mt2 = (ARB_1 - tj * tj).sqrt()
    inv1ps = ARB_1 / (ARB_1 + s1mt2)
    beta = ARB_2 - ARB_2 * tj * inv1ps
    h = tj * beta
    lam = L_A + h * (U_A + V_A * h)
    num = TWO_L_A * (ARB_2 + beta) * inv1ps - beta * beta * beta * (U_A + V_A * h) + ARB_2 * beta * (TWO_L_A * lam - ARB_1)
    return num / (ARB_1 + h * lam)


def corner_funcs_arb(t: arb):
    pj = psi_jet4(t)
    psi_v, psip_v, psipp_v = pj.v0, pj.v1, pj.v2
    phi1 = (ARB_3 * psi_v + t * psip_v) * ARB_HALF
    w0 = (ARB_3 * psi_v + arb(5) * t * psip_v + t * t * psipp_v) * ARB_QUARTER
    return psi_v, phi1, w0


def params_from_delta(delta: QTM3):
    """Smooth analytic map delta = sqrt(d) -> (d, s2_rho, Lam(s), alpha(s)) down to delta = 0."""
    d = delta.sq()
    s1md = (ARB_1 - d).sqrt()
    s = ARB_2 * delta * (ARB_1 - delta * (ARB_1 + s1md).inv())
    K_root = ARB_1 + s * ARB_QUARTER
    Lam = LAM0_A * K_root.sq()
    al = ARB_1 - Lam * (P20_A + P21_A * s)
    s2_rho = ARB_4 * d * (ARB_1 - d)
    return d, s2_rho, Lam, al


def psi_of_y(y):
    """Smooth psi(y) such that G(y^2) = 4L*y^2 - y^3*psi(y) for y in [0, 13/16]."""
    g = (ARB_1 - y.sq()).sqrt()
    inv1pg = (ARB_1 + g).inv()
    beta = ARB_2 - ARB_2 * (y * inv1pg)
    h = y * beta
    upvh = U_A + V_A * h
    lam = L_A + h * upvh
    hlam = h * lam
    num = (TWO_L_A * (ARB_2 + beta)) * inv1pg + beta * (ARB_2 * (TWO_L_A * lam - ARB_1) - beta.sq() * upvh)
    return num * (ARB_1 + hlam).inv()


def Gtilde_of_y(y):
    """Direct 7-op smooth G_tilde(y) = G(1 - y^2)/y = beta*(2*(1-y^2) + h*lam)/(1 + h*lam)."""
    om_y2 = ARB_1 - y.sq()
    g = om_y2.sqrt()
    beta = ARB_2 - ARB_2 * (y * (ARB_1 + g).inv())
    h = y * beta
    hlam = h * (L_A + h * (U_A + V_A * h))
    return (beta * (ARB_2 * om_y2 + hlam)) * (ARB_1 + hlam).inv()


def eval_case1_bulk(u, v, delta):
    d, s2_rho, Lam, al = params_from_delta(delta)
    u2 = u.sq()
    om_u = ARB_1 - u2
    dom = d * om_u
    w_sq = u2 + dom
    t_sq = ARB_1 - dom
    w_s = w_sq.sqrt()
    t_s = t_sq.sqrt()

    i_u1 = (u + ARB_1).inv()
    da0 = (u + w_s).inv()
    da2 = (w_s + ARB_1).inv()
    d0a2 = -(da0 * da2) * i_u1
    db0 = (u + t_s).inv()
    db2 = (t_s + ARB_1).inv()
    d0b2 = -(db0 * db2) * i_u1
    sqb = DD3Shared(u, ARB_1, i_u1, w_s, da0, da2, d0a2, t_s, db0, db2, d0b2)
    b_dd = DD3Shared(u2, ARB_1, ARB_1, w_sq, ARB_1, ARB_1, ARB_0, t_sq, ARB_1, ARB_1, ARB_0)
    psi_dd = psi_of_y(v * sqb)
    phi_dd = (b_dd * sqb) * psi_dd

    Z1 = (phi_dd.d0a2 + phi_dd.d0b2) * (ARB_1 / ARB_8)
    F1 = phi_dd.d02
    Sigma1 = al * (FOUR_L_A - v * psi_dd.v2) + (ARB_1 - al) * u2 * (FOUR_L_A - (v * u) * psi_dd.v0)
    E1 = Z1 * (Sigma1 + (Lam * s2_rho * v * om_u.sq()) * Z1) - MU0_OVER_16L2 * v * F1.sq()
    return Z1, E1


def eval_case1_polar(r_var, a_var, v, mode: int):
    if mode == 0:
        delta, tau = r_var, a_var
        u_s = tau
        u = delta * tau
        u2 = u.sq()
        w_s = (ARB_1 + tau.sq() * (ARB_1 - delta.sq())).sqrt()
    else:
        u, sig = r_var, a_var
        u_s = ARB_1
        delta = u * sig
        u2 = u.sq()
        w_s = (ARB_1 + sig.sq() * (ARB_1 - u2)).sqrt()

    d, s2_rho, Lam, al = params_from_delta(delta)
    om_u = ARB_1 - u2
    w = r_var * w_s
    t = (ARB_1 - d * om_u).sqrt()

    s_dd = DD3Shared(u, ARB_1, ARB_1, w, ARB_1, ARB_1, ARB_0, t, ARB_1, ARB_1, ARB_0)
    psi_dd = psi_of_y(v * s_dd)
    f_dd = (s_dd.sq() * s_dd) * psi_dd

    u_s2 = u_s.sq() if type(u_s) is QTM3 else ARB_1
    f_uw_over_upw = r_var * ((w_s.sq() + w_s * u_s + u_s2) * psi_dd.va + (r_var * u_s2 * u_s) * psi_dd.da0) * (u_s + w_s).inv()
    inv_u1 = (u + ARB_1).inv()
    d0a2 = (f_dd.d0a2 - f_uw_over_upw) * inv_u1 * (w + ARB_1).inv()
    upt = u + t
    d0b2 = (upt * f_dd.d0b2 - f_dd.db0) * inv_u1 * (upt * (t + ARB_1)).inv()

    Z1 = (d0a2 + d0b2) * (ARB_1 / ARB_8)
    F1 = f_dd.d02 * inv_u1
    Sigma1 = al * (FOUR_L_A - v * psi_dd.v2) + (ARB_1 - al) * u2 * (FOUR_L_A - (v * u) * psi_dd.v0)
    E1 = Z1 * (Sigma1 + (Lam * s2_rho * v * om_u.sq()) * Z1) - MU0_OVER_16L2 * v * F1.sq()
    return Z1, E1


def eval_case2_bulk(u, v, delta):
    d, s2_rho, Lam, al = params_from_delta(delta)
    u2 = u.sq()
    om_u = ARB_1 - u2
    dom = d * om_u
    w_sq = u2 + dom
    t_sq = ARB_1 - dom
    w_s = w_sq.sqrt()
    t_s = t_sq.sqrt()

    i_u1 = (u + ARB_1).inv()
    da0 = (u + w_s).inv()
    da2 = (w_s + ARB_1).inv()
    d0a2 = -(da0 * da2) * i_u1
    db0 = (u + t_s).inv()
    db2 = (t_s + ARB_1).inv()
    d0b2 = -(db0 * db2) * i_u1
    sqb = DD3Shared(u, ARB_1, i_u1, w_s, da0, da2, d0a2, t_s, db0, db2, d0b2)
    Gt_dd = Gtilde_of_y(v * sqb)
    chi_dd = sqb * Gt_dd

    Z2 = -(chi_dd.d0a2 + chi_dd.d0b2) * (ARB_1 / ARB_8)
    F2 = chi_dd.d02
    Sigma2 = al * u * Gt_dd.v0 + (ARB_1 - al) * Gt_dd.v2
    th_num = v + F2 * (ARB_1 / FOUR_L_A)
    E2 = Z2 * (Sigma2 + (Lam * s2_rho * om_u.sq()) * Z2) - MU0_A * th_num.sq()
    return Z2, E2


def eval_case2_polar(r_var, a_var, v, mode: int):
    if mode == 0:
        delta, tau = r_var, a_var
        u_s = tau
        u = delta * tau
        u2 = u.sq()
        w_s = (ARB_1 + tau.sq() * (ARB_1 - delta.sq())).sqrt()
        d_over_upw = delta * (tau + w_s).inv()
    else:
        u, sig = r_var, a_var
        u_s = ARB_1
        delta = u * sig
        u2 = u.sq()
        w_s = (ARB_1 + sig.sq() * (ARB_1 - u2)).sqrt()
        d_over_upw = (u * sig.sq()) * (ARB_1 + w_s).inv()

    d, _, Lam, al = params_from_delta(delta)
    om_u = ARB_1 - u2
    w = r_var * w_s
    upw = r_var * (u_s + w_s)
    t = (ARB_1 - d * om_u).sqrt()

    s_dd = DD3Shared(u, ARB_1, ARB_1, w, ARB_1, ARB_1, ARB_0, t, ARB_1, ARB_1, ARB_0)
    Gt_dd = Gtilde_of_y(v * s_dd)
    f_dd = s_dd * Gt_dd

    inv_u1 = (u + ARB_1).inv()
    upw_d0a2 = (upw * f_dd.d0a2 - f_dd.da0) * inv_u1 * (w + ARB_1).inv()
    upt = u + t
    d0b2 = (upt * f_dd.d0b2 - f_dd.db0) * inv_u1 * (upt * (t + ARB_1)).inv()

    Z2_tilde = -(upw_d0a2 + upw * d0b2) * (ARB_1 / ARB_8)
    F2 = f_dd.d02 * inv_u1
    Sigma2 = al * u * Gt_dd.v0 + (ARB_1 - al) * Gt_dd.v2
    th_num = v + F2 * (ARB_1 / FOUR_L_A)
    E2_tilde = Z2_tilde * (Sigma2 + (ARB_4 * Lam * (ARB_1 - d) * om_u.sq() * d_over_upw) * Z2_tilde) - (upw * MU0_A) * th_num.sq()
    return Z2_tilde, E2_tilde


def eval_case3_bulk(l, u, delta, phi1_hi=None, small_l_bound=False):
    d, s2_rho, Lam, al = params_from_delta(delta)
    l2 = l.sq()
    u2 = u.sq()
    z = ARB_1 - l2 - u2
    dz = d * z
    up = (u2 + dz).sqrt()

    Gt_dd = Gtilde_of_y(DD2(u, up, ARB_1))
    Y3_u = (Gt_dd.v1 + u * Gt_dd.d01) * (u + up).inv()

    if small_l_bound:
        # Exact integral lower bound: (G(l^2+dz)-G(l^2))/(dz) >= 4L - (2/3)*phi1_hi*(l_p^2+l_p*l+l^2)/(l_p+l)
        # >= 4L - (l + (2/3)*delta)*phi1_hi since l_p = sqrt(l^2 + d*z) <= l + delta!
        Y3_l = FOUR_L_A - (l + ARB_TWO_THIRDS * delta) * phi1_hi
        N_l = FOUR_L_A - l * psi_of_y(l)
    else:
        lp = (l2 + dz).sqrt()
        y_l = DD2(l, lp, ARB_1)
        N_dd = FOUR_L_A - y_l * psi_of_y(y_l)
        Y3_l = N_dd.v1 + (l2 * N_dd.d01) * (l + lp).inv()
        N_l = N_dd.v0

    Y3 = Y3_l + Y3_u
    K3 = Y3 * (ARB_8 * (ARB_1 - d) * z).inv()
    uGu = u * Gt_dd.v0
    l2Nl = l2 * N_l
    Theta = ARB_1 - (uGu - l2Nl) * (FOUR_L_A * z).inv()
    S_pair = al * uGu + (ARB_1 - al) * l2Nl
    E3 = K3 * (S_pair + (Lam * s2_rho * z.sq()) * K3) - MU0_A * Theta.sq()
    return Y3, E3


def eval_case3_polar(r_var, a_var, l, mode: int, box, phi1_hi=None, small_l_bound=False):
    l2 = l.sq()
    if mode == 0:
        delta, tau = r_var, a_var
        u = delta * tau
        u2 = u.sq()
        z = ARB_1 - l2 - u2
        up_s = (tau.sq() + z).sqrt()
        up = delta * up_s
        den_s = tau + up_s
        s_al_fac = tau
        lam_fac = ARB_1
    else:
        u, sig = r_var, a_var
        delta = u * sig
        u2 = u.sq()
        z = ARB_1 - l2 - u2
        up_s = (ARB_1 + sig.sq() * z).sqrt()
        up = u * up_s
        den_s = ARB_1 + up_s
        s_al_fac = ARB_1
        lam_fac = sig.sq()

    d, _, Lam, al = params_from_delta(delta)
    Gt_dd = Gtilde_of_y(DD2(u, up, ARB_1))
    Y3_u = (Gt_dd.v1 + u * Gt_dd.d01) * den_s.inv()

    if small_l_bound:
        Y3_l = FOUR_L_A - (l + ARB_TWO_THIRDS * delta) * phi1_hi
        N_l = FOUR_L_A - l * psi_of_y(l)
    else:
        lp = (l2 + d * z).sqrt()
        y_l = DD2(l, lp, ARB_1)
        N_dd = FOUR_L_A - y_l * psi_of_y(y_l)
        Y3_l = N_dd.v1 + (l2 * N_dd.d01) * (l + lp).inv()
        N_l = N_dd.v0

    Y3_tilde = Y3_u + r_var * Y3_l
    K3_tilde = Y3_tilde * (ARB_8 * (ARB_1 - d) * z).inv()
    uGu = u * Gt_dd.v0
    l2Nl = l2 * N_l
    Theta = ARB_1 - (uGu - l2Nl) * (FOUR_L_A * z).inv()
    # Exact box-local lower bound 1/r_var >= 1/box[0][1] on nonnegative bonus (1-al)*l^2*N(l) >= 0
    inv_r_lo = ARB_1 / F2A(box[0][1])
    S_over_r_lb = al * s_al_fac * Gt_dd.v0 + inv_r_lo * (ARB_1 - al) * l2Nl
    E3 = K3_tilde * (S_over_r_lb + (ARB_4 * Lam * lam_fac * (ARB_1 - d) * z.sq()) * K3_tilde) - MU0_A * Theta.sq()
    return Y3_tilde, E3


# ==============================================================================
# PART 1: Check 0 + 128-bit FD & Algebraic Identity Self-Audits
# ==============================================================================
def run_check0():
    t0 = time.time()
    print("=== PART 1: Check 0 (Kernel Concavity & 128-bit FD / QTM3 Identity Self-Audits) ===")
    # 1. Exact rational positivity of lambda(h) & 3-box cover invariants
    lam_min_fr = L_FR - (U_FR * U_FR) / (4 * V_FR)
    assert lam_min_fr == Fraction(499260, 788000) and lam_min_fr > Fraction(633, 1000)
    assert Fraction(13, 16) ** 2 + Fraction(19, 32) ** 2 == Fraction(1037, 1024) > 1
    assert 1 - Fraction(13, 16) ** 2 < Fraction(19, 32) ** 2
    assert DELTA_HI_FR * DELTA_HI_FR == Fraction(784, 15625) > D_MAX_FR

    # 2. 128-bit finite-difference & algebraic identity self-audit
    old_prec = ctx.prec
    ctx.prec = 128
    eps = arb(1) / arb(10 ** 9)
    for p_fr in (Fraction(1, 10), Fraction(1, 3), Fraction(1, 2), Fraction(4, 5)):
        p_a = F2A(p_fr)
        gj = G_jet4(p_a)
        gp_fd = (G_arb(p_a + eps) - G_arb(p_a - eps)) / (ARB_2 * eps)
        gpp_fd = (G_arb(p_a + eps) - ARB_2 * G_arb(p_a) + G_arb(p_a - eps)) / (eps * eps)
        g3_fd = (G_jet4(p_a + eps).v2 - G_jet4(p_a - eps).v2) / (ARB_2 * eps)
        g4_fd = (G_jet4(p_a + eps).v3 - G_jet4(p_a - eps).v3) / (ARB_2 * eps)
        assert bool(abs(gj.v1 - gp_fd) < arb("1e-10")), "G' FD mismatch"
        assert bool(abs(gj.v2 - gpp_fd) < arb("1e-10")), "G'' FD mismatch"
        assert bool(abs(gj.v3 - g3_fd) < arb("1e-10")), "G''' FD mismatch"
        assert bool(abs(gj.v4 - g4_fd) < arb("1e-10")), "G'''' FD mismatch"
    for t_fr in (Fraction(1, 100), Fraction(1, 10), Fraction(1, 4)):
        t_a = F2A(t_fr)
        p_a = t_a * t_a
        psi_v, phi1, w0 = corner_funcs_arb(t_a)
        gj = G_jet4(p_a)
        assert bool(abs((FOUR_L_A * p_a - t_a ** 3 * psi_v) - gj.v0) < arb("1e-20")), "psi identity failed"
        assert bool(abs((FOUR_L_A - t_a * phi1) - gj.v1) < arb("1e-20")), "phi1 identity failed"
        assert bool(abs((-w0 / t_a) - gj.v2) < arb("1e-20")), "w0 identity failed"
        bd = b_arb(p_a)
        assert bool(abs(ARB_4 * p_a * (ARB_1 - p_a) / (bd * bd) - (ARB_1 + bd * ARB_QUARTER) ** 2) < arb("1e-20")), "K_ode identity failed"

    # 3. 128-bit identity & QTM3 gradient/Hessian FD audit for ALL Case 1, 2, 3 evaluators
    def direct_c2(p0: arb, p1: arb, d: arb):
        z = p1 - p0
        g0, g1 = G_arb(p0), G_arb(p1)
        D = ARB_HALF * (G_arb(p0 + d * z) + G_arb(p1 - d * z) - g0 - g1)
        s = b_arb(d)
        Lam = LAM0_A * (ARB_1 + s * ARB_QUARTER) ** 2
        al = ARB_1 - Lam * (P20_A + P21_A * s)
        S = al * g1 + (ARB_1 - al) * g0
        sh = z - (g1 - g0) / FOUR_L_A
        return D, D * (S + Lam * D) - ARB_4 * MU0_A * d * (ARB_1 - d) * sh * sh

    c0 = QTM3.make_ctx(ARB_0, ARB_0, ARB_0, ARB_0, ARB_0, ARB_0)
    # Case 1 bulk + polar + QTM3 FD check
    for u_f, v_f, dlt_f in [(Fraction(1, 5), Fraction(1, 2), Fraction(1, 10)), (Fraction(1, 64), Fraction(3, 8), Fraction(1, 50)), (Fraction(1, 50), Fraction(3, 8), Fraction(1, 64))]:
        u_a, v_a, dlt_a = F2A(u_f), F2A(v_f), F2A(dlt_f)
        d_a = dlt_a * dlt_a
        D_ref, E_ref = direct_c2((u_a * v_a) ** 2, v_a ** 2, d_a)
        Z1, E1 = eval_case1_bulk(QTM3.var(u_a, c0, 0), QTM3.var(v_a, c0, 1), QTM3.var(dlt_a, c0, 2))
        fac = ARB_4 * d_a * (ARB_1 - d_a) * ((ARB_1 - u_a * u_a) ** 2) * (v_a ** 3)
        assert bool(abs(Z1.c0 * fac - D_ref) < arb("1e-25")), "Case 1 bulk D mismatch"
        assert bool(abs(E1.c0 * fac * v_a * v_a - E_ref) < arb("1e-25")), "Case 1 bulk E mismatch"
        if u_f <= dlt_f:
            Zp, Ep = eval_case1_polar(QTM3.var(dlt_a, c0, 0), QTM3.var(u_a / dlt_a, c0, 1), QTM3.var(v_a, c0, 2), 0)
        else:
            Zp, Ep = eval_case1_polar(QTM3.var(u_a, c0, 0), QTM3.var(dlt_a / u_a, c0, 1), QTM3.var(v_a, c0, 2), 1)
        assert bool(abs(Zp.c0 - Z1.c0) < arb("1e-25")) and bool(abs(Ep.c0 - E1.c0) < arb("1e-25")), "Case 1 polar mismatch"

    # Case 2 bulk + polar
    for u_f, v_f, dlt_f in [(Fraction(1, 5), Fraction(1, 2), Fraction(1, 10)), (Fraction(1, 64), Fraction(3, 8), Fraction(1, 50)), (Fraction(1, 50), Fraction(3, 8), Fraction(1, 64))]:
        u_a, v_a, dlt_a = F2A(u_f), F2A(v_f), F2A(dlt_f)
        d_a = dlt_a * dlt_a
        D_ref, E_ref = direct_c2(ARB_1 - v_a ** 2, ARB_1 - (u_a * v_a) ** 2, d_a)
        Z2, E2 = eval_case2_bulk(QTM3.var(u_a, c0, 0), QTM3.var(v_a, c0, 1), QTM3.var(dlt_a, c0, 2))
        fac = ARB_4 * d_a * (ARB_1 - d_a) * ((ARB_1 - u_a * u_a) ** 2) * v_a
        assert bool(abs(Z2.c0 * fac - D_ref) < arb("1e-25")), "Case 2 bulk D mismatch"
        assert bool(abs(E2.c0 * fac * v_a - E_ref) < arb("1e-25")), "Case 2 bulk E mismatch"
        w_a = (u_a * u_a + d_a * (ARB_1 - u_a * u_a)).sqrt()
        if u_f <= dlt_f:
            Zp, Ep = eval_case2_polar(QTM3.var(dlt_a, c0, 0), QTM3.var(u_a / dlt_a, c0, 1), QTM3.var(v_a, c0, 2), 0)
        else:
            Zp, Ep = eval_case2_polar(QTM3.var(u_a, c0, 0), QTM3.var(dlt_a / u_a, c0, 1), QTM3.var(v_a, c0, 2), 1)
        assert bool(abs(Zp.c0 - (u_a + w_a) * Z2.c0) < arb("1e-25")) and bool(abs(Ep.c0 - (u_a + w_a) * E2.c0) < arb("1e-25")), "Case 2 polar mismatch"

    # Case 3 bulk + polar
    for l_f, u_f, dlt_f in [(Fraction(1, 5), Fraction(1, 4), Fraction(1, 10)), (Fraction(1, 5), Fraction(1, 64), Fraction(1, 50)), (Fraction(1, 5), Fraction(1, 50), Fraction(1, 64))]:
        l_a, u_a, dlt_a = F2A(l_f), F2A(u_f), F2A(dlt_f)
        d_a = dlt_a * dlt_a
        p0, p1 = l_a * l_a, ARB_1 - u_a * u_a
        z_a = p1 - p0
        D_ref, E_ref = direct_c2(p0, p1, d_a)
        Y3, E3 = eval_case3_bulk(QTM3.var(l_a, c0, 0), QTM3.var(u_a, c0, 1), QTM3.var(dlt_a, c0, 2))
        assert bool(abs(Y3.c0 * ARB_HALF * d_a * z_a - D_ref) < arb("1e-25")), "Case 3 bulk D mismatch"
        assert bool(abs(E3.c0 * ARB_4 * d_a * (ARB_1 - d_a) * z_a * z_a - E_ref) < arb("1e-25")), "Case 3 bulk E mismatch"
        if u_f <= Fraction(1, 32) and dlt_f <= Fraction(1, 32):
            bx = [(Fraction(0), Fraction(1, 32)), (Fraction(0), Fraction(1)), (Fraction(1, 16), Fraction(19, 32))]
            if u_f <= dlt_f:
                Yp, Ep = eval_case3_polar(QTM3.var(dlt_a, c0, 0), QTM3.var(u_a / dlt_a, c0, 1), QTM3.var(l_a, c0, 2), 0, bx)
                assert bool(abs(Yp.c0 - dlt_a * Y3.c0) < arb("1e-25")) and bool(Ep.c0 <= E3.c0 + arb("1e-25"))
            else:
                Yp, Ep = eval_case3_polar(QTM3.var(u_a, c0, 0), QTM3.var(dlt_a / u_a, c0, 1), QTM3.var(l_a, c0, 2), 1, bx)
                assert bool(abs(Yp.c0 - u_a * Y3.c0) < arb("1e-25")) and bool(Ep.c0 <= E3.c0 + arb("1e-25"))

    # 128-bit FD check on QTM3 gradient & diagonal/cross Hessian on Case 2 bulk
    u_a, v_a, dlt_a = F2A(Fraction(1, 3)), F2A(Fraction(1, 2)), F2A(Fraction(1, 10))
    _, E_m = eval_case2_bulk(QTM3.var(u_a, c0, 0), QTM3.var(v_a, c0, 1), QTM3.var(dlt_a, c0, 2))
    _, E_up = eval_case2_bulk(QTM3.var(u_a + eps, c0, 0), QTM3.var(v_a, c0, 1), QTM3.var(dlt_a, c0, 2))
    _, E_um = eval_case2_bulk(QTM3.var(u_a - eps, c0, 0), QTM3.var(v_a, c0, 1), QTM3.var(dlt_a, c0, 2))
    _, E_vp = eval_case2_bulk(QTM3.var(u_a, c0, 0), QTM3.var(v_a + eps, c0, 1), QTM3.var(dlt_a, c0, 2))
    _, E_vm = eval_case2_bulk(QTM3.var(u_a, c0, 0), QTM3.var(v_a - eps, c0, 1), QTM3.var(dlt_a, c0, 2))
    _, E_dp = eval_case2_bulk(QTM3.var(u_a, c0, 0), QTM3.var(v_a, c0, 1), QTM3.var(dlt_a + eps, c0, 2))
    _, E_dm = eval_case2_bulk(QTM3.var(u_a, c0, 0), QTM3.var(v_a, c0, 1), QTM3.var(dlt_a - eps, c0, 2))
    _, E_uv = eval_case2_bulk(QTM3.var(u_a + eps, c0, 0), QTM3.var(v_a + eps, c0, 1), QTM3.var(dlt_a, c0, 2))
    assert bool(abs(E_m.g0 - (E_up.c0 - E_um.c0) / (ARB_2 * eps)) < arb("1e-10")), "QTM3 g0 FD mismatch"
    assert bool(abs(E_m.g1 - (E_vp.c0 - E_vm.c0) / (ARB_2 * eps)) < arb("1e-10")), "QTM3 g1 FD mismatch"
    assert bool(abs(E_m.g2 - (E_dp.c0 - E_dm.c0) / (ARB_2 * eps)) < arb("1e-10")), "QTM3 g2 FD mismatch"
    assert bool(abs(ARB_2 * E_m.q00 - (E_up.c0 - ARB_2 * E_m.c0 + E_um.c0) / (eps * eps)) < arb("1e-9")), "QTM3 q00 FD mismatch"
    assert bool(abs(E_m.q01 - (E_uv.c0 - E_up.c0 - E_vp.c0 + E_m.c0) / (eps * eps)) < arb("1e-7")), "QTM3 q01 FD mismatch"
    ctx.prec = old_prec

    # 4. Check 0 concavity intervals & phi1 upper bounds on [0, 1/16] and [0, 1/8]
    min_w0, min_1mt2w0 = 1e9, 1e9
    phi1_I1_hi = arb(-1e9)
    phi1_I2_hi = arb(-1e9)
    N_T = 32
    for i in range(N_T):
        t_iv = make_iv(Fraction(i, 4 * N_T), Fraction(i + 1, 4 * N_T))
        _, phi1, w0 = corner_funcs_arb(t_iv)
        v2 = ARB_1 - t_iv * t_iv * w0
        assert bool(w0 > 0) and bool(v2 > 0), f"Check 0(i) failed on t-slice {i}"
        min_w0 = min(min_w0, float(w0.lower()))
        min_1mt2w0 = min(min_1mt2w0, float(v2.lower()))
        if Fraction(i + 1, 4 * N_T) <= Fraction(1, 16):
            phi1_I1_hi = max(phi1_I1_hi, phi1.upper())
        if Fraction(i + 1, 4 * N_T) <= Fraction(1, 8):
            phi1_I2_hi = max(phi1_I2_hi, phi1.upper())
    assert bool(phi1_I1_hi > 0) and bool(phi1_I2_hi > 0)

    min_neg_gpp = 1e9
    N_P = 256
    for i in range(N_P):
        p_iv = make_iv(Fraction(1, 16) + Fraction(14 * i, 16 * N_P), Fraction(1, 16) + Fraction(14 * (i + 1), 16 * N_P))
        neg_gpp = -G_jet4(p_iv).v2
        assert bool(neg_gpp > 0), f"Check 0(ii) failed on p-slice {i}"
        min_neg_gpp = min(min_neg_gpp, float(neg_gpp.lower()))
    assert bool(G_jet4(ARB_HALF).v1 > 0)

    dt = time.time() - t0
    print(f"  [PASS] 128-bit FD & exact identity self-audits (Jet4 G/psi/phi1/w0/K_ode + ALL QTM3 Case 1,2,3 bulk/polar + QTM3 grad/Hess)")
    print(f"  [PASS] Check 0 ({N_T + N_P} ivs, {dt:.2f}s): G'' < 0 on (0,1) (w0 >= {min_w0:.5f}, 1-t^2*w0 >= {min_1mt2w0:.5f}, -G'' >= {min_neg_gpp:.5f}), phi1_[0,1/16] <= {float(phi1_I1_hi):.5f}, phi1_[0,1/8] <= {float(phi1_I2_hi):.5f}\n")
    return phi1_I1_hi, phi1_I2_hi


# ==============================================================================
# PART 2: Pure-sqrt Universal Profile S_sqrt(c), Curvature K_sup, Profile-to-Deficit
# ==============================================================================
def Y_sqrt_jet4(c: arb) -> Jet4:
    """Exact Jet4 of Y_sqrt(c) valid for ALL c in (0, 1) (C^infty across c = 1/2!)."""
    cj = Jet4.var(c)
    z = ARB_1 - ARB_2 * cj
    z2 = z * z
    w = (ARB_1 - z2).sqrt()
    t = z2 / (ARB_1 + w)
    P = Jet4(B_ARBS[5])
    for k in range(4, -1, -1):
        P = P * t + B_ARBS[k]
    return P * t + ARB_1


# Exact algebraic collar constants at 128-bit precision
_y1j = Y_sqrt_jet4(A1_A)
_y2j = Y_sqrt_jet4(A2_A)
Y1_A, Y1p_A = _y1j.v0, _y1j.v1
Y2_A, Y2p_A = _y2j.v0, _y2j.v1
W1_A = Y1_A - A1_A * Y1p_A
W2_A = Y2_A - A2_A * Y2p_A
RHO_ISO_A = W2_A / (W2_A - W1_A)
KAPPA0_A = Y2p_A + RHO_ISO_A * (Y1p_A - Y2p_A)

# Floats strictly for heuristic witness generation in Check 4 (ZERO trust!)
RHO_ISO_F = float(RHO_ISO_A.mid())
KAPPA0_F = float(KAPPA0_A.mid())
Y1_F = float(Y1_A.mid())
Y1p_F = float(Y1p_A.mid())


def piece_id_fr(lo: Fraction, hi: Fraction) -> int:
    if hi <= A1_FR:
        return 0
    if lo >= A1_FR and hi <= A2_FR:
        return 1
    if lo >= A2_FR and hi <= A3_FR:
        return 2
    if lo >= A3_FR and hi <= A4_FR:
        return 3
    if lo >= A4_FR:
        return 4
    return -1


def S_sqrt_jet4_piece(c: arb, pid: int) -> Jet4:
    if pid == 0:
        return Jet4(KAPPA0_A * c, KAPPA0_A, ARB_0, ARB_0, ARB_0)
    if pid == 4:
        return Jet4(KAPPA0_A * (ARB_1 - c), -KAPPA0_A, ARB_0, ARB_0, ARB_0)
    if pid == 2:
        return Y_sqrt_jet4(c)
    if pid == 1:
        yj = Y_sqrt_jet4(c)
        v0 = KAPPA0_A * c - RHO_ISO_A * (Y1_A + Y1p_A * (c - A1_A) - yj.v0)
        v1 = KAPPA0_A - RHO_ISO_A * (Y1p_A - yj.v1)
        return Jet4(v0, v1, RHO_ISO_A * yj.v2, RHO_ISO_A * yj.v3, RHO_ISO_A * yj.v4)
    u = ARB_1 - c
    yj = Y_sqrt_jet4(u)
    v0 = KAPPA0_A * u - RHO_ISO_A * (Y1_A + Y1p_A * (u - A1_A) - yj.v0)
    v1 = -(KAPPA0_A - RHO_ISO_A * (Y1p_A - yj.v1))
    return Jet4(v0, v1, RHO_ISO_A * yj.v2, -RHO_ISO_A * yj.v3, RHO_ISO_A * yj.v4)


def S_sqrt_pt_arb(c_fr: Fraction):
    c = F2A(c_fr)
    if c_fr <= A1_FR:
        return KAPPA0_A * c, KAPPA0_A
    if c_fr <= A2_FR:
        j = S_sqrt_jet4_piece(c, 1)
        return j.v0, j.v1
    if c_fr <= A3_FR:
        j = S_sqrt_jet4_piece(c, 2)
        return j.v0, j.v1
    if c_fr <= A4_FR:
        j = S_sqrt_jet4_piece(c, 3)
        return j.v0, j.v1
    return KAPPA0_A * (ARB_1 - c), -KAPPA0_A


def S_sqrt_dd_encl_arb(u_lo_fr: Fraction, u_hi_fr: Fraction) -> arb:
    u_a = max(Fraction(0), u_lo_fr)
    u_b = min(Fraction(1), u_hi_fr)
    res = None

    def add_v(v: arb):
        nonlocal res
        res = v if res is None else res.union(v)

    for pid, pa, pb in (
        (0, Fraction(0), A1_FR),
        (1, A1_FR, A2_FR),
        (2, A2_FR, A3_FR),
        (3, A3_FR, A4_FR),
        (4, A4_FR, Fraction(1)),
    ):
        lo = max(u_a, pa)
        hi = min(u_b, pb)
        if lo <= hi:
            if pid in (0, 4):
                add_v(ARB_0)
            else:
                add_v(S_sqrt_jet4_piece(make_iv(lo, hi), pid).v2)
    assert res is not None
    return res


def run_profile_and_deficit():
    t0 = time.time()
    print("=== PART 2: Pure-sqrt Profile S_sqrt(c), Curvature K_sup, & Profile-to-Deficit ===")
    assert bool(RHO_ISO_A > ARB_1) and bool(KAPPA0_A > ARB_0)
    assert bool(Y1p_A > Y2p_A) and bool(Y2p_A > ARB_0)

    # 128-bit FD self-audit of Y_sqrt_jet4 (1st through 4th derivatives)
    old_prec = ctx.prec
    ctx.prec = 128
    eps = arb(1) / arb(10 ** 9)
    for c_fr in (Fraction(1, 100), Fraction(1, 8), Fraction(1, 3)):
        c_a = F2A(c_fr)
        j = Y_sqrt_jet4(c_a)
        jm = Y_sqrt_jet4(c_a - eps)
        jp = Y_sqrt_jet4(c_a + eps)
        assert bool(abs(j.v1 - (jp.v0 - jm.v0) / (ARB_2 * eps)) < arb("1e-10") * (ARB_1 + abs(j.v1))), "Y_sqrt' FD mismatch"
        assert bool(abs(j.v2 - (jp.v0 - ARB_2 * j.v0 + jm.v0) / (eps * eps)) < arb("1e-10") * (ARB_1 + abs(j.v2))), "Y_sqrt'' FD mismatch"
        assert bool(abs(j.v3 - (jp.v2 - jm.v2) / (ARB_2 * eps)) < arb("1e-10") * (ARB_1 + abs(j.v3))), "Y_sqrt''' FD mismatch"
        assert bool(abs(j.v4 - (jp.v3 - jm.v3) / (ARB_2 * eps)) < arb("1e-10") * (ARB_1 + abs(j.v4))), "Y_sqrt'''' FD mismatch"
    ctx.prec = old_prec

    # Concavity & curvature ceiling K_sup < 7925/10000 via 1st-order Jet4 centered form
    K_SUP_A = F2A(Fraction(7925, 10000))

    def cert_K(a: Fraction, b: Fraction, pid: int, depth: int = 0):
        mid = (a + b) / 2
        hw = F2A((b - a) / 2)
        c_iv = make_iv(a, b)
        jm = S_sqrt_jet4_piece(F2A(mid), pid)
        ji = S_sqrt_jet4_piece(c_iv, pid)
        K_m = -(jm.v0 * jm.v2) / ARB_8
        Kp_iv = -(ji.v1 * ji.v2 + ji.v0 * ji.v3) / ARB_8
        K_iv = K_m + Kp_iv * (hw * arb(-1).union(ARB_1))
        if bool(K_iv > ARB_0) and bool(K_iv < K_SUP_A):
            return 1, float(K_iv.lower()), float(K_iv.upper())
        assert depth < 24, f"K_sup failed on [{float(a)}, {float(b)}]: {K_iv}"
        n1, l1, u1 = cert_K(a, mid, pid, depth + 1)
        n2, l2, u2 = cert_K(mid, b, pid, depth + 1)
        return n1 + n2, min(l1, l2), max(u1, u2)

    n_col, l_col, u_col = cert_K(A1_FR, A2_FR, 1)
    n_bod, l_bod, u_bod = cert_K(A2_FR, Fraction(1, 2), 2)
    K_EFF_A = K_SUP_A / (ARB_1 - KAPPA0_A / arb(1000))

    # Profile-to-Deficit at d = 1/20: H_def''(c) = -s1''(c) + s1(1/20)*S_sqrt''(c) > 0
    s1_005 = s1_arb(F2A(D_MAX_FR))

    def cert_Hdef_dd(a: Fraction, b: Fraction, pid: int, depth: int = 0):
        c_iv = make_iv(a, b)
        Spp = S_sqrt_jet4_piece(c_iv, pid).v2
        neg_s1pp = ARB_QUARTER * (ARB_1 / (c_iv * c_iv.sqrt()) + ARB_1 / ((ARB_1 - c_iv) * (ARB_1 - c_iv).sqrt()))
        val = neg_s1pp + s1_005 * Spp
        if bool(val > ARB_0):
            return 1, float(val.lower())
        assert depth < 20, f"H_def'' failed on [{float(a)}, {float(b)}]"
        mid = (a + b) / 2
        n1, l1 = cert_Hdef_dd(a, mid, pid, depth + 1)
        n2, l2 = cert_Hdef_dd(mid, b, pid, depth + 1)
        return n1 + n2, min(l1, l2)

    nd1, ld1 = cert_Hdef_dd(A1_FR, A2_FR, 1)
    nd2, ld2 = cert_Hdef_dd(A2_FR, Fraction(1, 2), 2)
    dt = time.time() - t0
    print(f"  [PASS] Algebraic collar constants: rho_iso = {RHO_ISO_A.str(14)}, kappa0 = {KAPPA0_A.str(14)}")
    print(f"  [PASS] Concavity & K_sup < 7925/10000 ({n_col + n_bod} centered leaves): K in [{min(l_col, l_bod):.6f}, {max(u_col, u_bod):.6f}], K_eff <= {float(K_EFF_A.upper()):.8f}")
    print(f"  [PASS] Profile-to-Deficit at d=1/20 ({nd1 + nd2} leaves, {dt:.2f}s): H_def'' >= +{min(ld1, ld2):.6f} > 0 on [1/256, 1/2] (analytic on (0, 1/256))\n")
    return K_EFF_A


# ==============================================================================
# PART 3: Check 1 (Small-x & Linear Half-Collar on 1 Universal Band)
# ==============================================================================
def run_check1(K_EFF_A: arb):
    t0 = time.time()
    print("=== PART 3: Check 1 (Small-x & Linear Half-Collar on 1 Universal Band H_univ) ===")
    u_max = F2A(Fraction(1, 200))
    t_min = (ARB_1 - u_max * u_max).sqrt()
    r0_a = MU0_A / LAM0_A
    sr0_a = r0_a.sqrt()
    b_hi = b_arb(F2A(D_MAX_FR))
    n_sub_s = 64
    min_margin = 1e9
    min_al, max_al = 1e9, -1e9
    for i in range(n_sub_s):
        s_iv = (b_hi * F2A(Fraction(i, n_sub_s))).union(b_hi * F2A(Fraction(i + 1, n_sub_s)))
        K_iv = (ARB_1 + s_iv * ARB_QUARTER) ** 2
        Lam_iv = LAM0_A * K_iv
        mu_iv = MU0_A * K_iv
        al1_iv = Lam_iv * (P20_A + P21_A * s_iv)
        al_iv = ARB_1 - al1_iv
        assert bool(Lam_iv > ARB_HALF) and bool(al_iv > ARB_HALF) and bool(al_iv < ARB_1)
        min_al = min(min_al, float(al_iv.lower()))
        max_al = max(max_al, float(al_iv.upper()))
        M2 = (ARB_1 / (ARB_4 * Lam_iv * Lam_iv)
              + (ARB_2 * Lam_iv - ARB_1) / (ARB_2 * Lam_iv * Lam_iv * (ARB_1 + t_min))
              + ((ARB_2 * al_iv - ARB_1) * u_max / (ARB_2 * Lam_iv * (ARB_1 + t_min))
                 + s_iv / (ARB_2 * L_A) * sr0_a) ** 2)
        dmax = u_max * u_max * M2
        assert bool(dmax < ARB_1)
        opk = ARB_4 * Lam_iv * M2 / (ARB_1 + (ARB_1 - dmax).sqrt())
        c0_max = sr0_a * u_max
        c1_chk = ARB_HALF - al_iv * (ARB_1 - t_min) / (ARB_2 * Lam_iv) - s_iv / FOUR_L_A * c0_max
        c2_chk = ARB_HALF - al1_iv * (ARB_1 - t_min) / (ARB_2 * Lam_iv) + s_iv / FOUR_L_A * c0_max
        ustar_max = ARB_2 * (Lam_iv * mu_iv).sqrt() * F2A(Fraction(2, 1000)) / opk
        margin = mu_iv / opk - K_EFF_A
        assert bool(c1_chk > ARB_0) and bool(c2_chk > ARB_0), "Check 1 c1/c2 failed"
        assert bool(ustar_max <= u_max), "Check 1 u* failed"
        assert bool(margin > ARB_0), f"Check 1 margin failed: {margin}"
        min_margin = min(min_margin, float(margin.lower()))
    print(f"  [PASS] Universal Band H_univ d in (0, 1/20] (mu0={MU0_FR}, Lam0={LAM0_FR}, p2=({P20_FR},{P21_FR})):")
    print(f"         alpha(s) in [{min_al:.5f}, {max_al:.5f}] subset (1/2, 1), C1 margin >= +{min_margin:.6f} ({n_sub_s} s-ivs, {time.time() - t0:.2f}s)\n")


# ==============================================================================
# PART 4: Check 3 (All 15 Strict M(3) Base Cases on d in (0, 81/1600] supset (0, 1/20])
# ==============================================================================
def run_check3():
    t0 = time.time()
    print("=== PART 4: Check 3 (All 15 Strict M(3) Monotone Orbits on d in (0, 1/20]) ===")
    verts3 = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    mono3 = []
    for mask in range(256):
        vals = [(mask >> i) & 1 for i in range(8)]
        if all(vals[i] <= vals[j] for i in range(8) for j in range(8) if all(verts3[i][k] <= verts3[j][k] for k in range(3))):
            mono3.append(vals)
    assert len(mono3) == 20
    strict_m3 = []
    for vals in mono3:
        s_v = sum(vals)
        if s_v in (0, 8):
            continue
        if s_v == 4 and any(all(vals[i] == verts3[i][k] for i in range(8)) for k in range(3)):
            continue
        strict_m3.append(vals)
    assert len(strict_m3) == 15

    def G_tilde_smooth(t: arb) -> arb:
        s = (ARB_1 - t * t).sqrt()
        q = ARB_1 - t / (ARB_1 + s)
        h = ARB_2 * t * q
        lam = L_A + h * (U_A + V_A * h)
        return (ARB_2 * q) * (ARB_2 * (ARB_1 - t * t) + h * lam) / (ARB_1 + h * lam)

    def G_over_sqrt_d(is_one: bool, q_val: arb, d_iv: arb) -> arb:
        r2 = d_iv * q_val
        r = sqrt_nn(r2)
        if is_one:
            return sqrt_nn(q_val) * G_tilde_smooth(r)
        s = (ARB_1 - r2).sqrt()
        qr = ARB_1 - r / (ARB_1 + s)
        h = ARB_2 * r * qr
        lam = L_A + h * (U_A + V_A * h)
        return sqrt_nn(d_iv) * q_val * ARB_4 * qr * (r + qr * lam) / (ARB_1 + h * lam)

    assert Fraction(9, 40) ** 2 > D_MAX_FR
    N_SUB = 32
    min_gap = 1e9
    for s_idx in range(N_SUB):
        u_iv = make_iv(Fraction(9 * s_idx, 40 * N_SUB), Fraction(9 * (s_idx + 1), 40 * N_SUB))
        d_iv = u_iv * u_iv
        bd_over_sqd = ARB_2 * (ARB_1 - u_iv / (ARB_1 + (ARB_1 - d_iv).sqrt()))
        for vals in strict_m3:
            c_fr = Fraction(sum(vals), 8)
            S_c, _ = S_sqrt_pt_arb(c_fr)
            y_num = ARB_0
            z_num = ARB_0
            for i in range(8):
                q_val = ARB_0
                for j in range(8):
                    if vals[j] != vals[i]:
                        dh = sum(verts3[i][k] != verts3[j][k] for k in range(3))
                        q_val = q_val + ((ARB_1 - d_iv) ** (3 - dh)) * (d_iv ** (dh - 1))
                y_num = y_num + G_over_sqrt_d(vals[i] == 1, q_val, d_iv)
                z_num = z_num + G_over_sqrt_d(vals[i] == 0, q_val, d_iv)
            gm = ((y_num / (ARB_8 * bd_over_sqd)) * (z_num / (ARB_8 * bd_over_sqd))).sqrt()
            diff = gm - S_c
            assert bool(diff > ARB_0), f"Check 3 failed at u-slice {s_idx}, vals={vals}: {diff}"
            min_gap = min(min_gap, float(diff.lower()))
    print(f"  [PASS] All 15 strict M(3) orbits certified on d in (0, 81/1600] supset (0, 1/20] ({N_SUB} u-slices, {time.time() - t0:.2f}s): min margin = +{min_gap:.6f}\n")


# ==============================================================================
# PART 5: Check 4 (Continuous 2D Bulk Certification on 1 Universal Band)
# ==============================================================================
def S_sqrt_fl(c: float) -> float:
    """Float evaluation strictly for heuristic (u1, u2) witness finding (ZERO trust!)."""
    if c > 0.5:
        c = 1.0 - c
    if c <= 0.0:
        return 0.0
    if c <= 1.0 / 256.0:
        return KAPPA0_F * c
    t = 1.0 - 2.0 * math.sqrt(c * (1.0 - c))
    Y = 1.0
    tk = 1.0
    for bk in B_FLS:
        tk *= t
        Y += bk * tk
    if c <= 0.25:
        return KAPPA0_F * c - RHO_ISO_F * (Y1_F + Y1p_F * (c - 1.0 / 256.0) - Y)
    return Y


def quad_min_lower_arb(h0: arb, h1: arb, L2: arb, half_w: arb) -> arb:
    q_neg = h0 - h1 * half_w + ARB_HALF * L2 * half_w * half_w
    q_pos = h0 + h1 * half_w + ARB_HALF * L2 * half_w * half_w
    lo_end = min(q_neg.lower(), q_pos.lower())
    if bool(L2 <= ARB_0):
        return lo_end
    L2_lo = L2.lower()
    if bool(L2_lo > ARB_0):
        if not bool(abs(h1) >= L2 * half_w):
            v_lo = (h0 - (h1 * h1) / (ARB_2 * L2)).lower()
            return min(lo_end, v_lo)
        return lo_end
    q_neg_c = h0 - h1 * half_w + ARB_HALF * L2_lo * half_w * half_w
    q_pos_c = h0 + h1 * half_w + ARB_HALF * L2_lo * half_w * half_w
    return min(q_neg_c.lower(), q_pos_c.lower())


def find_witness_minimax(cm_f, x_lo_f, x_hi_f, sr0_f, ep_params_fl, init_uv=None):
    Sc = S_sqrt_fl(cm_f)
    Sp_lo, Sm_lo = S_sqrt_fl(cm_f + 0.5 * x_lo_f), S_sqrt_fl(cm_f - 0.5 * x_lo_f)
    Sp_hi, Sm_hi = S_sqrt_fl(cm_f + 0.5 * x_hi_f), S_sqrt_fl(cm_f - 0.5 * x_hi_f)
    inv_4L = 1.0 / (4.0 * 0.672)

    def obj(u1: float, u2: float) -> float:
        if not (1e-8 < u1 < 0.9999 and 1e-8 < u2 < 0.9999):
            return -1e9
        t1 = math.sqrt(1.0 - u1 * u1)
        t2 = math.sqrt(1.0 - u2 * u2)
        c0_1 = sr0_f * u1
        c0_2 = sr0_f * u2
        C0 = math.sqrt(c0_1 * c0_2)
        om1 = 1.0 - t1
        om2 = 1.0 - t2
        worst = 1e9
        for s_f, inv_2Lam, al_f, al1_f in ep_params_fl:
            s_over_4L = s_f * inv_4L
            c1_1 = 0.5 - al_f * om1 * inv_2Lam - s_over_4L * c0_1
            c2_1 = 0.5 - al1_f * om1 * inv_2Lam + s_over_4L * c0_1
            c1_2 = 0.5 - al_f * om2 * inv_2Lam - s_over_4L * c0_2
            c2_2 = 0.5 - al1_f * om2 * inv_2Lam + s_over_4L * c0_2
            if c1_1 <= 1e-12 or c2_1 <= 1e-12 or c1_2 <= 1e-12 or c2_2 <= 1e-12:
                return -1e9
            A = math.sqrt(c1_1 * c2_2)
            B = math.sqrt(c2_1 * c1_2)
            v1 = A * Sp_lo + B * Sm_lo + C0 * x_lo_f - Sc
            v2 = A * Sp_hi + B * Sm_hi + C0 * x_hi_f - Sc
            if v1 < worst:
                worst = v1
            if v2 < worst:
                worst = v2
        return worst

    xm_f = 0.5 * (x_lo_f + x_hi_f)
    u0 = min(0.85, max(1e-5, 1.8 * xm_f / max(Sc, 1e-8)))
    best_u1, best_u2 = (u0, u0) if init_uv is None else init_uv
    best_v = obj(best_u1, best_u2)
    if init_uv is not None:
        v0 = obj(u0, u0)
        if v0 > best_v:
            best_u1, best_u2, best_v = u0, u0, v0

    step = min(0.2, max(1e-5, 0.3 * max(best_u1, best_u2)))
    dirs = ((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0), (1.0, 1.0), (-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0))
    for _ in range(28):
        improved = False
        for d1, d2 in dirs:
            nu1 = best_u1 + step * d1
            nu2 = best_u2 + step * d2
            nv = obj(nu1, nu2)
            if nv > best_v:
                best_u1, best_u2, best_v = nu1, nu2, nv
                improved = True
        if not improved:
            step *= 0.5
            if step < 1e-6 * max(1.0, best_u1):
                break
    return best_u1, best_u2


def run_check4():
    t0 = time.time()
    old_prec = ctx.prec
    ctx.prec = 64
    print("=== PART 5: Check 4 (Continuous 2D Bulk Inequality on 1 Universal Band H_univ) ===", flush=True)

    sr0_a = (MU0_A / LAM0_A).sqrt()
    sr0_f = float(sr0_a.mid())
    b_lo_a = ARB_0
    b_hi_a = b_arb(F2A(D_MAX_FR))

    ep_params_arb = []
    ep_params_fl = []
    for s_a in (b_lo_a, b_hi_a):
        Lam_a = LAM0_A * ((ARB_1 + s_a * ARB_QUARTER) ** 2)
        al1_a = Lam_a * (P20_A + P21_A * s_a)
        al_a = ARB_1 - al1_a
        ep_params_arb.append((s_a, Lam_a, al_a, al1_a))
        ep_params_fl.append((float(s_a.mid()), 0.5 / float(Lam_a.mid()), float(al_a.mid()), float(al1_a.mid())))

    segments = [
        (0, Fraction(1, 512), Fraction(1, 16), Fraction(2, 1), Fraction(0, 1),
         [Fraction(1, 512), Fraction(1, 256), Fraction(1, 128), Fraction(1, 64), Fraction(1, 32), Fraction(1, 16)]),
        (1, Fraction(1, 16), Fraction(5, 16), Fraction(1, 1), Fraction(1, 16),
         [Fraction(1, 16), Fraction(1, 8), Fraction(3, 16), Fraction(1, 4), Fraction(5, 16)]),
        (2, Fraction(5, 16), Fraction(1, 2), Fraction(0, 1), Fraction(3, 8),
         [Fraction(5, 16), Fraction(3, 8), Fraction(7, 16), Fraction(1, 2)]),
    ]
    th_init = [
        Fraction(0, 1), Fraction(1, 128), Fraction(1, 64), Fraction(1, 32),
        Fraction(1, 16), Fraction(1, 8), Fraction(1, 4), Fraction(1, 2), Fraction(1, 1),
    ]

    def eval_box_arb(ca_fr, cb_fr, tha_fr, thb_fr, ax_fr, bx_fr, x_bot_fr, u1_f, u2_f):
        u1_a = F2A(Fraction(max(1, min((1 << 30) - 1, round(u1_f * (1 << 30)))), 1 << 30))
        u2_a = F2A(Fraction(max(1, min((1 << 30) - 1, round(u2_f * (1 << 30)))), 1 << 30))
        t1_a = (ARB_1 - u1_a * u1_a).sqrt()
        t2_a = (ARB_1 - u2_a * u2_a).sqrt()
        c0_1 = sr0_a * u1_a
        c0_2 = sr0_a * u2_a
        C0_a = (c0_1 * c0_2).sqrt()

        ep_AB = []
        for s_a, Lam_a, al_a, al1_a in ep_params_arb:
            c1_1 = ARB_HALF - al_a * (ARB_1 - t1_a) / (ARB_2 * Lam_a) - s_a / FOUR_L_A * c0_1
            c2_1 = ARB_HALF - al1_a * (ARB_1 - t1_a) / (ARB_2 * Lam_a) + s_a / FOUR_L_A * c0_1
            c1_2 = ARB_HALF - al_a * (ARB_1 - t2_a) / (ARB_2 * Lam_a) - s_a / FOUR_L_A * c0_2
            c2_2 = ARB_HALF - al1_a * (ARB_1 - t2_a) / (ARB_2 * Lam_a) + s_a / FOUR_L_A * c0_2
            if not (bool(c1_1 > ARB_0) and bool(c2_1 > ARB_0) and bool(c1_2 > ARB_0) and bool(c2_2 > ARB_0)):
                return False, 0.0
            ep_AB.append(((c1_1 * c2_2).sqrt(), (c2_1 * c1_2).sqrt()))

        cm_fr = (ca_fr + cb_fr) / 2
        ca_a, cb_a, cm_a = F2A(ca_fr), F2A(cb_fr), F2A(cm_fr)
        c_iv = ca_a.union(cb_a)
        hw_a = F2A((cb_fr - ca_fr) / 2)
        hw3_over6 = (hw_a ** 3) / ARB_6
        pid_c = piece_id_fr(ca_fr, cb_fr)
        if pid_c >= 0:
            jc_m = S_sqrt_jet4_piece(cm_a, pid_c)
            Sm_val, Sm_der, Sm_dd = jc_m.v0, jc_m.v1, jc_m.v2
        else:
            Sm_val, Sm_der = S_sqrt_pt_arb(cm_fr)
            Sm_dd = None
            Sdd_c_fb = S_sqrt_dd_encl_arb(ca_fr, cb_fr)

        box_min_lo = 1e9
        for the_fr in (tha_fr, thb_fr):
            ae_fr = the_fr * ax_fr
            be_fr = (1 - the_fr) * x_bot_fr + the_fr * bx_fr
            ae_a, be_a = F2A(ae_fr), F2A(be_fr)
            xm_e_a = ae_a * cm_a + be_a
            cp_slope_fr = 1 + ae_fr / 2
            cm_slope_fr = 1 - ae_fr / 2
            cp_s, cm_s = F2A(cp_slope_fr), F2A(cm_slope_fr)
            cp_s2, cm_s2 = cp_s * cp_s, cm_s * cm_s

            cp_a_fr = cp_slope_fr * ca_fr + be_fr / 2
            cp_b_fr = cp_slope_fr * cb_fr + be_fr / 2
            cp_m_fr = cp_slope_fr * cm_fr + be_fr / 2
            cm_1_fr = cm_slope_fr * ca_fr - be_fr / 2
            cm_2_fr = cm_slope_fr * cb_fr - be_fr / 2
            cm_m_fr = cm_slope_fr * cm_fr - be_fr / 2
            cm_lo_fr = min(cm_1_fr, cm_2_fr)
            cm_hi_fr = max(cm_1_fr, cm_2_fr)

            pid_p = piece_id_fr(cp_a_fr, cp_b_fr)
            pid_n = piece_id_fr(cm_lo_fr, cm_hi_fr)

            if pid_c >= 0 and pid_p >= 0 and pid_n >= 0:
                jp_m = S_sqrt_jet4_piece(F2A(cp_m_fr), pid_p)
                jn_m = S_sqrt_jet4_piece(F2A(cm_m_fr), pid_n)
                cp_s3, cm_s3 = cp_s2 * cp_s, cm_s2 * cm_s
                same_piece = (pid_c == pid_p == pid_n)
                if same_piece:
                    hull_iv = make_iv(cm_lo_fr, cp_b_fr)
                    S3_c = S_sqrt_jet4_piece(c_iv, pid_c).v3
                    S4_hull = S_sqrt_jet4_piece(hull_iv, pid_c).v4
                    x_iv = make_iv(ae_fr * ca_fr + be_fr, ae_fr * cb_fr + be_fr)
                else:
                    S3_c = S_sqrt_jet4_piece(c_iv, pid_c).v3
                    S3_p = S_sqrt_jet4_piece(make_iv(cp_a_fr, cp_b_fr), pid_p).v3
                    S3_n = S_sqrt_jet4_piece(make_iv(cm_lo_fr, cm_hi_fr), pid_n).v3

                for A_a, B_a in ep_AB:
                    H0 = A_a * jp_m.v0 + B_a * jn_m.v0 + C0_a * xm_e_a - Sm_val
                    H1 = A_a * cp_s * jp_m.v1 + B_a * cm_s * jn_m.v1 + C0_a * ae_a - Sm_der
                    H2_m = A_a * cp_s2 * jp_m.v2 + B_a * cm_s2 * jn_m.v2 - Sm_dd
                    if same_piece:
                        H3_iv = (A_a * cp_s3 + B_a * cm_s3 - ARB_1) * S3_c + (ARB_HALF * x_iv) * (A_a * cp_s3 * S4_hull - B_a * cm_s3 * S4_hull)
                    else:
                        H3_iv = A_a * cp_s3 * S3_p + B_a * cm_s3 * S3_n - S3_c
                    rem3 = abs(H3_iv).upper() * hw3_over6
                    lo_val = quad_min_lower_arb(H0 - rem3, H1, H2_m.lower(), hw_a)
                    if not bool(lo_val > ARB_0):
                        return False, 0.0
                    box_min_lo = min(box_min_lo, float(lo_val.lower()))
            else:
                Sdd_c = S_sqrt_dd_encl_arb(ca_fr, cb_fr) if Sm_dd is not None else Sdd_c_fb
                Sp_val, Sp_der = S_sqrt_pt_arb(cp_m_fr)
                Sn_val, Sn_der = S_sqrt_pt_arb(cm_m_fr)
                Sdd_p = S_sqrt_dd_encl_arb(cp_a_fr, cp_b_fr)
                Sdd_n = S_sqrt_dd_encl_arb(cm_lo_fr, cm_hi_fr)
                for A_a, B_a in ep_AB:
                    H0 = A_a * Sp_val + B_a * Sn_val + C0_a * xm_e_a - Sm_val
                    H1 = A_a * cp_s * Sp_der + B_a * cm_s * Sn_der + C0_a * ae_a - Sm_der
                    H2 = A_a * cp_s2 * Sdd_p + B_a * cm_s2 * Sdd_n - Sdd_c
                    lo_val = quad_min_lower_arb(H0, H1, H2.lower(), hw_a)
                    if not bool(lo_val > ARB_0):
                        return False, 0.0
                    box_min_lo = min(box_min_lo, float(lo_val.lower()))
        return True, box_min_lo

    total_leaves = 0
    total_splits = 0
    hint_hits = 0
    min_leaf_abs = 1e9
    seg_counts = [0, 0, 0]

    for seg_id, c_s0, c_s1, ax_fr, bx_fr, strip_pts in segments:
        assert strip_pts[0] == c_s0 and strip_pts[-1] == c_s1
        area_acc = Fraction(0, 1)
        for k in range(len(strip_pts) - 1):
            c_left_fr = strip_pts[k]
            c_right_fr = strip_pts[k + 1]
            S_left_a, _ = S_sqrt_pt_arb(c_left_fr)
            x_bot_raw = F2A(Fraction(2, 1000)) * S_left_a.lower()
            x_bot_num = math.floor(float(x_bot_raw.lower()) * (1 << 30)) - 1
            x_bot_fr = Fraction(x_bot_num, 1 << 30)
            assert bool(F2A(x_bot_fr) > ARB_0) and bool(F2A(x_bot_fr) <= F2A(Fraction(2, 1000)) * S_left_a)

            stack = [(c_left_fr, c_right_fr, th_init[ti], th_init[ti + 1], 0, None) for ti in range(len(th_init) - 1)]
            while stack:
                ca_fr, cb_fr, tha_fr, thb_fr, depth, hint_uv = stack.pop()
                ok_box = False
                box_min_lo = 0.0
                used_uv = hint_uv

                if hint_uv is not None:
                    ok_box, box_min_lo = eval_box_arb(ca_fr, cb_fr, tha_fr, thb_fr, ax_fr, bx_fr, x_bot_fr, hint_uv[0], hint_uv[1])
                    if ok_box:
                        hint_hits += 1

                if not ok_box:
                    cm_f = float((ca_fr + cb_fr) / 2)
                    x_top_f = float(ax_fr) * cm_f + float(bx_fr)
                    xb_f = float(x_bot_fr)
                    x_lo_f = (1.0 - float(tha_fr)) * xb_f + float(tha_fr) * x_top_f
                    x_hi_f = (1.0 - float(thb_fr)) * xb_f + float(thb_fr) * x_top_f
                    u1_f, u2_f = find_witness_minimax(cm_f, x_lo_f, x_hi_f, sr0_f, ep_params_fl, hint_uv)
                    used_uv = (u1_f, u2_f)
                    ok_box, box_min_lo = eval_box_arb(ca_fr, cb_fr, tha_fr, thb_fr, ax_fr, bx_fr, x_bot_fr, u1_f, u2_f)

                if ok_box:
                    total_leaves += 1
                    seg_counts[seg_id] += 1
                    min_leaf_abs = min(min_leaf_abs, box_min_lo)
                    area_acc += (cb_fr - ca_fr) * (thb_fr - tha_fr)
                else:
                    assert depth < 26, f"Check 4 depth exceeded on seg {seg_id}"
                    total_splits += 1
                    cm_fr = (ca_fr + cb_fr) / 2
                    thm_fr = (tha_fr + thb_fr) / 2
                    c_rel = float(cb_fr - ca_fr) / float(cb_fr)
                    x_top_f = float(ax_fr) * float(cm_fr) + float(bx_fr)
                    xb_f = float(x_bot_fr)
                    x_lo_f = (1.0 - float(tha_fr)) * xb_f + float(tha_fr) * x_top_f
                    x_hi_f = (1.0 - float(thb_fr)) * xb_f + float(thb_fr) * x_top_f
                    x_rel = (x_hi_f - x_lo_f) / max(x_lo_f, 1e-12)
                    if c_rel >= 0.4 * x_rel:
                        stack.append((ca_fr, cm_fr, tha_fr, thb_fr, depth + 1, used_uv))
                        stack.append((cm_fr, cb_fr, tha_fr, thb_fr, depth + 1, used_uv))
                    else:
                        stack.append((ca_fr, cb_fr, tha_fr, thm_fr, depth + 1, used_uv))
                        stack.append((ca_fr, cb_fr, thm_fr, thb_fr, depth + 1, used_uv))
        assert area_acc == (c_s1 - c_s0), f"Check 4 dyadic area mismatch on seg {seg_id}"

    ctx.prec = old_prec
    print(f"  [PASS] 1-BAND UNIVERSAL CHECK 4 CERTIFIED ({time.time() - t0:.2f}s): {total_leaves} leaves ({total_splits} splits, hint_hits={hint_hits}, segs={seg_counts}), min_leaf_abs = +{min_leaf_abs:.3e}, exact dyadic area = 3/3\n", flush=True)
    return total_leaves


# ==============================================================================
# PART 6: Check 2 (Unified 1-Band QTM3 3-Box Cover + Polar Blow-Ups on (0, 1/20])
# ==============================================================================
def verify_qtm3_box(name, eval_fn, box_init, needs_box=False, max_leaves=100000):
    old_prec = ctx.prec
    ctx.prec = 64
    t0 = time.time()
    stack = [box_init]
    leaves = 0
    vol_acc = Fraction(0, 1)
    min_c1 = float("inf")
    min_c2 = float("inf")
    while stack:
        box = stack.pop()
        m0 = F2A((box[0][0] + box[0][1]) / 2)
        m1 = F2A((box[1][0] + box[1][1]) / 2)
        m2 = F2A((box[2][0] + box[2][1]) / 2)
        w0 = F2A((box[0][1] - box[0][0]) / 2)
        w1 = F2A((box[1][1] - box[1][0]) / 2)
        w2 = F2A((box[2][1] - box[2][0]) / 2)
        r0 = make_iv(box[0][0], box[0][1]) - m0
        r1 = make_iv(box[1][0], box[1][1]) - m1
        r2 = make_iv(box[2][0], box[2][1]) - m2
        ctx_r = QTM3.make_ctx(r0, r1, r2, w0, w1, w2)

        v0, v1, v2 = QTM3.var(m0, ctx_r, 0), QTM3.var(m1, ctx_r, 1), QTM3.var(m2, ctx_r, 2)
        t1, t2 = eval_fn(v0, v1, v2, box) if needs_box else eval_fn(v0, v1, v2)
        ok1, b1 = t1.bound_lower_pos()
        ok2, b2 = t2.bound_lower_pos()
        if ok1 and ok2:
            leaves += 1
            vol_acc += (box[0][1] - box[0][0]) * (box[1][1] - box[1][0]) * (box[2][1] - box[2][0])
            min_c1 = min(min_c1, float(b1.lower()))
            min_c2 = min(min_c2, float(b2.lower()))
            continue

        if bool(t1.c0 <= 0) or bool(t2.c0 <= 0):
            raise AssertionError(f"[{name}] Midpoint FAILED: c0=({float(t1.c0.mid())}, {float(t2.c0.mid())}) at box={[(float(a), float(b)) for a, b in box]}")
        if leaves + len(stack) > max_leaves:
            raise AssertionError(f"[{name}] Exceeded max_leaves={max_leaves}")

        tf = t2 if not ok2 else t1
        e0 = float((abs(tf.g0) * w0 + abs(tf.q00) * w0 * w0 + abs(tf.q01) * w0 * w1 + abs(tf.q02) * w0 * w2).upper())
        e1 = float((abs(tf.g1) * w1 + abs(tf.q11) * w1 * w1 + abs(tf.q01) * w0 * w1 + abs(tf.q12) * w1 * w2).upper())
        e2 = float((abs(tf.g2) * w2 + abs(tf.q22) * w2 * w2 + abs(tf.q02) * w0 * w2 + abs(tf.q12) * w1 * w2).upper())
        rem_mag = float(abs(tf.rem).upper())
        w = [float(box[i][1] - box[i][0]) for i in range(3)]
        if (not math.isfinite(e0) or not math.isfinite(e1) or not math.isfinite(e2)
                or not math.isfinite(rem_mag) or rem_mag > 0.35 * (e0 + e1 + e2)):
            dim = max(range(3), key=lambda i: w[i])
        else:
            scores = [e0 + 1e-4 * w[0], e1 + 1e-4 * w[1], e2 + 1e-4 * w[2]]
            dim = max(range(3), key=lambda i: scores[i])

        a, b = box[dim]
        mid = (a + b) / 2
        left = list(box)
        left[dim] = (a, mid)
        right = list(box)
        right[dim] = (mid, b)
        stack.append(right)
        stack.append(left)

    vol_exp = (box_init[0][1] - box_init[0][0]) * (box_init[1][1] - box_init[1][0]) * (box_init[2][1] - box_init[2][0])
    assert vol_acc == vol_exp, f"[{name}] Volume mismatch: {vol_acc} != {vol_exp}"
    ctx.prec = old_prec
    print(f"    [PASS] {name:26s}: {leaves:5d} leaves ({time.time() - t0:5.2f}s), min_Z={min_c1:.3e}, min_E={min_c2:.3e}", flush=True)
    return leaves, vol_exp


def run_check2(phi1_I1_hi: arb, phi1_I2_hi: arb):
    t0 = time.time()
    print("=== PART 6: Check 2 (Unified 1-Band QTM3 3-Box Cover on ALL of d in (0, 784/15625] supset (0, 1/20]) ===", flush=True)
    V_MAX = Fraction(13, 16)
    LU_MAX = Fraction(19, 32)
    D1 = Fraction(1, 8)
    L1 = Fraction(1, 16)
    L0 = Fraction(1, 32)

    # --- CASE 1: [0, 1]_u x [0, 13/16]_v x [0, 28/125]_delta ---
    c1_leaves = 0
    l, v1a = verify_qtm3_box("Case1A (d>=1/8)", eval_case1_bulk, [(Fraction(0), Fraction(1)), (Fraction(0), V_MAX), (D1, DELTA_HI_FR)])
    c1_leaves += l
    l, v1b = verify_qtm3_box("Case1B (u>=1/8,d<=1/8)", eval_case1_bulk, [(D1, Fraction(1)), (Fraction(0), V_MAX), (Fraction(0), D1)])
    c1_leaves += l
    l, v1c1 = verify_qtm3_box("Case1C-i (u<=d<=1/8)", lambda dlt, tau, v: eval_case1_polar(dlt, tau, v, 0), [(Fraction(0), D1), (Fraction(0), Fraction(1)), (Fraction(0), V_MAX)])
    c1_leaves += l
    l, v1c2 = verify_qtm3_box("Case1C-ii (d<=u<=1/8)", lambda u, sig, v: eval_case1_polar(u, sig, v, 1), [(Fraction(0), D1), (Fraction(0), Fraction(1)), (Fraction(0), V_MAX)])
    c1_leaves += l
    # Exact geometric cover check in (u, v, delta): two polar triangles have Jacobian dlt and u,
    # each covering half of [0, D1]^2 x [0, V_MAX] (total volume = D1^2 * V_MAX).
    assert v1c1 == D1 * V_MAX and v1c2 == D1 * V_MAX
    assert v1a + v1b + D1 * D1 * V_MAX == Fraction(1) * V_MAX * DELTA_HI_FR

    # --- CASE 2: [0, 1]_u x [0, 13/16]_v x [0, 28/125]_delta ---
    c2_leaves = 0
    l, v2a = verify_qtm3_box("Case2A (d>=1/8)", eval_case2_bulk, [(Fraction(0), Fraction(1)), (Fraction(0), V_MAX), (D1, DELTA_HI_FR)])
    c2_leaves += l
    l, v2b = verify_qtm3_box("Case2B (u>=1/8,d<=1/8)", eval_case2_bulk, [(D1, Fraction(1)), (Fraction(0), V_MAX), (Fraction(0), D1)])
    c2_leaves += l
    l, v2c1 = verify_qtm3_box("Case2C-i (u<=d<=1/8)", lambda dlt, tau, v: eval_case2_polar(dlt, tau, v, 0), [(Fraction(0), D1), (Fraction(0), Fraction(1)), (Fraction(0), V_MAX)])
    c2_leaves += l
    l, v2c2 = verify_qtm3_box("Case2C-ii (d<=u<=1/8)", lambda u, sig, v: eval_case2_polar(u, sig, v, 1), [(Fraction(0), D1), (Fraction(0), Fraction(1)), (Fraction(0), V_MAX)])
    c2_leaves += l
    assert v2c1 == D1 * V_MAX and v2c2 == D1 * V_MAX
    assert v2a + v2b + D1 * D1 * V_MAX == Fraction(1) * V_MAX * DELTA_HI_FR

    # --- CASE 3: [0, 19/32]_l x [0, 19/32]_u x [0, 28/125]_delta ---
    c3_leaves = 0
    # Slice A: delta in [1/16, 28/125] (l_p, u_p >= sqrt(d*z) >= (1/16)*sqrt(151/512) > 0)
    l, v3a = verify_qtm3_box("Case3A (d>=1/16)", eval_case3_bulk, [(Fraction(0), LU_MAX), (Fraction(0), LU_MAX), (L1, DELTA_HI_FR)])
    c3_leaves += l
    # Slice A2: u in [0, 1/32], delta in [1/32, 1/16] (l_p, u_p >= (1/32)*sqrt(151/512) > 0)
    l, v3a2 = verify_qtm3_box("Case3A2 (u<=1/32,d in 1/32..1/16)", eval_case3_bulk, [(Fraction(0), LU_MAX), (Fraction(0), L0), (L0, L1)])
    c3_leaves += l
    # Slice B: u in [1/32, 19/32], delta in [0, 1/16]
    l, v3b1 = verify_qtm3_box("Case3B-i (l,u>=1/32,d<=1/16)", eval_case3_bulk, [(L0, LU_MAX), (L0, LU_MAX), (Fraction(0), L1)])
    c3_leaves += l
    l, v3b2 = verify_qtm3_box("Case3B-ii (l<=1/32,d in 1/32..1/16)", eval_case3_bulk, [(Fraction(0), L0), (L0, LU_MAX), (L0, L1)])
    c3_leaves += l
    # On l, delta in [0, 1/32]: l_p = sqrt(l^2 + d*z) <= l + delta <= 1/16, so phi_1 <= phi1_I1_hi
    l, v3b3 = verify_qtm3_box("Case3B-iii (l,d<=1/32,u>=1/32)", lambda ll, uu, dd: eval_case3_bulk(ll, uu, dd, phi1_I1_hi, True), [(Fraction(0), L0), (L0, LU_MAX), (Fraction(0), L0)])
    c3_leaves += l
    assert v3b1 + v3b2 + v3b3 == LU_MAX * (LU_MAX - L0) * L1
    # Polar corner (u, delta) in [0, 1/32]^2: two exact triangles u <= delta and delta <= u
    l, v3ci1 = verify_qtm3_box("Case3C-i (u<=d<=1/32,l>=1/32)", lambda dd, tt, ll, b: eval_case3_polar(dd, tt, ll, 0, b), [(Fraction(0), L0), (Fraction(0), Fraction(1)), (L0, LU_MAX)], needs_box=True)
    c3_leaves += l
    l, v3ci2 = verify_qtm3_box("Case3C-i (u<=d<=1/32,l<=1/32)", lambda dd, tt, ll, b: eval_case3_polar(dd, tt, ll, 0, b, phi1_I1_hi, True), [(Fraction(0), L0), (Fraction(0), Fraction(1)), (Fraction(0), L0)], needs_box=True)
    c3_leaves += l
    assert v3ci1 + v3ci2 == L0 * Fraction(1) * LU_MAX
    l, v3cii1 = verify_qtm3_box("Case3C-ii (d<=u<=1/32,l>=1/32)", lambda uu, ss, ll, b: eval_case3_polar(uu, ss, ll, 1, b), [(Fraction(0), L0), (Fraction(0), Fraction(1)), (L0, LU_MAX)], needs_box=True)
    c3_leaves += l
    l, v3cii2 = verify_qtm3_box("Case3C-ii (d<=u<=1/32,l<=1/32)", lambda uu, ss, ll, b: eval_case3_polar(uu, ss, ll, 1, b, phi1_I1_hi, True), [(Fraction(0), L0), (Fraction(0), Fraction(1)), (Fraction(0), L0)], needs_box=True)
    c3_leaves += l
    assert v3cii1 + v3cii2 == L0 * Fraction(1) * LU_MAX
    assert v3a + v3a2 + (v3b1 + v3b2 + v3b3) + L0 * L0 * LU_MAX == LU_MAX * LU_MAX * DELTA_HI_FR

    tot = c1_leaves + c2_leaves + c3_leaves
    print(f"  [PASS] 1-BAND UNIVERSAL CHECK 2 CERTIFIED ({time.time() - t0:.2f}s): {tot} total leaves [Case1={c1_leaves}, Case2={c2_leaves}, Case3={c3_leaves}], exact 3-box volume conservation = 3/3\n", flush=True)
    return tot


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only-check2", action="store_true", help="Run Part 0, Check 0, and Check 2 only")
    args = parser.parse_args()
    t_start = time.time()
    loc = audit_self_ast()
    print(f"=== PART 0: Pure-sqrt Python AST Self-Audit PASS ({loc} LOC, ZERO ln/exp/erfinv/pi/trig/numpy/scipy) ===\n")
    phi1_I1_hi, phi1_I2_hi = run_check0()
    if args.only_check2:
        run_check2(phi1_I1_hi, phi1_I2_hi)
        print(f"=== CHECK 2 ONLY COMPLETE IN {time.time() - t_start:.2f}s ===")
        return
    K_EFF_A = run_profile_and_deficit()
    run_check1(K_EFF_A)
    run_check3()
    n_c4 = run_check4()
    n_c2 = run_check2(phi1_I1_hi, phi1_I2_hi)
    print(f"=== ALL 6 PARTS COMPLETE — 1-BAND UNIVERSAL PURE-SQRT CERTIFICATION OF rho in [9/10, 1): {n_c2 + n_c4} TOTAL CHECK2+4 LEAVES IN {time.time() - t_start:.2f}s ===")


if __name__ == "__main__":
    main()
