#!/usr/bin/env python3
"""
Fast Zero-Trust python-flint (arb) Interval-Arithmetic Verifier for the
Single-Sheet (or Multi-Sheet) Bivariate r-Parametrized Upper-Half Induction of
Conjecture 3.11 (`conj:tsallis_half`, arXiv:2612.11578v1).

Uses ONLY the Python standard library and `python-flint` (`flint.arb`, `flint.arb_poly`, `flint.ctx`):
  - ZERO `numpy`, ZERO `scipy`, ZERO floating-point trust, ZERO grid-sampling assumptions.
  - ZERO complex arithmetic, ZERO numerical quadrature, ZERO Gaussian/trigonometric special functions.
  - Passes the exact Part 0 Python AST self-audit from `verify_v2.py`.

Rigorous accelerations over `w1_r1_cert_upper.py`:
  1. (S1) 2nd-order rigorous Taylor Model (`QTM3`) with exact cubic Lagrange/algebraic remainders
     (taking `R_hull = c.union(c + dt)` for `sqrt`), exact 1D/2D/3D positive-definite quadratic
     minimization in `bound_lower_pos()`, and shared-endpoint divided differences (`DD3Shared`)
     eliminating duplicate endpoint evaluations between `w_sq` and `t_sq`.
  2. (S3) C-level `arb_poly` Taylor shifts `sh(arb_poly([dm_I, 1]))` (replacing O(deg^2) Python
     binomial loops), per-trapezoid `(s_lo, s_hi)` shift caching, and exact 3D monotonicity
     corner reduction.
  3. (S4) Shared `r`-interval binomial-power caching and pre-packed nonnegative complement terms
     across all 207 nontrivial `M(5) = 7,581` monotone S_5-orbits.
"""
import argparse
import ast
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction
from flint import arb, arb_poly, ctx

ctx.prec = 64

ZERO = arb(0)
ONE = arb(1)
TWO = arb(2)
FOUR = arb(4)
EIGHT = arb(8)
SIXTEEN = arb(16)
HALF = ONE / TWO


# =============================================================================
# Part 0: Embedded Elementary AST Self-Audit (identical policy to verify_v2.py)
# =============================================================================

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


# =============================================================================
# Exact Rational -> arb Conversion Helpers
# =============================================================================

def to_frac(val) -> Fraction:
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, str):
        return Fraction(val)
    return Fraction(str(val))


def frac_to_arb(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def make_interval(lo: Fraction, hi: Fraction) -> arb:
    return frac_to_arb(lo).union(frac_to_arb(hi))


def arb_gt_zero(x: arb) -> bool:
    return bool(x > 0)


def arb_le_zero(x: arb) -> bool:
    return bool(x <= 0)


# =============================================================================
# 2nd-Order Rigorous Taylor Model (QTM3) in arb for O(w^3) Enclosures
# =============================================================================

class QTM3:
    """
    Rigorous 2nd-order Taylor model on a 3D box m + [-w0, w0] x [-w1, w1] x [-w2, w2]:
      f(m + r) in c0 + sum_i g_i r_i + sum_i q_ii r_i^2 + sum_{i<j} q_ij r_i r_j + rem.
    All remainder operations use exact algebraic identities (mul, sq, inv) or Taylor's
    theorem with convex hull R_hull = c.union(c + dt) enclosing all intermediate points (sqrt).
    """

    __slots__ = (
        "c0",
        "g0",
        "g1",
        "g2",
        "q00",
        "q11",
        "q22",
        "q01",
        "q02",
        "q12",
        "rem",
        "ctx_r",
        "_d1",
        "_d2",
        "_dt",
    )

    def __init__(self, c0, g0, g1, g2, q00, q11, q22, q01, q02, q12, rem, ctx_r):
        self.c0 = c0
        self.g0 = g0
        self.g1 = g1
        self.g2 = g2
        self.q00 = q00
        self.q11 = q11
        self.q22 = q22
        self.q01 = q01
        self.q02 = q02
        self.q12 = q12
        self.rem = rem
        self.ctx_r = ctx_r
        self._d1 = None
        self._d2 = None
        self._dt = None

    @staticmethod
    def make_ctx(r0, r1, r2, w0, w1, w2):
        sq0 = ZERO.union(w0 * w0)
        sq1 = ZERO.union(w1 * w1)
        sq2 = ZERO.union(w2 * w2)
        p01 = r0 * r1
        p02 = r0 * r2
        p12 = r1 * r2
        return (r0, r1, r2, sq0, sq1, sq2, p01, p02, p12, w0, w1, w2)

    @staticmethod
    def var(m: arb, ctx_r, idx: int):
        if idx == 0:
            return QTM3(m, ONE, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ctx_r)
        if idx == 1:
            return QTM3(m, ZERO, ONE, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ctx_r)
        return QTM3(m, ZERO, ZERO, ONE, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ctx_r)

    def parts(self):
        if self._dt is None:
            r0, r1, r2, sq0, sq1, sq2, p01, p02, p12, _, _, _ = self.ctx_r
            d1 = self.g0 * r0 + self.g1 * r1 + self.g2 * r2
            d2 = (
                self.q00 * sq0
                + self.q11 * sq1
                + self.q22 * sq2
                + self.q01 * p01
                + self.q02 * p02
                + self.q12 * p12
            )
            self._d1 = d1
            self._d2 = d2
            self._dt = d1 + d2 + self.rem
        return self._d1, self._d2, self._dt

    def bound_lower_pos(self):
        """
        Return (ok_gt_zero, lower_enclosure_arb).
        Uses exact 1D diagonal quadratic minimization on [-w_i, w_i], falling back to
        exact 2D/3D positive-definite Sylvester quadratic completion when cross terms dominate.
        """
        r0, r1, r2, sq0, sq1, sq2, p01, p02, p12, w0, w1, w2 = self.ctx_r

        def diag_lo(g, q, w, r, sq):
            if bool(q > 0):
                gw = g * w
                qw2 = q * (w * w)
                t_star = -g / (TWO * q)
                if bool(t_star > w):
                    return gw + qw2
                if bool(t_star < -w):
                    return qw2 - gw
                return -(g * g) / (FOUR * q)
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
            det2 = self.q00 * self.q11 - (self.q01 * self.q01) * (ONE / FOUR)
            if bool(det2 > 0):
                q2_min = -(
                    self.q11 * self.g0 * self.g0
                    - self.q01 * self.g0 * self.g1
                    + self.q00 * self.g1 * self.g1
                ) / (FOUR * det2)
                b2 = self.c0 + q2_min + e2 + self.q02 * p02 + self.q12 * p12 + self.rem
                if bool(b2 > 0):
                    return True, b2
                if bool(self.q22 > 0):
                    a = self.q00
                    d = self.q11
                    f = self.q22
                    hb = self.q01 * HALF
                    hc = self.q02 * HALF
                    he = self.q12 * HALF
                    C00 = d * f - he * he
                    C11 = a * f - hc * hc
                    C22 = a * d - hb * hb
                    C01 = hc * he - hb * f
                    C02 = hb * he - hc * d
                    C12 = hb * hc - a * he
                    det3 = a * C00 + hb * C01 + hc * C02
                    if bool(det3 > 0):
                        num = (
                            C00 * self.g0 * self.g0
                            + C11 * self.g1 * self.g1
                            + C22 * self.g2 * self.g2
                            + TWO * (C01 * self.g0 * self.g1 + C02 * self.g0 * self.g2 + C12 * self.g1 * self.g2)
                        )
                        b3 = self.c0 - num / (FOUR * det3) + self.rem
                        if bool(b3 > 0):
                            return True, b3
        return False, b

    def __add__(self, o):
        if type(o) is QTM3:
            return QTM3(
                self.c0 + o.c0,
                self.g0 + o.g0,
                self.g1 + o.g1,
                self.g2 + o.g2,
                self.q00 + o.q00,
                self.q11 + o.q11,
                self.q22 + o.q22,
                self.q01 + o.q01,
                self.q02 + o.q02,
                self.q12 + o.q12,
                self.rem + o.rem,
                self.ctx_r,
            )
        if isinstance(o, (arb, int, float)):
            return QTM3(
                self.c0 + o,
                self.g0,
                self.g1,
                self.g2,
                self.q00,
                self.q11,
                self.q22,
                self.q01,
                self.q02,
                self.q12,
                self.rem,
                self.ctx_r,
            )
        return NotImplemented

    def __radd__(self, o):
        if isinstance(o, (arb, int, float)):
            return QTM3(
                self.c0 + o,
                self.g0,
                self.g1,
                self.g2,
                self.q00,
                self.q11,
                self.q22,
                self.q01,
                self.q02,
                self.q12,
                self.rem,
                self.ctx_r,
            )
        return NotImplemented

    def __sub__(self, o):
        if type(o) is QTM3:
            return QTM3(
                self.c0 - o.c0,
                self.g0 - o.g0,
                self.g1 - o.g1,
                self.g2 - o.g2,
                self.q00 - o.q00,
                self.q11 - o.q11,
                self.q22 - o.q22,
                self.q01 - o.q01,
                self.q02 - o.q02,
                self.q12 - o.q12,
                self.rem - o.rem,
                self.ctx_r,
            )
        if isinstance(o, (arb, int, float)):
            return QTM3(
                self.c0 - o,
                self.g0,
                self.g1,
                self.g2,
                self.q00,
                self.q11,
                self.q22,
                self.q01,
                self.q02,
                self.q12,
                self.rem,
                self.ctx_r,
            )
        return NotImplemented

    def __rsub__(self, o):
        if isinstance(o, (arb, int, float)):
            return QTM3(
                o - self.c0,
                -self.g0,
                -self.g1,
                -self.g2,
                -self.q00,
                -self.q11,
                -self.q22,
                -self.q01,
                -self.q02,
                -self.q12,
                -self.rem,
                self.ctx_r,
            )
        return NotImplemented

    def __neg__(self):
        return QTM3(
            -self.c0,
            -self.g0,
            -self.g1,
            -self.g2,
            -self.q00,
            -self.q11,
            -self.q22,
            -self.q01,
            -self.q02,
            -self.q12,
            -self.rem,
            self.ctx_r,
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
                rem,
                self.ctx_r,
            )
        if isinstance(o, (arb, int, float)):
            return QTM3(
                self.c0 * o,
                self.g0 * o,
                self.g1 * o,
                self.g2 * o,
                self.q00 * o,
                self.q11 * o,
                self.q22 * o,
                self.q01 * o,
                self.q02 * o,
                self.q12 * o,
                self.rem * o,
                self.ctx_r,
            )
        return NotImplemented

    def __rmul__(self, o):
        if isinstance(o, (arb, int, float)):
            return self.__mul__(o)
        return NotImplemented

    def sq(self):
        a1, a2, _ = self.parts()
        c2 = TWO * self.c0
        a2r = a2 + self.rem
        rem = c2 * self.rem + a2r * (TWO * a1 + a2r)
        return QTM3(
            self.c0 * self.c0,
            c2 * self.g0,
            c2 * self.g1,
            c2 * self.g2,
            c2 * self.q00 + self.g0 * self.g0,
            c2 * self.q11 + self.g1 * self.g1,
            c2 * self.q22 + self.g2 * self.g2,
            c2 * self.q01 + TWO * self.g0 * self.g1,
            c2 * self.q02 + TWO * self.g0 * self.g2,
            c2 * self.q12 + TWO * self.g1 * self.g2,
            rem,
            self.ctx_r,
        )

    def inv(self):
        # Exact identity: 1/(c + d) = 1/c - d/c^2 + d^2/c^3 - d^3 / (c^3 * (c + d))
        d1, d2, dt = self.parts()
        c = self.c0
        ic = ONE / c
        ic2 = ic * ic
        ic3 = ic2 * ic
        R = c + dt
        d2r = d2 + self.rem
        rem = -self.rem * ic2 + (TWO * d1 + d2r) * d2r * ic3 - (dt * dt * dt) * ic3 / R
        return QTM3(
            ic,
            -self.g0 * ic2,
            -self.g1 * ic2,
            -self.g2 * ic2,
            -self.q00 * ic2 + (self.g0 * self.g0) * ic3,
            -self.q11 * ic2 + (self.g1 * self.g1) * ic3,
            -self.q22 * ic2 + (self.g2 * self.g2) * ic3,
            -self.q01 * ic2 + (TWO * self.g0 * self.g1) * ic3,
            -self.q02 * ic2 + (TWO * self.g0 * self.g2) * ic3,
            -self.q12 * ic2 + (TWO * self.g1 * self.g2) * ic3,
            rem,
            self.ctx_r,
        )

    def __truediv__(self, o):
        if type(o) is QTM3:
            return self * o.inv()
        if isinstance(o, (arb, int, float)):
            return self * (ONE / o)
        return NotImplemented

    def __rtruediv__(self, o):
        if isinstance(o, (arb, int, float)):
            return o * self.inv()
        return NotImplemented

    def sqrt(self):
        # Taylor's theorem at c with convex hull R_hull = c.union(c + dt) containing every xi between c and c+d:
        # sqrt(c + d) = s + d/(2s) - d^2/(8s^3) + d^3 / (16 * xi^{5/2}).
        d1, d2, dt = self.parts()
        c = self.c0
        s = c.sqrt()
        inv2s = ONE / (TWO * s)
        inv8s3 = inv2s / (FOUR * c)
        R_hull = c.union(c + dt)
        sR = R_hull.sqrt()
        d2r = d2 + self.rem
        rem = self.rem * inv2s - (TWO * d1 + d2r) * d2r * inv8s3 + (dt * dt * dt) / (SIXTEEN * (R_hull * R_hull) * sR)
        return QTM3(
            s,
            self.g0 * inv2s,
            self.g1 * inv2s,
            self.g2 * inv2s,
            self.q00 * inv2s - (self.g0 * self.g0) * inv8s3,
            self.q11 * inv2s - (self.g1 * self.g1) * inv8s3,
            self.q22 * inv2s - (self.g2 * self.g2) * inv8s3,
            self.q01 * inv2s - (TWO * self.g0 * self.g1) * inv8s3,
            self.q02 * inv2s - (TWO * self.g0 * self.g2) * inv8s3,
            self.q12 * inv2s - (TWO * self.g1 * self.g2) * inv8s3,
            rem,
            self.ctx_r,
        )


# =============================================================================
# Shared-Endpoint Divided-Difference Algebras (DD3Shared, DD2)
# =============================================================================

class DD3Shared:
    """Simultaneously tracks two 3-point divided differences (0, a, 2) and (0, b, 2) sharing endpoints (0, 2)."""

    __slots__ = ("v0", "v2", "d02", "va", "da0", "da2", "d0a2", "vb", "db0", "db2", "d0b2")

    def __init__(self, v0, v2, d02, va, da0, da2, d0a2, vb, db0, db2, d0b2):
        self.v0 = v0
        self.v2 = v2
        self.d02 = d02
        self.va = va
        self.da0 = da0
        self.da2 = da2
        self.d0a2 = d0a2
        self.vb = vb
        self.db0 = db0
        self.db2 = db2
        self.d0b2 = d0b2

    def __add__(self, o):
        if type(o) is DD3Shared:
            return DD3Shared(
                self.v0 + o.v0,
                self.v2 + o.v2,
                self.d02 + o.d02,
                self.va + o.va,
                self.da0 + o.da0,
                self.da2 + o.da2,
                self.d0a2 + o.d0a2,
                self.vb + o.vb,
                self.db0 + o.db0,
                self.db2 + o.db2,
                self.d0b2 + o.d0b2,
            )
        return DD3Shared(
            self.v0 + o,
            self.v2 + o,
            self.d02,
            self.va + o,
            self.da0,
            self.da2,
            self.d0a2,
            self.vb + o,
            self.db0,
            self.db2,
            self.d0b2,
        )

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if type(o) is DD3Shared:
            return DD3Shared(
                self.v0 - o.v0,
                self.v2 - o.v2,
                self.d02 - o.d02,
                self.va - o.va,
                self.da0 - o.da0,
                self.da2 - o.da2,
                self.d0a2 - o.d0a2,
                self.vb - o.vb,
                self.db0 - o.db0,
                self.db2 - o.db2,
                self.d0b2 - o.d0b2,
            )
        return DD3Shared(
            self.v0 - o,
            self.v2 - o,
            self.d02,
            self.va - o,
            self.da0,
            self.da2,
            self.d0a2,
            self.vb - o,
            self.db0,
            self.db2,
            self.d0b2,
        )

    def __rsub__(self, o):
        return DD3Shared(
            o - self.v0,
            o - self.v2,
            -self.d02,
            o - self.va,
            -self.da0,
            -self.da2,
            -self.d0a2,
            o - self.vb,
            -self.db0,
            -self.db2,
            -self.d0b2,
        )

    def __mul__(self, o):
        if type(o) is DD3Shared:
            return DD3Shared(
                self.v0 * o.v0,
                self.v2 * o.v2,
                self.v0 * o.d02 + self.d02 * o.v2,
                self.va * o.va,
                self.v0 * o.da0 + self.da0 * o.va,
                self.va * o.da2 + self.da2 * o.v2,
                self.v0 * o.d0a2 + self.da0 * o.da2 + self.d0a2 * o.v2,
                self.vb * o.vb,
                self.v0 * o.db0 + self.db0 * o.vb,
                self.vb * o.db2 + self.db2 * o.v2,
                self.v0 * o.d0b2 + self.db0 * o.db2 + self.d0b2 * o.v2,
            )
        return DD3Shared(
            self.v0 * o,
            self.v2 * o,
            self.d02 * o,
            self.va * o,
            self.da0 * o,
            self.da2 * o,
            self.d0a2 * o,
            self.vb * o,
            self.db0 * o,
            self.db2 * o,
            self.d0b2 * o,
        )

    def __rmul__(self, o):
        return self.__mul__(o)

    def inv(self):
        r0 = ONE / self.v0
        r2 = ONE / self.v2
        ra = ONE / self.va
        rb = ONE / self.vb
        d02 = -self.d02 * r0 * r2
        da0 = -self.da0 * r0 * ra
        da2 = -self.da2 * ra * r2
        d0a2 = -r0 * (self.da0 * da2 + self.d0a2 * r2)
        db0 = -self.db0 * r0 * rb
        db2 = -self.db2 * rb * r2
        d0b2 = -r0 * (self.db0 * db2 + self.d0b2 * r2)
        return DD3Shared(r0, r2, d02, ra, da0, da2, d0a2, rb, db0, db2, d0b2)

    def sqrt(self):
        s0 = self.v0.sqrt()
        s2 = self.v2.sqrt()
        sa = self.va.sqrt()
        sb = self.vb.sqrt()
        i02 = ONE / (s0 + s2)
        d02 = self.d02 * i02
        da0 = self.da0 / (s0 + sa)
        da2 = self.da2 / (sa + s2)
        d0a2 = (self.d0a2 - da0 * da2) * i02
        db0 = self.db0 / (s0 + sb)
        db2 = self.db2 / (sb + s2)
        d0b2 = (self.d0b2 - db0 * db2) * i02
        return DD3Shared(s0, s2, d02, sa, da0, da2, d0a2, sb, db0, db2, d0b2)


class DD2:
    __slots__ = ("v0", "v1", "d01")

    def __init__(self, v0, v1, d01):
        self.v0 = v0
        self.v1 = v1
        self.d01 = d01

    def __add__(self, other):
        if type(other) is DD2:
            return DD2(self.v0 + other.v0, self.v1 + other.v1, self.d01 + other.d01)
        return DD2(self.v0 + other, self.v1 + other, self.d01)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if type(other) is DD2:
            return DD2(self.v0 - other.v0, self.v1 - other.v1, self.d01 - other.d01)
        return DD2(self.v0 - other, self.v1 - other, self.d01)

    def __rsub__(self, other):
        return DD2(other - self.v0, other - self.v1, -self.d01)

    def __mul__(self, other):
        if type(other) is DD2:
            return DD2(self.v0 * other.v0, self.v1 * other.v1, self.v0 * other.d01 + self.d01 * other.v1)
        return DD2(self.v0 * other, self.v1 * other, self.d01 * other)

    def __rmul__(self, other):
        return self.__mul__(other)

    def inv(self):
        r0 = ONE / self.v0
        r1 = ONE / self.v1
        return DD2(r0, r1, -self.d01 * r0 * r1)

    def sqrt(self):
        s0 = self.v0.sqrt()
        s1 = self.v1.sqrt()
        return DD2(s0, s1, self.d01 / (s0 + s1))


# =============================================================================
# Kernel Positivity Check (S0)
# =============================================================================

def verify_kernel_positivity(L_G: arb, U_G: arb, V_G: arb) -> bool:
    n = 16
    for k in range(n):
        h = make_interval(Fraction(k, n), Fraction(k + 1, n))
        lam = L_G + h * (U_G + V_G * h)
        if not arb_gt_zero(lam):
            return False
    return True


# =============================================================================
# (S1) Rigorous 3-Box Divided-Difference QTM3 Branch-and-Bound with mu(s^2)
# =============================================================================

def eval_mu_s2(s2, mu0: arb, mu_c2: arb, q0: arb):
    diff = q0 - s2
    return mu0 - mu_c2 * (diff * diff)


def eval_case1(u, v, d, alpha: arb, Lam: arb, mu0: arb, mu_c2: arb, q0: arb, L_G: arb, U_G: arb, V_G: arb, beta: arb):
    g0 = TWO * L_G
    u2 = u.sq()
    om_u = ONE - u2
    dom = d * om_u
    w_sq = u2 + dom
    t_sq = ONE - dom
    w_s = w_sq.sqrt()
    t_s = t_sq.sqrt()
    v2 = v.sq()
    s2 = FOUR * d * (ONE - d)
    diff = q0 - s2
    mu = mu0 - mu_c2 * diff.sq()

    i_u1 = ONE / (u + ONE)
    da0 = ONE / (u + w_s)
    da2 = ONE / (w_s + ONE)
    d0a2 = -(da0 * da2) * i_u1
    db0 = ONE / (u + t_s)
    db2 = ONE / (t_s + ONE)
    d0b2 = -(db0 * db2) * i_u1
    sqb = DD3Shared(u, ONE, i_u1, w_s, da0, da2, d0a2, t_s, db0, db2, d0b2)
    b_dd = DD3Shared(u2, ONE, ONE, w_sq, ONE, ONE, ZERO, t_sq, ONE, ONE, ZERO)
    y_dd = v * sqb
    g2_dd = ONE - v2 * b_dd
    g_dd = g2_dd.sqrt()
    yg_dd = y_dd * g_dd
    h_dd = TWO * yg_dd
    lam_dd = L_G + h_dd * (U_G + V_G * h_dd)
    eta_dd = (ONE + h_dd * lam_dd).inv()
    inv_1pg = (ONE + g_dd).inv()
    glam_dd = g_dd * lam_dd
    M_dd = eta_dd * (
        arb(-2)
        + g0 * (y_dd * inv_1pg)
        - FOUR * g2_dd * (U_G + (TWO * V_G) * yg_dd)
        + TWO * ((y_dd + glam_dd) * inv_1pg)
        + (FOUR * L_G) * glam_dd
    )
    phi_dd = (b_dd * sqb) * M_dd
    Z1 = (phi_dd.d0a2 + phi_dd.d0b2) / EIGHT
    F1 = phi_dd.d02
    g0b = g0 + beta
    Sigma1 = alpha * (g0b - v * M_dd.v2) + (ONE - alpha) * u2 * (g0b - (v * u) * M_dd.v0)
    E1 = Z1 * Sigma1 + (Lam * s2 * v * om_u.sq()) * Z1.sq() - (mu / (g0 * g0)) * v * F1.sq()
    return Z1, E1


def eval_case2(
    u, v, d, alpha: arb, Lam: arb, mu0: arb, mu_c2: arb, q0: arb, L_G: arb, U_G: arb, V_G: arb, beta: arb, has_beta: bool
):
    g0 = TWO * L_G
    u2 = u.sq()
    om_u = ONE - u2
    dom = d * om_u
    w_sq = u2 + dom
    t_sq = ONE - dom
    w_s = w_sq.sqrt()
    t_s = t_sq.sqrt()
    v2 = v.sq()
    s2 = FOUR * d * (ONE - d)
    diff = q0 - s2
    mu = mu0 - mu_c2 * diff.sq()

    i_u1 = ONE / (u + ONE)
    da0 = ONE / (u + w_s)
    da2 = ONE / (w_s + ONE)
    d0a2 = -(da0 * da2) * i_u1
    db0 = ONE / (u + t_s)
    db2 = ONE / (t_s + ONE)
    d0b2 = -(db0 * db2) * i_u1
    sqb = DD3Shared(u, ONE, i_u1, w_s, da0, da2, d0a2, t_s, db0, db2, d0b2)
    b_dd = DD3Shared(u2, ONE, ONE, w_sq, ONE, ONE, ZERO, t_sq, ONE, ONE, ZERO)
    y_dd = v * sqb
    g2_dd = ONE - v2 * b_dd
    g_dd = g2_dd.sqrt()
    h_dd = TWO * (y_dd * g_dd)
    lam_dd = L_G + h_dd * (U_G + V_G * h_dd)
    eta_dd = (ONE + h_dd * lam_dd).inv()
    a_dd = ONE - y_dd * (ONE + g_dd).inv()
    R_dd = TWO * (g_dd * a_dd) * (g_dd + y_dd * lam_dd) * eta_dd
    chi_dd = sqb * R_dd
    Z2 = -(chi_dd.d0a2 + chi_dd.d0b2) / EIGHT
    F2 = chi_dd.d02
    Sigma2 = alpha * u * R_dd.v0 + (ONE - alpha) * R_dd.v2
    th_num = v + F2 / g0
    if not has_beta:
        E2 = Z2 * (Sigma2 + (Lam * s2 * om_u.sq()) * Z2) - mu * th_num.sq()
    else:
        p_lin = ONE - v2 * (alpha * u2 + (ONE - alpha))
        E2 = Z2 * (v * Sigma2 + beta * p_lin + (Lam * s2 * v * om_u.sq()) * Z2) - mu * v * th_num.sq()
    return Z2, E2


def eval_case3(l, u, d, alpha: arb, Lam: arb, mu0: arb, mu_c2: arb, q0: arb, L_G: arb, U_G: arb, V_G: arb, beta: arb):
    g0 = TWO * L_G
    l2 = l.sq()
    u2 = u.sq()
    z = ONE - l2 - u2
    dz = d * z
    lp = (l2 + dz).sqrt()
    up = (u2 + dz).sqrt()
    s2 = FOUR * d * (ONE - d)
    diff = q0 - s2
    mu = mu0 - mu_c2 * diff.sq()

    def eval_N_dd(a0, a1):
        y = DD2(a0, a1, ONE)
        g = (ONE - y * y).sqrt()
        h = TWO * (y * g)
        lam = L_G + h * (U_G + V_G * h)
        eta = (ONE + h * lam).inv()
        a_y = ONE - y * (ONE + g).inv()
        return TWO * a_y * (y + g * lam) * eta

    def eval_R_dd(a0, a1):
        y = DD2(a0, a1, ONE)
        g = (ONE - y * y).sqrt()
        h = TWO * (y * g)
        lam = L_G + h * (U_G + V_G * h)
        eta = (ONE + h * lam).inv()
        a_y = ONE - y * (ONE + g).inv()
        return TWO * (g * a_y) * (g + y * lam) * eta

    N_dd = eval_N_dd(l, lp)
    R_dd = eval_R_dd(u, up)
    Y3 = N_dd.v1 + (l2 * N_dd.d01) / (l + lp) + (R_dd.v1 + u * R_dd.d01) / (u + up)
    K_mid = Y3 / (EIGHT * (ONE - d) * z)
    uRu = u * R_dd.v0
    l2Nl = l2 * N_dd.v0
    Theta = ONE - (uRu - l2Nl) / (g0 * z)
    S_tilde = alpha * uRu + (ONE - alpha) * l2Nl + beta * (alpha * (ONE - u2) + (ONE - alpha) * l2)
    E3 = K_mid * (S_tilde + (Lam * s2 * z.sq()) * K_mid) - mu * Theta.sq()
    return Y3, E3


def verify_s1_box(eval_fn, box_init, max_leaves=100000):
    stack = [box_init]
    leaves = 0
    min_c1 = float("inf")
    min_c2 = float("inf")
    while stack:
        box = stack.pop()
        m0 = frac_to_arb((box[0][0] + box[0][1]) / 2)
        m1 = frac_to_arb((box[1][0] + box[1][1]) / 2)
        m2 = frac_to_arb((box[2][0] + box[2][1]) / 2)
        w0 = frac_to_arb((box[0][1] - box[0][0]) / 2)
        w1 = frac_to_arb((box[1][1] - box[1][0]) / 2)
        w2 = frac_to_arb((box[2][1] - box[2][0]) / 2)
        r0 = make_interval(box[0][0], box[0][1]) - m0
        r1 = make_interval(box[1][0], box[1][1]) - m1
        r2 = make_interval(box[2][0], box[2][1]) - m2
        ctx_r = QTM3.make_ctx(r0, r1, r2, w0, w1, w2)

        t1, t2 = eval_fn(QTM3.var(m0, ctx_r, 0), QTM3.var(m1, ctx_r, 1), QTM3.var(m2, ctx_r, 2))
        ok1, b1 = t1.bound_lower_pos()
        ok2, b2 = t2.bound_lower_pos()
        if ok1 and ok2:
            leaves += 1
            lo1 = float(b1.lower())
            lo2 = float(b2.lower())
            if lo1 < min_c1:
                min_c1 = lo1
            if lo2 < min_c2:
                min_c2 = lo2
            continue

        if arb_le_zero(t1.c0) or arb_le_zero(t2.c0):
            return False, leaves, (float(t1.c0.mid()), float(t2.c0.mid())), box
        if leaves + len(stack) > max_leaves:
            return False, leaves, (min_c1, min_c2), box

        tf = t2 if not ok2 else t1
        e0 = float((abs(tf.g0) * w0 + abs(tf.q00) * w0 * w0 + abs(tf.q01) * w0 * w1 + abs(tf.q02) * w0 * w2).upper())
        e1 = float((abs(tf.g1) * w1 + abs(tf.q11) * w1 * w1 + abs(tf.q01) * w0 * w1 + abs(tf.q12) * w1 * w2).upper())
        e2 = float((abs(tf.g2) * w2 + abs(tf.q22) * w2 * w2 + abs(tf.q02) * w0 * w2 + abs(tf.q12) * w1 * w2).upper())
        w = [float(box[i][1] - box[i][0]) for i in range(3)]
        if math.isfinite(e0) and math.isfinite(e1) and math.isfinite(e2):
            s0 = e0 + 1e-4 * w[0]
            s1 = e1 + 1e-4 * w[1]
            s2 = e2 + 1e-4 * w[2]
            dim = 0
            best_s = s0
            if s1 > best_s:
                dim = 1
                best_s = s1
            if s2 > best_s:
                dim = 2
        else:
            dim = 0
            if w[1] > w[dim]:
                dim = 1
            if w[2] > w[dim]:
                dim = 2

        a, b = box[dim]
        mid = (a + b) / 2
        left = list(box)
        left[dim] = (a, mid)
        right = list(box)
        right[dim] = (mid, b)
        stack.append(right)
        stack.append(left)
    return True, leaves, (min_c1, min_c2), None


def verify_s1(sh_arb, sh_frac):
    d0, d1 = sh_frac["d0"], sh_frac["d1"]
    alpha, Lam = sh_arb["alpha"], sh_arb["Lam"]
    mu0, mu_c2, q0 = sh_arb["mu0"], sh_arb["mu_c2"], sh_arb["q0"]
    L_G, U_G, V_G, beta = sh_arb["L_G"], sh_arb["U_G"], sh_arb["V_G"], sh_arb["beta"]
    has_beta = sh_frac["beta"] > 0

    box12 = [(Fraction(0), Fraction(1)), (Fraction(0), Fraction(13, 16)), (d0, d1)]
    box3 = [(Fraction(0), Fraction(19, 32)), (Fraction(0), Fraction(19, 32)), (d0, d1)]

    ok1, l1, m1, fail1 = verify_s1_box(
        lambda u, v, d: eval_case1(u, v, d, alpha, Lam, mu0, mu_c2, q0, L_G, U_G, V_G, beta), box12
    )
    if not ok1:
        return False, {"case": 1, "leaves": l1, "min": m1, "fail_box": str(fail1)}
    ok2, l2, m2, fail2 = verify_s1_box(
        lambda u, v, d: eval_case2(u, v, d, alpha, Lam, mu0, mu_c2, q0, L_G, U_G, V_G, beta, has_beta), box12
    )
    if not ok2:
        return False, {"case": 2, "leaves": l2, "min": m2, "fail_box": str(fail2)}
    ok3, l3, m3, fail3 = verify_s1_box(
        lambda l, u, d: eval_case3(l, u, d, alpha, Lam, mu0, mu_c2, q0, L_G, U_G, V_G, beta), box3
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
# Polynomial Construction Helpers
# =============================================================================

def horner_arb(coeffs, x: arb) -> arb:
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def build_B_poly_data(coefs_int, coef_den: int):
    scale = arb(coef_den)
    P_c = [arb(1)] + [arb(c) / scale for c in coefs_int]
    degP = len(P_c) - 1
    degB = degP + 2
    B_c = [arb(0)] * (degB + 1)
    for j, c in enumerate(P_c):
        B_c[j] = B_c[j] + c
        B_c[j + 2] = B_c[j + 2] - c
    B_poly = arb_poly(B_c)
    return P_c, B_c, (B_poly, degB)


# =============================================================================
# (S2) Rigorous Verification of P(r, m) > 0 on [r0, r1] x [-1, 1]
# =============================================================================

def verify_s2_univar(P_c):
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


def verify_s2(P0_c, P1_c):
    ok0, l0, m0 = verify_s2_univar(P0_c)
    if not ok0:
        return False, l0, m0
    ok1, l1, m1 = verify_s2_univar(P1_c)
    return ok1, l0 + l1, min(m0, m1)


# =============================================================================
# (S5) Rigorous Continuous Verification on ALL r in [r0, r1]
# =============================================================================

def verify_s5(sh_arb, sh_frac):
    r0_f, r1_f = sh_frac["r0"], sh_frac["r1"]
    max_a = frac_to_arb(max(sh_frac["alpha"], Fraction(1) - sh_frac["alpha"]))
    Lam = sh_arb["Lam"]
    L_G = sh_arb["L_G"]
    mu0, mu_c2, q0 = sh_arb["mu0"], sh_arb["mu_c2"], sh_arb["q0"]
    one = arb(1)

    stack = [(r0_f, r1_f)]
    leaves = 0
    min_s5 = float("inf")
    min_mu = float("inf")
    while stack:
        ra, rb = stack.pop()
        r_I = make_interval(ra, rb)
        s_r = r_I * r_I - one
        s2 = s_r * s_r
        mu_I = eval_mu_s2(s2, mu0, mu_c2, q0)
        if arb_gt_zero(mu_I):
            val = one - max_a / Lam - (s_r / L_G) * (mu_I / Lam).sqrt()
            if arb_gt_zero(val):
                leaves += 1
                min_s5 = min(min_s5, float(val.lower()))
                min_mu = min(min_mu, float(mu_I.lower()))
                continue
        rm = frac_to_arb((ra + rb) / 2)
        s_m = rm * rm - one
        mu_m = eval_mu_s2(s_m * s_m, mu0, mu_c2, q0)
        if arb_le_zero(mu_m):
            return False, leaves, float(mu_m.mid()), float(mu_m.mid())
        val_m = one - max_a / Lam - (s_m / L_G) * (mu_m / Lam).sqrt()
        if arb_le_zero(val_m) or leaves + len(stack) > 4000:
            return False, leaves, float(val_m.mid()), float(mu_m.mid())
        mid = (ra + rb) / 2
        stack.append((mid, rb))
        stack.append((ra, mid))
    return True, leaves, min_s5, min_mu


# =============================================================================
# (S3) Fast Continuous 3D Verification on ALL (r, m, x) in [r0, r1] x Omega
# =============================================================================

def get_omega_trapezoids(b_kind: str):
    if b_kind == "b4":
        knots = [
            (Fraction(-1), Fraction(0)),
            (Fraction(-7, 8), Fraction(1, 8)),
            (Fraction(-3, 8), Fraction(3, 8)),
            (Fraction(3, 8), Fraction(3, 8)),
            (Fraction(7, 8), Fraction(1, 8)),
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


def verify_s3(B0_data, B1_data, sh_arb, sh_frac, b_kind: str, s3_prec: int = 96, max_leaves: int = 600000):
    old_prec = ctx.prec
    ctx.prec = s3_prec
    try:
        return _verify_s3_inner(B0_data, B1_data, sh_arb, sh_frac, b_kind, max_leaves)
    finally:
        ctx.prec = old_prec


def _verify_s3_inner(B0_data, B1_data, sh_arb, sh_frac, b_kind: str, max_leaves: int = 600000):
    B0_poly, n = B0_data
    B1_poly, _ = B1_data
    r0_f, r1_f = sh_frac["r0"], sh_frac["r1"]
    r0_a, r1_a = sh_arb["r0"], sh_arb["r1"]
    inv_span = arb(1) / (r1_a - r0_a)
    alpha, Lam = sh_arb["alpha"], sh_arb["Lam"]
    mu0, mu_c2, q0 = sh_arb["mu0"], sh_arb["mu_c2"], sh_arb["q0"]
    L_G, beta = sh_arb["L_G"], sh_arb["beta"]
    two_a_m1 = arb(2) * alpha - arb(1)
    lam_m1 = Lam - arb(1)
    one = arb(1)
    two = arb(2)
    half = one / two
    eight = arb(8)
    top_odd = n if n % 2 == 1 else n - 1
    top_even = n if n % 2 == 0 else n - 1

    def eval_BCA_from_s_a(s, a_vals, x_I, x_0):
        x0_2 = x_0 * x_0
        B0_0 = s[0]
        C_0 = arb(0)
        for j in range(top_odd, 0, -2):
            C_0 = C_0 * x0_2 + s[j]
        A_0 = arb(0)
        for j in range(top_even, 1, -2):
            A_0 = A_0 * x0_2 + s[j]
        A_0 = -A_0

        x2 = x_I * x_I
        B0 = a_vals[0]
        dB_dm = a_vals[1]
        C = arb(0)
        dC_dm = arb(0)
        dC_dx_div_x = arb(0)
        for j in range(top_odd, 0, -2):
            C = C * x2 + a_vals[j]
            if j + 1 <= n:
                dC_dm = dC_dm * x2 + (j + 1) * a_vals[j + 1]
            else:
                dC_dm = dC_dm * x2
            if j >= 3:
                dC_dx_div_x = dC_dx_div_x * x2 + (j - 1) * a_vals[j]
        dC_dx = x_I * dC_dx_div_x

        A = arb(0)
        dA_dm = arb(0)
        dA_dx_div_x = arb(0)
        for j in range(top_even, 1, -2):
            A = A * x2 + a_vals[j]
            if j + 1 <= n:
                dA_dm = dA_dm * x2 + (j + 1) * a_vals[j + 1]
            else:
                dA_dm = dA_dm * x2
            if j >= 4:
                dA_dx_div_x = dA_dx_div_x * x2 + (j - 2) * a_vals[j]
        return (B0_0, C_0, A_0), (B0, C, -A, dB_dm, dC_dm, dC_dx, -dA_dm, -x_I * dA_dx_div_x)

    def eval_point_F(r_pt, m_pt, x_pt):
        tr = (r_pt - r0_a) * inv_span
        om_tr = one - tr
        s0 = B0_poly(arb_poly([m_pt, one]))
        s1 = B1_poly(arb_poly([m_pt, one]))
        x2 = x_pt * x_pt
        B0_p = s0[0]
        B1_p = s1[0]
        C0_p = arb(0)
        C1_p = arb(0)
        for j in range(top_odd, 0, -2):
            C0_p = C0_p * x2 + s0[j]
            C1_p = C1_p * x2 + s1[j]
        A0_p = arb(0)
        A1_p = arb(0)
        for j in range(top_even, 1, -2):
            A0_p = A0_p * x2 + s0[j]
            A1_p = A1_p * x2 + s1[j]
        B_p = om_tr * B0_p + tr * B1_p
        C_p = om_tr * C0_p + tr * C1_p
        A_p = -(om_tr * A0_p + tr * A1_p)
        rm1 = r_pt - one
        pos1 = one - (rm1 / L_G) * C_p
        s_r = r_pt * r_pt - one
        mu = eval_mu_s2(s_r * s_r, mu0, mu_c2, q0)
        gam = (r_pt + one) * pos1
        p_lin = half * (one + m_pt + two_a_m1 * x_pt)
        Q = B_p + (beta / rm1) * p_lin + two_a_m1 * x_pt * C_p + lam_m1 * x2 * A_p
        return pos1, mu * (gam * gam) - A_p * Q

    traps = get_omega_trapezoids(b_kind)
    total_leaves = 0
    min_s3 = float("inf")
    min_pos1 = float("inf")

    for (mL, mR, u0, u1) in traps:
        dm_span = frac_to_arb(mR - mL)
        u0_a, u1_a = frac_to_arb(u0), frac_to_arb(u1)
        mL_a = frac_to_arb(mL)
        s_cache = {}

        stack = []
        n_r_init = 4
        for j in range(n_r_init - 1, -1, -1):
            ra = r0_f + (r1_f - r0_f) * Fraction(j, n_r_init)
            rb = r0_f + (r1_f - r0_f) * Fraction(j + 1, n_r_init)
            stack.append((ra, rb, Fraction(0), Fraction(1), Fraction(0), Fraction(1)))

        while stack:
            r_lo, r_hi, s_lo, s_hi, t_lo, t_hi = stack.pop()
            r_I = make_interval(r_lo, r_hi)
            r_mid = frac_to_arb((r_lo + r_hi) / 2)
            dr = r_I - r_mid
            tr_I = (r_I - r0_a) * inv_span
            tr_0 = (r_mid - r0_a) * inv_span
            om_tr_I = one - tr_I
            om_tr_0 = one - tr_0

            s_key = (s_lo, s_hi)
            cached = s_cache.get(s_key)
            if cached is None:
                s_I = make_interval(s_lo, s_hi)
                s_mid = frac_to_arb((s_lo + s_hi) / 2)
                ds = s_I - s_mid
                m_I = mL_a + dm_span * s_I
                b_I = u0_a + u1_a * m_I
                m_0 = mL_a + dm_span * s_mid
                dm_I = dm_span * ds
                b_0 = u0_a + u1_a * m_0
                sh0 = B0_poly(arb_poly([m_0, one]))
                sh1 = B1_poly(arb_poly([m_0, one]))
                # Exact C-level FLINT Taylor shift: [x^j] sh(dm_I + x) = B^{(j)}(m_0 + dm_I) / j!
                bx0 = sh0(arb_poly([dm_I, one]))
                bx1 = sh1(arb_poly([dm_I, one]))
                s0_l = [sh0[k] for k in range(n + 1)]
                s1_l = [sh1[k] for k in range(n + 1)]
                a0_l = [bx0[k] for k in range(n + 1)]
                a1_l = [bx1[k] for k in range(n + 1)]
                cached = (s_I, s_mid, ds, m_I, b_I, m_0, b_0, s0_l, s1_l, a0_l, a1_l)
                if len(s_cache) >= 16384:
                    s_cache.clear()
                s_cache[s_key] = cached
            else:
                s_I, s_mid, ds, m_I, b_I, m_0, b_0, s0_l, s1_l, a0_l, a1_l = cached

            t_I = make_interval(t_lo, t_hi)
            t_mid = frac_to_arb((t_lo + t_hi) / 2)
            dt = t_I - t_mid
            x_I = t_I * b_I
            x_0 = t_mid * b_0

            mid0, box0 = eval_BCA_from_s_a(s0_l, a0_l, x_I, x_0)
            mid1, box1 = eval_BCA_from_s_a(s1_l, a1_l, x_I, x_0)

            B_mid = om_tr_0 * mid0[0] + tr_0 * mid1[0]
            C_mid = om_tr_0 * mid0[1] + tr_0 * mid1[1]
            A_mid = om_tr_0 * mid0[2] + tr_0 * mid1[2]

            B0_b, C0_b, A0_b, dB0_dm, dC0_dm, dC0_dx, dA0_dm, dA0_dx = box0
            B1_b, C1_b, A1_b, dB1_dm, dC1_dm, dC1_dx, dA1_dm, dA1_dx = box1

            B_b = om_tr_I * B0_b + tr_I * B1_b
            C_b = om_tr_I * C0_b + tr_I * C1_b
            A_b = om_tr_I * A0_b + tr_I * A1_b
            dB_dr = (B1_b - B0_b) * inv_span
            dC_dr = (C1_b - C0_b) * inv_span
            dA_dr = (A1_b - A0_b) * inv_span
            dB_dm = om_tr_I * dB0_dm + tr_I * dB1_dm
            dC_dm = om_tr_I * dC0_dm + tr_I * dC1_dm
            dC_dx = om_tr_I * dC0_dx + tr_I * dC1_dx
            dA_dm = om_tr_I * dA0_dm + tr_I * dA1_dm
            dA_dx = om_tr_I * dA0_dx + tr_I * dA1_dx

            dx_ds = dm_span * u1_a * t_I

            rm1_0 = r_mid - one
            rm1_I = r_I - one
            pos1_0 = one - (rm1_0 / L_G) * C_mid
            dp1_dr = -(C_b + rm1_I * dC_dr) / L_G
            dp1_dm = -(rm1_I / L_G) * dC_dm
            dp1_dx = -(rm1_I / L_G) * dC_dx
            pos1_enc = pos1_0 + dp1_dr * dr + (dm_span * dp1_dm + dx_ds * dp1_dx) * ds + (b_I * dp1_dx) * dt

            s_r0 = r_mid * r_mid - one
            mu_0 = eval_mu_s2(s_r0 * s_r0, mu0, mu_c2, q0)
            gam_0 = (r_mid + one) * pos1_0
            p_lin_0 = half * (one + m_0 + two_a_m1 * x_0)
            Q_0 = B_mid + (beta / rm1_0) * p_lin_0 + two_a_m1 * x_0 * C_mid + lam_m1 * (x_0 * x_0) * A_mid
            F_0 = mu_0 * (gam_0 * gam_0) - A_mid * Q_0

            s_rI = r_I * r_I - one
            s2_I = s_rI * s_rI
            mu_I = eval_mu_s2(s2_I, mu0, mu_c2, q0)
            dmu_dr = eight * mu_c2 * r_I * s_rI * (q0 - s2_I)
            rp1_I = r_I + one
            k_I = rm1_I / L_G
            gam_I = rp1_I * (one - k_I * C_b)
            dgam_dr = one - (two * r_I * C_b + s_rI * dC_dr) / L_G
            drhs_dr = dmu_dr * (gam_I * gam_I) + two * mu_I * gam_I * dgam_dr
            drhs_dC = two * mu_I * gam_I * rp1_I * (-k_I)

            inv_rm1 = one / rm1_I
            p_lin_I = half * (one + m_I + two_a_m1 * x_I)
            Q_I = B_b + beta * inv_rm1 * p_lin_I + two_a_m1 * x_I * C_b + lam_m1 * (x_I * x_I) * A_b
            dQ_dr = dB_dr - beta * (inv_rm1 * inv_rm1) * p_lin_I + two_a_m1 * x_I * dC_dr + lam_m1 * (x_I * x_I) * dA_dr
            dQ_dm = dB_dm + (beta * inv_rm1 * half) + two_a_m1 * x_I * dC_dm + lam_m1 * (x_I * x_I) * dA_dm
            dQ_dx = (
                (beta * inv_rm1 * half * two_a_m1)
                + two_a_m1 * (C_b + x_I * dC_dx)
                + lam_m1 * (two * x_I * A_b + (x_I * x_I) * dA_dx)
            )

            dF_dr = drhs_dr - (dA_dr * Q_I + A_b * dQ_dr)
            dF_dm = drhs_dC * dC_dm - (dA_dm * Q_I + A_b * dQ_dm)
            dF_dx = drhs_dC * dC_dx - (dA_dx * Q_I + A_b * dQ_dx)
            dF_ds = dm_span * dF_dm + dx_ds * dF_dx
            dF_dt = b_I * dF_dx

            if arb_gt_zero(pos1_enc):
                A_enc = A_mid + dA_dr * dr + (dm_span * dA_dm + dx_ds * dA_dx) * ds + (b_I * dA_dx) * dt
                if arb_le_zero(A_enc):
                    total_leaves += 1
                    min_pos1 = min(min_pos1, float(pos1_enc.lower()))
                    continue
                F_enc = F_0 + dF_dr * dr + dF_ds * ds + dF_dt * dt
                if arb_gt_zero(F_enc):
                    total_leaves += 1
                    min_pos1 = min(min_pos1, float(pos1_enc.lower()))
                    min_s3 = min(min_s3, float(F_enc.lower()))
                    continue
                sr = 1 if bool(dF_dr > 0) else (-1 if bool(dF_dr < 0) else 0)
                ss = 1 if bool(dF_ds > 0) else (-1 if bool(dF_ds < 0) else 0)
                st = 1 if bool(dF_dt > 0) else (-1 if bool(dF_dt < 0) else 0)
                if sr != 0 and ss != 0 and st != 0:
                    rc = frac_to_arb(r_lo if sr > 0 else r_hi)
                    sc = frac_to_arb(s_lo if ss > 0 else s_hi)
                    tc = frac_to_arb(t_lo if st > 0 else t_hi)
                    mc = mL_a + dm_span * sc
                    xc = tc * (u0_a + u1_a * mc)
                    _, F_c = eval_point_F(rc, mc, xc)
                    if arb_gt_zero(F_c):
                        total_leaves += 1
                        min_pos1 = min(min_pos1, float(pos1_enc.lower()))
                        min_s3 = min(min_s3, float(F_c.lower()))
                        continue

            if arb_le_zero(pos1_0):
                return False, {
                    "leaves": total_leaves,
                    "reason": "1-kC <= 0 at mid",
                    "r": float(r_mid.mid()),
                    "m": float(m_0.mid()),
                    "x": float(x_0.mid()),
                }
            if arb_gt_zero(A_mid) and arb_le_zero(F_0):
                return False, {
                    "leaves": total_leaves,
                    "reason": "S3 <= 0 at mid",
                    "r": float(r_mid.mid()),
                    "m": float(m_0.mid()),
                    "x": float(x_0.mid()),
                    "F": float(F_0.mid()),
                }
            if total_leaves + len(stack) > max_leaves:
                return False, {"leaves": total_leaves, "reason": "max_leaves"}

            wr = float(abs(dF_dr * dr).upper()) + 0.005 * float(r_hi - r_lo) / float(r1_f - r0_f)
            ws = float(abs(dF_ds * ds).upper()) + 0.005 * float(s_hi - s_lo)
            wt = float(abs(dF_dt * dt).upper()) + 0.005 * float(t_hi - t_lo)
            if not (math.isfinite(wr) and math.isfinite(ws) and math.isfinite(wt)):
                wr = float(r_hi - r_lo) / float(r1_f - r0_f)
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
# (S4) Exact Monotone Function Orbits & Cached Continuous arb Certification in r
# =============================================================================

_ORBIT_CACHE = {}


def get_monotone_orbits(n: int):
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
                    v |= 1 << idx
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
        ones = [j for j in range(N) if (fn >> j) & 1]
        hist = {}
        for i in range(N):
            counts = [0] * (n + 1)
            for j in ones:
                counts[bin(i ^ j).count("1")] += 1
            key = tuple(counts)
            hist[key] = hist.get(key, 0) + 1
        m_frac = Fraction(2 * wt - N, N)
        orbits.append(
            {
                "wt": wt,
                "m_frac": m_frac,
                "m_arb": frac_to_arb(m_frac),
                "nact": nact,
                "orb_size": len(orb),
                "hist": list(hist.items()),
            }
        )

    assert const_count == 2 and dict_count == n
    assert sum(o["orb_size"] for o in orbits) == expected_dedekind - 2 - n
    _ORBIT_CACHE[n] = (expected_dedekind, orbits)
    return _ORBIT_CACHE[n]


def G_mid_arb(p: arb, om_p: arb, L_G: arb, U_G: arb, V_G: arb) -> arb:
    s1_p = p.sqrt() + om_p.sqrt() - ONE
    h = TWO * (p * om_p).sqrt()
    lam = L_G + h * (U_G + V_G * h)
    return s1_p * (ONE + (p - om_p) / (ONE + h * lam))


def verify_s4(B0_c, B1_c, sh_arb, sh_frac, b_kind: str):
    n = {"b4": 3, "b6": 5}[b_kind]
    N_arb = arb(1 << n)
    binom_n = [math.comb(n, k) for k in range(n + 1)]
    dedekind_cnt, orbits = get_monotone_orbits(n)
    r0_f, r1_f = sh_frac["r0"], sh_frac["r1"]
    r0_a, r1_a = sh_arb["r0"], sh_arb["r1"]
    inv_span = ONE / (r1_a - r0_a)
    L_G, U_G, V_G = sh_arb["L_G"], sh_arb["U_G"], sh_arb["V_G"]

    r_cache = {}

    def get_r_data(ra, rb):
        key = (ra, rb)
        v = r_cache.get(key)
        if v is None:
            r_I = make_interval(ra, rb)
            s_r = r_I * r_I - ONE
            rho = (ONE - s_r * s_r).sqrt()
            d = (ONE - rho) * HALF
            om_d = ONE - d
            pows = [(d**k) * (om_d ** (n - k)) for k in range(n + 1)]
            tr_I = (r_I - r0_a) * inv_span
            v = (pows, tr_I, ONE - tr_I, r_I - ONE)
            r_cache[key] = v
        return v

    init_slices = [
        (r0_f + (r1_f - r0_f) * Fraction(j, 8), r0_f + (r1_f - r0_f) * Fraction(j + 1, 8))
        for j in range(7, -1, -1)
    ]
    B_m_cache = {}
    total_pieces = 0
    min_gap = float("inf")

    for orb in orbits:
        mf = orb["m_frac"]
        bm_pair = B_m_cache.get(mf)
        if bm_pair is None:
            bm_pair = (horner_arb(B0_c, orb["m_arb"]), horner_arb(B1_c, orb["m_arb"]))
            B_m_cache[mf] = bm_pair
        B0_m, B1_m = bm_pair

        hist_packed = []
        for counts, mult in orb["hist"]:
            p_terms = [(k, arb(cnt)) for k, cnt in enumerate(counts) if cnt]
            om_terms = [(k, arb(binom_n[k] - cnt)) for k, cnt in enumerate(counts) if binom_n[k] - cnt]
            hist_packed.append((p_terms, om_terms, arb(mult)))

        stack = list(init_slices)
        while stack:
            ra, rb = stack.pop()
            pows, tr_I, om_tr_I, rm1_I = get_r_data(ra, rb)
            total_G = ZERO
            for p_terms, om_terms, mult_a in hist_packed:
                p_val = ZERO
                for k, c_a in p_terms:
                    p_val = p_val + c_a * pows[k]
                om_p = ZERO
                for k, c_a in om_terms:
                    om_p = om_p + c_a * pows[k]
                total_G = total_G + mult_a * G_mid_arb(p_val, om_p, L_G, U_G, V_G)
            B_m = om_tr_I * B0_m + tr_I * B1_m
            gap = total_G / N_arb - rm1_I * B_m
            if arb_gt_zero(gap):
                total_pieces += 1
                min_gap = min(min_gap, float(gap.lower()))
                continue
            rm = frac_to_arb((ra + rb) / 2)
            s_rm = rm * rm - ONE
            dm = (ONE - (ONE - s_rm * s_rm).sqrt()) * HALF
            om_dm = ONE - dm
            pows_m = [(dm**k) * (om_dm ** (n - k)) for k in range(n + 1)]
            tot_m = ZERO
            for p_terms, om_terms, mult_a in hist_packed:
                p_val = ZERO
                for k, c_a in p_terms:
                    p_val = p_val + c_a * pows_m[k]
                om_p = ZERO
                for k, c_a in om_terms:
                    om_p = om_p + c_a * pows_m[k]
                tot_m = tot_m + mult_a * G_mid_arb(p_val, om_p, L_G, U_G, V_G)
            tr_m = (rm - r0_a) * inv_span
            B_mm = (ONE - tr_m) * B0_m + tr_m * B1_m
            gap_m = tot_m / N_arb - (rm - ONE) * B_mm
            if arb_le_zero(gap_m) or total_pieces + len(stack) > 80000:
                return False, {
                    "n": n,
                    "wt": orb["wt"],
                    "r_mid": float(rm.mid()),
                    "gap_mid": float(gap_m.mid()),
                    "pieces": total_pieces,
                }
            mid_f = (ra + rb) / 2
            stack.append((mid_f, rb))
            stack.append((ra, mid_f))

    return True, {"dedekind": dedekind_cnt, "orbits": len(orbits), "pieces": total_pieces, "min_gap": min_gap}


# =============================================================================
# (S7) Rigorous 2D Cancellation-Free Verification on ALL (r, v) in [r0, r1] x [0, 1]
# =============================================================================

def build_Q_even_poly(coefs_int, coef_den: int) -> arb_poly:
    scale = arb(coef_den)
    even_c = [arb(1)] + [arb(coefs_int[2 * k - 1]) / scale for k in range(1, len(coefs_int) // 2 + 1)]
    K = len(even_c) - 1
    Q_c = [even_c[k] - even_c[k + 1] for k in range(K)] + [even_c[K]]
    return arb_poly(Q_c)


def verify_s7(coefs_P0, coefs_P1, coef_den: int, sh_arb, sh_frac, s7_prec: int = 96):
    old_prec = ctx.prec
    ctx.prec = s7_prec
    try:
        Q0_poly = build_Q_even_poly(coefs_P0, coef_den)
        Q1_poly = build_Q_even_poly(coefs_P1, coef_den)
        Q0_der = Q0_poly.derivative()
        Q1_der = Q1_poly.derivative()
        r0_f, r1_f = sh_frac["r0"], sh_frac["r1"]
        r0_a = frac_to_arb(r0_f)
        r1_a = frac_to_arb(r1_f)
        inv_span = arb(1) / (r1_a - r0_a)
        sq2 = arb(2).sqrt()
        one = arb(1)
        two = arb(2)

        stack = [(r0_f, r1_f, Fraction(0), Fraction(1))]
        leaves = 0
        min_val = float("inf")
        while stack:
            ra, rb, va, vb = stack.pop()
            r_I = make_interval(ra, rb)
            rm = frac_to_arb((ra + rb) / 2)
            dr = r_I - rm
            tr_I = (r_I - r0_a) * inv_span
            tr_m = (rm - r0_a) * inv_span

            v_I = make_interval(va, vb)
            vm = frac_to_arb((va + vb) / 2)
            dv = v_I - vm
            u_I = one - v_I * v_I
            um = one - vm * vm
            du = u_I - um

            Q0_sh = Q0_poly(arb_poly([um, one]))
            Q1_sh = Q1_poly(arb_poly([um, one]))
            q0_I = Q0_sh(du)
            q1_I = Q1_sh(du)
            q0_0 = Q0_sh[0]
            q1_0 = Q1_sh[0]

            # 1st-order mean-value enclosure in BOTH r and v to cancel linear v-slopes!
            sv_m = (one + vm).sqrt()
            lhs_m = one / ((sq2 + sv_m) * (one + vm))
            q_m = (one - tr_m) * q0_0 + tr_m * q1_0
            val_m = lhs_m - (rm - one) * q_m

            sv_I = (one + v_I).sqrt()
            denom_I = (sq2 + sv_I) * (one + v_I)
            # d/dv [(sq2 + sqrt(1+v))*(1+v)] = sq2 + (3/2)*sqrt(1+v)
            d_lhs_dv = -(sq2 + (arb(3) / two) * sv_I) / (denom_I * denom_I)

            q0_du_I = Q0_der(arb_poly([um, one]))(du)
            q1_du_I = Q1_der(arb_poly([um, one]))(du)
            q_du_I = (one - tr_I) * q0_du_I + tr_I * q1_du_I
            q_rI_I = (one - tr_I) * q0_I + tr_I * q1_I
            d_rhs_dr = q_rI_I + (r_I - one) * (q1_I - q0_I) * inv_span
            d_rhs_dv = (r_I - one) * q_du_I * (-two * v_I)

            dval_dr = -d_rhs_dr
            dval_dv = d_lhs_dv - d_rhs_dv
            val = val_m + dval_dr * dr + dval_dv * dv
            if arb_gt_zero(val):
                leaves += 1
                min_val = min(min_val, float(val.lower()))
                continue

            if arb_le_zero(val_m) or leaves + len(stack) > 40000:
                return False, leaves, float(val_m.mid())

            wr = float(abs(dval_dr * dr).upper()) + 1e-4 * float(rb - ra) / float(r1_f - r0_f)
            wv = float(abs(dval_dv * dv).upper()) + 1e-4 * float(vb - va)
            if not (math.isfinite(wr) and math.isfinite(wv)):
                wr = float(rb - ra) / float(r1_f - r0_f)
                wv = float(vb - va)
            if wr >= wv:
                rmid = (ra + rb) / 2
                stack.append((rmid, rb, va, vb))
                stack.append((ra, rmid, va, vb))
            else:
                vmid = (va + vb) / 2
                stack.append((ra, rb, vmid, vb))
                stack.append((ra, rb, va, vmid))

        return True, leaves, min_val
    finally:
        ctx.prec = old_prec


# =============================================================================
# Full Sheet & Cover Verifier
# =============================================================================

def verify_sheet_rigorous(sh):
    t0 = time.time()
    sid = sh["sheet_id"]
    b_kind = sh["b_kind"]
    coef_den = int(sh["coef_den"])
    deg_m = int(sh["deg_m"])

    sh_frac = {
        "r0": to_frac(sh["r0"]),
        "r1": to_frac(sh["r1"]),
        "d0": Fraction(sh["d0_num"], sh["d_den"]),
        "d1": Fraction(sh["d1_num"], sh["d_den"]),
        "alpha": to_frac(sh["alpha"]),
        "Lam": to_frac(sh["Lam"]),
        "mu0": to_frac(sh["mu0"]),
        "mu_c2": to_frac(sh["mu_c2"]),
        "q0": to_frac(sh["q0"]),
        "L_G": to_frac(sh["L_G"]),
        "U_G": to_frac(sh["U_G"]),
        "V_G": to_frac(sh["V_G"]),
        "beta": to_frac(sh["beta"]),
    }
    sh_arb = {k: frac_to_arb(v) for k, v in sh_frac.items()}
    assert Fraction(0) <= sh_frac["alpha"] <= Fraction(1), f"{sid}: alpha out of [0,1]"
    assert sh_frac["Lam"] > 0 and sh_frac["mu0"] > 0 and sh_frac["beta"] >= 0, f"{sid}: invalid params"
    assert len(sh["coefs_P0"]) == len(sh["coefs_P1"]) == deg_m, f"{sid}: deg_m mismatch"

    kern_ok = verify_kernel_positivity(sh_arb["L_G"], sh_arb["U_G"], sh_arb["V_G"])

    r0, r1 = sh_frac["r0"], sh_frac["r1"]
    d0, d1 = sh_frac["d0"], sh_frac["d1"]
    s6_ok = (
        Fraction(1) < r0 < r1
        and (r1 * r1 - 1) ** 2 < Fraction(1)
        and Fraction(0) < d0 < d1 < Fraction(1, 2)
        and 4 * d0 * (1 - d0) <= (r0 * r0 - 1) ** 2
        and (r1 * r1 - 1) ** 2 <= 4 * d1 * (1 - d1)
    )

    t_s5 = time.time()
    s5_ok, s5_leaves, s5_min, mu_min = verify_s5(sh_arb, sh_frac)
    dt_s5 = time.time() - t_s5

    # Choose polynomial Taylor-shift working precision based on degree (still pure flint.arb)
    s3_prec = 96 if deg_m <= 24 else 128
    old_prec = ctx.prec
    ctx.prec = s3_prec
    P0_c, B0_c, B0_data = build_B_poly_data(sh["coefs_P0"], coef_den)
    P1_c, B1_c, B1_data = build_B_poly_data(sh["coefs_P1"], coef_den)
    sh_arb_hi = {k: frac_to_arb(v) for k, v in sh_frac.items()}
    ctx.prec = old_prec

    t_s2 = time.time()
    s2_ok, s2_leaves, s2_min = verify_s2(P0_c, P1_c)
    dt_s2 = time.time() - t_s2

    t_s7 = time.time()
    s7_ok, s7_leaves, s7_min = verify_s7(sh["coefs_P0"], sh["coefs_P1"], coef_den, sh_arb, sh_frac, s7_prec=s3_prec)
    dt_s7 = time.time() - t_s7

    t_s4 = time.time()
    s4_ok, s4_info = verify_s4(B0_c, B1_c, sh_arb, sh_frac, b_kind)
    dt_s4 = time.time() - t_s4

    t_s3 = time.time()
    s3_ok, s3_info = verify_s3(B0_data, B1_data, sh_arb_hi, sh_frac, b_kind, s3_prec=s3_prec)
    dt_s3 = time.time() - t_s3

    t_s1 = time.time()
    s1_ok, s1_info = verify_s1(sh_arb, sh_frac)
    dt_s1 = time.time() - t_s1

    all_ok = kern_ok and s6_ok and s5_ok and s1_ok and s2_ok and s3_ok and s4_ok and s7_ok
    dt = time.time() - t0

    s_lo = sh_arb["r0"] ** 2 - arb(1)
    s_hi = sh_arb["r1"] ** 2 - arb(1)
    rho_hi = (arb(1) - s_lo * s_lo).sqrt()
    rho_lo = (arb(1) - s_hi * s_hi).sqrt()

    status = "PASS" if all_ok else "FAIL"
    print(
        f"[{status}] {sid} ({b_kind}, deg_r=1, deg_m={deg_m}, den={coef_den}) "
        f"r=[{r0}, {r1}] rho=[{float(rho_lo.mid()):.6f}, {float(rho_hi.mid()):.6f}] ({dt:.2f}s)\n"
        f"  S1: {'OK' if s1_ok else 'FAIL'} ({s1_info.get('leaves', 0)}L, {dt_s1:.2f}s, minE={s1_info.get('min_E', 0):+.2e})\n"
        f"  S2: {'OK' if s2_ok else 'FAIL'} ({s2_leaves}L, {dt_s2:.3f}s, minP={s2_min:+.4f})\n"
        f"  S3: {'OK' if s3_ok else 'FAIL'} ({s3_info.get('leaves', 0)}L, {dt_s3:.2f}s, minS3={s3_info.get('min_s3', 0):+.2e}, min1mkC={s3_info.get('min_1mkC', 0):+.3f})\n"
        f"  S4: {'OK' if s4_ok else 'FAIL'} ({s4_info.get('orbits', 0)} orb, {s4_info.get('pieces', 0)}P, {dt_s4:.2f}s, minGap={s4_info.get('min_gap', 0):+.2e})\n"
        f"  S5: {'OK' if s5_ok else 'FAIL'} ({s5_leaves}L, {dt_s5:.3f}s, minS5={s5_min:+.5f}, minMu={mu_min:.5f})\n"
        f"  S6: {'OK' if s6_ok else 'FAIL'} (d=[{d0}, {d1}])\n"
        f"  S7: {'OK' if s7_ok else 'FAIL'} ({s7_leaves}L, {dt_s7:.2f}s, minS7={s7_min:+.2e})",
        flush=True,
    )
    if not all_ok:
        print(
            f"  FAIL DETAILS: kern={kern_ok} s1={s1_info} s2={(s2_ok, s2_min)} s3={s3_info} "
            f"s4={s4_info} s5={(s5_ok, s5_min)} s6={s6_ok} s7={(s7_ok, s7_min)}",
            flush=True,
        )
    return all_ok, r0, r1, rho_lo, rho_hi


def certify_upper_sheets(json_path: str, rho_target_str: str = "12/25"):
    ctx.prec = 64
    t_start = time.time()
    loc = audit_self_ast()
    print(f"=== PART 0: AST Self-Audit PASS ({loc} LOC, stdlib + flint.arb/arb_poly ONLY, sqrt/ln ONLY) ===")

    with open(json_path) as f:
        data = json.load(f)
    sheets = data["sheets"]
    print(f"=== RIGOROUS python-flint (arb, prec={ctx.prec}) FAST QTM3 BIVARIATE SHEET VERIFICATION ===")
    print(f"Input: {os.path.basename(json_path)} ({len(sheets)} sheet(s))\n", flush=True)

    passed = 0
    intervals = []
    for sh in sheets:
        ok, r0, r1, rho_lo, rho_hi = verify_sheet_rigorous(sh)
        if ok:
            passed += 1
        intervals.append((r0, r1, rho_lo, rho_hi, sh["sheet_id"]))

    intervals.sort(key=lambda x: x[0])
    r_min = intervals[0][0]
    r_max = intervals[0][1]
    rho_min_arb = intervals[0][2]
    rho_max_arb = intervals[0][3]
    contiguous = True
    for r0, r1, rho_lo, rho_hi, sid in intervals[1:]:
        if r0 > r_max:
            print(f"GAP DETECTED before {sid}: {r_max} < {r0}")
            contiguous = False
        if r1 > r_max:
            r_max = r1
            rho_min_arb = rho_lo

    meets_9_10 = (r_min * r_min - 1) ** 2 < Fraction(19, 100)
    rho_tgt = Fraction(rho_target_str)
    meets_rho_tgt = (r_max * r_max - 1) ** 2 > Fraction(1) - rho_tgt * rho_tgt

    total_time = time.time() - t_start
    print("\n================ GLOBAL CERTIFICATION SUMMARY ================")
    print(f"Sheets PASSED (rigorous arb): {passed}/{len(sheets)}")
    print(f"Exact rational r-interval:    [{r_min}, {r_max}] (contiguous={contiguous})")
    print(f"Meets rho > 9/10 (exact Q):   {meets_9_10}  ((r_min^2-1)^2 = {(r_min*r_min-1)**2} < 19/100)")
    print(f"Meets rho < {rho_tgt} (exact Q): {meets_rho_tgt}  ((r_max^2-1)^2 = {(r_max*r_max-1)**2} > {Fraction(1)-rho_tgt*rho_tgt})")
    print(f"Certified rho_hi (arb):       {rho_max_arb}")
    print(f"Certified rho_min (arb):      {rho_min_arb}  (rigorous upper bound: {float(rho_min_arb.upper()):.8f})")
    print(f"Total runtime:                {total_time:.2f}s")

    assert passed == len(sheets) and contiguous and meets_9_10 and meets_rho_tgt, "Upper-half sheet certification failed!"
    print("VERDICT: 100% RIGOROUSLY CERTIFIED (ZERO FLOAT-GRID GAPS)!")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--json",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "w2_r2_upper_1sheet_0480.json"),
    )
    parser.add_argument("--rho-target", default="12/25")
    args = parser.parse_args()
    certify_upper_sheets(args.json, args.rho_target)


if __name__ == "__main__":
    main()
