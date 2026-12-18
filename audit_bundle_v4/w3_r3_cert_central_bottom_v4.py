#!/usr/bin/env python3
"""
Standalone Zero-Trust `python-flint` (`flint.arb`) + Exact Rational/Integer Bernstein Certifier
(`w3_r3_cert_central_bottom_v4.py`) for `versions/v4.md`:
  - PART 0a: Runtime Python AST self-audit (stdlib + flint.{arb, ctx} ONLY, sqrt/ln/exp ONLY).
  - PART 0b: 128-bit finite-difference self-audit of B_elem_left_derivs, b_derivs_arb, AD1, and AD2.
  - PART A:  Ultra-compressed global [0, 1]^2 certification of elementary Level-1 envelope B_elem(c)
             in (m, t) = ((a+b)/2, (b-a)/2) coordinates (b_small = 1/5, corner s_0 = 1/10,
             near-diagonal strip t in [0, 1/20], Schur-AD2 remainder), plus B_elem(c)^2 <= c(1-c)
             and balanced kink 2*a_m^2*B_elem((1-m)/2)^2 <= (sqrt(2)/8)*(1 - m/5).
  - PART D (Zero-Cell Central Bias on (0, 1/2] x [7/40, 1/2], 0-leaf algebraic curvature/convexity):
      * Stage D1 (0 arb leaves): Exact QQ 3-square SOS Rademacher majorant P(z) >= max(|z|, 1/3).
      * Stage D3a (0 arb leaves): Exact bidegree-(9, 8) rational 2D Bernstein proof (90/90 positive
                  coefficients) of global phi_rho(xi) >= rho*|D_2'(rho)|*xi - (3/10 + rho/2)*xi^2 - (3/10)*xi^6.
      * Stage D3b: Analytic strip rho in (0, 1/20], m in [0, 1/2].
      * Stage D4 (160 arb leaves vs 3,326): Monotone a_2*B_elem^2 + analytic Rademacher/nd0 alpha-peeling
                  + Jensen 1D AD1 coordinate-1 split across [1/20, 1/2] x [0, 1/2] x [0, 1] (incl. m = 0).
      * Stage D5 (0 arb leaves on 2D convexity + 4 1D AD1 energy leaves): Singularity-free (y, x)
                  radical factorization + 3 exact integer 2D Bernstein boxes on [1/2, 13/20] x [0, 1).
  - PART E2 (0 arb leaves on 2D convexity + 20 1D AD1 energy leaves):
      * Singularity-free (y, x) radical factorization + rational C_4(m) + 1 + 8 = 9 exact integer 2D
        Bernstein boxes on [1/2, 227/250] x [0, 1) (eliminating all 885 2D arb leaves & T_0=5 tail).
"""

import ast
import math
import os
import time
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 96

SQRT2 = arb(2).sqrt()
ARB_0 = arb(0)
ARB_1 = arb(1)
ARB_2 = arb(2)
ARB_HALF = ARB_1 / ARB_2

GAM_A = arb(7) / arb(8)
DEL_A = arb(2) / arb(3)


def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


def iv(a, b) -> arb:
    assert isinstance(a, (int, Fraction, arb)), f"Disallowed endpoint type: {type(a)}"
    assert isinstance(b, (int, Fraction, arb)), f"Disallowed endpoint type: {type(b)}"
    if isinstance(a, Fraction):
        a = F2A(a)
    elif not isinstance(a, arb):
        a = arb(a)
    if isinstance(b, Fraction):
        b = F2A(b)
    elif not isinstance(b, arb):
        b = arb(b)
    return a.union(b)


def must_pos(x: arb, msg: str):
    if not (x > ARB_0):
        raise AssertionError(f"CERTIFICATION FAILED ({msg}): got {x}")


def must_lt(x: arb, y: arb, msg: str):
    if not (x < y):
        raise AssertionError(f"CERTIFICATION FAILED ({msg}): {x} not < {y}")


# ==============================================================================
# PART 0a: Runtime Python AST Self-Audit (Stdlib + flint.{arb, ctx}, sqrt/ln ONLY)
# ==============================================================================
def audit_elementary_ast() -> int:
    fpath = os.path.abspath(__file__)
    fname = os.path.basename(fpath)
    with open(fpath, encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=fname)
    allowed_modules = {"ast", "fractions", "math", "os", "time", "flint"}
    allowed_flint_names = {"arb", "ctx"}
    forbidden_attrs = {
        "acb", "acb_poly", "integral", "erf", "erfinv", "erfc",
        "pi", "sin", "cos", "tan", "asin", "acos", "atan",
        "gamma", "lgamma", "eval", "exec", "getattr", "__import__",
    }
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
    loc = len(src.splitlines())
    print(f"  [PASS] Part 0a (AST Audit): {fname} ({loc} LOC) — stdlib + flint.arb ONLY, sqrt/ln ONLY")
    return loc


# ==============================================================================
# Exact 1D & 2D Rational/Integer Polynomial + Bernstein Engines (0 arb leaves)
# ==============================================================================
def q1_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    c = [Fraction(0)] * n
    for i, v in enumerate(a):
        c[i] += v
    for i, v in enumerate(b):
        c[i] += v
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def q1_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    return q1_add(a, [-v for v in b])


def q1_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    c = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va:
            for j, vb in enumerate(b):
                if vb:
                    c[i + j] += va * vb
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def q1_pow(a: list[Fraction], k: int) -> list[Fraction]:
    res = [Fraction(1)]
    for _ in range(k):
        res = q1_mul(res, a)
    return res


def q1_scale(s: Fraction, a: list[Fraction]) -> list[Fraction]:
    return [s * v for v in a]


def bernstein_1d(P: list[Fraction], a: Fraction, b: Fraction) -> list[Fraction]:
    d = len(P) - 1
    lin = [a, b - a]
    Q = [Fraction(0)]
    for k, ck in enumerate(P):
        if ck:
            Q = q1_add(Q, q1_scale(ck, q1_pow(lin, k)))
    while len(Q) < d + 1:
        Q.append(Fraction(0))
    return [sum(Q[k] * math.comb(d - k, m - k) for k in range(m + 1)) for m in range(d + 1)]


def p2_add(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    dr, dx = max(len(A), len(B)), max(len(A[0]), len(B[0]))
    C = [[Fraction(0)] * dx for _ in range(dr)]
    for i in range(len(A)):
        for j in range(len(A[0])):
            C[i][j] += A[i][j]
    for i in range(len(B)):
        for j in range(len(B[0])):
            C[i][j] += B[i][j]
    return C


def p2_sub(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    return p2_add(A, [[-v for v in r] for r in B])


def p2_mul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    dr, dx = len(A) + len(B) - 1, len(A[0]) + len(B[0]) - 1
    C = [[Fraction(0)] * dx for _ in range(dr)]
    for i in range(len(A)):
        for j in range(len(A[0])):
            aij = A[i][j]
            if aij:
                for k in range(len(B)):
                    for l in range(len(B[0])):
                        bkl = B[k][l]
                        if bkl:
                            C[i + k][j + l] += aij * bkl
    while len(C) > 1 and all(v == 0 for v in C[-1]):
        C.pop()
    while len(C[0]) > 1 and all(r[-1] == 0 for r in C):
        for r in C:
            r.pop()
    return C


def p2_scale(s: Fraction, A: list[list[Fraction]]) -> list[list[Fraction]]:
    return [[s * v for v in r] for r in A]


def p2_y(coeffs) -> list[list[Fraction]]:
    return [[Fraction(c)] for c in coeffs]


def p2_x(coeffs) -> list[list[Fraction]]:
    return [[Fraction(c) for c in coeffs]]


def eval_q1_in_p2(P1: list[Fraction], base_p2: list[list[Fraction]]) -> list[list[Fraction]]:
    res = [[Fraction(0)]]
    pw = [[Fraction(1)]]
    for c in P1:
        if c:
            res = p2_add(res, p2_scale(c, pw))
        pw = p2_mul(pw, base_p2)
    return res


def to_bernstein_2d_0max(P: list[list[Fraction]], r_max: Fraction, x_max: Fraction) -> list[list[Fraction]]:
    """Exact 2D scaled Bernstein coefficients of P(r, x) on [0, r_max] x [0, x_max]."""
    dr = len(P) - 1
    dx = len(P[0]) - 1
    S = [[P[i][j] * (r_max**i) * (x_max**j) for j in range(dx + 1)] for i in range(dr + 1)]
    comb_r = [[math.comb(dr - k, m - k) if k <= m else 0 for m in range(dr + 1)] for k in range(dr + 1)]
    comb_x = [[math.comb(dx - l, n - l) if l <= n else 0 for n in range(dx + 1)] for l in range(dx + 1)]
    T = [[sum(S[k][j] * comb_r[k][m] for k in range(m + 1)) for j in range(dx + 1)] for m in range(dr + 1)]
    return [[sum(T[m][l] * comb_x[l][n] for l in range(n + 1)) for n in range(dx + 1)] for m in range(dr + 1)]


def p2_to_int_matrix(P: list[list[Fraction]]):
    lcm_d = 1
    for row in P:
        for v in row:
            lcm_d = math.lcm(lcm_d, v.denominator)
    return [[int(v * lcm_d) for v in row] for row in P], lcm_d


def int_bernstein_2d_pos(M: list[list[int]], a0: Fraction, a1: Fraction, b0: Fraction, b1: Fraction) -> bool:
    """Exact pure-integer check that all 2D Bernstein coefficients of M(y, x) on [a0, a1] x [b0, b1] are > 0."""
    assert a0 < a1 and b0 < b1
    dr, dx = len(M) - 1, len(M[0]) - 1
    q0 = math.lcm(a0.denominator, (a1 - a0).denominator)
    p0, dp0 = int(a0 * q0), int((a1 - a0) * q0)
    q1 = math.lcm(b0.denominator, (b1 - b0).denominator)
    p1, dp1 = int(b0 * q1), int((b1 - b0) * q1)

    q0_pows = [1] * (dr + 1)
    for k in range(1, dr + 1):
        q0_pows[k] = q0_pows[k - 1] * q0
    q1_pows = [1] * (dx + 1)
    for k in range(1, dx + 1):
        q1_pows[k] = q1_pows[k - 1] * q1

    def int_lin_pows(p: int, dp: int, d: int, q_pows: list[int]):
        rows = [[1]]
        for k in range(1, d + 1):
            prev = rows[-1]
            cur = [0] * (k + 1)
            for i, v in enumerate(prev):
                cur[i] += v * p
                cur[i + 1] += v * dp
            rows.append(cur)
        for k in range(d + 1):
            sc = q_pows[d - k]
            rows[k] = [v * sc for v in rows[k]]
        return rows

    pows0 = int_lin_pows(p0, dp0, dr, q0_pows)
    pows1 = int_lin_pows(p1, dp1, dx, q1_pows)

    T1 = [[0] * (dx + 1) for _ in range(dr + 1)]
    for k in range(dr + 1):
        mk = M[k]
        pk = pows0[k]
        for j in range(dx + 1):
            mkj = mk[j]
            if mkj:
                for i in range(k + 1):
                    T1[i][j] += mkj * pk[i]

    T2 = [[0] * (dx + 1) for _ in range(dr + 1)]
    for i in range(dr + 1):
        t1i = T1[i]
        t2i = T2[i]
        for l in range(dx + 1):
            t1il = t1i[l]
            if t1il:
                pl = pows1[l]
                for j in range(l + 1):
                    t2i[j] += t1il * pl[j]

    cr = [[math.comb(dr - k, m - k) if k <= m else 0 for m in range(dr + 1)] for k in range(dr + 1)]
    cx = [[math.comb(dx - l, n - l) if l <= n else 0 for n in range(dx + 1)] for l in range(dx + 1)]

    T3 = [[0] * (dx + 1) for _ in range(dr + 1)]
    for m in range(dr + 1):
        t3m = T3[m]
        for k in range(m + 1):
            ckm = cr[k][m]
            t2k = T2[k]
            for j in range(dx + 1):
                t3m[j] += t2k[j] * ckm

    for m in range(dr + 1):
        t3m = T3[m]
        for n in range(dx + 1):
            s = 0
            for l in range(n + 1):
                s += t3m[l] * cx[l][n]
            if s <= 0:
                return False
    return True


# ==============================================================================
# Outward-Rounded 1D & 2D Second-Order Automatic Differentiation (AD1 & AD2)
# ==============================================================================
class AD1:
    __slots__ = ("v", "d", "dd")

    def __init__(self, v: arb, d: arb = ARB_0, dd: arb = ARB_0):
        self.v, self.d, self.dd = v, d, dd

    def __add__(self, o):
        return AD1(self.v + o.v, self.d + o.d, self.dd + o.dd) if isinstance(o, AD1) else AD1(self.v + o, self.d, self.dd)

    __radd__ = __add__

    def __sub__(self, o):
        return AD1(self.v - o.v, self.d - o.d, self.dd - o.dd) if isinstance(o, AD1) else AD1(self.v - o, self.d, self.dd)

    def __rsub__(self, o):
        return AD1(o - self.v, -self.d, -self.dd)

    def __neg__(self):
        return AD1(-self.v, -self.d, -self.dd)

    def __mul__(self, o):
        if isinstance(o, AD1):
            return AD1(
                self.v * o.v,
                self.d * o.v + self.v * o.d,
                self.dd * o.v + ARB_2 * self.d * o.d + self.v * o.dd,
            )
        return AD1(self.v * o, self.d * o, self.dd * o)

    __rmul__ = __mul__

    def inv(self):
        i1 = ARB_1 / self.v
        i2 = i1 * i1
        return AD1(i1, -self.d * i2, -self.dd * i2 + ARB_2 * self.d * self.d * i2 * i1)

    def __truediv__(self, o):
        return self * o.inv() if isinstance(o, AD1) else self * (ARB_1 / o)

    def __rtruediv__(self, o):
        return o * self.inv()

    def sqrt(self):
        s = self.v.sqrt()
        f1 = ARB_HALF / s
        f2 = -ARB_1 / (arb(4) * self.v * s)
        return AD1(s, f1 * self.d, f1 * self.dd + f2 * self.d * self.d)

    def log(self):
        i1 = ARB_1 / self.v
        return AD1(self.v.log(), i1 * self.d, i1 * self.dd - i1 * i1 * self.d * self.d)

    def pow_int(self, n: int):
        if n == 2:
            return self * self
        if n == 3:
            return self * self * self
        vn2 = self.v ** (n - 2)
        vn1 = vn2 * self.v
        return AD1(
            vn1 * self.v,
            arb(n) * vn1 * self.d,
            arb(n) * vn1 * self.dd + arb(n * (n - 1)) * vn2 * self.d * self.d,
        )


class AD2:
    __slots__ = ("v", "dx", "dy", "dxx", "dxy", "dyy")

    def __init__(self, v: arb, dx: arb = ARB_0, dy: arb = ARB_0, dxx: arb = ARB_0, dxy: arb = ARB_0, dyy: arb = ARB_0):
        self.v, self.dx, self.dy, self.dxx, self.dxy, self.dyy = v, dx, dy, dxx, dxy, dyy

    def __add__(self, o):
        if isinstance(o, AD2):
            return AD2(self.v + o.v, self.dx + o.dx, self.dy + o.dy, self.dxx + o.dxx, self.dxy + o.dxy, self.dyy + o.dyy)
        return AD2(self.v + o, self.dx, self.dy, self.dxx, self.dxy, self.dyy)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, AD2):
            return AD2(self.v - o.v, self.dx - o.dx, self.dy - o.dy, self.dxx - o.dxx, self.dxy - o.dxy, self.dyy - o.dyy)
        return AD2(self.v - o, self.dx, self.dy, self.dxx, self.dxy, self.dyy)

    def __rsub__(self, o):
        return AD2(o - self.v, -self.dx, -self.dy, -self.dxx, -self.dxy, -self.dyy)

    def __neg__(self):
        return AD2(-self.v, -self.dx, -self.dy, -self.dxx, -self.dxy, -self.dyy)

    def __mul__(self, o):
        if isinstance(o, AD2):
            return AD2(
                self.v * o.v,
                self.dx * o.v + self.v * o.dx,
                self.dy * o.v + self.v * o.dy,
                self.dxx * o.v + ARB_2 * self.dx * o.dx + self.v * o.dxx,
                self.dxy * o.v + self.dx * o.dy + self.dy * o.dx + self.v * o.dxy,
                self.dyy * o.v + ARB_2 * self.dy * o.dy + self.v * o.dyy,
            )
        return AD2(self.v * o, self.dx * o, self.dy * o, self.dxx * o, self.dxy * o, self.dyy * o)

    __rmul__ = __mul__

    def inv(self):
        i1 = ARB_1 / self.v
        i2 = i1 * i1
        i3 = ARB_2 * i2 * i1
        return AD2(
            i1,
            -self.dx * i2,
            -self.dy * i2,
            -self.dxx * i2 + self.dx * self.dx * i3,
            -self.dxy * i2 + self.dx * self.dy * i3,
            -self.dyy * i2 + self.dy * self.dy * i3,
        )

    def __truediv__(self, o):
        return self * o.inv() if isinstance(o, AD2) else self * (ARB_1 / o)

    def __rtruediv__(self, o):
        return o * self.inv()

    def sqrt(self):
        s = self.v.sqrt()
        f1 = ARB_HALF / s
        f2 = -ARB_1 / (arb(4) * self.v * s)
        return AD2(
            s,
            f1 * self.dx,
            f1 * self.dy,
            f1 * self.dxx + f2 * self.dx * self.dx,
            f1 * self.dxy + f2 * self.dx * self.dy,
            f1 * self.dyy + f2 * self.dy * self.dy,
        )

    def log(self):
        i1 = ARB_1 / self.v
        f2 = -i1 * i1
        return AD2(
            self.v.log(),
            i1 * self.dx,
            i1 * self.dy,
            i1 * self.dxx + f2 * self.dx * self.dx,
            i1 * self.dxy + f2 * self.dx * self.dy,
            i1 * self.dyy + f2 * self.dy * self.dy,
        )

    def pow_int(self, n: int):
        if n == 2:
            return self * self
        vn2 = self.v ** (n - 2)
        vn1 = vn2 * self.v
        f1, f2 = arb(n) * vn1, arb(n * (n - 1)) * vn2
        return AD2(
            vn1 * self.v,
            f1 * self.dx,
            f1 * self.dy,
            f1 * self.dxx + f2 * self.dx * self.dx,
            f1 * self.dxy + f2 * self.dx * self.dy,
            f1 * self.dyy + f2 * self.dy * self.dy,
        )


def quad1d_min_lb(a: arb, g: arb, h: arb) -> arb:
    """Rigorous lower bound of a*u^2 + g*u over u in [-h, h]."""
    a_lo = arb(a.lower())
    if a_lo > ARB_0:
        us = -g / (ARB_2 * a_lo)
        if abs(us) < h:
            return -(g * g) / (arb(4) * a_lo)
        return -abs(g) * h + a_lo * h * h
    return -abs(g) * h - abs(a) * h * h


def taylor1_lb(mid: AD1, box: AD1, h: arb) -> arb:
    return mid.v + quad1d_min_lb(ARB_HALF * box.dd, mid.d, h)


def taylor2_lb(mid: AD2, box: AD2, hx: arb, hy: arb) -> arb:
    """Outward-rounded 2D Taylor lower bound with Schur-complement quadratic completion."""
    axx = ARB_HALF * arb(box.dxx.lower())
    ayy = ARB_HALF * arb(box.dyy.lower())
    best = (
        mid.v
        + quad1d_min_lb(ARB_HALF * box.dxx, mid.dx, hx)
        + quad1d_min_lb(ARB_HALF * box.dyy, mid.dy, hy)
        - abs(box.dxy) * hx * hy
    )
    bm = arb(box.dxy.mid())
    rem_xy = abs(box.dxy - bm) * hx * hy
    if ayy > ARB_0:
        a_eff = axx - (bm * bm) / (arb(4) * ayy)
        g_eff = mid.dx - (bm * mid.dy) / (ARB_2 * ayy)
        cand = mid.v - (mid.dy * mid.dy) / (arb(4) * ayy) + quad1d_min_lb(a_eff, g_eff, hx) - rem_xy
        if cand > best:
            best = cand
    if axx > ARB_0:
        a_eff = ayy - (bm * bm) / (arb(4) * axx)
        g_eff = mid.dy - (bm * mid.dx) / (ARB_2 * axx)
        cand = mid.v - (mid.dx * mid.dx) / (arb(4) * axx) + quad1d_min_lb(a_eff, g_eff, hy) - rem_xy
        if cand > best:
            best = cand
    return best


# ==============================================================================
# Core Elementary Functions (sqrt and ln/exp ONLY)
# ==============================================================================
B_elem_cache = {}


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


def B_elem_iv_max(af: Fraction, bf: Fraction) -> arb:
    half = Fraction(1, 2)
    if bf <= half:
        return B_elem_pt(bf)
    if af >= half:
        return B_elem_pt(af)
    return ARB_HALF


def B_l_ad1(x: AD1) -> AD1:
    L = -(ARB_2 * x).log()
    return x * (ARB_1 + ARB_2 * L - GAM_A * (ARB_1 + DEL_A * L).log()).sqrt()


def B_l_ad2(x: AD2) -> AD2:
    L = -(ARB_2 * x).log()
    return x * (ARB_1 + ARB_2 * L - GAM_A * (ARB_1 + DEL_A * L).log()).sqrt()


def B_elem_sq_ad1(c: AD1) -> AD1:
    L = -(ARB_2 * c).log()
    V = ARB_1 + ARB_2 * L - GAM_A * (ARB_1 + DEL_A * L).log()
    return c.pow_int(2) * V


def a2_of_c_ad1(c: AD1) -> AD1:
    om = ARB_1 - c
    return (ARB_1 / (c * c.sqrt()) + ARB_1 / (om * om.sqrt())) / arb(16)


def B_elem_left_derivs(x: arb):
    L = (ARB_1 / (ARB_2 * x)).log()
    w = ARB_1 + DEL_A * L
    inv_w = ARB_1 / w
    V = ARB_1 + ARB_2 * L - GAM_A * w.log()
    Vp = ARB_2 - GAM_A * DEL_A * inv_w
    Vpp = GAM_A * (DEL_A * DEL_A) * (inv_w * inv_w)
    V3 = -ARB_2 * GAM_A * (DEL_A**3) * (inv_w**3)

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
    return x * S, S - Sp, -(Sp - Spp) * inv_x, (Sp - S3) * (inv_x * inv_x)


def G_jet3_ab(a: arb, b: arb, br: bool):
    """
    Exact 3rd-order jet of G(a, b) = B_s((a+b)/2)^2 - ((b-a)/2)^2 - ((B_s(a) + B_b(b))/2)^2,
    where B_b(b) = B_s(1 - b) if br (b >= 1/2) else B_s(b) (valid for b <= 11/20).
    Returns (G, G_a, G_b, G_aa, G_ab, G_bb, G_aaa, G_aab, G_abb, G_bbb).
    """
    Bm, Bmp, Bm2, Bm3 = B_elem_left_derivs((a + b) * ARB_HALF)
    Ba, Bap, Ba2, Ba3 = B_elem_left_derivs(a)
    if br:
        Bb, Bbp_n, Bb2, Bb3_n = B_elem_left_derivs(ARB_1 - b)
        Bbp, Bb3 = -Bbp_n, -Bb3_n
    else:
        Bb, Bbp, Bb2, Bb3 = B_elem_left_derivs(b)
    u = (Ba + Bb) * ARB_HALF
    d = (b - a) * ARB_HALF
    G = Bm * Bm - d * d - u * u
    Ga = Bm * Bmp + d - u * Bap
    Gb = Bm * Bmp - d - u * Bbp
    cm2 = ARB_HALF * (Bmp * Bmp + Bm * Bm2)
    Gaa = cm2 - ARB_HALF - ARB_HALF * (Bap * Bap) - u * Ba2
    Gab = cm2 + ARB_HALF - ARB_HALF * (Bap * Bbp)
    Gbb = cm2 - ARB_HALF - ARB_HALF * (Bbp * Bbp) - u * Bb2
    cm3 = (arb(1) / arb(4)) * (arb(3) * Bmp * Bm2 + Bm * Bm3)
    Gaaa = cm3 - (arb(3) / arb(2)) * Bap * Ba2 - u * Ba3
    Gaab = cm3 - ARB_HALF * Bbp * Ba2
    Gabb = cm3 - ARB_HALF * Bap * Bb2
    Gbbb = cm3 - (arb(3) / arb(2)) * Bbp * Bb2 - u * Bb3
    return G, Ga, Gb, Gaa, Gab, Gbb, Gaaa, Gaab, Gabb, Gbbb


def quad2d_bernstein9_lb(c00: arb, gx: arb, gy: arb, hxx: arb, hxy: arb, hyy: arb, hx: arb, hy: arb) -> arb:
    """Exact 9-point degree-(2, 2) 2D Bernstein lower bound of quadratic Taylor poly on [-hx, hx] x [-hy, hy]."""
    Gx, Gy = gx * hx, gy * hy
    Hxx = ARB_HALF * hxx * (hx * hx)
    Hxy = hxy * (hx * hy)
    Hyy = ARB_HALF * hyy * (hy * hy)
    rows = (
        (c00 - Gx + Hxx, Gy - Hxy, Hyy),
        (c00 - Hxx, Gy, Hyy),
        (c00 + Gx + Hxx, Gy + Hxy, Hyy),
    )
    res = None
    for A, B, C in rows:
        for val in (A - B + C, A - C, A + B + C):
            res = val if res is None else res.min(val)
    return res


def Bs_012_ad2(x: AD2):
    L = -(ARB_2 * x).log()
    w = ARB_1 + DEL_A * L
    iw = w.inv()
    V = ARB_1 + ARB_2 * L - GAM_A * w.log()
    Vp = ARB_2 - GAM_A * DEL_A * iw
    Vpp = GAM_A * (DEL_A * DEL_A) * iw.pow_int(2)
    S = V.sqrt()
    iS = S.inv()
    Sp = Vp * iS * ARB_HALF
    Spp = (Vpp * iS - Vp.pow_int(2) * iS.pow_int(3) * ARB_HALF) * ARB_HALF
    return x * S, S - Sp, -(Sp - Spp) / x


def eval_Gtt_ad2(m: AD2, t: AD2) -> AD2:
    ba, bpa, bppa = Bs_012_ad2(m - t)
    bb, bpb, bppb = Bs_012_ad2(m + t)
    u = (ba + bb) * ARB_HALF
    up = (bpb - bpa) * ARB_HALF
    upp = (bppa + bppb) * ARB_HALF
    return -ARB_1 - u * upp - up.pow_int(2)


def eval_G_mt_ad2(m: AD2, t: AD2, br: bool) -> AD2:
    Bm = B_l_ad2(m)
    Ba = B_l_ad2(m - t)
    Bb = B_l_ad2(ARB_1 - m - t) if br else B_l_ad2(m + t)
    return Bm.pow_int(2) - t.pow_int(2) - ((Ba + Bb) * ARB_HALF).pow_int(2)


def D2_arb(t: arb) -> arb:
    return (ARB_1 + t).sqrt() + (ARB_1 - t).sqrt()


def D2_prime_abs_arb(t: arb) -> arb:
    return ARB_HALF * ((ARB_1 - t).rsqrt() - (ARB_1 + t).rsqrt())


def D_signed_arb(t: arb) -> arb:
    return ((ARB_1 + t) * ARB_HALF).sqrt() + ((ARB_1 - t) * ARB_HALF).sqrt()


def phi_signed_arb(t: arb) -> arb:
    return (arb(1) / arb(4)) * (((ARB_1 - t) * ARB_HALF).rsqrt() - ((ARB_1 + t) * ARB_HALF).rsqrt())


def phi_derivs(t: arb):
    u = (ARB_1 - t) * ARB_HALF
    v = (ARB_1 + t) * ARB_HALF
    p1 = (arb(1) / arb(16)) * (u ** (arb(-3) / arb(2)) + v ** (arb(-3) / arb(2)))
    p2 = (arb(3) / arb(64)) * (u ** (arb(-5) / arb(2)) - v ** (arb(-5) / arb(2)))
    p3 = (arb(15) / arb(256)) * (u ** (arb(-7) / arb(2)) + v ** (arb(-7) / arb(2)))
    p4 = (arb(105) / arb(1024)) * (u ** (arb(-9) / arb(2)) - v ** (arb(-9) / arb(2)))
    return p1, p2, p3, p4


def b_derivs_arb(z: arb):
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
# PART 0b: 128-bit Finite-Difference Self-Audit of Analytic Jets, AD1 & AD2
# ==============================================================================
def self_audit_derivatives_128bit():
    old_p = ctx.prec
    ctx.prec = 128
    eps = arb(1) / arb(10**8)

    # 1. B_elem_left_derivs
    x_fd = arb(7) / arb(25)
    _, bp0, bpp0, b30 = B_elem_left_derivs(x_fd)
    b_p, bp_p, bpp_p, _ = B_elem_left_derivs(x_fd + eps)
    b_m, bp_m, bpp_m, _ = B_elem_left_derivs(x_fd - eps)
    assert abs((b_p - b_m) / (ARB_2 * eps) - bp0) < arb("1e-13"), "B_elem' FD mismatch"
    assert abs((bp_p - bp_m) / (ARB_2 * eps) - bpp0) < arb("1e-12"), "B_elem'' FD mismatch"
    assert abs((bpp_p - bpp_m) / (ARB_2 * eps) - b30) < arb("1e-11"), "B_elem''' FD mismatch"

    # 2. b_derivs_arb
    z_fd = arb(3) / arb(5)
    _, bz_p0, bz_pp0, bz_30 = b_derivs_arb(z_fd)
    bz_p, bzp_p, bzpp_p, _ = b_derivs_arb(z_fd + eps)
    bz_m, bzp_m, bzpp_m, _ = b_derivs_arb(z_fd - eps)
    assert abs((bz_p - bz_m) / (ARB_2 * eps) - bz_p0) < arb("1e-13"), "b' FD mismatch"
    assert abs((bzp_p - bzp_m) / (ARB_2 * eps) - bz_pp0) < arb("1e-12"), "b'' FD mismatch"
    assert abs((bzpp_p - bzpp_m) / (ARB_2 * eps) - bz_30) < arb("1e-11"), "b''' FD mismatch"

    # 3. AD1 check on a2(1-2c)*B_elem(c)^2
    c_fd = arb(11) / arb(50)
    j0 = a2_of_c_ad1(AD1(c_fd, ARB_1, ARB_0)) * B_elem_sq_ad1(AD1(c_fd, ARB_1, ARB_0))
    jp = a2_of_c_ad1(AD1(c_fd + eps, ARB_1, ARB_0)) * B_elem_sq_ad1(AD1(c_fd + eps, ARB_1, ARB_0))
    jm = a2_of_c_ad1(AD1(c_fd - eps, ARB_1, ARB_0)) * B_elem_sq_ad1(AD1(c_fd - eps, ARB_1, ARB_0))
    assert abs((jp.v - jm.v) / (ARB_2 * eps) - j0.d) < arb("1e-12"), "AD1 d FD mismatch"
    assert abs((jp.d - jm.d) / (ARB_2 * eps) - j0.dd) < arb("1e-11"), "AD1 dd FD mismatch"

    # 4. AD2 check on eval_Gtt_ad2 and eval_G_mt_ad2 (both branches)
    for fn in (
        eval_Gtt_ad2,
        lambda m, t: eval_G_mt_ad2(m, t, False),
        lambda m, t: eval_G_mt_ad2(m, t, True),
    ):
        m0, t0 = (arb(2) / arb(5), arb(1) / arb(5)) if fn is not eval_Gtt_ad2 else (arb(3) / arb(10), arb(1) / arb(40))
        if fn is not eval_Gtt_ad2 and fn(AD2(m0), AD2(t0)).v == eval_G_mt_ad2(AD2(m0), AD2(t0), True).v:
            m0, t0 = arb(2) / arb(5), arb(1) / arb(5)
        g0 = fn(AD2(m0, ARB_1, ARB_0), AD2(t0, ARB_0, ARB_1))
        g_mp = fn(AD2(m0 + eps, ARB_1, ARB_0), AD2(t0, ARB_0, ARB_1))
        g_mm = fn(AD2(m0 - eps, ARB_1, ARB_0), AD2(t0, ARB_0, ARB_1))
        g_tp = fn(AD2(m0, ARB_1, ARB_0), AD2(t0 + eps, ARB_0, ARB_1))
        g_tm = fn(AD2(m0, ARB_1, ARB_0), AD2(t0 - eps, ARB_0, ARB_1))
        assert abs((g_mp.v - g_mm.v) / (ARB_2 * eps) - g0.dx) < arb("1e-11"), "AD2 dx FD mismatch"
        assert abs((g_tp.v - g_tm.v) / (ARB_2 * eps) - g0.dy) < arb("1e-11"), "AD2 dy FD mismatch"
        assert abs((g_mp.dx - g_mm.dx) / (ARB_2 * eps) - g0.dxx) < arb("1e-10"), "AD2 dxx FD mismatch"
        assert abs((g_mp.dy - g_mm.dy) / (ARB_2 * eps) - g0.dxy) < arb("1e-10"), "AD2 dxy FD mismatch"
        assert abs((g_tp.dy - g_tm.dy) / (ARB_2 * eps) - g0.dyy) < arb("1e-10"), "AD2 dyy FD mismatch"

    # 5. G_jet3_ab 1st, 2nd & 3rd derivatives on both branches (br=False and br=True)
    for a0, b0, br in ((arb(1) / arb(5), arb(2) / arb(5), False), (arb(1) / arb(5), arb(3) / arb(5), True)):
        _, Ga, Gb, Gaa, Gab, Gbb, Gaaa, Gaab, Gabb, Gbbb = G_jet3_ab(a0, b0, br)
        Gp_a = G_jet3_ab(a0 + eps, b0, br)
        Gm_a = G_jet3_ab(a0 - eps, b0, br)
        Gp_b = G_jet3_ab(a0, b0 + eps, br)
        Gm_b = G_jet3_ab(a0, b0 - eps, br)
        assert abs((Gp_a[0] - Gm_a[0]) / (ARB_2 * eps) - Ga) < arb("1e-12"), "G_a FD mismatch"
        assert abs((Gp_b[0] - Gm_b[0]) / (ARB_2 * eps) - Gb) < arb("1e-12"), "G_b FD mismatch"
        assert abs((Gp_a[1] - Gm_a[1]) / (ARB_2 * eps) - Gaa) < arb("1e-11"), "G_aa FD mismatch"
        assert abs((Gp_b[1] - Gm_b[1]) / (ARB_2 * eps) - Gab) < arb("1e-11"), "G_ab FD mismatch"
        assert abs((Gp_b[2] - Gm_b[2]) / (ARB_2 * eps) - Gbb) < arb("1e-11"), "G_bb FD mismatch"
        assert abs((Gp_a[3] - Gm_a[3]) / (ARB_2 * eps) - Gaaa) < arb("1e-10"), "G_aaa FD mismatch"
        assert abs((Gp_b[3] - Gm_b[3]) / (ARB_2 * eps) - Gaab) < arb("1e-10"), "G_aab FD mismatch"
        assert abs((Gp_a[5] - Gm_a[5]) / (ARB_2 * eps) - Gabb) < arb("1e-10"), "G_abb FD mismatch"
        assert abs((Gp_b[5] - Gm_b[5]) / (ARB_2 * eps) - Gbbb) < arb("1e-10"), "G_bbb FD mismatch"

    ctx.prec = old_p
    print("  [PASS] Part 0b (128-bit FD Audit): B_elem_left_derivs, b_derivs_arb, AD1 & AD2 verified to <= 1e-10")


# ==============================================================================
# PART A: Ultra-Compressed Global [0, 1]^2 Certification of B_elem(c)
# ==============================================================================
def certify_part_A():
    t0 = time.time()
    old_p = ctx.prec
    ctx.prec = 96
    B_elem_cache.clear()

    # 1. Small-b analytic region: 0 <= a < b <= b_small = 1/5
    #    - On (0, 1/10]: 0 leaves via sqrt(V) - 1/sqrt(V) > 1 + 1/V => B_s' > -B_s*B_s'' > 1.
    #    - On [1/10, 1/5]: 16 1D Taylor leaves certify -B_s(x)*B_s''(x) < B_s'(1/5) <= B_s'(x).
    b_small = Fraction(1, 5)
    L_10 = (ARB_1 / (ARB_2 * F2A(Fraction(1, 10)))).log()
    V_10 = ARB_1 + ARB_2 * L_10 - GAM_A * (ARB_1 + DEL_A * L_10).log()
    must_pos((V_10.sqrt() - ARB_1 / V_10.sqrt()) - (ARB_1 + ARB_1 / V_10), "Small-b (0, 1/10] analytic")

    _, bp_15, _, _ = B_elem_left_derivs(F2A(b_small))
    must_pos(bp_15 - ARB_1, "B_s'(1/5) > 1")
    sb_leaves = 0
    sb_len = Fraction(0, 1)

    def chk_sb(xa: Fraction, xb: Fraction, dep=0):
        nonlocal sb_leaves, sb_len
        xm = F2A((xa + xb) / 2)
        rad = F2A((xb - xa) / 2)
        bm, _, bppm, _ = B_elem_left_derivs(xm)
        b_iv, bp_iv, bpp_iv, b3_iv = B_elem_left_derivs(iv(xa, xb))
        d_negbb = -(bp_iv * bpp_iv + b_iv * b3_iv)
        if (-bm * bppm + abs(d_negbb) * rad) < bp_15:
            sb_leaves += 1
            sb_len += xb - xa
            return
        if dep >= 10:
            raise AssertionError(f"Small-b [1/10, 1/5] failed on [{xa}, {xb}]")
        xmf = (xa + xb) / 2
        chk_sb(xa, xmf, dep + 1)
        chk_sb(xmf, xb, dep + 1)

    chk_sb(Fraction(1, 10), b_small)
    assert sb_len == Fraction(1, 10), "Small-b length mismatch"

    # 2. (0, 1)-corner analytic region: s = a + (1 - b) = 1 - 2t in (0, s0_f = 1/10] (t >= 9/20, 0 leaves)
    s0_f = Fraction(1, 10)
    t_max_f = (Fraction(1, 1) - s0_f) / 2  # 9/20
    s0 = F2A(s0_f)
    # Convexity of B_s(x)^2 on (0, 1/20]: (B_s^2)''(x) = 2*V - 3*V' + V'' > 2*V(L(1/20)) - 6 > 0
    L_20 = (ARB_1 / (ARB_2 * F2A(s0_f / 2))).log()
    V_20 = ARB_1 + ARB_2 * L_20 - GAM_A * (ARB_1 + DEL_A * L_20).log()
    must_pos(ARB_2 * V_20 - arb(6), "(B_s^2)'' > 0 on (0, 1/20]")
    _, bp_9_11, _, _ = B_elem_left_derivs(iv(Fraction(9, 20), Fraction(11, 20)))
    must_pos(bp_9_11, "B_s' > 0 on [9/20, 11/20]")

    rhs_corner_slope = (B_elem_pt(s0_f / 2) ** 2) / s0
    _, bp_at_half, _, _ = B_elem_left_derivs(ARB_HALF)
    _, _, bpp_9_10, _ = B_elem_left_derivs(iv(Fraction(9, 20), Fraction(1, 2)))
    M2 = abs(bpp_9_10)
    must_pos(ARB_HALF - (bp_at_half * ARB_HALF) * s0 - (M2 / arb(8)) * (s0 * s0), "Corner lower > 0")
    c_lin = (ARB_1 - bp_at_half) * ARB_HALF
    c_quad = arb(1) / arb(4) + M2 / arb(8) - (bp_at_half * bp_at_half) / arb(4)
    must_pos(c_quad, "Corner c_quad > 0")
    must_lt(rhs_corner_slope, c_lin - c_quad * s0, "B_elem (0, 1)-corner slope")

    # 3. Near-diagonal strip in (m, t): full rectangle [3/20, 1/2] x [0, 1/20] (covers 0 < b - a <= 1/10)
    t_strip = Fraction(1, 20)
    gtt_leaves = 0
    gtt_area = Fraction(0, 1)

    def chk_gtt(ma: Fraction, mb: Fraction, ta: Fraction, tb: Fraction, dep=0):
        nonlocal gtt_leaves, gtt_area
        mm, tm = (ma + mb) / 2, (ta + tb) / 2
        hm, ht = F2A((mb - ma) / 2), F2A((tb - ta) / 2)
        mid = eval_Gtt_ad2(AD2(F2A(mm), ARB_1, ARB_0), AD2(F2A(tm), ARB_0, ARB_1))
        if mid.v > ARB_0:
            box = eval_Gtt_ad2(AD2(iv(ma, mb), ARB_1, ARB_0), AD2(iv(ta, tb), ARB_0, ARB_1))
            if taylor2_lb(mid, box, hm, ht) > ARB_0:
                gtt_leaves += 1
                gtt_area += (mb - ma) * (tb - ta)
                return
        if dep >= 16:
            raise AssertionError(f"G_tt failed on m=[{ma},{mb}], t=[{ta},{tb}]")
        if (mb - ma) >= (tb - ta):
            chk_gtt(ma, mm, ta, tb, dep + 1)
            chk_gtt(mm, mb, ta, tb, dep + 1)
        else:
            chk_gtt(ma, mb, ta, tm, dep + 1)
            chk_gtt(ma, mb, tm, tb, dep + 1)

    chk_gtt(b_small - t_strip, Fraction(1, 2), Fraction(0, 1), t_strip)
    assert gtt_area == (Fraction(1, 2) - (b_small - t_strip)) * t_strip, "G_tt area mismatch"

    # 4. Compact interior remainder in (a, b) via 3rd-order 9-point Bernstein QTM2
    #    on Region L (b <= 1/2: [0, 1/2] x [1/5, 1/2]) and Region R (b >= 1/2: [0, 1/2] x [1/2, 1])
    mt_leaves = 0
    rem_area_L = Fraction(0, 1)
    rem_area_R = Fraction(0, 1)

    def chk_ab_qtm2(a0: Fraction, a1: Fraction, b0: Fraction, b1: Fraction, br: bool, dep=0):
        nonlocal mt_leaves, rem_area_L, rem_area_R
        box_area = (a1 - a0) * (b1 - b0)

        def rec_area():
            nonlocal rem_area_L, rem_area_R
            if br:
                rem_area_R += box_area
            else:
                rem_area_L += box_area

        # Skip sub-boxes wholly outside 0 <= a < b <= 1 - a or wholly inside Regions 1, 2, 3:
        if a0 + b0 >= 1 or (b1 - a0) <= Fraction(1, 10) or b1 <= b_small or (a1 + (1 - b0)) <= s0_f:
            rec_area()
            return
        m_lo = (a0 + b0) / 2
        if m_lo <= Fraction(1, 2) and (
            B_elem_pt(m_lo) ** 2 - (F2A(b1 - a0) * ARB_HALF) ** 2 - ((B_elem_iv_max(a0, a1) + B_elem_iv_max(b0, b1)) * ARB_HALF) ** 2
        ) > ARB_0:
            mt_leaves += 1
            rec_area()
            return
        if a0 > 0 and b1 < 1 and (a1 + b1) <= 1:
            am, bm = F2A((a0 + a1) / 2), F2A((b0 + b1) / 2)
            ha, hb = F2A((a1 - a0) / 2), F2A((b1 - b0) / 2)
            G0, Ga, Gb, Gaa, Gab, Gbb, _, _, _, _ = G_jet3_ab(am, bm, br)
            if G0 > ARB_0:
                _, _, _, _, _, _, Gaaa, Gaab, Gabb, Gbbb = G_jet3_ab(iv(a0, a1), iv(b0, b1), br)
                q_lb = quad2d_bernstein9_lb(G0, Ga, Gb, Gaa, Gab, Gbb, ha, hb)
                rem3 = (arb(1) / arb(6)) * (
                    abs(Gaaa) * (ha**3)
                    + arb(3) * abs(Gaab) * (ha * ha * hb)
                    + arb(3) * abs(Gabb) * (ha * hb * hb)
                    + abs(Gbbb) * (hb**3)
                )
                if (q_lb - rem3) > ARB_0:
                    mt_leaves += 1
                    rec_area()
                    return
        if a0 == 0 and b1 < 1 and (a1 + b1) <= 1:
            bm = (b0 + b1) / 2
            hb = F2A((b1 - b0) / 2)
            pa_hi = B_elem_pt(a1)

            def ev_b(b_ad: AD1) -> AD1:
                Bm = B_l_ad1(b_ad * ARB_HALF)
                Bb = B_l_ad1(ARB_1 - b_ad) if br else B_l_ad1(b_ad)
                return Bm.pow_int(2) - (b_ad * ARB_HALF).pow_int(2) - ((pa_hi + Bb) * ARB_HALF).pow_int(2)

            mid_b = ev_b(AD1(F2A(bm), ARB_1, ARB_0))
            if mid_b.v > ARB_0 and taylor1_lb(mid_b, ev_b(AD1(iv(b0, b1), ARB_1, ARB_0)), hb) > ARB_0:
                mt_leaves += 1
                rec_area()
                return
        if dep >= 20:
            raise AssertionError(f"Part A QTM2 failed on a=[{a0},{a1}], b=[{b0},{b1}]")
        if (a1 - a0) >= (b1 - b0):
            am_f = (a0 + a1) / 2
            chk_ab_qtm2(a0, am_f, b0, b1, br, dep + 1)
            chk_ab_qtm2(am_f, a1, b0, b1, br, dep + 1)
        else:
            bm_f = (b0 + b1) / 2
            chk_ab_qtm2(a0, a1, b0, bm_f, br, dep + 1)
            chk_ab_qtm2(a0, a1, bm_f, b1, br, dep + 1)

    chk_ab_qtm2(Fraction(0, 1), Fraction(1, 2), b_small, Fraction(1, 2), False)
    chk_ab_qtm2(Fraction(0, 1), Fraction(1, 2), Fraction(1, 2), Fraction(1, 1), True)
    assert rem_area_L == Fraction(1, 2) * (Fraction(1, 2) - b_small), "Region L area mismatch"
    assert rem_area_R == Fraction(1, 2) * Fraction(1, 2), "Region R area mismatch"

    # 5. Auxiliary Lemma 1.2 bounds: B_elem(c)^2 <= c(1-c) and balanced linear kink on m in [0, 1/2]
    s0_k_f = Fraction(1, 100)
    s0_k = F2A(s0_k_f)
    rhs_k_slope = (B_elem_pt(s0_k_f / 2) ** 2) / s0_k
    must_lt(ARB_2 * rhs_k_slope, arb(199) / arb(200), "B_elem^2 <= c(1-c) on (0, 1/200]")
    _, bp_iv_nh, _, _ = B_elem_left_derivs(iv(Fraction(495, 1000), Fraction(1, 2)))
    bp_min_nh = arb(bp_iv_nh.lower())
    must_lt((arb(1) / arb(4) + (abs(bp_iv_nh) ** 2) / arb(4)) * s0_k, bp_min_nh * ARB_HALF, "B_elem^2 <= c(1-c) near 1/2")

    def chk_le_var(pa: Fraction, pb: Fraction, dep=0):
        cm = (pa + pb) / 2
        h = F2A((pb - pa) / 2)
        fn = lambda c: c * (ARB_1 - c) - B_elem_sq_ad1(c)
        mid = fn(AD1(F2A(cm), ARB_1, ARB_0))
        if mid.v > ARB_0 and taylor1_lb(mid, fn(AD1(iv(pa, pb), ARB_1, ARB_0)), h) > ARB_0:
            return
        if dep >= 12:
            raise AssertionError(f"B_elem^2 <= c(1-c) failed on [{pa}, {pb}]")
        chk_le_var(pa, cm, dep + 1)
        chk_le_var(cm, pb, dep + 1)

    chk_le_var(Fraction(1, 200), Fraction(495, 1000))

    must_pos(bp_min_nh, "B_elem' > 0 on [495/1000, 1/2]")
    must_lt(bp_min_nh * s0_k, ARB_1, "bp_min_nh * s0_k < 1")
    u_iv = iv(0, s0_k_f)
    d4_max = (arb(945) / arb(16)) * ((ARB_1 - u_iv) ** (arb(-11) / arb(2)) + (ARB_1 + u_iv) ** (arb(-11) / arb(2)))
    coef_u2 = arb(15) / arb(8) + (d4_max / arb(48)) * (s0_k * s0_k)
    must_lt(arb(1) / arb(5), ARB_2 * bp_min_nh - (bp_min_nh * bp_min_nh + coef_u2) * s0_k, "B_elem linear kink near m=0")

    def chk_partA_kink(ca: Fraction, cb: Fraction, dep=0):
        cm = (ca + cb) / 2
        h = F2A((cb - ca) / 2)
        fn = lambda c: (SQRT2 / arb(8)) * (ARB_1 - (arb(1) / arb(5)) * (ARB_1 - ARB_2 * c)) - ARB_2 * a2_of_c_ad1(c) * B_elem_sq_ad1(c)
        mid = fn(AD1(F2A(cm), ARB_1, ARB_0))
        if mid.v > ARB_0 and taylor1_lb(mid, fn(AD1(iv(ca, cb), ARB_1, ARB_0)), h) > ARB_0:
            return
        if dep >= 12:
            raise AssertionError(f"B_elem linear kink failed on [{ca}, {cb}]")
        chk_partA_kink(ca, cm, dep + 1)
        chk_partA_kink(cm, cb, dep + 1)

    chk_partA_kink(Fraction(1, 4), Fraction(495, 1000))
    tot_a = sb_leaves + gtt_leaves + mt_leaves
    ctx.prec = old_p
    print(
        f"  [PASS] Part A: B_elem(c) certified globally on [0, 1]^2 in {tot_a} 2-point leaves "
        f"(small-b={sb_leaves}, near-diag={gtt_leaves}, interior={mt_leaves}; vs 1,728 in v3) + "
        f"B_elem^2<=c(1-c) + kink in {time.time()-t0:.3f}s\n"
    )
    return tot_a


# ==============================================================================
# PART D: Zero-Cell Central Bias (0, 1/2] x [7/40, 1/2] (0-Leaf SOS, phi_rho, D5)
# ==============================================================================
def certify_stage_d1_single_rademacher_sos():
    s_f = Fraction(1, 3)
    c0_f, c2_f, c4_f, c6_f = Fraction(17, 50), Fraction(41, 50), Fraction(-13, 100), Fraction(1, 100)
    assert c0_f - s_f == Fraction(1, 150) > 0
    assert c2_f + c4_f * (s_f**2) > 0 and c6_f > 0

    for zv in range(-3, 4):
        z = Fraction(zv)
        lhs = 100 * (c0_f + c2_f * (z**2) + c4_f * (z**4) + c6_f * (z**6) - z)
        rhs = (
            (z**3 - Fraction(17, 2) * z + Fraction(23, 4)) ** 2
            + (2 * z**2 - Fraction(23, 8) * z) ** 2
            + Fraction(95, 64) * (z - Fraction(72, 95)) ** 2
            + Fraction(129, 1520)
        )
        assert lhs == rhs, f"SOS identity mismatch at z={zv}"

    B0_f = c0_f + c2_f + 3 * c4_f + 15 * c6_f
    B4_f = -2 * c4_f - 30 * c6_f
    B6_f = 16 * c6_f
    assert (B0_f, B4_f, B6_f) == (Fraction(23, 25), Fraction(-1, 25), Fraction(4, 25))
    print("  [PASS] Stage D1 (0 arb leaves): 1 single Rademacher SOS majorant P(z) >= max(|z|, 1/3) over QQ")
    return F2A(s_f), F2A(B0_f), F2A(B4_f), F2A(B6_f)


def certify_global_phi_rho_zero_leaf():
    """
    0-LEAF Exact Rational Bidegree-(9, 8) 2D Bernstein Proof of Lemma 4.1 across [0, 1/2] x [0, 1]:
        phi_rho(xi) >= rho * |D_2'(rho)| * xi - (3/10 + rho/2) * xi^2 - (3/10) * xi^6.
    Eliminates all 392 arb leaves from v3.md!
    """
    t0 = time.time()
    # 1. Verify exact upper bounds s_+(r) >= sqrt(1+r), s_-(r) >= sqrt(1-r) on [0, 1/2]:
    sp = [Fraction(1), Fraction(1, 2), Fraction(-1, 8), Fraction(1, 16)]
    sm = [Fraction(1), Fraction(-1, 2), Fraction(-1, 8), Fraction(-1, 16)]
    assert q1_sub(q1_mul(sp, sp), [Fraction(1), Fraction(1)]) == [
        Fraction(0), Fraction(0), Fraction(0), Fraction(0),
        Fraction(20, 256), Fraction(-4, 256), Fraction(1, 256),
    ]
    assert q1_sub(q1_mul(sm, sm), [Fraction(1), Fraction(-1)]) == [
        Fraction(0), Fraction(0), Fraction(0), Fraction(0),
        Fraction(20, 256), Fraction(4, 256), Fraction(1, 256),
    ]
    assert Fraction(1) - Fraction(1, 4) - Fraction(1, 32) - Fraction(1, 128) == Fraction(91, 128) > 0
    assert q1_scale(Fraction(1, 2), q1_add(sp, sm)) == [Fraction(1), Fraction(0), Fraction(-1, 8)]

    # 2. Verify exact lower bound sqrt(1 - x) >= R_5(x) >= 0 on [0, 1]:
    R5 = [
        Fraction(1), Fraction(-1, 2), Fraction(-1, 8), Fraction(-1, 16),
        Fraction(-5, 128), Fraction(-7, 256), Fraction(-63, 256),
    ]
    assert sum(R5) == 0 and all(c < 0 for c in R5[1:])
    Q5_expected = [
        Fraction(231, 512), Fraction(99, 512), Fraction(2079, 16384),
        Fraction(385, 4096), Fraction(4851, 65536), Fraction(3969, 65536),
    ]
    assert all(c > 0 for c in Q5_expected)
    rhs_r5 = q1_mul([Fraction(0)] * 6 + [Fraction(1)], q1_mul([Fraction(1), Fraction(-1)], Q5_expected))
    assert q1_sub([Fraction(1), Fraction(-1)], q1_mul(R5, R5)) == rhs_r5

    # 3. Verify Padé [1/1] lower bound sqrt(1 + t) >= (4 + 3t)/(4 + t) for t >= 0:
    assert q1_sub(
        q1_mul([Fraction(1), Fraction(1)], q1_pow([Fraction(4), Fraction(1)], 2)),
        q1_pow([Fraction(4), Fraction(3)], 2),
    ) == [Fraction(0), Fraction(0), Fraction(0), Fraction(1)]

    # 4. Build exact bidegree-(9, 8) rational polynomial P_phi(r, x) on [0, 1/2] x [0, 1]:
    sp_p = p2_y(sp)
    sm_p = p2_y(sm)
    avg_p = p2_y([Fraction(1), Fraction(0), Fraction(-1, 8)])
    G_neg = p2_x([Fraction(1, 8), Fraction(1, 16), Fraction(5, 128), Fraction(7, 256), Fraction(63, 256)])
    Target = p2_add(p2_y([Fraction(3, 10), Fraction(1, 2)]), p2_x([0, 0, 0, 0, Fraction(3, 10)]))

    x_p = p2_x([0, 1])
    op_r = p2_y([1, 1])
    om_r = p2_y([1, -1])
    om_r2 = p2_y([1, 0, -1])
    op_r2 = p2_mul(op_r, op_r)
    om_r_sq = p2_mul(om_r, om_r)

    Q1 = p2_add(
        p2_add(p2_scale(Fraction(16), op_r2), p2_scale(Fraction(12), p2_mul(om_r2, x_p))),
        p2_mul(om_r_sq, p2_mul(x_p, x_p)),
    )
    Q2 = p2_add(
        p2_add(p2_scale(Fraction(16), om_r_sq), p2_scale(Fraction(12), p2_mul(om_r2, x_p))),
        p2_mul(op_r2, p2_mul(x_p, x_p)),
    )
    Den = p2_scale(Fraction(4), p2_mul(om_r2, p2_mul(Q1, Q2)))
    T1 = p2_mul(p2_mul(avg_p, G_neg), Den)
    N2 = p2_add(p2_scale(Fraction(4), op_r), p2_mul(om_r, x_p))
    T2 = p2_mul(p2_mul(sp_p, p2_mul(om_r_sq, om_r)), p2_mul(N2, Q2))
    N3 = p2_add(p2_scale(Fraction(4), om_r), p2_mul(op_r, x_p))
    T3 = p2_mul(p2_mul(sm_p, p2_mul(op_r2, op_r)), p2_mul(N3, Q1))

    P_phi = p2_sub(p2_mul(Target, Den), p2_add(T1, p2_add(T2, T3)))
    assert (len(P_phi) - 1, len(P_phi[0]) - 1) == (9, 8)
    B_phi = to_bernstein_2d_0max(P_phi, Fraction(1, 2), Fraction(1, 1))
    flat_B = [B_phi[i][j] for i in range(10) for j in range(9)]
    assert len(flat_B) == 90 and all(c > 0 for c in flat_B), "P_phi Bernstein positivity failed"
    min_b = float(min(flat_B))
    print(
        f"  [PASS] Stage D3a (0 arb leaves, vs 392 in v3): Global phi_rho(xi) certified on [0, 1/2] x [0, 1] "
        f"via 90/90 positive bidegree-(9, 8) rational Bernstein coeffs (min = +{min_b:.4f}) in {time.time()-t0:.3f}s"
    )


def certify_stage_d3_analytic_strip(poly_tuple):
    old_p = ctx.prec
    ctx.prec = 96
    _, B0, B4, B6 = poly_tuple
    _, _, p3_r, _ = phi_derivs(F2A(Fraction(1, 20)))
    must_lt(p3_r / arb(24), F2A(Fraction(19, 50)) * (SQRT2 / arb(8)), "D3 Q_1(rho) Taylor")
    assert Fraction(19, 50) < Fraction(4, 5)

    _, _, p3_ms, _ = phi_derivs(F2A(Fraction(1, 100)))
    must_lt(p3_ms / ARB_2, (SQRT2 / arb(4)) * ARB_2, "D3 small-m b(m)^2")

    x0_f = Fraction(1, 100)
    L_x0 = (ARB_1 / (ARB_2 * F2A(x0_f))).log()
    V_x0 = ARB_1 + ARB_2 * L_x0 - GAM_A * (ARB_1 + DEL_A * L_x0).log()
    must_pos(V_x0 - arb(7), "D3 V(ln 50) > 7")
    C_lin_half = (B_elem_pt(x0_f) ** 2) / (ARB_2 * F2A(x0_f))
    must_lt(F2A(Fraction(1, 50)) + arb(4) * C_lin_half, ARB_HALF, "D3 Subcase B(i)")

    def chk_al_mid(aa: Fraction, ab: Fraction, dep=0):
        am = (aa + ab) / 2
        ha = F2A((ab - aa) / 2)
        fn = lambda a: arb(99) / arb(100) - (ARB_1 - a).pow_int(2) - arb(4) * B_l_ad1(a * ARB_HALF).pow_int(2)
        mid = fn(AD1(F2A(am), ARB_1, ARB_0))
        if mid.v > ARB_0 and taylor1_lb(mid, fn(AD1(iv(aa, ab), ARB_1, ARB_0)), ha) > ARB_0:
            return
        if dep >= 10:
            raise AssertionError(f"D3 mid alpha failed on [{aa},{ab}]")
        chk_al_mid(aa, am, dep + 1)
        chk_al_mid(am, ab, dep + 1)

    chk_al_mid(Fraction(1, 50), Fraction(9, 20))
    must_lt(arb(99) / arb(100), ARB_1 - F2A(Fraction(9, 10)) * (F2A(Fraction(1, 20)) ** 2), "D3 99/100")

    g2_0 = (F2A(Fraction(11, 20)) ** 2) / F2A(Fraction(9, 10))
    must_lt(B0 + (B4 + B6 * g2_0).max(ARB_0) * g2_0, F2A(Fraction(9, 10)).sqrt(), "D3 Subcase B(iii)")
    must_lt(F2A(Fraction(19, 50)), F2A(Fraction(9, 10)) - arb(32) * (F2A(Fraction(1, 20)) ** 2), "D3 Subcase B margin")

    assert Fraction(3, 10) + Fraction(1, 40) + Fraction(3, 10) == Fraction(5, 8)
    x_max = F2A(Fraction(3, 5)) * (F2A(Fraction(1, 20)) ** 2)
    fac = ((arb(10) / arb(3)) * x_max * (-x_max.log())).exp()
    must_lt(F2A(Fraction(5, 8)) * F2A(Fraction(3, 5)) * fac, ARB_HALF, "D3 Subcase C")
    ctx.prec = old_p
    print("  [PASS] Stage D3b (Analytic Strip): rho in (0, 1/20], m in [0, 1/2] certified")


def certify_stage_d4_zero_cell_ultra(poly_tuple):
    """
    Ultra-compressed ZERO-CELL cover of [1/20, 1/2] x [0, 1/2] x [0, 1] (incl. m = 0):
      1. 28 1D AD1 leaves certify d/dc [a_2(1-2c) B_elem(c)^2] > 0 across all c in [7/40, 1/2].
      2. 132 2D/1D leaves close all of [1/20, 1/2] x [0, 1/2] x [0, 1] (160 total vs 3,326 in v3!).
    """
    t0 = time.time()
    old_p = ctx.prec
    ctx.prec = 96

    mono_leaves = 0
    mono_len = Fraction(0, 1)

    def chk_mono(ca: Fraction, cb: Fraction, dep=0):
        nonlocal mono_leaves, mono_len
        cm = (ca + cb) / 2
        h = F2A((cb - ca) / 2)
        mid = a2_of_c_ad1(AD1(F2A(cm), ARB_1, ARB_0)) * B_elem_sq_ad1(AD1(F2A(cm), ARB_1, ARB_0))
        if mid.d > ARB_0:
            box = a2_of_c_ad1(AD1(iv(ca, cb), ARB_1, ARB_0)) * B_elem_sq_ad1(AD1(iv(ca, cb), ARB_1, ARB_0))
            if (mid.d - abs(box.dd) * h) > ARB_0:
                mono_leaves += 1
                mono_len += cb - ca
                return
        if dep >= 12:
            raise AssertionError(f"a2*B_elem^2 monotonicity failed on [{ca}, {cb}]")
        chk_mono(ca, cm, dep + 1)
        chk_mono(cm, cb, dep + 1)

    chk_mono(Fraction(7, 40), Fraction(1, 2))
    assert mono_len == Fraction(13, 40), "Monotonicity length mismatch"

    ctx.prec = 64
    B_elem_cache.clear()
    sR, B0, B4, B6 = poly_tuple
    c6 = F2A(Fraction(3, 10))
    counts = {"Belem": 0, "Rad_all": 0, "nd0_all": 0, "split_jensen": 0, "split_box": 0, "nd": 0}
    area_2d = Fraction(0, 1)

    def solve_alpha_rad_cutoff(w_crit: arb, ml: arb):
        sqW = w_crit.sqrt()
        rhs = sqW + ml * sR - B0
        if not (rhs > ARB_0):
            return None
        g2_max = (-B4 + (B4 * B4 + arb(4) * B6 * rhs).sqrt()) / (ARB_2 * B6)
        if g2_max > ARB_1:
            return Fraction(0, 1)
        al_lb_a = ARB_1 - (g2_max * w_crit).sqrt()
        al_hi_val = float(al_lb_a.upper())
        if al_hi_val <= 0.0:
            al_cut = Fraction(0, 1)
        elif al_hi_val >= 1.0:
            return None
        else:
            al_cut = Fraction(math.ceil(al_hi_val * 4096) + 1, 4096)
            if al_cut >= 1:
                return None
        af_hi = ARB_1 - F2A(al_cut)
        g2 = ((af_hi * af_hi) / w_crit).min(ARB_1)
        if (B0 + (B4 + B6 * g2).max(ARB_0) * g2 - ml * sR) < sqW:
            return al_cut
        return None

    def eval_split_jensen_ad1(al: AD1, w_crit: arb) -> AD1:
        return w_crit - (ARB_1 - al).pow_int(2) - arb(4) * B_l_ad1(al * ARB_HALF).pow_int(2)

    def cover_2d(rl_f: Fraction, rh_f: Fraction, ml_f: Fraction, mh_f: Fraction, dep=0):
        nonlocal area_2d
        box_a = (rh_f - rl_f) * (mh_f - ml_f)
        r_lo, r_hi = F2A(rl_f), F2A(rh_f)
        ml, mh = F2A(ml_f), F2A(mh_f)
        Q1_lb = (arb(3) * v_drop_arb(r_hi) - K_flow_arb(r_hi)) / (r_hi * r_hi)

        if ARB_2 * phi_derivs(ml)[0] * (B_elem_pt((Fraction(1, 1) - ml_f) / 2) ** 2) < Q1_lb:
            counts["Belem"] += 1
            area_2d += box_a
            return

        w_crit = Q1_lb / (ARB_HALF * phi_derivs(mh)[0])

        al_rad = solve_alpha_rad_cutoff(w_crit, ml)
        al_hi = Fraction(1, 1)
        if al_rad is not None:
            if al_rad <= ml_f:
                counts["Rad_all"] += 1
                area_2d += box_a
                return
            al_hi = al_rad

        slope_lo = r_lo * D2_prime_abs_arb(r_lo)
        c2_hi = F2A(Fraction(3, 10)) + ARB_HALF * r_hi

        def nd_pos_zero(ph: arb) -> bool:
            if ph <= ARB_0:
                return True
            e2 = ph ** ((ARB_1 - r_hi * r_hi) / (ARB_1 + r_hi * r_hi))
            e6 = ph ** ((arb(5) * (ARB_1 - r_hi * r_hi)) / (ARB_1 + arb(5) * r_hi * r_hi))
            return bool((slope_lo - c2_hi * e2 - c6 * e6) > ARB_0)

        pp_top = min(Fraction(1, 1), (al_hi + mh_f) / 2)
        if pp_top > 0 and nd_pos_zero(F2A(pp_top)):
            counts["nd0_all"] += 1
            area_2d += box_a
            return

        lo_p, hi_p = Fraction(0, 1), pp_top
        for _ in range(10):
            mid_p = (lo_p + hi_p) / 2
            if nd_pos_zero(F2A(mid_p)):
                lo_p = mid_p
            else:
                hi_p = mid_p
        al_lo = ml_f
        if lo_p > 0 and nd_pos_zero(F2A(lo_p)):
            al_nd0 = 2 * lo_p - mh_f
            if al_nd0 > al_lo:
                al_lo = al_nd0
                if al_lo >= al_hi:
                    counts["nd0_all"] += 1
                    area_2d += box_a
                    return

        def E_U2_ub(ph_f: Fraction) -> arb:
            if ph_f == 0:
                return ARB_0
            ph = F2A(ph_f)
            bb = ph ** (ARB_2 / (ARB_1 + r_hi * r_hi))
            if ph_f <= Fraction(1, 2):
                w1 = B_elem_pt(ph_f) ** 2
                pars = ph * ph + (r_hi**4) * ph * (ARB_1 - ph) + (r_hi * r_hi) * (ARB_1 - r_hi * r_hi) * w1
                return bb.min(pars)
            return bb

        def nd_lb(pl_f: Fraction, ph_f: Fraction) -> arb:
            if ph_f == 0:
                return ARB_0
            ph = F2A(ph_f)
            return slope_lo * F2A(pl_f) - c2_hi * E_U2_ub(ph_f) - c6 * (ph ** (arb(6) / (ARB_1 + arb(5) * r_hi * r_hi)))

        def try_alpha_1d(aa: Fraction, ab: Fraction, adep=0, log_list=None):
            if aa > 0 and ab <= Fraction(1, 1):
                am = (aa + ab) / 2
                ha = F2A((ab - aa) / 2)
                mid = eval_split_jensen_ad1(AD1(F2A(am), ARB_1, ARB_0), w_crit)
                if mid.v > ARB_0:
                    box = eval_split_jensen_ad1(AD1(iv(aa, ab), ARB_1, ARB_0), w_crit)
                    if taylor1_lb(mid, box, ha) > ARB_0:
                        log_list.append(("split_jensen", ab - aa))
                        return True
            af_hi = ARB_1 - F2A(aa)
            pp_l, pp_h = (aa + ml_f) / 2, min(Fraction(1, 1), (ab + mh_f) / 2)
            pm_l, pm_h = max(Fraction(0, 1), (aa - mh_f) / 2), max(Fraction(0, 1), (ab - ml_f) / 2)
            b_pp = ARB_0 if pp_h == 0 else B_elem_iv_max(pp_l, pp_h)
            b_pm = ARB_0 if pm_h == 0 else B_elem_iv_max(pm_l, pm_h)
            if (af_hi * af_hi + (b_pp + b_pm) ** 2) < w_crit:
                log_list.append(("split_box", ab - aa))
                return True
            lb_p = nd_lb(pp_l, pp_h)
            lb_m = ARB_0 if (pm_h == 0 or (pm_l == 0 and nd_pos_zero(F2A(pm_h)))) else nd_lb(pm_l, pm_h)
            if (lb_p + lb_m + (ARB_2 - D2_arb(ml))) > ARB_0:
                log_list.append(("nd", ab - aa))
                return True
            if adep >= 3:
                return False
            am = (aa + ab) / 2
            return try_alpha_1d(aa, am, adep + 1, log_list) and try_alpha_1d(am, ab, adep + 1, log_list)

        logs = []
        if try_alpha_1d(al_lo, al_hi, 0, logs):
            assert sum((ln for _, ln in logs), Fraction(0, 1)) == al_hi - al_lo, "D4 alpha length mismatch"
            for tag, _ in logs:
                counts[tag] += 1
            area_2d += box_a
            return

        if dep >= 18:
            raise AssertionError(f"Stage D4 failed on r=[{rl_f},{rh_f}], m=[{ml_f},{mh_f}]")
        if (rh_f - rl_f) >= (mh_f - ml_f):
            rm_f = (rl_f + rh_f) / 2
            cover_2d(rl_f, rm_f, ml_f, mh_f, dep + 1)
            cover_2d(rm_f, rh_f, ml_f, mh_f, dep + 1)
        else:
            mm_f = (ml_f + mh_f) / 2
            cover_2d(rl_f, rh_f, ml_f, mm_f, dep + 1)
            cover_2d(rl_f, rh_f, mm_f, mh_f, dep + 1)

    cover_2d(Fraction(1, 20), Fraction(1, 2), Fraction(0, 1), Fraction(1, 2))
    assert area_2d == Fraction(9, 20) * Fraction(1, 2), "Stage D4 2D area mismatch"
    tot = mono_leaves + sum(counts.values())
    ctx.prec = old_p
    print(
        f"  [PASS] Stage D4 (ZERO-CELL): [1/20, 1/2] x [0, 1/2] x [0, 1] certified in {tot} leaves "
        f"(mono={mono_leaves} + {counts}; vs 3,326 in v3) in {time.time()-t0:.3f}s"
    )
    return tot


# ==============================================================================
# Shared Exact Algebraic Radical Enclosures for Stage D5 & Stage E2 (0 arb leaves)
# ==============================================================================
_RADICAL_POLYS_CACHE = None


def _get_verified_radical_polys():
    global _RADICAL_POLYS_CACHE
    if _RADICAL_POLYS_CACHE is not None:
        return _RADICAL_POLYS_CACHE

    L34 = [Fraction(1), Fraction(3, 4), Fraction(-3, 32), Fraction(5, 128), Fraction(-45, 2048)]
    L12 = [Fraction(1), Fraction(1, 2), Fraction(-1, 8), Fraction(1, 16), Fraction(-5, 128)]
    U32 = [Fraction(1), Fraction(3, 2), Fraction(3, 8), Fraction(-1, 16), Fraction(3, 128)]

    # Verify 1 <= L34(u) <= (1+u)^(3/4), 1 <= L12(v) <= (1+v)^(1/2), (1+u)^(3/2) <= U32(u) on [0, 1] via 1D Bernstein:
    assert Fraction(3, 4) > Fraction(3, 32) and Fraction(5, 128) > Fraction(45, 2048)
    assert Fraction(1, 2) > Fraction(1, 8) and Fraction(1, 16) > Fraction(5, 128)
    d_l34 = q1_sub(q1_pow([Fraction(1), Fraction(1)], 3), q1_pow(L34, 4))
    assert all(c == 0 for c in d_l34[:5]) and all(c > 0 for c in bernstein_1d(d_l34[5:], Fraction(0), Fraction(1)))
    d_l12 = q1_sub([Fraction(1), Fraction(1)], q1_pow(L12, 2))
    assert all(c == 0 for c in d_l12[:5]) and all(c > 0 for c in bernstein_1d(d_l12[5:], Fraction(0), Fraction(1)))
    d_u32 = q1_sub(q1_pow(U32, 2), q1_pow([Fraction(1), Fraction(1)], 3))
    assert all(c == 0 for c in d_u32[:5]) and all(c > 0 for c in bernstein_1d(d_u32[5:], Fraction(0), Fraction(1)))

    y3 = p2_y([0, 0, 0, 1])
    y4 = p2_y([0, 0, 0, 0, 1])
    y6 = p2_y([0, 0, 0, 0, 0, 0, 1])
    x1 = p2_x([0, 1])
    x4 = p2_x([0, 0, 0, 0, 1])
    x6 = p2_x([0, 0, 0, 0, 0, 0, 1])
    x7 = p2_x([0, 0, 0, 0, 0, 0, 0, 1])
    x10 = p2_x([0] * 10 + [1])
    one2 = [[Fraction(1)]]

    op_y4 = p2_add(one2, y4)
    op_x4 = p2_add(one2, x4)
    op_x6 = p2_add(one2, x6)
    K_br = p2_add(
        p2_scale(Fraction(4), p2_mul(op_y4, p2_mul(x4, op_x6))),
        p2_scale(Fraction(3, 2), p2_mul(p2_sub(y4, x4), p2_sub(one2, x10))),
    )
    Alo_s = p2_mul(eval_q1_in_p2(L34, y4), eval_q1_in_p2(L12, y6))
    Alo_r = p2_mul(eval_q1_in_p2(L34, x4), eval_q1_in_p2(L12, x6))
    Asq_s = p2_mul(eval_q1_in_p2(U32, y4), p2_add(one2, y6))
    Asq_r = p2_mul(eval_q1_in_p2(U32, x4), op_x6)

    _RADICAL_POLYS_CACHE = (one2, y3, y4, y6, x1, x4, x6, x7, op_y4, op_x4, op_x6, K_br, Alo_s, Alo_r, Asq_s, Asq_r)
    return _RADICAL_POLYS_CACHE


def _build_G0_poly(gam_f: Fraction, lam_f: Fraction) -> list[list[Fraction]]:
    _, y3, _, y6, x1, _, _, x7, op_y4, _, op_x6, K_br, Alo_s, Alo_r, Asq_s, Asq_r = _get_verified_radical_polys()
    return p2_sub(
        p2_sub(
            p2_scale(gam_f, p2_mul(p2_mul(Alo_s, Alo_r), p2_mul(y3, K_br))),
            p2_scale(gam_f**2, p2_mul(Asq_s, p2_mul(x7, p2_mul(op_y4, op_x6)))),
        ),
        p2_scale(lam_f, p2_mul(Asq_r, p2_mul(x1, p2_mul(y6, p2_mul(op_y4, op_x6))))),
    )


def certify_stage_d5_zero_leaf_conv(m_hi_f: Fraction, gam_f: Fraction, lam_f: Fraction, label: str):
    """
    Stage D5:
      1. 0-LEAF 2D Convexity: exact integer 2D Bernstein on 3 boxes covering [3393/5000, 19/25] x [0, 1]
         (eliminating all 190 arb leaves & T_0 = 5 Reverse-Minkowski tail).
      2. 4-leaf 1D AD1 Energy check (+ 1-point endpoint check at c = 1/4 from Stage D4 monotonicity).
    """
    t0 = time.time()
    old_p = ctx.prec
    ctx.prec = 96
    assert m_hi_f == Fraction(13, 20) and Fraction(2, 1) < lam_f <= Fraction(4, 1)

    y_lo, y_hi = Fraction(3393, 5000), Fraction(19, 25)
    assert y_lo**4 < (1 - m_hi_f) / (1 + m_hi_f) and y_hi**4 > Fraction(1, 3)

    G_D5 = _build_G0_poly(gam_f, lam_f)
    M_D5, _ = p2_to_int_matrix(G_D5)
    x_splits = [Fraction(0, 1), Fraction(1, 2), Fraction(3, 4), Fraction(1, 1)]
    for i in range(len(x_splits) - 1):
        assert int_bernstein_2d_pos(M_D5, y_lo, y_hi, x_splits[i], x_splits[i + 1]), f"D5 box {i} failed"

    gam, lam = F2A(gam_f), F2A(lam_f)
    Q_lam_half = (lam * v_drop_arb(ARB_HALF) - K_flow_arb(ARB_HALF)) / (ARB_HALF * ARB_HALF)
    must_pos(Q_lam_half - ARB_2 * (gam * gam) * phi_derivs(ARB_HALF)[0] * (B_elem_pt(Fraction(1, 4)) ** 2), "D5 c=1/4 endpoint")

    en_leaves = 0
    en_len = Fraction(0, 1)

    def eval_d5_en(c: AD1) -> AD1:
        return Q_lam_half - ARB_2 * (gam * gam) * a2_of_c_ad1(c) * B_elem_sq_ad1(c)

    def chk_d5_en(ca: Fraction, cb: Fraction, dep=0):
        nonlocal en_leaves, en_len
        cm = (ca + cb) / 2
        h = F2A((cb - ca) / 2)
        mid = eval_d5_en(AD1(F2A(cm), ARB_1, ARB_0))
        if mid.v > ARB_0 and taylor1_lb(mid, eval_d5_en(AD1(iv(ca, cb), ARB_1, ARB_0)), h) > ARB_0:
            en_leaves += 1
            en_len += cb - ca
            return
        if dep >= 10:
            raise AssertionError("Stage D5 1D energy failed")
        chk_d5_en(ca, cm, dep + 1)
        chk_d5_en(cm, cb, dep + 1)

    c_lo_f = (Fraction(1, 1) - m_hi_f) / 2
    chk_d5_en(c_lo_f, Fraction(1, 4))
    assert en_len == Fraction(1, 4) - c_lo_f
    ctx.prec = old_p
    print(
        f"  [PASS] Stage D5 ({label}): 0 arb convexity leaves (3 exact int-Bernstein boxes, vs 190 in v3) + "
        f"{en_leaves} 1D AD1 energy leaves (vs 64 in v3) in {time.time()-t0:.3f}s"
    )
    return 0, en_leaves


# ==============================================================================
# PART E2: 0-Leaf Integer-Bernstein Convexity + 20-Leaf AD1 Bottom Strip
# ==============================================================================
def certify_stage_e2_zero_leaf_conv(gam_f: Fraction, lam_f: Fraction, A_f: Fraction, rho_bot_f: Fraction, label: str):
    """
    Stage E2 on (0, 7/25] x [23/500, 1/4] (m in [1/2, 227/250]):
      1. 0-LEAF 2D Convexity: 1 + 8 = 9 exact integer 2D Bernstein boxes covering [2343/5000, 19/25] x [0, 1]
         (eliminating all 885 2D arb leaves & T_0 = 5 Reverse-Minkowski tail).
      2. 20-leaf 1D AD1 Energy check (vs 245 leaves in v3).
    """
    t0 = time.time()
    old_p = ctx.prec
    ctx.prec = 96
    m_hi_f = Fraction(227, 250)
    assert Fraction(2, 1) < lam_f <= Fraction(4, 1)
    assert 3 * (rho_bot_f**2) < 1 and 135 * (rho_bot_f**4) < 3

    y_lo, y_split, y_hi = Fraction(2343, 5000), Fraction(3, 4), Fraction(19, 25)
    assert y_lo**4 < (1 - m_hi_f) / (1 + m_hi_f)
    assert y_split**4 < Fraction(1, 3) < y_hi**4

    one2, _, y4, y6, _, x4, _, x7, op_y4, op_x4, op_x6, _, _, _, _, _ = _get_verified_radical_polys()
    G0_E2 = _build_G0_poly(gam_f, lam_f)
    M_E2_top, _ = p2_to_int_matrix(G0_E2)
    assert int_bernstein_2d_pos(M_E2_top, y_split, y_hi, Fraction(0, 1), Fraction(1, 1)), "E2 top box failed"

    den_c4 = p2_mul(y6, p2_mul(p2_mul(op_x4, op_x4), op_y4))
    one_m_3y4_3 = p2_mul(
        p2_sub(one2, p2_scale(Fraction(3), y4)),
        p2_mul(p2_sub(one2, p2_scale(Fraction(3), y4)), p2_sub(one2, p2_scale(Fraction(3), y4))),
    )
    y4_m_x4 = p2_sub(y4, x4)
    c4_num = p2_scale(12 * A_f, p2_mul(x7, p2_mul(op_x6, p2_mul(one_m_3y4_3, p2_mul(y4_m_x4, y4_m_x4)))))
    G_E2_main = p2_add(p2_mul(G0_E2, den_c4), c4_num)
    M_E2_main, _ = p2_to_int_matrix(G_E2_main)

    boxes_main = []
    area_main = Fraction(0, 1)

    def cert_int_box(ya: Fraction, yb: Fraction, xa: Fraction, xb: Fraction, dep=0):
        nonlocal area_main
        if int_bernstein_2d_pos(M_E2_main, ya, yb, xa, xb):
            boxes_main.append((ya, yb, xa, xb))
            area_main += (yb - ya) * (xb - xa)
            return
        if dep >= 8:
            raise AssertionError(f"E2 int-Bernstein failed on y=[{ya},{yb}], x=[{xa},{xb}]")
        if (xb - xa) >= (yb - ya) * 2:
            xm = (xa + xb) / 2
            cert_int_box(ya, yb, xa, xm, dep + 1)
            cert_int_box(ya, yb, xm, xb, dep + 1)
        else:
            ym = (ya + yb) / 2
            cert_int_box(ya, ym, xa, xb, dep + 1)
            cert_int_box(ym, yb, xa, xb, dep + 1)

    cert_int_box(y_lo, y_split, Fraction(0, 1), Fraction(1, 1))
    assert area_main == (y_split - y_lo) * Fraction(1, 1), "E2 main area mismatch"

    gam, lam, A = F2A(gam_f), F2A(lam_f), F2A(A_f)
    rb = F2A(rho_bot_f)
    r2 = rb * rb
    r4 = r2 * r2
    Q_lam_top = (lam * v_drop_arb(rb) - K_flow_arb(rb)) / r2

    def eval_e2_en(c: AD1) -> AD1:
        u = ARB_1 / (arb(4) * c) - ARB_1
        c4 = A * u.pow_int(3)
        w1 = B_elem_sq_ad1(c)
        vt = c * (ARB_1 - c)
        n2 = (arb(3) - arb(27) * r4) * w1 + (arb(9) / arb(2)) * r2 * vt + (arb(27) / arb(2)) * r4 * c
        return Q_lam_top - ARB_2 * (gam * gam) * a2_of_c_ad1(c) * w1 - arb(16) * c4 * r2 * n2.pow_int(2)

    en_leaves = 0
    en_len = Fraction(0, 1)

    def chk_e2_en(ca: Fraction, cb: Fraction, dep=0):
        nonlocal en_leaves, en_len
        cm = (ca + cb) / 2
        h = F2A((cb - ca) / 2)
        mid = eval_e2_en(AD1(F2A(cm), ARB_1, ARB_0))
        if mid.v > ARB_0 and taylor1_lb(mid, eval_e2_en(AD1(iv(ca, cb), ARB_1, ARB_0)), h) > ARB_0:
            en_leaves += 1
            en_len += cb - ca
            return
        if dep >= 12:
            raise AssertionError(f"E2 1D energy failed on [{ca}, {cb}]")
        chk_e2_en(ca, cm, dep + 1)
        chk_e2_en(cm, cb, dep + 1)

    chk_e2_en(Fraction(23, 500), Fraction(1, 4))
    assert en_len == Fraction(1, 4) - Fraction(23, 500)
    ctx.prec = old_p
    print(
        f"  [PASS] {label}: 0 arb convexity leaves (1+{len(boxes_main)}={1+len(boxes_main)} exact int-Bernstein boxes, vs 885 in v3) + "
        f"{en_leaves} 1D AD1 energy leaves (vs 245 in v3) in {time.time()-t0:.3f}s"
    )
    return 0, en_leaves


def main():
    t_all = time.time()
    print("=" * 84)
    print("WAVE 3 CONSOLIDATED CENTRAL BIAS, B_ELEM & BOTTOM STRIP CERTIFIER (`v4`)")
    print("=" * 84)
    audit_elementary_ast()
    self_audit_derivatives_128bit()
    print()
    n_a = certify_part_A()
    poly_tuple = certify_stage_d1_single_rademacher_sos()
    certify_global_phi_rho_zero_leaf()
    certify_stage_d3_analytic_strip(poly_tuple)
    n_d4 = certify_stage_d4_zero_cell_ultra(poly_tuple)
    _, n_d5_en = certify_stage_d5_zero_leaf_conv(Fraction(13, 20), Fraction(103, 100), Fraction(76, 25), "c_1=7/40 (m_1=13/20)")
    _, n_e2_en = certify_stage_e2_zero_leaf_conv(Fraction(51, 50), Fraction(147, 50), Fraction(1, 14), Fraction(7, 25), "Stage E2 (rho_bot=7/25)")
    tot = n_a + n_d4 + n_d5_en + n_e2_en
    print(f"\nALL PARTS PASSED IN {time.time()-t_all:.2f}s — TOTAL ARB SUBDIVISION LEAVES = {tot} (vs 6,830 in v3)!")


if __name__ == "__main__":
    main()
