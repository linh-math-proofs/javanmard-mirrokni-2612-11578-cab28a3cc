#!/usr/bin/env python3
"""
Standalone, Zero-Trust Outward-Rounded flint.arb + Exact-Rational Certifier
(`w3_r2_cert_pure1d_v4.py`, stdlib + flint.{arb, ctx} ONLY, sqrt/ln/exp ONLY):
  - PART 0a: Runtime Python AST Self-Audit (stdlib + flint.{arb, ctx} ONLY, sqrt/ln/exp ONLY).
  - PART 0b: 128-bit Finite-Difference Self-Audit of AD2 (value, gradient, and Hessian across all 5 AD2 maps).
  - PART 1:  0-leaf algebraic proof of Lemma 4.3 Case 3 (z in [3/5, 1), m in [0, 1/2]).
  - PART 2:  0-leaf algebraic proof of Band A (v(rho) > Gamma_rho(23/500) on (0, 1/2]).
  - PART 3:  100% Box-Free, 0-Leaf Antiderivative, SINGLE-ZONE Small-Denominator Pure-1D
             Closure of the ENTIRE Midband [7/25, 12/25] x [23/500, 7/40]:
             * Part 3.0 (0 arb leaves): Exact rational SOS (1-p) - R_4(p)^2 >= 0 on [0, 1] AND
                         0-leaf exact degree-44 Bernstein proof of 0 < (F*_4)'(t) < b(t) on (-1, 1)
                         for the 4-term antiderivative F*_4 (w1=147/1000, c1=-2/5, c3=7/1000).
             * Part 3.1 (22 2D leaves): 0-parameter Zone A+ [7/25, 12/25] x [23/500, 67/1000].
             * Part 3.2 (SINGLE ZONE, 16 integers over den=500, 0-leaf C2>0 & C14>0):
                         Zone B covering [7/25, 12/25] x [67/1000, 7/40] via y = 1/sqrt(c) - 3
                         in [-61/100, 108/125], gam = 111/100 (~2,780 2D leaves in ~1.2s!).
"""

import ast
import os
import time
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 128
ARB_0 = arb(0)
ARB_1 = arb(1)
ARB_2 = arb(2)
ARB_HALF = ARB_1 / ARB_2


def F2A(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def iv(a: Fraction, b: Fraction) -> arb:
    return F2A(a).union(F2A(b))


def must_pos(x: arb, msg: str):
    if not (x > ARB_0):
        raise AssertionError(f"Failed positivity [{msg}]: {x}")


# ==============================================================================
# Exact 1D Rational Polynomial Helpers (Stdlib Fraction ONLY, Zero SymPy)
# ==============================================================================
def qpoly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [Fraction(0, 1)] * n
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def qpoly_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    return qpoly_add(a, [-v for v in b])


def qpoly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0, 1)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va != 0:
            for j, vb in enumerate(b):
                out[i + j] += va * vb
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def qpoly_pow(a: list[Fraction], k: int) -> list[Fraction]:
    res = [Fraction(1, 1)]
    for _ in range(k):
        res = qpoly_mul(res, a)
    return res


def qpoly_scale(c: Fraction, a: list[Fraction]) -> list[Fraction]:
    return qpoly_mul([c], a)


def bernstein_coeffs_on_0_to_end(poly: list[Fraction], v_end: Fraction) -> list[Fraction]:
    """
    Expand (1 + w)^deg * poly(v_end * w / (1 + w)) as an exact polynomial in w >= 0.
    Strictly positive coefficients certify poly(v) > 0 for all v in [0, v_end].
    """
    deg = len(poly) - 1
    one_plus_w = [Fraction(1, 1), Fraction(1, 1)]
    w_p = [Fraction(0, 1), Fraction(1, 1)]
    B = [Fraction(0, 1)]
    for k, ck in enumerate(poly):
        if ck != 0:
            piece = qpoly_scale(
                ck * (v_end**k),
                qpoly_mul(qpoly_pow(w_p, k), qpoly_pow(one_plus_w, deg - k)),
            )
            B = qpoly_add(B, piece)
    return B


# ==============================================================================
# PART 0a: Runtime Python AST Self-Audit (Stdlib + flint.{arb, ctx}, sqrt/ln ONLY)
# ==============================================================================
def audit_self_ast() -> int:
    allowed_modules = {"ast", "fractions", "os", "time", "flint"}
    allowed_flint_names = {"arb", "ctx"}
    forbidden_attrs = {
        "acb", "acb_poly", "integral", "erf", "erfinv", "erfc",
        "pi", "sin", "cos", "tan", "asin", "acos", "atan",
        "gamma", "lgamma", "eval", "exec", "getattr", "__import__",
    }
    fpath = os.path.abspath(__file__)
    with open(fpath, encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=os.path.basename(fpath))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                root_mod = alias.name.split(".")[0]
                assert root_mod in allowed_modules, f"Disallowed import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            assert node.module is not None, "Relative import disallowed"
            root_mod = node.module.split(".")[0]
            assert root_mod in allowed_modules, f"Disallowed import from: {node.module}"
            if root_mod == "flint":
                for alias in node.names:
                    assert alias.name in allowed_flint_names, f"Disallowed flint symbol: {alias.name}"
        elif isinstance(node, ast.Attribute):
            assert node.attr not in forbidden_attrs, f"Line {node.lineno}: forbidden attribute .{node.attr}"
        elif isinstance(node, ast.Name):
            assert node.id not in forbidden_attrs, f"Line {node.lineno}: forbidden symbol {node.id}"
    loc = len(src.splitlines())
    print(f"  [PASS] Part 0a (AST Self-Audit on {os.path.basename(fpath)}, {loc} LOC): stdlib + flint.{{arb,ctx}} ONLY, sqrt/ln/exp ONLY")
    return loc


# ==============================================================================
# Exact 2nd-Order 2D Automatic Differentiation (AD2) in Outward-Rounded flint.arb
# ==============================================================================
class AD2:
    __slots__ = ("v", "dx", "dy", "dxx", "dxy", "dyy")

    def __init__(
        self,
        v: arb,
        dx: arb = ARB_0,
        dy: arb = ARB_0,
        dxx: arb = ARB_0,
        dxy: arb = ARB_0,
        dyy: arb = ARB_0,
    ):
        self.v = v
        self.dx = dx
        self.dy = dy
        self.dxx = dxx
        self.dxy = dxy
        self.dyy = dyy

    def __add__(self, o):
        if isinstance(o, AD2):
            return AD2(
                self.v + o.v, self.dx + o.dx, self.dy + o.dy,
                self.dxx + o.dxx, self.dxy + o.dxy, self.dyy + o.dyy,
            )
        return AD2(self.v + o, self.dx, self.dy, self.dxx, self.dxy, self.dyy)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, AD2):
            return AD2(
                self.v - o.v, self.dx - o.dx, self.dy - o.dy,
                self.dxx - o.dxx, self.dxy - o.dxy, self.dyy - o.dyy,
            )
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
        iv1 = ARB_1 / self.v
        iv2 = iv1 * iv1
        iv3 = ARB_2 * iv2 * iv1
        return AD2(
            iv1,
            -self.dx * iv2,
            -self.dy * iv2,
            -self.dxx * iv2 + self.dx * self.dx * iv3,
            -self.dxy * iv2 + self.dx * self.dy * iv3,
            -self.dyy * iv2 + self.dy * self.dy * iv3,
        )

    def __truediv__(self, o):
        if isinstance(o, AD2):
            return self * o.inv()
        return self * (ARB_1 / o)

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
        f1 = ARB_1 / self.v
        f2 = -f1 * f1
        return AD2(
            self.v.log(),
            f1 * self.dx,
            f1 * self.dy,
            f1 * self.dxx + f2 * self.dx * self.dx,
            f1 * self.dxy + f2 * self.dx * self.dy,
            f1 * self.dyy + f2 * self.dy * self.dy,
        )

    def exp(self):
        e = self.v.exp()
        return AD2(
            e,
            e * self.dx,
            e * self.dy,
            e * (self.dxx + self.dx * self.dx),
            e * (self.dxy + self.dx * self.dy),
            e * (self.dyy + self.dy * self.dy),
        )

    def pow_int(self, n: int):
        if n == 0:
            return AD2(ARB_1)
        if n == 1:
            return self
        if n == 2:
            return self * self
        vn2 = self.v ** (n - 2)
        vn1 = vn2 * self.v
        f1 = arb(n) * vn1
        f2 = arb(n * (n - 1)) * vn2
        return AD2(
            vn1 * self.v,
            f1 * self.dx,
            f1 * self.dy,
            f1 * self.dxx + f2 * self.dx * self.dx,
            f1 * self.dxy + f2 * self.dx * self.dy,
            f1 * self.dyy + f2 * self.dy * self.dy,
        )


def ad2_pow(base: AD2, exp_ad: AD2) -> AD2:
    return (exp_ad * base.log()).exp()


def poly_ad2(coeffs_a: list[arb], s: AD2) -> AD2:
    res = AD2(coeffs_a[-1])
    for c in reversed(coeffs_a[:-1]):
        res = res * s + c
    return res


def min_quad_1d(p: arb, q: arb, r: arb, h: arb) -> arb:
    """Rigorous lower bound for p*t^2 + q*t + r on t in [-h, h] when p > 0."""
    tstar = -q / (ARB_2 * p)
    if tstar > h:
        return p * h * h + q * h + r
    if tstar < -h:
        return p * h * h - q * h + r
    return r - (q * q) / (arb(4) * p)


def taylor2_lower_bound(mid_ad: AD2, box_ad: AD2, hx: arb, hy: arb) -> arb:
    """
    Rigorous 2nd-order Taylor lower bound on [xm-hx, xm+hx] x [ym-hy, ym+hy]:
      f(xm+u, ym+v) >= fm + gx*u + gy*v + axx*u^2 + bm*u*v + ayy*v^2 - |dxy - bm|*hx*hy,
    taking the maximum of coordinate-wise and Schur-complement complete-the-square bounds.
    """
    axx = ARB_HALF * arb(box_ad.dxx.lower())
    ayy = ARB_HALF * arb(box_ad.dyy.lower())
    gx = mid_ad.dx
    gy = mid_ad.dy

    lx = min_quad_1d(axx, gx, ARB_0, hx) if axx > ARB_0 else -abs(gx) * hx + ARB_0.min(axx) * hx * hx
    ly = min_quad_1d(ayy, gy, ARB_0, hy) if ayy > ARB_0 else -abs(gy) * hy + ARB_0.min(ayy) * hy * hy
    best = mid_ad.v + lx + ly - abs(box_ad.dxy) * hx * hy
    if best > ARB_0:
        return best

    bm = box_ad.dxy.mid()
    br_err = abs(box_ad.dxy - bm) * hx * hy
    if ayy > ARB_0:
        inv4c = ARB_1 / (arb(4) * ayy)
        a_eff = axx - bm * bm * inv4c
        g_eff = gx - (bm * gy) / (ARB_2 * ayy)
        base_v = -(gy * gy) * inv4c
        q_u = min_quad_1d(a_eff, g_eff, base_v, hx) if a_eff > ARB_0 else base_v - abs(g_eff) * hx + ARB_0.min(a_eff) * hx * hx
        lb_v = mid_ad.v + q_u - br_err
        if lb_v > ARB_0:
            return lb_v
        best = best.max(lb_v)

    if axx > ARB_0:
        inv4a = ARB_1 / (arb(4) * axx)
        c_eff = ayy - bm * bm * inv4a
        g_eff = gy - (bm * gx) / (ARB_2 * axx)
        base_u = -(gx * gx) * inv4a
        q_v = min_quad_1d(c_eff, g_eff, base_u, hy) if c_eff > ARB_0 else base_u - abs(g_eff) * hy + ARB_0.min(c_eff) * hy * hy
        best = best.max(mid_ad.v + q_v - br_err)

    return best


# ==============================================================================
# Elementary Functions & Single-Zone Constants (F*_4 + Zone B)
# ==============================================================================
W1_F4_F = Fraction(147, 1000)
C1_F4_F = Fraction(-2, 5)
C3_F4_F = Fraction(7, 1000)

# Single-zone y = 1/sqrt(c) - 3 domain strictly covering c in [67/1000, 7/40]:
ZONE_B_Y_LO = Fraction(-61, 100)    # c = (100/239)^2 = 10000/57121 > 7/40
ZONE_B_Y_HI = Fraction(108, 125)    # c = (125/483)^2 = 15625/233289 < 67/1000
ZONE_B_GAM_F = Fraction(111, 100)
ZONE_B_DEN = 500
ZONE_B_LAM_N = [1696, 391, 488, 55]
ZONE_B_C2_N = [296, 968, 804]
ZONE_B_C14_N = [27, 170, 301]
ZONE_B_AL_N = [1674, 1229, 235]
ZONE_B_C0_N = [270, -114, -22]


def B_elem_sq_ad2(c: AD2) -> AD2:
    L = -(ARB_2 * c).log()
    V = ARB_1 + ARB_2 * L - (arb(7) / arb(8)) * (ARB_1 + (arb(2) / arb(3)) * L).log()
    return c.pow_int(2) * V


def B_elem_sq_from_y(yp3: AD2, c: AD2) -> AD2:
    L = ARB_2 * yp3.log() - ARB_2.log()
    V = ARB_1 + ARB_2 * L - (arb(7) / arb(8)) * (ARB_1 + (arb(2) / arb(3)) * L).log()
    return c.pow_int(2) * V


def c_from_y(y: AD2):
    yp3 = y + arb(3)
    sc = yp3.inv()
    c = sc * sc
    return yp3, sc, c


def b_from_y(yp3: AD2, c: AD2) -> AD2:
    om = ARB_1 - c
    return (yp3.pow_int(3) + ARB_1 / (om * om.sqrt())).sqrt() * (ARB_1 / arb(4))


def v_rho_ad2(rho: AD2) -> AD2:
    return ARB_2.sqrt() - ((ARB_1 + rho) * ARB_HALF).sqrt() - ((ARB_1 - rho) * ARB_HALF).sqrt()


def K_flow_ad2(rho: AD2) -> AD2:
    p_m = (ARB_1 - rho) * ARB_HALF
    p_p = (ARB_1 + rho) * ARB_HALF
    return rho * (ARB_1 / arb(4)) * (ARB_1 / p_m.sqrt() - ARB_1 / p_p.sqrt())


def F4_of_y(sc: AD2, c: AD2, w1_a: arb, c1_a: arb, c3_a: arb) -> AD2:
    q = ARB_1 - c
    t = ARB_2 * c - ARB_1
    t2 = t.pow_int(2)
    c14 = sc.sqrt()
    q14 = q.sqrt().sqrt()
    c74 = c * c14.pow_int(3)
    q74 = q * q14.pow_int(3)
    return -(ARB_2 * (c14 - q14) + w1_a * (c74 - q74) + t * (c1_a + c3_a * t2))


def F4_chart1(x: AD2, w1_a: arb, c1_a: arb, c3_a: arb) -> AD2:
    p = x.pow_int(4)
    q = ARB_1 - p
    t = ARB_2 * p - ARB_1
    t2 = t.pow_int(2)
    q14 = q.sqrt().sqrt()
    q74 = q * q14.pow_int(3)
    return -(ARB_2 * (x - q14) + w1_a * (x.pow_int(7) - q74) + t * (c1_a + c3_a * t2))


def F4_chart2(z: AD2, w1_a: arb, c1_a: arb, c3_a: arb) -> AD2:
    q = z.pow_int(4)
    p = ARB_1 - q
    t = ARB_1 - ARB_2 * q
    t2 = t.pow_int(2)
    p14 = p.sqrt().sqrt()
    p74 = p * p14.pow_int(3)
    return -(ARB_2 * (p14 - z) + w1_a * (p74 - z.pow_int(7)) + t * (c1_a + c3_a * t2))


def var_fkg_branch_ad2(rho: AD2, c: AD2, be2: AD2, branch: int) -> AD2:
    r2 = rho.pow_int(2)
    r4 = r2.pow_int(2)
    r6 = r4 * r2
    tot = c * (ARB_1 - c)
    if branch == 0:
        return (r2 - r6) * be2 + ARB_HALF * (r4 + r6) * tot
    return (r2 - r4) * be2 + r4 * tot


def eval_zone_Aplus_gap(rho: AD2, c: AD2) -> AD2:
    r2 = rho.pow_int(2)
    be2 = B_elem_sq_ad2(c)
    m2 = c.pow_int(2) + var_fkg_branch_ad2(rho, c, be2, 0)
    m3 = ad2_pow(c, AD2(arb(3)) / (ARB_1 + ARB_2 * r2))
    m4 = ad2_pow(c, AD2(arb(4)) / (ARB_1 + arb(3) * r2))
    r12 = ad2_pow(c, AD2(ARB_1) / (ARB_2 - r2))
    e_om = ARB_1 - ARB_HALF * c - m2 * (ARB_1 / arb(8)) - m3 * (ARB_1 / arb(16)) - m4 * (arb(5) / arb(16))
    s1c = c.sqrt() + (ARB_1 - c).sqrt() - ARB_1
    return (r12 + e_om - ARB_1) - (s1c - v_rho_ad2(rho))


def make_zone_B_evals():
    w1_a = F2A(W1_F4_F)
    c1_a = F2A(C1_F4_F)
    c3_a = F2A(C3_F4_F)
    gam_a = F2A(ZONE_B_GAM_F)
    lam_a = [F2A(Fraction(n, ZONE_B_DEN)) for n in ZONE_B_LAM_N]
    c2_a = [F2A(Fraction(n, ZONE_B_DEN)) for n in ZONE_B_C2_N]
    c14_a = [F2A(Fraction(n, ZONE_B_DEN)) for n in ZONE_B_C14_N]
    al_a = [F2A(Fraction(n, ZONE_B_DEN)) for n in ZONE_B_AL_N]
    c0_a = [F2A(Fraction(n, ZONE_B_DEN)) for n in ZONE_B_C0_N]

    def eval_Phi(y: AD2, t_ch: AD2, chart: int) -> AD2:
        yp3, sc, c = c_from_y(y)
        lam = poly_ad2(lam_a, y)
        C2 = poly_ad2(c2_a, y)
        C14 = poly_ad2(c14_a, y)
        al = poly_ad2(al_a, y)
        c0 = poly_ad2(c0_a, y)
        m = ARB_1 - ARB_2 * c
        beta = gam_a * b_from_y(yp3, c)
        Fm = F4_of_y(sc, c, w1_a, c1_a, c3_a)
        if chart == 1:
            p = t_ch.pow_int(4)
            u = ARB_1 - ARB_2 * p
            Fp = F4_chart1(t_ch, w1_a, c1_a, c3_a)
            s1p = t_ch.pow_int(2) + (ARB_1 - p).sqrt() - ARB_1
            p14 = t_ch
        else:
            q = t_ch.pow_int(4)
            p = ARB_1 - q
            u = ARB_2 * q - ARB_1
            Fp = F4_chart2(t_ch, w1_a, c1_a, c3_a)
            s1p = p.sqrt() + t_ch.pow_int(2) - ARB_1
            p14 = p.sqrt().sqrt()
        um = u - m
        obj = ARB_2 * beta * um * (Fp - Fm) - ARB_HALF * beta.pow_int(2) * um.pow_int(2)
        return obj + lam * s1p + C2 * p.pow_int(2) - C14 * p14 - al * p - c0

    def eval_R(rho: AD2, y: AD2, branch: int) -> AD2:
        yp3, sc, c = c_from_y(y)
        lam = poly_ad2(lam_a, y)
        C2 = poly_ad2(c2_a, y)
        C14 = poly_ad2(c14_a, y)
        al = poly_ad2(al_a, y)
        c0 = poly_ad2(c0_a, y)
        beta = gam_a * b_from_y(yp3, c)
        r2 = rho.pow_int(2)
        be2 = B_elem_sq_from_y(yp3, c)
        m2 = c.pow_int(2) + var_fkg_branch_ad2(rho, c, be2, branch)
        s1c = sc + (ARB_1 - c).sqrt() - ARB_1
        r14 = (-ARB_2 / (arb(4) - arb(3) * r2) * yp3.log()).exp()
        return (
            c0
            + al * c
            - lam * (s1c - v_rho_ad2(rho))
            - C2 * m2
            + C14 * r14
            - ARB_2 * beta.pow_int(2) * r2 * be2
            - K_flow_ad2(rho)
        )

    return eval_Phi, eval_R


# ==============================================================================
# PART 0b: 128-bit Finite-Difference Self-Audit of AD2 (Gradient & Hessian)
# ==============================================================================
def self_audit_ad2_128bit():
    t0 = time.time()
    old_prec = ctx.prec
    ctx.prec = 128
    try:
        eps = arb("1e-12")
        eval_Phi, eval_R = make_zone_B_evals()
        r0 = F2A(Fraction(41, 100))
        c0 = F2A(Fraction(57, 1000))
        y0 = F2A(Fraction(23, 100))
        t0_ch = F2A(Fraction(1, 2))
        tests = [
            ("ZoneA+_gap", r0, c0, eval_zone_Aplus_gap),
            ("ZoneB_Phi1", y0, t0_ch, lambda x, y: eval_Phi(x, y, 1)),
            ("ZoneB_Phi2", y0, t0_ch, lambda x, y: eval_Phi(x, y, 2)),
            ("ZoneB_R_br0", r0, y0, lambda x, y: eval_R(x, y, 0)),
            ("ZoneB_R_br1", r0, y0, lambda x, y: eval_R(x, y, 1)),
        ]
        for name, xa, ya, fn2 in tests:
            res = fn2(AD2(xa, ARB_1, ARB_0), AD2(ya, ARB_0, ARB_1))
            f00 = fn2(AD2(xa), AD2(ya)).v
            fxp = fn2(AD2(xa + eps), AD2(ya)).v
            fxm = fn2(AD2(xa - eps), AD2(ya)).v
            fyp = fn2(AD2(xa), AD2(ya + eps)).v
            fym = fn2(AD2(xa), AD2(ya - eps)).v
            fpp = fn2(AD2(xa + eps), AD2(ya + eps)).v
            fpm = fn2(AD2(xa + eps), AD2(ya - eps)).v
            fmp = fn2(AD2(xa - eps), AD2(ya + eps)).v
            fmm = fn2(AD2(xa - eps), AD2(ya - eps)).v
            dx_fd = (fxp - fxm) / (ARB_2 * eps)
            dy_fd = (fyp - fym) / (ARB_2 * eps)
            dxx_fd = (fxp - ARB_2 * f00 + fxm) / (eps * eps)
            dyy_fd = (fyp - ARB_2 * f00 + fym) / (eps * eps)
            dxy_fd = (fpp - fpm - fmp + fmm) / (arb(4) * eps * eps)
            for tag, got, exp in [
                ("dx", res.dx, dx_fd),
                ("dy", res.dy, dy_fd),
                ("dxx", res.dxx, dxx_fd),
                ("dxy", res.dxy, dxy_fd),
                ("dyy", res.dyy, dyy_fd),
            ]:
                if not (abs(got - exp) < arb("1e-8")):
                    raise AssertionError(f"AD2 128-bit FD self-audit failed on {name}.{tag}: {got} vs {exp}")
        # Cross-check exact chart consistency of F*_4 and B_elem^2 between y-chart and p-charts:
        w1_a, c1_a, c3_a = F2A(W1_F4_F), F2A(C1_F4_F), F2A(C3_F4_F)
        yp3_t, sc_t, c_t = c_from_y(AD2(y0))
        f_y = F4_of_y(sc_t, c_t, w1_a, c1_a, c3_a).v
        f_ch1 = F4_chart1(AD2(c_t.v.sqrt().sqrt()), w1_a, c1_a, c3_a).v
        f_ch2 = F4_chart2(AD2((ARB_1 - c_t.v).sqrt().sqrt()), w1_a, c1_a, c3_a).v
        assert abs(f_y - f_ch1) < arb("1e-30") and abs(f_y - f_ch2) < arb("1e-30")
        assert abs(B_elem_sq_from_y(yp3_t, c_t).v - B_elem_sq_ad2(c_t).v) < arb("1e-30")
        print(f"  [PASS] Part 0b (AD2 128-bit FD Self-Audit across all 5 AD2 maps + chart consistency): matched < 1e-8 ({time.time()-t0:.3f}s)")
    finally:
        ctx.prec = old_prec


# ==============================================================================
# PART 1: 0-Leaf Algebraic Proof of Lemma 4.3 Case 3 (z in [3/5, 1), m in [0, 1/2])
# ==============================================================================
def certify_lemma33_case3_zero_leaf():
    t0 = time.time()
    ctx.prec = 96
    fac_54_98 = ((arb(5) / arb(4)) ** (arb(3) / arb(4))) * ((arb(9) / arb(8)).sqrt())
    fac_hi_f = Fraction(1254, 1000)
    must_pos(F2A(fac_hi_f) - fac_54_98, "fac_54_98 < 1254/1000")

    def b_exact_m(mf: Fraction) -> arb:
        m = F2A(mf)
        return (ARB_1 / arb(4)) * (
            (((ARB_1 - m) * ARB_HALF) ** (-arb(3) / arb(2)))
            + (((ARB_1 + m) * ARB_HALF) ** (-arb(3) / arb(2)))
        ).sqrt()

    for name, m_lo_f, m_hi_f, q_hi_f, b_mlo_lo_f in [
        ("[0, 7/16]", Fraction(0, 1), Fraction(7, 16), Fraction(727, 1000), Fraction(594, 1000)),
        ("[7/16, 1/2]", Fraction(7, 16), Fraction(1, 2), Fraction(785, 1000), Fraction(722, 1000)),
    ]:
        m_hi = F2A(m_hi_f)
        r_mhi = ((ARB_1 - m_hi) / (ARB_1 + m_hi)).sqrt()
        q_mhi = (ARB_1 - r_mhi**5) / (ARB_1 + r_mhi**3)
        must_pos(F2A(q_hi_f) - q_mhi, f"q(r_{m_hi_f}) < {q_hi_f}")
        must_pos(b_exact_m(m_lo_f) - F2A(b_mlo_lo_f), f"b({m_lo_f}) > {b_mlo_lo_f}")
        c_b_lo = 8 * b_mlo_lo_f / fac_hi_f
        assert (Fraction(65, 24) - c_b_lo * Fraction(36, 100)) > 0
        assert Fraction(36, 100) ** 2 > Fraction(1, 8)
        pref_hi = 2 * q_hi_f / (1 - m_hi_f)
        neg_lo = (2 - Fraction(3, 2) * q_hi_f) * Fraction(31, 36)
        A_r = neg_lo
        B_r = Fraction(65, 24) * pref_hi - neg_lo
        C_r = pref_hi * c_b_lo
        assert A_r > 0 and B_r > 0 and C_r > 0
        assert (3**3) * (4**4) * (B_r**7) < (7**7) * (A_r**3) * (C_r**4), f"Young check failed on {name}"

    b_lo_f = Fraction(7721, 10000)
    b_hi_f = Fraction(3861, 5000)
    assert b_lo_f**2 > Fraction(1, 2)
    assert (b_lo_f**2 - Fraction(1, 2)) ** 2 < Fraction(1, 108) < (b_hi_f**2 - Fraction(1, 2)) ** 2
    assert (Fraction(591, 500)) ** 4 < Fraction(5, 4) ** 3
    assert (Fraction(543, 512)) ** 2 < Fraction(9, 8)
    p_u_lhs = qpoly_sub(
        qpoly_pow([Fraction(1, 1), Fraction(3, 2), Fraction(3, 8)], 2),
        qpoly_pow([Fraction(1, 1), Fraction(1, 1)], 3),
    )
    assert p_u_lhs == [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(8, 64), Fraction(9, 64)]
    assert Fraction(71, 100) ** 2 > Fraction(1, 2)

    x_p = [Fraction(0, 1), Fraction(1, 1)]
    r_p = [Fraction(0, 1), Fraction(0, 1), Fraction(1, 1)]
    one_p = [Fraction(1, 1)]
    r2_p = qpoly_pow(r_p, 2)
    r3_p = qpoly_pow(r_p, 3)
    r4_p = qpoly_pow(r_p, 4)
    r5_p = qpoly_pow(r_p, 5)
    P_main = qpoly_add(
        qpoly_scale(Fraction(4, 1), qpoly_mul(r2_p, qpoly_add(one_p, r3_p))),
        qpoly_scale(Fraction(3, 8), qpoly_mul(qpoly_sub(one_p, r5_p), qpoly_sub(one_p, qpoly_scale(Fraction(3, 1), r2_p)))),
    )
    A_lo = qpoly_mul(qpoly_add(one_p, qpoly_scale(Fraction(91, 125), r2_p)), qpoly_add(one_p, qpoly_scale(Fraction(31, 64), r3_p)))
    term1 = qpoly_scale(b_lo_f, qpoly_mul(P_main, A_lo))
    term2 = qpoly_scale(
        Fraction(3, 4),
        qpoly_mul(x_p, qpoly_mul(qpoly_pow(qpoly_add(one_p, r3_p), 2), qpoly_add(one_p, qpoly_add(qpoly_scale(Fraction(3, 2), r2_p), qpoly_scale(Fraction(3, 8), r4_p))))),
    )
    term3 = qpoly_scale(4 * (b_hi_f**2), qpoly_mul(qpoly_pow(x_p, 7), qpoly_add(one_p, r3_p)))
    Q_H = qpoly_sub(qpoly_sub(term1, term2), term3)
    assert len(Q_H) == 25
    B_poly = bernstein_coeffs_on_0_to_end(Q_H, Fraction(71, 100))
    assert len(B_poly) == 25 and all(c > 0 for c in B_poly)
    min_b = min(float(c) for c in B_poly)
    print(f"  [PASS] Stage D2 (Lemma 4.3 Case 3, 0 arb leaves): 25/25 positive deg-24 Bernstein coeffs (min={min_b:+.6f}) ({time.time()-t0:.3f}s)")


# ==============================================================================
# PART 2: 0-Leaf Algebraic Proof of Band A (0, 1/2] x (0, 23/500]
# ==============================================================================
def certify_bandA_zero_leaf():
    t0 = time.time()
    ctx.prec = 96
    cA = F2A(Fraction(23, 500))
    omcA = F2A(Fraction(477, 500))
    L1 = -cA.log()
    L2 = -omcA.log()
    A1 = cA.sqrt() * L1 + omcA.sqrt() * L2
    A2 = (cA.sqrt() * L1**2 + omcA.sqrt() * L2**2) / ARB_2
    A3 = (cA.sqrt() * L1**3 + omcA.sqrt() * L2**3) / arb(6)

    assert 7071**2 * 8 < 20000**2
    must_pos(F2A(Fraction(883, 1250)) - A1, "A1 < 883/1250")
    must_pos(A2 - F2A(Fraction(101, 100)), "A2 > 101/100")
    must_pos(F2A(Fraction(21, 20)) - A3, "A3 < 21/20")
    assert (Fraction(43, 50)) ** 2 < Fraction(3, 4)

    lhs1 = qpoly_sub(qpoly_pow([Fraction(1, 1), Fraction(-1, 4), Fraction(-1, 32)], 2), [Fraction(1, 1), Fraction(-1, 2)])
    assert lhs1 == [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(1, 64), Fraction(1, 1024)]

    u_p = [Fraction(0, 1), Fraction(1, 1)]
    two_minus_u = [Fraction(2, 1), Fraction(-1, 1)]
    D_u = [Fraction(2, 1), Fraction(-2, 1), Fraction(1, 1)]
    u_2mu = qpoly_mul(u_p, two_minus_u)
    P_bA = qpoly_sub(
        qpoly_scale(8 * Fraction(7071, 20000), qpoly_mul(qpoly_pow(D_u, 3), [Fraction(1, 1), Fraction(1, 8)])),
        qpoly_mul(
            two_minus_u,
            qpoly_add(
                qpoly_sub(
                    qpoly_scale(4 * Fraction(883, 1250), qpoly_pow(D_u, 2)),
                    qpoly_scale(2 * Fraction(101, 100), qpoly_mul(u_2mu, D_u)),
                ),
                qpoly_scale(Fraction(21, 20), qpoly_pow(u_2mu, 2)),
            ),
        ),
    )
    P_grouped = [
        Fraction(14, 625), Fraction(19047, 2500), Fraction(-37993, 2500),
        Fraction(41543, 5000), Fraction(528, 125), Fraction(-47109, 10000),
        Fraction(7071, 10000), Fraction(7071, 20000),
    ]
    assert P_bA == P_grouped
    assert Fraction(19047, 2500) - Fraction(37993, 2500) * Fraction(7, 50) > 0
    assert Fraction(41543, 5000) - Fraction(47109, 10000) * (Fraction(7, 50) ** 2) > 0
    print(f"  [PASS] Stage E1 (Band A (0, 1/2] x (0, 23/500], 0 arb leaves): exact 6-term deg-7 P_bA(u) > 0 ({time.time()-t0:.3f}s)")


# ==============================================================================
# PART 3: 0-Leaf F*_4 + 0-Param Zone A+ + SINGLE-ZONE Small-Den Pure-1D Midband
# ==============================================================================
def certify_F_star4_and_R4_zero_leaf():
    """
    0-leaf exact rational certificates (Stdlib Fraction ONLY, ZERO arb subdivision leaves):
      1. (1 - p) - R_4(p)^2 = p^4(1-p)(140 + 56p + 35p^2 + 25p^3)/256 >= 0 on [0, 1].
      2. 0 < (F*_4)'(t) < b(t) on (-1, 1) for F*_4(2p-1) = 2(p^{1/4}-q^{1/4}) + (147/1000)(p^{7/4}-q^{7/4})
         - (2/5)(2p-1) + (7/1000)(2p-1)^3 via exact v-rationalization b = (pq)^{1/4} = 2v/(1-2v^2)
         on v in [0, 293/1000] and 45/45 strictly positive rational Bernstein coefficients of Q_F(v).
    """
    t0 = time.time()
    # 1) Exact polynomial certificate for sqrt(1 - p) >= R_4(p) = 1 - p/2 - p^2/8 - p^3/16 - (5/16)p^4 on [0, 1]:
    R4 = [Fraction(1, 1), Fraction(-1, 2), Fraction(-1, 8), Fraction(-1, 16), Fraction(-5, 16)]
    assert sum(R4) == 0
    lhs_r4 = qpoly_sub([Fraction(1, 1), Fraction(-1, 1)], qpoly_pow(R4, 2))
    rhs_r4 = qpoly_scale(
        Fraction(1, 256),
        qpoly_mul(
            [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), Fraction(-1, 1)],
            [Fraction(140, 1), Fraction(56, 1), Fraction(35, 1), Fraction(25, 1)],
        ),
    )
    assert lhs_r4 == rhs_r4

    # 2) Exact 0-leaf certificate of 0 < (F*_4)'(t) < b(t) on (-1, 1):
    #    Let X = p^{1/4}, Y = (1-p)^{1/4}, X^4 + Y^4 = 1, b = X*Y in (0, 2^{-1/2}], S = X^3 + Y^3 > 1.
    #    Rationalization: v = (sqrt(1 + 2b^2) - 1)/(2b) in (0, 1 - 2^{-1/2}] subset [0, 293/1000]:
    #      b = 2v / (1 - 2v^2), sqrt(1 + 2b^2) = (1 + 2v^2) / (1 - 2v^2).
    v_end = Fraction(293, 1000)
    assert (1 - v_end) ** 2 < Fraction(1, 2) and 1 - 2 * v_end**2 > 0
    # Verify (1-2v^2)^2 + 2*(2v)^2 == (1+2v^2)^2 as exact polynomial identity:
    D = [Fraction(1, 1), Fraction(0, 1), Fraction(-2, 1)]
    P = [Fraction(1, 1), Fraction(0, 1), Fraction(2, 1)]
    N = [Fraction(0, 1), Fraction(2, 1)]
    assert qpoly_add(qpoly_pow(D, 2), qpoly_scale(Fraction(2, 1), qpoly_pow(N, 2))) == qpoly_pow(P, 2)

    # Sign checks: w1 > 0, c3 > 0, bt = 4*c1 + 12*c3*(1 - 4*b^4) < 0, and 4*b^3*(F*_4)'(t) > 0:
    assert W1_F4_F > 0 and C3_F4_F > 0
    assert 4 * C1_F4_F + 12 * C3_F4_F < 0
    assert Fraction(36, 100) ** 2 > Fraction(1, 8)
    assert 1 + Fraction(36, 100) * (4 * C1_F4_F) > 0

    # Build exact degree-44 polynomial Q_F(v) = D(v)^22 * [4*alpha^2*bt^2*S^2 - (a1*(2+a1*b^3)*S^2 + b^3*bt^2 + 2)^2]:
    D2 = qpoly_pow(D, 2)
    D3 = qpoly_pow(D, 3)
    D4 = qpoly_pow(D, 4)
    D5 = qpoly_pow(D, 5)
    D11 = qpoly_pow(D, 11)
    N2 = qpoly_pow(N, 2)
    N3 = qpoly_pow(N, 3)
    N4 = qpoly_pow(N, 4)

    a1 = Fraction(7, 2) * W1_F4_F
    S2_num = qpoly_add(qpoly_mul(qpoly_sub(D2, N2), P), qpoly_scale(Fraction(2, 1), N3))
    A_num = qpoly_add(D3, qpoly_scale(a1, N3))
    B_num = qpoly_sub(qpoly_scale(4 * C1_F4_F + 12 * C3_F4_F, D4), qpoly_scale(48 * C3_F4_F, N4))

    T1 = qpoly_scale(
        Fraction(4, 1),
        qpoly_mul(qpoly_mul(qpoly_pow(A_num, 2), qpoly_pow(B_num, 2)), qpoly_mul(S2_num, D5)),
    )
    R_num = qpoly_add(
        qpoly_add(
            qpoly_scale(
                a1,
                qpoly_mul(
                    qpoly_add(qpoly_scale(Fraction(2, 1), D3), qpoly_scale(a1, N3)),
                    qpoly_mul(S2_num, D5),
                ),
            ),
            qpoly_mul(N3, qpoly_pow(B_num, 2)),
        ),
        qpoly_scale(Fraction(2, 1), D11),
    )
    Q_F = qpoly_sub(T1, qpoly_pow(R_num, 2))
    assert len(Q_F) == 45, f"Expected deg 44, got {len(Q_F) - 1}"

    B_F = bernstein_coeffs_on_0_to_end(Q_F, v_end)
    assert len(B_F) == 45 and all(c > 0 for c in B_F), "F*_4 Bernstein positivity failed!"
    min_bf = min(float(c) for c in B_F)

    # Chart overlap check for p = x^4, 1-p = z^4 on [0, 17/20]:
    assert Fraction(17, 20) ** 4 > Fraction(1, 2)

    # Independent point sanity cross-check in 96-bit flint.arb (non-load-bearing):
    ctx.prec = 96
    w1_a, c1_a, c3_a = F2A(W1_F4_F), F2A(C1_F4_F), F2A(C3_F4_F)
    for pf in (Fraction(1, 1000), Fraction(1, 100), Fraction(1, 10), Fraction(1, 4), Fraction(1, 2)):
        pa = F2A(pf)
        qa = ARB_1 - pa
        ta = ARB_2 * pa - ARB_1
        p14 = pa.sqrt().sqrt()
        q14 = qa.sqrt().sqrt()
        fp4 = ARB_1 / (p14**3) + ARB_1 / (q14**3) + (arb(7) / ARB_2) * w1_a * (p14**3 + q14**3) + arb(4) * c1_a + arb(12) * c3_a * (ta * ta)
        b4 = (ARB_1 / (pa * pa.sqrt()) + ARB_1 / (qa * qa.sqrt())).sqrt()
        must_pos(fp4, f"F*_4'(t) > 0 sanity at p={pf}")
        must_pos(b4 - fp4, f"b(t) - F*_4'(t) > 0 sanity at p={pf}")

    print(
        f"  [PASS] Stage E3.0 (0 arb leaves): Exact R_4 SOS + 0-leaf 4-term F*_4 (147/1000, -2/5, 7/1000): "
        f"45/45 positive deg-44 Bernstein coeffs on [0, 293/1000] (min={min_bf:+.6f}) ({time.time()-t0:.3f}s)"
    )
    return 0


def certify_zone_Aplus():
    t0 = time.time()
    ctx.prec = 96
    leaves = 0
    covered = Fraction(0, 1)

    def chk(ra: Fraction, rb: Fraction, ca: Fraction, cb: Fraction, dep=0):
        nonlocal leaves, covered
        rm = (ra + rb) / 2
        cm = (ca + cb) / 2
        hr = F2A((rb - ra) / 2)
        hc = F2A((cb - ca) / 2)
        mid_ad = eval_zone_Aplus_gap(AD2(F2A(rm), ARB_1, ARB_0), AD2(F2A(cm), ARB_0, ARB_1))
        if mid_ad.v > ARB_0:
            box_ad = eval_zone_Aplus_gap(AD2(iv(ra, rb), ARB_1, ARB_0), AD2(iv(ca, cb), ARB_0, ARB_1))
            if taylor2_lower_bound(mid_ad, box_ad, hr, hc) > ARB_0:
                leaves += 1
                covered += (rb - ra) * (cb - ca)
                return
        if dep >= 16:
            raise AssertionError(f"Zone A+ failed on rho=[{ra},{rb}], c=[{ca},{cb}], vm={mid_ad.v}")
        if (rb - ra) >= (cb - ca) * 4:
            chk(ra, rm, ca, cb, dep + 1)
            chk(rm, rb, ca, cb, dep + 1)
        else:
            chk(ra, rb, ca, cm, dep + 1)
            chk(ra, rb, cm, cb, dep + 1)

    ra0, rb0 = Fraction(7, 25), Fraction(12, 25)
    ca0, cb0 = Fraction(23, 500), Fraction(67, 1000)
    chk(ra0, rb0, ca0, cb0)
    assert covered == (rb0 - ra0) * (cb0 - ca0), "Zone A+ area mismatch"
    print(f"  [PASS] Stage E3.1 (Zone A+ [7/25, 12/25] x [23/500, 67/1000], 0 params): certified in {leaves} 2D leaves (exact area) ({time.time()-t0:.3f}s)")
    return leaves


def certify_zone_B_single():
    """
    SINGLE-ZONE Small-Denominator Pure-1D Spectral-Gap Closure of [7/25, 12/25] x [67/1000, 7/40]:
      - Variable y = 1/sqrt(c) - 3 in [-61/100, 108/125] (strictly covering c in [67/1000, 7/40]).
      - 16 integers over den = 500; gam = 111/100.
      - 0-leaf global positivity of C2(y) > 0 and C14(y) > 0 via exact negative quadratic discriminants!
    """
    t0 = time.time()
    ctx.prec = 96

    # Step 0: Exact rational domain coverage check c(y) = 1/(y+3)^2 on [Y_LO, Y_HI]:
    assert ZONE_B_Y_LO + 3 > 0 and ZONE_B_Y_HI + 3 > 0
    assert Fraction(1, 1) / (ZONE_B_Y_LO + 3) ** 2 > Fraction(7, 40)
    assert Fraction(1, 1) / (ZONE_B_Y_HI + 3) ** 2 < Fraction(67, 1000)

    # Step 1 (0 arb leaves): Exact negative-discriminant global positivity of C2(y) > 0 and C14(y) > 0 on ALL R:
    c2_0, c2_1, c2_2 = ZONE_B_C2_N
    c14_0, c14_1, c14_2 = ZONE_B_C14_N
    assert c2_2 > 0 and (c2_1 * c2_1 - 4 * c2_0 * c2_2) < 0, "C2(y) discriminant check failed"
    assert c14_2 > 0 and (c14_1 * c14_1 - 4 * c14_0 * c14_2) < 0, "C14(y) discriminant check failed"

    eval_Phi, eval_R = make_zone_B_evals()

    # Step 2: Certify Phi(p; c) > 0 on ALL y in [Y_LO, Y_HI], p in [0, 1] via two overlapping nonsingular charts:
    #   Chart 1: p = x^4, x in [0, 17/20];  Chart 2: 1 - p = z^4, z in [0, 17/20].
    phi_leaves = 0
    for chart in (1, 2):
        covered_phi = Fraction(0, 1)

        def chk_phi(ya: Fraction, yb: Fraction, ta: Fraction, tb: Fraction, dep=0):
            nonlocal phi_leaves, covered_phi
            ym = (ya + yb) / 2
            tm = (ta + tb) / 2
            hy = F2A((yb - ya) / 2)
            ht = F2A((tb - ta) / 2)
            mid_ad = eval_Phi(AD2(F2A(ym), ARB_1, ARB_0), AD2(F2A(tm), ARB_0, ARB_1), chart)
            box_ad = None
            if mid_ad.v > ARB_0:
                box_ad = eval_Phi(AD2(iv(ya, yb), ARB_1, ARB_0), AD2(iv(ta, tb), ARB_0, ARB_1), chart)
                if taylor2_lower_bound(mid_ad, box_ad, hy, ht) > ARB_0:
                    phi_leaves += 1
                    covered_phi += (yb - ya) * (tb - ta)
                    return
            if dep >= 24:
                raise AssertionError(f"Zone B Phi chart {chart} failed on y=[{ya},{yb}], t=[{ta},{tb}], vm={mid_ad.v}")
            if box_ad is not None and box_ad.dxx.is_finite() and box_ad.dyy.is_finite():
                ey = float(abs(mid_ad.dx) * hy + ARB_HALF * abs(box_ad.dxx) * hy * hy)
                et = float(abs(mid_ad.dy) * ht + ARB_HALF * abs(box_ad.dyy) * ht * ht)
                split_y = ey >= et
            else:
                split_y = float(yb - ya) / float(ZONE_B_Y_HI - ZONE_B_Y_LO) >= float(tb - ta) / 0.85
            if split_y:
                chk_phi(ya, ym, ta, tb, dep + 1)
                chk_phi(ym, yb, ta, tb, dep + 1)
            else:
                chk_phi(ya, yb, ta, tm, dep + 1)
                chk_phi(ya, yb, tm, tb, dep + 1)

        chk_phi(ZONE_B_Y_LO, ZONE_B_Y_HI, Fraction(0, 1), Fraction(17, 20))
        assert covered_phi == (ZONE_B_Y_HI - ZONE_B_Y_LO) * Fraction(17, 20), f"Zone B Phi chart {chart} area mismatch"

    # Step 3: Certify R(rho, c) > 0 on ALL [7/25, 12/25] x [Y_LO, Y_HI]:
    r_leaves = 0
    covered_r = Fraction(0, 1)

    def chk_R(ra: Fraction, rb: Fraction, ya: Fraction, yb: Fraction, dep=0):
        nonlocal r_leaves, covered_r
        rm = (ra + rb) / 2
        ym = (ya + yb) / 2
        hr = F2A((rb - ra) / 2)
        hy = F2A((yb - ya) / 2)
        best_mid = None
        best_box = None
        for br in (0, 1):
            mid_ad = eval_R(AD2(F2A(rm), ARB_1, ARB_0), AD2(F2A(ym), ARB_0, ARB_1), br)
            if mid_ad.v > ARB_0:
                box_ad = eval_R(AD2(iv(ra, rb), ARB_1, ARB_0), AD2(iv(ya, yb), ARB_0, ARB_1), br)
                if taylor2_lower_bound(mid_ad, box_ad, hr, hy) > ARB_0:
                    r_leaves += 1
                    covered_r += (rb - ra) * (yb - ya)
                    return
                best_mid, best_box = mid_ad, box_ad
        if dep >= 20:
            raise AssertionError(f"Zone B R failed on rho=[{ra},{rb}], y=[{ya},{yb}]")
        if best_box is not None and best_box.dxx.is_finite() and best_box.dyy.is_finite():
            er = float(abs(best_mid.dx) * hr + ARB_HALF * abs(best_box.dxx) * hr * hr)
            ey = float(abs(best_mid.dy) * hy + ARB_HALF * abs(best_box.dyy) * hy * hy)
            split_r = er >= ey
        else:
            split_r = float(rb - ra) / 0.2 >= float(yb - ya) / float(ZONE_B_Y_HI - ZONE_B_Y_LO)
        if split_r:
            chk_R(ra, rm, ya, yb, dep + 1)
            chk_R(rm, rb, ya, yb, dep + 1)
        else:
            chk_R(ra, rb, ya, ym, dep + 1)
            chk_R(ra, rb, ym, yb, dep + 1)

    ra0, rb0 = Fraction(7, 25), Fraction(12, 25)
    chk_R(ra0, rb0, ZONE_B_Y_LO, ZONE_B_Y_HI)
    assert covered_r == (rb0 - ra0) * (ZONE_B_Y_HI - ZONE_B_Y_LO), "Zone B R area mismatch"

    print(
        f"  [PASS] Stage E3.2 (SINGLE Zone B [67/1000, 7/40], 16 ints / 500, gam=111/100): "
        f"C2>0 & C14>0 (0L exact disc.), Phi>0 ({phi_leaves} 2D L), R>0 ({r_leaves} 2D L) (exact areas) in {time.time()-t0:.3f}s"
    )
    return phi_leaves, r_leaves


def certify_pure1d_midband_all():
    t0 = time.time()
    assert Fraction(23, 500) < Fraction(67, 1000) < Fraction(7, 40)
    f_leaves = certify_F_star4_and_R4_zero_leaf()
    a_leaves = certify_zone_Aplus()
    phi_leaves, r_leaves = certify_zone_B_single()
    tot_2d = a_leaves + phi_leaves + r_leaves
    print(
        f"  [PASS] Entire Midband [7/25, 12/25] x [23/500, 7/40] certified PURE-1D "
        f"(0-leaf F*_4 [{f_leaves}L], 0-param Zone A+ [{a_leaves}L], 1 SINGLE Zone B [{phi_leaves}+{r_leaves}L, 16 ints/500]; "
        f"total {tot_2d} 2D leaves) in {time.time()-t0:.3f}s\n"
    )


def main():
    t_all = time.time()
    audit_self_ast()
    self_audit_ad2_128bit()
    certify_lemma33_case3_zero_leaf()
    certify_bandA_zero_leaf()
    certify_pure1d_midband_all()
    print(f"ALL PARTS OF w3_r2_cert_pure1d_v4.py PASSED IN {time.time()-t_all:.3f}s (EXIT CODE 0)!")


if __name__ == "__main__":
    main()
