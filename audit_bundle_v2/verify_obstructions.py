#!/usr/bin/env python3
"""
Standalone Zero-Trust `flint.arb` Companion Verifier for the 5 Mathematical Obstruction Remarks
Against Naive Box-Free / Semigroup / Pure-Gaussian / 1D-Only Reductions of Conjecture 3.11
(`conj:tsallis_half`, arXiv:2612.11578v1).

Note: This script is a non-essential companion check for explanatory obstruction remarks only;
it is NOT imported by `verify_all.py` (which uses strictly elementary `sqrt`/`ln` arithmetic).
Because Obstruction 4 directly compares discrete Boolean functions against the Gaussian
isoperimetric profile I(c), this companion script uses `arb.erfinv` and `arb.pi`.
"""

import time
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 64
ARB_0, ARB_1, ARB_2, ARB_HALF = arb(0), arb(1), arb(2), arb(1) / arb(2)
SQRT2 = arb(2).sqrt()
PI = arb.pi()
SQRT2PI = (ARB_2 * PI).sqrt()


def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


def s1_arb(p: arb) -> arb:
    return p.sqrt() + (ARB_1 - p).sqrt() - ARB_1


def D_signed_arb(t: arb) -> arb:
    return ((ARB_1 + t) * ARB_HALF).sqrt() + ((ARB_1 - t) * ARB_HALF).sqrt()


def phi_signed_arb(t: arb) -> arb:
    return (arb(1) / arb(4)) * (((ARB_1 - t) * ARB_HALF).rsqrt() - ((ARB_1 + t) * ARB_HALF).rsqrt())


def phi_prime_signed_arb(t: arb) -> arb:
    return (arb(1) / arb(16)) * (((ARB_1 - t) * ARB_HALF) ** (arb(-3) / arb(2)) + ((ARB_1 + t) * ARB_HALF) ** (arb(-3) / arb(2)))


def I_gauss_arb(u: arb) -> arb:
    z = SQRT2 * (ARB_2 * u - ARB_1).erfinv()
    return (-(z * z) / ARB_2).exp() / SQRT2PI


def F_exact_enc(t_a: arb, n_bins: int = 256) -> arb:
    """
    Rigorous elementary monotone Riemann enclosure for F(t) = int_0^t sqrt(phi'(s)) ds (zero acb.integral):
    Substituting u = ((1 - s)/2)^(1/4) yields
        F(t) = 2 * int_{((1 - t)/2)^(1/4)}^{2^(-1/4)} sqrt(1 + u^6 * (1 - u^4)^(-3/2)) du,
    whose integrand g(u) is smooth and strictly increasing on [0, 2^(-1/4)].
    """
    if t_a < 0:
        return -F_exact_enc(-t_a, n_bins)
    ua = ((ARB_1 - t_a) * ARB_HALF).sqrt().sqrt()
    ub = ARB_HALF.sqrt().sqrt()
    du = (ub - ua) / arb(n_bins)

    def g(u: arb) -> arb:
        u2 = u * u
        u4 = u2 * u2
        u6 = u4 * u2
        return (ARB_1 + u6 * ((ARB_1 - u4) ** (arb(-3) / arb(2)))).sqrt()

    lo = ARB_0
    hi = ARB_0
    prev = g(ua)
    for k in range(1, n_bins + 1):
        cur = g(ua + du * arb(k))
        lo = lo + prev * du
        hi = hi + cur * du
        prev = cur
    return (ARB_2 * lo).union(ARB_2 * hi)


def verify_all_obstructions():
    t0 = time.time()
    print("================================================================================")
    print("COMPANION ZERO-TRUST flint.arb VERIFIER FOR 5 MATHEMATICAL OBSTRUCTION REMARKS")
    print("================================================================================\n")

    # Obstruction 1: Biased Reversible Semigroup Obstruction
    # Single biased bit X ~ Bernoulli(q) with q = 1/10 under reversible q-biased channel at rho = 1/10:
    # T_rho^q g(1) = q + rho*(1 - q), T_rho^q g(0) = (1 - rho)*q.
    q = F2A(Fraction(1, 10))
    rho = F2A(Fraction(1, 10))
    p1 = q + rho * (ARB_1 - q)
    p0 = (ARB_1 - rho) * q
    drop_biased = s1_arb(q) - (q * s1_arb(p1) + (ARB_1 - q) * s1_arb(p0))
    d_unif = (ARB_1 - rho) * ARB_HALF
    drop_dict_unif = s1_arb(ARB_HALF) - s1_arb(d_unif)
    ratio_semigroup = drop_biased / drop_dict_unif
    assert ratio_semigroup > ARB_1, f"Expected biased reversible channel ratio > 1, got {ratio_semigroup}"
    print(
        f"  [PASS Obstruction 1] Biased reversible Markov channel (q=1/10, rho=1/10) exceeds uniform dictator bound:\n"
        f"                       ratio = {float(ratio_semigroup.mid()):.6f} > 1"
    )

    # Obstruction 2: Finite Geodesic Length / Bellman-ODE Obstruction
    # Total geodesic length int_{-1}^1 sqrt(phi'(t)) dt = int_0^1 sqrt(|s1''(p)|) dp = 2 * F(1) < 3.51 < inf.
    u_max = ARB_HALF.sqrt().sqrt()
    n_bins = 2048
    du = u_max / arb(n_bins)

    def g_len(u: arb) -> arb:
        u2 = u * u
        u4 = u2 * u2
        u6 = u4 * u2
        return (ARB_1 + u6 * ((ARB_1 - u4) ** (arb(-3) / arb(2)))).sqrt()

    lo_len = ARB_0
    hi_len = ARB_0
    prev = g_len(ARB_0)
    for k in range(1, n_bins + 1):
        cur = g_len(du * arb(k))
        lo_len = lo_len + prev * du
        hi_len = hi_len + cur * du
        prev = cur
    geo_lo = arb(4) * lo_len
    geo_hi = arb(4) * hi_len
    assert geo_lo > F2A(Fraction(7, 2)) and geo_hi < F2A(Fraction(351, 100))
    print(
        f"  [PASS Obstruction 2] Finite geodesic length int_-1^1 sqrt(phi'(t)) dt = int_0^1 sqrt(|s1''(p)|) dp:\n"
        f"                       in [{float(geo_lo.lower()):.6f}, {float(geo_hi.upper()):.6f}] < 3.51 < inf"
    )

    # Obstruction 3: Pointwise Balanced-Lift Cusp Smoothing
    # For any balanced lift H(x,z) = g(x)*u1(z) + (1-g(x))*u0(z) with E[H]=1/2 and c=E[g]<1/2:
    # E[u0] = (1/2 - c*E[u1]) / (1 - c) >= (1/2 - c)/(1 - c) > 0, bounding |s1'(E[u0])| < inf vs s1'(0^+) = +inf.
    c_lift = F2A(Fraction(1, 4))
    u0_lb = (ARB_HALF - c_lift) / (ARB_1 - c_lift)  # exact 1/3
    slope_u0 = ARB_HALF * (u0_lb.rsqrt() - (ARB_1 - u0_lb).rsqrt())
    assert u0_lb > ARB_0 and slope_u0 > ARB_0 and slope_u0 < F2A(Fraction(13, 50))
    print(
        f"  [PASS Obstruction 3] Pointwise balanced lift at c=1/4 forces E[u0] >= 1/3:\n"
        f"                       finite boundary slope s1'(1/3) = {float(slope_u0.mid()):.6f} < 13/50 (vs s1'(0^+) = +inf)"
    )

    # Obstruction 4a: Subcube Witness Exceeding Gaussian Isoperimetric Profile I(c)^2
    w1_and3 = F2A(Fraction(3, 64))
    ic2_1_8 = I_gauss_arb(F2A(Fraction(1, 8))) ** 2
    assert w1_and3 > ic2_1_8
    print(
        f"  [PASS Obstruction 4a] Boolean AND_3 at c=1/8 exceeds Gaussian isoperimetric profile:\n"
        f"                        W_1(AND_3) = {float(w1_and3.mid()):.6f} > I(1/8)^2 = {float(ic2_1_8.mid()):.6f}"
    )

    # Obstruction 4b: Sturm-Liouville ODE Limit B_sharp(x) = lam_* * I(x / lam_*) Violates Discrete 2-Point Inequality
    l_lo, l_hi = F2A(Fraction(1312, 1000)), F2A(Fraction(1313, 1000))
    assert l_lo * I_gauss_arb(ARB_HALF / l_lo) < ARB_HALF < l_hi * I_gauss_arb(ARB_HALF / l_hi)
    lam_iv = l_lo.union(l_hi)
    a_pt, b_pt = F2A(Fraction(27, 250)), ARB_HALF
    m_pt, t_pt = (a_pt + b_pt) * ARB_HALF, (b_pt - a_pt) * ARB_HALF
    Ba = lam_iv * I_gauss_arb(a_pt / lam_iv)
    Bb = lam_iv * I_gauss_arb(b_pt / lam_iv)
    Bm = lam_iv * I_gauss_arb(m_pt / lam_iv)
    gap_2pt = (Bm * Bm) - ((Ba + Bb) * ARB_HALF) ** 2 - (t_pt * t_pt)
    assert gap_2pt < ARB_0, f"Expected negative 2-point gap for B_sharp, got {gap_2pt}"
    print(
        f"  [PASS Obstruction 4b] Sturm-Liouville ODE limit B_sharp(x)=lam_* I(x/lam_*) (lam_* in [1.312, 1.313])\n"
        f"                        violates discrete 2-point at (27/250, 1/2): gap = {float(gap_2pt.mid()):+.6e} < 0"
    )

    # Obstruction 5: 1D Marginal vs. 2D Antipodal Parity-Separation Obstruction
    # Explicit 3-point probability law on [0, 1] at rho = 493/1000, c = 89/1000 satisfying E[P]=c,
    # crossing equality E[s1(P)] = s1(c) - v(rho), 1D variance cap (using B_elem(c)^2), and ALL 1D RHC/FHC
    # (q in {1/4, 1/2, 3/4, 2, 3, 4}), whose 1D spectral-gap lower bound dips strictly below K_flow(rho).
    rho5 = F2A(Fraction(493, 1000))
    c5 = F2A(Fraction(89, 1000))
    m5 = ARB_1 - ARB_2 * c5
    v_drop5 = SQRT2 - D_signed_arb(rho5)
    K_flow5 = rho5 * phi_signed_arb(rho5)
    s_targ5 = s1_arb(c5) - v_drop5
    L_c5 = (ARB_1 / (ARB_2 * c5)).log()
    W1_g5 = (c5 * c5) * (ARB_1 + ARB_2 * L_c5 - F2A(Fraction(7, 8)) * (ARB_1 + F2A(Fraction(2, 3)) * L_c5).log())
    W1_f5 = arb(4) * W1_g5
    V_g5 = c5 * (ARB_1 - c5)

    pts = [F2A(Fraction(82, 10000)), F2A(Fraction(1155, 10000)), F2A(Fraction(4426, 10000))]
    svs = [s1_arb(p) for p in pts]

    def det3(r0, r1, r2):
        return (
            r0[0] * (r1[1] * r2[2] - r1[2] * r2[1])
            - r0[1] * (r1[0] * r2[2] - r1[2] * r2[0])
            + r0[2] * (r1[0] * r2[1] - r1[1] * r2[0])
        )

    r0 = [ARB_1, ARB_1, ARB_1]
    r1 = pts
    r2 = svs
    D0 = det3(r0, r1, r2)
    rhs = [ARB_1, c5, s_targ5]
    w0 = det3([rhs[0], r0[1], r0[2]], [rhs[1], r1[1], r1[2]], [rhs[2], r2[1], r2[2]]) / D0
    w1 = det3([r0[0], rhs[0], r0[2]], [r1[0], rhs[1], r1[2]], [r2[0], rhs[2], r2[2]]) / D0
    w2 = det3([r0[0], r0[1], rhs[0]], [r1[0], r1[1], rhs[1]], [r2[0], r2[1], rhs[2]]) / D0
    ws = [w0, w1, w2]
    assert all(w > ARB_0 for w in ws)
    var_mu = sum((w * (p - c5) ** 2 for w, p in zip(ws, pts)), ARB_0)
    assert var_mu < (rho5**2) * W1_g5 + (rho5**4) * (V_g5 - W1_g5)
    for qf in [Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)]:
        qa = F2A(qf)
        rq = ARB_1 - (ARB_1 - qa) * (rho5**2)
        assert sum((w * (p**qa) for w, p in zip(ws, pts)), ARB_0) > c5 ** (qa / rq)
        assert sum((w * ((ARB_1 - p) ** qa) for w, p in zip(ws, pts)), ARB_0) > (ARB_1 - c5) ** (qa / rq)
    for qf in [Fraction(2, 1), Fraction(3, 1), Fraction(4, 1)]:
        qa = F2A(qf)
        pq = ARB_1 + (qa - ARB_1) * (rho5**2)
        assert sum((w * (p**qa) for w, p in zip(ws, pts)), ARB_0) < c5 ** (qa / pq)
        assert sum((w * ((ARB_1 - p) ** qa) for w, p in zip(ws, pts)), ARB_0) < (ARB_1 - c5) ** (qa / pq)

    am5 = phi_prime_signed_arb(m5).sqrt()
    Fm5 = F_exact_enc(m5, 256)
    E_1d = ARB_0
    for w, p in zip(ws, pts):
        u = ARB_1 - ARB_2 * p
        Fu = F_exact_enc(u, 256)
        E_1d = E_1d + w * (ARB_2 * am5 * (u - m5) * (Fu - Fm5) - ARB_HALF * (am5**2) * ((u - m5) ** 2))
    lb_1d = E_1d - ARB_HALF * (am5**2) * (rho5**2) * W1_f5
    ratio_1d = lb_1d / K_flow5
    assert ratio_1d < ARB_1, f"Expected 1D marginal ratio < 1, got {ratio_1d}"
    print(
        f"  [PASS Obstruction 5]  3-point 1D marginal law at (rho=493/1000, c=89/1000) satisfies crossing +\n"
        f"                        variance + all 1D RHC/FHC yet 1D energy/K_flow = {float(ratio_1d.mid()):.6f} < 1\n"
    )
    print("================================================================================")
    print(f"ALL 5 OBSTRUCTION WITNESSES VERIFIED RIGOROUSLY IN {time.time() - t0:.2f}s (EXIT CODE 0)!")
    print("================================================================================")


if __name__ == "__main__":
    verify_all_obstructions()
