"""
Zero-Trust `python-flint` (`flint.arb`) Continuous Interval-Arithmetic Certifier for the
Mid/Large-Imbalance Lower-Half Regime of Conjecture conj:tsallis_half (arXiv:2612.11578):
    rho in (0, 0.526],  m in [m_1(rho), 1)   (equivalently c = (1-m)/2 in (0, c_1(rho)]),
strictly overlapping the small-m closure [0, m_1(rho)] and upper-half anchor [0.52479, 0.90033]:
    - rho in (0, 0.45]:    c in (0, 0.230]  (m in [0.54, 1))
    - rho in (0.45, 0.50]: c in (0, 0.250]  (m in [0.50, 1))
    - rho in (0.50, 0.526]: c in (0, 0.275] (m in [0.45, 1))

Three Self-Contained Zero-Trust Stages (paired with global [0, 1]^2 B(c) certification in verify_all.py):
  STAGE 2: Band A (Direct Borell Reverse Hypercontractivity q = 1/2, no continuation needed)
           certified continuously on ALL rho in (0, 0.526], c in (0, c_A(rho)] (with analytic rho -> 0+ proof).
  STAGE 3: Zero-LP 1D Analytic Strip certified continuously on ALL rho in (0, 0.12], c in [0.046, 0.230]
           via Psi_{s1}(d; m) + C_4(m)*(d-m)^4 >= 0 & Psi_{s1}(d; m) + C_3(m)*E_3(p; c) >= 0 + Bonami-Beckner / FHC.
  STAGE 4: 2D Even-Odd Pair Dual Certificates (`certs/midband_duals.json`) certified continuously on ALL
           rho in [0.12, 0.526], c in [c_A(rho), c_1(rho)] AND ALL (p, q) in [0, 1]^2, using ONLY:
             - Exact Parseval even-odd decomposition + W_odd(g) <= c/2
             - Monotone Harris-FKG E[P Q] <= c^2
             - Borell Reverse HC (q in {1/4, 1/2, 3/4}) & Bonami-Beckner Forward HC (q in {2, 3, 4})
             - Exact secant variance identity 2*Var(F_even) >= 2*E[(F_even - mu_a)*(F_even - mu_b)]
             - 1-coord / 2-coord Gaussian-smoothed closed-form Fourier-Hellinger W_1 bound
               + 1-step / 2-step reverse/forward Minkowski hypercontractivity.

Zero floating-point certification trust; standard library + python-flint only.
"""

import json
import os
import time
from fractions import Fraction
from flint import arb, acb, ctx

ctx.prec = 64

def F2A(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)

def P2F(pair) -> Fraction:
    return Fraction(int(pair[0]), int(pair[1]))

def P2A(pair) -> arb:
    return arb(int(pair[0])) / arb(int(pair[1]))

def iv(a, b) -> arb:
    if isinstance(a, Fraction): a = F2A(a)
    if isinstance(b, Fraction): b = F2A(b)
    return a.union(b)

def sq_arb(x: arb) -> arb:
    """Safe, tight arb enclosure of x^2 (avoids python-flint's x**2 = nan on 0-straddling intervals!)."""
    if x >= 0 or x <= 0:
        return x * x
    # x straddles 0: x^2 in [0, max(|lo|, |hi|)^2]
    m = abs(arb(x.lower())).max(abs(arb(x.upper())))
    return arb(0).union(m * m)

def must_pos(x: arb, msg: str):
    if not (x > 0):
        raise AssertionError(f"CERTIFICATION FAILED ({msg}): got {x}")

def must_lt(x: arb, y: arb, msg: str):
    if not (x < y):
        raise AssertionError(f"CERTIFICATION FAILED ({msg}): {x} not < {y}")

# ==============================================================================
# Core Exact Arb Primitives
# ==============================================================================
SQRT2 = arb(2).sqrt()
LN2 = arb(2).log()
PI = arb.pi()
SQRT2PI = (arb(2) * PI).sqrt()

def s1_pt(p: arb) -> arb:
    return p.sqrt() + (arb(1) - p).sqrt() - arb(1)

def s1_iv(pa: Fraction, pb: Fraction) -> arb:
    half = Fraction(1, 2)
    a, b = F2A(pa), F2A(pb)
    if pb <= half:
        return s1_pt(a).union(s1_pt(b))
    if pa >= half:
        return s1_pt(b).union(s1_pt(a))
    return s1_pt(a).union(s1_pt(b)).union(SQRT2 - arb(1))

def D_signed_arb(t: arb) -> arb:
    return ((arb(1) + t) / arb(2)).sqrt() + ((arb(1) - t) / arb(2)).sqrt()

def phi_signed_arb(t: arb) -> arb:
    return arb(1) / arb(4) * (((arb(1) - t) / arb(2)).rsqrt() - ((arb(1) + t) / arb(2)).rsqrt())

def phi_prime_signed_arb(t: arb) -> arb:
    return arb(1) / arb(16) * (((arb(1) - t) / arb(2))**(arb(-3)/arb(2)) + ((arb(1) + t) / arb(2))**(arb(-3)/arb(2)))

def phi_derivs(t: arb):
    u = (arb(1) - t) / arb(2)
    v = (arb(1) + t) / arb(2)
    p1 = (arb(1)/arb(16)) * (u**(arb(-3)/arb(2)) + v**(arb(-3)/arb(2)))
    p2 = (arb(3)/arb(64)) * (u**(arb(-5)/arb(2)) - v**(arb(-5)/arb(2)))
    p3 = (arb(15)/arb(256)) * (u**(arb(-7)/arb(2)) + v**(arb(-7)/arb(2)))
    p4 = (arb(105)/arb(1024)) * (u**(arb(-9)/arb(2)) - v**(arb(-9)/arb(2)))
    return p1, p2, p3, p4

def K_flow_arb(rho: arb) -> arb:
    return rho * phi_signed_arb(rho)

def v_drop_arb(rho: arb) -> arb:
    return SQRT2 - D_signed_arb(rho)

def F_signed_pt_raw(a: arb) -> arb:
    if a == 0:
        return arb(0)
    if a < 0:
        return -F_signed_pt_raw(-a)
    s_lo = arb(0) if a == 1 else ((arb(1) - a) / arb(2))**(arb(1) / arb(4))
    s_hi = (arb(1) / arb(2))**(arb(1) / arb(4))
    def integrand(s, analytic=False):
        return acb(2) * (acb(1) + (s**6) / ((acb(1) - s**4)**(acb(3) / acb(2)))).sqrt()
    val = acb.integral(integrand, acb(s_lo), acb(s_hi), rel_tol=1e-16, abs_tol=1e-16)
    return val.real

F_t_cache = {}
def F_signed_frac(t_fr: Fraction) -> arb:
    """Cached exact F_signed(t) for rational t in [-1, 1], using odd symmetry."""
    if t_fr < 0:
        return -F_signed_frac(-t_fr)
    if t_fr not in F_t_cache:
        F_t_cache[t_fr] = F_signed_pt_raw(F2A(t_fr))
    return F_t_cache[t_fr]

def F_of_p_frac(p_fr: Fraction) -> arb:
    """F_signed(2*p - 1) for rational p in [0, 1] (strictly increasing in p!)."""
    return F_signed_frac(2 * p_fr - 1)

def F_of_p_iv(pa: Fraction, pb: Fraction) -> arb:
    return F_of_p_frac(pa).union(F_of_p_frac(pb))

def Phi_arb(z: arb) -> arb:
    return arb(1) / arb(2) * (-z / SQRT2).erfc()

def phi_gauss_arb(z: arb) -> arb:
    return (-(z**2) / arb(2)).exp() / SQRT2PI

Phi_inv_cache = {}
def Phi_inv_frac(u_fr: Fraction) -> arb:
    """Pure flint.arb enclosure of Phi^{-1}(u_fr) for u_fr in (0, 1), exact at 1/2."""
    if u_fr in Phi_inv_cache:
        return Phi_inv_cache[u_fr]
    assert Fraction(0, 1) < u_fr < Fraction(1, 1), f"Phi_inv_frac out of (0,1): {u_fr}"
    if u_fr == Fraction(1, 2):
        Phi_inv_cache[u_fr] = arb(0)
        return arb(0)
    u = F2A(u_fr)
    lo, hi = arb(-12), arb(12)
    for _ in range(70):
        mid = (lo + hi) / arb(2)
        if Phi_arb(mid) < u:
            lo = mid
        else:
            hi = mid
    z = (lo + hi) / arb(2)
    for _ in range(5):
        zm = arb(z.mid())
        z = zm - (Phi_arb(zm) - u).mid() / phi_gauss_arb(zm).mid()
    zm = arb(z.mid())
    rad = arb(2)**(-48)
    for _ in range(12):
        zlo, zhi = zm - rad, zm + rad
        if Phi_arb(zlo) < u and Phi_arb(zhi) > u:
            res = zlo.union(zhi)
            Phi_inv_cache[u_fr] = res
            return res
        rad = rad * arb(8)
    raise AssertionError(f"Phi_inv_frac failed at {u_fr}")

def I_gauss_frac(u_fr: Fraction) -> arb:
    if u_fr == 0:
        return arb(0)
    return phi_gauss_arb(Phi_inv_frac(u_fr))

W_F = Fraction(13, 10)
SIN_F = Fraction(1, 250)
W_A = F2A(W_F)
SIN_A = F2A(SIN_F)

B_cache = {}
def B_pt(fr: Fraction) -> arb:
    if fr in B_cache:
        return B_cache[fr]
    c = fr if fr <= Fraction(1, 2) else Fraction(1, 1) - fr
    if c == 0:
        val = arb(0)
    else:
        ca = F2A(c)
        val = W_A * I_gauss_frac(c / W_F) + SIN_A * (PI * ca).sin()
    B_cache[fr] = val
    return val

def B_iv(af: Fraction, bf: Fraction) -> arb:
    half = Fraction(1, 2)
    if bf <= half:
        return B_pt(af).union(B_pt(bf))
    if af >= half:
        return B_pt(bf).union(B_pt(af))
    return B_pt(af).union(B_pt(bf)).union(B_pt(half))

# ==============================================================================
# STAGE 2: Certify Band A (Direct Borell RHC q = 1/2) on ALL rho in (0, 0.526]
# ==============================================================================
def certify_stage2_bandA():
    t0 = time.time()
    print("=== STAGE 2: Certifying Band A (Direct Borell RHC q=1/2) on ALL rho in (0, 0.526] ===")
    # 2a. Analytic rho -> 0+ strip: rho in (0, 0.02], c in (0, 0.046]
    #   Proof: v(rho) >= (sqrt(2)/8)*rho^2 (since v''(rho) = phi'(rho) >= phi'(0) = sqrt(2)/4),
    #   and for x = rho^2 in (0, 0.0004] and c in (0, 0.046] < e^{-2}:
    #     (sqrt(c) - c^{1/(2-x)} + sqrt(1-c) - (1-c)^{1/(2-x)}) / x
    #     <= (sqrt(c)*ln(1/c) + sqrt(1-c)*ln(1/(1-c))) / (2*(2 - x)).
    #   Since both sqrt(c)*ln(1/c) and sqrt(1-c)*ln(1/(1-c)) are strictly increasing on (0, 0.046] < e^{-2},
    #   their max on (0, 0.046] is achieved at c = 0.046!
    c0 = F2A(Fraction(46, 1000))
    x0 = F2A(Fraction(2, 100))**2
    must_lt(c0, (-arb(2)).exp(), "stage2a 0.046 < e^{-2}")
    num_max = c0.sqrt() * (-c0.log()) + (arb(1) - c0).sqrt() * (-(arb(1) - c0).log())
    rhs_max = num_max / (arb(2) * (arb(2) - x0))
    must_lt(rhs_max, SQRT2 / arb(8), "stage2a Band A analytic rho in (0, 0.02]")
    print(f"  [PASS] 2a: rho in (0, 0.02], c in (0, 0.046] certified analytically ({float(rhs_max):.6f} < {float(SQRT2/arb(8)):.6f})")

    # 2b. Compact bands on [0.02, 0.526]:
    #   Exact 3-line monotonicity in c: for alpha = 1/(2-rho^2) in (1/2, 1), let h(p) = p^{1/2} - p^alpha.
    #   Then h''(p) = p^{alpha-2} * (alpha*(1-alpha) - (1/4)*p^{1/2-alpha}) < 0 on ALL p in (0, 1)
    #   (since alpha*(1-alpha) < 1/4 and p^{1/2-alpha} > 1 for p < 1, alpha > 1/2).
    #   Hence h' is strictly decreasing, so g_rho(c) := h(c) + h(1-c) has g_rho'(c) = h'(c) - h'(1-c) > 0
    #   on ALL c in (0, 1/2). Thus max_{c in (0, cA]} g_rho(c) = g_rho(cA) (exact!).
    #   Moreover, g_rho(cA) is strictly increasing in rho and v(rho) is strictly increasing in rho,
    #   so on any [ra, rb]: v(rho) - g_rho(cA) >= v(ra) - g_{rb}(cA)!
    BAND_A_SCHEDULE = [
        (Fraction(2, 100),  Fraction(15, 100),  Fraction(46, 1000)),
        (Fraction(15, 100), Fraction(25, 100),  Fraction(46, 1000)),
        (Fraction(25, 100), Fraction(40, 100),  Fraction(48, 1000)),
        (Fraction(40, 100), Fraction(48, 100),  Fraction(52, 1000)),
        (Fraction(48, 100), Fraction(50, 100),  Fraction(55, 1000)),
        (Fraction(50, 100), Fraction(526, 1000), Fraction(56, 1000)),
    ]
    n_bA = 0
    def check_bandA_rho(ra: Fraction, rb: Fraction, cA_f: Fraction, depth: int = 0):
        nonlocal n_bA
        cA = F2A(cA_f); omcA = arb(1) - cA
        r_lo = F2A(ra); r_hi = F2A(rb)
        exp_hi = arb(1) / (arb(2) - r_hi**2)
        g_hi = (cA.sqrt() - cA**exp_hi) + (omcA.sqrt() - omcA**exp_hi)
        if v_drop_arb(r_lo) - g_hi > 0:
            n_bA += 1
            return
        if depth >= 16:
            raise AssertionError(f"Band A failed on r=[{float(ra):.5f},{float(rb):.5f}], cA={float(cA_f):.4f}")
        rm = (ra + rb) / 2
        check_bandA_rho(ra, rm, cA_f, depth + 1)
        check_bandA_rho(rm, rb, cA_f, depth + 1)

    for (rl, rh, cA) in BAND_A_SCHEDULE:
        check_bandA_rho(rl, rh, cA)
        print(f"  [PASS] 2b: rho in [{float(rl):.2f}, {float(rh):.3f}], c in (0, {float(cA):.3f}] certified!")
    print(f"  Stage 2 PASSED in {time.time()-t0:.3f}s ({n_bA} 1D rho leaves)!\n")

# ==============================================================================
# STAGE 3: Zero-LP 1D Analytic Strip on ALL rho in (0, 0.12], c in [0.046, 0.230]
# ==============================================================================
def certify_stage3_bottom_strip():
    t0 = time.time()
    print("=== STAGE 3: Certifying Zero-LP 1D Analytic Strip on ALL rho in (0, 0.12], c in [0.046, 0.230] ===")
    # Precompute F_signed on a grid covering [-1, 1] for fast Stage 3 & Stage 4:
    for k in range(-64, 65):
        F_signed_frac(Fraction(k, 64))

    def D_signed_iv_f(af: Fraction, bf: Fraction) -> arb:
        a, b = F2A(af), F2A(bf)
        if bf <= 0: return D_signed_arb(a).union(D_signed_arb(b))
        if af >= 0: return D_signed_arb(b).union(D_signed_arb(a))
        return D_signed_arb(a).union(D_signed_arb(b)).union(SQRT2)

    def F_signed_iv_f(af: Fraction, bf: Fraction) -> arb:
        return F_signed_frac(af).union(F_signed_frac(bf))

    def Psi_s1_4th(d: arb, m: arb) -> arb:
        a2 = phi_prime_signed_arb(m); a = a2.sqrt()
        p1, p2, p3, p4 = phi_derivs(d)
        F3 = arb(1)/arb(2) * p1.rsqrt() * p3 - arb(1)/arb(4) * (p1**(arb(-3)/arb(2))) * (p2**2)
        F4 = (arb(1)/arb(2) * p1.rsqrt() * p4
              - arb(3)/arb(4) * (p1**(arb(-3)/arb(2))) * p2 * p3
              + arb(3)/arb(8) * (p1**(arb(-5)/arb(2))) * (p2**3))
        return arb(8) * a * F3 + arb(2) * a * (d - m) * F4 - arb(3) * p3

    def Psi_s1_2nd(d: arb, m: arb) -> arb:
        # Psi = 2*a*(d-m)*(F(d)-F(m)) - 0.5*a^2*(d-m)^2 - 3*V_m(d)
        # Psi' = 2*a*(F(d)-F(m)) + 2*a*(d-m)*F'(d) - a^2*(d-m) - 3*(phi(d)-phi(m))
        # Psi'' = 4*a*F'(d) + 2*a*(d-m)*F''(d) - a^2 - 3*phi'(d)
        a2 = phi_prime_signed_arb(m); a = a2.sqrt()
        p1, p2, _, _ = phi_derivs(d)
        Fp = p1.sqrt()
        Fpp = arb(1)/arb(2) * p1.rsqrt() * p2
        return arb(4) * a * Fp + arb(2) * a * (d - m) * Fpp - a2 - arb(3) * p1

    def certify_Psi_plus_C4(ma_f: Fraction, mb_f: Fraction, C4: arb):
        """Certify Psi_{s1}(d; m) + C4*(d - m)^4 >= 0 for ALL m in [ma, mb], d in [-1, 1]."""
        r_nb = Fraction(1, 32) if mb_f <= Fraction(80, 100) else Fraction(1, 64)
        nb_lo = max(Fraction(-31, 32), ma_f - r_nb)
        nb_hi = min(Fraction(31, 32), mb_f + r_nb)
        # 1. Near d = m: g^(4)(d; m) = Psi_s1^(4)(d; m) + 24*C4 > 0!
        def chk4(ma, mb, da, db, dep=0):
            if (Psi_s1_4th(iv(da, db), iv(ma, mb)) + arb(24) * C4) > 0:
                return
            if dep >= 12:
                raise AssertionError(f"Stage3 C4 g4 failed on m=[{ma},{mb}], d=[{da},{db}]")
            if (db - da) >= (mb - ma):
                dm = (da + db) / 2
                chk4(ma, mb, da, dm, dep + 1); chk4(ma, mb, dm, db, dep + 1)
            else:
                mm = (ma + mb) / 2
                chk4(ma, mm, da, db, dep + 1); chk4(mm, mb, da, db, dep + 1)
        chk4(ma_f, mb_f, nb_lo, nb_hi)

        # 2. Away from m: exact tiling of [-1, nb_lo] U [nb_hi, 1] using direct + 1st-order centered form!
        def eval_Psi_C4_pt(mf: Fraction, df: Fraction) -> arb:
            m_a = F2A(mf); d_a = F2A(df)
            a2 = phi_prime_signed_arb(m_a); a = a2.sqrt()
            Vm = D_signed_arb(m_a) - D_signed_arb(d_a) - phi_signed_arb(m_a) * (d_a - m_a)
            return arb(2) * a * (d_a - m_a) * (F_signed_frac(df) - F_signed_frac(mf)) \
                   - arb(1)/arb(2) * a2 * ((d_a - m_a)**2) - arb(3) * Vm + C4 * ((d_a - m_a)**4)

        def chk_away(ma, mb, da, db, dep=0):
            mbx = iv(ma, mb); dbx = iv(da, db)
            Dm = D_signed_iv_f(ma, mb); phim = phi_signed_arb(F2A(ma)).union(phi_signed_arb(F2A(mb)))
            Fm = F_signed_iv_f(ma, mb); a2 = phi_prime_signed_arb(F2A(ma)).union(phi_prime_signed_arb(F2A(mb))); a = a2.sqrt()
            Dd = D_signed_iv_f(da, db); Fd = F_signed_iv_f(da, db)
            Vm = Dm - Dd - phim * (dbx - mbx)
            val = arb(2) * a * (dbx - mbx) * (Fd - Fm) - arb(1)/arb(2) * a2 * ((dbx - mbx)**2) - arb(3) * Vm + C4 * ((dbx - mbx)**4)
            if val > 0:
                return
            # Centered form when interior to (-1, 1) (zero wrapping!):
            if da > -1 and db < 1:
                mm = (ma + mb) / 2; dm = (da + db) / 2
                f_mid = eval_Psi_C4_pt(mm, dm)
                if f_mid > 0:
                    dm_iv = dbx - mbx; dF_iv = Fd - Fm
                    Fp_d = phi_prime_signed_arb(dbx).sqrt()
                    phi_d = phi_signed_arb(F2A(da)).union(phi_signed_arb(F2A(db)))
                    _, p2_m, _, _ = phi_derivs(mbx)
                    ap = p2_m / (arb(2) * a)
                    dg_dd = arb(2) * a * dF_iv + arb(2) * a * dm_iv * Fp_d - a2 * dm_iv - arb(3) * (phi_d - phim) + arb(4) * C4 * (dm_iv**3)
                    dg_dm = arb(2) * ap * dm_iv * dF_iv - arb(2) * a * dF_iv - a * ap * (dm_iv**2) + arb(2) * a2 * dm_iv - arb(4) * C4 * (dm_iv**3)
                    if (f_mid - abs(dg_dd) * F2A((db - da) / 2) - abs(dg_dm) * F2A((mb - ma) / 2)) > 0:
                        return
            if dep >= 20:
                raise AssertionError(f"Stage3 C4 away failed on m=[{float(ma):.4f},{float(mb):.4f}], d=[{float(da):.4f},{float(db):.4f}]: val={val}")
            if (db - da) >= (mb - ma):
                dm = (da + db) / 2
                chk_away(ma, mb, da, dm, dep + 1); chk_away(ma, mb, dm, db, dep + 1)
            else:
                mm = (ma + mb) / 2
                chk_away(ma, mm, da, db, dep + 1); chk_away(mm, mb, da, db, dep + 1)
        for k in range(-32, 32):
            da = Fraction(k, 32); db = Fraction(k + 1, 32)
            if da < nb_lo:
                chk_away(ma_f, mb_f, da, min(db, nb_lo))
            if db > nb_hi:
                chk_away(ma_f, mb_f, max(da, nb_hi), db)

    def certify_Psi_plus_C3(ma_f: Fraction, mb_f: Fraction, C3: arb):
        """Certify Psi_{s1}(d; m) + C3*E_3((1-d)/2; (1-m)/2) >= 0 for ALL m in [ma, mb], d in [-1, 1]."""
        r_nb = Fraction(1, 32) if mb_f <= Fraction(80, 100) else Fraction(1, 64)
        nb_lo = max(Fraction(-31, 32), ma_f - r_nb)
        nb_hi = min(Fraction(31, 32), mb_f + r_nb)
        # Near d = m: g(m) = g'(m) = 0, and g''(d) = Psi_s1''(d; m) + (3/4)*C3*(1 - d) > 0!
        def chk2(ma, mb, da, db, dep=0):
            dbx = iv(da, db)
            val = Psi_s1_2nd(dbx, iv(ma, mb)) + (arb(3)/arb(4)) * C3 * (arb(1) - dbx)
            if val > 0:
                return
            if dep >= 12:
                raise AssertionError(f"Stage3 C3 g2 failed on m=[{ma},{mb}], d=[{da},{db}]: val={val}")
            if (db - da) >= (mb - ma):
                dm = (da + db) / 2
                chk2(ma, mb, da, dm, dep + 1); chk2(ma, mb, dm, db, dep + 1)
            else:
                mm = (ma + mb) / 2
                chk2(ma, mm, da, db, dep + 1); chk2(mm, mb, da, db, dep + 1)
        chk2(ma_f, mb_f, nb_lo, nb_hi)

        def eval_Psi_C3_pt(mf: Fraction, df: Fraction) -> arb:
            m_a = F2A(mf); d_a = F2A(df)
            a2 = phi_prime_signed_arb(m_a); a = a2.sqrt()
            Vm = D_signed_arb(m_a) - D_signed_arb(d_a) - phi_signed_arb(m_a) * (d_a - m_a)
            p_a = (arb(1) - d_a) / arb(2); c_a = (arb(1) - m_a) / arb(2)
            E3 = ((p_a - c_a)**2) * (p_a + arb(2) * c_a)
            return arb(2) * a * (d_a - m_a) * (F_signed_frac(df) - F_signed_frac(mf)) \
                   - arb(1)/arb(2) * a2 * ((d_a - m_a)**2) - arb(3) * Vm + C3 * E3

        def chk_away(ma, mb, da, db, dep=0):
            mbx = iv(ma, mb); dbx = iv(da, db)
            Dm = D_signed_iv_f(ma, mb); phim = phi_signed_arb(F2A(ma)).union(phi_signed_arb(F2A(mb)))
            Fm = F_signed_iv_f(ma, mb); a2 = phi_prime_signed_arb(F2A(ma)).union(phi_prime_signed_arb(F2A(mb))); a = a2.sqrt()
            Dd = D_signed_iv_f(da, db); Fd = F_signed_iv_f(da, db)
            Vm = Dm - Dd - phim * (dbx - mbx)
            p_iv = (arb(1) - dbx) / arb(2); c_iv = (arb(1) - mbx) / arb(2)
            E3 = ((p_iv - c_iv)**2) * (p_iv + arb(2) * c_iv)
            val = arb(2) * a * (dbx - mbx) * (Fd - Fm) - arb(1)/arb(2) * a2 * ((dbx - mbx)**2) - arb(3) * Vm + C3 * E3
            if val > 0:
                return
            if da > -1 and db < 1:
                mm = (ma + mb) / 2; dm = (da + db) / 2
                f_mid = eval_Psi_C3_pt(mm, dm)
                if f_mid > 0:
                    dm_iv = dbx - mbx; dF_iv = Fd - Fm
                    Fp_d = phi_prime_signed_arb(dbx).sqrt()
                    phi_d = phi_signed_arb(F2A(da)).union(phi_signed_arb(F2A(db)))
                    _, p2_m, _, _ = phi_derivs(mbx)
                    ap = p2_m / (arb(2) * a)
                    dg_dd = arb(2) * a * dF_iv + arb(2) * a * dm_iv * Fp_d - a2 * dm_iv - arb(3) * (phi_d - phim) - (arb(3)/arb(2)) * C3 * (p_iv**2 - c_iv**2)
                    dg_dm = arb(2) * ap * dm_iv * dF_iv - arb(2) * a * dF_iv - a * ap * (dm_iv**2) + arb(2) * a2 * dm_iv - arb(3) * C3 * c_iv * (c_iv - p_iv)
                    if (f_mid - abs(dg_dd) * F2A((db - da) / 2) - abs(dg_dm) * F2A((mb - ma) / 2)) > 0:
                        return
            if dep >= 20:
                raise AssertionError(f"Stage3 C3 away failed on m=[{float(ma):.4f},{float(mb):.4f}], d=[{float(da):.4f},{float(db):.4f}]: val={val}")
            if (db - da) >= (mb - ma):
                dm = (da + db) / 2
                chk_away(ma, mb, da, dm, dep + 1); chk_away(ma, mb, dm, db, dep + 1)
            else:
                mm = (ma + mb) / 2
                chk_away(ma, mm, da, db, dep + 1); chk_away(mm, mb, da, db, dep + 1)
        for k in range(-32, 32):
            da = Fraction(k, 32); db = Fraction(k + 1, 32)
            if da < nb_lo:
                chk_away(ma_f, mb_f, da, min(db, nb_lo))
            if db > nb_hi:
                chk_away(ma_f, mb_f, max(da, nb_hi), db)

    # Exact monotonicity on (0, 0.15]:
    #   Q1(rho) = (3*v(rho) - K(rho)) / rho^2 is STRICTLY DECREASING on (0, 1) (proved in W2-3)!
    #   So on ALL rho in (0, r_hi]: (3*v(rho) - K(rho)) / rho^2 >= Q1(r_hi)!
    # Divide the entire inequality by rho^2:
    #   1. Using C4:
    #      Q1(r_hi) - 0.5*a_m^2 * [4*(1 - r_lo^4)*W1_g + r_hi^4*(1 - m^2)]
    #               - 16*C4 * r_hi^2 * [(3 - 9*r_lo^2)*W1_g + 9*r_hi^2*c(1-c)]^2 > 0!
    #      (Valid on ALL (0, r_hi] simultaneously when r_lo = 0!! ZERO 0/0!!)
    #   2. Using C3 on [r_lo, r_hi] (r_lo > 0):
    #      (3*v(rho) - K(rho)) - 0.5*a_m^2 * rho^2 * [4*(1 - rho^4)*W1_g + rho^4*(1-m^2)]
    #                          - C3 * (c^{3/(1+2*rho^2)} - c^3) > 0!
    # Frozen exact-rational (m_a, m_b, C4, C3) slices covering [0.54, 0.908] contiguously;
    # every C4 (and every needed C3) is certified from scratch in flint.arb below!
    STAGE3_SLICES = [
        (Fraction(27, 50), Fraction(833, 1500), Fraction(2, 5), Fraction(1, 20)),
        (Fraction(833, 1500), Fraction(214, 375), Fraction(41, 100), Fraction(3, 50)),
        (Fraction(214, 375), Fraction(293, 500), Fraction(11, 25), Fraction(2, 25)),
        (Fraction(293, 500), Fraction(451, 750), Fraction(47, 100), Fraction(1, 10)),
        (Fraction(451, 750), Fraction(37, 60), Fraction(51, 100), Fraction(13, 100)),
        (Fraction(37, 60), Fraction(79, 125), Fraction(14, 25), Fraction(17, 100)),
        (Fraction(79, 125), Fraction(971, 1500), Fraction(31, 50), Fraction(11, 50)),
        (Fraction(971, 1500), Fraction(497, 750), Fraction(7, 10), Fraction(7, 25)),
        (Fraction(497, 750), Fraction(339, 500), Fraction(81, 100), Fraction(7, 20)),
        (Fraction(339, 500), Fraction(52, 75), Fraction(47, 50), Fraction(43, 100)),
        (Fraction(52, 75), Fraction(1063, 1500), Fraction(111, 100), Fraction(27, 50)),
        (Fraction(1063, 1500), Fraction(181, 250), Fraction(67, 50), Fraction(17, 25)),
        (Fraction(181, 250), Fraction(1109, 1500), Fraction(41, 25), Fraction(21, 25)),
        (Fraction(1109, 1500), Fraction(283, 375), Fraction(41, 20), Fraction(21, 20)),
        (Fraction(283, 375), Fraction(77, 100), Fraction(13, 5), Fraction(33, 25)),
        (Fraction(77, 100), Fraction(589, 750), Fraction(337, 100), Fraction(83, 50)),
        (Fraction(589, 750), Fraction(1201, 1500), Fraction(89, 20), Fraction(211, 100)),
        (Fraction(1201, 1500), Fraction(102, 125), Fraction(601, 100), Fraction(271, 100)),
        (Fraction(102, 125), Fraction(1247, 1500), Fraction(417, 50), Fraction(353, 100)),
        (Fraction(1247, 1500), Fraction(127, 150), Fraction(1191, 100), Fraction(467, 100)),
        (Fraction(127, 150), Fraction(431, 500), Fraction(1763, 100), Fraction(631, 100)),
        (Fraction(431, 500), Fraction(329, 375), Fraction(681, 25), Fraction(877, 100)),
        (Fraction(329, 375), Fraction(1339, 1500), Fraction(1111, 25), Fraction(1263, 100)),
        (Fraction(1339, 1500), Fraction(227, 250), Fraction(3891, 50), Fraction(1909, 100)),
    ]
    assert STAGE3_SLICES[0][0] == Fraction(54, 100) and STAGE3_SLICES[-1][1] == Fraction(908, 1000)
    for jm in range(len(STAGE3_SLICES)):
        ma_f, mb_f, C4_f, C3_f = STAGE3_SLICES[jm]
        assert ma_f < mb_f and C4_f > 0 and C3_f > 0
        if jm > 0:
            assert STAGE3_SLICES[jm - 1][1] == ma_f, "Non-contiguous STAGE3_SLICES!"

    for (ma_f, mb_f, C4_f, C3_f) in STAGE3_SLICES:
        cb_f = (1 - ma_f) / 2
        C4_a = F2A(C4_f); C3_a = F2A(C3_f)

        # Certify C4 pointwise (always needed for the analytic rho -> 0+ bottom strip!)
        certify_Psi_plus_C4(ma_f, mb_f, C4_a)

        # Check up to what r_cut in [0.05, 0.15] pure C4 works on (0, r_cut]:
        W1_hi = B_pt(cb_f)**2
        a2_hi = phi_prime_signed_arb(F2A(mb_f))
        one_minus_m2_hi = arb(1) - F2A(ma_f)**2
        v_tot_hi = F2A(cb_f) * (arb(1) - F2A(cb_f))

        def C4_passes_on(r_lo_f: Fraction, r_hi_f: Fraction) -> bool:
            r_hi = F2A(r_hi_f); r_lo = F2A(r_lo_f)
            Q1_lb = (arb(3) * v_drop_arb(r_hi) - K_flow_arb(r_hi)) / (r_hi**2)
            var_do_div_r2 = arb(4) * (arb(1) - r_lo**4) * W1_hi + (r_hi**4) * one_minus_m2_hi
            v2_div_r2 = (arb(3) - arb(9) * r_lo**2) * W1_hi + arb(9) * (r_hi**2) * v_tot_hi
            marg = Q1_lb - arb(1)/arb(2) * a2_hi * var_do_div_r2 - arb(16) * C4_a * (r_hi**2) * (v2_div_r2**2)
            return bool(marg > 0)

        # First certify (0, 0.12] via C4!
        if C4_passes_on(Fraction(0, 1), Fraction(12, 100)):
            continue
        must_pos(arb(1) if C4_passes_on(Fraction(0, 1), Fraction(5, 100)) else arb(-1),
                 f"Stage3 C4 (0, 0.05] at m=[{float(ma_f):.3f},{float(mb_f):.3f}]")

        # For [0.05, 0.12]: certify C3 pointwise too, then check (C4 OR C3) on 4 m-sub-slices x sub-intervals of [0.05, 0.12]!
        certify_Psi_plus_C3(ma_f, mb_f, C3_a)
        def cover_rho_05_12(rl_f: Fraction, rh_f: Fraction, ma_s: Fraction, mb_s: Fraction, dep=0):
            cb_s = (1 - ma_s) / 2
            W1_s = B_pt(cb_s)**2
            a2_s = phi_prime_signed_arb(F2A(mb_s))
            om2_s = arb(1) - F2A(ma_s)**2
            vt_s = F2A(cb_s) * (arb(1) - F2A(cb_s))
            r_hi = F2A(rh_f); r_lo = F2A(rl_f)
            Q1_lb = (arb(3) * v_drop_arb(r_hi) - K_flow_arb(r_hi)) / (r_hi**2)
            var_do_div_r2 = arb(4) * (arb(1) - r_lo**4) * W1_s + (r_hi**4) * om2_s
            v2_div_r2 = (arb(3) - arb(9) * r_lo**2) * W1_s + arb(9) * (r_hi**2) * vt_s
            if (Q1_lb - arb(1)/arb(2) * a2_s * var_do_div_r2 - arb(16) * C4_a * (r_hi**2) * (v2_div_r2**2)) > 0:
                return
            lhs_lo = Q1_lb * (r_lo**2)
            var_do_hi = (r_hi**2) * var_do_div_r2
            # Exact monotonicity of c^{3/p3} - c^3 on (0, cb_s]:
            p3 = arb(1) + arb(2) * (r_hi**2)
            cb_a = F2A(cb_s)
            E3_ub = cb_a**(arb(3) / p3) - cb_a**3
            marg3 = lhs_lo - arb(1)/arb(2) * a2_s * var_do_hi - C3_a * E3_ub
            if marg3 > 0:
                return
            if dep >= 10:
                raise AssertionError(f"Stage3 [0.05,0.12] failed at m=[{float(ma_s):.4f},{float(mb_s):.4f}], r=[{float(rl_f):.4f},{float(rh_f):.4f}]: marg3={marg3}")
            if (mb_s - ma_s) >= (rh_f - rl_f):
                mm_s = (ma_s + mb_s) / 2
                cover_rho_05_12(rl_f, rh_f, ma_s, mm_s, dep + 1)
                cover_rho_05_12(rl_f, rh_f, mm_s, mb_s, dep + 1)
            else:
                rm_f = (rl_f + rh_f) / 2
                cover_rho_05_12(rl_f, rm_f, ma_s, mb_s, dep + 1)
                cover_rho_05_12(rm_f, rh_f, ma_s, mb_s, dep + 1)

        cover_rho_05_12(Fraction(5, 100), Fraction(12, 100), ma_f, mb_f)
    print(f"  [PASS] ALL rho in (0, 0.12] x m in [0.54, 0.908] certified in {time.time()-t0:.2f}s!\n")

# ==============================================================================
# STAGE 4: Certify ALL 2D Even-Odd Dual Certificates in `certs/midband_duals.json`
# ==============================================================================
def delta_FH_smooth_arb(tau_lo: arb, tau_hi, beta_cap: arb, sig: arb, u_max: arb) -> arb:
    """
    Rigorous arb upper bound on delta_FH_smooth(tau, beta; sig, u_max) for ALL tau in [tau_lo, tau_hi]
    (or [tau_lo, +inf) if tau_hi is None), with tau_lo >= 0, and ALL beta in (0, beta_cap].
    Analytic 2-line monotonicity facts (zero interval wrapping!):
      1. smooth_gap(tau) = E[(s Z - tau)_+] - E[(Z - tau)_+] has d/dtau = Phi(tau/s) - Phi(tau) <= 0 on [0, +inf),
         so max_{tau >= tau_lo} smooth_gap(tau) = smooth_gap(tau_lo).
      2. lead_t2(z) = (1 - z^2)*phi(z)/s^3 has d/dz = z(z^2 - 3)*phi(z)/s^3 (<= 0 on [0, sqrt(3)], >= 0 on [sqrt(3), +inf)),
         so it is quasiconvex on [0, +inf) and its max on [z_lo, z_hi] is max(lead_t2(z_lo), lead_t2(z_hi)) (with lead_t2(+inf) = 0).
    """
    assert bool(tau_lo >= arb(0)), f"FH smooth tau_lo < 0: {tau_lo}"
    must_pos(u_max, "FH smooth u_max > 0")
    must_lt(u_max, PI / arb(2), "FH smooth u_max < pi/2")
    must_pos(sig, "FH smooth sig > 0")
    must_pos(beta_cap, "FH smooth beta_cap > 0")
    s = (arb(1) + sig**2).sqrt()
    z_lo = tau_lo / s
    sg_s = s * phi_gauss_arb(z_lo) - tau_lo * (arb(1) - Phi_arb(z_lo))
    sg_1 = phi_gauss_arb(tau_lo) - tau_lo * (arb(1) - Phi_arb(tau_lo))
    smooth_gap = sg_s - sg_1

    kappa6 = (-(u_max.cos().log()) - arb(1)/arb(2) * (u_max**2) - (u_max**4) / arb(12)) / (u_max**6)
    T1 = u_max / beta_cap.sqrt()
    T = PI / (arb(2) * beta_cap.sqrt())
    must_pos(s * T1 - arb(2), "FH smooth s*T1 > 2 for tail monotonicity")
    eT1 = (-(s**2) * (T1**2) / arb(2)).exp()
    eT = (-(s**2) * (T**2) / arb(2)).exp()
    l_lo = (arb(1) - z_lo**2) * phi_gauss_arb(z_lo) / (s**3)
    if tau_hi is None:
        lead_t2 = l_lo.max(arb(0))
    else:
        z_hi = tau_hi / s
        l_hi = (arb(1) - z_hi**2) * phi_gauss_arb(z_hi) / (s**3)
        lead_t2 = l_lo.max(l_hi)
    tail_t2 = (T1 / (s**2) + arb(1) / ((s**4) * T1)) * eT1 / PI
    c_B = kappa6 * beta_cap * (arb(3) / ((s**5) * SQRT2PI))
    c_S4_sq = arb(15) / (arb(288) * (s**7) * SQRT2PI)
    alpha_s = ((sig**2) / (arb(2) * (s**2))) * (PI**2) / beta_cap
    shift = ((sig**2) / (s**2)) * PI
    sd = beta_cap.sqrt() / s
    edges_frac = [Fraction(-1, 2), Fraction(-7, 20), Fraction(-11, 50), Fraction(-1, 10),
                  Fraction(0, 1), Fraction(3, 20), Fraction(1, 2)]
    E_inv_u2 = arb(0)
    for i in range(6):
        a = F2A(edges_frac[i]) * PI
        b = F2A(edges_frac[i + 1]) * PI
        prob = Phi_arb((b + shift) / sd) - Phi_arb((a + shift) / sd)
        E_inv_u2 = E_inv_u2 + prob / ((PI + a)**2)
    k1_bound = E_inv_u2 * (-alpha_s).exp()
    c_tail_cos = ((arb(2) / PI).sqrt() / s) * (k1_bound + (arb(1)/arb(2) - arb(4) / (PI**2)) * (arb(-4) * alpha_s).exp())
    c_const = (eT1 / ((s**2) * (T1**3)) + arb(2) * eT / ((s**2) * (T**3))) / PI
    c_S4 = (lead_t2 + tail_t2) / arb(12) + c_B
    return smooth_gap + c_const + c_tail_cos * beta_cap + arb(0).max(c_S4 * beta_cap + c_S4_sq * (beta_cap**2))

def certify_W1_box_arb(c_lo_f: Fraction, c_hi_f: Fraction, a1_pair, a2_pair, w1_mode):
    """
    Certify and return a function W1_ub_fn(cb_f) -> arb valid for ALL c in [c_lo_f, cb_f] subset [c_lo_f, c_hi_f]
    and ALL (a1, a2) in the certified box!
    """
    kind, params = w1_mode[0], w1_mode[1]
    if kind == "B":
        return lambda cb_f: (B_pt(cb_f)**2).min(F2A(cb_f) / arb(2))

    W0 = P2A(params["W0"]); slope = P2A(params["slope"])
    assert P2F(params["slope"]) >= Fraction(0, 1), f"FH linear W_cap slope < 0: {params['slope']}"
    a1_lo_f, a1_hi_f = P2F(a1_pair[0]), P2F(a1_pair[1])
    a1_hi = F2A(a1_hi_f)

    if kind == "FH0":
        sig = P2A(params["sig"]); um = P2A(params["um"])
        N_c = 8 if c_hi_f > c_lo_f else 1
        dc = (c_hi_f - c_lo_f) / N_c
        for k in range(N_c):
            ck_lo = c_lo_f + k * dc
            ck_hi = c_lo_f + (k + 1) * dc
            Wk = W0 + slope * F2A(ck_lo - c_lo_f)
            must_pos(Wk, "FH0 Wk > 0")
            bk = (a1_hi**2) / Wk
            t_lo = -Phi_inv_frac(ck_hi)
            t_hi = -Phi_inv_frac(ck_lo)
            d = delta_FH_smooth_arb(t_lo, t_hi, bk, sig, um)
            must_lt(I_gauss_frac(ck_hi) + d, Wk.sqrt(), f"FH0 W_cap failed on c=[{float(ck_lo):.4f},{float(ck_hi):.4f}]")
        return lambda cb_f: (W0 + slope * F2A(cb_f - c_lo_f)).min(B_pt(cb_f)**2).min(F2A(cb_f) / arb(2))

    elif kind == "FH1":
        a2_hi_f = P2F(a2_pair[1]); a2_hi = F2A(a2_hi_f)
        sig0 = P2A(params["sig0"]); um0 = P2A(params["um0"])
        sig1 = P2A(params["sig1"]); um1 = P2A(params["um1"])
        N_c = 4 if c_hi_f > c_lo_f else 1
        N_a1 = 8 if a1_hi_f > a1_lo_f else 1
        dc = (c_hi_f - c_lo_f) / N_c
        da = (a1_hi_f - a1_lo_f) / N_a1
        for k in range(N_c):
            ck_lo = c_lo_f + k * dc
            ck_hi = c_lo_f + (k + 1) * dc
            Wk = W0 + slope * F2A(ck_lo - c_lo_f)
            for j in range(N_a1):
                aj_lo = a1_lo_f + j * da
                aj_hi = a1_lo_f + (j + 1) * da
                Wp_kj = Wk - F2A(aj_hi)**2
                must_pos(Wp_kj, "FH1 Wp_kj > 0")
                bp_kj = (a2_hi**2) / Wp_kj
                c0_hi = max(Fraction(0, 1), ck_hi - aj_lo)
                c0_lo = max(Fraction(0, 1), ck_lo - aj_hi)
                c1_raw_hi = ck_hi + aj_hi
                c1_raw_lo = ck_lo + aj_lo
                c1_hi = min(Fraction(1, 2), c1_raw_hi)
                c1_lo = min(c1_raw_lo, Fraction(1, 1) - c1_raw_hi) if c1_raw_hi > Fraction(1, 2) else c1_raw_lo
                assert c1_lo > 0, f"FH1 c1_lo <= 0: {c1_lo}"
                t1_lo = -Phi_inv_frac(c1_hi)
                t1_hi = -Phi_inv_frac(c1_lo)
                ub1 = I_gauss_frac(c1_hi) + delta_FH_smooth_arb(t1_lo, t1_hi, bp_kj, sig1, um1)
                if c0_hi == 0:
                    ub0 = arb(0)
                else:
                    t0_lo = -Phi_inv_frac(c0_hi)
                    t0_hi = (-Phi_inv_frac(c0_lo)) if c0_lo > 0 else None
                    ub0 = I_gauss_frac(c0_hi) + delta_FH_smooth_arb(t0_lo, t0_hi, bp_kj, sig0, um0)
                must_lt((ub0 + ub1) / arb(2), Wp_kj.sqrt(),
                        f"FH1 W_cap failed on c=[{float(ck_lo):.4f},{float(ck_hi):.4f}], a1=[{float(aj_lo):.4f},{float(aj_hi):.4f}]")
        return lambda cb_f: (W0 + slope * F2A(cb_f - c_lo_f)).min(B_pt(cb_f)**2).min(F2A(cb_f) / arb(2))

    elif kind == "B2":
        a2_lo_f, a2_hi_f = P2F(a2_pair[0]), P2F(a2_pair[1])
        # Certify a1^2 + a2^2 + (0.25*(B(p00) + B(p01) + B(p10) + B(p11)))^2 < W0 + slope*(c - c_lo)
        # for ALL feasible (c, a1, a2, t) using exact global concavity of B(p) on [0, 1]:
        #   B(p) <= B(m) + B'(m)*(p - m) for any m in (0, 1)\{1/2}.
        # Summing over the 4 quadrants gives an affine upper bound S_aff(c, a1, a2, t) >= sum B(p_ij) >= 0;
        # then a1^2 + a2^2 + (S_aff/4)^2 - W0 - slope*(c - c_lo) is CONVEX in (c, a1, a2, t),
        # so its exact max over any 4D box is achieved at the box vertices!
        def B_tan(mf: Fraction):
            # Exact tangent (B(m), B'(m)) at m in (0, 1) \ {1/2}
            if mf <= 0: mf = Fraction(1, 1000000)
            elif mf >= 1: mf = Fraction(999999, 1000000)
            elif mf == Fraction(1, 2): mf = Fraction(499999, 1000000)
            bv = B_pt(mf)
            if mf < Fraction(1, 2):
                bp = -Phi_inv_frac(mf / W_F) + SIN_A * PI * (PI * F2A(mf)).cos()
            else:
                bp = Phi_inv_frac((Fraction(1, 1) - mf) / W_F) + SIN_A * PI * (PI * F2A(mf)).cos()
            return bv, bp

        def chk_b2(ca: Fraction, cb: Fraction, a1a: Fraction, a1b: Fraction, a2a: Fraction, a2b: Fraction,
                   ta: Fraction, tb: Fraction, dep: int = 0):
            a1b = min(a1b, cb)
            a2b = min(a2b, a1b)
            if a1a > a1b or a2a > a2b: return
            tl = max(ta, Fraction(0, 1), ca - 2 * a1b - a2b, ca - a1b - 2 * a2b)
            th = min(tb, cb - a1a, cb - a2a, Fraction(1, 1) - 2 * (a1a + a2a))
            if th < tl: return
            cm = (ca + cb) / 2; a1m = (a1a + a1b) / 2; a2m = (a2a + a2b) / 2; tm = (tl + th) / 2
            m00 = max(Fraction(1, 1000000), min(Fraction(999999, 1000000), tm))
            m01 = max(Fraction(1, 1000000), min(Fraction(999999, 1000000), 2 * (cm - a1m) - tm))
            m10 = max(Fraction(1, 1000000), min(Fraction(999999, 1000000), 2 * (cm - a2m) - tm))
            m11 = max(Fraction(1, 1000000), min(Fraction(999999, 1000000), 2 * (a1m + a2m) + tm))
            b00, d00 = B_tan(m00); b01, d01 = B_tan(m01); b10, d10 = B_tan(m10); b11, d11 = B_tan(m11)
            # Affine upper bound S_aff(c, a1, a2, t) = S0 + sc*c + s1*a1 + s2*a2 + st*t:
            S0 = (b00 - d00 * F2A(m00)) + (b01 - d01 * F2A(m01)) + (b10 - d10 * F2A(m10)) + (b11 - d11 * F2A(m11))
            sc = arb(2) * (d01 + d10)
            s1 = arb(2) * (d11 - d01)
            s2 = arb(2) * (d11 - d10)
            st = d00 - d01 - d10 + d11
            # Check all 16 vertices of [ca, cb] x [a1a, a1b] x [a2a, a2b] x [tl, th]:
            all_v_ok = True
            for cv in (ca, cb):
                cv_a = F2A(cv)
                rhs_v = W0 + slope * (cv_a - F2A(c_lo_f))
                for a1v in (a1a, a1b):
                    a1_a = F2A(a1v)
                    for a2v in (a2a, a2b):
                        a2_a = F2A(a2v)
                        for tv in (tl, th):
                            S_v = S0 + sc * cv_a + s1 * a1_a + s2 * a2_a + st * F2A(tv)
                            lhs_v = a1_a * a1_a + a2_a * a2_a + (S_v / arb(4))**2
                            if not (lhs_v < rhs_v):
                                all_v_ok = False; break
                        if not all_v_ok: break
                    if not all_v_ok: break
                if not all_v_ok: break
            if all_v_ok:
                return
            if dep >= 14:
                raise AssertionError(f"B2 W_cap failed on c=[{float(ca):.4f},{float(cb):.4f}], a1=[{float(a1a):.4f},{float(a1b):.4f}], a2=[{float(a2a):.4f},{float(a2b):.4f}], t=[{float(tl):.5f},{float(th):.5f}]")
            # Split the axis with largest width (preferring t when near 0):
            wc = cb - ca; w1 = a1b - a1a; w2 = a2b - a2a; wt = th - tl
            if tl == 0 and wt > Fraction(1, 20000):
                tmid = th / 4
                chk_b2(ca, cb, a1a, a1b, a2a, a2b, tl, tmid, dep + 1)
                chk_b2(ca, cb, a1a, a1b, a2a, a2b, tmid, th, dep + 1)
            elif wt >= wc and wt >= w1 and wt >= w2:
                chk_b2(ca, cb, a1a, a1b, a2a, a2b, tl, tm, dep + 1)
                chk_b2(ca, cb, a1a, a1b, a2a, a2b, tm, th, dep + 1)
            elif wc >= w1 and wc >= w2:
                chk_b2(ca, cm, a1a, a1b, a2a, a2b, tl, th, dep + 1)
                chk_b2(cm, cb, a1a, a1b, a2a, a2b, tl, th, dep + 1)
            elif w1 >= w2:
                chk_b2(ca, cb, a1a, a1m, a2a, a2b, tl, th, dep + 1)
                chk_b2(ca, cb, a1m, a1b, a2a, a2b, tl, th, dep + 1)
            else:
                chk_b2(ca, cb, a1a, a1b, a2a, a2m, tl, th, dep + 1)
                chk_b2(ca, cb, a1a, a1b, a2m, a2b, tl, th, dep + 1)
        chk_b2(c_lo_f, c_hi_f, a1_lo_f, a1_hi_f, a2_lo_f, a2_hi_f, Fraction(0, 1), c_hi_f, 0)
        return lambda cb_f: (W0 + slope * F2A(cb_f - c_lo_f)).min(B_pt(cb_f)**2).min(F2A(cb_f) / arb(2))
    raise AssertionError(f"Unknown w1_mode {w1_mode}")

RHC_QS_F = [Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)]
FHC_QS_F = [Fraction(2, 1), Fraction(3, 1), Fraction(4, 1)]
RHC_QS_A = [F2A(q) for q in RHC_QS_F]
FHC_QS_A = [F2A(q) for q in FHC_QS_F]

def safe_pow_arb(x: arb, exp_a: arb) -> arb:
    """Rigorous arb enclosure of x^exp_a for x >= 0 (handling interval containing 0 cleanly!)."""
    if x > 0:
        return x**exp_a
    if x <= 0:
        return arb(0)
    # x straddles 0: [0, x_hi] -> [0, x_hi^exp]
    return arb(0).union(arb(x.upper())**exp_a)

ARB_0 = arb(0)
ARB_1 = arb(1)
ARB_2 = arb(2)
ARB_HALF = arb(1) / arb(2)

P_PT_CACHE = {}
def get_p_pt_data(pf: Fraction):
    """Cached exact arb values at rational pf in [0, 1] keyed by native (num, den) ints."""
    key = (pf.numerator, pf.denominator)
    d = P_PT_CACHE.get(key)
    if d is not None:
        return d
    p = F2A(pf); omp = ARB_1 - p
    s1v = s1_pt(p)
    Fv = F_of_p_frac(pf)
    if pf.numerator == 0:
        p14 = ARB_0; p12 = ARB_0; p34 = ARB_0; p2 = ARB_0; p3 = ARB_0; p4 = ARB_0
    else:
        p12 = p.sqrt(); p14 = p12.sqrt(); p34 = p12 * p14
        p2 = p * p; p3 = p2 * p; p4 = p2 * p2
    if pf.numerator == pf.denominator:
        q14 = ARB_0; q12 = ARB_0; q34 = ARB_0; q2 = ARB_0; q3 = ARB_0; q4 = ARB_0
    else:
        q12 = omp.sqrt(); q14 = q12.sqrt(); q34 = q12 * q14
        q2 = omp * omp; q3 = q2 * omp; q4 = q2 * q2
    d = (p, s1v, Fv, (p14, q14, p12, q12, p34, q34), (p2, q2, p3, q3, p4, q4))
    P_PT_CACHE[key] = d
    return d

def eval_L_2d_box(pa: Fraction, pb: Fraction, qa: Fraction, qb: Fraction,
                  r_lo_sq: arb, obj_spec, lam0: arb, lam1: arb, lam2: arb, nu_active) -> arb:
    """
    Rigorous arb enclosure of L(p, q) on [pa, pb] x [qa, qb] (with p <= q):
      L(p, q) = obj(p, q) - lam0 - lam1*P_avg - lam2*S_avg + sum_{(i, w)} w * phi_i(p, q).
    """
    da = get_p_pt_data(pa); db = get_p_pt_data(pb)
    ea = get_p_pt_data(qa); eb = get_p_pt_data(qb)
    p = da[0].union(db[0]); q = ea[0].union(eb[0])
    P_avg = (p + q) / arb(2)
    P_odd = (p - q) / arb(2)
    half_f = Fraction(1, 2)
    sp = da[1].union(db[1]) if (pb <= half_f or pa >= half_f) else da[1].union(db[1]).union(SQRT2 - arb(1))
    sq = ea[1].union(eb[1]) if (qb <= half_f or qa >= half_f) else ea[1].union(eb[1]).union(SQRT2 - arb(1))
    S_avg = (sp + sq) / arb(2)

    need_F = (obj_spec[0] in ("F_cap", "energy")) or any(i >= 17 for (i, _) in nu_active)
    if need_F:
        Fp = da[2].union(db[2])
        Fq = ea[2].union(eb[2])
        F_even = (Fp + Fq) / arb(2)
        F_odd = (Fp - Fq) / arb(2)

    if obj_spec[0] == "infeas":
        val = S_avg
    elif obj_spec[0] == "F_cap":
        val = obj_spec[1] * F_even
    elif obj_spec[0] == "energy":
        ma, mb, go, bo, alpha = obj_spec[1]
        even_part = arb(2) * (F_even - ma) * (F_even - mb)
        if bo == 0:
            odd_part = go * sq_arb(F_odd)
        else:
            odd_part = go * sq_arb(F_odd) - bo * sq_arb(F_odd - alpha * P_odd)
        val = even_part + odd_part
    else:
        raise AssertionError(f"Unknown obj_spec {obj_spec}")

    val = val - lam0 - lam1 * P_avg
    if lam2 != 0:
        val = val - lam2 * S_avg

    P_avg_sq = None; P_odd_sq = None
    for (idx, w) in nu_active:
        if idx <= 4:
            if P_avg_sq is None:
                P_avg_sq = sq_arb(P_avg)
                P_odd_sq = sq_arb(P_odd)
            if idx == 0: phi_v = P_odd_sq
            elif idx == 1: phi_v = P_avg_sq + P_odd_sq
            elif idx == 2: phi_v = P_avg_sq + r_lo_sq * P_odd_sq
            elif idx == 3: phi_v = r_lo_sq * P_avg_sq + P_odd_sq
            elif idx == 4: phi_v = P_avg_sq - P_odd_sq
        elif idx <= 10:
            k = idx - 5
            phi_v = -arb(1)/arb(2) * (da[3][k].union(db[3][k]) + ea[3][k].union(eb[3][k]))
        elif idx <= 16:
            k = idx - 11
            phi_v = arb(1)/arb(2) * (da[4][k].union(db[4][k]) + ea[4][k].union(eb[4][k]))
        elif idx == 17:
            phi_v = F_even
        elif idx == 18:
            phi_v = -F_even
        else:
            raise AssertionError(f"Bad idx {idx}")
        val = val + w * phi_v
    return val

def eval_L_pt(pf: Fraction, qf: Fraction, r_lo_sq: arb, obj_spec, lam0: arb, lam1: arb, lam2: arb, nu_active) -> arb:
    """Zero-wrapping cached point evaluation of L(p, q) at exact rational (pf, qf)."""
    dp = get_p_pt_data(pf); dq = get_p_pt_data(qf)
    p = dp[0]; q = dq[0]
    P_avg = (p + q) / arb(2); P_odd = (p - q) / arb(2)
    S_avg = (dp[1] + dq[1]) / arb(2)
    need_F = (obj_spec[0] in ("F_cap", "energy")) or any(i >= 17 for (i, _) in nu_active)
    if need_F:
        Fp = dp[2]; Fq = dq[2]
        F_even = (Fp + Fq) / arb(2); F_odd = (Fp - Fq) / arb(2)
    if obj_spec[0] == "infeas": val = S_avg
    elif obj_spec[0] == "F_cap": val = obj_spec[1] * F_even
    else:
        ma, mb, go, bo, alpha = obj_spec[1]
        val = arb(2) * (F_even - ma) * (F_even - mb) + go * (F_odd * F_odd)
        if bo != 0: val = val - bo * ((F_odd - alpha * P_odd) * (F_odd - alpha * P_odd))
    val = val - lam0 - lam1 * P_avg
    if lam2 != 0: val = val - lam2 * S_avg
    P_avg_sq = P_avg * P_avg; P_odd_sq = P_odd * P_odd
    for (idx, w) in nu_active:
        if idx == 0: phi_v = P_odd_sq
        elif idx == 1: phi_v = P_avg_sq + P_odd_sq
        elif idx == 2: phi_v = P_avg_sq + r_lo_sq * P_odd_sq
        elif idx == 3: phi_v = r_lo_sq * P_avg_sq + P_odd_sq
        elif idx == 4: phi_v = P_avg_sq - P_odd_sq
        elif idx <= 10:
            k = idx - 5
            phi_v = -arb(1)/arb(2) * (dp[3][k] + dq[3][k])
        elif idx <= 16:
            k = idx - 11
            phi_v = arb(1)/arb(2) * (dp[4][k] + dq[4][k])
        elif idx == 17: phi_v = F_even
        elif idx == 18: phi_v = -F_even
        val = val + w * phi_v
    return val

IV_GRAD_CACHE = {}
def get_coord_derivs(xa: Fraction, xb: Fraction, mode: int):
    key = (xa.numerator, xa.denominator, xb.numerator, xb.denominator, mode)
    res = IV_GRAD_CACHE.get(key)
    if res is not None:
        return res
    da = get_p_pt_data(xa); db = get_p_pt_data(xb)
    same = (xa.numerator == xb.numerator and xa.denominator == xb.denominator)
    x_iv = da[0] if same else da[0].union(db[0])
    if mode == 0:
        dx = ARB_1
        dF = ARB_2 * phi_prime_signed_arb(ARB_2 * x_iv - ARB_1).sqrt()
        omx = ARB_1 - x_iv
        ds1 = ARB_HALF * (x_iv.rsqrt() - omx.rsqrt())
        dr = (
            (arb(1)/arb(4)) * (x_iv**(arb(-3)/arb(4))), -(arb(1)/arb(4)) * (omx**(arb(-3)/arb(4))),
            ARB_HALF * x_iv.rsqrt(), -ARB_HALF * omx.rsqrt(),
            (arb(3)/arb(4)) * (x_iv**(arb(-1)/arb(4))), -(arb(3)/arb(4)) * (omx**(arb(-1)/arb(4))),
        )
        df = (
            ARB_2 * x_iv, -ARB_2 * omx,
            arb(3) * (x_iv * x_iv), -arb(3) * (omx * omx),
            arb(4) * (x_iv * x_iv * x_iv), -arb(4) * (omx * omx * omx),
        )
    elif mode == 1:
        u = ARB_0.union(db[3][0]) if xa.numerator == 0 else (da[3][0] if same else da[3][0].union(db[3][0]))
        u2 = u * u; u3 = u2 * u; u4 = u2 * u2; om4 = ARB_1 - u4
        dx = arb(4) * u3
        dF = ARB_2 * (ARB_1 + (u3 * u3) / (om4**(arb(3)/arb(2)))).sqrt()
        ds1 = ARB_2 * u - ARB_2 * u3 * om4.rsqrt()
        dr = (
            ARB_1, -u3 * (om4**(arb(-3)/arb(4))),
            ARB_2 * u, -ARB_2 * u3 * om4.rsqrt(),
            arb(3) * u2, -arb(3) * u3 * (om4**(arb(-1)/arb(4))),
        )
        df = (
            arb(8) * u3 * u4, -arb(8) * u3 * om4,
            arb(12) * u3 * (u4 * u4), -arb(12) * u3 * (om4 * om4),
            arb(16) * u3 * (u4 * u4 * u4), -arb(16) * u3 * (om4 * om4 * om4),
        )
    else:
        v = ARB_0.union(da[3][1]) if xb.numerator == xb.denominator else (da[3][1] if same else da[3][1].union(db[3][1]))
        v2 = v * v; v3 = v2 * v; v4 = v2 * v2; om4 = ARB_1 - v4
        dx = -arb(4) * v3
        dF = -ARB_2 * (ARB_1 + (v3 * v3) / (om4**(arb(3)/arb(2)))).sqrt()
        ds1 = ARB_2 * v - ARB_2 * v3 * om4.rsqrt()
        dr = (
            -v3 * (om4**(arb(-3)/arb(4))), ARB_1,
            -ARB_2 * v3 * om4.rsqrt(), ARB_2 * v,
            -arb(3) * v3 * (om4**(arb(-1)/arb(4))), arb(3) * v2,
        )
        df = (
            -arb(8) * v3 * om4, arb(8) * v3 * v4,
            -arb(12) * v3 * (om4 * om4), arb(12) * v3 * (v4 * v4),
            -arb(16) * v3 * (om4 * om4 * om4), arb(16) * v3 * (v4 * v4 * v4),
        )
    res = (dx, dF, ds1, dr, df)
    IV_GRAD_CACHE[key] = res
    return res

def eval_L_grad_box(pa: Fraction, pb: Fraction, qa: Fraction, qb: Fraction,
                    r_lo_sq: arb, obj_spec, lam1: arb, lam2: arb, nu_active,
                    u_mode_p: int = 0, u_mode_q: int = 0):
    """Cached rigorous arb enclosure of (dL/dx, dL/dy) on [pa, pb] x [qa, qb]."""
    da = get_p_pt_data(pa)
    same_p = (pa is pb) or (pa.numerator == pb.numerator and pa.denominator == pb.denominator)
    db = da if same_p else get_p_pt_data(pb)
    ea = get_p_pt_data(qa)
    same_q = (qa is qb) or (qa.numerator == qb.numerator and qa.denominator == qb.denominator)
    eb = ea if same_q else get_p_pt_data(qb)
    p = da[0] if same_p else da[0].union(db[0])
    q = ea[0] if same_q else ea[0].union(eb[0])
    P_avg = (p + q) * ARB_HALF; P_odd = (p - q) * ARB_HALF
    need_F = (obj_spec[0] in ("F_cap", "energy")) or any(i >= 17 for (i, _) in nu_active)
    if need_F:
        Fp = da[2] if same_p else da[2].union(db[2])
        Fq = ea[2] if same_q else ea[2].union(eb[2])
        F_even = (Fp + Fq) * ARB_HALF; F_odd = (Fp - Fq) * ARB_HALF

    dxp, dFp, ds1p, drp, dfp = get_coord_derivs(pa, pb, u_mode_p)
    dxq, dFq, ds1q, drq, dfq = get_coord_derivs(qa, qb, u_mode_q)

    d_Pavg = -lam1; d_Podd = ARB_0; d_Feven = ARB_0; d_Fodd = ARB_0; d_Savg = -lam2
    if obj_spec[0] == "infeas":
        d_Savg = d_Savg + ARB_1
    elif obj_spec[0] == "F_cap":
        d_Feven = d_Feven + obj_spec[1]
    elif obj_spec[0] == "energy":
        ma, mb, go, bo, alpha = obj_spec[1]
        d_Feven = d_Feven + ARB_2 * (ARB_2 * F_even - ma - mb)
        d_Fodd = d_Fodd + ARB_2 * go * F_odd
        if bo != 0:
            diff_o = F_odd - alpha * P_odd
            d_Fodd = d_Fodd - ARB_2 * bo * diff_o
            d_Podd = d_Podd + ARB_2 * bo * alpha * diff_o

    gp_sep = ARB_0; gq_sep = ARB_0
    for (idx, w) in nu_active:
        if idx == 0: d_Podd = d_Podd + ARB_2 * w * P_odd
        elif idx == 1:
            d_Pavg = d_Pavg + ARB_2 * w * P_avg
            d_Podd = d_Podd + ARB_2 * w * P_odd
        elif idx == 2:
            d_Pavg = d_Pavg + ARB_2 * w * P_avg
            d_Podd = d_Podd + ARB_2 * w * r_lo_sq * P_odd
        elif idx == 3:
            d_Pavg = d_Pavg + ARB_2 * w * r_lo_sq * P_avg
            d_Podd = d_Podd + ARB_2 * w * P_odd
        elif idx == 4:
            d_Pavg = d_Pavg + ARB_2 * w * P_avg
            d_Podd = d_Podd - ARB_2 * w * P_odd
        elif idx <= 10:
            k = idx - 5; hw = w * ARB_HALF
            gp_sep = gp_sep - hw * drp[k]
            gq_sep = gq_sep - hw * drq[k]
        elif idx <= 16:
            k = idx - 11; hw = w * ARB_HALF
            gp_sep = gp_sep + hw * dfp[k]
            gq_sep = gq_sep + hw * dfq[k]
        elif idx == 17: d_Feven = d_Feven + w
        elif idx == 18: d_Feven = d_Feven - w

    gp = ARB_HALF * ((d_Pavg + d_Podd) * dxp + (d_Feven + d_Fodd) * dFp + d_Savg * ds1p) + gp_sep
    gq = ARB_HALF * ((d_Pavg - d_Podd) * dxq + (d_Feven - d_Fodd) * dFq + d_Savg * ds1q) + gq_sep
    return gp, gq

IV_HESS_CACHE = {}

def get_iv_hess(pa: Fraction, pb: Fraction):
    key = (pa.numerator, pa.denominator, pb.numerator, pb.denominator)
    res = IV_HESS_CACHE.get(key)
    if res is not None:
        return res
    p = iv(pa, pb)
    om = ARB_1 - p
    Fp = F_of_p_iv(pa, pb)
    p1p, p2p, _, _ = phi_derivs(ARB_2 * p - ARB_1)
    dFp = ARB_2 * p1p.sqrt()
    ddFp = ARB_2 * p2p * p1p.rsqrt()
    dds1p = -arb(1)/arb(4) * (p**(arb(-3)/arb(2)) + om**(arb(-3)/arb(2)))
    ddrhc = (
        p**(RHC_QS_A[0] - ARB_2), om**(RHC_QS_A[0] - ARB_2),
        p**(RHC_QS_A[1] - ARB_2), om**(RHC_QS_A[1] - ARB_2),
        p**(RHC_QS_A[2] - ARB_2), om**(RHC_QS_A[2] - ARB_2),
    )
    ddfhc = (
        ARB_1, ARB_1,
        p, om,
        p * p, om * om,
    )
    res = (p, Fp, dFp, ddFp, dds1p, ddrhc, ddfhc)
    if len(IV_HESS_CACHE) < 80000:
        IV_HESS_CACHE[key] = res
    return res

def eval_L_hess_box(pa: Fraction, pb: Fraction, qa: Fraction, qb: Fraction,
                    r_lo_sq: arb, obj_spec, lam1: arb, lam2: arb, nu_active):
    """
    Rigorous arb enclosure of (H_pp, H_pq, H_qq) on interior box [pa, pb] x [qa, qb] subset (0, 1)^2.
    """
    p, Fp, dFp, ddFp, dds1p, ddrhc_p, ddfhc_p = get_iv_hess(pa, pb)
    q, Fq, dFq, ddFq, dds1q, ddrhc_q, ddfhc_q = get_iv_hess(qa, qb)
    P_odd = (p - q) / arb(2)
    need_F = (obj_spec[0] in ("F_cap", "energy")) or any(i >= 17 for (i, _) in nu_active)
    if need_F:
        F_even = (Fp + Fq) / arb(2); F_odd = (Fp - Fq) / arb(2)

    # Accumulate 2nd partials directly:
    # From S_avg = 0.5*(s1(p) + s1(q)):
    c_Savg = -lam2 + (arb(1) if obj_spec[0] == "infeas" else arb(0))
    hpp = (c_Savg / arb(2)) * dds1p
    hqq = (c_Savg / arb(2)) * dds1q
    hpq = arb(0)

    # First-order partials wrt F_even, F_odd (for ddFp, ddFq chain rule) & 2nd-order terms:
    c_Feven = arb(0); c_Fodd = arb(0)
    if obj_spec[0] == "F_cap":
        c_Feven = c_Feven + obj_spec[1]
    elif obj_spec[0] == "energy":
        ma, mb, go, bo, alpha = obj_spec[1]
        # d/dF_even = 2*(2*F_even - ma - mb), d^2/dF_even^2 = 4:
        c_Feven = c_Feven + arb(2) * (arb(2) * F_even - ma - mb)
        hpp = hpp + dFp * dFp; hqq = hqq + dFq * dFq; hpq = hpq + dFp * dFq
        # go * F_odd^2: d/dF_odd = 2*go*F_odd, d^2/dF_odd^2 = 2*go:
        c_Fodd = c_Fodd + arb(2) * go * F_odd
        g2 = go / arb(2)
        hpp = hpp + g2 * (dFp * dFp); hqq = hqq + g2 * (dFq * dFq); hpq = hpq - g2 * (dFp * dFq)
        if bo != 0:
            # -bo * (F_odd - alpha*P_odd)^2:
            diff_o = F_odd - alpha * P_odd
            c_Fodd = c_Fodd - arb(2) * bo * diff_o
            # d/dp (F_odd - alpha*P_odd) = 0.5*(dFp - alpha), d/dq = 0.5*(-dFq + alpha)
            up = dFp - alpha; uq = -dFq + alpha
            b2 = bo / arb(2)
            hpp = hpp - b2 * (up * up); hqq = hqq - b2 * (uq * uq); hpq = hpq - b2 * (up * uq)

    for (idx, w) in nu_active:
        if idx == 0:
            w2 = w / arb(2)
            hpp = hpp + w2; hqq = hqq + w2; hpq = hpq - w2
        elif idx == 1:
            hpp = hpp + w; hqq = hqq + w
        elif idx == 2:
            wp = arb(1)/arb(2) * (arb(1) + r_lo_sq) * w
            wm = arb(1)/arb(2) * (arb(1) - r_lo_sq) * w
            hpp = hpp + wp; hqq = hqq + wp; hpq = hpq + wm
        elif idx == 3:
            wp = arb(1)/arb(2) * (arb(1) + r_lo_sq) * w
            wm = arb(1)/arb(2) * (r_lo_sq - arb(1)) * w
            hpp = hpp + wp; hqq = hqq + wp; hpq = hpq + wm
        elif idx == 4:
            hpq = hpq + w
        elif idx <= 10:
            k = idx - 5; qe = RHC_QS_A[k // 2]; fac = -(w / arb(2)) * qe * (qe - arb(1))
            hpp = hpp + fac * ddrhc_p[k]; hqq = hqq + fac * ddrhc_q[k]
        elif idx <= 16:
            k = idx - 11; qe = FHC_QS_A[k // 2]; fac = (w / arb(2)) * qe * (qe - arb(1))
            hpp = hpp + fac * ddfhc_p[k]; hqq = hqq + fac * ddfhc_q[k]
        elif idx == 17: c_Feven = c_Feven + w
        elif idx == 18: c_Feven = c_Feven - w

    if need_F:
        hpp = hpp + arb(1)/arb(2) * (c_Feven + c_Fodd) * ddFp
        hqq = hqq + arb(1)/arb(2) * (c_Feven - c_Fodd) * ddFq
    return hpp, hpq, hqq

SMOOTH_MID_CACHE = {}

def smooth_mid_rad_cached(xa: Fraction, xb: Fraction):
    """Cached (mode, xm_f, rad_arb, rad_mid_fl, lin_mid_f, lin_rad_arb) keyed by native int tuple."""
    key = (xa.numerator, xa.denominator, xb.numerator, xb.denominator)
    res = SMOOTH_MID_CACHE.get(key)
    if res is not None:
        return res
    lin_mid = (xa + xb) / 2
    lin_rad = F2A((xb - xa) / 2)
    if xb.numerator * 8 <= xb.denominator:
        ua = ARB_0 if xa.numerator == 0 else F2A(xa)**(arb(1)/arb(4))
        ub = F2A(xb)**(arb(1)/arb(4))
        if xa.numerator == 0:
            xm_f = xb / 16
        else:
            um_fl = 0.5 * (float(xa)**0.25 + float(xb)**0.25)
            xm_f = None
            for denom in (64, 256, 1024, 4096, 16384, 65536):
                cand = Fraction(round(um_fl * denom), denom)**4
                if xa < cand < xb:
                    xm_f = cand; break
            if xm_f is None:
                xm_f = lin_mid
        um = F2A(xm_f)**(arb(1)/arb(4))
        rad = (ub - um).max(um - ua)
        res = (1, xm_f, rad, float(rad.mid()), lin_mid, lin_rad)
    elif xa.numerator * 8 >= 7 * xa.denominator:
        va = ARB_0 if xb.numerator == xb.denominator else (ARB_1 - F2A(xb))**(arb(1)/arb(4))
        vb = (ARB_1 - F2A(xa))**(arb(1)/arb(4))
        if xb.numerator == xb.denominator:
            xm_f = Fraction(1, 1) - (Fraction(1, 1) - xa) / 16
        else:
            vm_fl = 0.5 * ((1.0 - float(xb))**0.25 + (1.0 - float(xa))**0.25)
            xm_f = None
            for denom in (64, 256, 1024, 4096, 16384, 65536):
                cand = Fraction(1, 1) - Fraction(round(vm_fl * denom), denom)**4
                if xa < cand < xb:
                    xm_f = cand; break
            if xm_f is None:
                xm_f = lin_mid
        vm = (ARB_1 - F2A(xm_f))**(arb(1)/arb(4))
        rad = (vb - vm).max(vm - va)
        res = (-1, xm_f, rad, float(rad.mid()), lin_mid, lin_rad)
    else:
        res = (0, lin_mid, lin_rad, float(lin_rad.mid()), lin_mid, lin_rad)
    SMOOTH_MID_CACHE[key] = res
    return res

def certify_L_pos_triangle(r_lo_sq: arb, obj_spec, lam0: arb, lam1: arb, lam2: arb, nu_active, label: str):
    """Certify L(p, q) > 0 on ALL 0 <= p <= q <= 1 via direct + 1st-order centered form (with 1D separable fast path!)."""
    is_separable = (obj_spec[0] in ("infeas", "F_cap")) and not any(idx in (0, 2, 3, 4) for (idx, _) in nu_active)
    if is_separable:
        def chk_1d(pa: Fraction, pb: Fraction, depth: int = 0):
            if depth < 2:
                val = eval_L_2d_box(pa, pb, pa, pb, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
                if val > 0:
                    return
            mp, pm_f, rp, _, _, _ = smooth_mid_rad_cached(pa, pb)
            f_mid = eval_L_pt(pm_f, pm_f, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
            if f_mid > 0:
                gp, gq = eval_L_grad_box(pa, pb, pa, pb, r_lo_sq, obj_spec, lam1, lam2, nu_active, mp, mp)
                if (f_mid - abs(gp + gq) * rp) > 0:
                    return
            if depth >= 26:
                val = eval_L_2d_box(pa, pb, pa, pb, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
                raise AssertionError(f"1D sep L > 0 FAILED ({label}) on p=[{float(pa):.5f},{float(pb):.5f}]: val={val}")
            chk_1d(pa, pm_f, depth + 1); chk_1d(pm_f, pb, depth + 1)
        for k in range(8):
            chk_1d(Fraction(k, 8), Fraction(k + 1, 8))
        return

    grid = [Fraction(k, 8) for k in range(9)]
    def chk(pa: Fraction, pb: Fraction, qa: Fraction, qb: Fraction, depth: int = 0):
        if pa.numerator * qb.denominator > qb.numerator * pa.denominator:
            return
        if depth < 2:
            val = eval_L_2d_box(pa, pb, qa, qb, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
            if val > 0:
                return
        mp, pm_f, rp, rp_m, pm_l, rp_l = smooth_mid_rad_cached(pa, pb)
        mq, qm_f, rq, rq_m, qm_l, rq_l = smooth_mid_rad_cached(qa, qb)
        f_mid = eval_L_pt(pm_f, qm_f, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
        if f_mid > 0:
            gp, gq = eval_L_grad_box(pa, pb, qa, qb, r_lo_sq, obj_spec, lam1, lam2, nu_active, mp, mq)
            if (f_mid - abs(gp) * rp - abs(gq) * rq) > 0:
                return
            # 2nd-order Taylor + Hessian convexity certificate on strictly interior boxes (crushes tangent minima in 1 step!):
            if pa.numerator > 0 and pb.numerator < pb.denominator and qa.numerator > 0 and qb.numerator < qb.denominator and depth >= 3:
                fm_l = f_mid if (mp == 0 and mq == 0) else eval_L_pt(pm_l, qm_l, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
                if fm_l > 0:
                    gp_m, gq_m = eval_L_grad_box(pm_l, pm_l, qm_l, qm_l, r_lo_sq, obj_spec, lam1, lam2, nu_active, 0, 0)
                    hpp, hpq, hqq = eval_L_hess_box(pa, pb, qa, qb, r_lo_sq, obj_spec, lam1, lam2, nu_active)
                    neg_pp = ARB_0.max(-hpp)
                    neg_qq = ARB_0.max(-hqq)
                    abs_pq = abs(hpq)
                    rem2 = ARB_HALF * (neg_pp * (rp_l * rp_l) + ARB_2 * abs_pq * rp_l * rq_l + neg_qq * (rq_l * rq_l))
                    if (fm_l - abs(gp_m) * rp_l - abs(gq_m) * rq_l - rem2) > 0:
                        return
                    if hpp > 0 and hqq > 0:
                        a_lo = arb(hpp.lower()); c_lo = arb(hqq.lower()); b_hi = arb(abs_pq.upper())
                        if (a_lo * c_lo - b_hi * b_hi) > 0:
                            lmin = ARB_HALF * (a_lo + c_lo - ((a_lo - c_lo)**2 + arb(4) * (b_hi * b_hi)).sqrt())
                            if lmin > 0 and (fm_l - (gp_m * gp_m + gq_m * gq_m) / (ARB_2 * lmin)) > 0:
                                return
                            if (fm_l - abs(gp_m) * rp_l - abs(gq_m) * rq_l) > 0:
                                return
        if depth >= 26:
            val = eval_L_2d_box(pa, pb, qa, qb, r_lo_sq, obj_spec, lam0, lam1, lam2, nu_active)
            raise AssertionError(f"2D L > 0 FAILED ({label}) on p=[{float(pa):.5f},{float(pb):.5f}], q=[{float(qa):.5f},{float(qb):.5f}]: val={val}")
        # Split along the axis with larger effective smooth-coordinate width (using exact smooth midpoint pm_f / qm_f!):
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
    """First-order automatic differentiation over flint.arb wrt (r, c, a)."""
    __slots__ = ("v", "dr", "dc", "da")
    def __init__(self, v: arb, dr=None, dc=None, da=None):
        self.v = v
        self.dr = arb(0) if dr is None else dr
        self.dc = arb(0) if dc is None else dc
        self.da = arb(0) if da is None else da
    def __add__(self, o):
        if isinstance(o, AD2): return AD2(self.v + o.v, self.dr + o.dr, self.dc + o.dc, self.da + o.da)
        return AD2(self.v + o, self.dr, self.dc, self.da)
    def __radd__(self, o): return self.__add__(o)
    def __sub__(self, o):
        if isinstance(o, AD2): return AD2(self.v - o.v, self.dr - o.dr, self.dc - o.dc, self.da - o.da)
        return AD2(self.v - o, self.dr, self.dc, self.da)
    def __rsub__(self, o): return AD2(o - self.v, -self.dr, -self.dc, -self.da)
    def __neg__(self): return AD2(-self.v, -self.dr, -self.dc, -self.da)
    def __mul__(self, o):
        if isinstance(o, AD2):
            return AD2(self.v * o.v, self.dr * o.v + self.v * o.dr,
                       self.dc * o.v + self.v * o.dc, self.da * o.v + self.v * o.da)
        return AD2(self.v * o, self.dr * o, self.dc * o, self.da * o)
    def __rmul__(self, o): return self.__mul__(o)
    def __truediv__(self, o):
        if isinstance(o, AD2):
            inv = arb(1) / o.v; inv2 = inv * inv
            return AD2(self.v * inv, (self.dr * o.v - self.v * o.dr) * inv2,
                       (self.dc * o.v - self.v * o.dc) * inv2, (self.da * o.v - self.v * o.da) * inv2)
        inv = arb(1) / o
        return AD2(self.v * inv, self.dr * inv, self.dc * inv, self.da * inv)
    def sqrt(self):
        s = self.v.sqrt(); h = arb(1) / (arb(2) * s)
        return AD2(s, self.dr * h, self.dc * h, self.da * h)
    def pow_const(self, q: arb):
        vp = self.v**q; fac = q * (self.v**(q - arb(1)))
        return AD2(vp, self.dr * fac, self.dc * fac, self.da * fac)
    def pow_ad(self, e):
        vp = self.v**e.v
        lv = self.v.log()
        fac_v = e.v / self.v
        return AD2(vp, vp * (fac_v * self.dr + lv * e.dr),
                   vp * (fac_v * self.dc + lv * e.dc), vp * (fac_v * self.da + lv * e.da))

    def safe_pow_gt1(self, e):
        """Exact C^1 AD2 for max(0, x)^e when e.v > 1 (works cleanly even when x touches or crosses 0!)."""
        assert bool(e.v > arb(1)), f"safe_pow_gt1 requires e > 1, got {e.v}"
        if self.v > 0:
            vp = self.v**e.v; lv = self.v.log(); fx = e.v * (self.v**(e.v - arb(1)))
            fe = vp * lv
        elif self.v <= 0:
            return AD2(arb(0))
        else:
            hi = arb(self.v.upper())
            vp = arb(0).union(hi**e.v)
            fx = arb(0).union(e.v * (hi**(e.v - arb(1))))
            e_lo = arb(e.v.lower())
            crit = (-arb(1) / e_lo).exp()
            if hi <= crit:
                fe = arb(0).union((hi**e.v) * hi.log())
            else:
                fe = arb(0).union(-arb(1) / (arb(1).exp() * e_lo))
                if hi > arb(1):
                    fe = fe.union((hi**e.v) * hi.log())
        return AD2(vp, fx * self.dr + fe * e.dr, fx * self.dc + fe * e.dc, fx * self.da + fe * e.da)

def s1_ad(c: AD2) -> AD2:
    return c.sqrt() + (arb(1) - c).sqrt() - arb(1)

def v_drop_ad(r: AD2) -> AD2:
    return SQRT2 - ((arb(1) + r) / arb(2)).sqrt() - ((arb(1) - r) / arb(2)).sqrt()

def K_flow_ad(r: AD2) -> AD2:
    hm = (arb(1) - r) / arb(2); hp = (arb(1) + r) / arb(2)
    return r * (arb(1) / arb(4)) * (hm.pow_const(arb(-1) / arb(2)) - hp.pow_const(arb(-1) / arb(2)))

def rhc_1step_ad_env(ca: Fraction, cb: Fraction, a1l: Fraction, a1h: Fraction,
                     ra: Fraction, rb: Fraction, q: arb, flip: bool):
    """
    Rigorous affine upper envelope on (-rhc_1step) for ALL (r, c) in [ra, rb] x [ca, cb], a1 in [a1l, a1h].
    Returns (U_const, sl_r, sl_c) such that -rhc_1step(c_eff, a1, r, q) <= U_const + sl_r*(r-rm) + sl_c*(c-cm),
    where c_eff = 1-c if flip else c.
    """
    rm_f = (ra + rb) / 2; cm_f = (ca + cb) / 2
    dr_hw = F2A((rb - ra) / 2); dc_hw = F2A((cb - ca) / 2)
    r_mid = AD2(F2A(rm_f), arb(1), arb(0)); c_mid = AD2(F2A(cm_f), arb(0), arb(1))
    r_box = AD2(iv(ra, rb), arb(1), arb(0)); c_box = AD2(iv(ca, cb), arb(0), arb(1))
    ce_mid = (arb(1) - c_mid) if flip else c_mid
    ce_box = (arb(1) - c_box) if flip else c_box

    def eval_neg_rhc_base(r_ad, ce_ad):
        rr = arb(1) - (arb(1) - q) * (r_ad * r_ad)
        return -ce_ad.pow_ad(AD2(q) / rr)

    def eval_neg_rhc_bin(r_ad, ce_ad, a1_ad):
        rr = arb(1) - (arb(1) - q) * (r_ad * r_ad)
        inv_r = AD2(arb(1)) / rr
        d = (arb(1) - r_ad) / arb(2)
        cp = ce_ad + a1_ad; cm_ad = ce_ad - a1_ad
        if not (cp.v <= arb(1)):
            return None
        vp = cp.safe_pow_gt1(inv_r); vm = cm_ad.safe_pow_gt1(inv_r)
        s1_a = (arb(1) - d) * vp + d * vm
        s2_a = d * vp + (arb(1) - d) * vm
        if not (s1_a.v > 0 and s2_a.v > 0):
            return None
        return -((s1_a.pow_const(q) + s2_a.pow_const(q)) / arb(2))

    # Candidate 1: pure base_lb (always valid upper bound on -rhc_1step!)
    b_m = eval_neg_rhc_base(r_mid, ce_mid); b_b = eval_neg_rhc_base(r_box, ce_box)
    sl_r_b = arb(b_m.dr.mid()); sl_c_b = arb(b_m.dc.mid())
    U_b = b_m.v + abs(b_b.dr - sl_r_b) * dr_hw + abs(b_b.dc - sl_c_b) * dc_hw

    # Candidate 2: 8-bin 1-step with exact AD3 + certified-sign endpoint evaluation (ZERO a1 wrapping!)
    N_sub = 8; da_f = (a1h - a1l) / N_sub; da1_hw = F2A(da_f / 2)
    bins_m = []; bins_b = []; bins_aerr = []
    ok_1step = True
    for k in range(N_sub):
        ak_l = a1l + k * da_f; ak_h = a1l + (k + 1) * da_f
        a1_box_ad = AD2(iv(ak_l, ak_h), arb(0), arb(0), arb(1))
        bb = eval_neg_rhc_bin(r_box, ce_box, a1_box_ad)
        if bb is None:
            ok_1step = False; break
        if bb.da <= 0:
            a1_pt = AD2(F2A(ak_l), arb(0), arb(0), arb(1)); aerr = arb(0)
        elif bb.da >= 0:
            a1_pt = AD2(F2A(ak_h), arb(0), arb(0), arb(1)); aerr = arb(0)
        else:
            a1_pt = AD2(F2A((ak_l + ak_h) / 2), arb(0), arb(0), arb(1)); aerr = abs(bb.da) * da1_hw
        bm = eval_neg_rhc_bin(r_mid, ce_mid, a1_pt)
        if bm is None:
            ok_1step = False; break
        bins_m.append(bm); bins_b.append(bb); bins_aerr.append(aerr)
    U_b_hi = arb(U_b.upper())
    if not ok_1step:
        return U_b_hi, sl_r_b, sl_c_b
    k_star = max(range(N_sub), key=lambda k: float(bins_m[k].v.upper()))
    sl_r = arb(bins_m[k_star].dr.mid()); sl_c = arb(bins_m[k_star].dc.mid())
    U_1 = None
    for k in range(N_sub):
        Uk = arb((bins_m[k].v + abs(bins_b[k].dr - sl_r) * dr_hw + abs(bins_b[k].dc - sl_c) * dc_hw + bins_aerr[k]).upper())
        U_1 = Uk if U_1 is None else U_1.max(Uk)
    if float(U_1.upper()) < float(U_b_hi.upper()):
        return U_1, sl_r, sl_c
    return U_b_hi, sl_r_b, sl_c_b

def fhc_1step_ad_env(ca: Fraction, cb: Fraction, a1l: Fraction, a1h: Fraction,
                     ra: Fraction, rb: Fraction, q: arb, flip: bool):
    """Rigorous affine upper envelope on (+fhc_1step) for ALL (r, c) in [ra, rb] x [ca, cb], a1 in [a1l, a1h]."""
    rm_f = (ra + rb) / 2; cm_f = (ca + cb) / 2
    dr_hw = F2A((rb - ra) / 2); dc_hw = F2A((cb - ca) / 2)
    r_mid = AD2(F2A(rm_f), arb(1), arb(0)); c_mid = AD2(F2A(cm_f), arb(0), arb(1))
    r_box = AD2(iv(ra, rb), arb(1), arb(0)); c_box = AD2(iv(ca, cb), arb(0), arb(1))
    ce_mid = (arb(1) - c_mid) if flip else c_mid
    ce_box = (arb(1) - c_box) if flip else c_box

    def eval_fhc_base(r_ad, ce_ad):
        pq = arb(1) + (q - arb(1)) * (r_ad * r_ad)
        return ce_ad.pow_ad(AD2(q) / pq)

    def eval_fhc_bin(r_ad, ce_ad, a1_iv):
        pq = arb(1) + (q - arb(1)) * (r_ad * r_ad)
        inv_p = AD2(arb(1)) / pq
        d = (arb(1) - r_ad) / arb(2)
        cp = ce_ad + a1_iv; cm_ad = ce_ad - a1_iv
        if not (cp.v < 1) or not (cm_ad.v > 0):
            return None
        vp = cp.pow_ad(inv_p); vm = cm_ad.pow_ad(inv_p)
        v1 = ((arb(1) - d) * vp + d * vm).pow_const(q)
        v2 = (d * vp + (arb(1) - d) * vm).pow_const(q)
        return (v1 + v2) / arb(2)

    b_m = eval_fhc_base(r_mid, ce_mid); b_b = eval_fhc_base(r_box, ce_box)
    sl_r_b = arb(b_m.dr.mid()); sl_c_b = arb(b_m.dc.mid())
    U_b = b_m.v + abs(b_b.dr - sl_r_b) * dr_hw + abs(b_b.dc - sl_c_b) * dc_hw

    # Candidate 2: 8-bin 1-step with exact AD3 + certified-sign endpoint evaluation (and tiny corner guard when a1h >= ca!)
    ce_lo_f = (Fraction(1, 1) - cb) if flip else ca
    a1_safe_hi = min(a1h, ce_lo_f - Fraction(1, 2000))
    bins_m = []; bins_b = []; bins_aerr = []
    ok_1step = True
    if a1l < a1_safe_hi:
        N_sub = 8; da_f = (a1_safe_hi - a1l) / N_sub; da1_hw = F2A(da_f / 2)
        for k in range(N_sub):
            ak_l = a1l + k * da_f; ak_h = a1l + (k + 1) * da_f
            a1_box_ad = AD2(iv(ak_l, ak_h), arb(0), arb(0), arb(1))
            bb = eval_fhc_bin(r_box, ce_box, a1_box_ad)
            if bb is None:
                ok_1step = False; break
            if bb.da <= 0:
                a1_pt = AD2(F2A(ak_l), arb(0), arb(0), arb(1)); aerr = arb(0)
            elif bb.da >= 0:
                a1_pt = AD2(F2A(ak_h), arb(0), arb(0), arb(1)); aerr = arb(0)
            else:
                a1_pt = AD2(F2A((ak_l + ak_h) / 2), arb(0), arb(0), arb(1)); aerr = abs(bb.da) * da1_hw
            bm = eval_fhc_bin(r_mid, ce_mid, a1_pt)
            if bm is None:
                ok_1step = False; break
            bins_m.append(bm); bins_b.append(bb); bins_aerr.append(aerr)
    # Corner slice [max(a1l, a1_safe_hi), a1h] where cm = ce - a1 may touch 0: bound via 4-bin safe_pow_arb!
    corner_ub = None
    if ok_1step and a1h > a1_safe_hi:
        a1_c_lo = max(a1l, a1_safe_hi)
        r_iv = iv(ra, rb); ce_iv = (arb(1) - iv(ca, cb)) if flip else iv(ca, cb)
        pq = arb(1) + (q - arb(1)) * (r_iv * r_iv); inv_p = arb(1) / pq; d = (arb(1) - r_iv) / arb(2)
        base_c = ce_iv**(q / pq)
        da_c = (a1h - a1_c_lo) / 4
        for kc in range(4):
            a1_c_iv = iv(a1_c_lo + kc * da_c, a1_c_lo + (kc + 1) * da_c)
            cp_c = (ce_iv + a1_c_iv).min(arb(1)); cm_c = (ce_iv - a1_c_iv).max(arb(0))
            vp_c = safe_pow_arb(cp_c, inv_p); vm_c = safe_pow_arb(cm_c, inv_p)
            v1_c = ((arb(1) - d) * vp_c + d * vm_c)**q; v2_c = (d * vp_c + (arb(1) - d) * vm_c)**q
            vc = arb((((v1_c + v2_c) / arb(2)).min(base_c)).upper())
            corner_ub = vc if corner_ub is None else corner_ub.max(vc)
    if not ok_1step or not bins_m:
        return arb(U_b.upper()), sl_r_b, sl_c_b
    k_star = max(range(len(bins_m)), key=lambda k: float(bins_m[k].v.upper()))
    sl_r = arb(bins_m[k_star].dr.mid()); sl_c = arb(bins_m[k_star].dc.mid())
    U_1 = None
    for k in range(len(bins_m)):
        Uk = arb((bins_m[k].v + abs(bins_b[k].dr - sl_r) * dr_hw + abs(bins_b[k].dc - sl_c) * dc_hw + bins_aerr[k]).upper())
        U_1 = Uk if U_1 is None else U_1.max(Uk)
    if corner_ub is not None:
        U_c = arb((corner_ub + abs(sl_r) * dr_hw + abs(sl_c) * dc_hw).upper())
        U_1 = U_1.max(U_c)
    U_b_hi = arb(U_b.upper())
    if float(U_1.upper()) < float(U_b_hi.upper()):
        return U_1, sl_r, sl_c
    return U_b_hi, sl_r_b, sl_c_b

class AD5:
    """First-order AD over flint.arb wrt (r, c, a1, a2, t) for zero-wrapping 2-step RHC/FHC envelopes."""
    __slots__ = ("v", "dr", "dc", "d1", "d2", "dt")
    def __init__(self, v: arb, dr=None, dc=None, d1=None, d2=None, dt=None):
        self.v = v
        z = arb(0)
        self.dr = z if dr is None else dr
        self.dc = z if dc is None else dc
        self.d1 = z if d1 is None else d1
        self.d2 = z if d2 is None else d2
        self.dt = z if dt is None else dt
    def __add__(self, o):
        if isinstance(o, AD5):
            return AD5(self.v + o.v, self.dr + o.dr, self.dc + o.dc, self.d1 + o.d1, self.d2 + o.d2, self.dt + o.dt)
        return AD5(self.v + o, self.dr, self.dc, self.d1, self.d2, self.dt)
    def __radd__(self, o): return self.__add__(o)
    def __sub__(self, o):
        if isinstance(o, AD5):
            return AD5(self.v - o.v, self.dr - o.dr, self.dc - o.dc, self.d1 - o.d1, self.d2 - o.d2, self.dt - o.dt)
        return AD5(self.v - o, self.dr, self.dc, self.d1, self.d2, self.dt)
    def __rsub__(self, o): return AD5(o - self.v, -self.dr, -self.dc, -self.d1, -self.d2, -self.dt)
    def __neg__(self): return AD5(-self.v, -self.dr, -self.dc, -self.d1, -self.d2, -self.dt)
    def __mul__(self, o):
        if isinstance(o, AD5):
            return AD5(self.v * o.v, self.dr * o.v + self.v * o.dr, self.dc * o.v + self.v * o.dc,
                       self.d1 * o.v + self.v * o.d1, self.d2 * o.v + self.v * o.d2, self.dt * o.v + self.v * o.dt)
        return AD5(self.v * o, self.dr * o, self.dc * o, self.d1 * o, self.d2 * o, self.dt * o)
    def __rmul__(self, o): return self.__mul__(o)
    def __truediv__(self, o):
        if isinstance(o, AD5):
            inv = arb(1) / o.v; inv2 = inv * inv
            return AD5(self.v * inv, (self.dr * o.v - self.v * o.dr) * inv2, (self.dc * o.v - self.v * o.dc) * inv2,
                       (self.d1 * o.v - self.v * o.d1) * inv2, (self.d2 * o.v - self.v * o.d2) * inv2,
                       (self.dt * o.v - self.v * o.dt) * inv2)
        inv = arb(1) / o
        return AD5(self.v * inv, self.dr * inv, self.dc * inv, self.d1 * inv, self.d2 * inv, self.dt * inv)
    def pow_const(self, q: arb):
        vp = self.v**q; fac = q * (self.v**(q - arb(1)))
        return AD5(vp, self.dr * fac, self.dc * fac, self.d1 * fac, self.d2 * fac, self.dt * fac)
    def safe_pow_gt1(self, e):
        """Exact C^1 AD5 for max(0, x)^e when e.v > 1 and x >= 0 (works cleanly even when x touches 0!)."""
        assert bool(e.v > arb(1)), f"safe_pow_gt1 requires e > 1, got {e.v}"
        if self.v > 0:
            vp = self.v**e.v; lv = self.v.log(); fx = e.v * (self.v**(e.v - arb(1)))
            fe = vp * lv
        elif self.v <= 0:
            return AD5(arb(0))
        else:
            hi = arb(self.v.upper())
            vp = arb(0).union(hi**e.v)
            fx = arb(0).union(e.v * (hi**(e.v - arb(1))))
            e_lo = arb(e.v.lower())
            crit = (-arb(1) / e_lo).exp()
            if hi <= crit:
                fe = arb(0).union((hi**e.v) * hi.log())
            else:
                fe = arb(0).union(-arb(1) / (arb(1).exp() * e_lo))
                if hi > arb(1):
                    fe = fe.union((hi**e.v) * hi.log())
        return AD5(vp, fx * self.dr + fe * e.dr, fx * self.dc + fe * e.dc,
                   fx * self.d1 + fe * e.d1, fx * self.d2 + fe * e.d2, fx * self.dt + fe * e.dt)

def verify_box_dual_margin(r_lo_f: Fraction, r_hi_f: Fraction, c_lo_f: Fraction, c_hi_f: Fraction,
                           a1_pair, a2_pair, W1_ub_fn, r_lo_sq: arb,
                           mode: str, lam0: arb, lam1: arb, lam2: arb, nu_active, extra, label: str,
                           w1_linear=None, env_cache=None):
    """Certify box dual margin > 0 continuously for ALL (rho, c) in [r_lo, r_hi] x [c_lo, c_hi] in arb!"""
    if env_cache is None:
        env_cache = {}

    def try_centered_box(ra: Fraction, rb: Fraction, ca: Fraction, cb: Fraction) -> bool:
        """Exact 1st-order AD2 centered-form certification of margin(r, c) > 0 on [ra, rb] x [ca, cb]!"""
        rm_f = (ra + rb) / 2; cm_f = (ca + cb) / 2
        dr_hw = F2A((rb - ra) / 2); dc_hw = F2A((cb - ca) / 2)
        r_mid = AD2(F2A(rm_f), arb(1), arb(0)); c_mid = AD2(F2A(cm_f), arb(0), arb(1))
        r_box = AD2(iv(ra, rb), arb(1), arb(0)); c_box = AD2(iv(ca, cb), arb(0), arb(1))

        # Rigorous smooth AD2 upper bound on W1(c) on [ca, cb] (using whichever of w1_linear, B(c)^2, or c/2 is tightest at cm!):
        if w1_linear is not None:
            W0_a, sl_a, c0_a = w1_linear
            W1_mid = AD2(W0_a + sl_a * (F2A(cm_f) - c0_a), arb(0), sl_a)
            W1_box = AD2(W0_a + sl_a * (iv(ca, cb) - c0_a), arb(0), sl_a)
        elif F2A(cm_f) / arb(2) < B_pt(cm_f)**2:
            # Exact W_1(g) <= c/2 bound (tighter than B(c)^2 for c > 0.23!)
            W1_mid = AD2(F2A(cm_f) / arb(2), arb(0), arb(1)/arb(2))
            W1_box = AD2(iv(ca, cb) / arb(2), arb(0), arb(1)/arb(2))
        else:
            # Exact AD2 for B(c)^2 on (0, 1/2): B'(c) = -Phi^{-1}(c/W) + EPS_B*pi*cos(pi*c)!
            def B_sq_ad(ca_f: Fraction, cb_f: Fraction, is_pt: bool) -> AD2:
                if is_pt:
                    bv = B_pt(ca_f)
                    bp = -Phi_inv_frac(ca_f / W_F) + SIN_A * PI * (PI * F2A(ca_f)).cos()
                else:
                    bv = B_iv(ca_f, cb_f)
                    # -Phi_inv is strictly decreasing on (0, 1/2) and cos(pi*c) is strictly decreasing on (0, 1/2)
                    bp_lo = -Phi_inv_frac(cb_f / W_F) + SIN_A * PI * (PI * F2A(cb_f)).cos()
                    bp_hi = -Phi_inv_frac(ca_f / W_F) + SIN_A * PI * (PI * F2A(ca_f)).cos()
                    bp = bp_lo.union(bp_hi)
                return AD2(bv * bv, arb(0), arb(2) * bv * bp)
            W1_mid = B_sq_ad(cm_f, cm_f, True)
            W1_box = B_sq_ad(ca, cb, False)

        def eval_smooth_part(r_ad: AD2, c_ad: AD2, W1_ad: AD2) -> AD2:
            r2 = r_ad * r_ad; r4 = r2 * r2; r6 = r2 * r4
            v_tot = c_ad * (arb(1) - c_ad)
            s_t = s1_ad(c_ad) - v_drop_ad(r_ad)
            val = lam0 + lam1 * c_ad
            if lam2 != 0:
                val = val + lam2 * s_t
            if mode == "infeas": val = val - s_t
            elif mode == "F_cap": val = val - extra["bound"]
            elif mode == "energy": val = val - extra["pen_coef"] * r2 * W1_ad - K_flow_ad(r_ad)
            for (i, w) in nu_active:
                if i == 0: val = val - w * ((r2 - r6) * W1_ad + (arb(1)/arb(2)) * r6 * c_ad)
                elif i == 1: val = val - w * (c_ad * c_ad + (r2 - r4) * W1_ad + r4 * v_tot)
                elif i == 2: val = val - w * (c_ad * c_ad + r4 * v_tot)
                elif i == 3: val = val - w * (r_lo_sq * (c_ad * c_ad) + (r2 - r6) * W1_ad + r6 * v_tot)
                elif i == 4: val = val - w * (c_ad * c_ad)
                elif i == 17: val = val - w * extra["mb"]
                elif i == 18: val = val + w * extra["ma"]
                elif a1_pair is None and 5 <= i <= 16:
                    if i <= 10:
                        qexp = RHC_QS_A[(i - 5) // 2]
                        pq = arb(1) + (qexp - arb(1)) * r2
                        ce = c_ad if (i - 5) % 2 == 0 else (arb(1) - c_ad)
                        val = val + w * ce.pow_ad(AD2(qexp) / pq)
                    else:
                        qexp = FHC_QS_A[(i - 11) // 2]
                        pq = arb(1) + (qexp - arb(1)) * r2
                        ce = c_ad if (i - 11) % 2 == 0 else (arb(1) - c_ad)
                        val = val - w * ce.pow_ad(AD2(qexp) / pq)
            return val

        sm_m = eval_smooth_part(r_mid, c_mid, W1_mid)
        sm_b = eval_smooth_part(r_box, c_box, W1_box)
        if a1_pair is None:
            return bool((sm_m.v - abs(sm_b.dr) * dr_hw - abs(sm_b.dc) * dc_hw) > 0)

        # For 1-coord / 2-coord: absorb affine upper envelopes on active RHC/FHC terms!
        # Fast path for 2-coord: try 1-step AD3 first (always valid since a1 in [max(a1l,a2l), min(a1h,cb)]!),
        # and ONLY upgrade to 2-step AD5 if 1-step isn't already strictly positive!
        a1l, a1h = P2F(a1_pair[0]), P2F(a1_pair[1])
        if a2_pair is not None:
            a2l, a2h = P2F(a2_pair[0]), P2F(a2_pair[1])
            a1l_e = max(a1l, a2l); a1h_e = min(a1h, cb)
            if a1l_e > a1h_e:
                return True  # Empty (a1, a2) sub-region!
        else:
            a1l_e, a1h_e = a1l, min(a1h, cb)
            if a1l_e > a1h_e:
                return True

        env_1step = {}
        extra_const = arb(0); extra_sl_r = arb(0); extra_sl_c = arb(0)
        for (i, w) in nu_active:
            if not (5 <= i <= 16):
                continue
            key1 = ("1", i, ca, cb, ra, rb)
            if key1 not in env_cache:
                if i <= 10:
                    qexp = RHC_QS_A[(i - 5) // 2]
                    env_cache[key1] = rhc_1step_ad_env(ca, cb, a1l_e, a1h_e, ra, rb, qexp, (i - 5) % 2 == 1)
                else:
                    qexp = FHC_QS_A[(i - 11) // 2]
                    env_cache[key1] = fhc_1step_ad_env(ca, cb, a1l_e, a1h_e, ra, rb, qexp, (i - 11) % 2 == 1)
            U_i, sr_i, sc_i = env_cache[key1]
            env_1step[i] = (U_i, sr_i, sc_i)
            extra_const = extra_const - w * U_i
            extra_sl_r = extra_sl_r - w * sr_i
            extra_sl_c = extra_sl_c - w * sc_i
        tot_lb = (sm_m.v + extra_const) - abs(sm_b.dr + extra_sl_r) * dr_hw - abs(sm_b.dc + extra_sl_c) * dc_hw
        return bool(tot_lb > 0)

    def verify_2coord_joint_5d(ra0: Fraction, rb0: Fraction, ca0: Fraction, cb0: Fraction) -> bool:
        """
        Joint 5D AD5 certification of margin(r, c, a1, a2, t) > 0 for 2-coord boxes (a2l > 0).
        All active smooth, RHC, and FHC terms cancel simultaneously in (r, c, a1, a2, t)!
        """
        a1l, a1h = P2F(a1_pair[0]), P2F(a1_pair[1])
        a2l, a2h = P2F(a2_pair[0]), P2F(a2_pair[1])
        a1l_e = max(a1l, a2l); a1h_e = min(a1h, cb0)
        if a1l_e > a1h_e: return True
        a2h_e = min(a2h, a1h_e)
        if a2l > a2h_e: return True

        def pow_ad5_pos(x_ad: AD5, e_ad: AD5) -> AD5:
            vp = x_ad.v**e_ad.v; lv = x_ad.v.log(); fx = e_ad.v * (x_ad.v**(e_ad.v - arb(1))); fe = vp * lv
            return AD5(vp, fx*x_ad.dr + fe*e_ad.dr, fx*x_ad.dc + fe*e_ad.dc,
                       fx*x_ad.d1 + fe*e_ad.d1, fx*x_ad.d2 + fe*e_ad.d2, fx*x_ad.dt + fe*e_ad.dt)

        def pow_int_ad5(s_ad: AD5, k_int: int) -> AD5:
            s2 = s_ad * s_ad
            if k_int == 2: return s2
            if k_int == 3: return s2 * s_ad
            if k_int == 4: return s2 * s2
            raise AssertionError(f"Unsupported integer power {k_int}")

        def fhc_pow_ub_ad5(x_ad: AD5, inv_p: AD5, choice=None, record_list=None) -> AD5:
            """
            Sound C^infty AD5 upper bound on max(0, x)^{inv_p} (0 < inv_p < 1) that records
            its exact surrogate choice on the box pass and replays the IDENTICAL formula on the point pass.
            """
            if choice is None:
                if x_ad.v > 0:
                    choice = ("pos", None)
                elif x_ad.v <= 0:
                    choice = ("zero", None)
                else:
                    x0 = arb(((arb(x_ad.v.upper()) / arb(2)).max(arb(1) / arb(10000))).mid())
                    assert bool(x0 > arb(0)), f"Tangent point x0 <= 0: {x0}"
                    choice = ("tan", x0)
                if record_list is not None:
                    record_list.append(choice)
            kind_c, x0 = choice
            if kind_c == "pos":
                return pow_ad5_pos(x_ad, inv_p)
            if kind_c == "zero":
                return AD5(arb(0))
            x0_e = pow_ad5_pos(AD5(x0), inv_p)
            x0_em1 = x0_e / x0
            return (arb(1) - inv_p) * x0_e + inv_p * x0_em1 * x_ad

        def eval_M_5d(r_ad: AD5, c_ad: AD5, a1_ad: AD5, a2_ad: AD5, t_ad: AD5,
                      ca_f: Fraction, cb_f: Fraction, is_pt: bool, rec=None, record_list=None) -> AD5:
            rec_idx = 0
            def next_rec():
                nonlocal rec_idx
                ch = rec[rec_idx]
                rec_idx += 1
                return ch

            r2 = r_ad * r_ad; r4 = r2 * r2; r6 = r2 * r4
            v_tot = c_ad * (arb(1) - c_ad)
            s_t = (c_ad.pow_const(arb(1)/arb(2)) + (arb(1) - c_ad).pow_const(arb(1)/arb(2)) - arb(1)) \
                  - (SQRT2 - ((arb(1) + r_ad) / arb(2)).pow_const(arb(1)/arb(2)) - ((arb(1) - r_ad) / arb(2)).pow_const(arb(1)/arb(2)))
            if rec is None:
                if w1_linear is not None:
                    w1_ch = "lin"
                elif F2A((ca_f + cb_f) / 2) / arb(2) < B_pt((ca_f + cb_f) / 2)**2:
                    w1_ch = "half"
                else:
                    w1_ch = "B"
                if record_list is not None:
                    record_list.append(w1_ch)
            else:
                w1_ch = next_rec()
            if w1_ch == "lin":
                W0_a, sl_a, c0_a = w1_linear
                W1_ad = AD5(W0_a + sl_a * (c_ad.v - c0_a), dc=sl_a)
            elif w1_ch == "half":
                W1_ad = c_ad / arb(2)
            else:
                if is_pt:
                    bv = B_pt(ca_f); bp = -Phi_inv_frac(ca_f / W_F) + SIN_A * PI * (PI * F2A(ca_f)).cos()
                else:
                    bv = B_iv(ca_f, cb_f)
                    bp = (-Phi_inv_frac(cb_f / W_F) + SIN_A * PI * (PI * F2A(cb_f)).cos()).union(
                          -Phi_inv_frac(ca_f / W_F) + SIN_A * PI * (PI * F2A(ca_f)).cos())
                W1_ad = AD5(bv * bv, dc=arb(2) * bv * bp)

            val = lam0 + lam1 * c_ad
            if lam2 != 0: val = val + lam2 * s_t
            if mode == "infeas": val = val - s_t
            elif mode == "F_cap": val = val - extra["bound"]
            elif mode == "energy":
                hm = (arb(1) - r_ad) / arb(2); hp = (arb(1) + r_ad) / arb(2)
                K_ad = r_ad * (arb(1)/arb(4)) * (hm.pow_const(arb(-1)/arb(2)) - hp.pow_const(arb(-1)/arb(2)))
                val = val - extra["pen_coef"] * r2 * W1_ad - K_ad

            d = (arb(1) - r_ad) / arb(2); omd = arb(1) - d
            k00 = omd * omd; k01 = d * omd; k11 = d * d

            for (i, w) in nu_active:
                if i == 0: val = val - w * ((r2 - r6) * W1_ad + (arb(1)/arb(2)) * r6 * c_ad)
                elif i == 1: val = val - w * (c_ad * c_ad + (r2 - r4) * W1_ad + r4 * v_tot)
                elif i == 2: val = val - w * (c_ad * c_ad + r4 * v_tot)
                elif i == 3: val = val - w * (r_lo_sq * (c_ad * c_ad) + (r2 - r6) * W1_ad + r6 * v_tot)
                elif i == 4: val = val - w * (c_ad * c_ad)
                elif i == 17: val = val - w * extra["mb"]
                elif i == 18: val = val + w * extra["ma"]
                elif 5 <= i <= 10:
                    qexp = RHC_QS_A[(i - 5) // 2]; flip = ((i - 5) % 2 == 1)
                    rr = arb(1) - (arb(1) - qexp) * r2; inv_r = AD5(arb(1)) / rr
                    if not flip:
                        p00 = t_ad; p01 = arb(2) * (c_ad - a1_ad) - t_ad
                        p10 = arb(2) * (c_ad - a2_ad) - t_ad; p11 = arb(2) * (a1_ad + a2_ad) + t_ad
                        v00 = p00.safe_pow_gt1(inv_r); v01 = p01.safe_pow_gt1(inv_r)
                        v10 = p10.safe_pow_gt1(inv_r); v11 = p11.safe_pow_gt1(inv_r)
                        s00 = k00*v00 + k01*v01 + k01*v10 + k11*v11
                        s01 = k01*v00 + k00*v01 + k11*v10 + k01*v11
                        s10 = k01*v00 + k11*v01 + k00*v10 + k01*v11
                        s11 = k11*v00 + k01*v01 + k01*v10 + k00*v11
                        if rec is None:
                            use_2s = bool(s00.v > 0 and s01.v > 0 and s10.v > 0 and s11.v > 0)
                            if record_list is not None:
                                record_list.append(use_2s)
                        else:
                            use_2s = next_rec()
                        if use_2s:
                            val = val + w * (arb(1)/arb(4) * (s00.pow_const(qexp) + s01.pow_const(qexp) + s10.pow_const(qexp) + s11.pow_const(qexp)))
                        else:
                            val = val + w * pow_ad5_pos(c_ad, AD5(qexp) / rr)
                    else:
                        ce = arb(1) - c_ad
                        val = val + w * pow_ad5_pos(ce, AD5(qexp) / rr)
                elif 11 <= i <= 16:
                    q_int = int(FHC_QS_F[(i - 11) // 2])
                    qexp = FHC_QS_A[(i - 11) // 2]; flip = ((i - 11) % 2 == 1)
                    pq = arb(1) + (qexp - arb(1)) * r2; inv_p = AD5(arb(1)) / pq
                    if not flip:
                        p00 = t_ad; p01 = arb(2) * (c_ad - a1_ad) - t_ad
                        p10 = arb(2) * (c_ad - a2_ad) - t_ad; p11 = arb(2) * (a1_ad + a2_ad) + t_ad
                        v00 = fhc_pow_ub_ad5(p00, inv_p, None if rec is None else next_rec(), record_list)
                        v01 = fhc_pow_ub_ad5(p01, inv_p, None if rec is None else next_rec(), record_list)
                        v10 = fhc_pow_ub_ad5(p10, inv_p, None if rec is None else next_rec(), record_list)
                        v11 = fhc_pow_ub_ad5(p11, inv_p, None if rec is None else next_rec(), record_list)
                        s00 = k00*v00 + k01*v01 + k01*v10 + k11*v11
                        s01 = k01*v00 + k00*v01 + k11*v10 + k01*v11
                        s10 = k01*v00 + k11*v01 + k00*v10 + k01*v11
                        s11 = k11*v00 + k01*v01 + k01*v10 + k00*v11
                        val = val - w * (arb(1)/arb(4) * (pow_int_ad5(s00, q_int) + pow_int_ad5(s01, q_int) + pow_int_ad5(s10, q_int) + pow_int_ad5(s11, q_int)))
                    else:
                        ce = arb(1) - c_ad
                        val = val - w * pow_ad5_pos(ce, AD5(qexp) / pq)
            return val

        def chk_5d(ra: Fraction, rb: Fraction, ca: Fraction, cb: Fraction,
                   a1a: Fraction, a1b: Fraction, a2a: Fraction, a2b: Fraction,
                   ta: Fraction, tb: Fraction, dep: int = 0):
            a1b = min(a1b, cb); a2b = min(a2b, a1b)
            if a1a > a1b or a2a > a2b: return
            tl = max(ta, Fraction(0, 1), ca - 2 * a1b - a2b, ca - a1b - 2 * a2b)
            th = min(tb, cb - a1a, cb - a2a, Fraction(1, 1) - 2 * (a1a + a2a))
            if th < tl: return
            # Evaluate AD5 box gradient & record exact surrogate choices so point pass replays IDENTICAL C^1 function!
            rec_choices = []
            bb = eval_M_5d(AD5(iv(ra, rb), dr=arb(1)), AD5(iv(ca, cb), dc=arb(1)),
                           AD5(iv(a1a, a1b), d1=arb(1)), AD5(iv(a2a, a2b), d2=arb(1)),
                           AD5(iv(tl, th), dt=arb(1)), ca, cb, False, None, rec_choices)
            if bb.v > 0: return
            # For lower bound on M: if dM/dx >= 0 min is at x_lo; if dM/dx <= 0 min is at x_hi!
            def pick_min(lo_f, hi_f, grad_a):
                if grad_a >= 0: return lo_f, arb(0)
                if grad_a <= 0: return hi_f, arb(0)
                return (lo_f + hi_f) / 2, abs(grad_a) * F2A((hi_f - lo_f) / 2)
            pr, er = pick_min(ra, rb, bb.dr)
            pc, ec = pick_min(ca, cb, bb.dc)
            p1, e1 = pick_min(a1a, a1b, bb.d1)
            p2, e2 = pick_min(a2a, a2b, bb.d2)
            pt, et = pick_min(tl, th, bb.dt)
            bm = eval_M_5d(AD5(F2A(pr), dr=arb(1)), AD5(F2A(pc), dc=arb(1)),
                           AD5(F2A(p1), d1=arb(1)), AD5(F2A(p2), d2=arb(1)),
                           AD5(F2A(pt), dt=arb(1)), pc, pc, True, rec_choices, None)
            if (bm.v - er - ec - e1 - e2 - et) > 0:
                return
            if dep >= 24:
                raise AssertionError(f"5D joint margin FAILED ({label}) on r=[{float(ra):.4f},{float(rb):.4f}], c=[{float(ca):.4f},{float(cb):.4f}], a1=[{float(a1a):.4f},{float(a1b):.4f}], a2=[{float(a2a):.4f},{float(a2b):.4f}], t=[{float(tl):.5f},{float(th):.5f}]: bm={bm.v}")
            # Split the axis contributing the largest error!
            errs = [(float(er.upper()), 0), (float(ec.upper()), 1), (float(e1.upper()), 2),
                    (float(e2.upper()), 3), (float(et.upper()), 4)]
            widths = {0: float(rb - ra), 1: float(cb - ca), 2: float(a1b - a1a), 3: float(a2b - a2a), 4: float(th - tl)}
            max_w, w_axis = max((w, ax) for ax, w in widths.items())
            max_e, axis = max(errs)
            if bm.v <= 0 or max_e <= 1e-12 or widths[axis] < 0.05 * max_w:
                axis = w_axis
            if axis == 0:
                rm = (ra + rb) / 2
                chk_5d(ra, rm, ca, cb, a1a, a1b, a2a, a2b, tl, th, dep + 1)
                chk_5d(rm, rb, ca, cb, a1a, a1b, a2a, a2b, tl, th, dep + 1)
            elif axis == 1:
                cm = (ca + cb) / 2
                chk_5d(ra, rb, ca, cm, a1a, a1b, a2a, a2b, tl, th, dep + 1)
                chk_5d(ra, rb, cm, cb, a1a, a1b, a2a, a2b, tl, th, dep + 1)
            elif axis == 2:
                m1 = (a1a + a1b) / 2
                chk_5d(ra, rb, ca, cb, a1a, m1, a2a, a2b, tl, th, dep + 1)
                chk_5d(ra, rb, ca, cb, m1, a1b, a2a, a2b, tl, th, dep + 1)
            elif axis == 3:
                m2 = (a2a + a2b) / 2
                chk_5d(ra, rb, ca, cb, a1a, a1b, a2a, m2, tl, th, dep + 1)
                chk_5d(ra, rb, ca, cb, a1a, a1b, m2, a2b, tl, th, dep + 1)
            else:
                mt = (th / 4) if (tl == 0 and (th - tl) > Fraction(1, 20000)) else (tl + th) / 2
                chk_5d(ra, rb, ca, cb, a1a, a1b, a2a, a2b, tl, mt, dep + 1)
                chk_5d(ra, rb, ca, cb, a1a, a1b, a2a, a2b, mt, th, dep + 1)

        chk_5d(ra0, rb0, ca0, cb0, a1l_e, a1h_e, a2l, a2h_e, Fraction(0, 1), cb0, 0)
        return True

    def chk_box(ra: Fraction, rb: Fraction, ca: Fraction, cb: Fraction, depth: int = 0):
        if try_centered_box(ra, rb, ca, cb):
            return
        if a2_pair is not None and P2F(a2_pair[0]) > 0 and depth == 0:
            verify_2coord_joint_5d(ra, rb, ca, cb)
            return
        if depth >= 15:
            raise AssertionError(f"Box margin FAILED ({label}) on r=[{float(ra):.4f},{float(rb):.4f}], c=[{float(ca):.4f},{float(cb):.4f}]")
        if (rb - ra) >= (cb - ca):
            rm = (ra + rb) / 2
            chk_box(ra, rm, ca, cb, depth + 1); chk_box(rm, rb, ca, cb, depth + 1)
        else:
            cm = (ca + cb) / 2
            chk_box(ra, rb, ca, cm, depth + 1); chk_box(ra, rb, cm, cb, depth + 1)
    chk_box(r_lo_f, r_hi_f, c_lo_f, c_hi_f)

def verify_exact_tiling(certs_2d, rho_bot_f: Fraction):
    """Verify mathematically that certs_2d tiles 100% of [rho_bot, 0.526] x [c_A(rho), c_1(rho)] (and all a1, a2 slices)!"""
    TARGET_BLOCKS = [
        (rho_bot_f,          Fraction(25, 100),  Fraction(46, 1000), Fraction(230, 1000)),
        (Fraction(25, 100),  Fraction(40, 100),  Fraction(48, 1000), Fraction(230, 1000)),
        (Fraction(40, 100),  Fraction(45, 100),  Fraction(52, 1000), Fraction(230, 1000)),
        (Fraction(45, 100),  Fraction(48, 100),  Fraction(52, 1000), Fraction(250, 1000)),
        (Fraction(48, 100),  Fraction(50, 100),  Fraction(55, 1000), Fraction(250, 1000)),
        (Fraction(50, 100),  Fraction(526, 1000), Fraction(56, 1000), Fraction(275, 1000)),
    ]
    # Collect all unique rho and c coordinates to form exact atomic cells!
    rs = sorted(set([b[0] for b in TARGET_BLOCKS] + [b[1] for b in TARGET_BLOCKS]
                    + [P2F(x["rho"][0]) for x in certs_2d] + [P2F(x["rho"][1]) for x in certs_2d]))
    cs = sorted(set([b[2] for b in TARGET_BLOCKS] + [b[3] for b in TARGET_BLOCKS]
                    + [P2F(x["c"][0]) for x in certs_2d] + [P2F(x["c"][1]) for x in certs_2d]))
    # Parse cert boxes once
    parsed = []
    for x in certs_2d:
        parsed.append((
            P2F(x["rho"][0]), P2F(x["rho"][1]),
            P2F(x["c"][0]), P2F(x["c"][1]),
            None if x["a1"] is None else (P2F(x["a1"][0]), P2F(x["a1"][1])),
            None if x["a2"] is None else (P2F(x["a2"][0]), P2F(x["a2"][1])),
        ))
    covered_cells = 0
    for ir in range(len(rs) - 1):
        rm = (rs[ir] + rs[ir + 1]) / 2
        for ic in range(len(cs) - 1):
            cm = (cs[ic] + cs[ic + 1]) / 2
            in_target = any(bl <= rm <= bh and cl <= cm <= ch for (bl, bh, cl, ch) in TARGET_BLOCKS)
            if not in_target:
                continue
            # Find all certs containing this atomic (rho, c) cell:
            hits = [p for p in parsed if p[0] <= rs[ir] and rs[ir + 1] <= p[1] and p[2] <= cs[ic] and cs[ic + 1] <= p[3]]
            if not hits:
                raise AssertionError(f"TILING GAP at rho=[{float(rs[ir]):.4f},{float(rs[ir+1]):.4f}], c=[{float(cs[ic]):.4f},{float(cs[ic+1]):.4f}]!")
            # Check if any hit has a1 == None (covers all a1, a2!):
            if any(h[4] is None for h in hits):
                covered_cells += 1
                continue
            # Otherwise verify a1 in [0, c_hi] and a2 in [0, a1] are 100% covered!
            c_cell_hi = cs[ic + 1]
            a1_pts = sorted(set([Fraction(0, 1), c_cell_hi] + [min(c_cell_hi, h[4][0]) for h in hits] + [min(c_cell_hi, h[4][1]) for h in hits]))
            for ia1 in range(len(a1_pts) - 1):
                a1l, a1h = a1_pts[ia1], a1_pts[ia1 + 1]
                h1 = [h for h in hits if h[4][0] <= a1l and a1h <= h[4][1]]
                if not h1:
                    raise AssertionError(f"a1 TILING GAP at rho=[{float(rs[ir]):.4f},{float(rs[ir+1]):.4f}], c=[{float(cs[ic]):.4f},{float(cs[ic+1]):.4f}], a1=[{float(a1l):.4f},{float(a1h):.4f}]!")
                if any(h[5] is None for h in h1):
                    continue
                a2_pts = sorted(set([Fraction(0, 1), a1h] + [min(a1h, h[5][0]) for h in h1] + [min(a1h, h[5][1]) for h in h1]))
                for ia2 in range(len(a2_pts) - 1):
                    a2l, a2h = a2_pts[ia2], a2_pts[ia2 + 1]
                    if not any(h[5][0] <= a2l and a2h <= h[5][1] for h in h1):
                        raise AssertionError(f"a2 TILING GAP at rho=[{float(rs[ir]):.4f},{float(rs[ir+1]):.4f}], c=[{float(cs[ic]):.4f},{float(cs[ic+1]):.4f}], a1=[{float(a1l):.4f},{float(a1h):.4f}], a2=[{float(a2l):.4f},{float(a2h):.4f}]!")
            covered_cells += 1
    print(f"  [PASS] Exact 100% tiling verified over {covered_cells} atomic (rho, c) cells (zero gaps in rho, c, a1, a2)!")

def certify_stage4_2d_duals(json_path: str):
    t0 = time.time()
    print("=== STAGE 4: Certifying ALL 2D Even-Odd Dual Certificates in flint.arb ===")
    with open(json_path) as f:
        data = json.load(f)
    rho_bot_f = P2F(data["rho_bot"])
    assert rho_bot_f == Fraction(12, 100), f"Expected rho_bot = 12/100, got {rho_bot_f}"
    certs_2d = data["certs_2d"]
    for c_chk in certs_2d:
        if c_chk["a1"] is not None:
            assert Fraction(0, 1) <= P2F(c_chk["a1"][0]) <= P2F(c_chk["a1"][1])
        if c_chk["a2"] is not None:
            assert Fraction(0, 1) <= P2F(c_chk["a2"][0]) <= P2F(c_chk["a2"][1])
    verify_exact_tiling(certs_2d, rho_bot_f)

    # Pre-warm F_signed at 1/128 grid for super fast 2D bisection!
    for k in range(129):
        F_of_p_frac(Fraction(k, 128))

    n_infeas = 0; n_energy = 0; n_subs = 0
    for idx_c, cert in enumerate(certs_2d):
        r_lo_f, r_hi_f = P2F(cert["rho"][0]), P2F(cert["rho"][1])
        c_lo_f, c_hi_f = P2F(cert["c"][0]), P2F(cert["c"][1])
        r_lo_sq = F2A(r_lo_f)**2
        a1_pair = cert["a1"]; a2_pair = cert["a2"]
        W1_box = certify_W1_box_arb(c_lo_f, c_hi_f, a1_pair, a2_pair, cert["w1_mode"])
        w1_lin = None if cert["w1_mode"][0] == "B" else (P2A(cert["w1_mode"][1]["W0"]), P2A(cert["w1_mode"][1]["slope"]), F2A(c_lo_f))
        box_env_cache = {}
        lbl_base = f"cert#{idx_c} r=[{float(r_lo_f):.3f},{float(r_hi_f):.3f}] c=[{float(c_lo_f):.3f},{float(c_hi_f):.3f}]"

        if cert["kind"] == "2d_infeas":
            lam0 = P2A(cert["lam0"]); lam1 = P2A(cert["lam1"])
            for p in cert["nu"]:
                assert p[0] >= 0 and p[1] > 0, f"Negative nu multiplier {p}!"
            nu_active = [(i, P2A(p)) for i, p in enumerate(cert["nu"]) if p[0] != 0]
            certify_L_pos_triangle(r_lo_sq, ("infeas",), lam0, lam1, arb(0), nu_active, lbl_base + " infeas")
            verify_box_dual_margin(r_lo_f, r_hi_f, c_lo_f, c_hi_f, a1_pair, a2_pair, W1_box, r_lo_sq,
                                   "infeas", lam0, lam1, arb(0), nu_active, {}, lbl_base + " infeas", w1_lin, box_env_cache)
            n_infeas += 1
        elif cert["kind"] == "2d_energy":
            # 1. Verify cap_lo (E[F_even] > mu_lo) and cap_hi (E[-F_even] > neg_mu_hi):
            mu_lo_f = P2F(cert["mu_lo"]); neg_mu_hi_f = P2F(cert["neg_mu_hi"])
            for sign_F, cap_key, bnd_f in [(arb(1), "cap_lo", mu_lo_f), (arb(-1), "cap_hi", neg_mu_hi_f)]:
                cap = cert[cap_key]
                l0 = P2A(cap["lam0"]); l1 = P2A(cap["lam1"]); l2 = P2A(cap["lam2"])
                for p in cap["nu"]:
                    assert p[0] >= 0 and p[1] > 0, f"Negative nu multiplier {p}!"
                nua = [(i, P2A(p)) for i, p in enumerate(cap["nu"]) if p[0] != 0]
                certify_L_pos_triangle(r_lo_sq, ("F_cap", sign_F), l0, l1, l2, nua, f"{lbl_base} {cap_key}")
                verify_box_dual_margin(r_lo_f, r_hi_f, c_lo_f, c_hi_f, a1_pair, a2_pair, W1_box, r_lo_sq,
                                       "F_cap", l0, l1, l2, nua, {"bound": F2A(bnd_f)}, f"{lbl_base} {cap_key}", w1_lin, box_env_cache)
            # 2. Verify exact mu-interval chaining from mu_lo_f to -neg_mu_hi_f:
            subs = cert["subs"]
            assert P2F(subs[0]["ma"]) == mu_lo_f and P2F(subs[-1]["mb"]) == -neg_mu_hi_f
            for k in range(len(subs) - 1):
                assert P2F(subs[k]["mb"]) == P2F(subs[k + 1]["ma"])
            # 3. Verify every subinterval dual!
            for k, sub in enumerate(subs):
                ma = P2A(sub["ma"]); mb = P2A(sub["mb"])
                for p in sub["nu"]:
                    assert p[0] >= 0 and p[1] > 0, f"Negative nu multiplier {p}!"
                nua = [(i, P2A(p)) for i, p in enumerate(sub["nu"]) if p[0] != 0]
                if sub["sub_kind"] == "infeas":
                    l0 = P2A(sub["lam0"]); l1 = P2A(sub["lam1"])
                    certify_L_pos_triangle(r_lo_sq, ("infeas",), l0, l1, arb(0), nua, f"{lbl_base} sub{k} infeas")
                    verify_box_dual_margin(r_lo_f, r_hi_f, c_lo_f, c_hi_f, a1_pair, a2_pair, W1_box, r_lo_sq,
                                           "infeas", l0, l1, arb(0), nua, {"ma": ma, "mb": mb}, f"{lbl_base} sub{k} infeas", w1_lin, box_env_cache)
                else:
                    go_f = P2F(sub["gamma_o"]); tv_f = P2F(sub["t_val"])
                    assert Fraction(1, 1) <= go_f <= Fraction(3, 1), f"Invalid gamma_o={go_f}"
                    if go_f > Fraction(1, 1):
                        assert tv_f > Fraction(0, 1), f"Invalid t_val={tv_f}"
                    go = F2A(go_f); tv = F2A(tv_f); alpha = P2A(sub["alpha"])
                    bo = arb(0) if go_f == Fraction(1, 1) else (go - arb(1)) * (arb(1) + arb(1) / tv)
                    pen_coef = arb(0) if go_f == Fraction(1, 1) else (go - arb(1)) * (arb(1) + tv) * (alpha**2)
                    l0 = P2A(sub["lam0"]); l1 = P2A(sub["lam1"]); l2 = P2A(sub["lam2"])
                    certify_L_pos_triangle(r_lo_sq, ("energy", (ma, mb, go, bo, alpha)), l0, l1, l2, nua, f"{lbl_base} sub{k}")
                    verify_box_dual_margin(r_lo_f, r_hi_f, c_lo_f, c_hi_f, a1_pair, a2_pair, W1_box, r_lo_sq,
                                           "energy", l0, l1, l2, nua, {"ma": ma, "mb": mb, "pen_coef": pen_coef}, f"{lbl_base} sub{k}", w1_lin, box_env_cache)
                n_subs += 1
            n_energy += 1
        if (idx_c + 1) % 10 == 0 or (idx_c + 1) == len(certs_2d):
            print(f"    Certified {idx_c + 1}/{len(certs_2d)} 2D boxes ({n_infeas} infeas, {n_energy} energy, {n_subs} mu-subs) [{time.time()-t0:.1f}s]")
    print(f"  [PASS] Stage 4 PASSED in {time.time()-t0:.2f}s!\n")

if __name__ == "__main__":
    t_all = time.time()
    json_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs", "midband_duals.json")
    certify_stage2_bandA()
    certify_stage3_bottom_strip()
    certify_stage4_2d_duals(json_path)
    print(f"==========================================================================")
    print(f"STAGES 2-4 100% RIGOROUSLY CERTIFIED IN flint.arb IN {time.time()-t_all:.2f}s!")
    print(f"==========================================================================")
