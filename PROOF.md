# The Arbitrary-Mean Order-1/2 Tsallis Mutual Information Inequality on the Boolean Cube

- **Author:** Linh V. H. Le (`Unaffiliated, USA`, ORCID `0009-0009-4743-5806`)
- **Repository:** <https://github.com/linh-math-proofs/javanmard-mirrokni-2612-11578-cab28a3cc>
- **Source problem:** arXiv:2612.11578
- **Zenodo DOI:** <https://doi.org/10.5281/zenodo.25087947>
- **Canonical files:** [`RESEARCH_NOTE.pdf`](RESEARCH_NOTE.pdf) · [`RESEARCH_NOTE.tex`](RESEARCH_NOTE.tex) · [`CITATION.cff`](CITATION.cff)

---
## Abstract

We resolve Conjecture~3.11 of Javanmard, Mirrokni, and Woodruff (arXiv:2612.11578v1), proving the arbitrary-mean order-$1/2$ Tsallis mutual information inequality $b_T(\E[g]) - \E[b_T(T_\rho g)] \le b_T(1/2) - b_T((1-|\rho|)/2)$, where $b_T(p) = 2(\sqrt{p}+\sqrt{1-p}-1)$, for every $n \ge 1$, $\rho \in [-1,1]$, and Boolean function $g \colon \{-1,1\}^n \to \{0,1\}$, with equality on $0 < |\rho| < 1$ if and only if $g$ is a dictator or an anti-dictator. By relative convexity of binary Shannon entropy over $b_T$, this yields a direct order-$1/2$ Tsallis proof of the full unbalanced Courtade--Kumar inequality. Every analytic bound and outward-rounded ball-arithmetic certificate uses only algebra, square roots, and logarithms, stitching an $11$-cell, $2$-deck upper-half induction anchor to downward Ornstein--Uhlenbeck continuation across a pure rectangular partition of $(0, 493/1000] \times (0, 1/2)$.

## Introduction and proof overview

The Courtade--Kumar conjecture asks which Boolean function $g$ on the discrete cube $\{-1,1\}^n$ maximizes the mutual information $I(g(X); Y)$ when $X$ is uniform and $Y$ flips each coordinate independently with probability $d = (1 - |\rho|)/2$. For balanced functions, Javanmard, Mirrokni, and Woodruff~\cite{JMW26} established the stronger symmetric order-$1/2$ stability bound across all correlations (Theorems~1.1--1.2 of~\cite{JMW26}). Writing $T_\rho$ for the Bonami--Beckner noise operator and $b_T(p) = 2s_1(p) = 2(\sqrt{p} + \sqrt{1-p} - 1)$ for order-$1/2$ Tsallis entropy, they proved (Lemma~3.8 of~\cite{JMW26}) that binary Shannon entropy $h_2(p) = -p\log_2 p - (1-p)\log_2(1-p)$ is a strictly increasing, strictly convex function of $s_1$, so an arbitrary-mean order-$1/2$ Tsallis bound implies the unbalanced Courtade--Kumar inequality directly. Their Theorem~3.10 proved this bound on $|\rho| \in [9/10, 1]$, leaving the open range $0 < |\rho| < 9/10$ as Conjecture~3.11.

Closing the remaining range confronts two complementary obstacles. Above moderate correlation, the balanced inductive profiles of~\cite{JMW26} (Proposition~4.16) cover unbalanced means only down to $\rho \approx 0.845$, and even re-optimized unshifted induction stalls near $\rho \approx 0.62$ because its kernel vanishes as $\sqrt{1-p}$ near $p = 1$, collapsing the pair surrogate at the upper boundary. Below moderate correlation, downward Ornstein--Uhlenbeck continuation converts a putative counterexample into a crossing with bounded Dirichlet energy, yet near-dictators concentrate influence along a single coordinate while strongly biased functions require separating even and odd Fourier modes rather than reasoning on one-dimensional marginals alone. We overcome both obstacles and settle Conjecture~3.11 completely.

**Theorem.** 
Let $n \ge 1$ be an integer, let $\rho \in [-1, 1]$ with $d = (1 - |\rho|)/2$, and let $g \colon \{-1,1\}^n \to \{0,1\}$ be any Boolean function of arbitrary mean $c = \E[g] \in [0, 1]$. Then
\begin{equation}
  b_T(c) - \E\bigl[b_T(T_\rho g)\bigr] \le b_T(1/2) - b_T(d),
  \qquad\text{equivalently}\qquad
  s_1(c) - \E\bigl[s_1(T_\rho g)\bigr] \le s_1(1/2) - s_1(d).
\end{equation}
For $0 < |\rho| < 1$, equality holds in~(eq:s1-target) if and only if $g$ is a dictator ($g(x) = (1+x_i)/2$) or an anti-dictator ($g(x) = (1-x_i)/2$) for some $i \in \{1, \dots, n\}$. For $\rho = 0$, both sides vanish for every $g$; for $|\rho| = 1$, equality holds if and only if $g$ is balanced ($c = 1/2$).

Applying Lemma~3.8 of~\cite{JMW26} to Theorem~(thm:main) gives the full unbalanced Shannon bound at once.

**Corollary.** 
For every $n \ge 1$, every $\rho \in [-1,1]$, and every Boolean function $g \colon \{-1,1\}^n \to \{0,1\}$, we have $h_2(\E[g]) - \E[h_2(T_\rho g)] \le 1 - h_2((1-|\rho|)/2)$, with equality on $0 < |\rho| < 1$ if and only if $g$ is a dictator or an anti-dictator.

### Proof overview and trust boundary

Symmetries and monotone compression (Lemma~4.4 of~\cite{JMW26}) reduce Theorem~(thm:main) to strict inequality in~(eq:s1-target) for monotone Boolean $g$ with $(\rho, c) \in (0, 9/10) \times (0, 1/2)$. We stitch an upper-half inductive anchor to downward semigroup continuation across the rational correlation anchor $\rho_0 = 493/1000 = 0.493$ over a pure axis-aligned rectangular partition of $(0, 493/1000] \times (0, 1/2)$ defined by $c_A = 23/500$, $c_1 = 1/4$, and $\rbot = 1/8$. Throughout the paper we draw on four classical inequalities: Bonami--Beckner forward hypercontractivity~\cite{Bon70,Bec75}, Borell reverse hypercontractivity~\cite{Bor82,MOS13}, the Harris--FKG correlation inequality~\cite{Har60,FKG71}, and Bobkov--Chang two-point level-$1$ Fourier induction~\cite{Bob97,Cha02}, together with Reverse Minkowski concavity.

Our argument splits into four cleanly separated pieces, using only algebra, square roots, and logarithms throughout (zero hyperelliptic quadrature, zero complex arithmetic, zero Gaussian inverse-CDF or error-function evaluations, and zero trigonometric functions or $\pi$). In Section~2, we construct a unified elementary level-$1$ Fourier envelope $\Belem(c)$ obeying $-\Belem \Belem'' > 1$ via a three-line positive-coefficient cubic bound (Lemma~(lem:belem)), and establish downward continuation together with an integral-free second-derivative convexity criterion and an algebraic Dirichlet comparison (Proposition~(prop:flow)). In Section~3, we cover the upper half $\rho \in [0.49295, 0.90033]$ by adding a linear shift $+\beta p$ to the asymmetric surrogate, removing the $p \to 1^-$ boundary degeneracy without altering coordinate averaging; across 11 contiguous cells in two decks (three unshifted $b_4$ cells and eight shifted $b_6$ cells), Proposition~(prop:upper) overlaps both $9/10$ and $\rho_0 = 493/1000$. In Section~4, supermodular decoupling (Lemma~(lem:supermod)), three degree-$6$ Rademacher majorants (Lemma~(lem:rademacher)), and an integral-free convexity proof of $\partial_z^2 \Psi_{s_1}(z; m) \ge 0$ (Lemma~(lem:psi-convex)) close the entire central-bias rectangle $(0, 1/2] \times [1/4, 1/2)$ via an analytic strip $(0, 1/20]$ and seven contiguous $\rho$-cells on $[1/20, 1/2]$ (Proposition~(prop:smallm)). Finally, in Section~5, we close large imbalance $(0, 493/1000] \times (0, 1/4]$ across three rectangles: extreme bias $c \le 23/500$ falls directly to Borell $q = 1/2$ reverse hypercontractivity; the bottom strip $(0, 1/8] \times [23/500, 1/4]$ is closed by a single closed-form quartic weight $C_4(m)$ with zero slice table; and on the midband $[1/8, 493/1000] \times [23/500, 1/4]$, a four-term algebraic antiderivative $\Falg$ and a two-line Harris--FKG even-Parseval cap (Lemma~(lem:fkg-even)) eliminate influence splitting completely, leaving 19 pure $(\rho, c)$ two-dimensional antipodal pair dual boxes (Proposition~(prop:largem)).

Our trusted computing base separates into three tiers. First, we import only four named results from~\cite{JMW26} (Theorems~1.1--1.2 and~3.10, and Lemmas~3.8 and~4.4). Second, we prove every reduction, functional inequality, singular corner desingularization, convexity identity, and rational overlap analytically below. Third, all finite parameter-space inequalities---the compact core of $\Belem$, the 11 upper-half cells, the central-bias and bottom-strip bounds, the derivative check for $\Falg$, and the 19 midband dual boxes---are certified continuously over their exact real domains in outward-rounded real ball arithmetic (`flint.arb` via `python-flint`) from exact rational data in our companion verification archive, with zero floating-point grid assumptions and a runtime syntax audit confirming strictly elementary square-root and logarithm operations.

## Reductions, the elementary level-$1$ envelope, and semigroup continuation

We equip $\{-1,1\}^n$ with the uniform probability measure, index coordinates by $1, \dots, n$, use base-$2$ logarithms in $h_2$, and use natural logarithms $\ln$ everywhere else. For a Boolean function $g \colon \{-1,1\}^n \to \{0,1\}$ of mean $c = \E[g] \in [0,1]$, we set $f = 2g - 1 \in \{-1,1\}$ and signed imbalance $m = -\E[f] = 1 - 2c \in [-1,1]$. On $[-1,1]$, define the even strictly concave profile $D(t) = \sqrt{(1+t)/2} + \sqrt{(1-t)/2} = s_1((1+t)/2) + 1$ and $D_2(t) = \sqrt{2}\,D(t) = \sqrt{1+t} + \sqrt{1-t}$, with $D(0) = \sqrt{2}$, $D(\pm 1) = 1$, and derivatives on $(-1,1)$ given by
\[
  \varphi(t) = -D'(t) = \frac{1}{4}\!\left(\left(\frac{1-t}{2}\right)^{-1/2} - \left(\frac{1+t}{2}\right)^{-1/2}\right),
  \qquad
  b(t) = \sqrt{\varphi'(t)} = \frac{1}{4}\sqrt{\left(\frac{1-t}{2}\right)^{-3/2} + \left(\frac{1+t}{2}\right)^{-3/2}} > 0.
\]
Writing $v(\rho) = D(0) - D(|\rho|) = s_1(1/2) - s_1(d)$ and noting $T_\rho g = (1 + T_\rho f)/2$, our target~(eq:s1-target) is identically $D(m) - \E[D(T_\rho f)] \le v(|\rho|)$.

Standard symmetries reduce Theorem~(thm:main) to strict inequality on $(0, 9/10) \times (0, 1/2)$. At $\rho = 0$, $T_0 g \equiv c$ and $d = 1/2$, so both sides of~(eq:s1-target) vanish; at $|\rho| = 1$, $T_\rho g \in \{0,1\}$ and $d = 0$, so~(eq:s1-target) becomes $s_1(c) \le s_1(1/2)$ with equality precisely when $c = 1/2$. Because $(T_{-\rho} g)(x) = (T_\rho g)(-x)$, antipodal reflection restricts attention to $\rho \in (0, 1)$, and Theorem~3.10 of~\cite{JMW26} resolves $[9/10, 1)$ including equality cases. Likewise, Theorems~1.1--1.2 of~\cite{JMW26} resolve $c = 1/2$ including equality cases, constant functions ($c \in \{0, 1\}$) give $0 < v(\rho)$ on $(0, 1)$, and complementation $g \mapsto 1 - g$ maps $c > 1/2$ to $1 - c < 1/2$ while leaving both sides of~(eq:s1-target) unchanged. By Lemma~4.4 of~\cite{JMW26}, coordinate shifting produces a monotone Boolean function of the same mean $c$ without increasing $\E[s_1(T_\rho g)]$. Proving the strict inequality
\begin{equation}
  s_1(c) - \E\bigl[s_1(T_\rho g)\bigr] < s_1(1/2) - s_1(d),
  \qquad\text{equivalently}\qquad
  D(m) - \E\bigl[D(T_\rho f)\bigr] < v(\rho),
\end{equation}
for every monotone Boolean $g$ with $c \in (0, 1/2)$ and every $\rho \in (0, 9/10)$ therefore establishes Theorem~(thm:main) and its exact equality characterization.

We next construct a single elementary level-$1$ Fourier envelope covering all $c \in [0, 1]$. Write $W_1(h) = \sum_{i=1}^n \widehat{h}(\{i\})^2$ (so $W_1(f) = 4W_1(g)$ for $f = 2g - 1$). Discrete subcubes exceed the Gaussian isoperimetric profile $I(c)$ (for instance, $W_1(\mathrm{AND}_3) = 3/64 = 0.046875 > I(1/8)^2 \approx 0.04238$), while pure rescalings $\lambda I(c/\lambda)$ obeying $\lambda I(1/(2\lambda)) = 1/2$ violate the discrete two-point inequality near $(27/250, 1/2)$. Rather than perturbing $I(c)$ with special functions, we match the second-order small-$x$ asymptotic $I(x) = x\sqrt{2\ln(1/x) - \ln\ln(1/x) + O(1)}$ directly by an elementary formula. For $c \in [0, 1]$, put $x = \min(c, 1-c) \in [0, 1/2]$, set $\Belem(0) = \Belem(1) = 0$, and for $x \in (0, 1/2]$ define
\begin{equation}
  L(x) = \ln\!\left(\frac{1}{2x}\right) \in [0, \infty),
  \qquad
  V(L) = 1 + 2L - \frac{7}{8}\ln\!\left(1 + \frac{2}{3}L\right),
  \qquad
  \Belem(c) = x\sqrt{V(L(x))}.
\end{equation}
Then $\Belem(1/2) = 1/2$ identically and $\lim_{x \to 0^+} x\sqrt{V(L(x))} = 0$. Write $B_s(x) = x\sqrt{V(L(x))}$ for the smooth left branch on $x \in (0, 55/100]$.

**Lemma.** 
Every Boolean function $h \colon \{-1,1\}^n \to \{0,1\}$ of mean $c = \E[h] \in [0, 1]$ satisfies $\sqrt{W_1(h)} \le \Belem(c)$. In addition, $\Belem(c)^2 \le c(1 - c)$ for all $c \in [0, 1]$, and $2 b(m)^2 \Belem((1 - m)/2)^2 \le \frac{\sqrt{2}}{8}(1 - m/5)$ for all $m \in (0, 1/2]$.

**Proof.** 
Set $w = 1 + \frac{2}{3}L > 0$ and $S = \sqrt{V}$. Using $L'(x) = -1/x$, $V'(L) = 2 - \frac{7}{12w}$, and $V''(L) = \frac{7}{18w^2} > 0$, differentiation of $B_s(x) = x S(L(x))$ gives
\[
  B_s'(x) = S(L) - \frac{V'(L)}{2S(L)},
  \qquad
  -B_s(x)B_s''(x) = S(L)\bigl(S'(L) - S''(L)\bigr) = \frac{1}{2}V'(L) - \frac{1}{2}V''(L) + \frac{(V'(L))^2}{4V(L)}.
\]
At $x = 1/2^-$ ($L = 0, w = 1$), $V(0) = 1$ and $V'(0) = 17/12$, so $\kelem = B_s'(1/2) = 1 - 17/24 = 7/24 \in (0, 1)$. For all $L \ge 0$, set $y = \frac{2}{3}L \ge 0$ ($w = 1 + y$). Since $\frac{d}{dy}[\ln(1+y) - \frac{2y}{2+y}] = \frac{y^2}{(1+y)(2+y)^2} \ge 0$, we have $\ln(1+y) \ge \frac{2y}{2+y}$, whence $V(L) \le 1 + 3y - \frac{7y}{4(2+y)}$. Clearing the positive denominator yields
\begin{equation}
  576(1+y)^2(2+y)\,V(L)\bigl(-B_s(x)B_s''(x) - 1\bigr) \ge 72 y^3 + 246 y^2 + 115 y + 18 \ge 18 > 0
\end{equation}
for all $y \ge 0$. Thus $-B_s(x)B_s''(x) > 1$ and $B_s''(x) < 0$ across $(0, 1/2]$, so $\Belem$ is strictly concave and strictly increasing on $[0, 1/2]$ (as $B_s'(x) \ge \kelem = 7/24 > 0$).

By Bobkov--Chang two-point induction~\cite{Bob97,Cha02} and the symmetry $\Belem(1-c) = \Belem(c)$, the inequality $\sqrt{W_1(h)} \le \Belem(c)$ follows once
\[
  G_{\mathrm{el}}(a, b) = \Belem(q)^2 - t^2 - \left(\frac{\Belem(a) + \Belem(b)}{2}\right)^2 \ge 0
  \qquad (0 \le a < b \le 1 - a),
\]
where $q = (a+b)/2 \le 1/2$ and $t = (b-a)/2$. We cover this triangle by four overlapping regions.

First, on the small-$b$ region $0 \le a < b \le 1/10$, we have $L \ge \ln 5$, $V(L) \ge V(\ln 5)$, $V'(L) \in [17/12, 2)$, and $V''(L) > 0$, giving
\[
  B_s'(x) > \sqrt{V(L)} - \frac{1}{\sqrt{V(L)}} \ge \sqrt{V(\ln 5)} - \frac{1}{\sqrt{V(\ln 5)}} > 1 + \frac{1}{V(\ln 5)} \ge 1 + \frac{1}{V(L)} > -B_s(x)B_s''(x) > 1,
\]
where the strict middle inequality is checked directly in `Arb`. Fixing $q \in (0, 1/10)$ and varying $t \in (0, q)$ with $a = q - t$ and $b = q + t$, set $M(t) = (B_s(a) + B_s(b))/2$ and $J_q(t) = B_s(q)^2 - t^2 - M(t)^2$. By~(eq:belem-cubic), $-B_s''(x) > 1/B_s(x)$, so
\[
  -M(t)M''(t) > \frac{B_s(a) + B_s(b)}{4}\!\left(\frac{1}{B_s(a)} + \frac{1}{B_s(b)}\right) = 1 + \sinh^2\!\left(\frac{1}{2}\ln\frac{B_s(b)}{B_s(a)}\right).
\]
Meanwhile, $B_s'(x)/B_s(x) > -B_s''(x)$ on $(0, 1/10]$ gives $\ln(B_s(b)/B_s(a)) = \int_a^b (B_s'/B_s)\,dx > \int_a^b (-B_s'')\,dx = B_s'(a) - B_s'(b) = -2M'(t) > 0$. Since $\sinh u > u$ for $u > 0$, we obtain $J_q''(t) = 2(-M(t)M''(t) - 1 - M'(t)^2) > 0$. As $J_q(0) = J_q'(0) = 0$, integrating twice gives $J_q(t) > 0$ (extending to $a = 0$ by continuity).

Second, near the corner $(0, 1)$ where $s = a + (1-b) \in (0, s_0]$ with $s_0 = 1/100$, the bounds $B_s'(x) > 1$ and $B_s'(x) > -B_s(x)B_s''(x)$ on $(0, 1/10]$ give $\frac{d^2}{dx^2}[B_s(x)^2] = 2((B_s')^2 + B_s B_s'') > 0$, so $\Belem(x)^2$ is strictly convex on $[0, 1/10]$ with $\Belem(0)^2 = 0$. Setting $c' = 1 - b \ge a$ and $d' = c' - a \in [0, s]$, concavity of $\Belem$ on $[0, 1/2]$ and convexity of $\Belem^2$ on $[0, s_0/2] = [0, 1/200]$ yield $((\Belem(a) + \Belem(c'))/2)^2 \le \Belem(s/2)^2 \le (\Belem(s_0/2)^2/s_0)\,s$. On the other hand, $q = (1 - d')/2 \in [495/1000, 1/2]$ and $t = (1-s)/2$; with $M_2 = \max_{[495/1000, 1/2]} |B_s''|$, Taylor's theorem gives $\Belem(q) \ge \frac{1}{2} - \frac{\kelem}{2}s - \frac{M_2}{8}s^2 > 0$ and
\[
  \Belem(q)^2 - \left(\frac{1-s}{2}\right)^2 \ge \left(\frac{1 - \kelem}{2} - \left(\frac{1}{4} + \frac{M_2}{8} - \frac{\kelem^2}{4}\right)s_0\right)s,
\]
which our companion `Arb` script certifies exceeds $(\Belem(s_0/2)^2/s_0)\,s$.

Third, on the near-diagonal strip $0 < b - a \le 1/100$ with $a \in [9/100, 1/2]$, ball arithmetic certifies $B_s'(x) > 0$ on $[1/2, 51/100]$, so $\Belem(b) = B_s(1-b) < B_s(b)$ whenever $b \in (1/2, 51/100]$. Replacing $\Belem$ by $B_s$ only weakens $G_{\mathrm{el}} > 0$ when $q \le 1/2$, and our archive certifies $-B_s B_s'' - 1 - O((b-a)^2) > 0$ across $58$ `Arb` leaves. Fourth, second-order Taylor `Arb` subdivision certifies the compact remainder across $1{,}670$ leaves (with a one-dimensional $b$-centered enclosure along $a = 0$).

Finally, on $(0, 1/200]$, convexity of $\Belem^2$ gives $\Belem(c)^2 \le (200\,\Belem(1/200)^2)\,c < \frac{199}{200}c \le c(1-c)$. On $c \in [495/1000, 1/2]$ ($m = 1 - 2c \in [0, 1/100]$), $2\kelem = 7/12 > 1/5$ closes both $\Belem(c)^2 \le c(1-c)$ and $2 b(m)^2 \Belem((1-m)/2)^2 \le \frac{\sqrt{2}}{8}(1 - m/5)$ via Taylor bounds, and one-dimensional `Arb` subdivision certifies the remaining compact intervals $[1/200, 495/1000]$ and $[1/4, 495/1000]$.

To run downward semigroup continuation below an anchor $\rho_0 \in (0, 1)$, we track the deficit margin $\Delta(\rho) = v(\rho) - (D(m) - \E[D(T_\rho f)])$, the dictator energy cap $\Kflow(\rho) = \rho\varphi(\rho)$, and the discrete order-$1/2$ Tsallis Dirichlet energy
\[
  \calE_{s_1}(u) = \frac{1}{4}\sum_{i=1}^n \E\Bigl[\bigl(\varphi(u(x)) - \varphi(u(x^{\oplus i}))\bigr)\bigl(u(x) - u(x^{\oplus i})\bigr)\Bigr] \ge 0
\]
for $u \colon \{-1,1\}^n \to (-1, 1)$. Let $F(t) = \int_0^t b(s)\,ds$ be the exact odd antiderivative on $[-1, 1]$ (continuous up to $\pm 1$ since $b(s) = O((1 - |s|)^{-3/4})$), let $V_m(z) = D(m) - D(z) - \varphi(m)(z - m) \ge 0$ be the Bregman divergence, and define the spectral-gap residual
\[
  \Psi_{s_1}(z; m) = 2 b(m)(z - m)\bigl(F(z) - F(m)\bigr) - \frac{1}{2}b(m)^2(z - m)^2 - 3 V_m(z).
\]
A key simplification of our proof is that $F$ disappears completely upon taking two $z$-derivatives of $\Psi_{s_1}$, converting global nonnegativity of $\Psi_{s_1}(z; m) + C(z-m)^4$ into a purely algebraic second-derivative check.

**Proposition.** 
Let $g \colon \{-1,1\}^n \to \{0,1\}$ have mean $c \in (0, 1/2)$, set $f = 2g - 1$ ($m = -\E[f] = 1 - 2c \in (0, 1)$), and write $u = -T_\rho f = 1 - 2 T_\rho g$ (so $\E[u] = m$). Suppose $\Delta(\rho_0) > 0$ at an anchor $\rho_0 \in (0, 1)$. If $\Delta(\rho_1) \le 0$ for some $\rho_1 \in (0, \rho_0)$, then there exists a crossing $\rho \in [\rho_1, \rho_0)$ satisfying simultaneously
\begin{equation}
  D(m) - \E[D(u)] = v(\rho)
  \qquad\text{and}\qquad
  \calE_{s_1}(u) \le \Kflow(\rho).
\end{equation}
For every $\rho \in (0, 1)$, the following hold:

- For any odd $C^1$ function $\widetilde{F} \colon (-1, 1) \to \R$ satisfying $|\widetilde{F}'(t)| \le b(t) = \sqrt{\varphi'(t)}$ on $(-1, 1)$, we have $\calE_{s_1}(u) \ge \calE_2(\widetilde{F}(u)) = \sum_{|S| \ge 1} |S|\,\widehat{\widetilde{F}(u)}(S)^2$.

- Taking $\widetilde{F} = F$ yields the one-dimensional spectral-gap bound
\begin{equation}
  \calE_{s_1}(u) \ge 3\bigl(D(m) - \E[D(u)]\bigr) - \frac{1}{2}b(m)^2\rho^2\Bigl((1 - \rho^4)W_1(f) + \rho^4(1 - m^2)\Bigr) + \E\bigl[\Psi_{s_1}(u; m)\bigr],
\end{equation}
where $\Psi_{s_1}(m; m) = \partial_z\Psi_{s_1}(m; m) = 0$ and
\begin{equation}
  \partial_z^2 \Psi_{s_1}(z; m) = 4 b(m)b(z) + 2 b(m)(z - m)b'(z) - b(m)^2 - 3 b(z)^2.
\end{equation}
Hence, for any $C \ge 0$, if $\partial_z^2\Psi_{s_1}(z; m) + 12 C(z - m)^2 \ge 0$ for all $z \in (-1, 1)$, then $\Psi_{s_1}(z; m) + C(z - m)^4 \ge 0$ for all $z \in [-1, 1]$.

- On $(0, 1)$, $Q_1(\rho) = (3v(\rho) - \Kflow(\rho))/\rho^2$ is strictly decreasing and $Q_2(\rho) = v(\rho)/\rho$ is strictly increasing.

**Proof.** 
By evenness of $D$ and oddness of $\varphi$, $u = -T_\rho f$ shares $\E[D(\cdot)]$ and $\calE_{s_1}(\cdot)$ with $T_\rho f$. Because $\Delta$ is continuous on $[0, 1]$, smooth on $(0, 1)$, and positive at $\rho_0$, the last crossing $\rho = \sup\{s \in [\rho_1, \rho_0] : \Delta(s) \le 0\}$ lies in $[\rho_1, \rho_0)$ with $\Delta(\rho) = 0$ and $\Delta'(\rho) \ge 0$. Under the Ornstein--Uhlenbeck generator $Lh(x) = \frac{1}{2}\sum_{i=1}^n(h(x) - h(x^{\oplus i}))$, we have $\frac{d}{d\rho}T_\rho f = \frac{1}{\rho}L T_\rho f$. Differentiating $\E[D(T_\rho f)]$ with $D' = -\varphi$ and symmetrizing across edges gives $\frac{d}{d\rho}\E[D(T_\rho f)] = -\frac{1}{\rho}\calE_{s_1}(u)$. Since $v'(\rho) = \varphi(\rho)$, we get $\rho\Delta'(\rho) = \Kflow(\rho) - \calE_{s_1}(u) \ge 0$, proving~(eq:crossing).

For~(1), along any cube edge with values $x_a < x_b$ in $(-1, 1)$, $|\widetilde{F}'| \le \sqrt{\varphi'}$ and Cauchy--Schwarz give $(\widetilde{F}(x_b) - \widetilde{F}(x_a))^2 = (\int_{x_a}^{x_b} \widetilde{F}'(t)\,dt)^2 \le (\varphi(x_b) - \varphi(x_a))(x_b - x_a)$; averaging over edges yields $\calE_{s_1}(u) \ge \calE_2(\widetilde{F}(u))$.

For~(2), set $H = F(u) - F(m)$. Because $u - m$ has mean zero, Parseval gives $\E[2b(m)(u - m)H - \frac{1}{2}b(m)^2(u - m)^2] = \sum_{|S|\ge 1}(2b(m)\widehat{u}(S)\widehat{H}(S) - \frac{1}{2}b(m)^2\widehat{u}(S)^2)$. For $|S| \ge 2$, $|S|\widehat{H}(S)^2 - (2b(m)\widehat{u}(S)\widehat{H}(S) - \frac{1}{2}b(m)^2\widehat{u}(S)^2) \ge 2(\widehat{H}(S) - \frac{1}{2}b(m)\widehat{u}(S))^2 \ge 0$; for $|S| = 1$, $\widehat{H}(S)^2 - (2b(m)\widehat{u}(S)\widehat{H}(S) - b(m)^2\widehat{u}(S)^2) = (\widehat{H}(S) - b(m)\widehat{u}(S))^2 \ge 0$. Summing over nonempty $S$, applying $\sum_{|S|=1}\widehat{u}(S)^2 = \rho^2 W_1(f) \le \rho^2((1-\rho^4)W_1(f) + \rho^4(1 - m^2))$ (since $W_1(f) \le \Var(f) = 1 - m^2$), and adding $3\E[V_m(u)] = 3(D(m) - \E[D(u)])$ proves~(eq:1d-pe). Differentiating $\Psi_{s_1}(z; m)$ with $F' = b$, $V_m'(z) = \varphi(z) - \varphi(m)$, and $V_m'' = b^2$ yields $\partial_z\Psi_{s_1}(z; m) = 2b(m)(F(z) - F(m)) + 2b(m)(z - m)b(z) - b(m)^2(z - m) - 3(\varphi(z) - \varphi(m))$ (vanishing at $z = m$) and~(eq:psi-d2). Integrating $\partial_z^2[\Psi_{s_1}(z; m) + C(z-m)^4] \ge 0$ twice from $z = m$ gives $\Psi_{s_1}(z; m) + C(z-m)^4 \ge 0$ on $(-1, 1)$, and continuity extends the bound to $[-1, 1]$.

For~(3), $N(\rho) = \rho^3 Q_1'(\rho) = 4\rho\varphi(\rho) - \rho^2\varphi'(\rho) - 6v(\rho)$ satisfies $N(0) = N'(0) = 0$ and $N''(\rho) = -\rho^2\varphi'''(\rho) < 0$ on $(0, 1)$, so $Q_1' < 0$. Likewise $\rho^2 Q_2'(\rho) = \int_0^\rho(\varphi(\rho) - \varphi(t))\,dt > 0$ because $\varphi' > 0$.

## Upper half: $11$-cell, $2$-deck linear-shifted induction

Following Proposition~4.16 of~\cite{JMW26}, we parameterize $\rho \in (0, 1)$ by $s_\rho = \sqrt{1 - \rho^2} = 2\sqrt{d(1-d)}$ and $r = \sqrt{1 + s_\rho} \in (1, \sqrt{2})$, so $s_\rho = r^2 - 1$ and $s_1(d) = r - 1$. Given rational $(L_G, U_G, V_G)$ with $\lambda_G(h) = L_G + U_G h + V_G h^2 > 0$ on $[0, 1]$ and $h_G(p) = 2\sqrt{p(1-p)}$, set
\[
  \Gmid(p) = s_1(p)\,\frac{2p + h_G(p)\lambda_G(h_G(p))}{1 + h_G(p)\lambda_G(h_G(p))}, \qquad p \in [0, 1],
\]
which satisfies $\Gmid(0) = \Gmid(1) = 0$, $\Gmid \ge 0$, $\Gmid(p) + \Gmid(1-p) = 2s_1(p)$, and $\Gmid'(0^+) = 2L_G > 0$. Unshifted induction ($\beta = 0$) stalls near $\rho \approx 0.62$ because $\Gmid(p)$ vanishes as $\sqrt{1-p}$ near $p = 1$, forcing the pair surrogate denominator to vanish at the upper corner. Adding a linear term $+\beta p$ removes this degeneracy while remaining invariant under coordinate averaging: for rational $\beta \ge 0$ and $\alpha \in [0, 1]$, we put $\widetilde{G}(p) = \Gmid(p) + \beta p$ and $\widetilde{S}(p_0, p_1) = \alpha\widetilde{G}(p_1) + (1-\alpha)\widetilde{G}(p_0)$.

**Proposition.** 
Set $r_{\min} = 599/500$ and $r_{\max} = 547/400$, with corresponding correlations $\rho_+ = \rho(r_{\min}) = 0.90033187\dots > 9/10$ and $\rho_- = \rho(r_{\max}) = 0.49295245\dots < \rho_0 = 493/1000$. For every $n \ge 1$, every $\rho \in [\rho_-, 1)$, and every monotone Boolean function $g \colon \{-1,1\}^n \to \{0,1\}$ of mean $c \in (0, 1/2)$, strict inequality~(eq:strict-goal) holds. In particular, $\Delta(\rho_0) > 0$.

**Proof.** 
We certify $\E[\Gmid(T_\rho g)] \ge (r - 1)\widehat{B}(y)$ for every monotone Boolean $g$ of signed mean $y = \E[f] \in [-1, 1]$ across $11$ contiguous rational $r$-cells $[r_0, r_1]$ spanning $[599/500, 547/400]$ in just two decks (Table~(tab:upper)), each carrying a profile polynomial $\widehat{B}(y) = (1 - y^2)P(y)$ with $\widehat{B}(0) = 1$ and $P > 0$ on $[-1, 1]$.

First, if monotone $f$ has signed mean $y$ and at least $k \in \{4, 6\}$ active coordinates $i_1, \dots, i_k$ with minimal active influence $x > 0$, testing against the Rademacher sum $Z_k = X_{i_1} + \dots + X_{i_k}$ gives $kx \le \E[f(X)Z_k] = ty + \E[f(X)(Z_k - t)] \le ty + \E[|Z_k - t|]$ for all $t \in \R$. Evaluating at the parity-matched integers $t = 2j - k$ ($j = 0, \dots, k$) yields the piecewise-linear ceilings
\[
  b_4(y) = \min\!\left\{\frac{3}{8},\; \frac{9}{16} - \frac{|y|}{2},\; 1 - |y|\right\},
  \qquad
  b_6(y) = \min\!\left\{\frac{5}{16},\; \frac{5}{12} - \frac{|y|}{3},\; \frac{65}{96} - \frac{2|y|}{3},\; 1 - |y|\right\}.
\]

Splitting $g$ along an active coordinate attaining $x$ into monotone fibers $g_0 \le g_1$ (signed means $y \mp x$) and putting $p_j = T_\rho g_j$, the noise-averaged values $(1-d)p_1 + d p_0$ and $d p_1 + (1-d)p_0$ have midpoint $(p_0 + p_1)/2$. The linear term $\beta p$ is therefore identically invariant under coordinate averaging: $\E[\widetilde{G}(T_\rho g)] = \frac{1}{2}(\E[\widetilde{G}(p_0)] + \E[\widetilde{G}(p_1)]) + \E[\Dmid(p_0, p_1)]$, where $\Dmid(p_0, p_1) = s_\rho^2 z^2 \Kmid$ ($z = p_1 - p_0$) is the midpoint increment of $\Gmid$ and $\wmid(p_0, p_1) = z - (\Gmid(p_1) - \Gmid(p_0))/(2L_G) = z\Tmid$. By Cauchy--Schwarz, the pointwise pair inequality~(S1),
\begin{equation}
  \Delta_G = \Kmid\bigl(\widetilde{S} + \Lambda \Dmid\bigr) - \mu \Tmid^2 \ge 0
  \qquad (0 \le p_0 < p_1 \le 1,\; d \in [d_0, d_1]),
\end{equation}
implies $\E[\Dmid] \ge s_\rho^2 \mu (\E[\wmid])^2 / (\E[\widetilde{S}] + \Lambda \E[\Dmid])$, where $\E[\widetilde{S}] = \alpha\E[\Gmid(p_1)] + (1-\alpha)\E[\Gmid(p_0)] + \beta((1+y)/2 + (\alpha - 1/2)x)$. Because $\beta$ enters solely as an additive constant in the denominator $\E[\widetilde{S}]$, the partial derivatives with respect to $\E[\Gmid(p_j)]$ are unchanged, so the monotonicity condition~(S5), $1 - \max(\alpha, 1-\alpha)/\Lambda - (r_1^2 - 1)\sqrt{\mu/\Lambda}/L_G > 0$, guarantees that substituting the inductive lower bounds $(r-1)\widehat{B}(y \mp x)$ only weakens the inequality.

We record the boundary desingularization in~(eq:s1) explicitly. Since $(13/16)^2 + (19/32)^2 = 1037/1024 > 1$, three closed coordinate boxes cover $0 \le p_0 < p_1 \le 1$ and remove every corner and diagonal singularity via exact divided differences. Near the upper corner $p_0 = 1 - \eta^2$, $p_1 = 1 - \eta^2\xi^2$ ($\eta \in [0, 13/16]$, $\xi \in [0, 1]$), writing $\Gmid(1 - \eta^2) = \eta R(\eta)$ with smooth $R > 0$ gives $\Kmid = Z_2/\eta^3$ (smooth $Z_2 > 0$ up to $\eta = 0$), $\Dmid = O(\eta)$, and $\Tmid = O(\eta^{-1})$. When $\beta = 0$, $\widetilde{S} = O(\eta)$ forces $\eta^2 \Delta_G$ to balance $Z_2(\widetilde{S} + \Lambda\Dmid)/\eta$ against $\mu\eta^2\Tmid^2$ at $\eta = 0$; when $\beta > 0$, however, $\widetilde{S} = \beta + O(\eta)$, so $\eta^3 \Delta_G|_{\eta=0} = \beta Z_2|_{\eta=0} > 0$, removing the boundary ceiling altogether.

Induction on $|\act(f)|$ then establishes $\E[\Gmid(T_\rho g)] \ge (r - 1)\widehat{B}(y)$ once each cell satisfies~(eq:s1), positivity $P > 0$~(S2), the polynomial inductive step on $\Omega_k = \{(y, x) : |y| \le 1,\, 0 \le x \le b_k(y)\}$ for all $r \in [r_0, r_1]$~(S3) (reduced by $s_\rho$-concavity to $\{r_0, r_1\}$ when $\beta = 0$, and certified directly in three-dimensional $(r, y, x)$ boxes when $\beta > 0$), exact base cases over all nontrivial monotone $S_{k-1}$-orbits ($7$ orbits of $M(3) = 20$ for $k = 4$, and $207$ orbits of $M(5) = 7{,}581$ for $k = 6$)~(S4), monotonicity~(S5), and $[d(r_1), d(r_0)] \subseteq [d_0, d_1]$~(S6).

Averaging $\E[\Gmid(T_\rho g)] \ge (r - 1)\widehat{B}(-m)$ with the monotone dual $g^*(x) = 1 - g(-x)$ via $\Gmid(p) + \Gmid(1-p) = 2s_1(p)$ gives $\E[s_1(T_\rho g)] \ge (r - 1)\Beven(m)$, where $\Beven(m) = \frac{1}{2}(\widehat{B}(m) + \widehat{B}(-m))$. Setting $w = \sqrt{1 - m^2} \in [0, 1]$ and rationalizing twice removes both endpoint singularities:
\[
  \frac{s_1(1/2) - s_1((1+m)/2)}{m^2} = \frac{\sqrt{2} - \sqrt{1+w}}{1 - w^2} = \frac{1}{(\sqrt{2} + \sqrt{1+w})(1+w)}.
\]
Hence~(eq:strict-goal) holds on $[r_0, r_1]$ once condition~(S7), $[(\sqrt{2}+\sqrt{1+w})(1+w)]^{-1} - (r_1 - 1)\Qeven(1 - w^2) > 0$ on $w \in [0, 1]$, holds for the polynomial $\Qeven(u) = (1 - \Beven(\sqrt{u}))/u$.

\begin{table}[ht]
\centering
\small
\begin{tabular}{@{}lcccccc@{}}
\toprule
Deck & Cells & Kernel $(L_G, U_G, V_G)$ & $\beta$ & Ceiling & $\deg P$ ($\deg \widehat{B}$) & Exact $r$-Interval ($\rho$-Interval) \\
\midrule
Deck A & $3$ & $(\tfrac{327}{500},\, -\tfrac{6}{25},\, \tfrac{113}{1000})$ & $0$ & $b_4$ & $20$ ($22$) & $[\tfrac{599}{500},\, \tfrac{131}{100}]$ ($[0.69800,\, 0.90033]$) \\
Deck C & $8$ & $(\tfrac{319}{500},\, -\tfrac{43}{200},\, \tfrac{17}{200})$ & $\tfrac{3}{200}$ & $b_6$ & $24, 26$ ($26, 28$) & $[\tfrac{131}{100},\, \tfrac{547}{400}]$ ($[0.49295,\, 0.69800]$) \\
\bottomrule
\end{tabular}
\caption{The 11-cell, two-deck rational certificate covering $[\rho_-, \rho_+]$. Deck~A knots are $599/500$, $5/4$, $161/125$, $131/100$; Deck~C knots are $131/100$, $661/500$, $667/500$, $2697/2000$, $1357/1000$, $6807/5000$, $273/200$, $2733/2000$, $547/400$, with $\deg P = 26$ on $[1357/1000, 6807/5000]$ and $[6807/5000, 273/200]$ and $\deg P = 24$ on the other six cells.}

\end{table}

Our companion `Arb` verifier certifies~(S1)--(S7) continuously across all $11$ cells of Table~(tab:upper) via Taylor models. Exact rational arithmetic confirms both endpoint overlaps:
\[
  (r_{\min}^2 - 1)^2 = \frac{11837657601}{62500000000} < \frac{19}{100} = 1 - \left(\frac{9}{10}\right)^2,
  \qquad
  (r_{\max}^2 - 1)^2 = \frac{19379145681}{25600000000} > \frac{756951}{1000000} = 1 - \left(\frac{493}{1000}\right)^2,
\]
so $\rho_+ > 9/10$ and $\rho_- < \rho_0 = 493/1000$. Combining with Theorem~3.10 of~\cite{JMW26} on $[9/10, 1)$ finishes the proof.

## Central bias: $(0, 1/2] \times [1/4, 1/2)$ via convexity and Rademacher bounds

On the central-bias rectangle $\rho \in (0, 1/2] \supset (0, 493/1000]$ and $m = 1 - 2c \in (0, 1/2]$ ($c \in [1/4, 1/2)$), a monotone function at a crossing~(eq:crossing) faces a sharp dichotomy. If its largest influence $\widehat{f}(\{1\}) = 1 - \delta$ is close to $1$, then $f$ behaves like a dictator perturbed by two coupled $(n-1)$-variable fibers $h_\pm$; we therefore look for a decoupling inequality that splits their joint Tsallis expectation into two independent one-variable marginals controllable by hypercontractivity. Away from dictators, $\delta$ is bounded away from $0$, yet a mean-only envelope cannot detect that the top influence is capped; testing $f$ against its normalized linear part shifted by a threshold $s \ge 0$ brings the fourth and sixth Rademacher cumulants into play and pushes $W_1(f)$ below the spectral-gap threshold in~(eq:1d-pe).

Fix monotone $f = 2g - 1$ with $\E[f] = -m \le 0$ ($m \in (0, 1/2]$) and maximal influence $\widehat{f}(\{1\}) = 1 - \delta \in [0, 1]$ ($\delta \in [m, 1]$). Decomposing along coordinate~$1$ as $f(+1, x') = 1 - 2h_+(x')$ and $f(-1, x') = -1 + 2h_-(x')$ yields Boolean fibers $h_\pm$ of means $p_\pm = (\delta \pm m)/2 \in [0, 1]$.

**Lemma.** 
With $h_\pm$ as above, $U = T_\rho h_+$, $V = T_\rho h_-$, and $\phi_\rho(\xi) = \frac{1}{2}(D_2(\rho - (1+\rho)\xi) + D_2(\rho + (1-\rho)\xi)) - D_2(\rho)$, we have
\begin{equation}
  W_1(f) \le (1 - \delta)^2 + \bigl(\Belem(p_+) + \Belem(p_-)\bigr)^2
  \qquad\text{and}\qquad
  \sqrt{2}\,\Delta(\rho) \ge \E\bigl[\phi_\rho(U)\bigr] + \E\bigl[\phi_\rho(V)\bigr] + \bigl(2 - D_2(m)\bigr).
\end{equation}

**Proof.** 
For every $i \ge 2$, $\widehat{f}(\{i\}) = \widehat{h_-}(\{i\}) - \widehat{h_+}(\{i\})$, so Minkowski's inequality and Lemma~(lem:belem) give the first bound in~(eq:coord1-supermod). For the second, expanding $T_\rho f(\pm 1, x') = \pm\rho - (1\pm\rho)U + (1\mp\rho)V$ and averaging over $x_1$ by evenness of $D_2$ gives $\E[D_2(T_\rho f)] = \E[\Phi_\rho(U, V)]$, where
\[
  \Phi_\rho(\xi, \zeta) = \frac{1}{2}\Bigl(D_2\bigl(\rho - (1+\rho)\xi + (1-\rho)\zeta\bigr) + D_2\bigl(\rho + (1-\rho)\xi - (1+\rho)\zeta\bigr)\Bigr).
\]
Because $D_2'' < 0$ strictly on $(-1, 1)$, $\partial_{\xi\zeta}\Phi_\rho = -\frac{1-\rho^2}{2}(D_2''(\cdot) + D_2''(\cdot)) > 0$ on $(0, 1)^2$. Integrating $\partial_{\xi\zeta}\Phi_\rho \ge 0$ over $[0, U] \times [0, V]$ with $\Phi_\rho(0, 0) = D_2(\rho)$ and $\Phi_\rho(\xi, 0) = \Phi_\rho(0, \xi) = D_2(\rho) + \phi_\rho(\xi)$ yields the second bound in~(eq:coord1-supermod).

For any certified two-term lower bound $\phi_\rho(\xi) \ge \rho|D_2'(\rho)|\xi - c_2\xi^2 - c_{10}\xi^{10}$ on $[0, 1]$ ($c_2, c_{10} \ge 0$), Bonami--Beckner hypercontractivity~\cite{Bon70,Bec75} bounds $\E[U^2] \le p_+^{2/(1+\rho^2)}$ and $\E[U^{10}] \le p_+^{10/(1+9\rho^2)}$ (and symmetrically for $V$). For $p_+ \le 1/2$, Parseval and Lemma~(lem:belem) also yield $\E[U^2] \le p_+^2 + \rho^4 p_+(1-p_+) + \rho^2(1-\rho^2)\Belem(p_+)^2$, which increases in $\rho$ because $\Belem(p_+)^2 \le p_+(1-p_+)$.

**Lemma.** 
Let $P(z) = c_0 + c_2 z^2 + c_4 z^4 + c_6 z^6$ ($c_6 \ge 0$) satisfy $P(z) \ge \max(|z|, s)$ on $\R$ for some $s \ge 0$, and put $B_0 = c_0 + c_2 + 3c_4 + 15c_6$, $B_4 = -2c_4 - 30c_6$, and $B_6 = 16c_6$. For every Boolean $f \colon \{-1,1\}^n \to \{-1,1\}$ with $\E[f] = -m$, $W_1(f) > 0$, and $\gamma^2 = \min(1, (1-\delta)^2/W_1(f))$, we have
\begin{equation}
  \sqrt{W_1(f)} \le B_0 + \max\bigl(B_4 + B_6\gamma^2,\, 0\bigr)\,\gamma^2 - m s.
\end{equation}

**Proof.** 
Set $Z(x) = W_1(f)^{-1/2}\sum_{i=1}^n \widehat{f}(\{i\})x_i = \sum_{i=1}^n u_i x_i$. Then $\sum u_i^2 = 1$, $S_4 = \sum u_i^4 \le \gamma^2$, and $S_6 = \sum u_i^6 \le \gamma^2 S_4$. Because $|f| = 1$ and $Z$ is symmetric, $\sqrt{W_1(f)} + ms = \E[f(Z - s)] \le \E[|Z - s|] = \E[\max(|Z|, s)] \le \E[P(Z)]$. Expanding the exact Rademacher moments $\E[Z^2] = 1$, $\E[Z^4] = 3 - 2S_4$, and $\E[Z^6] = 15 - 30S_4 + 16S_6$ yields $\E[P(Z)] = B_0 + B_4 S_4 + B_6 S_6 \le B_0 + \max(B_4 + B_6\gamma^2, 0)\gamma^2$.

To apply~(eq:1d-pe) without ever evaluating the hyperelliptic antiderivative $F$, we prove $\Psi_{s_1}(z; m) \ge 0$ globally on $[0, 1/2] \times [-1, 1]$ by differentiating twice via~(eq:psi-d2).

**Lemma.** 
For every $m \in (0, 1)$ and $z \in (-1, 1)$ satisfying $t = b(z)/b(m) \ge 8$, we have the Reverse-Minkowski boundary bound
\begin{equation}
  \frac{\partial_z^2 \Psi_{s_1}(z; m)}{b(m)^2} \ge t^2\!\left(\frac{3}{2} t^{1/3} - 3\right) + \frac{5}{2} t - 1 \ge 19 > 0.
\end{equation}
For all $m \in [0, 1/2]$ and $z \in (-1, 1)$, we have $\partial_z^2 \Psi_{s_1}(z; m) \ge 0$; hence $\Psi_{s_1}(z; m) \ge 0$ across $[0, 1/2] \times [-1, 1]$.

**Proof.** 
We first prove~(eq:rev-mink). By the Reverse Minkowski inequality for exponent $p = -3/2 < 1$, the function
\[
  g_{4/3}(z) = b(z)^{-4/3} = 16^{2/3}\!\left(\left(\frac{1-z}{2}\right)^{-3/2} + \left(\frac{1+z}{2}\right)^{-3/2}\right)^{-2/3}
\]
is strictly concave on all of $(-1, 1)$. Concavity $(z - m)g_{4/3}'(z) \le g_{4/3}(z) - g_{4/3}(m)$ reads $-\frac{4}{3}(z - m)b(z)^{-7/3}b'(z) \le b(z)^{-4/3} - b(m)^{-4/3}$, so $2(z - m)b'(z) \ge -\frac{3}{2}b(z) + \frac{3}{2}b(z)t^{4/3}$ for $t = b(z)/b(m)$ (valid for both signs of $z$). Substituting into~(eq:psi-d2) gives
\[
  \frac{\partial_z^2 \Psi_{s_1}(z; m)}{b(m)^2} \ge 4t + \left(\frac{3}{2}t^{7/3} - \frac{3}{2}t\right) - 1 - 3t^2 = t^2\!\left(\frac{3}{2}t^{1/3} - 3\right) + \frac{5}{2}t - 1.
\]
For $t \ge 8$, $t^{1/3} \ge 2$ makes both $t^2(\frac{3}{2}t^{1/3} - 3) \ge 0$ and $\frac{5}{2}t - 1 \ge 19 > 0$, proving~(eq:rev-mink).

Now let $m \in [0, 1/2]$ and $z \in (-1, 1)$. Because $b(-z) = b(z)$ and $b'(-z) = -b'(z) \le 0$ for $z \in [0, 1)$,~(eq:psi-d2) gives $\partial_z^2\Psi_{s_1}(-z; m) - \partial_z^2\Psi_{s_1}(z; m) = 4 m b(m) b'(z) \ge 0$, so we may restrict to $z \in [0, 1)$. Set $r = \sqrt{(1-z)/(1+z)} \in (0, 1]$.

On the interior square $(m, z) \in [0, 1/2]^2$, we have $r \in [1/\sqrt{3}, 1] \subset [57/100, 1]$. Exact rational differentiation gives
\[
  \frac{b(z)b''(z)}{(b'(z))^2} - \frac{7}{2} = \frac{20 r^7 + 54 r^5 + 20 r^3 - 7 r^{10} - 7}{6(1-r)^2(r^4 + r^3 + r^2 + r + 1)^2} > 0,
\]
certified in one-dimensional `Arb` on $[57/100, 1]$ (with $(57/100)^2 < 1/3$). Thus $g_{5/2}(z) = b(z)^{-5/2}$ is strictly concave on $[0, 1/2]$, giving $(z - m)g_{5/2}'(z) \le g_{5/2}(z) - g_{5/2}(m)$, i.e., $(z - m)b'(z) \ge \frac{2}{5}b(z)(t^{5/2} - 1)$ where $t = b(z)/b(m) \ge b(0)/b(1/2) > 49/64$. Setting $s = \sqrt{t} > 7/8$,~(eq:psi-d2) yields
\[
  \frac{5\,\partial_z^2\Psi_{s_1}(z; m)}{b(m)^2} \ge 4s^7 - 15s^4 + 16s^2 - 5 = (s - 1)^2\bigl(4s^5 + 8s^4 + 12s^3 + s^2 - 10s - 5\bigr) \ge 0,
\]
since $Q(s) = 4s^5 + 8s^4 + 12s^3 + s^2 - 10s - 5$ has $Q'(s) > 0$ on $[7/8, \infty)$ and $Q(7/8) > 0$.

On the transition band $m \in [0, 1/2]$, $z \in [1/2, 3/5]$, we have $r \in [1/2, 1]$, where $5r^3 + 12r^5 \ge 5/8 + 12/32 = 1$ and $5r^7 > r^{10}$ give
\[
  \frac{b(z)b''(z)}{(b'(z))^2} - 3 = \frac{2\bigl(5r^7 + 12r^5 + 5r^3 - r^{10} - 1\bigr)}{3(1-r)^2(r^4 + r^3 + r^2 + r + 1)^2} > 0.
\]
Hence $b(z)^{-2}$ is strictly concave on $[0, 3/5]$, giving $(z - m)b'(z) \ge \frac{1}{2}b(z)(t^2 - 1)$; since $t \ge 1$ for $m \le 1/2 \le z$, we obtain $\partial_z^2\Psi_{s_1}(z; m)/b(m)^2 \ge t^3 - 3t^2 + 3t - 1 = (t - 1)^3 \ge 0$.

On the outer band $z \in [3/5, 63/64]$, differentiating~(eq:psi-d2) gives $\frac{\partial_z^3\Psi_{s_1}(z; m)}{2b(m)} = H_z(m) = (z - m)b''(z) - 3(b(z)/b(m) - 1)b'(z)$. Because $b(m)^{-2}$ is concave and positive on $[0, 1/2]$, $b(m)^{-1}$ is also concave, so $b'(m)/b(m)^2$ increases on $[0, 1/2]$ with $\max_{m \in [0, 1/2]} 3b'(m)/b(m)^2 = 3b'(1/2)/b(1/2)^2 < 5$. Our archive certifies $b''(z) - 5 b(z)b'(z) > 0$ and $H_z(1/2) > 0$ across $z \in [3/5, 63/64]$ in $353$ one-dimensional `Arb` leaves; therefore $\partial_m H_z(m) < 0$, $H_z(m) \ge H_z(1/2) > 0$, and $\partial_z^2\Psi_{s_1}(z; m) \ge \partial_z^2\Psi_{s_1}(3/5; m) \ge 0$. Finally, on the tail $z \in [63/64, 1)$, ball arithmetic verifies $b(63/64) > 8b(1/2) \ge 8b(m)$, so~(eq:rev-mink) gives $\partial_z^2\Psi_{s_1}(z; m) > 0$. Proposition~(prop:flow)(2) then yields $\Psi_{s_1}(z; m) \ge 0$ on $[0, 1/2] \times [-1, 1]$.

**Proposition.** 
No monotone Boolean function $g \colon \{-1,1\}^n \to \{0,1\}$ with $c \in [1/4, 1/2)$ ($m = 1 - 2c \in (0, 1/2]$) can violate~(eq:strict-goal) or attain a crossing~(eq:crossing) at any correlation $\rho \in (0, 1/2]$.

**Proof.** 
By Proposition~(prop:flow)(2) and Lemma~(lem:psi-convex), at any crossing~(eq:crossing) on $(0, 1/2] \times [0, 1/2]$ we have $\calE_{s_1}(u) > \Kflow(\rho)$ whenever
\begin{equation}
  (1 - \rho^4)W_1(f) + \rho^4(1 - m^2) < \frac{Q_1(\rho)}{\frac{1}{2}b(m)^2}.
\end{equation}
Our companion `Arb` verifier certifies three exact-rational degree-$6$ Rademacher majorants $P_0, P_1, P_2$ satisfying $P_j(z) \ge \max(|z|, s_j)$ on $[0, \infty)$ for Lemma~(lem:rademacher), with parameter tuples $(s, c_0, c_2, c_4, c_6)$ equal to
\[
  \Bigl(\frac{33}{100},\, \frac{33350}{10^5},\, \frac{81552}{10^5},\, -\frac{13635}{10^5},\, \frac{993}{10^5}\Bigr),
  \quad
  \Bigl(\frac{60}{100},\, \frac{60050}{10^5},\, \frac{46870}{10^5},\, -\frac{3310}{10^5},\, \frac{120}{10^5}\Bigr),
  \quad
  \Bigl(\frac{90}{100},\, \frac{90060}{10^5},\, \frac{26620}{10^5},\, \frac{370}{10^5},\, 0\Bigr).
\]

On the analytic strip $\rho \in (0, 1/20]$ and $m \in [0, 1/2]$, three subcases close uniformly: when $4\rho^2 \le m \le 1/2$, Lemma~(lem:belem) gives $2 b(m)^2 \Belem((1-m)/2)^2 \le \frac{\sqrt{2}}{8}(1 - m/5) \le \frac{\sqrt{2}}{8}(1 - \frac{4}{5}\rho^2)$, which satisfies~(eq:w1-thresh); when $0 \le m \le 4\rho^2$ and $\delta \ge \frac{3}{5}\rho^2$, coordinate-$1$ splitting~(eq:coord1-supermod) (via convexity of $\Belem^2$ on $[0, 1/100]$ for $\delta \in (0, 1/50]$, `Arb` enclosure on $[1/50, 9/20]$, and $P_0$ on $[9/20, 1]$) satisfies~(eq:w1-thresh); and when $0 \le m \le \delta \le \frac{3}{5}\rho^2$, Lemma~(lem:supermod) with $\phi_\rho(\xi) \ge \rho|D_2'(\rho)|\xi - \frac{3}{5}\xi^2$ certifies $\Delta(\rho) > 0$ directly.

On $[1/20, 1/2] \times [0, 1/2]$, we partition $[1/20, 1/2]$ into seven contiguous rational $\rho$-cells with knots $1/20$, $1/10$, $9/40$, $7/20$, $71/160$, $151/320$, $311/640$, $1/2$. Across 1,179 adaptive `Arb` leaves in $(m, \delta)$, each leaf certifies either~(eq:w1-thresh) via Lemma~(lem:belem),~(eq:coord1-supermod), or~(eq:deg6), or $\Delta(\rho) > 0$ directly via Lemma~(lem:supermod).

## Large imbalance: $(0, 493/1000] \times (0, 1/4]$ and proof of Theorem~(thm:main
)

It remains to cover the rectangle $\rho \in (0, 493/1000]$ and $c \in (0, 1/4]$ ($m = 1 - 2c \in [1/2, 1)$), split cleanly along the two constant lines $c_A = 23/500 = 0.046$ ($m_A = 227/250$) and $\rbot = 1/8 = 0.125$.

### Band A: extreme imbalance $(0, 1/2] \times (0, 23/500]$

For any Boolean $g$ of mean $c \in (0, 1/2)$, applying Borell's $q = 1/2$ reverse hypercontractivity~\cite{Bor82,MOS13} to $g$ and $1 - g$ with exponent $\theta = 1/(2 - \rho^2) \in (1/2, 1)$ gives $\E[\sqrt{T_\rho g}] \ge c^\theta$ and $\E[\sqrt{1 - T_\rho g}] \ge (1 - c)^\theta$. Hence
\[
  s_1(c) - \E\bigl[s_1(T_\rho g)\bigr] \le \bigl(\sqrt{c} - c^\theta\bigr) + \bigl(\sqrt{1 - c} - (1 - c)^\theta\bigr) = \Gamma_\rho(c).
\]
Because $p \mapsto p^{1/2} - p^\theta$ is strictly concave on $(0, 1)$, $\Gamma_\rho'(c) > 0$ on $(0, 1/2)$, so $\max_{c \in (0, c_A]} \Gamma_\rho(c) = \Gamma_\rho(23/500)$. Our `Arb` archive certifies $\Gamma_\rho(23/500) < v(\rho)$ across all $\rho \in (0, 1/2]$ directly---analytically on $(0, 1/50]$ using $v(\rho) \ge \frac{\sqrt{2}}{8}\rho^2$ and across $3{,}925$ one-dimensional leaves on $[1/50, 1/2]$---without needing continuation.

### Bottom strip: $(0, 1/8] \times [23/500, 1/4]$ via a single closed-form quartic weight

On $\rho \in (0, 1/8]$ and $c \in [23/500, 1/4]$ ($m \in [1/2, 227/250]$), we define the single closed-form positive, strictly increasing weight
\[
  C_4(m) = \frac{11}{250}\,\frac{m^2 - 6/25}{(1 - m)^{7/2}} > 0, \qquad m \in \left[\frac{1}{2}, \frac{227}{250}\right].
\]
We certify $\Psi_{s_1}(z; m) + C_4(m)(z - m)^4 \ge 0$ across $[1/2, 227/250] \times [-1, 1]$ via Proposition~(prop:flow)(2) by verifying $\partial_z^2\Psi_{s_1}(z; m) + 12 C_4(m)(z - m)^2 \ge 0$ on $(-1, 1)$, with zero slice table and zero integrals. On the boundary tails $|z| \in [1023/1024, 1)$, ball arithmetic verifies $\min_{|z| \ge 1023/1024} b(z) > \frac{1}{4}\cdot 2048^{3/4} > 8 b(227/250) \ge 8 b(m)$, so Lemma~(lem:psi-convex) (inequality~(eq:rev-mink)) yields $\partial_z^2\Psi_{s_1}(z; m) \ge 19 b(m)^2 > 0$. On the compact core $[1/2, 227/250] \times [-1023/1024, 1023/1024]$, two-dimensional `Arb` subdivision certifies the second-derivative lower bound across 52,611 leaves, using the fourth derivative $\partial_z^4[\Psi_{s_1} + C_4(m)(z - m)^4] > 0$ near the diagonal $z = m$ where the value and first three $z$-derivatives vanish.

Since $\sqrt{3}\rho \le \sqrt{3}/8 < 1$, Bonami--Beckner $(4, 2)$ hypercontractivity~\cite{Bon70,Bec75} gives
\[
  \E\bigl[(u - m)^4\bigr] = 16\,\|T_\rho(g - c)\|_4^4 \le 16\,\|T_{\sqrt{3}\rho}(g - c)\|_2^4 \le 16\rho^4\Bigl(3W_1(g) + 9\rho^2 c(1 - c)\Bigr)^2.
\]
Combining~(eq:1d-pe) with $W_1(g) \le \Belem(c)^2$ (Lemma~(lem:belem)), decreasing $Q_1(\rho) \ge Q_1(1/8)$ (Proposition~(prop:flow)(3)), and dividing cleanly by $\rho^2$ eliminates any $0/0$ singularity as $\rho \to 0^+$: at any crossing~(eq:crossing), $\calE_{s_1}(u) > \Kflow(\rho)$ follows once
\[
  Q_1(1/8) - \frac{1}{2}b(m)^2\Bigl(4\Belem(c)^2 + \frac{1 - m^2}{8^4}\Bigr) - \frac{16}{8^2}C_4(m)\Bigl(3\Belem(c)^2 + \frac{9}{8^2}c(1 - c)\Bigr)^2 > 0,
\]
which our archive certifies across all $m \in [1/2, 227/250]$ in $79$ one-dimensional `Arb` leaves.

### Midband rectangle $[1/8, 493/1000] \times [23/500, 1/4]$: algebraic $\Falg$ and $19$ zero-split duals

To eliminate hyperelliptic quadrature completely on the midband, we introduce for $p \in [0, 1]$ ($t = 2p - 1 \in [-1, 1]$) the $4$-term pure algebraic odd function
\begin{equation}
  \Falg(2p - 1) = 2\bigl(p^{1/4} - (1-p)^{1/4}\bigr) + \frac{1323}{10000}\bigl(p^{7/4} - (1-p)^{7/4}\bigr) - \frac{3845}{10000}(2p - 1) + \frac{303}{50000}(2p - 1)^3.
\end{equation}
By oddness, checking $0 < \Falg'(t) < b(t) = \sqrt{\varphi'(t)}$ on $(-1, 1)$ reduces to $p = (1+t)/2 \in (0, 1/2]$. Substituting $p = u^4$ ($u \in (0, 17/20]$ since $(17/20)^4 > 1/2$) and multiplying by $4u^3 > 0$ desingularizes the boundary $u = 0$ completely:
\[
  0 < 1 + u^3\,\br(u) < \sqrt{1 + u^6(1 - u^4)^{-3/2}},
\]
where $\br(u) = (1 - u^4)^{-3/4} + \frac{7}{2}\cdot\frac{1323}{10000}(u^3 + (1 - u^4)^{3/4}) + 4(-\frac{3845}{10000} + 3\cdot\frac{303}{50000}(2u^4 - 1)^2)$. Exact rational evaluation gives $\br(0) = -223/100000 < 0$ (settling $u \to 0^+$ at once), and our archive certifies the inequalities across $(0, 17/20]$ in $924$ one-dimensional `Arb` leaves. Proposition~(prop:flow)(1) therefore guarantees $\calE_{s_1}(T_\rho f) \ge \calE_2(\Falg(T_\rho f))$.

Let $\pi$ denote the symmetrized joint law on the triangle $\calT = \{(p, q) : 0 \le p \le q \le 1\}$ of the antipodal pair $(P(x), Q(x)) = (T_\rho g(x), T_\rho g(-x))$, and set $A = (P + Q)/2 = (T_\rho g)_{\mathrm{even}}$.

**Lemma.** 
For every monotone Boolean function $g \colon \{-1,1\}^n \to \{0,1\}$ of mean $c = \E[g] \in [0, 1]$ and every $\rho \in [-1, 1]$,
\begin{equation}
  \E_\pi\!\left[\left(\frac{p + q}{2}\right)^2\right] = \E[A^2] \le c^2 + \frac{1}{2}\rho^4 c(1 - c).
\end{equation}

**Proof.** 
Because $A = (T_\rho g)_{\mathrm{even}}$ is supported solely on even Fourier levels ($|S| = 0$ and even $|S| \ge 2$), Parseval gives
\[
  \E[A^2] - c^2 = \sum_{|S|\ge 2\text{ even}} \rho^{2|S|}\,\widehat{g}(S)^2 \le \rho^4 \sum_{|S|\ge 2\text{ even}} \widehat{g}(S)^2 = \rho^4\!\left(\E\!\left[\left(\frac{g(x) + g(-x)}{2}\right)^2\right] - c^2\right).
\]
Since $g \in \{0, 1\}$ is monotone increasing, $x \mapsto g(-x)$ is monotone decreasing, so the Harris--FKG inequality~\cite{Har60,FKG71} yields $\E[g(x)g(-x)] \le \E[g(x)]\E[g(-x)] = c^2$. Substituting $\E[((g(x) + g(-x))/2)^2] = \frac{1}{4}(2c + 2\E[g(x)g(-x)]) \le (c + c^2)/2$ gives $\E[A^2] - c^2 \le \rho^4((c + c^2)/2 - c^2) = \frac{1}{2}\rho^4 c(1 - c)$.

With $\Falg$ and Lemma~(lem:fkg-even), every constraint on the midband depends solely on $(\rho, c)$ with zero coordinate-influence splits. At any crossing~(eq:crossing), $\E_\pi[(s_1(p) + s_1(q))/2] = s_1(c) - v(\rho)$. Decomposing $H = \Falg(2 T_\rho g - 1)$ into even and odd parts $\He = (\Falg(2P-1) + \Falg(2Q-1))/2$ and $\Ho = (\Falg(2P-1) - \Falg(2Q-1))/2$, Proposition~(prop:flow)(1) and $W_1(H) \le \E[\Ho^2]$ yield, for every weight $\gamma_o \in [1, 3]$,
\[
  \calE_{s_1}(T_\rho f) \ge \calE_2(H) \ge 2\Var(\He) + 3\E[\Ho^2] - 2W_1(H) \ge 2\Var(\He) + \gamma_o \E[\Ho^2] - (\gamma_o - 1)W_1(H).
\]
When $\gamma_o = 1$, the $W_1(H)$ term vanishes identically. For $\gamma_o \in (1, 3]$, writing $\Podd = (P - Q)/2$ and applying Young's inequality $\|u + v\|_2^2 \le (1+t)\|u\|_2^2 + (1+1/t)\|v\|_2^2$ ($t > 0$) to the level-$1$ projection $\Pi_1 \Ho = \alpha\,\Pi_1\Podd + \Pi_1(\Ho - \alpha\Podd)$ gives $W_1(H) \le (1+t)\alpha^2\rho^2 W_1(g) + (1+1/t)\E[(\Ho - \alpha\Podd)^2]$ with $W_1(g) \le \Belem(c)^2$. On any subinterval $[\mu_a, \mu_b]$ containing $\mu = \E[\He]$, the exact identity $\Var(\He) = \E[(\He - \mu_a)(\He - \mu_b)] + (\mu - \mu_a)(\mu_b - \mu) \ge \E[(\He - \mu_a)(\He - \mu_b)] \ge \E[(\He - \mu_a)(\He - \mu_b)] - (\mu_b - \mu_a)^2/4$ linearizes the even-part variance (retaining the conservative slack $-(\mu_b - \mu_a)^2/4$ used by the companion verifier): setting $b_o = (\gamma_o - 1)(1 + 1/t)$ and $\pen = (\gamma_o - 1)(1+t)\alpha^2$ (both zero when $\gamma_o = 1$), we obtain
\begin{equation}
  \calE_{s_1}(T_\rho f) \ge \E_\pi\!\left[2(\He - \mu_a)(\He - \mu_b) + \gamma_o \Ho^2 - b_o(\Ho - \alpha\Podd)^2\right] - \frac{(\mu_b - \mu_a)^2}{2} - \pen\,\rho^2\Belem(c)^2.
\end{equation}

Every monotone $g$ of mean $c$ obeys $\E_\pi[(p+q)/2] = c$ together with 17 elementary linear moment inequalities under $\pi$: five quadratic Parseval and Harris--FKG bounds (using $W_1(g) \le \Belem(c)^2$ and $\Wodd(g) = \frac{1}{2}\E[g(x)(1 - g(-x))] \le c/2$), namely $\E_\pi[pq] \le c^2$ (Harris--FKG on increasing $P$ and decreasing $Q$) together with
\begin{align*}
  \E_\pi\!\left[\left(\frac{p-q}{2}\right)^2\right] &\le (\rho^2 - \rho^6)\Belem(c)^2 + \frac{1}{2}\rho^6 c, &
  \E_\pi\!\left[\left(\frac{p+q}{2}\right)^2\right] &\le c^2 + \frac{1}{2}\rho^4 c(1-c), \\
  \E_\pi\!\left[\frac{p^2 + q^2}{2}\right] &\le c^2 + (\rho^2 - \rho^4)\Belem(c)^2 + \rho^4 c(1-c),
\end{align*}
and the weighted bound $\E_\pi[\rlo^2(\frac{p+q}{2})^2 + (\frac{p-q}{2})^2] \le \rlo^2 c^2 + (\rho^2 - \rho^6)\Belem(c)^2 + \rho^6 c(1-c)$ for $0 \le \rlo \le \rho$; six global Borell reverse hypercontractivity bounds ($q \in \{1/4, 1/2, 3/4\}$ on $g$ and $1 - g$), $\E_\pi[(p^q + q^q)/2] \ge c^{q/(1+(q-1)\rho^2)}$ and $\E_\pi[((1-p)^q + (1-q)^q)/2] \ge (1-c)^{q/(1+(q-1)\rho^2)}$; and six global Bonami--Beckner forward hypercontractivity bounds ($q \in \{2, 3, 4\}$ on $g$ and $1 - g$), $\E_\pi[(p^q + q^q)/2] \le c^{q/(1+(q-1)\rho^2)}$ and $\E_\pi[((1-p)^q + (1-q)^q)/2] \le (1-c)^{q/(1+(q-1)\rho^2)}$.

**Proposition.** 
No monotone Boolean function $g \colon \{-1,1\}^n \to \{0,1\}$ with $c \in (0, 1/4]$ ($m \in [1/2, 1)$) can violate~(eq:strict-goal) or attain a crossing~(eq:crossing) at any correlation $\rho \in (0, 493/1000]$.

**Proof.** 
Subsections~5.1 and~5.2 settle $(0, 1/2] \times (0, 23/500]$ and $(0, 1/8] \times [23/500, 1/4]$. On the remaining midband rectangle $[1/8, 493/1000] \times [23/500, 1/4]$, our companion archive provides an exact gapless tiling by $19$ pure $(\rho, c)$ boxes ($42$ atomic tiling cells, zero influence splits). On each box, exact-rational dual multipliers $(\lambda_0, \lambda_1, \lambda_2, \nu \ge 0)$ certify strict pointwise positivity of the dual Lagrangian $L(p, q) > 0$ on $\calT$ in `Arb` (using nonsingular quartic charts $p = u^4$ near $0$ and $1 - q = v^4$ near $1$ with second-order Taylor enclosures) together with strict positivity of the dual margin across the entire $(\rho, c)$ box via automatic differentiation (using monotonicity of $\Belem'$ from $\Belem'' < 0$). Two boxes certify crossing infeasibility directly, and $17$ boxes certify $\calE_{s_1}(T_\rho f) > \Kflow(\rho)$ via~(eq:2d-energy) across $100$ $\mu$-subintervals ($92$ with $\gamma_o = 1$, and $8$ with $\gamma_o = 3/2, t = 1, \alpha = 9/5$).

### Completion of the proof of Theorem~(thm:main
 and structural obstructions)

We now assemble Theorem~(thm:main). By Section~2, it suffices to verify~(eq:strict-goal) for every monotone Boolean $g$ with $c \in (0, 1/2)$ and every $\rho \in (0, 9/10)$. Proposition~(prop:upper) establishes~(eq:strict-goal) on $[\rho_-, 1)$ with $\rho_- < \rho_0 = 493/1000$, giving in particular $\Delta(\rho_0) > 0$. Any violation at $\rho_1 \in (0, \rho_0)$ produces a crossing~(eq:crossing) at some $\rho \in [\rho_1, \rho_0) \subset (0, 493/1000]$ by Proposition~(prop:flow), contradicting Proposition~(prop:smallm) when $c \in [1/4, 1/2)$ and Proposition~(prop:largem) when $c \in (0, 1/4]$. This completes the proof of Theorem~(thm:main) and Corollary~(cor:ck).

**Remark.** 
Five ball-certified witnesses in our companion archive explain why the proof must combine uniform-hypercube hypercontractivity with two-dimensional antipodal parity separation rather than a simpler semigroup, Bellman, or one-dimensional reduction:

- *Biased reversible Markov semigroup.* On a single $\operatorname{Bernoulli}(1/10)$ bit under its reversible channel at $\rho = 1/10$, the order-$1/2$ Tsallis drop exceeds the uniform dictator drop $v(1/10)$ by a ratio of $1.5659 > 1$, ruling out any argument relying solely on general reversible semigroups or spectral gaps.

- *Finite Riemannian geodesic length.* The total metric length $\int_{-1}^1 \sqrt{\varphi'(t)}\,dt = \int_0^1 \sqrt{|s_1''(p)|}\,dp$ lies inside $[3.5085, 3.5092] < 3.51$, forcing two-moment Bellman ODEs to fail at small mean where $s_1(c) \asymp \sqrt{c}$.

- *Pointwise balanced-lift cusp smoothing.* Any balanced lift $H(x, z) = g(x)u_1(z) + (1 - g(x))u_0(z)$ with $\E[H] = 1/2$ and $c = 1/4$ forces $\E[u_0] \ge 1/3$, replacing the infinite boundary slope $s_1'(0^+) = +\infty$ by the finite slope $s_1'(1/3) = 0.2537 < 13/50$.

- *Discrete-vs-Gaussian Sturm--Liouville two-point gap.* At $c = 1/8$, $W_1(\mathrm{AND}_3) = 3/64 = 0.046875 > I(1/8)^2 \approx 0.04238$, while the rescaled Gaussian ODE limit $\lambda_* I(x/\lambda_*)$ ($\lambda_* \in [1.312, 1.313]$) violates the discrete two-point inequality at $(27/250, 1/2)$ with gap $\approx -6.38 \times 10^{-4} < 0$.

- *One-dimensional vs.\ two-dimensional antipodal parity gap.* At $(\rho, c) = (493/1000, 89/1000)$, the explicit three-point marginal law supported on $\{82/10^4, 1155/10^4, 4426/10^4\}$ satisfies $\E[P] = c$, the crossing equality $\E[s_1(P)] = s_1(c) - v(\rho)$, the variance cap from $\Belem(c)^2$, and all six reverse and six forward one-dimensional hypercontractive moment inequalities ($q \in \{1/4, 1/2, 3/4, 2, 3, 4\}$), yet its one-dimensional spectral-gap energy bound falls strictly below $\Kflow(\rho)$ with ratio $0.9849 < 1$.

## Verification and Acknowledgments

The language models Gemini 4 Carbon and Gemini 4 Neon did the heavy lifting on both the proof and the prose; the author claims no mastery of the subject. Standalone verification scripts are archived at <https://doi.org/10.5281/zenodo.25080909>. The companion `python-flint` (`Arb`) archive `tsallis\_half\_audit\_bundle\_v2.tar.zst` (SHA-256 {\footnotesize`e8648a39efa58618c3738dd2b0080e4c698981c115c866a056adfe48a7813e77`}) certifies every finite inequality continuously over its real domain using only elementary square-root and logarithm arithmetic with zero floating-point grid trust (replayed cleanly in 90.07 seconds, including an independent hypercube check across all 168 monotone four-variable functions and five-variable witnesses); no Lean proof is claimed.

## References

- **[Bec75]** W. Beckner, *Inequalities in Fourier analysis*, Ann. of Math. (2) **102** (1975), no.~1, 159--182.

- **[Bob97]** S. G. Bobkov, *An isoperimetric inequality on the discrete cube, and an elementary proof of the isoperimetric inequality in Gauss space*, Ann. Probab. **25** (1997), no.~1, 206--214.

- **[Bon70]** A. Bonami, *\'Etude des coefficients de Fourier des fonctions de $L^p(G)$*, Ann. Inst. Fourier (Grenoble) **20** (1970), no.~2, 335--402.

- **[Bor82]** C. Borell, *Positivity improving operators and hypercontractivity*, Math. Z. **180** (1982), no.~2, 225--234.

- **[Cha02]** M.-C. Chang, *A polynomial bound in Freiman's theorem*, Duke Math. J. **113** (2002), no.~3, 399--419.

- **[FKG71]** C. M. Fortuin, P. W. Kasteleyn, and J. Ginibre, *Correlation inequalities on some partially ordered sets*, Comm. Math. Phys. **22** (1971), no.~2, 89--103.

- **[Har60]** T. E. Harris, *A lower bound for the critical probability in a certain percolation process*, Math. Proc. Cambridge Philos. Soc. **56** (1960), no.~1, 13--20.

- **[JMW26]** A. Javanmard, V. Mirrokni, and D. P. Woodruff, *A proof of the symmetric $q$-stability conjecture for Boolean functions on $[1/2, 9]$*, arXiv:2612.11578v1, 2026.

- **[MOS13]** E. Mossel, K. Oleszkiewicz, and A. Sen, *On reverse hypercontractivity*, Geom. Funct. Anal. **23** (2013), no.~3, 1062--1097.
