# Arbitrary-Mean Order-1/2 Tsallis, Symmetric Phi-Entropy, and Courtade-Kumar Stability on the Boolean Cube and Gaussian Space

- **Author:** Linh V. H. Le (`Unaffiliated, USA`, ORCID `0009-0009-4743-5806`)
- **Repository:** <https://github.com/linh-math-proofs/javanmard-mirrokni-2612-11578-cab28a3cc>
- **Source problem:** arXiv:2612.11578
- **Zenodo DOI:** <https://doi.org/10.5281/zenodo.25080909>
- **Canonical files:** [`RESEARCH_NOTE.pdf`](RESEARCH_NOTE.pdf) · [`RESEARCH_NOTE.tex`](RESEARCH_NOTE.tex) · [`CITATION.cff`](CITATION.cff)

---
## Abstract

We resolve the arbitrary-mean order-$1/2$ Tsallis stability conjecture of Javanmard, Mirrokni, and Woodruff (Conjecture~3.11 of arXiv:2612.11578v1) across bounded functions, symmetric $\Phi$-entropies, and Gaussian space. For all $n \ge 0$, $\rho \in [-1, 1]$ with $d = (1 - |\rho|)/2$, and $g \colon \{-1, 1\}^n \to [0, 1]$, the entropy $b_T(p) = 2(\sqrt{p} + \sqrt{1-p} - 1)$ satisfies $b_T(\E[g]) - \E[b_T(T_\rho g)] \le b_T(1/2) - b_T(d)$, with equality on $0 < |\rho| < 1$ precisely for dictators and anti-dictators ($n \ge 1$). Every symmetric continuous $H$ with $H(0) = 0$ strictly increasing and convex in $b_T$ inherits this bound without concavity, classifying Tsallis $[1/2, 9/2]$ (including unbalanced Courtade--Kumar), sharp Arimoto $[1/2, \infty]$, R\'enyi $[(\sqrt{22}-2)/4, \infty]$, Jensen--Shannon, and Vincze--Le Cam entropies, alongside a quantitative Hellinger refinement and Gaussian Mehler transfer with strict non-attainment. Self-contained from classical hypercontractivity, Harris--FKG, and two-point induction, the proof combines one high-correlation band, one bivariate upper sheet, and a one-dimensional lower half.

\setcounter{tocdepth}{1}

## Introduction and main results

The Courtade--Kumar conjecture~\cite{CK14}, posed in 2013--2014 and resolved in 2026 by Ky and Tran~\cite{KT26}, Chen et al.~\cite{CGJLMNW26}, and Mahdavifar and Beirami~\cite{MB26}, asked which Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$ maximizes the mutual information $I(g(X); Y)$ when $X$ is uniform on $\{-1, 1\}^n$ and $Y$ flips each coordinate independently with probability $d = (1 - |\rho|)/2$. Writing $T_\rho$ for the Bonami--Beckner noise operator, $s_1(p) = \sqrt{p} + \sqrt{1-p} - 1$, and $b_T(p) = 2s_1(p)$ for the order-$1/2$ Tsallis entropy~\cite{Tsa88}, Javanmard, Mirrokni, and Woodruff~\cite{JMW26} (arXiv:2612.11578v1) established symmetric order-$q$ stability for balanced Boolean functions across $q \in [1/2, 9]$ (their Theorems~1.1--1.3 and Corollary~3.6) and showed (their Lemma~3.8) that relative convexity of binary Shannon entropy $H_1(p) = -p\ln p - (1-p)\ln(1-p)$ over $s_1$ turns arbitrary-mean order-$1/2$ Tsallis stability directly into the unbalanced Courtade--Kumar bound. Their Theorem~3.10 proved the arbitrary-mean order-$1/2$ Tsallis inequality on $|\rho| \in [9/10, 1]$ via a nineteen-band geometric-mean induction, leaving the remaining range $0 < |\rho| < 9/10$ open as Conjecture~3.11.

Closing the full correlation range---and doing so without importing any 2026 results or special functions---confronts two complementary barriers. At moderate and high correlations, unshifted asymmetric induction stalls descending near $\rho \approx 0.621$ before reaching moderate $\rho$ because the pair surrogate vanishes as $p \to 1^-$, while naive variable-weight schedules break concavity in the noise scale $s = b_T(d)$ and force many separate bands. Below moderate correlation, downward Ornstein--Uhlenbeck continuation converts a putative violation into a crossing with bounded Dirichlet energy, yet near-dictators concentrate influence in one coordinate, global nonnegativity of the basic spectral-gap residual fails for sufficiently biased means ($c \le 0.217$, that is, $m \ge 0.566$), and one-dimensional moment relaxations fail above $\rho \approx 0.484$. We resolve Conjecture~3.11 completely and strengthen it to all bounded functions, the full $s_1$-relative-convexity cone $\calC_{s_1}^+$, and Gaussian space.

**Theorem (Arbitrary-mean order-$1/2$ Tsallis stability for bounded functions).** 
Let $n \ge 0$ be an integer, let $\rho \in [-1, 1]$ with $d = (1 - |\rho|)/2$, and let $g \colon \{-1, 1\}^n \to [0, 1]$ be any bounded function of arbitrary mean $c = \E[g] \in [0, 1]$ under the uniform measure on $\{-1, 1\}^n$ (with the $n = 0$ convention $\{-1, 1\}^0 = \{\emptyset\}$ and $(T_\rho g)(\emptyset) = g(\emptyset)$). Set $s_1(p) = \sqrt{p} + \sqrt{1-p} - 1$ and $b_T(p) = 2s_1(p)$. Then
\begin{equation}
\begin{aligned}
  b_T\bigl(\E[g]\bigr) - \E\bigl[b_T(T_\rho g)\bigr] &\le b_T(1/2) - b_T(d), \\
  \text{equivalently}\qquad
  s_1(c) - \E\bigl[s_1(T_\rho g)\bigr] &\le s_1(1/2) - s_1(d).
\end{aligned}
\end{equation}
Equality holds across all $n \ge 0$ and $\rho \in [-1, 1]$ precisely as follows:

- For $\rho = 0$, equality holds in~(eq:s1-target) for every bounded $g \colon \{-1, 1\}^n \to [0, 1]$ (both sides vanish).

- For $|\rho| = 1$, equality holds in~(eq:s1-target) if and only if $n \ge 1$, $g$ is Boolean ($g(x) \in \{0, 1\}$ for all $x$), and $g$ is balanced ($c = 1/2$).

- For $0 < |\rho| < 1$, equality holds in~(eq:s1-target) if and only if $n \ge 1$ and $g$ is a dictator ($g(x) = (1 + x_i)/2$) or an anti-dictator ($g(x) = (1 - x_i)/2$) for some $i \in \{1, \dots, n\}$.

Restricting Theorem~(thm:bounded) to integers $n \ge 1$ and Boolean functions $g \colon \{-1, 1\}^n \to \{0, 1\}$ settles Conjecture~3.11 of Javanmard, Mirrokni, and Woodruff~\cite{JMW26} verbatim across all $\rho \in [-1, 1]$ and $c \in [0, 1]$ with its exact dictator and anti-dictator equality characterization, while independently reproving their balanced $q = 1/2$ Theorems~1.1--1.2 and high-correlation Theorem~3.10 from classical first principles. Moreover, writing $S(p) = s_1(p) + 1 = \sqrt{p} + \sqrt{1-p}$ and squaring $S(p)^2 = 1 + 2\sqrt{p(1-p)}$ yields an immediate quantitative variance-and-bias refinement and bounded-function extension of the Hellinger conjecture of Anantharam, Bogdanov, Chakrabarti, Jayram, and Nair~\cite{ABCJN17} (proved for arbitrary-bias Boolean functions in 2026 by OpenAI~\cite{OpenAI26}; see also Durcik, Fraccaroli, and Roos~\cite{DFR26}).

**Corollary (Quantitative Hellinger inequality).** 
For every $n \ge 0$, every $\rho \in [-1, 1]$ with $d = (1 - |\rho|)/2$, and every bounded $g \colon \{-1, 1\}^n \to [0, 1]$ of mean $c = \E[g]$, setting $h_H(p) = 2\sqrt{p(1-p)}$, $S(p) = \sqrt{p} + \sqrt{1-p}$, and $\Delta_\rho = \sqrt{2} - S(d)$, we have
\begin{equation}
  1 - \sqrt{1 - \rho^2} - \bigl(h_H(c) - \E[h_H(T_\rho g)]\bigr) \ge 2\Delta_\rho\bigl(\sqrt{2} - S(c)\bigr) + \Var\bigl(S(T_\rho g)\bigr) \ge 0,
\end{equation}
with the exact same equality characterization across $\rho = 0$, $|\rho| = 1$, and $0 < |\rho| < 1$ as in Theorem~(thm:bounded).

Because $s_1$ restricts to a strictly increasing homeomorphism from $[0, 1/2]$ onto $[0, \sqrt{2} - 1]$, any symmetric continuous function $H \colon [0, 1] \to \R$ ($H(1-p) = H(p)$, $H(0) = 0$) admits a unique continuous representation $H(p) = \Psi_H(s_1(p))$ on $[0, 1]$. Define the $s_1$-relative-convexity cone
\begin{multline*}
  \calC_{s_1}^+ = \Bigl\{H \in C^0([0, 1]) : H(1 - p) = H(p),\; H(0) = 0, \\
  \Psi_H \text{ is strictly increasing and convex on } [0, \sqrt{2} - 1]\Bigr\}.
\end{multline*}
Every element of $\calC_{s_1}^+$ inherits Theorem~(thm:bounded), without requiring $H$ itself to be concave, and elementary calculus classifies five classical entropy families: Tsallis~\cite{Tsa88}, Arimoto~\cite{Ari71}, R\'enyi~\cite{Ren61}, binary Jensen--Shannon~\cite{Lin91}, and Vincze--Le Cam~\cite{Vin81,LC86}.

**Theorem (Symmetric $\Phi$-entropy cone $\calC_{s_1}^+$ and five-family classification).** 
The cone $\calC_{s_1}^+$ obeys the following stability theorem and exact classifications.

- *Differential criterion and bounded stability without concavity.* A symmetric function $H \in C^0([0, 1]) \cap C^2((0, 1/2))$ with $H(0) = 0$ lies in $\calC_{s_1}^+$ if and only if $H'(p) > 0$ and $H''(p)s_1'(p) - H'(p)s_1''(p) \ge 0$ on $(0, 1/2)$ (note that $H$ need not be concave; if $H \in C^4$ near $1/2$ with $H''(1/2) < 0$, membership requires $H^{(4)}(1/2) \ge 15 H''(1/2)$, and convexity at $0$ requires $\limsup_{p \to 0^+} H(p)/\sqrt{p} < \infty$). For every $H \in \calC_{s_1}^+$, every $n \ge 0$, every $\rho \in [-1, 1]$ with $d = (1 - |\rho|)/2$, and every bounded $g \colon \{-1, 1\}^n \to [0, 1]$,
\begin{equation}
  H\bigl(\E[g]\bigr) - \E\bigl[H(T_\rho g)\bigr] \le H(1/2) - H(d),
\end{equation}
with the exact same equality characterization across $\rho = 0$, $|\rho| = 1$, and $0 < |\rho| < 1$ as in Theorem~(thm:bounded).

- *Sharp classification across five canonical families.* With $H_1(p) = -p\ln p - (1-p)\ln(1-p)$ ($0\ln 0 = 0$; binary Shannon entropy $h_2(p) = H_1(p)/\ln 2$):

- *Tsallis~\cite{Tsa88* and Courtade--Kumar~\cite{CK14}:} $H_q(p) = \frac{1 - p^q - (1-p)^q}{q - 1}$ ($q > 0$, $q \ne 1$) satisfies $H_q \in \calC_{s_1}^+$ if and only if $q \in [1/2, 9/2]$ (with $\Psi_{H_q}'' > 0$ on $(1/2, 9/2]$, recovering the full unbalanced Courtade--Kumar inequality at $q = 1$). Unlike balanced $q$-stability on $[1/2, 9]$~\cite{JMW26}, unbalanced Boolean functions violate~(eq:cone-target) well below $q = 9$: on $n = 2$ at $q = 6$ and $\rho = 1/5$ ($d = 2/5$), $\mathrm{AND}_2(x_1, x_2) = \frac{1+x_1}{2}\frac{1+x_2}{2}$ ($c = 1/4$) gives
\[
  \bigl(H_6(1/2) - H_6(2/5)\bigr) - \bigl(H_6(1/4) - \E[H_6(T_{1/5}\mathrm{AND}_2)]\bigr) = -\frac{2136813251}{2500000000000} < 0.
\]

- *Arimoto~\cite{Ari71* (sharp on the cube):} $A_q(p) = \frac{q}{q - 1}(1 - (p^q + (1-p)^q)^{1/q})$ ($q \in (0, \infty) \setminus \{1\}$, $A_1 = H_1$, $A_\infty(p) = \min(p, 1-p)$) satisfies $A_q \in \calC_{s_1}^+$ if and only if $q \in [1/2, \infty]$ (with $\Psi_{A_q}'' > 0$ for $q \in [1/2, \infty)$). This threshold is globally sharp: for every $q \in (0, 1/2)$, balanced odd majorities $\mathrm{Maj}_{2k+1}$ violate~(eq:cone-target) for $A_q$ as $\rho \to 1^-$ (explicitly, $\mathrm{Maj}_3$ violates~(eq:cone-target) at $q = 1/4$ and $\rho = 499/500$).

- *R\'enyi~\cite{Ren61* (including non-concave $q > 2$ and min-entropy):} $R_q(p) = \frac{1}{1 - q}\ln(p^q + (1-p)^q)$ ($q \in (0, \infty) \setminus \{1\}$, $R_1 = H_1$, $R_\infty(p) = -\ln\max(p, 1-p)$) satisfies $R_q \in \calC_{s_1}^+$ if and only if $q \in [q_R, \infty]$, where $q_R = (\sqrt{22} - 2)/4 \approx 0.672604$ is the positive root of $8q^2 + 8q - 9 = 0$ ($\Psi_{R_q}'' > 0$ on $[q_R, \infty]$, even though $R_q$ is non-concave in $p$ for every $q > 2$; $\mathrm{Maj}_{2k+1}$ violates~(eq:cone-target) for all $q \in (0, 1/2)$).

- *Jensen--Shannon~\cite{Lin91* and Vincze--Le Cam~\cite{Vin81,LC86}:} Both normalized symmetric entropies from uniform,
\[
  \Hjs(p) = \frac{1}{2}H_1(p) + 2\ln 2 - \frac{3}{4}\ln 3 - H_1\!\left(\frac{2p+1}{4}\right),
  \qquad
  \Hvl(p) = \frac{32p(1-p)}{3\bigl(3 + 4p(1-p)\bigr)},
\]
satisfy $\Hjs(0) = \Hvl(0) = 0$ and belong to $\calC_{s_1}^+$ with $\Psi_H'' > 0$ on $(0, \sqrt{2} - 1)$.

Because Theorem~(thm:cone) applies to all bounded functions in arbitrary dimension $n$, block Rademacher discretization transfers~(eq:cone-target) to standard Gaussian space $(\R^n, \gamma_n)$ under the Ornstein--Uhlenbeck (Mehler) semigroup $(U_\rho g)(x) = \E_{Z \sim \gamma_n}[g(\rho x + \sqrt{1 - \rho^2}\,Z)]$, where smoothness turns equality into strict non-attainment.

**Corollary (Gaussian Mehler transfer and strict non-attainment).** 
Let $n \ge 1$, let $\gamma_n$ be the standard Gaussian measure on $\R^n$, and let $\rho \in [-1, 1]$ with $d = (1 - |\rho|)/2$. For every $H \in \calC_{s_1}^+$ and every measurable function $g \colon \R^n \to [0, 1]$,
\begin{equation}
  H\bigl(\E_{\gamma_n}[g]\bigr) - \E_{\gamma_n}\bigl[H(U_\rho g)\bigr] \le H(1/2) - H(d).
\end{equation}
At $\rho = 0$, equality holds for all measurable $g$; at $|\rho| = 1$, equality holds if and only if $g \in \{0, 1\}$ $\gamma_n$-almost everywhere and $\E_{\gamma_n}[g] = 1/2$. For every $0 < |\rho| < 1$ and every $H \in \calC_{s_1}^+$ with strictly convex $\Psi_H$ (including Tsallis $H_q$ on $(1/2, 9/2]$, Shannon $H_1$, Arimoto $A_q$ on $[1/2, \infty)$, R\'enyi $R_q$ on $[q_R, \infty]$, $\Hjs$, and $\Hvl$), strict inequality holds in~(eq:gaussian) for every measurable $g \colon \R^n \to [0, 1]$ (never attained even by halfspaces).

### Proof architecture and trust boundary

Coordinate monotone compression with equality tracking (Lemma~(lem:compress)) reduces Boolean stability across all means $c \in [0, 1]$ (including $c = 1/2$) to strict inequality for monotone non-dictators on $(\rho, c) \in (0, 1) \times (0, 1/2]$. Across the entire parameter plane (Figure~(fig:partition)), our proof imports zero 2026 results and relies on only four classical inequalities---Bonami--Beckner forward hypercontractivity~\cite{Bon70,Bec75}, Borell reverse hypercontractivity~\cite{Bor82,MOS13}, the Harris--FKG correlation inequality~\cite{Har60,FKG71}, and Bobkov--Chang two-point level-$1$ induction~\cite{Bob97,Cha02}---using solely exact rationals, $\sqrt{\cdot}$, and $\ln/\exp$.

Above the anchor $\rho_0 = 12/25$, direct coordinate induction closes the entire upper range: on $[9/10, 1)$, an exact cancellation of $\Kode(d) = (1 + b_T(d)/4)^2$ paired with an affine reciprocal dual ratio $p_2(s)$ collapses all nineteen high-correlation bands of Javanmard, Mirrokni, and Woodruff~\cite{JMW26} into a single universal pure-$\sqrt{\cdot}$ band (Section~3), while on $[0.47942, 0.90033]$, one linear-shifted bivariate polynomial sheet bridges $[9/10, 1)$ past $\rho_0 = 12/25$ (Section~4). Below $\rho_0 = 12/25$, the lower half uses purely one-dimensional bounds without a grid of $\rho$-cells or two-dimensional linear-programming boxes: central bias $c \in [7/40, 1/2]$ combines exact algebraic proofs of supermodular decoupling, a single sum-of-squares Rademacher majorant, and shifted two-dimensional convexity (Section~5), while large imbalance $c \in (0, 7/40]$ combines direct Borell and hypercontractive bounds (Band~A and Zone~A+), quartic compensation on the bottom strip $\rho \le 7/25$, and an explicit one-dimensional moment-dual midband driven by a four-term algebraic antiderivative $\Ffour$ (Section~6). Dyadic hypersimplex lifting, elementary cone classifications, and a Lindeberg--Wasserstein block CLT then deliver Theorems~(thm:bounded) and~(thm:cone) and Corollaries~(cor:hellinger) and~(cor:gaussian) (Section~7).

\begin{figure}[ht]
\centering
\begin{tikzpicture}[x=12.6cm,y=5.4cm,>=stealth]
  
  
  
  \fill[violet!12] (0.85,0) rectangle (1.00,1.00);
  \fill[blue!10] (0.54,0) rectangle (0.85,1.00);
  \fill[green!12] (0,0.50) rectangle (0.54,1.00);
  \fill[yellow!22] (0,0.14) rectangle (0.27,0.50);
  \fill[red!11] (0.27,0.27) rectangle (0.54,0.50);
  \fill[red!22] (0.27,0.14) rectangle (0.54,0.27);
  \fill[orange!18] (0,0) rectangle (0.54,0.14);

  
  \draw[thick] (0,0) rectangle (1.00,1.00);
  \draw[thick] (0.85,0) -- (0.85,1.00);
  \draw[very thick,blue!75!black] (0.54,0) -- (0.54,1.00);
  \draw[thick] (0,0.50) -- (0.54,0.50);
  \draw[thick] (0,0.14) -- (0.54,0.14);
  \draw[thick] (0.27,0.14) -- (0.27,0.50);
  \draw[dashed,red!65!black] (0.27,0.27) -- (0.54,0.27);
  \draw[dotted,green!45!black] (0,0.70) -- (0.54,0.70);

  
  \draw[<->,blue!75!black,thick] (0.01,1.055) -- (0.53,1.055);
  \node[above,font=\scriptsize,blue!75!black] at (0.27,1.055) {OU continuation (direct Band~A, Zone~A+)};
  \draw[<->,violet!70!black,thick] (0.55,1.055) -- (0.99,1.055);
  \node[above,font=\scriptsize,violet!70!black] at (0.77,1.055) {Direct coordinate induction};

  
  \node[align=center,font=\scriptsize] at (0.925,0.50) {**High-$\rho$**\\**Band**\\(\S3)\\pure-$\sqrt{\cdot}$};
  \node[align=center,font=\scriptsize] at (0.695,0.50) {**Upper Sheet** (\S4)\\single linear-shifted\\bivariate profile};
  \node[align=center,font=\scriptsize] at (0.27,0.85) {**Central Bias** (\S5)\\supermodular decoupling + SOS + convexity};
  \node[align=center,font=\scriptsize] at (0.27,0.60) {Shifted convexity (exact Bernstein)};
  \node[align=center,font=\scriptsize] at (0.135,0.32) {**Bottom Strip**\\(\S6.2)\\quartic weight\\+ FKG $(4,2)$-HC};
  \node[align=center,font=\scriptsize] at (0.405,0.385) {**Midband Zone~B**\\(\S6.3)\\1D moment dual + $\Ffour$};
  \node[align=center,font=\scriptsize] at (0.405,0.205) {**Zone~A+**: RHC/FHC};
  \node[align=center,font=\scriptsize] at (0.27,0.07) {**Band~A** (\S6.1): direct Borell $q=1/2$ RHC};

  
  \foreach \x/\lbl in {0/0, 0.27/{\tfrac{7}{25}}, 0.54/{\rho_0=\tfrac{12}{25}}, 0.85/{\tfrac{9}{10}}, 1.00/1} {
    \draw (\x,0) -- (\x,-0.025);
    \node[below,font=\scriptsize] at (\x,-0.025) {$\lbl$};
  }
  
  \foreach \y/\lbl in {0/0, 0.14/{\tfrac{23}{500}}, 0.27/{\tfrac{67}{1000}}, 0.50/{\tfrac{7}{40}}, 0.70/{\tfrac{1}{4}}, 1.00/{\tfrac{1}{2}}} {
    \draw (0,\y) -- (-0.010,\y);
    \node[left,font=\scriptsize] at (-0.010,\y) {$\lbl$};
  }

  \node[below,font=\footnotesize] at (0.50,-0.125) {Correlation $\rho$};
  \node[left,font=\footnotesize,rotate=90,anchor=south] at (-0.085,0.50) {Mean $c = \E[g]$};
\end{tikzpicture}
\caption{Schematic partition (not to scale) of $[0, 1] \times [0, 1/2]$ at the continuation anchor $\rho_0 = 12/25$ (Section~1).}

\end{figure}

Our trusted computing base has two layers beyond the four classical inequalities above: (i)~all reductions, exact algebraic identities, and exact rational and integer Bernstein polynomial proofs verified in exact arithmetic; and (ii)~continuous outward-rounded real ball-arithmetic certification (`python-flint` `flint.arb` and `flint.arb\_poly`) in the companion archive `tsallis\_half\_audit\_\allowbreak bundle\_v4.tar.zst`, with SHA-256 digest
\[
  `\footnotesize cc0cdb7085bbd0fb8a06db5ae83a1373ed5b289a13655a74e3c05fc60ec51da8`,
\]
replayed cleanly in $52.33$ seconds across $87{,}085$ total ball-arithmetic leaves with zero floating-point grid trust and a runtime Python AST self-audit confirming standard-library plus `flint.arb` and `arb\_poly` operations using only $\sqrt{\cdot}$ and $\ln/\exp$, and strictly $\sqrt{\cdot}$ on $[9/10, 1)$.

## Reductions, the elementary level-1 envelope, and semigroup continuation

We equip $\{-1, 1\}^n$ with the uniform probability measure and use natural logarithms $\ln$ throughout. For a Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$ ($n \ge 1$) of mean $c = \E[g] \in [0, 1]$, set $f = 2g - 1 \in \{-1, 1\}$ and $m = -\E[f] = 1 - 2c \in [-1, 1]$. On $[-1, 1]$, define the even strictly concave function $D(t) = \sqrt{(1+t)/2} + \sqrt{(1-t)/2} = s_1((1+t)/2) + 1$ and $D_2(t) = \sqrt{2}\,D(t) = \sqrt{1+t} + \sqrt{1-t}$, with $D(0) = \sqrt{2}$, $D(\pm 1) = 1$, and derivatives on $(-1, 1)$ given by
\begin{align*}
  \varphi(t) &= -D'(t) = \frac{1}{4}\!\left(\left(\frac{1-t}{2}\right)^{-1/2} - \left(\frac{1+t}{2}\right)^{-1/2}\right), \\
  b(t) &= \sqrt{\varphi'(t)} = \frac{1}{4}\sqrt{\left(\frac{1-t}{2}\right)^{-3/2} + \left(\frac{1+t}{2}\right)^{-3/2}}.
\end{align*}
Putting $v(\rho) = D(0) - D(|\rho|) = s_1(1/2) - s_1(d)$ and noting $T_\rho g = (1 + T_\rho f)/2$, inequality~(eq:s1-target) is identically $D(m) - \E[D(T_\rho f)] \le v(|\rho|)$.

To make our proof self-contained and track equality cases down to the balanced line $c = 1/2$, we first record coordinate monotone compression with exact equality characterization (compare Javanmard, Mirrokni, and Woodruff~\cite[Lemma~4.4]{JMW26}).

**Lemma (Coordinate monotone compression).** 
For $f \colon \{-1, 1\}^n \to \{-1, 1\}$ and $i \in \{1, \dots, n\}$, write $f(x) = \bar{f}_i(x_{-i}) + x_i \delta_i(x_{-i})$, where $\bar{f}_i = (f|_{x_i = 1} + f|_{x_i = -1})/2$ and $\delta_i = (f|_{x_i = 1} - f|_{x_i = -1})/2 \in \{-1, 0, 1\}$, and define $(\mathcal{S}_i f)(x) = \bar{f}_i(x_{-i}) + x_i |\delta_i(x_{-i})|$. Then $\tilde{f} = \mathcal{S}_n \cdots \mathcal{S}_1 f$ is monotone Boolean with $\E[\tilde{f}] = \E[f]$, and for every $\rho \in (0, 1)$,
\[
  \E\bigl[D(T_\rho \tilde{f})\bigr] \le \E\bigl[D(T_\rho f)\bigr],
\]
with equality if and only if $f(x) = \tilde{f}(\sigma_1 x_1, \dots, \sigma_n x_n)$ for some $\sigma \in \{-1, 1\}^n$.

**Proof.** 
Since $(\mathcal{S}_i f)|_{x_i = \pm 1}$ equals $\max/\min(f|_{x_i = 1}, f|_{x_i = -1}) \in \{-1, 1\}$, each operator $\mathcal{S}_i$ preserves $\E[f]$ and monotonicity in every coordinate $j \ne i$; hence $\tilde{f}$ is monotone Boolean with $\E[\tilde{f}] = \E[f]$.

Write $T_\rho'$ for the noise operator on $\{-1, 1\}^{n-1}$. Then $T_\rho f = T_\rho' \bar{f}_i + \rho x_i T_\rho' \delta_i$ and $T_\rho(\mathcal{S}_i f) = T_\rho' \bar{f}_i + \rho x_i T_\rho' |\delta_i|$, with $|T_\rho' \delta_i| \le T_\rho' |\delta_i|$ pointwise. Strict concavity of $D$ on $[-1, 1]$ implies $D(c_0 + w_2) + D(c_0 - w_2) \le D(c_0 + w_1) + D(c_0 - w_1)$ whenever $0 \le |w_1| \le w_2$, strictly if $|w_1| < w_2$. Because every transition weight of $T_\rho'$ is strictly positive on $(0, 1)$, equality $|T_\rho' \delta_i| = T_\rho' |\delta_i|$ holds everywhere if and only if $\delta_i$ never takes both $+1$ and $-1$, meaning $\mathcal{S}_i f$ equals either $f$ or $f$ with coordinate $i$ negated. Iterating over $i = 1, \dots, n$ finishes the proof.

Symmetries and Lemma~(lem:compress) reduce the Boolean case of Theorem~(thm:bounded) across all means $c \in [0, 1]$ (including $c = 1/2$) to strict inequality on monotone non-dictators. Indeed, $\rho = 0$ gives $0 = 0$; $|\rho| = 1$ gives $s_1(c) \le s_1(1/2)$ with equality if and only if $c = 1/2$; and constant $g$ ($c \in \{0, 1\}$) gives $0 < v(\rho)$ for $0 < |\rho| < 1$. Because $(T_{-\rho} g)(x) = (T_\rho g)(-x)$ and $s_1(1 - p) = s_1(p)$, we may assume $\rho \in (0, 1)$ and $c \in (0, 1/2]$ ($m = 1 - 2c \in [0, 1)$). Denote by $\act(h)$ the set of active coordinates on which a function $h$ depends. Letting $\tilde{g} = (1 + \tilde{f})/2$ be the monotone compression of $g$ from Lemma~(lem:compress), if $\tilde{g}$ is a dictator $\tilde{g}(x) = (1 + x_k)/2$ (forcing $c = 1/2$), then $\E[s_1(T_\rho g)] \ge \E[s_1(T_\rho \tilde{g})] = s_1(d)$, with equality by Lemma~(lem:compress) if and only if $g(x) = (1 + \sigma_k x_k)/2$. Otherwise $\tilde{g}$ is a monotone non-dictator Boolean function ($|\act(\tilde{g})| \ge 2$) of mean $c \in (0, 1/2]$. Proving the strict inequality
\begin{equation}
  s_1(c) - \E\bigl[s_1(T_\rho g)\bigr] < s_1(1/2) - s_1(d),
  \qquad\text{equivalently}\qquad
  D(m) - \E\bigl[D(T_\rho f)\bigr] < v(\rho),
\end{equation}
for every monotone non-dictator Boolean $g \colon \{-1, 1\}^n \to \{0, 1\}$ with $c \in (0, 1/2]$ and every $\rho \in (0, 1)$ therefore establishes the entire Boolean case of Theorem~(thm:bounded).

We next construct a single elementary level-$1$ Fourier envelope covering all $c \in [0, 1]$. Write $W_1(h) = \sum_{i=1}^n \widehat{h}(\{i\})^2$ (so $W_1(f) = 4 W_1(g)$). Because discrete subcubes exceed the Gaussian isoperimetric profile $I(c)$ and pure rescalings $\lambda I(c/\lambda)$ fail the discrete two-point inequality (Remark~(rem:obstructions)), we match the small-$x$ Gaussian asymptotic
\[
  I(x) = x\sqrt{2\ln(1/x) - \ln\ln(1/x) + O(1)}
\]
directly by an elementary branch $B_s(x) = x\sqrt{V(L(x))}$ on $(0, 55/100]$, where for $c \in [0, 1]$ we put $x = \min(c, 1-c) \in [0, 1/2]$, set $\Belem(0) = \Belem(1) = 0$, and for $x \in (0, 1/2]$ define
\begin{equation}
  L(x) = \ln\!\left(\frac{1}{2x}\right) \in [0, \infty),
  \qquad
  V(L) = 1 + 2L - \frac{7}{8}\ln\!\left(1 + \frac{2}{3}L\right),
  \qquad
  \Belem(c) = B_s(x).
\end{equation}
Here replacing the Gaussian coefficient $1$ of the doubly logarithmic term by $7/8 < 1$ creates the asymptotic ($L \to \infty$) Sturm--Liouville margin $-B_s B_s'' - 1 > 0$. Meanwhile, scaling $L$ by $\kappa = 2/3$ sits just below the $L = 0$ positivity threshold ($\kappa_{\mathrm{crit}} \approx 0.676$ for $V(L) = 1 + 2L - \frac{7}{8}\ln(1 + \kappa L)$) so that $-B_s B_s'' - 1 > 0$ holds all the way up to $x = 1/2$ without shrinking the endpoint slope $B_s'(1/2) = 7/24$ below what the linear-in-$m$ small-$\rho$ slack requires.

**Lemma (Elementary global level-$1$ envelope).** 
Every Boolean function $h \colon \{-1, 1\}^n \to \{0, 1\}$ of mean $c = \E[h] \in [0, 1]$ satisfies $\sqrt{W_1(h)} \le \Belem(c)$. Moreover, $\Belem(c)^2 \le c(1 - c)$ on $[0, 1]$, $2 b(m)^2 \Belem((1 - m)/2)^2 \le \frac{\sqrt{2}}{8}(1 - m/5)$ on $m \in [0, 1/2]$, and $c \mapsto b(1 - 2c)^2 \Belem(c)^2$ is strictly increasing on $[7/40, 1/2]$.

**Proof.** 
Set $y = \frac{2}{3}L \ge 0$ and $S = \sqrt{V}$. Using $V'(L) = 2 - \frac{7}{12(1+y)}$, $V''(L) = \frac{7}{18(1+y)^2}$, and $\ln(1 + y) \ge \frac{2y}{2 + y}$ (as the derivative of their difference is $\frac{y^2}{(1+y)(2+y)^2} \ge 0$), differentiating $B_s(x) = x S(L(x))$ from~(eq:belem-def) gives $B_s'(1/2) = 7/24$ and
\begin{equation}
  576(1+y)^2(2+y)\,V(L)\bigl(-B_s(x)B_s''(x) - 1\bigr) \ge 72y^3 + 246y^2 + 115y + 18 \ge 18 > 0
\end{equation}
for all $y \ge 0$. Hence $-B_s B_s'' > 1$, $B_s'' < 0$, and $B_s'(x) \ge 7/24 > 0$ on $(0, 1/2]$.

By Bobkov--Chang two-point induction~\cite{Bob97,Cha02} and symmetry $\Belem(1-c) = \Belem(c)$, the bound $\sqrt{W_1(h)} \le \Belem(c)$ reduces to certifying
\[
  G_{\mathrm{el}}(a, b) = \Belem\!\left(\frac{a+b}{2}\right)^2 - \left(\frac{b-a}{2}\right)^2 - \left(\frac{\Belem(a) + \Belem(b)}{2}\right)^2 \ge 0
  \quad (0 \le a < b \le 1 - a).
\]
We cover this triangle by four regions, certified across $410$ `Arb` leaves in our companion archive. First, on $0 \le a < b \le 1/5$, we verify $B_s'(x) > -B_s(x)B_s''(x) > 1$ (analytically on $(0, 1/10]$ and across $16$ one-dimensional leaves on $[1/10, 1/5]$). Fixing $q = (a+b)/2$ and setting $M(t) = (B_s(q-t) + B_s(q+t))/2$, inequality~(eq:belem-cubic) gives
\[
  -M(t)M''(t) > 1 + \sinh^2\!\left(\frac{1}{2}\ln\frac{B_s(q+t)}{B_s(q-t)}\right),
  \qquad
  \ln\frac{B_s(q+t)}{B_s(q-t)} = \int_{q-t}^{q+t} \frac{B_s'(x)}{B_s(x)}\,dx > -2M'(t).
\]
Since $\sinh u > u$ for $u > 0$, we obtain $\frac{d^2}{dt^2}(B_s(q)^2 - t^2 - M(t)^2) > 0$, and positivity follows by integrating twice from $t = 0$.

Second, near the corner $(0, 1)$ where $s = a + (1-b) \in (0, 1/10]$, we have $(B_s^2)''(x) = 2V - 3V' + V'' > 2V(L(1/20)) - 6 > 0$, so convexity of $\Belem^2$ on $[0, 1/20]$ closes the corner analytically. Third, $73$ two-dimensional second-order automatic-differentiation leaves certify the near-diagonal strip $(q, t) \in [3/20, 1/2] \times [0, 1/20]$ (using $B_s' > 0$ past $1/2$ so $\Belem(b) \le B_s(b)$). Fourth, $321$ third-order nine-point degree-$(2, 2)$ Bernstein Taylor leaves certify the remaining compact interior. The three auxiliary properties are certified by one-dimensional automatic differentiation ($28$ leaves for strict monotonicity of $b(1-2c)^2\Belem(c)^2$ on $[7/40, 1/2]$).

To run downward semigroup continuation below an anchor $\rho_0 \in (0, 1)$, write $x^{\oplus i}$ for $x \in \{-1, 1\}^n$ with coordinate $i$ negated, and define $\Delta(\rho) = v(\rho) - (D(m) - \E[D(T_\rho f)])$, $\Kflow(\rho) = \rho\varphi(\rho)$, $V_m(z) = D(m) - D(z) - \varphi(m)(z - m) \ge 0$, and the nonlinear and $L^2$ Dirichlet forms
\begin{align*}
  \calE_{s_1}(u) &= \frac{1}{4}\sum_{i=1}^n \E\Bigl[\bigl(\varphi(u(x)) - \varphi(u(x^{\oplus i}))\bigr)\bigl(u(x) - u(x^{\oplus i})\bigr)\Bigr] \ge 0, \\
  \calE_2(h) &= \frac{1}{4}\sum_{i=1}^n \E\Bigl[\bigl(h(x) - h(x^{\oplus i})\bigr)^2\Bigr] = \sum_{|S| \ge 1} |S|\,\widehat{h}(S)^2
\end{align*}
for $u \colon \{-1, 1\}^n \to (-1, 1)$ and $h \colon \{-1, 1\}^n \to \R$. Introducing the antiderivative $F(t) = \int_0^t b(s)\,ds$ converts the nonlinear form $\calE_{s_1}(u)$ via edge Cauchy--Schwarz into the $L^2$ form $\calE_2(F(u))$, whose level-$\ge 2$ spectral gap peels off only the level-$1$ weight $W_1(g)$. For $\gamma > 0$ and $\lambda \in (2, 4]$, define the shifted spectral-gap residual and normalized flow surplus
\begin{equation}
\begin{aligned}
  \Psi_{\gamma, \lambda}(z; m) &= 2\gamma b(m)(z - m)\bigl(F(z) - F(m)\bigr) - \frac{1}{2}\gamma^2 b(m)^2(z - m)^2 - \lambda V_m(z), \\
  Q_\lambda(\rho) &= \frac{\lambda v(\rho) - \Kflow(\rho)}{\rho^2},
\end{aligned}
\end{equation}
writing $\Psi_{s_1} = \Psi_{1, 3}$ and $Q_1 = Q_3$. The canonical choice $(\gamma, \lambda) = (1, 3)$ saturates the diagonal curvature ceiling $\partial_z^2\Psi_{\gamma, \lambda}(m; m) = (4\gamma - \gamma^2 - \lambda)b(m)^2 \ge 0$ at $\gamma = 1$, while $\lambda \in (2, 4]$ is the exact range where $Q_\lambda(0^+) > 0$ ($\lambda > 2$) and $Q_\lambda' < 0$ ($\lambda \le 4$); allowing $(\gamma, \lambda) \ne (1, 3)$ adapts the local curvature at larger bias $m > 1/2$, and taking two $z$-derivatives eliminates the hyperelliptic integral $F$ completely.

**Proposition (Semigroup continuation and shifted spectral gap).** 
Let $g \colon \{-1, 1\}^n \to \{0, 1\}$ be a monotone non-dictator of mean $c \in (0, 1/2]$, set $f = 2g - 1$ with signed imbalance $m = 1 - 2c \in [0, 1)$, and write $u = -T_\rho f = 1 - 2T_\rho g$ (so $\E[u] = m$). Suppose $\Delta(\rho_0) > 0$ at an anchor $\rho_0 \in (0, 1)$. If $\Delta(\rho_1) \le 0$ for some $\rho_1 \in (0, \rho_0)$, then there exists a crossing $\rho \in [\rho_1, \rho_0)$ satisfying simultaneously
\begin{equation}
  D(m) - \E[D(u)] = v(\rho)
  \qquad\text{and}\qquad
  \calE_{s_1}(u) \le \Kflow(\rho).
\end{equation}
Moreover, for all $\rho \in (0, 1)$, $\gamma > 0$, and $\lambda \in (2, 4]$, we have $Q_\lambda'(\rho) < 0$ on $(0, 1)$ with $\lim_{\rho \to 0^+} Q_\lambda(\rho) = \frac{\sqrt{2}}{8}(\lambda - 2) > 0$, and:

- For any odd $C^1$ function $\widetilde{F} \colon (-1, 1) \to \R$ satisfying $|\widetilde{F}'(t)| \le b(t)$ on $(-1, 1)$ (including $\widetilde{F} = F$) and $\beta = \gamma b(m)$,
\begin{equation}
  \calE_{s_1}(u) \ge \calE_2\bigl(\widetilde{F}(u)\bigr) \ge \E\!\left[2\beta(u - m)\bigl(\widetilde{F}(u) - \widetilde{F}(m)\bigr) - \frac{1}{2}\beta^2(u - m)^2\right] - 2\beta^2\rho^2 W_1(g).
\end{equation}

- Taking $\widetilde{F} = F$ in~(eq:alg-sg) gives
\begin{equation}
  \calE_{s_1}(u) \ge \lambda\bigl(D(m) - \E[D(u)]\bigr) - 2\gamma^2 b(m)^2 \rho^2 W_1(g) + \E\bigl[\Psi_{\gamma, \lambda}(u; m)\bigr],
\end{equation}
where $\Psi_{\gamma, \lambda}(m; m) = \partial_z\Psi_{\gamma, \lambda}(m; m) = 0$ and
\begin{equation}
  \partial_z^2 \Psi_{\gamma, \lambda}(z; m) = 4\gamma b(m)b(z) + 2\gamma b(m)(z - m)b'(z) - \gamma^2 b(m)^2 - \lambda b(z)^2.
\end{equation}
For any $C \ge 0$ and $m \ge 0$, $g_C(m, z) = \partial_z^2\Psi_{\gamma, \lambda}(z; m) + 12C(z - m)^2$ obeys $g_C(m, -z) - g_C(m, z) = 4\gamma m b(m)b'(z) + 48 C m z \ge 0$ on $z \in [0, 1)$, so $g_C(m, z) \ge 0$ on $[0, 1)$ implies $\Psi_{\gamma, \lambda}(z; m) + C(z - m)^4 \ge 0$ on $[-1, 1]$.

**Proof.** 
Because $\Delta$ is continuous on $[0, 1]$, smooth on $(0, 1)$, and positive at $\rho_0$, the last crossing $\rho = \sup\{s \in [\rho_1, \rho_0] : \Delta(s) \le 0\}$ lies in $[\rho_1, \rho_0)$ with $\Delta(\rho) = 0$ and $\Delta'(\rho) \ge 0$. Under the Ornstein--Uhlenbeck generator $Lh(x) = \frac{1}{2}\sum_{i=1}^n (h(x) - h(x^{\oplus i}))$, differentiating $\E[D(T_\rho f)]$ with $\frac{d}{d\rho}T_\rho f = \frac{1}{\rho} L T_\rho f$ and $D' = -\varphi$ gives $\frac{d}{d\rho}\E[D(T_\rho f)] = -\frac{1}{\rho}\calE_{s_1}(u)$ by edge symmetrization; since $v'(\rho) = \varphi(\rho)$, we obtain $\rho\Delta'(\rho) = \Kflow(\rho) - \calE_{s_1}(u) \ge 0$, proving~(eq:crossing).

For~(a), along any cube edge with values $a < b$ in $(-1, 1)$, Cauchy--Schwarz gives $(\widetilde{F}(b) - \widetilde{F}(a))^2 \le \bigl(\int_a^b \varphi'(t)\,dt\bigr)(b - a)$, whence $\calE_{s_1}(u) \ge \calE_2(\widetilde{F}(u)) = \sum_{|S| \ge 1} |S|\widehat{H}(S)^2$ for $H = \widetilde{F}(u) - \widetilde{F}(m)$. Completing the square level by level via $|S|\widehat{H}(S)^2 \ge 2\beta\widehat{u}(S)\widehat{H}(S) - \frac{1}{2}\beta^2\widehat{u}(S)^2$ for $|S| \ge 2$ and $\widehat{H}(S)^2 \ge 2\beta\widehat{u}(S)\widehat{H}(S) - \beta^2\widehat{u}(S)^2$ for $|S| = 1$, and noting $\sum_{|S|=1} \widehat{u}(S)^2 = 4\rho^2 W_1(g)$, proves~(eq:alg-sg).

Statement~(b) follows by adding $\lambda\E[V_m(u)] = \lambda(D(m) - \E[D(u)])$, differentiating~(eq:psi-Q-def) twice, using evenness of $b$ and oddness of $b' \ge 0$ on $[0, 1)$, and integrating twice from $z = m$. Finally, writing the Taylor series $\varphi(t) = \sum_{k=0}^\infty c_{2k+1} t^{2k+1}$ ($c_{2k+1} > 0$) gives $Q_\lambda(\rho) = \sum_{k=0}^\infty (\frac{\lambda}{2k+2} - 1)c_{2k+1}\rho^{2k}$, whose coefficients are nonpositive for $k \ge 1$ and strictly negative for all $k \ge 2$ whenever $\lambda \le 4$; hence $Q_\lambda'(\rho) < 0$ on $(0, 1)$.

## High correlation \texorpdfstring{$[9/10, 1)$
{[9/10, 1)}: one universal pure-square-root band}

In the geometric-mean induction of Javanmard, Mirrokni, and Woodruff~\cite[Theorem~3.10]{JMW26}, holding the pair-mixing weight $\alpha$ constant forces nineteen separate $d$-bands across $(0, 1/20]$ because the small-$p$ corner and the bulk inductive step compete across scales (a single constant-$\alpha$ band fails at $d \ge 0.0063$). Conversely, letting $\alpha(s)$ vary affinely in $s = b_T(d)$ breaks $s$-concavity of the inductive coefficients once the slope exceeds $0.072$, destroying the exact two-endpoint reduction. We eliminate both obstructions simultaneously by noticing that $\Kode(d) = 4d(1-d)/b_T(d)^2$ equals $(1 + s/4)^2$ identically and by parameterizing the *reciprocal dual ratio* $p_2(s) = (1 - \alpha(s))/\Lambda(s)$ affinely in $s$.

Fix the exact rational kernel parameters $(L, U, V) = (84/125, -87/500, 197/1000)$, so $\lambda(h) = L + U h + V h^2 \ge L - U^2/(4V) = 499260/788000 > 633/1000$ on $\R$, and define on $p \in [0, 1]$:
\[
  G(p) = b_T(p)\!\left(1 + \frac{2p - 1}{1 + b_T(p)\,\lambda(b_T(p))}\right),
  \qquad
  f_{\mathrm{sh}}(p) = p - \frac{G(p)}{4L}.
\]
Then $G(0) = G(1) = 0$, $G(p) + G(1 - p) = 2 b_T(p)$, $G'(0^+) = 4L$, and $G''(p) < 0$ on $(0, 1)$ (certified across $288$ `Arb` intervals in our archive). For monotone $g$ and its monotone dual $g^*(x) = 1 - g(-x)$, define $y(g) = \E[G(T_\rho g)]/b_T(d)$ and $z(g) = y(g^*) = \E[G(1 - T_\rho g)]/b_T(d)$, so $(y(g) + z(g))/2 = \E[s_1(T_\rho g)]/s_1(d)$.

**Lemma (Exact $\Kode(d)$ cancellation and universal one-band $s$-concavity).** 
Fix exact rationals $\mu_0 = 161/200$, $\Lambda_0 = 203/250$, $p_{2,0} = 237/1000$, and $p_{2,1} = 23/100$, and put $r_0 = \mu_0/\Lambda_0 = 805/812$. For $d \in (0, 1/20]$ with $s = b_T(d) \in (0, b_T(1/20)]$, define
\begin{align*}
  \mu(s) &= \mu_0\!\left(1 + \frac{s}{4}\right)^{\!2}, &
  \Lambda(s) &= \Lambda_0\!\left(1 + \frac{s}{4}\right)^{\!2}, \\
  p_2(s) &= p_{2,0} + p_{2,1} s, &
  \alpha(s) &= 1 - \Lambda(s)\,p_2(s).
\end{align*}
Then:

- We have $4d(1 - d) = s^2(1 + s/4)^2$, so $\mu(s) b_T(d)^2 = 4\mu_0 d(1 - d)$ identically. Furthermore, $\alpha(s) \in [0.67802, 0.80756] \subset (1/2, 1)$ and $\Lambda(s) \ge 203/250 > 1/2$ across $[0, b_T(1/20)]$.

- Suppose the pointwise two-point inequality
\begin{equation}
  D_{\mathrm{pair}}(\xi_0, \xi_1; d)\Bigl(S_{\mathrm{pair}}(\xi_0, \xi_1; s) + \Lambda(s)\,D_{\mathrm{pair}}(\xi_0, \xi_1; d)\Bigr) \ge 4\mu_0\,d(1 - d)\bigl(f_{\mathrm{sh}}(\xi_1) - f_{\mathrm{sh}}(\xi_0)\bigr)^2
\end{equation}
holds for $0 \le \xi_0 < \xi_1 \le 1$, where $D_{\mathrm{pair}} = \frac{1}{2}(G((1-d)\xi_0 + d\xi_1) + G(d\xi_0 + (1-d)\xi_1) - G(\xi_0) - G(\xi_1))$ and $S_{\mathrm{pair}} = \alpha(s)G(\xi_1) + (1-\alpha(s))G(\xi_0)$. For any monotone $g$ split along an active coordinate into fibers $g_0 \le g_1$ with $x = \E[g_1 - g_0]$ and any $t_1, t_2 \in [0, 1)$, setting $p_1(s) = \alpha(s)/\Lambda(s)$ and
\begin{align*}
  c_0(t) &= \sqrt{r_0(1 - t^2)}, \\
  c_1(t, s) &= \frac{1}{2} - \frac{1 - t}{2}p_1(s) - \frac{s}{4L}c_0(t), &
  c_2(t, s) &= \frac{1}{2} - \frac{1 - t}{2}p_2(s) + \frac{s}{4L}c_0(t),
\end{align*}
whenever $c_1(t_j, s), c_2(t_j, s) > 0$ for $j = 1, 2$, we have
\begin{equation}
  \sqrt{y(g)z(g)} \ge A(s)\sqrt{y(g_1)z(g_1)} + B(s)\sqrt{y(g_0)z(g_0)} + \sqrt{c_0(t_1)c_0(t_2)}\,x,
\end{equation}
where $A(s) = \sqrt{c_1(t_1, s)c_2(t_2, s)}$ and $B(s) = \sqrt{c_2(t_1, s)c_1(t_2, s)}$.

- For fixed $t_1, t_2 \in [0, 1)$, $c_1(t_j, s)$ is strictly concave in $s$ and $c_2(t_j, s)$ is affine in $s$. Hence if $c_1(t_j, s), c_2(t_j, s) > 0$ at both endpoints $s \in \{0, b_T(1/20)\}$, they stay strictly positive on $[0, b_T(1/20)]$, $A(s)$ and $B(s)$ are concave on $[0, b_T(1/20)]$, and $s \mapsto A(s)u_+ + B(s)u_- + \sqrt{c_0(t_1)c_0(t_2)}\,x$ ($u_\pm \ge 0$) attains its minimum at $s \in \{0, b_T(1/20)\}$.

**Proof.** 
Squaring $1 + s/2 = \sqrt{d} + \sqrt{1-d}$ gives $2\sqrt{d(1-d)} = s + s^2/4 = s(1 + s/4)$, and squaring again gives $4d(1-d) = s^2(1 + s/4)^2$; monotonicity of $\Lambda(s)$ and $p_2(s)$ on $[0, b_T(1/20)]$ yields the bounds on $\alpha(s)$ and $\Lambda(s)$.

For~(b), set $\xi_j = T_\rho g_j$, $y_j = y(g_j)$, $z_j = z(g_j)$, $D_{\mathrm{avg}} = \E[D_{\mathrm{pair}}(\xi_0, \xi_1; d)]/s$, and $W = x - \frac{s}{4L}(y_1 - y_0)$. Then $y(g) = (y_1 + y_0)/2 + D_{\mathrm{avg}}$ and $\E[f_{\mathrm{sh}}(\xi_1) - f_{\mathrm{sh}}(\xi_0)] = W$. Dividing~(eq:c2) by $s^2$, using $\mu(s)s^2 = 4\mu_0 d(1-d)$, and applying Cauchy--Schwarz yields $D_{\mathrm{avg}}(w + \Lambda D_{\mathrm{avg}}) \ge \mu W^2$ with $w = \alpha y_1 + (1-\alpha)y_0$. Completing the square gives $(2\Lambda D_{\mathrm{avg}} + w)^2 \ge w^2 + 4\Lambda\mu W^2$, so for $u_1 = \sqrt{1 - t_1^2}$, $2\Lambda D_{\mathrm{avg}} + w \ge t_1 w + 2u_1\sqrt{\Lambda\mu}\,W$. Rearranging and adding $(y_1 + y_0)/2$ yields
\[
  y(g) \ge c_1(t_1, s)\,y_1 + c_2(t_1, s)\,y_0 + c_0(t_1)\,x.
\]
Applying the same estimate to the dual $g^*$ (which swaps the fibers, sending $y_1 \mapsto z_0$ and $y_0 \mapsto z_1$) with $t_2$ gives $z(g) \ge c_2(t_2, s)\,z_1 + c_1(t_2, s)\,z_0 + c_0(t_2)\,x$. Multiplying these two positive lower bounds and applying Cauchy--Schwarz to the three-term product proves~(eq:gm-rec).

For~(c), $p_1(s) = \Lambda_0^{-1}(1 + s/4)^{-2} - p_2(s)$ has $p_1''(s) = \frac{3}{8\Lambda_0(1+s/4)^4} > 0$, so $\partial_s^2 c_1 = -\frac{1-t}{2}p_1''(s) < 0$ while $\partial_s^2 c_2 \equiv 0$. Since the geometric mean of two positive concave functions is concave by Cauchy--Schwarz, $A(s)$ and $B(s)$ are concave on $[0, b_T(1/20)]$.

To close the induction with pure-$\sqrt{\cdot}$ algebra, put $t(c) = 1 - 2\sqrt{c(1-c)} = \frac{(1-2c)^2}{1 + 2\sqrt{c(1-c)}} \in [0, 1]$ on $c \in [0, 1/2]$ and define
\[
  \Ysqrt(c) = 1 - \frac{15711}{10000}t + \frac{381}{1000}t^2 + \frac{629}{10000}t^3 + \frac{1837}{10000}t^4 - \frac{889}{5000}t^5 + \frac{239}{2000}t^6.
\]
Because $\Ysqrt$ is nonzero at $c = 0$ ($\Ysqrt(0) = -9/5000$) and has nonzero $t$-derivative at $t = 1$ ($-36/625$), its slope $\Ysqrt'(c)$ and curvature product $-\Ysqrt(c)\Ysqrt''(c)$ blow up in magnitude as $c \to 0^+$ (like $c^{-1/2}$ and $c^{-3/2}$, respectively). We therefore splice $\Ysqrt$ onto a linear tail $\kappa_0 c$ on $[0, 1/256]$ via an intermediate collar $[1/256, 1/4]$ so that the combined profile is globally $C^{1,1}$ with $\Ssqrt(0) = 0$ and zero curvature on the small-$c$ collar. At the dyadic knots $a_1 = 1/256$ and $a_2 = 1/4$, set $Y_j = \Ysqrt(a_j)$, $Y'_j = \Ysqrt'(a_j)$, $W_j = Y_j - a_j Y'_j$, $\rho_{\mathrm{iso}} = W_2/(W_2 - W_1) \in \Q(\sqrt{3}, \sqrt{255})$, and $\kappa_0 = Y'_2 + \rho_{\mathrm{iso}}(Y'_1 - Y'_2) \in \Q(\sqrt{3}, \sqrt{255})$. Define $\Ssqrt(1-c) = \Ssqrt(c)$ and
\[
  \Ssqrt(c) = \begin{cases}
    \kappa_0 c, & c \in [0, 1/256], \\
    \kappa_0 c - \rho_{\mathrm{iso}}\bigl(Y_1 + Y'_1(c - 1/256) - \Ysqrt(c)\bigr), & c \in [1/256, 1/4], \\
    \Ysqrt(c), & c \in [1/4, 1/2].
  \end{cases}
\]
Our companion pure-$\sqrt{\cdot}$ verifier certifies the curvature bound $0 < -\Ssqrt(c)\Ssqrt''(c)/8 < K_{\mathrm{sup}}$, where $K_{\mathrm{sup}} = 7925/10000$, on $[1/256, 1/2]$ ($220$ centered leaves). It also certifies the profile-to-deficit inequality $s_1(1/20)(1 - \Ssqrt(c)) < s_1(1/2) - s_1(c)$ for all $c \in (0, 1/2)$ by verifying $H_{\mathrm{def}}''(c) = -s_1''(c) + s_1(1/20)\Ssqrt''(c) > 0$ (analytically on $(0, 1/256)$ where $\Ssqrt'' = 0$ and in $17$ leaves on $[1/256, 1/2]$, with $H_{\mathrm{def}}(1/2) = H'_{\mathrm{def}}(1/2) = 0$).

**Proposition (One-band universal high-correlation closure).** 
For every $n \ge 1$, every $\rho \in [9/10, 1)$ ($d \in (0, 1/20]$), and every monotone Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$ of mean $c \in [0, 1]$, we have $\sqrt{y(g)z(g)} \ge \Ssqrt(c)$, with strict inequality unless $g$ is constant or a monotone dictator. Consequently, strict inequality~(eq:strict-goal) holds for every monotone non-dictator Boolean $g$ with $c \in (0, 1/2]$ and $\rho \in [9/10, 1)$.

**Proof.** 
We induct on the number of active coordinates $|\act(g)|$ using the universal band of Lemma~(lem:huniv). Constant functions and dictators ($|\act(g)| \le 1$) hold with equality, and all $15$ non-constant, non-dictator monotone functions on three variables ($M(3) = 20$) are certified strictly across the interval $d \in (0, 81/1600] \supset (0, 1/20]$ in our pure-$\sqrt{\cdot}$ archive (minimum margin at least $0.028239$).

Suppose $|\act(g)| \ge 4$ and choose an active coordinate attaining the minimal active influence $x = \E[g_1 - g_0] > 0$. Testing $f = 2g - 1$ (signed mean $y = 2c - 1$) against the four-variable Rademacher sum $Z_4 = X_{i_1} + \dots + X_{i_4}$ at $t \in \{0, \pm 2, \pm 4\}$ via $4x \le \E[f Z_4] \le ty + \E[|Z_4 - t|]$ yields the ceiling
\begin{equation}
  0 < x \le b_4(y) = \min\!\left\{\frac{3}{8},\; \frac{9}{16} - \frac{|y|}{2},\; 1 - |y|\right\}.
\end{equation}
In the companion pure-$\sqrt{\cdot}$ module (strictly audited to use zero $\ln/\exp$), continuous ball arithmetic certifies three components across the entire band $d \in (0, 1/20]$.

*Pairwise inequality~(eq:c2* ($11{,)976$ leaves).} Writing $\delta = \sqrt{d} \in [0, 28/125]$ (since $(28/125)^2 = 784/15625 > 1/20$) makes $s(\delta)$, $\Lambda(\delta)$, and $\alpha(\delta)$ analytic down to $\delta = 0$. Since $(13/16)^2 + (19/32)^2 = 1037/1024 > 1$, three closed coordinate boxes---$(\xi_0, \xi_1) = (u^2 v^2, v^2)$ and $(1 - \xi_1, 1 - \xi_0) = (u^2 v^2, v^2)$ with $v \in [0, 13/16]$, plus $(\xi_0, 1 - \xi_1) = (l^2, u^2)$ with $l, u \in [0, 19/32]$---cover $\{0 \le \xi_0 < \xi_1 \le 1\}$, with exact two-triangle polar blow-ups at $(u, \delta) = (0, 0)$ desingularizing~(eq:c2) completely under quadratic Taylor models in three variables and shared divided differences.

*Small-$x$ and linear collar ($64$ $s$-subintervals).* When $c \in (0, 1/512]$ (where $c \pm x/2 \in [0, 1/256]$ lies in the linear piece $\Ssqrt(p) = \kappa_0 p$) or $x \le 0.002\,\Ssqrt(c)$ on $c \in [1/512, 1/2]$, taking symmetric $t_1 = t_2$ in~(eq:gm-rec) and balancing $\sqrt{1 - t_1^2}$ against $x$ using the curvature ceiling $K_{\mathrm{sup}} = 7925/10000$ gives strict margin ($\ge 0.002112$) across all $s \in [0, b_T(1/20)]$.

*Bulk inductive step ($3{,*757$ leaves).} On $c \in [1/512, 1/2]$ and $x \in [0.002\,\Ssqrt(c), b_4(2c - 1)]$ with $b_4$ from~(eq:b4), Lemma~(lem:huniv)(c) reduces the induction to verifying
\[
  A(s)\Ssqrt(c + x/2) + B(s)\Ssqrt(c - x/2) + \sqrt{c_0(t_1)c_0(t_2)}\,x > \Ssqrt(c)
\]
at the two endpoints $s \in \{0, b_T(1/20)\}$ for explicit witnesses $t_1, t_2 \in (0, 1)$, certified continuously via third-order Taylor models with exact mean-value remainder cancellation.

By induction, every monotone non-constant non-dictator $g$ satisfies $\sqrt{y(g)z(g)} > \Ssqrt(c)$. AM--GM and the profile-to-deficit inequality (which strengthens as $s_1(d) \le s_1(1/20)$ decreases) then give
\begin{align*}
  \E\bigl[s_1(T_\rho g)\bigr]
  &= s_1(d)\,\frac{y(g) + z(g)}{2} \ge s_1(d)\sqrt{y(g)z(g)} \\
  &> s_1(d)\,\Ssqrt(c) \ge s_1(c) - \bigl(s_1(1/2) - s_1(d)\bigr),
\end{align*}
proving strict inequality~(eq:strict-goal) on $[9/10, 1)$.

## Upper half \texorpdfstring{$[0.47942, 0.90033]$
{[0.47942, 0.90033]}: single-sheet bivariate induction}

Below $\rho = 9/10$, unshifted ($\beta = 0$) $b_4$-induction stalls near $\rho \approx 0.621$ because the pair surrogate vanishes as $p \to 1^-$, while stepping cell-by-cell in $r$ forces many separate univariate profiles. Adding a linear shift $+\beta p$ lifts the $p \to 1^-$ surrogate floor to $\beta > 0$ without altering coordinate averaging, and letting the profile depend affinely on $r$ with a quadratic-in-$s_\rho^2$ Cauchy--Schwarz weight $\mu(s_\rho^2)$ collapses the entire upper half into a single bivariate polynomial sheet reaching past $\rho_0 = 12/25$ (pushing past $12/25$ is essential, since pure one-dimensional continuation fails above $\rho \approx 0.484$, whereas single-sheet $b_6$-induction becomes LP-infeasible below $23/50$).

Set $s_\rho = \sqrt{1 - \rho^2} = 2\sqrt{d(1-d)}$ and $r = \sqrt{1 + s_\rho} \in (1, \sqrt{2})$, so $s_\rho = r^2 - 1$, $s_\rho^2 = (r^2 - 1)^2 = 4d(1-d)$, and $s_1(d) = r - 1$. Fix the single rational kernel $(L_G, U_G, V_G) = (159/250, -27/125, 87/1000)$, shift $\beta = 19/1000$, $\alpha = 283/500$, $\Lambda = 669/500$, and quadratic parameter
\[
  \mu(s_\rho^2) = \frac{2895}{12500} - \frac{6}{125}\!\left(\frac{77}{100} - s_\rho^2\right)^{\!2}.
\]
With $h_G(p) = 2\sqrt{p(1-p)}$ and $\lambda_G(h) = L_G + U_G h + V_G h^2 > 0$ on $[0, 1]$, define
\begin{align*}
  \Gmid(p) &= s_1(p)\,\frac{2p + h_G(p)\lambda_G(h_G(p))}{1 + h_G(p)\lambda_G(h_G(p))}, \\
  \widetilde{G}(p) &= \Gmid(p) + \beta p,
  \qquad
  \widetilde{S}(p_0, p_1) = \alpha\widetilde{G}(p_1) + (1 - \alpha)\widetilde{G}(p_0),
\end{align*}
satisfying $\Gmid(0) = \Gmid(1) = 0$, $\Gmid(p) + \Gmid(1-p) = 2s_1(p)$, and $\Gmid'(0^+) = 2L_G$. On $[r_{\min}, r_{\max}] = [599/500, 5481/4000]$ with normalized coordinate $t(r) = (r - r_{\min})/(r_{\max} - r_{\min}) \in [0, 1]$, define the single affine-in-$r$ bivariate polynomial sheet
\begin{equation}
  \widehat{B}(r, y) = (1 - y^2)\Bigl((1 - t(r))P_0(y) + t(r)P_1(y)\Bigr),
  \qquad
  P_k(y) = 1 + 10^{-6}\sum_{j=1}^{24} c_{k,j} y^j,
\end{equation}
whose $48$ exact integer numerators ($c_{0,19} = \dots = c_{0,24} = 0$) are stored in the companion archive.

**Proposition (Single-sheet upper anchor past $\rho_0 = 12/25$).** 
Set $r_{\min} = 599/500$ and $r_{\max} = 5481/4000$, so $\rho_+ = \rho(r_{\min}) = 0.90033187\ldots > 9/10$ and $\rho_- = \rho(r_{\max}) = 0.47942096\ldots < \rho_0 = 12/25$. For every $n \ge 1$, every $\rho \in [\rho_-, 1)$, and every monotone non-dictator Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$ of mean $c \in (0, 1/2]$, strict inequality~(eq:strict-goal) holds. In particular, $\Delta(12/25) > 0$.

**Proof.** 
We certify $\E[\Gmid(T_\rho g)] \ge (r - 1)\widehat{B}(r, y)$ for every monotone Boolean $g$ of signed mean $y = \E[2g - 1] \in [-1, 1]$ on $[r_{\min}, r_{\max}]$, with strict inequality whenever $|\act(g)| \ge 2$. Testing $2g - 1$ against the six-variable Rademacher sum $Z_6 = X_{i_1} + \dots + X_{i_6}$ at $t \in \{0, \pm 2, \pm 4, \pm 6\}$ shows that any monotone $g$ with $|\act(g)| \ge 6$ has minimal active influence $x$ obeying
\[
  0 < x \le b_6(y) = \min\!\left\{\frac{5}{16},\; \frac{5}{12} - \frac{|y|}{3},\; \frac{65}{96} - \frac{2|y|}{3},\; 1 - |y|\right\}.
\]
Splitting along an active coordinate attaining $x$ into monotone fibers $g_0 \le g_1$ (signed means $y \mp x$, $p_j = T_\rho g_j$) leaves $\beta p$ invariant under noise averaging: $\E[\widetilde{G}(T_\rho g)] = \frac{1}{2}(\E[\widetilde{G}(p_0)] + \E[\widetilde{G}(p_1)]) + \E[\Dmid(p_0, p_1)]$, where $\Dmid(p_0, p_1) = s_\rho^2 z^2 \Kmid$ ($z = p_1 - p_0$) is the midpoint increment of $\Gmid$ and $\wmid(p_0, p_1) = z - (\Gmid(p_1) - \Gmid(p_0))/(2L_G) = z\Tmid$.

As in Javanmard, Mirrokni, and Woodruff~\cite[Proposition~4.16]{JMW26}, the companion `Arb` verifier certifies seven conditions~(S1)--(S7) continuously across the single sheet~(eq:sheet).

*Condition~(S1) (pairwise inequality).* We verify $\Kmid > 0$ and $\Kmid(\widetilde{S} + \Lambda\Dmid) - \mu(s_\rho^2)\Tmid^2 > 0$ across all $0 \le p_0 < p_1 \le 1$ and $d \in [51/1024, 1067/4096]$ via the three-box desingularization of Section~3 ($6{,}670$ second-order Taylor-model leaves), where $\beta > 0$ lifts $\widetilde{S} = \beta + O(\eta)$ at the upper corner $p_0 = 1 - \eta^2$ so that $\eta^3(\Kmid(\widetilde{S} + \Lambda\Dmid) - \mu\Tmid^2)$ tends to a strictly positive multiple of $\beta$ as $\eta \to 0^+$.

*Conditions~(S2) and~(S3) (sheet positivity and 3D induction).* We verify $P_0(y), P_1(y) > 0$ on $[-1, 1]$ ($12$ leaves) as~(S2). For~(S3), on $[r_{\min}, r_{\max}] \times \{|y| \le 1,\; 0 \le x \le b_6(y)\}$, setting $C = \frac{\widehat{B}(r, y+x) - \widehat{B}(r, y-x)}{2x}$ and $A = \frac{\widehat{B}(r, y) - \frac{1}{2}(\widehat{B}(r, y+x) + \widehat{B}(r, y-x))}{x^2}$, we verify $1 - \frac{r-1}{L_G}C > 0$ and, wherever $A > 0$,
\[
\begin{aligned}
  \mu(s_\rho^2)(r + 1)^2\left(1 - \frac{r - 1}{L_G}C\right)^{\!2}
  > A\biggl(&\widehat{B}(r, y) + \frac{\beta}{r - 1}\!\left(\frac{1+y}{2} + \Bigl(\alpha - \frac{1}{2}\Bigr)x\right) \\
  &+ (2\alpha - 1)xC + (\Lambda - 1)x^2 A\biggr)
\end{aligned}
\]
using polynomial ball-arithmetic shifts ($60{,}619$ leaves).

*Conditions~(S4)--(S6) (base cases, monotonicity, and noise enclosure).* For~(S4), strict base-case inequality $\E[\Gmid(T_\rho g)] > (r - 1)\widehat{B}(r, y)$ holds across all $207$ non-constant, non-dictator $S_5$-orbits of $M(5) = 7{,}581$ on $[r_{\min}, r_{\max}]$. For~(S5), monotonicity $1 - \frac{\max(\alpha, 1-\alpha)}{\Lambda} - \frac{r^2-1}{L_G}\sqrt{\mu(s_\rho^2)/\Lambda} > 0$ ($3$ leaves) ensures that the inductive substitution only weakens the Cauchy--Schwarz bound because $\beta$ enters $\E[\widetilde{S}]$ as an additive constant. For~(S6), exact arithmetic confirms $[d(r_{\min}), d(r_{\max})] \subseteq [51/1024, 1067/4096]$.

*Condition~(S7) (profile-to-deficit inequality).* Set $\Beven(r, m) = \frac{1}{2}(\widehat{B}(r, m) + \widehat{B}(r, -m))$ and $\Qeven(r, u) = (1 - \Beven(r, \sqrt{u}))/u$. Then $204$ two-dimensional leaves certify
\[
  \frac{1}{\bigl(\sqrt{2} + \sqrt{1+w}\bigr)(1+w)} - (r - 1)\Qeven(r, 1 - w^2) > 0
\]
on $[r_{\min}, r_{\max}] \times [0, 1]$.

Induction on $|\act(g)|$ gives $\E[\Gmid(T_\rho g)] > (r - 1)\widehat{B}(r, y)$ strictly for every monotone non-dictator. Averaging with the monotone dual $g^*$ gives $\E[s_1(T_\rho g)] > (r - 1)\Beven(r, m)$, which equals $s_1(d)$ at $m = 0$ ($c = 1/2$) and exceeds $s_1(c) - v(\rho)$ for $m \in (0, 1)$ by~(S7) (since $(s_1(1/2) - s_1((1+m)/2))/m^2 = [(\sqrt{2} + \sqrt{1+w})(1+w)]^{-1}$ for $w = \sqrt{1 - m^2}$). Finally, exact rational arithmetic verifies both overlaps:
\begin{align*}
  (r_{\min}^2 - 1)^2 &= \frac{11837657601}{62500000000} < \frac{19}{100} = 1 - \left(\frac{9}{10}\right)^{\!2}, \\
  (r_{\max}^2 - 1)^2 &= \frac{197159818732321}{256000000000000} > \frac{481}{625} = 1 - \left(\frac{12}{25}\right)^{\!2}.
\end{align*}
Combining with Proposition~(prop:high-rho) on $[9/10, 1)$ completes the proof.

## Central bias \texorpdfstring{$(0, 1/2] \times [7/40, 1/2]$
{(0, 1/2] x [7/40, 1/2]}}

A monotone non-dictator at a crossing~(eq:crossing) on $(0, 1/2] \times [7/40, 1/2]$ faces a dichotomy controlled by its largest influence $\widehat{f}(\{1\}) = 1 - \alpha \in [0, 1]$ (where $\alpha \in [m, 1]$ and $\alpha > 0$ because $f$ is not a dictator). Decomposing along coordinate~$1$ as $f(+1, x') = 1 - 2h_+(x')$ and $f(-1, x') = -1 + 2h_-(x')$ produces Boolean fibers $h_\pm$ of means $p_\pm = (\alpha \pm m)/2 \in [0, 1]$ (with $p_+ > 0$). By Minkowski's inequality, Lemma~(lem:belem), and concavity of $\Belem$ on $[0, 1]$,
\begin{equation}
  W_1(f) \le (1 - \alpha)^2 + \bigl(\Belem(p_+) + \Belem(p_-)\bigr)^2 \le (1 - \alpha)^2 + 4\Belem(\alpha/2)^2.
\end{equation}
When $\alpha$ is small, supermodular decoupling isolates the near-dictator deficit directly; when $\alpha$ is bounded away from $0$, a degree-$6$ sum-of-squares Rademacher polynomial forces $W_1(f)$ below the spectral-gap threshold of Proposition~(prop:flow). Meanwhile, extending central bias from $m \le 1/2$ down to $c = 7/40$ ($m = 13/20$) uses the shifted pair $(\gamma, \lambda) = (103/100, 76/25)$---near the sharp ceiling $m \approx 0.66$ where the uncompensated $(\gamma, \lambda)$-region empties---and a singularity-free radical factorization certified by exact integer Bernstein coefficients.

**Lemma (Supermodular decoupling and global $\phi_\rho$ bound).** 
With $U = T_\rho h_+$, $V = T_\rho h_-$, and $\phi_\rho(\xi) = \frac{1}{2}(D_2(\rho - (1+\rho)\xi) + D_2(\rho + (1-\rho)\xi)) - D_2(\rho)$, we have
\[
  \sqrt{2}\,\Delta(\rho) \ge \E\bigl[\phi_\rho(U)\bigr] + \E\bigl[\phi_\rho(V)\bigr] + \bigl(2 - D_2(m)\bigr),
\]
and across all $(\rho, \xi) \in [0, 1/2] \times [0, 1]$,
\begin{equation}
  \phi_\rho(\xi) \ge \rho|D_2'(\rho)|\,\xi - \left(\frac{3}{10} + \frac{1}{2}\rho\right)\xi^2 - \frac{3}{10}\xi^6.
\end{equation}

**Proof.** 
Averaging $T_\rho f(\pm 1, x') = \pm\rho - (1\pm\rho)U + (1\mp\rho)V$ over $x_1$ gives $\E[D_2(T_\rho f)] = \E[\Phi_\rho(U, V)]$ for $\Phi_\rho(\xi, \zeta) = \frac{1}{2}(D_2(\rho - (1+\rho)\xi + (1-\rho)\zeta) + D_2(\rho + (1-\rho)\xi - (1+\rho)\zeta))$. Since $D_2'' < 0$ on $(-1, 1)$, $\partial_{\xi\zeta}\Phi_\rho = -\frac{1-\rho^2}{2}(D_2''(\cdot) + D_2''(\cdot)) > 0$; integrating over $[0, U] \times [0, V]$ yields the decoupling bound.

For~(eq:phi-lb), put $\kappa = \frac{1-\rho}{1+\rho} \in [1/3, 1]$ and $\eta(t) = 1 + t/2 - \sqrt{1+t} = \frac{t^2}{4(1 + t/2 + \sqrt{1+t})} \ge 0$ ($t \ge -1$). Expanding the radicals gives the exact one-variable splitting identity
\[
  \rho|D_2'(\rho)|\,\xi - \phi_\rho(\xi) = \frac{\sqrt{1+\rho} + \sqrt{1-\rho}}{2}\,\eta(-\xi) + \frac{\sqrt{1+\rho}}{2}\,\eta(\kappa\xi) + \frac{\sqrt{1-\rho}}{2}\,\eta(\kappa^{-1}\xi).
\]
On $\rho \in [0, 1/2]$, $s_\pm(\rho) = 1 \pm \frac{\rho}{2} - \frac{\rho^2}{8} \pm \frac{\rho^3}{16} > 0$ satisfy $s_\pm(\rho)^2 - (1 \pm \rho) = \frac{\rho^4((\rho \mp 2)^2 + 16)}{256} \ge 0$, so $\sqrt{1 \pm \rho} \le s_\pm(\rho)$ and $\frac{1}{2}(\sqrt{1+\rho} + \sqrt{1-\rho}) \le 1 - \rho^2/8$. On $\xi \in [0, 1]$, the polynomial $R_5(\xi) = 1 - \frac{\xi}{2} - \frac{\xi^2}{8} - \frac{\xi^3}{16} - \frac{5\xi^4}{128} - \frac{7\xi^5}{256} - \frac{63\xi^6}{256} \ge 0$ satisfies
\[
  (1 - \xi) - R_5(\xi)^2 = \xi^6(1-\xi)\!\left(\frac{231}{512} + \frac{99}{512}\xi + \frac{2079}{16384}\xi^2 + \frac{385}{4096}\xi^3 + \frac{4851}{65536}\xi^4 + \frac{3969}{65536}\xi^5\right) \ge 0,
\]
yielding $\eta(-\xi) \le \xi^2(\frac{1}{8} + \frac{\xi}{16} + \frac{5\xi^2}{128} + \frac{7\xi^3}{256} + \frac{63\xi^4}{256})$.

For $t \ge 0$, $(1+t)(4+t)^2 - (4+3t)^2 = t^3 \ge 0$ gives $\sqrt{1+t} \ge \frac{4+3t}{4+t}$ and $\eta(t) \le \frac{t^2(4+t)}{2(16+12t+t^2)}$. Substituting these three rational bounds, dividing by $\xi^2$, and clearing the positive denominator $4(1-\rho^2)Q_1(\rho,\xi)Q_2(\rho,\xi)$ with $Q_{1,2} = 16(1\pm\rho)^2 + 12(1-\rho^2)\xi + (1\mp\rho)^2\xi^2$ produces an exact bidegree-$(9, 8)$ rational polynomial whose $90$ rational two-dimensional Bernstein coefficients on $[0, 1/2] \times [0, 1]$ are all strictly positive, with minimum at least $8.85$.

Applying~(eq:phi-lb) to $U = T_\rho h_+$ (and symmetrically to $V$), Bonami--Beckner hypercontractivity bounds $\E[U^2] \le p_+^{2/(1+\rho^2)}$ (supplemented for $p_+ \le 1/2$ by Parseval and Lemma~(lem:belem)) and $\E[U^6] \le p_+^{6/(1+5\rho^2)}$.

To cap $W_1(f)$ away from dictators, testing $f$ against its shifted linear part $Z - 1/3$ rather than $Z$ extracts a linear $-m/3$ bias gain via $|Z - 1/3|$ and symmetry of $Z$; degree $6$ is minimal here because even quartic majorants of $\max(|z|, 1/3)$ cannot clear the spectral-gap threshold up to $\rho = 1/2$.

**Lemma (Exact sum-of-squares Rademacher majorant).** 
The polynomial $P(z) = \frac{17}{50} + \frac{41}{50}z^2 - \frac{13}{100}z^4 + \frac{1}{100}z^6$ satisfies $P(z) > \max(|z|, 1/3)$ for all $z \in \R$. Consequently, for every Boolean $f \colon \{-1, 1\}^n \to \{-1, 1\}$ with $\E[f] = -m$, $W_1(f) > 0$, maximal influence $1 - \alpha$, and $\gamma_R^2 = \min(1, (1-\alpha)^2/W_1(f))$,
\begin{equation}
  \sqrt{W_1(f)} \le \frac{23}{25} + \max\!\left(-\frac{1}{25} + \frac{4}{25}\gamma_R^2,\, 0\right)\gamma_R^2 - \frac{m}{3}.
\end{equation}

**Proof.** 
On $[0, 1/3]$, $P(z) - \frac{1}{3} = \frac{1}{150} + z^2(\frac{41}{50} - \frac{13}{100}z^2) + \frac{1}{100}z^6 > 0$, while on all of $\R$,
\[
  100\bigl(P(z) - z\bigr) = \left(z^3 - \frac{17}{2}z + \frac{23}{4}\right)^{\!2} + \left(2z^2 - \frac{23}{8}z\right)^{\!2} + \frac{95}{64}\left(z - \frac{72}{95}\right)^{\!2} + \frac{129}{1520} > 0,
\]
and evenness of $P$ gives $P(z) > \max(|z|, 1/3)$ everywhere. Set
\[
  Z = W_1(f)^{-1/2}\sum_{i=1}^n \widehat{f}(\{i\})x_i = \sum_{i=1}^n u_i x_i,
\]
so that $\sum_i u_i^2 = 1$, $S_4 = \sum_i u_i^4 \le \gamma_R^2$, and $S_6 = \sum_i u_i^6 \le \gamma_R^2 S_4$. Symmetry of $Z$ and $|f| = 1$ give $\sqrt{W_1(f)} + m/3 = \E[f(Z - 1/3)] \le \E[\max(|Z|, 1/3)] \le \E[P(Z)]$. Expanding $\E[Z^2] = 1$, $\E[Z^4] = 3 - 2S_4$, and $\E[Z^6] = 15 - 30S_4 + 16S_6$ yields~(eq:rad).

**Lemma (Global convexity of $\Psi_{s_1}$ on {$[0, 1/2).**  \times [-1, 1]$}]
For all $m \in [0, 1/2]$ and $z \in (-1, 1)$, we have $\partial_z^2 \Psi_{s_1}(z; m) \ge 0$; hence $\Psi_{s_1}(z; m) \ge 0$ on $[0, 1/2] \times [-1, 1]$.

**Proof.** 
By Proposition~(prop:flow)(b) at $(\gamma, \lambda) = (1, 3)$, parity restricts attention to $z \in [0, 1)$. Set $r = \sqrt{(1-z)/(1+z)} \in (0, 1]$.

On $(m, z) \in [0, 1/2]^2$ ($r \in [1/\sqrt{3}, 1]$), exact differentiation gives
\[
  \frac{b(z)b''(z)}{(b'(z))^2} - \frac{7}{2} = \frac{20r^7 + 54r^5 + 20r^3 - 7r^{10} - 7}{6(1-r)^2(r^4 + r^3 + r^2 + r + 1)^2} > 0,
\]
because the numerator has positive derivative $140r^6 + 270r^4 + 60r^2 - 70r^9 > 0$ on $(0, 1]$ and is positive at $r = 1/\sqrt{3}$ (since $362^2 \cdot 27 > 1708^2$). Thus $b^{-5/2}$ is concave on $[0, 1/2]$, giving $(z - m)b'(z) \ge \frac{2}{5}b(z)((b(z)/b(m))^{5/2} - 1)$ and $5\,\partial_z^2\Psi_{s_1}/b(m)^2 \ge (s - 1)^2(4s^5 + 8s^4 + 12s^3 + s^2 - 10s - 5) \ge 0$ for $s = \sqrt{b(z)/b(m)} > 7/8$.

On $z \in [1/2, 3/5]$ ($r \in [1/2, 1/\sqrt{3}]$), $5r^3 + 12r^5 \ge 1$ and $5r^7 > r^{10}$ give $b b''/(b')^2 > 3$, making $b^{-2}$ concave on $[0, 3/5]$ and yielding $\partial_z^2\Psi_{s_1}/b(m)^2 \ge (b(z)/b(m) - 1)^3 \ge 0$.

On $z \in [3/5, 1)$, put $x = \sqrt{r} \in (0, 1/\sqrt{2}]$, $q(r) = (1 - r^5)/(1 + r^3) \in [31/36, 1)$, and $G_z(m) = \partial_z^2\Psi_{s_1}(z; m)/b(z)$. On each subinterval $[0, 7/16]$ and $[7/16, 1/2]$, bounding $(1 + x^4)\frac{1-z}{\frac{3}{4}b(m)} G_z'(m) \le -A + B x^4 - C x^7 < 0$ via weighted AM--GM ($3^3 \cdot 4^4 B^7 < 7^7 A^3 C^4$ in exact integer arithmetic) proves $G_z'(m) < 0$, reducing to $m = 1/2$.

At $m = 1/2$, we use $(b(1/2)^2 - 1/2)^2 = 1/108$, the concave secants $(1 + r^2)^{3/4} \ge 1 + \frac{91}{125}r^2$ and $(1 + r^3)^{1/2} \ge 1 + \frac{31}{64}r^3$, and the upper bound $(1 + r^2)^{3/2} \le 1 + \frac{3}{2}r^2 + \frac{3}{8}r^4$ on $r \in [0, 1/2]$. Substituting these bounds yields $(1+r^3)(1+r^2)^{3/4}(1+r^3)^{1/2} r^2 G_z(1/2) \ge Q_H(x)$, an exact degree-$24$ rational polynomial whose $25$ Bernstein coefficients on $[0, 71/100]$ are all strictly positive, with minimum at least $0.000904$.

For $m > 1/2$, passing to the quartic M\"obius coordinates $y = ((1-m)/(1+m))^{1/4}$ and $x = ((1-z)/(1+z))^{1/4}$ rationalizes the $(1-m)^{-3/4}$ and $(1-z)^{-3/4}$ boundary singularities of $b$ and cancels $(1 + x^4)$ identically from $(z - m)b'(z)/b(z)$, permitting global exact integer Bernstein certification with no boundary-tail splitting.

**Lemma (Singularity-free $(y, x)$ radical factorization).** 
Set $y = ((1-m)/(1+m))^{1/4} \in (0, 1]$, $x = ((1-z)/(1+z))^{1/4} \in (0, 1]$, and $A(t) = (1 + t^2)^{3/4}(1 + t^3)^{1/2}$. Then $(1 + x^4)$ cancels identically from $(z - m)b'(z)/b(z) = \frac{3(y^4 - x^4)(1 - x^{10})}{4x^4(1+y^4)(1+x^6)}$, giving
\begin{multline*}
  16 x^7 y^6 (1+y^4)(1+x^6)\,\partial_z^2\Psi_{\gamma, \lambda}(z; m)
  = \gamma A(y^2)A(x^2)\,y^3 K_{\mathrm{br}}(y, x) \\
  - \gamma^2 A(y^2)^2 x^7(1+y^4)(1+x^6) - \lambda A(x^2)^2 x y^6(1+y^4)(1+x^6),
\end{multline*}
where $K_{\mathrm{br}}(y, x) = 4(1+y^4)x^4(1+x^6) + \frac{3}{2}(y^4 - x^4)(1 - x^{10}) > 0$ on $(0, 1] \times [0, 1]$. Moreover, the degree-$4$ Taylor polynomials
\begin{align*}
  L_{34}(u) &= 1 + \frac{3}{4}u - \frac{3}{32}u^2 + \frac{5}{128}u^3 - \frac{45}{2048}u^4, \\
  L_{12}(v) &= 1 + \frac{1}{2}v - \frac{1}{8}v^2 + \frac{1}{16}v^3 - \frac{5}{128}v^4, \\
  U_{32}(u) &= 1 + \frac{3}{2}u + \frac{3}{8}u^2 - \frac{1}{16}u^3 + \frac{3}{128}u^4
\end{align*}
satisfy $1 \le L_{34}(u) \le (1+u)^{3/4}$, $1 \le L_{12}(v) \le (1+v)^{1/2}$, and $(1+u)^{3/2} \le U_{32}(u)$ on $[0, 1]$. Setting $A_{\mathrm{lo}}(t) = L_{34}(t^2)L_{12}(t^3)$ and $A_{\mathrm{sq,hi}}(t) = U_{32}(t^2)(1 + t^3)$, the bivariate rational polynomial
\begin{equation}
\begin{aligned}
  G_0^{(\gamma, \lambda)}(y, x) &= \gamma A_{\mathrm{lo}}(y^2)A_{\mathrm{lo}}(x^2)\,y^3 K_{\mathrm{br}}(y, x) \\
  &\quad - \gamma^2 A_{\mathrm{sq,hi}}(y^2) x^7(1+y^4)(1+x^6) - \lambda A_{\mathrm{sq,hi}}(x^2) x y^6(1+y^4)(1+x^6)
\end{aligned}
\end{equation}
lower-bounds $16 x^7 y^6(1+y^4)(1+x^6)\,\partial_z^2\Psi_{\gamma, \lambda}(z; m)$ across all $(y, x) \in (0, 1] \times [0, 1]$.

**Proof.** 
Expressing $b(z) = \frac{1}{4} x^{-3}(1 + x^4)^{3/4}(1 + x^6)^{1/2} = \frac{1}{4} x^{-3} A(x^2)$ and $z - m = \frac{2(y^4 - x^4)}{(1+y^4)(1+x^4)}$ gives the exact identity upon substituting into~(eq:psi-d2). Positivity of $K_{\mathrm{br}}$ is immediate for $y \ge x$, and for $x > y$ we have $4x^4 > \frac{3}{2}x^4 \ge \frac{3}{2}(x^4 - y^4)(1 - x^{10})$. Exact one-dimensional rational Bernstein positivity on $[0, 1]$ of the $u^5$- and $v^5$-quotients of $(1+u)^3 - L_{34}(u)^4$, $(1+v) - L_{12}(v)^2$, and $U_{32}(u)^2 - (1+u)^3$ certifies the three Taylor enclosures, and substituting them into the positive first term and negative second and third terms proves~(eq:G0-poly).

**Proposition (Central-bias closure).** 
No monotone non-dictator Boolean function $g$ with $c \in [7/40, 1/2]$ ($m = 1 - 2c \in [0, 13/20]$) can attain a crossing~(eq:crossing) at any correlation $\rho \in (0, 1/2]$.

**Proof.** 
We divide $m \in [0, 13/20]$ into $m \in [0, 1/2]$ and $m \in [1/2, 13/20]$.

On the strip $\rho \in (0, 1/20]$ and $m \in [0, 1/2]$, Proposition~(prop:flow)(b) and Lemma~(lem:psi-convex) rule out any crossing whenever $\frac{1}{2}b(m)^2 W_1(f) < Q_1(\rho)$, where $Q_1(\rho) \ge \frac{\sqrt{2}}{8}(1 - \frac{19}{50}\rho^2)$. Balancing this against Lemma~(lem:belem)'s linear-$m$ slack sets the $O(\rho^2)$ cutoffs $m = 4\rho^2$ and $\alpha = \frac{3}{5}\rho^2$. Lemma~(lem:belem) closes $4\rho^2 \le m \le 1/2$ directly; coordinate-$1$ splitting~(eq:w1-split) and Lemma~(lem:rademacher) close $0 \le m \le 4\rho^2$ whenever $\alpha \ge \frac{3}{5}\rho^2$; and Lemma~(lem:supermod) certifies $\Delta(\rho) > 0$ directly whenever $0 \le m \le \alpha \le \frac{3}{5}\rho^2$ (since $\alpha > 0$ forces $p_+ > 0$).

On $[1/20, 1/2] \times [0, 1/2]$, our companion verifier closes all $(\rho, m, \alpha)$ in $160$ `Arb` leaves (including $28$ leaves for strict monotonicity of $b(1-2c)^2\Belem(c)^2$ from Lemma~(lem:belem)): on each $(\rho, m)$ box, monotone $\Belem$, analytic $\alpha$-peeling via Lemma~(lem:rademacher) and the zero-slack near-dictator bound from Lemma~(lem:supermod), and one-dimensional automatic differentiation of the Jensen bound~(eq:w1-split) close the entire $\alpha$-interval (at $m = 0$, $\alpha > 0$ still forces $p_+ = \alpha/2 > 0$).

On $(0, 1/2] \times [1/2, 13/20]$, put $(\gamma, \lambda) = (103/100, 76/25)$, so that $y = ((1-m)/(1+m))^{1/4}$ lies in $[(7/33)^{1/4}, 3^{-1/4}] \subset [3393/5000, 19/25]$. By Lemma~(lem:yx-fact), exact integer two-dimensional Bernstein positivity across three boxes ($x \in [0, 1/2], [1/2, 3/4], [3/4, 1]$) certifies $G_0^{(103/100, 76/25)}(y, x) > 0$ on $[3393/5000, 19/25] \times [0, 1]$, giving $\Psi_{103/100, 76/25}(z; m) \ge 0$ globally by Proposition~(prop:flow)(b). Since $Q_{76/25}(\rho) \ge Q_{76/25}(1/2)$, four one-dimensional automatic-differentiation leaves certify
\[
  Q_{76/25}(1/2) - 2\left(\frac{103}{100}\right)^{\!2} b(m)^2 \Belem\!\left(\frac{1 - m}{2}\right)^{\!2} > 0
\]
across $c \in [7/40, 1/4]$, contradicting~(eq:crossing) via~(eq:1d-pe).

## Large imbalance \texorpdfstring{$(0, 12/25] \times (0, 7/40]$
{(0, 12/25] x (0, 7/40]}}

### Band A: exact degree-\texorpdfstring{$7$
{7} proof on \texorpdfstring{$(0, 1/2] \times (0, 23/500]$}{(0, 1/2] x (0, 23/500]}}

For any Boolean $g$ of mean $c \in (0, 1/2)$, applying Borell $q = 1/2$ reverse hypercontractivity to $g$ and $1 - g$ with exponent $\theta = (2 - \rho^2)^{-1} = \frac{1}{2} + \delta$, where $\delta = \frac{\rho^2}{2(2-\rho^2)}$, yields
\[
  s_1(c) - \E\bigl[s_1(T_\rho g)\bigr] \le \Gamma_\rho(c),
  \qquad
  \Gamma_\rho(c) = \bigl(\sqrt{c} - c^\theta\bigr) + \bigl(\sqrt{1-c} - (1-c)^\theta\bigr),
\]
which is strictly increasing on $(0, 1/2)$ by strict concavity of $p \mapsto \sqrt{p} - p^\theta$. As $\rho \to 0^+$, comparing $\Gamma_\rho(c) = \frac{\rho^2}{4}A_1(c) + O(\rho^4)$ with $v(\rho) = \frac{\sqrt{2}}{8}\rho^2 + O(\rho^4)$, where $A_1(c) = -\sqrt{c}\ln c - \sqrt{1-c}\ln(1-c)$, shows that direct Borell $q = 1/2$ reverse hypercontractivity closes without continuation whenever $A_1(c) < \sqrt{2}/2 \approx 0.7071$; we accordingly set $c_A = 23/500$, where $A_1(c_A) \approx 0.7064 < 883/1250$.

Put $u = 1 - \sqrt{1 - \rho^2} \in (0, 1 - \sqrt{3}/2] \subset (0, 7/50]$ (since $43^2 \cdot 4 < 3 \cdot 50^2$). Then $\rho^2 = u(2-u)$, $\delta = \frac{u(2-u)}{2 D_u}$ with $D_u = 2 - 2u + u^2 > 0$, and
\[
  v(\rho) = \sqrt{2}\!\left(1 - \sqrt{1 - \frac{u}{2}}\right) > \frac{7071}{20000}\,u\!\left(1 + \frac{u}{8}\right),
\]
using $(1 - u/4 - u^2/32)^2 - (1 - u/2) = \frac{u^3(16+u)}{1024} > 0$ and $7071^2 \cdot 8 < 20000^2$. Applying $1 - e^{-x} \le x - x^2/2 + x^3/6$ ($x \ge 0$) at $x = \delta L_j$ with $L_1 = -\ln c_A$ and $L_2 = -\ln(1-c_A)$, and writing $A_k = \frac{1}{k!}(\sqrt{c_A}\,L_1^k + \sqrt{1-c_A}\,L_2^k)$, the single-point bounds $A_1 < 883/1250$, $A_2 > 101/100$, and $A_3 < 21/20$ give
\[
  \frac{8 D_u^3\bigl(v(\rho) - \Gamma_\rho(c_A)\bigr)}{u} > P_{\mathrm{bA}}(u) > 0
\]
across all $u \in (0, 7/50]$, where
\[
  P_{\mathrm{bA}}(u) = \frac{14}{625} + u\!\left(\frac{19047}{2500} - \frac{37993}{2500}u\right) + u^3\!\left(\frac{41543}{5000} - \frac{47109}{10000}u^2\right) + \frac{528}{125}u^4 + \frac{7071}{10000}u^6 + \frac{7071}{20000}u^7
\]
is manifestly positive on $(0, 7/50]$. This closes $(0, 1/2] \times (0, 23/500]$ directly without continuation.

### FKG-parity variance bound and bottom strip \texorpdfstring{$(0, 7/25] \times [23/500, 1/4]$
{(0, 7/25] x [23/500, 1/4]}}

Monotonicity of $g$ restricts even Fourier mass via the Harris--FKG inequality, tightening both the $(4, 2)$-hypercontractive fourth-moment estimate on the bottom strip and the one-dimensional variance cap on the midband.

**Lemma (Harris--FKG parity and variance bounds).** 
For every monotone Boolean function $g \colon \{-1, 1\}^n \to \{0, 1\}$ of mean $c = \E[g]$ and every $\rho \in [0, 1]$ ($P = T_\rho g$), we have $W_{\ge 2,\,\mathrm{even}}(g) = \sum_{|S| \ge 2,\,\mathrm{even}} \widehat{g}(S)^2 \le \frac{1}{2}c(1-c)$, $W_1(g) + W_{\ge 3,\,\mathrm{odd}}(g) \le c/2$, and both upper bounds $\Var(P) \le \Vfkg^{(0)}(\rho, c)$ and $\Var(P) \le \Vfkg^{(1)}(\rho, c)$, where
\begin{align*}
  \Vfkg^{(0)}(\rho, c) &= (\rho^2 - \rho^6)\Belem(c)^2 + \frac{1}{2}(\rho^4 + \rho^6)c(1 - c), \\
  \Vfkg^{(1)}(\rho, c) &= (\rho^2 - \rho^4)\Belem(c)^2 + \rho^4 c(1 - c).
\end{align*}

**Proof.** 
Since $g$ is increasing and $x \mapsto g(-x)$ is decreasing, Harris--FKG gives $\E[g(x)g(-x)] \le c^2$. Hence $W_{\ge 2,\,\mathrm{even}}(g) = \frac{1}{4}(2c + 2\E[g(x)g(-x)]) - c^2 \le \frac{1}{2}c(1-c)$ and $W_1(g) + W_{\ge 3,\,\mathrm{odd}}(g) = \frac{1}{2}\E[g(x)(1-g(-x))] \le c/2$. Partitioning nonempty $S$ into $|S| = 1$, even $|S| \ge 2$ ($\rho^{2|S|} \le \rho^4$), and odd $|S| \ge 3$ ($\rho^{2|S|} \le \rho^6$) gives $\Var(P) \le \rho^6 c(1-c) + (\rho^2 - \rho^4)W_1(g) + (\rho^4 - \rho^6)(W_1(g) + W_{\ge 2,\,\mathrm{even}}(g))$. Bounding $W_1 + W_{\ge 2,\,\mathrm{even}}$ either by $\Belem(c)^2 + \frac{1}{2}c(1-c)$ or by $c(1-c)$ yields $\Vfkg^{(0)}$ and $\Vfkg^{(1)}$.

Past $m \approx 0.66$, no shifted pair $(\gamma, \lambda)$ keeps $\Psi_{\gamma, \lambda}(z; m) \ge 0$ globally without compensation. On $\rho \in (0, 7/25]$ and $c \in [23/500, 1/4]$ (corresponding to $m \in [1/2, 227/250]$ and $y \in [(23/477)^{1/4}, 3^{-1/4}] \subset [2343/5000, 19/25]$), we therefore add a quartic term $+C_4(m)(z - m)^4$. Choosing a rational weight $C_4(m)$ that vanishes at $m = 1/2$ (where $\Psi_{\gamma, \lambda}$ is already convex) and scales as $(1 - m)^{-3}$ keeps the cleared inequality polynomial in $y$ while growing steeply enough across the finite range $m \in [1/2, 227/250]$ to compensate the negative region of $\partial_z^2\Psi_{\gamma, \lambda}$, and $(4, 2)$-hypercontractivity renders the resulting penalty $\E[(u - m)^4]/\rho^2 = O(\rho^2)$ negligible throughout $\rho \le 7/25$. Set $\gamma = 51/50$, $\lambda = 147/50$, and
\[
  C_4(m) = \frac{1}{14}\left(\frac{m - 1/2}{1 - m}\right)^{\!3} = \frac{1}{14}\left(\frac{1 - 3y^4}{4y^4}\right)^{\!3} \ge 0.
\]
Using Lemma~(lem:yx-fact), our companion archive certifies $\partial_z^2\Psi_{\gamma, \lambda}(z; m) + 12C_4(m)(z - m)^2 > 0$ across $[1/2, 227/250] \times [0, 1)$ in exact integer arithmetic: on $y \in [3/4, 19/25]$ (dropping $C_4 \ge 0$) via one integer two-dimensional Bernstein box of $G_0^{(51/50, 147/50)}(y, x)$, and on $y \in [2343/5000, 3/4]$ via eight integer two-dimensional Bernstein boxes of
\[
  y^6(1+x^4)^2(1+y^4)G_0^{(51/50, 147/50)}(y, x) + \frac{6}{7}x^7(1+x^6)(1 - 3y^4)^3(y^4 - x^4)^2 > 0.
\]
By Proposition~(prop:flow)(b), $\Psi_{\gamma, \lambda}(z; m) + C_4(m)(z - m)^4 \ge 0$ on $[-1, 1]$.

Because $\sqrt{3}\cdot\frac{7}{25} < 1$, Bonami--Beckner $(4, 2)$ hypercontractivity applied to $u - m = -2T_\rho(g - c)$ together with Lemma~(lem:fkg-var) bounds $\|T_{\sqrt{3}\rho}(g - c)\|_2^2 \le (3\rho^2 - 27\rho^6)\Belem(c)^2 + \frac{9}{2}\rho^4 c(1-c) + \frac{27}{2}\rho^6 c$, yielding
\[
  \frac{\E[(u - m)^4]}{\rho^2} \le 16\left[(3\rho - 27\rho^5)\Belem(c)^2 + \frac{9}{2}\rho^3 c(1 - c) + \frac{27}{2}\rho^5 c\right]^2,
\]
which increases with $\rho$ on $(0, 7/25]$ since $135(7/25)^4 < 3$. Since $Q_\lambda(\rho) \ge Q_\lambda(7/25)$ by Proposition~(prop:flow), $20$ one-dimensional automatic-differentiation leaves certify
\[
  Q_\lambda(7/25) - 2\gamma^2 b(m)^2 \Belem(c)^2 - C_4(m)\,\frac{\E[(u-m)^4]}{\rho^2}\Big|_{\rho=7/25} > 0
\]
on $[23/500, 1/4]$, ruling out any crossing~(eq:crossing) on $(0, 7/25] \times [23/500, 1/4]$.

### Pure-1D midband: \texorpdfstring{$\Ffour$
{F*\_4} and single Zone~B}

On the remaining midband $\rho \in [7/25, 12/25]$ and $c \in [23/500, 7/40]$, we split at $c = 67/1000$ into a direct hypercontractive strip (Zone~A+) and a single one-dimensional moment-dual zone (Zone~B).

*Zone~A+ ($[7/25, 12/25] \times [23/500, 67/1000]$).* Replacing Borell reverse hypercontractivity on $\sqrt{1 - P}$ (which loses accuracy as $c$ grows) by a sharp quartic lower bound $R_4(P)$ bounded via the FKG variance cap and Bonami--Beckner forward hypercontractivity extends direct closure from $23/500$ to $67/1000$. On $p \in [0, 1]$, $R_4(p) = 1 - \frac{p}{2} - \frac{p^2}{8} - \frac{p^3}{16} - \frac{5}{16}p^4 \ge 0$ obeys $(1 - p) - R_4(p)^2 = \frac{1}{256}p^4(1-p)(140 + 56p + 35p^2 + 25p^3) \ge 0$, so $\sqrt{1-p} \ge R_4(p)$. Combining Borell $q = 1/2$ reverse hypercontractivity ($\E[\sqrt{P}] \ge c^{1/(2-\rho^2)}$), Lemma~(lem:fkg-var) ($\E[P^2] \le c^2 + \Vfkg^{(0)}(\rho, c)$), and Bonami--Beckner forward hypercontractivity ($\E[P^k] \le c^{k/(1+(k-1)\rho^2)}$ for $k \in \{3, 4\}$) gives
\[
  \E[s_1(P)] - \bigl(s_1(c) - v(\rho)\bigr) \ge c^{\frac{1}{2-\rho^2}} - \frac{c}{2} - \frac{c^2 + \Vfkg^{(0)}(\rho, c)}{8} - \frac{c^{\frac{3}{1+2\rho^2}}}{16} - \frac{5}{16}c^{\frac{4}{1+3\rho^2}} - s_1(c) + v(\rho) > 0,
\]
certified continuously in $20$ two-dimensional `Arb` leaves without continuation.

*Four-term algebraic antiderivative $\Ffour$.* To apply Proposition~(prop:flow)(a) directly in elementary arithmetic without numerical quadrature of the hyperelliptic integral $F$, we match the boundary expansion $b(2p-1)\,dt = (\frac{1}{2}p^{-3/4} + \frac{1}{4}p^{3/4} + \cdots)\,dp$ as $p \to 0^+$ with a four-term odd antiderivative (minimal in our polynomial-radical ansatz, as three-term variants fail numerically at $(\rho, c) = (12/25, 17/200)$): for $t = 2p - 1 \in [-1, 1]$ and $q = 1 - p$, define
\begin{equation}
  \Ffour(2p - 1) = 2\bigl(p^{1/4} - q^{1/4}\bigr) + \frac{147}{1000}\bigl(p^{7/4} - q^{7/4}\bigr) - \frac{2}{5}(2p - 1) + \frac{7}{1000}(2p - 1)^3.
\end{equation}
To prove $0 < (\Ffour)'(t) < b(t)$ on $(-1, 1)$ algebraically for~(eq:f4), introduce
\begin{gather*}
  X = p^{1/4}, \qquad Y = q^{1/4} \quad (X^4 + Y^4 = 1), \qquad b_0 = XY = (pq)^{1/4} \in (0, 2^{-1/2}], \\
  S = X^3 + Y^3 > 1, \qquad a_1 = \frac{1029}{2000}, \qquad \alpha_F = 1 + a_1 b_0^3 > 1, \\
  \tilde{\beta} = -\frac{8}{5} + \frac{21}{250}(1 - 4b_0^4) \in \left[-\frac{8}{5}, -\frac{379}{250}\right].
\end{gather*}
Direct expansion yields $4b_0^3 b(t) = \sqrt{S^2 - 2b_0^3}$ and $4b_0^3(\Ffour)'(t) = \alpha_F S + b_0^3\tilde{\beta} > 1 - \frac{36}{100}\cdot\frac{8}{5} = \frac{53}{125} > 0$. Squaring $(\Ffour)'(t) < b(t)$, cancelling $S^2$, dividing by $b_0^3 > 0$, and squaring the resulting positive inequality $2\alpha_F(-\tilde{\beta})S > a_1(2 + a_1 b_0^3)S^2 + b_0^3\tilde{\beta}^2 + 2$ gives the exact equivalence
\[
  4\alpha_F^2\tilde{\beta}^2 S^2 - \Bigl(a_1(2 + a_1 b_0^3)S^2 + b_0^3\tilde{\beta}^2 + 2\Bigr)^{\!2} > 0.
\]
Noting $S^2 = (1 - b_0^2)\sqrt{1 + 2b_0^2} + 2b_0^3$ and substituting the zero-loss rational parameterization $b_0 = \frac{2v}{1 - 2v^2}$, $\sqrt{1 + 2b_0^2} = \frac{1 + 2v^2}{1 - 2v^2}$ on $v \in (0, 1 - 2^{-1/2}] \subset [0, 293/1000]$ (clearing $(1 - 2v^2)^{22} > 0$) produces an exact degree-$44$ rational polynomial whose $45$ Bernstein coefficients on $[0, 293/1000]$ are all strictly positive, with minimum at least $0.000716$. Hence Proposition~(prop:flow)(a) applies to $\widetilde{F} = \Ffour$.

*Single small-denominator Zone~B.* On $[7/25, 12/25] \times [67/1000, 7/40]$, we certify a single explicit one-dimensional moment-dual certificate $\Phi(p; c) > 0$ combining the crossing equality $\E[s_1(P)] = s_1(c) - v(\rho)$, mean $\E[P] = c$, FKG variance cap on $\E[P^2]$, and Borell $q = 1/4$ moment on $\E[P^{1/4}]$. Centering in the inverse-root coordinate $y = c^{-1/2} - 3 \in [-61/100, 108/125]$ (exact rational checks give $10000/57121 > 7/40$ and $15625/233289 < 67/1000$) matches the growth of $b(1 - 2c)$ so that low-degree polynomials cover the entire zone (empirically, $15$-coefficient quadratic tuples fail near $(12/25, 17/200)$). Put $\gamma = 111/100$ with $\beta = \gamma b(1 - 2c)$, and define five $\rho$-independent polynomials with sixteen integer coefficients over denominator $500$:
\begin{align*}
  500\,\lambda(y) &= 1696 + 391 y + 488 y^2 + 55 y^3, & 500\,C_2(y) &= 296 + 968 y + 804 y^2, \\
  500\,C_{14}(y) &= 27 + 170 y + 301 y^2, & 500\,\alpha(y) &= 1674 + 1229 y + 235 y^2, \\
  500\,c_0(y) &= 270 - 114 y - 22 y^2.
\end{align*}
Both $C_2(y) > 0$ and $C_{14}(y) > 0$ hold on all of $\R$ by negative integer discriminants ($968^2 - 4\cdot 296\cdot 804 = -14{,}912 < 0$ and $170^2 - 4\cdot 27\cdot 301 = -3{,}608 < 0$). Writing $u = 1 - 2p$, across the quartic boundary charts $p = x^4$ and $1 - p = z^4$ ($x, z \in [0, 17/20]$), $2{,}177$ two-dimensional 96-bit `Arb` leaves certify pointwise positivity of
\begin{multline*}
  \Phi(p; c) = 2\beta(u - m)\bigl(\Ffour(u) - \Ffour(m)\bigr) - \frac{1}{2}\beta^2(u - m)^2 \\
  + \lambda(y)s_1(p) + C_2(y)p^2 - C_{14}(y)p^{1/4} - \alpha(y)p - c_0(y) > 0
\end{multline*}
for $y \in [-61/100, 108/125]$ and $p \in [0, 1]$. Taking $\E[\Phi(P; c)] > 0$ at any crossing~(eq:crossing) and applying Proposition~(prop:flow)(a) ($\widetilde{F} = \Ffour$), Lemma~(lem:fkg-var) ($\E[P^2] \le c^2 + \min(\Vfkg^{(0)}, \Vfkg^{(1)})$), and Borell $q = 1/4$ reverse hypercontractivity ($\E[P^{1/4}] \ge c^{1/(4-3\rho^2)}$) yields
\begin{multline*}
  \calE_{s_1}(u) - \Kflow(\rho) > c_0(y) + \alpha(y)c - \lambda(y)\bigl(s_1(c) - v(\rho)\bigr) \\
  - C_2(y)\Bigl(c^2 + \min\bigl(\Vfkg^{(0)}, \Vfkg^{(1)}\bigr)\Bigr) + C_{14}(y)\,c^{\frac{1}{4-3\rho^2}} - 2\beta^2\rho^2\Belem(c)^2 - \Kflow(\rho) > 0,
\end{multline*}
certified continuously on $[7/25, 12/25] \times [-61/100, 108/125]$ in $603$ two-dimensional leaves, contradicting $\calE_{s_1}(u) \le \Kflow(\rho)$. Assembling Subsections~6.1--6.3 establishes:

**Proposition (Large-imbalance closure).** 
No monotone Boolean function $g$ with $c \in (0, 7/40]$ can violate~(eq:strict-goal) or attain a crossing~(eq:crossing) at any correlation $\rho \in (0, 12/25]$.

## Proofs of the main theorems, corollaries, and structural obstructions

**Proof (Proof of Theorem~(thm:bounded)).** 
We first finish the Boolean case ($n \ge 1$, $g \colon \{-1, 1\}^n \to \{0, 1\}$). By Section~2, it suffices to establish strict inequality~(eq:strict-goal) for every monotone non-dictator Boolean $g$ with $c \in (0, 1/2]$ and $\rho \in (0, 1)$. Propositions~(prop:high-rho) and~(prop:upper) establish~(eq:strict-goal) on $[\rho_-, 1) \supset [12/25, 1)$, giving in particular $\Delta(12/25) > 0$. By Proposition~(prop:flow), any violation or non-dictator equality at $\rho_1 \in (0, 12/25)$ produces a crossing~(eq:crossing) at some $\rho \in [\rho_1, 12/25)$, ruled out for $c \in [7/40, 1/2]$ by Proposition~(prop:central) and for $c \in (0, 7/40]$ by Proposition~(prop:large).

We now lift to all bounded $g \colon \{-1, 1\}^n \to [0, 1]$ ($n \ge 0$). When $\rho = 0$, $T_0 g \equiv c$ gives $0 = 0$; when $n = 0$ and $0 < |\rho| < 1$, $(T_\rho g)(\emptyset) = c$ gives $0 < v(\rho)$ strictly. At $|\rho| = 1$ ($n \ge 0$), $d = 0$ and $\E[s_1(T_{\pm 1}g)] = \E[s_1(g)] \ge 0$ give $s_1(c) - \E[s_1(T_{\pm 1}g)] \le s_1(c) \le s_1(1/2)$, with equality if and only if $s_1(g) \equiv 0$ (so $g$ is Boolean) and $c = 1/2$ (forcing $n \ge 1$).

Fix $n \ge 1$ and $0 < |\rho| < 1$. Suppose first that $g$ takes dyadic values in $[0, 1] \cap 2^{-M}\mathbb{Z}$, and lift $g$ by $M$ dummy coordinates to $\tilde{g}(x, z) = g(x)$ on $\{-1, 1\}^{n+M}$. Then $(T_\rho^{(n+M)}\tilde{g})(x, z) = (T_\rho^{(n)}g)(x)$ and $K = \sum_{(x, z)} \tilde{g}(x, z) = \sum_x 2^M g(x) \in \mathbb{Z}$.

In the integer-sum hypersimplex $\mathcal{P}_{n+M, K} = \{h \in [0, 1]^{2^{n+M}} : \sum_w h(w) = K\}$, a point cannot have exactly one fractional entry, and any $h$ with two fractional vertices splits along $\mathbf{1}_{\{w_1\}} - \mathbf{1}_{\{w_2\}}$ into a convex combination in $\mathcal{P}_{n+M, K}$ with strictly fewer fractional entries. Induction writes $\tilde{g} = \sum_{j=1}^L \lambda_j h_j$ ($\lambda_j > 0$, $\sum \lambda_j = 1$) for Boolean functions $h_j$ on $\{-1, 1\}^{n+M}$ all of mean $c = K/2^{n+M}$. Concavity of $s_1$ and the Boolean case give
\[
  \E\bigl[s_1(T_\rho^{(n)} g)\bigr] = \E\bigl[s_1(T_\rho^{(n+M)}\tilde{g})\bigr] \ge \sum_{j=1}^L \lambda_j \E\bigl[s_1(T_\rho^{(n+M)} h_j)\bigr] \ge s_1(c) - \bigl(s_1(1/2) - s_1(d)\bigr).
\]
Approximating arbitrary bounded $g \colon \{-1, 1\}^n \to [0, 1]$ by $g_M = 2^{-M}\lfloor 2^M g \rfloor \to g$ proves~(eq:s1-target) globally by continuity.

Finally, to prove strictness whenever $g$ is non-Boolean ($0 < |\rho| < 1$), pick $x_0$ with $g(x_0) \in (0, 1)$, lift by one dummy coordinate to $\tilde{g}(x, x_{n+1}) = g(x)$ on $\{-1, 1\}^{n+1}$, and set $\tilde{g}_\pm = \tilde{g} \pm \varepsilon(\mathbf{1}_{\{(x_0, +1)\}} - \mathbf{1}_{\{(x_0, -1)\}})$ with $\varepsilon = \min(g(x_0), 1 - g(x_0)) > 0$. Then $\E[\tilde{g}_\pm] = c$, $\tilde{g} = \frac{1}{2}(\tilde{g}_+ + \tilde{g}_-)$, and $(T_\rho^{(n+1)}\tilde{g}_+)(x_0, +1) - (T_\rho^{(n+1)}\tilde{g}_-)(x_0, +1) = 2\varepsilon\rho(\frac{1+\rho}{2})^n \ne 0$. Strict concavity of $s_1$ yields $\E[s_1(T_\rho^{(n)}g)] > \frac{1}{2}\E[s_1(T_\rho^{(n+1)}\tilde{g}_+)] + \frac{1}{2}\E[s_1(T_\rho^{(n+1)}\tilde{g}_-)] \ge s_1(c) - (s_1(1/2) - s_1(d))$, reducing equality to the Boolean case.

**Proof (Proof of Corollary~(cor:hellinger)).** 
Set $a = \sqrt{2} - S(c) \ge 0$ and $b = \Delta_\rho - (S(c) - \E[S(T_\rho g)]) \ge 0$ (by Theorem~(thm:bounded)). Using $S(p)^2 = 1 + h_H(p)$ and $S(d)^2 = 1 + \sqrt{1 - \rho^2}$, direct expansion gives
\[
  1 - \sqrt{1 - \rho^2} - \bigl(h_H(c) - \E[h_H(T_\rho g)]\bigr) = 2\Delta_\rho a + b\bigl(S(c) - \Delta_\rho + \E[S(T_\rho g)]\bigr) + \Var\bigl(S(T_\rho g)\bigr).
\]
Since $S(c), \E[S(T_\rho g)] \ge 1$ and $\Delta_\rho \le \sqrt{2} - 1$, we have $S(c) - \Delta_\rho + \E[S(T_\rho g)] \ge 3 - \sqrt{2} > 0$. Dropping the nonnegative middle term yields~(eq:hellinger), with equality if and only if $a = b = \Var(S(T_\rho g)) = 0$, matching Theorem~(thm:bounded).

**Proof (Proof of Theorem~(thm:cone)).** 
For~(a), differentiating $H(p) = \Psi_H(s_1(p))$ twice on $(0, 1/2)$ where $s_1' > 0$ gives $\Psi_H'(s_1(p)) = H'(p)/s_1'(p)$ and $\Psi_H''(s_1(p)) = (H''(p)s_1'(p) - H'(p)s_1''(p))/s_1'(p)^3$, yielding the differential criterion. Expanding $H'(\frac{1-t}{2})/s_1'(\frac{1-t}{2})$ near $t = 0$ and $\Psi_H(s)/s$ as $s \to 0^+$ yields the two necessary conditions.

For inequality~(eq:cone-target), the cases $\rho = 0$, $|\rho| = 1$, and constant $g$ follow directly from strict monotonicity of $\Psi_H$. When $n \ge 1$, $0 < |\rho| < 1$, and $g$ is non-constant, $(T_\rho g)(x) \in (0, 1)$ everywhere, so $s_0 = \E[s_1(T_\rho g)] > 0$. Setting $\delta_* = s_1(1/2) - s_1(d)$, Jensen's inequality gives $\E[H(T_\rho g)] \ge \Psi_H(s_0)$, Theorem~(thm:bounded) gives $s_0 \ge \max(0, s_1(c) - \delta_*)$ (strictly unless $g$ is a dictator or anti-dictator), and strict monotonicity plus convexity of $\Psi_H$ (with $\Psi_H(0) = 0$) yield
\begin{align*}
  \Psi_H\bigl(s_1(c)\bigr) - \Psi_H(s_0)
  &\le \Psi_H\bigl(s_1(c)\bigr) - \Psi_H\bigl(\max(0, s_1(c) - \delta_*)\bigr) \\
  &\le \Psi_H\bigl(s_1(1/2)\bigr) - \Psi_H\bigl(s_1(d)\bigr) = H(1/2) - H(d),
\end{align*}
strictly whenever $g$ is neither a dictator nor an anti-dictator.

For~(b), substitute $p = (1 + t^2)^{-1} \in (0, 1/2)$ with $t = \sqrt{(1-p)/p} = e^u \in (1, \infty)$ ($u > 0$, $t'(p) < 0$), so $\Psi_H''(s_1(p)) > 0$ holds if and only if $\partial_t(\Psi_H'(s_1(p))) < 0$.

*Tsallis $H_q$.* Computing $H_q^{(4)}(1/2) - 15 H_q''(1/2) = -q 2^{3-q}(2q - 1)(2q - 9)$ forces $q \in [1/2, 9/2]$. Setting $\alpha = 2 - 2q \in [-7, 1)$, the logarithmic $u$-derivative $t\,\partial_t \ln \Psi_{H_q}'(s_1(p))$ is
\[
  \Phi_t(\alpha) = \frac{1}{u}\,g_{\mathrm{B}}(\alpha u) - \frac{1}{t - 1} - (1 - \alpha)\frac{t^2}{1 + t^2},
  \qquad
  g_{\mathrm{B}}(x) = \frac{x}{e^x - 1} \quad (g_{\mathrm{B}}(0) = 1).
\]
Since $g_{\mathrm{B}}''(x) = \frac{e^x((x - 2)e^x + x + 2)}{(e^x - 1)^3} > 0$, $\Phi_t$ is strictly convex in $\alpha$. Because $\Phi_t(1) \equiv 0$ and exact polynomial factorization yields
\[
  \Phi_t(-7) = -\frac{(t - 1)^3(t + 1)(t^4 + 4t^3 + 4t^2 + 4t + 1)}{(t^2 + 1)(t^6 + t^5 + t^4 + t^3 + t^2 + t + 1)} < 0,
\]
strict convexity gives $\Phi_t(\alpha) < 0$ for all $\alpha \in [-7, 1)$, that is, $q \in (1/2, 9/2]$. At $q = 6$ and $\rho = 1/5$, $T_{1/5}\mathrm{AND}_2$ takes values $9/25, 6/25, 4/25$ with probabilities $1/4, 1/2, 1/4$, yielding the exact violation $-2136813251/2500000000000 < 0$.

*Arimoto $A_q$.* For $q \in (0, 1/2)$, $A_q(p) \sim \frac{1}{1-q}p^q$ violates $H(p) = O(\sqrt{p})$, and on balanced $\mathrm{Maj}_{2k+1}$ as $d \to 0^+$, $\E[H(T_\rho\mathrm{Maj}_{2k+1})]/H(d) \to \binom{2k+1}{k}2^{-2k}(k+1)^q \sim \frac{2}{\sqrt{\pi}}k^{q-1/2} \to 0 < 1$ for both $A_q$ and $R_q$ (with an explicit pure-$\sqrt{\cdot}$ violation on $\mathrm{Maj}_3$ at $q = 1/4$ and $d = 1/1000$ certified in the archive). At $q = \infty$, $A_\infty(p) = p$ on $[0, 1/2]$ has $A_\infty' = 1 > 0$ and $A_\infty'' = 0$. For $q \in [1/2, \infty)$, the positive derivative
\[
  f_A(t, q) = \Psi_{A_q}'\bigl(s_1(p)\bigr) = \frac{2q}{q - 1}\,\frac{t(t^{2q-2} - 1)(1 + t^{2q})^{1/q - 1}}{(t - 1)\sqrt{1 + t^2}}
  \qquad \left(f_A(t, 1) = \frac{2t\ln t}{(t - 1)\sqrt{1 + t^2}}\right)
\]
has logarithmic derivative
\[
  \Phi_A(t, q) = \frac{t\,\partial_t f_A}{f_A} = \frac{1 + t^2}{u\,h_t(2(q - 1)u)} - \frac{1}{t - 1} - \frac{t^2}{1 + t^2},
  \qquad
  h_t(x) = \frac{t^2 e^x - e^{-x} - (t^2 - 1)}{x},
\]
the secant slope at $0$ of $f_t(x) = t^2 e^x - e^{-x} - (t^2 - 1)$. Since $f_t''(x) = e^{-x}(e^{2u + 2x} - 1) > 0$ for $x > -u$, $h_t$ is strictly increasing on $[-u, \infty)$, so $\Phi_A(t, q) \le \Phi_A(t, 1/2) = -\frac{t(t-1)}{(t+1)(t^2+1)} < 0$ for all $q \in [1/2, \infty)$.

*R\'enyi $R_q$.* Expanding $R_q(\frac{1-t}{2}) = \ln 2 - \frac{q}{2}t^2 - \frac{q(3 - q - q^2)}{12}t^4 + O(t^6)$ shows that $R_q^{(4)}(1/2) \ge 15 R_q''(1/2)$ holds if and only if $8q^2 + 8q - 9 \ge 0$, that is, $q \ge q_R = (\sqrt{22} - 2)/4$. At $q = \infty$, $R_\infty(p) = -\ln(1-p)$ has $R_\infty' > 0$ and $R_\infty'' > 0$ on $(0, 1/2)$. For $q \in [q_R, \infty)$, $\Psi_{R_q}'(s_1(p))/f_A(t, q) = (1 + t^2)/(1 + t^{2q})^{1/q}$ gives
\[
  \Phi_R(t, q) = \frac{t\,\partial_t \Psi_{R_q}'}{\Psi_{R_q}'} = \Phi_A(t, q) + \frac{2t^2}{1 + t^2} - \frac{2t^{2q}}{1 + t^{2q}},
\]
which is strictly decreasing in $q \ge 1/2$ because both $\partial_q \Phi_A < 0$ and $\partial_q(-2t^{2q}/(1 + t^{2q})) < 0$. Setting $r_R = 1 - q_R \in (0, 1/2)$, at $q = q_R$ we have $\Phi_R(e^u, q_R) = r_R\coth(r_R u) - \frac{1}{2}\coth(\frac{u}{2}) + \frac{1}{2}\tanh u - q_R\tanh(q_R u)$. For $u \in (0, 1]$, the elementary power-series bounds $1 + \frac{x^2}{3} - \frac{x^4}{45} \le x\coth x \le 1 + \frac{x^2}{3}$ and $x - \frac{x^3}{3} < \tanh x < x - \frac{x^3}{3} + \frac{2x^5}{15}$ ($x > 0$) give
\begin{align*}
  u\,\Phi_R(e^u, q_R)
  &< -\frac{8q_R^2 + 8q_R - 9}{12}u^2 + \left(-\frac{119}{720} + \frac{q_R^4}{3}\right)u^4 + \frac{1}{15}u^6 \\
  &= u^4\!\left(-\frac{119}{720} + \frac{q_R^4}{3} + \frac{1}{15}u^2\right) < 0,
\end{align*}
as $-\frac{119}{720} + \frac{q_R^4}{3} + \frac{1}{15} < 0$. For $u \ge 1$, strict monotonicity of $x \mapsto x\coth x$ gives $r_R\coth(r_R u) - \frac{1}{2}\coth(\frac{u}{2}) < 0$, while $B(u) = \frac{1}{2}\tanh u - q_R\tanh(q_R u)$ satisfies $B(1) < 0$ and
\[
  B'(u) = \frac{q_R^2}{\cosh^2 u}\left(\frac{1}{2q_R^2} - \frac{\cosh^2 u}{\cosh^2(q_R u)}\right) \le \frac{q_R^2}{\cosh^2 u}\left(\frac{1}{2q_R^2} - \frac{\cosh^2 1}{\cosh^2 q_R}\right) < 0.
\]

*Jensen--Shannon $\Hjs$ and Vincze--Le Cam $\Hvl$.* For $\Hjs$, $\Psi_{\Hjs}'(s_1(p)) = \frac{t}{(t-1)\sqrt{1+t^2}}\ln u(t)$ with $u(t) = \frac{t^2(t^2+3)}{3t^2+1} > 1$ satisfies $\partial_t\Psi_{\Hjs}' = A_{\mathrm{JS}}(t)\ln u(t) + B_{\mathrm{JS}}(t)$ with $A_{\mathrm{JS}}(t) < 0 < B_{\mathrm{JS}}(t)$. Using $\ln u > \frac{2(u-1)}{u+1}$ for $u > 1$, exact rational factorization gives
\[
  \frac{2(u(t) - 1)}{u(t) + 1} + \frac{B_{\mathrm{JS}}(t)}{A_{\mathrm{JS}}(t)} = \frac{2t(t - 1)^5(t^2 + 1)(3t^2 + 2t + 3)}{(t + 1)(t^2 + 3)(3t^2 + 1)(t^2 - t + 1)(t^4 + 6t^2 + 1)} > 0,
\]
whence $\partial_t\Psi_{\Hjs}' < 0$. For $\Hvl$, setting $y = s_1(p)$ and $u(y) = y(y + 2) = 2\sqrt{p(1-p)} \in (0, 1)$ for $p \in (0, 1/2)$ ($u' > 0$, $u'' = 2 > 0$) gives $\Psi_{\Hvl}(y) = \psi(u(y))$ with $\psi(u) = \frac{8u^2}{3(3 + u^2)}$, $\psi'(u) = \frac{16u}{(3+u^2)^2} > 0$, and $\psi''(u) = \frac{48(1 - u^2)}{(3+u^2)^3} > 0$ on $(0, 1)$.

**Proof (Proof of Corollary~(cor:gaussian)).** 
The boundary cases $\rho = 0$ and $|\rho| = 1$ ($U_{\pm 1}g(x) = g(\pm x)$) are immediate. For $0 < |\rho| < 1$, $L^1(\gamma_n)$-density of bounded Lipschitz functions and $L^1$-contractivity of $U_\rho$ reduce~(eq:gaussian) to $L$-Lipschitz $g \colon \R^n \to [0, 1]$.

For each $M \ge 1$, define $S_M(\varepsilon)_i = M^{-1/2}\sum_{j=1}^M \varepsilon_{i,j}$ and $g_M(\varepsilon) = g(S_M(\varepsilon))$ on $\{-1, 1\}^{nM}$. Conditioned on $\varepsilon$, the variables
\[
  W_M(\varepsilon, \varepsilon')_i = M^{-1/2}\sum_{j=1}^M \frac{\varepsilon'_{i,j} - \rho\varepsilon_{i,j}}{\sqrt{1 - \rho^2}}
\]
are sums of independent mean-$0$, variance-$1$ summands with uniformly bounded third moments at most $(1 + |\rho|)/\sqrt{1 - \rho^2}$. By the Lindeberg--Wasserstein central limit theorem,
\[
  \sup_{\varepsilon \in \{-1, 1\}^{nM}} \bigl|(T_\rho g_M)(\varepsilon) - (U_\rho g)(S_M(\varepsilon))\bigr| \to 0
  \qquad (M \to \infty).
\]
Applying Theorem~(thm:cone)(a) to $g_M$ and letting $M \to \infty$ proves~(eq:gaussian).

Finally, suppose $0 < |\rho| < 1$ and $\Psi_H$ is strictly convex. If $g$ is constant almost everywhere, $0 < H(1/2) - H(d)$ holds strictly. Otherwise $U_\rho g \in C^\infty(\R^n; (0, 1))$ is continuous and non-constant on connected $\R^n$, so $s_1(U_\rho g)$ is non-constant; strict Jensen's inequality gives
\[
  \E_{\gamma_n}\bigl[H(U_\rho g)\bigr] > \Psi_H\Bigl(\E_{\gamma_n}\bigl[s_1(U_\rho g)\bigr]\Bigr),
\]
which together with~(eq:gaussian) for $H = s_1$ forces strict inequality in~(eq:gaussian).

**Remark (Structural obstructions).** 
Elementary direct checks (outside the companion proof verifier, which certifies only the positive proof) explain why the proof must use uniform-hypercube hypercontractivity and a discrete two-point envelope rather than simpler semigroup, Bellman, or balanced-lift reductions.

First, a single $\operatorname{Bernoulli}(1/10)$ bit under its reversible channel at $\rho = 1/10$ exceeds the uniform dictator drop $v(1/10)$ by a ratio of $1.5659 > 1$, ruling out general reversible semigroup arguments. Likewise, any balanced lift $H(x, z) = g(x)u_1(z) + (1 - g(x))u_0(z)$ with $u_0, u_1 \in [0, 1]$ and $\E[H] = 1/2$ at $c = 1/4$ forces $\E[u_0] \ge 1/3$, smoothing the infinite boundary cusp $s_1'(0^+) = +\infty$ to finite slope $s_1'(\E[u_0]) \le s_1'(1/3) < 13/50$. Meanwhile, the finite Riemannian length $\int_0^1 \sqrt{|s_1''(p)|}\,dp \in [3.5085, 3.5092]$ causes two- and three-moment Bellman ODEs to break down via geodesic ramps at small mean ($c \le 0.060$, that is, $m \ge 0.88$).

Second, at $c = 1/8$, $W_1(\mathrm{AND}_3) = 3/64 = 0.046875 > I(1/8)^2 \approx 0.04238$, and the rescaled Gaussian isoperimetric profile $\lambda_* I(x/\lambda_*)$---where $\lambda_* \in [1.312, 1.313]$ is the unique positive root of $\lambda_* I(1/(2\lambda_*)) = 1/2$---violates the discrete two-point inequality at $(27/250, 1/2)$ by $-6.38 \times 10^{-4}$, motivating the elementary envelope $\Belem$.

## Verification and Acknowledgments

The language models Gemini 4 Neon and Gemini 4 Carbon did the heavy lifting on both the proof and the prose; the author claims no mastery of the subject. Standalone verification scripts are archived at <https://doi.org/10.5281/zenodo.25080909>.

## References

\setlength{\itemsep}{1pt}

- **[ABCJN17]** V. Anantharam, A. Bogdanov, A. Chakrabarti, T. S. Jayram, and C. Nair, *A conjecture regarding optimality of the dictator function under Hellinger distance*, Information Theory and Applications Workshop (ITA), 2017.

- **[Ari71]** S. Arimoto, *Information-theoretical considerations on estimation problems*, Information and Control **19** (1971), no.~3, 181--194.

- **[Bec75]** W. Beckner, *Inequalities in Fourier analysis*, Ann. of Math. (2) **102** (1975), no.~1, 159--182.

- **[Bob97]** S. G. Bobkov, *An isoperimetric inequality on the discrete cube, and an elementary proof of the isoperimetric inequality in Gauss space*, Ann. Probab. **25** (1997), no.~1, 206--214.

- **[Bon70]** A. Bonami, *\'Etude des coefficients de Fourier des fonctions de $L^p(G)$*, Ann. Inst. Fourier (Grenoble) **20** (1970), no.~2, 335--402.

- **[Bor82]** C. Borell, *Positivity improving operators and hypercontractivity*, Math. Z. **180** (1982), no.~2, 225--234.

- **[Cha02]** M.-C. Chang, *A polynomial bound in Freiman's theorem*, Duke Math. J. **113** (2002), no.~3, 399--419.

- **[CGJLMNW26]** Z. Chen, A. Gohari, A. Javanmard, H. Lin, V. Mirrokni, C. Nair, and D. P. Woodruff, *A proof of the most informative Boolean function conjecture*, [arXiv:2609.24931](https://arxiv.org/abs/2609.24931), 2026.

- **[CK14]** T. A. Courtade and G. R. Kumar, *Which Boolean functions maximize mutual information on noisy inputs?*, IEEE Trans. Inf. Theory **60** (2014), no.~8, 4515--4525.

- **[DFR26]** P. Durcik, M. Fraccaroli, and J. Roos, *A weak Hellinger inequality for noisy Boolean channels*, [arXiv:2609.28534](https://arxiv.org/abs/2609.28534), 2026.

- **[FKG71]** C. M. Fortuin, P. W. Kasteleyn, and J. Ginibre, *Correlation inequalities on some partially ordered sets*, Comm. Math. Phys. **22** (1971), no.~2, 89--103, [doi:10.1007/BF01651330](https://doi.org/10.1007/BF01651330).

- **[Har60]** T. E. Harris, *A lower bound for the critical probability in a certain percolation process*, Math. Proc. Cambridge Philos. Soc. **56** (1960), no.~1, 13--20.

- **[JMW26]** A. Javanmard, V. Mirrokni, and D. P. Woodruff, *A proof of the symmetric $q$-stability conjecture for Boolean functions on $[1/2, 9]$*, [arXiv:2612.11578v1](https://arxiv.org/abs/2612.11578v1), 2026.

- **[KT26]** V. K. Ky and T. Tran, *Dictators are most informative*, [arXiv:2609.24184](https://arxiv.org/abs/2609.24184), 2026.

- **[LC86]** L. Le Cam, *Asymptotic Methods in Statistical Decision Theory*, Springer Series in Statistics, Springer-Verlag, New York, 1986, [doi:10.1007/978-1-4612-4946-7](https://doi.org/10.1007/978-1-4612-4946-7).

- **[Lin91]** J. Lin, *Divergence measures based on the Shannon entropy*, IEEE Trans. Inf. Theory **37** (1991), no.~1, 145--151.

- **[MB26]** H. Mahdavifar and A. Beirami, *The most informative bit and beyond: A proof of the Courtade--Kumar conjecture and multibit extensions*, [arXiv:2609.26444](https://arxiv.org/abs/2609.26444), 2026.

- **[MOS13]** E. Mossel, K. Oleszkiewicz, and A. Sen, *On reverse hypercontractivity*, Geom. Funct. Anal. **23** (2013), no.~3, 1062--1097.

- **[OpenAI26]** OpenAI, *Hellinger contraction with arbitrary Boolean output bias*, preprint, 2026, [doi:10.83295/6ymg-f42p](https://doi.org/10.83295/6ymg-f42p).

- **[Ren61]** A. R\'enyi, *On measures of entropy and information*, Proc. 4th Berkeley Sympos. Math. Statist. and Prob., Vol.~I, Univ. California Press, Berkeley, CA, 1961, pp.~547--561.

- **[Tsa88]** C. Tsallis, *Possible generalization of Boltzmann--Gibbs statistics*, J. Stat. Phys. **52** (1988), no.~1--2, 479--487.

- **[Vin81]** I. Vincze, *On the concept and measure of information contained in an observation*, Contributions to Probability, Academic Press, New York, 1981, pp.~207--214.
