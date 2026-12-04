# Finite-amplitude failure of the independent aligned-arc relaxation

At \(\rho=9613/10000\), an exactly balanced planar circular-mass
profile \(p=(x,(1-x)/2,(1-x)/2)\) beats the simplex in the independent
aligned-arc objective by more than \(1.5472\cdot10^{-8}\).
The objective decreases along the same ray near equal widths.
Every ordinary planar partition with these widths loses to the
simplex by more than \(6.0052\cdot10^{-6}\). A shared first-harmonic
comparison alone gives a loss greater than \(2.1960\cdot10^{-6}\).
The original witness at \(\rho=963/1000\) gives a larger aligned gain
and also loses after the angular correction.

## Search of the actual objective

Write \(t=|X|^2/2\), \(d=1-\rho^2\), and \(\nu(dt)=e^{-t}dt\).
The search uses 62 annuli obtained by refining the existing exact
control profiles with a uniform grid in \(e^{-t}\). Let \(g_n\) be
the vector of annular masses under \(\operatorname{Gamma}(1+n/2,d)\).
For angular frequency \(m\) the matrix in the truncated objective is
\[
  K_m = d \sum_{\substack{m\le n\le N\\ n\equiv m\pmod{2}}}
     \rho^n b_{n,m} g_ng_n^\mathsf{T}
       \begin{cases}
       1 & m=0,\\
       2/(m\pi)^2 & m>0,
       \end{cases}
  \qquad
  b_{n,m}=\frac{\Gamma(1+n/2)^2}
       {((n-m)/2)!((n+m)/2)!}.
\]
Thus the objective is the sum of the \(K_0\) quadratic forms on the
width vectors and the \(K_m\) forms on their entrywise sines
\(\sin(m\pi p_i)\). This is the positive polar expansion in
[GAC14](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac6-positive-polar-features-with-an-explicit-compatibility-hierarchy).
The truncation beyond \(N\) costs at most \((1+\rho)\rho^{N+1}\) in
the difference of the two objectives. Within the first \(N\) degrees,
one may also bound the discarded harmonics by
\(d\sum_n \rho^n b_{n,m_n}\), where \(m_n\) is the smallest omitted
nonnegative harmonic of the correct parity at degree \(n\), and the
summand is zero if there is none. For each degree the factorial ratio
decreases with \(|m|\), and the coefficient norms have sum at most one
by angular Parseval and Jensen.

The finite optimization enforces all simplex inequalities pointwise
and two exact linear quotas. It scales each displacement variable
by the square root of the annulus mass to improve conditioning.
Six starts at most are used at each rate, including existing
obstructions, balanced Hessian directions, a reproducible random
start and continuation from the next higher rate. Each start is
limited to 100 SLSQP iterations. The optimizer evaluates the gain
against the matching simplex head and cancels the vanished linear
term before summation. The simplex head is checked against its
closed formula.

| Correlation | Best head gain found, including the simplex |
| --- | ---: |
| \(0.788,\ 0.85,\ 0.90,\ 0.94,\ 0.95,\ 0.96\) | \(0\) |
| \(0.963\) | \(1.61\cdot10^{-7}\) |
| \(0.965\) | \(1.42\cdot10^{-6}\) |
| \(0.97\) | \(9.29\cdot10^{-6}\) |
| \(0.98\) | \(4.47\cdot10^{-5}\) |

These are floating-point trial values. The high-rate solves reached
the iteration cap. The sum of both analytic truncation bounds is below
\(3.1\cdot10^{-12}\) at the sampled rates. The positive trials locate a
limitation of the relaxation. The zero entries leave the global sign
and the earliest failing correlation open.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/scan_three_cell_aligned_arc_objective.py
~~~

### Refined finite-amplitude search

A second search placed additional annular boundaries near the
origin, where the singled-out label first disappears. Use the
survival coordinate \(e^{-t}\), add boundaries \(1-j/10^6\) for
\[
 j\in\{4,8,16,32,64,100,150,225,300,400,500,700,850,1050,1250,
       1500,2000,3000,3500,4000,5000,6500,8000\},
\]
and start from the original profile on the subdivided annuli.
Optimize over the singled-out masses \(x_j\in[0,1]\), with the
annulus-weighted mean fixed at \(1/3\), using the exact-head value
and its gradient. Warm starts follow decreasing correlation.
The 77-annulus continuation gave positive trials at \(0.9618\)
and \(0.961775\) and a negative trial at \(0.96175\) on the same
nonconstant branch. Bisecting the near-origin panels and the
coarsest remaining interior panels gave 140 annuli. Continuation
on that mesh gave positive trials down to \(0.9613\), the lowest
rate tested on the finer mesh. The rationalized last trial is
the retained exact witness. A negative trial even on a closely
related mesh cannot locate the first failure rate.

At \(0.788,0.8,0.85,0.9,0.925,0.95\), a separate three-label search
refined the uniform survival grid and the original witness grid
by the boundaries \(1-2^j/2^{18}\) for \(0\le j\le15\).
The starts included the original adverse profile, a balanced
Hessian direction, and a nearly pure or two-label core or tail.
The search also tested nonzero competitors by constraining their
projection on the starting displacement to retain at least
40 percent of its original value, and by optimizing the gain
relative to the squared radial displacement. None gave positive
gain. Some solves reached the iteration cap and the search
supplies no upper bound for these rates.

## Directed witnesses and angular exclusion

For the first witness, equalizing the two other labels in the \(0.963\) trial, rounding the
singled-label masses and restoring their exact quota gives the retained
54-annulus input. The first label is absent on the innermost disk,
which has Gaussian mass \(0.000576002\). The exact balance
identity is \(\sum_j (s_j-s_{j+1})x_j=1/3\), where \(s_j=e^{-t_j}\).
The checker validates that identity, the simplex constraints and the
exact annular cover. Its degree-750 Arb replay encloses the gain in
\([1.6110119,1.6110319]\cdot10^{-7}\).

For the ray \(x_\lambda=1/3+\lambda q\), where \(q=x-1/3\), the
coefficient of \(\lambda^2\) is
\[
 \frac32 d\sum_{n\ge0}\rho^n\!
 \sum_{\substack{|m|\le n\\m\equiv n\pmod2}}
 b_{n,m}
 \left[\cos^2(\pi m/3)(\mathbb E_{\mu_n}q)^2
                  -\sin^2(\pi m/3)\mathbb E_{\mu_n}q^2\right].
\]
Here \(\mu_n=\operatorname{Gamma}(1+n/2,d)\). For \(m=0\) this is
the direct expansion of the widths. For \(m\ne0\) it follows by
differentiating \(\sin(m\pi p_i)/(m\pi)\) twice. The sum of the three
squared displacements is \(3q^2/2\). The first derivative cancels
by the label sum. The derivative series converges uniformly for
real \(\lambda\) near zero by the geometric factor \(\rho^n\) and
the polynomial harmonic count. The curvature tail is bounded by
\(\frac32 d\|q\|_\infty^2\sum_{n>N}(n+1)\rho^n\),
since both moments in brackets lie in \([0,\|q\|_\infty^2]\).
The coefficient is below \(-3.36\cdot10^{-6}\).
This is a finite-amplitude obstruction even along a ray with
strictly negative local curvature.

For the exclusion, let \(\Gamma_{ij}\) be the aligned first-harmonic
pairing minus the exact two-slice compatible upper bound (EP2) for
annuli \(i,j\). The same formula includes \(x=0\).
Use \(K_{ij}\) from GAC20 when all the cosines are positive and
\(K_{ij}<4\), and use \(K_{ij}=4\) for the ordinary first-mode
extraction otherwise. The proof of GAC21 applies with
\(\Gamma_{ij}\) because the exact two-slice bound is valid for every
partition with those widths. For \(K_{ij}\) a directed upper bound,
the coefficient \(ae^{-K_{ij}a/4}\) is a lower bound on the available
coefficient. With \(a=2\rho\sqrt{ts}/d\), integrate its radial
minorant (GAC22) using \(\zeta=1+K_{ij}\rho/4\). Each block gives
\[
 \frac{\pi\rho d}{2\zeta^3}
 \mu_{ij}(I_i)\mu_{ij}(I_j)
 \exp\!\left(\frac{K_{ij}\rho}{4d}
    \operatorname{dist}(\sqrt{I_i},\sqrt{I_j})^2\right)\Gamma_{ij},
 \qquad \mu_{ij}=\operatorname{Gamma}(3/2,d/\zeta).
\]
Distinct blocks are disjoint in the pair integral. The checker
counts each unordered pair twice, skips unresolved nonnegative
contributions and assigns zero loss to same-annulus pairs. The
resulting correction exceeds \(9.85518\cdot10^{-6}\), more than 60
times the aligned gain. This calculation covers every angular
assignment realizing the specified profile, with no numerical
angular maximization.

### The refined witness and a shared radial correction

The degree-660 replay for the 140-annulus witness at \(0.9613\)
encloses its aligned gain in
\[
 [1.54724844,1.54908218]\cdot10^{-8}.
\]
It bounds the ray quadratic coefficient above by \(-1.50\cdot10^{-6}\)
and the compatible excess above by \(-6.0052\cdot10^{-6}\)
using the same blockwise extraction.

There is also a separate comparison using a single shared
moment configuration across all radii. Apply (GAC2) with the
ordinary first-harmonic extraction \(V_\rho\). Its separable
minorant is
\[
 V_\rho\,d\nu(t)d\nu(s)\ \ge\
 c_\rho\,d\mu(t)d\mu(s),\qquad
 c_\rho=\frac{\pi\rho(1-\rho)}{2(1+\rho)^2},\qquad
 \mu=\operatorname{Gamma}(3/2,1-\rho).
\]
This follows from \(2\sqrt{ts}\le t+s\). The first-mode
deficit in (GAC1) is nonnegative, so replacing \(V_\rho\)
by this minorant preserves the lower bound on the loss.

Put \(\theta(t)=\pi x(t)/2\), \(\beta(t)=\cos\theta(t)/\pi\),
and set \(B=\mathbb E_\mu\beta\), \(U=\mathbb E_\mu[\beta\sin\theta]\),
\(V=\mathbb E_\mu[\beta\cos\theta]\). The aligned rank-one pairing
is \(4U^2+2B^2\). The directed checker proves
\(3U/V-\max_{0<x<1}\tan\theta>1.0282\). By (EP5) the shared
optimum of (EP1) then uses the boundary parameter
\(y(t)=\sin^2\theta(t)\) on every radius. Its value is
\(6U^2+2V^2\), so the loss is at least
\(2c_\rho(B^2-U^2-V^2)>2.21155\cdot10^{-6}\).
This is sufficient independently of the blockwise extraction.
Both comparisons use part of the same kernel and their losses
are used separately.

The numerical search diagnoses the independent relaxation at
high correlation. The directed witness rules out an argument
that needs this relaxation to hold through the entire middle
range. It also gives an adversarial test for a combined objective:
impose compatibility during optimization and ask whether a
positive trial survives it. The sign of that combined objective
over all feasible profiles remains open.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_equal_pair_aligned.py --verify
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_equal_pair_aligned.py --refined --verify
~~~

[Original exact profile](three_cell_equal_pair_aligned_inputs.json)
· [Original directed receipt](three_cell_equal_pair_aligned_verification.json)
· [Refined exact profile](three_cell_equal_pair_aligned_refined_inputs.json)
· [Refined directed receipt](three_cell_equal_pair_aligned_refined_verification.json)
· [Exact first-harmonic pair envelope, EP2](THREE_CELL_EQUAL_PAIR_ANGULAR_MOMENTS.md#when-the-pair-bounds-can-be-attained-simultaneously)
· [Optimized angular extraction, GAC21–GAC22](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder)
