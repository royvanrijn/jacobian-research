
# A continuum obstruction to the phase-only radial comparison at 0.95

Let \(q=19/20\), \(b=(1/3,1/3,1/3)\), and let
\[
 f(t)=e^{-384t}+\tfrac15e^{-32t}+\tfrac1{12}e^{-4t}
                  +\tfrac1{24}e^{-t/4}
            -\left(\tfrac1{385}+\tfrac1{165}+\tfrac1{60}+\tfrac1{30}\right).
\]
Set \(p_\epsilon(t)=b+\epsilon f(t)v\) for any unit vector \(v\) in
the centered label plane. These are balanced widths in the simplex
for all sufficiently small \(\epsilon\). They satisfy the fixed AP7
projection bounds and the exact individual aligned-arc stability
floors, with the latter strict. Nevertheless:

- The AP6 comparison retaining the entire aligned difference and
  discarding the midpoint reserve has positive quadratic coefficient,
  greater than \(.0003388\).
- The true aligned-arc objective has negative quadratic coefficient,
  less than \(-.0001223\). A correction that uses a fixed fraction
  of the *entire* exact midpoint reserve requires a fraction
  greater than \(.734\) on this family if it uses no angular correction.
- Subtracting both the strongest AP5 tangent cap in the range
  \(\mu\le1/4\) and the limiting optimized GAC8 first/two-mode penalty
  still gives a positive quadratic coefficient, greater than \(9\cdot10^{-6}\).
  A stronger angular deduction or more of the midpoint reserve is needed.

These statements concern the specified upper comparisons. The true
aligned objective of these widths is below the simplex value. The angular comparison in the final
item is the optimized derivative-minorant extraction with the GAC20
tradeoff, not an optimal joint two-mode bound.

## Polar second-order coefficients

Use \(d=1-q^2\), the weights \(b_n=d(2q)^n\Gamma(1+n/2)^2/n!\), and
\(\mu_n=\operatorname{Gamma}(1+n/2,d)\). Let \(D_n\) have the
definition in (AP6), and write \(m_n=\mathbb E_{\mu_n} f\),
\(s_n=\mathbb E_{\mu_n} f^2\).
Taylor expansion of the phase difference gives the coefficient
\[
 U=\frac12\sum_{n\ge0}b_n[(D_n-1)s_n+(D_n+1)m_n^2].
\]
Indeed the phase variance replaces each factor
\(1-|\mathbb E e^{im\pi\epsilon f v_i}|^2\) by
\(\epsilon^2(m\pi)^2v_i^2(s_n-m_n^2)\).
The cosine weights over all angular orders, including zero, sum to
one. The coefficient from the exact midpoint is
\[
 T=\frac12\sum_{n\ge0}b_n[((-1/2)^n-1)s_n+((-1/2)^n+1)m_n^2].
\]
Here the second-order diagonal angular coefficient is
\(\cos^n(2\pi/3)=(-1/2)^n\). This follows by twice differentiating
the one-label self-pair at width \(1/3\), or by summing the angular
coefficients weighted by \(\cos(2m\pi/3)\).
The radii are independent under each \(\mu_n\otimes\mu_n\).
The expansions hold after summation by domination by a fixed
multiple of \(b_n\), since \(f\) is bounded and the angular cosine
weights sum to one. The difference \(U-T\) is exactly the quadratic
coefficient of the midpoint reserve.

For AP5, the tangent remainder with split value
\(\cos(2\pi\mu)\) increases pointwise as \(\mu\) increases.
The hinges vanish for sufficiently small \(\epsilon\) and
\(\mu\le1/4\). Thus the largest cap coefficient in this range is
\[
 C=\frac12\sum_{n\ge2}b_n\kappa_n(s_n+m_n^2),\qquad
 \kappa_n=12\int_0^{1/4} u\cos^n(2\pi u)\,du.
\]
At \(\mu=1/4\) the split cosine is zero, so the tangent only
contributes in the constant and linear degrees, where the remainder
is zero. This also follows directly by integrating the cosine
expansion of each power.

For GAC8, \(K(p,q)\to3/4\) at the simplex and the sharp
first-mode norm-and-closure deficit is at most
\((1/8+o(1))|p-q|^2\) along the smooth width path.
To see the upper bound, let \(u_i\) be three equilateral unit vectors,
and \(A=\sqrt3/(2\pi)\) the common length of the saturated vectors.
Vary their lengths by the first-order amounts
\((p_i-q_i)/2\), and adjust the three angles in their mean-zero
rotation gauge. If \(V=\sum_i u_i(p_i-q_i)/2\), then
\(|V|^2=3|p-q|^2/8\) and the linear closing equation is
\(A\sum_i Ju_i\,\delta\theta_i=-V\). On the mean-zero label
plane this map is a scalar times an isometry, with squared scale
\(3A^2/2\). The implicit function theorem supplies feasible saturated
triangles for the nearby lengths, and the coefficient in
\(\sum_i A^2\delta\theta_i^2/2\) is therefore \(1/8\).
The triangle pairing gives an upper bound on the deficit used
in GAC8. The derivative-minorant coefficient tends to
\(a e^{-3a/16}\), so the deduction offered by this comparison has
quadratic coefficient at most
\[
 G=\frac14\sum_{n\ge1} b_n n(-3/16)^{n-1}(s_n-m_n^2).
\]
The alternating exponential series is absolutely summable after
the radial integration. Consequently \(U-C-G>0\) is enough to
exhibit the obstruction even without evaluating the exact optimal
first-harmonic directions.

The moments are exact. For \(h\ge0\),
\(\mathbb E_{\mu_n}e^{-ht}=(1+dh)^{-1-n/2}\).
Expand \(f\) and \(f^2\) into five and at most twenty-five
exponentials. The Arb replay verifies \(U>.0003388\),
\(T<-.0001223\), \(U/(U-T)>.734\) and \(U-C-G>9\cdot10^{-6}\).
Use \(b_n\le d q^n(n+1)\) for the discarded tail. The errors in
the four original coefficients are below \(2\cdot10^{-11}\).

At \(\epsilon=0\) the individual floor \(S_q(T)-2S_q(H)\) is
strictly below \(S_q(T)/3\) because a simplex sector is not a
halfspace. Strictness is the halfspace equality theorem in
Gaussian noise stability. The individual aligned-arc energies
depend continuously on the widths, so the floors hold for small
\(\epsilon\). The projection is a fixed linear functional of
\(p_\epsilon-b\) and tends to zero.
[Mossel–Neeman, Robust optimality of Gaussian noise stability](https://ems.press/journals/jems/articles/11976).

## An additional midpoint deduction

Let \(\mathscr R_k(s)\) be the sharp normalized-width diagonal slack
in (SD1) for an unnormalized angular kernel \(k(c)\), with
\(s=(p+q)/2\) denoting the midpoint widths. It is linear in \(k\)
and nonnegative on nondecreasing convex kernels. For
\(k(c)=e^{ac}\) subtract the first cosine slope \(\lambda c\) with
\(\lambda=a e^{-a}\). The remainder is nondecreasing and convex.
The AP5 tangent remainder is unchanged by subtracting an affine
function. Thus both contributions may be retained together:
\[
 \mathscr R_k(s)\ge
   \mathscr R_{R_\mu}(s)
   +a e^{-a}\,\mathscr R_c(s).
\]
This adapts (SD4) to the pair midpoint while keeping the AP5 cap.
Its cosine slack is
\[
 \mathscr R_c(s)=
 \frac{\cos(2\pi s_1)+\cos(2\pi s_2)+\cos(2\pi s_3)
       +3/2-3|s-b|^2}{2\pi^2}.
\]
It has quadratic coefficient \(1/2-3/(2\pi^2)\).
The added reserve already pays more than \(.0001713\) on the
obstructing mode. The comparison with both previous deductions and
this one therefore reverses sign on the mode.

A stronger pointwise version applies to \(\max_i s_i\le1/2\).
The positive set of \(G_s/|s-b|^2-6G_\dagger\) is contained in
\([\min_i s_i,\max_i s_i]\), since \(G_s=0\) outside that interval.
After subtracting \(R_\mu\), apply the crossing-chord proof of
(SD1) to the remaining tangent kernel. Its chord slope is at least
\(a e^{a\cos(2\pi\max_i s_i)}\) because \(\max_i s_i\ge1/3\) and
the AP5 split cosine is nonnegative. It follows that
\[
 \mathscr R_k(s)\ge\mathscr R_{R_\mu}(s)
         + a e^{a\cos(2\pi\max_i s_i)}\,\mathscr R_c(s).
\]
Use the global slope \(a e^{-a}\) if a midpoint label exceeds
\(1/2\). The two deductions are from the aligned midpoint slack.
They are compatible with a separate lower bound on the actual
angular rearrangement loss.


The [joint two-harmonic estimate](THREE_CELL_CONSECUTIVE_TWO_HARMONICS.md)
gives a deduction at least
\(a e^{-a/2}(.12+.08675a)|p-q|^2\) near balanced widths. The combination with AP5 then excludes the
smooth witness. The same
checker verifies that AP6 minus this deduction and the \(\mu=1/4\)
cap has quadratic coefficient less than \(-.0000138\).
This comparison uses a different two-mode angular estimate.

## Balanced annular check

A second fixture uses 48 equal Gaussian-mass annuli and rational
widths with the last two labels equal. Its fixed AP7 moments are
approximately \((-.054317026,.027158513,.027158513)\), with
norm less than \(.067\). Its three aligned label stabilities
are greater than \(.28683,.28168,.28168\), while the necessary
maximizer label floor is less than \(.27689\). This verifies
strict slack numerically with directed arithmetic at finite width
amplitude. The AP6 comparison is greater than \(.00069653\) and
the true aligned gain is less than \(-.00120660\).

For this fixture, the AP5 cap with \(\mu=.215\), applied only to
pairs whose midpoint widths all exceed that threshold, is greater
than \(.00068870\). The separate global first-cosine midpoint
deduction with slope \(ae^{-a}\) is greater than \(.00016625\).
The resulting comparison is below \(-.0001584\), without an
extra angular compatibility deduction. The sharper chord reserve
provides a further \(.00001055\) on the pairs with maximum
midpoint width at most \(.42\).


## Signed continuum form of the added reserve

The global slope \(ae^{-a}\) needs no additional phase variables
beyond those already used in AP6. For a measurable width profile
under \(\mu_n\), write \(c_{n,i}=\mathbb E\cos(\pi p_i)\),
\(s_{n,i}=\mathbb E\sin(\pi p_i)\),
\(Z_n=\mathbb E|p-b|^2\), and \(m_n=\mathbb E(p-b)\). The full
midpoint contribution from this slope is exactly
\[
 \sum_{n\ge1}\frac{b_n n(-1)^{n-1}}{2\pi^2}
 \left[\frac32-\frac32(Z_n+|m_n|^2)
       +\sum_i(c_{n,i}^2-s_{n,i}^2)\right].
\]
In fact the bracket is \(2\pi^2\) times the expected cosine
midpoint slack of two independent widths under \(\mu_n\).
The identity follows by expanding \(\cos(\pi p_i+\pi q_i)\).
The series is absolutely convergent at every fixed interior
correlation, because the bracket is bounded and
\(b_n\le (1-r^2)r^n(n+1)\). This yields an additive tail bounded
by a constant times \(\sum_{n>N}r^n n(n+1)\). The original
pointwise integrand is nonnegative, so the exact signed form
may be used jointly with AP5 and with one actual angular
compatibility deduction. The added cosine and sine coefficients
must retain their opposite signs in the resulting comparison.

## Replay

[Directed modal checker](check_three_cell_additional_midpoint_reserve.py) · [Directed annular checker](check_three_cell_additional_midpoint_annular.py) · [Exact annular widths](three_cell_additional_midpoint_annular.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_additional_midpoint_reserve.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_additional_midpoint_annular.py
