# A radius obstruction at private degrees one and two

Use the endpoint normalization and notation of the
[private-degree-three phase test](MULTIVARIATE_PRIVATE_THREE_ALL_ANGLES.md#a-phase-test-at-the-lower-roots)
for ordinary integer columns with one private side. Put
\(S=\sum_{\rm shared}d_i^2/\max(a_i,b_i)\), with \(d_i=b_i-a_i\).
At even order \(m\) split at the midpoint and distribute the
central coefficient equally. Write \(M_m(R)\) for the sum of the
absolute coefficient norms of the two logarithms at radius \(R\).
Allow this sum to be infinite.

**Proposition.** For every even \(m\ge14\), no radius \(R>1\) gives
\(M_m(R)<m\log R\) in either of the following ranges.

* \(P=1,\ S\le2/3\).
* \(P=2,\ S\le1/12\). For even \(m\ge128\) this extends to
  \(S\le1/4\).

Consequently the first test in (2) of that proof fails on every
adjacent pair with even member in the stated range. This is a
limitation of the midpoint split and absolute log norm. Whether the two polynomials
are coprime requires a separate argument. The obstruction even applies
to the single private row \((2,0)\), where coprimality is known.

## Two necessary bounds on the same radius

Write \(H=c_{m,m/2}/2,\ u=\log R\).
Convergence of both log series at \(R\) excludes a zero in
\(|z|<R\) by exponentiation. The half polynomials have constant
term one, degree \(m/2\) and leading coefficient \(H\).
Taking the product of their root moduli gives the first constraint
below. The linear coefficients of the logs give the second.
\[
          u\le-\frac2m\log H,\qquad
          \frac{c_{m,1}+c_{m,m-1}}m < u e^{-u}
                                         \le\frac{u}{1+u}.       \tag{1}
\]
In particular these tests use no order derivative or angular estimate.

Let \(V=\sum_{\rm shared} d_i^2/\min(a_i,b_i)\).
The [Gamma chord integral](MULTIVARIATE_ORIENTED_ENDPOINT_PRODUCT_CRITERION.md#a-gamma-chord-bound-in-both-orientations)
bounds the curvature of the shared log product divided by \(m\)
by \(V\), using \(t/(e^t-1)\le1\). Hence its factor at index \(k\)
is at least \(\exp(-Vk(1-k/m)/2)\). For \(S<1\) one has
\(V\le S/(1-S)\), since \(|d_i|/\max(a_i,b_i)\le S\).

## Private degree one

Here \(V\le2S\) if \(S\le2/3\). A unit gap has exponent ratio
at most two. A larger gap has \(|d_i|/\max(a_i,b_i)\le S/2\).
Consequently
\[
 H\ge\tfrac12\sqrt{\binom m{m/2}}\,e^{-m/6}
       \ge\frac{2^{m/2}e^{-m/6}}{2(2m)^{1/4}}>1 .
\]
The central binomial lower bound \(2^m/\sqrt{2m}\) follows by
induction in steps of two from \(m=2\). The final bound exceeds
one at 14 and increases thereafter. This contradicts (1).

## Private degree two

The [private factorial comparison](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#the-private-factorial-estimates)
shows that a single private two gives coefficients no larger
than two private units, at both ends and the midpoint. Set
\[
 H_0=\frac{\binom m{m/2}}{2\sqrt{\binom{2m}m}},\quad
 h_m=-\frac2m\log H_0,\quad
 a_m=\frac{((2m)!)^{1/m}}{2m(2m-1)},\quad
 b_m=\frac{2}{((2m)!)^{1/m}} .
\]
These are obtained directly from the single private row \((2,0)\).
The necessary inequalities imply
\[
 u\le h_m+V/4,\qquad (a_m+b_m)e^{-V/2}<\frac{u}{1+u}.           \tag{2}
\]
We have \(a_m\ge e^{-2}\) by the factorial lower bound.
Also \(h_m\) decreases along the even orders. Indeed \(H_0\le1/2\)
by Vandermonde's identity, and \(H_0(m+2)/H_0(m)\ge(m+1)/(m+2)\)
by the factorial ratios. Thus the increase of \(-\log H_0\) is
at most \(1/(m+1)<2\log 2/m\), proving the claim.

For \(S\le1/12\) use \(V\le1/11\). The following rational bounds
are in thousandths.

| \(m\) | upper \(h_m\) | lower \(a_m\) | lower \(b_m\) |
| --- | ---: | ---: | ---: |
| 14 | 187 | 168 | 15 |
| 16 | 168 | 164 | 12 |
| 18 | 152 | 161 | 9 |
| 20 | 140 | 159 | 8 |
| 22 | 129 | 157 | 6 |
| 24 | 120 | 0 | 0 |

For a row \(m,h,a,b\) after dividing the last three entries by
1000, the integer comparisons are
\[
 H_0^2\sum_{j=0}^8\frac{(mh)^j}{j!}>1,\qquad
 (2m(2m-1)a)^m<(2m)!,\qquad b^m(2m)!<2^m .
\]
For the first five rows,
\((a+b)21/22>(h+1/44)/(1+h+1/44)\), contradicting (2) since
\(e^{-1/22}\ge21/22\). For all \(m\ge24\) use \(h_m\le .120\)
and \(e^{-2}>.135\) instead. Then
\(.135\cdot21/22>(.120+1/44)/(1+.120+1/44)\).

For \(m\ge128,\ S\le1/4\), use \(V\le1/3\) and the central
binomial lower bound again, together with the upper estimate
\(\binom{2m}m\le4^m/\sqrt{2m+1}\), which follows by induction
from \(m=0\) using the ratio \((2m+1)/(2m+2)\) after normalization.
Then \(H_0\ge1/(2(2m)^{1/4})\), so
\(h_m\le h_{128}\le6\log(2)/128<.033\).
Now \(e^{-13/6}>.11>(.033+1/12)/(1+.033+1/12)\), contradicting (2).
The elementary bounds on the exponential here follow, for example,
from summing its series through degree ten with a geometric tail.
