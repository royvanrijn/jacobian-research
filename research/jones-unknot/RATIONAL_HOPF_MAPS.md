# Detecting the Floer slope by four Hopf maps

Take a [preferred quotient](FILLING_TRIANGLES.md) in \(S^3\), with two
arcs, meridional unknot and no closed components. Write \(K(p/q)\)
for its knot fillings (\(p\) odd) and work over \(\mathbb F_2\).
Let \(\lambda\) be the slope of the rational component of the knot
Floer tangle invariant. Write \(B\) for the total special contribution
at denominator one. The [meridional count](FILLING_TRIANGLES.md#the-meridional-pairing)
gives
\[
  \lambda\in2\mathbb Z,\quad B\in4\mathbb Z_{\ge0},\quad
  r(p/q):=\dim\widehat{HFK}(K(p/q))=B|q|+|p-\lambda q| .
\]
This count needs only the meridional unknot and the endpoint
pairing. In particular it precedes the zero Watson Euler hypothesis.

## One row of the reconstruction

Use the coordinates of [Eftekhary, v1, §4.2 and Theorems 1.2 and 5.3](https://arxiv.org/pdf/2612.18303#page=15),
with \(0,\infty\) the straight and meridional tests. Orient the
exterior by the meridional caps. The permitted endpoint matchings
are \(0,\infty\), so the coloring is the normalized one
\(p+q\bmod 2\). Denote the signed Floer slope in this chart by
\(\mu\), allowing for reversal of sign from positive-crossing
coordinates. In particular \(\mu=0\) iff \(\lambda=0\).
Let \(H_s\) denote the common pointed group. For each knot it has
dimension \(2r(s)\) using \(\mu\) in the rank formula. There are four
markings, one extra pair, with factor in \((M,A)\) degrees
\((0,0),(-1,-1)\) by §5.3. In particular \(H_\infty\) has dimension two.

**Theorem.** Take the four comparison maps on the reference arrow
\(\infty\to 1/2\) of Theorem 1.2. Combine them into the row
\[
  F_0=[f_1\ f_2\ f_3\ f_4]: H_\infty^{\oplus4}\longrightarrow H_{1/2}.
\]
Its rank is 0 for \(\mu>0\), 2 for \(\mu=0\), and 8 for \(\mu<0\).
More generally, on translating the chart by \(n\in\mathbb Z\), let
\(F_n\) use the arrow \(\infty\to n+1/2\). Then
\[
 \operatorname{rank}F_n=
 4+|2(n-\mu)+1|-|2(n-\mu)-3|
 =
 \begin{cases}
 0& n<\mu,\\
 2& n=\mu,\\
 6& n=\mu+1,\\
 8& n>\mu+1 .
 \end{cases}                                                     \tag{1}
\]
The translated rows use the transported marking conventions.
No natural choice of bases between different rows is needed.

The key is to use the target \(-3/2\) even though it lies outside
the unit interval in the usual reconstruction table. The triple
\((\infty,1/2,-3/2)\) has
\[
 4p^2-4pq-2q^2+4=8=2\gcd(q,2)^2,\qquad (p,q)=(3,2).
\]
Thus [Theorem 5.3, equations (5.6)–(5.7)](https://arxiv.org/pdf/2612.18303#page=22)
gives a homogeneous triangle with coefficient dimensions \((8,2,2)\).
All three fillings are knots, with the same matching. The hypotheses
on the exterior in \(S^3\) are automatic. The integral shear
\(s\mapsto s+n\) preserves the meridian and these matchings.
Pull the fixed physical coloring back to \(p+(n+1)q\bmod2\).
Both choices \(p,p+q\bmod2\) are allowed on this unsheared triple
since its target denominator is two, as in Theorem 5.3.

Over the coefficient field the first cone map has the form
\(G=\sum f_j\otimes A_j\). As in the
[proof of Proposition 2.2, p. 6](https://arxiv.org/pdf/2612.18303#page=6),
the coefficient map
\[
   J:V_0\longrightarrow HF(\beta_\infty,\beta_{1/2})\otimes V_1,
   \qquad v\longmapsto\sum_j x_j\otimes A_jv
\]
is injective. Pairing with the arcs disjoint from the third curve
makes the first local map an isomorphism out of a nonzero curve
pairing tensored with \(V_0\). A vector killed by every \(A_j\)
would give a kernel there. Both sides of \(J\) have dimension eight.
It follows that \(G\) is \(F_n\otimes 1_{V_1}\) after a source
isomorphism. The four maps are precisely the reference corner maps,
independent of the target, as in §4 and (4.6). Field extension
preserves their combined rank. By (5.8),
\[
  2\dim H_{n-3/2}=8\dim H_\infty+2\dim H_{n+1/2}
                             -4\operatorname{rank} F_n .
\]
Substitution proves (1).

Reflection with reversal of the arrows, as in Theorem 5.3, gives the
column \(H_{-1/2}\to H_\infty^{\oplus4}\) of rank \(0,2,8\)
for \(\mu<0,\mu=0,\mu>0\), respectively. In either full-rank case
the larger neighbor supplies an eight-dimensional subspace or
quotient. In the pointed grading it lies on one \(M-A\) diagonal
with Alexander multiplicities \(1,3,3,1\) up to translation.
Indeed the four corners have Alexander degrees \(-1,0,-1,-2\)
in [Appendix A.4](https://arxiv.org/pdf/2612.18303#page=32), with
their Maslov degrees shifted by the same amounts. Tensor with the
two adjacent points of \(H_\infty\), or dualize. This does not give
four maps of the same ranks on unpointed hat groups.

## Absolute diagonals throughout the rational family

Return to the coordinates in which the parallel crossing at \(1\)
is positive. Assume that the straight link has linking number zero
and \(4\mid\lambda\). This includes the zero Watson Euler problem.
Let \(Q(s)\) be the two-bridge comparison knot. The
[absolute concordance law](V_SLOPE.md) holds under just these
hypotheses. In fact the two determinants at \(p/q\) have magnitude
\(|p|\) by the surgery description, also for the straight tangle
whose lift is the unknot. Normalized symmetric Alexander polynomials
have value \(1\bmod4\) at \(-1\), so their signed values agree.
This supplies the only polynomial input to the parity argument.
Both \(B\) and \(\lambda\) are divisible by four. The normal Euler
calculation and descent there require only the matching and zero
linking number. In particular, with \(v=\Upsilon(1)\),
\[
 v(K(s))-v(Q(s))=
 -\operatorname{sgn}(\lambda)\,
 {\bf1}_{\min(0,\lambda)<s<\max(0,\lambda)}.                     \tag{2}
\]
For even denominators the corresponding difference of \(\tau\)'s is
the negative of (2). The meridian has both invariants zero.

Write \(D_s(Z)=\sum_d\dim\widehat{HFK}_{M-A=d}(K(s))Z^d\), summing
over all Alexander gradings. There is one nonnegative Laurent
polynomial \(A_T\) with even coefficients, \(A_T(1)=B\), such that
for every finite knot slope \(s=p/q\), \(q>0\),
\[
 D_s(Z)=Z^{v(K(s))}
     \big(|p-\lambda q|+qZ^{-{\bf1}_{s>\lambda}}A_T(Z)\big).        \tag{3}
\]
In particular a single finite knot test determines all the absolute
diagonal multiplicities once the slope is known.

To prove this, use the [meridional pairing](FILLING_TRIANGLES.md#the-meridional-pairing)
and [Kotelskiy–Watson–Zibrowius, v3, Definition/Lemma 4.17,
Corollary 4.18 and Theorem 4.19](https://arxiv.org/pdf/2105.06308v3#page=21).
Each vertical special contributes \(2nq\) on one diagonal in knot
units, after removing the tensor factor which has one diagonal.
The rational component contributes the odd number \(|p-\lambda q|\)
on one diagonal, necessarily the unique odd-dimensional one, hence
at \(v(K(s))\) by [the surviving diagonal](V_SLOPE.md#the-parity-of-the-surviving-diagonal).
The relative diagonal between a vertical special and the rational
component is constant on each of the two intervals cut out by
\(\infty,\lambda\). It changes by one with a universal sign. Indeed
for the test \(x\), special \(h\) and rational curve \(r\), the two
values of \(\delta(x,r)-\delta(x,h)\) in the cited convention are
\(\delta(h,r)\) and \(-\delta(r,h)=\delta(h,r)-1\), according to
cyclic order. These comparisons do not involve the orientations of
the filled knot. The two values interchange in the same way for
every special. Sum the special contributions divided by \(q\)
relative to the rational diagonal on \(s<\lambda\) to define \(A_T\).

Here is a calibration of the sign that avoids any choice between
dual grading conventions. Use the zero-framed double tangle of
the figure-eight knot. Its slope is zero and it has a nonempty
special part by [Zibrowius, Theorem 1.7 and Corollary 1.13](https://arxiv.org/pdf/2212.08501#page=5).
Indeed the knot is amphicheiral, so \(\tau=0\), and its determinant
five forces knot Floer rank at least five. Its two parallel copies
have linking number zero. The meridional caps close the strip to
an unknot, and the zero test is preferred since its two boundary
curves bound an annulus with zero framing, hence have determinant
zero. Both \(v(K(\pm1/2))\) vanish by (2).

The \(+1/2\) test has a positive band crossing. A quarter turn
takes the negative two-crossing braid to this slope by
\(s\mapsto-1/s\), and the band orientation reverses one strand
from the parallel braid orientation. Similarly \(-1/2\) has a
negative crossing. Write \(D_+,D_-\) for these tests and \(D_L\)
for the band-oriented straight link in \(M-A_{\rm total}\).
Its rank is \(2B+2\), the sum of either knot rank and one.
Both crossing-change maps against the unknot therefore vanish in
the [graded skein sequences](FILLING_TRIANGLES.md#two-orientations-of-the-straight-link).
They give \(D_L=D_++Z^{-1}=Z^{-1}D_-+1\). Hence
\(D_--1=Z(D_+-1)\), and the nonzero special contribution shifts
by \(-1\) on passing from the lower interval to the upper.
Universality proves (3).

## Absolute bigradings at every full twist

Mirror if necessary so that \(\lambda>0\). Let \(E_j=K(1/(2j))\),
\(F_j=K(-1/(2j))\) for \(j>0\), with \(E_0=F_0=U\). Write
\(H(X)=\sum_{M,A}\dim\widehat{HFK}_{M,A}(X)t^A Z^{M-A}\) and
use total Alexander grading for \(L\) in the band orientation.
Put \(N=B+\lambda\). Then for \(j>0\)
\[
 \begin{aligned}
 H(L)&=H(E_1)+Z^{-1},\\
 H(E_j)&=jH(E_1)+(j-1)Z^{-1},\\
 H(F_j)&=jZ H(E_1)+(j+1).
 \end{aligned}                                                    \tag{4}
\]
In particular the absolute difference at the first two neighbors
is entirely accounted for by a diagonal shift and two central
generators. Formula (3) recovers \(A_T=(ZD_{1/2}+1)/2-\lambda\).

Indeed the ranks are \(2jN-1,2jN+1\) and \(2N\) for the link.
At the first positive crossing the map to \(U\) vanishes, and
at the first negative crossing the map from \(U\) is injective.
Thus \(H(L)=H(E_1)+Z^{-1}\) and \(H(F_1)=ZH(L)+1\). At every
subsequent crossing the absolute difference of successive ranks
equals the resolution rank, so the positive-to-negative map is
surjective on the positive side and injective on the negative side.
The resolution is always the same oriented link, by cancellation
of the remaining twists on the resolved band. The exact sequences
give increments \(H(L)\) and \(ZH(L)\), respectively. This proves
(4) with no new grading choices.

The map criterion and the absolute formulas are necessary conditions.
The [simultaneous examples and algebraic construction](FILLING_MAP_COMPATIBILITY.md)
show why they allow nonzero slope. For a genuine preferred quotient
with positive Watson rank and zero integer Watson Euler polynomial,
forcing rank two in (1) at \(n=0\) remains open.
