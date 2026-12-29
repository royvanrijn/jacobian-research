# Two unknot components through Watson rank twenty

Let \(T\) be a preferred strong inversion quotient with positive Watson
rank \(R\) over \(\mathbb F_2\) and vanishing integer Watson Euler
polynomial. Write \(L\) for the straight closure, using the band
orientation. Throughout use hat Floer homology over \(\mathbb F_2\)
and integral Maslov grading \(M\).

**Both components of \(L\) are unknots if \(R\le20\).** More generally
a nontrivial component with \(a_2=0\) and reduced mod-two Khovanov
rank at most nine requires the Floer parameter \(N\ge24\) in
[the filling formula](FILLING_TRIANGLES.md). In particular this
condition on the component forces \(R\ge24\).

There are too few different Alexander coordinates for the sparse
component polynomials. In the one remaining case the component has
exactly one class at Alexander zero. Its Maslov grading is incompatible
with the central pair of the link.

## The exceptional pair has fixed grading

Use the [square decomposition](HFL_SQUARES.md). With \(x,y\) the
Alexander coordinates of the two components, put \(s=x+y\) and
\(d=M-s\). Each unit square has all four classes at a single \(d\).
When \(\lambda=0\) there is also a pair at \((x,y)=(0,0)\), in two
consecutive Maslov degrees. We claim that **these are \(0,-1\)**,
at every rank. In particular these are the two levels of odd total
dimension in \(d\).

Indeed the two knots \(P_+,P_-\) of the
[band-oriented skein triangles](FILLING_TRIANGLES.md#two-orientations-of-the-straight-link)
are each taken to the unknot by a single crossing change. Each of
their knot Floer groups has precisely one \(M-A\) level of odd
dimension. By [Alishahi–Eftekhary, §4, Proposition 4.1](https://arxiv.org/pdf/1810.05125)
the one-variable torsion after setting the other variable to zero
is killed by the remaining variable. In the
[reduced complex](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials)
this one-variable differential has constant coefficient zero and
linear coefficient \(v_1\) (or \(w_1\) on exchanging the variables).
As in the [elementary divisor argument](BAND_FLOER.md#the-two-first-differentials),
the linear coefficient has homology rank one. Since it preserves
\(M-A\), all but one level have even dimension.

For \(\lambda=0\) each full twist knot has rank \(2N+1\), one less
than the rank of the link. Hence both maps \(f\) in those triangles
vanish. By [Ozsváth–Szabó, skein Theorem 1.1](https://arxiv.org/pdf/0707.1165#page=2)
we have the following equalities of dimensions for every \(m,s\),
writing \(H_{m,s}\) as in the triangles.
\[
 \begin{split}
 \dim H_{m,s}(L)
   &=\dim H_{m,s}(P_+) + {\bf1}_{(m,s)=(-1,0)}\\
   &=\dim H_{m+1,s}(P_-) + {\bf1}_{(m,s)=(0,0)} .
 \end{split}
\]
The two odd levels of \(L\) must therefore include \(-1\) by the
first line and \(0\) by the second. This proves the claim without
choosing an absolute grading on an individual tangle curve.

## How many Alexander coordinates can occur

Write \(K\) for the component with coordinate \(x\). Let \(C\)
be the set of distinct **positive** first coordinates of square centers.
By the [square count and symmetry](HFL_SQUARES.md) there are \(N/2\)
squares, in centrally symmetric positions, with half-odd-integral
coordinates. At each fixed first coordinate there are equally many
of both Euler signs. Thus
\[
                        4|C|\ \le\ N/2.                           \tag{1}
\]
In particular for \(N=16\) there are at most two positive columns
of centers, regardless of \(\lambda\).

Forgetting the other component gives a spectral sequence from the link
group to
\[
                 \widehat{HFK}(K)\otimes
                  (\mathbb F_{2,0}\oplus\mathbb F_{2,-1}),
\]
where the subscripts on the two field copies indicate Maslov degree.
It preserves the coordinate \(x\), equal to \(A_K\) at the target.
Use [Ozsváth–Szabó, *Holomorphic disks, link invariants and the
multi-variable Alexander polynomial*, v2, §1, §3.7 Lemma 3.13 and
§7.2 Proposition 7.1](https://arxiv.org/pdf/math/0512286v2).
The filling changes the Chern class evaluation by the algebraic
intersection number with the forgotten component, zero since the
linking number vanishes. The meridian correction in the Alexander
normalization for the retained component is unchanged. The two
Maslov shifts are those of Proposition 7.1, with the top class of
total homology in degree zero on both sides.

Consequently every positive Alexander grading of \(K\) with nonzero
Floer homology belongs to
\[
                       \bigcup_{c\in C}\{c-1/2,c+1/2\}.           \tag{2}
\]
If \(1/2\notin C\), then the only possible link classes with \(x=0\)
are the exceptional pair. Since knot Floer homology is nonzero at
zero (the central Euler coefficient is odd), the pair must be present
and both classes survive. Thus
\[
 \lambda=0,\qquad
 \dim\widehat{HFK}(K,0)=1,\qquad M\big(\widehat{HFK}(K,0)\big)=0.    \tag{3}
\]
This coordinate test applies without a bound on \(R\).

## The sparse cases

Assume \(N=16\), \(K\) nontrivial, \(a_2(K)=0\), and its reduced
mod-two Khovanov rank at most nine. Use the
[component polynomial table](WATSON_ENDPOINTS.md#alexander-polynomials-at-small-rank)
and [mod-two Floer rank comparison](GRADED_WATSON.md#transport-of-parity-to-knot-floer-homology).
The Alexander polynomial cannot be 1 by the
[lower bound of eleven](LOW_RANK_FLOER.md#trivial-alexander-polynomial).
There are at most nine knot Floer classes. These conclusions use no
assumption about the Bar–Natan pairs in the graded splitting test.

* In the four-square row the positive support contains four distinct
  values \(a<b<g-1<g\). To cover them by (2) requires the consecutive
  pairs \(a,b\) and \(g-1,g\). But \(b-a=1\) and \(b^2-a^2=2g-1\)
  would give \(b=g\).
* In either three-square row the positive support contains
  \(a,g-1,g\), all at least three. Both positive columns are needed,
  and neither can be \(1/2\). Thus (3) holds. This excludes the row
  with central coefficient 3. In the remaining row the coefficient
  norm is seven. Excess over the absolute coefficients at a positive
  index costs at least four classes by Maslov parity and reflection.
  The center has no excess by (3), so the total rank is seven.

In that last case use the [seven-dimensional calculation](LOW_RANK_FLOER.md#a-seven-dimensional-sparse-polynomial).
In the choice of direction there, the vertical pairs are
\(-h\to-g,\ h\to0,\ g\to-a\), with \(h=g-1\).
The unique survivor has \(A=a\) and \(M=0\), since vertical homology
is the hat group of \(S^3\). Hence its level is \(X=-a\). The central
level is \(Z=X-(a+1)=-2a-1\). Transposing negates this Maslov grading
and keeps the survivor in degree zero. Neither value is zero,
contradicting (3).

This rules out such a component for \(N=16\), the least available
value. Since \(8\mid N\) and \(N\le R\), the asserted bound follows.
At \(R\le20\) the [rank-product and Conway bounds](WATSON_ENDPOINTS.md#the-component-knots)
give an unknot component and \(a_2=0\) and rank at most nine for
the other. Thus both are unknots. The [disk descent](WRAPPING_TWO.md)
then forces at least four transverse intersections on every
spanning disk of either component. This conclusion and the proof
above are independent of the rank-sixteen matrix computation.
