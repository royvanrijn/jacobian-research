# The Conway polynomial of every closure at the first two ranks

Let \(T\) be a preferred strong inversion quotient with positive
Watson rank \(R\) and vanishing integer Watson Euler polynomial.
Use the conventions of the [Floer filling formula](FILLING_TRIANGLES.md).
Suppose \(R\le20\). Then **replacing \(T\) by two straight strands
preserves the one-variable Conway polynomial in every oriented
closure**, with the orientation on the complement fixed. In particular
the nontrivial full twist knots from the
[band construction](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample)
would have both Jones and Alexander polynomials equal to 1.

The proof applies whenever \(N=16\) and both components of the straight
link \(L\) are unknots. These hypotheses follow here from \(16\le N\le R\),
\(8\mid N\) and [the component argument](BRANCH_FLOER.md). We use the
[eight-square analysis](HFL_SQUARES.md), in particular the vanishing
of the Conway polynomial of \(L\) for both relative orientations.

## The two one-crossing knots

Let \(K_+,K_-\) be the knots given by a positive and a negative
crossing on parallel strands. They have the same normalized
Alexander polynomial \(\Delta\), since their Conway polynomials
differ by \(z\) times that of \(L\). Write
\[
  T_i(t)=t^i+t^{-i}+t^{i+1}+t^{-(i+1)},\qquad f(i)=(-1)^i(2i+1),
  \qquad i\ge0.
\]
Use the unsigned Alexander dimension polynomial
\(H_K(t)=\sum_j \dim_{\mathbb F_2}\widehat{HFK}(K,j)t^j\).

Both knots have \(a_2=0\) and determinant one. They have knot Floer
ranks 15 or 17 and a band surgery to the unknot. Thus for **each**,
by the counting proof of [the band formula (3)](BAND_FLOER.md#the-alexander-polynomial-and-the-rank),
there are two multisets \(P,Q\) of size two with
\[
 \begin{split}
 \Delta(t)&=1+\sum_{p\in P} T_p(-t)-\sum_{q\in Q} T_q(-t),\\
 H_K(t)&=\epsilon+\sum_{p\in P}T_p(t)+\sum_{q\in Q}T_q(t),\\
 \sum_{p\in P} f(p)&=\sum_{q\in Q} f(q).
 \end{split}                                                     \tag{1}
\]
Here \(\epsilon=1\) at rank 17 and \(-1\) at rank 15. In the first
line the signed central correction is always \(+1\).

Suppose \(\Delta\ne1\). Then \(P,Q\) are disjoint, since removing
one common element would leave equal single \(f\)-values and \(f\)
is injective. The polynomials \(T_i\) are linearly independent by
their strictly increasing highest exponents. Thus the signed
multiplicities in the first line recover both multisets. They must
be the same for the two knots.

## The unsigned sum

Use the parallel orientation and set \(s=A_1+A_2\). By
[the exact sequence (2)](FILLING_TRIANGLES.md#two-orientations-of-the-straight-link)
the dimension polynomial of the link in \(s\) is \(H_{K_+}+H_{K_-}\).
The sum of the two \(\epsilon\)'s is two if \(\lambda=0\) and zero
otherwise. This is exactly the contribution of the exceptional pair
when present. Subtracting gives the eight squares alone, with sum
\[
                  2\sum_{i\in P\sqcup Q}T_i(t).                  \tag{2}
\]
A pair of opposite square centers with \(c=|x+y|\) contributes
\[
     (t^c+t^{-c})(2+t+t^{-1})
        =\begin{cases}
           T_c+T_{c-1}&c>0,\\
           2T_0&c=0.
         \end{cases}
\]
Call the two indices on the right \(I_c\), counted with multiplicity.
They satisfy
\[
                       \sum_{i\in I_c} f(i)=2(-1)^c.              \tag{3}
\]

There are four opposite pairs of centers. In
[the nonzero two-variable case](HFL_SQUARES.md#eight-squares) their
absolute sums consist of two copies each of \((A+1)/2,(A-1)/2\).
In [the rectangle case](HFL_SQUARES.md#the-rectangle-when-the-alexander-polynomial-vanishes)
they can be \(a+b\) or \(|a-b|\). Each occupied center in the
rectangle has even multiplicity by sign cancellation. Hence in either
case there are two possibilities.

* All four pairs have the same absolute sum \(c\). Comparing with
  (2) forces \(P\sqcup Q=I_c\sqcup I_c\). This allows at most two
  different indices. Disjoint multisets of size two on this support
  cannot have equal \(f\)-sums.
* Two pairs have sum of absolute value \(c\) and two have sum of
  absolute value \(e\), where \(c,e\) have opposite parity. In the
  rectangle this follows because \(2\min(a,b)\) is odd. Now
  \(P\sqcup Q=I_c\sqcup I_e\). Equation (3) makes the total
  \(f\)-sum zero. Hence the two sums in (1) would both vanish.
  This is impossible since \(f(i)\equiv1\bmod4\) for every \(i\).

Thus \(\Delta=1\). By the Conway substitution the knot Conway
polynomials are 1 as well.

## Arbitrary complements

Cut out the ball containing \(T\), leaving an oriented two-strand
tangle, possibly with closed components. Evaluate the difference of the
two Conway polynomials obtained by putting back \(T\) or the straight
tangle. The difference obeys the oriented skein relation at each
crossing outside the ball. Mark a starting point on each closed
component of the exterior and order its components, traversing each
arc from its incoming endpoint before traversing the circles. Switch
crossings as needed so each first passage is over. Each switch adds
or subtracts \(z\) times a smoothing with fewer exterior crossings,
to which induction applies.

The resulting descending exterior has the following elementary form.
Put the components at successively lower heights in order of traversal.
On each arc make height strictly decreasing except for short endpoint
collars, and on each circle use a short return at the starting point.
This realizes the specified crossings. Closed components lie below
both strands and can be pushed into a separate ball, so both evaluations
vanish if there are any. For arcs, collars can be put on the boundary
of the projection disk. Within the two disjoint height intervals the
descending arcs can be straightened relative to their ends by moving
the point on each horizontal slice to the corresponding point on a
chord. Hence only the endpoint matching matters, with a choice of
overpass when the chords cross.

For parallel strand orientations on \(T\) the two oriented matchings
give the straight link and a one-crossing knot, of either sign. For
opposite orientations they give the straight link in the other
relative orientation and the meridional unknot. Their Conway values
are exactly those obtained from the straight tangle, proving the
claim. This uses the one-variable invariant only. The argument does
not prove vanishing of the full two-variable polynomial of \(L\).

For the full twists the crossing change to an unknot gives unknotting
number at most one. Their Floer ranks are 31 or 33, so they are
nontrivial. Their Jones polynomial is 1 by the band construction.
The proof gives necessary conditions and no tangle realizing them.
