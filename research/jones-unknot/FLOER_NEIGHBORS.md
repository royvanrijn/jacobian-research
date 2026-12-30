# The two diagonals of the straight link

Let \(T\) satisfy the [preferred quotient hypotheses](WATSON_ENDPOINTS.md)
with positive Watson rank and zero integer Watson Euler polynomial.
Suppose \(N=16\) in the [Floer filling formula](FILLING_TRIANGLES.md)
and both components of the straight link \(L\) are unknots. These
conditions hold under the assumption of Watson rank 16 or 20 by the filling
formula and the [component test](BRANCH_FLOER.md). The resulting
full-twist dimensions give the contradiction in the
[nearly fibered obstruction](NEARLY_FIBERED.md).

Orient \(L\) for the band to the unknot. Write \(x,y\) for the
Alexander gradings, \(M\) for Maslov grading and \(d=M-x-y\).
All homology groups below have coefficients in \(\mathbb F_2\).

**The two-variable Alexander polynomial vanishes** and there are
integers \(D\) even and \(E\) odd for which
\[
 \sum \dim\widehat{HFL}_{M,x,y}(L)\,X^xY^y Z^d
  =(Z^D+Z^E)(X+2+X^{-1})(Y+2+Y^{-1})
          +{\bf1}_{\lambda=0}(1+Z^{-1}).                           \tag{1}
\]
The same shape holds if the other relative orientation is chosen,
with the diagonals defined using that orientation. We make no claim
of a direct sum decomposition of the link complex.

## First differentials in two directions

Use one \(w,z\) pair on each component of the link. At the coordinate
\(x\), let \(v_x,w_x\) be the operations on hat homology induced by
the coefficients of \(V_{z_x},U_{w_x}\), respectively, with all
other variable exponents zero. Define \(v_y,w_y\) similarly. Thus
\(v_x\) lowers \(x\) by one, \(w_x\) raises it by one, and both
preserve \(y,d\). In particular
\[
                         v_x w_x+w_x v_x=0.                       \tag{2}
\]
Indeed [Zemke, v3, equation (2), Lemmas 3.4 and 4.7](https://arxiv.org/pdf/1610.05207v3#page=13)
gives the variable weights, Maslov degrees and curvature.
With one basepoint pair per component the two terms in the curvature
on each component coincide and cancel. The linear coefficients
therefore commute with the constant differential. In the coefficient
of \(U_{w_x}V_{z_x}\), the two products in (2) sum to a null-homotopic
map for that differential. This argument takes place **before** any
component is forgotten.

Use [Ozsváth–Szabó, v2, Lemma 3.11 equation (7), Proposition 7.1 and
the proof of Proposition 8.2](https://arxiv.org/pdf/math/0512286v2#page=46)
for Alexander degrees, forgetting a component and exchanging the two
basepoint sets. On each row of fixed \(y\) we have the following
two matchings of graded dimensions.

* Forget \(x\), with first differential \(v_x\). Each cancellation
  lowers \(x\) by some \(j\ge1\) and \(M\) by one. The final group
  is zero if \(y\ne0\), and has one class each at \(M=0,-1\) if
  \(y=0\). This uses the [forgetful grading normalization](BRANCH_FLOER.md#how-many-alexander-coordinates-can-occur),
  since the retained component is unknotted and linking is zero.
* Exchange all \(w,z\) basepoints and again forget the first
  coordinate. Both Alexander coordinates have changed sign.
  In the original coordinates the first differential is \(w_x\),
  and cancellations raise \(x\) by \(j\ge1\) and lower \(M-2x\)
  by one, since \(y\) is fixed. The same final dimensions hold.

Equivalently each pair in either matching increases \(d\) by \(j-1\).
Here and below a matching records cancellations in successive pages
of the filtration spectral sequence. At each page split off pairs
of homogeneous basis vectors for its differential and retain the
remaining dimensions. In particular the numbers of unit pairs
between specified degrees are the ranks of the corresponding blocks
of the first differential. The bases for the two matchings can
differ. Interchanging \(x,y\) gives the assertions for columns.

We also need the first differential for the sum filtration in the
band orientation. We claim
\[
                 \dim H_*(\widehat{HFL}(L),v_x+v_y)=2.             \tag{3}
\]
Indeed the straight and meridional rational tangles are related by
an orientation-preserving replacement, using the
[band to the unknot](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample).
Place a marking on each component outside the replacement ball.
Use [Eftekhary, v1, Definition 1.1, p. 2, Theorem 2.2 and §4 p. 10](https://arxiv.org/pdf/2203.09319v1#page=6)
with the **unprimed** specialization \(w=0\), weighting disks by
\(u^{\sum n_z}\). The two-marked unknot group is free of rank two
over \(\mathbb F_2[u]\). The maps in Theorem 2.2 compose in each
order to multiplication by \(u\). Thus the link group has free
rank two by localization and its torsion is killed by \(u\).

The first differential after reducing modulo \(u\) is \(v_x+v_y\).
For clarity, on a cycle modulo \(u\), lift it, apply the differential,
divide by \(u\) and reduce modulo \(u\). The induced map on homology
is independent of the lift and natural under chain isomorphism.
In the [elementary divisor basis](BAND_FLOER.md#the-two-first-differentials)
a pair with differential 1 disappears at reduction homology and
a pair with differential \(u\) cancels by this first map. These
are all the possible nonzero elementary divisors. Only the two
free generators remain, proving (3).

## Excluding a nonzero polynomial

Use the [eight squares and their signs](HFL_SQUARES.md#eight-squares)
and the [absolute grading of the exceptional pair](BRANCH_FLOER.md#the-exceptional-pair-has-fixed-grading).
First consider a noncentral row with three consecutive positions,
of dimensions \(t,m,b\) from right to left, where \(m=t+b\).
Every middle class must pair with a different end class in either
matching, so every pair is a unit pair. At any fixed \(d\), denote
the dimensions by \(t_d,m_d,b_d\). Then \(m_d=t_d+b_d\).
On the right end, \(v_x\) injects into the middle and \(w_x\)
surjects from the middle onto that end. Their composition on the
end vanishes by (2), so \(m_d\ge2t_d\). Likewise \(m_d\ge2b_d\).
Consequently
\[
                               t_d=b_d.                            \tag{4}
\]

Suppose the two-variable polynomial is nonzero. The
[remaining possibility (3)](HFL_SQUARES.md#eight-squares) has
\(\lambda=0\) and eight distinct centers
\[
        (\pm(k+1/2),\pm1/2),\qquad(\pm1/2,\pm(k+1/2)),\qquad k\ge1 .
\]
In each extreme column \(x=\pm(k+1)\) the dimensions \(1,2,1\)
give a common diagonal for its two squares by (4). By conjugation
all four squares of the first type have a common diagonal \(e\).

Consider the row \(y=0\). Its positions \(x=\pm k,\pm(k+1)\) each
have dimension two at \(d=e\), and the origin has one class at
each of \(d=0,-1\). Each matching has four pairs. Among the eight
classes away from the origin, any internal pair has length one
since the diagonal is fixed. On each side of the origin the sum
of the ranks of the two opposite unit maps on that segment is
at most two by (2) at the outer end. Thus of the eight pairs
in the two matchings combined, at most four avoid the origin.
Both matchings must use both classes at the origin.

The two survivors in the \(v_x\) matching are therefore away from
the origin and have Maslov gradings \(0,-1\). Since \(M=e+x\),
the two positions are consecutive and on the same side. It follows
that \(e=k\) or \(e=-k-1\). In the first case no pair can enter
the origin from the positive side, since \(d\) cannot decrease.
A pair leaving the origin for \(x=-k,-k-1\) requires initial
\(d=1,0\), respectively. Thus the class at \(-1\) in the origin
cannot be used. In the second case no pair can leave the origin
and an incoming pair from \(x=k,k+1\) has final \(d=-2,-1\),
respectively. This misses the class at zero. Both cases are
impossible.

## Forcing the rectangle to be small

The [rectangle conclusion](HFL_SQUARES.md#the-rectangle-when-the-alexander-polynomial-vanishes)
now puts the centers at \((\pm a,\pm b)\), for positive half-odd-integers
\(a,b\). Each occupied position has even multiplicity by cancellation
of its signs. Conjugation gives equal multiplicities at opposite
positions. Four squares at each of just two opposite positions are
impossible. The extreme column would then have exactly two adjacent
vertices of dimension four each. The two opposite unit differentials
would both be isomorphisms, contrary to (2) for the column.

Thus there are two squares at each of the four positions, one at
an even and one at an odd diagonal by their signs. Fix a parity.
Write \(p\) for its diagonal at \((a,b),(-a,-b)\) and \(q\)
for its diagonal at \((a,-b),(-a,b)\). We claim
\[
                         |p-q|=2b-1=2a-1.                         \tag{5}
\]
Consider first the column \(x=a+1/2\). For \(b=1/2\), (4)
gives \(p=q\). Otherwise \(b\ge3/2\), and the column consists
of two groups at \(y=b\pm1/2\) and \(y=-b\pm1/2\).
Within each group there are two diagonals of opposite parity,
each with a single generator at each of the two positions.

In either matching, a given diagonal within the upper group is
either paired internally by a unit pair, or has **both** its
generators paired to the lower group. This follows since any
internal pair has to preserve \(d\). The same holds in the lower
group. For the \(v_y\) matching let \(P,Q\) be the multisets of
upper and lower diagonals, respectively, used across the two
groups. Comparing the Maslov gradings of these pairs gives
\[
   t^{x-b-1/2}(1+t)\sum_{j\in Q}t^j
        =t^{-1}t^{x+b-1/2}(1+t)\sum_{i\in P}t^i.
\]
Thus \(Q=P+(2b-1)\) as multisets. In particular corresponding
diagonals have equal parity. For the \(w_y\) matching the analogous
shift from upper to lower is \(-(2b-1)\), using \(M-2y\).

On any diagonal within the upper group the unit maps in opposite
directions cannot both be nonzero by (2) at the outer end and
one-dimensionality. Thus at least one of the two matchings uses
that diagonal across the groups. There is only one lower diagonal
of the given parity. This proves \(|p-q|=2b-1\), and the extreme
row gives the other equality in (5).

Suppose now \(a=b>1/2\). The preceding argument for \(x=a+1/2\)
also holds at \(x=a-1/2\), since that column has exactly the same
two groups and still does not meet the origin. It applies at
both negative columns and all four rows as well. If \(q-p=2a-1\),
the matching across the groups for the chosen parity at the
upper end of either positive column must be the \(v_y\) matching.
Thus the internal \(v_y\) map vanishes there. The same applies
to \(v_x\) at the right end of either positive row. Hence all
four generators of the chosen square at \((a,b)\) are isolated
for \(v_x+v_y\). Indeed no other square position is one step
away along either coordinate, and the other parity cannot be
used by a unit map.

If \(q-p=-(2a-1)\), use instead the lower group of either negative
column, and the left group of either negative row. The shift from
upper to lower in these columns is \(p-q=2a-1\), and similarly
from right to left. The square at \((-a,-b)\) is now isolated.
Either case contradicts (3).

This proves \(a=b=1/2\). Equation (5) fixes a single diagonal
for each parity throughout the four positions, giving (1).
The argument after (3) used only the two coordinate filtrations
until the exclusion of the larger rectangle. Reversing one
component reflects one Alexander coordinate and preserves the
ungraded multiplicities, so the small rectangle holds in either
orientation. Apply (4) and the [square decomposition](HFL_SQUARES.md)
in that orientation to get the same conclusion on diagonals.
For the exceptional pair, its absolute degrees also agree across
orientations as explained below.

## Orientation and knot gradings

More precisely, swapping \(w_y,z_y\) alone leaves the hat differential
unchanged and sends the relative coordinates to
\((x,-y,M-2y)\) by the same disk formulas. There is no Alexander
translation, since conjugation centers the finite support at zero
on both sides. On the row \(y=0\) the differential forgetting \(x\)
is unchanged as well. Indeed all its terms avoid both basepoints
on the retained component. Its homology in both orientations has
Maslov degrees \(0,-1\). Thus the constant in the Maslov change
is zero. This proves that (1) holds with the **same** \(D,E\)
in both orientations.

Let \(K_\pm,P_\pm\) be the one-crossing and full-twist knots of
the [two skein triangles](FILLING_TRIANGLES.md#two-orientations-of-the-straight-link).
Define \(F_K(t,Z)=\sum\dim\widehat{HFK}_{M,A}(K)t^A Z^{M-A}\).
In recording \(F_{K_-},F_{P_-}\) below shift the diagonal by
\(-1\), i.e. multiply those two polynomials by \(Z^{-1}\).
Write
\[
  W=Z^D+Z^E,\qquad T_i=t^i+t^{-i}+t^{i+1}+t^{-(i+1)}.
\]

* The one-crossing knots have **genera one and two**, in some
  order. The genus-one polynomial is \(2W T_0\) plus a single
  signed central term. The genus-two polynomial is
  \(W(T_0+T_1)\) plus a single signed central term.
* Both full-twist knots have **genus two**. Each polynomial is
  \(W(3T_0+T_1)\) plus a single signed central term.

The central terms have the following rules.

* For \(\lambda=0\) the positive-crossing members have \(+1\)
  and the negative-crossing members \(+Z^{-1}\) in these shifted
  conventions.
* Otherwise, in either pair the knot of smaller rank subtracts
  \(Z^c\) and the other adds \(Z^c\), with \(c\in\{D,E\}\).
  For the full twists, \(c=-1\) if \(P_+\) is smaller and
  \(c=0\) if \(P_-\) is smaller. For the one-crossing knots,
  \(c\) has odd parity if \(K_+\) is smaller and even parity
  if \(K_-\) is smaller.

Indeed the parallel triangle gives
\[
 F_{K_+}+Z^{-1} F_{K_-}
     =W(3T_0+T_1)+{\bf1}_{\lambda=0}(1+Z^{-1}).
\]
Here \(3T_0+T_1=(t+2+t^{-1})^2\). The Alexander support lies
in \([-2,2]\). Each knot has determinant one and \(a_2=0\)
by the [neighboring knot argument](BAND_FLOER.md#the-two-neighboring-knots).
Its Alexander polynomial therefore equals 1. Indeed, writing it as
\(1+b_1(t+t^{-1}-2)+b_2(t^2+t^{-2}-2)\), evaluation at \(-1\)
forces \(b_1=0\), then \(a_2=0\) forces \(b_2=0\).
Thus the two classes with \(A=2\) must belong to a single knot.
Both knots are nontrivial, so the genus assertion follows by
[genus detection](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials).

In the [band decomposition](BAND_FLOER.md#the-alexander-polynomial-and-the-rank)
each knot has two \(T_i\)'s per diagonal parity and a single
central correction of sign positive at rank 17 and negative at
rank 15. Only \(T_0,T_1\) can occur, and both contribute one
class at \(A=1\). Thus every \(T_i\) is at \(D\) or \(E\) in
the shifted conventions, with two on each. The two classes at
\(A=2\) occur one on each level. This gives both asserted
polynomials except for their central terms. When \(\lambda=0\)
the terms must account for the two extras, with parity determined
by the band decomposition. Otherwise they must cancel at one level,
which is necessarily present in the smaller group before subtraction.
The negative correction is at an odd diagonal before shifting.

For the full twists, the band-oriented triangles identify the
noncentral gradings with the sum grading of (1). When \(\lambda=0\)
the two [zero-map formulas](BRANCH_FLOER.md#the-exceptional-pair-has-fixed-grading)
give the central corrections. Otherwise the smaller group has
rank \(h-1\), for \(h=\dim\widehat{HFL}(L)=32\), and the larger
has rank \(h+1\). For \(P_+\) the smaller-rank case removes the
unknot contribution in link Maslov degree \(-1\), and the
larger-rank case restores a class in knot Maslov degree 0. For
\(P_-\) the smaller-rank case removes the unknot contribution
in link Maslov degree 0, and the larger-rank case restores a
class in shifted degree \(-1\). These follow by exactness with the
unknot supported only at \(M=A=0\). This proves the claim.

Finally, at Watson rank **16** there must be exactly two distinct
diagonals of elementary starts, of multiplicities **four and four**
and separated by \(|D-E|\). Indeed in either one-crossing knot,
the odd Alexander part consists of four classes at each of the
two levels and nothing else. Mirroring negates diagonals and
preserves the counts. The [graded cancellation bound](BAND_FLOER.md#cancellations-by-diagonal)
says that this parity loses no classes at rank sixteen and has
one initial class per elementary start on its diagonal, up to
overall grading conventions.

## Surfaces in the link exterior

For a cohomology class taking values \(a,b\) on the two meridians,
the Thurston norm of its dual is \(|a|+|b|\). Indeed the convex
hull of the Alexander support in (1) is \([-1,1]^2\), so the maximum
absolute pairing is \(|a|+|b|\). Use
[Ozsváth–Szabó, Theorem 1.1](https://arxiv.org/pdf/math/0601618#page=3)
and nonsplitting to obtain the assertion.

In particular each unknot bounds a genus-one surface disjoint from
the other component. Take a minimizing oriented surface for a
coordinate class. By linking number zero its total boundary is a
primitive longitude on the corresponding torus and zero on the
other. Cap inessential curves and join opposite parallel boundary
pairs by annuli in collars of the tori, removing closed components.
These operations do not increase the norm. What remains is connected
with just one boundary curve and norm one, hence has genus one.
A collar extends the longitude to the component. This construction
is separate for the two components and does not claim that their
surfaces are disjoint from one another.

These are necessary conditions from the stated homology and
filtration arguments. No geometric realization or independent
verification is asserted.
