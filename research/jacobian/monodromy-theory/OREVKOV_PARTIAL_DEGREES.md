# From an Orevkov boundary to two partial degrees

**Theorem (common axis).** Assume the marked boundary and numerical
relations of [Adachi I, Definitions 2.10 and 5.17 and Proposition
6.1](sources/adachi-2612.00809v3.pdf), including the nonpositive
determinant of the branch toward the dicritical. Take the target
coordinates of I, §2.2, and source coordinates in which \(P\) has
two points at infinity. Then, after a linear source change, the
two degrees in **one common variable** are
\[
           (\deg_x P,\deg_x Q)=m d_H d_2(d_D,d_R).             \tag{1}
\]
Under I, Theorem 8.1(c) and Proposition 8.2 the other partial
degrees are \(m(n+d_H)d_2(d_D,d_R)\). This result concerns
complex plane Orevkov maps. Both the marked boundary and the
availability of the indicated coordinates enter the application.

## The dicritical side of the line

Compare I, Proposition 8.3, the proof of Corollary 8.4 and
Lemmas 8.5–8.6. We need the multiplicity at one of the two points,
in addition to their separation. Write \(V\) for the distinguished
lift of \(L_2\), \(B\) for the dicritical, \(H\) for the tail,
and \(\Lambda\) for the chain between \(V\) and \(B\). On the
marked smooth model the branch \(A=\Lambda+B+H\) off \(V\) has
determinant \((d_\Lambda-d_H\tilde d_2)/(n+d_H)\le0\) in the
negative intersection convention of I, Proposition 6.1(d).

Resolve the identification with the source plane in the chosen
coordinates by a common smooth model \(Y\) obtained by boundary
point blow-ups on both sides. See the [surface facts](OREVKOV_BOUNDARY_REDUCTION.md#surface-facts).
Denote the morphism to the plane by \(\sigma\) and the strict
transform of the line at infinity by \(\ell\). The total transform
of \(A\) contains \(\ell\) in its support. Otherwise all its
components would be exceptional for \(\sigma\), with negative
definite intersection matrix. Pullback preserves intersections,
contradicting the determinant sign on \(A\). Neither \(B\) nor a
curve over a point of the affine target can be \(\ell\), since a
nonconstant polynomial has a pole there.

At the point \(p\) of the branch on \(L_2\), the two target
coordinates are units times \(\xi^{-d_D d_2},\xi^{-d_R d_2}\),
where \(\xi\) cuts out \(L_2\). Indeed the distinguished first
orders are the two twig determinants, and the second modification
multiplies them by \(d_2\), as in the
[target charts](OREVKOV_BOUNDARY_REDUCTION.md#coordinates-on-the-target),
with the coordinates exchanged if necessary. The strict target
branch is transverse there with just one place at infinity.
Consequently on \(B\) the two functions have degrees
\(m d_D d_2,m d_R d_2\) by restriction. Every curve of
\(\Lambda\) is over \(p\), and \(H\) maps to a finite point.

For either function a general fiber thus meets the total transform
of \(A\) only along \(B\). The intersections are transverse at
distinct smooth points, numbering the respective restriction degree.
Indeed the pullbacks have pure poles over \(p\), and the finitely
many extra centers at finite values and the critical values on \(B\)
are avoided. This also shows that the strict transform of the
general fiber misses \(\ell\). All boundary components outside
the total transform of \(A\) are connected through \(V\), since
\(A\) was an entire branch at \(V\). If \(B\) were connected to
\(V\) off \(\ell\), the general \(P\)-fiber could meet infinity
in the plane at only one point. Every connected exceptional tree
maps to a point. Hence \(\ell\) is on the path from \(V\) to \(B\),
and the component tree on the \(B\) side maps to a point \(s\)
different from the image of \(V\). Distinct trees off \(\ell\)
map to distinct points by connectedness of the fibers of \(\sigma\).

On that side, the coefficient of \(B\) in the total pullback of
the line is \(d_H\). Here is a direct computation that also permits
extra boundary blow-ups. Let \(M\) be the negative intersection
matrix of the whole tree on this side and \(o\) its vertex touching
\(\ell\). Its determinant is one since the tree consists of all
exceptional curves over \(s\), obtained by successive point blow-ups.
In the basis of total transforms of the exceptional curves at
creation the negative matrix is the identity. Intersecting the
pullback of the line with the tree gives the system \(M z=e_o\)
for its coefficients. The \(B,o\) entry of \(M^{-1}\) is the
product of the determinants of the components left after deleting
the whole path from \(o\) to \(B\), including both ends. In the
cofactor expansion the unique path is forced, its off-diagonal
minus signs cancel the permutation sign, and the other blocks
contribute their determinants. This works also for \(o=B\).
The tail contributes \(d_H\) and the extra twigs contribute one.
Indeed a blow-up on an off-path subtree or on its attachment edge
preserves the determinant by elimination of the new diagonal one.
A blow-up adding a new twig to the path starts with determinant one,
and a subdivision of the path adds no factor.

By the projection formula the plane fiber intersections with the
line at \(s\) are therefore \(m d_H d_D d_2,m d_H d_R d_2\).
They are the multiplicities of the corresponding linear factor
in the highest homogeneous forms. These forms have the same two
linear factors with proportional exponent pairs. In fact their
Jacobian is zero by the highest degree equation, so their powers
are proportional by contracting the differential equation with
the Euler field. Both degrees exceed one here.

## Why these are partial degrees

Take linear coordinates making \(s=[0:1:0]\) and the other point
\([1:0:0]\). For each polynomial the top form is a single mixed
monomial \(c x^i y^j\), with \(i\) the multiplicity at \(s\).
The [positive-weight classification for Keller pairs](../../dixmier/dixmier-formal-lifting/WEIGHTED_PLANE_HAMILTONIAN_SLICES.md#positive-weights-and-compatibility-of-exposed-edges)
forces the entire support into \([0,i]\times[0,j]\). Indeed if
a term had larger \(x\)-exponent, increase the weight of \(x\)
from one until the first tie with the top monomial. The initial
form at the tie has at least two terms and minimum \(x\)-exponent
\(i>0\). But at primitive weights \(r>s'>0\) every permitted
nonmonomial is of type \(y^\alpha(x-\lambda y^r)^\beta\) with
\(s'=1\), which has minimum \(x\)-exponent zero. Interchanging
the roles proves the other bound. This proves (1), and subtraction
from the total degrees gives the stated complementary pair.

## A filter beyond the total degree cutoff

**Corollary (partial-degree test).** With these hypotheses and
the existence of the two-point coordinates,
\[
                 m d_H d_2\max(d_D,d_R)\ge24.
\]
At equality the larger member must have degree at least 84 in
the other variable in its leading coefficient, so under the
degree formula \(m(n+d_H)d_2\max(d_D,d_R)\ge84\).
Apply the [common partial-degree theorem](../planar-degree-frontier/PLANAR_PARTIAL_DEGREE_TWENTY_THREE.md)
in the coordinates just obtained. Invertibility would contradict
the definition of an Orevkov map. The leading coefficient has
degree exactly the complementary exponent by the monomial corner.

For the surviving row at twenty sheets this gives common partial
degrees \(21,14\), despite the total degrees \(126,84\). At
thirty-six the same partial degrees, up to order, occur for two
rows with total degrees \(147,98\). The [integer table](OREVKOV_SMALL_BOUNDARY_DATA.md#the-partial-degree-filter)
checks the exact overlap. Knowing only a total-degree pair would
not justify either application.
