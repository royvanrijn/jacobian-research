# Special components under the rank-sixteen algebraic tests

**Scope.** The [nearly fibered obstruction](NEARLY_FIBERED.md)
excludes geometric realization of every case below, independently
of these matrix tests. The table records the limits of the
algebraic restrictions.

Suppose \(T\) is the preferred quotient of a strong inversion,
\(S_T=0\) and \(R_T=16\). Write \(2n_i\) for the special lengths.
Then **every special has length two or four, and one entire side
of the parity balance consists of four length-two specials**.
Both components of the straight link are [unknots](BRANCH_FLOER.md).
If all special lengths are divisible by four,
[balance](ZERO_WATSON_EULER.md#a-knot-filling-restricts-cancellations)
forces \(8\mid R_T\), so the first rank still open under that extra
assumption is **24**. The argument here imposes no such conjecture.

Here are the pairs left by these tests, by homological parity,
up to exchanging the sides. The parts are **half-lengths**.
Let \(b\) be the positive distance between the two diagonals of
elementary starts. On each diagonal the multiset of starting Jones
degrees must be \(\{0,1,k,k+1\}\) after a common translation.
No existence assertion is made for any entry.

| First side | Second side | \(b\) | \(k\) |
| --- | --- | --- | --- |
| \(2+2\) | \(1+1+1+1\) | 1 | 2 |
| \(2+1+1\) | \(1+1+1+1\) | 1 | 2 |
| \(1+1+1+1\) | \(1+1+1+1\) | positive odd | \(1\) or \(b+1\) |

For \(b=1,k=2\), the dimensions of \(Y_2\), the
[ordinary complex](MIXED_SPECIALS.md) must have one of five forms
for each row of this table, with a free grading parameter in the
standard form. Both neighboring knots require at least two proper
rational replacements to unknot. In the all-short case there is
also a [spectral sequence test and formal model](ALL_SHORT.md)
for every \(b,k\) shown.

By [balance](ZERO_WATSON_EULER.md#a-knot-filling-restricts-cancellations)
the \(n_i\) on each homological parity sum to four. A side consisting
of \(4\) leaves only \(2+2\) on the other side. Indeed two components
are impossible and the [half-rank restriction](WATSON_ENDPOINTS.md#when-one-special-supplies-half-the-rank)
excludes \(3+1\) and any side with at least two ones.

We first exclude \((4,2,2)\) and \((2,2,2,2)\).
For the latter we compare two specializations of the curved
differential through degree two in \(G\). A length-four special
gives a leading term at degree two, just as a length-two special
does at degree one. The [mixed cases](#mixed-lengths) use only the first order of this
comparison and the Floer diagonal bound.

## The component test at rank seven

Use the [endpoint coordinates](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space)
over \(\mathbb F_2\), with straight generators \(L_i,R_i,U\),
\(R_i-L_i=(2n_i+1,2n_i)\) in \((u,j)\), and \(U\) at \((0,0)\)
before translation. Write \(\ell=u-2j\), \(\delta=j-u\).
In particular \(R_i-L_i=1-2n_i\) in \(\ell\).
By the [component bounds](WATSON_ENDPOINTS.md#what-changes-at-small-rank)
one component is unknotted and the other, say \(K\), has reduced
rank
\[
           \rho=1+2N-2c\in\{1,7,9\}, \qquad c=\operatorname{rank} C,
\]
where \(N\) counts specials and \(C\) is the scalar part of the curved
differential at the straight vertex. Its nonzero entries change
\(\ell\) by 1. Its homology in \(\ell\) is the reduced Khovanov
homology of \(K\), with the normalization of
[graded splitting](GRADED_WATSON.md#splitting-with-the-variable-retained).

For \(\rho=7\), the [low-rank Floer result](LOW_RANK_FLOER.md#a-seven-dimensional-sparse-polynomial)
and [Nahm grading comparison](GRADED_WATSON.md#transport-of-parity-to-knot-floer-homology)
give the following entire distribution. For odd \(a\ge3\),
\(g=(a^2+1)/2\) and some \(\epsilon=\pm1\), the levels are
\[
        D,\qquad X=D+\epsilon(g+a-1),\qquad Z=D+\epsilon(g-2).
\]
The numbers of classes of even and odd \(u\) are respectively
\((2,2),(2,0),(0,1)\) at \(D,X,Z\). Indeed rank equality transports
relative \(M-A\) and Alexander parity from the mirror, hence
Maslov parity to \(u\bmod2\) up to a common flip. The flip is fixed
by Euler characteristic 1 on each side. The signs in
\(\Delta=1+E_a+E_{g-1}-E_g\), where \(E_i=t^i+t^{-i}-2\), give
the stated multiplicities at \(|A|=g,g-1\), at \(|A|=a\), and at
zero. Parity of \(\ell\) equals parity of \(u\).

The reduced Bar–Natan pairs and the single free generator satisfy
\[
 \begin{split}
 \Delta \ell&=1-2r,\quad \Delta\delta=r-1
              &&\text{for a pair of order }r\ge1,\\
 \ell&=-2\delta &&\text{on the free generator},\\
 j&=-\ell-\delta &&\text{everywhere}.
 \end{split}                                                     \tag{1}
\]
Here the free generator has \(u=0\). Thus the possible absolute
\(\ell\) gaps of pairs are
\[
                  1,\quad 2g-3,\quad 2a+3,\quad 2g+2a-1.         \tag{2}
\]
Finally the lists of \(j\)-values at even and odd **homological**
degrees have equal sums and equal sums of squares.
Indeed \(V'_K(1)=V''_K(1)=0\), since \(a_2(K)=0\) by
[the component Conway calculation](WATSON_ENDPOINTS.md#the-component-knots).
For the second derivative, differentiate
\(t^{-1}V_+-tV_-=(t^{1/2}-t^{-1/2})V_0\) twice at a knot crossing.
The knot first derivatives vanish and the smoothing has derivative
\(-3\operatorname{lk}\) by the
[skein calculation](STRONG_INVERSION_JONES.md#the-lift-and-the-normalization).
This gives \(V''_+-V''_-=-6\operatorname{lk}\), while the Conway
skein relation gives \(a_{2,+}-a_{2,-}=\operatorname{lk}\).
Changing crossings to the unknot proves the identity.
Use the Euler formula for the Jones polynomial, allowing inversion
of \(t\), to get both moment tests.

## Three special components

For \((4,2,2)\) the [forced shifts](WATSON_ENDPOINTS.md#when-one-special-supplies-half-the-rank)
give, up to translation and reversal, the pairs of ends
\[
        (0,0),(9,8)\qquad (3,0),(8,4)\qquad (-1,4),(4,8).
\]
Their \(\ell\) multiset is \(0,0,3,-7,-9,-12\). No two are
adjacent. Thus a disjoint matching of \(C\) can have size at most
one, since only \(U\) remains. The possible component ranks force
\(c=0,\rho=7\). Reversal negates both gradings and reverses the
pairs in (1), preserving the tests.

At least two of the three Bar–Natan pairs avoid \(U\).
For \(a\ge5\), the gaps \(2g-3,2g+2a-1\) exceed fifteen and the
gap \(2a+3\) requires \(Z\), available only once. Hence \(a=3,g=5\).
The available endpoint pairs now have gaps \(7,9,15\), using
\(0,-7\), \(0,-9\), \(3,-12\) respectively. The first two would
both use \(Z\), so \(U\) is matched.

Let \(w\) be the translated \(\ell\) of \(U\).
By the [two possible positions of \(U\)](WATSON_ENDPOINTS.md#when-one-special-supplies-half-the-rank)
it is odd and positive or even and at most \(-10\). By (2) it is
one of the six endpoint values plus or minus \(1,7,9,15\).
Subtract \(w\) to restore absolute \(\ell\). The checker assigns
these seven values to the three levels by parity, injects the three
odd entries into the four even ones as mates and imposes (1).
The free entry fixes \(D\). After equality of first moments, the
remaining pairs of \(w\) and the difference of second moments are
\[
                     (-24,64),\ (-10,64),\ (1,48),\ (15,48).
\]
None passes the second moment test.

## A second comparison for length four

Suppose now that all \(n_i=2\). This comparison works for any
number of such specials in the zero Euler setting. In this section
write maps on **row vectors**, so products act from left to right.
Use the [curved differential](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential)
on the minimal complex \(Y\) before forming the cone \(K(Y)\).
Recall that its square is \(D_\circ\). In the
[straight specialization](GRADED_WATSON.md#splitting-with-the-variable-retained)
write
\[
             d_D=C+GV+G^2V^{(2)}+\cdots .
\]
Use a second additive functor sending both vertices to free
\(\mathbb F_2[G]\)-modules of rank one. Set both \(D\)'s to zero
and send \(s:\bullet\to\circ\) to 1 and \(s:\circ\to\bullet\)
to \(G\). This respects the relations and sends the central
\(D+s^2\) to \(G\). Raise the cap generator degrees in \(\ell\)
by one, so each \(s\) has degree one. The curvature vanishes.
In straight, cap order the resulting differential is
\[
 \begin{pmatrix}
 C+GW+G^2W^{(2)}+\cdots & a+Ga_3+\cdots\\
 G b+G^2 b_3+\cdots & C'+GN'+\cdots
 \end{pmatrix}.
\]
Thus \(a,b\) are the single-\(s\) matrices, \(a_3,b_3\) the
\(s^3\) matrices, \(W,N'\) the \(s^2\) matrices and \(H\)
below is the single-\(D\) matrix on the cap. A subscript 0
on a path coefficient will mean its ordinary part, increasing
\(u\) by one. Every other part decreases \(u\) by at least one.

### The two leading maps

The [short-special calculation](GEOMETRIC_SPLITTING.md#reading-the-obstruction-from-reduced-curves)
gives \(a_0 H_0 b_0=0\) in the absence of shorts. We claim that
\[
                         P_2=a_0H_0N'_0H_0b_0                      \tag{3}
\]
identifies the left and right ends and vanishes on the remaining
generators. It has \((\Delta u,\Delta j)=(5,4)\).
To see that this map can be read from the reduced cone, first note
that a minimal isomorphism transports the single arrows by its
scalar part. After accounting for this basis change, the \(s^2\)
coefficient on the cap can change by \(T a_0+b_0 T'\) by taking
the length-two term of the chain map equation, for suitable
single-\(s\) coefficients \(T,T'\) of the isomorphism.
Both corrections vanish in (3).

In cone coordinates each of \(H_0,N'_0\) acquires an extra
identity from the first to the second copy. The off-diagonal
contributions to (3) vanish by
\[
    H_0^2=0,\qquad a_0 N'_0=W_0a_0,\qquad N'_0b_0=b_0W_0,
             \qquad a_0H_0b_0=0.
\]
The first three equalities read the \(D^2\) and \(s^3\) terms
of the ordinary square. Hence the cone map is two copies of (3).
On the [special rows](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths)
the path \(s,D,s^2,D,s\) goes from each left end to its right end.
The rational summand contributes nothing. In particular (3)
identifies the quotient by \(\ker a_0\) with \(\operatorname{im} b_0\),
as can be checked after taking two copies. We choose its images
as the right basis in the [endpoint flag](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space).
This fixes the paired bases even at repeated degrees.

### Eliminating the cap and comparing the specializations

Work modulo \(G^3\). Take the invariant graph with inclusion
\((I,Z)\), \(Z=Z_0+G Z_1+G^2 Z_2\), and write its differential
\[
         d_S=C+GE+G^2B,\qquad E=W+Z_0b,\qquad
         B=W^{(2)}+Z_1 b+Z_0 b_3 .
\]
One may use
\[
             Z_0=aH,\qquad Z_1=(a_3+Z_0N'+E Z_0)H .
\]
Indeed \(C'H+HC'=I\), by the cap \(D\) term of the curved
square. The graph equation at each order is
\(CZ_i+Z_iC'=R_i\), with \(R_0=a\) and
\(R_1=a_3+Z_0N'+E Z_0\). To see solvability also at the next
order, write the current graph error as
\((I,Z)\partial+d_S(I,Z)=(0,R)\), defining \(d_S\) by the
straight projection. If \(R\) starts at order \(i\), then
\((0,R)\partial+d_S(0,R)=d_S^2(I,Z)\). The first block gives
\(d_S^2=O(G^{i+1})\), since the cap-to-straight block contains
\(G\). The second gives \(CR_i+R_iC'=0\). Thus \(Z_i=R_iH\)
kills that error. These formulas respect total degree since
\(H\) lowers \(\ell\) by one. The graph inclusion is a homotopy
equivalence. Its quotient reduces to the contractible cap
complex modulo \(G\), so lifting its contracting homotopy gives
a contraction after composing with the inverse of the resulting
identity modulo \(G\). This inverse exists by nilpotence. A
contractible quotient of a module-split inclusion can be split
off as a complex by correcting the section with that contraction.

In \(E\) the potential term raising \(u\) by three is zero by
\(a_0H_0b_0=0\). Hence \(E\) raises \(u\) by at most one.
The only contribution to \(B\) raising \(u\) by five is (3),
with all other terms raising it by at most three.

Both specializations are equivalent to the **same** complex
of separated strands. More precisely, apply them to the
undotted maps used in [graded splitting](GRADED_WATSON.md#splitting-with-the-variable-retained)
after transporting to the minimal model. The separated target,
after delooping, consists only of straight vertices. The
specializations evaluate its unmarked strand dot at \(G\) and
at zero respectively. The two evaluations are identified by
the change of variable \(X\mapsto X+G\) on that knot, which is
the identity modulo \(G\). The two maps to this common target
agree modulo \(G\) on straight inputs because every positive
straight-to-straight path vanishes there. For the graph map the
extra cap coordinates do not contribute modulo \(G\) either,
since all cap-to-straight paths acquire a factor \(G\).

Consequently, composing the first map with a homotopy inverse
of the second gives an intertwiner from \(d_D\) to \(d_S\)
equal to the identity modulo \(G\) up to \(C\)-homotopy.
Lift that homotopy and add its boundary to the intertwiner.
This gives a degree-zero chain map \(I+GY+G^2Z'\), here using
\(Y\) for a matrix. Comparing coefficients gives
\[
 \begin{split}
 E+V&=CY+YC,\\
 B+V^{(2)}&=CZ'+Z'C+VY+YE .                                     \tag{4}
 \end{split}
\]
In particular for \(\Delta u\ge5\) the second right side equals
\(P_2\). The comparison only needs this part of the second identity.

## Four special components

For \((2,2,2,2)\), cancel the common elementary progression
\(1+t^2\) in the signed balance equation. Thus the four starts
occur in opposite-parity pairs at two possibly equal \(j\) levels.
After translation and relabelling write the four left ends
in order as
\[
          (0,0),\quad (m,0),\quad (h,k),\quad (l,k),
          \qquad m>0,\quad k\ge0,\quad m,h\text{ odd},\ l\text{ even}.
\]
Index these by \(0,\ldots,3\) and their right ends by
\(4,\ldots,7\). The coordinates of \(U\), index 8, are unrestricted
integers. Here \(c\) can be \(0,1,4\).

### The finite matrix conditions

The checker uses unbounded integer degrees and Boolean matrix
entries over \(\mathbb F_2\). The following are all the restrictions
it imposes.

1. Put \(F=d_D|_{G=1}\). Then \(F^2=0\). Its entries have
   \((\Delta u,\Delta\ell)=(1-2i,1-2r)\) with \(i,r\ge0\),
   \(i+r\ge1\). These are the reverse-saddle order and loop
   exponent. The last condition is minimality of the ordinary
   complex. Hence they are fixed by the endpoints. Extract the
   ordinary matrix \(D_*\) where \(\Delta u=1\), \(C\) where
   \(\Delta\ell=1\), and \(V\) where \(\Delta\ell=-1\).
   The [ordinary matching](WATSON_ENDPOINTS.md#the-ordinary-matching-and-its-missing-degree)
   has size four and misses just one vertex at \(u(U)\).
   The scalar matching has size \(c\), by the same linear algebra.
   If \(c=4\), the uncovered degree is \(\ell(U)\) since both
   components are unknots.
2. Require the first equation of (4) and the entries with
   \(\Delta u\ge5\) of the second. The changes in \(\ell\)
   for \(E,Y,Z'\) are \(-1,-2,-4\) respectively, and
   \(\Delta u\le1\) for \(E\).
3. For \(c=0,1\) impose the rank upper bound \(c\) on \(C\).
   By [the order-one pair restriction](GRADED_WATSON.md#scope-of-the-exclusion)
   the rank of \(V_*\) on \(H(C)\) is at most \((\rho-3)/2\),
   that is, three or two respectively. For \(c=0\) this is just
   a bound on \(V\). For \(c=1\) require that
   \(V+CX_1+X_2C\) have rank at most two for some \(X_1,X_2\)
   lowering \(\ell\) by two. Indeed project onto homogeneous
   homology representatives along a contractible complement,
   with projection \(p\) and \(I+p=Ct+tC\).
   Then \(pVp\) has rank \(\operatorname{rank} V_*\) and differs
   from \(V\) by the indicated form since \(VC=CV\) and \(pC=0\).
   All rank upper bounds use factorization through a vector space
   of the specified dimension.
4. For \(c=1\), require \(\ell\)-span at least nine by the
   [rank-seven gap](WATSON_ENDPOINTS.md#what-changes-at-small-rank).

The checker finds no solution at \(c=0,4\). For \(c=1\) it finds
a solution of these necessary conditions and none outside
\[
       (m,k,h,l)=(1,1,1,2),\qquad C_{5,2}=1,\qquad
       (D_*)_{0,2}=(D_*)_{1,3}=(D_*)_{4,6}=(D_*)_{5,7}=1 .         \tag{5}
\]
This test only concerns the indicated equations on nine generators.

### The residual pattern

The endpoint \(\ell\) degrees in order are
\(0,1,-1,0,-3,-2,-4,-3\).
The translated degree \(w=\ell(U)\) lies at least four units
outside this interval by the span bound. Thus \(C\) deletes
the unique entries at \(-2,-1\). The two ordinary arrows
\(1\to3,\ 4\to6\) in (5) are single loops and give nonzero
entries of \(V_*\), since the coefficient cannot change under
lower-\(u\) corrections or projection off the deleted pair.
Their source \(\ell\) values are \(1,-3\), so they account
for the whole rank two. Removing these order-one pairs leaves
the three degrees \(0,-3,w\).

The two order-one pairs must occupy the four classes at \(D\),
since the two at \(X\) are of the same parity and \(Z\) is a
singleton. The last pair runs between \(X,Z\), has order
\(a+2\) and has gap \(2a+3\). The free class is at \(X\).
Thus the pair uses \(w\). We can suppose \(w>0\) by reversing
the pairs and replacing every translated degree \(e\) by
\(-3-e\). This preserves the multiset of the two order-one
source degrees and of the two remaining endpoint degrees. It
negates absolute \(\ell,\delta,j\), preserving the tests.

If the long pair goes from \(w\) to 0, then \(w=2a+3\) and the
free Jones degree is \(a+3\). This violates the first derivative
test. Indeed \(V'_K(1)=0\) requires the free Jones degree to
equal the sum over pairs of their orders signed by source
homological parity. The two order-one sources have even absolute
\(\ell\) after subtracting \(w\), as does the long source, giving
\(a+4\).

Hence the long pair goes to \(-3\), so \(w=2a\) and the free
Jones degree is \(a\). This gives \(X=a\), \(Z=2a+1\), and
\(D=g+2a-1\) by the direction of the long pair. By (1) its
Jones degrees are \(-a,2\), and the order-one pairs have odd
sources of Jones degrees \(-g,4-g\). The difference of second
moments is
\[
         2a^2-4+(1-2g)+(9-2g)=4,
\]
again impossible.

## Mixed lengths

If one side is \(3+1\), the other is \(3+1\), \(2+2\), \(2+1+1\)
or \(1+1+1+1\). These give \((N,m)=(4,2),(4,1),(5,3),(6,5)\)
where \(m\) counts shorts. The [splitting bound](GEOMETRIC_SPLITTING.md#reading-the-obstruction-from-reduced-curves)
gives \(\rho\le1+2N-m\le8\). Only \(\rho=1,7\) need testing.

The mixed calculation uses the following uniform constraints.

* Translate the first left end on the first side to \((0,0)\).
  Impose even \(u\) on this side and odd \(u\) on the other, sorting
  equal lengths within either side by \((j,u)\). Require identical
  multisets of elementary starting levels \(j_i+2a\) for \(0\le a<n_i\)
  on the two sides. Their range is at least two by the
  [span obstruction](GEOMETRIC_SPLITTING.md#excluding-all-stable-spans-at-most-four),
  since the elementary blocks have span three. Each special puts
  all \(n_i\) starts on the same diagonal \(j_i-u_i\). Hence the
  [even multiplicity condition](BAND_FLOER.md#cancellations-by-diagonal)
  pairs the odd half-length indices at equal diagonal. The checker
  tries all such pairings recursively.
* Use \(F^2=0\) and its degree restrictions as in the four-special
  case. Match \(N\) ordinary arrows and \(c=N-(\rho-1)/2\) scalar
  arrows, with the same missing-degree rules when a matching has
  size \(N\). At \(\rho=7\) also require \(\ell\)-span at least nine
  and bound the rank of \(C\) above by \(c\) via factorization.
* Regardless of lengths the first equation of (4) holds. The graph
  construction through order one only needs \(C'H+HC'=I\), and
  the two split maps still agree modulo \(G\). Now the part of
  \(E=W+aHb\) raising \(u\) by three is \(P=a_0H_0b_0\).
  Thus the entries of \(CY+YC\) raising \(u\) by at least three
  equal \(P\), identifying short left ends with their own right
  ends and zero elsewhere. Here \(Y\) lowers \(\ell\) by two.
* The ordinary single-loop map \(V_0\) and the order-one scalar
  map \(C_1\) preserve the [endpoint flag](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space).
  For \(C_1\) this follows by reading the two single-\(s\) equations
  at order one. For \(V_0\) it follows on the cone since the loops
  are vertical at the two ends of each special. Also \(V_0P=PV_0\).
  Indeed in the reduced cone this is the commutation of vertical
  arrows with the maps across the short rows. In cone coordinates
  the two diagonal blocks are copies of the original maps, the
  only extra block being an identity for \(V_0\) from the first
  copy to the second. Taking diagonal blocks proves the assertion.
  Both maps use only single path arrows and are transported by the
  scalar basis changes. The flag test forbids entries from right
  ends to \(U\) or left ends and from \(U\) to left ends.

The [checker](verify_rank_sixteen.py) rejects both component ranks
in all four cases with a \(3\). It also rejects \(\rho=1\) for
\(2+2\) against \(2+1+1\), and \(\rho=7\) for \(2+1+1\) on both
sides. The remaining cases in the table have not been excluded by
these arguments.

## Two diagonals and the matching of all starts

We now combine the matrix conditions with the [branch component
test](BRANCH_FLOER.md), so \(\rho=1\). This removes \(2+2\) against
\(2+1+1\) by the preceding calculation. The arguments above that
allow a nontrivial component give separate tests without this input.

There are [exactly two diagonals](FLOER_NEIGHBORS.md#orientation-and-knot-gradings)
for the elementary starts, separated by an odd number \(b\).
For a fixed \(j\), the two diagonals therefore have opposite
homological parities. By balance the multiset of \(j\)'s is identical
on both, equal to the list on either parity side. Write \(z=xt\),
where \(x,t\) record homological and Jones degree respectively.
The table then gives the full stable dimension polynomial up to a
monomial,
\[
                   (1+x^b)(1+z)(1+z^k)(1+z^3).
\]
In particular a mixture of lengths forces the stable dimensions of
[the formal model \(Y_2\)](ZERO_WATSON_EULER.md#formal-cancellation-before-geometric-realization).
The model itself has four length-four specials and cannot realize
these dimensions geometrically. The factorization only concerns
dimensions.

Here are the additional tests giving the table. Use all the mixed
conditions above at \(\rho=1\) for the other four pairs of partitions.
Require \(j-u\) of each start to be zero or an unknown odd integer
\(\delta\), using the translation of the first start to zero.
Then \(b=|\delta|\). Enumerate perfect matchings of the eight starts
by pairing the first available entry with each possible other
entry and recursing on the remainder. Require one such matching
in which each pair admits a direction with
\(\Delta u<0,\ \Delta(u-2j)=1\), by the
[projected torsion argument](SHORT_SPECIALS.md#a-perfect-matching-for-two-unknotted-components).

The checker finds no solution with \(2+1+1\) on both sides.
For each remaining pair it excludes the negation of the corresponding
last two columns. To test a proposed \(k\), take the disjunction
over all permutations of the four starting levels on the first
parity side of equality with \((a,a+1,a+k,a+k+1)\), using the first
permuted entry as \(a\). This includes repeated levels when \(k=1\).
The positive controls use \((b,k)=(1,2)\) for both mixed cases and
\((1,1),(3,4)\) for all shorts.

## Checks and scope

Run [the checker](verify_rank_sixteen.py) from the repository root
with Python 3.12.3 and z3-solver 5.5.0.0.

~~~sh
python3 research/jones-unknot/verify_rank_sixteen.py
~~~

Internal replay gave the four three-special outcomes above, rejected
\(c=0,4\) and excluded every \(c=1\) case outside (5), with a positive
control for (5). The mixed calculation gave the ten exclusions above
and a positive control at \(2+2\) against \(2+1+1\) with \(\rho=7\).
All four tests with the two diagonals also gave the stated exclusions
and passed the indicated positive controls. The controls satisfy only the stated constraints.
These computations rely on Z3's
satisfiability decisions for Boolean combinations of linear integer
constraints. There is no search cutoff on any grading. No independent
solver certificate or external review is claimed. These tests alone
leave the configurations in the table and do not resolve
geometric realization at higher ranks.
