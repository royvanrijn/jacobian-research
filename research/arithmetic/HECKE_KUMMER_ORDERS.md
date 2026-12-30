# Individual local density for the 431 Kummer surface

**Theorem (Individual local density).**
Let
\[
  E=[1,-1,1,-9,-8],\qquad A=[1,1,1,-7139512,-280704426840]
\]
in integral Weierstrass notation, and let \(X=\operatorname{Kum}(E\times A)\)
be the smooth Kummer surface over \(\mathbb Q\). Then for every
sufficiently large prime \(p\),
\[
                 \overline{X(\mathbb Q)}^{\,p}=X(\mathbb Q_p).
\]

This is an internal proof for one prime at a time. It gives no
effective cutoff and no simultaneous assertion on an arbitrary
finite set. The factors are [geometrically nonisogenous](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
The square case of [Konstantinou–Navone–Spencer, Theorem 1.7](https://arxiv.org/pdf/2612.02165)
uses a different geometric input. Here we do not construct a
[four-map source](HECKE_KUMMER_DIRECT.md).

## Outline and notation

At an odd good prime the two unit rows are the reductions of the
two curves and their common nonsquare quadratic twist. On a given
row let \(m_B\mid n_B\) be the invariant factors for \(B=E,A\).
An ordinary pair has both abscissae finite and off the roots of
the cubics, on one common row. It specifies a point on the
surface modulo simultaneous negation. The abscissae alone specify
the row, both cyclic subgroups and their orders. They suffice
when independent negations are allowed. Use the
[regions and operations](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction)
on the smooth model, writing \(T\) for the matched translation
and \(G_*\) for the graph involution. Both are defined over
\(\mathbb Q\) and extend with their inverses after finitely many
prime exclusions. They act by bijections of whole residue disks.
A disk is available if it lies in the closure and missed otherwise.
The [direction argument](HECKE_KUMMER_LARGE_ORDERS.md#the-reduction-for-large-orders)
starts with whole disks at the exceptional line \(E_{00}\) over
the two origins. It does not require the elliptic parameter to
have large rational image.

Suppose along a sequence of primes tending to infinity that
density fails. There are three estimates for the largest
coordinate order \(H\) of a missed ordinary pair.

1. The [large-order theorem](HECKE_KUMMER_LARGE_ORDERS.md)
   gives \(H\le p^{1/2+o(1)}\). Its proof uses the opposite
   twists in the graph involution and the distribution of cyclic
   components under powers of \(T\).
2. After handling the exceptional lines, scalar preimages preserve
   the missed pairs. The [small-order proposition](HECKE_KUMMER_SMALL_ORDERS.md)
   uses 48 iterates of \(T\) and an auxiliary divisor to give
   \(H>p^{0.26}\).
3. In this interval only one row can carry two smaller invariant
   factors close to \(H\). On that row the graph involution
   yields pairs of points of the genus-two gluing curve in the
   same coset. A subgroup intersection estimate for many cosets
   rules this out. When \(H=p^{1/2+o(1)}\), we first improve the
   upper bound on this row by imposing several signs on one line.

The proof below supplies the boundary argument and the third estimate.
The first two proofs are separate to specify their exact hypotheses.

## The exceptional lines and branches

For each rational finite pair of roots there is a non-axis
disk on the corresponding exceptional line available. Indeed use
\(T^{-1}(E_{ij})\) as in the
[unit-to-ramified argument](HECKE_KUMMER_TWISTS.md#from-unit-twists-to-the-full-local-factor).
The generic image is ordinary. On its rational parametrization
pick a nonconstant abscissa on factor \(B\). The two smaller
factors \(m_{B,+},m_{B,-}\) on opposite signs satisfy
\[
 m_{B,+} m_{B,-}\ll\sqrt p
\]
by the [Frobenius discriminant calculation](HECKE_KUMMER_LARGE_ORDERS.md#the-reduction-for-large-orders).
Choose the row where \(m_B\ll p^{1/4}\). The cover given by
adjoining the ordinate on that row is geometrically connected,
since there is no nonconstant map from the line to an elliptic
curve. Thus by Hasse–Weil there are \(\gg p\) parameters on
the row. At most \(p^{3/4+o(1)}\) have order \(\le p^{1/2+o(1)}\)
on this coordinate. Indeed there are \(p^{o(1)}\) divisors of
\(n_B\), the subgroup killed by \(j\) has at most \(jm_B\)
elements, and the abscissa has bounded degree. Choose a long
one, whose whole disk is available by the first estimate, and
translate back. For \(E_{00}\) availability was proved directly.

This supplies all lifts of pairs at both torsion centres, including
the axes, on both unit and both ramified classes. Indeed in one
whole non-axis disk choose lifts with both odd formal parameters at
minimal positive valuation (one or one half, respectively). Over a
ramified extension use anti-invariants. The logarithm is isometric
and independent odd multipliers preserve both centres and are
dense in \(\mathbb Z_p\). One even multiplier changes a finite
centre into the origin if needed for a mixed pair. Matching gives
a finite root on both factors whenever one exists. These arguments
are on the complement of the exceptional divisors and give their
limits by smoothness. Thus the ramified classes are complete. On
a unit class, from a finite-pair axis disk one obtains all disks
on a branch with a fixed finite root by the nonzero additive
translation of [The regions on a split or nonsplit reduction](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction). On an origin branch with the other coordinate ordinary
one can multiply that origin-side coordinate of an ordinary pair
by the group order once all ordinary disks have been obtained,
provided that order is prime to \(p\). If its order is \(p\),
the origin-branch argument of [An order equal to the characteristic](HECKE_KUMMER_TWISTS.md#an-order-equal-to-the-characteristic) applies verbatim once all ordinary disks and the
origin-pair disks are available, by switching the branch with
\(G_*\) and, when needed, first moving the survivor by an invertible
scalar. No rank or generator assertion at anomalous places enters
this argument.
Consequently it suffices to finish the ordinary pairs.

## Preimages in a missed set

Suppose density fails for a sequence \(p\to\infty\). On each
prime let \(H\) be the largest coordinate order among ordinary
pairs with unavailable disks. Then \(H\le p^{1/2+o(1)}\).
These pairs are stable under independent unit scalings and
\(T^{\pm1},G_*\) since the main set is preserved and its other
disks are already available by the [main set calculation](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction). They are also stable under
**preimages** by separate multipliers prime to \(p\). Indeed if
two preimage coordinates reduce to ordinary points, the product
map is a disk bijection to the given ordinary target. No unit
condition on finite group orders is needed here.

A cyclic subgroup containing a given coordinate can be extended
to one maximal by inclusion. All pairs of generators of two such
extensions are thus still missed. In particular every missed coordinate
order on each occurring row divides some order \(j\le H\) of a maximal
cyclic subgroup on that row. On a given factor one has
\[
                    j=c_B d,\qquad m_B\mid d,\qquad
                    \operatorname{rad}(d)\mid m_B .
\]
Here \(c_B\) is the largest divisor of \(n_B\) prime to \(m_B\).
To see this, on a cyclic primary group take
the whole group, and on a noncyclic primary group a maximal
generator lies outside the multiples of that prime. Hence
\(m_B c_B\le H\) on any occurring row. As \(H\to\infty\) the
number of possible \(j\), including all their divisors, is
\(H^{o(1)}\) uniformly. For each fixed \(\eta>0\) the number of
\(d\le H\) is at most \(H^\eta(1-2^{-\eta})^{-\omega(m_B)}\)
and \(\omega(m_B)=o(\log H)\), then use the divisor bound.

We have \(H\to\infty\). Otherwise the argument of [Excluding small components](HECKE_KUMMER_DENSITY.md#excluding-small-components) works for fixed orders without any
prime deletion. A finite list of nonzero characteristic-zero
torsion determinants excludes all but finitely many primes.
Explicitly, (2) there excludes a second order with odd prime
factor or divisible by 16, (3) then forces first orders dividing
16, and the finite certificate excludes the remaining possibilities
after translation.

The missed abscissa pairs now satisfy the hypotheses of the
[small-order proposition](HECKE_KUMMER_SMALL_ORDERS.md). In particular
\(\operatorname{rad}(n_B)\mid m_B c_B\) for every group on an
occurring row. Thus eventually \(H>p^{0.26}\).

## A single active row

Pass to a subsequence so that the occurring rows are fixed and
\(\log m_B/\log H\) converges for each factor of each such row.
Call a row active if both limits are one. There is at least
one active row. More generally, varying any coordinate of order
\(k=H^{1-o(1)}\) through all generators and applying \(T\) or \(G_*\), all but
a negligible fraction of its outputs are on active rows. Indeed on a
row with \(m_B\le H^{1-\delta}\), for some fixed \(0<\delta<1\),
test that output coordinate against each subgroup killed by one
of the \(j\)'s. Its size is at most \(jm_B\). By [A subgroup intersection bound on the correspondence](HECKE_KUMMER_BOUNDARY.md#a-subgroup-intersection-bound-on-the-correspondence) applied to
the fixed-line curve, at most
\[
                    O((k j m_B)^{1/3})=O(H^{1-\delta/3})
\]
inputs work per test. The product of subgroup sizes is at most
\(H^{3-\delta}\le p^{3/2-\delta/3}\) for all large \(p\).
In that lemma the stated size bound \(h_1h_2\le p^{7/5}\) can be replaced by the
condition that the product is \(o(p^{3/2})\). The only restriction in the proof is
that the square of the cube root times a fixed constant is
strictly below \(p\), used for the tangent divisor and
multiplicities. Indeed with \(R\) the cube root, the tangency argument uses
\(O(R^2)<p\) and the multiplicity argument uses \(\lfloor c_*R\rfloor<p\).
The tested group sizes are prime to \(p\), since a group of order
\(p\) would force \(H\ge p\) on an occurring row.
The fixed-line curve has the required involution changing just
the output alone, and bounded genus and degrees, for both
[translation and the graph](HECKE_KUMMER_LARGE_ORDERS.md#eliminating-a-high-order-missed-pair). The sum over
\(H^{o(1)}\) tests and bounded exceptions is \(o(\varphi(k))\).
Take \(k=H\) for existence.

There cannot be two active rows since the products of opposite
smaller factors are \(O(\sqrt p)\) while \(H>p^{0.26}\).
Write \(m_i,n_i\) for the invariant factors on the active row,
with \(i=1,2\) indexing the curves. The opposite row is called
inactive whether or not it occurs. There each smaller factor is
\(O(\sqrt p/m_i)\). In particular when \(H=p^{1/2+o(1)}\)
these two factors are \(p^{o(1)}\).

## The endpoint near the square root

Pass to a further subsequence where \(\log H/\log p\) has a limit.
When this limit is below \(1/2\), the
[coset argument](#a-count-for-many-cosets-on-the-gluing-curve) below
applies immediately.
Suppose it equals \(1/2\). Put \(L=\log p,\ l=\log L\).
Write \(K\) for
the largest missed coordinate order **on the active row**.
Then \(H^{1-o(1)}\le K\le H\), by maximal preimages there. We first prove
\[
                        K\le\sqrt p\, L^{1/4}.                   \tag{A}
\]

Suppose otherwise. Start with an active missed pair attaining
\(K\). Keep the coordinate of this order and replace the other
by a generator of a maximal cyclic subgroup containing it. We
may vary this latter generator to avoid \(l^{O(1)}\) exceptions
since its order is at least the corresponding \(m_i\).

Set \(r=\lceil 4\log_2 l\rceil\). Write \(z\) for the varying
abscissa of order \(K\), \(v\) for the other one, \(F_1\) for
the corresponding cubic, and \(z_i\) for the first output of
\(T^i\), using the original orientation for this output. For
all but \(l^{O(1)}\) choices of \(v\), the \(r+1\) squareclasses
\[
                 F_1(z),\quad F(z_i)\ (1\le i\le r)
                                                                  \tag{B}
\]
on the geometric \(z\)-line are independent.

Here are details ensuring uniformity when \(r\) grows. On the
abscissa plane, pull back to the smooth Kummer surface. As in
the [independent projections argument](HECKE_KUMMER_SMALL_ORDERS.md#independent-maps-on-a-fixed-surface), the odd
locus of the \(i\)-th translated squareclass upstairs includes
\(T^{-i}E_{00}\), with no other translated squareclass ramified
there. The divisor \(E_{00}\) is the unique exceptional trisection,
and no \(T^j,\ 0<|j|\le 2r\), can preserve it. This would make
\(T^{6j}\) the identity on the generic smooth fibre, whereas
it translates a geometric finite branch by \(6j\) times a fixed
nonzero constant. The same applies comparing with the original
class upstairs. Each translated trisection for \(i>0\) has
ordinary generic point since it is neither an exceptional curve
nor a fixed branch. In fact **both** abscissae are nonconstant.
If one were a fixed nonbranch value the strict image would lie
on the elliptic curve over that value on the Kummer surface,
impossible for a rational curve. Hence on the abscissa plane
each translated class has its own irreducible odd divisor which
projects dominantly to either coordinate. At its generic point
the map from the Kummer surface is étale. Its distinction follows
also from the odd orders upstairs by this étaleness. All degrees
are \(\exp(O(r))=l^{O(1)}\), since the abscissa map is a fixed
birational transformation iterated \(r\) times. Intersections of
the chosen divisors with other components of the zero and pole
sets, and the branch points of projection to the fixed coordinate,
exclude \(l^{O(1)}\) values by Bézout and first derivatives.
Projection is separable since the degrees are below \(p\).
On all remaining lines each translated class has a private odd
place. The original cubic has simple roots. This proves (B).

For this chosen \(v\) impose the input sign and the active sign
on all \(r\) outputs. On the input curve already fixed by its
sign, the other square roots give a geometrically connected cover
of degree \(2^r\) and genus \(l^{O(1)}\), by (B) and
Riemann–Hurwitz. Impose membership of the input in the entire
cyclic subgroup of order \(K\), not just its generators.
The corresponding Lang cover of the input elliptic curve stays
connected on geometric pullback. Any nontrivial intersection
with the multiquadratic cover would give an unramified
quadratic subcover. Each nonempty product of the added roots
ramifies at a private odd place away from the original four
branch points. This proves the claimed disjointness. The input
group is prime to \(p\), since it has \(m_i>1\) for large \(p\).
Hasse–Weil after division by the Lang index and by \(2^r\) gives
at most
\[
                        O(K/2^r+\sqrt p\,l^{O(1)})
\]
input points with all the specified signs. Bounded-degree
exceptional loci here and below cost \(l^{O(1)}\).

For generator inputs producing the inactive sign at any one of
these powers we need a uniform estimate. If the inactive row
occurs, all its missed outputs are killed on either coordinate
by a divisor \(j\le H\) of the corresponding exponent, with
\(p^{o(1)}\) possibilities. Its \(j\)-kernel has size at most
\(j\,m_{\rm inactive}\le p^{1/2+o(1)}\).
The [intermediate-order bound](HECKE_KUMMER_BOUNDARY.md#a-subgroup-intersection-bound-on-the-correspondence) costs
\(p^{1/3+o(1)}\) for each divisor. Its constants are polynomial
in the fixed-line genus and map degrees, all \(l^{O(1)}\) here.
Indeed in that proof for subgroup sizes \(h_1,h_2\) take the same
\(H_0=(h_1h_2)^{1/3}\). If either size is smaller than \(H_0\)
projection suffices up to the map degrees. Otherwise keep its
\(b_i\)'s and \(a=\lfloor H_0/8\rfloor\), and choose derivative
order \(\lfloor H_0/(100(1+g_C))\rfloor\). For \(H_0\) below
a large multiple of \(1+g_C\) use projection to the smaller
subgroup directly. The nontangent bound
\((2a+2g_C-2)b_2<h_1\) and the dimension count then hold
unchanged. The tangent degree is at most
\(O((1+e_1+e_2)H_0^2)=o(p)\), and division by the derivative
order costs only the indicated polynomial losses. This proves
the uniform estimate. The two independent sign involutions
required there follow by the nonconstancy argument for each
power of \(T\).

Thus all but \(p^{1/3+o(1)}\) generator inputs have only active
output signs. But the displayed sign count is \(o(\varphi(K))\)
if \(K>\sqrt p\,L^{1/4}\), since \(\varphi(K)\gg K/l\).
This contradiction proves (A).

Write \(m_i,n_i\) for the invariant factors on the active row,
and \(\gamma_i=\sqrt p/m_i\). Then
\[
  \gamma_i\gg L/l^2,\qquad n_i/m_i\asymp\gamma_i^2
\]
by [Schoof, Corollary 2.4 and proof of Theorem 1.1](https://citeseerx.ist.psu.edu/document?doi=a54363160c44bcc64b84dd7ef3e817cf66354797&repid=rep1&type=pdf#page=5)
and Hasse. The same endomorphism order works on both twists since
the Frobenii differ by a sign. Vary an active input of order
\(K\) through generators and apply \(T\). The inactive outputs
cost a negligible fraction as above. Every active output is
killed on coordinate \(i\) by the order \(j\le K\) of some
maximal cyclic subgroup. Thus \(m_i\mid j\mid n_i\). There are
only \(\gamma_i^{o(1)}\) such orders by the divisor bound on
\(n_i/m_i\). The intermediate-order estimate applies since
\[
 K j m_i\le K^2 m_i\ll p^{3/2} l^2/L^{1/2}=o(p^{3/2}).
\]
Consequently \(\varphi(K)\ll (K^2m_i)^{1/3}\gamma_i^{o(1)}\),
so
\[
               1\le K/m_i\le\gamma_i^{o(1)},                     \tag{C}
\]
as \(l=\gamma_i^{o(1)}\). With \(\gamma=\sqrt p/K\), we have
\(\gamma\to\infty\), \(\gamma_i=\gamma^{1+o(1)}\), and
\(\gamma=p^{o(1)}\) at this endpoint.

## A count for many cosets on the gluing curve

For the fixed gluing curve \(D\) in the product \(B\) of
the two elliptic curves on a common twist, take a product subgroup
\(K_0=K_1\times K_2\) of cyclic groups of orders \(a,b\) with
\(h=\min(a,b), k=\max(a,b)\), prime to \(p\). Suppose
\(h\to\infty,\ k^2=o(p)\). For \(1\le s=o(h^2)\) distinct cosets
of \(K_0\), the total number of geometric points of \(D\)
mapping into their union is
\[
                         O\big((k/h)h^{2/3}s^{2/3}\big).          \tag{D}
\]
We give the changes to the [intermediate-order lemma](HECKE_KUMMER_BOUNDARY.md#a-subgroup-intersection-bound-on-the-correspondence).
Its involution condition holds since the gluing curve is the
normalization of \(Xq=f\) on the product. On the two elliptic
quotients by \(K_i\), the required images are \(s\) distinct
pairs of points. Set
\[
 B_0=\lfloor(sh)^{1/3}\rfloor,\quad
 A_0=\left\lfloor h/(8 B_0)\right\rfloor.
\]
Then \(A_0\to\infty\). Take both elliptic pole degrees \(B_0\)
and base pole degree \(A_0\), avoiding the \(s\) prescribed
pairs in the two elliptic coordinates. The proof of graph
nonvanishing there applies since \((2A_0+2g(D)-2)B_0<h\),
the tangent degree is \(O(k B_0)=o(p)\), and \(A_0<h\).
For a small fixed constant \(c>0\) impose the derivative
conditions through order less than \(\lfloor c A_0\rfloor\)
at each prescribed pair, identically on the base curve.
These cost \(O(c\,s A_0^2)\) conditions, fewer than the
\(\gg A_0 B_0^2\) available sections since \(s A_0\ll B_0^2\).
A vertical differentiation adds no new vertical pole locations,
so the same pole budgets hold at each pair. Restriction to
the graph gives
\(O(kB_0/A_0+1)\) points including the fixed base exceptions,
as required.

Let \(S\) be any subset of \(D\) with size \(M=o(h^2)\).
For cosets \(c\) let \(t_c\) count the points of \(S\) above \(c\).
Sorting these counts decreasingly, (D) gives
\(t_i\ll (k/h)h^{2/3} i^{-1/3}\) for \(i\le M\).
Thus the number of ordered pairs in the same coset satisfies
\[
              \sum_c t_c^2\ll (k/h)^{3/2}h\sqrt M.             \tag{E}
\]
Indeed the number of counts at least \(t\) is at most
\(\min(M/t,C(k/h)^3h^2/t^3)\). Sum with weights \(2t-1\)
on both sides of their crossing. The bound also follows by
integration, including when the crossing exceeds the largest
count.

## Applying the coset estimate

Fix on the active row a missed generator rectangle
\(K_1\times K_2\), meaning the generators of two cyclic subgroups
maximal by inclusion, with an unavailable disk on one such pair.
One exists by preimages. Every such pair is then missed, and
its orders \(a,b\) satisfy \(m_1\le a\le K,\ m_2\le b\le K\)
where \(K\) is the largest active missed order also in the case
\(\lim\log H/\log p<1/2\). Put \(h=\min(a,b),k=\max(a,b)\).
In both cases \(k^2=o(p)\), using (C) at the endpoint.

By the fixed-line bound all but a negligible fraction go under
\(G_*\) to the active row. Exclude also the fixed algebraic curves
outside the [graph calculation](HECKE_KUMMER_LARGE_ORDERS.md#the-graph-on-opposite-rows). They cost \(O(k)\)
pairs by counting on each line and treating the bounded number
of line components separately. Each remaining \(R\) gives
\(D_1,D_2\) on the common active twist with
\[
         \rho(D_1)=R+R',\qquad \rho(D_2)=R-R'.
\]
Here both inputs and outputs on the same row have rational lifts,
and the signed choices of that calculation are individually
rational. Hence \(D_1,-D_2\) (using the hyperelliptic involution)
have images in the same coset of \(K_1\times K_2\), since their
difference is \(2R\). Each ordered pair accounts for at most
16 distinct \(R\)'s.

Take \(S\) to consist of all such \(D_1,-D_2\) on the active
twist of \(D\). On coordinate \(i\) its image is killed by the least
common multiple of two orders \(j,j'\le K\), both multiples
of \(m_i\) dividing \(n_i\), by maximal preimages for \(R,R'\).
There are at most \(\tau(n_i/m_i)^2\) such tests and each
subgroup has at most \(K^2\) points, since the least common
multiple is at most \(K^2/m_i\). The joint Lang subgroup count
on \(D\) loses at most a constant by the fixed gluing kernel.
Indeed each geometric character relation belongs to the kernel
of \(\phi\) of order four. Apply the
[component estimate](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate)
with these two subgroup indices, dividing by the product of the
indices after Hasse–Weil. Summing gives
\[
     M=|S|\ll \tau(n_1/m_1)^2\tau(n_2/m_2)^2
                  \left(\frac{K^4}{p}+\sqrt p\right).          \tag{F}
\]
No anomalous group occurs on the active row.

If \(\lim\log H/\log p<1/2\), we have \(h=H^{1-o(1)}\),
\(k\le H\), and \(M\le H^{2-\delta}\) by (F) for some fixed
\(\delta>0\), since \(H>p^{0.26}\). The lower bound
\(\gg\varphi(a)\varphi(b)=H^{2-o(1)}\) contradicts (E).
At the endpoint \(h\ge K/\gamma^{o(1)},\,k\le K\), and (F)
gives \(M\le K^2/\gamma^{2-o(1)}\) since
\(\tau(n_i/m_i)=\gamma^{o(1)}\). Thus (E) gives at most
\(K^2/\gamma^{1-o(1)}\), whereas the lower bound is
\(K^2/\gamma^{o(1)}\) by (C) and \(\varphi(a)\varphi(b)\gg ab/l^2\).
This final contradiction proves the theorem. \(\square\)

## What remains

The argument is internal. It particularly needs independent review of
the opposite-row descent, the graph nonvanishing proof for small
orders, uniformity on growing powers of the translation and the
coset estimate at the endpoint. The inherited
[direction](HECKE_KUMMER_INFINITE.md#exact-inputs) and
[torsion checks](HECKE_KUMMER_DENSITY.md#finite-certificate-and-scope)
concern only their stated finite inputs.

The four direct maps still have not been constructed. The proof
does not maintain simultaneous returns at other places. Full
adelic Brauer–Manin density remains a separate question.
