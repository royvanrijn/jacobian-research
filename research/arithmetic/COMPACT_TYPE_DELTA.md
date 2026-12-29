# The genus-three compact-type defect and forgetting a point of a pair

Use rational Chow and rational cohomology on complex stacks. Write
\(M_{g,n}=\mathcal M^{\rm ct}_{g,n}\) in this note, \(g\ge2\).
Use \(K_{g,n}\) for the kernel of multiplication into the tautological
socle in codimension \(2g-3+n\). By [Canning–Larson–Schmitt (CLS),
v2, (3)–(4)](https://arxiv.org/pdf/2607.02249), the socle is detected
by the \(\lambda_g\)-integral.

**Theorem D1 (The three pairs).** The class of
[Canning et al. (C), v3, §6.4](https://arxiv.org/pdf/2601.04353)
satisfies
\[
  \Delta_{3,3}\in R^5(M_{3,6})\cap K_{3,6},\qquad
  {\rm cl}(\Delta_{3,3})\ne0 .
\]
The 15 matchings span a five-dimensional space in Chow and in cohomology.
For the group \(H=(S_2)^3\) swapping within the reference pairs,
the fixed part **of this span** is the line of the reference class.

The proof of CLS Proposition 29 gives completeness of the 3-spin
relations in \(RH^{10}(M_{3,6})^H\), of dimension 13160, and
\(\dim RH^8(M_{3,6})^H\le13159\). These facts alone do not pick a class
or prove uniqueness. We use completeness with a linear functional
on decorated trees. It keeps only the split into genera one and two,
integrates against six odd classes, and cancels all contractions coming
from the polarization of the whole Jacobian. Only 123 types of relations
require a calculation.

**Theorem D2 (Forgetting and propagation).** If \(\pi\) forgets
the last point of pair \(s+1\) and \(q\) forgets its partner, then
for all \(g\ge2,\ s\ge0\),
\[
 \pi_*\Delta_{g,s+1}=q^*\Delta_{g,s}
 \quad\text{in } R^{g-1+s}(M_{g,2s+1}).                         \tag{1}
\]
For \(2\le g\le6,\ s\ge0\), the class is nonzero even in cohomology
exactly when \(g+s\ge6\), and is zero in Chow below that threshold.
For \(2\le g\le4\) all these classes belong to the Gorenstein kernel,
as do all the zero-row-sum matrix versions in C, Speculation 53 (P1).
We give an elementary reduction for this last assertion. Nonvanishing
by (1) does not by itself propagate membership in a kernel.

## The cycle and its normalization

For an integral \(s\times n\) matrix \(A\) of row sums zero, let
\(P(A)\) be the Abel–Jacobi pullback of the generalized product.
In C, §5.7 (the family over \(S\)) and §6.3, a **single** elliptic
factor is chosen in an ordered splitting \(E\times Y\) and all \(s\)
elliptic coordinates are zero. Use this convention throughout, including
when several splittings are possible. Taking the repeated fibre product
printed in (18) with independent choices could introduce other components.
For \(s=0\) use the ordered product pushforward. We use C, Theorems 12
and 51, equations (56)–(59), and the convention of Theorem 52 that
\(\Delta\) already denotes the pullback. With rows \(w_i\), set
\[
 Q(w)={\rm aj}_w^*\theta,\quad
 M(u,v)=\tfrac12(Q(u+v)-Q(u)-Q(v)),\quad G_A=(M(w_i,w_j)),
\]
\[
 \Delta(A)=P(A)-\frac{c_g}{k_{g,s}}\lambda_{g-1}\det G_A,\qquad
 c_g=\frac{g}{6|B_{2g}|},\quad k_{g,s}=\prod_{j=0}^{s-1}(g+j/2).
                                                                    \tag{2}
\]
Empty determinants and products are one. Disjoint ordered differences
give \(\Delta_{g,s}\). All terms are tautological on the curve space.

There are two useful symmetries. Integral unimodular row operations
act on the elliptic power by automorphisms preserving the zero section,
and by congruence on \(G_A\). Both terms in (2) are unchanged.
Both are quadratic separately in each row. This follows for \(P\)
from C, Lemma 50 or its first proof of Theorem 51, since each elliptic
point insertion is the rigidified theta class pulled back by a linear
combination. On the elliptic family the zero divisor restricts at zero
to \(-\lambda_1=0\) rationally. For the determinant use multilinearity
in columns and rows. In particular dependent rows give zero by making
one row zero (a zero row pulls back the rigidified theta to zero).
Signed permutations of rows prove invariance for the
full pair stabilizer \(S_2\wr S_s\).

## Forgetting with an arbitrary weight

On \(M_{g,n+1}\) use rows \(w_1,\ldots,w_s\) with last entry zero
and one additional row \(t=(t_1,\ldots,t_n,d)\). Write \(A'\) for the
first \(s\) rows with the last column deleted. We claim
\[
             \pi_*\Delta(A)=d^2\Delta(A').                       \tag{3}
\]
For a zero last column both sides vanish, since the left is pushforward of a pullback. Otherwise \(n\ge1\).
Every nonzero last column can be put in this form by
unimodular row operations, with \(d\) its positive gcd.

For \(P\), use C, (61)–(64) and Lemma 50, anchoring a **retained**
mark. The moduli of degree-one maps to the universal elliptic curve
with the anchor at zero gains a universal curve when adding a point.
Indeed the new section may bubble, and stabilization contracts only
degree-zero rational components. Translation is fixed by the anchor.
The virtual cycle pulls back by this flat curve map by (62).
All earlier insertions pull back. On each fibre the last evaluation
is \(x\mapsto d f(x)+b\) for the degree-one map \(f\) and a constant
\(b\). Its theta degree is \(d^2\), including on reducible domains
since contracted components have degree zero. Pushing a divisor on the
flat pullback of any integral cycle uses just this generic fibre degree.
Proper pushforward gives \(\pi_*P(A)=d^2P(A')\), including \(s=0\).

For the second term we compute in Chow, keeping the boundary.
Write \(D_i\) for the section where \(i\) bubbles with the new mark.
Choose one side \(S\) of each boundary divisor \(\delta\) downstairs
and let \(C_S\) be the component above it with the new mark on that
side. Put \(u_S=\sum_{i\in S}u_i\). Formula (59) of C, counting
each split once, gives for old rows \(u\)
\[
 \begin{split}
 \pi_*Q(t)&=\tfrac12\left[d^2(2g-2+n)+
                 \sum_i(t_i^2-(t_i+d)^2)\right]=gd^2,\\
 2M(u,t)&\equiv-dL_u,\qquad L_u=\sum_i u_iD_i+\sum_\delta u_S C_S
                                  \pmod{\pi^*R^1}.
 \end{split}
\]
Indeed \(\psi_i=\pi^*\psi_i+D_i\), the two lifts of each old split
sum to its pullback, and \(\pi_*\psi_{n+1}=2g-2+n\).
Both \(L_u\) and \(M(u,t)\) have degree zero on the fibres.
The sections are disjoint with normal Chern class \(-\psi_i\).
The product \(D_i C_S\) pushes to \(\delta\) for \(i\in S\) and
zero otherwise. Also \(\pi_*C_S^2=-\delta\) since the two components
meet at one node over the generic split and their sum is pulled back.
Distinct base divisors give no divisorial push. Consequently
\[
 \pi_*(L_u L_v)=-\sum_i u_iv_i\psi_i+\sum_\delta u_Sv_S\delta
     =-2M(u,v),\qquad
 \pi_*(M(u,t)M(v,t))=-\tfrac{d^2}{2}M(u,v).
\]
These formulas count branches on the normalization if a divisor
self-intersects. With \(G=G_{A'}\) and \(z_i=M(w_i,t)\), expand
\(\det G_A=Q(t)\det G-z^t{\rm adj}(G)z\), suppressing pullbacks.
The result pushes to \(d^2(g+s/2)\det G\) by the adjugate identity,
also for singular \(G\). For \(s=0\) just use the first formula.
This is the factor required by \(k_{g,s+1}/k_{g,s}\).
Equation (3) follows, and taking \(t\) to be the new pair gives (1).
Finally \(q^*\) is injective in Chow and cohomology by multiplying
by the new \(\psi\) and pushing down, with factor \(2g-2+2s>0\).

## A reduction for the socle pairing

**Lemma D3 (Reduction in the number of rows).** Fix \(g\ge2\).
Kernel membership for disjoint differences for \(0\le s\le g-2\)
implies it for all \(s,n,A\) in (2).

First, a general row is reduced by the identity for quadratic forms
on the zero-sum subspace
\[
             Q(u)=-\sum_{i<j}u_i u_j Q(e_i-e_j).
\]
Apply it to (2) one row at a time. Repeated endpoints in different
rows can be obtained from disjoint pairs by gluing a fixed rational
tail at each repeated mark, putting all its copies on that tail.
Use a trivalent tree for the fixed point. Unused marks can be
forgotten. Abel–Jacobi differences restrict as stated because a rational
tail has trivial Jacobian. Pullbacks in these operations preserve kernel
membership by the projection formula, since the maps push tautological
classes to tautological classes and the socle shifts by the dimension
difference. This proves the base range for all \(n,A\).

On any split into two positive genera \(h,k\), both terms of (2)
restrict to zero. For \(\lambda_{g-1}\) this follows by splitting the
bundle and using top Hodge vanishing on each open abelian moduli stack
([Canning–Oprea–Pandharipande (COP), v3, (3)](https://arxiv.org/pdf/2408.08718)).
For the product map, a chosen elliptic factor belongs to just one side.
Indeed its inclusion pulls the two polarizations back to nonnegative
degrees adding to one, and projection to the degree-zero side is zero.
Thus the base change to \(\mathcal A_h\times\mathcal A_k\) separates
into the two choices of side. These are clean intersections. Locally
with the integral symplectic splittings marked, they are given by
simultaneous block diagonal period matrices for the three factors.
In the branch splitting off \(E\) inside the \(h\)-side, the repeated
normal directions are exactly the cross block between \(E\) and the
\(k\)-side, giving excess bundle \(\mathbb E_E^\vee\otimes\mathbb E_k^\vee\).
Its top Chern class is zero by \(\lambda_1(E)=\lambda_k=0\).
The same excess applies on the smooth abelian powers, with the
elliptic zero-coordinate insertions then restricted by the projection
formula. This proves the assertion by excess intersection on both
branches, also when the factors are isomorphic.

Now induct on \(s>g-2\), and within it on \(n\). A complementary
test has codimension \(g-2+n-s<n\). Graphs with a positive split
have just been treated. On a rational tail all its columns combine
at the attachment by summation. The test therefore gives zero by
induction on \(n\), after integrating the rational factor (or it is
zero by dimension). For a graph without edges we can use products
of the \(\kappa\)'s pulled from \(M_{g,0}\) and the individual
\(\psi\)'s pulled from \(M_{g,1}\). Indeed the forgetful formulas
\(\kappa_j=\pi^*\kappa_j+\psi_{\rm new}^j\) for \(j>0\) and the
section formula for \(\psi\) give these generators modulo rational
tail terms. Some mark is unused by degree. Push out that mark using
(3), and conclude by the preceding row count, or by the zero-column
case. Negative test degrees are vacuous and \(n\le s\) gives dependent
rows for \(s>0\). This finishes the induction.

For \(g=2,3,4\) the required base cases are precisely covered by
C, Theorem 52(i)–(ii). This proves the kernel assertions needed here.
For a separate approach to kernel membership for all genera see
[the universal Hodge pairing, U2](UNIVERSAL_HODGE_PAIRING.md).
The argument here is independent of that approach.
For \(g+s<6\), use also C, Theorem 52(i) in genus five, and CLS
Theorem 2, whose exception \((2,7)\) has odd marking count. Perfection
forces Chow vanishing.

## A functional on the genus-three strata algebra

**Lemma D4 (The split test).** In codimension five with six marks
there is a rational linear functional \(L\) on compact-type strata
annihilating the 3-spin subspace, with the following construction.

Use the pushforward from a graph with its vertices and flags specified,
before any division by its automorphism order. Fix a smooth pointed
elliptic curve \((E,0)\) and a smooth genus-two curve \(F\).
Put \(J=E\times{\rm Jac}(F)\) and choose a base point \(o\) of \(F\).
The family over \(z\in F\) with \(0\) glued to \(z\) maps to \(J\)
by the rules
\[
             x\in E\longmapsto(x,[z-o]),\qquad
             y\in F\longmapsto(0,[y-o]).
                                                               \tag{4}
\]
The two rules agree at the node. Choose classes \(X,Y\in H^1(J)\)
with restrictions satisfying
\(\int_E X_EY_E=a,\ \int_F X_FY_F=b\), using the Abel map on \(F\).
Choose rational symplectic pairs scaled to **\(a=1,\ b=-1\)**.
We also keep \(a,b\) symbolic to check the computation.

Color three labels red, three blue, with an order within each color.
Set \(L=0\) unless the tree has exactly one elliptic vertex and one
genus-two vertex, all others rational. In the remaining case integrate
the decorations on the product of the following proper spaces.

* On the elliptic vertex use the fibre over \((E,0)\) after forgetting
  all flags except the first one toward \(F\).
* On the genus-two vertex use the fibre over \(F\) after forgetting
  all flags. The flag toward \(E\) gives the moving \(z\).
* Use the full stable rational spaces on the other vertices.

Fibres here have a specified identification with the fixed smooth
curve after stabilization. Thus no division by the automorphisms of
the fixed curves occurs. In the integral insert \(X\) at each red
mark and \(Y\) at each blue mark, reds first and then blues, in order.
Use (4) after contraction to the fixed components, collapsing the
entire rational bridge to the node. This construction is intrinsic to
the labeled tree. For \(e\) edges the integration dimension is
\(12-e-1-3=8-e\), and the class has degree \(2(5-e)+6\).
The polynomial before specialization is homogeneous of degree three
in \(a,b\), as also follows from the integration rules below.
The test alternates in each color. Exchanging the colors changes
the order by \((-1)^9\) and interchanges \(X,Y\), negating all
three pairings. Thus simultaneous exchange has no effect.

### Why the relations reduce to a short list

We use [Pixton's thesis, (5.1)–(5.2), the definition before
Conjecture 5.2 and Corollary 6.2](https://websites.umich.edu/~pixton/papers/tautological.pdf),
the reference [36] of CLS. Equivalently see
[Pixton, §§2.2–3](https://arxiv.org/pdf/1207.1918).
A spanning relation is inserted at one vertex of a graph, with
arbitrary decorations elsewhere. Loops never yield trees by refinement.

If the starting graph already has the two positive vertices, cut
any edge on their path. The insertions are restrictions from the
product of the two spaces of curves with the cut flags, over the fixed
smooth curves as above. In fact (4) uses only stabilization of marked
positions on those curves, including the cut point. On further rational
refinements the same evaluations restrict, including when a bridge
is inserted at the cut. In the genus-two factor any positive splitting
misses the fibre over \(F\). Restriction to these fibres commutes with
the rational boundary pushforwards. To see the base change, the
rational-tail loci over the smooth bases are obtained by successively
adding markings by flat universal curves, and the same is true on
each gluing source with the rational factors adjoined. Thus refined
restriction to a base point gives the actual fibre classes. Consequently
the sum is an integral against a cohomological relation on the cut
product and is zero. This also covers a relation on a rational vertex.
A starting graph with three positive vertices cannot contribute.
One with just the genus-three vertex positive requires insertion
there to contribute.

In this last case every rational subtree attached to that vertex
carries at least two markings, all evaluated at the same position.
A repeated color makes the whole product zero, even after refinement
of the positive vertex. Thus only trivalent tails with one mark
of each color remain, with no decoration. For \(q\) such tails
the remaining relation is on a single genus-three vertex with
\(6-q\) flags in degree \(5-q\). Each tail flag carries the two
odd insertions at its position. Relabel to pair the last \(q\)
reds with the last \(q\) blues. In the relation data \((l,\sigma)\),
the indices on the remaining singletons must be distinct within
each color, by alternation. Sort within each color and on the
paired flags, and identify exchange of colors. All leg indices are
nonnegative, the parts of \(\sigma\) are positive, none are \(2\bmod3\),
and
\[
       |l|+|\sigma|\le11-3q,\qquad
       |l|+|\sigma|\equiv11-3q\pmod2.                           \tag{5}
\]
Here bars mean sums. These are exactly the tests enumerated in
the checker, including higher leg indices.

### Evaluating one row

In a surviving refinement, off the \(E\)-to-\(F\) path every
subtree is again a two-singleton red-blue tail. The internal path
vertices are rational and their attached marks all map to the node,
so there are at most two such vertices by stability. Enumerate
a partial matching of singletons into new tails and distribute these
tails and all remaining flags on the ordered path, requiring each
internal vertex to receive something. Exclude more than \(5-q\)
new edges. This is exhaustive without multiplicities. The endpoints
are distinguished by genus, the path is fixed pointwise, and
all off-path tails have distinct labels, so graph automorphisms
are trivial.

Each insertion on the \(E\)-side expands as its \(E\) component
plus its \(F\) component at the moving node. All others come from
\(F\). After expansion collect the odd factors at their flags
with the sign of the permutation. Drop repeated colors at a
position and odd total degrees on a factor. With \(m\) flags
the dimensions for genera \(0,1,2\) are \(m-3,m-1,m\) respectively.
Subtract half the number of odd insertions to get the required
decoration degree at each vertex.

For clarity, these are all coefficient conventions in the calculation.
Write \(A_j=(6j)!/((3j)!(2j)!)\), \(B_j=A_j(6j+1)/(6j-1)\) with
series \(A(x),B(x)\). At a flag of index \(3i+\epsilon\) use
\(x^i\zeta^\epsilon (A,B)_\epsilon(\zeta x)\), with \(x=\psi T\)
and \(\zeta^2=1\). For edge variables \(x,y\) and bits \(\zeta,\xi\)
take
\[
 \frac{A(\zeta x)\xi B(\xi y)+\zeta B(\zeta x)A(\xi y)+\zeta+\xi}{x+y}.
\]
The code divides by alternating subtraction in increasing powers of
\(x\). It selects parity \(h+1\bmod2\) at every genus-\(h\) vertex,
eliminating leaves first. The cycle rank of every tree is zero.

For the kappa operator, assign the labeled \(\sigma\) entries to
vertices in all ways using the same index series. Also allow \(k\)
entries from \(1-A(\zeta T)\) on each vertex with factor \(1/k!\).
An entry of degree \(j\) in \(T\) is implemented by a forgotten
mark with exponent \(j+1\), retaining its original parity. Indeed
pushing down these extra powers sums over permutations with one
\(\kappa_{\sum j}\) per cycle, exactly Pixton's operator. This
identity follows by forgetting one mark at a time using
\(\kappa_j^{(m+1)}=\pi^*\kappa_j^{(m)}+\psi_{m+1}^j\).
Equivalently, a previously collected block can join the next
mark or stay separate, giving \((r-1)!\) cyclic orders for a
block of size \(r\). Indeed the blocks joining the last mark form
an arbitrary permutation in cycles of the preceding \(r-1\) members.
Other descendants may be evaluated upstairs
since on a tail with one old and \(r\) forgotten marks the \(r\)
positive powers exceed its dimension \(r-1\). The assignment of
entries amounts to coloring every cycle by its vertex. The local
exponential factorials absorb the multinomial choices. All sums
truncate by dimension since an exponential entry has degree at least
one.

Rational descendants integrate to \((m-3)!/\prod d_i!\) in top
degree by the string equation. For either positive genus forget a
nonfixed flag of exponent zero, with word \(w\) in the two odd
classes. The pullback term integrates \(w\) on the curve, zero
unless it is a top pair. Each other positive exponent \(d_j\)
gives one further term with \(d_j-1\) and \(w\) moved to that
flag with the exterior sign. This is the section formula for
\(\psi\), using disjoint sections and their self-intersections.
A nonempty word at the fixed origin is zero. When there is no
free zero exponent, dimension leaves only dilaton insertions,
giving the product of \(2h-2+i\) for the successive counts \(i\)
of earlier flags, starting with one for \(E\) and zero for \(F\).
The fixed-curve spaces are proper even though the ambient compact-type
spaces are open. This computation uses ordinary cohomology on the
fibres.

### Exact check

Run `python3 research/arithmetic/check_compact_type_delta.py`
from the repository root. The [checker](check_compact_type_delta.py)
uses only Python 3.12.3 standard-library integers and fractions.
The input is generated from (5). The output counts before and
after evaluating each polynomial at \((1,-1)\) are

| Original tails \(q\) | Data | Nonzero polynomials | Nonzero evaluations |
|---:|---:|---:|---:|
| 0 | 8 | 8 | 0 |
| 1 | 63 | 44 | 0 |
| 2 | 48 | 37 | 0 |
| 3 | 4 | 4 | 0 |

For instance, take three tails, all indices zero and no partition.
The \(a^3\) coefficient forces all tails onto \(E\) and the moving
node to be integrated on \(F\). A further bridge would require a tail
at the node and thus put an insertion on \(F\). The elliptic contribution is
\(-1\) from ordering reds before blues. On \(F\) both the flag
\(\psi\) and \(\kappa_1\) integrate to 2, the latter by the section
formula at the original flag. Thus the coefficient is
\(-2(B_2-84 A_1)=-55440\), where \(B_2\) here is the series
coefficient 32760. The full row gives \(-55440(a+b)^3\).
The checker also perturbs a coefficient and requires rejection.
The preceding enumeration and the exact zeros prove D4.

## Detection and the space of matchings

By COP Theorem 1(iii), Proposition 2 and §1.6, the ordered product
on \(\mathcal A_3\) equals \(21\lambda_2\). Thus in (2) we can insert
the same unmarked Torelli pullback in both terms. Use C, (66)–(67)
and the first proof of Theorem 51, together with COP (43)–(44).
Only the single edge with elliptic root and genus-two leaf matters
to \(L\). The other possible extremal contributions have three
positive vertices, and refinements cannot change that to two.
The single edge has no symmetry factor and contributes
\[
             \psi_{\rm node,F}-\lambda_{1,F}.
\]
Indeed the elliptic flag on the unmarked tree has \(\psi=0\).
Pull this expression back **before** adding the insertions, so that
the flag class is an ancestor class. Distribute the six labels
freely between the two sides. On each cut product take the three
elliptic theta insertions for the first term, or
\(\det G_A/k_{3,3}\) for the term subtracted. These are valid strata
representatives by the pullback formulas in C. Evaluating them by
\(L\) is ordinary restriction and integration on the two fibres,
by exactly the cut compatibility in D4. In particular no restriction
of a boundary pushforward back to its own divisor is taken.

On the fixed fibres the ancestor contributes \(c_1(K_F)\) at \(z\),
of integral 2. Hence all other classes can be taken with \(z\) fixed.
The stabilization maps from the two rational-tail fibres to the
products of the smooth curves have degree one, being isomorphisms
away from collisions. All remaining classes come from these products.
Each of the six marks needs one additional degree-one factor, since
it already has an odd insertion. Here (4) computes the
Abel–Jacobi differences since on a path across the node one
subtracts the attaching point on each component. For the elliptic term every mark
must therefore be on \(E\). Each pair contributes the pullback of
the point under subtraction, the diagonal of \(E^2\).
For a matching from ordered reds to blues given by \(\rho\),
the result is
\[
                    -2\,{\rm sgn}(\rho)\,a^3 .                     \tag{6}
\]
The minus sign is the three transpositions to interleave the two
colors. A same-color pair instead gives zero.

For the determinant term each theta or half-Poincaré factor
on the Jacobian contributes the symplectic tensor between two
positions, or a class of degree two on one position. The latter
cannot contribute. This follows by expanding the polarization in
a symplectic basis as in C (39) and pulling back the differences
using (4). In every surviving term we pair up the six positions.
A tensor on two positions contracts the two inserted forms with
the inverse symplectic form, up to the scalar and sign of that term.
Summing independently over \(E\) and \(F\) placements gives zero
for equal colors and \(\pm(a+b)\) otherwise, since the polarization
is the orthogonal sum. Thus the determinant term vanishes at
\((1,-1)\). Formula (6) is unchanged by averaging the representative
over its pair stabilizer, since reversing differences and reordering
pairs preserve both insertions.

For any finite relabeling group \(U\) in characteristic zero the
average \(e_U\) identifies invariants with coinvariants, including
after quotienting by the relation subspace \(I\).
\[
            (S/I)^U=e_US/e_UI .
\]
Thus one may form a matrix directly using orbit columns and one
row per orbit of insertion data, summing coefficients on each column
orbit in the coinvariant convention. If one uses orbit sums as
invariant basis instead of orbit averages, divide these totals by
the column orbit sizes. The incidence and graph automorphism factors
of the original relation still apply. For our class take
\(H\) or the full order-48 pair stabilizer. In fact (6) avoids even
this matrix. For the reference matching use reds \(1,3,5\) and blues
\(2,4,6\). A zero cohomology class would put its averaged representative
in \(I\) by CLS Proposition 29, contradicting \(L=-2\).
No completeness for other isotypic components is required.

For linear combinations, the map \(S/I\to RH^{10}\) is injective
on the submodule generated by \(H\)-fixed vectors. Indeed the
finite group \(S_6\) acts semisimply and every irreducible in this
submodule has nonzero \(H\)-invariants (project onto an irreducible
summand). A nonzero kernel there would have fixed vectors, contrary
to CLS. Every matching is a translate of the reference one.
For red triples \(123,124,125,134,135\), with colors ordered
increasingly, and columns
\(12|34|56,\ 12|35|46,\ 13|24|56,\ 13|25|46,\ 14|25|36\),
formula (6) divided by \(-2\) gives
\[
 \begin{pmatrix}
 0&0&0&0&1\\0&0&0&1&0\\0&0&1&0&0\\0&1&0&0&0\\1&0&0&0&1
 \end{pmatrix}
\]
of determinant one.

Here is a Chow upper bound. Fix one pair, and let \(D(x,y)\) stand
for (2) with that pair and two variable rows. It is symmetric,
separately quadratic and unchanged by shears. For \(a,b,c\) now
denoting the differences of three of the other points from the fourth,
\[
 D(a-b,c)+D(a-c,b)+D(a,b-c)
   =D(a,b)+D(a,c)+D(b,c)+D(a-c,b-c).
\]
Indeed for \(B(x,y;z)\) the half-polarization in the first argument,
shear invariance gives \(B(x,y;y)=0\). Expanding
\(B(a,b+t c;b+t c)=0\) at \(t^2\) gives
\(B(a,b;c)+2B(a,c;b,c)=0\), where the last two slots on the left
come from polarizing in the second row. Substitution in the expansion gives the identity.
Each right-hand term uses at most five labels, hence is pulled back
from zero by D3 and CLS Theorem 2 on \(M_{3,5}\).
Thus the three matchings containing any fixed pair sum to zero.
The pair versus matching incidence matrix has rank ten. Its row
Gram matrix is three times the identity plus disjointness adjacency
on pairs. On constants it has eigenvalue 9, on weights
\(x_i+x_j\) with \(\sum x_i=0\) eigenvalue 0, and on weights with
all vertex sums zero eigenvalue 4, of multiplicities \(1,5,9\).
This gives the upper bound five. The matchings have three \(H\)-orbits
according as they share \(3,1,0\) pairs with the reference.
Averaging the relations for a shared and for a nonshared pair
respectively gives \(v_3+2v_1=v_1+2v_0=0\) for the orbit averages.
This proves D1.

## The genus-two starting point and the range of propagation

**Lemma D5 (Four pairs in genus two).** The class
\(\Delta_{2,4}\) is nonzero in cohomology.

Work first on \(\mathcal X_2^4\). For \(V=R^1\) of the universal
abelian surface, project fibre cohomology in degree eight to
\((\bigwedge^2 V)^{\otimes4}\), then to the representation
\(V_{4,4}\) of \({\rm Sp}_4\) (Tate twists suppressed).
The second projection is specified below. Both apply on the \(H^2\) of the base in Leray.
Indeed multiplication by 2 acts by \(2^j\) in fibre degree \(j\),
so the spectral sequence degenerates and these distinct eigenvalues
split the filtration. Proper Gysin along the base product
\(p:\mathcal A_1\times\mathcal A_1\to\mathcal A_2\) shifts base degree
by two, acting on this summand by Gysin with local coefficients.
One can see this by applying the Thom isomorphism in a local base
chart to the pullback family, then descending and adding branches.
The fibre projection commutes with the Thom class from the base.
The product insertion upstairs has eigenvalue \(2^8\), as does
the determinant correction. The latter has invariant fibre tensor
so its indicated projection vanishes.

On a split fibre write \(V=V_E\oplus V_{E'}\), with symplectic bivectors
\(u,v\) in the two summands. The zero-coordinate conditions give
\(u^{\otimes4}\). Its projection to \(V_{4,4}\) is nonzero.
For detail, use the primitive five-dimensional part \(W\) of
\(\bigwedge^2 V\), orthogonal to \(u+v\) under wedge pairing.
The projection of \(u\) is \((u-v)/2\). On \({\rm Sym}^4 W\)
quotient by the quadratic form times \({\rm Sym}^2 W\).
The quotient is \(V_{4,4}\). Indeed the fourth power of a highest weight vector of
weight \((1,1)\) survives, and the Weyl dimension is
\(5\cdot6\cdot11/6=55=\binom84-\binom62\).
No fourth power of a nonzero vector is divisible by this nondegenerate
quadratic in five variables. Hence we have a nonzero invariant section
on the ordered product. [Petersen, v4, opening of §5 and Theorem
5.1](https://arxiv.org/pdf/1310.7369) gives multiplicity one and
nonzero Gysin for \(V_{2a,2a}\) when \(a\ne1\), here \(a=2\).
The projected class downstairs is therefore nonzero.

Finally the four-difference Abel–Jacobi map is proper by C (56)
and generically finite dominant. The general principally polarized
surface is a genus-two Jacobian (also the identification
\(M_{2,0}=\mathcal A_2\) in Petersen). The Abel curve is a theta
divisor, so it meets a general translate in two points counted with
multiplicity. Thus subtraction of two points is dominant and
generically finite, and the same holds for four independent pairs,
with collisions excluded generically. Proper push-pull multiplies
by the positive generic degree, proving D5.

D1 and D5 supply the two missing starting points on \(g+s=6\).
The other three are C, Theorem 52(iii), using the degree-five
completeness in CLS Theorem 7 and the proof of Proposition 33, so
nonvanishing there too is cohomological. Injectivity following (3)
now proves D2. In particular the corresponding generalized products
on the universal powers cannot equal their tautological projections.

## Scope of verification

The finite part of D4 was checked internally by exact arithmetic. It does not rerun
the ranks in CLS or the computations in C. Independent review of
the cut compatibility, the parity and descendant conventions, the
cycle normalization and the local-system projection remains pending.
The dimension of the entire invariant radical does not follow from
these arguments. For nonvanishing in the remaining genera, (1)
reduces propagation at fixed genus to finding one nonzero starting
class. The argument supplies no cofinite set of such starting genera.
