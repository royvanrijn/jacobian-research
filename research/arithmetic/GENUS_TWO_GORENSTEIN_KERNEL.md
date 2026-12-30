# The genus-two Gorenstein kernel for all numbers of markings

At seven markings the socle pairing is perfect. At eight its kernel
has dimension 14. For every number of markings we describe the kernel
as a square-zero ideal and give a minimal set of generators. The same
answer holds in tautological Chow and tautological cohomology. The
passage to Chow uses a relation on **four** markings, tracked before
the separating boundary is pushed forward.

Work over \(\mathbb C\), with rational coefficients on stacks. Put
\(X_n=\mathcal M^{\rm ct}_{2,n}\), \(R^d=R^d(X_n)\) in Chow and
\(RH^{2d}=\operatorname{cl}R^d\). Use \(K^d\) and \(K_H^d\) for the
respective radicals against codimension \(n+1-d\), graded by **codimension**
in both cases. We use the socle and its cycle isomorphism in
[Canning–Larson–Schmitt (CLS), v2, (3)–(4)](https://arxiv.org/pdf/2607.02249).
All assertions about Chow below concern the tautological subring.

On a subset of \(4a\) labels let \(M\) be a perfect matching.
Write \(\Delta_M\) for the pullback of \(\Delta_{2,2a}\) retaining
these labels in paired order. The rows of the Abel–Jacobi matrix are
the differences of the two marks in each pair. Changing a row sign or
permuting the rows preserves the zero insertions and the determinant
correction. Call \(M\) noncrossing if no two pairs have endpoints
\(i<j<k<l\) paired as \(ik,jl\), using
the inherited order.

**Theorem G1 (Generation).**
For every \(n\ge0\), cycle class gives an isomorphism
\(R^*(X_n)\simeq RH^{2*}(X_n)\). In either theory a minimal homogeneous
generating set for the radical as an ideal on \(X_n\) consists of the
\(\Delta_M\) for all noncrossing matchings on all \(4a\)-subsets,
\(a\ge2\). Thus in codimension \(2a+1\) one needs exactly
\[
             \binom n{4a}\frac{1}{2a+1}\binom{4a}{2a}
\]
generators, and none in other degrees. The radical is nonzero
precisely in codimensions \(5\le d\le n-3\).

There is a second formula using just **one** ordered class per \(a\).
Let \(P,Q\) keep respectively the first \(4a\) and last \(n\) markings.
For \(0\le d\le n+1\),
\[
 K^d(X_n)=
 \sum_{\substack{a\ge2\\4a\le \min(n,2d-2,2n+2-2d)}}
 Q_*\left(P^*\Delta_{2,2a}\cdot R^{d+2a-1}(X_{n+4a})\right).
 \tag{1}
\]
Empty sums vanish. Above the socle degree the rings vanish.
In cohomology take cycle classes throughout and use \(K_H^d\).
The [fixed-marking proof](#minimal-generators-on-each-space) explains
why the auxiliary markings and pushforward can be dispensed with
once the labelled matchings are allowed.

### Which product and which generation question?

Use [Canning et al. (C), v3, (58), §5.7, Proposition 47 and §§6.2–6.4](https://arxiv.org/pdf/2601.04353).
On an ordered product \(E\times E'\) set all the indicated coordinates
on the **same** \(E\) equal to zero. This is the family used in the
projection calculation on p. 48. Explicitly, on the \(s\)-fold
power of the universal abelian surface, let \(P_s\) be the push
of \((0\times E')^s\) from this family, with \(P_0\) the ordered
product pushforward. For the disjoint differences map \(b\) on
\(X_{2s}\), the difference is
\[
 \Delta_{2,s}=b^*(P_s-10\lambda_1 Z_s),\qquad
 Z_s=\frac{\det(\Theta)}{\prod_{j=0}^{s-1}(2+j/2)},\qquad
 \Theta_{ii}=\theta_i,\quad\Theta_{ij}=\eta_{ij}/2\quad(i\ne j).
\]
Here \(\theta_i\) and \(\eta_{ij}\) are the symmetric theta and
Poincaré classes rigidified at zero, as in C, Theorem 12.

The distinction matters in reading C, Definition 11, (18). For \(s>0\),
choosing a splitting independently in each slot would give a different
construction. Over the ordered double cover of the split divisor \(D\)
there are then \(2^s\) choices. Their sum is
\(\prod_i(\theta_i^E+\theta_i^{E'})=\prod_i\theta_i\), since the
elliptic zero divisors are rigidified theta classes rationally.
Pushing down and dividing by the cover degree gives
\([D]\prod_i\theta_i\), already tautological since \([D]=5\lambda_1\).
Its difference from its own tautological projection would be zero.

With the common splitting, (1) gives the genus-two component of both
C, Question 20 and Speculation 53, P2. Indeed the ordered disjoint
differences of Question 20 are among the integral zero-row-sum
matrices of P1. Starting with just those ordered classes, operations
(i)–(iii) of §1.11 suffice by (1), even without a separate relabelling
operation. For the reverse inclusion in the **global** smallest
systems, [U2](UNIVERSAL_HODGE_PAIRING.md) puts all the P1 classes in
the radicals. The radicals satisfy (i)–(v) by projection formula and
factorization of Hodge evaluation at a separating node. In (v),
evaluation on the second factor uses \(\lambda_{g_2}\). Testing the
result on the first factor amounts to testing the original class
against the glued product. Thus both systems lie in the radicals,
with equality in genus two. Generation in higher genus remains separate.

## Classification for compact type

**Corollary G7 (Gorenstein classification).** For \(g\ge2,\ n\ge0\),
over \(\mathbb C\) with rational coefficients,
\[
 R^*(\mathcal M^{\rm ct}_{g,n})\ \text{is Gorenstein}
 \quad\Longleftrightarrow\quad 2g+n<12
 \quad\Longleftrightarrow\quad
 RH^*(\mathcal M^{\rm ct}_{g,n})\ \text{is Gorenstein}.
\]
Below the threshold cycle class identifies the two rings.

By [CLS v2, Theorems 1 and 2](https://arxiv.org/pdf/2607.02249)
the failure range includes equality, and the positive range is covered
except for \((2,7)\). There \(2g+n=11\), the socle has codimension
eight and every term of (1) would require \(8\le4a\le7\).
Thus the radical vanishes in every degree, including the pairing
of codimension four with itself. G1 supplies the cycle isomorphism.

Section 2 of the [manuscript](../../unpublished/compact-type-gorenstein/main.tex)
([PDF](../../unpublished/compact-type-gorenstein/paper.pdf)) proves
the exceptional case without using the general Chow kernel formula.
It obtains the cycle comparison from the stable compactification and
uses the separating and smooth fibres for complementary tests. In the
middle the restriction has rank \(45\,055\) and its kernel dimension
\(7275\), giving pairing rank \(52\,330\) by perfection. The
[review record](../../unpublished/compact-type-gorenstein/README.md)
separates the numerical check from the proof. Independent verification
is open for both routes.

## Description by local systems

Write \(S=X_0=\mathcal A_2\), \(D=\operatorname{Sym}^2\mathcal M_{1,1}\)
(the stack quotient), \(i:D\hookrightarrow S\), and \(f_n:X_n\to S\).
For a smooth genus-two curve \(C_0\) the fibre with stabilization identified
is \(F_n=C_0[n]\), the Fulton–MacPherson space. Set
\[
 V=H^1(C_0),\quad G=\operatorname{Sp}(V),\qquad A_n^j=H^j(F_n).
\]
Use the same notation for the corresponding local system on \(S\).
We suppress Tate twists when discussing representations and record
degrees in ordinary cohomology. For the irreducible of highest weight
\((l,k)\) use \(V_{l,k}\). Write
\[
 M_{n,a}^j=\operatorname{Hom}_G(V_{2a,2a},A_n^j),\qquad
 L_a=\operatorname{im}\big(H^0(D,i^*V_{2a,2a})(-1)
              \xrightarrow{i_!}H^2(S,V_{2a,2a})\big).
\]
The radical in (1) maps isomorphically by the degree-two Leray symbol to
\[
               \bigoplus_{a\ge2} L_a\otimes M_{n,a}^{2d-2}.
 \tag{2}
\]
For \(a\ge2\) each \(L_a\) is a line, even when the target has
larger dimension. The quotient by the radical pairs perfectly. In particular
\(n=7\) is Gorenstein also in Chow. For \(n=12,d=7\) the new
\(a=3\) summand is \(S^{(2,2,2,2,2,2)}\) of dimension 132.
The \(a=2\) contribution in that degree has dimension 816453 (G6).

The proof first determines the pairing and generates (2) in cohomology.
Two more issues arise in Chow. One has to lift the relations of the
smooth fibre modulo tautological separating strata. Then one has to
account for a full family of relations *among* separating strata.
The second family comes from the zero class \(\Delta_{2,2}\).
Its representative on the normalization still detects \(V_{2,2}\).

## The fibre and the separating divisor

We use [Petersen (P), v4, Theorem 2.1, Proposition 3.1, Theorems
3.4, 3.6 and 5.1](https://arxiv.org/pdf/1310.7369).
For this proper map from a smooth stack, Leray degenerates and
\[
 R^j f_{n*}\mathbb Q\simeq A_n^j\oplus i_*B_n^j .
 \tag{3}
\]
Purity here concerns the actual stalks. In the proof of P, Theorem
2.1(ii), the splitting is in mixed Hodge modules. After the shifts
the variations \(A_n^j,B_n^j\) have weight \(j\) on their smooth
supports. At a point of \(D\) both give ordinary fibres, so proper
base change gives pure cohomology in degree \(j\). The map to \(A_n^j\)
is canonical by restriction off \(D\) and extension, since separating
monodromy acts trivially. For a geometric fibre \(Y_n\) over \(D\) it gives
the specialization map from special to nearby cohomology
\[
 0\longrightarrow B_n^j\longrightarrow H^j(Y_n)
        \xrightarrow{\mathrm{sp}} A_n^j\longrightarrow0 .
 \tag{4}
\]
The monodromy groups used for invariants on \(S,D\) are respectively
\(G\) and \(H=(\mathrm{SL}_2\times\mathrm{SL}_2)\rtimes S_2\), with
the two elliptic planes symplectically orthogonal. Here and below
invariants are unchanged by taking Zariski closure. On the ordered
divisor the two modular groups are Zariski dense in the two factors.
Relative duality in (3) pairs \(A_n^j\) with \(A_n^{2n-j}\) and
\(B_n^j\) with \(B_n^{2n+2-j}\) up to twist.

We recall two useful details of the fibre descriptions.

* By [Petersen–Tommasi (PT), v1, Propositions 4.1–4.2 and §4](https://arxiv.org/pdf/1210.5761)
  the \(G\)-invariants of \(A_n^*\) are generated by point and diagonal
  classes and rational-tail boundaries. All lift to tautological classes
  on \(X_n\). The point is half the one-mark cotangent class. The
  diagonal is pulled back from the two-mark rational tail. The action
  on cohomology is induced by that on \(H^1(C_0)\), fixing boundary
  divisors. Fibre Poincaré duality restricts perfectly to invariants
  by semisimplicity. On an elliptic factor with one distinguished
  attaching flag, P, Proposition 3.1(i) and Remark 3.2 identify the
  tautological cohomology with the monodromy invariants on its fibre.
* For later dimension comparisons we use [Li Li, v2, §4.1, Theorem
  4.2](https://arxiv.org/pdf/math/0611459). A forest consists of nested
  or disjoint subsets of the labels, including all singletons.
  If \(c\) is the number of roots and \(r_I\) the number of children
  of a nonsingleton \(I\), take one summand
  \(H^{j-2\sum e_I}(C_0^c)\) for each choice
  \(1\le e_I\le r_I-2\). Their sum gives \(A_n^j\) up to twists.
  This is the dimension-one specialization of Li's motive decomposition.
  The correspondences are monodromy equivariant since their formulas
  use diagonal strata, the maps to the partial diagonals and Chern
  and boundary classes, all defined in the smooth family. The empty
  marking set gives a point. In particular a constituent of weight
  \(l+k\) needs \(l+k\le n,j,2n-j\), by Künneth and duality.

The \(H\)-fixed lines in irreducible \(G\)-modules occur precisely in
\(V_{2a,2a}\), \(a\ge0\). Here is a derivation including the parity.
Write \(u,v\) for the two elliptic polarizations in \(\wedge^2V\) and
\(W=(u+v)^\perp\) under wedge pairing. The action on \(W\) maps
\(G\) onto \(\mathrm{SO}_5\) by simplicity and dimension. The stabilizer
of \(u-v\) preserves the two planes, hence is the ordered subgroup.
Over \(\mathbb C\) the orbit is the affine quadric of the same nonzero
norm. Its functions are filtered by polynomial degree with successive
quotients
\[
 \operatorname{Sym}^s W/(\mathbf q\,\operatorname{Sym}^{s-2} W)
                  \simeq V_{s,s},                              \tag{5}
\]
where \(\mathbf q\) is the invariant quadratic. Indeed a highest
weight power survives, and the difference of the two symmetric-power
dimensions is \((s+1)(s+2)(2s+3)/6\), the Weyl dimension.
By evaluation at the base point, equivariant maps into functions on
the orbit correspond to ordered-stabilizer invariant functionals
(the inverse uses matrix coefficients). Swap acts by the antipodal
map, hence by \((-1)^s\). This proves the assertion over \(\mathbb Q\)
as well. P, Remark 3.5 and Theorem 5.1 give nonzero Gysin for
\(a=0\) and \(a\ge2\), and zero for \(a=1\). Passing from the ordered
product in that theorem doubles the push from \(D\).

## The socle pairing

**Lemma G2 (The radical).** Formula (2) holds for \(K_H^d\), and the
two trivial-system contributions have perfect pairing after removing
this radical.

Put \(t=2d,\ q=t-2,\ r=2n+2-t\), allowing out-of-range groups to be
zero. By P, Theorem 3.4 and the proof of Theorem 3.6, the tautological
contributions in total degree \(t\) are
\[
\begin{array}{c|l}
 \text{base degree}&\text{contribution}\\ \hline
 0 &(A_n^t)^G,\ (B_n^t)^H\\
 2 &[D]\otimes(A_n^q)^G,\ \displaystyle\bigoplus_{a\ge2}L_a\otimes M_{n,a}^q .
\end{array}                                                       \tag{6}
\]
We use the Leray filtration, with no assertion that a splitting
preserves products. In particular the edge image consists of all global sections
in the first row. The second row is the symbol of the kernel of the
edge map on tautological classes. There is no higher filtration on that
kernel. The possible additional cohomology mentioned in P, Proposition
2.3, footnote 1, contributes no tautological summand in Theorem 3.4.

Here is also a local explanation of the boundary edge assertion.
In the ordered family the components of \(Y_n\) are indexed by subsets
\(I\subseteq [n]\) on the first side. Each is a product of the two
genus-one rational-tail fibres with a distinguished flag on each.
The local equation for the inverse image of the separating divisor
is the product of the smoothing parameters along the path between
the elliptic vertices. Indeed forgetting a bivalent rational bridge
multiplies the two smoothing parameters, up to a unit, by plumbing
at its two ends. Forgetting tails off the path leaves these node
parameters unchanged up to units. Thus all components occur once.
Ordering the elliptic ends distinguishes the cuts, since each intervening
stable rational subtree carries a marking. Write \(\widetilde Y_n\)
for the disjoint union of components. By purity in (3) and
[Deligne, *Théorie de Hodge III*, Proposition 8.2.5](https://www.numdam.org/item/PMIHES_1974__44__5_0.pdf),
\[
 H^k(Y_n)\hookrightarrow H^k(\widetilde Y_n)
   \rightrightarrows H^k(\widetilde Y_n\times_{Y_n}\widetilde Y_n)
 \tag{7}
\]
identifies the first group with the equalizer. The fibres are proper
with smooth normalization. Fixing the stabilized curve removes its
automorphisms, and the contracted marked rational trees have none.

On a transverse analytic disk through the split surface, the total
space is smooth by the local equation. In a sufficiently small
neighborhood, or taking the limit over shrinking disks, a class of
\((B_n^t)^H\) extends by proper base change and restricts to zero on a
nearby fibre. Its restriction over the punctured disk is then in the
coinvariants of \(H^{t-1}(F_n)\) by the circle exact sequence. It is
fixed by simultaneous inversion, while those coinvariants have sign
\(-1\) by the fibre description. Indeed the automorphism \(-1\) of
the abelian family acts over the disk by the Torelli identification
and acts on smooth curves by the hyperelliptic involution. Hence the
class comes from cohomology with supports, identified by duality with
\(H_{2n+2-t}(Y_n)\). By (7) this homology comes from the components.
The resulting map to \(H^t(Y_n)\) is component Gysin followed by
restriction. It varies equivariantly along \(D\), being given by
restriction to intersections and self-intersection by the component
normal bundles. Thus one may take \(H\)-invariant preimages by
semisimplicity. By P, Proposition 3.1(i), these come from tautological
classes on the two genus-one factors, and gluing gives the desired
global lifts. For the other edge summand use the smooth-fibre lifts
above and subtract any boundary discrepancy.

We now check the pairing. Evaluate in degree \(2n+2\) by
\(f_{n*}\) into \(H^2(S)=\mathbb Q[D]\). This is nonzero on the
socle by multiplying \(f_n^*[D]\) by a lift of the fibre point
class, so is an equivalent test. If a tautological class has nonzero
edge, its restriction to \(Y_n\) is nonzero by (3)–(4).
It is detected on some normalized component by (7). Fibre duality
on the components is perfect on monodromy invariants, again by
semisimplicity. A complementary invariant is a sum of products of
genus-one tautological lifts. Gluing them and using the projection
formula gives the nonzero fibre pairing times \([D]\), up to the
nonzero ordering factor. The component test has degree \(2n-t\)
before gluing. In particular it has edge supported on \(D\) after
gluing, which will detect every nonzero pure boundary edge.

For a class of filtration two only the edge of its partner can
contribute. Indeed cup and proper trace give a map on associated
graded groups induced by
\[
 R^q f_{n*}\mathbb Q\otimes R^r f_{n*}\mathbb Q
        \longrightarrow \mathbb Q(-n).
\]
Here \(q+r=2n\). This follows by applying ordinary truncation to cup
product and the relative trace \(Rf_{n*}\mathbb Q\to\mathbb Q[-2n](-n)\).
Higher filtration maps to zero on \(H^2(S)\). Any term supported on
\(D\) maps to zero as a sheaf map to a local system. The remaining
map is determined on the smooth locus, where it is fibre duality.
The \(A_n^r\) edge of any global test is \(G\)-invariant. Thus it annihilates all nontrivial
systems in the second row of (6), and detects the entire trivial part
there. This proves (2). It also explains perfection of the symmetric
part. The two full-support trivial pieces pair across the rows, and
the boundary edges pair perfectly with complementary boundary edges
by the component test. This last pairing is independent of changes
of lift by filtration two. Symmetry of dimensions alone would not
give this conclusion.

## The projection and all its multiplicities

**Lemma G3 (Transport).** Let \(s=2a\), \(m=2s\). For \(a\ge2\)
the \(V_{s,s}\) symbol of \(\Delta_{2,s}\) on \(X_m\) is nonzero.
Using \(Q_*(P^*(-)\,\alpha)\) as in (1) gives every vector of
\(L_a\otimes M_{n,a}^q\) separately.

Start on the \(s\)-fold fibre power of the universal abelian surface over \(S\).
Multiplication by two acts by \(2^j\) in fibre degree \(j\), so
distinct eigenvalues split Leray by fibre degree, as in
[D5](COMPACT_TYPE_DELTA.md). The product class is the push from the ordered
divisor of the product of the \(s\) first-elliptic point classes.
Its symbol on the unordered divisor, before Gysin, is
\[
       u^{\otimes s}+v^{\otimes s}\in(\wedge^2V)^{\otimes s}.
 \tag{8}
\]
Indeed each zero divisor is rigidified theta on the elliptic family
(\(\lambda_1=0\) there rationally), of fibre degree two.
The ordered trace adds the two choices. Gysin shifts base degree by
two with the indicated coefficient, since its Thom class comes from
the base and commutes with fibre projection.

First check radical membership, allowing arbitrary \(s\ge0\) for
this step. Write \(z_s\) for the fibre class of \(Z_s\).
On \(S\) we have \(2[D]=10\lambda_1\) in Chow. Indeed,
for \(s=0\) the ordered class is \(2[D]\) and its difference from
the projection vanishes by C, Theorem 52(i) and CLS, Theorem 2 at
\((2,0)\). By the projection formula the correction \(10\lambda_1 Z_s\)
is the push of \(2Z_s|_D\). Consequently the corrected tensor before
Gysin is
\[
               u^{\otimes s}+v^{\otimes s}-2z_s .
\]
All three terms have fibre degree \(2s\) under multiplication by two.
By C, Propositions 36 and 47, \(z_s\) pairs with every complementary
\(G\)-invariant just as \(u^{\otimes s}\) does. In fact invariant
cohomology on the abelian power is the cycle image of the tautological
ring of the polarized fibre, and Proposition 47 computes the projection
for that pairing. The same holds for \(v\) by swap. Since fibre duality
is perfect on invariants, the corrected tensor has zero trivial
projection.

It follows already that every Abel–Jacobi pullback of this difference
with integral rows of sum zero belongs to the genus-two radical.
It is tautological by C, Theorem 51. Pullback over \(S\) preserves the
Leray filtration, and on the full-support degree-two symbol acts by
the equivariant map on smooth fibres. It cannot create a trivial
constituent. Thus G2 applies, and the socle cycle isomorphism gives
the Chow assertion. In particular \(\Delta_{2,2}=0\) in Chow by
perfection at \((2,4)\). This recovers the genus-two vanishing in
C, Theorem 52(ii) without using its computation. For general \(s\)
the correction \(z_s\) itself is invariant, so only (8) matters for
the nontrivial projection.

Project each factor to \(W\), symmetrize and use (5). For even \(s>0\)
the result is
\[
                  2^{1-s}(u-v)^s\bmod\mathbf q .
 \tag{9}
\]
This is nonzero because the nondegenerate quadratic in five variables
cannot divide a power of a nonzero linear form. For \(a\ge2\)
P, Theorem 5.1 now gives a nonzero symbol on \(S\).

On \(F_m\) the Abel–Jacobi map factors through \(C_0^m\).
On one pair the degree-one pullback is \(h\mapsto h_1-h_2\).
In bidegree \((1,1)\) the pullback of \(h\wedge k\) is
\(-h\otimes k+k\otimes h\). This is injective on \(\wedge^2 V\),
and the all-ones Künneth projection is injective on the tensor product
in (8). Pullback from \(C_0^m\) to \(F_m\) is injective by degree one.
This proves detection in the **specified** full-support summand on
\(X_m\), by functoriality of Leray and projection to \(A_m^m\) in
(3). The map of coefficient sheaves to \(A_m^m\) is determined off
\(D\). The calculation before Gysin works also at \(a=1\).

At the first possible marking count \(m=2s\), all occurrences of
\(V_{s,s}\) come from \(V^{\otimes m}\), by the forest formula. Its multiplicity
module under permutation of labels is \(S^{(2^s)}\), as in PT,
Proposition 4.5 and Remark 4.6. Indeed, in a symplectic weight basis
a weight \((s,s)\) tensor can only use the two positive basis vectors.
The highest vectors there are the \(\mathrm{GL}_2\) highest vectors
of type \((s,s)\), since the remaining positive root operators kill
the positive plane. Schur–Weyl gives \(S^{(s,s)}\) and odd Künneth
degrees supply the sign twist. Thus permutations span the projected
multiplicity. For \(s=6\) the coefficient representation has dimension
140 by (5), and the marking multiplicity has dimension
\(\binom{12}{6}/7=132\) by the hook formula. For \(s=4\) the latter
is 14.

For all marking counts we need the following stronger correspondence
statement, including \(s=2\). Every equivariant map
\[
              T:A_m^m\longrightarrow A_n^q                       \tag{10}
\]
is induced on smooth fibres by \(Q_*(P^*(-)\,\alpha)\) with
\(\alpha\in R^{d+s-1}(X_{m+n})\). Fibre duality writes \(T\) as
a \(G\)-invariant Künneth class in \(A_m^m\otimes A_n^q\).
Pull this class back under
\[
                 F_{m+n}\longrightarrow F_m\times F_n .
\]
This map is proper of degree one, as seen on disjoint configurations.
The pullback is invariant and lifts to \(\alpha\) by PT. Its degree
is \(m+q=2(d+s-1)\). Projection formula and degree one give exactly
\(T\). This explains why diagonal and rational-tail classes on the
extra markings suffice even for multiplicities from blow-ups.

On Leray symbols the action on the full-support part in base degree
two is \(H^2(S,T)\). In detail, pullback over \(S\), cup with the
fixed class and the trace for \(Q\) compose to a derived map of
degree \(q-m\) between the two direct images on \(S\). Its map of
cohomology sheaves in degrees \(m,q\) is the stated correspondence
on the smooth locus. After projection to \(A_n^q\) there is no map
from a sheaf supported on \(D\), so this determines it everywhere.
Ordinary truncation gives the assertion on Leray, preserving the
base index. All maps (10) may therefore be used, in particular
ones zero on every other isotypic component. Semisimplicity and the
nonzero projected vector give every requested multiplicity vector.

Pullback, multiplication and pushforward preserve the radical by projection
formula and the change of socle degree. Together with G2 this proves
(1) in cohomology. The range in (1) follows from the weight bound on
\(A_n^q\).

## Lifting the rational-tail relations

Let \(J_n^d\subset R^d(X_n)\) be the span of pushforwards of
tautological products from the separating gluings of two genus-one
factors. This includes every stratum with two positive vertices by
cutting any edge on their path. The sum \(J_n\) is an ideal by
restriction to gluings and projection formula, and is preserved by
forgetful pullback. For the latter, adding a mark to a glued graph
sums the two choices of side with the pulled-back decorations, by
flatness of the universal curve.

**Lemma G4 (Tautological restriction).** Restriction to a smooth
fibre followed by cycle class induces
\[
             R^d(X_n)/J_n^d \ \simeq\ (A_n^{2d})^G .            \tag{11}
\]

Surjectivity was recalled above. First consider \(n\le6\).
CLS, Theorem 2 gives cycle injectivity here, including \(n=0\).
There is also a route avoiding the genus-two relation ranks. Use
[the stable comparison in Lemma 3](../../unpublished/compact-type-gorenstein/main.tex)
at seven marks. Pullback along each single forgetful map \(\pi\)
from \(j+1\) marks to \(j\) is injective in Chow since
\(\pi_*(\psi_{j+1}\pi^*x)=(2+j)x\). Thus a class with zero cycle
class vanishes after pullback to seven marks and hence already below.
Together with G2 this also gives perfection at \((2,4)\) as used in G3.

If smooth-fibre restriction vanishes, the remaining edge is a
boundary edge, lifted by gluings as in G2. Subtract these lifts.
In filtration two only the trivial term of (6) occurs since \(n<8\).
It is lifted by \(f_n^*[D]\) times smooth-fibre lifts, hence again
in \(J_n\). This proves (11) in the small range. The direct CLS route requires
no input at seven markings.

Now write \(D_I\) for the rational-tail divisor with labels
\(I\subseteq[n]\), \(|I|\ge2\), and set
\[
 K_i=\text{pullback of }\psi_i\text{ from }X_1,\qquad
 d_{ij}=\sum_{I\supseteq\{i,j\}}D_I .
\]
Thus \(d_{ij}\) is pulled back from the two-mark rational tail.
Modulo \(J_n\) the ring is generated by \(K_i,D_I\).
Indeed only graphs with one positive vertex need be considered.
Genus-zero decorations expand in boundary strata by the genus-zero
presentation (see CLS, §1.2 and Theorem 2). On the genus-two vertex
retain one representative label for each outgoing tail and all
labels on that vertex. Forgetting the others restricts to the
projection to the genus-two factor, with the representatives at
the attaching points. Thus its decorations lift on the ambient space.
The forgetful identities for \(\psi,\kappa\) express these lifts by
\(K_i,D_I\) and classes from \(X_0\) by successive application of
\(\psi_i=\pi^*\psi_i+D_{\{i,\mathrm{new}\}}\) and
\(\kappa_j=\pi^*\kappa_j+\psi_{\mathrm{new}}^j\) for \(j>0\).
Positive base classes vanish modulo \(J_n\) by the small case.
Undecorated rational-tail trees are intersections of their edge
divisors, by their independent node parameters.

On a smooth fibre \(K_i,d_{ij}\) are pulled back from canonical
classes and diagonals on \(C_0^n\). By [Tavakol (T), v1, Theorem
1.3 and Lemma 1.5](https://arxiv.org/pdf/1101.5242), all relations
of these classes on the power are generated on at most six labels.
More explicitly, with \(a_i=K_i/2,\ b_{ij}=d_{ij}-a_i-a_j\), they are
\[
 a_i^2=a_i b_{ij}=0,\qquad b_{ij}^2=-4a_i a_j,\qquad
 b_{ij}b_{ik}=a_i b_{jk},\qquad
 \sum_{\text{matchings of six labels}}\prod b_{ij}=0 .
 \tag{12}
\]
Indices in each pattern are distinct. T gives the presentation in
Chow and perfect pairing there, which gives the same presentation in
cohomology since the top product of points has degree one. Equivalently
the last relation is the symplectic Pfaffian with the Künneth signs.
Each relation in (12) holds modulo \(J_n\) by (11) on its own labels
and pullback. This step avoids assuming exactness of an arbitrary
tautological localization sequence.

For clarity we give the reduction for all remaining generators,
following the forest relations in T, §§3–4. Eliminate \(D_{\{i,j\}}\)
using \(d_{ij}\). Products with overlapping nonnested tails vanish.
On a factor \(D_I\), indices inside \(I\) become interchangeable in
\(K_i\) and in \(d_{ik}\) for \(k\notin I\), and \(d_{ij}=-K_i\)
there for \(i,j\in I\). Indeed forget down to the indicated marks.
In the last case the two-mark tail section has normal class minus
the cotangent class at the attachment, since the rational factor is
three-pointed. Hence a monomial in the remaining \(D_I\)'s gives
a forest, and its coefficient polynomial needs only one representative
per root, including singleton roots.

Let \(I\) have \(b\) children, counting singletons. Take one
representative in each child, and a tree on these \(b\) representatives
with edges \(e=\{i,j\}\). Then
\[
 \left(\prod_{\substack{J\text{ child of }I\\|J|>1}}D_J\right)
 \prod_{e}\left(d_{ij}-\sum_{L\supseteq I}D_L\right)=0.          \tag{13}
\]
To see this, expand each parenthesis as a sum of tails containing the
edge but missing some element of \(I\). A compatible selection must
contain both children met by each edge, by nesting with the child
divisors. Edges sharing a representative have intersecting tails.
Connectedness forces a single maximal selected tail containing all
children, a contradiction. Solving (13) for the term containing
\(D_I^{b-1}\) and the child factors reduces an excessive exponent
to terms using \(d_{ij}\) or strict supersets of \(I\). This terminates
by lexicographic descent of exponent vectors ordered by increasing
subset size, keeping \(d_{ij}\) as a coefficient. Recompute the forest
after each replacement.

The resulting span has the indexing bound in Li's
formula, with \(1\le e_I\le r_I-2\). For each forest and exponent
choice its coefficient dimension is at most the dimension of
\(H^{2d-2\sum e_I}(C_0^c)^G\) by (12) and PT, Proposition 4.1.
Adding these bounds gives \(\dim(A_n^{2d})^G\), proving (11).

## Relations on the separating boundary

**Lemma G5 (The missing Gysin relations).** For \(q=2d-2\) and
\(r=2n+2-2d\),
\[
 \dim J_n^d\le
 \dim H^r(Y_n)^H-\dim M_{n,1}^{q}.                             \tag{14}
\]

We give the construction for \(1\le d\le n+1\).
First there is a surjection
\[
               \Phi:(H^r(Y_n)^H)^\vee\twoheadrightarrow J_n^d .
 \tag{15}
\]
Here is the precise convention. On the ordered base take the sum over
all subsets \(I\) of the Chow groups of tautological products in
codimension \(d-1\) on
\[
  \mathcal M^{\rm ct}_{1,I\cup\{*\}}\times
  \mathcal M^{\rm ct}_{1,I^c\cup\{*'\}} .
\]
Take swap invariants. Such tuples map to \(J_n^d\) by **half** the
sum of the gluing pushes, still surjectively by averaging. This
convention works for \(n=0\) as well. A tuple \(z\) gives the functional
\[
            \beta\longmapsto
            \sum_I\int_{Y_{n,I}} z_I\,\beta|_{Y_{n,I}} ,         \tag{16}
\]
where \(Y_{n,I}\) is the corresponding component with the elliptic
curves fixed and classes are restricted to its fibre.

Indeed the space of tuples identifies with
\(H^{2d-2}(\widetilde Y_n)^H\) by P, Proposition 3.1(i), and
CLS, Theorem 2 in genus one. Use Künneth and separate invariants of
the two modular groups before swap. The same description applies
to intersections of two different components, with a genus-zero
factor inserted. Explicitly for \(I\subsetneq J\) the outside factors
carry \(I,J^c\) and their cut flags, and the middle factor is
\(\overline{\mathcal M}_{0,(J\setminus I)\cup\{*,*'\}}\).
Incomparable cuts are disjoint. The middle factor has all cohomology
tautological by Keel, as used in CLS. These product descriptions
include all further degenerations of the marked components.

Dualize (7), using Poincaré duality on its smooth component and
intersection terms and exactness of invariants. The resulting map
(16) is onto. Its kernel is spanned by invariant sums of differences
of the two pushes from double intersections in codimension \(d-2\)
on those intersections. The two ordered cuts in (7) allow both orientations. Exactness
of invariants gives invariant preimages in the direct sum of these
ordered terms, including when swap reverses the order.
To lift these relations to Chow, take the product lifts just described,
push to each component, then glue. Restriction to the fixed elliptic
fibres commutes with these pushes by proper base change for refined
intersection, since the families of components and intersections are
smooth over the ordered base. The component tuple is determined by
its fibre classes by genus-one injectivity. Both composites glue the
same three-vertex tree, so their difference vanishes in Chow after
push to \(X_n\). This proves the factorization (15). We have used
only relations which certainly hold, with no injectivity assumption
about \(J_n^d\).

### The four-mark relation before pushforward

Via (4) and smooth-fibre duality there is an injection
\[
 \iota:(A_n^q)^H\hookrightarrow (H^r(Y_n)^H)^\vee,\qquad
       w\longmapsto\left[\beta\mapsto
                    \int_{F_n}w\,\mathrm{sp}(\beta)\right].
 \tag{17}
\]
We show that \(\Phi\iota\) kills the entire \(V_{2,2}\) part.
The dimension of that fixed space is \(\dim M_{n,1}^{q}\) by (5).

Use the first four marks of \(X_{4+n}\) in two pairs, with \(P,Q\)
as in (1). Let \(b\) denote their Abel–Jacobi map to the second
power of the universal abelian surface, also writing \(b\) for the
map on \(X_4\). On the ordered separating base let \(U\) denote
the product of the two first-elliptic zero divisors and \(U'\) its
swap. Put
\[
 Z=\frac{1}{\kappa_{2,2}}
       \det\begin{pmatrix}\theta_1&\eta_{12}/2\\
                           \eta_{12}/2&\theta_2\end{pmatrix},
 \qquad \kappa_{2,2}=2(2+1/2)=5 .
\]
By C, Theorem 12 and §5.7 the subtracted term is \(10\lambda_1 Z\).
Using \(10\lambda_1=2[D]\) from G3, the boundary representative
of \(P^*\Delta_{2,2}\), in the half-sum convention, is the restriction
to each component of
\[
                        b^*(U+U'-2Z).                            \tag{18}
\]
To verify this identity, first push \(U\) along the ordered product
on the abelian powers. Its support map is obtained by base change
of the ordered divisor. Pulling back by \(b\) gives the ordered
inverse image of the divisor with the restricted insertions,
since the base divisor is Cartier and stays Cartier by flatness of \(f_{4+n}\).
Equivalently apply refined graph pullback, using Tor independence for
this divisor, and the projection formula for the line bundle insertions.
Its fundamental cycle is the sum of components with multiplicity
one by the local equation above. Summing \(U'\) gives the same push
as \(U\), by interchanging the sides. The half-sum of the \(-2Z\)
terms gives exactly the correction. On each component these insertions
are tautological products. A label across the cut is replaced by the
attaching flag in the elliptic difference. A difference of coincident
flags is zero as a map and has zero rigidified theta pullback.
For the remaining divisors use C, (59), or the genus-one diagonal
with the flag as origin.

Take \(\alpha\in R^{d+1}(X_{4+n})\) realizing (10) for \(m=4\).
Multiply (18) by \(\alpha\) and push on each side by forgetting the
first four marks, retaining the cut flags. This gives a tuple for
(16). Indeed stabilization commutes with gluing along the retained
flags, even if a bridge contracts, and each genus-one side with its
flag is stable. Its image under \(\Phi\) is
\[
           Q_*(\alpha P^*\Delta_{2,2})=0\quad\text{in Chow},       \tag{19}
\]
by the four-mark vanishing proved in G3.

The key point is the value of the tuple **before** (19). Identify
the cohomology of the abelian power over a transverse disk by parallel
transport, and write \(z\) for the fibre class of \(Z\). Put
\[
  w_0=b_{F_4}^*(u^{\otimes 2}+v^{\otimes 2}-2z)\in(A_4^4)^H .
\]
Then the functional is precisely \(\iota(Tw_0)\). For
\(\beta\in H^r(Y_n)^H\) the computation is
\[
\begin{aligned}
 (16)&=\int_{[Y_{4+n}]} b^*(U+U'-2Z)\,\alpha\,Q^*\beta\\
     &=\int_{F_{4+n}} P^*w_0\,\alpha|_{F_{4+n}}\,
                         Q^*\mathrm{sp}(\beta)\\
     &=\int_{F_n}T(w_0)\,\mathrm{sp}(\beta).
\end{aligned}                                                    \tag{20}
\]
For the first equality use fibrewise proper pushforward and projection
formula on the components. Each source component contributes once,
including when different cuts stabilize to the same target cut.
The first integral is evaluation on the sum of the component
fundamental classes. For the second equality, \(U+U'-2Z\) on the
split abelian fibre extends **topologically** over the disk by
smooth proper base change. Pull this extension back by \(b\).
The class \(\beta\) extends on a sufficiently small neighborhood by
proper base change, and \(\alpha\) already lives on the total space.
Integration of the product agrees on central and nearby fibres
because the relative trace to \(H^0\) of the disk evaluates on the fibre
fundamental cycles. Concretely, the fibres are Cartier divisors of
a smooth total space over the disk, and the Thom class of a base
point pulls back to their dual class with the divisor multiplicities.
The compactly supported point classes of the disk agree. This proves
the equality even though the elliptic splitting need not extend
algebraically. The last equality is (10).

By (8)–(9) and the all-ones Künneth projection, \(w_0\) has nonzero
\(V_{2,2}\) component. The subtraction is invariant under \(G\).
Take maps (10) supported only on \(V_{2,2}\). Their values on
\(w_0\) run over the entire fixed space of this type in \(A_n^q\).
Equations (19)–(20) and injectivity in (17) supply the claimed
number of independent relations in the source of (15). This proves
(14). Merely knowing that the Gysin map vanishes in cohomology
would not justify (19).

## Dimension comparison

By (4), semisimplicity, and the two dualities following (4),
\[
 \dim H^r(Y_n)^H
 =\dim(B_n^t)^H+\dim(A_n^q)^H
 =\dim(B_n^t)^H+\dim(A_n^q)^G
       +\sum_{a\ge1}\dim M_{n,a}^q .
\]
G4 adds \(\dim(A_n^t)^G\) to the bound in G5. Subtracting the
\(a=1\) term gives exactly \(\dim RH^t(X_n)\) by (6).
The cycle map onto this image must therefore be an isomorphism.
For \(d=0\) use the unit. Above \(n+1\) both (11) and the groups
on the normalized boundary vanish by fibre dimension. This proves
the cycle isomorphism of G1 and transports (1) from cohomology.

In particular (14) is an equality. Write \(U_n^q\) for the
\(H\)-fixed part of the \(V_{2,2}\)-isotypic summand of \(A_n^q\).
For \(1\le d\le n+1\) we have proved the exact sequence
\[
 0\longrightarrow U_n^q\xrightarrow{\iota}
 (H^r(Y_n)^H)^\vee\xrightarrow{\Phi}R^d(X_n)
 \longrightarrow (A_n^{2d})^G\longrightarrow0 .
\]
Indeed (11) gives the last kernel \(J_n^d\), (15) maps onto it,
and (19)–(20) account for the full dimension lost in (14). Thus
relations among the normalized separating tuples are generated by
the double-intersection differences and the transported four-mark
relations. This assertion concerns the tuples of actual tautological
classes on the products.

One can also check the count in (6) from below. The edge lifts of
G2 give its first row. Multiplying smooth-fibre lifts by \(f_n^*[D]\)
gives the trivial symbols of the second, and the projected classes in
G3 attain every other listed multiplicity. Together they reach the
Chow upper bound. In particular (21) below uses the Gysin **image**
for each type, even if its ambient cohomology is larger.

## Minimal generators on each space

**Corollary G8 (Minimal generators).**
Write \(K=\bigoplus_d K^d(X_n)\) and \(R_+=R^{>0}(X_n)\). Then \(J_nK=0\) and \(K^2=0\). As an
\(S_n\)-module the quotient \(K/R_+K\) in degree \(2a+1\) is
\[
 \operatorname{Ind}_{S_{4a}\times S_{n-4a}}^{S_n}
          \bigl(S^{(2^{2a})}\boxtimes\mathbf 1\bigr)
             \qquad(a\ge2,\ 4a\le n),                         \tag{21}
\]
and it vanishes in all remaining degrees. The noncrossing classes
in G1 give a basis of this quotient. The same holds in cohomology.

**How multiplication acts.** By the cycle isomorphism work in
cohomology and call the \(a\)-summand of (2) \(K_a\).
Multiplication of a class in \(K_a\) by \(x\in R\) acts on its
symbol by cup product with \(x|_{F_n}\). Indeed the source is
in filtration two, so only the edge of \(x\) enters. A sheaf
supported on \(D\) has zero map to the full-support local system
in the target. The remaining map is determined on the smooth
locus, and there is no higher tautological filtration by (6).
In particular the action factors through (11) and preserves each
type \(a\). This proves \(J_nK=0\), and \(K\subseteq J_n\) gives
\(K^2=0\).

**Generation from the first degree of a type.** Fix \(s=2a\),
\(m=2s\) and \(U=V_{s,s}\). We show that all copies of \(U\) in
\(A_n^q\) come from copies in \(V^{\otimes m}\) on \(m\) distinct
labels by multiplication with smooth-fibre invariants. By the proof
of PT, Proposition 4.2, \(H^*(F_n)\) is generated over \(H^*(C_0^n)\)
by invariant rational-tail divisors. In degree \(q\) this gives a
surjection from a sum of shifted copies of \(H^*(C_0^n)\), one per
divisor monomial of bounded degree. Semisimplicity lifts any map from
\(U\) through it. Remove the point and unit factors from each Künneth
term. It remains to produce the maps \(U\to V^{\otimes k}\).
Only even \(k\) occur since \(q\) and the removed degrees are even.

Fix a copy \(U\hookrightarrow V^{\otimes m}\) and extend such a map
to \(V^{\otimes m}\) by semisimplicity. Identify \(V^\vee\) with
\(V\) by the polarization. The resulting invariant tensors are spanned
by pairings of all \(m+k\) positions. Indeed project PT, Proposition
4.1 on \(C_0^{m+k}\) to the all-ones Künneth summand. A monomial in
\((m+k)/2\) point or diagonal classes can touch all positions only
by using disjoint diagonals. Their projections are the pairing
tensors, up to Künneth signs. Pairing two inputs kills \(U\), since
\(V^{\otimes(m-2)}\) cannot contain weight of size \(m\).
Each surviving diagram sends the \(m\) inputs to distinct output
labels and inserts \(b_{ij}\) from (12) on the other pairs.
The point, diagonal and tail multipliers all lift by (11).
The forgetful maps on the fibres commute with projection to the
curve powers, so these labelled insertions are precisely pullbacks
followed by multiplication.

In the first possible degree \(q=m\), all \(m\) units of cohomological
degree must go to odd factors. The copies therefore come from
\(m\)-subsets of labels, with no tail or point multiplier. They are
independent by the Künneth decomposition and the degree-one map
\(F_n\to C_0^n\). On each subset G3 gives \(S^{(2^s)}\).
All later degrees use positive-degree multipliers, and earlier
degrees contain no copy of this type. Since multiplication preserves
type, this proves (21).

**Choosing actual classes.** On one \(m\)-subset G3 gives a nonzero
type-\(a\) vector for the reference matching. Fixing a basis of \(L_a\)
and a highest vector in \(U\) identifies this multiplicity vector with
a highest-weight tensor, equivariantly for permutations. In the
highest-weight model of G3 write \(x,y\) for the two positive basis vectors.
Swapping the ends of a pair fixes the class. In fact it negates
one Abel–Jacobi coordinate, preserving the zero insertion and
conjugating the determinant matrix by a diagonal sign. The odd
Künneth sign therefore forces antisymmetry on the corresponding
two tensor positions. As \(\bigwedge^2\langle x,y\rangle\) is a
line, the vector for a matching is proportional, with nonzero
scalar, to
\[
                     \prod_{\{i,j\}\in M,\ i<j}(x_i y_j-y_i x_j).
\]
In lexicographic order with \(x>y\), the leading word puts \(x\)
at the left endpoints. For a noncrossing matching the word recovers
every pair, since each right endpoint closes the last unmatched
left endpoint. The words are the balanced words with no prefix
having more right than left endpoints. Reflection up to the first
bad prefix gives their count
\(\binom{2s}s-\binom{2s}{s-1}=\binom{2s}s/(s+1)\), exactly the
dimension from G3. Thus these projections form a basis. Lower types
in \(\Delta_M\) already lie in \(R_+K\) in this degree.
Lifting the basis generates \(K\) by induction on degree, and
removing any member loses a basis vector. This finishes G1.

**Which pairings fail?** The range in (1) is exact for each type.
For \(2a+1\le d\le n+1-2a\), take \(4a\) odd factors and
\(d-1-2a\) point factors on distinct labels. When \(4a\le n\)
this realizes at least
\[
 \frac{\binom{4a}{2a}}{2a+1}\binom n{4a}
                         \binom{n-4a}{d-1-2a}
\]
copies, already on the curve power. Taking \(a=2\) gives precisely
the claimed total support. In particular both radicals of the pairing
in degrees \(i,n+1-i\) vanish for \(i\le3\). For \(i=4\) the left
radical vanishes and the right has dimension \(14\binom n8\), by
duality \(A_n^{2n-8}\simeq (A_n^8)^\vee\) up to twist.
This proves the genus-two case of CLS, Conjecture 3 in both theories,
for pairs in range.

## Twelve markings

**Corollary G6 (Dimensions).** The nonzero entries of (2) for
\(n=12\) have the following dimensions.

| Codimension | \(V_{4,4}\) contribution | \(V_{6,6}\) contribution | Total |
|---:|---:|---:|---:|
| 5 | 6930 | 0 | 6930 |
| 6 | 261558 | 0 | 261558 |
| 7 | 816453 | 132 | 816585 |
| 8 | 261558 | 0 | 261558 |
| 9 | 6930 | 0 | 6930 |

Thus the \(816\,585\)-dimensional kernel in degree seven requires
only 132 new generators. The other \(816\,453\) dimensions come
from multiplying the \(6930=14\binom{12}8\) degree-five generators.

Here is a direct count. For a forest with \(c\) roots and total
decoration \(e\), take \(k\) odd factors and \(p=d-1-e-k/2\) point
factors in \(H^*(C_0^c)\). Its contribution for \(a\) is
\[
 \binom ck\binom{c-k}p
 [V^{\otimes k}:V_{2a,2a}]
\]
summed over even \(4a\le k\le c\), with impossible choices zero.
For \(c\ge8\) the forest counts by \(c\), using \(x\) to record \(e\),
are
\[
 12:\ 1,\qquad 10:\ 220x,\qquad 9:\ 495(x+x^2),\qquad
 8:\ 792(x+x^2+x^3)+(9240+7920)x^2 .
\]
Indeed an internal vertex reduces the root count by its number of
children minus one, at least two. Besides the single vertices there
are only disjoint triples and a triple inside a five-set. Their counts
are \(\binom{12}3\binom93/2\) and \(\binom{12}5\binom53\).

For \(a=2\) and \(k=8,10,12\) the tensor multiplicities are respectively
\(14,330,5445\). For example multiply the tensor character by the
Weyl denominator and extract weight \((6,5)=(4,4)+(2,1)\).
For each signed permutation \(w\) put
\((i,j)=(6,5)-w(2,1)\) and sum
\[
 \det(w)\binom{k}{(k+i+j)/2}\binom{k}{(k+i-j)/2}.
\]
This follows because a weight step in \(V\) changes the sum and
difference independently by one in absolute value. For \(k=12\)
the sum is \(60984-9504-495-52272+792+5940=5445\).
For \(a=3\) only the all-singleton forest and \(k=12\) contribute,
as in G3. Substitution gives the table. The symmetry here exchanges
\(d\) and \(n+2-d\), one degree beyond the socle reflection.

The [dimension checker](check_genus_two_gorenstein_kernel.py) counts
labelled forests recursively by the tree containing label one.
It tensors by \(V\) by adding any of its four weights that keeps the
result dominant. Indeed multiplying the Weyl alternating numerator
by the character of \(V\) adds the four steps to the shifted weight,
and a step out of the dominant region for the unshifted weight gives
a singular shifted weight whose alternating numerator vanishes. An internal run with CPython 3.12.3 from
the repository root used

```sh
python3 research/arithmetic/check_genus_two_gorenstein_kernel.py
python3 research/arithmetic/check_genus_two_gorenstein_kernel.py 12
```

The checker also enumerates all 105 and 10,395 perfect matchings on
eight and twelve labels. It rejects crossings and expands each remaining
bracket product as a signed sum of binary words. The 14 and 132 leading
words are distinct within each size. The test compares these counts
times the number of subsets with the first degree of each type in
the forest calculation and checks the exact degree support.

The integer checks through twelve marks passed, including the empty
range through seven, the \(S^{(2^4)}\) defect of dimension 14 at eight
(compare P, Table 2), and the displayed twelve-mark table. The checks
include tensor dimensions, degree symmetry, excluded binary vertices
and rejection of negative arity. These calculations test the
multiplicities and leading words only. The proof for all \(n\) uses no finite
cutoff.

## Scope of verification

This is an internal written proof. The small-marking input is CLS,
Theorem 2, including its computational part, used only in genera zero
and one and in genus two through six markings. No relation-rank
calculation from that paper has been replayed here. G4 gives an
alternative for the genus-two input. The geometric comparisons to
check independently are the edge and trace in G2,
the full-support projection in G3, the lift modulo \(J_n\) in G4,
the normalization, double intersections and specialization in
(15)–(20), and the passage from equivariant maps to actual labelled
multipliers in (21). No identification of all Chow groups with cohomology,
completeness of 3-spin relations, or generation in other genera is
asserted.
