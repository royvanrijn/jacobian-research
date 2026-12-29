# Pairs of vectors in scaled copies of E8

Can two vectors in a common scaled lattice detect an obstruction to a
spherical 8-design? There are three different answers.

* Fix the inner product. Every polynomial pair sum through total degree
  eleven reduces to a single-vector sum. At degree twelve even two of
  Davidson's smallest covers give different answers.
* The two pure \(D_4\) shells already distinguish covers by **counts**.
  Their joint angular sums have explicit formulas. The design would
  require cancellation between blocks with quite different fourth moments.
* For all sufficiently large primes the measured counts are compatible
  with the design equations **if positive rational weights on the actual
  blocks are allowed**. This holds even with the branch labels, the pure
  angular data and the degree-twelve example retained. The weights can
  be taken within \(O(1/p)\) of one. They may change the multiplicities
  of individual vectors. The result covers the full family and all
  six-parameter covers. For the smallest covers it applies in most
  bases. The unweighted prime-shell question remains open.

## The covers and the normalization

Use \(L=E_8\), \(Q(x)=(x,x)/2\), \(X_n=\{x\in L:Q(x)=n\}\) and
the [splittings, harmonic \(H\), branch and angular measurements of E1–E3](LEHMER_E8_INCIDENCES.md).
In particular \(|X_p|=240(1+p^3)\) for primes, the shells are spherical
7-designs after rescaling, and \(X_p\) is an 8-design exactly when
\(\tau(p)=0\). Throughout, \(p\) is an odd prime.

[Davidson, version 1, §§4–7 and Appendix A](https://hexagonmath.org/pdf/2612.10147v1)
gives the following construction. In the split space \(L/pL\), take a
maximal totally singular four-space \(W\). Its inverse image \(M_W\)
is an index \(p^4\) lattice with \(p\mid Q\) throughout. Dividing the
form by \(p\) gives an even unimodular lattice of rank eight. By his
Proposition 10 it is isometric to \(L\). Thus
\[
 R_W=X_p\cap M_W=B_W X_1,\qquad B_W^t B_W=pI.
\]
We call \(R_W\) a block. The maximal singular spaces are also called
generators. Their two orbits under the special orthogonal group are
the rulings, as recalled in P6. Choose \(B_W\) proper (positive determinant),
using a root reflection on the right if necessary. Write \(U_W=B_W/\sqrt p\).

In hyperbolic coordinates \(Q(u,v)=u^tv\), take the graphs \(v=Tu\)
for alternating \(4\times4\) matrices and the vertical \(W_\infty\)
given by \(u=0\). In the four-parameter family take a coset of
\[
 \mathcal T=\left\{
 \begin{pmatrix}aJ&D\\-D^t&bJ\end{pmatrix}:
 a,b\in\mathbb F_p,\ D\in\langle I,C\rangle\right\},
 \qquad J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},
\]
where \(C\) has irreducible characteristic polynomial over \(\mathbb F_p\).
For a family \(\mathcal F\) let \(c\) be the number of occurrences of
each \(x\in X_p\). No such vector lies in \(pL\). Davidson's Lemma 7
and Propositions 8–9 give the table.

| Family | Members with multiplicity | \(c\) |
|---|---|---:|
| \(\mathcal I\) | All maximal singular spaces | \(2(p+1)(p^2+1)\) |
| \(\mathcal G\) | All \(p^6\) graphs and \(p^3\) vertical copies | \(p^3\) |
| \(\mathcal F_i\) | The \(p^4\) graphs in coset \(i\) and \(p\) vertical copies | \(p\) |

Indeed for \(u\ne0\) the evaluation map on \(\mathcal T\) surjects
onto \(u^\perp\). In two-coordinate blocks \(u=(x,y)\), when both
parts are nonzero, \(x^tDy\) can be prescribed since \(D\mapsto Dy\)
is bijective. The two remaining perpendicular components are supplied
by \(aJx,bJy\). When one part vanishes use the same bijection or its
transpose and one free scalar. The full alternating space therefore
also surjects. For \(\mathcal I\), the number in split dimension
\(2r\) is \(\prod_{j=0}^{r-1}(1+p^j)\) by counting through a singular
line and passing to its perpendicular quotient. In particular
\(|\mathcal F|=c(1+p^3)\) and the \(p^2\) smaller families together
make \(\mathcal G\).

Use **ordered** pairs and divide the sum over blocks by \(c\). This
normalization gives the same answer for all covers on single-vector
sums by Proposition 9. Davidson explicitly limits the identity to
that setting. The next calculation shows how far it extends.

## The first polynomial distinction

**Proposition P1 (Angle slices).**
For \(m\in\{0,\pm1,\pm2\}\) form
\[
 \frac1c\sum_{W\in\mathcal F}
   \sum_{\substack{x,y\in R_W\\(x,y)=mp}} f(x)g(y).
 \tag{1}
\]
If \(g\) has degree at most five, this equals
\(\sum_{x\in X_p} f(x)T_mg(x)\) for an operator independent of the cover,
with \(\deg T_mg\le\deg g\) on the sphere. The mark \(f\) is arbitrary.
By exchange and linearity all polynomial tests of total degree at most
eleven reduce to single-vector moments of no higher degree. Through
degree eight a hypothetical design therefore gives precisely the
spherical integral of the reduced polynomial times the shell size.

Indeed for \(m=\pm2\) use \(g(\pm x)\). Otherwise use \(t=(x,y)/p\)
and \(l_0=1-t^2,\ l_{\pm1}=(t^2\pm t)/2\). These interpolate at
\(0,\pm1\), the only other inner products since \(R_W/\sqrt p\)
is a root system. The sum over partners of \(x\) is
\[
 240\int l_m((x,y)/p)g(y)\,d\omega_p(y)
       -l_m(2)g(x)-l_m(-2)g(-x),
\]
where \(\omega_p\) is probability on \(Q=p\). The block 7-design
applies because the integrand has degree at most seven in \(y\).
The integral has degree at most two in \(x\), constant for constant
\(g\) by rotation invariance and at most linear for linear \(g\) by
parity. This proves P1. The row counts are \(126,56,56,1,1\)
at \(0,1,-1,2,-2\). In particular one may use the branch indicator
or a pure angular weight for \(f\), but a design need not evaluate
the resulting nonpolynomial mark.

**Proposition P2 (Sharpness at six plus six).**
Put \(s=Q(x_A)-Q(x_B)\) in the standard splitting and
\(g(x)=(7s^3-3Q(x)^2s)/2\). It is harmonic by \(\Delta s^3=12 Qs\) and \(\Delta(Q^2s)=28 Qs\).
At \(p=3\) write
\(u=x_A+Dx_B,\ v=x_A-Dx_B\) modulo three with
\(D=\operatorname{diag}(D_0,D_0)\),
\(D_0=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\).
Here \(u^tv=2Q(x)\) modulo three, a harmless common scalar for
singularity. Use \(C=-J\) and add
\(\left(\begin{smallmatrix}e&h\\0&0\end{smallmatrix}\right)\)
to the off-diagonal matrix in \(\mathcal T\), adjusting the opposite
block by negative transpose. The nine shifts give distinct cosets.
For \(f=g,\ m=0\), the sums **before** division by three are

| \((e,h)\) | sum |
|---|---:|
| \((0,0)\) | −36578304 |
| exactly one nonzero entry | −26417664 |
| both entries nonzero | −25401600 |

There is a useful interpretation. On the unit sphere write
\(z=x/\sqrt{2p}\), \(J_0=\operatorname{diag}(I_4,-I_4)\),
\(t=z^tJ_0z=s/p\), \(q(z)=7t^3-3t\),
\(M_W'=\sum_{z}q(z)zz^t\) and \(S_W=\sum_{x\in R_W}H(x)/p^4\).
Here and below sums over \(z\) in a block are over its 240 unit vectors.
Then
\[
 \sum_{z\perp w}q(z)q(w)=6\sum_z q(z)^2-4\|M_W'\|_F^2,\qquad
 \langle J_0,M_W'\rangle=\tfrac83 S_W.                         \tag{2}
\]
For the first identity use
\(1_{z\perp w}=1-4(z,w)^2+3\,1_{w=\pm z}\) and \(\sum q=0\).
For the second use \(\sum t^2=48\) by the 7-design and
\(H/p^4=(21t^4-14t^2+1)/8\).
An 8-design would give \(\sum_W M_W'=0\) by spherical integration
of a harmonic sextic times a quadratic. The squared norms in (2)
measure variation between blocks and can be positive under that equation.

## Which pairs occur in the full family

There is a direct count on the remaining prime progression. Take
\(p\equiv-1\bmod12\). This includes any prime zero left by E1's
progression, since [the even half-norm formula (2)](LEHMER_E8_INCIDENCES.md#what-the-design-would-require)
gives \(\tau(p)\equiv p^4(p+1)\bmod3\). For \(m=0,\pm1\), every
shell pair with \((x,y)=mp\) spans a singular plane modulo \(p\).
Indeed if \(y=\lambda x+pw\) with an integer lift \(\lambda\), then
\[
           1-m\lambda+\lambda^2=pQ(w).
\]
For \(m=0\) a root modulo \(p\) would have order four. For the other
two cases one of \(\lambda,-\lambda\) would have order three. Both
are impossible. Thus the plane count used in (3) below applies to
**all** these pairs. The normalized full-family sum (1) is exactly the
unrestricted shell sum at that angle divided by \(p^2+1\), even with
arbitrary marks. By P1 each \(x\) has \(126(p^2+1)\) orthogonal
partners and \(56(p^2+1)\) at each of the other two angles in \(X_p\).
For a labelled test one must still determine which of these partners
carry the requested labels.

## The two pure shells

**Proposition P3 (Mixed angular counts).**
Let \(A_p,B_p\) be the vectors of \(X_p\) supported on the first
or the second \(D_4\) alone.
In (1) at \(m=0\) take \(f,g\) supported on \(A_p,B_p\) with sums \(F,G\).
All such pairs are orthogonal. Choose hyperbolic coordinates separately
on each \(D_4\) modulo \(p\), so the two-coordinate parts of \(u,v\)
belong respectively to the two summands. Let \(F_\infty,G_\infty\)
be the sums on the vertical block. Then the mixed sums are
\[
 \begin{array}{c|c|c}
  &\text{arbitrary marks}&\text{two indicators}\\ \hline
 \mathcal I& FG/(p^2+1)&576(p+1)^2/(p^2+1)\\
 \mathcal F_0\ \text{(unshifted)}
  &(F-F_\infty)(G-G_\infty)/p+F_\infty G_\infty&576(p+1).
 \end{array}                                                     \tag{3}
\]
For the two angular marks in E1 one can take
\(F=-96C_p,\ G=80D_p\) in (3), with the corresponding restricted
sums over just 24 vectors for the vertical terms.

The reduction splits since the glue has index four, and each summand
is hyperbolic by the four-coordinate construction in Davidson's Lemma 6.
Two pure vectors on opposite sides span a singular plane modulo \(p\).
The perpendicular quotient has split dimension four, giving \(2(p+1)\)
common blocks in \(\mathcal I\). In \(\mathcal F_0\) a nonzero
off-diagonal matrix is invertible, excluding both pure shells from
that graph. At zero off-diagonal matrix the graphs are products of
two singular planes indexed independently by \(a,b\). Each side's
\(p\) graph planes and its vertical plane partition its nonzero
singular vectors, since \(v_A\perp u_A\) determines the unique scalar
if \(u_A\ne0\), and likewise in the second summand.
This proves the formulas for arbitrary marks.

Each maximal singular plane in either summand contains exactly 24 pure shell vectors
upon inverse image. Indeed it can be paired with any maximal singular
plane of the opposite summand. In that block the total number of pure
vectors is at most 48 by \(\sum t^2=48\). In each summand the average
per plane is 24, by Jacobi's \(24(p+1)\) from E3 and the partition
just proved for a ruling (the other ruling is obtained by swapping one
hyperbolic pair). Thus every product of planes attains 48 and each plane attains
24. This proves the indicator column. On these blocks all remaining
vectors have \(t=0\), so \(S_W=72\).

In particular a prime zero would require a definite amount of
variation. In the adapted \(\mathcal F_0\) the \(p^2+p\) product
occurrences have fraction \(\rho=(p+1)/(p^3+1)\). The other blocks
must average \(-72/[p(p-1)]\) in \(S_W\), since the mean over the
whole cover is \(72\tau(p)/(p^4(1+p^3))\). By Cauchy–Schwarz in (2),
\[
 \operatorname{avg}_W\|M_W'\|_F^2\ \ge \tfrac89\operatorname{avg}_W S_W^2\ \ge\ 4608\,\rho/(1-\rho).
 \tag{4}
\]
The mean requirement alone is inside the elementary range
\(-144/5\le S_W\le72\) from \(48^2/240\le\sum t^4\le48\).
The distinct counts in (3) cannot be equated to get a contradiction.

## What the joint counts can exclude

We test the linear equations on the original blocks. Give \(W\) a weight
\(w_W\), applied once per occurrence to all its vectors and to all its
ordered pairs. The original weights are one. A preserved sum means
exact equality to the original sum, with no change of normalization.

**Theorem P4 (Weighted compatibility).**
Fix the matrix \(C\) for each odd prime before choosing a basis.
For all sufficiently large primes and any hyperbolic basis, there
are positive rational weights \(w_W=1+O(p^{-1})\) satisfying the following conditions for
both \(\mathcal I\) and \(\mathcal G\). For a fraction \(1-O(p^{-2})\)
of hyperbolic bases the same choice of weights can satisfy them
simultaneously for these families and all \(p^2\) families
\(\mathcal F_i\) in that basis. The weights may depend on the basis.

1. The weighted average of the blocks is a spherical 8-design.
   In fact every harmonic octic sums to zero separately on each
   residue modulo \(2L\). Thus the four glue sums of \(H\) vanish
   separately for every splitting.
2. Total mass and every ordered pair sum at fixed inner product with
   both residues modulo \(4L\) prescribed and a polynomial of total
   degree at most seven are preserved. In particular all joint branch
   counts of E3 are preserved when \(p\equiv3\bmod4\), including
   simultaneous labels for different splittings on either vector.
3. Every block meeting a pure shell in **any** of the 1575 splittings
   keeps weight one. Thus all correlations with at least one mark
   supported there, including \(P_6,P_8\) in E1, are preserved even
   with an arbitrary second mark.
4. The unlabelled orthogonal sextic product in P2 for the standard
   splitting is preserved as well.

The separate mod-two harmonic conditions here are imposed in the
construction. The shell criterion itself concerns the global sum.
The assertion about most bases does not single out the adapted
four-parameter family of P3.

The idea is to vary rotations within a single large residue class of
frames. On that class the branch labels are fixed. The octic sums are
linearly independent of the lower moments and of the one higher
correlation retained here, after removing any internal dependencies
among the octics. We first prove the distribution needed for this
linear algebra.

### Rotations with a prescribed residue

**Lemma P5 (Rotation averages).**
Take either ruling of maximal singular
spaces. For each \(W\) sample its proper frames \(B_W\) uniformly,
modulo sign. Put
\[
 S=SO(8)/\{\pm I\},\quad \Delta=\operatorname{Aut}^+(L)/\{\pm I\},
 \quad \mathcal D=\operatorname{GL}(L/4L)/\{\pm I\},\quad d_W=[B_W\bmod4].
\]
For every fixed even polynomial \(P\) in the entries of \(U_W\)
and \(d\in \mathcal D\),
\[
 \operatorname{avg}_{W,\mathrm{frame}}
  1_{d_W=d}\left(P(U_W)-\int_S P\right)=O_P(p^{-1}),              \tag{5}
\]
where the integral uses Haar probability. The estimate is absolute,
without division by the mass of the residue.

We adapt the matrix-coefficient method in
[Chenevier, §6, Proposition 6.5 and the second proof of Theorem 6.3](https://arxiv.org/pdf/2104.06846).
That proposition treats the isometry double coset of a Kneser neighbor.
Here the local group must allow multiplier \(p\), and the real
rotation and finite residue both enter the representation.

Use the split adjoint group
\(G=\operatorname{PGSO}(L\otimes\mathbb Q_p)\), the proper similitudes modulo scalars,
and the hyperspecial compact \(K\) stabilizing the homothety class of
\(L_p\). Indeed in hyperbolic coordinates this is the image of the
integral proper similitudes of unit multiplier (meaning a \(p\)-adic
unit). The split adjoint integral group has these points since a
projective matrix over the local ring lifts up to a unit scalar.
Hyperbolic coordinates exist integrally by lifting a split basis modulo
the odd prime. One can successively correct the Gram matrix modulo
\(p^{j+1}\) from modulo \(p^j\) since
\(X\mapsto X^tJ_*+J_*X\) surjects onto symmetric matrices for a nonsingular
symmetric \(J_*\). Likewise proper isometries modulo \(p\) lift to \(K\).

Take \(\Gamma\) to be the projective proper rational similitudes
preserving \(L[1/p]\). Then \(G=\Gamma K\) and \(\Gamma\cap K=\Delta\).
For the former, represent \(g\in G\) by a similitude with multiplier
\(p^n\) times a unit. Patch \(gL_p\) to \(L\) at every other prime, by
intersecting with \(L[1/p]\). Scaling the form by \(p^{-n}\) gives
an even unimodular lattice, as can be checked locally. Uniqueness of
\(E_8\) gives a rational similitude of multiplier \(p^n\) from \(L\)
to this lattice, proper after a root reflection if necessary. It represents
\(gK\). The intersection assertion follows by taking a representative
stabilizing \(L_p\) as well (multiply by a power of \(p\)), hence
preserving \(L\). Thus \(\Gamma\) is discrete and cocompact.

The normalized real image of \(\Gamma\) is dense in \(S\).
For \(p>4\) take \(x\in X_p\) and a root \(r\) pairing nontrivially
with \(x\). The product of their reflections belongs to \(\Gamma\).
Twice the cosine of its rotation angle is
\((x,r)^2/p-2\), a nonintegral rational since \(0<|(x,r)|\le2\sqrt p<p\).
A finite-order rotation would give an algebraic integer here, so the
rotation has infinite order. The closure has nonzero Lie algebra, stable
under even coordinate sign changes and even permutations. The coordinate
bivectors have distinct characters under those signs and the permutations
act transitively on their lines. So the Lie algebra is all of
\(\mathfrak{so}_8\), giving density by connectedness.

Use [Oh, Theorem 1.1 and Remark (1), pp. 2–3, proof in §§5.5–5.7](https://gauss.math.yale.edu/~ho2/doc/mat.pdf#page=2).
Here \(G\) is split of type \(D_4\) in characteristic zero and
\(G^+\), generated by split unipotent subgroups, is open normal of finite
index. For openness, the root subgroups generate the coroot tori by the
rank-one identity in \(SL_2\). The coroots span a finite-index sublattice
in the torus cocharacters, so their images contain an open subgroup
of the torus (the fourth powers suffice in type \(D_4\)).
The product of opposite unipotents and this open subgroup contains
a neighborhood of the identity by the big cell.

A representative preserving \(L[1/p]\) is unique up to \(\pm p^j\).
Consequently both the normalized real rotation \(\gamma_\infty\)
and the reduction \(\gamma_4\in \mathcal D\) are well-defined homomorphisms
on \(\Gamma\), since \(p\equiv\pm1\bmod4\). For any nontrivial
irreducible unitary representation \(\sigma\) of \(S\) and a finite
unitary representation \(\eta\) of \(\mathcal D\), set
\(\pi(\gamma)=\sigma(\gamma_\infty)\otimes\eta(\gamma_4)\).
Use the unitary induced representation on sections
\(f(\gamma g)=\pi(\gamma)f(g)\) with normalized square integral over
\(\Gamma\backslash G\). Right translation \(R_a f(g)=f(ga)\)
is unitary since the semisimple group is unimodular, and
\(R_a R_b=R_{ab}\). There are no nonzero \(G^+\)-fixed sections.
Such a section would be constant almost everywhere on each right
coset of the open normal subgroup, with values fixed by
\(\Gamma\cap G^+\cap\ker(\gamma\mapsto\gamma_4)\). This subgroup has
finite index in \(\Gamma\), so its real image is still dense by
connectedness of \(S\). Its invariants vanish by the choice of \(\sigma\).

For \(\Delta\)-fixed vectors \(v,w\) in \(\pi\), the right \(K\)-fixed
sections \(f_v(\gamma k)=\pi(\gamma)v\) have norm \(\|v\|\). For
\(a=\operatorname{diag}(I_4,pI_4)\) in hyperbolic coordinates,
\[
 \langle R_a f_v,f_w\rangle
 =\int_K\langle f_v(ka),w\rangle\,dk
 =\operatorname{avg}_{W,\mathrm{frame}}
     \langle(\sigma(U_W)\otimes\eta(d_W))v,w\rangle .
\]
Indeed \(kaL_p\) runs uniformly through the inverse images in one
ruling. The lifted special orthogonal group is transitive there as
shown below, and a unit proper similitude preserves the ruling
(factor off \(\operatorname{diag}(I_4,\mu I_4)\) fixing the first
generator). The patching construction gives \(ka=\gamma k'\)
with \(\gamma\) represented by \(B_W\). Interchanging one hyperbolic
pair in the definition of \(a\) gives the other ruling.

The split rank is four and the adjoint group is simple. Choose positive
roots with \(a\) dominant. The two roots on disjoint pairs \(12,34\),
with characters \(t_it_j/\mu\) or their inverses for torus entries
\(t_i,\mu/t_i\), have valuations of absolute value one. Their sum
and difference are not roots. Transport these choices under the swap
for the second ruling. Oh's bound for this strongly orthogonal system
has two factors \(2\sqrt p/(p+1)\), with compact-orbit dimensions
and index factor one since the sections are \(K\)-fixed and \(a\)
is in the chamber itself. Thus the coefficient is bounded by
\(4\|v\|\|w\|/p\).

The frame distribution on a ruling is invariant on both sides by
\(\Delta\), so general vectors project to the fixed space in this
average. The finite regular representation supplies the residue
indicators. Even polynomials are coefficients of sums of even tensor
powers of the standard representation, which descend to \(S\).
Removing the Haar mean removes the trivial summands. This proves (5).

### Passing to the small covers

**Lemma P6 (Simultaneous sampling).**
For any fixed finite list of bounded real tests on a ruling and any
fixed positive tolerance, the
averages on all \(p^2\) graph cosets approximate their ruling averages
within that tolerance outside a fraction \(O(p^{-2})\) of hyperbolic
bases. The tests may vary with \(p\) with uniform bounds.

The six-parameter average differs from its
ruling by \(O(1/p)\) on bounded functions since the \(p^6\) graphs
are distinct and the ruling has
\(N=(p+1)(p^2+1)(p^3+1)\) members. For one four-parameter coset and
a uniform basis change in \(SO_8(\mathbb F_p)\), the variance of the
average over its \(p^4\) graphs is \(O(p^{-4})\) for any uniformly bounded
test on that ruling.

To see this, recall why ordered pairs in a ruling have three orbits indexed
by intersection dimension \(4,2,0\). Adapt a hyperbolic basis to the first
generator by choosing a basis and a dual isotropic complement. A second
generator meeting it in dimension \(j\) can be carried to the span of
\(e_1,\ldots,e_j,f_{j+1},\ldots,f_4\) by an isometry fixing the first.
Indeed take a basis respecting the intersection and project the second
generator to the dual complement. The image is the annihilator of the
intersection. Subtract the intersection coordinates in its lifts, then
remove the remaining alternating graph by a shear. The stabilizer of the
first generator has determinant one by the inverse-transpose diagonal
blocks. The displayed second generator is obtained by \(4-j\) hyperbolic
swaps, proving the orbit assertion and the partition into two rulings
under the special orthogonal group.

Let \(A\) join generators in the ruling meeting in dimension two.
Its degree is \(d=N-1-p^6=p(p^2+1)(p^2+p+1)\), since the transversals
are all alternating graphs. On constants' orthogonal complement its
eigenvalues are \(p^3-1,-p^2-1\). Indeed let \(M\) be the square
incidence matrix of singular points against this ruling. Then
\(M^tM=rI+(p+1)A\) and \(MM^t=rI+(p+1)B\), where
\(r=(p+1)(p^2+1)\) and \(B\) joins distinct orthogonal singular points.
These follow by counting through a point or a line in the split
quotient, taking half the total by a hyperbolic swap in the quotient.
The incidence matrix is square because the singular point count
\((p^4-1)(1+p^3)/(p-1)\) equals \(N\). Thus the two matrices
have the same eigenvalues. In the point
graph of degree \(d\) a nonadjacent pair has
\(m=(p^2+1)(p^2+p+1)\) common neighbors,
from its split six-dimensional perpendicular. An adjacent pair has
\(l=p-1+p^2(p+1)^2\), from its radical plane and split four-dimensional
quotient. Thus \(B^2=(d-m)I+(l-m)B+m\mathbf 1\mathbf 1^t\).

For a bounded centered test, mean products on the three orbits are
therefore \(O(1),O(p^{-2}),O(p^{-3})\), using \(A/d\) and
\((\mathbf 1\mathbf 1^t-I-A)/p^6\). The first two orbit probabilities
for independent uniform samples from the coset are
\(p^{-4}, (p^3-p^2+p-1)/p^4\). Indeed two different graphs intersect
in dimension two exactly when their difference has zero Pfaffian.
The equation \(ab=\det D\) has \(2p-1\) solutions at \(D=0\) and
\(p-1\) for each of the \(p^2-1\) invertible choices. Subtract the
zero difference. For two independent samples from the whole ruling the
probabilities are \(1/N,d/N\), and the combined mean product is zero.
The differences are \(O(p^{-4}),O(p^{-2})\) respectively, proving the
variance assertion. Thus any fixed finite list of tests meets any fixed
positive error tolerance in every coset except for a fraction
\(O(p^{-2})\) of bases, by Chebyshev and a union bound. Vertical copies
change the averages by \(O(p^{-3})\). This holds for both choices of
ruling.

### Which moments can move independently

Index the 120 nonsingular classes \(\alpha\) of \(L/2L\) by root pairs
as in E3. Every \(B_W\) permutes these classes, since its determinant
is \(p^4\) and its multiplier is odd. Hence \(R_W\) contains exactly
one pair per class. For each harmonic octic \(h\) in a rational basis,
let \(F_{\alpha,h}(W)\) be \(h(x/\sqrt p)\) on that pair and write
\(F(W)\) for the column of all these values. They are rational.
The mean \(b\) of \(F\) is the same in every cover by the one-vector
identity, and is \(O(1/p)\) by P5. Indeed on a fixed frame residue
\(d\), \(F_{\alpha,h}=h(U_W r)\) for a fixed root pair \(r=r(d,\alpha)\),
a function with Haar mean zero. Sum (5) over the finite residues.

We give the independence argument on one frame residue, omitting
the resulting permutation of root pairs. The functions
\(h(Ur)\) on \(SO(8)\), one per octic and root pair, are independent
even modulo polynomials of degree at most seven in the entries of \(U\).
To see this take a relation \(\sum_r h_r(Ur)+P(U)=0\), with one
harmonic octic per pair. First take the even part under \(U\mapsto-U\)
so that \(P\) has degree at most six. Average on the right over
rotations fixing one root \(s\). The average of \(P\) is a polynomial
of degree at most six in \(Us\). Indeed, complete \(s/\sqrt2\) by an
orthonormal frame. For each monomial at least one of the seven other
columns is unused, so flipping its sign allows both orientations.
Integrate the used columns in reverse order of sampling a uniform
frame with first column \(Us/\sqrt2\). Odd moments vanish. A moment
of order \(2j\) in the current column is a sum of products of \(j\)
entries of the projection onto the available space, by polarizing
the rotationally invariant moment of a linear form. The projection
is identity minus the sum of outer products of earlier columns,
so degree never increases.

For the harmonic terms, rotate \(r\) about \(s\) before applying \(U\).
As a function of \(r\) the resulting invariant harmonic octic on
the root sphere is its value at \(s\) times
\[
 Z((r,s)/2)/Z(1),\qquad
 Z(t)=11520t^8-16128t^6+6720t^4-840t^2+15 .
\]
Indeed invariance gives a polynomial in the axial coordinate and the
perpendicular squared norm. Applying the Laplacian recursively determines
the coefficients from the axial leading term in homogeneous coordinates,
or one can substitute in \((1-t^2)Z''-7tZ'+112Z=0\).
By orthogonality to lower degrees the averaged relation gives
\(\sum_r Z((r,s)/2)h_r(Us)=0\) for every \(Us\).
The matrix is \(1272I+15\mathbf1\mathbf1^t+3A_1\) since
\(Z(1),Z(0),Z(1/2)=1287,15,18\), respectively. Here \(A_1\) joins
nonorthogonal distinct pairs and has row sum 56 by P1. The matrix
is positive definite since \(1272>3\cdot56\). Hence every \(h_r=0\).

Write \(V(U)\) for the P2 sum on \(UX_1\), without the scale
\(\sqrt p\). This function lies outside all polynomials of degree at
most eight in the matrix entries, restricted to rotations. Rotate just
coordinates 1 and 5 by an angle \(\theta\). In \(s=Q(x_A)-Q(x_B)\)
the coefficient of \(e^{2i\theta}\) is \((x_1+i x_5)^2/4\).
The twelfth Fourier coefficient of \(V\) is consequently
\[
 \left(\frac7{2\cdot4^3}\right)^2
 \sum_{r,t\in X_1,\ r\perp t}(r_1+i r_5)^6(t_1+i t_5)^6
 =\left(\frac7{2\cdot4^3}\right)^2\frac{737280}{2^{12}}\ne0 .
\]
The finite sum is checked below. A polynomial of degree at most eight
has no such frequency. Thus \(V\) may also be held fixed while moving
all the octics. Rescaling back multiplies this correlation by \(p^6\).

### Constructing a single set of weights

Fix \(w_{W_\infty}=1\). Partition the other blocks into the \(p^6\)
graphs and the remaining \(2N-p^6-1\) spaces. Where P6 applies split
the graphs further into all \(p^2\) cosets. Work on one part \(\mathcal P\)
of this partition at a time. The graph part approximates its ruling
on all bounded tests up to \(O(1/p)\) before subdivision, and the
remaining part approximates the opposite ruling to the same accuracy
by size. For the individual cosets use P6 with a sufficiently small
fixed tolerance on the finite list specified below.

Call a block exceptional if it meets a pure shell in any splitting.
In every cover their fraction is \(O(p^{-2})\) by the uniform
multiplicity, since there are at most \(1575\cdot48(p+1)\) such
vectors. This bound holds on each part too, by comparison with its
cover (use \(\mathcal I\) for the remaining part). Keep those blocks
unchanged.

Choose a most frequent frame residue \(d\) in the approximated
ruling, of mass at least \(1/|\mathcal D|\). For the nonexceptional blocks
in \(\mathcal P\) use the uniform average over their frames, retaining
only frames of residue \(d\). More precisely, write \(E\) for the
uniform average over **all** blocks of \(\mathcal P\) and all their
frames modulo sign. Write \(I_*\) for the indicator of a nonexceptional
block and the chosen residue. On this support choose the sign so
\(B_W\) reduces to a fixed representative of \(d\) modulo four.
For each pair \(r,t\) of roots the residues of \(B_Wr,B_Wt\) are
now constant and their inner product is fixed.

Let \(Y(U)\) consist of the constant one, a basis of the remaining
polynomials of degree at most seven on \(SO(8)\) modulo constants,
then \(V(U)\) and the entries \(h(Ur(d,\alpha))\) of \(F\).
Take the lower basis from monomials. The preceding argument gives
linear independence. We claim the smallest eigenvalue of
\[
                    T=E[I_*Y(U_W)Y(U_W)^t]
\]
is bounded below by a positive constant independent of the part
and all large \(p\). This must allow the sign choice just made.
For any real unit vector \(v\), put \(P_v(U)=v^tY(U)\). Then
\[
                 \int_{SO(8)} P_v(U)^2P_v(-U)^2\,dU>0 .
\]
Indeed neither factor vanishes identically and nonzero real analytic
functions on the connected rotation group have zero sets with empty
interior. The minimum over the compact unit sphere and finitely many
possible permutations of the root pairs is positive. The product is sign invariant. Apply (5) to
the finite list of monomials in its expansion for each residue, and
P6 to the corresponding frame-averaged tests including the residue
indicator. Coefficients are uniformly bounded. Choosing the tolerance
small compared with this minimum divided by \(|\mathcal D|\) and the sum of
coefficient bounds gives a uniform positive lower bound for
\(E[I_*P_v(U_W)^2P_v(-U_W)^2]\), since discarding exceptional blocks
costs \(O(p^{-2})\). Bounding the second factor above proves the claim.

For a prescribed column \(a=O(1/p)\) of changes in the means of \(F\),
apply the following increment on the chosen frames and zero elsewhere.
Average the increments over all frames of each block.
\[
                  I_*Y(U_W)^tT^{-1}\binom{0}{a} .           \tag{6}
\]
The final entries in the target column are \(a\). By definition of
\(T\), the changes give exactly that column of moments. Each increment
is \(O(1/p)\). The original pair sums of degree at most seven with
fixed residues on this support are polynomials in \(U_W\) through
degree seven, since the labels on the roots are fixed. They and \(V\)
therefore have zero change. These sums and \(F\) depend only on the
block, so averaging the increments over frames preserves the equations.

If \(\mathcal P\) is a graph coset use \(a=-(1+p^{-3})b\), accounting
for the \(p\) unchanged vertical occurrences. The same choice on all
graphs at once works for \(\mathcal G\) when the smaller covers are
not imposed. The total change on the graphs is \(-(p^6+p^3)b\)
in either case. On the remaining part take
\[
                    a=-\frac{2N-p^6-p^3}{2N-p^6-1}b .
\]
The change on \(\mathcal I\) is now exactly \(-2Nb\).
Thus the mean of \(F\) is zero in every claimed family. Each block
already integrates degrees through seven, so harmonic decomposition
gives the weighted 8-design. Since \(2L\) lies in every zero-glue
sublattice, glue classes are unions of the residue classes just treated.

Finally, all the constraints on **block** weights are rational in the
original lattice coordinates, using monomials and a rational harmonic
basis. A consistent rational linear system has rational points dense
in its real solution space by elimination. Approximate the weights to
within \(1/p\) there. This keeps positivity for large \(p\) and proves P4.

## Checks and the remaining obstruction

Run from the repository root with CPython 3.12.3, standard library only.

~~~sh
python3 research/arithmetic/check_lehmer_e8_pairs.py
~~~

The [integer checker](check_lehmer_e8_pairs.py) generates doubled lattice
vectors with equal parities, sum divisible by four and squared length
\(8n\) by exhausting one bounded coordinate at a time. For \(n=1\)
it checks every angle row and computes the twelfth frequency numerator
over ordered orthogonal pairs by integer complex multiplication. For
\(n=3\) it covers all 6720 vectors using each coset separately, checks
every multiplicity, and evaluates P2 via (2) on all 729 graphs and the
vertical. Direct pair enumeration checks all these sums. In the adapted
coordinates of P3 it uses the same two by two matrix \(D_0\) on the
last two coordinates of each summand to make separate hyperbolic
coordinates. It checks all 84 occurrences in the unshifted cover.
An intentional change to 737281 in the expected frequency numerator
was rejected. The internal run gave 737280 with imaginary part zero,
the three totals in P2 and 6912 mixed pairs before division by three in P3. These
finite checks do not test the asymptotic distribution argument.

**Open question (uniform vector multiplicity).**
Can one exclude the mean cancellation preceding (4) using how the
same vector is shared between blocks, or the exact distribution of
the integers \(p^4S_W\) inside the adapted coset? P4 retains the stated joint counts at their original
values but permits \(\sum_{W\ni \bar x}w_W\) to depend on \(x\).
Requiring this sum to equal \(c\) everywhere would restore every
one-vector sum by double counting, including the unknown octic.
Clearing weight denominators scales the counts and does not restore
that requirement. The unweighted inequality in
[E1–E3, (2)](LEHMER_E8_INCIDENCES.md#checks-and-the-remaining-inequality)
is still needed. No independent review, formal verification or solution
of Lehmer's conjecture is claimed.
