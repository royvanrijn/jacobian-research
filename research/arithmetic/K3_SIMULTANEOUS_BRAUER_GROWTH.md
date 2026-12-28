# Simultaneous Brauer growth for K3 surfaces

Fix projective K3 surfaces \(X_1,\ldots,X_r\) over a number field \(K\),
with \(r\ge1\). Choose a complex embedding and use the transcendental
lattices \(T_i\) in twisted second cohomology. Put \(V_i=T_{i,\mathbb Q}\),
\(B_i=\operatorname{Br}(\bar X_i)\), and
\[
 M(D)=\max_{[L:K]\le D}\prod_i |B_i^{G_L}|,\qquad x=\log D .
\]
The same extension must work for every factor. All logarithms are natural.
An extension need not be Galois.

**Theorem (Rank-one growth).**

Suppose every geometric Picard rank is
one, every \(\operatorname{End}_{\rm Hdg}(V_i)=\mathbb Q\), and the
\(V_i\) are pairwise nonisomorphic as rational Hodge structures.
Then
\[
 \log M(D)=\frac{x}{10}
 +\frac{(r-1)\log 2}{2100r}\frac{x}{\log x}
 +O_r\left(\frac{x}{(\log x)^2}\right)+O_{K,(X_i)}(1)
 \quad(D\longrightarrow\infty).                                  \tag{1}
\]
In fact write \(p_j\) for the \(j\)-th prime and let
\[
 n_r(D)=\max\left\{n\ge0:
   \prod_{j=1}^n\big(p_j^{210r}2^{1-r}\big)\le D\right\},
\]
with the empty product equal to one. Then
\[
             M(D)\asymp D^{1/10}\,2^{(r-1)n_r(D)/10}.                \tag{2}
\]
For fixed tuples these assertions follow from the classical inputs
in the [mixed case](#arbitrary-fixed-tuples). With the uniform
endomorphism-ring input of the [uniform image theorem](K3_UNIFORM_IMAGE.md),
the constants in (2) for all \(D\ge1\), and the last bound in (1),
depend only on \(r\) and a bound \(b\) for \([K:\mathbb Q]\).

For two surfaces the correction coefficient is \(\log 2/4200\).
The independence condition concerns Hodge **isomorphisms** even when
they do not preserve the form. Two copies of the same surface give
\(M_K(D)^2\), already changing the leading exponent.

At one prime the common spinor character saves a factor \(2^{k-1}\)
on \(k\) full first layers. The saving occurs once, regardless of
depth. Partial layers lose a power of the prime. Even among full
layers, the saving per unit of log degree increases with \(k\).
This gives a bounded-factor comparison with taking all \(r\) layers
at the smallest primes. For general tuples the analogous calculation
uses the components of a kernel on the summands of best slope.

## The uniform joint image

Use the notation of [Uniform residual and adelic image](K3_UNIFORM_IMAGE.md)
with a surface index \(i\). Let \(K_{i,p}\) be the special orthogonal
stabilizer of \(T_{i,p}\), \(K_{i,p}(j)\) its level kernel and
\(K_{i,p}^+\) the inverse image of the residual \(\Omega\) at good odd
primes. Take the compositum \(F\) of the spin fields used there, so
\([F:\mathbb Q]\le e_0=b(4\cdot3^{484})^r\). All spin norms on \(G_F\)
are the same cyclotomic character or its inverse in a common convention.

**Theorem (Uniform joint image).**

Under the rank-one hypotheses, for
a threshold \(P=P(b,r)\) the joint vector image \(\Gamma\) over \(F\)
is contained with index bounded in terms of \(b,r\) in
\[
 \mathcal P=\prod_{p\le P}\prod_i K_{i,p}\ \times
              \prod_{\ell>P} J_\ell,\qquad
 J_\ell=\{(g_i)\in\prod_i K_{i,\ell}:
                  {\rm sn}(\bar g_1)=\cdots={\rm sn}(\bar g_r)\}.
                                                                    \tag{3}
\]
Here \({\rm sn}\) is the residual spinor norm modulo squares. The closed
commutator contains
\[
 \prod_{p\le P}\prod_i K_{i,p}(j_p)\ \times \prod_{\ell>P}\prod_i K_{i,\ell}^+
\]
with \(j_p=j_p(b,r)\). In particular for each fixed tuple the image
is the full product of the \(J_\ell\) off some finite set, independent
of the projection at that set. Uniformly the assertion about the
remaining square classes is a bounded **index**. A field of bounded
degree can contain a cyclotomic quadratic field of arbitrarily large
conductor.

This argument adapts [Goel, Theorem B and §§6.1–6.4](https://hexagonmath.org/pdf/2612.04096v3#page=14),
which treats pairwise geometrically nonisogenous abelian surfaces
with geometric endomorphism ring \(\mathbb Z\) and a common multiplier.
Here the Goursat argument acts on odd orthogonal groups. The fixed-prime
test will act on spin modules instead. We use the dimension-1024 input
of [Uniform bound, (4)–(5)](UNIFORM_K3_BRAUER.md) throughout this section.

### Large primes

Take \(P\) above the single-surface image and [residual recognition](K3_FREY_MAZUR.md)
cutoffs for absolute degree \(e_0\), including the exclusions in their
proofs. All lattices here are unimodular at \(\ell>P\). The local
commutator projects onto each \(K_{i,\ell}^+\) by (4) of the image
proof, applied over the common field (the spin realizations are
already defined). Each such group is topologically perfect with sole
finite simple quotient \(\Omega_{21}(\mathbb F_\ell)\), via reduction.
Indeed the congruence kernel is pro-\(\ell\). The groups at this prime
can be identified by similarities since the forms split up to scaling.

A proper closed subdirect product would link two residual factors by
an automorphism. Take a minimal failing subtuple, separate the last
factor and pass to a nontrivial simple quotient of the common profinite
quotient in Goursat's lemma. Precisely one of the preceding factors
maps onto this simple group because their images are commuting normal
subgroups. The two maps factor through reduction, giving the graph.

By [Steinberg, §§2–3, (3.2)–(3.6), proofs in §§5–6](https://doi.org/10.4153/CJM-1960-054-6),
the automorphism group of the simple group of type \(B_{10}\) over
this prime field has inner subgroup of index two. There are no field
or diagram automorphisms here, and the diagonal quotient has order
\((2,\ell-1)\). Conjugation by \(\mathrm{SO}_{21}(\mathbb F_\ell)\)
realizes them all. Indeed the centralizer of \(\Omega\) in this special
group is trivial. In an orthogonal basis with all norms equal (scale
the form first), even sign changes lie in \(\Omega\) by the spinor norm
and have distinct coordinate characters. Even permutations lie there
as well by generation by 3-cycles. A commuting matrix is scalar, and
the odd-dimensional special group has no nonidentity scalar. Now use
\([\mathrm{SO}:\Omega]=2\).

Thus the graph is given by conjugation by a linear similarity \(u\).
The full image normalizes it, so for every \(\sigma\in G_F\),
\(\bar\rho_j(\sigma)^{-1}u\bar\rho_i(\sigma)u^{-1}\) centralizes
\(\Omega_j\) in the special group. It is the identity. Adding the two
trivial Picard lines to this intertwiner gives an isomorphism of full
residual cohomologies. Uniform lifting and recurrence, implication
\(1\Rightarrow2\), now gives \(V_i\simeq V_j\), a contradiction.
This proves the integral product for the commutator at this prime.

### Fixed primes

We first verify why the two spin factors belonging to different
surfaces have no Hodge maps between them. The connected Hodge group
on \(\bigoplus V_i\) is the product of the special orthogonal groups.
Indeed it projects onto each by the scalar endomorphism hypothesis
and [Zarhin's description](K3_BRAUER_GROWTH.md#pointwise-stabilizers).
Over an algebraic closure, a proper subdirect Lie algebra in a product
of simple Lie algebras identifies two factors. This follows by the
same minimal-subtuple argument with ideals. In characteristic zero
any such identification for \(B_{10}\) is inner after identifying
the quadratic spaces over the algebraic closure. To recall why, match
Cartans and positive systems by conjugation. There is no diagram
symmetry, and the scalings on simple root lines are realized by the
adjoint torus. The opposite scalings are then forced by the brackets,
and these root lines generate. The graph therefore gives an intertwiner
of the vector representations, hence of the connected group. Linear
descent of invariants gives a nonzero rational Hodge map, an isomorphism
by simplicity. This is excluded.

For the rank-1024 spin cohomologies \(S_i\) in the single-image proof,
\(\operatorname{End}(S_{i,\mathbb Q})=C^+(V_i)\) as Hodge structures.
Their Hodge endomorphisms are scalars by the even sign changes there,
so the \(S_{i,\mathbb Q}\) are simple by polarizability. An isomorphism
would identify these two even algebras as Hodge structures. This is
impossible since the product Hodge group acts nontrivially on one
algebra through a factor acting trivially on the other (already on
the exterior square in the Clifford filtration). In particular there
are no geometric homomorphisms of the corresponding abelian varieties.
By the [graph estimate](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph),
over any extension of \(F\) of absolute degree at most \(e\),
\[
 S_i/p^a\longrightarrow S_j/p^a\quad(i\ne j)
 \quad\text{equivariant and nonzero modulo }p
 \quad\Longrightarrow\quad p^a\le R(e),                             \tag{4}
\]
where \(R\) is as in the
[two torsion tests](K3_UNIFORM_IMAGE.md#the-spin-module-and-two-torsion-tests). Dualize to torsion.
The obstruction order is exactly \(p^a\), since the integral Hom group
vanishes.

Suppose uniform simultaneous depth fails at a fixed \(p\). Take a
sequence failing at depths tending to infinity. As in the
[fixed-prime proof](K3_UNIFORM_IMAGE.md#integral-images), pass to fixed
lattices and stabilize the joint spin and vector images modulo each
power along a subsequence. This uses the bounded primitive degrees,
convergent marked primitive vectors and transport by integral Clifford
matrix units there, separately for the finitely many coordinates.
Call the limiting compact group \(H\). Every open subgroup of \(H\)
has zero intertwining space between two different rational spin
modules. Otherwise scale a rational map until integral and nonzero
modulo \(p\). If the subgroup has index \(a_0\), its finite-level
preimages for late terms correspond to fields of degree at most
\(e_0a_0\). Taking a level defining the subgroup and then any larger
level with \(p^a>R(e_0a_0)\) contradicts (4). Vanishing persists under
scalar extension by linearity.

Each vector projection of the limit contains an open subgroup by
the single-surface uniform depth result over fields of degree at most
\(e_0\). Hence the identity component \(H^\circ_{\rm alg}\) of its
joint spin and vector Zariski closure projects onto every special
orthogonal group. Its vector Lie algebra must be the full product.
Indeed a graph between two factors over \(\overline{\mathbb Q}_p\)
would also identify the two spin modules on this connected group.
In the splitting
\(\mathfrak{gspin}=\mathfrak{so}\oplus\overline{\mathbb Q}_p I\)
the scalar coordinate is half the differential of the norm in
logarithmic coordinates, hence identical in the two factors. The
inner identification of the simple Lie algebras lifts through Spin,
so the spin actions intertwine on the whole Lie algebra. The
stabilizer of this intertwiner then contains the connected group by
dimension. Its intersection with \(H\) gives the forbidden open subgroup.

The vector commutator of the limit is Zariski dense in the product,
by density and the commutator morphism. The rational span of its
logarithms at depth two is invariant under the full algebraic product
and projects nontrivially to each simple ideal (a zero projection
would give a finite image there). It is therefore the full Lie algebra.
For precision, in the direct sum \(\mathcal L\) of integral skew
lattices choose finitely many such logarithms spanning a lattice
containing \(p^a\mathcal L\), \(a\ge2\). For each basis vector \(Y\)
write \(p^aY=\sum t_j Z_j\) in those logarithms. Multiplying
\(\exp(p^{a+2}t_j Z_j)\) gives \(1+p^{2a+2}Y\) modulo \(p^{2a+3}\)
by the series, including at 2. These directions persist in the finite
reductions of the late commutators. Taking \(p\)-th powers propagates
them through every deeper level. Closedness gives simultaneous depth
\(2a+2\), a contradiction.

### Assembly

The [single-image assembly](K3_UNIFORM_IMAGE.md#simultaneous-containment-and-index)
now applies with \(r\) copies at each prime. In detail, intersect the
small-prime projection of the commutator with depth two in all
coordinates at cost at most \(B=\prod_{p\le P}p^{2r\cdot21^2}\).
The intersection splits by prime by the Chinese remainder theorem on
powers in pro-\(p\) groups. Each projection contains all \(B!\)-th
powers of its original local commutator, so adding \(v_p(B!)\) to its
uniform depth suffices by logarithms.

Adjoin each larger prime in increasing order. The new product has
only \(\Omega_{21}(\mathbb F_\ell)\) as a possible finite simple
quotient. Its order is divisible by \(\ell^{100}\). A nonabelian simple
quotient from earlier primes is a section of a **single**
\(\mathrm{GL}_{21}(\mathbb F_p)\), \(p<\ell\), by removing the
prosolvable reduction kernel and filtering by coordinate kernels.
The \(\ell\)-valuation of this matrix group order is at most 21 by the
order calculation in the cited assembly. Goursat and passage to the
inverse limit prove the simultaneous containment. The residual
spinor classes on \(G_F\) are all the cyclotomic square class by
[the norm calculation](K3_FREY_MAZUR.md#from-an-isometry-to-an-integral-lift).
The joint image in the product of the diagonal classes has index at
most \(e_0\) by cyclotomic surjectivity over \(\mathbb Q\). Together
with the bounded small quotient this proves (3). The compact image
is open there, giving the assertion off a finite set.

## Cost of a common field

By [Kummer duality and the pointwise field argument, (4)](K3_BRAUER_GROWTH.md#from-the-geometric-group-to-a-product-of-local-groups)
we work on \(\Lambda=\bigoplus_i T_i^\vee\) and its torsion space
\(\bigoplus_\ell(\Lambda\otimes\mathbb Q_\ell)/\Lambda_\ell\),
where \(\Lambda_\ell=\Lambda\otimes\mathbb Z_\ell\).
A finite subgroup \(H\) costs the index \(I(H)\) of its pointwise
stabilizer in the image. The corresponding field fixes all its projections as well.
Thus one can maximize \(|H|\) over arbitrary finite subgroups. The
upper bounds below give finiteness by applying them to every finitely
generated subgroup of the invariants. Passing to a base extension of
degree \(h\) gives
\[
 M_F(D/h)\le M_K(D)\le M_F(D) \qquad(D\ge h).
\]
Replacing a compact image by an overgroup of index \(J\) increases
each cost by at most \(J\). For a product over primes the costs
multiply exactly.

### A bounded-factor estimate for rank one

We prove (2) from the comparison with (3), allowing all constants to
depend on the tuple in the fixed case. At the finitely many small
primes, the cost in the full product is \(\gg |H_{\rm small}|^{10}\)
by [the fixed-prime estimate (8) and the uniformity criterion](K3_BRAUER_GROWTH.md#the-finitely-many-exceptional-primes),
applied to the projections. For uniformity the bounded discriminants
give only finitely many local lattice types there. Enlarge \(P\) as
necessary, absorbing any newly excluded indices into the constant.

For a large prime \(\ell\), let \(H_i\) be the projections of
\(H_\ell\). Use their elementary divisor flags from the
[flag estimate (6)](K3_BRAUER_GROWTH.md#unequal-depths-at-good-primes).
A nonzero proper layer of rank \(s\) has surplus \(s(21-s)/2\ge10\)
in the exponent of the cost beyond \(10s\). The first-layer lower
bound has a multiplicative factor at least \(1-C/\ell\) per active
surface for an absolute \(C\). Even division by \(2^{r-1}\), the entire index in
(3), cannot offset a single such surplus for large \(\ell\).
In that case \(I_{J_\ell}(H_\ell)\ge |H_\ell|^{10}\).

Otherwise all active projections are full levels of depths
\(a_i\ge1\). If \(k\ge1\) projections are active, then exactly
\[
 I_{J_\ell}(H_\ell)=
 2^{1-k} A_\ell^k\,\ell^{210\sum a_i},\quad
 \prod_i|H_i|=\ell^{21\sum a_i},\quad
 A_\ell=\prod_{j=1}^{10}(1-\ell^{-2j}).                            \tag{5}
\]
Indeed the projection onto these \(k\) groups imposes just the
\(k-1\) equalities of square classes, as the unused coordinates can
match either class. The pointwise stabilizer depends only on the
projections. Full levels force trivial spinor norm, so its index
there is the product of the usual orders divided by \(2^{k-1}\),
at every choice of depths. The product of \(A_\ell^r\) is bounded
away from zero.

Put \(c_\ell=210r\log\ell-(r-1)\log2\). For \(r>1\) attach weight
\(w_\ell=(k-1)/(r-1)\) at primes in (5), zero elsewhere. Since
\(k\ge rw_\ell\), a degree budget \(D\) implies
\[
 \sum_\ell w_\ell c_\ell\le x+O(1),\qquad
 10\log |H|\le x+(r-1)\log2\sum_\ell w_\ell+O(1).                   \tag{6}
\]
Each weight is at most one. For a prescribed total weight the lowest
cost fills the cheapest primes first, with at most one fractional
prime, by exchanging weight. Thus \(\sum w_\ell\le n_r(D)+O(1)\).
A bounded change of log budget changes \(n_r\) by a bounded amount
because the \(c_\ell\) are bounded below by a positive constant.
For \(r=1\) the second bound holds directly without the sum.

Conversely, take all \(r\) full first layers on the first \(n_r(D/h)\)
primes, omitting the fixed small set. By (5) this costs at most \(D/h\)
over \(F\) and gains the required number of factors up to a bounded
loss. For large \(D\) the first allowed prime is present. Raise one
depth there as far as possible in the model group. Each step multiplies
cost by \(\ell^{210}\) and size by \(\ell^{21}\), leaving unused at
most a fixed factor of the budget. This proves (2), also for bounded
budgets by adjusting constants.

We record elementary prime estimates for both applications. One has
\(\pi(y)\asymp y/\log y\). Indeed \(\binom{2n}n\le4^n\) bounds the
prime log sum on \((n,2n]\) by \(2n\log2\), giving the upper estimate
by dyadic summation and separating primes below \(\sqrt y\).
Conversely \(\binom{2n}n\ge4^n/(2n+1)\) and each prime contributes
at most \(\log(2n)\) to its logarithm by the floor formula.
Consequently
\(\sum_{\ell\le y}\log(y/\ell)=\int_2^y\pi(t)\,dt/t=O(y/\log y)\).
An initial segment with total cost at most \(x\) has last prime
\(O_r(x)\), since the prime log sum through \(y\) is \(\gg y\).
The same holds for the next prime by the two bounds for \(\pi\).
Replacing each log prime in the cost sum by \(\log x\) therefore
costs \(O_r(x/\log x)\) in total. The unused cost is \(O_r(\log x)\).
This proves \(n_r(D)=x/(210r\log x)+O_r(x/(\log x)^2)\) and (1).

## Arbitrary fixed tuples

Here no rank, endomorphism or independence condition is imposed.
Let \(G=\operatorname{MT}(V)\) for \(V=\bigoplus_i V_i\) and let
\(\pi:\widetilde G\to G\) be the maximal connected isogeny to which
the Hodge cocharacter \(\mu\) lifts. Equivalently, on algebraic
fundamental groups its image is the subgroup
\[
 \mathcal L_\mu=\langle\sigma[\mu]:\sigma\in
   {\rm Gal}(\overline{\mathbb Q}/\mathbb Q)\rangle
       \ \subseteq\ \pi_1(G)=X_*(T)/\langle\text{coroots}\rangle,      \tag{7}
\]
using a geometric maximal torus \(T\). The action on this quotient
does not depend on conjugating the torus. This description and finite
index follow from [Cadoret–Moonen, §§2.2–2.3 and 2.8(iii)](sources/cadoret-moonen-integral-adelic-mt.pdf#page=4).

Over \(\overline{\mathbb Q}\) take the nonzero sums \(U\) of full
isotypic components of \(V\) for \(G\). For each define
\[
 G_U=\operatorname{im}(G\to\operatorname{GL}(U)),\quad
 d_U=\dim G_U,\quad N_U=\ker(\widetilde G\to G_U),\quad
 h_U=|\pi_0 N_U|.
\]
We count geometric components. These are finite calculations in the
joint group. The notation \(G_U\) here denotes an **image**.
There are no trivial constituents by Lefschetz \((1,1)\), so \(d_U>0\).

**Theorem (Mixed growth).**

Put
\[
 \beta=\max_U\frac{\dim U}{d_U},\qquad
 \lambda=\max_{\dim U=\beta d_U}\frac{\log h_U}{d_U}.
\]
Then for this fixed tuple
\[
 \boxed{\displaystyle
 \log M(D)=\beta x+\beta\lambda\,\frac{x}{\log x}
                  +O_{K,(X_i)}\!\left(\frac{x}{(\log x)^2}\right).} \tag{8}
\]
When \(\lambda=0\) the error can be replaced by \(O(1+\log\log x)\)
for large \(x\). The coefficient concerns the indicated scale.
Smaller effects, including the split unitary factor in
[single-surface growth](K3_BRAUER_GROWTH.md), can remain.
A [product-group formula](#orthogonal-and-unitary-products) below
makes (7)–(8) explicit without having to construct the cover.

### The image for a fixed tuple

**Proposition (Adelic comparison).**

After a finite extension, the
joint image is the projection of a compact open subgroup of
\(\widetilde G(\mathbb A_f)\). In particular off a finite set it is
the independent product of the images of \(\widetilde G(\mathbb Z_\ell)\)
in \(G(\mathbb Z_\ell)\), in good integral models. At each of the
remaining primes one can use the full lattice stabilizer in
\(G(\mathbb Q_p)\) up to a single bounded index for their product.

Here is the passage from individual to joint cohomology. We use
[Commelin, Theorem 10.3 and Remark 10.4(iii), pp. 675–676](https://content.algebraicgeometry.nl/2019-6/2019-6-028.pdf#page=26).
Over a finitely generated subfield of \(\mathbb C\), the abelian
motives satisfying Mumford–Tate form a Tannakian subcategory, and
K3 motives belong to it. In particular direct sums, twists and the
summands cut out by divisors are allowed (define the divisors over
a finite extension). Thus rational Mumford–Tate holds jointly.
As in [Cadoret–Moonen, §1.2](sources/cadoret-moonen-integral-adelic-mt.pdf#page=3)
the image at one prime is open in the connected group after finite
extension, by the Hodge–Tate open image result cited there. One can
apply this to twisted \(H^2\) of the product of the surfaces since
\(H^1=0\) and the extra algebraic parts have trivial connected action.

We give the lifting step explicitly. Use the author version of
[Cadoret–Moonen, §§3.1–3.2, Corollary 3.7(iii), Theorem 4.3 and §§6.4–6.6](sources/cadoret-moonen-integral-adelic-mt.pdf).
Choose primitive polarizations and levels over a finite extension.
Their period points at the identity cosets give the individual
primitive adelic actions by the Cartesian level diagrams in §6.5
and the proof of Theorem 6.6. Take the product of the orthogonal
Shimura data and the joint point \(h\) in its domain. The orbit
under its Mumford–Tate group \(G\) gives a Shimura subdatum. Indeed
the adjoint Hodge types restrict, the Cartan involution restricts
to the stable reductive subgroup, and no rational adjoint factor can
have trivial projection of \(h\) by minimality. Extra primitive divisor
classes are fixed. By §2.8 the maximal cover is a Shimura datum
\((\widetilde G,\widetilde X)\) lifting \(h\), with generic group
\(\widetilde G\).

Its **adjoint** datum is the same as that of \(G\) and is of abelian
type. Indeed take the simultaneous Hodge lifts to the product of the
primitive GSpin data with common similitude, using
[Madapusi Pera, §3.1 and Lemma 3.6](sources/madapusi-pera-1212.1243v6.pdf#page=14)
for each primitive orthogonal space of signature \((19,2)\) with the
negative cup form. The lifts have the same weight, and the polarizing
forms can each be given the positive sign at this point. Their
Mumford–Tate group maps onto \(G\) with central kernel and embeds by
the sum of the polarized spin representations into a Siegel datum.
Its derived group therefore maps by a central isogeny onto \(G^{\rm ad}\)
with the required identification of adjoint data.

Choose a neat compact open level upstairs mapping into the chosen
levels. The lifted point at the identity coset is algebraic over a
finite extension. Indeed the map to the product is defined over a
number field by functoriality and has discrete fibers since the
domain map is locally an immersion (the group map has finite kernel).
Thus the finite-type fiber over the algebraic point has dimension
zero. Enlarge the field to define the point and the component.
Functoriality of the tower representation in §3.2(i), with the
compatible identity cosets at all finer levels, identifies its
projection with the joint primitive action. Restriction to \(V\)
removes only trivial summands. At the chosen prime the lifted image
is open since it is compact with open projection through an isogeny
with finite kernel (its full inverse image over that projection is a
finite union of translates). This gives local Galois genericity.
Apply [Cadoret–Kret, Proposition 6.1.1(1)⇔(3) and Theorem A](https://msp.org/ant/2016/10-9/ant-v10-n9-p02-s.pdf#page=19).
Both the local and adelic genericity conditions are equivalent to
their counterparts for the adjoint point. Thus pass to that point,
apply Theorem A there (equivalently Cadoret–Moonen Theorem 4.3),
and return by the proposition. This only uses the abelian-type
condition on the adjoint datum. For a trivial adjoint group the
genericity condition there is automatic. We obtain adelic genericity
upstairs. By Cadoret–Moonen Corollary 3.7(iii) the tower image itself
is open by maximality, hence so is the point image. Passing from the
point's residue field to a finite extension preserves this openness.

A compact open subgroup is unrestricted outside finitely many places
in good models, after including the places at which its elements may
fail to be integral. This follows by compactness and an open product
neighborhood of the identity. At the remaining primes the isogeny is
locally open in characteristic zero and compact open lattice
stabilizers are commensurable. This proves the proposition. In
particular individual adelic openness would not justify simply
multiplying the special orthogonal groups.

For the rank-one hypotheses the Hodge product argument above gives
\(G=\prod_i\mathrm{SO}(V_i)\) without a uniform arithmetic input.
By the cocharacter computation in
[Proposition 6.2, pp. 14–15](sources/cadoret-moonen-integral-adelic-mt.pdf#page=15),
(7) is the diagonal line in \((\mathbb Z/2)^r\). Thus the cover is
\((\prod_i\mathrm{Spin}(V_i))/\mu_2^{\rm diag}\). Its image at good
odd primes is precisely \(J_\ell\). Indeed for lifts of the residual
isometries to Spin over the algebraic closure, Frobenius discrepancies
are the signs given by the spinor norms. Their tuple is diagonal
exactly when the quotient point is rational. Smooth lifting and
étaleness at the identity give the full inverse image under reduction.
This proves the fixed comparison used for (2) independently of the
uniform endomorphism theorem.

### All minimizing subspaces

**Lemma (Equality in the slope bound).**

For \(\mathfrak g=\operatorname{Lie}G\)
and a complex subspace \(W\subset V_{\mathbb C}\), let
\(c(W)=\operatorname{rank}(\mathfrak g_{\mathbb C}\to
\operatorname{Hom}(W,V_{\mathbb C}))\). Then \(c(W)\ge\dim W/\beta\).
Every nonzero equality case is one of the \(U\) in (8).

The maximal minimizing space argument of
[Le Fourn–Lombardo–Zywina, Lemmas 3.2–3.3 and Proposition 3.5](sources/le-fourn-lombardo-zywina-2208.02345v2.pdf#page=12)
computes the minimum. We need the stronger assertion about **every**
minimizer. Write \(\alpha\) for the actual minimum of \(c(W)/\dim W\)
on nonzero subspaces, positive by the absence of invariants. Call
equality at \(\alpha\) optimal and include zero. Let \(E(W)\subset
\mathfrak g_{\mathbb C}^*\) be spanned by \(A\mapsto f(Aw)\) with
\(w\in W,\ f\in V_{\mathbb C}^*\). Its dimension is \(c(W)\).
It takes sums to sums and \(E(W\cap W')\subset E(W)\cap E(W')\).
Consequently sums and intersections of optimal spaces are optimal,
and this inclusion is equality for such pairs, by the dimension
formula and minimality.

Let \(B\) be a symmetric polarization of the weight-zero structure
with sign chosen so \(B(v,\tau v)>0\) for \(v\ne0\), where \(\tau v=C\bar v\) and
\(C=h(i)\) is the Weil operator. Then \(\tau\) is an antilinear
involution normalizing \(G_{\mathbb C}\) and its Lie algebra. The
group acts by isometries of \(B\). For a \(G_{\mathbb C}\)-stable
optimal space \(U_0\) put \(\mathfrak n=\{A:AU_0=0\}\), an ideal.
We have
\[
                     U_0=V_{\mathbb C}^{\mathfrak n},
\]
since enlarging to the right side does not change the rank.
By complete reducibility this is a sum of full isotypic components
and contains with each type its dual, since vanishing of the Lie
action is equivalent on duals. Hence it is nondegenerate for \(B\).
It is also \(\tau\)-stable. Indeed the real form fixed by conjugation
by \(\tau\) preserves the positive Hermitian form \(B(-,\tau-)\).
Its Lie algebra complexifies to the full one, so it is Zariski dense.
On this real form the conjugate of each irreducible representation is
its dual by the Hermitian pairing. Thus \(\tau\) permutes isotypic
components by duality.

Given any optimal \(W\), take the sum \(U_0\) of all stable optimal
subspaces contained in it. On \(U_0^\perp\) use the restriction ranks
for \(\mathfrak n\). They equal \(c(U_0+Z)-c(U_0)\) on each
\(Z\subset U_0^\perp\), so they are at least \(\alpha\dim Z\), with
equality for \(Z=W\cap U_0^\perp\). If the latter is nonzero choose
a nonzero equality subspace \(W_0\) of smallest dimension **inside**
it. The preceding sum and intersection argument applies to
\(\mathfrak n\). Every \(g\tau W_0\) for \(g\in G(\mathbb C)\)
is again an equality space, since both operations preserve
\(\mathfrak n\) and the complement. If it differs from \(W_0\),
their intersection is zero by minimality, and their two spaces of
functionals in \(\mathfrak n^*\) have zero intersection too. But
\[
               A\mapsto B(Aw,z)=-B(w,Az)
       \quad(w\in W_0,\ z\in g\tau W_0)
\]
belongs to both. If the two subspaces differ for any \(g\), they
differ on a dense open set by connectedness. We obtain
\(B(\mathfrak n W_0,\langle G(\mathbb C)\tau W_0\rangle)=0\).
The second space contains \(\tau(\mathfrak n W_0)\) by differentiating
the action. Positivity forces \(\mathfrak n W_0=0\), impossible.
Thus \(g\tau W_0=W_0\) for all \(g\), and \(U_0+W_0\) is a larger
stable optimal subspace of \(W\), a contradiction. Hence \(W=U_0\).
For a stable space \(c(U)=d_U\), proving the lemma and
\(\alpha=1/\beta\).

### Counting the first layer

Exclude finitely many primes. We can use smooth reductive models and
a finite étale central isogeny, with integral action on \(\Lambda_\ell\).
Over a fixed finite Galois splitting field spread out the finitely
many optimal sums, their complementary isotypic projectors and their
kernels \(N_U\) with all components. They remain distinct with the
same ranks and dimensions. Indeed these are finitely many equations,
maps and identities over a number field. Clear denominators, retain
the ranks by nonzero minors and shrink the base for smoothness and
geometric connectedness of the identity components. Each \(N_U^\circ\)
is reductive as a connected normal subgroup in characteristic zero,
and the remaining components are its translates, defined after one
further finite enlargement. The split root data and root subgroup
maps for these finitely many connected groups spread out as well.
At every remaining prime the lemma continues to hold over
\(\overline{\mathbb F}_\ell\), with just the indicated reductions
as nonzero equality spaces. Indeed on each Grassmannian the smaller
rank conditions are minors. In each affine chart their violation of
the bound or equality away from the listed points is a constructible
condition empty in characteristic zero. Express each inequation
\(f\ne0\) by \(tf=1\). Clearing denominators in the finitely many
Nullstellensatz identities excludes only finitely many primes.
An equality space defined over the residue field therefore comes
from a Frobenius-stable member of this list.

For \(H_\ell\) let \(W_j\) be its elementary divisor layers on the
**whole** lattice. Work in the group upstairs, with the same index
as in its image. The congruence filtration as in (6) of the
[single-surface proof](K3_BRAUER_GROWTH.md#unequal-depths-at-good-primes)
gives
\[
 I_\ell(H_\ell)\ge
 \frac{|\widetilde G(\mathbb F_\ell)|}
      {|\operatorname{Fix}_{\widetilde G}(W_1)(\mathbb F_\ell)|}
 \ell^{\sum_{j\ge2} c(W_j)},\qquad
 |H_\ell|=\ell^{\sum_j\dim W_j}.                                    \tag{9}
\]
Indeed smoothness gives surjection at each depth, and the differential
of the cover is invertible. Fixing depth \(j\) in the preceding
congruence kernel requires the tangent vector to kill \(W_j\).

Here are details on the point counts used in (9). Write \(a=\dim
\widetilde G\). For any first layer the denominator is
\(O(\ell^{a-c(W_1)})\). Its dimension is at most the tangent
dimension at the identity by translation, and its degree is bounded
in a fixed affine embedding by the bounded degrees and number of the
equations, by successive Bézout bounds. An affine set of dimension
at most \(s\) and sum of component degrees \(b'\) has at most
\(b'\ell^s\) rational points. On each positive dimensional geometric
component slice by a nonconstant coordinate at all \(\ell\) values,
then use induction and the hyperplane degree bound.

For the connected reductive groups above of dimension \(a'\) the
count is \(\ell^{a'}(1+O(1/\ell))\), uniformly in the occurring forms.
For details, a Borel and maximal torus pair can be chosen over the
finite field. All pairs are conjugate, and the map
\(z\mapsto z^{-1}{\rm Frob}(z)\) is surjective on a connected group
over the algebraic closure. Indeed for the action
\(y\mapsto z^{-1}y{\rm Frob}(z)\) each orbit is open by the invertible
differential in \(z\), so there is just one. This also makes rational
points surject in quotients with smooth connected kernel. In the
open cell \(U^- T U^+\) each unipotent radical contributes exactly
\(\ell^{\dim U^\pm}\) by the root-height filtration. The quotients are
vector groups with Frobenius permuting the root coordinates up to
scalars and taking \(\ell\)-th powers, giving \(\ell^f\) fixed vectors
per orbit of length \(f\). The torus contributes
\(|\det(\ell I-\theta)|\), with \(\theta\) the finite-order lattice
action, by the degree of Frobenius minus identity on the torus
(diagonalize the integer map by Smith reduction, its determinant
prime to \(\ell\)). The complement of the cell has smaller dimension
and uniformly bounded degree. Over the splitting field use one fixed
cell per group and its translates by conjugacy, which are linear in
matrix coordinates. The preceding affine bound proves the estimate.

Thus at a nonoptimal nonzero first layer the positive rank excess
(at least \(1/\operatorname{den}(\alpha)\)) absorbs the entire
constant in (9), giving \(I_\ell\ge |H_\ell|^\alpha\) after enlarging
the excluded set. If \(W_1=U\bmod\ell\) is optimal, the denominator
counts points of \(N_U\). It is at most \(h_U\) times the order of
its identity component on finite points. At completely split primes
in the chosen field all components contribute, by the rational
translates above. In particular
\[
 \log I_\ell\ \ge\ \alpha\log |H_\ell|-\log h_U-O(1/\ell),
 \qquad
 \log I_\ell\ \ge\ d_U\log\ell-\log h_U-O(1/\ell).                   \tag{10}
\]
For a single full first layer on \(U\) at a completely split prime
both bounds are equalities up to \(O(1/\ell)\). Higher full levels
on this same block raise log cost by \(d_U\log\ell\) per step and
log size by \((\dim U)\log\ell\). Indeed the action kernel is smooth
there, so its points modulo each power lift and the orders of the
group and kernel grow by the powers dictated by their dimensions.

At an excluded fixed prime \(p\), use the lattice stabilizer of \(G\).
Its cost is \(\gg_p |H_p|^\alpha\), also for a nonsplit lattice.
For clarity we give the logarithmic variant of the
[fixed-prime argument (8)](K3_BRAUER_GROWTH.md#the-finitely-many-exceptional-primes).
For \(s\ge2\) logarithm identifies depth \(s\) with
\(p^s(\mathfrak g(\mathbb Q_p)\cap\operatorname{End}(\Lambda_p))\).
Indeed the logarithm is tangent by differentiating integral powers
extended to \(\mathbb Z_p\). Conversely the left invariant derivation
of a Lie vector preserves the ideal of \(G\), so the convergent
exponential Taylor series at the identity satisfies its equations.
The series in both directions preserve congruences at these depths.
Fixing a generator \(v_i/p^{e_i}\) by \(\exp A\) is equivalent to
\(Av_i\in p^{e_i}\Lambda_p\) since the factor multiplying \(A\)
in \(\exp A-1\) is integrally invertible. Order the \(e_i\) decreasingly.
At any basis choose independent coordinate rows of \(A\mapsto Av_i\)
greedily and complete to a square integral matrix on the Lie lattice.
Its determinant valuation stays bounded on a neighborhood, with a
finite cover by compactness of the bases. If \(R_i\) is the cumulative
number selected at the center, counting modulo a sufficiently deep
power gives log cost to base \(p\) at least
\(\sum_i(R_i-R_{i-1})e_i-O(1)\), \(R_0=0\). The bounded index of the
row image and the initial depth account for the constant. Since
\(R_i\ge\alpha i\) by the characteristic-zero lemma and scalar
extension, summation by parts proves the claim.

### Optimizing the mixed coefficient

For a degree budget \(D\), allow total log cost \(x+O(1)\) in our
product model. Sum only over good primes with nonzero optimal first
layer and denote the corresponding subspaces by \(U_\ell\). By (10)
\[
 \alpha\log |H|\le x+\sum_\ell\log h_{U_\ell}
                         +O(1+\textstyle\sum_\ell1/\ell).
\]
Each such prime costs \(\gg\log\ell\) in log degree, so there are
\(O(x/\log x)\) of them by splitting at \(\sqrt x\). Their reciprocal
sum is \(O(1+\log\log x)\) by the prime estimates above and partial
summation up to \(x\), bounding the tail by the count divided by \(x\).
Also by (10),
\[
 \begin{split}
 \sum_\ell d_{U_\ell}\log\ell&\le x+O(x/\log x),\\
 (\log x)\sum_\ell d_{U_\ell}&\le x+O(x/\log x),
 \end{split}
\]
since the possible shortfall in replacing \(\log\ell\) by \(\log x\)
is at most \((\dim G)\sum_{\ell\le x}\log(x/\ell)\).
Now \(\log h_U\le\lambda d_U\). This proves the upper bound, including
the improvement when \(\lambda=0\).

Choose one optimizer \(U\) attaining \(\lambda\). By
[Chebotarev, natural density, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
applied to the identity class of the fixed finite Galois splitting
field, completely split primes have positive relative density.
Thus for a large fixed \(C_0\) there are at least \(2x/(d_U\log x)\)
good such primes below \(C_0 x\) for large \(x\). Each first layer
costs at most \(d_U\log x+C_1\) in log degree by (10) with equality
to the stated precision, for a fixed \(C_1>0\). Take
\[
       \left\lfloor\frac{x-C_2}{d_U\log x+C_1}\right\rfloor
          =\frac{x}{d_U\log x}+O(x/(\log x)^2)
\]
of them, including one fixed split prime, with \(C_2\) covering the
base extension. Raise the depth there until the remaining log budget
is bounded. The sum of log savings is the number chosen times
\(\log h_U\) up to \(O(1+\log\log x)\). This proves (8).
When \(\lambda=0\) use the fixed split prime alone for a lower
bound with bounded log error.

## Orthogonal and unitary products

**Corollary (Product formula).**

Suppose the joint rational
Mumford–Tate group is the product of the individual groups. This is
a hypothesis about algebraic groups, before any adelic indices.
Write \(E_i=\operatorname{End}_{\rm Hdg}(V_i)\), \(F_i\) for its
maximal totally real subfield, and \(m_i=\dim_{E_i} V_i\). For each
embedding of \(F_i\) take one block with the following data, from
[the two rank formulas](K3_BRAUER_GROWTH.md#pointwise-stabilizers)
and [Cadoret–Moonen, proof of Proposition 6.2](sources/cadoret-moonen-integral-adelic-mt.pdf#page=15).

| Type | Geometric block | Dimension \(n_i\) | Cost dimension \(d_i\) | Coordinate of \(\pi_1\) |
|---|---|---|---|---|
| Totally real | standard of \(\mathrm{SO}_{m_i}\) | \(m_i\) | \(m_i(m_i-1)/2\) | \(\mathbb Z/2\) |
| CM | standard and dual of \(\mathrm{GL}_{m_i}\) | \(2m_i\) | \(m_i^2\) | \(\mathbb Z\) |

Take \(\beta=\max_i n_i/d_i\). Keep only blocks at this maximum.
For any nonempty subset \(A\) of those blocks, write \(P_A\) for
the sum of its last-column groups and \({\rm pr}_A\) for projection.
Then
\[
 \lambda=\max_A\frac{\log [P_A:{\rm pr}_A\mathcal L_\mu]}
                          {\sum_{a\in A}d_{i(a)}}.                   \tag{11}
\]
To form \(\mathcal L_\mu\), start with a single simultaneous vector.
On each surface it has a 1 at the distinguished embedding carrying
the period, and zeros elsewhere, choosing the CM orientation there
accordingly. Take the span of its Galois orbit. The action permutes
embeddings and changes a unitary sign when it exchanges the chosen
extension of a real embedding to \(E_i\) with its conjugate. All
conjugations in one orbit vector use the **same** Galois element.

Indeed the cost ranks add by projection, and a unitary summand on
its own costs as much as the pair. Thus exactly the indicated sums
are optimal. For the map to the product on \(A\), quotient the source
first by the connected kernel. This maps its fundamental group onto
that of the quotient: a maximal torus maps onto a maximal torus with
connected kernel, hence surjectively on cocharacters. To see the
connectedness, take a maximal torus of the connected normal kernel
inside the source torus. All elements of their intersection centralize
this kernel torus, whose centralizer in the connected kernel is itself.
The remaining map is a central isogeny, whose degree is the index
on \(\pi_1\) since it identifies the coroot lattices. Its kernel is
the component group counted by \(h_U\). This proves (11).

If one surface alone wins, its orbit projects onto the entire group
of its coordinates, hence \(\lambda=0\). In fact \(M(D)\) is comparable
to its single-surface maximum. At good primes with an optimal first
layer the projection of the cover to that surface has connected
kernel by (11) applied to all its blocks. It is surjective on finite
points by the Frobenius argument above. Thus (9) gives exactly the
same favorable first-layer factors for the upper bound as
[(6)–(9) of the single-surface proof](K3_BRAUER_GROWTH.md#the-finite-factors).
Nonoptimal layers cannot improve the ratio. The same product estimate
applies since the selected norms have total logarithm \(O(x)\).
The winning surface alone supplies the lower bound. In particular
a rank-one scalar surface paired with any CM-field surface loses to
the latter, since \(m_{\rm CM}\le10\). The algebraic product hypothesis
is automatic for that pair since the simple Lie algebra of type \(B_{10}\)
cannot be a quotient of a sum of \(\mathfrak{gl}_m\) with \(m\le10\),
so Lie Goursat gives the product.

When at least two surfaces tie, taking all blocks of the winners gives
a positive correction. The sum of coordinates modulo two is the
same on each surface for every orbit vector. For \(r\) rank-one
scalar factors a subset of size \(k\) has index \(2^{k-1}\), recovering
(1) by maximizing at \(k=r\).

### One orthogonal and one unitary winner

For a tied orthogonal and unitary pair in the product case, write
\(m_O=m+1,\ m_U=m\), \(d_O=m(m+1)/2,\ d_U=m^2\) and \(\beta=2/m\).
View \(F_O,F_U\) inside \(\overline{\mathbb Q}\) via the distinguished
embeddings and put \(F_*=F_O\cap F_U\). Then
\[
 \boxed{\displaystyle
 \beta\lambda=\frac{(2/m)\log 2}
 {[F_O:F_*]d_O+[F_U:F_*]d_U}.}                                    \tag{12}
\]
In particular with both real fields rational and \(m=2\), the
coefficient under these hypotheses is \(\log 2/7\).

To verify (12), join an orthogonal and a unitary vertex when the
corresponding embeddings occur together in a conjugate of the period
pair. The relations in the cokernel of (11) are \(e_a\pm e_b=0\)
on each edge, omitting unselected endpoints. Since \(2e_a=0\) on
the orthogonal side, a complete connected component contributes just
one \(\mathbb Z/2\) (parity shows it survives). If any vertex is
omitted, zero propagates throughout that component. In a common
Galois closure with group \(Q\), vertices are cosets of the stabilizers
\(H_O,H_U\), and edges join \(gH_O,gH_U\). Thus components correspond
to cosets of \(\langle H_O,H_U\rangle\), whose fixed field is \(F_*\).
Each component contains exactly the numbers of vertices in (12).
A whole component maximizes (11). If the joint algebraic group is
smaller, (8) uses its actual images and kernels instead.

## Review scope

These are internal written deductions. The fixed-tuple proof uses
the joint rational Mumford–Tate theorem and the maximal Shimura cover.
The uniform proof additionally relies on the dimension-1024
endomorphism-ring input used in the three K3 arguments. No numerical
uniform threshold at the bad primes, leading equivalent in (2),
external review, formal verification or priority determination is
claimed. Independent review should test the spin comparison on limiting
groups, functoriality at the lifted point, the proof for all slope
minimizers, the kernel components after projection, and the budget
estimates for partial torsion.
