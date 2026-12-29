# Weil classes at the primes five and seven

We keep the complex eightfold domain of [W6](WEIL_TRANSFER.md).
It has the rank-eight Eisenstein lattice of [WT2 and WT5](WEIL_PRYM_THETA.md),
with polarization \(\theta\) of type \((1^4,3^4)\). Write
\(K=\mathbb Q(\omega)\), \(\omega^2+\omega+1=0\), \(O=\mathbb Z[\omega]\),
and \(L_A=(\mathbb Q\theta^4+W_K(A))\cap H^8(A,\mathbb Z)\) for the
joint saturation of the polarization line and the two-dimensional
rational Weil space. Algebraicity over a ring means lying in the
span over that ring of classes of signed algebraic cycles.

**Theorem W10 (Smaller set of exceptional primes).**

For every period \(A\) in this domain,
\[
 \begin{array}{c|c}
 \text{coefficient ring}&\text{algebraic submodule}\\ \hline
 \mathbb Z_{(5)}&L_A\otimes\mathbb Z_{(5)}\\
 \mathbb Z_{(7)}&7^8 L_A\otimes\mathbb Z_{(7)} .
 \end{array}                                                     \tag{12}
\]
In particular there is a single integer \(a\ge0\) such that
\(6^a7^8 L_A\) is integrally algebraic for every \(A\). On **every
finite power of a very general member**, all integral Hodge classes
are algebraic over \(\mathbb Z[1/42]\). Over a finite étale cover of
a dense open of level moduli the two labelled norm-one theta
coefficients of W6 can be chosen to span the Weil lattice over
\(\mathbb Z[1/42]\).

The integer 8 in the bound at 7 is the rank of the degree-one
multiplicity space. We have no lower bound for the loss and give
no numerical value for \(a\). This is an internal proof awaiting
independent review.

## Why quotient curves help

[Severn, Theorem A and Appendix A](https://hexagonmath.org/pdf/2610.00387v2)
uses a reflection group of order divisible by both primes to reach
the full period domain rationally. We use exactly the family and
dominance calculation of W9. At 5 and 7 the matrix units of W8 on
the covering Jacobian can have denominators. Instead we work on
Jacobians of **quotient curves**. Permutation modules for the group
give these Jacobians with their own integral pairings. A split
relation among lattices, stronger than equality of ordinary
characters, will suffice.

Here is the algebra needed for the split relation. The broader
character description of the trivial source ring is given by
[Boltje–Carman, Theorem A and §§2.1, 3](https://arxiv.org/pdf/2203.12718).
Their tuples include the character on the normalizer quotient.
We give the argument for the small Sylow groups used here, including
the step that replaces projective terms by linear inductions.

Fix \(p=5\) or \(7\). Use a sufficiently large finite extension of
\(\mathbb Q_p\) with complete valuation ring \(R\), maximal ideal
\(\mathfrak m\) and residue field \(k\). We can and do split all
ordinary and modular representations of the finitely many groups
used below and include roots of unity of their orders. This requires
only a finite extension, by taking matrices for the finitely many
absolutely simple modules over algebraic closures. A lattice is
finite free over the coefficient ring. A permutation lattice has a
basis permuted by the group.

## Split induction

**Lemma W11 (A Sylow subgroup of prime order).**

Suppose \(G\) has Sylow subgroup \(P\) of order \(p\). If the
restriction to \(P\) of an \(RG\)-lattice \(M\) is permutation,
there is an isomorphism
\[
                        M\oplus U_- \simeq U_+,                  \tag{13}
\]
where each \(U_\pm\) is a direct sum of \(\operatorname{Ind}_B^G\lambda\)
for subgroups \(B\) and linear characters \(\lambda\) of order
prime to \(p\). Each such induction is a summand of the permutation
module on \(G/\ker\lambda\) by a cyclic projector.

**Projectives.** Two finitely generated projective \(RG\)-modules
with the same ordinary character are isomorphic. We include the
justification. For each ordinary irreducible choose a stable lattice
by summing translates. The matrix of composition multiplicities
of their reductions has full column rank over \(\mathbb Q\).
Indeed the traces of the simple \(kG\)-modules are linearly
independent as functions on \(G\), by the matrix blocks of the
semisimple quotient of \(kG\). They depend only on the prime-to-\(p\)
part, since the commuting \(p\)-part acts unipotently on each
eigenspace. The number of simples is thus at most the number of
prime-to-\(p\) conjugacy classes. On those classes the ordinary
character table restricted to the columns in question has full
column rank. It factors through the multiplicity matrix by taking
traces with eigenvalues lifted as roots of unity of order prime
to \(p\). Indeed these eigenvalues reduce bijectively and their
multiplicities add in short exact sequences. This proves the rank
assertion.

For a projective \(D\), the rank of Hom from \(D\) to each chosen
lattice equals the dimension of Hom after reduction, by splitting
off from a free module. It is determined by the ordinary character.
Exactness of Hom and the rank assertion determine all dimensions
of Hom from the reduced projective to simple modules. They determine
its semisimple top. Two projectives with the same top are isomorphic
by lifting a top isomorphism and using Nakayama in both directions.
An isomorphism after reduction lifts by projectivity and is invertible
by its determinant.

Every projective therefore admits (13). Multiply the ordinary Brauer
induction identity for 1 by the character of \(D\), using the
elementary subgroups in the proof of [W8, (9)](WEIL_TRANSFER.md).
For a subgroup of order prime to \(p\) the resulting terms are sums
of inductions of linear characters, since a direct product of a
cyclic group and a group of prime power order is monomial as in W8.
If the elementary subgroup has order divisible by \(p\), it has
the form \(P'\times H\) for \(|P'|=p\) and \(H\) of order prime to
\(p\), cyclic or of the preceding monomial type. This includes
the case where \(P'\) comes from the cyclic factor. The restriction
of \(D\) is projective, also after tensoring by a linear character.
In each \(H\)-block the multiplicity is free over \(R[P']\), as
that ring is local (its residue group algebra has nilpotent
augmentation ideal). The block splitting uses the ordinary matrix
units for \(H\), whose order is a unit. Thus these characters too
are induced from \(H\), because the \(P'\)-factor is regular.
Inducing on to \(G\) expresses the character of \(D\) as an integral
difference of linear inductions from subgroups of order prime to
\(p\). Those inductions are projective by averaging over the subgroup.
Moving negative terms across and using the isomorphism criterion
proves the assertion.

**The normalizer.** Put \(N=N_G(P)\). On restriction to \(P\), write
\(M=R^b\oplus R[P]^c\). In \(M^P\) quotient by \(\mathfrak m M^P\)
and the image of the norm from \(M\). This leaves \(k^b\) with an
\(N/P\)-action. The same construction on \(M^\vee\) gives its
dual under evaluation, because invariant vectors on a regular copy
pair to multiples of \(p\). Lift \(k^b\) to an \(R[N/P]\)-lattice
\(V\). For example lift the idempotent defining it in a free module
by completeness (iterate \(e\mapsto3e^2-2e^3\) to square the
error). Lift the two quotient identifications by maps
\(V\to M^P\) and \(V^\vee\to(M^\vee)^P\), averaging over \(N/P\).
Their evaluation matrix is invertible since it reduces to the
identity. This splits off \(V\) over \(N\). The complement restricts
to a free \(R[P]\)-module. In the original decomposition the
projection of the lifted \(V\) onto \(R^b\) has unit determinant,
so that the quotient by its graph is \(R[P]^c\). The complement
is projective over \(N\), by splitting induction from \(P\) using
the unit \([N:P]\).

Finally
\[
 \operatorname{Ind}_N^G\operatorname{Res}_N M
             = M\otimes_R R[G/N]\simeq M\oplus D_0
\]
with \(D_0\) projective. There is exactly one \(P\)-fixed coset,
since \(N\) has unique Sylow \(P\). The other orbits are free.
The augmentation kernel therefore restricts to a free module
(subtract the fixed coset), and the trivial summand splits since
\([G:N]\) is a unit. Tensoring a free group module by a lattice
with diagonal action preserves freeness, by change of basis on
each group coordinate. Again use induction from \(P\). On \(N/P\)
ordinary Brauer induction gives the required split relation for
\(V\), as the matrix units are integral there. Inflate and induce
to \(G\). Together with the projective case this proves (13).

## The coefficient functor on the cover

Let \(C\to\mathbb P^1\) be the regular cover of W9 with its twenty
reflection points. Write \(j:U\hookrightarrow\mathbb P^1\) for the
complement. For a representation lattice \(E\) of \(G\) use the
corresponding local system \(\mathcal E\) on \(U\) and set
\[
              T(E)=H^1(\mathbb P^1,j_*\mathcal E).
\]
We use the convention on sheets in which the reflection local
system has the matrices in W9. Exchanging the representation and
its dual has no effect on the pair of conclusions. All coefficient
constructions commute with flat extensions between the rings used
here, by finite surface cochains and the invariant stalks.

For a permutation lattice on \(G/B\), \(T\) is exactly the first
cohomology of \(C/B\). Indeed its direct image from the compact
curve is the invariant-stalk extension, and the finite map has
no higher direct images. The dot product on sheets induces the
ordinary curve pairing. For instance represent parabolic classes
by compactly supported lifts on the punctured sphere and integrate
the sum of the sheet pairings there. Such lifts exist since these
classes restrict to zero on the collars of the punctures. This also
shows that transpose matrices give adjoint maps. In particular
there is no division by \(|B|\) in this identification.

Between two permutation lattices a coefficient homomorphism has
matrix entries constant on orbits of ordered pairs of sheets. An
orbit matrix acts on \(T\) by pullback to the curve of that orbit
followed by trace to the other curve, since this is the map on
the open and restriction of \(H^1\) to the open is injective.
These are maps of Jacobians on degree one with integral coefficients.
For direct sums use products of Jacobians. If \(E\) is a direct
summand of a permutation lattice, its dual embeds by the transpose
of the splitting projection. The resulting two \(T\)-modules pair
perfectly, as dual summands of the unimodular ambient lattice.

We will also use rational coefficient representations. Their \(T\)
carry the Hodge structure obtained by taking a summand of copies
of the regular system over \(\mathbb Q\). All rational coefficient
maps are Hodge maps by the orbit argument and semisimplicity. If
two coefficient lattices are defined over \(\mathbb Z_{(p)}\),
their \(RG\)-maps are \(R\)-linear combinations of maps over
\(\mathbb Z_{(p)}\). This follows by flat base change on the kernel
of the intertwining equations. Whenever their \(T\)'s are realized
by abelian varieties with the stated \(p\)-local Betti lattices,
the induced degree-one maps are \(R\)-linear combinations of
homomorphism pullbacks. Indeed one clears denominators prime to
\(p\) on integral homology, and an integral Hodge map gives a
holomorphic homomorphism of complex tori, algebraic by projectivity.
We use this observation also for maps into an embedding summand
by first including into the full rational pair.

**Volumes of permutation summands.** For \(M\) satisfying W11, fix
any split realization in a permutation lattice. Such a realization
exists by (13). Then \(\det T(M)\) has an algebraic generator over
\(R\) on the ambient product of Jacobians.

First take \(M=\operatorname{Ind}_B^G\lambda\) of (13). The cyclic
projector on the curves \(C/\ker\lambda\to C/B\) picks the desired
summand, with \(\lambda\) or its inverse according to convention.
Its order is a unit, and the nontrivial inertia of the quotient
cover has order two if present. Apply W7 for order greater than
two. For order one or two the summand is symplectic and its volume
comes from projecting the appropriate divided theta power as in
W8. This works even if \(p\mid |B|\). For sums take external products.

For general \(M\), apply the isomorphism \(U_+\to M\oplus U_-\)
to split a volume into two slots. More explicitly, on the ambient
permutation lattices precompose with projection to \(U_+\) and
postcompose with the chosen inclusions. Apply the top exterior
power of the resulting map on \(T\), realized on Jacobians by the
mixed Poincaré kernels of W6. Those kernels work between products
of Jacobians of different dimensions as well. If the source is
\(J\) of dimension \(g\) and the target abelian variety is \(B'\),
use \(P_J^{[2g-k]}\) first, then the divided \(k\)-th power of
\(\sum a_i(1\times f_i)^*P_J\) on \(J\times B'\) for the desired
map \(\sum a_i f_i^*\), with \(f_i:B'\to J\). Its expansion is
algebraic over \(R\) since all individual divided powers are
pullbacks. For a product \(J\), \(P_J\) is the sum of the kernels
of its factors. This proves the exterior action without any
factorial restriction. The determinant of a direct sum goes to
the exterior product of the two individual determinants with a
unit coefficient. Contract the second with the algebraic volume
for \(U_-^\vee\) in the dual realization by the perfect pairing
and the complementary Poincaré kernel of W6. This gives the desired
volume of \(T(M)\). The contraction is needed to extract the individual factor
from the algebraic tensor.

## The reflection lattice at the two primes

**Proposition W12 (The two local models).**

Let \(E=O_{(p)}^6\) in the original coordinates of W9, viewed over
\(\mathbb Z_{(p)}\), where \(O_{(p)}=O\otimes\mathbb Z_{(p)}\).
Then \(T(E)\) is a polarized degree-one lattice, perfect at \(p\),
whose rational period map has the open image of W9. Each of the
two embedding summands of \(E\otimes R\) restricts to a permutation
lattice at 5 and to an augmentation ideal at 7 for the respective
Sylow subgroup.

Here are the small finite calculations. Use the original roots of
[Severn, Appendix A, pp. 27–28](https://hexagonmath.org/pdf/2610.00387v2)
and write \(s_i\) for the corresponding reflections. They have
entries in \(O[1/3]\). Roots numbered \(1,2,3,7,9,10\), as rows,
have determinant \(1-\omega\). The word \(s_2s_9s_3s_7\) permutes
the coordinate lines by \((1\,2\,3\,6\,4)\) with respective weights
\(\omega,\omega^2,1,\omega^2,\omega\) in this cyclic order. It
fixes coordinate five. The product of the weights is one, so scaling
the basis by units makes this a permutation. The word
\[
                  s_{10}s_9s_1s_4s_3s_2s_4s_6s_7s_2
\]
has seventh power one and first diagonal entry \(-1/3\).
The [finite check](check_weil_sylow.py) verifies the minor and
both words by acting on three times each coordinate vector.

For each prime the indicated cyclic subgroup is Sylow. A larger
\(p\)-group contains a subgroup of order \(p^2\), for example by
taking a central subgroup of order \(p\) and lifting one of order
\(p\) in the quotient. A primitive \(p^2\)-th eigenvalue has degree
\(p(p-1)>6\) over \(K\). For the elementary abelian case, a faithful
representation needs two independent character directions, each
with orbit of size \(p-1\) over \(K\), again impossible in dimension
six. Here \(K\) and the \(p\)-power cyclotomic fields are disjoint
by the cyclotomic degree formula.

At 7, \(O\otimes\mathbb Z_7\) is split. On each embedding, a faithful
six-dimensional representation of \(P=C_7\) over \(\mathbb Q_7\)
is the single cyclotomic representation, since \(\Phi_7(1+x)\)
is Eisenstein. Its lattice is a fractional ideal in
\(\mathbb Z_7[\zeta_7]\), a discrete valuation ring by the same
Eisenstein equation. Thus it is isomorphic to the augmentation
ideal \(I_P\subset\mathbb Z_7[P]\) via
\(f(\zeta_7)\mapsto f(g)(g-1)\) after scaling, for a generator
\(g\). This persists after extension to \(R\). A permutation basis
of size six would force trivial action.

**Perfectness and the period map.** Equip \(E\) with the positive
invariant form \(\operatorname{Tr}_{K/\mathbb Q}(\bar x^t y)\),
perfect at both primes. Both the local system and its dual have
zero coinvariants, since the images of \(1-s_i\) contain the roots
(use \(1-s_i\) on the root and invert 2) and the displayed minor
is a unit. In particular
\[
               H^2(\mathbb P^1,j_*\mathcal E)=0 .                \tag{14}
\]
Indeed extension by zero has the same degree-two group, since the
difference is supported on points. Compactly supported degree two
is the module of coinvariants by surface duality. The same holds
after projection to either embedding over \(R\).

For detail on the integral pairing, remove small open discs about
the punctures. Denote the resulting compact surface by \(S\).
The parabolic group \(T(E)\) identifies with the image of relative
in absolute degree one, by restriction to the boundary circles
(the low degree sequence for \(j\)). Absolute degree one is free
because \(H_0\) of the dual system vanishes, by universal coefficients.
Relative degree one is free as well, by duality and the fact that
\(S\) retracts to a graph. Relative and absolute degree one pair
perfectly, by Poincaré–Lefschetz duality and universal coefficients.
The image is saturated since degree one on the boundary is free,
being a sum of coinvariants of involutions with 2 invertible.
The relative kernel annihilates this image by compatibility of
the two pairings, and is its whole annihilator by rank and
saturation. Restricting functionals to a direct summand now gives
a perfect alternating pairing on \(T(E)\).

Rationally this form polarizes the Hodge structure with the curve
sign convention. Indeed the diagonal map into regular copies
\(v\mapsto(g^{-1}v)_{g\in G}\) pulls back the sum pairing with the
positive trace metric on coordinates to \(|G|\) times the given
pairing. This follows by the same compact support calculation as
for permutation systems. A positive rational metric on the constant
coordinate space preserves positivity by diagonalization. Only
positivity uses this rational comparison. The integral perfectness
comes from the preceding surface argument. The two embedding systems
give the reflection multiplicity spaces of W9. In particular each
has rank eight, and the Hermitian space is rationally split by the
common isotropic subspace of the twist maps.

Choose an integral lattice realizing \(T(E)\) at \(p\), for example
the integral span of a \(\mathbb Z_{(p)}\)-basis. The dual lattice
with the complex structure from the weight-one Hodge structure gives
an abelian variety \(A'\). Indeed the inverse polarization pairing
with the appropriate sign is a Riemann form on homology after
clearing denominators prime to \(p\). We can make the choice on
a simply connected period chart. This proves W12.

## Producing the two volumes

Write \(X\) for either embedding summand of \(E\otimes R\).

At 5, apply W11 and the volume construction to \(X\). Its chosen
split realization in a permutation lattice has a coefficient
projection back to \(X\). Follow by inclusion into \(E\otimes R\)
and use the exterior action from the product of Jacobians to \(A'\).
The maps are over \(R\) as explained above. This supplies a generator
of \(\det T(X)\) on \(A'\).

At 7, put \(F=R[G]\otimes_R X_{\mathrm{triv}}\), with the action
only on the regular coordinate. Use
\[
 \begin{split}
 i:X&\longrightarrow F,\qquad v\longmapsto
                      \sum_{g\in G} g\otimes g^{-1}v ,\\
 r:F&\longrightarrow X,\qquad g\otimes v\longmapsto gv .
 \end{split}
\]
These are equivariant, \(ri=|G|\), and the quotient \(Q=F/iX\)
is free over \(R\) since the identity coordinate splits \(i\)
as a module map without group action.

The restriction of \(Q\) to \(P\) is permutation. To see the
integral point, write \(F|_P=R[P]^b\) and use W12 to identify
\(X|_P=I_P\otimes_{\mathbb Z_7}R\). In the image of the generator
\(g-1\) of this ideal (now \(g\) generates \(P\)), each coordinate
is killed by the norm and hence is \((g-1)u_j\). Some \(u_j\)
is a unit in \(R[P]\). Otherwise all reduce to multiples of
\(g-1\) in \(k[P]=k[t]/(t^7)\) with \(t=g-1\). The nonzero element
\(t^6\) of the reduced ideal would map to zero, contradicting
the split injection over \(R\). Row operations over \(R[P]\)
therefore put the ideal in a single regular coordinate. Its quotient
there is trivial of rank one. This proves the assertion and applies
also to \(Q^\vee\) by dualizing the permutation basis.

The sequence
\[
           0\longrightarrow T(X)\xrightarrow{T(i)}T(F)
               \xrightarrow{\pi} T(Q)\longrightarrow0            \tag{15}
\]
is exact over \(R\). Invariant stalks give exactness of the
coefficient sheaves because local inertia has order two.
Surjectivity follows from (14). The connecting map in degree zero
has torsion image by rational splitting, hence zero by freeness
of \(T(X)\). Both other terms are free by the permutation
realizations.

Use W11 for \(F\) and \(Q^\vee\). Contract a generating volume
of \(T(F)\) against the pullback by \(\pi\) of a generating dual
volume of \(T(Q)\). The result is a primitive generator of
\(\det T(iX)\) **in the ambient Jacobian product**, since (15)
splits over \(R\) as free modules. To make the cycle operation
explicit, send \(u\in T(F)\) to \((u,\pi u)\) using a split
permutation realization of \(Q\) in the second coordinate.
Apply the exterior action, keep degree \(\mathrm{rk}\,T(Q)\)
there by the Jacobian degree projector, and pair with the dual
volume by the mixed kernel. In a basis of the kernel followed
by lifts of a quotient basis, only the quotient lifts can enter
the second slot. Their contribution is a unit.

Passing from this ambient class to \(A'\) is the remaining loss.
Apply the exterior action of \(T(r)\) followed by inclusion into
\(T(E)\otimes R\). On the kernel generator this multiplies by
\(|G|^8\), since \(ri=|G|\) on a system whose \(T\) has rank eight.
The Sylow calculation gives \(v_7(|G|)=1\). Thus \(7^8\) times
a generator is algebraic on the required factor. This computation
does not identify the kernel volume on the product with an
integral volume on its isogeny factor.

## Transport and the uniform integer

For both primes the two exterior lines together give the full
localized Weil lattice after extension to \(R\), since the
Eisenstein action splits étale there. Faithful flatness gives the
claims on \(A'\) over \(\mathbb Z_{(p)}\). The W6 lattice matching
argument applies since both source and target are rationally split
with perfect alternating form at \(p\), and both have the
conjugate adjoint action. Choose locally unimodular rational
hyperbolic bases as in W6, using that 2 and 3 are units. The
corresponding isogeny has degree prime to \(p\), so the conclusion
holds on an analytic open of the fixed domain by W9 and W12.

Use the Hilbert argument of W6 on level moduli with the condition
that the localized span of the two cycle classes in the plane
**contains** the stated multiple of the plane lattice. This
condition is invariant under parallel transport. Such a pair
exists at each point of the open by clearing denominators prime
to \(p\). A parameter component maps onto the entire base, giving
the asserted inclusion at every point. The polarization line is
supplied by \(\theta^4/4!\) and the joint index in WT2 is three.
This proves (12).

For each fibre quotient of \(L_A\) by the integrally algebraic
classes in it, W6 gives an annihilator \(210^e\) independent of
the fibre. Equation (12) kills the 5-part and bounds the exponent
of the 7-part by \(7^8\). Thus \(6^e7^8\) works everywhere.
Over \(\mathbb Z[1/42]\) the plane itself is algebraic. Repeating
the final Hilbert construction of W6 with this ring gives two
relative cycles on a finite étale cover of a dense open. In
the sum over \(a\in 1+3O\) only the identity has norm one,
so the two labelled coefficients give the claimed basis.

## Powers at 5 without alternating projectors

The last step of W6 on powers divided by \(7!\) and \(8!\).
We give the replacement, working over \(R\) at 5. The polarized
lattice and the two volume lines determine the following operations.

First, every \(\theta^{[b]}=\theta^b/b!\), \(0\le b\le8\), is
algebraic over \(\mathbb Z_{(5)}\) throughout the domain. In fact
over \(\mathbb Z_{(5)}\) itself, \(E\) restricted to \(P=C_5\)
is permutation by the weighted basis change in W12 and a basis
of \(O_{(5)}\) over \(\mathbb Z_{(5)}\). Thus \(E\) is a summand
of its restriction induced back to \(G\), by the diagonal and
evaluation maps with composite \([G:P]\), a unit. The same holds
for \(T(E)\) in degree one of a product \(J\) of quotient Jacobians.
Clearing denominators gives homomorphisms \(A'\to J\to A'\)
with composite multiplication by an integer prime to 5.
Every divisor class on \(J\) has algebraic divided powers locally
at 5. Indeed if \(f\) is the homomorphism of the line bundle into
the dual, identified with \(J\) by its principal polarization, then
the pullback of \(P_J\) by \((1,f)\) is twice the divisor class up
to sign. This follows by adding the two cross terms of its alternating
form, or by restricting the associated mixed bundle to the diagonal.
Use the divided powers of \(P_J\) and invert 2. Pullback along both
maps gives all divided divisor powers on \(A'\), since multiplication
acts by a unit. This property passes to the matched target on the
open by the two directions of the prime-to-5 isogeny. The classes
\(\theta^{[b]}\) are integral by expansion in an alternating basis
and parallel, so the same Hilbert argument applies.

Write \(H^1(A,R)=V\oplus V^*\), with the two rank-eight summands
identified as duals by the polarization. A volume in either summand
can be pulled back by addition from any number of copies and split
into prescribed exterior degrees on the copies. All such components
are algebraic. To isolate one degree, scale that copy by endomorphisms
from \(O\). On a pure volume expansion the degrees \(0,\ldots,8\)
are weighted by the corresponding powers of the chosen embedding
of that scalar. There are 25 distinct residues since 5 is inert.
Nine distinct residues give an invertible Vandermonde matrix over
\(R\). Repeat for all copies. In particular these are exterior
coproducts with coefficients \(\pm1\).

Any dual exterior slot \(\bigwedge^b V^*\) can be replaced in the
invariant calculation by \(\bigwedge^{8-b}V\), using complementary
indices and a volume. The inverse operation is available on cycles.
Take the dual coproduct of degrees \(8-b,b\), place its first slot
on the input factor, multiply there by \(\theta^{[b]}\) and integrate
out the factor. The resulting map
\[
                 \bigwedge^{8-b}V\longrightarrow\bigwedge^b V^*
\]
is an equivariant isomorphism over \(R\). In paired bases with
\(\theta=\sum x_i y_i\) for \(x_i\in V,\ y_i\in V^*\), the only
surviving first slot has the same index set as the input, with
the complement supplied by \(\theta^{[b]}\). The output is the
complementary dual wedge, with a sign and a unit from the top
pairing. This also handles \(b=0,8\).

It remains to generate the invariant lattice inside a tensor product
of \(\bigwedge^{a_j}V\). Use increasing basis words within each
slot. Embed each exterior power in tensor space by the signed sum,
with no division. The lexicographically first word of a nonzero
invariant over the fraction field is increasing within each slot
and has the prefix inequalities of W6, by its two-letter argument.
Thus it has equally many of each of the eight letters and the
\(r\)-th occurrences of the letters are in increasing order for
each \(r\).

For each \(r\) take one volume and split it by exterior coproduct
into the slot sizes occupied by those \(r\)-th occurrences. Multiply
the resulting tensors on the same slots. This is algebraic. Its
first word is the desired word, with coefficient a unit. To check
this, in each volume allocate the smallest remaining letters to
the next slot. These allocations reproduce the word, with no
collision in a slot. At the first slot where any allocation differs,
the increasing list from each volume is coordinatewise at least
its greedy list, and one is strictly larger somewhere. Sorting their
union preserves the weak inequalities and the total sum increases.
Thus another nonzero allocation cannot give the same or an earlier
word. In the exterior coproduct the greedy term occurs just once.
Subtract a multiple to eliminate the first word and repeat in the
finite order. This proves generation over \(R\), even when the
number of slots is unbounded.

For example the word \(12345\mid123678\mid45678\) in degrees
\((5,6,5)\) uses two volumes. Their respective splittings are
\((5,3,0)\) and \((0,3,5)\). In the middle slot the first volume
contributes \(678\) and the second \(123\). Sorting changes only
the sign. No factor of \(5!\) enters at either end.

By the genericity argument of W6 the Hodge classes on all powers
of a very general member are invariant over the fraction field
under the special linear action. Decompose each exterior power of
\(V\oplus V^*\) into its separate bidegrees, use the dual-slot
replacement and the pure calculation, and multiply the two slots
for each copy by diagonal pullback. This produces the full integral
invariant lattice over \(R\). Descent at 5 and W6 at all larger
primes except 7 prove the assertion over \(\mathbb Z[1/42]\).

## Remaining question and checks

At 7 the primitive kernel volume in (15) is obtained before the
last map to the eightfold. A \(G\)-lattice retraction of \(i\)
cannot remove the loss. It would make \(X|_P\) projective over
\(R[P]\), hence free, impossible in rank six. More generally
every coefficient map \(F\to X\) composes with \(i\) to a scalar
divisible by 7. Indeed it is a scalar by absolute irreducibility,
and its trace is a multiple of \(|G|\) by summing conjugates of
the map on the identity coordinate, while 6 is a unit. This is
a limitation of these maps. The index of the actual cycle image
could be smaller. The remaining middle-lattice primes are 2, 3
and 7, with joint saturation still relevant at 3.

From the repository root run `python3 research/arithmetic/check_weil_sylow.py`
with CPython 3.12.3, the standard library and assertions enabled.
It imports the ten original roots and exact Eisenstein operations
from [the W9 checker](check_weil_transfer.py). The internal run
confirmed the determinant \(1-\omega\), weighted five-cycle and
order-seven word in W12. The finite calculation tests only those
inputs to the proof. Independent review should check the integral
split induction, the pairings on the quotient Jacobians, exactness
of (15), the map to the marked factor and the exterior coproduct
argument separately. No independent replay or formal verification
is recorded.
