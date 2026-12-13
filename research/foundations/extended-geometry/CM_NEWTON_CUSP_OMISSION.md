# Cusp omission for continued horizontal Hodge lines

The [finite lifting bound](CM_NEWTON_FINITE_LINE_LIFTING.md) allows a
genuine gap between projective and vector radii. There is a second
constraint, independent of the size of that gap. The disk cannot
reach a point of nontrivial local monodromy. This rules out the
[rank-corrected disk threshold](CM_NEWTON_HORIZONTAL_MINOR_RANK.md)
also in genus zero.

Use the neat Hilbert modular family on an open \(U\) of
\(C=\mathbf P^1_K\) of that criterion, with real cubic action by \(F\).
Keep the nonzero partial Kodaira–Spencer coordinates at \(x\).
Call a point of \(C-U\) a cusp here if its local monodromy on
degree one is nontrivial. Let \(b\) be their geometric count.
In particular we do not count arbitrary deletions. The local
monodromies are unipotent, and being nonidentity is simultaneous
on all three summands: the Betti action is linear over \(F\).
The condition is unchanged under change of embedding, by the
nonvanishing of the nilpotent logarithmic residue. Indeed in a
lattice with nilpotent residue \(N\) the connection is formally
equivalent to the constant logarithmic matrix \(N\): the successive
operators \(j+\operatorname{ad}N\), \(j>0\), are invertible. Over
the complex numbers the transformation converges locally by the
power series recursion (the inverses are \(O(1/j)\)). The same
formal normal form works in characteristic zero over any extension
field, without needing its convergence there. By the
[punctured sphere argument](CM_NEWTON_HORIZONTAL_MINOR_RANK.md)
there are at least four nonidentity generators, so \(b\ge4\).

## A good component carrying a horizontal tensor

**Lemma (constant isogeny class).** Let \(O\) be the integers in
a finite extension of \(\mathbf Q_p\) with finite residue field \(k\).
Take a smooth affine curve over \(O\) with geometrically connected
special curve \(B\), and an abelian scheme of relative dimension
three with self-adjoint real cubic action up to isogeny and
polarization on it. Work on the geometric rigid generic fiber of
the completion along \(B\). Suppose a rank-two de Rham summand
has a nonzero horizontal section of its \(e\)-th symmetric power,
\(e>0\), which is a pure power at each point. Then the special
abelian scheme is isogenous at the generic point of \(B\) to a
constant one after a finite separable extension of the function field.

Here the hypothesis is on the entire tube of a nonempty algebraic
open of the component. Existence on individual residue disks would
give no such conclusion. We may shrink \(B\) further and extend
constants so all actions, embeddings, a point \(P_0\in B(k)\),
and the component are defined over the chosen fields. The section
itself can have \(\mathbf C_p\) coefficients.

**Frobenius on the tube.** We spell out the comparison used in the
proof, particularly for ramified coefficients. Write \(q=|k|\).
Choose an \(O\)-linear lift \(\sigma\) of the \(q\)-power endomorphism
on the affine formal base, by successive smooth lifting. There is a
horizontal pullback
\[
  \Phi:\sigma^*H^1_{\rm dR}\longrightarrow H^1_{\rm dR}
\]
on the tube, from the relative \(q\)-power Frobenius of the special
family. At a point fixed by \(\sigma^d\), its iterate is the
cohomological pullback of the \(q^d\)-Frobenius of the special
fiber at that point. This last assertion concerns lifts of points
rational over \(k_d=\mathbf F_{q^d}\). Each has a unique such lift
in its residue disk: the derivative of \(\sigma^d\) reduces to zero
and the fixed point equation is étale there.

Here is a direct degree-one construction. A map of the reductions
of two smooth proper abelian schemes over the affine formal base
induces a pullback on completed relative de Rham cohomology after
inverting \(p\). Use local lifts on affine formal charts refining
the inverse images of affine target charts. Such lifts exist by
smoothness and are congruent on overlaps modulo a uniformizer
\(\pi\). For a cocycle of relative closed one-forms \(\omega_i\)
and functions \(g_{ij}\), \(dg_{ij}=\omega_j-\omega_i\), take
\[
 h_i^*\omega_i,\qquad h_i^*g_{ij}+\int_{h_i}^{h_j}\omega_j.
\]
Use the diagonal primitive with zero constant term as in
[the degree-one comparison](CM_NEWTON_FINITE_LINE_LIFTING.md).
In étale coordinates a term of degree \(m>0\) in the differences
has denominator at worst \(m\), by radial integration. Thus the
series converges since \(|\pi|^m |1/m|\to0\), with bounded
denominators even in the ramified case. Integral cocycles suffice
after clearing a fixed denominator by proper formal cohomology
and the de Rham base change theorem for abelian schemes.

Additivity of the primitive in three nearby arguments gives the
cocycle identity, and changing lifts changes the result by a
coboundary. Substituting a coboundary gives a coboundary by the
fundamental theorem for the difference of a function. These
identities commute with chart refinements. The construction is
functorial: for composite lifts split the path between the two
composites first by changing the outer lift, then by changing the
inner one, using pullback of the diagonal primitive for the latter.
The integral of a difference \(dg_{ij}\) supplies exactly the
endpoint changes in the Čech functions. It commutes with base
change and is horizontal by the mixed differential calculation
in the same comparison: differentiating the integral gives the
integral of the mixed derivative plus the two endpoints, which
form the correction by a coboundary. Equivalently, for a base
derivation, write the absolute lifts along the two maps as a
relative form plus a base coefficient. The relative part of the
contracted exterior derivative is the derivative of the relative
form minus the relative differential of that coefficient. The
difference on overlaps is the difference of the base coefficients.
All differentiation here is continuous on formal charts after
inverting \(p\). For maps lifting globally this is ordinary
pullback. It is additive on homomorphisms of abelian schemes on
the special fiber, by functoriality with products and the degree-one
Künneth decomposition (addition pulls a class to the pair of its
two restrictions). This proves the claimed properties by applying
the construction to Frobenius. The map is invertible by the
relative Verschiebung and multiplication by \(q\), and respects
\(F\) by naturality. In particular it acts linearly on sections
over \(\mathbf C_p\), using the lift fixing the coefficient field.

**Pure powers.** Evaluate horizontal sections of the symmetric
power at the fixed lift of \(P_0\). This is injective by uniqueness
of the differential equation and geometric connectedness of the
tube of the smooth geometrically connected special curve. For
example after base extensions the smooth integral formal model
has irreducible special fiber, and reduction of primitive functions
shows the affinoid algebra is a domain. The image \(W\) is a
finite-dimensional subspace stable under the invertible fiber
Frobenius. The lines in the rank-two fiber whose \(e\)-th powers
belong to \(W\) form a nonempty closed subset of a projective line.
It is preserved bijectively by Frobenius. If finite, take a periodic
point. For the full line, take an eigenline. Thus for some \(r\ge1\)
there is a horizontal section \(w\) with
\[
                    \Phi^r w=\beta^e w
\]
where \(\beta\ne0\) is the corresponding eigenvalue on the line
at the base point. Here the operator on sections includes pullback
by the base map. The chosen section is everywhere a nonzero pure
power: near the base point transport a vector representing it and
use uniqueness, then use the defining polynomial relations of
the pure-power cone and the identity principle. This use of
purity avoids confusing the middle eigenvalue of an even symmetric
power with a rank-two eigenvalue.

**From one label to the special family.** Let \(P\in B(k_d)\).
At its fixed lift \(\Phi^{rd}\) preserves the line underlying
\(w\), with eigenvalue \(\gamma\) satisfying
\(\gamma^e=\beta^{ed}\). Hence \(\Phi^{r e d}\) on this line has
eigenvalue \(\beta^{ed}\). In this expression the exponent is
\(r\cdot e\cdot d\).

For clarity, over a finite field of size \(Q\), the Frobenius
endomorphism \(\pi_Q\) on such a fiber satisfies
\[
         \pi_Q^2-a\pi_Q+Q=0,\qquad a\in F .
\]
Indeed on a prime-to-characteristic rational Tate module each
\(F\)-component has dimension two after splitting coefficients.
The multiplicities are equal by rationality of the characteristic
polynomial of a primitive field generator, and sum to six. The
polarization restricts nondegenerately to each component, so the
determinant on each is \(Q\). The three traces are the embeddings
of one \(a\), since the traces of \(u\pi_Q\) are rational for
\(u\in F\) by the characteristic polynomial theorem for abelian
endomorphisms, and the field trace pairing is nondegenerate.
Cayley–Hamilton and faithfulness on the Tate module give the
identity in rational endomorphisms. It therefore holds also for
the pullback just constructed on the de Rham lift of that fiber.

Apply this identity to \(Q=q^{r e d}\). The trace in the chosen
embedding is \(\beta^{ed}+Q/\beta^{ed}\), exactly that for
\(P_0\) over the same field. One embedding determines the element
of \(F\), hence the full Tate polynomial.

There is a power ambiguity here. For the two rational Tate
representations \(\rho,\rho_0\) of the family and the constant
fiber on \(\pi_1(B)\) we have equality of the characteristic
polynomials **after raising the matrices to \(re\)** on Frobenius
classes. By Chebotarev for a curve over a finite field and
continuity this holds on every element. Take an odd auxiliary
Tate prime \(\ell\ne p\) and restrict to the common kernel of the
two residual representations. There each eigenvalue is in
\(1+\ell\overline{\mathbf Z}_\ell\), where raising to \(re\)
is injective by the logarithm, even if \(\ell\mid re\).
The original characteristic polynomials therefore agree on this
open subgroup. The corresponding finite étale cover has function
field finitely generated over \(\mathbf F_p\).
By [Zarhin, Theorem 1.2](https://arxiv.org/abs/1301.5594),
including characteristic two, the two Tate modules there are
semisimple and the Tate homomorphism map is onto. Character
equality gives isomorphic modules, hence an isogeny: approximate
an invertible map by a rational homomorphism and clear denominators.
\(\square\)

In particular, on the normalization of a component carrying this
special family there can be **no toric specialization** of a
semi-abelian extension. Pull to the normalization in the finite
extension just found. A generic isogeny and its reverse up to
multiplication extend over the normal curve by
[Lan, Proposition 3.3.1.5](https://www.kwlan.org/articles/cpt-PEL-type-thesis-revision.pdf).
A torus maps trivially into an abelian variety, contradicting their
composite on a nonzero torus.

## Omission of the cusps

**Theorem (cusp omission).** Let a nonconstant analytic map from
an open disk over \(\mathbf C_p\) to \(C\) send its center to \(x\).
If the projective horizontal line starting at a Hodge line continues
meromorphically on the disk, the map omits all \(b\) cusps. This
holds also for the exceptional primes of the finite lifting bound.

**Reduction to a rational map.** Suppose a cusp is hit. Work inside
a strict closed subdisk centered at zero with the hit in its
interior, and rescale to radius one. By
[finite-place lifting](CM_NEWTON_FINITE_LINE_LIFTING.md) some
positive tensor power of the vector continues meromorphically
on a neighborhood. It is a horizontal section of the symmetric
power, everywhere a pure power away from the deleted points, by
the equations at its germ. In regular frames it cannot have a
pole at an ordinary point of the equation, by comparison of leading
orders. The following details allow the initial substitution to
have arbitrary \(\mathbf C_p\) coefficients.

There are finitely many inverse images of \(C-U\) on this closed
disk. Precompose by a disk automorphism fixing zero and sending
distinct sufficiently close algebraic approximations of those
source points to the original points. Indeed add to the identity
the interpolation polynomial for the small errors with value zero
at zero. Its Gauss norm can be made less than one because the
limiting interpolation matrix is invertible. This gives an
automorphism by contraction. Write the new map in homogeneous
coordinates by two analytic functions without common zeros
(cancel common factors by preparation). Approximate these uniformly
by polynomials over \(\overline{\mathbf Q}_p\) matching the target
value at zero and the contact with each deleted point. Specifically
impose vanishing of the linear combination defining each target
through orders strictly below its contact multiplicity. These are
finite linear conditions over \(\overline{\mathbf Q}_p\), so exact
corrections of arbitrarily small norm are possible by interpolation
or a fixed right inverse on the image. Sufficiently close pairs
have no common zeros on the disk by the unit ideal condition.
Each linear combination for a deleted point is its prescribed
polynomial factor times a unit, still so after approximation by
continuity of division by that fixed monic factor. Hence all contacts
on the disk are unchanged, and the map is nonconstant.

For precision, horizontal transport to the approximating pullback
exists on the same closed disk. Away from small disks about the
contacts use ordinary Taylor transport for sufficiently close
arguments. On a contact disk use a target parameter \(u\) at the
deletion. The new parameter is \(u(1+\epsilon)\) with
\(\|\epsilon\|\) as small as desired by the fixed factorization.
Use transport from \(u\) to \(u(1+w)\), evaluated at
\(w=\epsilon\). In a logarithmic frame with equation
\(u\,dY/du=A(u)Y\) the matrix in \(w\) is
\(A(u(1+w))/(1+w)\), uniformly bounded on a fixed smaller closed
\(w\)-disk, including \(u=0\). In both calculations a uniform
positive transport radius follows from the power series recursion:
after scaling the matrix to integral coefficients, \(n!\) clears
coefficient \(n\). The complement of the contact disks is
quasicompact, with rational coordinate and frame charts away from
their poles, so only finitely many such bounds are required. Use
overlapping annuli to glue. The transports agree by uniqueness of
the local Taylor solution in the second argument and commute with
the pulled-back connections by the two endpoint differential
equations (differentiate the local fundamental matrix times its
initial inverse). At zero the transport is the identity. Thus the
rational approximation also carries the horizontal pure tensor,
including its specified value at zero. From now on all the
algebraic data can be taken over a finite extension of \(\mathbf Q_p\).
The horizontal section can still be defined over \(\mathbf C_p\).

**An integral model.** After a finite cover of the rational source
and extension of constants, use a principally polarized family
isogenous to the given one and full auxiliary level prime to \(p\).
For example choose a maximal isotropic subgroup of the polarization
kernel on the smooth characteristic-zero locus and divide by it.
The subgroup becomes constant after a finite étale cover there.
The induced principal polarization pulls back to the original
polarization (equivalently enlarge the symplectic lattice to a
self-dual one using a Lagrangian of its discriminant group).
Thus the rational \(F\)-action is still self-adjoint. Isogeny
identifies the characteristic-zero connections and the Hodge
subspaces. Take a smooth projective connected normalization \(X\)
of the resulting finite cover, with map \(j:X\to\mathbf P^1\)
to the source.

We use [Lan's arithmetic compactification](https://www.kwlan.org/articles/cpt-PEL-type-thesis-revision.pdf)
in the Siegel case, forgetting the multiplication. In the March
2021 revision use Definitions 1.2.1.18, 1.4.1.1 and 5.3.2.1,
Theorem 6.4.1.1, Proposition 7.3.1.4 and Theorem 7.3.3.4.
The symplectic lattice is self-dual, the order is \(\mathbf Z\),
and the type is C, so even \(2\) is allowed, taking sufficiently
fine neat prime-to-\(p\) level. This gives a projective integral
compactification carrying the universal semi-abelian extension.
Extend the moduli map on \(X\) by properness and take the graph
closure with the source model \(\mathbf P^1_O\). Take a semistable
curve model dominating that closure after finite extension by
[Liu, Theorem 4.5](https://doi.org/10.1112/S0010437X05001557)
(applied to \(j\) and these models). We need only the resulting
normal model \(\mathcal X\) with reduced nodal geometric special
fiber, a morphism to the original source model and a semi-abelian
scheme \(G\). Enlarge constants to split components and nodes.

By Lan, Proposition 3.3.1.5, the multiplication extends after
clearing denominators. On the abelian locus the polarization
compatibility persists, as in Remark 5.3.2.2. The toric rank at
every geometric point is zero or three by the action of \(F\)
on the rational characters of a nonzero torus. It is upper
semicontinuous by Lemma 3.3.1.4. At any preimage of the chosen
cusp on the characteristic-zero curve the rank must be three:
an abelian extension would give trivial local monodromy, whereas
a positive power of a nonidentity unipotent remains nonidentity.
Equivalently the logarithmic residue cannot be removed even
formally, since the space of horizontal Laurent solutions of the summand
has dimension only one. Hence its specialization has rank three.

**Separation on the special fiber.** Consider the open part of the
special curve over the finite affine line in the source model.
Its tube is exactly \(j^{-1}(\{|z|\le1\})\).
On any component meeting this open, if the generic rank is zero,
shrink to a smooth nonempty affine special open away from other
components, images of deleted horizontal points and the source
infinity. Its tube lies in the disk preimage and carries our
horizontal pure power. The model is smooth here, and we may choose
the open by restricting a smooth affine open of the total model
on which \(G\) is abelian (Lan, Corollary 3.3.1.6). The lemma
applies. Thus this component has no toric points, even at nodes,
by passage to its normalization. If the generic rank is three the
whole component has rank three. Consequently the two types are
disjoint open and closed parts over the affine line. Their tubes
are disjoint admissible open and closed parts of the disk preimage.

Take the connected component of the geometric disk preimage
containing a chosen lift of the cusp hit. It lies entirely over
the toric part. It also contains a lift of zero: the cover on
the closed disk is finite flat, and each nonempty connected
factor of its affinoid algebra is a direct summand of positive
constant rank. Denote this connected smooth affinoid by \(D'\).

**The toric residue map.** On the smooth-family locus of \(D'\)
there is a horizontal quotient of the full de Rham bundle by a
rank-three kernel, locally with constant target. It is injective
on the space of invariant differentials. We give construction
and compatibility details because horizontality only on individual
residue disks would not suffice.

On the special toric part \(G\) is a torus by Lan, Corollary
3.3.1.10. Work étale locally in affine formal charts splitting
this special torus. Such charts lift from the special fiber by
formal étaleness. On each chart lift the splitting map from the
constant formal torus to \(G\) successively modulo powers of the
uniformizer, using smoothness and affine source. This gives an
analytic map from the unit polycircle times the chart's generic
fiber to the group, also at the characteristic-zero degenerations.
On affinoids avoiding those degenerations pull back relative
degree-one de Rham classes and take the three constant Laurent
coefficients in the basis \(dX_j/X_j\). As in the
[toric disk calculation](CM_NEWTON_FINITE_LINE_LIFTING.md),
affinoid acyclicity gives global representatives on the product,
relative exact forms have zero such coefficients, and taking
coefficients commutes with the mixed differential defining the
connection. Write this horizontal map as \(R\).
On the invariant differentials of \(G\) it extends across the
deletions and is an isomorphism: the integral matrix reduces to
the isomorphism from the special torus splitting.

On overlaps the two special splittings differ locally by a
constant integral change of character basis. After that change
the lifts give the same residues. Indeed their pointwise group
difference reduces to the identity. In formal parameters of the
smooth group at the identity, multiply the coordinates of the
difference by a variable \(s\) and translate the first lift by
this deformation. It converges for \(|s|\le1\) since the
coordinates are topologically nilpotent. For a fixed smooth
fiber, pulling back a closed form class from that fiber along
the resulting homotopy gives residues constant in \(s\): the
mixed differential is zero in relative cohomology. This proves
equality at the endpoints on classical fibers and hence equality
on the reduced overlaps. In particular the kernels glue by étale
descent, and vanishing after applying any tensor power of \(R\)
is an intrinsic analytic condition.

Near the chosen cusp \(R\) has meromorphic entries in an algebraic
frame. Indeed the invariant differentials of the three Hodge lines
and their first covariant derivatives span generically by the
nonzero partial Kodaira–Spencer maps, preserved under a nonconstant
pullback. Local algebraic generators of these lines are meromorphic
in a frame of the invariant differentials of \(G\), so their
images under \(R\) are meromorphic. The derivative images are
their derivatives by horizontality. This proves the assertion,
including for a ramified parameter.

Now work formally at the cusp on the chosen summand. In a constant
logarithmic frame the residue is a nonzero rank-one nilpotent
\(N\). A horizontal Laurent row with constant target has only a
constant term and annihilates \(\operatorname{im} N\), by the
invertibility of \(j\pm N\) for \(j\ne0\). A horizontal Laurent
tensor in the symmetric power has only a constant term as well,
and if a pure power it lies in
\(\operatorname{Sym}^e(\ker N)\). Since
\(\operatorname{im} N=\ker N\), applying \(R^{\otimes e}\)
to our section gives zero near the cusp. By the identity principle
it is zero everywhere on the smooth-family part of \(D'\)
(the connected smooth curve remains irreducible on deleting
finitely many points). Equivalently one can extend the kernel
meromorphically at the deletions using the same derivative frames
and use the identity principle on \(D'\) itself.
At a lift of zero this contradicts injectivity on the Hodge
space. This proves omission. \(\square\)

## The disk criterion cannot prove positive density

**Corollary (uniform score obstruction).** In genus zero, for
every admissible choice including arbitrary exceptional-place
multipliers and either parameter cost convention,
\[
           A_i\le1-\frac{D(b-1)}{2b},\qquad
           A\le3-\frac{3D(b-1)}{2b}\le3-\frac{9D}{8}.
\]
Indeed all lifted disks omit the same \(b\) geometric points.
At finite places use the theorem, including on the good open
unit disks. At infinity a preimage would force a conjugate of
a nonidentity real unipotent to preserve the initial nonreal
Hodge line, as in the
[monodromy calculation](CM_NEWTON_HORIZONTAL_MINOR_RANK.md).
On closed disks use the continuation on a neighborhood or take
limits from inside. Pass to a common finite extension defining
the cusps, checking every place and retaining the original weights
as in the [primitive comparison](CM_NEWTON_DISK_SCORE_OBSTRUCTION.md).
The \(b-1\) logarithmic differentials with poles there give the
claimed bound by that comparison. \(\square\)

For \(s=2g+\#(C-U)(\overline K)\) the sufficient score in the
rank-corrected criterion is \(A>2-(3D-1)/(2s)\). In positive genus
the earlier bound \(A\le3-D\) already excludes it since \(s\ge3\)
and \(D\ge3\). In genus zero the displayed bound is even smaller
and \(s\ge b\ge4\). Thus the criterion, including limits with fixed
counting field, yields no positive lower density in this setting.
The local [dyadic separation](CM_NEWTON_FINITE_LINE_LIFTING.md)
is compatible with this result: it concerns two different radii
inside a region avoiding the cusps. The obstruction uses the
common lifted disks and the specific score. It does not bound the
actual distribution of ordinary primes or exclude other determinants.
