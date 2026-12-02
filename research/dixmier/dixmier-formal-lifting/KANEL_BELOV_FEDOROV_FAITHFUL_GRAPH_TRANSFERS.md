# Jacobian and generalized Dixmier transfer through plane graph modules

Write \(A=A_1(\mathbb C)\) for the first Weyl algebra. In
[Kanel-Belov–Fedorov v2](sources/kanel-belov-fedorov-2610.33919v2.pdf),
Conjecture 1.2, the assertion \(DC'_1\) says that every unital
\(\mathbb C\)-algebra map \(A\to D\) to a complex domain Morita equivalent
to \(A\) is an isomorphism. Theorem 2.3 identifies this assertion with
invertibility of all endomorphisms of \(\operatorname{Mat}_r(A)\) for any
fixed \(r\ge2\), equivalently for every finite matrix size.
In particular \(DC'_1\) implies ordinary \(DC_1\) by taking \(D=A\).

## From the plane Jacobian conjecture

**Theorem PlaneJacobianToGeneralizedDixmierTransfer.** The complex plane
Jacobian conjecture \(JC_2\) implies \(DC'_1\).

This is Proposition 4.3, printed pages 23–24. For an endomorphism of
\(\operatorname{Mat}_2(A)\), the authors choose a smooth arithmetic
model after one localization. In positive characteristic the reductions
act on the Weyl center and preserve its commutator bracket, so the
induced plane maps have Jacobian one. If the original endomorphism has
generator-image degrees bounded by \(d\) in the Bernstein filtration,
the center maps have ordinary degree at most \(d\). Under \(JC_2\), the
bounded-degree inverse test in §4.1 makes all such center maps invertible
in sufficiently large characteristic. Their inverse degrees are at most
\(d\). Invertibility of the center map implies invertibility of the
Azumaya algebra map. The matching inverse degrees give finite module
generation for the twisted arithmetic action by Lemma 3.5. The
endomorphism's cokernel has zero generic fiber by the finite-module
specialization argument in §3.3. This proves surjectivity in
characteristic zero, and simplicity gives injectivity.

## From bounded faithful families

**Theorem FaithfulBoundedGraphsGeneralizedDixmierTransfer.** Assume
\(DC'_1\) and suppose each complex plane Keller map of Jacobian one
admits a faithful arithmetic family in which the Berest–Wilson invariants
of its actual splitting graph modules are bounded on an ultrafilter-large
set. Then \(JC_2\) holds.

The hypothesis is the one used in the proof of Corollary 1.10, §5.4,
printed page 31. For a given map \(f\), choose a finitely generated
integral \(\mathbb Z\)-algebra \(R_0\subset\mathbb C\) of definition,
reductions \(s_i:R_0\to k_i\) to finite fields with
\(p_i=\operatorname{char}k_i\to\infty\), and a nonprincipal ultrafilter
\(\mathcal U\) such that \(R_0\to\prod_{\mathcal U} k_i\) is injective.
The reductions have \(p_i>\deg f\) after discarding finitely many
indices. The prescribed modules are \(M_{f_{k_i},k_i}\), including
their right actions and coefficientwise Frobenius twists on the centers.

Definition 1.7 and Theorem 1.8 give an arithmetic realization of those
same modules along \(\mathcal U\). Its integral finite-type coefficient
ring \(R\) lies over \(R_0\) inside \(\prod_{\mathcal U} k_i\). The
specialization maps \(t_i:R\to k_i\) extend \(s_i\) and represent each
element of \(R\) in the ultraproduct. The characteristic-zero bimodule
over \(\operatorname{Frac}R\) can be chosen projective of rank one on the
left. After embedding \(\operatorname{Frac}R\) into \(\mathbb C\) over
\(R_0\), this is a left generator by simplicity of \(A\), and its right
action gives a map to the opposite endomorphism domain, which is Morita
equivalent to \(A\). By \(DC'_1\) that map is an isomorphism, making the
bimodule invertible. Faithfully flat descent and Lemma 4.1 spread
invertibility after localization. Every nonzero inverted coefficient
remains nonzero at \(\mathcal U\)-almost all indices. On them the reductions of \(f\) are
automorphisms, because their Frobenius-twisted maps are the center
isomorphisms of the preserved splitting bimodules. The finite inverse
identities (22) give invertibility of \(f\) in characteristic zero.

**Corollary UniformPlaneGraphBoundSuppliesFaithfulFamilies.** The
uniform all-prime bound of v2 Conjecture 1.9 yields the faithful
bounded-family hypothesis above.

Indeed, for each \(f\), enumerate the nonzero elements of a finitely
generated model \(R_0\). At the \(i\)-th stage one can pick a finite
closed point of characteristic greater than \(i\) and \(\deg f\)
avoiding the zero sets of the first \(i\) entries. The surviving open
subset meets the generic fiber, and its image in \(\operatorname{Spec}
\mathbb Z\) contains a nonempty open set by Chevalley's theorem.
Any nonprincipal ultrafilter gives faithfulness on these reductions.
The uniform bound supplies boundedness on a set in the ultrafilter.
The [two-degree fullness criterion](PLANE_KELLER_GRAPH_BW_FILTRATION.md#exact-two-degree-criterion)
gives the equivalent route from a common two-degree bound on the
actual graph modules. The faithful-family hypothesis only asks for
one such family per complex map, with a bound allowed to depend on
that map and family. The multiplicity-one lift with constant arithmetic
support on a dense open belongs to the separate implication in
Theorem 1.6(ii), which assumes Conjecture 1.5.

## From multiplicity-one plane graph lifts

**Theorem DenseOpenPlaneGraphsGeneralizedDixmierTransfer.** Assume
\(DC'_1\). If the graph of every complex plane Keller map admits a
multiplicity-one lifting \(\mathcal D_{\mathbb A^2}\)-module in the
sense of Conjecture 1.5, then \(JC_2\) holds.

Here the arithmetic model has scheme-theoretic \(p\)-support equal to
the Frobenius-twisted graph and normalized multiplicity one at every
closed point of a dense open subset. Proposition 3.8 makes the
characteristic-zero lift a projective left \(A_1\)-generator of rank
one. Its right action is a unital map from \(A_1\) to the opposite of
its left endomorphism algebra, a Morita-equivalent domain. Under
\(DC'_1\) this map is an isomorphism, so the module is an invertible
bimodule. By Lemmas 4.1 and 4.2 this property spreads to an arithmetic
open subset. The support graphs on that subset identify the induced
center isomorphisms with the Frobenius twists of the reductions of the
Keller map. The plane inverse degree bound and the finite identities
(22) then recover a characteristic-zero inverse. This is v2
Theorem 1.6(ii), Proposition 3.8 and §4.2. Proposition 3.11 gives
uniqueness up to isomorphism if such a lift exists. Its generic
uniqueness statement also applies to two arithmetic realizations of
the same faithful family.

**Corollary DenseOpenPlaneGraphsSupplyFaithfulFamilies.** Conjecture
1.5 supplies the bounded faithful-family premise of the other reverse
transfer. For each map, work over a common arithmetic model for the map
and lift and localize using Proposition 3.8 to obtain both a finite
left presentation and the fiber identifications with the actual graph
modules. The numbers and degrees of its relations give a common
Berest--Wilson bound by Lemma 5.4. Choose finite closed points of
growing characteristic avoiding the first \(i\) nonzero elements of
the localized model at stage \(i\), as in the uniform-bound argument.
This gives a faithful arithmetic family by restriction to the map's
ring of definition.

**Corollary PlaneAutomorphismsAdmitDenseOpenGraphLifts.** Every complex
plane polynomial automorphism of Jacobian one admits such a lift, so
\(JC_2\) implies Conjecture 1.5. The special affine and triangular
decomposition and its characteristic-\(p\) center formulas yield a
Weyl automorphism whose reductions act on the center by the pullback of
the coefficientwise Frobenius twist of the plane automorphism.
Spread the finite decomposition, its inverse and all its coefficients
over an integral arithmetic base, inverting finitely many primes to
integrate the shear polynomials. Twist the right action on the
regular left \(A_1\)-module by the Weyl automorphism. In each remaining
closed fiber, the center of the right action is the stated pullback
and the annihilator of the two-factor center is precisely its graph
ideal. The module has rank \(p^2\) over that graph center, so (11) gives
normalized multiplicity one. Proposition 3.8 gives holonomicity in
characteristic zero. The decomposition and center formulas are in
[Belov-Kanel--Kontsevich, §1.1 and Propositions 2--3](https://arxiv.org/pdf/math/0512169),
also used in Kanel-Belov--Fedorov v2 Proposition 7.1.

## Prescribed arithmetic lifts of Long's map

**Theorem LongPrescribedCenterNonlifting.** Let \(f\) be Long's fixed
symplectic endomorphism of \(\mathbb A^4\) with the coordinates of v2
§6.3. For each integer \(r\geq1\), no endomorphism of
\(\operatorname{Mat}_r(A_2(\mathbb C))\) admits an integral finite-type
\(\mathbb Z[1/30]\)-model over which its reductions induce
\((f_s^{(1)})^*\) on the entire center at a Zariski-dense set of closed
points. The graph of \(f\) also has no multiplicity-one lift with
constant arithmetic support. These are Theorem 1.4(i) and Proposition
6.5. The latter already rules out a left-finite bimodule with a
projective generic left fiber of rank one if the three central
relations for \(R,S,T\) in (40) hold along such a set. Either model
would give that bimodule. Local nilpotence and the finite Taylor
expansion of Lemma 6.6 recover a scalar commutator-one pair of orders
two and three over \(F(r)(v)\), which Lemma 6.1 excludes.

A spatially bounded \(\hbar\)-adic Long assignment specifies a
classical reduction at \(\hbar=0\). Its arithmetic center at a
nonzero specialization requires a separate comparison, as the shear
in [Bounded realization](BOUNDED_REALIZATION.md#classical-reduction-does-not-prescribe-arithmetic-support)
illustrates. The bounded assignment and finite \(\hbar\)-adic graph
realization goals therefore remain open in their stated scopes.

Theorem 1.4(ii) and Proposition 6.4 give a distinct counterexample to
the general Kontsevich lifting conjecture already in base dimension
two. The smooth closed exact affine plane
\((v,z)\mapsto(v,2z+v^2z^2;3v^2z^4,2v^3z^3)\) in
\(T^*\mathbb A^2\) has no multiplicity-one lift. Its cotangent
projection is generically two-to-one. In the product of left and right
phase planes used for the Keller graph problem, its left projection
\((v,z)\mapsto(v,3v^2z^4)\) has generic degree four. It therefore
leaves Conjecture 1.5 open. Corollary 5.9
also rules out simultaneous bounds on generators, relations and
Bernstein relation degrees for the splitting modules of these two
specific counterexamples along any nonprincipal ultrafilter with
characteristic tending to infinity.
