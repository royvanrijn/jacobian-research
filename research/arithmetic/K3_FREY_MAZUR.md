# A Frey–Mazur principle for K3 surfaces

Fix \(\overline{\mathbb Q}\subset\mathbb C\). For a projective K3 surface
write \(H_X=H^2(X(\mathbb C),\mathbb Z(1))\), \(N_X=\operatorname{Pic}(X_{\mathbb C})\),
\(T_X=N_X^\perp\). Use \(b_X\) equal to minus cup product and
\(q_X(x)=b_X(x,x)/2\). For \(X,Y/K\), a **\(K\)-compatible** Hodge map
is one whose étale realizations commute with \(G_K\) at every prime.
Write \(L_K(X,Y)\) for these integral Hodge maps on full cohomology.
A Hodge isomorphism by itself carries no condition on the pairing.

**Theorem (Uniform lifting and recurrence).**

Let \([K:\mathbb Q]\le D\), let \(X,Y/K\) be K3 surfaces and fix
**any** prime \(\ell>C(D)\) with (1) below. The following are equivalent.

1. \(H_X/\ell\simeq H_Y/\ell\) as \(G_K\)-modules, with no pairing condition.
2. There is a \(K\)-compatible rational Hodge isomorphism on full cohomology.
3. Equivariant residual **isometries** exist for infinitely many primes.
4. The two residual Frobenius traces at this \(\ell\) agree on a set of
   common good places of density one away from \(\ell\). Equivalently,
   the residual characteristic polynomials agree at almost all good places.

In particular one prime in condition 1 implies **every** prime above
the cutoff. When these conditions hold, for every \(n\ge1\) reduction gives
\[
 L_K(X,Y)/\ell^n \ \xrightarrow{\ \sim\ }\
 \operatorname{Hom}_{G_K}(H_X/\ell^n,H_Y/\ell^n).
\]
Thus every given equivariant isomorphism lifts to an integral compatible
Hodge map of index prime to \(\ell\). An isometry also lifts to an exact
isometry in \(L_K(X,Y)\otimes\mathbb Z_\ell\). Existence of an isometry
at the **specified** prime has an extra square-class condition in the
rank-one scalar case below.

In particular \(T_{X,\mathbb Q}\simeq T_{Y,\mathbb Q}\) as Hodge structures,
compatibly over \(K\), and the Picard ranks agree. This holds at every
Picard rank. For rank one, the Picard lines are both trivial representations,
so condition 2 is equivalent to its transcendental version. The
[examples](#sharpness-over-number-fields) exclude a rational Hodge isometry
even at rank one with endomorphism field \(\mathbb Q\), and exclude even a
rational similarity in general.

**Theorem (Uniform partner count).**

The polynomial \(P_{\rm FM}(D)\) in (9) below bounds both of the following counts.

- For fixed \(X/K\) as above, count **\(K\)-isomorphism classes** of
  \(Y/K\) satisfying condition 1. The prime may depend on \(Y\).
- For any fixed complex projective K3 surface \(X_0\), count **geometric
  isomorphism classes** of \(Y\) with a model over any number field of
  degree at most \(D\) and \(T_{Y,\mathbb Q}\simeq T_{X_0,\mathbb Q}\)
  as Hodge structures. The isomorphism need have no arithmetic compatibility.

The first count also covers condition 4 with the prime varying. We use
the descent information in condition 2. Both counts allow every polarization degree. We count surfaces, forgetting
all maps and primes. The [geometric Hodge count](K3_ISOGENY_CLASSES.md)
also follows from the rank-28 polarized Clifford construction. Here
dimension 1024 suffices for the discriminant bound, and the same
estimate retains the ground-field forms in the first count.

Over the algebraic closure of the residue field, polar normalization
gives an equivariant isometry. The equivariant isometries span the full
space of maps in this situation, so linear descent recovers even the
original map. To lift an isometry use a single matrix on the **sum**
of the two spin modules. Lift this matrix and its inverse separately, then pair their
composite with Clifford vectors. For counting, the lifts themselves can
be arbitrarily large. We find short maps spanning the two spin Hom spaces,
and use their pairings to transport an entire marked lattice to the fixed
surface. This gives one finite set for all primes.

## Inputs and cutoff

Put
\[
 c=4\cdot3^{484},\quad E=2c^2D^2,\quad a=\operatorname{ack}(6,1033),
 \quad R=\left\lfloor\sqrt{2^{2048}(aE)^a}\right\rfloor,\quad
 G=3^{484^2},\qquad C(D)=G+512R.                                  \tag{1}
\]
We use the following inputs.

- The [integral spin construction](UNIFORM_K3_BRAUER.md#integral-spin-factors-over-a-bounded-extension)
  gives, over a field of relative degree at most \(c\), the two
  \(512\)-dimensional abelian varieties with integral first cohomologies
  \(S_{X,+},S_{X,-}\). On \(S_X=S_{X,+}\oplus S_{X,-}\) the Clifford
  action \(c_X\) gives \(C(H_X)=\operatorname{End}_{\mathbb Z}S_X\).
  The vector action is Hodge and equivariant on every completion.
  The two blocks have a common GSpin action, by left multiplication.
- The [endomorphism input and trace comparison](UNIFORM_K3_BRAUER.md#the-import-and-the-existing-implication)
  give absolute homological trace discriminant at most \(2^{2048}(aE)^a\)
  for abelian varieties of dimension 1024 over fields of degree at most
  \(E\). We use the ground-field branch of Alpöge–Anonymous–Claude,
  project 01, for lifting and the geometric branch for counting. The
  change of trace in [equation (5)](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph)
  applies to either endomorphism algebra.
- For a pair of dimension 512 over such a field, every equivariant map
  on \(\ell\)-torsion lifts to a homomorphism if \(\ell>R\).
  Indeed its obstruction order \(t\mid\ell\) satisfies \(t^2\mid\Delta(Z)\)
  for the graph quotient of dimension 1024. This is
  [Pineda Montoya v1, Lemma 4.1 and Theorem 4.3](sources/pineda-montoya-hexagon2612.02301v1.pdf#page=24),
  with the [index proof](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph).
  Dualize for first cohomology. For the geometric mixed trace determinant
  of the pair, (4.5) of the same preprint applied over a field defining
  all homomorphisms gives \(D_{\rm mix}\le R\) by the **geometric**
  product discriminant over the original field. There is no degree cost
  for defining these geometric homomorphisms in this last bound.

These are written deductions with the indicated uniform endomorphism
input. The proof works with any uniform regular discriminant bound in
dimension 1024 substituted for \((aE)^a\). The polynomial dependence
uses the stated power bound. The [uniform image theorem](K3_UNIFORM_IMAGE.md)
uses the same spin factors and discriminant input in the rank-one scalar case.

## The Galois action on Hodge maps

Let \(L=\operatorname{Hom}_{\rm Hdg}(H_X,H_Y)\) over \(\mathbb Z\).
There is a single action of \(G_K\) on \(L\) inducing conjugation on
the realizations at every prime, with image of order at most \(G\).
Its invariants are \(L_K(X,Y)\).

Indeed over \(\overline{\mathbb Q}\) the rational twisted second motives
for absolute Hodge cycles are in the category generated by abelian
varieties. Choose an oriented primitive polarization there and use
[Madapusi Pera v3, Proposition 4.6(3)](sources/madapusi-pera-1301.6326v3.pdf#page=17)
on primitive cohomology, adding the algebraic line. By
[§1.1, Proposition 1.2 and Theorem 1.3](sources/madapusi-pera-1301.6326v3.pdf#page=5)
the Betti realization over the algebraically closed field is fully
faithful on this category. Thus rational Hodge maps are absolute Hodge
morphisms and their conjugates realize the indicated maps simultaneously.
Integrality is detected on all completions. This argument also transports
rational Hodge maps under automorphisms of \(\mathbb C\) to the maps
between the conjugate surfaces. We make no assertion of algebraicity
of the resulting cycles.

The image on \(L\) is finite. In a lattice basis the action embeds via
one completion, say at 3, into \(\operatorname{GL}_{r}(\mathbb Z_3)\),
\(r\le484\), continuously by étale comparison. Its compact image is
countable, hence finite by Baire's theorem and translation. Reduction
modulo 3 is injective on finite subgroups by the
[congruence argument](UNIFORM_K3_BRAUER.md#integral-spin-factors-over-a-bounded-extension).
This proves the bound. Conjugation preserves composition, traces and
the bilinear adjoint \(^*\) for \(b\), since it does so étale locally.
Every rational Hodge map takes \(N\) to \(N\) by Lefschetz \((1,1)\),
and takes \(T\) to \(T\) by applying this also to its adjoint.

## Semisimplicity at the same cutoff

**Lemma (Residual semisimplicity).**

The representation \(H_X/\ell\)
is semisimple, also after extension to \(k=\overline{\mathbb F}_\ell\).

For comparison [Orr–Skorobogatov–Zarhin v3, Theorem 4.1(b,c)](sources/orr-skorobogatov-zarhin-1809.01440v3.pdf#page=15)
gives qualitative semisimplicity and the commutant for abelian torsion
under discriminant bounds in all dimensions. Here is a direct proof
retaining dimension 1024 and (1).

Work over the spin field \(F\). For any abelian variety \(A/F\) of
dimension 512 and stable subspace \(W\subset A[\ell]\), let
\(\alpha:A\to B=A/W\) be the quotient over \(F\). The trace pairing
on \(\operatorname{End}_F(A\times B)\) has determinant of absolute value
\[
                  \Delta(A)\Delta(B)D(A,B)^2
\]
by pairing opposite blocks, in the [mixed trace notation](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph).
This is at most \(2^{2048}(aE)^a\), so \(D(A,B)\le R\).
Applying the same bound to \(A^2,B^2\) bounds \(\Delta(A)^4,\Delta(B)^4\)
by that number. Thus each factor is prime to \(\ell\). Modulo \(\ell\)
this endomorphism algebra is semisimple. Indeed its Jacobson radical
is nilpotent, so every product with a member of the radical acts
nilpotently on torsion and has zero trace. The reduced homological
trace is exactly this trace by comparison, and the pairing is perfect.

In a product of matrix rings over division rings every matrix \(a_0\)
admits \(b_0\) with \(a_0 b_0 a_0=a_0\), by splitting image and kernel.
Apply this to the off-diagonal block \(\alpha\) and take the opposite
block \(\beta\) of the resulting inverse on the image. On \(A[\ell]\),
\(1-\beta\alpha\) is an equivariant projector onto \(W\). This proves
semisimplicity, and gives it for the duals and hence the sum \(S_X/\ell\).

Here is a Clifford argument for passing to \(V=H_X/\ell\). Every
nondegenerate stable subspace splits orthogonally. A simple submodule
with degenerate pairing is totally isotropic, say \(U\). Write \(\gamma\)
for vector multiplication on \(S_X/\ell\). Take an equivariant projector
\(e\) onto
\[
                 S_0=\bigcap_{u\in U}\ker \gamma(u).
\]
This stable space has dimension \(r=2^{11-\dim U}\), by completing \(U\)
over \(k\) to a maximal isotropic space and using the exterior model.
Define the equivariant \(P\) by
\[
             b(Px,y)=r^{-1}\operatorname{Tr}(\gamma(y)\gamma(x)e).
\]
Then \(P|_U=0\) and \(P+P^*=1\), so \(P\) acts by 1 modulo \(U^\perp\).
For \(x,y\in U^\perp\) both operators preserve \(S_0\), by anticommutation
with \(\gamma(U)\). The trace in the formula is the trace on \(S_0\), symmetric
in \(x,y\) by cyclicity. Hence \(P\) acts by \(1/2\) on \(U^\perp/U\).
Thus \(P\) induces an automorphism of \(V/U\) while killing \(U\),
so \(\operatorname{im}P\) complements \(U\). Every simple
submodule thus splits, which gives semisimplicity by induction (a
retraction restricts to any submodule containing its target).

An equivariant retraction over \(F\) onto a \(G_K\)-submodule can be
averaged over the cosets of \(G_F\), since \([F:K]\le c<\ell\) with
\(c\) as in (1). Finally the finite-dimensional image algebra of the
group algebra on a semisimple module is semisimple, and stays so over
\(k\) since the base field is perfect. \(\square\)

## From an isometry to an integral lift

First work over \(k\) and take any equivariant isometry
\(u:H_X\otimes k\to H_Y\otimes k\). Galois acts trivially on coefficients.
Over the compositum of the spin fields let \(g_X,g_Y\) denote the
residual actions on the sums \(S_X\otimes k,S_Y\otimes k\). By comparison
\(H_X/\ell\) is the twisted second étale cohomology
(the integral third cohomology vanishes). The isometry \(u\) induces
an isomorphism of Clifford algebras, implemented by an invertible matrix
\(U:S_X\otimes k\to S_Y\otimes k\), unique up to scalar. Indeed the images of
the matrix units provide a basis by transporting a generator of the
first diagonal line. We have
\[
 U c_X(x)U^{-1}=c_Y(ux),\qquad g_Y(\sigma)U g_X(\sigma)^{-1}
                  =\chi(\sigma) U.                               \tag{2}
\]
The second equality follows because both implement the same map on
the vector generators. The scalar is a character. The even algebra is
a product of two matrix algebras and its two central idempotents are
permuted. Thus \(U\) may exchange the two parities.

In fact \(\chi^2=1\). Clifford reversion \(\tau\) fixes vectors and
reverses words, so (2) identifies the two reversions. On both GSpin
actions \(\tau(g)g\) is the same scalar, the cyclotomic character or
its inverse according to convention. To see the equality, the spin
Siegel realizations restrict the regular polarization, whose similitude
is the Clifford norm by
[Madapusi Pera, Spin v6, Lemma 1.7 and §§3.4–3.6](sources/madapusi-pera-1212.1243v6.pdf#page=16).
An abelian polarization pairs first cohomology rationally into
\(\mathbb Q_\ell(-1)\). First compare the characters there, then
reduce the equal units, so no assertion about perfection of a reduced
polarization is needed. Taking norms of \(g_Y=\chi U g_X U^{-1}\)
now gives the claim.

Kill \(\chi\) at cost at most two, even over \(k\). The absolute degree
is at most \(2c^2D\le E\). Each block of \(U,U^{-1}\) is now a linear
combination over \(k\) of equivariant blocks over \(\mathbb F_\ell\),
since equivariance is a system of linear equations over that field.
Lift the latter blocks by the graph estimate. Thus \(U,U^{-1}\) are
reductions with coefficients in \(k\) of integral spin Hodge maps in
the two directions. For such integral maps \(A,B\), define the integral
Hodge map \(\Phi(A,B)\) by
\[
 b_Y(\Phi(A,B)x,y)=
      \operatorname{Tr}_{S_Y}\big(c_Y(y)A c_X(x)B\big).              \tag{3}
\]
Unimodularity gives integrality. Extend the reduction of (3) bilinearly
to \(k\). The two traces of 512 give \(\overline\Phi(U,U^{-1})=1024u\).
Sum the integral maps (3) over the finite image on \(L\) before
extending coefficients. Since \(u\) is equivariant, the same combination
of the sums reduces to \(1024s u\), where \(s\le G\) is the order of
that image. Hence \(u\) lies in the image of \(L_K(X,Y)\otimes k\).

## Recovering the original map

Let \(f\) be any equivariant residual isomorphism. The self-adjoint
\(a_0=f^*f\) is invertible. Over \(k\) choose a polynomial \(p\) with
\(p(a_0)^2=a_0^{-1}\). At a root \(\lambda\ne0\) of the minimal
polynomial choose a square root of \(\lambda^{-1}\) and lift it
successively modulo the powers of \(t-\lambda\) to a square root of
\(t^{-1}\). The derivative in the unknown is a unit. Combine the
solutions by Chinese remainders. This includes nontrivial Jordan blocks.
With the adjoint extended linearly, \(u=f p(a_0)\) is an equivariant
isometry over \(k\).

In fact all equivariant maps over \(k\) lie in the span of such
isometries. Via \(u\) it suffices to show that the isometries in the
commutant on \(V_k=H_X\otimes k\) span that commutant. By semisimplicity
and Schur's lemma the commutant is a product of matrix algebras on
multiplicity spaces. The pairing couples only dual simple types. On a
self-dual type the unique invariant form on the simple factor, up to
scale, is symmetric or alternating by transposition. The multiplicity
form has the same symmetry. The isometries on this block are therefore
a full orthogonal or symplectic group. On a pair of distinct dual types
they are \((g,g^{-t})\) in dual bases.

The span is an algebra. Changing sign on one block or dual pair isolates
its identity by subtraction and division by two. Orthogonal sign changes
in an orthonormal basis give all coordinate projections, and permutations
give all matrix units. In a symplectic block the transvections minus the
identity give \(x\mapsto\langle x,v\rangle v\). Products give every
\(x\mapsto\langle x,w\rangle v\) up to scalar, inserting a vector pairing
nontrivially with both when necessary. In a dual pair use
\((zI,z^{-1}I)\) with \(z^2\ne1\) to separate its two identities.
Invertible matrices span each algebra, since adding a suitable scalar
makes any matrix invertible. This proves the span assertion.

Consequently reduction of \(L_K(X,Y)\) is surjective already over
\(\mathbb F_\ell\), since its cokernel vanishes over \(k\). It is
injective modulo \(\ell\) by saturation. At level \(\ell^n\) successively
subtract an integral lift of the reduction and divide the difference by
\(\ell\) to get an equivariant map at level \(\ell^{n-1}\). This proves
the stated bijection at every depth. An integral lift \(F\) of an
isomorphism has nonzero determinant prime to \(\ell\), proving
\(1\Rightarrow2\).

For an isometry at level \(\ell^n\), we have \(F^*F=1+Z\) with
\(Z\equiv0\bmod\ell^n\). Then
\[
                  F(1+Z)^{-1/2}
\]
works. The binomial coefficients have only powers of 2 in their
denominators, and \(Z\) is self-adjoint. The limit lies in the claimed
lattice since \(L_K\) is saturated in integral maps (the defining
conditions are rational linear or torsion-free) and is closed after
completion.

## Recognition by Frobenius

Condition 2 gives equal characteristic polynomials for every Galois
element on rational \(\ell\)-adic cohomology. These polynomials are
integral at \(\ell\) and thus agree after reduction, giving 4. Conversely
apply [Chebotarev, Lenstra Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
to the finite Galois extension cut out by the two residual actions
together. Each conjugacy class has positive density, so 4 gives equal
traces on the whole joint image. Either Frobenius convention works.

Over \(k\) the image of the group algebra on the direct sum of the two
modules is a product of full matrix algebras by semisimplicity. The
trace functionals agree on this algebra by linearity. On a diagonal
matrix unit in each factor they read off the two multiplicities modulo
\(\ell\). Since each is at most \(22<\ell\), they agree as integers.
This gives an isomorphism over \(k\). The determinant on the space of
equivariant maps over \(\mathbb F_\ell\) is therefore a nonzero polynomial
of degree at most 22, and cannot vanish on that whole vector space by
univariate interpolation in each variable. This gives 1. In particular
\(2\Rightarrow1\) works at **each** allowed prime, and 3 implies 2 by
choosing any sufficiently large isometry prime.

## Recurrence and the square class

Given a rational Hodge isomorphism \(f\) on full cohomology, there is
an isometry in \(\operatorname{Hom}_{\rm Hdg}(H_X,H_Y)\otimes\overline{\mathbb Q}\).
If \(f\) is \(K\)-compatible, the isometry can be taken in
\(L_K\otimes\overline{\mathbb Q}\). Indeed choose a polynomial \(p\)
over a number field with \(p(f^*f)^2=(f^*f)^{-1}\). At each nonzero root
of the minimal polynomial, truncate the Taylor series of the inverse
square root to the required multiplicity and use Chinese remainders.
Then
\[
                            w=f p(f^*f)                            \tag{4}
\]
is an isometry, with the adjoint extended **linearly** on coefficients.

In the compatible case reduce (4) at degree-one primes of the coefficient
field away from finitely many denominators. Infinitely many rational primes
occur. For instance take an integral primitive element and exclude primes
dividing the index of its order. Its nonconstant minimal polynomial has
infinitely many prime divisors of values. After translating to constant
term \(b\ne0\), for any proposed finite list with product \(m\), evaluation
at \(bmt\) divided by \(b\) gives integers congruent to 1 modulo \(m\)
of unbounded absolute value. A root modulo a remaining prime gives the
required residue map. This proves \(2\Rightarrow3\) and completes the
lifting and recurrence theorem.

Suppose now that both Picard ranks are one and
\(\operatorname{End}_{\rm Hdg}(T_{X,\mathbb Q})=\mathbb Q\). If the
transcendental structures are isomorphic, let \(f_0:T_X\to T_Y\) generate
the rank-one lattice of integral Hodge maps. Then
\[
 f_0^*f_0=m_0 I,\qquad m_0>0,\qquad
 [m_0]=[d_Y/d_X]\quad\text{in }\mathbb Q^\times/\mathbb Q^{\times2}, \tag{5}
\]
where \(d_X,d_Y\) are the squares of the primitive ample generators
for cup product. Positivity follows on the period plane.
The absolute discriminants of the two \(T\)'s are \(d_X,d_Y\)
by unimodular gluing, and taking determinants gives (5) since
\(\operatorname{rk}T=21\). Every rational Hodge isomorphism on \(T\)
is a scalar multiple of \(f_0\). Thus a rational Hodge isometry exists
exactly for the trivial square class.

For each \(\ell>C(D)\), **isometric** congruence is equivalent to existence of
\(f_0\) as above, \(K\)-compatibility of \(f_0\), and
\(m_0\in\mathbb Z_\ell^{\times2}\). In fact \(d_X,d_Y\le512R\) by the
[rank-one discriminant bound](UNIFORM_K3_BRAUER.md), so both orthogonal
splittings are integral at \(\ell\). The lifted map restricts to
\(nf_0\) with \(n\in\mathbb Z\) and \(n^2m_0\equiv1\bmod\ell\).
Here \(m_0\) is \(\ell\)-integral by the perfect local pairings, hence
a square unit by Hensel. Conversely rescale \(f_0\) locally, and match the
two trivial Picard lines using (5). In particular, if the primitive
degrees agree, one such congruence forces a rational Hodge isometry.
For the multiplier-two example below, condition 1 holds at every large
prime, including primes where 2 is a nonsquare and no residual isometry
exists over the prime field.

## Sharpness over number fields

We use [Huybrechts, *Lectures on K3 surfaces*](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf),
Chapter 7, Theorems 4.1 and 5.3 (surjectivity and strong Torelli),
Chapter 1, §3 (projectivity from a positive class) and Chapter 5,
Theorem 1.2 (coarse moduli). The following field argument is useful in
both constructions.

Let \(X/\overline{\mathbb Q}\) and \(Y/\mathbb C\) be projective K3 surfaces
with isomorphic rational transcendental Hodge structures. Extend the
isomorphism across the Picard spaces by any rational linear isomorphism.
For every \(\sigma\in\operatorname{Aut}(\mathbb C/\overline{\mathbb Q})\)
the absolute Hodge argument gives a Hodge isomorphism to \(H_{Y^\sigma,\mathbb Q}\).
Only countably many marked periods occur, since the maps between marked
rational spaces form a countable set. Torelli gives only countably many
surfaces, each with countable Picard group. Thus a primitive polarization
on \(Y\) gives a moduli point with countable orbit. Lift it to an affine
étale chart of finite type over \(\overline{\mathbb Q}\). Its orbit is
still countable since the chart has finite fibres. A transcendental
coordinate would have uncountably many conjugates by extension of
transcendence bases. The geometric moduli point
therefore has a representative over \(\overline{\mathbb Q}\), hence a
model over a number field. Over a further **fixed finite extension** of
a common field of definition, the rational isomorphism is compatible
by finiteness of the action on Hodge maps. Now (4) supplies infinitely
many congruence primes with both surfaces and that field fixed.

**Proposition (Rank one and multiplier two).**

There are K3 surfaces over one number field, both of geometric Picard
rank one with rational Hodge endomorphism field \(\mathbb Q\), congruent
at infinitely many primes but with no rational Hodge isometry on \(T\).

Take the quartic with \(h=x^4\) in
[van Luijk v2, Theorem 3.1 and its proof, pp. 4–6](https://arxiv.org/pdf/math/0506416v2#page=4).
Its geometric Picard rank is one, and at 3 the normalized Frobenius
polynomial has just two root-of-unity roots counted with multiplicity.
Here is a direct check of the endomorphism field, in the spirit of
[Charles v1, Proposition 15 and the proof of Theorem 1](https://arxiv.org/pdf/1111.4117v1#page=7).
A Hodge endomorphism of \(T_{\mathbb Q}\) vanishing on the period line
is zero, since its rational image would be of type \((0,0)\).
Thus the endomorphism algebra embeds in \(\mathbb C\) and is a field
of odd degree \(e\mid21\). Its adjoint involution must be trivial.
A power of Frobenius at 3 on a completion away from 3 centralizes this
field by the finite action on Hodge maps (extend endomorphisms by zero
on \(N\)). Over an algebraic closure of the coefficient field the \(e\)
eigenspaces are orthogonal and nondegenerate by self-adjointness, each
of odd dimension \(21/e\). On each, the Frobenius power is orthogonal
and so has an eigenvalue \(1\) or \(-1\) by reciprocal pairing. The
Picard line already contributes one root of unity. Thus \(1+e\le2\).

On \(U^3\oplus E_8^2\) take the rational similarity of multiplier 2
given on each \(U\) by scaling one isotropic basis vector by 2, and
on the two identical \(E_8\)'s by \((x,y)\mapsto(x+y,x-y)\). Apply
it to a marked period of this quartic. It preserves the period domain
and transports its rational Picard line to one of positive cup square.
Surjectivity and projectivity give \(Y\), and the similarity is a
rational Hodge isomorphism. The preceding field argument applies.
No multiple on \(T\) can be an isometry since \(2r^2\ne1\) for rational
\(r\). More precisely, once the similarity is compatible, outside
finitely many primes the congruence primes are exactly those with
\(2\) a quadratic residue by (5). Compare
[Fu–Vial v2, Appendix A, Theorem A.1](https://arxiv.org/pdf/1907.10868v2#page=25)
for complex non-isometry examples including Picard rank 20.

**Proposition (Failure of rational similarity).**

There are also fixed number-field partners congruent for infinitely
many primes whose transcendental rational quadratic spaces are not
similar.

Use \(X^{(2,t)}\) of
[Elsenhans–Jahnel v2, Theorems 5.12 and 6.6](https://arxiv.org/pdf/1402.4555v2#page=17)
with \(t=392\), so \(t-1=17\cdot23\). The surface has geometric
Picard rank 16 and real multiplication by \(\mathbb Q(\sqrt2)\).
On its rank-six \(T_{\mathbb Q}\) replace \(b\) by
\(b'(x,y)=b((3+\sqrt2)x,y)\), keeping the Hodge structure.
This is the twist of [van Geemen, §§4.2, 4.7 and 7.8](https://arxiv.org/pdf/math/0609839#page=23).
The adjoint fixes the field, as is also seen by evaluating on the
period and conjugate period lines, where the eigenvalues are equal
and real. The two orthogonal real eigenspaces are rescaled by positive
numbers. Thus the signature and Hodge sign conditions are unchanged.
The determinant ratio is
\[
                    N_{\mathbb Q(\sqrt2)/\mathbb Q}(3+\sqrt2)^3=7^3.
\]
A rational similarity in even dimension would give a square ratio.

For clarity, diagonalize \(b'\) over \(\mathbb Q\). Realize its two
negative entries on two separate hyperbolic planes of the K3 lattice.
Realize the four positive entries on four disjoint four-coordinate
spaces of the two rational \(E_8\)'s by four squares after clearing a
square denominator. This embeds the rational space, with no integral
embedding requirement. Its period determines a K3 surface whose rational
Picard space is exactly the orthogonal complement, since the original
\(T\) has no rational \((0,0)\) classes. The complement contains a
negative vector for \(b\), giving projectivity. The field argument now
gives the claimed pair. In particular a similarity count alone would
miss part of the congruence problem.

## Short spin maps

For the geometric count choose one counted surface as reference \(X\)
if the set is nonempty. Both it and each target \(Y\) have a model of
degree at most \(D\). In the \(K\)-count keep the given \(X\). The
compositum of the spin fields has absolute degree at most \(c^2D^2\).
In both counts there is a rational Hodge isomorphism on \(H\), obtained
in the geometric case by extending one on \(T\) across the Picard spaces.

Put
\[
 H=4\cdot25^{19}3^{16040}512^{20}R,\qquad k=2048^2,\qquad
 J=(4k)^k R^4 H^k,\qquad M=22\cdot484\cdot4096\,G J^2.            \tag{6}
\]
Choose primitive ample classes \(v_X,v_Y\) fixed over the respective
fields of definition with cup squares at most \(H\). This follows from
the [discriminant bound](UNIFORM_K3_BRAUER.md) and the
[invariant nef and ample estimates](K3_UNIFORM_POLARIZATIONS.md#a-small-invariant-class).
They are classes, so descent of a line bundle is unnecessary. Keep
\(v_X\) fixed.

On real \(H_X\) let \(\theta_X\) negate the period plane and the line
of \(v_X\), and fix their orthogonal complement. Then
\((x,y)_X=b_X(x,\theta_X y)\) is positive definite with Gram determinant
one. Make the same choices for \(Y\). All operator and Hilbert–Schmidt
norms below use these metrics and the following ones on the spin modules.

**Lemma (Integral control of adjoints).**

There are Euclidean metrics on \(S_X,S_Y\) for which
\[
 c_X(x)^\dagger=c_X(\theta_X x),\qquad
 |q_X(v_X)| A^\dagger\in\operatorname{Hom}_{\rm Hdg}(S_Y,S_X)
 \quad\text{for }A\in\operatorname{Hom}_{\rm Hdg}(S_X,S_Y),        \tag{7}
\]
and likewise in reverse. Here the Hom groups are integral and
\(\dagger\) denotes the metric adjoint.

*Proof.* Write \(\#\) for the Clifford anti-involution sending vectors
to their negatives. On \(\operatorname{End}(S_X)\) it is
\(a^\#=D_X^{-1}a^t D_X\) for a unimodular integral matrix \(D_X\).
Indeed composition with transpose is an integral matrix algebra
automorphism. Its matrix units split off free rank-one summands and
identify their bases, giving a unimodular implementer.

Let \(I_X\) be the spin complex structure. It is, up to convention of
sign, the product of two orthogonal period vectors of quadratic value
\(-1\), by [Spin §3.1](sources/madapusi-pera-1212.1243v6.pdf#page=14).
Thus \(I_X^\#=-I_X\). Set \(P_X=c_X(v_X)I_X\). Conjugation by this
product of three orthogonal vectors fixes their span and negates its
orthogonal complement. Hence the adjoint given by \(D_XP_X\) acts
on vectors by \(\theta_X\). This matrix is definite symmetric up to
sign. Indeed for an adapted orthogonal basis with quadratic values
\(\pm1\), the vector operators generate a finite group of signed
monomials. Average any Euclidean metric over it. Each basis operator
then has adjoint its inverse, exactly the prescribed action. Matrices
giving the same adjoint on all generators differ by a scalar since
the generators span the full algebra under products. Choose the sign of
\(D_X\) so \(D_XP_X\) itself is positive definite, and similarly for \(Y\).

For a Hodge map \(A\), put \(A^\#=D_X^{-1}A^tD_Y\).
From \(AI_X=I_Y A\) one gets \(I_X A^\#=A^\# I_Y\).
As \(c(v)\) commutes with the complex structure, the metric adjoint is
\[
 A^\dagger=P_X^{-1}A^\#P_Y
           =c_X(v_X)^{-1}A^\#c_Y(v_Y).
\]
This is a Hodge map with the asserted denominator. The normalization
of the two metrics here matters for the mixed Hom groups. \(\square\)

Write \(\mathcal A,\mathcal B\) for the forward and reverse integral
spin Hodge Hom lattices. They are the geometric Hom lattices of the
abelian varieties, with directions dualized, by complex uniformization
and rigidity as in the [spin projection](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph).
Their common rank \(r\) is at most \(k\). Give them the Hilbert–Schmidt
metrics. By (7) the pairing matrix on \(\mathcal A\), multiplied by
\(|q_X(v_X)|\), is integral. Thus the minimum nonzero length is at least
\(H^{-1/2}\) and the covolume is at least \(H^{-r/2}\). The same holds
on \(\mathcal B\). The mixed trace determinant is the product of their
covolumes, because adjoint identifies the two real spans isometrically
and converts the pairing to an inner product. It is at most \(R^4\)
by the four pairs of half-spin factors, since opposite blocks pair
only with one another. Each covolume is therefore at most \(R^4 H^{r/2}\).

Each lattice has a rational basis of integral maps of length at most
\(2J\). For \(r>0\) scale lengths by \(\sqrt H\), giving minimum at
least 1 and covolume at most \(R^4H^r\). Some translate of the radius
\(J\) ball contains at least \((2J/\sqrt r)^r/(R^4H^r)\) lattice
points by averaging over a fundamental domain and using the inscribed
cube. This exceeds \((1+2J)^{r-1}\) by (6). In any proper affine
subspace the latter bounds the number by packing disjoint balls of
radius \(1/2\) in the section enlarged by \(1/2\). Differences therefore
span, proving the assertion after undoing the scaling. For \(r=0\) it
is vacuous.

## Transporting a full lattice

**Lemma (A bounded Hodge map).**

There is an integral Hodge map \(F:H_X\to H_Y\) of full rank and operator
norm at most \(M\), \(K\)-compatible in the first count.

*Proof.* The rational span of (3) on \(\mathcal A\times\mathcal B\)
contains an invertible map after extension to \(\overline{\mathbb Q}\).
For the first count this holds even after averaging the span over the
finite Galois image on \(L\). To see this, take the isometry \(w\) of
(4), choosing it \(K\)-compatible in the first count. As in (2), lift
its Clifford algebra map to a matrix \(U\) over a finite Galois coefficient
field. Then \(U\) and \(U^{-1}\) belong to the scalar extensions of
the two Hodge Hom spaces.

Here is the detail behind this last assertion. Every coefficient
conjugate of \(w\) respects the complex Hodge decomposition, since
\(w\) is a combination of rational Hodge maps. For each conjugate the
implementing matrix intertwines the spin complex structures. Indeed its
conjugation identifies the actions of \(I_X,I_Y\) on the vector operators,
so it sends \(I_X\) to a scalar times \(I_Y\). To fix the sign, take
the oriented frames in the two period planes used to define \(I\).
The map on their complexifications preserves the two labeled isotropic
lines (the two nonzero Hodge types) and their mutual pairing. Its matrix
in the corresponding normalized isotropic frames is
\(\operatorname{diag}(z,z^{-1})\), so the oriented Clifford bivector
is preserved. This uses complex linearity and works for nonreal
coefficients. Expanding \(U\) in a rational basis of the coefficient
field, each rational matrix coefficient is a complex linear combination
of the conjugate matrices by invertibility of the embeddings matrix.
Hence it too intertwines the complex structures. The same holds for
\(U^{-1}\). Clearing denominators proves the asserted membership.
This is the coefficient argument for
[changing the transcendental pairing](K3_ISOGENY_CLASSES.md#changing-the-transcendental-pairing)
applied to implementers on the spin modules. Here we retain the two
directions in (3) and allow a nonreal coefficient field. For similarities
compare the even Clifford construction of
[Varesco v3, Proposition 3.1 and Lemma 3.2](https://arxiv.org/pdf/2304.02519v3#page=11).

Now (3) on \(U,U^{-1}\) gives \(1024w\). In the first count summing over
the finite Galois image multiplies this by its order, since that action
is extended linearly on coefficients. Thus the integral maps obtained
by pairing the short bases, and in the first case taking their orbit
sums with multiplicities, span a space on which determinant is not
identically zero.

By (7) and the full trace identity,
\(\|c_X(x)\|_{\rm HS}^2=1024\|x\|_X^2\). The trace inequality in (3)
gives operator norm at most \(1024(2J)^2\) for each short pair, as
\(\theta_Y\) is orthogonal. Galois preserves the operator norm on
Hodge maps. Indeed \(\theta\) is the product of the weight-zero Weil
operator with reflection \(s_v\) in the ample vector. Hodge maps and
their bilinear adjoints intertwine the Weil operators, so
\[
                   F^\dagger=s_{v_X}F^*s_{v_Y}.                    \tag{8}
\]
Both ample classes are fixed, so the right hand side commutes with
the Galois action on maps. Consequently all traces of powers of \(F^\dagger F\)
are invariant, hence so are its eigenvalues. The sum costs at most \(G\).

Select at most 484 maps spanning the resulting rational space. The
determinant of a linear combination has degree at most 22 in each
variable. It cannot vanish on the entire grid \(\{0,\ldots,22\}\) in
each coordinate, by successive univariate interpolation. The resulting
integral combination has the required bound (6). \(\square\)

## Counting and descent

Set \(I=M^{22}\). One possible polynomial is
\[
 P_{\rm FM}(D)=I^{485}\big(1+10 M^2 H\big)^{484}
                 \big(1+2 M H\big)^{22},                         \tag{9}
\]
where for a literal polynomial in (6) and (9) replace the floored
\(R\) by \(2^{1024}(aE)^a\), a larger integer. In particular only the
dimension-1024 endomorphism discriminant input occurs. These constants
are impractical.

For each target choose \(F\) as just proved and record on \(H_{X,\mathbb Q}\)
the triple
\[
         \left(F^{-1}H_Y,\quad F^*F,\quad F^*v_Y\right).
\]
The first entry contains \(H_X\) with index \(i=|\det F|\le I\) since
both metrics have covolume one. Its quotient is a subgroup of
\((i^{-1}H_X)/H_X\) generated by at most 22 elements (use any basis of
the overlattice). Summing \(i^{484}\) gives at most \(I^{485}\) choices.

The second entry is an integral Hodge endomorphism by unimodularity.
It has Hilbert–Schmidt norm at most \(\sqrt{22}M^2\), as the bilinear
adjoint has the same operator norm as the metric adjoint. Distinct
integral Hodge endomorphisms are separated by at least \(1/H\).
For a nonzero difference \(B\), equation (8) shows that the positive
number \(\operatorname{Tr}(B^\dagger B)\) has denominator dividing
\(b_X(v_X,v_X)^2\), by the reflection formula. Packing in dimension
at most 484 gives the middle factor of (9). The third entry lies in
\(N_X\), with norm at most \(M\sqrt H\). On \(N_X\) the Weil operator
is the identity, so squared lengths have denominator dividing
\(|b_X(v_X,v_X)|\). Packing with separation \(1/\sqrt H\) gives the
last factor.

For equal triples the map \(F_2 F_1^{-1}\) is an integral Hodge isometry
taking the first ample class to the second. Indeed the middle entry
determines the transported pairing and its inverse applied to the
last entry gives \(F_i^{-1}v_{Y_i}\). Strong Torelli gives a unique
isomorphism inducing the isometry contravariantly. It is algebraic,
and defined over \(\overline{\mathbb Q}\). For example take a common
very ample multiple of the classes and use the finite type scheme of
projective transformations between the two embeddings. Its geometric
points are isolated since \(H^0(T_Y^{\rm tangent})=0\) by contraction
with a holomorphic two-form. In the first count Galois conjugation
preserves the induced étale map by compatibility of both \(F_i\).
Faithfulness by Torelli and comparison makes the isomorphism invariant,
so it descends to \(K\). This explains why a single polynomial suffices
even for the count retaining the ground-field forms.

## Scope of review

[Valloni v1, Conjecture 1.4 and Theorem 1.6](https://arxiv.org/pdf/2206.02560v1#page=3)
discuss the isometry class and give fixed-surface finiteness for integral
Hodge endomorphism ring \(\mathbb Z\). Here the geometric count permits
arbitrary Hodge isomorphisms, and the arithmetic count uses compatibility
on full cohomology. No uniformity in the number of models over varying
fields is asserted.

This is an internal written proof. Independent review should check the
spin similitude and integral level input, absolute Hodge descent, the
quotient projector and Clifford trace on \(S_0\), the span over \(k\),
the multiplicity argument, the normalization in (7), the coefficient
argument after (4), and the passage from the marked triples to \(K\)-forms. The imported endomorphism
theorem and the published examples' point counts were not replayed here.
There is no claim of external review, formal verification or priority.
