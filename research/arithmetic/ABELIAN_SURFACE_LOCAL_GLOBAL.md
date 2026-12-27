# Strong local–global failures for prime isogenies of abelian surfaces

Fix a number field \(K\). A strong counterexample at a prime \(\ell\)
is an abelian surface \(A/K\) for which \(V=A[\ell](\bar K)\) is
irreducible over \(k=\mathbf F_\ell\) under \(G_K\), yet all but finitely many
good reductions admit a residue-field isogeny of degree \(\ell\). By
[Lombardo–Verzobio (LV), Lemma 1.2](sources/lombardo-verzobio-2206.15240v2.pdf#page=2),
the local condition is exactly that **every** element of the residual
image has a \(k\)-eigenvalue. Indeed a kernel at a good place away from
\(\ell\) is a Frobenius-stable line, and Chebotarev tests every conjugacy
class. Irreducibility rules out a global line.

**Theorem (Fixed field and ramification).**

Put
\[
 J=2^9 3^2 5^2,\qquad a=\operatorname{ack}(6,13),\qquad
 B(d)=(2Jad)^a,                                                   \tag{1}
\]
using Mathlib's Ackermann function. For \([K:\mathbf Q]\le d\) and
\(\ell>B(d)\), suppose some place of \(K\) above \(\ell\) has **odd
absolute ramification index**. Then every strong counterexample is
geometrically isogenous to the square of a CM elliptic curve.
In particular [LV, Conjecture 2.2](sources/lombardo-verzobio-2206.15240v2.pdf#page=7)
holds with
\[
 b(K)=\max\{ B([K:\mathbf Q]),\ \text{largest prime dividing }|\operatorname{disc}K|\},
\]
taking the second entry to be 1 for \(\mathbf Q\).

There is no unramifiedness condition on an auxiliary field. In fact,
outside the CM cases we find an element with **no** \(k\)-eigenvalue
even over extensions of any prescribed bounded degree. In the simple
quartic case we give an exact test including ramified primes. The test
also explains why one cannot remove the dependence on ramification
in \(K\). The single surface
\(\operatorname{Jac}(y^2=x^5-1)\) gives strong counterexamples over
\(\mathbf Q(\sqrt{\ell})\) for **every** prime \(\ell\equiv1\bmod40\).
The [direct proof](#a-fixed-surface-over-varying-quadratic-fields) of
this last assertion needs no uniformity theorem. More generally, a
cutoff uniform over fields of **exact degree** \(d\) exists precisely
when \(d\) is odd.

## Strategy and inputs

[LV, Theorem 6.1](sources/lombardo-verzobio-2206.15240v2.pdf#page=40)
leaves auxiliary ramification conditions in the real multiplication,
quaternion and non-CM square cases. Its quartic CM conclusion already
suffices for fixed \(K\). [Goel, Theorem A](https://hexagonmath.org/pdf/2612.04096v3#page=2)
gives the generic case immediately by taking two nonsplit determinant-one
blocks in a symplectic basis. Theorem C gives projective groups containing
\(\operatorname{PSL}_2(k)\) for simple non-CM varieties of the stated
ground-field \(\mathrm{GL}_2\)-type. At an inert coefficient prime, a
projective subgroup over \(k\) by itself leaves a scalar over a larger
field to control.

**A shortcut for fixed \(K\).** With Goel's
[Lemma 7.1](https://hexagonmath.org/pdf/2612.04096v3#page=17) one
can finish the original conjecture immediately. For
\(\ell>C_1(K)\), [LV, Lemma 6.8](sources/lombardo-verzobio-2206.15240v2.pdf#page=44)
puts a strong counterexample in a monomial group preserving a partition
of four coordinates into two pairs. Its permutation group has order
at most \(2^2\cdot2=8\). Over the field killing the permutation,
the representation is diagonal. For sufficiently large primes this contradicts Goel's exclusion
of one-dimensional constituents, applied in dimension two with field
degree bound \(8[K:\mathbf Q]\), whenever there is no geometric CM
factor. The field killing the permutation may ramify at \(\ell\).
A mixed product or two nonisogenous CM factors give a global elliptic
subvariety as shown below. [LV, Theorem 6.23](sources/lombardo-verzobio-2206.15240v2.pdf#page=54)
excludes simple quartic CM, leaving exactly the allowed type.

**The stronger result.** Over the field killing the square
class of the multiplier, an irreducible image with the local property
would become abelian over a further extension of bounded degree by
**LV, Theorem 3.2**. A reducible image will have two planes and we can
use the two projections together. Both arguments need the same fact,
the absence of one-dimensional constituents even after bounded base
change. We prove this directly from discriminants. The proof of (1)
and the ramified-prime analysis below are independent of Goel's results
and of LV's arithmetic classification in §6.

### A single dimension-four bound

Write \(D(R)\) for the absolute discriminant of the pairing
\((u,v)\mapsto\operatorname{Tr}(L_{uv}\mid R_{\mathbf Q})\), with \(L\)
left multiplication and the determinant taken in an integral basis of
the order \(R\). Our uniform arithmetic input is
\[
  0<D(\operatorname{End}_F Z)\le B(d)
  \quad(\dim Z=4,\ [F:\mathbf Q]\le 2Jd).                         \tag{2}
\]
This is the ground-field part of Alpöge, Anonymous and Claude, project
01, [UniformEndRings](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
with \(g=4\), degree parameter \(2Jd\). In the
[reading of the definitions](HECKE_UNIFORM_KUMMER_EXPONENT.md#the-arithmetic-input)
replace \(g+9=11\) by \(13\). The second existence clause identifies
the ring over \(F\) under composition, and the basis in Order uses
exactly this regular trace. There are no simplicity, reduction or
polarization hypotheses. The same argument below works with **any**
bound in (2) enlarged to at least 5.

**Lemma (Residual endomorphisms and splitting).**

For every \(F\) in (2), every surface \(A/F\) and every \(\ell>B(d)\),
\(V\) is semisimple and
\[
  \operatorname{End}_F(A)\otimes k
        \ \xrightarrow{\ \sim\ }\ \operatorname{End}_{G_F}(V).    \tag{3}
\]
Both conclusions persist on extending coefficients to \(\bar k\).

*Proof.* The map is injective by factoring through multiplication by
\(\ell\). For any commuting endomorphism \(f\) of \(V\), form the
fourfold
\[
 Z=(A\times A)/\{(x,-f(x)):x\in V\}.
\]
By [Pineda Montoya, Lemma 4.1 and Theorem 4.3](sources/pineda-montoya-hexagon2612.02301v1.pdf#page=24),
if \(f\) does not lift, then
\(\ell^2\mid\Delta(Z)/\Delta(A^2)\), where \(\Delta\) uses the trace
on integral first homology of a complex model, restricted to the
endomorphisms defined over \(F\).
Indeed the extension of \(A\) by \(A\) has order \(\ell\) in this
case and its order enters the determinant twice, by pullback and
pushout. See also the [index proof](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph).
The **ratio** is unchanged on using the regular trace. Identify the
rational algebras and their homology representations by the quotient
isogeny. For either fixed rational pairing the ratio is the square of
the same change-of-lattice determinant. Hence \(\ell^2\) divides
\(D(\operatorname{End}_F Z)\), contradicting (2).

To split a stable subspace \(W\subset V\), take \(q:A\to C=A/W\)
over \(F\) and use (2) on \(A\times C\). The algebra
\(S=\operatorname{End}_F(A\times C)\otimes k\) has nondegenerate
regular trace. Its radical pairs to zero with everything, since
multiplication by any element of the nilpotent radical is nilpotent.
Thus \(S\) is semisimple. Regard \(q\) as a corner of \(S\).
There is \(r\) in the opposite corner with \(qrq=q\). In each matrix
algebra over a division ring take an inverse on the image and then
project to the required corner. On \(V\), \(1-rq\) is an equivariant
projection onto \(W\). This proves semisimplicity. The image of the
group algebra acts faithfully on this semisimple module, hence is
semisimple and remains so over \(\bar k\) since \(k\) is perfect.
Commutation is a system of linear equations, so (3) also base changes.
\(\square\)

Here and below we use [Milne, Abelian Varieties, v2.0](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf),
I, Theorems 1.1 and 2.9, Remark 8.12, Proposition 10.1 and §§13–14
for rigidity, complex uniformization, finite quotients, decomposition up
to isogeny and the polarized Weil pairing. Finite Galois-stable kernels
give quotients over the base field in characteristic zero (also IV,
Lemma 2.1, p. 135). In particular the integral homology lattice modulo
\(\ell\) computes \(V\) compatibly with geometric endomorphisms.

## An element without a rational eigenvalue

**Theorem (Surfaces without CM factors).**

Suppose \(A/K\) has no geometric simple factor of CM type. If
\([K:\mathbf Q]\le d\), \([L:K]\le m\) and \(\ell>B(md)\), the image
of \(G_L\) on \(V\) contains an element without a \(k\)-eigenvalue.
In particular every subgroup of the residual image of index at most
\(m\) contains such an element, by taking its inverse image in \(G_K\).
There is no restriction on ramification.

*Proof.* Absorb \(L\) into the ground field, so it suffices to take
\(m=1\). We first show that for every \(F/K\) of degree at most \(2J\),
\(V_{\bar k}\) has no one-dimensional \(G_F\)-constituent.

For each geometric endomorphism the characteristic polynomial on
rational homology is a square. Here are all the cases, using the
[geometric types in LV, §2.1](sources/lombardo-verzobio-2206.15240v2.pdf#page=5).

| Geometric type | Action on four-dimensional homology over a splitting field |
|---|---|
| Generic | A scalar four times |
| Real multiplication | Two embeddings, each twice |
| Quaternionic multiplication | Two copies of the simple module of \(M_2\) |
| Non-CM elliptic square | The same two copies for the multiplicity algebra \(M_2(\mathbf Q)\) |
| Two nonisogenous non-CM elliptic factors | Two scalar actions, each twice |

Indeed a simple surface has homology free over its endomorphism
division algebra, of rational dimension dividing four. A field of
degree four would give CM. For a quaternion algebra the regular module
splits into two columns. For products use the two rational isogeny
factors. This argument needs no integral splitting of the factors.

The square property holds for the **generic linear combination** of
an integral basis of \(\operatorname{End}_F A\). For a monic quartic
\(X^4+c_1X^3+c_2X^2+c_3X+c_4\), set \(u=c_1/2\),
\(v=(c_2-u^2)/2\). The identities \(c_3=2uv,\ c_4=v^2\) hold
polynomially over \(\mathbf Z[1/2]\), since they hold on every
integral tuple. Reduce and specialize over \(\bar k\). By (3) every
operator commuting with \(G_F\) still has square characteristic
polynomial. A projection onto a one-dimensional constituent would have
polynomial \(X^3(X-1)\), impossible by semisimplicity.

Now pass to \(K_0/K\) of degree at most two cut out by the square class
of the mod-\(\ell\) cyclotomic character \(\chi\). Write \(G\) for the
image over \(K_0\).

**Irreducible over \(k\).** A polarization over \(K_0\) gives a
nonzero alternating pairing on the Tate lattice with cyclotomic
multiplier. Divide the pairing by the highest common power of \(\ell\)
in its values before reducing. The resulting radical is stable and
proper, hence zero. This also handles polarizations of degree divisible
by \(\ell\). Adjoin all scalar matrices to \(G\). Since its multipliers
are squares, the enlarged group is \(k^\times S\) with
\(S=(k^\times G)\cap\operatorname{Sp}_4(k)\).
Irreducibility and existence of a rational eigenvalue for each element
are unchanged by scalars.

If every element of \(G\) had a rational eigenvalue, \(S\) would be Hasse.
By [LV, Theorem 3.2 and Remark 3.3](sources/lombardo-verzobio-2206.15240v2.pdf#page=9)
it has an abelian subgroup \(T\) of index at most \(J\). In the first
two cases intersect with the diagonal Cartan or the two cyclic rotation
groups, of indices at most 4 and 8 in the respective overgroups.
The third case has a cyclic subgroup of index at most \(2\cdot240\)
(use the cyclic kernel, or lift a generator for a cyclic quotient).
In the fourth case the whole order is bounded by \(J\). No enumeration
of the small groups is needed. Intersect \(k^\times T\) with \(G\).
Its inverse image defines \(F/K_0\) of degree at most \(J\).
An abelian image has a common eigenline over \(\bar k\), contradicting
the preceding conclusion.

**Reducible over \(k\).** By (3) and the absence of lines there are
two invariant \(k\)-planes. Each projection \(H\le\operatorname{GL}_2(k)\)
contains \(\operatorname{SL}_2(k)\). To see this, if \(\ell\mid |H|\),
an element of order \(\ell\) generates the entire unipotent root group
at its fixed point because \(k\) is prime. Some conjugate has a distinct
fixed point by irreducibility. The two groups generate
\(\operatorname{SL}_2(k)\) by elementary matrices.

Otherwise the projective image \(P\) has an orbit of size at most 60
on \(\mathbf P^1(\bar k)\). Pulling back a point stabilizer would
give a line over an extension of \(K\) of degree at most \(2\cdot60\),
a contradiction. Here is the count for \(n=|P|>1\).
Every nonidentity element fixes exactly two points. For representatives
of the orbits with nontrivial stabilizer, write \(s_i\) for the stabilizer
orders in increasing order. Counting fixed pairs gives
\[
  \sum_i(1-1/s_i)=2-2/n .
\]
There are two or three terms. Two force both \(s_i=n\). For three,
\(\sum 1/s_i>1\) forces \((2,2,s)\), giving an orbit of size two,
or \((2,3,s)\) with \(s\le5\), giving \(n\le60\). The trivial group
already fixes a point.

The commutator of the joint image now projects onto each
\(\operatorname{SL}_2(k)\), by perfectness. Project both to
\(P_0=\operatorname{PSL}_2(k)\). This subdirect product is either the
whole product or the graph of an automorphism. Indeed the kernels in
the opposite factors are normal and \(P_0\) is simple. For completeness,
diagonal conjugation expresses each elementary unipotent as a commutator
using \(a_0\in k^\times\) with \(a_0^2\ne1\). This proves perfectness.
A nontrivial normal subgroup of \(P_0\) is transitive in the faithful
doubly transitive action on the projective line, so its quotient is an
image of the solvable point stabilizer and is trivial.

In either subdirect product take a pair with **both** projective orders
\((\ell+1)/2\), using a generator of the norm-one torus of
\(\mathbf F_{\ell^2}/k\) in the first factor. Even a graph preserves
that order. It exceeds two and does not divide \(\ell-1\). A lift with
a \(k\)-eigenvalue would be split and have projective order dividing
\(\ell-1\), or be projectively unipotent of order \(\ell\).
Consequently neither plane contributes a \(k\)-eigenvalue. This deals
with diagonal identifications without any independence assumption.
\(\square\)

## Products and quartic fields

For geometrically nonisogenous elliptic factors, Galois can exchange
their rational isotypic idempotents only if the two geometric
endomorphism algebras are isomorphic. A mixed pair is therefore
excluded, as is a pair of distinct CM factors. Indeed elliptic curves
with the same imaginary quadratic endomorphism field are geometrically
isogenous, by commensurability of their lattices up to scaling. In
both excluded cases a nontrivial idempotent over \(K\) up to isogeny
gives a proper elliptic subvariety over \(K\) by clearing denominators,
contradicting irreducibility at every prime. The two non-CM factors,
even if exchanged, were treated above. A geometric CM square is allowed
in the conclusion, and [LV, Proposition 6.28](sources/lombardo-verzobio-2206.15240v2.pdf#page=56)
gives unbounded examples over \(\mathbf Q\).

It remains to consider a geometrically simple surface whose geometric
endomorphism algebra is a quartic field \(E\). Choose an embedding of
\(E\) into \(\overline{\mathbf Q}\) and write \(\chi\) for the
mod-\(\ell\) cyclotomic character and
\(\epsilon=\chi^{(\ell-1)/2}\) for its quadratic character.

**Theorem (Quartic criterion).**

Let \([K:\mathbf Q]\le d\), \(\ell>B(d)\), and let \(A/K\) be as
in the preceding paragraph. Then \(A\) is a strong counterexample
at \(\ell\) if and only if all the following hold.

1. \(E/\mathbf Q\) is cyclic quartic, \(K\cap E=\mathbf Q\), and
   \(\ell\) splits completely in \(E\).
2. One of the following two rows applies, with \(E^+\) the real
   quadratic subfield of \(E\).

| \(\ell\bmod 8\) | Character on \(G_K\) | Equivalent field condition |
|---|---|---|
| 1 | \(\epsilon=1\) | \(\sqrt{\ell}\in K\) |
| 5 | \(\epsilon\) cuts out \(KE^+/K\) | \(K(\sqrt{\ell})=KE^+\) |

*Proof.* Put \(R=\operatorname{End}_{\bar K} A\) and let \(K'/K\)
be the extension defining all endomorphisms, cut out by
\(\theta:G_K\to\operatorname{Aut}(E)\). Its degree is at most four.
Apply (2) to \(A^2\) over \(K'\). As
\[
  D(M_2(R))=2^{16}D(R)^4,
\]
by pairing matrix units with their transposes and using twice the
field trace, \(R/\ell R\) is étale. In particular \(\ell\) is unramified
in \(E\) and prime to the index in the maximal order. The algebra
\(R/\ell R\) acts faithfully on \(V\), so over \(\bar k\) the four
primitive idempotents give four lines. On these lines \(G_{K'}\) acts by characters \(\psi_i\) which
are pairwise distinct by (3), since otherwise their commutant would
strictly exceed the diagonal algebra.

**Splitting and transitivity.** Suppose we have a strong counterexample.
Coefficient Frobenius permutes the four lines, taking \(\psi_i\) to
\(\psi_i^\ell\). If it has no fixed line there are at most two orbits.
Within each orbit, the elements \(h\in G_{K'}\) for which
\(\psi_i(h)\in k^\times\) form the same proper subgroup, proper by
distinctness of the characters. A group cannot be the union of two
proper subgroups. Hence some \(h\) would have no rational eigenvalue.
Thus there is a fixed line. The sum of all Frobenius-fixed lines
descends to \(k\) and is stable under \(G_K\), which permutes the lines
and commutes with coefficient Frobenius. Irreducibility forces **all**
four lines to be rational and the action to be transitive. In
particular \(\ell\) splits completely in \(E\), and the action through
\(\theta\) has order at least four. Thus \(E/\mathbf Q\) is Galois
and \(\theta\) is onto.

**Identifying the action.** For any such Galois \(E\), rational first
homology is a free \(E\)-module of rank one. On complexifying, its four
embedding spaces split between the tangent space and its complex
conjugate. The two embeddings \(\Phi\) on the tangent space therefore
have complementary conjugates. The stabilizer of \(\Phi\) under right
composition by \(\operatorname{Gal}(E/\mathbf Q)\) is trivial.
Indeed a nonidentity stabilizer element, acting on homology identified
with \(E\), would respect the complex structure. After clearing
denominators it would give a complex endomorphism by Milne I, Theorem
2.9. Such endomorphisms are geometric over \(\bar K\) by rigidity
(spread out over a connected variety over \(\bar K\), specialize at
a closed point and apply I, Theorem 1.1 to the difference).
But the automorphism of \(E\) is not multiplication by an element of
\(E\), since it fixes 1 and is not the identity.

In a Klein four group any two-element subset is stabilized by an
involution. Hence \(E\) is cyclic quartic. Complex conjugation is
its unique involution \(c\), so \(E\) is CM with real subfield
\(E^+\). For \(\sigma\in G_K\), the action on the tangent space gives
\[
  \Phi\circ\theta(\sigma)=\sigma\circ\Phi .
\]
Indeed the eigenvalues of the differential of \(\theta(\sigma)x\)
are the \(\sigma\)-conjugates of those of \(x\), and one can use a
primitive element \(x\). The group \(\operatorname{Gal}(E/\mathbf Q)\) is abelian, so the trivial
stabilizer gives \(\theta(\sigma)=\sigma|_E\). Thus \(K'=KE\), and
surjectivity is equivalent to \(K\cap E=\mathbf Q\).

Conversely, under condition 1 the same identification gives the full
cyclic permutation action. The four distinct \(G_{K'}\)-characters
and transitivity imply absolute irreducibility, since every invariant
subspace is a sum of character lines.

**The cosets.** Label the lines in cyclic order. A polarization over
\(K\) pairs opposite lines. Indeed its Rosati involution on \(E\)
cannot be trivial, since the rank-one embedding spaces in characteristic
zero would then be orthogonal to each other for an alternating
nondegenerate form. It must be \(c\). On the Tate lattice the four
idempotents are integral at \(\ell\) and opposite idempotents are
adjoint. Scale the pairing as before to get a perfect residual form
by irreducibility. For \(g=\rho_\ell(\sigma)\), put \(\mu=\chi(\sigma)\).
The characteristic polynomials are as follows.

| Permutation of the lines | Characteristic polynomial |
|---|---|
| Identity | Split over \(k\) |
| Half turn | \((X^2+\mu)^2\) |
| Either four-cycle | \(X^4+\mu^2\) |

Indeed a half turn exchanges the two lines in each symplectic plane
with determinant \(\mu\) there. A monomial four-cycle has only a
leading and a constant term, and its determinant is \(\mu^2\) by
squaring the symplectic form in the exterior algebra.

A root of \(X^4+\mu^2\) requires \(-1\) to be square, so
\(\ell\equiv1\bmod4\). Writing \(\mu\) as the \(j\)-th power of a
generator of \(k^\times\), we need
\(4\mid(\ell-1)/2+2j\). Thus on **every** four-cycle \(\epsilon\)
must be \(+1\) for \(\ell\equiv1\bmod8\) and \(-1\) for
\(\ell\equiv5\bmod8\). Constancy on just one generator coset forces
\(\epsilon\) to be trivial on \(G_{KE}\). It is then also trivial on
the half-turn coset, exactly what \(X^2+\mu\) needs. This proves
necessity and sufficiency of the table, since the quadratic subfield
of \(\mathbf Q(\zeta_\ell)\) is \(\mathbf Q(\sqrt{\ell})\) in these
two congruence classes. \(\square\)

**Conclusion for fixed \(K\).** Either row forces
\(\sqrt{\ell}\in KE\). Since \(\ell\) splits completely in \(E\),
each completion of \(K\) above \(\ell\) already contains
\(\sqrt{\ell}\). Thus every ramification index there is even.
In particular no row applies for \(\ell\) unramified in \(K\).
Together with the preceding cases this proves the fixed-field
theorem. The stronger exclusion at a single place of odd absolute
ramification index also follows.

## A fixed surface over varying quadratic fields

**Proposition (Failure in degree two).**

Let \(C/\mathbf Q\) be the smooth projective curve \(y^2=x^5-1\)
and \(A=\operatorname{Jac}(C)\). For every prime in either row below,
\((A_{K_\ell},\ell)\) is a strong counterexample and \(A\) is
geometrically simple.

| \(\ell\bmod40\) | \(K_\ell\) |
|---|---|
| 1 | \(\mathbf Q(\sqrt{\ell})\) |
| 21 | \(\mathbf Q(\sqrt{5\ell})\) |

*Proof.* The automorphism \(\tau:(x,y)\mapsto(\zeta_5x,y)\)
acts on the two differentials \(dx/y,x\,dx/y\) with eigenvalues
\(\zeta_5,\zeta_5^2\). Thus the induced action on homology has
characteristic polynomial \(\Phi_5\), and \(E=\mathbf Q(\zeta_5)\)
acts. A product of nonisogenous elliptic curves cannot contain this
field in its rational endomorphisms, by projection to either factor.
Neither can a non-CM square, whose matrix algebra acts faithfully on
\(\mathbf Q^2\). On a CM square the central imaginary quadratic field
and \(E\) would generate a field of degree eight, since the unique
quadratic subfield of \(E\) is real. This is impossible on rational
homology of dimension four. Hence \(A\) is geometrically simple,
and its endomorphism algebra equals \(E\) by the dimension bound.

In both rows \(\ell\equiv1\bmod5\) and \(K_\ell\cap E=\mathbf Q\).
Thus the four \(\tau\)-eigenlines are defined over \(k\) and
permuted transitively, since \(\sigma\tau\sigma^{-1}\) raises
\(\tau\) to the mod-five cyclotomic power. Opposite lines pair by
the canonical principal polarization, which \(\tau\) preserves.
The coset calculation above applies without a lower bound on \(\ell\).
In the first row \(\epsilon\) is trivial. In the second,
\(K_\ell(\sqrt{\ell})=K_\ell(\sqrt5)\) is the quadratic subextension
of \(K_\ell E/K_\ell\). Hence every element has a rational eigenvalue.

To prove irreducibility at **every** indicated prime, take arithmetic
Frobenius \(h\) at 11 over \(\mathbf Q\). The curve has good reduction
there and \(11\equiv1\bmod5\), so \(h\) commutes with \(\tau\) and
\(h^2\in G_{K_\ell}\). We show that \(h^2\) separates the four lines.

Over \(\mathbf F_{11}\) the nonzero fifth powers are \(1,-1\),
each five times, giving 16 points including infinity. Over
\(\mathbf F_{121}\) let \(\eta\) be the quadratic character, extended
by zero. In the sum of \(\eta(x^5-1)\) the term at zero is 1, and
each \(t\) with \(t^{24}=1\) occurs five times as a fifth power.
For \(t^{12}=1,\ t\ne1\),
\[
 \eta(t-1)=((t^{11}-1)/(t-1))^6=t^{-6},
\]
so the sum for this half is \(-1\). For \(t^{12}=-1\) the norm
of \(t-1\) is \(t^{-1}-t\). The terms at \(t,-t\) cancel, since
\(\eta\) is the quadratic character of the norm and \(-1\) is
nonsquare in \(\mathbf F_{11}\). The point count is therefore
\(122+1-5=118\).

By the Frobenius trace formula (Milne III, Theorem 11.1, and IV,
§3 after Corollary 3.6), the first two power sums are \(-4,4\).
The multiplier 11 pairs the roots by \(\alpha\mapsto11/\alpha\).
Thus the polynomials of \(h,h^2\) are
\[
 \begin{aligned}
 P(X)&=X^4+4X^3+6X^2+44X+121,\\
 Q(Y)&=Y^4-4Y^3-74Y^2-484Y+14641,\qquad
 Q(X^2)=P(X)P(-X).
 \end{aligned}
\]
To see separability directly, \(Q(Y)/Y^2=z^2-4z-316\) with
\(z=Y+121/Y\). This quadratic has discriminant \(1280\) and values
\(80,256\) at \(22,-22\), respectively. Thus the two values of
\(z\) are distinct and each gives two distinct roots of \(Q\)
away from \(2,5,11\). All primes in the table qualify.
An invariant subspace for \(h^2\) must be a sum of the four
\(\tau\)-eigenlines. Transitivity now proves absolute irreducibility.
There are infinitely many such primes already in the first row by
Dirichlet's theorem. \(\square\)

## Exact degrees

**Corollary (Parity of the field degree).**

For number fields of exact degree \(d\), the conclusion of LV,
Conjecture 2.2 has a common prime cutoff if and only if \(d\) is odd.

*Proof.* If \(d\) is odd, at least one absolute ramification index
over \(\ell\) is odd by the local degree sum. Thus (1) suffices.
For \(d=2m\), take a field \(K_\ell\) in the first row of the example.
For \(m>1\) adjoin a root of
\[
             X^m+2X+22
\]
chosen in \(\mathbf Q_{11}\) under the embedding defining \(h\).
It exists by the simple root 0 modulo 11. Both \(K_\ell\) and
\(K_\ell E\) are unramified at 2, so the polynomial is Eisenstein at
each place above 2 over either field. The new base has degree \(2m\)
and adjoining \(E\) still has degree four. Thus the four lines remain
transitively permuted, while \(h^2\) fixes the new base and still
separates them. The local condition persists under restriction.
For \(m=1\) the example itself suffices. \(\square\)

## Evidence and scope

These are written proofs. Formula (1) specifies the dependence on the
field degree. Its numerical size makes it impractical. The statement
of the imported
endomorphism bound was compared with Sutherland's edition at d4095ece,
its bridge and theorem entry, and the [external check report](https://math.mit.edu/~drew/alpoge-anon-claude/further/index.html#AbelianVarietyEndomorphismRings).
No local replay of that Lean development, formalization of this proof,
independent review or priority claim is implied. The example uses only
the displayed elementary counts and classical facts. An independent
review should check the two uses of the fourfold discriminant, the
square identities after coefficient extension, the identification of
the endomorphism field and the signs on the two nontrivial permutation
types. No classification of all CM-square failures or assertion about
weak counterexamples is made.
