# Decomposition and inheritance in the compositum of all Zp-extensions

Let \(K\) be a number field of signature \((r_1,r_2)\), \(p\) any prime,
\(T=\widetilde K\) the compositum of all its \(\mathbb Z_p\)-extensions
and \(G=\operatorname{Gal}(T/K)\). Write \(I_v\subseteq D_v\) for inertia
and decomposition in \(G\). All ranks of groups are over \(\mathbb Z_p\).
A place is finitely decomposed if it has finitely many prolongations,
equivalently if its decomposition group is open.

**Theorem 1 (Decomposition).**
Using the logarithm theorem specified below,
\(G\simeq\mathbb Z_p^{r_2+1}\) and
\[
  (\mathrm{Dec})\qquad \operatorname{rank}D_v\ge2
                   \quad\text{for all }v\mid p
  \qquad\Longleftrightarrow\qquad r_2>0.
\]
If \(r_2>0\), then at local degree at least two even \(I_v\) has rank
at least two. At local degree one the ranks of \(I_v,D_v\) are exactly
\(1,2\). The extra direction there comes from a uniformizer.

The key is to make one embedding at \(v\) part of a complex pair.
Deleting that row from the archimedean unit matrix leaves its partner.
When \(v\) has degree one, the partner also recovers the missing
summand in the log norm of a generator of a power of \(v\).

For an algebraic extension \(B\) write \(X(B)\) for the Galois group
of its maximal abelian pro-\(p\) extension unramified at finite places,
with a fixed convention at infinity. Real places either split (ordinary
classes) or may ramify (narrow classes). The distinction matters at two.
For a free finite-rank pro-\(p\) abelian group \(U\) put
\(\Lambda(U)=\mathbb Z_p[[U]]\). Pseudo-null means finitely generated
and zero after localization at every prime of height at most one.
Generalized Greenberg (GGC) for \(K,p\) means pseudo-nullity of \(X(T)\)
over \(\Lambda(G)\).

**Theorem 2 (Inheritance).**
With the same logarithm input, assume
GGC for \(K,p\). For every finite \(K\subseteq F\subseteq T\) and every
\(\mathbb Z_p^s\)-extension \(N/F\) containing \(T\),
\(X(N)\) is pseudo-null over \(\Lambda(\operatorname{Gal}(N/F))\).
In particular GGC holds for \(F,p\). This works separately for each
real-place convention, including at two. For \(r_2>0\) the starting
condition may equivalently use \(X'(T)\), the quotient with all
places over \(p\) split completely.

The proof of inheritance needs only (Dec) when \(r_2>0\).
We also prove a two-variable criterion and capitulation below. None of
these implications supplies GGC at the starting field. The
[dyadic complex cubic argument](GREENBERG_CUBIC_PROPAGATION.md)
remains a separate proof of inheritance without transcendence input.

## The logarithm input

Use OpenAI, [*The conjectures of Leopoldt and Gross–Kuz’min*](sources/openai-leopoldt-gross-kuzmin-0a7d702ba75d.pdf),
8 December 2026, Theorem 1.1 and Corollary 2.3, pp. 1, 10–12.
Fix \(\iota:\overline{\mathbb Q}\hookrightarrow\mathbb C_p\) and
\(L(a)=\log_p\iota(a)\), normalized by \(L(p)=0\).
The external theorem used here is algebraic independence of rationally
independent logarithms of nonzero algebraic numbers. In fact rational
polynomial coefficients suffice.

Here is the full deduction of the specialization we use. If a
homomorphism \(\chi:\overline{\mathbb Q}^{\times}\to(\mathbb R,+)\)
kills \(p\), every rational polynomial identity among finitely many
\(L(a)\) holds after substituting \(\chi(a)\) throughout. Indeed
\(L(a)=0\) implies \(a^m=p^b\) for integers \(m>0,b\). Clear its
valuation first, then power the resulting local unit into the disc of
injectivity of the logarithm (Lemma 2.1). Thus \(\chi\) respects every
rational linear relation. Express the list in a rational basis chosen
from it. By Theorem 1.1 a vanishing polynomial becomes the zero
polynomial in the basis variables, so it still vanishes on substitution.
In particular a minor nonzero after substitution was nonzero originally.
This holds also for matrices with rational constant columns.

[Sutherland's verification record](https://math.mit.edu/~drew/leopoldt/)
at openai/math 0a7d702ba75d reports passing checks for the
PadicLogarithms challenge. Its displayed theorem
`algebraicIndependent_logarithms` quantifies over all primes and
nonzero algebraic entries in \(\mathbb C_p\), with linear independence
over \(\mathbb Q\) and algebraic independence over the algebraic closure
of \(\mathbb Q\) inside \(\mathbb C_p\). This covers the input above.
The report concerns the challenge statements. The specialization and
Greenberg arguments here are written deductions. No local Lean replay
or independent audit of the transcendence proof is claimed.

## Proof of Theorem 1

Let \(n=[K:\mathbb Q]\), \(r=r_1+r_2-1\), and choose fundamental units
\(\varepsilon_1,\ldots,\varepsilon_r\). Reciprocity gives
\[
 G\otimes\mathbb Q_p =
 \left(\bigoplus_{u\mid p}K_u\right)/
 \left\langle(\log_p\varepsilon_j)_{u\mid p}:1\le j\le r\right\rangle_{\mathbb Q_p}.
 \tag{1}
\]
Here and below the displayed quotient uses the local embeddings at \(u\).
Indeed local units away from \(p\) have finite pro-\(p\) quotient and
archimedean contributions are finite, so both vanish in every
\(\mathbb Z_p\)-extension. In the ray sequences with growing exponents
at \(p\), the class and sign groups are finite. Passing to pro-\(p\)
parts and inverse limits leaves the product of local units modulo the
closure of the global units up to finite groups. The logarithm
identifies sufficiently deep units with open additive lattices.
The resulting finitely generated abelian pro-\(p\) group modulo torsion
is separated by maps to \(\mathbb Z_p\), giving exactly \(G\).
Inertia is the image of the corresponding summand rationally. See
[Milne, CFT 4.03](sources/milne-cft403.pdf), I 1.1, V 1.7–8, 3.5–6,
5.2–3, for local reciprocity, the ray sequence and principal idèles.

Over \(\mathbb C_p\) index the coordinates by
\(\Sigma=\operatorname{Hom}(K,\overline{\mathbb Q})\), using \(\iota\).
The block \(S_v\) inducing \(v\) has size \(d_v=[K_v:\mathbb Q_p]\).
The unit matrix is \(A=(L(\sigma\varepsilon_j))_{\sigma,j}\).
For any \(j_\infty:\overline{\mathbb Q}\hookrightarrow\mathbb C\), use
the single substitution
\[
 \chi(a)=\log|j_\infty(a)|-(\log p)\,v_p(\iota(a)),\qquad v_p(p)=1 .
 \tag{2}
\]
This kills \(p\) and agrees with the uncentered archimedean logarithm
on every argument that is a unit at the fixed \(p\)-adic embedding.
Let \(c\) be the complex conjugation induced by \(j_\infty\).
By [Dirichlet's theorem](sources/milne-ant308.pdf), Theorems 5.1 and 5.9,
the columns after substitution span precisely
\[
 E_c=\{x\in\mathbb R^\Sigma:x_{c\sigma}=x_\sigma,\
                                   \sum_{\sigma}x_\sigma=0\}.
\]
We have duplicated each complex coordinate instead of doubling its
logarithm. Thus \(A\) has rank \(r\), giving rank \(n-r=r_2+1\)
in (1). For totally real \(K\) every \(D_v\) has rank one, since the
cyclotomic \(\mathbb Z_p\)-extension has open inertia at each \(v\mid p\)
by local cyclotomic ramification and finite base change.

Suppose \(r_2>0\), fix \(v\), and choose any \(\sigma_0\in S_v\).
Choose \(j_\infty\) so \(j_\infty\sigma_0\) is nonreal by extending
a nonreal embedding along \(\sigma_0\). Thus \(\tau=c\sigma_0\ne\sigma_0\).
The choice may vary with \(v\).

**Local degree at least two.** Pick \(\sigma_1\in S_v\setminus\{\sigma_0\}\).
The two coordinate vectors \(e_{\sigma_0},e_{\sigma_1}\) are independent
modulo \(E_c\). A combination in \(E_c\) has opposite coefficients
by the sum condition. Equality at \(\sigma_0,\tau\) forces both to
vanish whether \(\tau=\sigma_1\) or \(\tau\) is outside the chosen pair.
Thus \([A\mid e_{\sigma_0}\mid e_{\sigma_1}]\) has an order \(r+2\)
minor nonzero after (2). The specialization principle and (1) give
the assertion for \(I_v\). No condition on the archimedean partner
lying outside the local block is needed.

**Local degree one.** Now \(S_v=\{\sigma_0\}\). Take
\((\alpha)=\mathfrak p_v^h\) with \(h>0\). Modulo \(I_v\),
\(h\) times the local uniformizer class is the negative of the class
of the units \(\alpha\) at all other \(p\)-adic places, by reciprocity
on the principal idèle. Thus after quotienting by the coordinate at
\(\sigma_0\) we must test the matrix
\[
    [\,A\mid (L(\sigma\alpha))_\sigma\,]_{\sigma\ne\sigma_0}.
 \tag{3}
\]
All arguments in (3) are local units. Under (2) reinserting the
deleted row by copying row \(\tau\) gives the full archimedean matrix.
Its first \(r\) columns span \(E_c\), and its last column sums to
\(\log|N_{K/\mathbb Q}\alpha|=h\log p\ne0\).
Equivalently the functional \(x\mapsto\sum_{\sigma\ne\sigma_0}x_\sigma+x_\tau\)
annihilates the specialized units and detects the last column.
So (3) has rank \(r+1\) before as well as after substitution.
Inertia has rank one by the cyclotomic quotient, and \(D_v/I_v\) is
procyclic with positive rank by (3). This proves Theorem 1.

There is also a pure valuation perturbation. Write \(\nu=v_p\circ\iota\).
On the full list of conjugates of \(\alpha\), \(\nu\) gives
\(h e_{\sigma_0}\), and \(\nu\circ c-\nu\) gives
\(h(e_\tau-e_{\sigma_0})\). The latter kills \(p\) and all conjugate
units. Add it to the norm-centered archimedean substitution of (2.1)
in the preprint. The centered part of the last column lies in \(E_c\),
and after deletion the functional above sees \(2h\) from the perturbation.
This explains why centering by the norm alone would lose the test.
The argument includes \(r=0\), for example a split prime in an imaginary
quadratic field. Compare [Yanagisawa v2, Proposition 8.17](https://arxiv.org/pdf/2606.22324v2#page=21)
for the restricted-ramification determinant when \(p\) splits completely.
Only the designated completion has to be rational in (3).

## Where the rank condition passes

For any finite extension \(F/K\), \(TF/F\) has group open in \(G\)
by restriction. Each decomposition group maps onto an open subgroup
of the old one. Locally this follows by adjoining the finite completion
\(F_w/K_v\) to the local tower, whose intersection with \(F_w\) is
finite. Also \(TF\subseteq\widetilde F\) by taking coordinate
quotients. Decomposition groups map onto the decomposition groups of a
subextension by transitivity on prolongations, so **every** multiple
\(\mathbb Z_p\)-extension over \(F\) containing \(TF\) inherits (Dec).
For \(F\subseteq T\) the group at a prolongation of \(v\) is exactly
\(D_v\cap\operatorname{Gal}(T/F)\) in \(T/F\).

For a quotient of \(G\) by a saturated subgroup \(H\), the rank
at \(v\) is instead
\[
  \operatorname{rank}D_v-\operatorname{rank}(D_v\cap H).
 \tag{4}
\]
For example \(K=\mathbb Q(\zeta_5)\), \(p=11\) has \(G\) of rank
three and four degree-one primes (all fifth roots lift from
\(\mathbb F_{11}\)). Fix one of them. Its rank-two \(D_v\) maps
with rank one to the cyclotomic direction. Saturate its kernel there
inside \(G\), obtaining a line \(H\) still in the cyclotomic kernel.
Then \(T^H/K\) has rank two and contains the cyclotomic extension,
but its group at \(v\) has rank one. Thus one cannot erase a
hypothesis about a prescribed smaller tower by applying Theorem 1
at its base. This example concerns the rank hypothesis alone.

## Proof of Theorem 2

**Lemma 3 (Ascent).**
Let \(B/k\) be a \(\mathbb Z_p^d\)-extension,
\(d\ge2\), and \(C/k\) a multiple \(\mathbb Z_p\)-extension containing
\(B\). Assume \(X(B)\) is pseudo-null. It suffices for pseudo-nullity
of \(X(C)\) that the decomposition ranks in \(B/k\) at primes
ramifying in \(C/B\) be at least two. If \(B/k\) has (Dec), the
map \(X(B)\to X'(B)\) has pseudo-null kernel.

Put \(U=\operatorname{Gal}(B/k)\), \(R=\Lambda(U)\).
An \(R\)-module generated by finitely many elements each fixed
by a rank-two subgroup is pseudo-null. Indeed, in a suitable basis
two independent stabilizers can be taken to be powers
\(\gamma_1^{p^a},\gamma_2^{p^b}\) by elementary divisors.
Their differences from 1 cut out codimension two. The quotient ring
is finite free over the power series ring in the other \(d-2\)
variables by the finite cyclic factors. This also handles a subgroup
of nontrivial index in its saturation.

The kernel for \(X'\) is generated by decomposition groups over \(p\),
each procyclic by unramifiedness. Each is fixed pointwise by the
corresponding stabilizer in \(U\). Lifts preserving the chosen prime
act trivially on the residue Galois group, which is abelian, and
inertia is trivial. One generator per orbit suffices by compactness.
This proves the last assertion. Thus the tests with and without splitting
above \(p\) agree when the convention at infinity is held fixed.

For ascent, split the free quotient of \(\operatorname{Gal}(C/k)\)
onto \(U\) and add one direction at a time. At each step the required
rank follows by projecting back to \(B/k\). Thus take
\(H=\operatorname{Gal}(C/B)\simeq\mathbb Z_p\).
Let \(M/C\) define \(Y=X(C)\). Invariance of the conditions makes
\(M/k\) Galois. Set \(A=\operatorname{Gal}(M/B)^{\rm ab}\).
There is an exact sequence of compact \(R\)-modules
\[
       0\longrightarrow Y_H\longrightarrow A
         \longrightarrow H\longrightarrow 0.
 \tag{5}
\]
Indeed a lift of a generator splits the pro-\(p\) extension over
\(H\), so the closed commutator group is \([H,Y]\) in this splitting.
Conjugation on \(A\) is well defined through \(U\). For a kernel of
higher rank one must also account for commutators of lifts, as in
[(2) of the cubic proof](GREENBERG_CUBIC_PROPAGATION.md#inertia-and-possible-support).

In \(A\) each inertia group at a finite place injects into \(H\), because the
associated abelian subextension contains \(C\) and is unramified over
it. Its stabilizer in \(U\) therefore fixes it pointwise by commutativity
of \(\operatorname{Gal}(C/k)\). Only \(p\)-adic places can contribute.
There are finitely many orbits and the closed sum is pseudo-null by
the stabilizer argument. Quotienting by this sum gives a quotient of
\(X(B)\). Real places split in \(C/B\) since \(H\) is torsion-free,
so this reasoning respects both conventions. It follows that \(A\)
and \(Y_H\) are pseudo-null over \(R\).

Write \(\Lambda(\operatorname{Gal}(C/k))=R[[t]]\) with \(t\) the
chosen generator of \(H\) minus 1. Finite generation of \(Y/tY\)
lifts to \(Y\) by compact Nakayama. Indeed the span of finitely many
lifts is compact. A nonzero quotient by it would have a nonzero finite
stable quotient (intersect the finitely many translates of an open
subgroup, whose stabilizer is open by compactness). On this finite
quotient \(t\) cannot be surjective. If a prime of height at most one
supported \(Y\), a prime minimal over its sum with \((t)\) would have
height at most two, by principality in height one in a regular local
ring and the height theorem. Local Nakayama places that prime in the
support of \(Y/tY\), at height at most one modulo \(t\).
This contradiction proves the lemma.

**Application to \(F\).** Pseudo-nullity is preserved by restricting
from \(G\) to an open subgroup \(U\). The group algebra is finite
free over \(\Lambda(U)\), and a support prime downstairs lifts to a
support prime upstairs by integrality modulo the annihilator. Its
height upstairs is at most that downstairs by incomparability.
If \(r_2>0\), apply Theorem 1 and Lemma 3 over \(F\) with \(B=T\).
In particular \(N=\widetilde F\) is allowed, since the argument of
(1) over \(F\) gives finite free rank and \(T\subseteq\widetilde F\).
For \(r_2=0\) the tower is cyclotomic by (1). All \(F\) are totally real
because real places stay real, so applying (1) to \(F\) gives
\(\widetilde F=T\). Restriction alone suffices. This proves Theorem 2.
In particular the inheritance can be iterated, forming a new maximal
tower after each finite step.

## Two directions suffice

**Proposition 4 (Choice of two directions).**
Suppose \(B/k\) has group
\(U\simeq\mathbb Z_p^d\), \(d\ge2\), and satisfies (Dec). Fix a
\(\mathbb Z_p\)-subextension \(Z/k\) in which every place above \(p\)
has open decomposition, for example the cyclotomic direction when
available. Then \(X(B)\) is pseudo-null if and only if there is a
\(\mathbb Z_p^2\)-extension \(L/k\) in \(B\) containing \(Z\), with
\(X(L)\) pseudo-null and every prime above \(p\) finitely decomposed.
One direction is Lemma 3.

For the converse assume \(X(B)\) pseudo-null and \(d\ge3\).
Choose a splitting \(U=J\oplus W\), where \(J=\operatorname{Gal}(B/Z)\)
and \(W\simeq\mathbb Z_p\). We show that for every fixed \(m\ge0\),
\(X(B)_{p^mJ}\) is torsion over \(\Lambda(W)\). Put
\(U_n=p^mJ\oplus p^nW\) and \(E_n=B^{U_n}\). For \(M/B\) defining \(X(B)\),
the kernel of
\[
 X(B)_{U_n}\longrightarrow\operatorname{Gal}(M/E_n)^{\rm ab}
\]
is an image of \(\bigwedge^2_{\mathbb Z_p} U_n\). After killing
commutators with \(X(B)\) the extension is central, and commutators
of lifts give a continuous alternating bilinear map generating the
remaining commutator subgroup. In the abelianization inertia at each
finite place embeds into \(U_n\). At most a bounded number \(b_m\) of
places above \(p\) occur because the degree over the corresponding
layer of \(Z\) is \(p^{m(d-1)}\) and the number there is bounded.
Killing inertia leaves a finite class group quotient. Consequently
\[
    \operatorname{rank}_{\mathbb Z_p} X(B)_{U_n}
           \le {d\choose 2}+b_m d .
\]
Positive rank \(a\) over the one-variable algebra would give rank
at least \(a p^n\) here. Indeed at each character of the cyclic
quotient of order \(p^n\) the rank of a finite presentation matrix
can only drop, and the characteristic-zero group algebra splits
over \(\overline{\mathbb Q}_p\).

There are finitely many height-two primes \(P\) in the support,
since they are minimal there. For each, the closed subgroup
\(\{h\in J:h-1\in P\}\) has strictly smaller rank than \(J\).
Otherwise it contains \(p^mJ\) for some \(m\). Local Nakayama
then puts \(P\) in the support of \(X(B)_{p^mJ}\). This quotient
has dimension at most one by the torsion just proved, since the
group algebra of \(U/p^mJ\) is finite over \(\Lambda(W)\). But
\(\dim\Lambda(U)/P=d-1\ge2\).

Choose \(h\) primitive in \(J\) outside these finitely many smaller
rank subgroups. Also avoid \(J\cap D_v\) whenever \(D_v\) in \(U\)
has rank two. This intersection has rank one since \(D_v\) projects
onto an open subgroup in \(U/J\). Such a choice exists since proper
rational subspaces have measure zero and primitive vectors have
positive measure. With \(H=\mathbb Z_p h\), formula (4) preserves
(Dec) in \(B^H/k\). Every support prime of \(X(B)/(h-1)X(B)\) upstairs
has height at least three, so the module is pseudo-null over
\(\Lambda(U/H)\) (a power series variable has been removed).
Restriction gives a map from these coinvariants to \(X(B^H)\)
with cokernel a subgroup of \(H\) with trivial \(U/H\)-action.
Indeed the defining unramified extension of \(B^H\) stays unramified
after composition with \(B\), and its intersection with \(B\) accounts
for the cokernel. This cokernel is pseudo-null since \(d-1\ge2\).
Repeat down to rank two. At that rank (Dec) means exactly finite
decomposition. This proves Proposition 4.

## Capitulation, including at two

**Theorem 5 (Capitulation).**
In Proposition 4, suppose \(X(B)\) is
pseudo-null. Every \(p\)-primary class of every finite intermediate
field \(E\) capitulates at a finite level in \(B\). More precisely,
over \(E\) one can choose a rank-two tower inside \(B\) containing
\(EZ\), with finite decomposition above \(p\), in which the direct
limit of the corresponding \(p\)-class groups by extension is zero.
Use ordinary or narrow classes according to the starting hypothesis.
In particular this applies under Theorem 2 to \(N/F\) when \(r_2>0\).

By open restriction and Proposition 4 over \(E\), it suffices to
prove the rank-two assertion. Rename the rank-two tower \(L/k\),
with group \(\Gamma\), and set \(Y=X(L)=\operatorname{Gal}(M/L)\).
Let \(P=Y[p^\infty]\) and \(V=Y/P\). The module \(P\) has bounded
exponent by Noetherianity. The module \(V\) is a finite free
\(\mathbb Z_p\)-module. Indeed its support has dimension at most one
by pseudo-nullity. Multiplication by \(p\) is injective, so \(p\)
avoids its minimal primes and \(V/pV\) has finite length. Compact
Nakayama over \(\mathbb Z_p\) gives the assertion.

Write \(\Gamma_m=p^m\Gamma,\ k_m=L^{\Gamma_m}\),
\(G_m=\operatorname{Gal}(M/k_m)\). Let \(C_m\) be the chosen
\(p\)-class group of \(k_m\). It equals the quotient of \(G_m^{\rm ab}\)
by inertia at finite places. The corresponding class field over \(k_m\) lies
in \(M\) after composition with \(L\), and in the split-real convention
real places already split throughout \(M/k_m\). Extension
\(C_m\to C_{m+a}\) is induced by group transfer. See
[Milne, CFT 4.03](sources/milne-cft403.pdf), V 1.8, 3.5–6, 3.9 and
3.18 with the transfer diagram on pp. 162–163. Explicitly, on a prime
away from \(p\) the coset cycles of Frobenius give the Frobenius
elements at the primes above it, one per cycle, exactly the extended
ideal. Such primes generate both class groups by approximation.
Transfer descends because for an inertia element the same cycles
give conjugates of powers in deeper inertia. All these calculations
can be made in finite quotients.

**A commuting section.** Choose a prime above \(p\). Its decomposition
in \(\Gamma\) is open and its inertia has rank at least one, since
the residue quotient is procyclic. In \(\operatorname{Gal}(M/k)\)
the local decomposition surjects onto this decomposition group and its
inertia maps isomorphically to the inertia downstairs by unramifiedness
over \(L\). The local lifts centralize that inertia by injectivity
and commutativity downstairs.
Choose an inertia element and another local element with independent
images. They commute, so they split the projection over an open subgroup
of \(\Gamma\). The closed subgroup they generate is a quotient of \(\mathbb Z_p^2\)
mapping onto a rank-two group, so maps isomorphically to its image.
Taking \(m\) sufficiently large gives
\(G_m=Y\rtimes\Gamma_m\). Enlarge \(m\) so the action on \(V\) is
trivial modulo \(p^2\). We may begin above any prescribed finite layer.

**An exponent bound after removing \(P\).** Fix \(m\) as above, put
\(q=p^a\), and use the same section at \(m+a\).
The quotient \(\overline C_m=C_m/\operatorname{im}P\) is the
quotient of the additive lattice \(V\oplus\Gamma_m\) by the closed
span of
\[
 ((g-1)V,0)\quad(g\in\Gamma_m)
 \quad\text{and}\quad (x,g)\quad\text{from inertia at finite places in }G_m/P .
 \tag{6}
\]
Indeed the first relations abelianize the semidirect product, after
which one kills inertia. In (6) inertia means images of inertia in
\(G_m\). The span contains \(p^b(V\oplus\Gamma_m)\) for some \(b\)
by finiteness of \(\overline C_m\).

For the action of \(g\) on \(V\) put \(S_q(g)=1+g+\cdots+g^{q-1}\).
We have
\[
 S_q(g)=qU_g,\qquad
 U_g=\sum_{i=1}^{q}\frac1i {q-1\choose i-1}(g-1)^{i-1}.
\]
Here \(U_g\) is an integral automorphism congruent to 1 modulo \(p\),
and \(p(U_g-1)V\subseteq(g-1)V\). For \(i\ge2\) use
\(v_p(i)\le i-1\) and \(g-1\in p^2\operatorname{End}(V)\),
also after factoring one \(g-1\) out of \(p(U_g-1)\).
Thus the deeper commutator relations contain
\((g^q-1)V=q(g-1)V\). The \(q\)-th power of any inertia lift
remains in inertia at the deeper level and gives
\((qU_g x,qg)\), writing the group coordinate additively.
Multiplication by \(p\) and the deeper commutator relations therefore
give \(pq(x,g)\). Hence (6) at the deeper level contains \(pq\)
times (6) at the starting level. In particular
\[
          p^{b+1}q\,\overline C_{m+a}=0 .
 \tag{7}
\]
On \(V\), transfer is the product \(S_q(g_1)S_q(g_2)\) for a basis
of \(\Gamma_m\), hence divisible by \(q^2\). On the commuting section
it is multiplication by \(q^2\) in \(\Gamma_m\), hence by \(q\)
in the rescaled coordinates of \(q\Gamma_m\). To see directly that
the latter image dies as well, use the inclusion just proved in the
starting lattice. The deeper relations contain
\(p^{b+1}q(V\oplus\Gamma_m)\), so for \(a\ge b+1\) both images vanish
in \(\overline C_{m+a}\). Consequently all classes have moved into
the image of \(P\).

**The bounded-exponent part.** At any new starting level \(m\),
\(P/pP\) is torsion over \(\mathbb F_p[[\Gamma_m]]\) by its support
dimension at most one. Choose a basis \(g_1,g_2\) with
\(P/(p,g_1-1)P\) finite. Indeed a nonzero annihilator has finitely
many prime factors, while the primes \((g_1-1)\) from primitive
directions are infinitely many distinct ideals as the lines vary
(the group injects in the units of its completed group algebra
after quotient by the line). Avoiding those factors gives a
zero-dimensional quotient. Put \(A=g_1-1,\ B_0=g_2-1\).
In characteristic \(p\) the transfer operator on \(P/pP\) is
\(A^{q-1}B_0^{q-1}\). For \(q\) sufficiently large \(B_0^{q-1}\)
kills \(P/(p,A)P\) by finite length. Thus transfer takes \(P\)
into \(pP+(g_1^q-1)P\), and the second term dies in the deeper
abelianization. Repeating at new levels increases the power of \(p\)
each time, until \(P\) is killed. This proves Theorem 5.

For a totally real starting field in Theorem 2 the one-variable
conclusion about capitulation also follows directly. Pseudo-nullity
there means \(Y\) is finite. Deep enough, inertia at a chosen place
surjects onto the open cyclotomic subgroup, so every class has a
representative in \(Y\). The action on \(Y\) eventually becomes trivial
and transfer then multiplies by arbitrarily high powers of \(p\).

## A finite extension outside the tower

**Proposition 6 (Finite shifts).**
Let \(B/k\) have group
\(U\simeq\mathbb Z_p^d\), \(d\ge2\), and satisfy (Dec). Suppose
\[
    X(B)/pX(B)\ \text{is pseudo-null over }\mathbb F_p[[U]].
 \tag{8}
\]
Let \(k'/k\) be a finite Galois \(p\)-extension unramified at finite
places outside \(p\). For the split-real convention assume also that
real places stay real. Then (8) holds over \(Bk'/k'\), and GGC holds
for \(k'\). One may first replace \(k\) by any finite layer in \(B\).

Open restriction preserves (8). Replacing \(k\) by \(B\cap k'\)
makes \(B\) and \(k'\) linearly disjoint over the new base, with
direct product as compositum group. Reduce along a chain to a cyclic
step \(P_0=\operatorname{Gal}(Bk'/B)\) of order \(p\). For \(Y=X(Bk')\)
and \(M/Bk'\) defining it we obtain the following sequence with
\(U\) acting by the direct product and conjugation through lifts.
\[
    0\longrightarrow Y_{P_0}\longrightarrow
     A=\operatorname{Gal}(M/B)^{\rm ab}\longrightarrow P_0\longrightarrow0 .
\]
Even though a lift of a generator need not have order \(p\), after
killing commutators with \(Y\) a group cyclic modulo its center is
abelian. As in Lemma 3 the inertia sum in \(A\) is generated over
\(\Lambda(U)\) by finitely many elements, here killed by \(p\)
and fixed by subgroups of rank at least two. Thus it is pseudo-null
over \(\mathbb F_p[[U]]\), and the quotient is an image of \(X(B)\).
It follows that \(A/pA\) is pseudo-null over \(\mathbb F_p[[U]]\).
The kernel of \(Y_{P_0}/p\to A/pA\) is an image of \(P_0[p]\),
also pseudo-null since \(d\ge2\). Hence \((Y/pY)_{P_0}\) is
pseudo-null. The augmentation ideal of \(\mathbb F_p[P_0]\) is
nilpotent, and the graded pieces of its filtration are quotients
of these coinvariants. This proves (8) upstairs.

Condition (8) implies pseudo-nullity over \(\Lambda(U)\) by compact
Nakayama and the height argument of Lemma 3 with \(p\) in place of
\(t\). Apply Lemma 3 to \(Bk'\subseteq\widetilde{k'}\) using the
finite-base-change observation. This proves Proposition 6.

Condition (8) follows from codimension at least three over
\(\Lambda(U)\). It also follows if a rank-two subtower \(L/k\)
has \(X(L)/p\) finite and only finitely many primes ramify in \(B/L\).
Indeed \(X(B)_{\operatorname{Gal}(B/L)}/p\) is then finite by the
commutator argument of Proposition 4. The inertia groups embed in
\(\operatorname{Gal}(B/L)\) in the abelianization and the quotient
comes from \(X(L)\). Killing \(d-2\) variables in \(X(B)/p\) thus
gives finite length. Compact Nakayama gives finite generation, and
the dimension is at most \(d-2\) by the height
theorem. In contrast, bare pseudo-nullity does not imply (8) by
commutative algebra, as \(\Lambda(U)/(p,\gamma_1-1)\) for a basis
element illustrates. No such extra assumption enters Theorem 2.

## Consequences for existing criteria

The substitution rule is uniform. In any implication with a rank
hypothesis on \(\widetilde K/K\), impose \(r_2(K)>0\) instead. The same
works on the base changes and overfields described before (4).
For a proposed *quotient* use (4), or choose a suitable quotient by
Proposition 4 when its hypotheses hold. The following comparisons
identify the role of the condition in specific statements. They are
not proof inputs for Theorems 1, 2 or 5.

* **Lannuzel and Nguyen Quang Do.**
  [Théorème 3.2 and Remarque 3.3](https://slideheaven.com/conjectures-de-greenberg-et-extensionspro-p-libres-dun-corps-de-nombres.html)
  give cases including a Galois imaginary subfield and explicitly
  propose the extension to \(r_2>0\). Theorem 1 gives that assertion.
  It supplies the local hypothesis of Proposition 3.4, and of
  Proposition 3.6 at the full tower. Proposition 3.6 also treats
  smaller cyclotomic-containing towers, where (4) matters.
  For Théorème 4.4 both the decomposition condition and Leopoldt at
  every finite layer now follow from Theorem 1 and (1) applied at
  those layers. The paper's convention \(\mu_4\subset k\) at two
  remains in that comparison.
* **Minardi and Bandini.** Minardi's Proposition 4.B as stated in
  [Kleine, Lemma 2.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91699)
  needs rank two downstairs at primes ramifying in a one-direction
  step. [Bandini, Theorem 3.6](https://doi.org/10.1016/j.jnt.2006.04.004)
  uses all \(p\)-adic primes in a chosen **smaller** rank-\(d\) tower
  with \(2\le d<n\). Lemma 3 proves the lift including at two.
  In [the author's text](https://www.researchgate.net/publication/243003472_Greenberg%27s_conjecture_and_capitulation_in_Z_p_d_-extensions),
  Corollary 3.7 uses \(k\widetilde F/k\) for \(F\) imaginary quadratic.
  The same test works for *any* finite \(k/F\) with \(r_2(F)>0\)
  if \(X(k\widetilde F)\) is pseudo-null over that tower. The latter
  condition follows from GGC for \(F\) when \(k\subseteq\widetilde F\).
  Bandini's Theorem 2.5 itself assumes cyclotomic containment and
  pseudo-nullity, with \(p\) odd. It has no separate (Dec) to drop.
  Theorem 5 gives the direct-limit conclusion in the towers here by
  a different argument valid also at two.
* **Marshall.** [Theorem 6](https://www.impan.pl/shop/en/publication/transaction/download/product/83108)
  gives going up inside the full tower for \(p>5\), with \(\mu_p\)
  in the base, one prime above \(p\) remaining nonsplit, a bound of one
  on the indicated \(H^2\)-dimension over the layer, and Leopoldt there.
  Theorem 2 gives the same inheritance conclusion without these
  restrictions.
* **Kleine.** [Theorem 2.8 and Remark 2.9](https://www.impan.pl/shop/en/publication/transaction/download/product/91699)
  use a rank-two tower with only finitely many primes ramifying further.
  Proposition 4 permits **all** primes above \(p\) to be finitely
  decomposed while retaining the cyclotomic direction. For Theorem 4.1
  and Remark 4.2 the full-tower rank condition follows from Theorem 1.
  Finite decomposition in a higher rank tower is stronger than rank
  two. In particular Lemma 3.5 and Remark 3.6(2) discuss finite
  decomposition of ramifying primes. Proposition 6 proves the shift
  under (8) directly with rank two, retaining the indicated condition
  at real places. The stabilizer calculation also applies to the
  prime-generated module in [Kleine, Remark 4.9](https://www.numdam.org/item/JTNB_2022__34_2_583_0.pdf).
* **Kataoka.** [Assumption 4.9, Proposition 4.11 and Corollaries 5.10–12](https://arxiv.org/pdf/1602.07916)
  distinguish the full tower from generic subextensions. For \(r_2>0\)
  Assumption 4.9 is automatic. In Corollary 5.11 GGC alone on side (i)
  is therefore equivalent to simultaneous finite decomposition and
  pseudo-nullity on one rank-two extension, or on *weakly almost all*
  in the author's sense. In Corollary 5.12 take the full tower as
  \(K^{(d)}\) to discharge its rank condition. A prescribed smaller
  \(K^{(d)}\) still needs checking.
* **Nguyen Quang Do.** In [§1, Lemma 1.2 and Theorem 1.4](https://arxiv.org/pdf/2505.07529)
  condition (D) on the full tower is automatic for \(r_2>0\).
  The condition called (Dec) there concerns a chosen subtower.
  Lemma 3 gives its propagation conclusion from **any** rank-two
  extension with finite decomposition and pseudo-null \(X'\),
  without normality over \(\mathbb Q\). Indeed \(X\) is then pseudo-null
  on this extension and ascends. This does not produce the initial
  pseudo-nullity.
* **Assim and Boughadi.** In [the published introduction](https://www.sciencedirect.com/science/article/pii/S0022314X22001287)
  and [v4, §§4–5](https://arxiv.org/pdf/2007.10936), (Dec) is on the
  full tower. Take \(p\) odd and \(r_2>0\). This removes the rank test
  from the twisted comparison in Proposition 4.1 and the local
  pseudo-nullity in Lemma 4.2. With \(e=[K(\mu_p):K]\), retain
  \(i\not\equiv0\bmod e\) in Theorems 4.4 and 4.6. In 4.6 retain
  torsion-freeness of the twisted \(S\)-ramified module on the
  proposed multiple extension and a contained \(\mathbb Z_p\)-extension
  satisfying the stated weak Leopoldt condition for twist \(i\).
  This gives their twisted pseudo-nullity conclusion. Corollary 4.7
  uses the \(i\equiv1\bmod e\) specialization with its own hypotheses.
  Theorem 5.3 retains the regularity, twist and field conditions.
  Theorem 3.7 is already an ascent statement about torsion-freeness.
  None of this extends their cohomological theorems to \(p=2\).

The comparisons use the stated versions. They give no priority claim
or exhaustive bibliography. In particular the 2000 paper was consulted
through a text transcription, and Minardi through the displayed
restatement. The arguments above supply the relevant lifting steps
directly.

## Review scope

Internal written proofs. Independent review should check the single
homomorphism in (2), deletion and restoration in (3), the choice
of a primitive direction including finite-order characters, the
integral transfer estimate (6)–(7) and the residual support in (8).
The starting GGC assumption remains an arithmetic input for each
application of inheritance.
