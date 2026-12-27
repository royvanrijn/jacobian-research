# Generalized Greenberg throughout a complex cubic tower

Let \(L\) have signature \((1,1)\) and degree three. Put \(T=\widetilde L\),
the compositum of its \(\mathbb Z_2\)-extensions. For any algebraic extension
\(D/L\) let \(X(D)\) denote the Galois group of the maximal
abelian pro-2 extension unramified at finite places and split at real
places. Write \(X^+(D)\) when real ramification is allowed. Fix either
convention throughout the argument. Write
\(\Lambda(G)=\mathbb Z_2[[G]]\). Pseudo-null means finitely generated
with zero localization at every prime of height at most one.

**Theorem 1 (Propagation).**
If \(X(T)\) is pseudo-null over \(\Lambda(\operatorname{Gal}(T/L))\),
then for **every** finite \(L\subseteq F\subseteq T\),
\(X(\widetilde F)\) is pseudo-null over
\(\Lambda(\operatorname{Gal}(\widetilde F/F))\).
In fact the conclusion holds with \(\widetilde F\) replaced by any
\(\mathbb Z_2^r\)-extension \(N/F\) containing \(T\), using its own
Iwasawa algebra. The same implication holds for \(X^+\).

The [complex cubic manuscript](../../unpublished/greenberg-complex-cubics/main.tex),
Theorem 2, supplies both hypotheses from strict vanishing, meaning
that dyadic primes generate the narrow class group modulo squares
in every cyclotomic layer of \(L\). The manuscript's
Theorem 1 thus gives a lower proportion of at least \(1/2\) of cubic
bases with the simultaneous conclusion in every prescribed dyadic
type, also when the odd part of the discriminant must be squarefree.
There is no need to test strict vanishing again over \(F\).

[Bandini, Theorem 3.6](https://doi.org/10.1016/j.jnt.2006.04.004)
uses pseudo-nullity in a smaller extension and decomposition rank at
least two above \(p\). The [author's text](https://www.researchgate.net/publication/243003472_Greenberg%27s_conjecture_and_capitulation_in_Z_p_d_-extensions)
takes \(p\) odd. Here a rank-one decomposition group would put the
possible obstruction on one specific height-one prime of a two-variable
Iwasawa algebra. We exclude that prime by bounding ranks in finite
extensions where the other dyadic places split only finitely.
This adapts the restricted ramification argument in
[Yanagisawa v2, §8.1, Theorem 8.7 and Proposition 8.10](https://arxiv.org/pdf/2606.22324v2#page=17).
We give the dyadic proof below. The separate [decomposition calculation](#the-decomposition-rank)
uses a transcendence hypothesis only for the rank assertion.

## One rational dyadic place

**Lemma 2 (Restricted ramification).**
Suppose \(v\mid2\) and \(L_v=\mathbb Q_2\). For any finite abelian
2-extension \(B/L\) inside \(T\), the maximal abelian pro-2 extension
of \(B\) unramified at all finite places away from the places above
\(v\) is finite, even allowing real ramification.

This is the case of the finiteness statement attributed to Maire,
Theorem 25, in [Yanagisawa, Lemma 8.2](https://arxiv.org/pdf/2606.22324v2#page=16)
that we need. Here it has an elementary proof.

Put \(P=\operatorname{Gal}(B/L)\). By the ray class sequences it suffices
to show that the logarithms of global units span
\[
 V_v(B)=\prod_{w\mid v}B_w \qquad\text{over }\mathbb Q_2 .
\]
Indeed, taking the 2-parts for increasing moduli supported over \(v\)
and at infinity leaves local units modulo the closure of the global
units, up to finite class and sign groups. The logarithm is an
isomorphism on sufficiently deep principal units and has finite
kernel on units. Full span therefore gives finite index. See
[Milne, CFT 4.03](sources/milne-cft403.pdf), V, Theorems 1.7 and 3.5–3.6.

The target has dimension \(|P|\) since \(v\) has local degree one.
The logarithm map into the product is \(P\)-equivariant, and the image
of any nontorsion unit is nonzero. We exhibit enough independent
subspaces in the span.

* A nontorsion unit of \(L\) supplies the trivial character.
* For every subgroup \(J\) with \(P/J\) cyclic of order \(2^a>1\),
  let \(C=B^J\) and let \(C_0\) be the index-two subfield of \(C\)
  over \(L\), fixed by the unique involution in \(P/J\).
  The unit rank of \(C\) exceeds that of \(C_0\). Indeed, real places
  stay real in \(T\) since its Galois group is torsion-free, so the
  rank in a degree-\(d\) layer over \(L\) is \(2d-1\) by
  [Dirichlet's theorem](sources/milne-ant308.pdf), Theorem 5.1.
  Choose a nontorsion unit of \(C\) of norm one to \(C_0\).
  The involution negates its logarithm. A generator of \(P/J\) on
  the cyclic span of this vector therefore has minimal polynomial
  \(Z^{2^{a-1}}+1\), irreducible over \(\mathbb Q_2\) by Eisenstein
  after translation by one. The span has dimension \(\varphi(2^a)\).

Over \(\overline{\mathbb Q}_2\) the last span consists of the characters
with kernel exactly \(J\), each once. Distinct kernels give a direct
sum, since commuting operators of finite order in characteristic zero
diagonalize simultaneously. These are all the characters of \(P\),
so the dimensions sum to \(|P|\). This proves the lemma even if the
places over \(v\) ramify or split in \(B/L\).

## Inertia and possible support

Write \(G=\operatorname{Gal}(T/L)\). Reciprocity gives
\[
 G\otimes\mathbb Q_2 \simeq
 \left(\bigoplus_{u\mid2}L_u\right)/
 \mathbb Q_2(\log_u\varepsilon)_{u\mid2},
 \tag{1}
\]
where \(\varepsilon\) is a fundamental unit. Indeed, apply the ray class
argument above to all dyadic places and remove torsion. Maps to
\(\mathbb Z_2\) separate the resulting free quotient. Every such extension
is unramified at odd primes since the pro-2 quotient of the local units
there is finite. Under (1) inertia \(I_u\) comes from the summand \(L_u\)
by [local and global reciprocity](sources/milne-cft403.pdf), I, Theorem 1.1
and V, Proposition 5.2 and Theorem 5.3. All entries of the unit vector
are nonzero. Thus \(G\simeq\mathbb Z_2^2\), and the possibilities are

| Local degrees | Inertia ranks | Reason |
|---|---|---|
| \(3\) | \(2\) | The sole summand surjects. |
| \(1,2\) | \(1,2\) | Each summand injects rationally. |
| \(1,1,1\) | \(1,1,1\) | Any two summands span the quotient. |

In particular, for a degree-one \(v\), every other dyadic inertia
projects to a nonzero space modulo the line of \(I_v\). Also \(I_v\)
is a direct summand of \(G\). It maps onto the cyclotomic
\(\mathbb Z_2\)-quotient by total ramification over \(\mathbb Q_2\),
and this surjection has zero kernel since \(I_v\) has rank one.
Consequently if the decomposition group \(D_v\) has rank one,
then \(D_v=I_v\).

Fix \(F\) as in Theorem 1. The open subgroup \(U=\operatorname{Gal}(T/F)\)
is free of rank two, so \(T\subseteq\widetilde F\) by taking its two
coordinate quotients. The same ray class argument gives finite rank
for \(\operatorname{Gal}(\widetilde F/F)\) without Leopoldt's conjecture
over \(F\). Fix \(N\) as in the theorem and put
\[
 W=\operatorname{Gal}(N/F),\quad H=\operatorname{Gal}(N/T),\quad
 R=\Lambda(U),\quad Y=X(N).
\]
Thus \(W/H=U\). Write \(M/N\) for the extension defining \(Y\).
It is Galois over \(F\) by invariance of the ramification conditions.
The hypothesis on \(X(T)\) persists over \(R\). Indeed \(\Lambda(G)\)
is finite free over \(R\) by coset representatives. A support prime
over \(R\) lifts to one over \(\Lambda(G)\) by integrality applied
modulo the annihilator, and the height upstairs is at most the height
downstairs by incomparability.

For \(F\subseteq B\subseteq T\), including \(B=T\), set
\[
 W_B=\operatorname{Gal}(N/B),\qquad A_B=\operatorname{Gal}(M/B)^{\rm ab}.
\]
We take closed generated subgroups, closed commutator subgroups
and continuous coinvariants throughout.
There is an exact sequence
\[
 \bigwedge\nolimits^2_{\mathbb Z_2} W_B
   \longrightarrow Y_{W_B}\longrightarrow A_B
   \longrightarrow W_B\longrightarrow0 .
 \tag{2}
\]
In fact, quotienting by the commutators with \(Y\) gives a central
extension of \(W_B\) by the coinvariants \(Y_{W_B}\). Commutators of
lifts now give a continuous alternating bilinear map, independent of
the lifts. Its image generates the remaining commutator subgroup,
which proves (2). The exterior square matters when more than one
direction is removed at once.

In \(A_B\) the inertia at each finite place embeds in \(W_B\).
Indeed the abelian subextension contains \(N\) and is unramified
over it. Thus each inertia group has \(\mathbb Z_2\)-rank at most
\(r\). Only dyadic places can contribute at finite primes.
For \(B=T\), quotienting \(A_T\) by all dyadic inertia gives a quotient
of \(X(T)\) for the chosen convention. For the split-real convention,
real places split in \(N/T\) and then in \(M/N\).

The inertia submodule of \(A_T\) is finitely generated over \(R\).
Here \(U\) acts by conjugation through lifts to \(\operatorname{Gal}(M/F)\).
The action is well defined after abelianization and the maps from
\(Y_H\) and to \(H\) in (2) are equivariant. There are only finitely many \(U\)-orbits of dyadic places, and
generators of the individual inertia groups at representatives
suffice by conjugation and compactness. Each such group over \(v\)
is fixed pointwise by \(D_v\cap U\), since its embedding in \(H\)
respects the action and \(W\) is abelian. If \(D_v\) has rank two,
its orbit is finite and the contribution is finitely generated over
\(\mathbb Z_2\), hence pseudo-null over \(R\). Indeed the image of
\(R\) on a finitely generated \(\mathbb Z_2\)-module is finite as
a \(\mathbb Z_2\)-module and has dimension at most one, whereas
\(R\) is a regular local power series ring of dimension three.

Thus \(A_T\) is finitely generated over \(R\). In (2) with \(B=T\),
the image of \(Y_H\to A_T\) is finitely generated since \(R\) is
Noetherian. Its kernel is finitely generated over \(\mathbb Z_2\).
So \(Y_H\) is finitely generated over \(R\), and each of its support
primes of height at most one must contain \(\delta-1\) for some degree-one \(v\) with
\(D_v=I_v\), where \(\delta\) generates \(I_v\cap U\).
This intersection is saturated in \(U\) since \(G/I_v\) is torsion-free.
Extend \(\delta\) to a basis \(\delta,\tau\) of \(U\).
Since \(R/(\delta-1)\simeq\mathbb Z_2[[\tau-1]]\), the only
candidate from this place is \((\delta-1)\) itself.

## Excluding the remaining primes

Fix one such \(v\). Consider the finite layers
\[
 U_n=\langle\delta,\tau^{2^n}\rangle,\qquad
 B_n=T^{U_n},\qquad [B_n:F]=2^n.
\]
Every \(B_n/L\) is abelian of 2-power degree. The number of primes in
\(B_n\) over all dyadic \(u\ne v\) is bounded by the fixed integer
\[
 c=\sum_{u\ne v,\ u\mid 2}[G:\langle I_u,\delta\rangle].
\]
Indeed the actual counts are \([G:D_u U_n]\), and the indices in the
bound are finite by (1).

In \(A_{B_n}\) quotient by the inertia groups at these primes.
The quotient is finite by Lemma 2. Each of the at most \(c\) groups has rank at most
\(r\), even above a quadratic completion where the relative inertia
can be nontrivial. Since \(W_{B_n}\) is open in \(W\), (2) gives
\[
 \operatorname{rank}_{\mathbb Z_2}(Y_H)_{U_n}
 =\operatorname{rank}_{\mathbb Z_2}Y_{W_{B_n}}
 \le rc+\binom r2 .
 \tag{3}
\]
Only a uniform rank bound is needed. The orders of the finite
quotients need not be bounded.

If \((Y_H)_{(\delta-1)}\ne0\), local Nakayama gives positive rank
\(b\) for \(Z=Y_H/(\delta-1)Y_H\) over
\(S=R/(\delta-1)=\mathbb Z_2[[\tau-1]]\).
But then
\[
 \operatorname{rank}_{\mathbb Z_2}(Y_H)_{U_n}
 =\operatorname{rank}_{\mathbb Z_2}\bigl(Z/(\tau^{2^n}-1)Z\bigr)
 \ \ge\ b\,2^n .
\]
Indeed, specialize a finite presentation over \(S\) at each
\(2^n\)-th root of unity for \(\tau\). All minors larger than the
generic matrix rank vanish before specialization, so each cokernel
has dimension at least \(b\). After scalar extension to
\(\overline{\mathbb Q}_2\), the group ring of the cyclic quotient of
order \(2^n\) is the product of these \(2^n\) factors. This contradicts
(3). Hence \(Y_H\) is pseudo-null over \(R\).

Finally \(W\to U\) splits as a map of free \(\mathbb Z_2\)-modules.
Write \(\Lambda(W)=R[[t_1,\ldots,t_s]]\) with \(s=r-2\) and
\(J=(t_1,\ldots,t_s)\) the augmentation ideal for \(H\).
Finite generation of \(Y/JY\) implies finite generation of the compact
module \(Y\). The span of finitely many lifts is closed by compactness.
A nonzero quotient by that span would have a nonzero finite stable
quotient, by intersecting the finitely many translates of an open
subgroup. Its stabilizer is open by compactness and continuity.
On such a quotient \(J\) cannot act surjectively by Nakayama.

If a prime of height at most one supported \(Y\), a prime minimal
over its sum with \(J\) would have height at most \(s+1\) by the
height theorem, since height-one primes of this regular local ring
are principal. Local Nakayama puts that prime in the support of
\(Y/JY\). Modulo \(J\) its height is at most one, as the variables
give a chain of length \(s\) up to \(J\). This contradicts
pseudo-nullity over \(R\) and proves Theorem 1.

## Degrees and a starting field

**Corollary 3 (Distinct fields).**
For each complex cubic base \(L\) satisfying strict vanishing and
\(n\ge0\), exactly \(2^{n+1}-1\)
fields of degree \(3\cdot2^n\) over \(\mathbb Q\) occur between
\(L\) and \(T\). They have signature \((2^n,2^n)\) and are pairwise
nonisomorphic. Nonisomorphic cubic bases give disjoint sets of
isomorphism classes. In particular, for each fixed \(n\) the
manuscript gives \(\gg_n X^{1/2^n}\) fields of this degree and
absolute discriminant at most \(X\) satisfying both conventions.

To count subgroups of index \(2^n\) in \(\mathbb Z_2^2\), take the
intersection with the first axis to have index \(2^a\) there and
the projection to the second axis to have index \(2^{n-a}\).
A lift of \(2^{n-a}\) has \(2^a\) possible first coordinates modulo
the intersection. Sum over \(0\le a\le n\). Real places stay real,
giving the indicated signature.

Each such \(F\) has a unique cubic subfield. If \(\beta\) generated
a second one, its degree over \(L\) would be at most three, greater
than one and a divisor of \(2^n\). Hence its irreducible cubic over
\(\mathbb Q\) would factor over \(L\) into a quadratic and a linear
factor. The linear root generates \(L\), so the cubic has only one
real root. Yet it splits in \(F\), which has a real embedding.
Thus an isomorphism between layers must
identify their cubic bases. For the same base it fixes \(L\)
pointwise because \(L\) has trivial automorphism group, and each
layer is normal over \(L\).

For the discriminant estimate use just \(F=L\mathbb Q_n\), where
\(\mathbb Q_n\) is the degree \(2^n\) real cyclotomic layer.
Coprime degrees give a product basis, and the discriminant of the
order from the two integral bases is
\(|\operatorname{Disc}L|^{2^n}|\operatorname{Disc}\mathbb Q_n|^3\)
in absolute value by the tensor product of trace matrices. This
bounds the field discriminant from above. Apply the linear lower
count of successful bases in the manuscript, Theorem 1. The
proportion \(1/2\) refers to cubic bases. This lower count makes
no density assertion among all fields of degree \(3\cdot2^n\).

**Example (Discriminant \(-23\)).**
Take \(L=\mathbb Q(\theta)\) with \(\theta^3=\theta+1\).
The polynomial is irreducible modulo two and its discriminant
\(-23\) is squarefree. Hence two is inert. The class number is one
by the [Minkowski bound](sources/milne-ant308.pdf), Theorem 4.3
and Example 4.7, since \(6(4/\pi)\sqrt{23}/27<2\).

In the manuscript's Proposition 3, a member of \(W(L)\) must be a
square at the unique dyadic place. Indeed the only other allowed
class is \(2\), whose local norm has odd valuation. Thus all finite
valuations are even, and class number one leaves a unit modulo
squares. The norm-one condition leaves only one possible nontrivial
unit class, since the rank is one and \(-1\) has negative norm.
The norm-one unit \(\theta\) represents this class. In fact
\[
 \theta^7=1+2\theta+2\theta^2\not\equiv1\pmod4.
\]
A square unit would have seventh power congruent to one modulo four,
since the residue field is \(\mathbb F_8\) and
\((1+2z)^2\equiv1\bmod4\). Thus \(\theta\) fails the local test and
\(W(L)=1\). This gives, for example, three sextic fields and seven
degree-twelve fields, and includes the explicit sequence
\(\mathbb Q(\theta,\zeta_{2^{n+2}}+\zeta_{2^{n+2}}^{-1})\).

## The decomposition rank

**Proposition 4 (Separate logarithmic criterion).**
At local degree two or three the dyadic decomposition rank in
\(T/L\) is two by (1). At local degree one it is two exactly when
the determinant below is nonzero. Assuming the 2-adic four
exponentials statement, the rank is two everywhere for every complex
cubic \(L\), independently of strict vanishing.

For \(L_v=\mathbb Q_2\), choose \(h>0\) and
\((\alpha)=\mathfrak p_v^h\). Modulo \(I_v\) the decomposition
group is generated topologically by the image of a uniformizer.
The product formula for reciprocity, applied to \(\alpha\), identifies
\(h\) times this image, up to sign, with the local unit vector of
\(\alpha\) away from \(v\) in (1). Odd units and the archimedean
components contribute trivially. Taking the two embeddings
\(\sigma_1,\sigma_2:L\to\overline{\mathbb Q}_2\) other than the one
at \(v\), the test is
\[
 \det\begin{pmatrix}
 e_1 & a_1\\ e_2 & a_2
 \end{pmatrix}\ne0,\qquad
 e_i=\log_2\sigma_i(\varepsilon),\quad
 a_i=\log_2\sigma_i(\alpha).
\]
This also treats a quadratic factor, since its two embeddings give
the two coordinates after scalar extension. Compare
[Yanagisawa, Proposition 8.17](https://arxiv.org/pdf/2606.22324v2#page=21)
for a determinant with separate split places.

The pair \(e_1,e_2\) is rationally independent. A rational relation
would give a multiplicative relation up to torsion between two
conjugates of the unit. The normal closure has group \(S_3\).
Apply a transposition fixing one of the conjugates and exchanging
the other with the third. A nonzero exponent on the exchanged
conjugate forces a positive power of two conjugates to coincide.
This is impossible since every positive power of \(\varepsilon\)
generates \(L\), a prime-degree field with only torsion rational
units. The pair \(e_1,a_1\) is also rationally independent. Both
arguments are local units, so a relation again gives a root of
unity. Taking the valuation at \(\mathfrak p_v\) back in \(L\)
forces the exponent on \(\alpha\) to vanish.

Suppose the determinant vanishes. Then \(a_i=t e_i\) with \(t\notin\mathbb Q\).
Choose a common positive integer \(m\) making all four local units
raised to \(m\) lie in \(1+4\mathcal O\) in a common finite dyadic
field. Such an \(m\) exists by finiteness of the units modulo four.
The pairs \((me_1,me_2)\) and \((1,t)\) are each rationally
independent. Their products \(me_i,ma_i\) have 2-adic absolute value
at most \(1/4<1/2\), and their exponentials are the algebraic
numbers \(\sigma_i(\varepsilon)^m,\sigma_i(\alpha)^m\). This contradicts
the stated four exponentials hypothesis.

The input for this last implication is OpenAI, [*The conjectures of
Leopoldt and Gross–Kuz’min*, Corollary 1.3 and §12.1](sources/openai-leopoldt-gross-kuzmin-0a7d702ba75d.pdf),
dated 8 December 2026. Its deduction there uses Theorem 1.1.
[Sutherland's report](https://math.mit.edu/~drew/leopoldt/) gives
the checked statement of `fourExponentials` in the PadicLogarithms
challenge at openai/math commit 0a7d702ba75d. Its strict convergence
bound at \(p=2\) is the one used above. The rank
conclusion at degree one uses that specific result.
The propagation theorem, count and example are independent of it.

For all number fields with a complex place and all primes,
[the general decomposition theorem](GREENBERG_DECOMPOSITION.md)
gives the rank bound using Corollary 2.3 of the same preprint.
It also gives a second route to inheritance and a capitulation result.
The proof of Theorem 1 here retains its independence from that input.

## Review scope

Internal written argument. Independent review should check the
character spans in Lemma 2, the commutator kernel in (2), the
uniform bound in (3) including the quadratic completion, and the
specialization at each candidate prime. The logarithm preprint's
underlying transcendence proof and the reported Lean checks
have not been replayed here. The manuscript's review obligations remain separate.
