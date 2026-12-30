# Decomposition and inheritance in the compositum of all ℤₚ-extensions

The [cubic density theorem](../../unpublished/greenberg-complex-cubics/main.tex)
provides starting fields at two. Sections 5–7 of the [manuscript](../../unpublished/greenberg-complex-cubics/paper.pdf)
prove the decomposition criterion, inheritance and the separate complex
cubic result. Here we ask what happens after
passing to a finite layer and then allowing **all** directions over
that layer. The implication works at every prime. Its local input is
a rank calculation using the logarithm theorem below. The class
field argument can also be used on its own whenever the required
decomposition ranks are known.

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

More precisely, view the \(n=[K:\mathbb Q]\) embeddings of \(K\)
as rows, and let \(S_v\) be the block inducing \(v\), of size \(d_v\).
For a choice of complex conjugation \(c\), let \(m_v(c)\) count the
**two-element** \(c\)-orbits meeting the block, each counted once.
Put \(m_v=\max_c m_v(c)\). Then
\[
 \operatorname{rank} I_v\ \ge\ \min(d_v,1+m_v),\qquad
 \operatorname{rank} D_v\ \ge\ 1+m_v .                         \tag{A}
\]
In particular \(D_v\) is open if some \(c\) has all its complex
pairs meeting \(S_v\). When \(m_v=d_v\), both bounds are equalities.
The key is that each deleted row then has a partner outside the
block. The partners restore the log norm of a generator of a power
of \(v\), detecting the extra direction even at a single rational
completion. The [exact ranks](#two-cases-with-exact-ranks) below
also distinguish the CM and doubly transitive cases.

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

For \(r_2>0\), the ascent proof uses only (Dec) from Theorem 1.
Theorem 5 classifies the capitulation delay in rank two and gives a
converse in every rank at least two. Proposition 4 chooses a single
rank-two tower through a prescribed direction over all finite bases.
Proposition 6 treats finite changes of base outside \(T\) under a stronger hypothesis.

## What follows for cubic fields

**Corollary 2.1 (Cubic bases and all their finite layers).**
At \(p=2\), the following lower proportions of **cubic bases** satisfy
GGC simultaneously at every field in every finite chain
\[
   K=K_0\subseteq K_1\subseteq\cdots\subseteq K_j,\qquad
   [K_{i+1}:K_i]<\infty,\quad K_{i+1}\subseteq\widetilde K_i .
\]

| Signature of the base | Lower proportion | Class groups |
|---|---:|---|
| Totally real | \(3/4\) | Ordinary |
| One real place and one complex pair | \(1/2\) | Ordinary and narrow simultaneously |

The lower limits count isomorphism classes by absolute discriminant,
overall or within each fixed dyadic algebra, also with squarefree
odd part imposed. At each step the pseudo-nullity conclusion also
holds over every multiple extension in Theorem 2. In the totally real
row each full tower is cyclotomic and the ordinary cyclotomic class
module is finite.

Indeed [the cubic paper, Theorems 1 and 2](../../unpublished/greenberg-complex-cubics/paper.pdf)
gives the starting GGC statements on the fields passing its test (1).
Apply Theorem 2 here inductively, using the new full tower at each
step. Real places stay real because the Galois groups are torsion-free. The same set of bases works for all chains, so there is no
intersection of separate density estimates. For a totally real field
the rank-one conclusion uses the logarithm input, and pseudo-nullity
over a one-variable Iwasawa algebra means finite length. In the
complex row a layer \(F/K\) of degree \(h\) in \(T\) has \(h\) complex
pairs. Its full tower has rank \(h+1\), whereas \(T/F\) still has
rank two. The ascent from \(T\) is essential when \(h>1\).

The starting generalized bounds in the paper use no logarithm
theorem. For complex cubics the [first passage to every finite
layer](#complex-cubic-bases-without-the-logarithm-theorem) works at
any prime without that input. The table gives no density among fields
of growing degree or at odd primes. For a different prime one must
first establish GGC at that prime for the starting field.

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

**Inertia and the deleted rows.** Fix \(c\) and abbreviate
\(d=d_v,\ m=m_v(c)\). Of the \(c\)-orbits, exactly \(d-m\) are
wholly in \(S_v\), including singleton orbits. A vector in \(E_c\)
supported there has one free coordinate per such orbit, subject to
one sum equation when there is any coordinate. Therefore
\[
 \dim(E_c\cap\mathbb R^{S_v})=\max(0,d-m-1).
\]
Adjoin the \(d\) coordinate columns of the block to \(A\). After
(2) their rank modulo the units is \(d-\max(0,d-m-1)\).
A minor witnessing this rank stays nonzero before substitution.
By (1) this proves the inertia bound in (A). For \(m<d\) it also
proves the decomposition bound.

**The extra direction when \(m=d\).** Choose
\((\alpha)=\mathfrak p_v^h\), \(h>0\). Modulo \(I_v\), \(h\)
times the uniformizer class is the negative of the class of
\(\alpha\) at the remaining places above \(p\), by reciprocity on
the principal idèle. For any block the resulting rank formula is
\[
 \begin{aligned}
 \operatorname{rank} I_v &= d-r+\operatorname{rank} A_{\bar v},\\
 \operatorname{rank} D_v &= d-r+
     \operatorname{rank}[\,A_{\bar v}\mid
                  (L(\sigma\alpha))_{\sigma\notin S_v}\,].
 \end{aligned}                                                    \tag{3}
\]
Here \(\bar v\) indexes the rows **outside** \(S_v\). Indeed, adjoin
the block coordinate columns and, for \(D_v\), the uniformizer.
Eliminating the block rows with those coordinate columns gives (3).

All retained entries are logarithms of local units. When \(m=d\),
every deleted row has a distinct surviving partner. After (2) restore
each missing **archimedean** row by copying its partner. This restores
the full archimedean matrix because complex conjugates have equal
absolute values. The unit columns span \(E_c\), whereas the last
column sums to
\[
    \log|N_{K/\mathbb Q}\alpha|=h f_v\log p\ne0,
       \qquad f_v=[\mathcal O_K/\mathfrak p_v:\mathbb F_p].
\]
Thus the retained augmented matrix has rank \(r+1\) even before
substitution. Equation (3) gives ranks \(d,d+1\), the maximum
possible since \(D_v/I_v\) is procyclic. The deletion comes **before**
substitution. On the deleted arguments the valuation term of (2)
would change the sum.

Finally if \(r_2>0\), choose any row \(\sigma_0\in S_v\) and extend
a nonreal embedding of \(K\) along \(\sigma_0\) to \(j_\infty\).
Then \(c\sigma_0\ne\sigma_0\), so \(m_v\ge1\). This choice can vary
with \(v\). For \(d=1\) the restoring functional is simply the sum
of the retained coordinates plus the coordinate at \(c\sigma_0\).
It works also for \(r=0\), for instance in a split imaginary quadratic
field. This proves Theorem 1. Compare [Yanagisawa v2, Proposition
8.17](https://arxiv.org/pdf/2606.22324v2#page=21) for the restricted
ramification determinant under complete splitting. Equation (3)
allows arbitrary local degrees.

## Two cases with exact ranks

**Corollary 1.1 (CM fields and doubly transitive fields).**
Use the logarithm input of Theorem 1.

* For a CM field \(K\) with maximal totally real subfield \(K^+\),
  put \(w=v|_{K^+}\) and \(b=[K_w^+:\mathbb Q_p]\). Then
  \[
    \operatorname{rank}D_v=b+1,\qquad
    \operatorname{rank}I_v=
    \begin{cases}
       b & w\text{ splits in }K,\\
       b+1 & w\text{ has a unique prolongation to }K .
    \end{cases}
  \]
  Thus \(D_v\) is open exactly when \(w\) is the only prime of
  \(K^+\) above \(p\).
* If the Galois closure acts doubly transitively on the embeddings,
  then for any nonempty set \(B\) of primes above \(p\), putting
  \(d_B=\sum_{v\in B}d_v\),
  \[
   \operatorname{rank}\sum_{v\in B} I_v=\min(d_B,r_2+1),\qquad
   \operatorname{rank}\sum_{v\in B} D_v=\min(d_B+|B|,r_2+1).
                                                              \tag{B}
  \]

**CM case.** Every complex pair consists of the two extensions of
one embedding of \(K^+\). In the split case the block meets \(b\)
pairs once each, so Theorem 1 gives the assertion. Otherwise it
contains \(b\) complete pairs. The unit ranks of \(K^+\) and \(K\)
agree, so every unit of \(K\) has a power in \(K^+\). Over
\(\mathbb C_p\) the actual unit columns are therefore pair-equal
and sum to zero. By their rank they fill that space. Intersecting
it with the block as in (A) gives inertia rank \(2b-(b-1)=b+1\).
Take \(\alpha\) in \(K^+\) generating a power of \(w\), hence a
power of \(v\) after extension. Its retained column is pair-equal.
One deleted pair suffices to adjust the sum to zero, so this column
belongs to the projected unit space. By (3) the rank stays \(b+1\).
Compare with \(\operatorname{rank}G=[K^+:\mathbb Q]+1\) for openness.

**Doubly transitive case.** If \(B\) contains all primes above \(p\),
(1) already gives the answer. Otherwise choose \(\alpha_v\) generating
a positive power of each \(v\in B\). Take the list \(x_j\) of the
fundamental units followed by these \(\alpha_v\). Delete the nonempty
union of the corresponding blocks. We claim the scalar entries
\(L(\sigma x_j)\) on the remaining rows are jointly independent
over \(\mathbb Q\).

At a single embedding this follows from Lemma 2.1 of the logarithm preprint. A multiplicative
relation with a power of \(p\) first has zero exponent of \(p\) by
valuation at a prime outside \(B\), then zero exponents on the
\(\alpha_v\) by valuation at \(v\), and finally zero unit exponents.
For a rational relation on all retained entries, extend its coefficients
\(a_{\sigma j}\) by zero on the deleted rows. Every Galois translate
of the relation also vanishes. Indeed after clearing denominators and
taking a power it is a multiplicative identity with a power of \(p\),
to which Galois automorphisms apply before taking logarithms.

Fix a row \(\tau\). Average the translated relations over its stabilizer,
which is transitive on the other rows. Since each full column sums to
zero by the norm and \(L(p)=0\), we get
\[
  \sum_j\left(a_{\tau j}-
       \frac1{n-1}\sum_{\sigma\ne\tau}a_{\sigma j}\right)
                 L(\tau x_j)=0 .
\]
Single-row independence implies that each coefficient \(a_{\tau j}\)
equals its column average. This holds for every \(\tau\), and each
column has a deleted row. All coefficients are zero.

The logarithm theorem now gives algebraic independence on the retained
rows. The unit matrix and the augmented matrix have ranks
\(\min(n-d_B,r)\) and \(\min(n-d_B,r+|B|)\), since any square minor
of a matrix of distinct indeterminates is a nonzero polynomial.
As in (3), adjoining the block columns and one uniformizer per place
adds \(d_B-r\) to each rank. This proves (B).

For example, in \(\mathbb Q(\zeta_5)\) at \(p=19\) Frobenius acts
by inversion, so each local block is a complete pair. The ranks are
\(2,2\), although \(d_v=2\) and the tower has rank three. Thus the
second equality in (B) would fail for a singleton without an
additional hypothesis on the field.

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

## Complex cubic bases without the logarithm theorem

**Proposition 3.1 (Complex cubic inheritance).**
For any prime \(p\) and a complex cubic \(K\), GGC for \(K,p\)
implies the conclusion about \(X(N)\) in Theorem 2 without using
algebraic independence of logarithms. This applies separately to
both conventions at infinity. Here the starting field is cubic.
Iteration from a higher-degree field is a separate use of Theorem 2.

We extend the [dyadic argument, Lemma 2 and (1)–(3)](GREENBERG_CUBIC_PROPAGATION.md)
to arbitrary \(p\). There is just one fundamental unit of \(K\).
Its logarithm is nonzero at every completion above \(p\), since a
local unit with zero logarithm is a root of unity. Thus (1) gives
rank two. If there is a sole prime above \(p\), its inertia spans.
Otherwise each individual local summand injects rationally in (1),
and the images of any two summands span. In particular only \(v\)
with \(K_v=\mathbb Q_p\) can have decomposition rank one. There
\(I_v\) maps onto the cyclotomic direction by total ramification
over \(\mathbb Q_p\). Indeed the rational completion forces \(K\)
to meet the cyclotomic tower of \(\mathbb Q\) trivially, as every
nontrivial layer is totally ramified at \(p\). Thus the rank-one
inertia maps isomorphically to this quotient. It is a direct summand, and a
rank-one \(D_v\) must equal \(I_v\).

For such a rational place \(v\) and any finite \(K\subseteq B\subseteq T\),
the maximal abelian pro-\(p\) extension of \(B\) unramified at
finite places away from \(v\) is finite. By the ray sequence used in
(1) it suffices to span \(\prod_{w\mid v} B_w\) with unit logarithms
over \(\mathbb Q_p\). Its dimension is \(|P|\) for
\(P=\operatorname{Gal}(B/K)\). The base unit supplies the trivial
character. For each subgroup \(J\) with \(P/J\) cyclic of order
\(p^a>1\), put \(C=B^J\) and let \(C_0\) be the unique
intermediate field with \([C:C_0]=p\). Unit ranks in degree \(h\)
over \(K\) are \(2h-1\) since real places stay real. Hence there
is a nontorsion unit of \(C\) of relative norm one to \(C_0\).
Its nonzero logarithm vector is killed, for a generator \(\sigma\)
of \(P/J\), by
\[
  1+\sigma^{p^{a-1}}+\cdots+\sigma^{(p-1)p^{a-1}}
           =\Phi_{p^a}(\sigma).
\]
The polynomial is irreducible over \(\mathbb Q_p\) by Eisenstein
after translation by one. The cyclic span therefore supplies exactly
the characters of kernel \(J\), once each after scalar extension.
Distinct kernels give disjoint character sets. They account for
\(|P|\) dimensions, proving the finiteness assertion.

Now put \(U=\operatorname{Gal}(T/F)\), \(W=\operatorname{Gal}(N/F)\),
\(H=\operatorname{Gal}(N/T)\), \(Y=X(N)\), and let \(M/N\) define
\(Y\). For \(F\subseteq B\subseteq T\), set \(W_B=\operatorname{Gal}(N/B)\).
The analogue of (5) for arbitrary rank is
\[
 \bigwedge\nolimits^2 W_B\longrightarrow Y_{W_B}
 \longrightarrow \operatorname{Gal}(M/B)^{\rm ab}
 \longrightarrow W_B\longrightarrow0 .
\]
Indeed after killing commutators with \(Y\) the extension is central,
and commutators of lifts give the alternating bilinear first map.
At \(B=T\), the left term is finitely generated over \(\mathbb Z_p\)
and has trivial \(U\)-action. It is pseudo-null over \(\Lambda(U)\).
In the abelianization, inertia contributes finitely many generators
over \(\Lambda(U)\), one finite set per orbit as in Lemma 3.
The quotient comes from \(X(T)\), pseudo-null by open restriction.
Thus \(Y_H\) is finitely generated by exactness and Noetherianity.
Rank-two stabilizers contribute only pseudo-null modules. Each
rank-one stabilizer \(I_v\cap U\) fixes its inertia pointwise and
has a primitive generator \(\delta\) in \(U\). Since the quotient
by \(\delta-1\) is a power series domain in one variable, the only
possible support primes of height at most one are the resulting
\((\delta-1)\).

Complete \(\delta\) to a basis \(\delta,\tau\) of \(U\) and put
\(U_n=\langle\delta,\tau^{p^n}\rangle,\ B_n=T^{U_n}\).
The number of primes in \(B_n\) over the other \(u\mid p\) is at
most \(b=\sum_{u\ne v,\ u\mid p}[G:\langle I_u,\delta\rangle]\),
finite by the two-summand observation. In the abelianization over
\(B_n\) killing their inertia leaves a finite quotient by the
restricted ramification assertion just proved. Each inertia embeds
in \(W_{B_n}\), open in \(W\) of rank \(s\). Thus
\[
  \operatorname{rank}_{\mathbb Z_p}(Y_H)_{U_n}
  =\operatorname{rank}_{\mathbb Z_p}Y_{W_{B_n}}
  \le sb+\binom{s}{2}.
\]
Support at \((\delta-1)\) would give \(Y_H/(\delta-1)Y_H\)
positive rank \(b'\) over \(\mathbb Z_p[[\tau-1]]\) by local
Nakayama. Specializing a finite presentation at all \(p^n\)-th
roots of unity gives rank at least \(b'p^n\) on the left, since
matrix rank can only drop. This contradiction proves pseudo-nullity
of \(Y_H\). Lift through the variables of a basis of \(H\) one at
a time by the compact Nakayama and height argument of Lemma 3.

## Two directions suffice

**Proposition 4 (Choice of two directions).**
Suppose \(B/k\) has group
\(U\simeq\mathbb Z_p^d\), \(d\ge2\), and satisfies (Dec). Fix a
\(\mathbb Z_p\)-subextension \(Z/k\) in which every place above \(p\)
has open decomposition, for example the cyclotomic direction when
available. Then \(X(B)\) is pseudo-null if and only if there is a
\(\mathbb Z_p^2\)-extension \(L/k\) in \(B\) containing \(Z\), with
\(X(L)\) pseudo-null and every prime above \(p\) finitely decomposed.
Moreover one can choose \(L\) so that \(EL/E\) satisfies these
conditions simultaneously for all finite \(E/k\) in \(B\).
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
At rank two (Dec) means exactly finite decomposition.

To make the cuts simultaneously, maintain a subtower \(C/k\) containing \(Z\)
with \(X(EC)\) pseudo-null over \(\operatorname{Gal}(EC/E)\)
and (Dec) for every \(E\). Initially \(C=B\) by open restriction.
For each \(E\) the group of \(EC/E\) identifies with an open subgroup
of \(\operatorname{Gal}(C/k)\), and its kernel over \(EZ\) with the
intersection of that subgroup with \(\operatorname{Gal}(C/Z)\).
The one-step argument just given excludes only finitely many proper
rational subspaces of this kernel tensored with \(\mathbb Q_p\).
All these rational spaces of directions identify with
\(\operatorname{Gal}(C/Z)\otimes\mathbb Q_p\).

There are countably many \(E\), since each lies in one of the
standard finite layers. Avoid the union of their exceptional subspaces
and choose a primitive vector in \(\operatorname{Gal}(C/Z)\).
For its line \(H'\), the intersection with each open subgroup has
a primitive generator there on the same rational line. Its fixed
field in \(EC\) is exactly \(E C^{H'}\). Hence \(C^{H'}\) retains
the simultaneous property. After finitely many cuts this gives \(L\).
The case of initial rank two needs no cuts. This proves Proposition 4.

## Capitulation, including at two

For a tower \(L/k\) with group \(\Gamma\simeq\mathbb Z_p^d\) write
\(k_n=L^{p^n\Gamma}\), \(C_n=\mathrm{Cl}(k_n)[p^\infty]\), and
\(j_{n,m}:C_n\to C_m\) for extension of ideals. Use narrow classes
throughout if real ramification is allowed in \(X\). Define
\[
  \kappa(n)=\min\{a\ge0:j_{n,n+a}=0\},\qquad \min\varnothing=\infty.
\]
The zero group has delay zero. The layers are cofinal among finite
subfields, and each \(C_n\) is finite. Thus the direct limit is zero
exactly when \(\kappa(n)<\infty\) for an unbounded set of \(n\).
In that case it is finite for every \(n\), by composition.

**Theorem 5 (Quantitative capitulation).**
In **any** rank-two tower of number fields, put
\(Y=X(L)\), \(P=Y[p^\infty]\), \(V=Y/P\) and
\(W_n=\operatorname{im}(Y\to C_n)\). For each prime, including two,
the following classification holds with constants for the fixed tower.

| Hypothesis | Delay |
|---|---|
| \(Y\) pseudo-null, \(V=0\) | \(O(1)\) |
| \(Y\) pseudo-null, \(V\ne0\) | \(n+O(1)\) |
| \(Y\) not pseudo-null | \(\infty\) for all sufficiently large \(n\) |

In the first two rows \(P\) has bounded exponent and \(V\) is finite
free over \(\mathbb Z_p\). Thus \(V\ne0\) detects exactly the existence
of a nonzero torsion-free \(\mathbb Z_p\)-quotient. The pseudo-nullity
hypothesis matters in both rows. For these two rows there are constants
\(n_0,a_0\) such that whenever \(n\ge n_0,\ a\ge a_0\),
\[
                j_{n,n+a}(C_n)=p^{2a} W_{n+a}=p^{2a} C_{n+a}.                    \tag{6}
\]
Thus for these jumps capitulation is equivalent to
\(2a\ge\log_p\exp C_{n+a}\), with \(\exp 0=1\).
When \(V\ne0\), the right side is \(n+a+O(1)\).
The norm back to \(C_n\) alone would give only a slope of one half.
If \(P\) is finite, \(V\ne0\), and at least one prime above \(p\)
has open decomposition, the second row sharpens to eventual equality
\(\kappa(n)=n+\mathrm{constant}\).

**Common direction.** Under the hypotheses of Proposition 4 with
\(X(B)\) pseudo-null, one can choose **one** \(L/k\) there such that
for every finite \(E/k\) in \(B\), the rank-two tower \(EL/E\)
contains \(EZ\), has finite decomposition above \(p\) and satisfies
one of the first two rows. Indeed this is the simultaneous choice
proved above. The row and constants refer to \(X(EL)\) and the layers
over \(E\). In the linear case even rebasing at \(E=k_j\subset L\)
replaces \(\kappa(n)\) by \(\kappa(n+j)\), so a common additive
constant over all bases cannot be expected.

In particular every \(p\)-primary class at every finite layer capitulates
in \(B\). Conversely, a single rank-two subtower with finite decomposition
above \(p\) and finite delay at unbounded levels suffices for pseudo-nullity
upstairs by Lemma 3 and the third row.
In fact, for \(B/k\) in Proposition 4, zero direct limit in \(B\)
itself is equivalent to pseudo-nullity, since the converse below
works in all ranks \(d\ge2\). This applies to the full tower when
\(r_2>0\), taking \(Z\) cyclotomic, and to the towers in Theorem 2
in that case.

### Transfer and the choice of a fixed base

Let \(M/L\) define \(Y\) and \(G_n=\operatorname{Gal}(M/k_n)\).
The group \(C_n\) is the quotient of \(G_n^{\rm ab}\) by finite-place
inertia. The corresponding class field over \(k_n\) lies in \(M\)
after composition with \(L\), and in the split-real convention real
places already split throughout \(M/k_n\). Extension is group transfer.
See [Milne, CFT 4.03](sources/milne-cft403.pdf), V 1.8, 3.5–6, 3.9
and 3.18 with the transfer diagram on pp. 162–163. On a prime away
from \(p\), the coset cycles of Frobenius give the Frobenius elements
at the primes above it, one per cycle, exactly the extended ideal.
Such primes generate by approximation. For inertia the same cycles
give conjugates of powers in deeper inertia, so transfer descends.
These calculations work in finite quotients. In particular transfer on
\(Y\) is the sum over cosets of the two layer subgroups of \(\Gamma\).

Only primes above \(p\) can ramify. At each finite prime, the inertia
in \(G_0\) maps isomorphically to its image in \(\Gamma\), by
unramifiedness over \(L\) and surjectivity on inertia in a Galois
tower. Choose \(s\) so every projected inertia intersected with
\(H=p^s\Gamma\) is saturated in \(H\). This follows by elementary
divisors for the finitely many inertia images in the abelian tower.
Write \(H_t=p^tH\). Every inertia subgroup in \(G_{s+t}\) is therefore
the group of \(p^t\)-th powers of the corresponding inertia in \(G_s\),
even if the number of primes grows. Let \(I\subset H\) be the sum of
these images at \(s\). The quotient \(H/I\) corresponds to an abelian
unramified extension of a number field and hence is finite. Put
\(p^c=\exp(H/I)\). Then
\[
       C_{s+t}/W_{s+t}=H_t/p^t I\simeq H/I.
\]
A jump of length \(a\) multiplies the unscaled group coordinate by
\(p^{da}\), hence acts by \(p^{(d-1)a}\) under this identification.
Norm in the opposite direction is induced by inclusion, as is seen
on Frobenius elements. It acts by \(p^a\) on the displayed quotient
and maps \(W_{s+t+a}\) onto \(W_{s+t}\). Thus \(W_{s+t}\) is already
the norm image from \(c\) levels higher.

For clarity, these maps identify \(Y\) with the norm limit. A compatible
family must lie in the \(W_n\) at all deep levels by the quotient
calculation, so compactness gives a simultaneous lift in \(Y\).
To detect any nonzero element of \(Y\), take a finite quotient of \(G_s\)
detecting it. Eventually \(G_{s+t}\) maps into the abelian image of \(Y\)
there, by intersecting the decreasing compact groups. All its inertia
dies by the power description, so the element survives in \(C_{s+t}\).

### Uniform control of the bounded-exponent part

Assume now \(d=2\) and \(Y\) pseudo-null. Noetherianity gives
\(p^eP=0\), with \(e\) least. The support of \(V\) has dimension
at most one. Since \(p\) is injective on \(V\), it avoids the minimal
support primes, so \(V/pV\) has finite length. Compact Nakayama gives
finite generation over \(\mathbb Z_p\), hence freeness. Enlarge \(s\)
once so \(H\) acts trivially on \(V/p^2V\), using \(I,c\) at this
final base.

Use **one** basis \(g_1,g_2\) of \(H\), writing \(A=g_1-1\),
\(B_0=g_2-1\). We can make \(D/AD\) finite for \(D=P/pP\).
Indeed \(D\) is torsion over \(\mathbb F_p[[H]]\) by the dimension
bound and finite restriction. A nonzero annihilator has finitely many
prime factors, whereas primitive lines give infinitely many distinct
primes \((g_1-1)\) by passage to the quotient group. Avoid those
factors. Choose \(N\ge1\) with \(B_0^N D\subset AD\), and choose
\(r\ge1\) with \(Q=p^r\ge N+1\). For \(u=p^t\), iteration gives
\(B_0^{Nu}D\subset A^uD\). By Frobenius the transfer from \(s+t\)
through \(r\) layers acts on \(D\) by
\[
        A^{u(Q-1)}B_0^{u(Q-1)}D\ \subset\ A^{uQ}D.
\]
The last power is \(g_1^{uQ}-1\) modulo \(p\), so it disappears in
the target coinvariants. This moves the image of \(P\) into the image
of \(pP\) at every start. Iterating kills it in \(R=er\) layers,
including \(R=0\) for \(P=0\). For \(V=0\) the preceding group
coordinate calculation now gives \(\kappa(s+t)\le c+R\).

There is also a lower bound in this case. If \(e>0\), a nonzero
\(y\in p^{e-1}Y\) survives in \(C_{s+t}\) for all large \(t\) by
the norm limit argument. The norm of an extended class is its \(p^{2a}\)-th
power. Together with the group coordinate this gives, eventually,
\[
       \max(c,\lceil e/2\rceil)\le\kappa(s+t)\le c+R
       \qquad (V=0).
\]

### A lattice estimate without a splitting assumption

Write \(\bar G_t=G_{s+t}/P\), \(\bar C_t=C_{s+t}/\operatorname{im}P\)
and \(K_t=\ker(V\to\bar C_t)\). Put \(p^b=\exp\bar C_0\).
The estimate in the fixed lattice is
\[
        p^{t+b+c+2}V\ \subseteq\ K_t\ \subseteq\ p^{t-1}V
                       \qquad(t\ge1).                              \tag{7}
\]
The right inclusion is crucial for the lower bound. We give the
argument also for towers where no local commuting section is available.

For \(g\in H\) and \(q=p^t\) the operator on \(V\) satisfies
\[
 S_q(g)=1+g+\cdots+g^{q-1}=qU_q(g),\qquad
 U_q(g)=\sum_{i=1}^{q}\frac1i {q-1\choose i-1}(g-1)^{i-1}.
\]
Here \(U_q(g)\) is an integral automorphism congruent to 1
modulo \(p\). Also \(p(U_q(g)-1)V\subseteq(g-1)V\). For \(i\ge2\)
use \(g-1\in p^2\operatorname{End}(V)\) and \(v_p(i)\le i-1\),
including after factoring one \(g-1\) from \(p(U_q(g)-1)\).
This accounts for the possible denominator at two.

Let \(D_0\subset V\) be the closed commutator subgroup of \(\bar G_0\).
It is a stable lattice in its rational span, possibly of smaller rank
than \(V\). For \(x,y\in\bar G_0\) use \([x,y]=xyx^{-1}y^{-1}\)
and write \(g,h\) for their projections. Expanding one power at a
time sums conjugates in the abelian normal subgroup \(V\), giving
\[
 [x^q,y^q]=S_q(g)S_q(h)[x,y]\in p^{2t}V.
\]
We will also need divisibility **in \(D_0\)**. In fact
\((g-1)V\subset D_0\) and \(pU_q(g)D_0\subset D_0\).
For \(t\ge1\) there is a more useful bound
\[
 [x^q,y^q]\in p^{2t-1}D_0,\qquad
 (xy)^q(x^qy^q)^{-1}\in p^{t-1}D_0.
\]
For the first, \(p(U_q(g)U_q(h)-1)V\subset D_0\) by expanding
the difference of the product and using commutativity of the action.
For the second, the case \(t=1\) holds by abelianization. In the
induction step write \((xy)^q=z x^q y^q\) with \(z\in p^{t-1}D_0\).
The contribution of \(z\) on taking the \(p\)-th power is
\(S_p((gh)^q)z\). Since \(((gh)^q-1)V\subset p^t D_0\), this lies
in \(p^tD_0\). The two powers \(x^q,y^q\) commute modulo \(p^tD_0\)
by the first bound, proving the induction.

Choose arbitrary lifts \(x,y\) of a basis of \(H\). Modulo
\(p^{t-1}V\), their \(q\)-th powers commute and centralize \(V\).
They therefore give a section over \(H_t\) in this quotient.
Projecting away the section gives a map to \(V/p^{t-1}V\).
It kills all inertia, since every inertia element is a \(q\)-th
power and for \(z\in V\), \(\alpha,\beta\in\mathbb Z_p\),
\[
       (z x^\alpha y^\beta)^q\equiv x^{q\alpha}y^{q\beta}
                                            \pmod {p^{t-1}V}.
\]
Apply the power estimate twice and use \(z^q\in p^tV\).
Here and below the inertia relations in \(\bar G_t\) are the images
of those in \(G_{s+t}\). Thus the projection factors as
\(\rho_t:\bar C_t\twoheadrightarrow V/p^{t-1}V\), proving the
right inclusion in (7).

For the left inclusion put \(J=\sum_{g\in H}(g-1)V\).
Commutators in \(\bar G_t\) kill \(qJ\), since
\((g^q-1)V=q(g-1)V\). If \(x\) is an inertia lift at the base,
then \([x^q,y]\) for *any* \(y\in\bar G_0\) dies in \(\bar C_t\)
as a product of inertia elements. It equals \(qU_q(g)[x,y]\).
Subtracting the error after multiplication by \(p\) shows that
\(pq[x,y]\in K_t\). Modulo \(J\), commutators are alternating
bilinear on \(H\) and generate \(D_0/J\). As \(p^cH\subset I\),
we obtain \(p^{t+c+1}D_0\subset K_t\).
The power estimate now shows that
\[
      \bar G_0\longrightarrow\bar C_t,\qquad
                  x\longmapsto p^{c+2}[x^q]_{\bar C_t}
\]
is a homomorphism. Indeed the product error lies in \(p^{t-1}D_0\),
so multiplication by \(p^{c+2}\) puts it in \(K_t\). The map kills inertia and factors
through \(\bar C_0\).
On \(V\) it multiplies by \(p^{t+c+2}\), proving (7).

### The image of a long jump

On \(V\) a jump of length \(a\) from \(s+t\) is the product of the
two sums \(S_{p^a}(g_i^{p^t})\). Its image before taking relations
is precisely \(p^{2a}V\). By (7), if \(V\ne0\), vanishing requires
\(2a\ge t+a-1\) whenever \(t\ge1\).

We check the contribution of the two remaining generators. For
\(t\ge c+1\) first jump by \(c\). The whole image in \(\bar C_{t+c}\)
is represented by \(V\) by the group coordinate calculation.
The generators \(x^{p^t},y^{p^t}\) transfer to zero under
\(\rho_{t+c}\). Indeed use their ordered powers for coset representatives
with exponents from 0 to \(p^c-1\). Modulo \(p^{t+c-1}V\)
the generators commute since \(2t\ge t+c-1\), so the coset cycles
give only powers of the section at \(t+c\). Thus any representatives
of these images in \(V\) lie in \(p^{t+c-1}V\subseteq p^{2c}V\).
The \(V\) generators already supply exactly the image of \(p^{2c}V\).
Continuing by transfer on \(V\) proves the image formula modulo
\(\operatorname{im}P\) for every \(a\ge c\).

For the first equality of (6) take \(n=s+t\), \(t\ge c+1\), and
\(a\ge R+\max(c,\lceil e/2\rceil)\). Stop \(R\) steps short.
At that level the image agrees with the image of \(p^{2(a-R)}Y\)
after adding \(\operatorname{im}P\) to both. The last \(R\) steps
kill that error. On \(p^{2(a-R)}Y\) projection to \(V\) is injective
since \(2(a-R)\ge e\). The two sums therefore take this subgroup
onto \(p^{2a}Y\), proving the first equality without a module splitting.

For the second, the classes of the two lifts at level \(s+t\), \(t\ge1\),
have uniformly bounded order. Indeed their \(p^c\)-multiples lie in
\(W_{s+t}\) and vanish under \(\rho_t\). Modulo \(\operatorname{im}P\)
these multiples are therefore represented by \(p^{t-1}V\). By (7)
they are killed there by \(p^{b+c+3}\). Hence \(p^{b+2c+3+e}\) kills
both original lift classes. Together with \(W_{s+t}\) they generate
\(C_{s+t}\), so imposing also \(2a\ge b+2c+3+e\) proves (6).
For \(V\ne0\), (7) now gives for all sufficiently large \(t\)
\[
 t-1\le \log_p\exp W_{s+t}=\log_p\exp C_{s+t}\le t+b+c+2+e.
\]
In particular \(t-1\le\kappa(s+t)\le t+b+c+2+e\) for all sufficiently
large \(t\). This proves both finite rows.

### An exact offset with finite torsion

Continue with pseudo-null \(Y\) in rank two. Assume \(P\) finite,
\(V\ne0\) and one prime over \(p\) with open decomposition.
Its inertia has positive rank because the residue quotient is
procyclic. Local lifts centralize inertia by injectivity on inertia
and commutativity downstairs. An inertia element and another local
element with independent images thus split the extension over an
open subgroup. Increase \(s\) so the section is defined on \(H\).
Choose an additive splitting \(Y=P\oplus V\) and shrink \(H\) further
so it acts trivially on \(P\) and preserves the splitting. This is
possible by taking the action trivial modulo \(p^{\max(e,2)}Y\).

In the fixed lattice \(V\oplus H\), the relations for \(\bar C_t\)
inside \(V\oplus p^tH\) are \(p^t\) times the lattice \(\mathcal R_t\)
generated by \(J\oplus0\) and \((U_{p^t}(g)z,g)\) for inertia
elements \((z,g)\) at the base modulo \(P\). This follows by
abelianizing the semidirect product and taking powers in inertia.
For \(t\ge e\) all these relations have zero \(P\)-coordinate
upstairs as well. In particular
\(W_{s+t}\simeq P\oplus V/p^t(\mathcal R_t\cap V)\), identifying \(V\) with
the first summand of the fixed lattice.

These lattices stabilize. They all contain \(p\mathcal R_0\), where
\(\mathcal R_0\) denotes the relation lattice at \(t=0\), since
\(p(U_q(g)-1)V\subset J\). That lattice has finite index by
finiteness of \(\bar C_0\). For any fixed precision the matrices
\(U_{p^t}(g)\) eventually stabilize modulo that precision uniformly
in \(g\). Indeed the \(i\)-th summand has valuation at least
\(2(i-1)-v_p(i)\), and for each fixed \(i\) the binomial coefficient
converges as \(p^t\to0\) in \(\mathbb Z_p\). Thus the generators
stabilize modulo the common open sublattice. With \(\mathcal R_\infty\) the
eventual lattice and \(p^\beta=\exp(V/(\mathcal R_\infty\cap V))\), we have
\(\log_p\exp W_{s+t}=t+\beta\) eventually. The lower bound forces
the minimizing jump into the range of (6), so
\(\kappa(s+t)=t+\beta\) eventually.

### Why capitulation detects pseudo-nullity

We prove the converse in every rank \(d\ge2\), for both conventions
at infinity and without a decomposition hypothesis. Assume the
direct limit is zero. Retain the saturated base \(H=p^s\Gamma\)
and use \(\Lambda=\Lambda(H)\), \(J_m=\ker(\Lambda\to
\mathbb Z_p[H/H_m])\). Here we work with the original \(G_s,Y\)
before removing any torsion. The module \(Y\) is finitely generated
over \(\Lambda\). Indeed \(Y_H\to G_s^{\rm ab}\) has kernel an image
of \(\bigwedge^2 H\) as in Proposition 4, and the abelianization is
generated over \(\mathbb Z_p\) by finitely many inertia groups and
lifts of a finite class group. Apply compact Nakayama. It suffices to
prove pseudo-nullity over \(\Lambda\), since the larger algebra is
finite free over it and going down bounds the height of a contracted
prime by its original height.

Otherwise choose a height-one support prime \((f)\) of the regular
local factorial ring \(\Lambda\), and a nonzero \(\Lambda\)-map
\(\phi:Y\to S=\Lambda/(f)\). Such a map exists by local Nakayama,
taking a nonzero functional after tensoring with the fraction field
of \(S\) and clearing denominators on finitely many generators.
Take \(b_0\in H\) with \(b_0-1\ne0\) in \(S\), possible since
\(d\ge2\), and lift it to \(b_1\in G_s\). Define
\[
          d_b(x)=\phi([x,b_1]),\qquad x\in G_s .
\]
This is a continuous crossed homomorphism since
\([xy,b_1]=x[y,b_1]x^{-1}[x,b_1]\). On \(Y\) it is
\((1-b_0)\phi\), and on \(G_{s+m}\) it is additive modulo \(J_m S\).

Use bases of the nonzero projected inertia subgroups in \(H\),
one per ramified prime at \(s\). Their elements \(\tau\) are primitive by
saturation. Let \(T\in S\) be the product of those \(\tau-1\)
which are nonzero in \(S\), with empty product 1. For each basis element
take its lift \(h\) in any conjugate inertia group. Then
\(d_b(h^{p^m})=S_{p^m}(\tau)d_b(h)\). Multiplication by \(T\)
kills this modulo \(J_m S\) unless \(\tau=1\) in \(S\), in which
case the sum is \(p^m\). These powers generate the deeper inertia.
Consequently \(T d_b\) induces maps
\[
 C_{s+m}\longrightarrow
 \begin{cases}
 S/J_m S &\text{if no factor was omitted},\\
 S/(J_m,p^m)S &\text{otherwise}.
 \end{cases}
\]
Choose \(y\in Y\) with \(w=T(1-b_0)\phi(y)\ne0\). At each \(s+m\),
the map just constructed takes the class of \(y\) to the residue
of \(w\). For every \(n\) there is \(m>n\) killing its class from \(s+n\).
Writing \(\nu_{n,m}\) for the sum over \(H_n/H_m\), we have
\(\nu_{n,m}w=0\) in the indicated target by transfer.

If a factor was omitted, then \((f)=(\tau-1)\) since \(\tau\) is
primitive. In a basis starting with \(\tau\), transfer in \(S\)
is \(p^{m-n}\) times transfer in the remaining variables. The latter
repeats the coefficients of the level \(n\) group ring on each coset.
Hence \(w\in (J_n,p^n)S\) for every \(n\), a contradiction by
separatedness.

If none was omitted, lift \(w\) to \(w_0\in\Lambda\). In
\(A_m=\mathbb Z_p[H/H_m]\) we have
\(\nu_{n,m}w_0=fz\) for some \(z\). At every character where \(f\)
vanishes, \(w_0\) also vanishes, since its image in \(S/J_m S\)
comes from the finite group \(C_{s+m}\) and evaluation takes values
in characteristic zero. At a character nontrivial on \(H_n/H_m\)
where \(f\) does not vanish, \(z\) vanishes by the equation. Thus
\(w_0z\) is invariant under \(H_n/H_m\), by character decomposition
over \(\overline{\mathbb Q}_p\) and torsion-freeness of \(A_m\).
Integrally the invariants are exactly the image of the injective
coefficient repetition \(A_n\to A_m\) given by \(\nu_{n,m}\).
Write \(w_0z=\nu_{n,m}z'\). Multiplying the equation by \(w_0\)
and cancelling repetition gives \(w_0^2=fz'\) in \(A_n\).
Hence \(w^2\in J_n S\) for every \(n\), again impossible in the
domain \(S\). In both cases separatedness follows since the ideals
\(J_n\) tend to zero in the maximal ideal topology by the binomial
expansion of the basis powers. This proves the converse and Theorem 5.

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
* **Lai and Tan.** For ordinary classes
  [Theorem 1 and §2.3](https://arxiv.org/pdf/1903.03262v2)
  prove pseudo-nullity of the norm limit of the eventual capitulation
  kernels in a \(\mathbb Z_p^d\)-extension. Thus the qualitative
  converse for ordinary classes is already a consequence, since for
  zero direct limit those kernels are the whole groups. Their primed
  groups quotient out primes above \(p\). The commutator argument
  here works directly with either convention at infinity.
* **Caldarola.** In rank one
  [§3, Definition 4 and Proposition 2](https://seminariomatematico.polito.it/rendiconti/78-1/0.pdf)
  use parameters for stabilization of capitulation kernels and the
  maximal finite submodule. In particular \(h(n)-n\) eventually
  equals the logarithmic exponent of that finite submodule.
  Here the delay concerns the entire group and allows an infinite
  bounded-exponent submodule in rank two.
* **Marshall.** [Theorem 6](https://www.impan.pl/shop/en/publication/transaction/download/product/83108)
  states going up inside the full tower for \(p\ge5\), with \(\mu_p\)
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
homomorphism in (2), the orbit count in (A), deletion and restoration
in (3), the stabilizer average in (B), the unit characters and
uniform rank bound of Proposition 3.1, the simultaneous
choice of primitive lines including finite-order characters, the
uniform Frobenius estimate, commutator divisibility at two, the
image and lattice bounds (6)–(7), the finite-torsion offset, both
height-one cases in the converse and the residual support in (8).
The starting GGC assumption remains an arithmetic input for each
application of inheritance.
