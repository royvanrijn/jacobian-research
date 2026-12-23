# A fixed genus-one curve whose Brauer obstruction grows under base change

In \(\mathbb P(1,1,2)\) take the curve
\[
 C:\quad w^2=19417(192u^4-16000u^3v+149865u^2v^2+
                         1957801uv^3+4557257v^4).
\]
Its period and index stay two in the fields below. The smallest
order of a Brauer class obstructing points starts at four and
doubles with each quadratic step.

**Theorem (One curve in one tower).**
There is an infinite totally real multiquadratic extension
\(F_\infty/\mathbb Q\) with first two steps
\[
 \mathbb Q\subset\mathbb Q(\sqrt{721})
 \subset\ \mathbb Q(\sqrt{721},\sqrt{14017}).
\]
For **every** finite subfield \(F\) of \(F_\infty\), put
\(n=[F:\mathbb Q]\), \(T=\operatorname{Jac}(C)\), \(c_F=[C_F]\).
Then
\[
 C(\mathbb A_F)\ne\varnothing,\quad C(F)=\varnothing,\qquad
 c_F\in 2n\Sha(T/F)\setminus 4n\Sha(T/F).
\]
A single locally constant Brauer class of order \(4n\) gives
invariant sum \(1/2\) on every adelic point. Its order modulo
constants is also \(4n\). Even the subgroup of **all** classes
whose order modulo constants is not divisible by \(4n\) leaves a
common adelic point. There are infinitely many such fields of
each degree \(2^r\) for \(r\ge1\).

The proof uses the trace from the [multiquadratic exponent
calculation](HECKE_SHA_EXPONENT.md). To control a *specified*
class it suffices to kill the other character groups. This gives
a short construction with just two new primes per generator.
We also give the consequence when all rational groups are required
to stay \((\mathbb Z/4)^2\).

## The double of the intersection of quadrics

Write \(E=[1,-1,1,-9,-8]\) and \(T=E^{(-73\cdot239\cdot19417)}\).
Let \(Y\) be the [19417 intersection with matrices \(C_0,D_0\)](HECKE_PRIME_PAIRING.md#a-point-and-a-pencil).
The [individual twist calculation](HECKE_PRIME_PAIRING.md#the-local-obstruction-at-19417)
gives local points, rank zero and
\(X_0=\Sha(T/\mathbb Q)[2^\infty]=(\mathbb Z/4)^2\).
The ruling curve of the pencil is \(\operatorname{Pic}^2(Y)\).
Indeed a general degree-two pencil on \(Y\) sweeps out one ruling
by its secants. Its complement in the hyperplane class gives
the other ruling. At a cone these two pencils coincide. Thus the
smooth double cover is the discriminant cover of the quadrics,
as in [the pencil construction](HECKE_SQUAREFREE_FOUR.md#the-class-and-its-double).
Here \(\det(2D_0-2tC_0)\) is 16 times the displayed right-hand
side at \((t,1)\). This proves the claimed model and identifies
\(c_{\mathbb Q}=2[Y]\) by the Picard torsor law.

The quartic is separable. The hyperplane class gives \(4[Y]=0\).
The four halves of that class are conjugate by irreducibility of
the determinant. If \(2[Y]=0\), then \(Y\) need not have a point,
but its degree-two Picard torsor would have a rational origin.
In that coordinate the halves solve a doubling equation in
\(T(\mathbb Q)\), a finite group of odd order since the division
cubic is irreducible. This contradicts irreducibility of the four
halves. Thus \([Y]\) has order four. A local point of \(Y\)
supplies a local degree-two divisor everywhere. For ordinary
projective coordinates \((U,V,W,Z)=(u^2,uv,v^2,w)\) use
\[
 UW=V^2,\qquad
 Z^2=19417(192U^2-16000UV+149865V^2+1957801VW+4557257W^2).
\]

## Which part of the Brauer group is tested?

**Proposition (Full torsion and descent).**
Let \(D\) be a locally soluble genus-one curve over a number field
\(K\), \(J\) its Jacobian, \(d=[D]\). For \(m\ge1\), set
\(B_m=\{\beta\in\operatorname{Br}D:m\beta\in\operatorname{Br}K\}\).
Then
\[
 D(\mathbb A_K)^{B_m}\ne\varnothing
 \ \Longleftrightarrow\
 D(\mathbb A_K)^{\operatorname{Br}(D)[m]}\ne\varnothing
 \ \Longleftrightarrow\ d\in m\Sha(J/K).
\]
No finiteness of the entire Tate–Shafarevich group is needed.

By [Fisher, (9)–(10)](https://arxiv.org/pdf/2208.14977#page=6),
the Brauer quotient is \(H^1(K,J)/\langle d\rangle\), compatibly
with localisation. In particular every class lies in
\(\operatorname{Br}_{1/2}\). The descent subgroup is the inverse
image of the image of \(H^1(K,J[m])\), equivalently of
\(H^1(K,J)[m]\) by Kummer. In contrast a representative \(y\)
for a class in \(B_m\) satisfies only \(my=a d\) for an integer
\(a\). This difference is real here. Over \(\mathbb Q\) take
\(m=2\), \(y=[Y]\). Adding \(c_{\mathbb Q}\) cannot kill \(2y\).

Suppose \(d=mz\) in \(\Sha\). If \(B_m\) obstructs, then
[Creutz, Theorem 4](https://arxiv.org/pdf/1711.01541#page=2)
gives a detecting class in that same subgroup which is constant
modulo the ground field at every completion. Its representative
\(y\) belongs to \(\Sha(J/K)\) since \(d\) is locally zero.
The invariant sum is
\[
 \langle d,y\rangle=\langle z,my\rangle
            =a\langle z,mz\rangle=0
\]
by alternation for elliptic curves. This is a contradiction.
Conversely [Creutz, Proposition 18](https://arxiv.org/pdf/1711.01541#page=9)
provides a single locally constant detector killed by \(m\) when
\(d\notin m\Sha\).

For clarity, a class of order dividing \(m\) modulo constants
always has a representative killed by \(m\) here. If \(m\beta=b\)
is constant, evaluating at local points makes \(b_v\) locally
divisible by \(m\), including at real places. Choose divisions with
finite support. Their invariants sum to an \(m\)-torsion element,
which one can cancel at one finite place. Brauer reciprocity now
gives a global division of \(b\). Subtract it from \(\beta\).
Thus the distinction above persists even for actual Brauer torsion.

## Forcing divisibility by trace

**Lemma (A rational character isolated by trace).**
Let \(F/\mathbb Q\) be totally real multiquadratic of degree \(n\).
Suppose every nontrivial character twist of \(T\) over \(\mathbb Q\)
has zero 2-Selmer group. With \(i\) restriction and \(X=\Sha(T/F)[2^\infty]\),
\[
             nX=iX_0\simeq(\mathbb Z/4)^2 .
\]

Indeed \(T(F)\) has rank zero by the rational character
decomposition. The residual field has group \(S_3\) and its only
quadratic subfield is imaginary, so \(T(F)[2]=0\).
Inflation–restriction injects \(H^1(\mathbb Q,T[2])\) into
\(H^1(F,T[2])\). By Kummer the Selmer groups at both ends equal
the corresponding \(\Sha[2]\), so \(i\) is injective on \(X_0[2]\)
and hence on \(X_0\).

For each character \(\chi\), signed trace to its twist followed by
signed restriction is \(\sum_g\chi(g)g\). Summing over characters
gives \(n\) on \(X\). All nontrivial terms vanish by the Selmer
hypothesis, leaving \(n=i\,\operatorname{Tr}\). This already kills
\(X\) by \(4n\), so finite descent gives finiteness. Now restriction
and trace are adjoints for perfect pairings on these finite primary
groups by [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
and [their Shapiro comparison](https://arxiv.org/pdf/2206.13403#page=13).
The injectivity just proved makes trace onto, proving the lemma.

In particular choose \(x\in X\) with \(\operatorname{Tr}(x)=[Y]\).
Then \(2n x=2i[Y]=c_F\ne0\). There is no \(4n\)-division, even in full
\(\Sha\), by projection to its two-primary part. The degree-two map
to the pencil shows the index is two as well. If \(4n\nmid m\)
then \(c_F\) is \(m\)-divisible since odd multipliers act invertibly
on \(X\). The family of \(B_m\) for these \(m\) is directed by
least common multiple. Properness and compactness give one adelic
point orthogonal to their union, since each test is closed.
The proposition at \(m=4n\) supplies a detector of exact order
\(4n\) even modulo constants. Its nonzero invariant is \(1/2\)
since \(c_F\) has order two. Equivalently take a trace lift of a
rational class pairing to \(1/2\) with \(c_{\mathbb Q}\) and use
the representative adjustment above.

## The biquadratic certificate

**Proposition (A seed and two extension columns).**
The three nonidentity twists of \(T\) for the field
\(\mathbb Q(\sqrt{721},\sqrt{14017})\) have trivial 2-Selmer
groups. The local matrix below admits two columns which extend
this property to arbitrarily many further pairs of primes.

Use \(V=E[2]\) and the cubic field
\(K=\mathbb Q[y]/(y^3-y-8)\). The local conditions at
\(2,431,19417,\infty\) stay fixed. Both radicands are positive,
1 modulo 8 and squares modulo 431 since each is a product of two
transposition primes with sign field \(\mathbb Q(\sqrt{-431})\).
At 19417 a three-cycle has no invariants on the unramified \(V\),
so the local Euler characteristic and duality give \(H^1=0\).
At 73 and 239 the twists retain ramified Kummer conditions.

At any odd transposition prime of good reduction for \(E\), the
local plane has exactly two isotropic lines for the common quadratic
form on \(H^1(\mathbb Q_p,V)\). Denote the unramified one by \(L_p\)
and the other by \(M_p\). Unramified twists give \(L_p\), all
ramified twists give \(M_p\), independently of their unit part.
See [Klagsbrun–Mazur–Rubin, Lemmas 3.7, 5.2, 5.4 and Proposition 5.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=17)
and the [switching argument](HECKE_SHA_EXPONENT.md#a-matrix-for-switching-the-kummer-conditions).
Use the Selmer structure of \(T\) with 73 and 239 switched back
to \(L\) as the reference. We verify its vanishing directly.

In the cubic Kummer description \(H^1(\mathbb Q,V)\) consists of
norm-square classes in \(K^\times/K^{\times2}\). Indeed the
permutation module on the roots splits into the constants and
\(V\). The completed square for \(E\) has cubic
\(g(x)=x^3-3x^2/4-17x/2-31/4\) with root
\(\alpha=(3y^2+7y)/8\), and the Kummer map is \(x-\alpha\).
Here \(T\) is locally \(E\) at two. Order the dyadic roots of
\(y^3-y-8\) by the residues \(24,13,27\bmod32\).
At \(x=0,2,6\) the triples of odd parts modulo eight are
\[
           (7,5,3),\quad (1,5,5),\quad (5,5,1).
\]
All valuations are even. These give eight distinct products,
the full image since \(|E(\mathbb Q_2)/2|=2|E[2](\mathbb Q_2)|=8\).
Thus for norm-square classes with even valuations the precise
condition is that the **second** odd part is 1 modulo four.

The reference structure forces even valuations at every odd
prime. This follows from unramifiedness at good primes and at
the two switched vertices, and from the three-cycle at 19417.
At 431 use the simple root and the ramified
quadratic pair of the division cubic. On the monic twist model
the roots are a common 431-adic unit times the original roots.
For integral \(x\) only one of the two factors can have positive
valuation, and both residue degrees are one, so the norm forces
even valuation. Negative \(x\)-valuation is even by the monic
cubic equation. This suffices by continuity off the two-torsion.
The field \(K\) has class number one and norm-one unit generator
\(\eta=13-6y\) with dyadic readings \((5,7,3)\). Thus only the
trivial class survives at the reference structure.

A single switch at \(q\) from \(L_q\) to \(M_q\) produces a
unique nonzero class \(a_q\). The dimension is at most one by
localisation modulo \(L_q\) and odd by
[Klagsbrun–Mazur–Rubin, Theorem 3.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9).
This applies also to the two restored primes. The classes are
independent since \(a_q\) is ramified at its own vertex
and unramified at the other vertices. For a finite vertex set they form a basis
with those places relaxed, by injectivity of the ramified
coordinates. In the local coordinates \(L_p,M_p\) the latter
coordinates give the identity matrix and the former a matrix
\(H\) with diagonal zero. The local cup products of \(a_p,a_q\)
sum to zero, giving \(H_{pq}=H_{qp}\). Switching at exactly
\(I\) therefore gives \(\ker H[I,I]\).

Here the ordered vertices are \(73,239,7,103,107,131\).
Use the following representatives \(a_q=q w_q\eta^{e_q}\).

| \(q\) | \(w_q\) | \(e_q\) |
|---:|:---|---:|
|73|\(9-4y\)|0|
|239|\(2y^2+2y-13\)|0|
|7|\(2y^2+4y+7\)|1|
|103|\(4y^2+8y+15\)|0|
|107|\(3y^2+7y+13\)|0|
|131|\(-y^2+y+5\)|1|

Indeed \(w_q\) is integral of norm \(q\). In the splitting
\((1,2)\) the degree-one valuation must be even, so the only
ramified parity is \((0,1)\). The displayed classes have this
parity and no other odd valuations. The dyadic condition determines
the unit correction uniquely, so the single-switch existence proof
identifies them without assuming sufficiency of the valuation tests.

For \(p\ne q\) read \(H_{pq}\) as the nonsquare bit of \(a_q\)
at the degree-two prime over \(p\). This detects the unramified
line because the norm determines the degree-one square class.
As a diagonal check, after removing \(p\) from the degree-two
component of \(a_p\), its bit must equal that of
\(\alpha_{\rm lin}-\alpha\), with \(\alpha_{\rm lin}\) the simple
linear root. Indeed the local rational two-torsion on the ramified
twist gives this difference times the twisting parameter. The
unit part of that parameter becomes square in the quadratic
residue field. We obtain
\[
 H=\begin{pmatrix}
 0&0&0&1&1&1\\
 0&0&1&1&0&1\\
 0&1&0&1&0&0\\
 1&1&1&0&1&1\\
 1&0&0&1&0&0\\
 1&1&0&1&0&0
 \end{pmatrix},\qquad
 s=(1,0,0,0,1,0)^t,\quad t=(0,1,0,0,0,0)^t .
\]
Keep the first two vertices throughout. Include the next pair
for \(721=7\cdot103\) and the last pair for \(14017=107\cdot131\).
Writing \(H_I=H[I,I]\), the checks over \(\mathbb F_2\) are

| Twist of \(T\) | Size | Rank | \(s_I^t H_I^{-1}t_I\) |
|---:|---:|---:|---:|
|1|2|0|undefined|
|721|4|4|1|
|14017|4|4|1|
|10106257|6|6|1|

This already certifies \(c_F\in8\Sha\setminus16\Sha\) and minimum
Brauer order 16 at the biquadratic field. It certifies two factors
of order 16 in \(X\), with all others killed by four. It uses no
assumption about smaller factors and does not exhibit a central
simple algebra by generators and relations.

## Extending the same field indefinitely

For each successive pair \(p_i,q_i\), specify their columns on
the six initial vertices to be \(s,t\) respectively. Among new
vertices put no edges of like kind, and set
\[
                     H_{p_i q_j}=[i<j].
\]
This includes zero within each pair. The prescription is symmetric
by filling in the transpose. At each step select one fresh prime
at a time, congruent to 1 modulo 8 and nonsquare modulo 431.
The latter condition means transposition because the quadratic
field is \(\mathbb Q(\sqrt{-431})\). The conditions are compatible
in the compositum of the residual and cyclotomic fields, whose
intersection is exactly the quadratic field if the modulus includes
431. For a fixed lift of that automorphism,
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
assigns evaluations of the independent earlier classes arbitrarily
in \(V/(\sigma-1)V=\mathbb F_2\) while preserving the abelian and
residual actions. Chebotarev in the finite compositum with their
cocycle fields supplies infinitely many choices. Exclude all
previous primes and the original bad places. Reciprocity determines
the reverse entries. No infinite simultaneous Frobenius prescription
is needed.

There is an effective rule using just the fixed cubic field. Test
candidates in increasing order above 131, skipping used primes and
imposing the two residue requirements. Evaluate the earlier
representatives at the new degree-two prime and take the first
candidate with the required column. For the next step choose a
generator of norm \(q\) of the new degree-one prime (possible
by class number one and a sign change), multiply by \(q\) and
make the unique unit correction at two as before. This describes
the whole tower without constructing the Chebotarev fields.
The first three pairs after the seed are
\[
  (2689,1201),\qquad (9721,149873),\qquad (144593,2801).
\]
The checker also tests all 31 nonempty products through degree
32 directly. The detecting orders along this chain, starting
over \(\mathbb Q\), are \(4,8,16,32,64,128\).

For any selected initial mask and any \(k>0\) selected new pairs
in increasing order, the new cross matrix is the strictly upper
triangular all-ones matrix above the diagonal. If \(H_I\) is
invertible, eliminate the initial coordinates. Its inverse is
alternating, so the like-kind blocks stay zero. The cross matrix
acquires a one in every position by the last column of the table.
It is now lower triangular with diagonal one. For the empty initial
mask just the two roots remain. The restricted \(s,t\) are the
two standard basis vectors. Order the roots on opposite sides
before the new vertices, placing vertex 239 with the \(p_i\).
The cross matrix becomes
\[
 \begin{pmatrix}0&\mathbf1^t\\ \mathbf1&([i<j])_{i,j=1}^k\end{pmatrix}.
\]
Expansion along the last row leaves an upper triangular minor
with diagonal one. This proves invertibility in both cases.

Adjoin \(\sqrt{p_i q_i}\) successively to the biquadratic seed.
The disjoint prime supports give independence. Every nonempty
finite product of the radicands now gives a twist of zero
2-Selmer dimension. The characters of any finite subfield are
among these products and the trivial character. Applying the
trace lemma and the full torsion proposition proves the theorem.
In fact no point exists even over the union, since a point would
already be defined over a finite stage.

## A second tower keeping all rational primary groups equal

**Corollary (A tower with all character groups fixed).**
There is also a totally real multiquadratic tower satisfying the
same divisibility and Brauer conclusions over **every** finite
subfield, in which every rational character twist has rank zero
and two-primary group \((\mathbb Z/4)^2\). This is separate from
the explicit seed above.

Use the [two trees and the adjustment of orders](HECKE_SHA_EXPONENT.md#two-trees-and-a-boolean-incidence-matrix)
with the following order of choices. Fix the two auxiliary roots
once. At stage \(i\) append only the pairs indexed by
\(\max D=i\) in each tree. Their edges involve just those pairs
and their prescribed parents. In particular the matrix on all
previous vertices does not change. Require the new graph primes
to avoid every earlier adjustment prime and, if desired, to be
squares there. These are finitely many abelian labels, compatible
with the same transposition evaluations. The reference Selmer
structure and every single-switch class are defined independently
of how many later vertices are added.

Before starting stage \(i+1\), apply the two-prime adjustment to
the new radicand only. Indeed for any subset \(I\subseteq[i]\)
the two marked generators of its plane have coordinates
\(\sum_{D\subseteq I}a_{v_{j,D}}\), \(j=1,2\), by the tree
calculation. This holds before the new adjustment since all
earlier adjustments are locally square at the original places,
have zero local cohomology at their three-cycle primes and do
not affect the choice between the two lines at a graph prime.
The subset incidence matrix has diagonal one and is triangular
in inclusion order. Hence the planes are in direct sum, and their
exterior squares are independent.

Apply [the simultaneous lifting theorem at exactly two primes](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
with [the fixed-count argument](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
to the finite list with \(i\in I\). The common module is \(V\)
with its Weil pairing. Use individually admissible primes, with
the old bad, graph and adjustment places in the fixed set. The
first and second bits can be set to zero and one respectively
on every new plane, with positive relative proportion
\(4^{-2^{i-1}}\). This uses a fresh finite problem at each step,
with no uniform estimate in \(i\). Multiplying just the new
radicand by that product fixes the new groups and changes none
of the completed twists. All supports remain disjoint. Thus the
induction continues indefinitely.

For a finite subfield of degree \(n\), its characters are a
sublist of those in a sufficiently long prefix. Their planes
are still in direct sum. Consequently the sum of the signed
restrictions is injective on elements killed by two, hence
injective, and the joint trace is onto by duality as in
[the exponent proof](HECKE_SHA_EXPONENT.md#the-last-doubling-is-a-sum-of-exterior-squares).
Lift the tuple \(([Y],0,\ldots,0)\), with the first entry on
the trivial character. Character orthogonality gives \(n\) times
the lift equal to \(i[Y]\), and kills the primary group by
\(4n\). This proves the claimed divisibility, and the full
torsion proposition gives the same minimum \(4n\).

## Scope and replay

For comparison [Biswas, Ramachandran and Samanta, Corollary 1.6](https://arxiv.org/pdf/2410.15125#page=3)
obtain unbounded obstruction exponents by varying the variety and
using odd primes. Here the curve and the prime are fixed. The
variable is the ground field.

Run the [certificate](hecke-slice-profiles/replay/check_brauer_tower.py)
with Python 3 and PARI/GP from the repository root.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_brauer_tower.py

It reuses the pencil and local obstruction at 19417 from
[the individual calculation](hecke-slice-profiles/replay/check_prime_pairing.py)
and the certified cubic field setup from
[the Selmer calculation](hecke-slice-profiles/replay/check_selmer_line.py).
The local matrices, the extension columns and the ranks through
degree 32 are recomputed. The infinite step and Brauer statements are written
arguments.

## All multipliers on one field tower

**Corollary (A common tower for every Brauer multiplier).**
In the [simultaneous prescription theorem](HECKE_SELMER_SPECTRUM.md#what-survives-multiplication-by-the-field-degree)
one may keep every prescribed rational group and also realise, for
each \(h\ge1\), a fixed locally soluble genus-one curve \(C_h/\mathbb Q\)
of period and index two whose least detecting Brauer order over each
finite subfield \(F\) is \(2^h[F:\mathbb Q]\), both in the full group
and modulo constants. These are torsors of different rational twists
of \(E\), all with its residual module.

Reserve independent squareclasses \(a_h\) outside the character space
of the field tower and prescribe \((\mathbb Z/2^h)^2\) on \(E^{a_h}\).
Even the groups on all \(a_h d_w\) with \(w\ne0\) can be assigned
independently. The simultaneous formula applies to the whole coset
\(a_h U\) since all its residual Selmer spaces are independent.
A primitive rational generator \(y\) on the distinguished summand
gives \(C_h\) of class \(2^{h-1}y\). With \(n=[F:\mathbb Q]\) its
restriction lies in \(2^{h-1}n X(E^{a_h}/F)\) but not in
\(2^h n X(E^{a_h}/F)\) by projection inside \(nX\) to this summand.
Using an exponent bound on the entire upstairs group instead would fail
when another summand is larger. The [full torsion test](#which-part-of-the-brauer-group-is-tested)
and compactness give the result as in the
[proof in V, Chapter 10](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-v/characters.tex).
This is an existence theorem and does not specify the radicands of
the earlier explicit example.
