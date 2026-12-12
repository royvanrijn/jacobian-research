# Discriminant counts from the quadratic 3-torsion second moment

For a transitive permutation group \(G\), let \(N_G(X)\) count
\(\mathbb Q\)-isomorphism classes of fields of absolute discriminant at most
\(X\) whose normal closure has the specified action on the embeddings.
Define
\[
 G_2=\mathbb F_3^2\rtimes\langle -I\rangle,\qquad
 G_3=\mathbb F_3^3\rtimes
 \{(\epsilon_1,\epsilon_2,\epsilon_3)\in\{\pm1\}^3:
       \epsilon_1\epsilon_2\epsilon_3=1\}.
\]
The sign group in \(G_3\) acts by coordinatewise multiplication. The
affine actions are on the indicated vector spaces. A regular action is left
translation by the full group. In particular \(G_2\) uses scalar inversion.

## Unrestricted counts

Using [Pagano, Theorem 1.1 and Corollary 1.2](sources/pagano-quadratic-3-torsion-second-moment-2026-12-03.pdf),
the following bounds hold over \(\mathbb Q\) for each \(\varepsilon>0\).

| Degree | Group and action | Lower bound | Upper bound |
| --- | --- | --- | --- |
| 9 | \(G_2\), affine | \(X^{1/4}\) | \(X^{1/4}\) |
| 18 | \(G_2\), regular | \(X^{1/9}\) | \(X^{1/9}\) |
| 36 | \(S_3\times S_3\), regular | \(X^{1/18}\) | \(X^{1/18+\varepsilon}\) |
| 27 | \(G_3\), affine | \(X^{1/12}\) | \(X^{1/12+\varepsilon}\) |
| 108 | \(G_3\), regular | \(X^{1/54}\) | \(X^{1/54+\varepsilon}\) |

The entries are up to positive constants, with lower bounds for all
sufficiently large \(X\). There are no restrictions on quadratic
resolvents, relative ramification, signature or local splitting. These
are weak Malle bounds and do not give unrestricted asymptotic equivalents.

Write \(h(d)=|\mathrm{Cl}(\mathbb Q(\sqrt d))[3]|\) for signed squarefree
\(d\ne 1\), and put \(h(1)=1\) for use in enlarged sums. The two results of
Pagano give
\[
 \sum_{\substack{d\ \mathrm{squarefree}\\0<\pm d\le Z}}h(d)^2\ll Z
 \tag{1}
\]
for each sign. Here the fundamental discriminant has absolute value between
\(|d|\) and \(4|d|\). Theorem 1.1 applies to the ordinary ideal class group
in the imaginary case. Corollary 1.2 uses Scholz reflection and the
injective map with squareclass \(d\mapsto -3d\), which increases the
absolute fundamental discriminant by at most a factor of three.

### Upper bounds in degrees 9 and 18

Use the [generalized dihedral conductor transfer](GENERALIZED_DIHEDRAL_COUNTS_FROM_QUADRATIC_TORSION.md#the-transfer-for-an-odd-abelian-kernel)
with kernel \(A=C_3^2\). The unramified multiplicity is \(h(d)^2\).
With \(D_K\) the quadratic discriminant, let \(b\) be the product of
rational primes other than 3 ramifying in the extension over the
quadratic resolvent. For a fixed \(K,b\) the ray-class upper bound is
\(O(9^{2\omega(b)}h(d)^2)\). The discriminants in the two actions are
bounded below by \(|D_K|^4 b^6\) and \(|D_K|^9 b^{12}\), respectively.
Applying (1) before summing over \(b\) leaves convergent series with
terms \(9^{2\omega(b)}b^{-3/2}\) and \(9^{2\omega(b)}b^{-4/3}\).
This gives the two upper bounds without a subpower loss. In degree nine
a reflection fixes one point and has four two-cycles, and a nonzero
translation has three three-cycles. The indices are 4 and 6. The least
index in the regular action is 9.

### Upper bounds in degrees 36, 27 and 108

Realize \(G_3\) as the subgroup of \(S_3^3\) with product of the three sign
characters equal to one. The coordinate projections are onto \(S_3\).
Thus its normal closure is the compositum of three \(S_3\) fields whose
quadratic resolvents have distinct nontrivial squareclasses \(d_1,d_2,d_3\)
with \(d_1d_2d_3\) a square. For \(S_3^2\) use the two coordinate projections,
and define \(d_3\) to be the squareclass of \(d_1d_2\). This third class is
used for indexing only in the two-factor case. In each case the kernels
of the coordinate projections intersect trivially, so counting possible
tuples of \(S_3\) Galois fields bounds the number of normal closures. A
normal closure has a bounded number of subfields in all the degrees here.

Write
\[
 (d_1,d_2,d_3)=(\epsilon_1 xy,\epsilon_2 xz,\epsilon_3 yz),
 \qquad \epsilon_1\epsilon_2\epsilon_3=1,
\]
with \(x,y,z\) positive pairwise coprime squarefree integers. Each prime
in the radicands occurs in exactly two of them, which gives this
representation including at 2 and 3. Let \(R\) be the squarefree product
of the ramified rational primes other than 2 and 3 in the normal closure.
Every such prime has tame cyclic inertia, and its discriminant exponent
is the index of a generator in the specified action. In either regular
action the least nonzero index is half the degree. In the degree-27
action an affine involution has a line of three fixed points and
12 two-cycles, and an element of order three is a nonzero translation
of index 18. An order-six element acts as translation on the fixed
coordinate and as an involution on the two flipped coordinates. It has
one three-cycle and four six-cycles, of index 22. Thus the least index is
\(a=12\) in degree 27, \(18\) in degree 36 and \(54\) in degree 108. In
particular \(R\le X^{1/a}\).

For a fixed \(R\) and fixed resolvents, a coordinate \(S_3\) field with
resolvent \(K_i\) is a cyclic cubic extension over \(K_i\). All its relative
conductors divide the same modulus with exponent 1 at primes above
\(p\mid R\) and \(p=2\), and bounded exponent at primes above 3. At 2,
the relative degree is 3, so any relative ramification is tame. At 3,
Hensel's lemma gives that all units congruent to 1 modulo
\(\mathfrak p^5\) are cubes, since \(v_{\mathfrak p}(3)\le2\). The
ray-to-class exact sequence bounds the number of characters by
\(O(3^{2\omega(R)}h(d_i))\). Each residue unit factor is cyclic, with
at most two such factors per rational prime, and the factors at 2 and 3
are uniformly bounded for maps to \(C_3\). All real places are unramified
in an odd degree cyclic extension. Thus the number of tuples is
\(\ll_\delta R^\delta\prod_i h(d_i)\) for any \(\delta>0\), using two
factors in degree 36 and three in the \(G_3\) counts.

Let \(P=xyz\), \(P_0\) be the part of \(P\) prime to 6, and \(b=R/P_0\).
All primes in \(P_0\) ramify in the quadratic quotient, so \(b\) is an
integer and \(Pb\le6X^{1/a}\). In dyadic boxes \(x\asymp A\),
\(y\asymp B\), \(z\asymp C\), (1) and the divisor bound give
\[
 \sum_{x\asymp A,\,y\asymp B}^{*} h(\epsilon_1 xy)^2
 \ll_\delta (AB)^{1+\delta},
\]
where the star enforces squarefree coprime factors. The same estimate
holds on the other edges. For two factors, Cauchy–Schwarz over the triples
gives \(O_\delta((ABC)^{1+\delta})\), since the missing coordinates in
the squared sums contribute at most \(C\) and \(B\), respectively.
For three factors, apply
\[
 \sum_{x,y,z} f(x,y)g(x,z)j(y,z)\le
 \|f\|_2\|g\|_2\|j\|_2 .
\]
Indeed, Cauchy–Schwarz in \(z\) bounds the inner sum by
\((\sum_z g(x,z)^2)^{1/2}(\sum_z j(y,z)^2)^{1/2}\), and a second
Cauchy–Schwarz in \((x,y)\) gives the displayed inequality. Use the
squarefree coprime condition in each edge function. Summing dyadically
and over the finitely many signs gives \(O_\delta(U^{1+\delta})\) for
\(P\le U\), for every \(\delta>0\) after rescaling the losses. Finally
with \(Z=X^{1/a}\) the total is
\[
 \ll_\delta Z^\delta\sum_{b\le6Z}(6Z/b)^{1+\delta}
 \ll_\delta Z^{1+2\delta}.
\]
The factor \(b\) allows arbitrary relative ramification. The
[degree-54 argument](ABC_FIXED_DIVISOR_CUBIC_DISCRIMINANT_COUNTS.md#a-marginal-second-moment-also-bounds-the-degree-54-fields)
uses the same three-edge inequality with fundamental cubic discriminants.
Its permutation group is \(S_3^3\) acting on the cosets of the order-four
even-sign subgroup. There the product of the three quadratic characters
is the character of \(\mathbb Q(i)\), whereas in the \(G_3\) counts it is
trivial.

### Lower bounds with a fixed set of relative ramification primes

Use positive squarefree \(d>1\) with \(d\equiv1\bmod M\), for
\(M=12\cdot7\cdot13\cdot19\). There are \(\gg T\) such \(d\le T\):
expand squarefreeness by \(\sum_{m^2\mid d}\mu(m)\) to obtain the
positive density \(M^{-1}\prod_{p\nmid M}(1-p^{-2})\), with error
\(O_M(\sqrt T)\). Each of \(7,13,19\) splits in both
\(K_1=\mathbb Q(\sqrt d)\) and \(K_2=\mathbb Q(\sqrt{-3d})\), because the
primes are \(1\bmod 3\) and \(d\equiv1\) at each of them.

For either \(K_i\), take the ray class group of the rational modulus
\(7\cdot13\cdot19\). Its residue unit group has three independent
minus directions modulo cubes, one from each exchanged pair of split
prime factors. The image of global units has dimension at most one
after reduction modulo cubes, since a real quadratic unit group has
rank one with no 3-torsion and \(K_2\ne\mathbb Q(\zeta_3)\) is imaginary
with no 3-torsion in its units. More explicitly, on the finite
3-primary groups the minus summand is cut out by \((1-\sigma)/2\);
this operation is exact. The image of the residue unit group in the
ray class group has minus 3-rank at least two by the ray exact
sequence. A subgroup of a finite abelian 3-group has 3-rank at most
that of the group, as seen on 3-torsion. Hence the ray class group has
a \(C_3^2\) quotient on which conjugation acts by inversion. Class field
theory gives a \(G_2\) extension over \(\mathbb Q\), with a complement
of order two and relative ramification only above \(7,13,19\).

This gives the lower bounds in degrees 9 and 18 by varying \(K_1\).
Every prime dividing \(d\) has order-two inertia and index 4 in the
degree-nine action or 9 in the regular action. Their absolute
discriminants are \(O(d^4)\) and \(O(d^9)\), respectively. The quadratic
resolvent is recovered from the normal closure. In either affine
action used here the sign subgroup is a core-free complement, so
taking its fixed field gives a field with the required normal closure
and permutation action.

For the other three bounds choose a cyclic cubic line over each of
\(K_1,K_2\) using the same ray class construction. The two resulting
\(S_3\) Galois fields have distinct quadratic resolvents and their
compositum has group \(S_3^2\). For \(G_3\) add the fixed \(S_3\) field
\(\mathbb Q(\zeta_3,\sqrt[3]{2})\) with resolvent
\(K_3=\mathbb Q(\zeta_3)\). To check both compositum groups, let \(E\)
be the compositum of the quadratic resolvents. The group over \(E\)
is an \(\mathbb F_3\)-subspace of the coordinate translation space that
surjects onto each coordinate, since \(E/K_i\) has degree a power of
two. It is stable under the quadratic quotient, which acts by distinct
characters on the coordinates. The character projections preserve the
subspace, so it contains every coordinate line. The image over
\(\mathbb Q\) is consequently the whole direct or indicated sign-product
subgroup. For \(p\mid d\) the inertia maps to order at most two in every
coordinate, and to an involution in the quadratic quotient, so it has
order two. In \(G_3\) it flips two coordinates. The discriminants are
therefore \(O(d^a)\) in the respective actions. The factors at the
fixed primes \(2,3,7,13,19\) are bounded in fixed degree by the local
different bound. Finally, a normal closure contains only boundedly many
quadratic subfields, and \(K_1\) determines \(d\). This bounds the
multiplicity of the construction uniformly and proves the three lower
bounds.

## Collisions at arbitrary cubic discriminants

Let \(m(D)\) count cubic fields and \(m_{\mathrm{ord}}(D)\) count
commutative unital cubic rings of nonzero discriminant \(D\), in both
cases up to isomorphism. The ring count includes orders in reducible
cubic étale algebras. For \(X\ge1\),
\[
 \sum_{0<|D|\le X}m(D)^2
 \ \le\ \sum_{0<|D|\le X}m_{\mathrm{ord}}(D)^2\ \ll X .
\]
In particular there are \(O(X)\) unordered pairs of distinct cubic
rings with a common discriminant of absolute value at most \(X\),
and at most \(O(X/T^2)\) discriminants at this cutoff supporting
at least \(T\ge1\) cubic rings. The total number of rings on
discriminants of multiplicity at least \(T\) is \(O(X/T)\).

Write \(D=d g^2\) with \(d\) a fundamental discriminant, allowing
\(d=1\) for positive squares. For nontrivial \(d\), put
\(H(d)=|\mathrm{Cl}(\mathbb Q(\sqrt d))[3]|\) and put \(H(1)=1\).
First bound the number of maximal cubic rings with discriminant
\(d f^2\) by \(C\,9^{\omega(f)}H(d)\) with an absolute constant
\(C\). In the \(S_3\) case the quadratic resolvent is
\(K=\mathbb Q(\sqrt d)\). The cyclic cubic extension over \(K\)
has conductor \(f\mathcal O_K\), by the conductor-discriminant
formula and the correspondence of
[Cohen–Thorne, Proposition 3.6](sources/cohen-thorne-2013-fixed-quadratic-resolvent-v2.pdf).
Equivalently, its conjugation-invariant relative conductor has
norm \(f^2\). At split primes the two conductor exponents are
equal, at inert primes the residue degree is two, and at
ramified primes the norm condition forces an even exponent.
All three cases give the asserted rational modulus.

The ray class exact sequence bounds the order of the quotient
modulo cubes by the ordinary class-group quotient modulo cubes
times the corresponding residue-unit quotient. At a rational
prime \(p\ne3\) of the modulus, the higher local unit groups
have order a power of \(p\) and at most two cyclic residue
groups contribute a factor of three each. At \(3\), local
extensions over \(\mathbb Q_3\) have degree at most two.
Hensel's lemma gives that all units congruent to \(1\) modulo
\(\mathfrak p^{2v_{\mathfrak p}(3)+1}\) are cubes, so the factor
there is bounded uniformly in \(K\) and \(f\). The cyclic cubic
case has \(d=1\) and follows from the same argument over
\(\mathbb Q\) via characters of modulus \(f\). The remaining
maximal cubic rings are the maximal orders in
\(\mathbb Q\times \mathbb Q(\sqrt d)\), or in \(\mathbb Q^3\)
when \(d=1\), with at most one for each such \(d\). This proves
the maximal-ring bound. The same ray bound applies to the Picard
group of the quadratic order \(\mathbb Z+f\mathcal O_K\), since
this Picard group is a quotient of the finite ray class group
of modulus \(f\mathcal O_K\), using the ideals prime to \(f\).
Summing over \(f\) with \(|d|f^2\le X\) gives an \(O(X)\) second
moment for the \(3\)-torsion in the Picard groups of all
quadratic orders, since \(\sum_f 81^{\omega(f)}f^{-2}<\infty\).

For suborders of index \(n\) in a maximal cubic ring, the local
order count of Datskovsky–Wright gives
\(O_\eta(n^{1/3+\eta})\), uniformly in the cubic étale algebra.
Use [Lemke Oliver–Wang–Wood, Lemma 3.9](sources/lemke-oliver-wang-wood-3-torsion-2-extensions.pdf)
for the scope including the split algebras. In the Euler factor
at \(p\), the zeta quotient is
\(\prod_{\mathfrak p\mid p}(1+z^{f_{\mathfrak p}})\) with
\(z=p^{-s}\) when the Dirichlet variable counts the index.
The remaining denominator factors are cyclotomic away from the
factor \(1-pz^3\). The coefficient at \(z^k\) is therefore
\(O((k+1)^C p^{k/3})\) for an absolute \(C\), and the Euler
product absorbs the polynomial factors in \(n^\eta\).

Every cubic ring of nonzero discriminant is an order in a cubic
étale algebra. If its index in the maximal order is \(n\), then
the maximal order has discriminant \(d(g/n)^2\) and \(n\mid g\).
The preceding estimates, \(9^{\omega(f)}\ll_\eta f^\eta\), and
\(\tau(g)\ll_\eta g^\eta\) give
\[
 m_{\mathrm{ord}}(d g^2)\ll_\eta g^{1/3+\eta}H(d)
\]
for every \(\eta>0\), rescaling the auxiliary epsilons. Sum
first over \(|d|\le X/g^2\) using (1) on both signs and the term
\(H(1)=1\). The remaining series is
\(\sum_g g^{-4/3+2\eta}\), convergent for \(0<\eta<1/6\).
This gives the linear moment with an absolute implied constant
once \(\eta\) is fixed. The pair and tail bounds follow by
positivity. Cauchy–Schwarz and the Davenport–Heilbronn first
moment for cubic fields also show that \(\gg X\) distinct
integers of each sign and absolute value at most \(X\) occur
as cubic-field discriminants.

## Biquadratic 3-torsion summed by field discriminant

For biquadratic fields \(L/\mathbb Q\),
\[
 \sum_{|\operatorname{Disc}L|\le X}|\mathrm{Cl}(L)[3]|
       \ll_\varepsilon X^{1/2+\varepsilon}.
\]
Write \(V=\operatorname{Gal}(L/\mathbb Q)\). Extension and
norm between \(L\) and each quadratic subfield \(K_i\) give
on the 3-torsion the identities \(N j=2\) and \(jN=1+\sigma\),
where \(\sigma\) generates \(\operatorname{Gal}(L/K_i)\).
Thus \(j\) identifies the 3-torsion of \(K_i\) with the
\(\sigma\)-invariants. Applying the same identities down to
\(\mathbb Q\) shows that the trivial eigenspace for \(V\)
vanishes. Since 3 is prime to \(|V|\), the three nontrivial
eigenspaces give
\[
 |\mathrm{Cl}(L)[3]|=\prod_{i=1}^{3}|\mathrm{Cl}(K_i)[3]|.
\]
The three quadratic characters have product one. Their squarefree
radicands therefore have the form \(\epsilon_1 xy,\epsilon_2 xz,
\epsilon_3 yz\) with positive pairwise coprime squarefree kernels
and \(\epsilon_1\epsilon_2\epsilon_3=1\).
Conductor-discriminant gives
\(|\operatorname{Disc}L|=\prod_i|\operatorname{Disc}K_i|
\ge (xyz)^2\). The three-edge estimate in the preceding
degree-27 proof now gives the bound at \(xyz\le X^{1/2}\).
There are \(\gg X^{1/2}\) biquadratic fields at this cutoff,
already by fixing one quadratic subfield and varying the
squarefree radicand of a second. The average is consequently
\(O_\varepsilon(X^\varepsilon)\). The constant-limit result of
[Lemke Oliver–Wang–Wood, Theorem 1.1](sources/lemke-oliver-wang-wood-3-torsion-2-extensions.pdf)
has a transposition hypothesis. All three nonidentity elements
of the biquadratic permutation group are double transpositions.

## Degree-54 fields with a fixed quadratic subfield

Let \(H\subset S_3^3\) be the order-four even-sign subgroup
in the standard complement. Fix a squarefree integer \(t\ne0,1\)
and count fields with action \(S_3^3\) on \(S_3^3/H\) and
quadratic subfield \(\mathbb Q(\sqrt t)\). The lower exponent is
\(1/24\), and the upper bound is \(O_{t,\varepsilon}(X^{1/24+\varepsilon})\).
This allows every relative conductor. The quadratic subfield is
unique, since the image of \(H\) in the abelianization is a
codimension-one subspace. Its squareclass is the product of
the three quadratic resolvent squareclasses.

Use the method of the preceding upper bounds with
\(S=\{p:p\mid 6t\}\). Outside \(S\) each prime divides either
zero or two resolvent radicands. Set aside the finitely many
signs and choices on \(S\) to write the three radicands as
\(s_1 xy,s_2 xz,s_3 yz\), where the \(s_i\) are fixed signed
squarefree numbers supported on \(S\), and \(x,y,z\) are
positive pairwise coprime squarefree integers prime to \(S\).
Fixing \(s_i\) merely changes a cutoff in (1) by a constant.
The Frobenius estimate therefore bounds the weighted number
of resolvent triples with \(P=xyz\le U\) by
\(O_{t,\delta}(U^{1+\delta})\) for each \(\delta>0\).

Let \(R\) be the product of all ramified primes of the normal
closure outside \(S\). The degree-54 action has minimum
nonzero index \(24\), by the
[MP7 coset calculation](ABC_MIXED_EUCLIDEAN_PURCHASED_PACKING.md#mp7-a-discriminant-formulation-of-the-balanced-moment).
All primes in \(R\) are tame, hence \(R^{24}\le X\).
The factor \(b=R/P\) allows arbitrary relative ramification
outside the quadratic quotient. For given \(R\) and resolvents
the ray bound in the degree-27 argument gives
\(O_\delta(R^\delta)\prod_i H(d_i)\), with \(d_i\) now the
fundamental discriminants of the resolvents. Its local factors
at \(S\) are bounded in terms of \(t\). At \(Z=X^{1/24}\) the
upper bound is
\[
 O_{t,\delta}\left(Z^\delta
           \sum_{b\le Z}(Z/b)^{1+\delta}\right)
   = O_{t,\delta}(Z^{1+2\delta}).
\]

For the lower bound fix a positive squarefree \(u>1\) with
\([u]\ne[t]\). Choose three rational primes congruent to
\(1\bmod 12|ut|\), so they split in the quadratic fields of
squareclasses \(u,t\) and have residue order divisible by 3.
Take positive squarefree \(d>1\) congruent to one modulo
\(12|ut|\) times those three primes. This is a class of
positive squarefree density. The three squareclasses
\([d],[ud],[ut]\) are independent and have product \([t]\).
At the three fixed primes use the minus ray-class construction
of the preceding lower bounds to obtain one \(S_3\) extension
over each quadratic resolvent. Their compositum is \(S_3^3\)
by the distinct-character projections on the coordinate
translation lines. At each prime of \(d\) the inertia is a
double flip, with index 24 in the degree-54 action. All other
ramification is in the fixed set of primes. The degree-54 field
has discriminant \(O_t(d^{24})\) and determines the compositum
by core-freeness of \(H\). That compositum has only boundedly
many quadratic subfields, so its possible \(d\) have bounded
multiplicity. This gives the lower bound.


## The cyclotomic resolvent and the Jacobian example

Let \(N_j^{\mathrm{cycl}}(X)\) count the degree-\(j\) fields above with
\(G_2\) and quadratic resolvent \(K=\mathbb Q(\zeta_3)\) for
\(j=9,18\). Then
\[
 N_j^{\mathrm{cycl}}(X)\sim C_j X^{1/k_j}(\log X)^7,
 \qquad (k_9,k_{18})=(6,12).
 \tag{2}
\]
Write
\[
 C_*=\frac{(1-1/3)^8}{7!}
       \prod_{p\ne3}(1+8/p)(1-1/p)^8 .
\]
An explicit constant in (2) is
\[
 C_j=\frac{C_*}{432\,k_j^7}
 \left(3^{-e_{j,1}/k_j}+8\,3^{-e_{j,2}/k_j}
             +24\,3^{-e_{j,3}/k_j}+48\,3^{-e_{j,4}/k_j}\right),
 \quad
 e_9=(4,10,16,18),\qquad e_{18}=(9,21,33,37).
 \tag{3}
\]

### Kummer planes and their discriminants

Kummer theory identifies the extensions over \(K\) with planes in
\(K^\times/K^{\times 3}\). Conjugation on the Galois group acts by the
dual action on the plane, twisted by its action \(-1\) on \(\mu_3\).
Thus scalar inversion on the Galois group is equivalent to pointwise
invariance on the Kummer plane. The invariant cube classes are exactly
the image of \(\mathbb Q^\times/\mathbb Q^{\times 3}\). The composite of
inclusion and norm is squaring, and inclusion of the norm of an invariant
class is its square. Every plane thus gives \(K(\sqrt[3]{a},\sqrt[3]{b})\)
for rational cube classes with an ordered basis \((a,b)\). Conversely
each such plane gives a \(G_2\) field, since complex conjugation
has order two and inverts the Kummer Galois group. The affine
field is \(\mathbb Q(\sqrt[3]{a},\sqrt[3]{b})\) for real radicals.
All complements are conjugate, so there is one isomorphism class in
each action per plane. Normal closures are counted as subfields of a
fixed algebraic closure, where isomorphic normal extensions coincide.

For \(p\ne3\), a nonzero row \((v_p(a),v_p(b))\bmod3\) gives inertia of
order three, since an element of valuation prime to 3 has a
totally ramified cubic radical and adjoining radicals of units is
unramified at residue characteristic different from 3. Over the
maximal unramified local extension each unit is a cube, so the two
radicals combined still have inertia of order three. A zero row
gives trivial inertia. This applies also at 2. Thus the contribution
away from 3 is \(B^{k_j}\) where \(B\) is the squarefree product of
primes \(p\ne3\) with nonzero rows.

At 3, write \(\alpha\in\mathbb F_3^2\) for the valuation row and
\(\beta\in\mathbb F_3^2\) for the row of unit cube classes. The group
\(\mathbb Z_3^\times/\mathbb Z_3^{\times3}\) is cyclic of order three,
given on rational units by reduction modulo 9 and passage to the
quotient by \(\{\pm1\}\). A pure cubic local algebra has discriminant
exponent 5 for a nonzero valuation class and exponent 3 for a nonzero
unit class. In the first case choose a generator with radicand of
valuation one and use the Eisenstein polynomial. In the second case
translate \(T^3-u\) by an integer lifting its root modulo 3. The
constant term has valuation one because \(u\not\equiv\pm1\bmod 9\),
and the translated polynomial is Eisenstein. For a trivial local
cube class the algebra is \(\mathbb Q_3\times\mathbb Q_3(\zeta_3)\),
of discriminant exponent 1.

The degree-nine affine permutation character is the sum of the
degree-three permutation characters for the four projective nonzero
linear forms on the translation group, minus three trivial
characters. This follows by partitioning the eight nontrivial
translation characters into four pairs exchanged by inversion.
Conductor–discriminant therefore adds the four pure cubic
discriminant exponents at 3. In the four cases
\((\alpha,\beta)=(0,0)\), \(\alpha=0\ne\beta\), nonzero \(\alpha\)
with \(\beta\) in its span, and independent \(\alpha,\beta\), the
sums are \(4,10,16,18\), respectively. The cases have \(1,8,24,48\)
row pairs. In the regular action the exponents are \(1+2e_9\) by
the [dihedral discriminant identity](GENERALIZED_DIHEDRAL_COUNTS_FROM_QUADRATIC_TORSION.md#the-transfer-for-an-odd-abelian-kernel).

### Summing the local weights

Set \(f(B)=\mu^2(B)8^{\omega(B)}\) if \(3\nmid B\), and zero otherwise.
For each such support \(B\), the tame rows have eight choices per
prime. The summatory function satisfies
\[
 \sum_{B\le T} f(B)\sim C_*T(\log T)^7 .
\]
Indeed its Dirichlet series is \(\zeta(s)^8 H(s)\), where the Euler
factors of \(H\) are \((1+8p^{-s})(1-p^{-s})^8\) away from 3 and
\((1-3^{-s})^8\) at 3. The coefficients of \(H\) are absolutely
summable with weights \(n^{-\sigma}\) for \(\sigma>1/2\).
Convolution with the eightfold divisor function and its elementary
divisor-sum asymptotic gives \(C_*=H(1)/7!\). Prescribing squarefree
divisibility by primes in any fixed finite set changes only the
corresponding Euler factors. In particular, under this summatory
weight the limiting indicators \(p\mid B\) for a fixed finite set of
primes \(p\ne3\) are independent with probabilities \(8/(p+8)\).

Fix \(\alpha\). For a nontrivial additive character of \(\beta\), a
prime with nontrivial unit cube class contributes the sum \(-1\)
over the eight possible rows in place of \(8\). For primes whose
unit cube class is trivial the contribution is 8. Choose a finite
set \(S\) of primes \(p\equiv2\bmod9\), all of nontrivial unit cube
class. The absolute Fourier sum over \(B\le T\), divided by
\(\sum_{B\le T}f(B)\), has upper limit at most
\(\prod_{p\in S}(1-7/(p+8))\) by the finite-set divisibility formula.
The sum of reciprocals of primes \(2\bmod9\) diverges, by the
Dirichlet theorem in its reciprocal-prime form, so this product
can be made arbitrarily small. Character orthogonality now gives
\((C_*/9)T(\log T)^7\) asymptotic for each \(\beta\), for every
fixed valuation row \(\alpha\).

Dependent pairs of global cube classes can be discarded. For a
given support their rows, including the row at 3, lie in one of
the four fixed lines of \(\mathbb F_3^2\). The number of such pairs
is at most \(12\cdot 2^{\omega(B)}\). Over \(B\le T\) this is
\(O(T\log(2T))\) by comparison with the ordinary divisor function.
Each plane has 48 ordered bases. Substituting
\(T=X^{1/k_j}3^{-e_j(\alpha,\beta)/k_j}\) and dividing by 48 gives
(2)–(3).

For the [genus-three Jacobian in HG19](GENUS_THREE_THREE_TORSION_FIELD.md),
the plane is \(\langle[2],[5]\rangle\). Its support is \(B=10\) and
\(\alpha=0\ne\beta\). The discriminants of the real degree-nine
subfield and the full 3-torsion field are \(3^{10}10^6\) and
\(3^{21}10^{12}\), respectively. The counting family is defined by this resolvent and Galois group.
Its definition imposes no geometric realization condition.

## Primary sources and scope of the comparison

- Pagano's [December 3, 2026 preprint](https://github.com/google-deepmind/superhuman/blob/40c1a885f5c9a8fee7fd857fce1d661ceb8210d9/cohen_lenstra/second_moment_3_torsion.pdf)
  states the two signed moment bounds on pp. 2–3 and concludes their
  proofs in §7.2. The imaginary bound comes from the rank-two count,
  with the rank-at-most-one contribution controlled by the first moment.
  The [upstream Lean release](https://github.com/google-deepmind/superhuman/tree/40c1a885f5c9a8fee7fd857fce1d661ceb8210d9/cohen_lenstra)
  covers the imaginary theorem only. Its archive SHA-256 is
  84e672e2158123f4f4e2695c616b0620e03ce07b8e44a54619a42357a5aaf315.
  The challenge statement, its class-group and quadratic definitions,
  the solution entry point and the final theorem were inspected.
  Upstream reports a comparator pass. The formal build and the full
  analytic proof were not independently replayed or audited here.
  The retained primary PDF is byte-pinned and distributed under the
  upstream CC BY 4.0 terms.
- [Alberts, Corollary 1.5 and Definition 1.3](https://arxiv.org/pdf/1907.06289v3)
  already give the fixed-resolvent orders of growth in (2). Take the
  abelian normal subgroup \(C_3^2\) of the transitive group, and fix the
  quadratic quotient realized by \(\mathbb Q(\zeta_3)\). The quotient's
  inversion and the inverse cyclotomic twist cancel on \(C_3^2\), so
  there are eight orbits of minimal-index translations, with index 6
  or 12 in the two actions. [Alberts–O’Dorney, Theorem 1.1 and
  Corollary 1.2 in the corrected version](https://arxiv.org/pdf/2102.11223v2)
  give asymptotic equivalents. The local conditions are unrestricted,
  hence viable, and the lift can be chosen surjective, for instance
  from the Jacobian example. [Alberts, Theorem 1.15 and Corollary 1.17](https://arxiv.org/html/2402.03475)
  give a power-saving framework for these twisted abelian counts.
  The Kummer argument evaluates the leading constants in (3) and
  identifies the Jacobian field in the family.
- [Alberts, Theorem 2.6](https://arxiv.org/html/1804.11318v3) and
  [Alberts–Lemke Oliver–Wang–Wood, Theorem 1.11(ii)](https://arxiv.org/html/2501.18574v1)
  give general upper-bound mechanisms retaining class-group or
  unramified lifting multiplicities. In the latter theorem the
  abelian-kernel minimum is larger than the overall minimum in these
  actions. Their asymptotic case (i) therefore does not follow from the
  moment estimate at the exponent used here.
  [Mehta, Theorem 1.7](https://arxiv.org/pdf/1911.00121) directly treats
  Frobenius groups, including the scalar inversion groups in degrees 9
  and 18, through a pointwise class-group input. The transfer above instead
  sums the exact second-moment weight before the conductor sum.
- [Wang, Corollary 1.2](https://wangjiuya.github.io/research/malle.pdf)
  proves the degree-nine asymptotic for \(C_3\wr C_2\cong S_3\times C_3\).
  The involution in that group exchanges coordinates and has a
  nonzero invariant line. Scalar inversion has no such line.
  [Alpöge's December 7 statements archive](https://alpo.ge/statements_only.tar.gz)
  includes a general weak-Malle upper-bound claim in
  [ClassGroupsAndFields.lean](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/),
  whose stated scope includes these permutation actions and whose
  released statement has a proof placeholder. This announcement
  supplies no input to the counts above. Priority for the unrestricted
  specializations and for the explicit fixed-resolvent constants is
  undetermined.
