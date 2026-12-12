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

The upper bounds use [Pagano, Theorem 1.1 and Corollary 1.2](sources/pagano-quadratic-3-torsion-second-moment-2026-12-03.pdf).
The lower bounds are independent of torsion moment estimates. The table holds over \(\mathbb Q\) for each \(\varepsilon>0\).

| Degree | Group and action | Lower bound | Upper bound |
| --- | --- | --- | --- |
| 9 | \(G_2\), affine | \(X^{1/4}\) | \(X^{1/4}\) |
| 18 | \(G_2\), regular | \(X^{1/9}\) | \(X^{1/9}\) |
| 36 | \(S_3\times S_3\), regular | \(X^{1/18}(\log X)^2\) | \(X^{1/18+\varepsilon}\) |
| 27 | \(G_3\), affine | \(X^{1/12}(\log X)^2\) | \(X^{1/12+\varepsilon}\) |
| 108 | \(G_3\), regular | \(X^{1/54}(\log X)^2\) | \(X^{1/54+\varepsilon}\) |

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

Let \(B\) be a fixed finite abelian group of odd order and let \(H=C_2^r\) with \(r\ge1\) act on it. Put \(G=B\rtimes H\) and fix any faithful transitive permutation representation. For \(h\in H\setminus\{0\}\) let \(a_h\) be the index of the permutation \((0,h)\), the degree minus its number of cycles. Write
\[
 a=\min_{h\ne0}a_h,\qquad
 I=\{h\ne0:a_h=a\},\qquad b=|I|.
\]

In this action we have
\[
 N_G(X)\gg_G X^{1/a}(\log X)^{b-1}.
\]
If the global minimum index is attained by involutions only, these are the power and logarithmic exponents of the classical Malle lower prediction over \(\mathbb Q\). In fact all order-two lifts of a given \(h\) are conjugate by \(B\). The order-two equation forces the translation into the minus component for \(h\), where multiplication by two is invertible. Different \(h\) remain distinct by projection, and inversion fixes involutions. In the regular action \(a=|G|/2\), \(b=2^r-1\). For example, the regular action of \(S_3^r\) gives
\[
 N_{S_3^r}(X)\gg_r X^{2/6^r}(\log X)^{2^r-2}.
\]
The argument also permits a nonfaithful action of \(H\) on \(B\) if the chosen permutation representation of \(G\) is faithful.

#### Constructing the quotient with prescribed tame inertia

Choose \(L\) greater than the generator rank of \(B\) and fix \(L\) distinct odd auxiliary primes \(q\equiv1\bmod\exp(B)\), avoiding divisors of \(2|B|\). Take \(M\) divisible by \(8\), by all these primes and by every prime of \(|B|\). For each \(h\in I\) choose one variable positive squarefree integer \(x_h>1\) congruent to one modulo a common multiple of \(M\). Complete the span of \(I\) in \(H\) by a fixed list of extra vectors and assign to each extra vector a different fixed prime congruent to one modulo \(M\). Require the variable integers to be pairwise coprime and congruent to one also modulo all these extra primes. These extra factors are constants. Write \(x_h\) for both types of assigned factors.

For each character \(\chi:H\to\{\pm1\}\) put
\[
 d_\chi=\prod_{\chi(h)=-1} x_h.
\]
This defines an injection of the character group into rational squareclasses, since the labels span \(H\) and their supports are disjoint and nonempty. The compositum \(E\) of the quadratic fields with radicands \(d_\chi\) has group \(H\) by the squareclass pairing. A prime of \(x_h\) has inertia generated by \(h\), as can be tested on every character. All nontrivial quadratic subfields are real and every auxiliary prime splits completely.

#### A uniform odd lift

The sign idempotents \(|H|^{-1}\sum_{h\in H}\chi(h)h\) act on \(B\) because it has odd order. Write \(B=\bigoplus_\chi B_\chi\). For nontrivial \(\chi\) with \(B_\chi\ne0\), set \(K=\mathbb Q(\sqrt{d_\chi})\). We need an abelian extension of \(K\) with group \(B_\chi\) on which the quadratic involution acts by inversion, of conductor dividing the fixed product of the auxiliary primes.

Here are details for higher prime powers in the kernel. For each odd \(\ell\mid |B|\), write \(\ell^e\) for the \(\ell\)-part of the exponent of \(B\). On the \(\ell\)-part the minus projection is exact. Each split \(q\) contributes a cyclic minus summand of order divisible by \(\ell^e\) to the residue unit group, from the exchanged pair of factors. The image of global units in this minus group is cyclic by the real quadratic unit theorem and the absence of odd roots of unity of order greater than one. The same cyclicity for imaginary quadratic fields follows from their finite cyclic unit groups, as needed below for degree 54. If there are \(L\) auxiliary primes, the quotient by that image contains at least \(L-1\) invariant factors of order at least \(\ell^e\). Indeed the residue group surjects onto \((\mathbb Z/\ell^e)^L\), and quotienting this target by one vector leaves at least \(L-1\) full factors by elementary divisor theory.

This quotient of the minus residue group embeds in the minus ray class group by the ray exact sequence. For finite abelian \(\ell\)-groups, an embedded subgroup with \(j\) cyclic factors of order at least \(\ell^e\) forces at least \(j\) such factors in the ambient group. Apply the injection to the \(\ell\)-torsion of the images under \(\ell^{e-1}\). Thus the ambient minus ray group has the desired quotient when \(L\) exceeds the largest required generator rank. Combine the odd primes and apply class field theory. The kernel is invariant under conjugation, which acts by inversion on the quotient. The resulting extension over \(\mathbb Q\) has group \(B_\chi\rtimes C_2\) because an extension with coprime kernel and quotient splits. For the trivial character use a fixed abelian extension over \(\mathbb Q\) from the auxiliary cyclotomic fields, taking enough cyclic factors.

Over \(E\) each of these odd groups survives in full by coprimality. Their joint Galois group over \(E\) is a subgroup of \(\bigoplus B_\chi\) projecting surjectively to each summand, stable under \(H\). The same character idempotents force equality. Over \(\mathbb Q\) the extension splits by coprimality, giving the required \(G\). Indeed in either splitting step, for an additive factor set \(c(h,k)\) of a section, put \(u(h)=|H|^{-1}\sum_t c(h,t)\) in the odd kernel, using the relevant quotient \(H\). Averaging the cocycle identity yields \(c(h,k)=u(h)+h u(k)-u(h+k)\). Subtract \(u\) from the section.

#### Discriminant and multiplicity

Outside the auxiliary primes, fixed quotient factors and primes of \(2|B|\), the only ramification is from the variable \(x_h\). Every odd lift is unramified relatively there, so inertia maps isomorphically to the prescribed order-two inertia in \(E\). The tame index formula in the chosen permutation action gives
\[
 |\operatorname{Disc}|\ll_G\left(\prod_{h\in I}x_h\right)^a.
\]
All radicands are \(1\bmod 8\), so two is unramified. Every ramified prime avoids \(2|B|\) by construction, including the fixed primes. Thus ramification is tame throughout, and the index at a fixed prime is bounded by the degree. Take the fixed field of a point stabilizer to realize the specified action. Faithfulness ensures that its normal closure is the constructed field.

The odd kernel \(B\) is characteristic as the largest normal odd-order subgroup. From the quotient field and an identification of its group with \(H\) one recovers every variable factor from the prime inertia labels away from the fixed set. There are boundedly many identifications. Thus distinct tuples have uniformly bounded multiplicity even after forgetting the marking of the field.

#### Counting lemma

For fixed \(b,M'\) there are \(\gg_{b,M'}T(\log T)^{b-1}\) ordered tuples of pairwise coprime squarefree \(x_i>1\) congruent to one modulo \(M'\) with product at most \(T\). To see this take dyadic intervals \([2^{j_i},2^{j_i+1})\) in each variable and impose \(\sum_i j_i=\lfloor\log_2 T\rfloor-b\), with each \(j_i\ge(\log_2 T)/(3b)\). There are \(\gg_b(\log T)^{b-1}\) pairwise disjoint boxes of volume \(\asymp_b T\) and every side length tends uniformly to infinity.

In each box impose the required progressions and the squarefree and pairwise conditions at primes up to a fixed \(P\) by CRT. The density is bounded below independently of \(P\) since each unrestricted prime forbids at most \(O_b(1/p^2)\) of the residues, with strictly positive local density. The remaining large primes cost \(O_b(\sum_{p>P}p^{-2})\) of the box volume. Indeed on \([L,2L)\) the number of multiples of \(q\) is at most \(2L/q\), valid also when the count is zero. Apply this to \(p^2\) in one coordinate or \(p\) in two. Choose \(P\) large, then the side lengths large. Summing proves the lemma.

#### The five actions

For \(G_2\) there is one nonzero sign, of index four on nine points and nine in the regular action. For the other three rows all three nonzero signs have minimal involution index. In the regular actions their indices are \(18\) and \(54\). On the affine space of size \(27\) an even double flip fixes three points and exchanges twelve pairs. Thus \(b=3\) in all three rows. Concretely, the quadratic radicands are \(xy,xz,yz\) for three coprime factors. Two independent characters suffice for \(S_3^2\) and all three are used for \(G_3\). Pairwise gcds recover the factors up to permutation. Taking \(T\) a sufficiently small fixed multiple of \(X^{1/a}\) in the counting lemma proves the table. The construction gives no matching logarithmic upper bound.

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

- The lower construction uses the [ray exact sequence, Theorem 21.8](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec21.pdf)
  and the [tame index formula, pp. 25–26](https://arxiv.org/pdf/2501.18574).
  [Alberts, Corollary 1.7](https://arxiv.org/pdf/1907.06289v3) uses an
  abelian normal subgroup with fixed quotient. Here varying the quotient
  supplies the three inertia labels. [Goel, Theorem 1.1](https://hexagonmath.org/pdf/2612.00875v1)
  requires concentration in the abelian kernel. In the last three rows
  the odd kernel has strictly larger minimum index than the involutions.
  No priority claim is intended.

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
