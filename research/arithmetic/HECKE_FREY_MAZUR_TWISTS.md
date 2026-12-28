# Selmer sizes, quadratic twists and the two-power Frey–Mazur question

Write \(D_h(B)=\operatorname{Sel}_{2^h}(B/K)\) and
\(m_h(B)=\log_2|D_h(B)|\) for an elliptic curve over a number field \(K\).
Let \(N_h(E,A)\) mean \(2^h\)-Selmer near-companionship. Thus for each
\(d\in K^\times/K^{\times2}\) there are maps from \(D_h(E^d),D_h(A^d)\)
to a common abelian group with uniformly bounded kernels and cokernels.
Throughout, \(h\ge1\) is fixed. Bounds can depend on the curves, field
and height, independently of \(d\).

With full \(S_3\) on one two-torsion module, a single log-size difference
detects the next torsion level. Over \(\mathbb Q\) this gives a sharp
cutoff for quadratic twists. The only possible nonidentity partner is
the discriminant twist. The tests below use the \(j\)-line, and the two
last examples survive through **16-Selmer**. Already **32-Selmer** forces
rational isogeny for geometrically isogenous pairs with this image.
A [uniform height](#the-uniform-question) now follows over fields of
bounded degree. Whether 32-Selmer suffices for all rational pairs with
this residual image remains open here.

The full-image deductions use the internal
[two-power theorem and its separation proof](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md).
They inherit its outstanding review obligations. The classification of
torsion congruences over \(\mathbb Q\) is due to Frengley, using
Rouse–Zureick-Brown. We use their results as mathematical inputs.

## One size at one height

**Theorem (Single-height size test).**

Suppose \(K(E[2])/K\) has group \(S_3\), with \(A/K\) arbitrary. Then
\[
 \sup_d |m_h(E^d)-m_h(A^d)|<\infty
 \quad\Longleftrightarrow\quad N_h(E,A)
 \quad\Longleftrightarrow\quad E[2^{h+1}]\simeq A[2^{h+1}]
 \quad(G_K\text{-modules}).
\]
Equivalently the ratios of cardinalities are bounded above and away from
zero. A bound on the absolute difference of the raw cardinalities also
suffices for necessity. We make no converse for that stronger bound.

If the residual modules agree but the next required congruence fails,
write \(i\in[1,h]\) for the last exponent of agreement, i.e. agreement
at \(2^i\) and failure at \(2^{i+1}\). For every \(m\ge1\), infinitely
many common twists satisfy, simultaneously for \(i\le l\le h\),
\[
 m_l(E^d)=2lm+O(1),\qquad m_l(A^d)=2(i-1)m+O(1).                 \tag{1}
\]
The curves can be interchanged. In particular either sign of the log
gap is unbounded, even with the twists square on a prescribed finite
set. This extends the pointwise pair test in the
[modular inverse laws](HECKE_SELMER_INVERSE.md#removing-the-local-matching-assumptions).
There is no assertion here about densities or limiting laws.

*Proof.* The torsion implication is
[Mazur–Rubin, arXiv Theorem 7.12](https://arxiv.org/pdf/1203.0620#page=16).
The maps in the definition bound the ratio in either direction by
\(C^2\) if their kernels and cokernels have orders at most \(C\).
Raw cardinalities are at least one, so bounded additive difference
implies bounded log difference.

First allow rational two-torsion. For \(s=\dim D_1(B)\) we have
\[
                   s-2\le m_l(B)\le ls.                       \tag{2}
\]
Indeed the map from \(D_1\) to \(D_l\) has kernel of order at most
four by the global cohomology sequence (the connecting map factors
through \(B[2^{l-1}](K)/2\)). Multiplication by two to \(D_{l-1}\)
has kernel the image of \(D_1\), since a global lift from \(H^1(K,B[2])\)
of a Selmer class has the same locally trivial image in \(H^1(K_v,B)\).
Induct for the upper bound, starting with \(l=1\).

If the residual modules differ then their fields differ. Equality would
give two identifications of the same group with \(S_3\), differing by
an inner automorphism. When both field degrees are divisible by three,
[Yu, Theorem 4.4](https://arxiv.org/pdf/1610.01195#page=12) raises
either \(s\) by two keeping the other fixed. When the degree for \(A\)
is one or two, [Yu, Theorem 5.2](https://arxiv.org/pdf/1610.01195#page=13)
raises \(s_A\) by two keeping \(s_E\) fixed. These statements concern
actual two-Selmer dimensions. Iterate on the twisted pair, whose residual
fields are unchanged. Now (2) contradicts bounded log difference in
either case. In the second case we only use one direction of growth.

For equal residual modules, put \(F_l=2^{l-1}D_l\subseteq D_1\) as in
[the lifting argument](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#lifts-and-pairings).
Both curves have zero rational two-torsion on every twist. Thus
\(m_l=\sum_{b=1}^l\dim F_b\) and the \(F_b\) decrease by inclusion.

* If \(i=1\), use [Theorem III.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/retention.tex)
  to obtain \(s_E=2m+O(1)\), \(s_A=O(1)\) on a common twist.
  For \(h>1\) apply the lemma on prescribing zero forms to the twisted
  \(E\) with \(h-1\) steps, protecting all old primes and the given set.
  New ramification is at three-cycles for both curves, where the residual
  local cohomology vanishes. Thus both residual groups stay fixed.
* If \(i\ge2\), use the [separation construction](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#producing-the-discrepancy)
  at its parameter \(k=i\), up to the initial twist \(d_0\). In the
  application of the zero-form lemma to \(E^{d_0}\) take \(h-1\)
  steps instead of \(i-1\), with the same protected set. Both residual
  dimensions stay \(2m+O(1)\). On the final twist \(F_h(E^d)=D_1(E^d)\).
  The strict lifts used for comparison are still taken at \(i-1\).
  Their reductions lose at most the fixed log-size of the local
  \(H^1\)'s at that level on the protected original set \(S\).
  The extra three-cycle primes have zero local cohomology at every
  level by filtration. Formula (1) of that proof therefore still gives
  \(m\) invertible two-dimensional blocks on the split inertia space,
  restricted to a subspace of bounded codimension. The step \(i-1\)
  form on \(E^d\) vanishes, so the one on \(A^d\) has rank
  \(2m-O(1)\), and \(\dim F_i(A^d)=O(1)\).

In both cases all \(l\le h\) give \(m_l(E^d)=l s_E\). With \(m_0=0\),
agreement at \(2^i\) gives \(m_{i-1}(A^d)=m_{i-1}(E^d)+O(1)\)
by sufficiency if \(i>1\). All subsequent increments for \(A^d\) are
bounded by \(\dim F_i(A^d)\). This proves (1), including its uniformity
in \(m\). The construction works in either order. \(\square\)

## Which twist can work?

Write \(\delta_E\) for the squareclass of the discriminant of a
Weierstrass equation. Its character is the sign on the three nonzero
two-torsion points. Let \(R_k=\mathbb Z/2^k\) and let
\(C_k=(R_k[\zeta])^\times\) act by multiplication in its regular
representation, where \(\zeta^2+\zeta+1=0\). Write \(C_k^+\) for
the extension by the involution \(\zeta\mapsto\zeta^2\).

**Proposition (The unique character and the Cartan test).**

Over any number field with full \(S_3\) on \(E[2]\), for any
nonsquare \(a\),
\[
 N_h(E,E^a)
 \quad\Longleftrightarrow\quad
 a=\delta_E\text{ in }K^\times/K^{\times2}
 \quad\text{and}\quad
 \rho_{E,2^h}(G_K)\subseteq C_h^+\quad\text{in some basis}.       \tag{3}
\]
In particular \(C_1^+=\mathrm{GL}_2(\mathbb F_2)\). The right side
also characterizes bounded log-size difference by the theorem.

*Proof.* A self-twist isomorphism at \(2^{h+1}\) is an invertible
matrix \(T\) satisfying \(gTg^{-1}=\chi_a(g)T\), writing \(g\) for the
Galois element or its matrix. Modulo two \(T\) is scalar, hence the
identity. A matrix congruent to the identity modulo two commutes with
\(T\) modulo four. Thus \(\chi_a\) is trivial on the residual kernel
since \(T\ne -T\bmod 4\). The only nontrivial choice is sign.

The finite image at \(2^{h+1}\) contains an element \(z\) of order
three reducing to a three-cycle, by Cauchy's theorem and the two-group
kernel. Since \(z-1\) is invertible, \(z^2+z+1=0\). A vector nonzero
modulo two and its translate by \(z\) form a basis, so the centralizer
algebra of \(z\) is \(R_{h+1}[z]\). In particular \(T=b+cz\), with
\(b\) odd and \(c\) even. An odd permutation sends \(T\) to \(-T\),
so \(4\nmid c\), since a scalar unit modulo four cannot change sign
by conjugation. Commuting with \(T\) therefore forces every even
element to commute with \(z\) modulo \(2^h\). This subgroup lies in
\(C_h\) and contains \(z\). Its unique subgroup of order three is
\(\langle z\rangle\), since the units reduce to \(\mathbb F_4^\times\)
with two-group kernel and are abelian. It is characteristic there.
The full image normalizes \(\langle z\rangle\), so acts on \(z\) by
identity or inversion. The centralizer computation gives \(C_h^+\).

Conversely, inside \(C_h^+\) the two actions on \(\zeta\) are
distinguished modulo two by sign. Lift the regular basis and the
standard multiplication matrix for \(\zeta\) to level \(2^{h+1}\).
Then \(1+2\zeta\) has determinant three and transforms by sign
at the higher level because \(1+2\zeta^2=-(1+2\zeta)\). This is
[Frengley's Proposition 3.6](https://arxiv.org/pdf/2111.05813#page=7).
Apply the single-height theorem. \(\square\)

For \(E^u,E^v\) use the relative class \(a=v/u\). Common twisting
reindexes the size function and cancels in torsion comparisons.
In particular for any other \(A\) the set of \(a\) with \(N_h(E,A^a)\)
is empty or a coset of the self-twist group of \(E[2^{h+1}]\).
It has at most two elements.

## The rational classification with full image at two

Put
\[
 J(t)=\frac{32t-4}{t^4},\qquad
 U(u)=\frac{(2u^2-1)^2}{32u^4-32u^2+32u-8}.
\]
Images below are on \(\mathbb P^1(\mathbb Q)\), discarding infinite
\(j\). Denote the two exceptional values by
\[
 j_a=-\frac{18234932071051198464000}{48661191875666868481},
 \qquad
 j_b=-\frac{35817550197738955933474532061609984000}
               {2301619141096101839813550846721}.
\]

**Theorem (Rational quadratic twists).**

Let \(E/\mathbb Q\) have full residual \(S_3\). The identity twist
works at every height. For any other squareclass the following table
is necessary and sufficient for \(N_h(E,E^a)\) or, equivalently, bounded
log-size difference. In every row require \(a=\delta_E\).

| Selmer level | Additional condition |
| --- | --- |
| \(2\) | None |
| \(4\) | \(E\) has CM or \(j(E)\in J(\mathbb P^1(\mathbb Q))\) |
| \(8\) | \(E\) has CM or \(j(E)\in J(U(\mathbb P^1(\mathbb Q)))\) |
| \(16\) | \(E\) has CM or \(j(E)\in\{j_a,j_b\}\) |
| \(2^h,\ h\ge5\) | \(E\) has CM |

For any failed row the log gaps are unbounded in both directions.
For a fixed relative twist \(a\), replacing \(d\) by \(ad\) also
reverses the difference directly.

*Proof.* First, a rational isogeny from a curve with full residual
image can be taken of odd degree. Indeed a minimal-degree one cannot
have a kernel containing all of \(E[2]\), since it would factor through
doubling. A nonzero proper intersection would give a stable line.
An odd isogeny gives isomorphisms on every two-power torsion module
and on every two-power Selmer group, also after twisting, by its dual.
By [Frengley, Lemma 4.1 and proof](https://arxiv.org/pdf/2111.05813#page=10)
a non-CM curve has no isogenous nonidentity quadratic twist, and
a CM curve is isogenous to its twist by the CM field. In the latter
case (3) identifies that field with \(\mathbb Q(\sqrt{\delta_E})\).
This handles CM, including \(j=0\) whenever the image hypothesis holds.

Now take \(E\) non-CM, so \(j\ne0,1728\). The level-four and level-eight
normalizers in (3) correspond to
[Rouse–Zureick-Brown's \(X_7\)](https://users.wfu.edu/rouseja/2adic/X7.html)
and [\(X_{55}\)](https://users.wfu.edu/rouseja/2adic/X55.html).
Their maps to [\(X_1\)](https://users.wfu.edu/rouseja/2adic/X1.html)
and to \(X_7\) are respectively \(J\) and \(U\).
The [moduli interpretation, §2.2](https://arxiv.org/pdf/1402.5997#page=7)
gives the image-containment test. The subgroups contain \(-I\), so
any representative of the given non-CM \(j\) works, since all differ
by quadratic twists. Transposition does not affect the test. On the
regular algebra the pairing \((x,y)\mapsto\operatorname{Tr}(xy)\)
is perfect (discriminant \(-3\)), and multiplication and the involution
are self-adjoint. The checker below also matches the listed generators
to the normalizers. This proves the two rational-function rows.

For the last two rows use [Frengley, arXiv:2111.05813v2, Theorems
1.2–1.3](https://arxiv.org/pdf/2111.05813#page=3),
[Example 3.8](https://arxiv.org/pdf/2111.05813#page=9) and the
exception clause in [Proposition 4.4](https://arxiv.org/pdf/2111.05813#page=13).
Every torsion isomorphism has some unit Weil multiplier, by the
determinant on the exterior square. The list in Theorem 1.2 contains
no level \(2^l\) with \(l\ge5\). Proposition 4.4 uses the prime-power
classification, including the rational points of
[\(X_{441}=X_{\rm ns}^+(16)\)](https://users.wfu.edu/rouseja/2adic/X441.html).
At those levels its only nonisogenous twist cases are the two
\(32\)-congruences of multiplier class three. Theorem 1.3 gives
existence for the discriminant twists at both \(j\)'s. This step uses
no conjecture on composite levels. The single-height test shifts the
exponent down by one. \(\square\)

### Exact examples and replay

**Proposition (Witnesses at all four finite depths).**

The models are in the order \([a_1,a_2,a_3,a_4,a_6]\). In each row
the pair consists of the given curve and its twist by the listed
discriminant class. The last two models are precisely those in
Frengley's Theorem 1.3. The second and third are the examples on
the \(X_7,X_{55}\) pages.

| Model | \(\delta_E\) | \(q\) | \(p\) | Traces at \(p\) | Last Selmer level |
| --- | ---: | ---: | ---: | ---: | ---: |
| \([0,0,0,-1,1]\) | \(-23\) | 3 | 5 | \(-2,2\) | 2 |
| \([0,0,0,-12,20]\) | \(-3\) | 7 | 5 | \(-4,4\) | 4 |
| \([0,1,0,1995,58727]\) | \(-11\) | 3 | 19 | \(8,-8\) | 8 |
| \([0,0,1,-3014658660,150916472601529]\) | \(-2643\) | 23 | 79 | \(-16,16\) | 16 |
| \([0,0,1,-26668521183591560,-1676372876256754456631251]\) | \(-106123\) | 11 | 89 | \(-16,16\) | 16 |

*Verification.* In the completed square \(Y^2=f(x)\),
\(f=4x^3+4a_2 x^2+4a_4x+4a_6+a_3^2\). The cubic has no root modulo
\(q\), and its discriminant is \(16\Delta_E<0\), giving \(S_3\).
For the lower bounds use (3) for row one, \(t=-1/4\) for row two,
\(u=-3/2\) for row three, and Frengley's two congruences for the
last rows. At the good odd prime \(p\) count points on both \(Y^2=f\)
and \(Y^2=\delta_E f\). The trace difference has valuation exactly
\(2,3,4,5,5\) respectively, ruling out agreement one torsion level
higher and also ruling out rational isogeny. Frengley already notes
the use of Frobenius traces after Theorem 1.3. These are explicit
witnesses for that obstruction.

At the first failed level for either exceptional pair, infinitely many
common twists for each \(m\) have
\[
 m_5(E^d)=10m+O(1),\qquad m_5(E^{a d})=8m+O(1).
\]
The first group is free over \(\mathbb Z/32\) of rank \(2m+O(1)\),
whereas the other has only \(O(1)\) factors of order \(32\). This
follows from the proof of (1). The finite counts do not compute these
Selmer groups.

Run the [checker](hecke-slice-profiles/replay/check_frey_mazur_twists.py)
from the repository root with Python 3.12.3, standard library only.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_frey_mazur_twists.py
~~~

The internal run passed all five rows. It checked the displayed
squareclasses, residual and trace witnesses, the indicated parameter
values, the two exceptional \(j\)'s and the generator groups of orders
24 and 96. For the latter, each group normalizes its unique order-three
subgroup and has order \(2|C_k|=6\cdot4^{k-1}\), hence is the entire
normalizer. The computation does not reclassify rational points or
construct a 32-torsion isomorphism.

## Beyond equal j-invariants

**Theorem (Isogeny for geometric pairs and rigidity at the exceptional values).**

Let \(E,A/\mathbb Q\) have full \(S_3\) on \(E[2]\), with \(A\)
otherwise unrestricted. Suppose at least one of the following holds.

* \(E\) and \(A\) are isogenous over \(\overline{\mathbb Q}\).
* One has CM.
* One has \(j\)-invariant \(j_a\) or \(j_b\).

Then \(N_4(E,A)\) holds exactly for the rationally isogenous pairs and
the two exceptional discriminant-twist pairs up to simultaneous twist
and exchange. For every \(h\ge5\), \(N_h(E,A)\) is equivalent to
rational isogeny. Both statements also hold with the bounded log-size
test. The cutoff \(h=5\) is sharp in this union of cases.

*Proof.* We can assume \(E[32]\simeq A[32]\), so the residual sign
characters agree. A sign self-twist at 32 on either curve transfers
to the other by conjugating the isomorphism. The rational table shows
that if one is CM or exceptional, both lie in this list. They cannot
be of different types. On a CM curve the trace of every sign-odd
Galois element on the two-adic Tate module vanishes because of the
isogeny to the sign twist. On either exceptional model a Frobenius
in the table is sign-odd with trace nonzero modulo 32. Any quadratic
twist multiplies the trace of this **Galois element** by a sign,
even if the twisted curve is bad at that prime. This excludes a
mixed pair. The two exceptional values cannot mix either, since their
sign fields have distinct squareclasses. The same exceptional \(j\)
means quadratic twists, so the rational table applies.

For a non-CM geometrically isogenous pair,
\(\operatorname{Hom}_{\overline{\mathbb Q}}(E,A)\) has rank one.
Indeed composition with a fixed dual isogeny embeds it in
\(\operatorname{End}_{\overline{\mathbb Q}}E=\mathbb Z\).
The action on a generator is a quadratic character \(\chi\), possibly
trivial. Thus \(A\) is rationally isogenous to \(E^\chi\) by descent.
This isogeny can be taken of odd degree, so \(E[32]\simeq E^\chi[32]\).
A nontrivial \(\chi\) forces the exceptional case already handled.

It remains to justify the CM–CM case. In fact agreement at **eight**
suffices for two CM curves with full residual image. Here are details
to account also for the extra units at \(j=0\).

1. The CM fields coincide with the common sign field \(F\).
   Identify both geometric endomorphism algebras with \(F\) by their
   action on invariant differentials defined over \(\mathbb Q\). This
   identification is Galois-equivariant and injective in characteristic
   zero. In particular \(G_F\) fixes all endomorphisms. The two curves
   are geometrically isogenous. Indeed after scaling, their complex
   lattices are commensurable lattices in \(F\), since each rational
   span is one-dimensional over \(F\). A resulting complex isogeny
   descends to \(\overline{\mathbb Q}\) by its finite torsion kernel
   and the isomorphism of the quotient with the target. It intertwines
   the two \(F\)-actions by the differential identification.
2. On each rational two-adic Tate module the algebra
   \(L=F\otimes\mathbb Q_2\) acts faithfully, with centralizer \(L\)
   (a two-dimensional étale algebra in dimension two). Faithfulness
   follows also from the lattice description by tensoring the rational
   span with \(\mathbb Q_2\). Thus the \(G_F\)-action is by units of
   \(L\), say \(r_E,r_A\). A residual three-cycle in \(G_F\) has
   irreducible separable characteristic polynomial modulo two.
   Its lift generates the unramified quadratic field \(L\) and its
   integral algebra is the full ring of integers \(\mathcal O\),
   since the polynomial discriminant is a unit. The Tate lattice is
   free of rank one over \(\mathcal O\), as a torsion-free lattice
   over a discrete valuation ring. On these lattices the determinant is the norm to \(\mathbb Z_2\).
   The character \(r_A/r_E\) has
   finite image. It describes the action on a geometric isogeny in
   the rational Hom space over \(F\), and that isogeny is defined
   over a finite extension.
3. On reduction modulo eight a module isomorphism conjugates the
   algebras generated by \(G_F\), both equal to \(\mathcal O/8\).
   It therefore gives \(r_A\equiv r_E\) or
   \(r_A\equiv\overline{r_E}\) throughout \(G_F\) modulo eight.
   These are the only automorphisms, by the two simple roots of
   \(X^2+X+1\) and unique lifting. The first case forces equality
   integrally, since \(1+8\mathcal O\) is torsion-free (squaring
   raises the valuation of the difference from one by exactly one,
   and odd powers preserve it).
4. The conjugate case is impossible. Choose \(g\in G_F\) with
   cyclotomic determinant \(5\bmod8\). The field \(F\) is unramified
   at two and \(\mathbb Q(\mu_8)\) is totally ramified there. Divide
   \(r_E(g)\) by a cube root of unity to get \(v\equiv1\bmod2\),
   preserving its norm. Then \(\bar v/v\) is congruent modulo eight
   to a root of unity reducing to one. Such roots are \(\pm1\),
   since their squares belong to the torsion-free \(1+4\mathcal O\).
   In the basis \(1,\zeta\), the congruence \(\bar v=v\bmod8\)
   makes \(v\) scalar modulo eight, of norm \(1\bmod8\).
   The congruence \(\bar v=-v\bmod8\) makes it an odd multiple of
   \(1+2\zeta\bmod8\), of norm \(3\bmod8\). Neither is five.
5. The geometric Hom space tensored with \(\mathbb Q\) is a line over
   \(F\), by composing with the inverse of an isogeny up to isogeny.
   Equality of the characters makes \(G_F\) act trivially on this
   line, since the Tate action detects nonzero morphisms. Complex
   conjugation acts semilinearly. For a nonzero vector \(w\), either
   \(w+\bar w\) is a nonzero invariant, or \(w\) is anti-invariant
   and multiplying by a trace-zero element of \(F^\times\) gives
   an invariant. Clearing denominators gives a rational isogeny.

This exhausts the stated cases. The odd-degree observation gives the
converses, and the explicit trace witnesses exclude the exceptions
from \(N_5\). \(\square\)

## The uniform question

[Mazur–Rubin, Question 4.2](https://arxiv.org/pdf/1203.0620#page=6)
asks for a degree-only cutoff for **all** moduli. The
[graph discriminant argument](HECKE_UNIFORM_KUMMER_EXPONENT.md#the-uniform-bound)
gives such a cutoff from a uniform endomorphism-ring theorem for
abelian surfaces. Its input is independent of the Selmer results.

**Corollary (Uniform Selmer height).**

Put \(a=\operatorname{ack}(6,11)\) in Mathlib's convention and
\(h(d)=\lfloor\log_4((ad)^a)\rfloor\). For every number field \(K\)
of degree at most \(d\), any \(E,A/K\) with full \(S_3\) on \(E[2]\),
and every \(h\ge h(d)\), the following are equivalent.

* The absolute difference of \(m_h\) on all common twists is bounded.
* \(N_h(E,A)\) holds.
* \(E\) and \(A\) are \(K\)-isogenous.

*Proof.* By the single-height test either Selmer condition gives
agreement at \(2^{h+1}\). Its square is strictly larger than \((ad)^a\),
forcing \(K\)-isogeny. A least-degree \(K\)-isogeny has odd degree
by residual simplicity, as in the rational classification. It therefore
identifies the division modules at all two-power levels, giving both
converses. Only the cutoff is uniform in the curves. \(\square\)

Over \(\mathbb Q\) the least sufficient height is at least five by
the exceptional twists. By the geometric-pair theorem above and
[the order-32 test](HECKE_UNIFORM_KUMMER_EXPONENT.md#the-remaining-cutoff),
it is five exactly if no geometrically nonisogenous rational pair
with this residual image gives a transcendental class of order 32
on its product Kummer surface. Any such pair must be non-CM with
neither \(j\) exceptional. The extra-digit equivalence used here
still requires the stated image hypothesis.

## Smaller images for quadratic twists

**Proposition (Cyclic cubic and reducible residual images).**

Let \(K\) be any number field, \(M=K(E[2])\), \(A=E^a\).
For a cyclic cubic \(M/K\), only \(a=1\) works at any height.
If \([M:K]\le2\), a necessary condition at every height is
\[
                        a\in\langle -1,\delta_E\rangle .        \tag{4}
\]
These conclusions hold even for the bounded log-size test. In all
excluded cases there are common twists with \(\dim D_1(E^d)\)
arbitrarily large and \(\dim D_1(A^d)\) bounded. The roles can be
reversed. In particular (3) and the cubic case classify rational
quadratic twists whenever \(E(\mathbb Q)[2]=0\).

*Proof.* Take a fixed set \(S\) of places including infinity, two,
both bad sets and ramification of \(a\). Write \(V=E[2]\), with
binary Weil pairing \(e\). At an odd prime \(p\notin S\) split in
\(M\), identify a class by its inertia and Frobenius values in \(V\),
choosing a fixed Frobenius lift. When \(d\) ramifies, the local
condition for \(E^d\) is the graph over inertia of
\[
 B_p+\lambda_p I,\qquad
 B_p=(\rho_{E,4}(\sigma_p)-I)/2\bmod 2 .
\]
Here \((-1)^{\lambda_p}=\chi_d(\sigma_p)\). The calculation in
[Volume III, (N1)](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/retention.tex)
uses just local splitting. Inertia by sign leaves exactly \(V\) as
the local two-primary subgroup, and taking halves computes the graph.
We use only primes with \(\chi_a(\sigma_p)=-1\), so the second graph
adds \(I\).

First enlarge \(S\) once to kill the kernel of localization at \(S\)
on classes unramified outside \(S\). The original space of such
classes is finite by
Hermite–Minkowski. A nonzero class restricts nontrivially to \(G_M\).
Indeed \(H^1(\operatorname{Gal}(M/K),V)=0\) by odd order or, in
the order-two case, equality of kernel and image of \(\tau-1\) for
the nontrivial transvection \(\tau\). Detect each by a fresh split
prime by Chebotarev. A class unramified outside the enlarged set and
locally zero throughout is unramified at every added prime, hence old
and zero.

For every such \(p\) we can choose two global classes unramified
outside \(S\cup\{p\}\) with a chosen basis as inertia values. Here is
the required localization argument, including a choice used in the
cubic case. By [Klagsbrun–Mazur–Rubin, proof of Theorem 3.9, space
\(Z\)](https://arxiv.org/pdf/1111.2321#page=7), the image of classes
unramified outside \(S\) in the local sum at \(S\) is Lagrangian for
the elliptic quadratic structure. The same holds upon adding \(p\).
Choose a totally singular complement to the old image, and require
the old coordinates to lie in that complement. The enlarged image
then has two free dimensions left, since projection modulo the
complement is already onto from the old classes. Inertia at \(p\)
is injective on the remaining tuples. Zero inertia
would give an old class with old coordinates zero, hence the zero
class. The two remaining dimensions therefore give the requested
basis classes. Their plane at \(p\) is totally singular and
transverse to the unramified plane. It is one of the two ramified
conditions for \(E\) by [Klagsbrun–Mazur–Rubin, Lemma 3.7 and
Propositions 5.8–5.9](https://arxiv.org/pdf/1111.2321#page=14).

For a list of \(m\) split primes, take one pair of classes for each.
We may prescribe the \(m\) bits \(\lambda_p\) independently. There is
a twist square on \(S\) matching those ramified classes with just one
further ramified prime \(r\). Indeed choose \(b\) by weak approximation,
of valuation zero at finite \(S\), valuation one at the list, with the
desired local classes. Write \((b)=(\prod p)J\). Take a prime \(r\)
outside the set in the ray class of \(J\) for a modulus on \(S\) and
the list deep enough to force local squares, including real signs.
Multiply \(b\) by a ray-trivial generator of \(rJ^{-1}\). No residual
condition at \(r\) is needed.

On the span of the \(2m\) independent classes test just the \(m\)
graph equations. Their nullity gives each true two-Selmer dimension
up to \(O(1)\). For the lower bound impose the remaining conditions
at \(S\) and \(r\), of bounded total dimension (at \(r\) at most four).
For the upper bound every Selmer class is unramified outside
\(S,\{p\},r\). Imposing zero inertia at \(r\) costs at most two
dimensions. Subtract the chosen classes matching all listed inertia
values, leaving a class unramified outside \(S\), a fixed finite space.
Equivalently the span has bounded codimension in the ambient space
before imposing the graph equations.

**Cyclic cubic.** For \(a\ne1\), choose primes successively with
all earlier pairs locally zero at each new prime. To see compatibility,
take \(g\in G_M\) with \(\chi_a(g)=-1\) and a lift \(s\) of a generator
of the cubic group. The product
\(g(sgs^{-1})(s^2gs^{-2})\) still has character \(-1\) and evaluates
to zero on every earlier class by \(1+s+s^2=0\) on \(V\). Apply
Chebotarev to the finite quotient recording these data. Reverse
evaluations vanish by reciprocity. The old coordinates at \(S\)
are in the singular complement, and at the earlier prime the two
inertia vectors pair perfectly with unramified values. Thus all
off-diagonal blocks vanish. Choose the graph matching each plane
for \(E\). It accepts every vector, while the shift by identity
accepts only zero for \(A\).

**Degree at most two.** For \(a\) outside (4) there are infinitely
many primes split in \(M(\sqrt{-1})\) and nonsplit in \(K(\sqrt a)\).
Indeed \(M=K(\sqrt{\delta_E})\) here. Use a basis in which the
residual action is by the identity and the swap \(\tau\) (use a
fixed swap also for trivial image). At each prime choose a global
class \(x_p\) as above with first basis vector as inertia, and take
\(\tau x_p\) as the second class. The swap commutes with the action,
so this is a global class. We no longer require a singular complement
condition on the second class.

Thin to identical localizations of \(x_p\) on \(S\), possible by
finiteness. Let the Frobenius matrix \(C_{pq}\) have as columns the
values of \(x_q,\tau x_q\) at \(p\), using the chosen lift also for
\(p=q\). Every such matrix is in \(\langle I,\tau\rangle_{\mathbb F_2}\),
hence self-adjoint for \(e\) and trace zero. For distinct primes
\(C_{pq}=C_{qp}\). Indeed local reciprocity at \(S\) contributes zero
in the global pairing of any columns from the two pairs. To see this,
replace both by the corresponding columns for one prime, keeping the
same \(S\)-data. At that prime the pairing of \(x_p\) with \(\tau x_p\)
is the sum of two Hilbert self-pairings, zero since \(-1\) is square
there. The pairing of a column with itself is zero by symmetry of
the binary Hilbert symbol and alternation of \(e\). Elsewhere outside
\(S\) both columns are unramified. Now apply reciprocity to the two
different primes. Pairing inertia with unramified Frobenius values
identifies the reverse block with the adjoint, as asserted.

By finite Ramsey, for each \(m\) take \(m\) primes with all off-diagonal
blocks equal to a single \(C\) (four possible colors). Subtracting
the matrix with **every** block \(C\) changes rank by at most two.
The resulting graph equations have diagonal blocks
\[
                   C_{pp}+C+B_p+\lambda_p I .
\]
They have trace zero since
\(\det\rho_{E,4}(\sigma_p)=\mathrm Np\equiv1\bmod4\).
For a trace-zero binary two-by-two matrix \(H\),
\(\det(H+I)=\det H+1\). Choose each bit to make its block singular
for \(E\), hence invertible for \(A\). This gives nullities at least
\(m-O(1)\) and at most \(O(1)\) respectively.

Finally apply (2) at every fixed height and replace \(d\) by \(ad\)
to exchange the curves. \(\square\)

**Corollary (Rational two-torsion).**

For \([M:\mathbb Q]\le2\), the classes in (4) giving \(N_h(E,E^a)\)
are exactly those giving a \(2^{h+1}\)-congruence with that twist.
This follows from the [two-power equivalence](HECKE_REDUCIBLE_HIGHER_SELMER.md)
and gives the [matrix and subgroup tests](HECKE_REDUCIBLE_HIGHER_SELMER.md#consequences-for-twists-and-review-boundary).
At height one, with full rational two-torsion, the minus-one twist works
exactly when the product of consecutive root gaps is square by the
[three-prime test](HECKE_REDUCIBLE_SELMER.md#the-minus-one-twist-and-frengleys-test).
The [single-height size test without image restrictions](HECKE_ODD_ISOGENY_SELMER.md)
also applies to these reducible pairs.

## Review boundary

Check the change from \(i-1\) to \(h-1\) auxiliary primes independently
of the underlying pairing-prescription proof. For the arithmetic
applications, check the normalizer moduli conventions, the CM character
comparison modulo eight, and reciprocity for the swapped columns in
the reducible case. No independent replay, formal verification,
external review or priority determination is claimed.
