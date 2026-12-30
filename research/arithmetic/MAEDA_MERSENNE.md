# Maeda's conjecture in Mersenne dimensions

Let \(m\) be an odd prime. Put
\[
 d=2^m-1,\qquad k=12d+10,\qquad
 f=\det(X-T_2\mid S_k(\mathrm{SL}_2(\mathbb Z))).
\]
Write \(G\) for the Galois group on the \(d\) roots. We study the
second family of [EM3](EIGENCURVE_MONODROMY.md#reaching-classical-weights).
It gives a transposition at two. Thus it remains to show transitivity
and exclude proper systems of equal blocks. For every weight where
we obtain \(G=S_d\), the same conclusion holds for \(T_j\),
\(2\le j\le d\). Indeed \(T_j\) is nonscalar by the integral basis
below, so equality of its values gives an invariant partition with
more than one part. Primitivity makes all its values distinct,
with the same permutation action.

The useful asymmetry is that the **only** singleton at two has the
**highest** slope. It forces one fixed block and determines the sign of
Frobenius on the whole block field. It also ties the highest slope to
the ramified pair halfway down the polygon. This second fact lets us
bound the denominator of a relative trace even if the first pair is
in a different block.

* [M48–M49](#the-only-fixed-block) give the local restrictions, including
  a simultaneous inertia and Frobenius test.
* [M50–M51](#orders-and-the-highest-slope) transfer the intermediate
  order bounds. Once transitivity is known, small trace coranks cost
  progressively less in the index estimate.
* [M52](#prime-exponents-and-comparison-with-weight-22) gives an
  unbounded sequence with minimum divisor \(\gg m\log m\) and
  simultaneous residue-degree-one places.
* [M53–M54](#frobenius-tests) give Frobenius criteria, including a
  one-prime test that can also certify transitivity.
  [M55](#two-exact-certificates) verifies \(S_7\) and \(S_{2047}\)
  by different tests.

**Full symmetry for infinitely many weights remains open.** No
transitivity or distribution of arithmetic Frobenius in varying
weights is inferred from geometric monodromy.

## The only fixed block

Use \(K=3d+2\), so \(k=4K+2\). The basis
\(h_i=\Delta^i E_4^{K-3i-1}E_6\), \(1\le i\le d\), is integral
unit triangular by [BC1](BUZZARD_CALEGARI.md#the-matrix-and-its-reflected-boundary).
As in [the duality argument before M1](MAEDA_PERIOD_ORDERS.md#the-geometric-lattice-and-the-twists),
\(T\mapsto a_1\circ T\) identifies the full cuspidal Hecke order
\(\mathbb T\) with the integral dual. The first \(d\) coefficients
give a dual basis, the Hecke formula gives \(a_1\circ T_i=a_i\), and
commutation with every \(T_i\) gives injectivity. This uses no twist
identity in weight \(2\bmod4\). By self-adjointness and EM3 the roots
are real and distinct, and \(A=\mathbb T_{\mathbb Q}=\mathbb Q[T_2]\).

For a prime \(p\) let \(r_p\) be the corank modulo \(p\) of
\(F=(\operatorname{Tr}_A(T_iT_j))_{i,j=1}^d\), and \(\rho_p\) the
deficit \(d-\#\{\text{inertia orbits on roots}\}\). Write
\(P_h=\{p>2:r_p\ge h\}\) and \(L\) for the least prime divisor of
\(d\), allowing \(L=d\).

**Proposition M48 (The dyadic block and ramification).**
For any invariant partition into \(q\) blocks of size \(b\),
\(bq=d,\ b,q>1\), both \(b,q\ge L\ge2m+1\). Every divisor of \(d\)
is \(1\) or \(7\bmod8\). The decomposition group at two fixes
exactly one block. It contains the singleton, the ramified pair
and exactly \((b-3)/2\) unramified pairs. The other blocks occur in
pairs exchanged by Frobenius.

Suppose \(G\) is transitive. Then \(A\) is a field and the block
field \(B\subset A\) has degree \(q\). In particular
\[
 B\otimes\mathbb Q_2\simeq
 \mathbb Q_2\times \mathbb Q_2(\sqrt5)^{(q-1)/2},
 \qquad
 D_B\equiv
 \begin{cases}1\pmod8&q\equiv1\pmod8,\\5\pmod8&q\equiv7\pmod8.\end{cases}       \tag{84}
\]
Here the second factor denotes a product of \((q-1)/2\) copies
of the unramified quadratic field and \(D_B\) is the absolute
field discriminant. No such \(B\) is Galois. Some odd prime ramifies
in \(B\), and each such prime satisfies
\[
        r_p\ge\rho_p\ge b\,\rho_p(B)\ge b,                     \tag{85}
\]
where \(\rho_p(B)\) is the inertia deficit on blocks. If the
inertia sign on blocks is trivial at that prime then \(\rho_p\ge2b\).

*Proof.* For each prime \(l\mid d\) the order of 2 modulo \(l\)
is \(m\). Thus \(2m\mid l-1\), and 2 is a square modulo \(l\)
since its order is odd. The supplementary law gives the residues.
By [EM3](EIGENCURVE_MONODROMY.md#the-classical-specialization)
inertia at two is a single swap, so it fixes every block and
its ends are together. A lift of Frobenius fixes the ramified
pair pointwise and exchanges all ordinary pairs simultaneously.
The block containing the singleton is fixed. Each fixed block
is a union of local orbits and needs a singleton by oddness.
The ramified pair's block is fixed as well, hence is the same
one. Conversely every choice of the indicated ordinary pairs
works locally. Group the remaining pairs in lots of \(b\) and
put one member of each pair in each of two exchanged blocks.

For transitive \(G\), the functions in \(A\) constant on the blocks
form \(B\), by Galois descent on embeddings. Its local factors follow
from the block permutation. Their discriminant squareclass is
\(5^{(q-1)/2}\) since \(X^2-X-1\) gives the unramified quadratic.
Odd squares are 1 modulo 8. A Galois field with one degree-one
unramified place would split completely there.

Above an inertia orbit of blocks there are at most \(b\) inertia
orbits since each meets a chosen block. The evaluation matrix of
the integral Hecke basis has equal rows modulo a place above \(p\)
on each inertia orbit, and \(F\) is its transpose times itself.
This proves (85). Deficit one on blocks would be a single swap.
Finally \(\sqrt{D_B}\ge q^q/q!>1\) by [the real lattice argument of
M41](MAEDA_INTERMEDIATE_ORDERS.md#weight-388-by-exclusion-of-ramification).
Thus some odd inertia must move blocks. \(\square\)

In particular no fixed nontrivial field embeds unitally in \(A\)
for unbounded \(m\), even without transitivity. Its degree would
divide \(d\), since \(A\) is a vector space over it. For embedded
fields of varying degree \(q>1\) the same volume bound gives
\(\log D_B\ge2q-O(\log q)\). This replaces the bounded-degree
exclusion of [M46](MAEDA_DISCRIMINANT_CHARACTERS.md#simultaneous-exclusions-on-an-unbounded-sequence).
It says nothing about fixed subfields of the normal closure.

## One character across all places

**Proposition M49 (Local packets and signs).**
For the field case of M48 write the squarefree part of \(D_B\) as
\(\delta=\prod_{p\in P_b}p^{x_p}\), \(x_p\in\{0,1\}\). Then
\[
 \prod_p(-1/p)^{x_p}=1,\qquad
 \prod_p(2/p)^{x_p}=(-1)^{(q-1)/2}.                            \tag{86}
\]
The products here and below are over the indicated odd support.
At a prime \(\ell\) of squarefree reduction of \(f\) (a good prime),
partition the labelled factor degrees into packets \(C\) such that
\[
 t_C=\sum_{a\in C}a/b\in\mathbb Z,\qquad t_C\mid a\quad(a\in C).
                                                                    \tag{87}
\]
Some such partition must have
\(\prod_p(\ell/p)^{x_p}=(-1)^{q-\#\{C\}}\), deleting \(\ell\)
from the support first. If \(x_p=0\) and \(r_p<2b\), then \(p\)
cannot ramify in \(B\). Thus for \(q\equiv7\bmod8\) some prime
of \(P_b\) must give a negative symbol at two, while for a square
discriminant some prime of \(P_{2b}\) must occur.

For an arbitrary local decomposition group \(D\) acting on the
roots, write the orbits as \(D/H_i\). An exact test for the possible
actions on blocks is to partition these orbits into packets. For
each packet choose a subgroup \(J\le D\) satisfying
\[
 H_i\subseteq g_i J g_i^{-1}\text{ for some }g_i\in D
 \quad(i\text{ in the packet}),\qquad
 \sum_i [D:H_i]=b[D:J].                                       \tag{88}
\]
The corresponding orbit of blocks is \(D/J\). Inertia and the
Frobenius lift must be read on this **same** collection of orbits.

*Proof.* The determinant of the block embedding matrix gives the
sign character of \(\mathbb Q(\sqrt\delta)\), allowing the trivial
character. Now apply (84), quadratic reciprocity and the odd local
calculation of [M42](MAEDA_DISCRIMINANT_CHARACTERS.md#the-full-character-test).
In particular \(x_p\) records nontriviality on inertia. At \(p\)
a Frobenius lift fixing \(\sqrt p\) in the compositum must give
\(((\delta/p^{x_p})/p)\), using the unit part in the Legendre symbol.
For (88), an equivariant map to \(D/J\) exists on orbit \(i\)
precisely when \(H_i\) fixes a coset \(g_iJ\). Every such map is
onto with equal fibres. The total size condition makes their union
have fibres of size \(b\), proving sufficiency as well as necessity.
For cyclic \(D\) this gives exactly (87), the clustering criterion
of [Araújo et al., Theorem 2.5](https://arxiv.org/pdf/1611.06450).
The sign is the product of the signs of the block cycles.
Apply (85) for the ramification restrictions. \(\square\)

Consequently at a fixed weight one may use all odd prime divisors of
the \((d-L+1)\)-st Smith factor of \(F\) as common support when
\(d\) is composite. At each size keep just the possibilities in (88)
consistent with one global vector \(x\), requiring movement somewhere.
This includes the M41 exclusion if every local choice is unramified.
Passing these tests does not construct a global field.

There is also a reciprocity check for **every** \(\delta\). In the
notation of [M43](MAEDA_DISCRIMINANT_CHARACTERS.md#when-the-discriminant-is-a-square)
restrict each odd local block action to a Sylow two-subgroup.
On each orbit let \(e_i\) be the inertia orbit length for the
restricted group and \(f_i\) the number of those orbits. Set
\[
 r=\sum_i(e_i-1)f_i,\qquad U_p=\prod_i(-1)^{f_i-1}(e_i/p)^{f_i}.
\]
Then \(r\equiv x_p\bmod2\), extending \(x\) by zeros, and
\[
 \prod_{p>2}\left[(-1/p)^{\lfloor r/2\rfloor} U_p
       \begin{cases}1&r\text{ odd},\\(\delta/p)&r\text{ even}\end{cases}\right]
                 =(-1)^{(q-1)/2}.                              \tag{89}
\]
Indeed the odd-degree base change and trace calculation in M43
split the form into a unit part of determinant symbol \(U_p\) and
\(r\) uniformizer-scaled lines. Let \(V\) be the symbol of the
product of their unit parts. The local Hasse invariant is
\((-1/p)^{\binom r2} U_p^r V^{r-1}\), with empty products one.
For even \(r\), \(U_p V=(\delta/p)\) since both base change degrees
are odd and the uniformizer occurs to an even power. This proves
the local formula, including value one at unramified primes.
At two the form is one unit line of norm 1 and \((q-1)/2\) copies
of \(\langle2,10\rangle\). Use \((2,10)_2=-1,\ (5,5)_2=1\)
and reciprocity as in M43. For \(\delta=1\) this recovers (78).

## Orders and the highest slope

As in [M36–M40](MAEDA_INTERMEDIATE_ORDERS.md), use either a field
witness as above or, for intransitivity, two individually invariant
nonempty parts with \(B=\mathbb Q^2,\ q=2\). Put
\(\mathcal O=B\cap\mathbb T\). Write \(\bar A,\bar B\) for the
maximal orders and \(E,E_B\) for the odd parts of the exponents
of \(\bar A/\mathbb T,\bar B/\mathcal O\), respectively.
Let \(s'_1\mid\cdots\mid s'_q\) be the regular trace Smith factors
of \(\mathcal O\), counting each block once. For block idempotents
\(P_C\), the least denominator of \(\sum_C P_C\otimes P_C\) in
\(\mathbb T^{\otimes2}\) is \(s'_q\). Indeed the coefficient matrix
on \(\mathcal O\) is the inverse trace matrix and \(\mathcal O\)
is saturated. All of (67) holds by the lattice proof of M36, and
in the field case \(D_B^b\mid D(\bar A)\).

**Theorem M50 (Order and relative trace bounds).**
For either witness and \(1\le r<q\),
\[
 \log\left(\prod_{j=q-r+1}^q s'_j\right)_{\rm odd}
       \ge r k\log k-O(rk).                                    \tag{90}
\]
In the field case \(Y=\operatorname{Tr}_{A/B}(T_2)\) generates \(B\).
Its last nonzero Hecke index \(n\) and its odd denominator \(e(Y)\)
in \(\mathbb T\) satisfy
\[
 n\gg\max(d/q^2,d/b^2),\qquad e(Y)\mid E_B,\qquad
 \log e(Y)\ge \tfrac k2\log k-k\log\min(b,q)-O(k).              \tag{91}
\]
Constants are absolute. The second support bound requires a change
to the proof of M39. The top block need not contain the lowest pair.

### Integral estimates for this weight

Write \(U=T_2,\ v=v_2,\ v(2)=1\). List the eigenvalues \(\lambda_i\)
in increasing order of slope \(s_i=v(\lambda_i)\). By EM3.1–EM3.2
and (19)–(20) of EM3 the slopes are integral, with gaps at least two
between distinct slopes. There are pairs up to the final singleton
of slope \(4d+1\). The first slope is 6 by EM2.1
(\(v(K-3)=2\) and the first pair is outside the moving tent).
Uniformly \(s_i=4i+O(\log d)\) by [BC2 (20)](BUZZARD_SLOPES.md#from-factorials-to-digit-sums)
since at most two successive pivots are averaged. At an ordinary pair
the normalized residues are independent over \(\mathbb F_2\). At the
exceptional pair in ranks \(2^{m-1}-1,2^{m-1}\), the normalized sum
has valuation one and the difference valuation \(3/2\) by EM3 (18).
The correction in (19) has relative valuation \(k-1-2s_i>2\).
Consequently all subset sums are different by the first differing
slope as in [M32](MAEDA_PAIR_TRACES.md#from-edges-to-integers).
For a nonempty subset its sum has the first slope as valuation,
plus one only if it starts with the entire exceptional pair.
In particular the block sums, which are the conjugates of \(Y\),
are distinct, so \(Y\) generates \(B\).

In the scaled basis \(64^i h_i\), write the
[BC1 classical factorization](BUZZARD_CALEGARI.md#returning-to-the-classical-space)
as \(U=\mathcal L D\mathcal R\), with integral invertible exterior
factors and diagonal blocks of \(D\) equal to \(2^{s_i}\) times
integral invertible matrices. Conjugate to put \(D\) on the right.
The adjugate argument of [M33 (62)](MAEDA_PAIR_TRACES.md#the-scaled-eigenlines-and-support)
gives \(v(P_{ij})\ge-3/2\) for every line projector \(P\) in the
scaled basis. Indeed a cofactor at slope \(s\) has valuation at least
\(\sum_j\min(s,s_j)-s\), and the derivative only adds \(3/2\)
at the exceptional pair. Thus in the original basis
\[
           v(a_1(P h_i))\ge-6(i-1)-3/2.                        \tag{92}
\]
An operator through \(T_l\) with integral eigenvalues therefore has
coefficients of valuation at least \(-6l\) by triangularity.

We need two further estimates in the **unscaled** basis.
\[
 v(U_{ij})\ge8i-4j,\qquad v((T_a)_{ij})\ge12(i-j)
                    \quad(a\text{ odd}).                       \tag{93}
\]
For \(e=1\) the matrix \(C\) in BC1 (2) has valuation at least
\(2(i+j)\) entrywise. The matrices \(V,V_0^{-1}\) in the return to
classical forms have cost at least \(2(i-j)\) below the diagonal.
Thus the scaled matrix retains \(2(i+j)\), including the correction
of valuation at least \(6d+5\). Undo the scaling. For odd primes
repeat [M13 (22)](MAEDA_PROJECTORS.md#transition-costs-in-the-integral-cusp-basis),
carrying \(E_6|_6 M\) in each summand of the slash sum. This extra
family is permuted with the others and is integral at two. With \(a'\)
factors of the weight-four remainder the resulting sum has weight
\(12j+4a'+6\), so its triangular basis ends at \(j+\lfloor a'/3\rfloor\).
The factor \(16^{a'}\) gives the bound. Products and the Hecke
recurrence give all odd indices.

Modulo two the \(h_i\) are the powers of \(\Delta\). On the finite
span of odd powers the odd Hecke algebra is generated by \(T_3,T_5\)
by [Nicolas–Serre, Proposition 3.5](https://arxiv.org/pdf/1204.1039).
The odd prime operators lower degree and commute with Frobenius.
Use [Nicolas–Serre, §2.3 and Theorem 5.1(ii)](https://arxiv.org/pdf/1204.1036)
for lowering and nilpotence. This supplies the mod-two input of
[M24](MAEDA_SQUARE_ZERO.md#linear-support-in-the-dyadic-weights)
without using generation over \(\mathbb Z_2\) in weights divisible by
four. In particular a primitive odd-index sum through \(l\) has
rank defect at most \(13\sqrt{lD'}\) on any interval ending at \(D'\)
in the degree filtration, also over a residue extension. Indeed in
the proof of M37 the first-coefficient test bounds the least polynomial
degree by \(3\sqrt l/2\). On layer \(v_2(i)=j\) the cyclic dual
quotient loses at most that degree times \(1+3\sqrt{D'/2^j}/2\)
dimensions by multiplication in the truncated polynomial ring.
Sum over nonempty layers and take the quotient by the preceding prefix.

### The order bound

Now [M37](MAEDA_INTERMEDIATE_ORDERS.md#how-many-independent-elements-can-have-short-support)
applies with top slope \(4d+1\). In detail its clearing cost \(c\le6l\)
comes from (92). Writing the cleared operator as \(A_0+UZ\) by the
Hecke recurrence, \(Z\) is integral and \(A_0\) has odd indices
through \(l\). In the nonvacuous range \(100\sqrt{dl}<d\), a unit
top value forces the least coefficient valuation of \(A_0\) to be
at most \(c\). Formula (93) and integrality imply the bounds
\(6(i-j)\) for \(Z\) and \(6i-3j\) for \(UZ\) used in M37.
Thus the same intervals with \(H=6l+1\), block scalings and rank
defects give a minor of size at least \(d-100\sqrt{dl}\) of
valuation at most zero. Prescribing a unit at the top block and
zeros at the remaining pivot coordinates as in M37 gives
\[
  (u_l-1)b\le100\sqrt{dl},\qquad
  u_l=\dim(B\cap\langle T_1,\ldots,T_l\rangle_{\mathbb Q})
                                                                    \tag{94}
\]
in the field case.

For a split witness the last support index of a part projector
exceeds \(d/1024\) by the [M33 support argument](MAEDA_PAIR_TRACES.md#the-scaled-eigenlines-and-support).
Here the part containing the top singleton is defined over
\(\mathbb Q_2\), as is its complement. To specify the hypotheses
of that argument, (93) gives the halving bound (46), and (92) on
the eigenvector equation for \(U^j\) gives
\(-v(a_1(P h_i))\le js+6i/2^j\). The rank bounds for one and two
primitive factors in M24 hold using the four layers \(0\le v_2(i)<4\) of M24.
Thus the constant-term argument and induction (49) apply unchanged:
after complementing if necessary the constant odd term has content
valuation \(>c\), the largest selected slope \(\beta\) is at most
\(c\le6l\), and the rank is at most \(\beta\) by the gaps.
For \(N=\lceil\log_2(6l/\beta)\rceil\) the line bound gives
\(c\le(N+1)\beta\) while (49) gives \(c\ge(N+2)\beta\) if
\(l\le d/1024\). No unit at the lowest slope is required.

For either partition let \(1=n_1<\cdots<n_q\) be the jump indices
of \(u_l\). We have \(n_j\gg d((j-1)/q)^2\) for \(j>1\).
For the last \(r\) indices use the rows \(C_{iD'}=a_1(P_{D'}h_i)\)
indexed by blocks \(D'\). They are independent by triangularity.
As in [M38](MAEDA_INTERMEDIATE_ORDERS.md#products-of-the-last-smith-factors),
\(CC^t\) is the restriction of the inverse regular trace matrix by
integral functionals on \(\mathcal O\). Its positive determinant has
denominator dividing the product in (90) before taking odd parts,
by Smith form and Cauchy–Binet. The row absolute sums are at most
\(e^{O(k)}i^{-(k-1)/2}\) by choosing signs on blocks and using
[the Petersson strip estimate of M11](MAEDA_PROJECTORS.md#the-global-obstruction).
The only extra factor \(E_6\) is uniformly bounded on the fundamental
domain by its absolutely convergent Fourier series. At two (92)
costs \(O(rk)\) in the logarithm of the determinant denominator.
Hadamard now gives (90), since the mean of \(\log n_j\) on the last
\(r\) rows is at least \(\log d-O(1)\) by the factorial bound.
We need only divisibility by the full discriminant when \(r=q-1\).
The first Smith factor can have odd divisors.

### Keeping the low slopes out of a high minor

By (94), \(u_n\ge2\) gives \(n\gg d/q^2\). We prove \(n\gg d/b^2\).
This is the step where a direct application of M39 would require
an unjustified unit at the highest slope.

First we claim, in the scaled basis, for a line projector of slope \(s\),
\[
             v(P_{ij})\ge 2i+2j-s-O(\log d).                   \tag{95}
\]
In the factorization above,
\(v(\mathcal L_{ij}),v(\mathcal R_{ji})\ge2(i-j)-O(\log d)\)
for \(i\ge j\). To verify this before assembling the exterior
factors, use [BC1 (5)–(6)](BUZZARD_CALEGARI.md#triangular-factors-as-rational-functions)
with column \(j\le d\), row \(i\le2d\) of \(L\) or \(R^t\),
\(r=i-j>0\). The \(r\) consecutive denominator factors have absolute
values from \(K-i-j\) to \(K-2j-1\), all positive. Their valuation
is at most \(v((r-1)!)+\lfloor\log_2 K\rfloor\) by counting multiples.
Grouping uses \(N_{i,I}N_{II}^{-1}\) with \(|I|\le2\), so at most
two such losses occur. Multiplication on the left by \(V_0^{-1}\)
and on the right by the rectangular \(V\) preserves the bounds by
their triangular costs. Absorbing the classical correction on the
right leaves valuation at least \(6d+5-(4d+1)>2d\).

By integrality of the exterior inverses and the projector bound,
row \(j\) of
\(\mathcal L^{-1}P=D\mathcal R P/\lambda\) has valuation at least
\(\max(0,s_j-s)-3/2\). Multiplying back by \(\mathcal L\) gives
row \(i\) of \(P\) valuation at least \(2i-s/2-O(\log d)\),
using \(s_j=4j+O(\log d)\). Transposition gives the corresponding
column bound. Choose an entry of minimum valuation, at most zero
since \(\operatorname{Tr}P=1\). The rank-one minor identity with
this pivot adds the row and column bounds, proving (95).

Assume \(n/d\) sufficiently small and \(d\) sufficiently large,
as otherwise the bound follows by adjusting the constant. Write
\[
       2^c Y=A_0+UZ,\qquad 0\le c\le6n,\qquad
       h=\min_{a\ {\rm odd}} v([T_a]A_0).
\]
Here \(A_0,Z\) are integral as before. By M48 the block of the
singleton contains the exceptional pair, so the valuation of its
sum is at most \(2d+O(\log d)\). Evaluation on the singleton
then forces \(h\le c+2d+O(\log d)<3d\), since \(UZ\) has value
of valuation at least \(4d+1\) there.

Use just the interval \(I=[\lceil7d/8\rceil,d]\). By (93)
\(v(Z_{ij})\ge8(i-j)\) and
\(v((UZ)_{ij})\ge8i-4j\) by minimizing over the intermediate
index. On \(I\times I\) the latter is at least \(3d\).
Thus the **unscaled** restriction of \(X=2^{c-h}Y\) reduces to
the primitive odd sum \(2^{-h}A_0\). It has a unit minor of size
\(N\ge |I|-13\sqrt{dn}\gg d\). On scaling, the valuation is
at most \(6d(|I|-N)=O(d\sqrt{dn})\), since the row and column
sets omit equally many indices of \(I\).

Expand this same minor in the scaled basis using
\(X=\sum_i 2^{c-h}Y_i P_i\), where \(Y_i\) is the block sum at
line \(i\). Nonzero terms require distinct lines. For \(s_i<h\),
(95) gives a valuation gain of at least
\(7d/2-h-O(\log d)\ge d/3\) per column, because
\(v(2^cY_i)\ge s_i\) from \(A_0+UZ\). For \(s_i\ge h\), the
same identity gives \(v(2^cY_i)\ge h\). The cost per column is
bounded below by the nonnegative integer \(v(2^cY_i)-h\) minus
\(3/2\). Each integer occurs at most \(2b\) times among these
lines, by the first-slope rule for block sums and the slope gaps.
If at least half the lines used are low, the gain is \(\gg d^2\)
up to \(O(d)\). Otherwise summing the cheapest high columns gives
at least \(c_0 d^2/b-O(d)\) for an absolute \(c_0>0\).
Comparison with the upper estimate gives \(d/b\ll\sqrt{dn}\).

Finally \(Y\in\bar B\), so \(e(Y)\mid E_B\). Its real values are
bounded by \(2b\,2^{(k-1)/2}\) by [the eigenvalue bound in (52)](MAEDA_TRACE_SIEVE.md#what-is-read-at-two).
Apply the row estimate at \(n\) to the nonzero last coefficient
\(a_1(Y h_n)\). Its denominator divides \(2^{6n}e(Y)\) by (92),
so \(\log e(Y)\ge((k-1)/2)\log n-O(k)\). This proves (91).
\(\square\)

## A corank discount for the index

**Theorem M51 (A common upper test).**
Write \(e_p=v_p(E)\), \(S_h=\sum_{p>d,\ r_p\ge h} r_p\log p\), and
\[
  W_h=\sum_{p>2}\min\{1,r_p/(h-1)\}\,e_p\log p\qquad(h\ge2).
\]
Intransitivity forces \(\log E\ge(k/2)\log k-O(k)\). A proper
field witness forces
\[
      W_q+\frac{S_b}{2d}\ge(k/2)\log k-O(k).                    \tag{96}
\]
Thus on any unbounded sequence of these prime exponents with
transitivity, the single estimate
\[
          \limsup\frac{2W_L+S_L/d}{k\log k}<1                  \tag{97}
\]
suffices for eventual \(G=S_d\). For this test one may delete from
\(S_L\) every prime excluded as a ramification prime for all sizes
by M48–M49. One may replace \(e_p\) by
\(\lfloor v_p(t_{d-1}t_d)/2\rfloor\) for the Smith factors \(t_i\)
of \(F\), or by zero when \(p>d,\ v_p(t_d)\le1\).

*Proof.* In the split case use (90) and \(s'_{2,\rm odd}=E_B^2\)
from M36. For a field put \(H=\bar A/\mathbb T\).
The map \(H[p]\to\mathbb T/p\mathbb T\) sending a class represented
by \(z\) to \(pz\bmod p\mathbb T\) is injective with image in the
trace radical, by integrality. Thus \((\bar B/\mathcal O)[p]\)
has dimension at most \(r_p\) and also at most \(q-1\), since
1 extends to a basis of \(\bar B\). Each elementary divisor costs
at most \(e_p\) at odd \(p\). Hence
\[
 (q-1)k\log k-O(qk)
 \le 2\log[\bar B:\mathcal O]_{\rm odd}+\log D_B
 \le 2(q-1)W_q+\log D_B .
\]
This is where growth of the **number** of blocks helps even at
a prime contributing only to the index.

By the [local discriminant bounds of M40](MAEDA_INTERMEDIATE_ORDERS.md#how-much-ramification-must-move-blocks),
primes through \(d\) cost \(O(qd)\) in \(\log D_B\) (use the local
degree bound and \(\pi(d)\ll d/\log d\)). At \(p>d\) the exponent
is \(\rho_p(B)\), so (85) gives \(\log D_B/q\le S_b/d+O(k)\).
Replacing \(q\) by \(q-1\) on the left costs \(O(k)\) since by
(91) and the Vandermonde determinant
\(D_B\le(4b\,2^{(k-1)/2})^{q(q-1)}\). This proves (96).
The Smith replacements follow from [M20's odd-prime argument](MAEDA_DYADIC_EXPONENT.md#what-is-left-for-a-rational-splitting)
and the maximality proof after [M40 (74)](MAEDA_INTERMEDIATE_ORDERS.md#an-explicit-test-using-only-ambient-smith-factors),
both for general orders. Use \(b,q\ge L\), then the EM3 graph
argument. In a primitive action the conjugate swaps have connected
graph since its components are permuted and there is an edge.
Edge swaps on a connected graph generate \(S_d\). \(\square\)

Without assuming transitivity one can require in addition
\(\limsup\log E/(k\log k)<1/2\). More precisely, if this limsup
is below \(1/2-\eta\) for fixed \(0<\eta<1/2\), (91) forces both
degrees of any surviving witness above \(d^\eta\) eventually.
Then (97) may use \(\max(L,d^\eta)\) in both places. These are
sufficient estimates only. In particular removing primes of small
inertia from \(S_L\) gives no upper bound for \(\log E\).

## Prime exponents and comparison with weight 22

**Theorem M52 (Simultaneous local places and larger divisors).**
There are absolute \(c,c'>0\) and unbounded odd primes \(m\) for
which
\[
  L\ge c m\log m,\qquad
  A\text{ has a residue-degree-one factor at every prime }
  5\le p\le c'\log m,\quad p\not\equiv1\bmod16 .                \tag{98}
\]
In particular every embedded field has a degree-one residue place
there. If it is unramified there, its Frobenius must fix a block.

*Proof.* The comparison weight is now \(22\), with unique normalized
cusp form \(\Delta E_4 E_6\). We detail the uniformity in \(p\).
For \(p\ge5,\ w\ge22,\ w\equiv22\bmod (p-1)p^{360}\), the slopes
strictly below 12 on \(S_w(\Gamma_0(p))\) agree with those at 22.

Use the [integral moment construction of M45](MAEDA_DISCRIMINANT_CHARACTERS.md#integral-matrices-and-their-low-rows),
including [Sahu v1, Theorem 1.1 and Proposition 4.3](https://arxiv.org/pdf/2410.20385v1)
on the Hecke action on ordinary cohomology. In (80) the columns
of the tuple matrix \(C_{w-2}\) still have costs at least their
moment indices. In rows through 20 the coefficientwise difference
comes from \((a+cz)^{w-22}-1\), divisible by \(p^{360}\) since
\(p\nmid a,\ p\mid c\). This compares the whole rows, including
the extra columns where the degree-20 polynomial has zero coefficient.
The projections at elliptic generators have denominators dividing
6. Thus in (81) the comparison block is \(C_{20}\), the high
block has valuation at least 21, and the error at least 360.

With \(a_p=a_p(\Delta E_4 E_6)\) the annihilator becomes
\[
 X\prod_{i=1}^{21}(X-p^i)
 (X-1)(X-p^{21})(X^2-p^{20})(X^2-a_pX+p^{21}).
\]
Indeed the respective factors kill the tuple quotient, coboundaries,
Eisenstein part, new quotient and old space as in M45 (82). Both
cusp copies use the same factors. The degree is 28 independently
of \(p\). At Gauss parameter \(0\le\alpha\le12\) the divided
difference bounds the low resolvent below by \(-28\alpha\), the
high one by \(-\alpha\), and the triangular resolvent by
\(-29\alpha\). Since \(29\cdot12<360\), the determinant ratio
is a unit congruent to one. Subtract the dimension times \(\alpha\)
as in M45, remove the common low coboundary and Eisenstein slopes,
and halve the remaining multiplicities. This proves the comparison.

At 22 the new slope is 10. For \(s=v_p(a_p)<10\) use the simple
old slope \(s\), for \(s=10\) use 11, and for \(s\ge11\) (including
infinity) use the two slopes \(21/2\). At \(w=k\ge94\) all these
roots must be old, with at most one per old quadratic. A unique
root of its slope is rational over \(\mathbb Q_p\). In the last
case the two roots form a totally ramified quadratic by valuation
and multiplicity. On each simple line the commuting \(T_2\) has
value in the root field, so the resulting factor of \(A\) has
residue degree one.

For a large integer \(X\) put \(t_p=p^{360}(p-1)_{\rm odd}\)
and take \(M_X\) to be the lcm of all primes through \(X\) and
the \(\varphi(t_p)\) for eligible \(p\le X\). Then
\(\log M_X\ll X\) by the elementary prime sum in M40.
Take the least prime \(m\equiv1\bmod M_X\). It exceeds \(X\) and
\(\log m\ll X\) by [Xylouris, Theorem 1.1 and Chapter 4](https://arxiv.org/pdf/0906.2749#page=9)
on the least prime in a reduced progression. Only an absolute
power bound is needed. Euler's theorem gives \(2^{m-1}\equiv1\bmod t_p\),
so \(k-22=24(2^{m-1}-1)\) is divisible by \((p-1)p^{360}\)
since \(v_2(p-1)\le3\).

Finally write a prime divisor of \(d\) as \(l=1+am\). If \(a+1\le X\),
any prime dividing \(a+1\) divides \(M_X\) and therefore divides
\(l\), impossible since \(l>m>X\). Thus \(L\ge1+mX\).
This gives both conclusions on the same sequence. \(\square\)

In particular (97) can use \(c m\log m\) on this sequence, even if
the degree factorization is unknown. A fixed block at an odd prime
does not determine the permutation of the other blocks or its sign.

## Frobenius tests

**Theorem M53 (Excluding the surviving block sizes).**
Let \(\mathcal R\) be any set of proper block sizes \(1<b<d\)
dividing \(d\) containing all those still possible in the transitive
case. The following two conditions together imply \(G=S_d\).

1. The action is transitive. It suffices that a list of good primes
   have no common proper nonzero subset sum of factor degrees.
2. One good prime has no packet partition (87) for any
   \(b\in\mathcal R\). This condition is vacuous for the empty list
   of sizes. One may also eliminate different sizes at different
   primes, or use M49 to test the signs jointly.

Conversely if \(G=S_d\), one can achieve the first condition by
subset sums and the second with one prime. For a fixed \(\mathcal R\),
the uniform proportion in \(S_d\) of permutations admitting **any**
of the indicated packet partitions is
\[
                        \asymp |\mathcal R|/d .                 \tag{99}
\]

*Proof.* At a good prime the squarefree factor degrees are the cycle
lengths by [Lenstra, Fact 2.1](sources/lenstra-chebotarev-density-notes.pdf#page=3),
also for a reducible polynomial. Any invariant subset is a union of
cycles. Now apply M49 and the conjugate-swap argument in M51.

In particular a cycle of length \(d-t\), \(1\le t<L\), rules out
every size. It must meet all \(q\) blocks since \(t<b\), forcing
each other cycle length to be divisible by \(q>t\). If a second
prime has no cycles of length \(\le t\), transitivity follows as
well by taking complements. For the converse use this with \(t=1\)
and a \(d\)-cycle, by [Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3).

For (99), [Eberhard–Ford–Koukoulopoulos, Theorem 1.2](https://arxiv.org/pdf/1605.01068#page=3)
bounds the proportion preserving some system of \(q\) blocks by
\(O(1/d)\) uniformly when \(\log d\le q\le d/\log d\). Both
\(q,b\ge2m+1>\log d\) here. Sum over \(\mathcal R\). For the
reverse inequality a \((d-b)\)-cycle with arbitrary permutation
on the remaining \(b\) letters always works. Take the latter as
one block and distribute the cycle cyclically over \(q-1\) blocks.
Each event has probability \(1/(d-b)\) by counting cycles, and
they are disjoint since \(d-b>d/2\). \(\square\)

Even with all proper sizes, the upper bound is \(d^{-1+o(1)}\)
since the divisor count is at most \(2^{\log d/\log L}\).
For \(G=S_d\) the proportion in (99) is also a natural density
of primes at that fixed weight. Applying this distribution before
establishing the group would assume the desired conclusion.

### A sign relation that can force transitivity

**Theorem M54 (Two cycles and the dyadic row).**
Take \(a=3\), or, if \(d\) is composite, take \(a\) to be any
prime divisor of \(d\) congruent to \(7\bmod8\). The latter exists
by M48 and \(d\equiv7\bmod8\). For either fixed choice the following
is equivalent to \(G=S_d\).

There are an odd number of distinct good primes \(\ell_i\) of
type \((a,d-a)\) such that
\[
       \prod_i(\ell_i/p)=(2/p)\qquad(p\in P_1).                \tag{100}
\]
A single prime suffices in the converse. Any finite odd prime
superset of \(P_1\) also works, in particular the odd prime
divisors of \(\operatorname{disc}f\).

If transitivity has been established separately, the choice \(a=3\)
needs only the cycle type. For \(a\mid d\) one may replace \(P_1\)
in (100) by \(P_{\min(a,d/a)}\) under transitivity. For instance
another good prime of type \((2a,d-2a)\) suffices together with
the first type for transitivity.

*Proof.* First suppose the action is intransitive. One prime of
the indicated type forces exactly two orbits of sizes \(a,d-a\).
At least one orbit avoids the unique ramified pair. Its field has
positive odd discriminant supported on \(P_1\), by the evaluation
matrix argument of M48 applied to the full root set. Thus the product
of its signs at the \(\ell_i\) must equal its Frobenius sign at two
by (100) and reciprocity. But an unramified orbit of odd size \(a\)
has the singleton and \((a-1)/2\) ordinary pairs. Its sign at two
is negative since \(a\equiv3\bmod4\), whereas an \(a\)-cycle is
even. An unramified orbit of even size \(d-a\equiv0\bmod4\)
has positive sign at two, whereas a \((d-a)\)-cycle is odd.
Either choice contradicts the product relation. This argument
explains why the larger support can replace a separate orbit test.

Now (87) allows just two possibilities. One packet requires
\(q\mid\gcd(a,d)\) and has block sign \(+1\) since \(q\) is odd.
Two packets require \(b\mid\gcd(a,d)\) and have sign \(-1\).
For \(a=3\) neither works since \(2^m-1\equiv1\bmod3\). Otherwise
the possibilities are \(q=a\) and \(b=a\), mutually exclusive
since \(d\equiv7\bmod8\) is not a square. Both actually occur
for this cycle type considered alone. For \(q=a\) the dyadic sign
is negative. For \(b=a\) one has \(q\equiv1\bmod8\) and it is
positive. Thus in either case the odd product contradicts (86)
on the smaller support. The additional type for transitivity works
by incompatible subset sums since \(d/a\ge7\).

Conversely, in \(S_d\) the only nontrivial abelian quotient is sign,
and inertia at two maps onto it. The splitting field is disjoint
from the cyclotomic field of conductor the product of the chosen
odd primes, since that field is abelian and unramified at two.
Apply Chebotarev in the compositum to obtain the desired type
with cyclotomic action given by 2, avoiding finitely many bad primes.
This gives a single \(\ell\). Finally
\(\mathbb Z[T_2]\subseteq\mathbb T\) has finite index and
discriminant \(\operatorname{disc}f\), giving the asserted upper
support. \(\square\)

In binary notation (100) asks for the row of 2 with a leading 1
in the span of the prime rows with leading 1. At most \(1+|P_1|\)
rows are needed if it is feasible. As in [M44](MAEDA_DISCRIMINANT_CHARACTERS.md#one-relation-for-every-degree),
the converse by itself supplies no such rows independently of
the Galois group.

## Two exact certificates

**Proposition M55 (Weights 94 and 24574).**
The respective \(T_2\) polynomials are irreducible with groups
\(S_7\) and \(S_{2047}\). The second case is the first composite
dimension for odd prime exponents. The first is within
[Ghitza–McAndrew, Theorem 1.5](https://arxiv.org/pdf/1207.3480#page=3),
whose stated weight range ends at 12000. We make no priority claim.

*Proof by exact calculation.* At weight 94 put
\(D=2^{-469}\operatorname{disc}f\). The [checker](check_maeda_mersenne.py)
verifies \(D\) is an odd positive integer and
\(\ell=2+8901D\) a 1512-bit prime. The reduction is squarefree.
The gcd degrees against \(X^{\ell^j}-X\) for \(j=1,2,3\) are
\(0,0,3\). Hence the type is \((3,4)\), and \(\ell\equiv2\bmod D\)
gives (100) without factoring \(D\). This uses the orbit sign
essentially. The type by itself permits two orbits.

At \(m=11,\ d=23\cdot89,\ k=24574\) the squarefree degrees are

| Prime | Degrees |
|---:|:---|
| 65599 | \(1,46,59,1941\) |
| 65629 | \(2,2,18,36,782,1207\) |

A nontrivial invariant subset or its complement must have size
at most 106 by the first row. Its options there are
\(1,46,47,59,60,105,106\). The second row allows only
\(2,4,18,20,22,36,38,40,54,56,58\) in that range.
Further, the block containing the fixed point in the first row
would be fixed, and neither 23 nor 89 is a subset sum containing
that point. Apply M53. Neither row needs a full cycle or a long
prime cycle.

For the small computation the [integral Fourier routine](check_buzzard_fields.py)
uses precision \(k\), retaining the \(2^{k-1}\) correction exactly.
For the large one work modulo each displayed prime through Fourier
degree \(2d\). Start from \(E_4^{3d+1}E_6\), multiplying successively
by \(\Delta/E_4^3\) to list \(h_1,\ldots,h_d\). Use
\(1728\Delta=E_4^3-E_6^2\). For rows of coefficients \(B_0\) in
degrees 1 through \(d\), make the image rows \(T\) by extracting
coefficients at \(2i\) and adding \(2^{k-1}a_{i/2}\) for even \(i\).
The row action \(TB_0^{-1}\) is similar to \(B_0^{-1}T\).
The [factor verifier of M41](check_maeda_intermediate.py) checks
the product, coprimality, the Frobenius identity at each claimed
degree and gcds at every proper divisor. This certifies the table
over the two prime fields. \(\square\)

From the repository root with CPython 3.12.3, python-flint 0.9.0
and FLINT 3.6.0 run

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_maeda_mersenne.py

The internal run recovered both certificates. It checked the
weight-22 polynomial \(X+288\), compared modular and integral
polynomials at dimensions 7 and 31 at both table primes, and
rejected a repeated root and an incorrect degree list. This is
internal computation, with no independent replay, formal verification
or external review.

For an unbounded sequence the remaining task is to get transitivity
and exclude every surviving size **at the same weights**. Two
concrete routes are the separate orbit and packet tests of M53
and the odd relation (100). The unbounded sequence in M52 supplies
neither. In particular no argument here requires infinitely many
Mersenne primes or assumes an infinite sequence of composite
Mersenne dimensions.
