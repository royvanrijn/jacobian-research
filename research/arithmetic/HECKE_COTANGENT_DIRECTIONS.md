# Length at squarefree levels and cotangent directions at prime level

See [Volume I, paper 1, §2.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex), [§5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex), [Volume I, paper 3, §3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
and [Volume I, paper 3, §6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex).
The results have different level hypotheses. Throughout, \(A\)
is one ordinary full weight-two mod 2 Hecke factor with trivial
character for a cubic field \(K\) of odd squarefree discriminant
\(-N\) split completely at 2. Write \(e(A)=\dim\mathfrak m_A/\mathfrak m_A^2\).

## Many level primes

**Corollary (Many level primes).**

For every \(r\ge1\) there are infinitely many such fields with
\(\omega(N)\ge r\). For each one,
\[
 \dim A\ge 2^{\omega(N)+1},\qquad e(A)\ge\omega(N).
\]

Use \(X^3-17X-2c\) with \(c\equiv4\bmod56\).
There is no root modulo 7. A simple root at 2 and the square
discriminant in \(\mathbb Q_2\) give complete splitting.
For \(D(c)=17^3-27c^2\) squarefree, the factor 4 in the polynomial
discriminant \(4D(c)\) is precisely the square of the index.

Choose \(r\) distinct primes outside \(2,3,7,17\) at which 51
is a square. A prime divisor of \(51m^2-1\) for \(m\) divisible
by all primes to avoid supplies the next prime. At each \(q\)
choose a simple root of \(D\) modulo \(q\) and avoid its unique
root lift modulo \(q^2\). Also impose \(c\equiv1\bmod17\).
At the selected primes the valuation is one. At \(2,3,7,17\)
it is zero. At each remaining prime there are at most two roots
modulo its square in the progression parameter. The finite sieve
has density bounded below by a convergent positive product. For
the first \(X\) terms, prime squares with prime \(>B\) remove at
most \(2X\sum_{p>B}p^{-2}+2\pi(CX)\) terms for fixed \(C\)
since the polynomial is quadratic. This gives infinitely many
distinct negative squarefree \(D\). The argument is elementary.
[Xiao, §1](https://ora.ox.ac.uk/objects/uuid:3b384b81-e797-47e2-93f4-119b22885bd8/files/md7981a2ab74cfc3e84bc81578d2e10a7)
attributes the general irreducible quadratic result to Ricci.

For length use [sign freeness](HECKE_ATKIN_LEHNER_FREENESS.md)
with all but one level prime and multiplicity at least two.
The embedding estimate is separate. The [dihedral quotient](HECKE_SLICE_PROFILES.md#the-dihedral-quotient)
has \(\omega(N)-1\) independent class group directions and an extra
ordinary parameter. This construction allows composite level.

## Statistics of the sign bound and the radical layers

**Theorem (Size and radical layers of cubic blocks).**
Let \(\mathcal K(X)\) be the isomorphism classes in the negative
odd squarefree family above, with \(N<X\). Count every residual
block once, including distinct systems at the same level. Good
traces recover the normal closure by absolute irreducibility, so
two different fields here cannot give the same block.
Put \(r=\omega(N)\), \(L=\log\log X\), \(w_K=2^{r+1}\) and
\(h_j=\dim_{\mathbb F_2}\mathfrak m^j/\mathfrak m^{j+1}\). Then
\[
 |\mathcal K(X)|\sim\frac X{6\pi^2},\qquad
 \sum_K\dim A_K\ge\sum_K w_K
 \sim\frac{X\log X}{6\pi^2}\prod_{p>2}
                      \left(1-\frac2{p(p+1)}\right).
\]
Sample uniformly (\(a=1\)) or in proportion to the sign bound
(\(a=2\)). For each fixed \(J\), the variables
\[
 \frac{r-aL}{\sqrt{aL}},\qquad
 \frac{h_j-(aL)^j/j!}{(aL)^{j-1/2}/(j-1)!}
           \quad(1\le j\le J)
\]
converge jointly to the same standard Gaussian. Both measures
satisfy \(\mathbb E 2^{h_1-r}\ll1\). In particular
\(\sum_K 2^{e(A_K)}\asymp X\log X\).

The [proof of Theorem I.3.6.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex)
has three steps.

1. [Bhargava–Taniguchi–Thorne, (3), Theorems 1.3–1.4 and Table 1](https://arxiv.org/pdf/2107.12819v2)
   give fraction \(1/9\) at 2 within fundamental discriminants
   and ramification probability \(1/(p+1)\) at odd primes.
   Count small divisors and their complements. For a narrow
   middle interval the subsets of large primes form an antichain.
   Fields with few such primes are controlled by truncating the
   increasing prime factors of a divisor at a fixed power of \(X\).
   This uses only distribution at fixed exponents below \(1/2\).
   Compare the related quadratic 6-torsion asymptotic in
   [Koymans–Lemke Oliver–Sofos–Thorne, Theorem 1.1 and §3.1](https://arxiv.org/pdf/2512.21920v1).
2. On pairs of a field and a short divisor, summing the local
   weights for the least common multiple changes each prime's
   model probability to \(2/(p+2)\). The moment argument of
   [Lemke Oliver–Thorne, §3](https://arxiv.org/pdf/1408.1018v4)
   then gives the two centres. Thus almost every field has
   \(\dim A_K\ge(\log N)^{\log 2-o(1)}\), yet fields in the
   window \(|r-2L|\le L^{2/3}\) supply almost all of the
   guaranteed dimension. Their number is
   \(X/(\log X)^{2\log 2-1+o(1)}\).
3. Put \(\rho_K=\dim\operatorname{Cl}(K)[2]\). Nonzero class
   characters inject into quartics of the same discriminant by
   the field construction below, applied at every ramified prime.
   Lemke Oliver–Thorne, Theorem 2.1 for degree four, and the same
   divisor bound give \(\mathbb E 2^{\rho_K}\ll1\) for both measures.
   The row bound and the elementary quotient of the doubled class
   algebra give \(\binom rj\le h_j\le\binom{r+1+\rho_K+j}j\).
   The gap between these polynomials is negligible at the stated
   scale.

For the quotient \(B\) by all but one of the level signs let \(s\)
be the nilpotence index of its radical. If \(P\) has \(v\) cyclic
factors of order at least four, projecting the signs onto \(P[2]\)
gives \(e(B)\le3+\rho_K+v\). The doubled elementary quotient
after imposing the signs gives \(s\ge v+2\). Thus
\[
 s\le \dim B=\frac{\dim A}{2^{r-1}}\le 2^{2s+\rho_K}.
\]
Tightness of these normalized lengths is equivalent to tightness
of \(s\) under either measure. The limiting distribution and an
asymptotic for the sum of the actual lengths remain open here.

## The cubic class group inside the prime-level tangent space

**Theorem (A class group quotient).**

Assume \(N\) is prime. Put \(V=\operatorname{Cl}(K)/2\operatorname{Cl}(K)\),
\(h=\dim V\) and \(B=\mathbb F_2\oplus V\) with \(V^2=0\).
There is a surjection
\[
 A\twoheadrightarrow B[t]/(t^2),\qquad T_2\mapsto1+t .
\]
An odd good operator minus its residual value maps to the class
of the degree-two prime for splitting type \((1,2)\), and to
zero otherwise. In particular
\[
                  \max(3,h+1)\le e(A)\le h+3 .
\]

A nonzero character of \(V\) gives a quadratic extension unramified
at finite places and split at the real place. Its defining class
has square norm. Adjoining the three conjugate square roots to
the normal closure gives the group of even sign changes extended
by \(S_3\). The sign kernel is nonzero by the real place and is
therefore the full Klein four group. This group extension is
\(S_4\). Inertia at \(N\) and complex conjugation are transpositions.
The quartic subfield of a point stabiliser has discriminant \(-N\).

Use Serre's prime-conductor lifting criterion and Langlands–Tunnell,
as stated in [Bhargava–Ghate, Theorem 8.2(c1) and Theorem 2.1 with proof](https://mathweb.tifr.res.in/~eghate/exotic.pdf).
Here \(N\equiv7\bmod8\). The determinant of the odd lift is
\(\chi_{-N}\) by conductor one at \(N\). The projective trace
calculation gives \(0,\pm1,\pm2,\pm\sqrt{-2}\) as possible traces.
On transposition fibres a four-cycle occurs exactly when the
degree-two prime has character bit one, as seen by squaring
Frobenius. The trace of a four-cycle retains the nonzero
square-zero element \(\epsilon=\sqrt{-2}\bmod 2\) in the coefficient
ring modulo 2. This information disappears in its residue field.

Multiplication by the principal norm theta series gives weight
two with unchanged expansion modulo 2. The weight-one coefficient
at 2 is zero modulo 2 because the cubic splits there. The reduced
series and the series with \(q\) replaced by \(q^2\) are independent
by their first two coefficients, and \(T_2\) interchanges them.
Thus the Hecke algebra acts with the required class character
and a free ordinary parameter. Take the simultaneous maps for a
basis of characters. The degree-two classes span \(V\) since any
nonzero character detects a four-cycle by Chebotarev. If \(h=0\)
the ordinary parameter is already present in the dihedral quotient.

The [row bound](HECKE_SLICE_PROFILES.md#cotangent-space-and-residue-symbols)
places the tangent space in \(\operatorname{Sel}_2(K)\oplus\mathbb F_2\).
Here the Selmer group consists of square classes with all finite
valuations even. Its dimension is \(h+2\) by the unit and ideal
class sequence. The single extra valuation allowed in the row
calculation is removed by the discriminant. The quotient above
realises the full \(V^\vee\oplus\mathbb F_2\). This is precisely
the kernel of the three dyadic inertia bits on the ambient space.
Indeed the bits test unramifiedness at 2 and their simultaneous
vanishing forces positive norm, hence splitting at the real place.

Finally, if \(e(A)\le2\), the good odd traces contribute at most one
cotangent generator because \(T_2-1\) is independent. Kill one element
\(x\) of the trace radical spanning that image, allowing \(x=0\).
The remaining radical is generated by \(T_2-1\). Its square lies in
its fourth power by the determinant of local Frobenius and the ordinary
equation. Nakayama gives length at most two. But
\(\dim A/(x)=\dim\operatorname{Ann}_A(x)\ge3\) by the socle bound.

For prime \(N\equiv7\bmod8\) the quadratic field
\(\mathbb Q(\sqrt{-N})\) has trivial 2-class group. Inversion of ideal
classes by conjugation and principality of the only ramified prime
give a direct proof after Theorem 5.1. Thus the cubic class group in
the prime-level unboundedness question cannot be replaced by this
quadratic class group.

## What remains at prime level

[Kilford–Wiese, Question 1.9 and §5](https://arxiv.org/pdf/math/0612317#page=23)
require prime level. The numbered question concerns multiplicity.
Section 5 asks separately about boundedness of embedding dimension.
The theorem here addresses the negative prime-discriminant subfamily
at residue characteristic two. Its unboundedness problem is equivalent
to growth without bound of \(h\) in that very family. No such growth
is claimed. With \(\delta\) the rank of the realised dyadic inertia
bits we have \(e(A)=1+h+\delta\). The full Selmer formula asks
for \(\delta=2\). It follows when \(h=0\). For \(h=1\) it follows under
[transversality across two classes](#both-inertia-directions-with-a-cyclic-cubic-class-group),
[whenever the 2-class group has order two](#when-the-unramified-column-is-dependent),
or for [a nonzero aligned class column with one further bit](#a-nonzero-aligned-class-column).
In the remaining nonzero aligned case a [test modulo four](#a-modulo-four-test-in-the-remaining-aligned-case) counts homomorphisms and determines when their ordinary marks admit a line.
For every \(h\) the [scalar twist occurs on the odd traces](#the-scalar-direction-at-arbitrary-cubic-class-rank).
For \(h=1\) [all three good trace directions occur](#the-only-possible-loss-for-a-cyclic-cubic-class-group).
Adjoining \(T_2\) can lose only the tame sign. Realising both inertia bits in the full block
for arbitrary \(h\) remains open.

## Certifying large embedding dimension by residue symbols

**Lemma (A common plane for the class characters).**
In the prime-level setting there is one integral field generator
\(\theta\) such that every ordinary unramified quadratic character
has a representative \(a-b\theta\), with \(a,b\in\mathbb Z\).
Require positive square norm, even finite valuations and dyadic
unit parts \(1\bmod4\). Take the binary matrix of these characters
on degree-two primes over good primes of type \((1,2)\). The
maximum rank over finite lists of values and primes is exactly \(h\).

The trace argument in [Volume I, paper 3, §3.1.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
first shows that the different is square in the class group by
comparing the isotropy of \(\operatorname{Tr}(\alpha y^2)\) and
\(\operatorname{Tr}(y^2)\) away from \(N\) and then at \(N\).
Choose \(d\) generating the codifferent up to a square ideal.
For every unramified class \(\alpha\) split at infinity, the
form \(\operatorname{Tr}(d\alpha y^2)\) is isotropic over the
reals and unimodular up to local squares at every odd prime.
The all-but-one test for ternary forms gives a rational zero
\(y_\alpha\ne0\) by [Voight, Proposition 14.2.1 and §14.3](https://jvoight.github.io/quat-book.pdf#page=235).
Now \(y_1^{-2}\ker\operatorname{Tr}(d\,\cdot)\) contains both
\(1\) and \(\alpha(y_\alpha/y_1)^2\) for every character. Choose
\(\theta\) completing \(1\) to a basis and clear denominators by
squares. The degree-two classes span by the class quotient proof.

**Corollary (Fourteen directions at one prime).**
For \(N=9150211199044732107852562243564202986835133128423\) and
\(K\) generated by a root of
\[
 Z^3+5Z^2-3014625194819268192Z+2277342231454624604806748160,
\]
we have \(h\ge13\), \(e(A)\ge14\) and \(\dim A\ge28\).
The independent operators are \(T_2-1\) and \(T_\ell\) for
\(\ell=5,29,53,59,61,67,71,73,79,89,101,103,113\).

The [certificate in Volume I, paper 3, §3.1.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
uses seventeen square norms from the abscissae in
[Rubinstein's Mestre tables](https://math.uwaterloo.ca/~mrubinst/elliptic_curves/index.html#mestre).
The [integer checker](hecke-slice-profiles/replay/check_prime_fourteen.py)
includes every input. From the repository root run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_prime_fourteen.py
~~~

The polynomial has index 1824. Primitivity gives even valuations
away from the index. The parity and dyadic unit rows at \(2,3,19\)
have rank four. Appending the thirteen Frobenius rows gives rank
seventeen. Thus products in the local kernel give thirteen independent
ordinary class characters. The class quotient theorem alone turns
this into the Hecke bounds. The products need not be linear in the
displayed generator. Neither the common plane lemma nor an elliptic
curve rank calculation is needed for this example.

**Corollary (An upper bound for the tail).**
For \(d\ge4\), the number of eligible cubic fields up to
isomorphism with \(N<X\) and \(e(A_K)\ge d\) is
\[
             \ll \frac{X}{(2^{d-3}-1)\log X}
\]
uniformly for \(X\ge3\). This also bounds the number of distinct
prime levels supporting such a block.

The quartic construction in the class quotient proof gives
\(2^h-1\) different fields of discriminant \(-N\) per resolvent.
Partition the four sign triples by any one coordinate. The stabiliser
acts on the two parts by the original character. Thus the quartic
recovers both the cubic and the character, since the non-Galois
cubic has trivial automorphism group. Sum over \(h\ge d-3\) and
use [Bhargava–Ghate, Theorem 7.11](https://mathweb.tifr.res.in/~eghate/exotic.pdf)
for the number of quartics of prime absolute discriminant. This is
an absolute counting bound. A proportion among the eligible fields
would also need a lower bound for their number.

### What growth would require

Unboundedness in this subfamily is equivalent to unbounded ranks
of the residue matrices. At split \(2\) a monic integral defining
cubic cannot have odd discriminant, since that would require three
distinct roots modulo two. The field discriminant can still be prime.
In the normal closure the 2-class rank is exactly \(2h\) by
[Lemmermeyer, §5, equation (5)](https://arxiv.org/pdf/math/0301387#page=7).
Allowing ramification at \(2\) and infinity in \(K\) provides at most
\(h+5\) dimensions by the unit and ideal class sequence and the
three valuation bits. Neither observation forces growth.

[Bhargava–Varma, Theorem 1(b)](https://arxiv.org/pdf/1402.5738#page=2)
give mean 2-torsion size \(3/2\) among complex cubics with finitely
many prescribed local conditions. That leaves at least half in lower
density with odd class number. The prime discriminant restriction
lies outside that average. [Gillibert–Levin, Theorem 1.6](https://arxiv.org/pdf/1811.08166#page=2)
give a fixed lower bound of eleven in a family of complex cubics
without imposing prime discriminant. Producing arbitrarily large
minors while retaining the prime discriminant is open here.

## The inertia obstruction at prime level

**Proposition (Two limits on realisation).**
For \(h>0\), every
inertia-only reading in the relative test for \(K/\mathbb Q\)
kills an \(h\)-dimensional space, and \(T_2J\not\subset C\) for the
dihedral kernel in the odd trace algebra.

**Proof.** Every unramified character split at infinity has square
norm by valuation parity and positivity. Its inertia bits vanish.
The [relative norm kernel](HECKE_TWO_CYCLIC_FACTORS.md#completeness-of-the-reciprocity-tests)
has dimension \(h+1\), so the inertia image has dimension one.
The scalar class of −1 adds the other possible direction.
Theorem 5.1 gives \(A\twoheadrightarrow(k\oplus V)[t]/t^2\)
with \(V^2=0,\ \dim V=h\). Here \(P=1\), so the trace radical
\(J\) maps onto \(V\). For any preimage \(x\) of \(0\ne v\in V\),
\(T_2x\) maps to \(v+tv\) outside the image \(k\oplus V\)
of \(C\). Thus the hypothesis of Theorem 2.12 fails. These
observations leave the actual rank of realised inertia open.

## Field checks

The [checker](hecke-slice-profiles/replay/check_prime_directions.py)
uses PARI/GP 2.15.4 and Python 3.12. Run from the repository root.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_prime_directions.py
```

At \(c=29908\) it gives \(N=24151183615=5\cdot13\cdot29\cdot79\cdot157\cdot1033\)
and a length bound of 128. For \(X^3+41X-106\) at 36191 it certifies
\(\operatorname{Cl}(K)=C_2^2\) and gives \((1,1),(0,1),(1,0)\)
for the degree-two primes at \(7,11,23\). Thus \(T_7,T_{11},T_2-1\)
are independent in the cotangent space. These examples use no Hecke
tables. The proof and computations have internal review only.

## The Fricke quotient

**Theorem (Fricke quotient).**
For squarefree \(N>4\) with \(N\equiv7\bmod8\), set \(u=1+W_N\).
On all regular differentials \(S\) of the geometric special fibre
of \(X_0(N)\) there is an isomorphism
\[
  \ker(u|S)/uS \simeq
  \ker\bigl(\overline{\mathbb F}_2[D_f]\longrightarrow
           \overline{\mathbb F}_2\bigr)
\]
where the map sums coefficients on the reduced fixed set.
Good odd primes inert in \(k_0=\mathbb Q(\sqrt{-N})\) act by zero.
Split primes act by two inverse translations of the class torsor.
On basis points \(T_2\) is the squaring permutation and the
Atkin–Lehner operators permute the markings. No action by all
bad-prime Hecke operators on the old space is asserted.

[Theorem I.1.2.10](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex) uses
Lemma 2.9 independently of scalar descent in Theorem 2.12.
At each fixed point the displacement has order two, so the lower
jump is one. By [Köck, Corollary 2.3](sources/koeck-weak-ramification.pdf)
the logarithmic space with any finite stable pole set containing
the fixed points is free for Fricke. In the sum-zero residue space
each exchanged pair is the norm of one member plus a fixed point.
Thus restriction of invariant residues to fixed points identifies
the Fricke quotient with their augmentation space. The connecting
map takes the norm of a logarithmic lift. It commutes with enlarging
the pole set to contain all poles of a Hecke translate. Only stable
subgroups remain. The original level involutions translate fixed
points by ramified classes. Modulo Fricke these act freely.
For \(T_2\) linearise Cartier by
coefficient Frobenius before taking residues.

The odd trace support consists only of class-character inductions
and possibly the zero-trace system. An absolutely irreducible
non-dihedral system therefore has zero defect, including after
refining by \(T_2\). For the nontrivial odd-order unramified
character \(\psi\) trivial above 2 of §2.5, localisation selects
\(\psi,\psi^{-1}\), giving two regular copies of the 2-class
algebra after scalar extension. Hence on this full block
\(\dim A=2|P|+2\dim uA\) over the trace field of one system.

## Common reductions of opposite signs

**Corollary (Congruences between opposite Fricke signs).**
For a Fricke-stable integral cusp summand \(M\) over \(W(k)\)
the quotient \(M/(M^++M^-)\) is killed by 2 and is isomorphic
via \(1+W_N\bmod2\) to \(u\bar M=\overline{M^+}\cap\overline{M^-}\)
in \(\bar M=M/2M\). Indeed, if \((1+W_N)x=2y\), torsion freeness
gives \(y\in M^+\) and \(x-y\in M^-\). If \(a,b\) of opposite signs
agree modulo 2, then \((1+W_N)((a-b)/2)=a\) for \(a\in M^+\).
The common dimension is half the lattice rank less half the
defect. In the dihedral setting above it is \(\dim_k A/2-|P|\).
This is a dimension of common reductions, not an eigenform count.

## A non-dihedral block at 127

At a root of \(X^3+X^2+1\) for \(T_3\) the cusp lattice has rank
two over \(W(\mathbb F_8)\). The inert prime 3 acts by zero on the
fixed-point module. Hence the lattice is a free Fricke line by
lifting. The full Hecke order on this block equals
\(W(\mathbb F_8)[W_{127}]=W(\mathbb F_8)[T_3]\).
The eigenvalue difference generates the ideal of 2. The odd
determinants at 3, 5 and 7 exclude all possible quadratic inducing
fields by the three independent residue-symbol rows.

The [level-127 checker](hecke-slice-profiles/replay/check_fricke_127.py)
runs with Python 3 and PARI/GP 2.15.4. It verifies the rational
factorisation and determinants on cusp forms, checks the signs on
both forms and modular symbols, and saturates the sign spaces
separately in coefficients through 19. The combined Smith factors
are seven units and three twos. This accounts for the three
conjugate systems over \(\mathbb F_2\). See the example after
[Corollary I.1.2.11](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex) for the
argument from the integral lattice to the order.

## A prime-level normal form

**Theorem (One sign at prime level).**
Suppose \(N\) is prime and the cubic class number is odd.
Write \(C\) for the good odd trace image, \(u=1+U_N\),
\(r=\dim C/uC\). Choose \(x\) completing \(u\) in the trace
cotangent space. Then
\[
 C=\mathbb F_2[u,x]/(u^2,ux^{r-1},x^r),\qquad
 A=C\oplus\mathbb F_2 z,\qquad z\mathfrak m_A=0 ,
\]
of full length \(2r\) and type three. For the maximal ideal
\(\mathfrak a\) of the shallow Hecke algebra attached to this system,
\(\dim S_2(N)[\mathfrak a^j]=2\min(j,r)\) over
\(\overline{\mathbb F}_2\) for \(j\ge1\).

[Kedlaya and Medvedovsky, §§4 and 6](https://doi.org/10.2140/obs.2019.2.325)
count systems away from \(2N\). Here \(N\equiv7\bmod8\) and the
inducing field is \(\mathbb Q(\sqrt{-N})\). Their Conjecture 13(iii)(a)
gives the baseline two, proved for this field by Proposition 14.
[Taylor, Theorem 1.1 and Proposition 1.2](https://arxiv.org/pdf/2001.01814)
proves the conjecture and relates the localised dimension to the
full factors. Theorem 4.2 of the preprint states four and cites
Proposition 14, which constructs two forms. In this subfamily the
bound four follows from the normal form itself.

By §2.5 the shallow ideal has a single full system above it, with
residual \(T_2=U_N=1\) and residue field \(\mathbb F_2\).
Under coefficient duality the space killed by \(\mathfrak a^j\)
is dual after scalar extension to \(A/\mathfrak m_C^j A\).
For \(1\le j\le r\) this quotient has the \(j\) powers of \(x\)
starting with 1, the \(j-1\) classes \(ux^i\) for \(0\le i<j-1\)
and \(z\). Thus the first two doubled forms exhaust the eigenspace
and the whole generalised eigenspace has dimension \(2r\).
This explains an excess of \(2(r-1)\) per such system in the
level-wide multiplicity \(m(N,1)\) of §7 of their paper.

The two inertia entries generate the trace radical by Theorem 5.1.
The ordered identity makes it stable under \(T_2\), so scalar
descent applies. This is the prime specialisation of the
[odd-class-number conductor argument](HECKE_SLICE_PROFILES.md#the-kernel-of-the-dihedral-quotient).
Both \(uC\) and \(C/uC\) are cyclic over \(\mathbb F_2[x]\).
Their socle bound and the lower type bound force a socle lift of
\(T_2-1\) modulo \(C\). Hence \(uA=uC\) and the Fricke quotient
gives \(\dim uC=r-1\). See [Volume I, paper 1, §5.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex).
The auxiliary sign of Theorem I.2.3.8 specialises back to the
original sign and supplies no further power relation.

The [arithmetic depth test](HECKE_PRIME_DEPTH.md) in §5.2 gives
\(r=2\) for 135 and \(r=3\) for 557. For 117 it gives \(r\ge4\),
with equality if the relative norm certificate has even valuation
and nonzero Frobenius bit. At 10487 the [fourth reading](HECKE_PRIME_DEPTH.md#the-fourth-reading-at-10487)
gives \(r=5\). The integral minus-sign image and
[word parity](HECKE_PRIME_DEPTH.md#arithmetic-conclusions) supply the two
Frobenius readings on \(C/uC\). Lemma 3.5 then gives both top relations
in every sufficiently deep quotient of the universal special fibre.
The [stopping rule](HECKE_PRIME_DEPTH.md#one-field-calculation-for-both-depths)
uses the relaxed Galois ring of Theorem 5.4.

At 2351, 5791 and 59471 the exponents are 3, 4 and 4 for
\(x=T_3-\bar T_3\). The [two known controls](HECKE_DYADIC_CLASS.md#trivial-dyadic-group-at-5791-and-2351)
and the [new symbol test](hecke-slice-profiles/replay/check_59471_symbols.py)
check the presentations separately. Short arithmetic tests beyond
the fourth reading remain open.

The [universal special-fibre argument](HECKE_PRIME_DEPTH.md#arithmetic-conclusions)
proves the refined integral comparison under these same hypotheses.
Before fixing the sign the lower left entry of the ordered equation
forces \(ux^{r-1}=0\), and the two diagonal entries force \(x^r=0\).
With the tame mark fixed to one, \(r\) is the maximal truncated
polynomial length of a lift sending the trace parameter to the
variable.

## Inertia and the conductor

**Proposition (Inertia and the conductor).**
Put \(\mathfrak f=\{a\in C:T_2a\in C\}\),
\(D_1=C/\mathfrak f\). At prime level, allowing even cubic
class number, \(e(D_1)=h\) and
\[
                \delta=\dim(\mathfrak f+\mathfrak m_A^2)/\mathfrak m_A^2 .
\]
Indeed \(A/\mathfrak f\) is free quadratic over \(D_1\) by the
ordinary equation and comparison of the linear remainder.
All dyadic inertia differences die in \(D_1\). The unramified
row bound is attained by Theorem 5.1. The quadratic adds one
cotangent direction. Compare [Taylor, Theorem 1.1](sources/taylor-anemic-index.pdf).
This reduces the missing two directions to the image of the
conductor. Its rank for arbitrary \(h>0\) is open. The [scalar descent argument](#the-scalar-direction-at-arbitrary-cubic-class-rank)
separates this question from the one for odd traces. The
[known cases with cyclic 2-class group](#what-remains-at-prime-level)
give rank two. At class number twice an odd number the proof also
identifies the conductor.

At squarefree composite level put \(d=\omega(N)-1\). In the
row injection let \(U_K\) denote the subspace of ordinary
cubic class characters in the tangent space of \(D_1\).
Then
\[
 e(D_1)=d+\dim U_K,\qquad d\le e(D_1)\le d+h .
\]
The class quotient realises every genus character. Subtracting
their simple valuation bits leaves classes unramified at every
finite prime and split at the real place. Proposition I.3.5.1 gives
the direct sum and the dyadic norm argument. Full realisation
of the cubic class characters is open in this generality.

There is an explicit subspace at every such level. Let \(V_{\rm ram}\)
be the span of the ramified prime ideals of the cubic in
\(V=\operatorname{Cl}(K)/2\). Then \(V_{\rm ram}^\perp\subset U_K\)
and the free quadratic class quotient of Theorem 5.1 holds with
\(V/V_{\rm ram}\) in place of \(V\). For the proof see
[Proposition I.3.5.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/limits.tex).
In the octahedral extension for a nonzero character \(\lambda\),
the local decomposition group at \(p\mid N\) is cyclic or Klein four
according as \(\lambda([\mathfrak r_p])=0\) or \(1\), where
\(p\mathcal O_K=\mathfrak s_p\mathfrak r_p^2\). By Bhargava–Ghate,
Theorem 3.1 and Proposition 3.3, the least complex lift conductor is
\(N\prod_{\lambda([\mathfrak r_p])=1}p\). This tests the weight-one
route to a class direction. It does not give a necessary condition
for occurrence modulo two.

The [field calculation](hecke-slice-profiles/replay/check_ramified_classes.py)
certifies class group \(C_2\) at both \(3431\) and \(13823\), with ramified
bits \((0,0)\) and \((1,1)\) respectively. At \(3431\) the degree-two
prime over 7 gives the nontrivial class. Hence \(e(D_1)=2\),
\(T_7\in J_C\) and \((T_2-1)T_7\) is nonzero modulo \(C\).
At \(13823\) the minimum complex conductor is \(13823^2\).

At \(13823=23\cdot601\) the stored block gives \(e(D_1)=2\),
attaining the bound with \(d=h=1\).
[Proposition I.3.5.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/limits.tex) gives
\[
    D_1=\mathbb F_2[y,b]/(y^2b,b^2+y^4),
    \qquad y=T_7+1,\quad b=T_5 .
\]
The tangent dual to \(b\) is the unramified cubic class character.
The checker certifies that the prime of degree two above 5
represents the nonzero class. The rational direction 601 has
the other reading at 7. The [table calculation](HECKE_DYADIC_CLASS.md#comparison-of-the-three-tables)
checks the full quotient and Fricke ranks. The identity
\(b^2=y^4\ne0\) concerns this quotient. The proof does not
reconstruct length 52 from arithmetic alone.

## The tame sign on all paired weight-one quotients

**Proposition (The octahedral sign and the half ideal).**
Keep the negative prime-discriminant hypotheses, \(N=p\). Let \(a\)
represent any nontrivial ordinary unramified quadratic character
\(\chi_a\) of \(K\), in additive notation, and write
\((a)=\mathfrak b_a^2\). The half ideal has a well-defined
class independent of the representative. For the octahedral
form \(f_a\) in the [class quotient](#the-cubic-class-group-inside-the-prime-level-tangent-space)
and the [joint weight-one quotient](HECKE_DEFORMATION_COMPARISON.md#a-joint-weight-one-quotient)
with \(v=(0,\sqrt{-2})\) reduced in the joint order, we have
\[
 a_p(f_a)=(-1)^{\chi_a(\mathfrak b_a)},\qquad
                   u=1+U_p\longmapsto\chi_a(\mathfrak b_a)v^2 .
\]
In particular the sign bit across the nonzero class characters
is the restriction of a quadratic function. If it vanishes
identically and \(h>0\), then
\[
         \dim A\ \ge\ 4\big(h+h(h+1)/2\big)+2 .
\]
This holds, for example, if the 2-class group has no direct
factor of order two.

**Proof.** Write \(p\mathcal O_K=\mathfrak s\mathfrak r^2\).
Use the octahedral Artin lift of conductor \(p\), determinant
\(\chi_{-p}\), from the class quotient. On \(G_K\) the
projective image is the dihedral group of order eight fixing
one of the three coordinates in the even-sign model of \(S_4\).
The sign on that coordinate is \(\chi_a\). The four-cycles
are exactly the elements with both \(\chi_a,\chi_{-p}\) equal
to one, since squaring then changes the two exchanged signs.
The rotation subgroup is thus cut out over \(K\) by
\[
                        L=K(\sqrt{-pa}).
\]

Let \(R\) lift a generating rotation and \(W\) be inertia at
\(\mathfrak s\). The latter fixes the chosen square root of
\(a\) and is an involution. Since \(R\) has determinant \(-1\)
and projective order four, \(R^4=-I\). Scalars have determinant
one, since the determinant factors through \(S_4\). Hence
the image over \(L\) is cyclic of order eight, generated by
\(R\). Conjugation by \(W\) inverts projectively and preserves
the nonzero trace, so \(WRW^{-1}=-R^{-1}=R^3\).

This cyclic extension is unramified. Indeed \(L\) is totally
imaginary by positivity of \(a\) at the real place. At \(p\)
the determinant detects the entire inertia of the lift. Over
\(K\) this inertia is trivial at \(\mathfrak r\) and is killed
by passage to \(L\) at \(\mathfrak s\). Thus we have an Artin
map on \(\operatorname{Cl}(L)\) by
[Milne, Class Field Theory, V, Theorem 3.5](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=167).
On extensions of ideals from \(K\) it gives
\[
          \operatorname{Art}_L(\mathfrak c\mathcal O_L)
                    =(-I)^{\chi_a(\mathfrak c)} .
\]
Indeed away from \(p\), at a split prime the two images are
\(R^j,R^{3j}\). At an inert prime the image is
\((R^j W)^2=R^{4j}\). In both cases the bit is \(j\bmod2\).
This suffices since ideal classes have representatives prime to \(p\).

Let \(\mathfrak S\) be the prime over \(\mathfrak s\). Its
Frobenius in \(\langle R\rangle\) commutes with \(W\) by
the tame relation. Since \(3j=j\bmod8\) forces \(4\mid j\),
it is scalar. It gives the action
on the inertia-invariant line at \(p\), since the residue degree
is one. Now
\[
 (\sqrt{-pa})=\mathfrak S\,(\mathfrak r\mathfrak b_a)\mathcal O_L .
\]
The [different calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
gives \(\chi_a(\mathfrak r)=0\), proving the sign formula.
The dihedral partner has value one since the quadratic ramified
ideal is principal. On the weight-two pair \(U_p\) extracts
the coefficients at multiples of \(p\), hence the two values
act jointly. The difference \((0,-2)\) is \(v^2\) in the joint
order.

Finally \(a\mapsto[\mathfrak b_a]\) is linear into
\(\operatorname{Cl}(K)[2]\), which proves the quadratic assertion.
If every such value pairs to zero with its character, the paired
forms detect \(1+h+h(h+1)/2\) independent trace monomials and
their ordinary multiples already modulo \(uA\). The
[Fricke quotient](#the-fricke-quotient) gives the bound.
In the stated sufficient case all order-two classes are doubles.

## The total sign from the dyadic and real rows

**Proposition (A trace-form formula for the total sign).**
Allow either sign of the odd squarefree cubic discriminant
\(D=\pm N\equiv1\bmod8\), still with 2 split completely.
For a [row class](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
\(z\), valuations may be odd only at the simple primes over
\(p\mid N\). Write \(\varepsilon(z)\) for its three dyadic
unit bits against \(-1\), \(r(z)\) for its negative real signs
and \(s_p(z)\) for its nonsquare bit at the ramified prime over
\(p\), after removing an even uniformiser power. Put
\(e_2(v)=\sum_{i<j}v_iv_j\). Then
\[
             \sum_{p\mid N}s_p(z)=e_2(\varepsilon(z))+e_2(r(z)).
\]
Thus the right side, despite its quadratic expression, is a
linear functional. It gives the row of \(1+W_N\), since the
level signs multiply and products of shifts vanish to first order.

For \(D<0\) the real term is zero. Two of the three dyadic
rows coincide and their common value is the total sign.
In particular, order the places with the exceptional row first.
In the row basis of Volume I the linear part of dyadic inertia
at reciprocity of \(-1\) is
\[
          \mathsf M(\varepsilon)=
           \begin{pmatrix}u&x\\0&u\end{pmatrix},\qquad
           u=[1+W_N],\quad x=\varepsilon_1+\varepsilon_2 .
\]
This holds before assuming that every row is realised.

**Proof.** First take all finite valuations even. Apply the
[trace-form argument of Volume I](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
to \(\operatorname{Tr}_{K/\mathbb Q}(z y^2)\) and compare with
\(z=1\). For a diagonal ternary form \(\langle a,b,c\rangle\)
the test is \((-ab,-ac)_v\), equal to \(+1\) for isotropy.
The changes in its negative bits sum to zero by
[Hilbert reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf).
Write \(s=\sum r_i=\sum\varepsilon_i\), since the norm has
square class \((-1)^s\), and \(\nu=\mathbf1_{D<0}\).

* Odd places away from \(N\) contribute zero by unimodularity.
  At \(p\mid N\) the simple component has the square class of
  the norm, since the norm of a ramified quadratic unit is a
  square locally. A rational unit \(b\) represents the ramified
  component. The form is \(\langle(-1)^s,2b,2Db\rangle\)
  up to local squares. Its test changes by
  \(s_p(z)+s[p\equiv3\bmod4]\), contributing in total
  \(\sum s_p(z)+\nu s\).
* At two the negative bit is
  \((1+\varepsilon_1+\varepsilon_2)(1+\varepsilon_1+\varepsilon_3)\),
  so the change is \(s+e_2(\varepsilon)\).
* At infinity a complex factor gives isotropy. In the totally real
  case the bit changes exactly for mixed signs. Together these
  give \((1+\nu)s+e_2(r)\).

Summing proves the formula. To allow the simple valuations it
suffices to add rational classes \(q\mid N\). They translate the
dyadic vector by \([q\equiv3\bmod4]111\), changing \(e_2\)
by this same bit, and preserve the real signs. At \(q\) use
\(D/q\) since \(D\) is square in the ramified completion. The
product of the residue symbols is
\[
       \left(\frac{D/q}{q}\right)
              \prod_{p\mid N,\ p\ne q}\left(\frac q p\right)
           =\left(\frac{-1}{q}\right)
\]
by quadratic reciprocity and \(D\equiv1\bmod4\). This finishes
the extension, and the formula descends modulo the class of \(D\).

For \(D<0\) the dyadic image of the classes of even valuations
has dimension two. Its kernel is the ordinary unramified
characters by the norm and the real place, and the unit and ideal
class sequence gives dimension \(h+2\) before taking the kernel.
The image contains \(111\) from \(-1\), so the added rational
classes do not enlarge it. Such a plane has two equal coordinates
and \(e_2\) is their common value. Apply the matrix formula for
\(\mathsf M\) in the row calculation.

**Finite check.** The following Python 3 check from the repository
root returns 23 fields and 416 combinations. It tests all binary
combinations of the listed generators in the
[stored fields](hecke-slice-profiles/data/cotangent_symbols.json)
from [the residue-symbol calculation](hecke-slice-profiles/fingerprint/cotangent_symbols.gp).
It checks the row identity, without recomputing the fields or
testing the image in any Hecke algebra.

~~~py
from itertools import product
import json
from pathlib import Path
src = Path("research/arithmetic/hecke-slice-profiles/data/cotangent_symbols.json")
fields = json.loads(src.read_text())["fields"]
count = 0
for f in fields:
    eps = [z[0] for z in f["two_adic"]]
    real = f["real_signs"]
    signs = [z[1] for z in f["level_rows"]]
    if f["disc"] < 0:
        assert eps.count([sum(t) % 2 for t in zip(*signs)]) == 2
    for v in product((0, 1), repeat=f["generators"]):
        def weight(rows):
            return sum(sum(x*y for x, y in zip(v, row, strict=True)) % 2
                       for row in rows)
        assert (weight(eps)//2 + weight(real)//2 + weight(signs)) % 2 == 0
        count += 1
print(len(fields), count)
~~~

## Dividing the ordinary trace on one sign

**Lemma (The sign in a three-generator block).**
Assume negative prime discriminant, complete splitting at two and
\(h=1\). If \(e(A)=3\), then
\[
           u=1+U_p\in\mathfrak m^2,\qquad
           \operatorname{soc}A\subseteq\mathfrak m^2 ,
\]
where \(\mathfrak m\) is the radical of \(A\). Neither the sign
nor a socle element can supply a generator.

**Proof.** Write \(k=\mathbb F_2\), \(t=T_2-1\). Let \(S\) be
the image of the integral Hecke order on the \(W_p=+1\) space.
We use two consequences of [Fricke geometry](#the-fricke-quotient)
\[
 S/2S=A/\operatorname{Ann}_A u,\qquad
                 \mathfrak n\operatorname{Ann}_A u\subset uA .       \tag{1}
\]
For the first, the rank of \(S\) equals \(\dim uA\) by the
Hurwitz count and the rank inequality on each summand in the
[integral sign proof](HECKE_DEFORMATION_COMPARISON.md#the-integral-sign-lattice),
using coefficient duality. If an operator projects into \(2S\),
subtract twice a lift to make it vanish there. Multiplication by
\(1+W_p\) kills the difference integrally. This gives containment
of the reduction kernel in the annihilator, hence equality by
rank. For the second, the quadratic class number is odd. On
the two selected class lines the good radical is zero. Dualising
gives \(\mathfrak n\operatorname{Ann}_A u\subset uA\) for the
trace radical \(\mathfrak n\).

Take the [weight-one pair](HECKE_DEFORMATION_COMPARISON.md#a-joint-weight-one-quotient)
for the unique nonzero class character. It gives a quotient
\[
   B=D[t]/(t^2+(1+t)a_2),\qquad D=k[v]/v^3,\quad a_2\in(v^2),
\]
with \(C\) mapping to \(D\), \(u\) into \((v^2)\), and a good
trace \(V\) mapping to \(v\). In particular \(\operatorname{Ann}_A u\)
maps into \(vB\), since multiplication by \(v\) takes its image
into \(v^2B\) by (1) and \(B\) is free over \(D\). So the map
to \(B/vB=k[t]/t^2\) factors through \(S/2S\).

Suppose \(X=u\) or \(X\in\operatorname{soc}A\) survives modulo
\(\mathfrak m^2\). Its image in \(B\) lies in \(v^2B\), in the
second case because \(V X=0\). Thus \(V,X,t\) are independent
and form a cotangent basis. The trace radical \(\mathfrak n\)
maps onto the plane spanned by \(V,X\), by \(A=C[t]\) and
the map to \(B/vB\). Some dyadic inertia entry spans the \(X\)
line. Indeed all inertia entries vanish on the pair, and if
all vanished to first order the [unramified row bound](#the-cubic-class-group-inside-the-prime-level-tangent-space)
would give at most one trace direction.

For an inertia difference \(H_s\) and Frobenius \(F\) at
reciprocity of 2 the [ordered equations](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
give \(tH_s=H_s(F-1)\) and \(t^2=(1+t)\operatorname{Tr}F\),
with \(\operatorname{Tr}F\in\mathfrak n^2\) by the determinant.
Thus \(tX,t^2\) in degree two come from products in the trace
plane. Since \(X^2=0\), Nakayama gives
\[
                \mathfrak m^2=V\mathfrak m,\qquad
                \ker(V:A\to A)=\operatorname{soc}A .
\]
Indeed \(A/VA\) has length three, and the socle already has
dimension at least three by the multiplicity bound. This equality
of kernels is the reason to work in the full block first.

Lift to the full integral order \(\mathcal T\), using the
same letters for lifts and taking \(1+U_p\) for the sign.
Let \(\mathfrak l=(2,V,X)\mathcal T\). Every lift of a trace
radical element is of the form \(Vr+\epsilon X+2s\) for
\(r,s\in\mathcal T,\ \epsilon\in\{0,1\}\), by the plane
description and \(\mathfrak m^2=V\mathfrak m\).
For inertia \(\tau\) at reciprocity of \(-1\), put
\(P=\rho(\tau)+1\). Integrally \(\operatorname{Tr}P=2\) and
\(PF=\alpha P\) for the ordinary unit \(\alpha\). Since the
entries of \(P,F-1\) reduce into the trace radical, expansion gives
\[
  2(\alpha-1)=\operatorname{Tr}(P(F-1))
           =VQ+cX^2+2R,\qquad R\in\mathfrak l
\]
for some \(Q\in\mathcal T,\ c\in\mathbb Z_2\). Reduction in
\(A\) shows \(\bar Q\in\ker V\), hence \(\bar Q\) belongs to
the socle. By (1) the image of \(Q\) in \(S\) is even.
Also \(X^2\in2\mathfrak l S\) there. For the sign use
\(X^2=2X\) integrally and for a socle lift use \(X\in2S\).
Cancel two in the torsion-free order \(S\). This gives
\(\alpha-1\in\mathfrak l S\), impossible since the map to
\(B/vB\) kills \(\mathfrak l\) and sends \(\alpha-1\) to \(t\).
This proves the lemma.

## Both inertia directions with a cyclic cubic class group

**Theorem (Four generators from transverse dyadic rows).**
Keep the negative prime-discriminant hypotheses above and assume
\(h=1\). Let \(a\) represent the nontrivial ordinary unramified
quadratic character of \(K\). Write \(\varepsilon,\gamma\) for the
three Hilbert bits against \(-1,2\), respectively. Suppose that
for some \(\eta\in\operatorname{Sel}_2(K)\) the columns
\(\varepsilon(\eta),\gamma(a)\) are independent modulo \(111\).
Then
\[
             \delta=2,\qquad e(A)=4=1+\dim\operatorname{Sel}_2(K).
\]
The residual multiplicity is two. There is no upper bound on the
order of the cyclic Sylow 2-subgroup in the hypotheses. We do not
assert existence at every order.

If one inertia direction were missing, the sign lemma would
exclude a socle generator. The ordinary determinant
would leave a truncated plane
curve with initial equation \(d^2=V^3\) for weights \(3,2\).
There could also be powers of a third parameter. Fricke
bounds the two truncations simultaneously. To rule out an
extra chain we read the same quartic character on \(a\)
and on \(\eta\). The first value determines the sign on
the weight-one pair. The second contradicts one entry of the
ordinary equation.

**Inputs and coordinates.** The product of the three local unit
parts is a signed square. Hence \(\gamma\) has even weight.
Permute the places, replace \(\eta\) by \(-\eta\) if necessary
and multiply it by \(a\) if necessary. The rows on a basis are
\[
 \begin{array}{c|cc}
     &\varepsilon&\gamma\\ \hline
 -1  &111&000\\
 a   &000&101\\
 \eta&001&\sigma\sigma0
 \end{array}
 \qquad(\sigma=0,1).
\]
The multiplicity assertion already follows from the
[dyadic test](HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407)
applied to one of \(\eta,a\eta\). In particular the socle has
dimension three. Put \(u=1+W_p\) in \(A\). By the
[Fricke quotient](#the-fricke-quotient) and genus theory,
\[
 u^2=0,\qquad \dim uA=(\dim A-2)/2.
\]
Suppose \(e(A)=3\), the only alternative by the class quotient.
Write \(\mathfrak m\) for its radical. Besides the pure ordinary
mark and \(a\), the last tangent can be taken to be \(\eta\).
Indeed the [sign lemma](#dividing-the-ordinary-trace-on-one-sign)
kills the total sign in the cotangent space, and the
[trace-form formula](#the-total-sign-from-the-dyadic-and-real-rows)
rules out both \(-1\) and \(-\eta\) by their repeated bit.
This argument uses the tangent of the full block. It requires
no equality between the cotangent of the trace algebra and its
image. Use the [ordered equations](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
with \(\tau,F\) the matrices at reciprocity of \(-1,2\). Put
\[
 P=\tau+I,\quad H=P\bmod 2,\quad F_*=F\tau^\sigma,\quad
 J=F_*-\alpha I=\begin{pmatrix}d&b\\ V&d+L\end{pmatrix},
\]
where \(\alpha\) is the ordinary unit. Integrally
\(\operatorname{Tr}P=2,\ PJ=0,\ \det J=0\).
Indeed \(P\tau=P,\ PF=\alpha P\) and the quotient character
takes value \(\alpha\) on \(F_*\). We use the same letters
after reduction. Write \(E=e_{12}\) and \(G=I+e_{21}\).
Match the places to \(n_3,n_2,n_1\) in the row formula.
From the start choose a basis lifting this one in which
a tame generator at the simple prime of \(K\) above \(p\)
has matrix \(I+E\). Indeed its difference from the identity
squares to zero and sends a lift of the second vector to
a lift of the first. This is the basis in the
[tame mark lemma](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex).
In degree one, with \(x\) dual to the last tangent,
\[
 H=xE,\qquad
 F_*-I=VG+\beta x I,\qquad d=V+\beta x+t,\quad t=T_2-1 .
\]
Here \(\beta\) is a bit. The change to \(F_*\) cancels the
\(E\) term. Thus \(x,V,d\) are independent and \(b,L\)
belong to \(\mathfrak m^2\).

Choose the initial lift of \(x\) to be an entry of \(H\).
In degree two \(HJ=0\) gives \(xV=xd=0\), since \(E,Ee_{21}\)
are independent. Also \(d^2=0\) in degree two by \(\det J=0\).

Use the [joint weight-one quotient](HECKE_DEFORMATION_COMPARISON.md#a-joint-weight-one-quotient)
for \(a\). On that quotient \(H=0,\ V=v\bmod v^2\), and
\(d=t+v\bmod v^2\). The algebra is free on \(1,t\) over
\(k[v]/v^3\), where \(k=\mathbb F_2\). Thus \(V^2,Vd\)
are independent even in degree two, and \(V^2d\ne0\).
Moreover \(b=v^2\) there. We recall why this last coefficient
in the [length-twelve calculation](HECKE_DEFORMATION_COMPARISON.md#a-minimal-comparison-with-one-unramified-plane-direction)
uses only the paired forms. In the joint trace order the dihedral
Frobenius is \(I\) and the octahedral one has projective order
two by its nonscalar linear coefficient \(G\). In a compatible
basis its diagonal entries are \(A_0+A_1\pi\) and the negative
of this, and its off-diagonals \(B_0+B_1\pi,C_0+C_1\pi\)
with \(\pi^2=-2\). The four-matrix trace pairing identifies
the reduced representation up to conjugacy, which lifts by
lifting the basis change. Thus \(A_0,A_1,C_1\) are odd and
\(B_0,B_1,C_0\) even. The determinant gives
\(B_0C_1+B_1C_0=-2A_0A_1\), so \(B_0=2\bmod4\).
The joint upper entry reduces to \(v^2\). Inertia is trivial
on this pair.

**Two parameters and one possible extra chain.**
We work out what a three-generator block would have to look
like before using cubic obstructions. We will need the exact
order of a term annihilated by \(V\), so a bound on lengths
alone would not suffice.

Keep \(V_0,d_0\) for the actual entries of \(J\). Change \(x,V\)
by radical squares to get \(xV=0\) exactly. Indeed in each
degree \(j\ge3\) the error is a combination of \(x^j,V^j,dV^{j-1}\)
by the mixed quadrics and \(d^2=0\) in degree two. Subtract the
first term by changing \(V\), the others by changing \(x\).
These choices can use the original \(x\) in the changes to \(V\)
and the original \(V_0,d_0\) in the changes to \(x\). In \(A/VA\)
further change \(d\) by powers of \(x\) of degree at least two
so that \(xd=0\) there. This uses the same reduction degree by
degree. All processes stop by nilpotence.

Let \(l\) be the nilpotence index of \(x\) in \(A/VA\).
There \(1,d,x,\ldots,x^{l-1}\) form a basis, since \(d^2\in(x^3)\)
and \(x,d\) are independent to first order. Put \(M=VA\).
Nakayama over \(k[V]\) and \(xV=0\) show that \(V,Vd\)
generate \(M\) over \(k[V]\). Hence \(\dim\ker(V|M)\le2\).
A socle vector outside \(M\) cannot have a linear \(d\)
term since \(Vd\) is independent of \(V^2\) in degree two.
Its image must therefore be \(x^{l-1}\). Since the socle has
dimension three, such a vector exists and \(\dim(M\cap\operatorname{soc}A)=2\).
Multiplying the vector by \(x\) gives \(x^l=0\) already in \(A\).
We have a vector space decomposition
\[
           A=k\oplus kd\oplus\langle x,\ldots,x^{l-1}\rangle\oplus M.
\]
Also \(xd\in M\) is killed by \(V\). It is therefore in
the socle since \(\ker(V|M)=M\cap\operatorname{soc} A\).
In particular \(x^2d=0\). The powers of \(x\) starting at
\(x^2\) are thus a separate ideal.

If \(l=2\), the adjusted \(x\) is in the socle since
\(\operatorname{Ann}(V)\) has dimension three. This contradicts
the [sign lemma](#dividing-the-ordinary-trace-on-one-sign).
Thus \(l\ge3\).

**The plane curve acting on \(M\).** Keep the determinant in
the original entries. The image of \(A\) acting on \(M\)
is generated by \(V_0,d_0\), since \(xM=0\) and the changes
start in degree two. Express \(b,L\) as series of degree
at least two in \(x,V_0,d_0\) and set \(x=0\) to obtain
\(b_0,L_0\). The coefficient of \(V_0^2\) in \(b_0\) is one.
Indeed on the weight-one pair the adjusted \(x\) has order
at least two, \(d_0^2\) has order at least three, and
\(V_0^2,V_0d_0\) are independent in degree two. It follows
that \(M\), with generator \(V\), is a cyclic module over
\[
 R=k[[V_0,d_0]]/(D),\qquad D=d_0^2+d_0L_0+V_0b_0.
\]
At weights \(2,3\) the initial equation is \(d_0^2+V_0^3\).
Thus the associated graded is the domain \(k[s^2,s^3]\),
since initial forms multiply in the ambient weighted polynomial
ring. Orders add, with normal monomials \(V_0^i,d_0V_0^i\)
of weights \(0,2,3,\ldots\).

The quotient \(R/\operatorname{Ann}_R(M)\) has type two by
the socle calculation and length at least four by projection
of \(M\) onto the ideal \((v)\) of the pair. An ideal of
least order \(r\) contains all terms of order at least \(r+2\),
by successive cancellation. If order \(r+1\) is missing,
the same cancellation makes the ideal principal, giving a
quotient of type one. Hence the annihilator kills exactly
the terms of order at least \(r\).

Give the generator \(V\) of \(M\) weight two and set \(m=r+2\).
A basis of \(M\) is now
\[
     V^i,\ dV^i\quad(i\ge1)
     \quad\text{of weights }2,4,5,6,\ldots,m-1 .
\]
Indeed \(V,d\) act with the same leading terms as \(V_0,d_0\).
The product of two elements of \(M\) has the sum of their
weights until it reaches \(m\), when it vanishes. We have
\(m\ge8\) since \(V^2d\ne0\) on the pair. In particular
\(\dim A=m+l-2\).

**Fricke selects the cutoffs.** Write \(u=h_0+g(x)\) with
\(h_0\in M\), since there is no linear \(d\) term. Let \(a_0\)
be the weight of \(h_0\) and \(b_1\) the least power in \(g\),
taking infinity for zero. Squaring separately gives
\(2a_0\ge m,\ 2b_1\ge l\). The product \(dg\) vanishes. The rank
of multiplication by \(u\) is therefore
\[
  1+\max(0,m-a_0-2)+\max(0,l-b_1-1)
   \ \le\ \lfloor m/2\rfloor+\lfloor l/2\rfloor-2 .
\]
The three terms count \(u\) itself, multiplication of \(h_0\)
by positive orders \(2,3,\ldots\), and the multiples \(x^ig\)
for \(i\ge1\). These last two spaces are disjoint.
Fricke requires \((m+l-4)/2\). Thus both \(m,l\) are even,
\(a_0=m/2\), and \(b_1=l/2\).

**Two readings of the cubic equation.** We now have \(l\ge4\).
The classes \(x^3,V^3\) are independent modulo \(\mathfrak m^4\).
Indeed the first survives modulo \(M\) in degree three, and
the second has weight six in \(M\). In degree \(i\ge4\) the
quadrics give the spanning list \(x^i,V^i,dV^{i-1}\), so all
components in \(M\) from \(\mathfrak m^4\) have weight at least
eight. Let the two functionals on \(\mathfrak m/\mathfrak m^4\)
take the coefficient of \(x^3\) in the displayed decomposition
and the coefficient of \(V^3\) in the indicated basis of \(M\),
respectively.

Use the [cubic cochain calculation](HECKE_DEFORMATION_COMPARISON.md#a-minimal-comparison-with-one-unramified-plane-direction)
on the copy of \(G_K\) fixing \(E\). Write \(A_g=\rho_{11}(g)\),
\(B_g=\rho_{12}(g)\), \(Z_g=\rho_{21}(g)/A_g\) and to first order
\[
  \rho(g)=\left(I+\begin{pmatrix}d_g&p_g\\ c_g&d_g\end{pmatrix}\right)
              (I+\chi_{-p}(g)E).
\]
Here \(d_g+p_g=\chi_a(g)V+\chi_\eta(g)x\),
\(c_g=\chi_a(g)V+\chi_{-\eta}(g)x\) by the fixed coordinate
and the norm. There is no pure mark term in \(d_g\) since
the representation is unchanged along that tangent in the
normalised basis. Any residual basis ambiguity along this
tangent centralises \(I+E\), hence all of \(\bar\rho(G_K)\).
Hence modulo \(\mathfrak m^4\)
\[
 \begin{split}
 Z'_g&=Z_g+(A_g-1)^2+(x^2+V^2)d_g,\\
 \partial Z'&=(\chi_a\smile\chi_a)V^3+
                    (\chi_\eta\smile\chi_{-\eta})x^3.
 \end{split}
\]
Indeed the mixed products vanish in degree two and the
corrections cancel the terms \(\chi_{-p}(g)Z_h^2\) and
\(\chi_{-p}(g)c_h^3\) in the determinant expansion.
Applying the two functionals to \(Z'\) gives primitives
of the individual cups.
They vanish on odd inertia by the tame normalisation and its
square. After unramified dyadic extension killing the class of
\(5\), they give characters factoring through the finite flat
matrix image, hence unit characters by the finite flat test.

Take \((a)=\mathfrak b_a^2,\ (\eta)=\mathfrak b_\eta^2\)
prime to two by changing squares. The \(x^3\) reading forces
\[
                     \chi_a(\mathfrak b_\eta)=1.                    \tag{2}
\]
Indeed the [fourth-root primitive](HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407)
for the second cup has valuation parity divisor \(\mathfrak b_\eta\)
plus the third dyadic prime, in additive notation modulo two.
Away from two the valuation of \(\sqrt\eta\) is half that of
\(\eta\). At the first two dyadic places one takes a root of
\(\sqrt\eta\) after unramified extension, at the third a root
of \(2\sqrt{-\eta}\). The difference from our primitive is
a global quadratic character, so that divisor is zero in
\(\operatorname{Cl}(K)/2\). The third prime has bit one by
\(\gamma(a)\).

Write \(z\) for the \(V^3\) reading of \(Z'\). Then
\(\psi=\chi_a+2z\) is a quartic character unramified at
odd primes and trivial on \(1+4\mathbb Z_2\) at each dyadic
place. For the latter assertion subtract an unramified lift
of the low bit locally and divide by two. The resulting
quadratic character is a unit character, as can be checked
after an unramified extension killing that lift. Since \(a\)
is positive at infinity and \(1\bmod4\) at two, reciprocity gives
\(0=\psi((a))=2\chi_a(\mathfrak b_a)\). The
[sign proposition](#the-tame-sign-on-all-paired-weight-one-quotients)
now gives \(u=0\) on the pair. There \(g(x)=0\) as well,
since \(x\) maps to the radical square and \(b_1\ge2\).
Consequently \(h_0\) cannot start in weight four or five by
independence of \(V^2,Vd\) there. Thus \(m=2a_0\ge12\).

**The same quartic character on \(\eta\).** At real
conjugation \(c\), the determinant and trace give
\(Z_c=(A_c-1)^2/(A_cB_c)\), with \(A_cB_c=1+p_c\) to
first order. The coefficient of \(V^3\) in
\[
             Z'_c=d_c^2p_c+(x^2+V^2)d_c
                    \pmod{\mathfrak m^4}
\]
is zero, since \(\chi_a(c)=0\) gives equal \(V\) coefficients
in \(d_c,p_c\). Hence \(\psi\) vanishes there. Now \(\eta\)
is \(1\bmod4\) at the first two dyadic places and \(-1\bmod4\)
at the third. Reciprocity on \((\eta)\) and (2) give
\[
                   2z(\tau)=2\chi_a(\mathfrak b_\eta)=2
                       \quad\text{in }\mathbb Z/4 .
\]
Here the third place is precisely the embedding used for
\(H\). As \(H=xE\) to first order, \(Z'_\tau=H_{21}\)
modulo \(\mathfrak m^4\).

We can now read the contrary bit in one entry of \(HJ=0\).
Both \(H_{21},H_{22}\) lie in \(\mathfrak m^2\) and vanish
on the pair. Their \(M\) components have weight at least six
and zero coefficient of weight seven. Indeed the pure powers
starting with \(x^2\) vanish on the pair, as do \(V^3\) and
all weights at least eight, whereas \(V^2,Vd,dV^2\) have
independent images. In
\[
                       H_{21}d_0+H_{22}V_0=0
\]
the pure powers contribute nothing to \(M\), and replacing
\(d_0,V_0\) by \(d,V\) affects only weights at least ten in
\(M\). Weight eight kills the coefficient of \(V^3\) in
\(H_{22}\). Weight nine then kills that coefficient in
\(H_{21}\), since \(dV^3\) survives and \(H_{22}\) has no
weight-seven term. This contradicts \(z(\tau)=1\).

This proves the full inertia rank without a presentation,
a patching argument or a modular-symbol length.

**Field checks.** Here are the inputs and signs, with the
class number in the second column. All six satisfy the theorem.
The third field has a unit for \(a\) and a nonprincipal
half ideal for \(\eta\). This is where the quartic character
on \(\eta\) is useful even though reciprocity on \(a\)
alone gives no contradiction.

\[
\begin{array}{r|r|c|c|r}
 p&|\operatorname{Cl}(K)|&\sigma&a\text{ represented by a unit}&a_p(f_a)\\\hline
139967&2&0&\text{no}&-1\\
20759&2&0&\text{no}&-1\\
154423&2&1&\text{yes}&1\\
147727&4&1&\text{no}&1\\
27647&8&0&\text{yes}&1\\
110647&32&1&\text{yes}&1
\end{array}
\]

In each case \(-1\), a fundamental unit and a generator of a
principal power of an ideal generating the cyclic class group
give the eight Selmer classes. The first four combinations are
the unit classes. Outside those four the half ideal has class
\(n/2\) in the cyclic group of order \(n\). The check below
also computes the sign a second way for the first three fields.
In \(L=K(\sqrt{-pa})\) the certified class groups are cyclic
of orders \(8,24,8\), respectively. The class of
\(\mathfrak S\) has coordinate \(4,4,0\) modulo eight, so
has the indicated image in **every** cyclic quotient of order
eight. These are field checks. No modular symbols enter them.
Run in PARI/GP 2.15.4 with `gp -fqs 256M`.

~~~gp
check(p,f,n,s,unit,sign,sextic=0,aligned=-1)={
  my(K=bnfinit(f,1),D=idealprimedec(K,2));
  if(!isprime(p)||p%8!=7||!polisirreducible(f)||K.disc!=-p||#D!=3||
     K.cyc!=[n]||!bnfcertify(K),error("field"));
  my(A=K.gen[1],b=K.fu[1],I=idealpow(K,A,n));
  my(c=nfbasistoalg(K,bnfisprincipal(K,I,3)[2]));
  if(idealhnf(K,c)!=I,error("generator"));
  my(bits=(z,t)->vector(3,i,(1-nfhilbert(K,z,t,D[i]))/2));
  my(el=j->(-1)^(j%2)*b^((j\2)%2)*c^(j\4));
  my(rows=vector(8,i,[bits(el(i-1),-1),bits(el(i-1),2)]));
  my(J=select(i->rows[i][1]==[0,0,0],[2..8]));
  if(#J!=1||(J[1]<=4)!=unit||(-1)^((1-unit)*(n\2))!=sign,error("sign"));
  if(sextic,
    my(F=rnfequation(K,x^2+p*el(J[1]-1),1),L=bnfinit(F[1],1));
    if(L.cyc!=[sextic]||!bnfcertify(L),error("sextic"));
    my(U=select(t->t.e==1,idealprimedec(K,p))[1]);
    my(z=subst(lift(nfbasistoalg(K,U.gen[2])),y,F[2]));
    my(S=select(t->idealval(L,z,t)>0,idealprimedec(L,p)));
    if(#S!=1||bnfisprincipal(L,S[1],0)[1]%8!=2*(1-sign),error("Artin")));
  if(aligned>=0,
    my(R=select(t->t.e==2,idealprimedec(K,p))[1]);
    forperm(3,P,
      my(e=vector(3,i,i==P[3]),g=if(s,vector(3,i,(s-1)*(i!=P[3])),vector(3,i,i!=P[2])));
      if(rows[J[1]]!=[[0,0,0],vector(3,i,aligned*(i!=P[3]))],next);
      for(j=2,8,if(rows[j]==[e,g],
        if(nfhilbert(K,el(j-1),R.gen[2],R)!=1,error("tame"));
        if(unit&&j<=4,error("half ideal"));
        print([p,n,aligned,1-unit,s]);return(1))));
    error("dependent rows"));
  forperm(3,P,if(rows[J[1]]==[[0,0,0],vector(3,i,i!=P[2])]&&
    setsearch(Set(rows),[vector(3,i,i==P[3]),vector(3,i,s*(i!=P[3]))]),
    print([p,n,s,unit,sign,sextic]);return(1)));
  error("rows");
}
check(139967,y^3-y+144,2,0,0,-1,8)
check(20759,y^3-y^2-14*y+64,2,0,0,-1,24)
check(154423,y^3-y^2-2*y+152,2,1,1,1,8)
check(147727,y^3-5*y+148,4,1,0,1)
check(27647,y^3-y+64,8,0,1,1)
check(110647,y^3+19*y+124,32,1,1,1)
~~~

For comparison, [Kilford–Wiese, Appendix B, pp. 43–44](https://arxiv.org/pdf/math/0612317#page=43)
report binary dihedral blocks at 20759 and 27647 of lengths
18 and 26, both with embedding dimension four and Gorenstein
defect two. The proof uses neither table nor a bound on length.

## The scalar direction at arbitrary cubic class rank

**Theorem (Weight-one parity and scalar descent).**
Let \(K\) have prime discriminant \(-p\) and split completely at 2.
Let \(C\subset A\) be the good odd trace algebra in the associated
weight-two block, and let \(W\) be the binary Katz weight-one cusp
space at the same good maximal ideal. With \(k=\mathbb F_2\) and
\(\xi(n)=(n-1)/2\bmod 2\) on odd integers, we have
\[
  \dim_k W=\dim_k(A/C)\equiv1\bmod2,\qquad
  C\twoheadrightarrow k[\delta]/\delta^2,\quad
  T_\ell\longmapsto (1+\delta\xi(\ell))\operatorname{Tr}\bar\rho
                         (\operatorname{Frob}_\ell)
                  \quad(\ell\nmid2p).
\]
In particular \(e(C)\ge h+1\) for **every** cubic 2-class rank \(h\).
This concerns \(C\). Below we give the test for extending its
tangents to \(A\).

The difficulty is that weight lowering must pass *all* weight-one
tests, even those with no characteristic-zero lift. We count the
additional tests modulo two and construct a Hecke-balanced form on
their whole space. Fricke forces this form to have a radical. The
residual eigenform then belongs to that radical.

**The test space.** Use the [Fricke proof in Volume I](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex),
from “Corrections on the doubled supersingular divisor” onwards,
for the curve \(X'\), its odd diamond group \(\Delta\), the bundle
\(\mathcal L\) twisted by \(\chi_{-p}\), cusp divisor \(Z\), and
\(\mathcal L^2=\Omega^1(Z)\). Take \(\Delta\)-invariants, including
the indicated twist integrally. Here the effective Sylow 2-subgroup
is trivial. Write \(M=\mathcal L(-Z)\).

We recall the local form of the coefficient argument in
[Taylor, Theorem 1.1 and §4](sources/taylor-anemic-index.pdf).
The dual of \(A\) is the local weight-two cusp space. The
annihilator of \(C\) consists of forms with all odd coefficients
zero, since \(U_p\in C\) by tame recovery. Such forms are exactly
\(g^2\) for \(g\in W\). Divide by the square of the Hasse invariant
\(A_1\) and take a square root in the function field as in the
Fricke proof. The poles of the root at supersingular points are
at most simple, so multiplying by \(A_1\) gives the assertion.
Squaring commutes with the good operators. There is only one possible
residual mark since the Frobenius at 2 is trivial. Writing \(t=T_2-1\)
and \(\mathfrak f=\{b\in C:tb\in C\}\), we have
\[
     W\simeq(A/C)^\vee\simeq(C/\mathfrak f)^\vee,\qquad
                      b\bmod\mathfrak f\longmapsto tb\bmod C
\]
where the displayed map gives the identification before dualising.
Indeed \(A=C+Ct\) by the ordinary equation. In particular every
nonzero good Hecke submodule of \(W\) contains the same eigenline,
spanned by the residual cubic theta form \(g_0\).

**Parity of the tests.** Take the good local summand throughout.
The inclusion \(M\subset\mathcal L\) induces isomorphisms on its
cohomology. On the cusp quotient in characteristic two a good
odd \(T_\ell\) sums \(\ell+1\) equal values on each of the two
diamond orbits, by the Tate curve formula. Choose \(\ell\) of
residual trace one. This also eliminates the cusp quotient at
higher precision by reduction. The local summands are compatible
under reduction and connecting maps. Indeed the commuting good
operators act on the integral and reduced cohomology by the same
prime-to-level correspondences. On each finite diagram one can
project by the local idempotent of their joint finite algebra
over the complete base. In characteristic two Serre duality pairs
\(H^1(M_k)\) perfectly with \(W=H^0(\mathcal L_k)\) on these
summands. Reversing an isogeny gives the adjoint, since the two
pullbacks in the product give the degree factor by Kodaira–Spencer.
The degree and the normalising factor reduce to one and the
diamond from reversing twice acts trivially.

Let \(W_i\subset W\) consist of reductions of sections of \(M\)
modulo \(2^i\), \(i\ge1\). Their stable value is the image of
integral sections, by the exact sequence
\[
  0\to H^0(M)/2^i\to H^0(M/2^i)\to H^1(M)[2^i]\to0 .
\]
In this sequence reduction to precision one acts on the last
term by \(2^{i-1}\). Thus the codimension of \(W_i\) is the
number of torsion elementary divisors in \(H^1(M)\) of length
less than \(i\).

For \(f,g\in W_i\) take local integral lifts \(f_j\) of a section
modulo \(2^i\). Pair the connecting cocycle
\(z_{jk}=(f_k-f_j)/2^i\), reduced modulo two, with \(g\) by Serre
duality. This defines a form on \(W_i\) with radical \(W_{i+1}\).
Here are the details. Reductions of \(H^1(M)[2^{i-1}]\) annihilate
\(W_i\), since their products with a lift of \(g\) modulo \(2^i\)
are killed by \(2^{i-1}\) in \(H^1(\Omega^1)/2^i=\mathbb Z/2^i\).
Their dimension is exactly the codimension just computed, so
these are the full annihilator. They are also exactly the changes
in the reduced cocycle class when changing the lift by twice a
section modulo \(2^{i-1}\). Hence zero pairing with \(W_i\)
means that one can kill the obstruction to lifting one more step.

The form is alternating. Work on a two-affine cover, using the
map \(M^2\to\Omega^1\). The integral differential cocycle
\[
 \frac{f_k^2-f_j^2}{2^{i+1}}
       = f_j z_{jk}+2^{i-1}z_{jk}^2
\]
has zero class since \(H^1(\Omega^1)\) is torsion-free. For
\(i=1\) the extra square has trace zero too. In fact for a
cohomology class \(z\) in \(H^1(M_k)\),
\[
             \operatorname{tr}(z^2)=\operatorname{tr}(A_1 z)^2 .
\]
Use principal parts and write the two differentials as
\((z/A_1)^2\Omega\) and \((z/A_1)\Omega\), with
\(\Omega=\operatorname{KS}(A_1^2)\). Cartier fixes \(\Omega\)
by the Tate expansion \(dq/q\) and takes square roots of
residues. For the connecting class, \(A_1\) lifts to the principal
norm theta series \(a_0\), so its product with the integral torsion
class vanishes in \(H^1(\Omega^1)\). This proves alternation,
including the first step. Each drop in dimension is even.

It remains to count the characteristic-zero space modulo two.
The character \(\chi_{-p}\) is primitive, so every eigenform is
new. Count normalised eigenforms after fixing an embedding into
\(\overline{\mathbb Q}_2\). We use classical multiplicity one and
[Deligne–Serre, §§1.7–1.9 and Theorems 4.1 and 4.6](https://www.numdam.org/article/ASENS_1974_4_7_4_507_0.pdf#page=9)
for irreducibility, conductor equality and the Euler factors.
Conjugation of complex coefficients multiplies each good eigenvalue
by \(\chi_{-p}(\ell)\), by the determinant and finite image.
It preserves the good residual system. A fixed eigenform has a
quadratic self-twist. An intertwiner has scalar square and two
eigenlines interchanged outside \(G_{\mathbb Q(\sqrt{-p})}\),
so its representation is induced from a character. This character
is unramified. At \(p\) the inertia invariants have dimension one
and determinant on the complementary line is \(\chi_{-p}\).
Elsewhere use conductor \(p\). The quadratic class number is odd,
so reduction determines the character up to inversion by the
residual induction. There is exactly one such pair, supplied by
the cubic theta series. This proves odd parity.

**A pairing on all the tests.** On the supersingular divisor
\(\Sigma\) use the frames of the Fricke proof, in which
\(K_x=\upsilon(0)\) is a common nonzero binary constant, hence one.
Every value \(f(x)\) for \(f\in W\) satisfies \(f(x)^4=f(x)\),
since fourth-power Frobenius on the supersingular model is
\([-2]\) and the marking changes by a diamond. Put
\[
  B(f,g)= e_2\big((f(x)^2 g(x))_{x\in\Sigma}\big)
  \qquad(f,g\in W),
\]
where \(e_2\) is the second elementary symmetric function.
The result is binary by Frobenius and symmetric by squaring.
For any three such forms the sum of their pointwise products
vanishes, by residues after dividing their product by \(A_1\).
Thus the lists have sum zero and the cross term on adding
\(g,g'\) is \(\sum_x f(x)^4g(x)g'(x)=0\). This proves bilinearity.

For good \(\ell\), form one list over all marked \(\ell\)-isogenies
\(e:x\to y\) at \(\Sigma\), with entries
\[
                         (m_e f(y))^2 g(x)
\]
where \(m_e\) is the differential multiplier. Group by source.
The row sums give the list for \(B(T_\ell f,g)\). The sum of
the within-row \(e_2\)'s is
\[
               \sum_x g(x)^2 E_\ell(f)(x)^2=0 .
\]
Indeed \(E_\ell(f)\) is the weight-two section obtained by taking
\(e_2\) of the \(\ell+1\) pullbacks of \(f\) along the isogenies.
The symmetric expression descends and is regular at the cusps
by Tate expansions after adjoining the \(\ell\)-th roots. Use
residues of \(g E_\ell(f)/A_1\). Consequently the second symmetric
function of the entire list is \(B(T_\ell f,g)\).

Group instead by target. Duality reverses the isogenies with
multiplicity, up to the harmless diamond on the source, as in
the supersingular test. The dual multiplier is \(m_e^{-1}=m_e^2\)
since the isogenies are defined over \(\mathbb F_4\). Column sums
therefore give the list for \(B(f,T_\ell g)\). This time the
within-column contribution is \(\sum_y f(y)^4 E_\ell(g)(y)=0\),
by the same residues and \(f^4=f\) on the points. This proves
Hecke balance.

**Why the radical is nonzero.** On \(W\) let \(w\) act by Fricke
on the ratios \(f/A_1\). This is the action of \(U_p\) under
\(f\mapsto A_1f\) in weight two, since the isogeny preserves the
Hasse invariant and \(W_p=-U_p\) in characteristic zero at prime
level. Thus \(w\) preserves the summand. It preserves \(B\), also
seen by permuting the residues of
\((f/A_1)^2(g/A_1)\Omega\).

For \(wf=f\) the supersingular residues occur in equal pairs.
The Fricke half sum in Volume I gives
\[
      B(f,f)=\langle P v_f,v_f\rangle^2,\qquad
           v_f=(f/A_1)|_{\mathcal F},
\]
where \(\mathcal F\) is the set of ordinary fixed pairs and \(P\)
is pullback by squaring. Only invariance of the ratio is used
for this residue calculation. At a good split prime the induced
operator on the evaluations is \(S+S^{-1}\) for its ideal
translation \(S\). These translations commute with \(P\) and
have odd order. Take a prime in the class of a dyadic prime.
Then \(S=P^{\pm1}\), and the residual eigenvalue is zero. Since
\(T_\ell\) is nilpotent on \(W\) for this choice and \(P+P^{-1}\)
is semisimple, \(Pv_f=P^{-1}v_f\). Taking instead a split prime
of residual trace one gives \(v_f=(S+S^{-1})v_f\) by the same
argument with \(T_\ell-1\). Hence
\(\langle P(S+S^{-1})v_f,v_f\rangle=0\) by transposition.

If \(B\) were nondegenerate then \(\ker(1+w)^\perp=(1+w)W\),
so \(\ker(1+w)/(1+w)W\) would have a nondegenerate alternating
form. Its dimension is odd by the parity calculation. Thus the
radical is nonzero. Hecke balance puts \(g_0\) in the radical.

**Returning to the obstruction.** Let \(f_0\) be the integral
cubic theta lift of \(g_0\). Its reduction has even part \(g_0^4\)
by splitting at 2. Use the divided bracket of Volume I
\[
  Q_0=\tfrac12(a_0\partial f_0-f_0\partial a_0-a_0^3 f_0+f_0^4),
                   \qquad\partial=q\,d/dq .
\]
Its reduction has odd coefficients \(\xi(n)(g_0)_n\), zero first
derivatives in the supersingular frames and the prescribed good
system modulo squares by the twisted recursion. Hence the weight-two
descent test is exactly the vanishing for \(g\in W\) of
\(\sum_x\bar Q_0(x)g(x)^2/K_x^2\). The good projector and odd
diamond average suffice by adjointness, and the cusp calculation
above removes noncuspidal tests.

For this test one needs to lift only \(g^2\) modulo four.
Square local lifts of \(g\) in \(M\). They glue modulo four
since the differences before squaring are even. As a differential
this square lifts integrally by base change. At the simple lifted
zeros \(\tilde x\) of \(a_0\) take the values of these local lifts
\(\tilde g\) and put
\[
 R_x=f_0(\tilde x)^2\tilde g(\tilde x)/\tilde K_x,\qquad
                   \tilde K_x=(\upsilon a_0')(\tilde x).
\]
In the integral residue calculation of Volume I the first sum
\(\sum f_0(\tilde x)\tilde g(\tilde x)^2/\tilde K_x\) vanishes
modulo four by the lifted differential times \(f_0/a_0\).
The second sum \(\sum R_x\) vanishes modulo two by residues.
Thus \(\sum R_x^2\equiv-2e_2((R_x))\bmod4\). Evaluating
\(2Q_0\) at these zeros, summing and cancelling two now gives
\[
          \sum_x\bar Q_0(x)g(x)^2/K_x^2=B(g_0,g)=0 .
\]
No lift of \(g\) as a global weight-one form has been assumed.

The descended odd coefficients and those of \(A_1g_0\) give the
claimed homomorphism by the good Hecke recursions. Indeed polynomials
in good operators reduce to sums of good \(T_n\), whose relations
are respected by these two coefficient functionals. By Chebotarev
and the four-matrix trace pairing the representation is
\((1+\delta\xi)\bar\rho\). The tangent reads one on \(u=1+U_p\)
by tame recovery since \(\xi(p)=1\), and has scalar dyadic inertia
at reciprocity of \(-1\). This separates it from the \(h\) unramified
directions of the class group quotient.

**Exactly what adjoining the mark can lose.** Let \(I\) be
the ideal in \(C\) generated by the entries of all dyadic inertia
differences, and let \(\mathfrak n,\mathfrak m\) be the radicals
of \(C,A\). The ordered equations give \(tI\subset\mathfrak n I\)
and \(t^2=(1+t)\operatorname{Tr}F\) with \(\operatorname{Tr}F\in
\mathfrak n^2\). Thus \(I\subset\mathfrak f\subset\mathfrak n\)
and there is a well-defined linear map
\[
  \kappa:\mathfrak f/(I+\mathfrak n\mathfrak f)
      \longrightarrow\mathfrak n/\mathfrak n^2,\qquad
                  b\longmapsto tb\bmod\mathfrak n^2.
\]
Indeed \(t\mathfrak f\subset\mathfrak n\), and
\(\mathfrak m^2=\mathfrak n^2+t\mathfrak n\) by the same
quadratic equation. Consequently
\[
 C\cap\mathfrak m^2=\mathfrak n^2+t\mathfrak f,\qquad
          e(A)=1+e(C)-\operatorname{rank}\kappa .
\]
The extra one is independent since \(A/\mathfrak n A=k[t]/t^2\)
by the class quotient. The scalar tangent extends exactly when
it kills the image of \(\kappa\). In particular \(\mathfrak f=I\)
suffices. If \(h=1\), \(C/I\) is generated by a single trace \(V\)
by the unramified row bound and the class quotient. Then
\(\mathfrak f/I=(V^{\dim W})\) in that ring. There is at most
one test, the scalar reading on \(tV^{\dim W}\).

## The only possible loss for a cyclic cubic class group

**Theorem (All three trace directions and the sign test).**
Under the negative prime-discriminant and splitting hypotheses,
suppose that the cubic 2-class group is cyclic and nontrivial.
Then
\[
 e(C)=3,\qquad
 \ker\big(\mathfrak n/\mathfrak n^2\longrightarrow
                   \mathfrak m/\mathfrak m^2\big)
  =\operatorname{im}\kappa\ \subseteq\ k\cdot [u],
\]
where \([u]\) denotes the cotangent class of \(u=1+U_p\). In particular
\[
                  e(A)=3+\mathbf1_{u\notin\mathfrak m^2}.
\]
Thus the full four-generator formula is equivalent to extension
of the scalar tangent from \(C\) to \(A\). If it fails, one still
has a nonscalar ramified tangent in \(A\).

**Proof.** By the [row calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
\(e(C)\le3\). The [scalar tangent](#the-scalar-direction-at-arbitrary-cubic-class-rank)
takes value one on \(u\). If \(e(A)=4\), the formula for
\(\kappa\) gives equality in the row bound and no loss.
Otherwise \(e(A)=3\) by the [class quotient](#the-cubic-class-group-inside-the-prime-level-tangent-space).
The [sign lemma](#dividing-the-ordinary-trace-on-one-sign)
puts the nonzero class of \(u\) in the kernel. Since the trace
image in the full cotangent space already has dimension two,
\(e(C)=3\) again and the kernel is exactly that line. In this
case the [total sign formula](#the-total-sign-from-the-dyadic-and-real-rows)
identifies the surviving inertia direction. In the indicated
ordering its bits are \(100\), so its matrix is nonzero
square-zero.

The remaining test has a concrete form. Let \(c=\dim W\) and
let \(V\) be the class trace used in the sign lemma. In the
good cotangent space the class of \(tV^c\) is either zero
or the class of \(u\), since \(V^c\) generates
\(\mathfrak f/I\) over \(C/I\). The second value is precisely
failure of the formula. Thus it suffices to show \(V^c\in I\),
though that is stronger than the test requires. This result
alone does not decide the bit for every cyclic class group.

## When the unramified column is dependent

**Theorem (Four generators at class number twice an odd number).**
Suppose \(K\) has negative prime discriminant \(-p\), with 2
split completely, and \(|\operatorname{Cl}(K)|\equiv2\bmod4\).
Then
\[
 e(A)=1+\dim\operatorname{Sel}_2(K)=4,\qquad
 C/\mathfrak f\simeq\mathbb F_2[v]/v^3 .
\]
No condition on the dyadic Frobenius columns is needed. The
conductor \(\mathfrak f\) is generated by the entries of all
dyadic inertia differences. The local binary weight-one space
has dimension three.

By the [sign test](#the-only-possible-loss-for-a-cyclic-cubic-class-group)
it suffices to show that the scalar tangent survives in \(A\).
We prove the stronger identity \(\mathfrak f=I\).

**The unramified quotient.** Write \(k=\mathbb F_2\),
\(t=T_2-1\), \(u=1+U_p\), and \(\mathfrak n,\mathfrak m\) for
the radicals of \(C,A\). Use the [ordered equations](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
with \(F\) a Frobenius at reciprocity of 2. If \(I\subset C\)
is generated by all the entries of \(H_s=\rho(s)-1\) for dyadic
inertia \(s\), then
\[
 tH_s=H_s(F-1),\qquad tI\subset\mathfrak n I,\qquad
 t^2=(1+t)\operatorname{Tr}F,\qquad \operatorname{Tr}F\in\mathfrak n^2 .
\]
The last inclusion follows from \(\det F=1\) and \(F\equiv1\).
Thus \(I\) is also an ideal of \(A=C[t]\).

Let \(a\) define the nontrivial ordinary unramified quadratic
character. On the [joint weight-one quotient](HECKE_DEFORMATION_COMPARISON.md#a-joint-weight-one-quotient)
for \(a\), the traces give \(D=k[v]/v^3\), inertia is trivial
and adjoining the mark gives a free quadratic algebra over \(D\).
Choose \(V=T_\ell\) giving \(v\) at a projective four-cycle.
The [row bound](#the-cubic-class-group-inside-the-prime-level-tangent-space)
leaves just the class \(a\) as a possible tangent on \(C/I\).
Apply the row calculation directly to the trace
representation over \(C/I\). Its dyadic restriction is unramified,
and the valuation and norm arguments use only the representation.
Thus \(C/I\) is a truncated polynomial ring in \(V\) of length
at least three.

Suppose \(C/I\) has length at least four. Take its representation
modulo \(V^4\) with first variation \(a\) and keep the normalised
tame basis of the [transverse proof](#both-inertia-directions-with-a-cyclic-cubic-class-group).
On \(G_K\) write \(A_g=\rho_{11}(g)\), \(Z_g=\rho_{21}(g)/A_g\),
and to first order
\[
 \rho(g)=\left(1+V\begin{pmatrix}d_g&p_g\\c_g&d_g\end{pmatrix}\right)
              (1+\chi_{-p}(g)e_{12}).
\]
Here \(d_g+p_g=c_g=\chi_a(g)\). The
[cubic calculation](HECKE_DEFORMATION_COMPARISON.md#a-minimal-comparison-with-one-unramified-plane-direction)
gives
\[
 z(g)=[V^3](Z_g+(A_g-1)^2)+d_g,\qquad
                  \partial z=\chi_a\smile\chi_a .
\]
For clarity, put \(s_g=\chi_{-p}(g)\). Since
\(Z_{gh}=Z_g+Z_h/(A_g(A_g+\rho_{12}(g)Z_h))\), adding
\((A-1)^2\) cancels the quadratic coboundary and leaves
\[
  V^3\big(d_g^2c_h+p_gc_h^2+s_gc_h^3\big).
\]
Adding \(d_g\) after extraction cancels \(s_gc_h\).
Thus \(\psi=\chi_a+2z\) is a quartic character. It is
unramified at odd primes by the tame normalisation and kills
real conjugation \(c\) since \(d_c^2p_c+d_c=0\). In \(C/I\)
it would also be unramified at two, contradicting
[Artin reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=167)
and the class number. Hence \(C/I=D\). The free quadratic
quotient already exhibited is all of \(A/I\) by the monic
equation. Comparing coefficients of \(t\) gives \(\mathfrak f=I\).
This gives the weight-one dimension by scalar descent and
\(e(A)=4\) by the sign test.

**Scope and field checks.** The proof does not give a
presentation or integral comparison. Independent columns
on one class still give multiplicity two by the
[dyadic test](HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407).
We make no general multiplicity deduction from \(e(A)=4\).
For class number divisible by four the unramified quartic
exclusion fails.

Here \(\varepsilon(\eta)=001\). The last two examples
have **no** class with independent columns modulo \(111\).
\[
\begin{array}{r|c|ccc}
 p & |\operatorname{Cl}(K)|&\lambda&q(a)&\gamma(\eta)\\\hline
 18127&2&1&1&101\\
 31159&2&1&0&101\\
 307423&2&0&1&101\\
 106783&10&0&0&101\\
 110311&2&0&1&110\\
 418751&2&0&0&000
\end{array}
\]
Run these calls to the same PARI/GP function above. With
last argument \(\lambda\), the fourth argument \(0,1,2\)
selects \(\gamma(\eta)=101,000,110\) respectively. This
checks the field inputs without computing Hecke operators.

~~~gp
check(18127,y^3-5*y+52,2,0,0,-1,0,1)
check(31159,y^3+19*y+60,2,0,1,1,0,1)
check(307423,y^3-53*y+260,2,0,0,-1,0,0)
check(106783,y^3-y^2-6*y+128,10,0,1,1,0,0)
check(110311,y^3-y^2+46*y+32,2,2,0,-1,0,0)
check(418751,y^3+47*y+216,2,1,1,1,0,0)
~~~

## A nonzero aligned class column

**Theorem (Four generators from the connected Tate lattice).**
Suppose the cubic discriminant is a negative prime discriminant,
two splits completely and the cubic 2-class group is nontrivial
cyclic. Let \(a\) be the nonzero ordinary unramified character.
Assume, in some ordering of the dyadic places, that
\[
  \varepsilon(\eta)=100,\qquad
  \gamma(a)=011,\qquad \gamma_1(\eta)=1
\]
for a squareclass \(\eta\) of even valuations. Then
\[
        e(A)=4=1+\dim\operatorname{Sel}_2(K)
\]
and the residual multiplicity is two. The last bit is unchanged
on replacing \(\eta\) by \(a\eta\).

Here the two columns \(100,011\) coincide modulo \(111\).
The [transverse proof](#both-inertia-directions-with-a-cyclic-cubic-class-group)
does not apply. The test on the single class \(\eta\) does give
[multiplicity two](HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407),
since \(\gamma(\eta)\) is \(110\) or \(101\). We use the connected
part of the ordinary Tate module to find a trace direction that
would disappear on the positive Fricke space if there were only
three generators. This contradicts the integral ordinary equation.

**The three-generator alternative.** Suppose \(e(A)=3\).
Use the [sign test](#the-only-possible-loss-for-a-cyclic-cubic-class-group)
and the notation of the [sign lemma](#dividing-the-ordinary-trace-on-one-sign).
Both \(u\) and \(\operatorname{soc}A\) lie in \(\mathfrak m^2\).
The two trace tangents are represented by
\(a,\eta\), since they kill the repeated dyadic bit. Put
\[
 P=\rho(\tau)+I,\qquad H=P\bmod 2,\qquad J=F-\alpha I,
 \qquad x=H_{12},\quad V=F_{12},\quad d=J_{22}.
\]
As before \(\tau,F\) denote inertia at \(-1\) and a Frobenius
at reciprocity of 2, using \(F\) also for its matrix.
Use \(x,V,d\) in the special fibre. The
[row matrix](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
gives \(H=x e_{12}\) to first order. The upper right entry
of \(F-I\) takes value one on \(a\), and the lower left entry
is \(x\) to first order, since \(\gamma_2+\gamma_3=\gamma_1\).
Thus the trace plane has basis \(V,x\). The mark gives the
third independent coordinate \(d\), and to first order
\[
                J=\begin{pmatrix}d&V\\x&d\end{pmatrix}.
\]
From \(HJ=0\) and \(\det J=0\) we get
\(x^2=xd=d^2+Vx=0\) in degree two. Hence
\[
 \mathfrak m^2=V\mathfrak m,\quad
 \dim A/VA=3,\quad \dim A/V^2A\le5.
\]
Indeed the first equality follows by Nakayama, and modulo \(V^2\)
only \(Vx,Vd\) can be needed beyond degree one.

**A short chain in the Tate module.** Write the local Tate
lattice as \(\mathcal L\oplus\mathcal L\) by matrix units and
put \(L=\mathcal L/2\mathcal L\). We use the
[ordinary lattice lemma in Paper I.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
only for the following facts. The connected submodule is free
of rank one over the integral order, by the Lie lattice at good
reduction. The modified Weil pairing identifies the quotient
with the dual of the connected submodule. Suppressing the twist
and reducing the saturated sequence gives
\[
  0\longrightarrow A\xrightarrow{(l_1,l_2)}
   L\oplus L\longrightarrow A^\vee\longrightarrow0 .
\]
Here \(A^\vee\) is the binary linear dual. In particular \(L\)
is faithful. Its top and socle both have dimension two by
duality and multiplicity two. The coordinates \(l_1,l_2\) must
generate \(L\). Otherwise a basis change would send the
three-dimensional socle of \(A\) injectively into the socle of
a single copy of \(L\). The injection also gives
\[
             \operatorname{soc}L\subseteq\mathfrak m^2L\subseteq VL .
\]
Indeed the two coordinate projections of the image of
\(\operatorname{soc}A\) span \(\operatorname{soc}L\) by dimension,
and the sign lemma puts that image in \((\mathfrak m^2 L)^2\).

For every column \((c_1,c_2)^t\) of \(H\) or \(J\) we have
\(c_1l_2=c_2l_1\). Indeed before reduction the columns of
\(\rho(\tau)-I\) and \(F-\alpha I\) lie on the connected line
on every generic factor, since the quotient is unramified with
Frobenius \(\alpha\). The cross products vanish in the lattice by
torsion-freeness. In particular
\[
          V l_2=d l_1 \quad\text{exactly},\qquad
          x l_2=d l_1=0,\quad d l_2=x l_1 \quad\bmod VL.
\]
Thus \(L/VL\) has radical spanned by \(x l_1\). We claim
\[
                     x l_1\in\ker(V|L)+VL .
\]
This is immediate if its image vanishes. Otherwise \(\dim L/VL=3\).
Reducing the exact sequence modulo \(V^2\) gives
\(\dim L/V^2L\le\dim A/V^2A\le5\), since a matrix and its
transpose have equal rank. Thus multiplication by \(V\) from
\(L/VL\) onto \(VL/V^2L\) has a kernel. Lifting a nonzero
kernel vector and subtracting an element of \(VL\) gives a
vector killed by \(V\) with nonzero image in \(L/VL\).
For any vector killed by \(V\), its products by
\(\mathfrak m\) are in \(\operatorname{soc}L\) by
\(\mathfrak m^2=V\mathfrak m\). Its image therefore belongs to
the socle of \(L/VL\), which is precisely the line of \(x l_1\)
by the displayed actions of \(x,d\). This proves the claim.

**Returning to the sign.** Write
\(x l_1=z+V(r l_1+s l_2)\) with \(Vz=0\) and \(r,s\in A\).
Then \(X=x-Vr-ds\) satisfies \(Xl_1=z\), so
\[
            VXl_1=0,\qquad VXl_2=dz\in\operatorname{soc}L .
\]
Faithfulness gives \(VX\in\operatorname{soc}A\).
In particular \(V^2X=0\). On the
[weight-one pair](HECKE_DEFORMATION_COMPARISON.md#a-joint-weight-one-quotient)
we have \(x=0\), \(V=v\bmod v^2\), and \(d=t\bmod v\).
Thus \(V^2d=v^2t\ne0\) there, forcing \(s\in\mathfrak m\).
Consequently \(V,X\) still span the good trace plane in the full
cotangent space. More importantly,
\[
                 X\mathfrak m^2=XV\mathfrak m=0 .
\]

Lift \(V,X\) to the integral order. As in the sign lemma expand
\[
        2(\alpha-1)=\operatorname{Tr}(P(F-I))
                   =VQ+cX^2+2R,\qquad R\in(2,V,X).
\]
Here \(X^2\) need not vanish modulo two. But it is in the
socle after reduction, so \(V\bar Q\) is also in the socle.
Hence \(\bar Q\mathfrak m^2=0\). Both \(X,\bar Q\) in the special
fibre annihilate \(u\in\mathfrak m^2\), so their lifts are even
on the positive sign by (1). Cancel two there. This would put
\(\alpha-1\) in \((2,V,X)S\), impossible on the quotient
\(B/vB\) of the sign lemma, where it maps to \(t\ne0\).
This finishes the proof.

**Field checks.** The following three calls to the same PARI/GP
function give cyclic class groups of orders \(4,8,64\). In the
function's ordering the columns are \(001,110,101\) for
\(\varepsilon(\eta),\gamma(a),\gamma(\eta)\). None is covered
by transversality across two classes or by the unramified
quartic exclusion. These are checks of the hypotheses only.

~~~gp
check(2056751,y^3-y+552,4,0,0,1,0,1)
check(2555159,y^3-y^2-2*y+616,8,0,0,1,0,1)
check(314927,y^3-y+216,64,0,0,1,0,1)
~~~

For cyclic 2-class groups of order divisible by four this
leaves two possibilities unaccounted for by these proofs.
Either \(\gamma(a)=0\), or it is aligned and
\(\gamma_1(\eta)=0\) in the ordering of the theorem.
In the first case \(F_{12}\) no longer supplies the class
coordinate needed in \(V l_2=d l_1\). In the second the
quadratic equations no longer force \(x^2=0\) in degree two.

## A modulo four test in the remaining aligned case

**Theorem (Ordinary lines and homomorphisms modulo four).**
Let \(K\) have discriminant \(-p\), \(p\) prime, with two split
completely and cyclic cubic 2-class group of order divisible by four.
Write \(p\mathcal O_K=\mathfrak s\mathfrak r^2\). Assume the
remaining nonzero aligned pattern, in the indicated order of
the three dyadic places,
\[
\begin{array}{c|cc}
     &\varepsilon&\gamma\\ \hline
 -1  &111&000\\
 a   &000&011\\
 \eta&100&000 .
\end{array}
\]
Here \(a\) is the ordinary unramified class, and these three
classes form a basis of \(\operatorname{Sel}_2(K)\). The last
column on \(\eta\) can be normalised by multiplication by \(a\).
Choose \(\Delta\) with
\[
  (\Delta)=\mathfrak r\mathfrak b^2,\qquad
                   \beta=\gamma_1(\Delta).
\]
The bit is independent of both choices.

Let \(N_4\) count local maps from the integral Hecke order
\(\mathcal T\) to \(\mathbb Z/4\). Count a map in \(L_4\)
if its representation at two admits a free direct summand line
with quotient character unramified of Frobenius the specified
ordinary unit \(\alpha\). Count the map just once. Then
\[
\begin{array}{c|r|rr}
  &N_4& L_4\ (\beta=0)& L_4\ (\beta=1)\\ \hline
 e(A)=3&8&2&2\\
 e(A)=4,\ N_4=0&0&0&0\\
 e(A)=4,\ N_4>0&16&6&2
\end{array}
\]
In particular \(e(A)=4\) if and only if \(N_4\ne8\). There is
also a test involving only classical eigenforms. If \(\beta=1\),
all eigenforms in the block with **unramified** dyadic coefficient
completion have the same \(U_p\) sign, even if \(e(A)=4\).
The statement concerns their local completions at the specified
places. It does not assert their existence.

**The field bit.** The [different calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
gives \([\mathfrak r]\in2\operatorname{Cl}(K)\). Any two choices
of \(\Delta\) differ by an even-valuation class, so the first
\(\gamma\) row in the table proves independence.

Fix the residual basis of the [trace rows](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex).
Thus \(G_K\) fixes the first vector and the first dyadic place
corresponds to \(e_{12}\). Write \(\rho_4\) for the representation
on any of the maps counted by \(N_4\). The function
\[
              c(g)=\rho_4(g)_{21}/2\bmod 2,\qquad g\in G_K,
\]
is an additive character since both diagonal entries are odd.
Its Kummer class is positive at the real place and has valuation
parity exactly \(\mathfrak r\). Here are the local checks.

* Complex conjugation has residual upper transvection and squares
  to one. The upper left entry of its square forces the lower
  left entry to vanish modulo four.
* At \(\mathfrak s\) write a tame generator as \(I+P\). Then
  \(P^2=0\) and \(P_{12}\) is odd, so again \(P_{21}=0\).
  At \(\mathfrak r\) take the square of a conjugate whose
  residual transvection moves the first vector. The square is
  \(I+2P'\) with \(P'_{21}\) odd. These are the only possible
  odd-prime contributions by minimality.
* At two write \(\rho_4=I+2M\), with additive binary entries.
  In any lifted basis every entry of \(M\) is a unit character.
  Indeed the [finite flat lattice argument](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
  applies to this finite quotient of the integral trace
  representation. For an entry in column \(i\) take the preimage
  of the line of \(e_i\) under reduction, then quotient the
  doubled subgroup by the kernel of the selected coordinate.
  This extension of two trivial binary modules is finite flat
  by closure and quotient. Its underlying group can be cyclic
  of order four. The order-two factors are constant or
  multiplicative. Equal types give unramified action by étaleness
  or duality, a constant subgroup with multiplicative quotient
  splits by the henselian section, and in the remaining case
  the fibre above one is a \(\mu_2\)-torsor over \(\mathbb Z_2\).
  This last argument needs no exponent-two assumption.
  In particular the three conjugate lower entries give even
  valuations at all three places.

Consequently \(M_{21}(F)=\beta\), with \(F\) at reciprocity of
2. Also \(M_{21}(\tau)=0\), with \(\tau\) at reciprocity of
\(-1\). Indeed pair the Kummer class of \(c\) with \(\eta\)
by Hilbert reciprocity. The real term vanishes by positivity,
and the only possible odd term is the ramified-prime bit of
\(\eta\), zero by the [total sign formula](#the-total-sign-from-the-dyadic-and-real-rows).
The sum at two is precisely the first inertia bit, since
\(\varepsilon(\eta)=100\).

**Why three generators force a lift.** Work in the integral
order with \(H=\rho(\tau)-I,\ J=\rho(F)-\alpha I\).
Suppose \(e(A)=3\). By the [sign test](#the-only-possible-loss-for-a-cyclic-cubic-class-group)
the two trace tangents are \(a,\eta\). With \(x=H_{12}\),
\(V=J_{12}\), \(d=J_{22}\), the first orders in \(A\) are
\[
           H=x e_{12},\qquad J=\begin{pmatrix}d&V\\0&d\end{pmatrix}.
\]
Indeed \(a\) gives \(I+e_{12}\) on \(F-I\) in the row
calculation, and the independent mark varies \(d\).
Thus \(x,V,d\) form a cotangent basis.

On the generic fibre all columns of \(H,J\) lie on the connected
ordinary line in each field factor. Choose an even integer \(s\)
such that the functional \(c_1+s c_2\) is nonzero on each line.
Only finitely many slopes are forbidden. Let
\(r=c_2/(c_1+s c_2)\in\mathcal T[1/2]\) on these lines. For
each column \(c\), including a zero column,
\[
       (c_1+s c_2)r=c_2,\qquad
       I_r=\{z\in\mathcal T:zr\in\mathcal T\}.
\]
The three columns giving \(x,V,-d\) in first order show that
\(I_r\) contains lifts of generators of the special-fibre radical.

The slope cannot belong even to the positive Fricke image \(S\)
after projection. By the [half-ideal formula](#the-tame-sign-on-all-paired-weight-one-quotients)
the sign \(u\) is zero on the paired weight-one quotient
\(B\), since the cyclic 2-class group has order divisible by four.
Thus (1) of the [sign lemma](#dividing-the-ordinary-trace-on-one-sign)
sends \(\operatorname{Ann}_A u\) into \(v^2B\), as multiplication
by \(V\) on \(B\) is \(v\) times a unit. Consequently \(S/2S\)
maps onto \(B/v^2B=k[v,t]/(v^2,t^2)\).
There \(V=v,\ d=t+v\) are independent in degree one, whereas
the second column of \(J\) would give \(d=Vr\) there.

Nor can \(2r\) be integral in \(\mathcal T\). Its reduction
would be killed by the radical, since \(I_r\) surjects onto
that radical. It would therefore annihilate \(u\), so would
vanish in \(S/2S\). Cancelling two in \(S\) would make the
projected slope integral. We have proved \(2\notin I_r\).
Since \(I_r\) contains a power of two and the quotient modulo
two is \(k\), Nakayama gives
\[
          \mathcal T/I_r\simeq \mathbb Z/2^i,\qquad i\ge2.
\]
At the resulting point modulo four, \(H_{11}+sH_{21}=0\)
gives \(H_{11}=0\), so \(H_{22}=2\) by the trace.
This is the only use of the choice of slope.

**Counting and signs.** When nonempty the set of maps modulo
four is a torsor under the binary tangent space. One adds twice
a derivation at the residual point. Thus there are \(2^{e(A)}\)
maps. By the field calculation and the two traces, write
\[
  H/2=\begin{pmatrix}1+z&X\\0&z\end{pmatrix},\qquad
  J/2=\begin{pmatrix}D&Y\\\beta&D\end{pmatrix}
  \quad\bmod 2 .
\]
Here the trace of \(J\) is \(\alpha^{-1}-\alpha=0\bmod4\).
The coordinates \(X,Y,D\) vary freely by the same three
tangents. For \(e(A)=3\), \(z=1\) throughout by the slope
calculation and the zero variation of \(H_{22}\). For
\(e(A)=4\) the extra tangent \(-1\) varies \(z\) independently.
Moreover \(z+(1+U_p)/2\bmod2\) is constant across the maps
by the repeated inertia row of the total sign.

All the local entries are unit characters, hence determined
by reciprocity on \(-1,2\). The unramified mark also factors
through these two readings modulo four. Thus a line exists
exactly when the columns of \(J/2\) belong to the image of
\(H/2\), which has rank one. Any lift of this binary line
works, since the columns before division are doubled. For
\(z=1\) the line is \((X,1)\), requiring
\(D=\beta X,\ Y=XD\). For \(z=0\) the line is \((1,0)\),
requiring \(\beta=D=0\) with **both** \(X,Y\) free. Thus
\(z=1\) contributes two maps for either bit, while \(z=0\)
adds four for \(\beta=0\) and none for \(\beta=1\).

One can check the count directly. The four halved columns
below must have exactly one distinct nonzero value. This
enumerates the linear possibilities once there is a point.
It does not test existence.

~~~py
from itertools import product
for e, beta, answer in [(3,0,2), (3,1,2), (4,0,6), (4,1,2)]:
    total = lines = 0
    for X, Y, D, z in product(range(2), repeat=4):
        if e == 3 and z == 0:
            continue
        total += 1
        columns = {(1-z, 0), (X, z), (D, beta), (Y, D)}
        lines += len(columns - {(0,0)}) == 1
    assert (total, lines) == (2**e, answer)
~~~

Finally a point over an unramified integer ring with residue
field \(k'\) gives, modulo four, a point over \(\mathbb Z/4\)
by applying to the doubled terms any binary functional
\(k'\to k\) taking one to one. Indeed the subring reducing
into \(k\) is the sum of \(\mathbb Z/4\) and a square-zero
complement in the doubled ideal. The difference from the
resulting binary point is twice a \(k'\)-valued derivation.
Thus the same matrices and constant sign relation hold over
\(k'\). A classical ordinary line saturates over the DVR and
reduces to a line at this precision. Since \(H/2\) has trace
one and rank one we have \(z(1+z)=0\), and \(\beta=1\)
excludes \(z=0\). This forces the same sign in characteristic
zero since \(1,-1\) are distinct modulo four.

**Field checks.** The two values of \(\beta\) both occur in
the hypothesised pattern. The following PARI/GP check certifies
the cyclic class groups, the dyadic rows and the representative
of the ramified-prime class. If \([\mathfrak r]=j[A]\) in a
cyclic class group, it principalises \(\mathfrak r A^{-j}\),
with \(j\) even. The examples test the input bit only.
They do not count Hecke maps or exhibit a three-generator block.

~~~gp
alignedbit(p,f,n,unit,bit)={
  if(!check(p,f,n,1,unit,1,0,1),error("rows"));
  my(K=bnfinit(f,1),D=idealprimedec(K,2));
  my(R=select(t->t.e==2,idealprimedec(K,p))[1],j=bnfisprincipal(K,R,0)[1]);
  if(j%2,error("different"));
  my(A=K.gen[1],I=idealmul(K,R,idealpow(K,A,-j)));
  my(delta=nfbasistoalg(K,bnfisprincipal(K,I,3)[2]));
  if(idealhnf(K,delta)!=I,error("principalisation"));
  my(c=nfbasistoalg(K,bnfisprincipal(K,idealpow(K,A,n),3)[2]));
  my(U=[-1,K.fu[1],c]);
  my(Z=select(t->vector(3,i,nfhilbert(K,U[i],2,t))==[1,1,1],D));
  if(#Z!=1||(1-nfhilbert(K,delta,2,Z[1]))/2!=bit,error("field bit"));
  print([p,j,bit]);
}
alignedbit(18047,y^3+3*y^2+44*y+64,4,0,0)
alignedbit(63079,y^3+3*y^2-140*y+544,12,1,0)
alignedbit(1253887,y^3+3*y^2+4*y+864,4,1,1)
~~~

## A row test for the largest Gorenstein quotient

**Theorem (Sharp slice rank from one dyadic row).**
Let \(K\) be a cubic field of discriminant \(D=\pm p\) with
\(p\) an odd prime and two split completely. Let \(A\) be the
corresponding full local weight-two Hecke algebra modulo two
at level \(p\), over \(k=\mathbb F_2\), with radical \(\mathfrak m\)
and type \(t_A=\dim_k\operatorname{soc} A\). Order the dyadic
places in any way. For some \(i\), with \(\{i,j,l\}=\{1,2,3\}\),
suppose that the following map is injective.
\[
    \operatorname{Sel}_2(K)\longrightarrow k^3,\qquad
    z\longmapsto
      \big(\varepsilon_j(z),\varepsilon_l(z),\gamma_i(z)\big).
\]
Here the domain consists of squareclasses of even valuations.
The first two bits are Hilbert symbols against \(-1\), the
last against 2. Thus the test uses two inertia readings and
one Frobenius reading, at three **different** places.

Then there is a binary functional \(\lambda\in A^\vee\) with
\[
  \mathfrak m A^\vee=\mathfrak m\lambda,\qquad
  \max_{\mu\in A^\vee}\operatorname{rank}(\mu(xy))
       =\dim_k A-t_A+1.
\]
Thus a largest Gorenstein quotient loses just a hyperplane
of the socle. The proof does not require the embedding-dimension
formula or the multiplicity-two prediction.

The first equality implies that \(A\) is weakly almost
Gorenstein in the sense of
[Dao, Kobayashi and Takahashi, Definition 5.2 and Theorem 5.10](https://www.math.nagoya-u.ac.jp/~takahashi/trace15.pdf#page=16).
Their equivalence of conditions (1) and (2) works over a finite
field. We give the direct argument to retain the functional
and its field of definition.

**The criterion.** Write \(H=\rho(\tau)-I,\ J=\rho(F)-\alpha I\)
at reciprocity of \(-1,2\) respectively. Here \(\alpha\) is the
ordinary unit and we use the reductions of both matrices in \(A\).
It suffices that for a single residual row \(f\) the entries
of \(fH,fJ\) span \(\mathfrak m/\mathfrak m^2\).
In fact the following argument uses only the connected Tate
sequence, self-duality and columns with image in its connected
term. It needs no presentation of \(A\).

Use \(f\) as first row of a basis change. As in the
[connected lattice argument](#a-nonzero-aligned-class-column),
reducing the saturated inclusion gives
\[
              A\hookrightarrow L^2,\qquad 1\mapsto (b,c),
                     \qquad L^2\simeq (L^\vee)^2.
\]
The duality is \(A\)-linear by the modified Weil pairing.
In particular \(L\simeq L^\vee\) by Krull–Schmidt. Equivalently,
for every finite \(A\)-module \(B\) the two counts of maps from
\(L,L^\vee\) to \(B\) agree since their squares agree. Subtract
the counts onto proper submodules inductively to get equality
for surjections, then take \(B=L^\vee\).

For every column \((y,z)\) of the conjugated matrices,
\((y\ell,z\ell)\in A(b,c)\) for every \(\ell\in L\).
Indeed the corresponding integral operator lands in the connected
part generically by ordinarity, hence integrally by saturation.
The first entries still generate \(\mathfrak m\), since right
multiplication by the inverse basis change preserves their span.
It follows that \(\mathfrak m L\subseteq Ab\). For multiplicity
above one we claim
\[
                         \mathfrak m L=\mathfrak m b.
\]
Indeed let \(M=\dim_k\operatorname{soc}L\), also the dimension
of the top of \(L\) by duality. On passing to tops in the
connected sequence \(0\to A\to L^2\to A^\vee\to0\), at most
one dimension is lost from the middle term. Thus
\(t_A\ge2M-1\). For \(M>1\) we must have
\(b\notin\mathfrak mL\), since otherwise the inclusion would
embed \(\operatorname{soc}A\) into just one copy of
\(\operatorname{soc} L\). Consequently every element of
\(\mathfrak m L\) has coefficient in \(\mathfrak m\) on \(b\).
For \(M=1\) we can conclude directly without the refinement,
since \(L\) is cyclic and faithful, so \(L\simeq A\) and
\(A^\vee\simeq A\).

For \(M>1\) choose \(\varphi\in L^\vee\) corresponding to \(b\)
by any self-duality of \(L\). Dualise the injection to obtain
a surjection from \((L^\vee)^2\) onto \(A^\vee\). On the
radical the image is generated by the functionals
\[
      z\mapsto\varphi(zr b),\qquad z\mapsto\varphi(zr c),
                        \qquad r\in\mathfrak m .
\]
As \(\mathfrak m c\subseteq\mathfrak m b\), only the first
family is needed. This is the asserted equality for
\(\lambda(z)=\varphi(zb)\).

The annihilator of \(\mathfrak m A^\vee\) in \(A\) is the socle. Thus
\(\operatorname{Ann}_A\lambda\subseteq\operatorname{soc}A\).
Since \(A\) is not a field, \(\mathfrak m A^\vee\ne0\) and
\(\lambda\notin\mathfrak m A^\vee\) by Nakayama. Its annihilator
is the hyperplane on which it vanishes in the socle. Every other
functional loses at least that many dimensions on the socle.
The [slice correspondence](HECKE_SLICE_PROFILES.md#slices-and-gorenstein-quotients)
now gives the quotient assertion.

**Finding the row.** By the
[trace rows of Volume I](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
a tangent of \(A\) restricts on the good traces to a class
\(z\in\operatorname{Sel}_2(K)\). Indeed the only extra allowed
valuation, at the simple prime above \(p\), is removed by
multiplication by \(D\). This normalisation is unique and does
not change the dyadic bits. Write \(n_s\) for the three nonzero
binary square-zero matrices, numbered by the three places.
On this tangent the two matrices read
\[
          H=\sum_s \varepsilon_s(z)n_s,\qquad
          J=\sum_s \gamma_s(z)n_s+tI
\]
to first order, with \(t\) the variation of the ordinary mark.
Choose the nonzero row \(f\) killing \(n_i\). Then \(fn_j,fn_l\)
are independent, since the nonzero row spaces of the two rank-one
matrices are distinct, and \(fn_j+fn_l=f\) since
\(\sum n_s=I\). Hence \(fH=0\) kills the first two readings
in the test. The equation \(fJ=0\) forces
\(\gamma_j(z)=\gamma_l(z)=t\). The norm of \(z\) is a signed
square, so \(\sum\gamma_s(z)=0\), giving \(\gamma_i(z)=0\).
By injectivity \(z=0\), then \(t=0\). This kills the whole
tangent because \(A=C[T_2]\). No realisation of the formal
rows is presumed.

For negative discriminant this covers every odd cubic class
number and every cyclic nontrivial cubic 2-class group with
\(\gamma(a)\ne0\) on the ordinary unramified class \(a\).
Indeed the [total sign ordering](#the-total-sign-from-the-dyadic-and-real-rows)
has \(\varepsilon_2=\varepsilon_3\). Take \(i=2\) or 3, with
\(\gamma_i(a)=1\) in the cyclic case, possible by even weight.
Vanishing of the two retained inertia bits kills the entire
inertia column, leaving at most \(a\) by the
[class quotient argument](#the-cubic-class-group-inside-the-prime-level-tangent-space).
The last bit removes it.

This argument controls \(\mathfrak m L\), leaving the number
of generators of \(L\) undetermined. In particular sharpness
alone does not prove multiplicity two.

**Test against the stored tables.** On the prime-level portion
of the [slice survey](HECKE_SLICE_PROFILES.md#slices-and-gorenstein-quotients)
the test selects precisely the 131 tables attaining the bound,
109 of negative and 22 of positive discriminant. It selects none
of the nine deficient ones. This is a finite comparison, with
no converse claimed. In particular at 15641 the inertia map
has full rank three but \(\gamma_i\) vanishes on the class
with inertia vector supported at \(i\), for each \(i\). At
37087 a nonzero class vanishes at all three places. These are
different ways the criterion can fail.

Run from the repository root. Compare multisets at each level
to avoid identifying the four fields at 28279 with individual
tables. This reads the stored class-field and slice data, with
the same qualifications on the field list and the database
as in the survey. It does not recompute the Hecke algebras.

~~~py
import json
from collections import Counter
from pathlib import Path
data = Path('research/arithmetic/hecke-slice-profiles/data')
def read(name):
    return json.loads((data / (name + '.json')).read_text())
def passes(basis):
    # For each i retain gamma at i and epsilon at both other places.
    for i in range(3):
        span = {0}
        for bits, real, tame in basis:
            col = sum(bits[j][int(i == j)] << j for j in range(3))
            span |= {x ^ col for x in span}
        if len(span) == 1 << len(basis):
            return True
    return False
observed = Counter((r['level'], r['deficit'] == 0)
                   for r in read('arithmetic_fingerprint')['records']
                   if len(r['factorisation']) == 1)
levels = {n for n, ok in observed}
tested = [(r['level'], r['disc'] < 0, passes(r['cubic']['selmer']))
          for r in read('class_field_fingerprint')['fields'] if r['level'] in levels]
assert Counter((n, ok) for n, neg, ok in tested) == observed
assert Counter((neg, ok) for n, neg, ok in tested) == {
    (True, True): 109, (False, True): 22, (True, False): 3, (False, False): 6}
~~~
