# Length at squarefree levels and cotangent directions at prime level

See [Volume I, paper 1, §5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex), [Volume I, paper 3, §3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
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

The [proof of Theorem I.3.6.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex)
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
for \(\delta=2\). It follows when \(h=0\). For general \(h\) the
next step is to realise the missing ramified classes or find a
constraint on their local images.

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
of \(C\). Thus the hypothesis of Theorem 2.11 fails. These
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

[Theorem I.1.2.9](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex) uses
Lemma 2.8 independently of scalar descent in Theorem 2.11.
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
[Corollary I.1.2.10](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex) for the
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
conductor. Its rank for arbitrary \(h>0\) is open.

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
