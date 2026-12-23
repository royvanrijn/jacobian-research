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
for \(\delta=2\). It follows when \(h=0\) and in the
[rank-one case with transverse dyadic rows](#both-inertia-directions-with-a-cyclic-cubic-class-group)
under the half-ideal condition there. For general \(h\) the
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
conductor. Its rank for arbitrary \(h>0\) is open. The
[transverse case](#both-inertia-directions-with-a-cyclic-cubic-class-group)
below gives rank two without determining the conductor itself.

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

## Both inertia directions with a cyclic cubic class group

**Theorem (Four generators from transverse dyadic rows).**
Keep the negative prime-discriminant hypotheses above and assume
\(h=1\). Let \(a\) represent the nontrivial ordinary unramified
quadratic character of \(K\). Write \(\varepsilon,\gamma\) for the
three Hilbert bits against \(-1,2\), respectively. Suppose that
for some \(\eta\in\operatorname{Sel}_2(K)\) the columns
\(\varepsilon(\eta),\gamma(a)\) are independent modulo \(111\).
If the Sylow 2-subgroup has order two, require also that \(a\)
has no unit representative, or equivalently that the half ideal
of \(a\) is nonprincipal. Here the half ideal of \(a\) is
\(\mathfrak b\) with \((a)=\mathfrak b^2\), well defined up
to a principal factor.
Then
\[
             \delta=2,\qquad e(A)=4=1+\dim\operatorname{Sel}_2(K).
\]
The residual multiplicity is two. There is no upper bound on the
order of the cyclic Sylow 2-subgroup in the hypotheses. We do not
assert existence at every order.

The key is an integral obstruction. If one inertia direction were
missing, the ordinary determinant would leave a truncated plane
curve with initial equation \(d^2=V^3\) for weights \(3,2\).
Fricke determines the truncation on the positive sign. There the
trace of the ordered equation, divided by two, would kill a
parameter that must survive.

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
Let \(S\) be the image of the **integral** order on the
\(W_p=+1\) space. Then
\[
                         S/2S=A/\operatorname{Ann}_A(u).            \tag{1}
\]
Indeed its rank equals \(\dim uA\) by the Hurwitz count and
the rank inequality on each summand in the
[integral sign proof](HECKE_DEFORMATION_COMPARISON.md#the-integral-sign-lattice),
using coefficient duality. If an operator projects into \(2S\),
subtract twice a lift to make it vanish there. Multiplication by
\(1+W_p\) then kills it integrally. This gives containment of
the reduction kernel in the annihilator, hence equality by rank.

Suppose \(e(A)=3\), the only alternative by the class quotient.
Write \(\mathfrak m\) for its radical. Besides the pure ordinary
mark and \(a\), the last tangent can be chosen from
\(-1,\eta,-\eta\), by subtracting the first two tangents.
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
In degree one, with \(x\) dual to the last tangent,
\[
 H=xB,\quad B=I,E,I+E\ \text{respectively},\qquad
 F_*-I=VG+\ell x I,\qquad d=V+\ell x+t,\quad t=T_2-1 .
\]
Here \(\ell\) is a bit. The change to \(F_*\) cancels the
\(E\) term. Thus \(x,V,d\) are independent and \(b,L\)
belong to \(\mathfrak m^2\).

Choose the initial lift of \(x\) to be an entry of \(H\).
In degree two \(HJ=0\) gives \(xV=xd=0\), since \(B,Be_{21}\)
are independent. Also \(d^2=0\) by the determinant of \(J\)
and \(x^2=0\) if \(B\) is invertible by the determinant of \(P\).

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

**Bounding the extra powers of \(x\).** We claim
\[
             \mathfrak m^3/\mathfrak m^4
                    =\langle V^3,dV^2\rangle.                      \tag{2}
\]
Only \(B=E\) with \(x^2\) surviving in degree two needs proof.
The last tangent is then \(\eta\). The sign \(u\) has zero
coefficient on \(a\) by the paired quotient and on the pure mark
by trace descent. Since \(u^2=0\) while \(x^2\) survives,
\(u\in\mathfrak m^2\).

Here are the precise uses of the
[cubic cochain calculation](HECKE_DEFORMATION_COMPARISON.md#a-minimal-comparison-with-one-unramified-plane-direction).
On \(G_K\) normalise inertia at the simple prime to \(I+E\).
Write \(Z_g=\rho(g)_{21}/\rho(g)_{11}\), and \(d_g\)
for the first diagonal variation after factoring out the
residual matrix on the right. Modulo \(\mathfrak m^4\),
\[
 \partial\big[Z+(\rho_{11}-1)^2+(x^2+V^2)d_\bullet\big]
  =(\chi_a\smile\chi_a)V^3+(\chi_\eta\smile\chi_{-\eta})x^3.
\]
Indeed the fixed permutation coordinate reads
\(\chi_a V+\chi_\eta x\), the lower entry reads
\(\chi_a V+\chi_{-\eta}x\) by the norm and the mixed products
vanish in degree two. These are exactly the inputs to the
expansion there. The square term cancels the entire
\(\chi_{-p}(g) Z_h^2\) term. A functional on the third layer
extends linearly to the radical modulo its fourth power.
If it selects just one cube, it gives a primitive of that
cup vanishing on odd inertia and giving unit characters
after suitable unramified extension at two. Indeed the tame
matrix and its square give the odd assertion. Kill the
unramified dyadic characters first, including the class of
\(5\) for \(\sigma=1\). The resulting character factors
through the finite flat matrix image, so the finite flat test
applies. These arguments do not require \(\eta\) to be a unit.

If \(4\mid|\operatorname{Cl}(K)|\), a functional selecting
\(x^3\) and killing \(V^3\) is impossible. The parity divisor
of a primitive for \(\chi_\eta\smile\chi_{-\eta}\) is the
half ideal of \(\eta\) plus the third dyadic prime modulo
principal divisors and squares. This is the fourth-root
calculation in the [parity lemma](HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407)
after unramified dyadic extension. At the first two places
one takes a root of a square root of \(\eta\), at the third
a root of \(2\sqrt{-\eta}\). Unramified extension preserves
valuation parity. The half ideal has class killed by two,
hence zero modulo two by cyclicity. The third prime has
nonzero class by \(\gamma(a)\). Thus \(x^3\in\langle V^3\rangle\)
in degree three, which proves (2).

If the Sylow 2-subgroup has order two, a functional selecting
\(V^3\) and killing \(x^3\) is impossible instead. Its primitive
would give a cyclic quartic lift of \(\chi_a\) unramified at
odd primes, killing \(1+4\mathbb Z_2\) at each dyadic place
by subtracting a local unramified lift and using the unit test.
Choose \((a)=\mathfrak b^2\) prime to two by changing squares.
By hypothesis \([\mathfrak b]\ne0\bmod2\). The quartic
character must take value two on \(\mathfrak b^2\), whereas
reciprocity gives zero since \(a\) is positive at the real
place and \(1\bmod4\) at two. Thus \(V^3\) lies in the span
of \(x^3\) in degree three.

In this latter case we give the extra argument needed for (2).
Suppose \(x^3\) survives. Make changes to \(x,V\) by radical
squares until \(xV=0\) exactly. Indeed in degree \(j\ge3\)
the error is a sum of multiples of \(x^j,V^j,dV^{j-1}\).
Subtract the first by changing \(V\), the other two by changing
\(x\). The process stops by nilpotence. In \(A/VA\) one may
also change \(d\) by powers of \(x\) starting at degree two so
that \(xd=0\) there. Write \(l\) for the nilpotence index of
\(x\) there. The quotient has basis \(1,d,x,\ldots,x^{l-1}\)
since \(d^2\in(x^3)\) there and \(d,x\) are independent
to first order. Here \(l\ge3\) by independence of \(x^2\)
from \(V^2,Vd\) in degree two, seen by the paired quotient
(choose the initial \(x\) from \(H\)).

The ideal \(VA\) is generated by \(V,Vd\) over \(k[V]\).
Indeed \(A\) is generated over \(k[V]\) by lifts of the above
basis, by Nakayama. Thus multiplication by \(V\) on \(VA\)
has cokernel, hence kernel, of dimension at most two. A socle class outside it cannot have a linear \(d\)
term since multiplication by \(V\) would give \(Vd\) modulo
\(V^2,\mathfrak m^3\). Consequently some \(x^{l-1}+Vc\) is
in the socle, forcing \(x^l=0\) in \(A\). Now
\(V^3\in(x^3)+\mathfrak m^4\) implies \(V^3\in(x^3)\)
by reduction modulo \(x^3\) and Nakayama, since there the
third layer is spanned by \(dV^2\) and the fourth is zero.
The higher powers \(x^i,\ i\ge l\), are zero and
\(1,x,\ldots,x^{l-1},d\) are independent modulo
\(V\), so \(V^3=0\). Then \(V^2(F_*-I)=0\), since \(xV=0\),
the linear terms involve only \(x,V\), and \(V^2\mathfrak m^2=0\).
This contradicts the integral trace test on the pair. Explicitly,
lift \(V^2(F_*-I)=2Q\) to the integral order, multiply by \(P\),
trace and cancel two. Reduction gives \(V^2t=\operatorname{Tr}(HQ)\),
impossible on the pair. The changed \(V^2\) still maps to
\(v^2\) there. This proves (2). In the rest of the proof \(V,d\)
again denote the original entries of \(J\).

**The plane quotient.** By (2), every radical power from the
third on is spanned by \(V^j,dV^{j-1}\) and the higher such
terms. Indeed multiplication by \(x\) and a second \(d\)
give zero in the associated graded. Replace \(x\) by itself
plus terms in \((V,d)^2\) to make \(xV=0\). Put \(B'=k[V,d]\)
inside \(A\). Thus \(xd\in\mathfrak m^3\subset VB'\) and
\(x^2d=0\). There are two possibilities.

* If \(x^2=0\) in degree two, \(A/VA\) has length three.
  Thus \(\operatorname{Ann}(V)\) equals the socle, \(x\) is in
  the socle, and \(A=B'\oplus kx\) as vector spaces.
* Otherwise \(A=B'\oplus kx\oplus kx^2\) as vector spaces by
  (2) and the paired quotient. A socle vector has no linear
  \(x\) term by multiplication by \(x\). Its \(B'\) component
  must be in \(\operatorname{soc} B'\), since \(x^2\) kills
  \(V,d\). This last socle has dimension at most two because
  \(B'/VB'\) has length two. Hence equality holds and
  \(x^2\) itself is in the socle by the dimension three bound.

In both cases \(B'\) has type two and length at least six since
\(V,d\) generate the pair. In \(A\), the entries \(b,L\)
belong to \((V,d)^2 B'\) up to possible multiples of the socle
element \(x^2\). Choose series \(b_0,L_0\) in \((V,d)^2\)
for these components. The coefficient of \(V^2\) in \(b_0\)
is one by the calculation on the pair, where \(x\) has image
in the radical square and the fourth power vanishes. Thus
\(B'\) is a quotient of
\[
 R=k[[V,d]]/(D),\qquad D=d^2+dL_0+Vb_0.
\]
With weights \(2,3\) the initial equation is \(d^2+V^3\).
Reduction by the equation gives unique normal monomials
\(V^i,dV^i\) of weights \(0,2,3,4,\ldots\), one of each
indicated weight. Indeed the associated graded is the domain
\(k[s^2,s^3]\), since initial forms multiply in the ambient
weighted polynomial ring. Hence orders add.

A finite-colength ideal of least order \(N\ge4\) contains all
terms of order at least \(N+2\), by successive cancellation.
If order \(N+1\) is missing, the ideal is principal by the same
argument. Its quotient then has type one (only order \(N+1\)
can be in the socle, by multiplication by \(V,d\)).
So \(B'\) is precisely the truncation killing all orders
\(\ge N\), with length \(N-1\), \(N\ge7\).

**Fricke selects one truncation.** Write \(u=h_0+c\) with
\(h_0\in B'\) and \(c\) in the extra summands. In the case
of two extra summands \(u\in\mathfrak m^2\), as seen above.
Thus \(c\) is always in the socle. The square-zero condition
forces \(h_0\) to have order \(a_0\ge\lceil N/2\rceil\)
(order infinity for zero), so \(u\) kills \(x\) in both cases.
Multiplication by \(u\) has rank
\[
                   1+\max(0,N-a_0-2),
\]
counting \(u\ne0\) and the products by positive orders
\(2,3,\ldots\). With two extra summands \(N\) would be odd
and the rank at most \((N-3)/2\), short of the required
\((N-1)/2\). We are left with just \(kx\), \(N=2a_0\)
and \(a_0\ge4\). By (1), \(S/2S\) is the same plane quotient
truncated at \(a_0\), with \(x=0\). In particular \(V,d\)
remain independent to first order.

**The integral contradiction.** Let \(\mathfrak q\) be the
maximal ideal of \(S\) and \(I=(2,V,d^2)S\). We have \(d\notin I\)
and \(\mathfrak q^2\subset I\). Lift \(b_0,L_0\) with coefficients
in \(\mathbb Z_2\) and lift \(D\) with the determinant sign,
\(d^2+dL_0-Vb_0\). Its value in \(S\) belongs to \(2\mathfrak q\),
by \(\det J=0\) and the equality of entries modulo two there.

For \(P_{12},P_{21},P_{22}\) choose polynomial lifts
\(p_{12},p_{21},p_{22}\) in \((V,d)^2\) of their \(B'\)
components modulo two. This is possible because their only
linear term in \(A\) is along \(x\). In \(S\) these lifts
agree with the entries modulo two. Now
\[
  0=\operatorname{Tr}(PJ)
   =2d+P_{12}V+P_{21}b+P_{22}L
   \equiv 2d+Q \pmod{2I},\qquad
  Q=p_{12}V+p_{21}b_0+p_{22}L_0.
\]
Indeed \(V\in I\) and the remaining factors of the products
belong to \(I\). Modulo two \(Q\) vanishes already in \(B'\):
the omitted \(x\) terms there vanish in the products in the
full \(A\), as \(x\) is in its socle.

Consequently as a formal series modulo two, \(Q\) is a
multiple of \(D\) plus normal terms of weights at least
\(2a_0\). The multiplier has no constant since \(Q\) starts
in ordinary degree three and \(D\) in degree two. Each high
normal monomial is, modulo \(D\), a sum of products of two
terms of orders at least \(a_0\). Indeed split each weight
\(w\ge2a_0\) into \(a_0+(w-a_0)\), multiply the two normal
monomials and correct successively higher weights. Equivalently
one can run this cancellation before lifting any multipliers.
All products have ordinary degree at least four.
On lifting to \(S\), each product belongs to \(4S\) by (1)
and the multiple of \(D\) belongs to \(2\mathfrak q^2\).
The remaining coefficient errors are even series of ordinary
degree at least two. Thus \(Q\in2I\), forcing \(2d\in2I\).
Torsion-freeness gives the contradiction \(d\in I\).

This proves the full inertia rank without a presentation,
a patching argument or a modular-symbol length. The integral step
uses both signs through (1). Working just inside the reduced
positive sign would lose the term \(2d\).

**Field checks.** The following PARI/GP 2.15.4 input, run with
`gp -fq`, certifies the tuples \((p,|\operatorname{Cl}(K)|,\sigma)\)
\((139967,2,0),(20759,2,0),(147727,4,1),(27647,8,0),(110647,32,1)\).
It rejects \(154423\) at the unit test, with no conclusion on
its embedding dimension. Here each class group is cyclic and
the classes of even finite valuation are generated by \(-1\), a fundamental
unit and a generator of the principal power of a class-group
generator. The first four combinations are exactly the units
modulo squares. These are checks of the hypotheses only.

~~~gp
check(p,f,n,s)={
  my(K=bnfinit(f,1),D=idealprimedec(K,2));
  if(!isprime(p)||p%8!=7||!polisirreducible(f)||K.disc!=-p||#D!=3||
     K.cyc!=[n]||!bnfcertify(K),error("field"));
  my(A=K.gen[1],b=K.fu[1],I=idealpow(K,A,n));
  my(c=nfbasistoalg(K,bnfisprincipal(K,I,3)[2]));
  if(idealhnf(K,c)!=I,error("generator"));
  my(bits=(z,t)->vector(3,i,(1-nfhilbert(K,z,t,D[i]))/2));
  my(rows=vector(8,i,my(j=i-1,z=(-1)^(j%2)*b^((j\2)%2)*c^(j\4));
     [bits(z,-1),bits(z,2)]));
  forperm(3,P,if(setsearch(Set(rows),[[0,0,0],vector(3,i,i!=P[2])])&&
    setsearch(Set(rows),[vector(3,i,i==P[3]),vector(3,i,s*(i!=P[3]))]),
    if(n==2&&sum(i=2,4,rows[i][1]==[0,0,0]),print([p,"unit"]);return(0));
    print([p,n,s]);return(1)));
  error("rows");
}
check(139967,y^3-y+144,2,0)
check(20759,y^3-y^2-14*y+64,2,0)
check(154423,y^3-y^2-2*y+152,2,1)
check(147727,y^3-5*y+148,4,1)
check(27647,y^3-y+64,8,0)
check(110647,y^3+19*y+124,32,1)
~~~

For comparison, [Kilford–Wiese, Appendix B, pp. 43–44](https://arxiv.org/pdf/math/0612317#page=43)
report binary dihedral blocks at 20759 and 27647 of lengths
18 and 26, both with embedding dimension four and Gorenstein
defect two. The proof uses neither table nor a bound on length.
