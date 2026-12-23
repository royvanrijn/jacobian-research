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
for \(\delta=2\). It follows when \(h=0\). For \(h=1\) either of two sufficient tests works,
[transversality across two classes](#both-inertia-directions-with-a-cyclic-cubic-class-group)
or [independence on one class when the 2-class group has order two](#when-the-unramified-column-is-dependent).
For general \(h\) the next step is to realise the missing ramified classes or find a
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
conductor. Its rank for arbitrary \(h>0\) is open. The two
[rank-one results](#what-remains-at-prime-level)
below give rank two without determining the conductor itself.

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

If one inertia direction were missing, the ordinary determinant
would leave a truncated plane
curve with initial equation \(d^2=V^3\) for weights \(3,2\).
There could also be powers of a third parameter. Fricke
bounds the two truncations simultaneously. To rule out an
extra chain we read the same quartic character on \(a\)
and on \(\eta\). The first value determines the sign on
the weight-one pair. The second contradicts one entry of the
ordinary equation. Finally, on the positive sign the integral
trace of that equation, divided by two, would kill a parameter
that must survive.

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
Indeed the rank of \(S\) equals \(\dim uA\) by the Hurwitz count and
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
From the start choose a basis lifting this one in which
a tame generator at the simple prime of \(K\) above \(p\)
has matrix \(I+E\). Indeed its difference from the identity
squares to zero and sends a lift of the second vector to
a lift of the first. This is the basis in the
[tame mark lemma](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex).
In degree one, with \(x\) dual to the last tangent,
\[
 H=xB,\quad B=I,E,I+E\ \text{respectively},\qquad
 F_*-I=VG+\beta x I,\qquad d=V+\beta x+t,\quad t=T_2-1 .
\]
Here \(\beta\) is a bit. The change to \(F_*\) cancels the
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

For \(l=2\), \(x\) is in the socle since \(\operatorname{Ann}(V)\)
has dimension three. For \(l\ge3\), \(x^2\) survives in degree
two by reduction modulo \(V\), so \(B=E\), the last tangent
is \(\eta\) and \(u\in\mathfrak m^2\). Indeed \(u\) has zero
linear coefficient on \(a\) by the pair and on the pure mark
by trace descent, and \(u^2=0\).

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
\(2a_0\ge m,\ 2b_1\ge l\). The product \(dg\) vanishes,
also for \(l=2\) since then \(x\) is in the socle. The rank
of multiplication by \(u\) is therefore
\[
  1+\max(0,m-a_0-2)+\max(0,l-b_1-1)
   \ \le\ \lfloor m/2\rfloor+\lfloor l/2\rfloor-2 .
\]
The three terms count \(u\) itself, multiplication of \(h_0\)
by positive orders \(2,3,\ldots\), and the multiples \(x^ig\)
for \(i\ge1\). These last two spaces are disjoint.
Fricke requires \((m+l-4)/2\). Thus both \(m,l\) are even,
\(a_0=m/2\), and \(b_1=l/2\) if \(l\ge4\).

**Two readings of the cubic equation.** Suppose \(l\ge4\).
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

**The remaining truncation.** Thus \(l=2\), so \(x\) is
in the socle. Revert to the original \(V,d\). Their algebra
\(B'=k[V,d]\) satisfies \(A=B'\oplus kx\) as vector spaces,
since products in the radical do not see \(x\). It has
type two and length \(m-1\). On it the determinant equation
\(D=0\) holds exactly, since terms involving \(x\) in the
entries disappear in products. The same normal monomial
argument therefore gives precisely the truncation at \(m\).
The \(B'\) component of \(u\) has order \(a_0=m/2\):
the original entries differ by radical squares, of weight
at least four. By (1), \(S/2S\) is the plane quotient
truncated at \(a_0\), with \(x=0\). In particular \(V,d\)
remain independent to first order since \(a_0\ge4\).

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
    if(n%4!=2,error("class number"));
    forperm(3,P,
      my(e=vector(3,i,i==P[3]),g=vector(3,i,i!=P[2]));
      if(rows[J[1]]!=[[0,0,0],vector(3,i,aligned*(i!=P[3]))],next);
      for(j=2,8,if(rows[j]==[e,g],
        if(nfhilbert(K,el(j-1),R.gen[2],R)!=1,error("tame"));
        if(unit&&j<=4,error("half ideal"));
        print([p,n,aligned,1-unit]);return(1))));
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

## When the unramified column is dependent

**Theorem (Four generators from a single Selmer class).**
Suppose \(K\) has negative prime discriminant \(-p\), with 2
split completely, and \(|\operatorname{Cl}(K)|\equiv2\bmod4\).
If **one** class \(\eta\in\operatorname{Sel}_2(K)\) has
\(\varepsilon(\eta),\gamma(\eta)\) independent modulo \(111\), then
\[
             e(A)=1+\dim\operatorname{Sel}_2(K)=4 .
\]
Thus the same test that gives multiplicity two gives both inertia
directions in this family. The unique unramified class character
may be trivial at every prime above two.

**Proof.** The [transverse theorem](#both-inertia-directions-with-a-cyclic-cubic-class-group)
already applies if \(\gamma(a)\) is independent of
\(\varepsilon(\eta)\) modulo \(111\), where \(a\) defines that
unramified character. Otherwise, change the sign of \(\eta\)
and order the places to get
\[
  \begin{array}{c|cc}
     &\varepsilon&\gamma\\ \hline
 -1  &111&000\\
 a   &000&\lambda\lambda0\\
 \eta&001&101
 \end{array}
 \qquad(\lambda=0,1).
\]
In fact the \(\gamma\)-columns have even weight. For
\((z)=\mathfrak b_z^2\) put \(q(z)=\chi_a(\mathfrak b_z)\).
Since taking the half ideal maps onto \(\operatorname{Cl}(K)[2]\)
and \(\chi_a\) detects its nonzero element,
\[
                 q(a)=0\quad\Longrightarrow\quad q(\eta)=1.          \tag{3}
\]
Here we used \(q(-1)=0\) and the displayed basis. This is the
only step requiring the exact class-number valuation.

The tame bit on \(\eta\) is zero. Indeed
\(\operatorname{Tr}_{K/\mathbb Q}(\eta y^2)\) is isotropic
at infinity and unimodular up to local squares at every odd
prime except \(p\). At two the diagonal square classes are
\(5,1,3\), so the binary part \(5,3\) is isotropic. By the
[all-but-one test](sources/voight-quaternion-algebras-author.pdf)
(Voight, Proposition 14.2.1 and §14.3) the form is isotropic at
\(p\). There \(K\) gives a simple factor and
\(\mathbb Q_p(\sqrt{-p})\). The norm of \(\eta\) is a negative
square by its dyadic bits, so the simple factor has class \(-1\).
Removing local squares, write \(b\) for the rational unit
representing \(\eta\) on the ramified factor. The form is
\(\langle-1,2b,-2pb\rangle\), so reduction of a primitive zero
gives \(2b\) square modulo \(p\). Since \(p\equiv7\bmod8\), this
gives the claimed bit.

**What three generators would force.** Suppose \(e(A)=3\).
Use the same normalised tame basis and the same weight-one pair
as in the transverse proof, now with \(F_*=F\). Put
\(H=\rho(\tau)-I,\ J=F-\alpha I,\ d=J_{11}\) in \(A\).
Take a good trace combination \(V\) dual to \(a\), and an entry
\(x\) of \(H\) dual to the remaining representation tangent
\(\theta=-1,\eta,-\eta\), respectively. We may choose this
tangent by subtracting \(a\) and the ordinary mark. The row
formula, with places again matched to \(n_3,n_2,n_1\), gives
in degree one
\[
 H=xB,\qquad J=dI+\lambda V e_{12}+c x e_{21},\qquad
 (B,c)=(I,0),(E,1),(I+E,1),\qquad E=e_{12}.
\]
Indeed \(F-I=\lambda V(I+E)+c x(I+e_{21})\) to this order.
The mark makes \(d\) independent of \(x,V\). The sign
\(u=1+U_p\) has linear part zero for \(B=E\), and \(x\)
otherwise, by the tame bit and the paired sign.

On the pair \(H=0,\ u=q(a)v^2,\ V=v\bmod v^2\), and
\(d=t+\lambda v\bmod(v^2)\). In particular \(V^2,Vd\)
are independent in degree two and \(V^2d\) survives in degree
three. All entries of \(F\) have images in \(k[v]/v^3\)
by trace descent. If \(\lambda=0\) the matrix there is scalar.
Indeed Frobenius fixes all three square roots in the projective
octahedral extension, and the dihedral Frobenius is trivial.
Scalarity transfers from the paired traces by the four-matrix
pairing.

In the associated graded ring, \(H^2=HJ=0,\ \det J=0\) give
\[
        x^2=xd=0,\qquad d^2=\lambda c xV,\qquad
        xV=0\quad\text{if }\lambda=1\text{ and }B\ne E.
\]
For \(B=E\) the two entries of \(HJ\) give \(x^2,xd\)
since \(c=1\). In particular \(\mathfrak m^2=V\mathfrak m\).
Thus \(\dim\operatorname{Ann}V=\dim A/VA=3\). By the
[dyadic multiplicity test](HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407)
this means \(\operatorname{Ann}V=\operatorname{soc}A\).
We use both consequences of the [Fricke quotient](#the-fricke-quotient)
\[
 \dim A=2+2\dim uA,\qquad V\operatorname{Ann}u\subset uA .       \tag{4}
\]
The second uses only good traces, whose radical acts trivially
on the two class copies since the quadratic class number is odd.

**A forced coefficient.** Work modulo \(\mathfrak m^4\).
First suppose \(V^3\) is independent of \(xV^2,dV^2\).
Use **every** binary functional \(L\) on
\(\mathfrak m/\mathfrak m^4\) taking values \(1,0,0\)
on those three monomials. With the notation of the transverse
proof, put
\[
             z(g)=L\big(Z_g+(A_g-1)^2+V^2d_g\big).
\]
The [cubic calculation](HECKE_DEFORMATION_COMPARISON.md#a-minimal-comparison-with-one-unramified-plane-direction)
gives \(\partial z=\chi_a\smile\chi_a\). Indeed in
\(\partial(Z+(A-1)^2)\) only
\(d_g^2c_h+p_gc_h^2+\chi_{-p}(g)c_h^3\) remains. The last
term cancels after applying \(L\) and adding \(V^2d_g\),
since \(\partial d(g,h)=\chi_{-p}(g)c_h\) to first order.
Every mixed cubic in \(x,V\) is killed. The \(V\)-coefficients
of \(d_g+p_g,c_g\) are both \(\chi_a(g)\), and none of these
first variations sees the pure mark.

Exactly as in the two evaluations in the transverse proof,
\(\chi_a+2z\) is unramified at odd primes, kills the local
\(1+4\mathbb Z_2\) by finite flatness and vanishes at real
conjugation. For the last point the \(V^3\)-terms in
\(d_g^2p_g+V^2d_g\) cancel there. Reciprocity on \(a,\eta\)
and (3) give \(q(a)=0,\ z(\tau)=q(\eta)=1\).
Here \(z(\tau)=L(H_{21})\). Indeed the degree-two part of
\(H_{21}\) is a multiple of \(xV\) by projection to the pair,
so multiplying it by \(H_{11}\) gives zero in degree three.
Also \(H_{11}^2\) vanishes modulo \(\mathfrak m^4\) since
\(H_{11}\) has linear part zero or \(x\), and in the latter
case \(u^2=0\) with the same linear part. The \(V^2d_\tau\)
term is killed by \(L\). Varying \(L\) and projecting to the
pair to remove \(dV^2\) now gives
\[
                H_{21}\equiv V^3+\beta xV^2
                         \pmod{\mathfrak m^4}.                     \tag{5}
\]

**If the cube was dependent.** Then \(V^3\) is a multiple
of \(xV^2\) in degree three by the pair. Multiplication by
\(x,d,V\) shows successively that \(xV^3,dV^3,V^4\) vanish
in degree four, so \(\mathfrak m^4=0\). Write \(h_i\) for the
graded dimensions. Now \(h_3<h_2\), because the surviving
\(V^2,Vd\) leave at most \(dV^2\) and a possible \(xV^2\)
in degree three, the latter requiring \(xV\ne0\) in degree
two. If \(B=E\), (4) contradicts
\(\dim uA\le1+h_3\) since \(u\in\mathfrak m^2\).
For \(B\ne E,\lambda=1\) the length is seven, also impossible.

For \(B\ne E,\lambda=0\), we have the exact equality
\[
           V^2(F-I)=H V^2 B^{-1}c(I+e_{21}).
\]
This violates the integral trace test, in the following
slightly stronger form. If \(V^2(F-I)=HR\), lift the equation
to the torsion-free order with \(P=\rho(\tau)+I\) in place
of \(H\), allowing an error \(2Q\). Multiply on the left by
\(P\), use \(P^2=2P,\ PF=\alpha P,\ \operatorname{Tr}P=2\),
take traces and divide by two. Reduction gives
\(V^2t=\operatorname{Tr}(H(R+Q))\), impossible on the pair.

It remains to exclude (5). In particular \(q(a)=0\), so
\(u\) is zero on the pair.

**The nilpotent first variation \(B=E\).**
In degree two \(H_{11}=H_{22}\) is a multiple of \(xV\)
by the pair. A lower shear \(I+\alpha_0 V e_{21}\) removes
it, changing (5) only by a multiple of \(xV^2\). Now
\(\det H=0\) gives \(xV^3=0\) in degree four. In
\((HJ)_{21}=0\) the contribution \(H_{22}J_{21}\) vanishes
in that degree since \(J_{21}\) starts with \(x\) and \(x\)
kills degree three there. Hence \(dV^3=0\) in degree four.
It follows that \(\mathfrak m^4\) is spanned by pure powers
of \(V\) starting at four.

If \(\mathfrak m^4=0\), then \(\dim uA\le2\) since
\(u\bmod\mathfrak m^3\) is a multiple of \(xV\), whereas
the pair and the extra tangent require length at least seven.
Otherwise let \(l\ge5\) be the nilpotence index of \(V\).
Change \(x,d\) by polynomials of order at least two in \(V\)
so that \(xV^3=dV^3=0\) exactly, using the description of
\(\mathfrak m^5\). Both \(xV^2,dV^2\) are now in the socle.
By the pair,
\[
           u=U(V)+xV f(V),\qquad U\in(V^3).
\]
Indeed \(x\) maps to a multiple of \(v^2\), while \(d,Vd,V^2d\)
are independent modulo pure powers there. Since \(x^2 V^2=0\),
we have \(U^2=0\), so \(U\) has order at least
\(\lceil l/2\rceil\). Both \(ux,ud\) lie in \(\mathfrak m^4\)
by the quadrics and are killed by \(V\) since \(xV^2\) is in
the socle. Thus they lie on the last pure power. Counting
\(u,uV\), then \(uV^2=UV^2\) and its multiples and that last
power gives
\[
 \dim uA\le 2+\max(1,\lfloor l/2\rfloor-2).
\]
But \(\dim A\ge l+4\) from \(d,Vd,V^2d,x\) beyond the
pure powers. This contradicts (4).

**Invertible \(B\) and \(\lambda=1\).** Change \(x\) by an
element of \(\mathfrak m^2\) so \(xV=0\) exactly, using
\(\mathfrak m^3=V\mathfrak m^2\). Thus \(x\) is in the socle
and maps to the socle of the pair. Modulo this linear summand
all entries of \(H\) start in degree three, since \(V^2,Vd\)
survive on the pair. In degree four \((HJ)_{21}=0\) now
gives \(V^3d=0\) by (5), since the linear term of \(J_{21}\)
lies in the socle. Then \((HJ)_{22}=0\) gives \(V^4=0\)
since \(J_{12}\) starts with \(V\) and \(d^2=0\) in degree
two. Again \(\mathfrak m^4=0\). As \(u\) has linear part
\(x\) and vanishes on the pair it lies in \(kx+\mathfrak m^3\)
and has rank at most one, contrary to (4).

**Invertible \(B\) and \(\lambda=0\).** Here one must allow
a long chain of \(uV^i\). Take \(x=u\) exactly. Both
\(H_{22},J_{21}\) vanish on the pair, hence are multiples of
\(u\) modulo \(\mathfrak m^3\) by the quadrics. Their product
in degree four is a multiple of \(uV^3\).
Thus (5) and \((HJ)_{21}=0\) put \(dV^3\) in the span of
\(V^4,uV^3\) in degree four. Since
\(\mathfrak m^4=V^3\mathfrak m\), Nakayama gives
\(\mathfrak m^4=(V^4,uV^3)\). We can write
\[
           D=d+Vf_1(V)+uf_2(V),\qquad DV^3=0.
\]
Indeed the graded spanning list from degree four on gives
the required polynomials by successive correction. The
quadrics give a spanning list for \(A\) consisting of pure
powers of \(V\), their multiples by \(u\), and \(D,DV,DV^2\).
In particular \(uD\) has no component along the last three,
by the pair.

Let \(r\) be the nilpotence index of \(V\) in \(A/uA\).
There \(1,\ldots,V^{r-1},D,DV,DV^2\) form a basis, since
the last three remain independent modulo pure powers on
the pair and \(r\ge3\). The kernel of
\(u:A/uA\to uA\) has dimension two and is killed by \(V\)
by (4). It must therefore be precisely
\(\langle V^{r-1},DV^2\rangle\). Hence \(uA\) has basis
\(u,\ldots,uV^{r-2},uD,uDV\).

Now take the **vector space** quotient by \(uk[V]\). The
images of \(uD,uDV\) are independent, with \(uDV^2=0\).
The spanning list for \(A\) shows that the image of \(k[V]\)
is \(k[V]/V^{r+2}\), since the three terms involving \(D\)
are independent modulo \(k[V]+uk[V]\) and
\(\dim A=2r+4\). Thus
\[
             uD\equiv V^r w(V)\pmod{uk[V]},\qquad w(0)=1.
\]
We have used stability under \(V\) only. We do not set \(u\)
equal to zero in the ring.

Write
\[
      H=H_0+uH_1,\qquad J=DI+J_0+uJ_1
\]
with polynomial matrices in \(V\). These decompositions
exist by projection to the pair, where \(H\) vanishes and
\(J-dI=F-F_{11}I\) vanishes. We have \(H_1(0)=B\),
\(V^3\mid H_0\) and its lower left entry starts with \(V^3\)
by (5). Indeed terms of degree at least four reduce using
only \(V^i,uV^{i-1}\) for \(i\ge4\). The constant term
of \(J_0\) is zero and its linear term is scalar. Expand
\(\det H=0,\ HJ=0\) **before** projecting. Since \(H_0D=0\)
and \(u^2=0\), the equations become
\[
       \det H_0=0,\qquad H_0J_0=V^r w H_1
                           \quad\bmod V^{r+2}.                     \tag{6}
\]
Over \(k[[V]]\) the first elementary divisor of \(H_0\)
has order three, so the second has order at least \(r-1\).
If \(V^2\mid J_0\), the second row in Smith coordinates
on the left of (6) vanishes modulo \(V^{r+1}\), impossible
since \(wH_1\) is invertible. Otherwise \(J_0\) starts
with \(VI\). The left side starts in degree four with a
matrix whose lower left entry is one. Equality forces
\(r=4\), but \(B_{21}=0\). This last contradiction proves
the theorem.

**Scope and field checks.** Neither a presentation nor
integral equality is asserted. For class number divisible
by four, (3) fails. Also, if no class has two independent
columns, the \(B=E\) equation need no longer kill \(x^2\).

The following four cases have the indicated class numbers
and cover all pairs \((\lambda,q(a))\).
\[
\begin{array}{r|c|cc}
 p & |\operatorname{Cl}(K)|&\lambda&q(a)\\\hline
 18127&2&1&1\\
 31159&2&1&0\\
 307423&2&0&1\\
 106783&10&0&0
\end{array}
\]
In each example the old transverse test fails. The last two
have completely invisible unramified dyadic column. Run these calls to the same PARI/GP function above.
Its last argument selects the dependent case and specifies
\(\lambda\). This checks the field inputs, including the
tame bit, without computing Hecke operators.

~~~gp
check(18127,y^3-5*y+52,2,0,0,-1,0,1)
check(31159,y^3+19*y+60,2,0,1,1,0,1)
check(307423,y^3-53*y+260,2,0,0,-1,0,0)
check(106783,y^3-y^2-6*y+128,10,0,1,1,0,0)
~~~
