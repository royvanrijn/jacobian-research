# Length at squarefree levels and cotangent directions at prime level

See the [paper, §5 and Corollary E.2](../../unpublished/hecke-blocks/hecke-blocks.pdf)
and [complete proofs](../../unpublished/hecke-blocks/main.tex).
The two results have different level hypotheses. Throughout, \(A\)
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
of \(C\). Thus the hypothesis of Theorem 2.8 fails. These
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
In the negative squarefree cubic setting, let \(u=1+W_N\)
in the mod 2 block. Over a splitting field the good odd traces
on \(\ker u/uA\) act on two regular copies of the dihedral
class algebra \(k[P]\), without a restriction on the cubic
class number. Consequently
\[
                 \dim A=2|P|+2\dim uA .
\]

[Section 2.6](../../unpublished/hecke-blocks/main.tex) counts
the fixed points by comparing the two possible lattices per
complex ideal class with the double special-fibre fixed points.
The ordinary fixed set is a class group torsor. Logarithmic
differentials at that set are free over the involution by
Hurwitz and Riemann–Roch. Compare [Köck, Corollary 4.8](sources/koeck-weak-ramification.pdf).
The connecting map sends a sum-zero residue vector to the norm
of a logarithmic lift modulo norms of regular differentials.
A good Hecke correspondence can introduce poles outside this
set. The proof removes them in pairs by pulling back a differential
from the quotient, balancing the residues at a branch point.
Only stable subgroups remain, giving the class translations.
Localising selects the two inverse cubic characters. More generally
Theorem 2.7 applies to a nontrivial odd-order class character
\(\psi\) of the imaginary quadratic field, trivial above 2, at
negative odd squarefree discriminant. On the regular class module
the split-prime trace functions select exactly \(\psi,\psi^{-1}\).
The dimensions are over the trace field of one system. The proof
uses Lemma 2.6 independently of the trace hypothesis in Theorem 2.8.

## A prime-level normal form

**Theorem (One sign at prime level).**
Suppose \(N\) is prime and the cubic class number is odd.
Write \(C\) for the good odd trace image, \(u=1+U_N\),
\(r=\dim C/uC\). Choose \(x\) completing \(u\) in the trace
cotangent space. Then
\[
 C=\mathbb F_2[u,x]/(u^2,ux^{r-1},x^r-u f(x)),\qquad
 A=C\oplus\mathbb F_2 z,\qquad z\mathfrak m_A=0 ,
\]
where \(f\) has zero constant term and degree less than \(r-1\)
if nonzero. The full length is \(2r\) and type is three.

The two inertia entries generate the trace radical by Theorem 5.1.
The ordered identity makes it stable under \(T_2\), so scalar
descent applies. This is the prime specialisation of the
[odd-class-number conductor argument](HECKE_SLICE_PROFILES.md#the-kernel-of-the-dihedral-quotient).
Both \(uC\) and \(C/uC\) are cyclic over \(\mathbb F_2[x]\).
Their socle bound and the lower type bound force a socle lift of
\(T_2-1\) modulo \(C\). Hence \(uA=uC\) and the Fricke quotient
gives \(\dim uC=r-1\). See [§5.2](../../unpublished/hecke-blocks/main.tex).
The auxiliary sign of Proposition 7.7 specialises back to the
original sign and supplies no further power relation.

The [arithmetic depth test](HECKE_PRIME_DEPTH.md) in §5.2 gives
\(r=2\) for 135 and \(r=3\) for 557. For 117 it gives \(r\ge4\),
with equality if the relative norm certificate has even valuation
and nonzero Frobenius bit. In all three determined cases \(f=0\).
The key is to show that adjusted Frobenius remains nonscalar on
the integral minus-sign image after reduction. Twisting away the
level eigenvalue then separates pure powers from the possible
correction. The degree-two and degree-three cochains are slopes
of the restricted representation.

At 2351, 5791 and 59471 the exponents are 3, 4 and 4 for
\(x=T_3-\bar T_3\). The [two known controls](HECKE_DYADIC_CLASS.md#trivial-dyadic-group-at-5791-and-2351)
and the [new symbol test](hecke-slice-profiles/replay/check_59471_symbols.py)
check the presentations separately. Higher depths and general
vanishing of \(f\) remain open.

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
finite prime and split at the real place. Proposition 5.3 gives
the direct sum and the dyadic norm argument. Full realisation
of the cubic class characters is open in this generality.

At \(13823=23\cdot601\) the stored block gives \(e(D_1)=2\),
attaining the bound with \(d=h=1\).
[Proposition 5.3](../../unpublished/hecke-blocks/main.tex) gives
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
