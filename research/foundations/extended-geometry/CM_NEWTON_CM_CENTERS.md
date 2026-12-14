# The exceptional centers on the two quotient families

Use the [quotient quintics](CM_NEWTON_PADE_TERMINATION.md#the-two-quintics-and-their-equations)
with the indicated signs of \(\sigma=\sqrt D\), \(K=K_D\) and
\(U=u(1-4u)(1-Lu)\). Work on the finite \(u\)-line, at centers
\(b\in K\) where \(f_D(x,b)\) is squarefree.

**Theorem (CM centers).** For \(D=17\) none of these Jacobians
is geometrically of CM type. For \(D=13\) precisely one is, at
\[
 b_*=\frac{208-64\sqrt{13}}{1755}.
\]
There the rational primes of good ordinary reduction at every
place above them have density \(1/4\). Up to finite exclusions
they are exactly the primes splitting completely in
\(C=\mathbf Q(\sqrt{-65+10\sqrt{13}})\).

**Corollary (all rational centers).** The
[quantitative rational-prime theorem](CM_NEWTON_QUANTITATIVE_ORDINARY.md)
applies everywhere else on these two smooth loci. Every rational
center smooth for both has simultaneous good ordinary reduction
at every place for all but
\(O_{b,\epsilon}(X/(\log X)^{5/4-\epsilon})\) primes through \(X\).
On the regular loci the Taylor block and prefix conclusions there
hold as well. This identifies the exceptions to density one. It
does not identify the parameters where specialized monodromy is
smaller than generic monodromy.

The proof uses the three cusps. A parameter meeting any cusp
away from a short list of primes gives a totally toric Jacobian
there. Avoiding all three gives an explicit unit equation. We
eliminate the resulting finite list using two incompatible
Frobenius fields per rejected center, then identify the one
remaining curve by its equation.

## The real multiplication action

The geometric input is the identification of the covering
families on the discriminant 13 and 17 Teichmüller curves with
real multiplication and eigenforms \(dX/Y,X\,dX/Y\).
See [Bouw–Möller, §§1, 7–8, Propositions 8.1, 8.3, 8.5 and the paragraph after its proof](https://arxiv.org/pdf/0710.5277v1).
For 13 take (10)–(11). For 17 use specifically the factored
[Bogo–Li, §5.3 (34)](https://arxiv.org/pdf/2601.16944v1)
on the indicated double cover. The
[coordinate change](CM_NEWTON_PADE_TERMINATION.md#the-two-quintics-and-their-equations)
preserves each line of forms separately. Each smooth finite
center lifts over the algebraic closure, with \(1+t\ne0\).

Thus the rational endomorphism corresponding to \(\sqrt D\)
acts on differentials in the quotient basis by a diagonal
matrix with entries \(\sigma,-\sigma\) in some order. This
also holds on special smooth fibers by specialization of
the action. Equivalently, on the complex smooth base one
extends along a small disk by parallel transport of the
integral endomorphism after clearing denominators. The Hodge
condition is closed, and the two differential lines extend.
The differential representation is faithful in characteristic
zero by complex uniformization. Since the matrix is over \(K\)
and geometric endomorphisms are unchanged on extending algebraically
closed fields, this action is defined over \(K\). In particular
\(K\hookrightarrow\operatorname{End}^0_K A_b\).

## Avoiding the cusps

Let \(S\) consist of both real places and all places over
\(2,3,13\) for 13 or \(2,17\) for 17. Here are the constants.
The last column lists generators of the finite primes in the
order used below.

| \(D\) | \(L\) | fundamental unit \(\epsilon\) | prime generators |
|---|---|---|---|
| 13 | \(2-71\sigma/128\) | \((3+\sigma)/2\) | \(2,(1+\sigma)/2,(1-\sigma)/2,\sigma\) |
| 17 | \((1151-217\sigma)/64\) | \(4+\sigma\) | \((3+\sigma)/2,(3-\sigma)/2,\sigma\) |

**Lemma (unit equation).** At a CM center,
\[
 x=\frac{(4-L)b}{4b-1},\qquad y=1-x=\frac{Lb-1}{4b-1}
 \quad\text{are }S\text{-units}.
\]

**Proof.** The checker verifies that \(L,4-L\) are units off
\(S\), the model is integral there, and at \(0,1/4,1/L\) the
quintic has roots of multiplicities \(2,2,1\) integral with all
pairwise differences units. Thus a center reducing to one of
these sections gives a geometrically irreducible special fiber
with two ordinary nodes and rational normalization, by removing
the two square factors. The monic odd-degree model is smooth
at infinity and gives a proper flat double cover of the projective
line. The geometric dual graph has one vertex and two loops.
Resolving a node of thickness \(n\) subdivides its edge (locally
\(uv=\pi^n\) up to a unit), also after ramified base change.
The first Betti number remains two. Hence the Jacobian has
toric rank two after any finite extension by
[SGA 7 I, Exposé IX, (12.3.7) and §12.4](https://grothendiecksga.com/read/sga7/en/9-12.html).
This contradicts potential good reduction for CM by
[Serre–Tate, Theorem 6](https://annals.math.princeton.edu/1968/88-3/p05).
Consequently an integral \(b\) off \(S\) avoids all three sections
at that place. When \(b\) has negative valuation the leading
terms already make both fractions units. \(\square\)

## Exhausting the unit equation

All computations below are over the rationals, quadratic fields,
integer lattices and finite rings. The [checker](verify_cm_newton_cm_centers.py)
uses SageMath 10.9 and imports only the
[existing model data and helpers](verify_cm_newton_pade_termination.py)
from this project. Run `sage -python verify_cm_newton_cm_centers.py`
in this directory with assertions enabled.

**Lemma (finite list).** The equation \(x+y=1\) gives 1305
possible \(x\) for 13 and 303 for 17. Via
\(b=x/(4x+L-4)\), one value in each case gives infinity.
Of the resulting finite candidates the only rational ones
are \(65536/262141\) and \(32/127\), respectively.

**Proof.** The absolute norms of the prime generators are
\(4,3,3,13\) or \(2,2,17\). The prime pairs are distinct by
reduction of \((1+\sigma)/2\), and 2 is inert for 13.
These generators and \(-1,\epsilon\) generate the \(S\)-units.
Indeed each listed \(\epsilon\) has norm \(-1\) and is the
smallest unit greater than one in the positive embedding.
For a smaller unit \((a+c\sigma)/2\) one would have
\(0<|c|\sqrt D<\epsilon+1/\epsilon\), with \(a^2-Dc^2=\pm4\).
This gives no option for 13 and only \(|c|=1\) to test for 17,
which fails.

Start with absolute valuation bound \(B=10^{60}\) for each
finite prime, with valuations normalized at the prime generator.
Indeed [Győry–Yu, Theorem 1 (2)](https://www.impan.pl/shop/publication/transaction/download/product/83173)
applies to coefficients one, field degree two, \(H=2\),
\(s=|S|\le6\), \(P\le17\). The regulator is
\(R_S=(\log\epsilon)\prod_\pi\log|N\pi|<3^5\) by the displayed
basis. Their constant
\(s^{2s+3.5}2^{7s+27}\log(2s)2^{2(s+1)}(\log^*4)^3\)
is below \(10^{50}\). Hence the absolute logarithmic heights
are below \(10^{55}\), and \(|v_\pi(x)|\log|N\pi|\le2h(x)\).
The same applies to all solutions in the orbit
\[
 x,\quad1-x,\quad 1/x,\quad 1/(1-x),\quad 1-1/x,\quad x/(x-1).
\]

For current bounds \(b_\pi\le B\), put \(Q=\prod_\pi |N\pi|^{b_\pi}\).
Each real absolute value of \(x\) is at most \(1+2Q\). Otherwise
the absolute values of both \(x,y\) at the other embedding
are less than \(1/2\) by their norms. Apply this also to \(1/x\).
As \(\log Q<7B\), \(\log\epsilon>1\) and every prime generator
has absolute log magnitude below two, the exponent of \(\epsilon\)
is at most \(25B\) in absolute value.

To certify \(v_\pi(x)<em\), take \(e=v_\pi(p)\), \(q=|N\pi|\)
and \(m\ge2\). The contrary gives \(y\equiv1\bmod p^m\) locally,
so its exponent at \(\pi\) vanishes. For the other generators
\(z\), including \(\epsilon\), form the additive
map with generator values
\[
 \frac{z^{2(q-1)p^{m+1}}-1}{p^m}\pmod {p^m}
 \quad\text{in }\mathcal O_{K,\pi}^{\wedge}/p^m .
\]
The sign is killed. Reduction to the residue field and the
binomial theorem give divisibility by \(p^m\) in the numerator,
including at the odd ramified prime where one \(p\)-th power
takes valuation at least one to at least two. Multiplication
now becomes addition modulo \(p^m\). A \(y\) as above maps to
zero by the binomial theorem. Its remaining exponent vector
is nonzero since \(y=\pm1\) would give \(x=0\) or \(2\).
Use \(w=(1+\sigma)/2\), \(w^2=w+(D-1)/4\), reducing in the
basis \(1,w\) modulo \(p^{2m}\) or at the indicated lifted
simple root of this equation in the split case.

With \(n\) generators the checker stores their values as rows
of a matrix. It computes a basis of the kernel on row vectors
by imposing one coordinate at a time. A checked unimodular
operation puts that column on the first axis, where imposing
the modulus amounts to multiplying the first basis vector by
\(p^m/\gcd(p^m,a)\) for the entry \(a\). A proposed shorter
basis \(R\) is verified by the same congruences and determinant
index. For every bound in the table it checks
\[
  (25^2+n-1) B^2\operatorname{tr}((RR^{\mathsf T})^{-1})<1 .
\]
The reciprocal trace bounds the smallest eigenvalue of the
Gram matrix from below. This excludes every nonzero vector
in the required box, independently of LLL quality. Use inversion
to bound negative valuations. Each row gives \(em-1\) in the
order above, starting at \(10^{60}\) and then taking the previous
row maximum as \(B\).

| Step | 13 | 17 |
|---|---|---|
| 1 | 413, 520, 520, 225 | 618, 618, 203 |
| 2 | 33, 39, 39, 19 | 48, 48, 17 |
| 3 | 28, 29, 29, 17 | 37, 37, 13 |
| 4 | 25, 28, 28, 17 | 36, 36, 13 |

At each prime at least one of \(x,1-x,x/(x-1)\) has valuation
zero. Thus one of these three uses at most two finite primes.
For 13 the generator magnitudes and their reciprocals are at
most their absolute norms, for 17 at most their squared norms.
Consequently \(\epsilon^{|k|}\le3Q^2\) or \(3Q^3\) for the
unit exponent \(k\). The final bounds give \(|k|\le260,130\)
respectively, checked with \(\epsilon>3,8\) respectively.
Enumerate every pair of supports with both signs and these
exponents. To test \(1-x\), clear denominators by an \(S\)-integer
\(H\) supported on the listed primes. Strip their rational primes
from \(|N(H(1-x))|\), accepting exactly remainder one. The
trace recurrence uses \(\epsilon^2=\operatorname{Tr}(\epsilon)
\epsilon+1\) and its norm is \(-1\). Restoring the six orbit
values and removing duplicates gives the claimed counts. \(\square\)

## Comparing Frobenius fields

**Lemma (square classes).** At a good degree-one place used below,
write the Frobenius polynomial as
\[
 P(X)=(X^2-tX+p)(X^2-t'X+p)
 =X^4-aX^3+cX^2-paX+p^2 ,
\]
where \(t\in K\), \(t'\) is its conjugate and \(p\nmid c\).
For a CM center the class of \(t^2-4p\) in
\(K^\times/K^{\times2}\), up to conjugation, is the same at
every such place.

**Proof.** There is a commutative étale algebra \(R\) of dimension
four in the geometric endomorphism algebra that contains the
given \(K\). To see the containment, first take any CM algebra
of dimension four. On a rational Tate space over an algebraic
closure of the coefficient field it acts diagonally with four
distinct characters by faithfulness and dimension. Over a finite
extension defining all endomorphisms the Galois action is therefore
diagonal. Simultaneously diagonalize this action and the given
\(K\), which commutes with it. Faltings's commutant theorem
([Milne, IV §§1–2 and §8](https://www.jmilne.org/math/CourseNotes/AV.pdf))
shows that the centralizer of \(K\) in the geometric endomorphisms
after scalar extension contains this diagonal algebra. As in the
[projective factors proof](CM_NEWTON_QUANTITATIVE_ORDINARY.md#the-projective-lie-algebras)
choose a rational element there with four distinct eigenvalues.
Its algebra has dimension four and contains \(K\), since after
scalar extension it is the entire diagonal algebra.

Reduce at the place. Specialization on endomorphisms is faithful
by good reduction and the prime-to-\(p\) Tate module. Some power
\(\pi^n\) of the Frobenius endomorphism commutes with \(R\),
since the specialized endomorphisms are defined over a finite
extension. Its centralizer condition puts \(\pi^n\) in \(R\)
itself. Indeed the centralizer of \(R\) on the Tate space has
dimension four by the same diagonal argument, so the centralizer
in the rational endomorphism algebra of the reduction equals \(R\).

Ordinarity follows from \(p\nmid c\) by the Newton polygon.
No root \(\alpha\) of \(P\) has any positive power real, since
that would give \(\alpha^{2n}=p^n\) and a slope \(1/2\).
Consequently \(R\) cannot be \(K\times K\) and is a quadratic
field extension of \(K\). In a complex embedding its image
contains some \(\alpha^n\), and
\[
  K(\alpha^n)=K(\alpha)=K(\sqrt{t^2-4p})
\]
with \(t\) or \(t'\) as appropriate. This proves the claimed
invariance. \(\square\)

For each split prime use both embeddings where the displayed
coordinates of \(b\) are integral and the quintic stays squarefree.
It suffices to skip a prime altogether if it divides the common
denominator. For the monic quintic, negative quadratic character
sums over \(\mathbf F_p,\mathbf F_{p^2}\) give \(a,a^2-2c\)
by the curve count including infinity
([Milne, III Theorem 11.1](https://www.jmilne.org/math/CourseNotes/AV.pdf)).
The checker evaluates the second character by the norm and pairs
conjugate inputs. It also checks each resulting polynomial against
PARI’s `hyperellcharpoly` in the same execution. When \(p\nmid c\) it verifies that
\((a^2-4(c-2p))/D\) is a rational square and constructs \(t\)
by the quadratic formula. Keep the first square class and discard
a center as soon as both comparisons fail. The entries are the
remaining counts after each prime.

| \(D\) | Start | First | Second | Third | Fourth |
|---|---:|---:|---:|---:|---:|
| 13 | 1304 | 458 at 17 | 76 at 23 | 7 at 29 | 1 at 43 |
| 17 | 302 | 117 at 13 | 26 at 19 | 2 at 43 | 0 at 47 |

This already proves the non-CM assertions and the rational-center
corollary independently of any positive CM identification.

## The remaining curve

**Proof of the theorem.** The checker verifies that the surviving
\(b_*\) is smooth and, with \(T=10x+2\),
\[
 3600000 f_{13}(x,b_*)=36T^5-1040T^3+1560T^2+1560T+1183 .
\]
In particular the given curve descends to \(\mathbf Q\).
Reciprocating \(T\) and scaling the ordinate over
\(\overline{\mathbf Q}\) gives the first curve for
\(\sqrt{-65+10\sqrt{13}}\) in
[van Wamelen, Table 1, p. 318](https://doi.org/10.1090/S0025-5718-99-01020-0).
For the endomorphism assertion use
[Bisson–Streng, Theorem 16, §§6.1.2–6.1.4 and Table 1, row (13,65,325)](https://arxiv.org/pdf/1302.3756v6),
which uses van Wamelen's subsequent proofs for the tabulated curves.
The rational geometric endomorphism algebra is \(C\).
Indeed the row describes \(X^4+65X^2+325\), with a root
\(\sqrt{(-65+15\sqrt{13})/2}\). The latter radicand
is \((-65+10\sqrt{13})((\sqrt{13}-1)/6)^2\).

Write \(\delta=-65+10\sqrt{13}\). Its norm is
\(2925=15^2\cdot13\), so conjugation on \(K\) lifts by sending
\(\sqrt\delta\) to \(15\sqrt{13}/\sqrt\delta\). This lift squares
to complex conjugation. Thus \(C/\mathbf Q\) is cyclic quartic.

For the rational model the Galois action on \(C\) is restriction
to \(C\). Indeed the two embeddings occurring on holomorphic
forms select one from each conjugate pair, by the rank-one Betti
module over \(C\) and Hodge decomposition. This pair has trivial
stabilizer under the cyclic group of order four. Applying a Galois
element to the characteristic polynomials on differentials gives
the same pair as precomposing with its action on endomorphisms.
Since the group is abelian and the stabilizer trivial, the two
actions agree.

At an unramified good rational prime splitting completely in \(C\),
Frobenius commutes with the specialized \(C\), so belongs to \(C\)
by the same centralizer argument. Its valuations are integral
since \(p\) splits completely. The slopes over \(\mathbf F_p\)
are therefore zero and one with equal multiplicity. Otherwise
some power of Frobenius acts on \(C\) by complex conjugation.
On the four Tate eigenlines it exchanges each line with its
symplectic partner (Rosati on the CM field is complex conjugation).
Its square on each pair is scalar, the negative of its similitude,
by the determinant of an antidiagonal matrix. All slopes are then
\(1/2\). These alternatives persist under residue field extension.
Chebotarev gives ordinary density \(1/4\), relatively \(1/2\)
among split primes of \(K\) and zero among inert primes. \(\square\)

The calculation concerns this affine coordinate and these two
choices of models. Conjugating a model conjugates its answer.
The finite checks certify the enumerations and polynomial identities
given the mathematical inputs. No independent replay or priority
claim is made.
