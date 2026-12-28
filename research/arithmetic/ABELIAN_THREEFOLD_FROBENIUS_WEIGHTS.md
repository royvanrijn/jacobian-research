# Frobenius weights for the threefold tensor obstruction

The proposed order bound of twelve at 2 has exceptions. In good reduction precisely four
rational spectra can escape it. All four occur over \(\mathbb F_2\).
They have an elliptic pair of trace zero and a quartic factor with
opposite traces. This forces the trace on the two-dimensional tensor
factor to vanish. Consequently the trace of the threefold no longer
determines the trace on the orthogonal factor. The escaping orders grow
without bound as the residual prime grows.

For one possible additive prime over \(\mathbb Q\), the totally real
discriminant test under ERH first leaves \((q,n)=(359,12)\). At that
pair, every surviving spectrum at **each** of 2, 3 and 5 must be even.
The exact lists below are smaller. They still admit simultaneous local
data. Under ERH, non-even spectra at 2, 3 and 5 give uniformity for
one additive prime below 503, and non-even spectra through 23 give it
below 599. The weighted test also applies to several fixed primes.

For Jacobians of genus-three curves acquiring smooth reduction at the
additive prime, a rational point of order three gives uniformity for
\(q<257\) without ERH and \(q<1303\) under ERH. The curve excludes
orders five and twelve, and the point cuts the orthogonal inertia
order to at most four. At the two split boundary primes it also
forces residue degree one. See [the three-torsion ranges](#uniformity-with-rational-three-torsion).

For a general threefold the surviving orders 7, 8 and 12 on the
orthogonal factor force superspecial reduction by Frobenius conjugation.
Under ERH this gives uniformity below 479
for Jacobians of curves acquiring smooth reduction, below 647 in
the absence of superspecial potential good reduction, and below 661
with both restrictions. See [the geometric ranges](#uniformity-from-the-special-fibre).

We work in the [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md)
for [Goel, Conjecture 8.1](https://hexagonmath.org/pdf/2612.04096v3#page=19).
The [normalization and fixed-support arguments](ABELIAN_THREEFOLD_TENSOR_TESTS.md)
give \(A[p]=U\otimes W\), with \(\det u=\bar\chi_p\) and
\(\tau\) on \(W\) in \(\mathrm{SO}_3(\mathbb F_p)=\mathrm{PGL}_2(\mathbb F_p)\).
Use arithmetic Frobenius. Throughout, \(p\) ranges over sufficiently
large primes. Each local cutoff can depend on the **fixed** test prime
\(\ell\ne p\), uniformly in \(A\). All uniform image statements assume
\(\operatorname{MT}(A)=\operatorname{GSp}_6\) and retain the global
inputs of the alternative. ERH means the Riemann hypothesis for the
Dedekind zeta functions of the projective fields in use. The repository's
[Dedekind ERH input](../foundations/extended-geometry/CM_NEWTON_MOVING_SQUARECLASS_SIEVES.md#arithmetic-inputs-and-their-scope)
is [Theorem 1.1 at the pinned revision](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf).
Its stated scope covers each such number field. We keep the dependence
explicit throughout. Only the statement and pin were checked here.

## Local classification

At a semistable prime \(\ell\) let \(P_\ell\) be the polynomial of a
Frobenius lift on the **whole** rational Tate module, of degree six
even at bad reduction. Write
\[
 P_\ell(X)=X^3H_\ell(X+\ell/X),\qquad
 D_{\ell,k}(X)=(X^2+\ell)(X^4+(2\ell-k)X^2+\ell^2).
\]
Thus \(D_{\ell,k}\) corresponds to \(H(T)=T(T^2-k)\).
Write \(f_\ell=\operatorname{ord}(\tau(\mathrm{Frob}_\ell))\).
The orthogonal factor is unramified there.

**Theorem (Orders at a semistable rational prime).**

In the tensor case the following alternatives exhaust the spectra.

* In good reduction, the escaping polynomials are \(D_{\ell,k}\)
  for \(0<k<4\ell\), \(\ell\nmid k\). For any fixed \(M\), on
  these polynomials \(f_\ell>M\) for all sufficiently large \(p\).
  The remaining orders are in \(\{1,2,3,4,6,8,12\}\).
* Toric rank one is impossible. In rank two the torus has Frobenius
  trace zero, as does the elliptic quotient of the connected special
  fibre. Here \(k=(\ell+1)^2\) or \(-(\ell-1)^2\), and both choices
  give unbounded orders. The [component test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-exact-toric-test)
  also requires \(p\mid d_1\).
* In rank three \(f_\ell\in\{1,2,3,4,6\}\).

In particular a non-even polynomial gives \(f_\ell\le6\). Here even
means \(P_\ell(-X)=P_\ell(X)\). At good reduction the same bound follows
if \(\ell+1\nmid\#A(\mathbb F_\ell)\), since the count is \(P_\ell(1)\)
by [Milne, II, Theorem 1.1(a)](https://jmilne.org/math/CourseNotes/AV.pdf)
and every even case has the factor \(X^2+\ell\). The complete list
for even good spectra is as follows.

| \(k\) | \(0\) | \(\ell\) | \(2\ell\) | \(3\ell\) | \(4\ell\) | \(\ell\nmid k\) |
|---|---|---|---|---|---|---|
| \(f_\ell\) | 1 or 2 | 12 | 8 | 3 or 6 | 4 | escapes |

Here “escapes” describes a limit, with no infinite order in a finite group.
The options concern eigenvalues. Further descent conditions over
\(\mathbb F_p\) can remove options.

### Passing to actual equalities

The semistable filtration has spectra
\[
                R,\qquad B,\qquad \ell R^{-1}
\]
as multisets. Here \(R\) is the action on the torus character lattice
of rank \(t\), and \(B\) is Frobenius on the abelian part of dimension
\(3-t\). Indeed [Silverberg–Zarhin, Propositions 2.3–2.4](https://arxiv.org/pdf/alg-geom/9706002#page=3)
identify invariants with the special fibre Tate module and their
orthogonal complement with the toric module. The toric module is the
cocharacter lattice with cyclotomic twist, and duality gives the
remaining quotient. \(R\) has finite order since its continuous action
is through a discrete integral group. Thus it is reciprocal. The middle
piece is semisimple with integral polynomial, reciprocal under
\(z\mapsto\ell/z\), with all absolute values \(\sqrt\ell\)
([Waterhouse, Chapter 2, pp. 526–528](https://www.numdam.org/item/ASENS_1969_4_2_4_521_0.pdf)).
The three absolute values separate the pieces, so the full Frobenius
is semisimple and its polynomial is independent of the lift. The
reciprocity and determinant give the displayed integral cubic by
expanding symmetric Laurent polynomials.

For fixed \(\ell\) there are finitely many such integral polynomials by
the root bounds. The squarefree part of each annihilates Frobenius,
hence also its reduction. Outside the prime divisors of their
discriminants the reduction remains semisimple, including for repeated
roots of \(P_\ell\). Each tensor factor is then semisimple by restricting
to the tensor product with an eigenline of the other.

The residual eigenvalues have shape
\[
        \{\alpha,\ell/\alpha\}\{1,y,y^{-1}\}.                    \tag{1}
\]
This holds in characteristic zero with the prescribed reduction.
Indeed lift \(\alpha\) and \(\alpha y\) to roots, define \(y\) by their
ratio, and match the six entries with the six roots in a splitting
field, with multiplicity. There are finitely many labellings. Clear
denominators and exclude prime divisors of the norms of all nonzero
differences for all labellings. Compare the good-place congruences in
[Bisatt–Lombardo, §9.5, (4)](https://arxiv.org/pdf/1508.01293#page=33).
Here we keep the complete labelled pattern, including collisions.
The order of the reduction of \(y\) is exactly \(f_\ell\), by the
faithful orthogonal action. Torsion orders persist for large \(p\).
For a nontorsion \(y\), applying the same norm argument to \(y^j-1\)
for \(1\le j\le M\) proves escape.

### Good reduction

Write \(x=\alpha/\sqrt\ell\), \(s=y+y^{-1}\), and use
\(a,b,c\) for the traces of the reciprocal pairs centred respectively
at \(x,xy,x/y\), so \(a=\sqrt\ell(x+x^{-1})\). All three traces
are real in \([-2\sqrt\ell,2\sqrt\ell]\). Put \(A_1=a+b+c\).
Multiplication gives
\[
 b+c=as,\qquad bc=a^2+\ell(s^2-4),\qquad A_1=a(1+s).             \tag{2}
\]
If \(a=0\) then \(b=-c\), \(k=b^2=\ell(4-s^2)\) is an integer
in \([0,4\ell]\). A root of unity \(y\) makes \(s^2\) integral,
forcing \(\ell\mid k\). The five integral values of \(s^2\) give the
table by \(y^2+y^{-2}=s^2-2\). Conversely either choice of \(s\)
and a solution of \(y+y^{-1}=s\) give the indicated polynomial with
\(x=i\).

Suppose \(a\ne0\). For \(A_1=0\) we get \(s=-1\), hence order 3.
If the polynomial is even then one of \(b,c\) is zero, so
\(a^2=3\ell\) by (2). For \(A_1\ne0\) and rational \(a\), \(s\)
is rational and \(\ell s^2\) integral, so \(s\) is integral by
squarefreeness of \(\ell\). Since \(|s|\le2\), the order belongs to
\(\{1,2,3,4,6\}\).

It remains to show that \(a\) cannot be irrational when \(A_1\ne0\).
Let \(H(T)=T^3-A_1T^2+BT-C\). By (2),
\((B+4\ell-A_1a)a^2=\ell(A_1-a)^2\). Reducing modulo \(H\) gives
\[
 (B+3\ell-A_1^2)a^2+A_1(B+2\ell)a-A_1C-\ell A_1^2=0.
\]
Degree three would force \(B=-2\ell\) and \(A_1^2=\ell\), impossible.
In degree two take \(b\ne a\) conjugate to \(a\), interchanging
\(y\) and \(y^{-1}\) if needed. A conjugate tensor labelling has
centre \(b\), so
\[
                   (xy)^2=x^{\pm1}(x/y)^{\pm1}.
\]
Indeed the other two traces are \(a,c\), and the side roots multiply
to the centre root squared, allowing inversion of all three. The four
possibilities are \(y^3=1,\ x^2=y^{-1},\ x^2=y^{-3},\ x^4=y^{-1}\).
The second gives \(b=a\). In the third and fourth cases
\((xy)^6=x^2\) and \((xy)^2=x^{-6}\), respectively. A Galois element
sends \(x^2\) to \((xy)^{\pm2}\) since it sends \(a\) to \(b\).
Iterating it to its finite order in a normal closure forces \(x\)
to be torsion in those two cases. Thus \(y\) is torsion in every
remaining case.

Now \(s=A_1/a-1\) has degree two. The order of \(y\) has totient
four, hence is \(5,8,10,12\). Put \(r=1/(1+s)\), let \(r'\) be its
conjugate and put \(h=1-r-r'\). Substituting \(a,b,c=A_1(r,r',h)\)
in (2) gives the following reductions.

| Order | Minimal polynomial of \(s\) | \(A_1^2/\ell=(s^2-4)/(r'h-r^2)\) |
|---|---|---|
| 5 | \(s^2+s-1\) | \(1\) |
| 8 | \(s^2-2\) | \((6-s)/17\) |
| 10 | \(s^2-s-1\) | \((17-4s)/41\) |
| 12 | \(s^2-3\) | \((8-2s)/13\) |

The first again requires a prime to be a square, and the others give
irrational values. This proves the good case.

### Positive toric rank

Take absolute values in (1). After interchanging the central roots
and inverting \(y\) as needed, the normalized logarithms to base \(\ell\)
are \(\pm u+jv\), \(j=-1,0,1\), with \(u,v\ge0\), after subtracting
\(1/2\). Only \(-1/2,0,1/2\) can occur. For positive toric rank
either \(u=1/2,v=0\) or \(u=0,v=1/2\).

In the first case \(t=3\) and \(R=z\{1,y,y^{-1}\}\) with \(z\)
the weight-zero central root. A rational finite-order spectrum of
degree three consists of signs, or a sign and a conjugate pair
of order 3, 4 or 6. Every ratio has order \(1,2,3,4\) or 6.
In the second case \(t=2\), the central pair is elliptic, and
\(R=\{\alpha/y,(\ell/\alpha)/y\}\). Its trace is \(a/y\).
A nonzero trace would make \(y\) rational, impossible since
\(|y|=\sqrt\ell\). Thus \(a=0\), and \(R=\{1,-1\}\) or
\(\{i,-i\}\), giving respectively the two stated values of \(k\).
The absolute value of \(y\) proves escape. This completes the proof.

## Local existence and its limit

**Proposition (Simultaneous spectral obstruction).**

All the good escaping polynomials occur for abelian threefolds over
\(\mathbb F_\ell\). For any finite set of test primes one can meet
their escaping spectral conditions simultaneously for arbitrarily
large residual primes, even requiring all projective Frobenii in
\(\mathrm{PSL}_2(\mathbb F_p)\) and \(p\equiv1\bmod24\).

Indeed both factors of \(D_{\ell,k}\) have nonreal Weil roots for
\(0<k<4\ell\), as is seen from the traces \(0,\pm\sqrt{k}\).
Over a prime field each nonreal irreducible Weil factor occurs to
exponent one in its simple isogeny class by the Honda theorem and
multiplicity criterion in Waterhouse, pp. 527–528 (base field exponent
one). This also covers the intermediate multiples of \(\ell\) in the
table. More explicitly, for \(\ell\nmid k\) take an elliptic curve of
trace zero over \(\mathbb F_\ell\) and the restriction of scalars of an
elliptic curve of trace \(k-2\ell\) over \(\mathbb F_{\ell^2}\).
Waterhouse, Theorem 4.1(5),(1), gives the two curves. Frobenius exchanges
the two conjugate factors and its square acts with the indicated trace,
giving the quartic. In particular \(k=1\) can just use three elliptic
curves of traces \(0,1,-1\).

Take a common normal number field containing the labelled roots,
square roots of all chosen \(y\)'s and the 24th roots of unity.
Infinitely many primes split completely by
[Chebotarev, Lenstra, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf).
Then the diagonal factors in (1) exist over the same prime field,
and \(\operatorname{diag}(\sqrt y,1/\sqrt y)\) acts by the required
adjoint spectrum. All these orders escape simultaneously.

For a concrete example take \(k=1\) at each of 2, 3 and 5. The
following entries are squares in \(\mathbb F_{16921}\), and so are
the three values \(-\ell\). Thus both diagonal factors are defined
there. The equation \(\ell(y+y^{-1})^2=4\ell-1\) checks the spectrum.

| \(\ell\) | \(y\bmod16921\) | Projective order |
|---|---|---|
| 2 | 911 | 4230 |
| 3 | 1702 | 8460 |
| 5 | 3522 | 8460 |

When 359 is outside the test set, one can also impose the
tame projective data of order 12 by taking
the class of \(\operatorname{diag}(\zeta_{24},\zeta_{24}^{-1})\) and
a determinant-one antidiagonal Frobenius interchanging the lines.
It inverts inertia, as required by \(359\equiv-1\bmod24\).
On \(U\) take inertia \(\operatorname{diag}(i,-i)\) and Frobenius
with rows \((0,-359),(1,0)\), giving determinant 359 and the same
conjugation relation. The product inertia has cyclotomic orders
\(3,4,6\), each with its two primitive roots.

These are separate local representations. No common global Galois
map or threefold is constructed. In particular no positive uniform
weight at a finite list of auxiliary primes follows from the rational
spectra and these group tests alone.

## Retaining the local weights

**Proposition (Weighted discriminant test).**

Fix a finite set \(S\) of possible additive primes over \(\mathbb Q\).
Along any sequence of exceptional tensor primes \(p\to\infty\), put
\(F=\overline{\mathbb Q}^{\ker\tau}\). After passage to a subsequence
let \(e_r,d_r\) be the constant local ramification index and different
exponent at \(r\), and \(f_r\) the limiting residue degree, allowing
\(\infty\). Put \(D=\prod_{r\in S} r^{d_r/e_r}\). Then
\[
 \log D\ \ge\ C+\sum_r \frac{w(r,f_r)}{e_r},\qquad w(r,\infty)=0,       \tag{3}
\]
with either row of the following table under the indicated hypothesis.

| Hypothesis | \(C\) | \(w(r,f)\) |
|---|---|---|
| Unconditional | \(\log(4\pi)+1+\gamma\) | \(4\log r\sum_{m\ge1}(r^{mf}+1)^{-1}\) |
| ERH | \(\log(8\pi)+\pi/2+\gamma\) | \(2\log r/(r^{f/2}-1)\) |

By [fixed-support parity](ABELIAN_THREEFOLD_TENSOR_TESTS.md#odd-projective-images-at-fixed-ramification)
the fields are eventually totally real, of degrees \(N\ge p(p^2-1)/2\).
The inertia list and the different bound \(d_r/e_r\le1-1/e_r+v_r(e_r)\)
give finitely many local choices at \(S\), and elsewhere \(e_r=1,d_r=0\).
Thus the root discriminant stabilizes on a subsequence. Take a further
diagonal subsequence so each residue degree is eventually constant or
tends to infinity. With \(g_F=N\log D/2\), the real count divided by
\(g_F\) is \(2/\log D\). For each fixed prime power \(r^j\) the
corresponding ratio tends to \(2/(e_r j\log D)\) if \(j=f_r\)
and to zero otherwise, by the Galois decomposition law. This is
asymptotic exactness. Apply [Tsfasman–Vlăduţ, GRH Theorem 3.1](https://arxiv.org/pdf/math/0205129#page=19)
or [unconditional Proposition 3.1](https://arxiv.org/pdf/math/0205129#page=22),
multiplying by \(\log D\). This proves (3). No tower hypothesis or
exchange of a limit and the full prime sum is needed.

At unramified test primes outside \(S\) use the local classification.
At tame \(r\) with inertia order \(n>2\) and \(r\equiv-1\bmod n\),
Frobenius interchanges the eigenlines of projective inertia in degree
two. An antidiagonal element has projective order two and lies outside
the diagonal inertia, so \(f_r=2\). Thus in the ERH row one can charge
such a prime only
\[
              (1-1/n)\log r-\frac{2\log r}{n(r-1)}
\]
on the left after moving its term across. Local bounds on the right
need hold only on the same reduction patterns as the upper bound on
the left. If every possible pattern has a strict contradiction, the
exceptional primes are bounded uniformly by the subsequence argument.

## The boundary at 359

**Corollary (Three auxiliary primes under ERH).**

Suppose \(S=\{359\}\) and \(n=e_{359}=12\). Under ERH, for all
sufficiently large exceptional primes the following table is necessary.
An infinity denotes the escaping option. Put
\(K_\ell=\{1\le k<4\ell:\ell\nmid k\}\) and
\(J_\ell=\{(\ell+1)^2,-(\ell-1)^2\}\).

| \(\ell\) | Limiting \(f_\ell\) | Good \(k\) in \(D_{\ell,k}\) | Rank two \(k\) |
|---|---|---|---|
| 2 | \(\infty\) | \(1,3,5,7\) | \(9,-1\) |
| 3 | \(12,\infty\) | \(\{3\}\cup K_3\) | \(16,-4\) |
| 5 | \(8,12,\infty\) | \(\{10,5\}\cup K_5\) | \(36,-16\) |

Indeed \(359\equiv-1\bmod24\), so the gap
\((11/12)\log359-C=0.02086210\ldots\) is reduced by
\(w(359,2)/12=0.00273897\ldots\). Individually
\[
 w(2,12)=0.02200467\ldots,\qquad
 w(3,8)=0.02746530\ldots,\qquad
 w(5,6)=0.02595867\ldots
\]
already exceed the original gap. In contrast the largest sum remaining
from all four places is
\[
        w(359,2)/12+w(3,12)+w(5,8)<0.010916.
\]
Thus **exactly** \(4\cdot9\cdot18=648\) all-good triples pass this
rational spectral and four-place weight test, or \(6\cdot11\cdot20=1320\)
formal triples including rank two. No component, global compatibility
or simultaneous realization is asserted by these counts. In particular
each surviving \(u(\mathrm{Frob}_\ell)\) has trace zero, even when
the other factor has order 8 or 12. The two-dimensional projection is
projectively an involution at all three primes. Further primes can
matter even when no individual weight suffices. For example, on
\((f_3,f_5)=(12,8)\) the additional cap \(f_7\le6\) eliminates the
case, since \(w(7,6)>0.01137\) and the four-place sum exceeds 0.01091.

### A further test in the prime field

**Proposition (Square classes at 2).**

For the surviving 359 case the necessary prime-field tests force
\(p\equiv\pm1\bmod24\) and, at each of 2, 3 and 5,
\[
           (z^2-2)^2=4-k/\ell\quad\text{for some }z\in\mathbb F_p.     \tag{4}
\]
Among all primes, a set of natural density \(1/256\) satisfies
\(p\equiv1\bmod24\) but fails (4) for **every** one of the six
entries at 2, including both toric possibilities. Consequently under
ERH the 359 case is excluded on a set of primes of density at least
\(193/256\), counting also the congruence exclusion.

Indeed the determinant square-class quotient of \(\tau\) is quadratic
or trivial. A nontrivial one would give a real quadratic field
unramified outside 359, impossible by the quadratic discriminant
formula since \(359\equiv3\bmod4\). Thus the image is in
\(\mathrm{PSL}_2\). A semisimple element lies in a split or nonsplit
torus of order \((p-1)/2\) or \((p+1)/2\) there. Apply this to inertia
of order 12. The trace \(z\) of an individual determinant-one lift
satisfies \(z^2=2+s\) by the adjoint eigenvalues. Now use (2) at
\(a=0\). Conversely for these entries (4) suffices for the adjoint
spectrum by taking a determinant-one companion matrix of trace \(z\).
No global choice of lifts is needed.

For \(p\equiv1\bmod24\), choose \(i,\sqrt2,\sqrt3\) in \(\mathbb F_p\).
For \(k=7,5\) the two values \(2\pm s\) have product \(k/2\) and
\(s^2=1/2,3/2\) respectively. If either 7 or 5 is nonsquare, one
choice works. Otherwise all four good values of \(k\) have both
square roots \(s\) available. For each \(k\) the two signs give the
same square class, and \(k,8-k\) give the same one since
\((2+s+t)^2=2(2+s)(2+t)\) when \(s^2+t^2=4\).
For the two toric values take \(d=\sqrt2,i\sqrt2\) respectively
for \(k=-1,9\). Then \(s=d+d^{-1}\) and \(2+s=(1+d)^2/d\).
As \(i\) is square, both tests ask whether \(\sqrt2\) is square.

Hence simultaneous failure in this progression is exactly complete
splitting in \(K=\mathbb Q(i,\sqrt2,\sqrt3,\sqrt5,\sqrt7)\)
and nonsquareness of all three
\[
           \sqrt2,\qquad 2+1/\sqrt2,\qquad 2+\sqrt3/\sqrt2 .
\]
They are independent modulo squares in \(K\). In
\(B=\mathbb Q(\sqrt2,\sqrt3)\) any product becoming square in \(K\)
has class generated by \(-1,5,7\), by the quadratic subfields of
the multiquadratic extension. Its norm to \(\mathbb Q(\sqrt3)\)
must therefore be square. The three norms are \(-2,7/2,5/2\).
The sign and the odd valuations at 7 and 5 force the empty product.
Their square classes in \(K\) are invariant under conjugacy, by the
same products of the two signs. Adjoining their square roots thus gives
a Galois field of degree \(32\cdot8\) over \(\mathbb Q\) with central
relative group. The element negating all three square roots and fixing
\(K\) has a singleton conjugacy class. Chebotarev gives the asserted
density. The other six reduced classes modulo 24 have density \(3/4\).

For \(p\equiv-1\bmod24\), \(k=-1\) at 2 passes (4) since \(2\) is
square and \(-1/2\) nonsquare. At 3 and 5 the order-12 option always
passes (4) for either progression by the torus orders. Thus the
square-class test on the formal lists has a genuine residual set.

## Larger fixed supports

Call the local condition at \(\ell\) in the next table the **sign
condition** when \(H_\ell\) has all three roots in \(\{a,-a\}\)
for one nonzero integer \(a\) with \(a^2\ne2\ell\). It implies
\(f_\ell\le2\). Indeed (2) gives \(s=2,-2\) or 0. For zero the
opposite sides give \(-a^2=a^2-4\ell\), excluded. The condition
includes three equal nonzero traces subject to the same restriction.

**Theorem (Uniform ranges with local hypotheses).**

For full Mumford–Tate abelian threefolds over \(\mathbb Q\) semistable
outside at most one prime \(q\), each row gives
\(\bar\rho_{A,p}(G_{\mathbb Q})=\mathrm{GSp}_6(\mathbb F_p)\) for
every sufficiently large \(p\), uniformly in the threefold. The
stated auxiliary primes must be semistable. Bounds in the last column
are strict.

| Hypothesis | Local condition | Range |
|---|---|---|
| Unconditional | sign condition at 2, 3, 5 | \(q<479\) |
| ERH | none | \(q<359\) |
| ERH | exclude the 2-row of the 359 table at 2 | \(q<383\) |
| ERH | \(P_\ell\) non-even at 2, 3, 5 | \(q<503\) |
| ERH | \(P_\ell\) non-even at every prime through 23 | \(q<599\) |

Take an unbounded sequence of exceptional primes. The union of allowed
supports is finite in each row. Use the
[one-prime argument](ABELIAN_THREEFOLD_TENSOR_TESTS.md#proof-of-the-one-prime-theorem)
to discard \(q<127\) and trivial inertia. For larger \(q\), write
\(n=e_q\). The [inertia, parity and split tests](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-even-case-and-the-last-two-inertia-orders)
leave
\[
 n\in\{2,3,4,5,6,7,8,12\},\quad q\equiv\pm1\bmod n,
 \quad q\equiv\pm1\bmod 2n\ \text{if }n>2\text{ is even},
\]
with only the minus sign modulo \(n\) for \(n=7,8,12\). The split
test applies eventually since \(q\) belongs to a fixed finite set.

Compare \((1-1/n)\log q\) with (3). For reproducibility the finite
enumeration takes primes \(127\le q\le599\), retains the above
congruences and discards pairs strictly below the threshold.
With only the ERH real term it leaves exactly
\[
 (359,12),(383,12),(431,12),(479,8),(479,12),
 (503,12),(587,7),(599,12).
\]
The 2-row exclusion removes the first. The three non-even tests
raise the ERH threshold to between 293.15 and 293.16 in root
discriminant, leaving just \((503,12),(599,12)\). With the tests
through 23 the threshold lies between 299.02 and 299.04. This alone
falls short of \(503^{11/12}\in(299.52,299.54)\). But the additional
ramified weight \(\log(503)/(6\cdot502)\) raises it above 299.64.
For the unconditional sign row the threshold lies between 281.75
and 281.76, leaving only \((479,12),(503,12),(599,12)\) through
599. This proves all rows.

For **several** additive primes confined to a fixed \(S\) of primes
above 7, one can always use \(D\le(\prod_{r\in S}r)^{11/12}\).
Thus the sign condition at 2, 3, 5 suffices unconditionally for
\(\prod_{r\in S}r\le470\) and under ERH for
\(\prod_{r\in S}r\le12673\), including \(\{19,23,29\}\).
The ERH threshold here exceeds 5777.
With just non-even spectra at 2, 3, 5 the set \(\{17,53\}\)
also works under ERH. The inertia and split tests bound each
order by 6, giving \(D\le901^{5/6}<290\).
No single-prime parity restriction was used for these sets.

There is a quantitative limit even to the non-even criterion. Applying
only the cap 6 at arbitrarily many auxiliary primes can add at most
\[
                 \sum_\ell\frac{2\log\ell}{\ell^3-1}
                      =-2\zeta'(3)/\zeta(3)
\]
to the ERH logarithmic threshold, by absolute convergence of the
Euler product derivative. In particular this contribution is bounded.
To exploit much larger supports one needs smaller orders at enough
primes, tighter ramification bounds, or a further global argument.

## Geometry at the additive prime

Work locally at \(q>7\), \(q\ne p\), in the tensor case. Let \(s\)
generate the tame inertia image modulo the subgroup acting unipotently.
As in the [inertia table](ABELIAN_THREEFOLD_TENSOR_TESTS.md#additive-reduction-and-inertia-orders),
let \(m,n\) be the semisimple orders on \(U,W\), respectively.
The full semistability quotient has order \(h=\operatorname{lcm}(m,n)\).
We use the table on the **rational** Tate module \(V_p A\).
Indeed the prime-to-\(p\) roots of unity of order dividing \(h\) reduce
injectively, so the residual tensor labels determine all multiplicities
in the rational inertia polynomial. No characteristic-zero tensor
decomposition is assumed.

### Smooth curve quotients

**Proposition (Smooth genus-three reduction).**

If \(A_{\mathbb Q_q}\) is the Jacobian of a genus-three curve
acquiring smooth proper reduction, then \(5\nmid h\) and \(n=12\)
is impossible.
If \(n=6\), one necessarily has \(m=4\), \(h=12\), and the inertia
polynomial is \(\Phi_4\Phi_{12}\).

Take a finite Galois extension giving smooth reduction. Write \(X\)
for the smooth geometric special fibre. By
[Dokchitser–Dokchitser–Morgan, Theorem 1.5, (1.2) and Remark 4.9](https://arxiv.org/pdf/1809.10208v2#page=2),
the model carries the semilinear action, and the geometric inertia
action on \(V_p A\) is that on \(V_p J(X)\). Indeed the smooth model
is minimal regular, its dual graph is a point, and inertia acts
trivially on the residue field. Thus the action comes from actual
automorphisms of \(X\).

For a finite subgroup \(H\) of these automorphisms, the invariant
dimension is \(2g(X/H)\). On Jacobians the quotient map \(\pi\)
satisfies \(\pi_*\pi^*=[|H|]\) and
\(\pi^*\pi_*=\sum_{\sigma\in H}\sigma\), by pulling and pushing
divisors with stabilizer multiplicities. Apply this on rational Tate
modules. In particular the finite action is faithful there. Any
nontrivial kernel would give a quotient of genus three and degree
greater than one, impossible by
[Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B)
even with wild ramification. Since inertia acts through a finite
group, its unipotent subgroup now acts trivially. Hence \(s\) acts
on \(X\) with order exactly \(h\), prime to \(q\).

Write \(H_d\) for the subgroup of order \(d\mid h\) and \(f_d\)
for the number of geometric points fixed by it when \(d>1\).
Its invariants count exactly the characters of order dividing \(h/d\),
with multiplicity, since \(H_d=\langle s^{h/d}\rangle\).
The tame formula for \(H_d\) is
\[
 4=d(2g(X/H_d)-2)+\sum_{e\mid d,\, e>1}\varphi(e)f_e.              \tag{5}
\]
Indeed a point contributes once per nonidentity element of its
stabilizer. This is the short-orbit method used in the classification
of large cyclic actions by
[Dionigi–Giulietti–Timpanella, Theorem 1(I) and §2](https://arxiv.org/pdf/2410.13590v1#page=3).
That classification treats \(h\ge 2g+1\) in odd characteristic,
including tame order twelve. We test the specific representation
directly, also for order six.

For \(n=12\) one has \(m=4\), \(h=12\), with polynomial
\(\Phi_3\Phi_4\Phi_6\). The involution \(s^6\) fixes **both** the
order-three and order-six summands. Thus its quotient has genus two
and \(f_2=0\). The order-three subgroup fixes only the order-four
summand, giving quotient genus one and \(f_3=2\). But \(s^3\)
permutes those two points, so its square \(s^6\) fixes both.
This contradiction rules out the representation. Equivalently,
\(H_4\) would act freely with quotient genus one, contradicting (5).

For \(n=6\) the possible \(m\)'s are \(1,2,3,4,6\). For \(m\ne4\)
one has \(h=6\). Reading the six eigenvalue orders from the tensor
labels gives the following table. Exponents denote multiplicities.

| \(m\) | Orders | \(g(X/H_6)\) | \(f_2\) | \(f_3\) | \(f_6\) required by (5) |
|---|---|---|---|---|---|
| 1 | \(1^2,6^4\) | 1 | 4 | 2 | \(-2\) |
| 2 | \(2^2,3^4\) | 0 | 0 | 2 | 6 |
| 3 | \(2^2,3^2,6^2\) | 0 | 4 | 2 | 4 |
| 6 | \(1^2,3^2,6^2\) | 1 | 0 | 2 | 0 |

Only the last row satisfies \(0\le f_6\le\min(f_2,f_3)\).
There the only ramification consists of the two points fixed by
\(H_3\), forming one orbit of length two. This gives just one branch
point on \(X/H_6\). The same obstruction eliminates order five.
Indeed if \(5\mid h\), take the subgroup of order five, even when
the generator has higher order. Write \(g_5=g(X/H_5)\). Then
\[
                    4=5(2g_5-2)+4 f_5 .
\]
Genus zero gives \(4f_5=14\) and genus at least two gives a negative
count. Thus \(g_5=1,\ f_5=1\). Every ramified point is totally
ramified, again giving exactly one geometric branch point.

A cyclic cover of degree \(d\) prime to \(q\) cannot branch at just
one point. Over the algebraically closed constants the function field
extension has the form \(z^d=b\). Diagonalize a generator over the
base field of functions. Its eigencharacters form
a subgroup by multiplication and inversion and must separate the
group, so a primitive eigenvector generates. At a point of the base
the completed local units have \(d\)-th roots by Hensel's lemma.
Ramification occurs exactly when the valuation of \(b\) is nonzero
modulo \(d\). Otherwise \(b\) is locally a \(d\)-th power, while a
nonintegral valuation of \(z\) forces ramification. The valuations
of \(b\) sum to zero, excluding both single-branch cases. Finally,
for \(n=6,\ m=4\) the orders are \(4,4,12,12,12,12\), as claimed.

The smoothness hypothesis matters. Over \(\overline{\mathbb F}_q\)
take the elliptic curves \(E:y^2=x^3+1\) and \(D:y^2=x^3-x\).
On \(E,D,E\) take respectively
\((x,y)\mapsto(\zeta_3 x,y),(-x,iy),(\zeta_3 x,-y)\) with \(\zeta_3\)
primitive. These origin-preserving automorphisms have orders \(3,4,6\)
also on the Tate modules, since a nonzero elliptic endomorphism has
finite kernel. Each has determinant one by the Weil pairing, so the
product has the excluded polynomial. Conversely smoothness alone
does allow the order-eight spectrum. On \(y^2=x^8-1\) the rotation
\(x\mapsto\zeta_8 x\) fixes \(y\). Its quotient is rational, as is
the quotient by its square, while the involution gives the genus-one
curve \(y^2=t^4-1\), \(t=x^2\). The invariant dimensions and
rationality give \(\Phi_4\Phi_8\). These are geometric examples only.

### Frobenius on inverse characters

**Proposition (Superspecial reduction).**

Suppose \(n\in\{7,8,12\}\) and \(q\equiv-1\bmod n\). Then \(A\)
acquires good reduction over \(L=\mathbb Q_q(q^{1/h})\). Every
arithmetic Frobenius lift \(P\) at \(q\) satisfies
\[
               P^2=-q\,\mathrm{id}\quad\text{on }V_p A.          \tag{6}
\]
The good fibre of \(A_L\) over \(\mathbb F_q\) has polynomial
\((X^2+q)^3\) and is superspecial, hence supersingular. The same conclusions
hold if \(m=4,\ n=6\) and \(q\equiv-1\bmod12\).

Here are the full data, including the possible doubling of order seven.

| \(n\) | \(m\) | \(h\) | Inertia polynomial |
|---|---|---|---|
| 7 | 7 or 14 | \(m\) | \(\Phi_m\) |
| 8 | 4 | 8 | \(\Phi_4\Phi_8\) |
| 12 | 4 | 12 | \(\Phi_3\Phi_4\Phi_6\) |
| 6 | 4 | 12 | \(\Phi_4\Phi_{12}\) |

In each row the eigencharacters are distinct and none is self-inverse.
By the [toric square in the inertia polynomial](ABELIAN_THREEFOLD_TENSOR_TESTS.md#additive-reduction-and-inertia-orders),
the potential toric rank is zero. Over a field of semistability the
fibre is therefore good. The semistability subgroup acts trivially
on \(V_p A\) by the inertia filtration, whose only nonzero piece
is the abelian part. By Eisenstein, \(L\) is totally and tamely
ramified of degree \(h\). Its inertia has index \(h\) in the original
inertia and contains wild inertia, hence equals that subgroup by
procyclicity of tame inertia. Good reduction over \(L\)
follows from [Serre–Tate, Theorem 1](sources/serre-tate-good-reduction-1968.pdf).
This does not require \(L/\mathbb Q_q\) to be Galois.

In every row \(q\equiv-1\bmod h\), including \(h=14\) since \(q\)
is odd. Thus \(PsP^{-1}=s^q=s^{-1}\) on \(V_p A\). Over
\(\overline{\mathbb Q}_p\) each eigenline pairs perfectly with its
inverse line and is orthogonal to the others, by the alternating
pairing of a polarization over \(\mathbb Q_q\). The multiplier on
inertia is one and that of \(P\) is \(q\). If \(v,w\) span an
inverse pair, write \(Pv=aw,\ Pw=bv\). Then
\[
       q\langle v,w\rangle=\langle aw,bv\rangle
                       =-ab\langle v,w\rangle.
\]
Thus \(ab=-q\), giving (6) and polynomial \(X^2+q\) on each pair.
The sign uses the alternating form. This calculation takes place in
characteristic zero.

Choose \(P\) in \(G_L\), possible since the residue degree is one.
By equivariant specialization of prime-to-\(q\) torsion
(Serre–Tate, §1, Lemma 2, p. 495), it acts as the \(q\)-power
Frobenius of the good fibre. This identifies the polynomial over
\(\mathbb F_q\) without descending the inertia automorphisms to
that field. Each root has valuation \(1/2\) for \(v_q(q)=1\),
so all six Newton slopes are \(1/2\). More strongly,
[Yu, Lemma 2.2 and its proof](https://arxiv.org/pdf/1004.0120v2#page=4)
applies over this **prime** field. Frobenius squares to multiplication
by \(-q\), so Frobenius and Verschiebung have the same image on the
Dieudonné module and the \(a\)-number is three. The geometric fibre
is isomorphic, as an unpolarized variety, to a product of supersingular
elliptic curves. Any other field of good reduction gives the same
geometric fibre, by base change to a common extension and uniqueness
of the good model.

### Three-torsion and inertia

**Proposition (A fixed vector at three).**

Suppose \(q>7,\ q\ne p\), and \(A_{\mathbb Q_q}\) is the Jacobian of
a genus-three curve acquiring smooth reduction. If \(A[3]^{I_q}\ne0\),
then \(n\le4\). Moreover \(n=4\) forces \(m=1,\ h=4\) and inertia
polynomial \((X-1)^2\Phi_4^2\).

Write \(R_s(T)=\det(T-s\mid V_p A)\). This same integral polynomial
governs \(T_3 A\). Indeed the [smooth model action](#smooth-curve-quotients)
identifies both actions with that of the same endomorphism of \(J(X)\),
where \(X\) is the geometric fibre. Apply
[Milne, I, Theorem 10.9 and Proposition 10.20](https://jmilne.org/math/CourseNotes/AV.pdf).
Since \(T_3 A/3T_3 A=A[3]\), the necessary condition is
\[
                        R_s(1)\equiv0\pmod3.                    \tag{7}
\]
This uses neither a tensor decomposition at three nor semisimplicity
modulo three.

The curve quotients already exclude \(n=5,12\) and leave just
\(m=4\) for \(n=6\). The other high orders fail (7).

| \(n\) | \(m\) | \(R_s\) | \(R_s(1)\) | Modulo 3 |
|---|---|---|---|---|
| 7 | 7 | \(\Phi_7\) | 7 | 1 |
| 7 | 14 | \(\Phi_{14}\) | 1 | 1 |
| 8 | 4 | \(\Phi_4\Phi_8\) | 4 | 1 |
| 6 | 4 | \(\Phi_4\Phi_{12}\) | 2 | 2 |

For \(n=4\) the [tensor labels](ABELIAN_THREEFOLD_TENSOR_TESTS.md#additive-reduction-and-inertia-orders)
give the following five rows.

| \(m\) | \(R_s\) | \(R_s(1)\) |
|---|---|---|
| 1 | \((X-1)^2\Phi_4^2\) | 0 |
| 2 | \((X+1)^2\Phi_4^2\) | 16 |
| 3 | \(\Phi_3\Phi_{12}\) | 3 |
| 4 | \((X-1)^2(X+1)^2\Phi_4\) | 0 |
| 6 | \(\Phi_6\Phi_{12}\) | 1 |

In the \(m=3\) row, \(h=12\). The quotients by \(H_2,H_3,H_4\)
have genera \(1,0,1\), respectively. Formula (5) gives \(f_2=4\),
\(f_3=5\) and \(f_4=0\). The order-four subgroup acts on the five
points fixed by \(H_3\). Its orbits have lengths 1, 2 or 4, so it
must fix a point. For \(m=4\) the involution has quotient genus two,
hence acts freely, whereas the full order-four quotient has genus one
and requires ramification. This leaves only the first row.

The bound concerns the order on \(W\), which is the ramification
index in the projective field. For example, \(m=9,n=3\) has \(h=9\)
and polynomial \(\Phi_9\) with value 3 at 1. The fixed-vector test
does not bound \(h\) by four.

**Corollary (Inertia at the residual prime).**

The same bound \(n\le4\) holds at \(q=p\) for sufficiently large
\(p\) under the same smoothness and fixed-vector hypotheses.
Use [tame descent](ABELIAN_THREEFOLD_TENSOR_TESTS.md#recovering-the-same-orders-at-the-residual-prime)
over \(\mathbb Q_p\) with \(p>31\). It factors the rational inertia
spectrum on an **auxiliary** Tate module with the actual order \(n\)
on \(W\). Take that module to be \(V_3 A\). The smooth quotient proof
and (7) now apply verbatim to this spectrum, with \(m\) the auxiliary
descent order. No identification of the generic \(p\)-torsion spectrum
with the auxiliary one is needed. The fixed-support ranges below use
only \(q\ne p\).

### Split Frobenius at order four

**Lemma (Residue degree one).**

Under the proposition's hypotheses, assume \(n=4,\ q\equiv1\bmod4\)
and \(A(\mathbb Q_q)[3]\ne0\). If \(q\equiv1\bmod3\) and
\(p>64q^4\), the residue degree of the field cut out by \(\tau\)
at \(q\) is one.

Here \(h=4\). As in the
[split tame calculation](ABELIAN_THREEFOLD_TENSOR_TESTS.md#frobenius-when-the-tame-action-splits),
\(L=\mathbb Q_q(q^{1/4})\) is cyclic totally ramified with inertia
kernel of index four. The finite inertia action becomes trivial there,
so \(A_L\) has good reduction by Serre–Tate, Theorem 1. Take a Frobenius
lift \(P\) fixing \(L\). On the good fibre over \(\mathbb F_q\) this
gives the Frobenius endomorphism, commuting with the descent
automorphism \(s\) since \(q\equiv1\bmod4\). These actions identify
with the original ones on both Tate modules by equivariant
specialization.

Choose \(i^2=-1\). The \(s\)-eigenspaces \(V_1,V_i,V_{-i}\) each have
dimension two. Write \(a\) for the trace of \(P\) on \(V_1\) and
\(t,b\) for its trace and determinant on \(V_i\). Then
\[
 a\in\mathbb Z,\qquad t,b\in\mathbb Z[i],\qquad
 |a|,|t|\le2\sqrt q,\quad |b|=q.
\]
Indeed the trace of \(P^k\) on \(V_\lambda\) for \(k=1,2\) is
\(\frac14\sum_{j=0}^3\lambda^{-j}\operatorname{tr}(P^ks^j)\).
The endomorphism polynomials are integral and independent of the
auxiliary prime. This gives the asserted fields for the traces and
also for \(b\) since \(2b=t^2-\operatorname{tr}(P^2\mid V_i)\).
Integrality and the bounds follow from the Frobenius roots
(Milne, I.10.9, I.10.20 and II.1.1). On \(V_1\) the determinant is
\(q\) by the nondegenerate restriction of the alternating pairing.
The averaging projector is integral at three, so the local point gives
a Frobenius-fixed vector on the reduction of \(V_1\)'s Tate lattice.
Hence \(a\equiv 1+q\pmod3\), in particular \(a\ne0\).

On reduction at a prime above \(p\), inertia is trivial on \(U\)
since \(m=1\) and \(h=4\). The three projectors are integral there.
The commuting element \(\tau(P)\) acts by \(1,z,z^{-1}\) on the
\(1,i,-i\) lines of \(\tau(s)\), by orthogonality and determinant one.
Thus \(P\) acts by \(u(P)\) and \(z u(P)\) on the first two reduced
spaces. It follows that
\[
                 t\equiv za,\qquad b\equiv qz^2,\qquad
                 qt^2-a^2b\equiv0\pmod{\mathfrak p}.
\]
Since \(|qt^2-a^2b|\le8q^2\), the Gaussian integer in the last
congruence has absolute norm at most \(64q^4<p\). Thus it is zero.
Now \(r=t/a\in\mathbb Q(i)\) has
\(qr^2=b\in\mathbb Z[i]\). Since the odd prime \(q\) is unramified
in \(\mathbb Q(i)\), a denominator at any Gaussian prime would give
negative valuation even after multiplication by \(q\). Therefore
\(r\in\mathbb Z[i]\), and \(|r|=1\) gives \(r\in\{1,-1,i,-i\}\).
As \(0<|a|<p\), reduction yields \(z^4=1\). Consequently \(\tau(P)\)
is a power of \(\tau(s)\), proving the claim about the residue degree.
The use of a local **rational** point here is stronger than (7).

### Uniformity from the special fibre

**Theorem (Geometric ranges at one additive prime).**

Let \(A/\mathbb Q\) be an abelian threefold with
\(\operatorname{MT}(A)=\operatorname{GSp}_6\), semistable outside
at most one prime \(q\). In each row below there is an absolute
\(B\) such that the image on \(A[p]\) equals
\(\operatorname{GSp}_6(\mathbb F_p)\) for every \(p>B\).
Impose the indicated condition only if there is an additive prime.
The bounds on \(q\) are strict. No auxiliary good primes are required.

| Condition at \(q\) | Without ERH | With Dedekind ERH |
|---|---|---|
| Jacobian over \(\mathbb Q_q\) of a curve acquiring smooth reduction | \(q<127\) | \(q<479\) |
| No superspecial potential good reduction | \(q<157\) | \(q<647\) |
| Both conditions | \(q<157\) | \(q<661\) |

The second condition includes nonsupersingular potential good
reduction, supersingular but nonsuperspecial potential good reduction,
and positive potential toric rank. In the first row the smoothness
condition refers to the **curve**. Potential good reduction of its
Jacobian alone does not ensure this.

Use the same global inputs and subsequence argument as in
[Larger fixed supports](#larger-fixed-supports). Everywhere semistable
reduction and \(q<127\) are covered already. In an unbounded sequence
of exceptions we can fix \(q,n\) with \(127\le q\le661\), hence
eventually \(p\ne q\). Use only the real term in (3) and the displayed
congruence, parity and split tests there. Under ERH the list through
599 gains exactly
\[
  (601,7),(607,8),(643,7),(647,6),(647,12),(659,6),(661,6)
\]
through 661. In particular order six requires \(q\ge631\), since
\(\exp(6C/5)\in(630.56,630.57)\). The primes 631, 641 and 643 all
fail \(q\equiv\pm1\bmod12\). At 647 for order six the logarithmic excess
\((5/6)\log q-C-w(q,2)/6\) is still greater than \(0.01809\).
Without ERH the list through 157 is exactly
\((127,8),(139,7),(157,6)\).

The smooth case deletes every order twelve, leaving \((479,8)\)
as the first ERH pair. Orders seven, eight and twelve all have
inverse Frobenius action after the split test, so (6) deletes them
under the second condition. With both conditions, the order-six
possibilities at 647 and 659 have \(m=4\) and \(q\equiv-1\bmod12\),
and (6) deletes them too. At 661 the sign is positive and the
[split lemma](ABELIAN_THREEFOLD_TENSOR_TESTS.md#frobenius-when-the-tame-action-splits)
does not treat \(n=6\).
This proves the ranges. The first pairs left by these tests are
numerical boundaries, with no assertion of global realization or
optimality. In particular at 359 all 648 good and 1320 total formal
triples are excluded under **either** geometric restriction at the
additive place, regardless of the spectra at 2, 3 and 5.

### Uniformity with rational three-torsion

**Theorem (Three-torsion ranges).**

Let \(A/\mathbb Q\) be an abelian threefold with
\(\operatorname{MT}(A)=\operatorname{GSp}_6\), semistable outside
at most one prime \(q\). If there is an additive prime, assume that
\(A_{\mathbb Q_q}\) is the Jacobian of a genus-three curve acquiring
smooth proper reduction and \(A(\mathbb Q_q)[3]\ne0\).
With the global inputs of the threefold alternative there is an
absolute \(B\) such that for every \(p>B\),
\[
             \bar\rho_{A,p}(G_{\mathbb Q})=\operatorname{GSp}_6(\mathbb F_p)
\]
in each of the following ranges.

| Hypothesis | From the real term and parity | Including the weight at \(q\) |
|---|---|---|
| Without ERH | \(q<241\) | **\(q<257\)** |
| With Dedekind ERH | \(q<1297\) | **\(q<1303\)** |

In particular a rational point of order three on a global Jacobian
suffices for the torsion hypothesis. No condition on superspeciality
or on auxiliary primes is needed. The cutoff on \(p\) is ineffective.

Indeed, in an unbounded sequence of exceptional primes we may discard
the everywhere semistable case and \(q<127\) as before. Pass to fixed
\(q,n\) in the indicated finite ranges, so eventually \(p>64q^4\).
The projective field is totally real by fixed-support parity,
ramified only at \(q\) and tame there. Trivial inertia is impossible
by Minkowski. The fixed-vector proposition gives \(n\le4\), so (3)
requires
\[
             C\le (1-1/n)\log q\le\tfrac34\log q.
\]
The two values of \(\exp(4C/3)\) lie in \((239.28,239.29)\) and
\((1290.66,1290.67)\), respectively. Even at 257 and 1303 in the
respective rows, \((2/3)\log q<C\), so only \(n=4\) matters.
The [one-prime parity test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#a-parity-test-at-one-tame-prime)
requires \(q\equiv\pm1\bmod8\). Of the primes \(241,251,257\) and
\(1291,1297,1301,1303\) this leaves \(241,257\) and \(1297,1303\).

Both 241 and 1297 are \(1\bmod12\). The lemma gives \(f_q=1\),
so we must add \(w(q,1)/4\) to \(C\) in (3). The following strict
intervals give the contradictions.

| \(q\) | \(\tfrac34\log q-C\) | \(w(q,1)/4\) |
|---|---|---|
| 241 without ERH | \((0.00535,0.00536)\) | \((0.02275,0.02276)\) |
| 1297 with ERH | \((0.00367,0.00368)\) | \((0.10235,0.10236)\) |

This proves uniformity in both rows. At 257 even the weight for
residue degree one leaves excess above \(0.03197\) without ERH.
At 1303 inverse action gives residue degree two and excess above
\(0.00438\) under ERH. These are limits of the indicated inequalities.
Neither pair is asserted to occur globally.

## Evidence and open step

Run `python3 research/arithmetic/verify_threefold_frobenius.py` from the
repository root with assertions enabled. The checker uses only the
standard library and the spectrum routines in
[the inertia checker](verify_threefold_tensor.py). It checks the quadratic table
by arithmetic modulo the four quadratics, the even cases, the example
at 16921, the order lists and triple counts,
the prime-field test on small primes, and the discriminant comparisons
by rational intervals. Only the finite range comparisons require
numerical certification. For the geometric ranges it re-enumerates
the rational tensor labels up to inertia order 30, checks the inverse
pairs and compares the quotient genera with all possible short-orbit
counts. It tests the order-five subgroup and the single branch point
at order six, evaluates the inertia polynomials at 1, and checks the
order-four residue degree argument on the finite trace and determinant
ranges at 241 and 1297. The square-class examples check a proof valid
outside a finite set.

The internal CPython 3.12.3 run gave 648 good triples and 1320
including the formal rank-two options. It found 1129 as the only
simultaneous failure among primes congruent to 1 modulo 24 through
3000 and reproduced the ranges through 661, including the first
remaining orders 8, 6 and 6 in the three geometric ERH rows.
With three-torsion it left only \(m=1\) at \(n=4\). The first remaining
weighted pairs were \((257,4)\) without ERH and \((1303,4)\) with ERH.
The checker uses the atanh series for logarithms and Machin's formula for pi.
It encloses Euler's constant by subtracting the trapezoidal correction from
the harmonic sum at 100000, with the remaining error below
\(100000^{-2}\) by summing the second-derivative error on each
unit interval. No independent review, formal verification or proof
of the imported results is claimed.

At 359 the remaining problem concerns superspecial potential reduction
outside the smooth curve case. One still needs to rule out the joint
local patterns globally or get more weight elsewhere. The
[weight-two witness](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-modular-factor-over-the-rationals)
has \(a_2,a_3,a_5\) all zero modulo the same place over \(p\).
Indeed the toric test gives \(r_\ell(p)=0\) in the surviving ranks
zero and two, so all three primes are away from the level. The level
can still vary. A common global obstruction is missing even
over \(\mathbb Q\). The
[unrestricted additive prime](ABELIAN_THREEFOLD_TENSOR_TESTS.md#remaining-one-prime-problem)
and [general bounded-degree fields](ABELIAN_THREEFOLD_TENSOR_INERTIA.md#what-remains-for-arbitrary-fields)
remain open.
