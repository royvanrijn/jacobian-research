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

## Evidence and open step

Run `python3 research/arithmetic/verify_threefold_frobenius.py` from the
repository root with assertions enabled. The checker uses only the
standard library. It checks the quadratic table by arithmetic modulo
the four quadratics, the even cases, the example at 16921, the order lists and triple counts,
the prime-field test on small primes, and the discriminant comparisons
by rational intervals. Only the finite range comparisons require
numerical certification. The square-class examples are checks on a
proof valid outside a finite set.

The internal CPython 3.12.3 run gave 648 good triples and 1320
including the formal rank-two options. It found 1129 as the only
simultaneous failure among primes congruent to 1 modulo 24 through
3000 and reproduced the ranges through 599. The checker uses the
atanh series for logarithms and Machin's formula for pi. It encloses
Euler's constant by subtracting the trapezoidal correction from
the harmonic sum at 100000, with the remaining error below
\(100000^{-2}\) by summing the second-derivative error on each
unit interval. No independent review, formal verification or proof
of the imported results is claimed.

The remaining 359 problem is to rule out the joint local patterns
globally, or get more weight elsewhere. The
[weight-two witness](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-modular-factor-over-the-rationals)
has \(a_2,a_3,a_5\) all zero modulo the same place over \(p\).
Indeed the toric test gives \(r_\ell(p)=0\) in the surviving ranks
zero and two, so all three primes are away from the level. The level
can still vary. A common global obstruction is missing even
over \(\mathbb Q\). The
[unrestricted additive prime](ABELIAN_THREEFOLD_TENSOR_TESTS.md#remaining-one-prime-problem)
and [general bounded-degree fields](ABELIAN_THREEFOLD_TENSOR_INERTIA.md#what-remains-for-arbitrary-fields)
remain open.
