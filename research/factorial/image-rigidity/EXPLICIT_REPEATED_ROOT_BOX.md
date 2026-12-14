# An explicit support box and eight squarefree orders

For integers \(m\ge2,\ a\ge0,\ d\ge1\) set
\[
 A(x)=A_{m;a,d}(x)=\sum_{k=0}^m {m\choose k}(am+1)_{dk}x^{m-k}.
\]
The shape is \(am+1\) at this very order. The derivative holds the
shape fixed. Thus consecutive ordinary coprimality alone does not
give the desired assertion when \(a>0\).

## A prime restriction from a repeated factor

**Lemma S1.** If the square of a monic irreducible rational polynomial
of degree \(h\) divides \(A\), then \(h\) is even,
\(2\le h\le m/2\), and
\[
 \begin{split}
 P\big((am+1)_{2dh}\big)&\le dm,\\
 (am+1)^h &\mid ((dm-1)!)^{m-1}.
 \end{split}                                                     \tag{1}
\]
Here \(P\) denotes largest prime factor. In particular the first \(4d\)
consecutive arguments after \(am\) have no prime factor exceeding \(dm\).

The integral
\[
 A(x)=\frac1{(am)!}\int_0^\infty t^{am}e^{-t}(x+t^d)^m\,dt
\]
is strictly positive on the real axis for even \(m\). For odd \(m\)
its derivative is strictly positive there. Thus no real root repeats.
The repeated irreducible factor \(H\) is monic integral by Gauss's
lemma, and has even degree by conjugation.

Suppose \(p>dm\) divides \(am+j\), \(1\le j\le2dh\). This is the
unique multiple of \(p\) among the \(dm\) factorial arguments. Write
\(v=v_p(am+j)>0\) and \(r=\lfloor(j-1)/d\rfloor<2h\).
For \(c_k=[x^{m-k}]A\), the valuations are zero for \(k\le r\)
and \(v\) thereafter, since every binomial coefficient is a unit.
Thus modulo \(p\) the multiplicity at zero is \(m-r\). If the reduction
of \(H\) had nonzero constant term, its square of degree \(2h\) would
divide the remaining degree-\(r\) factor. Consequently \(H\) has a
root \(\alpha\) of positive valuation over \(\overline{\mathbb Q}_p\),
since all its roots are integral and their product has positive
valuation. None is zero. In \(A(\alpha)\) only \(k=r,m\) can have
minimal valuation, strictly decreasing within each coefficient block.
They must tie. In \(\alpha A'(\alpha)\) the term \(k=m\) disappears
and \(m-r\) is a unit, so there is a unique minimum. This contradicts
repetition, even when \(p^2\mid am+j\).

For the second restriction replace \(am+1\) by an indeterminate \(z\)
and take the discriminant in \(x\), denoted by \(D(z)\in\mathbb Z[z]\).
It has the form
\[
 D(z)=z^{m-1}U(z),\qquad
 |U(0)|=m^m((dm-1)!)^{m-1}.
\]
Indeed put \(z=s^m\), replace \(x\) by \(sy\), and divide the polynomial
by \(s^m\). Its coefficients are integral in \(s\) and the limiting
monic polynomial is \(y^m+(dm-1)!\). Its discriminant is nonzero
of the displayed absolute value. Rescaling the roots multiplies
this discriminant by \(s^{m(m-1)}\), proving the claim. At \(z=am+1\)
the Sylvester matrix for the polynomial and its derivative has nullity
at least \(h\). Its image under polynomial combination consists of
multiples of \(H\) in degrees at most \(2m-2\). Constant invertible
rational row operations thus give at least \(h\) rows vanishing there.
The determinant, hence \(U\), is divisible by \((z-am-1)^h\) over
the rationals and therefore over the integers by monic division.
Evaluate at zero and use \(\gcd(am+1,m)=1\) to obtain (1).

## Explicit finite search at every fixed order

**Theorem S2.** A repeated root requires \(a\ge1\), \(d\) divisible
by at least two distinct primes, and
\[
 d<D_m=\max(512,3^m),\qquad
 (am+1)^2\le ((dm-1)!)^{m-1},\qquad
 d^2<4(a+d)\log(8m).                                            \tag{2}
\]
All logarithms are natural. This gives a computable containing box
from \(m\) alone. The bound is deliberately coarse.

For \(a=0\) use the [constant-plus-power theorem](ALL_UNIVARIATE_TWO_TERM_SFC.tex)
at exponent \(d\), reversing the polynomial with nonzero constant
term. For \(d=1\) the coefficient recursion gives
\(xA''+(1-(am+1)-m-x)A'+mA=0\). A multiple root is nonzero and the
lowest-order term at it cannot cancel. For \(d=p^s,\ s\ge1\), use
[the local determinant lemma](ALGEBRAIC_GAMMA_PRIME_POWER_DOMAINS.tex)
at \(n=m,\gamma=am+1\). This integer lies in the prescribed disk
even for \(s>1\), so the cyclic determinant is nonzero. The
[discriminant identity (D)](gap_three_hurwitz_structure.tex) gives
squarefreeness at that positive shape, preserved by reversal.
This application uses the determinant lemma directly, without
identifying the ordinary shape with an intermediate one.

The last inequality in (2) follows by contraposition of
[the sparse theorem](lower_exponent_initial_and_boundary.tex)
at terminal \(m\). The middle one follows from S1. Suppose now
\(d\ge D_m\). By S1, \(m\ge4\). By
[Rosser–Schoenfeld, Corollary 1, (3.6), p. 69](https://doi.org/10.1215/ijm/1255631807),
\[
 \pi(dm)<1.25506\,dm/\log(dm)<4d/3
\]
since \(\log(dm)>m\). For each prime dividing the block of length
\(4d\) in S1 delete one term with maximal valuation at that prime.
Make the choices in the original block and take their union. The
remaining product divides \((4d-1)!\). Indeed for every prime power
\(p^s\) occurring, at most \(\lfloor(4d-1)/p^s\rfloor+1\) terms
are multiples and at least one of these has been deleted. Sum over
\(s\) for each prime. More than \(8d/3\) terms remain. Arithmetic
and geometric means on \(1,\ldots,4d-1\) give
\[
 (am+1)^{8d/3} < (4d-1)! \le (2d)^{4d-1},
 \qquad am+1<(2d)^{3/2}.
\]
But \(\log(8m)<m\) and \(3^m\ge8m\) for \(m\ge4\). Hence the sparse
inequality forces \(am>d^2/4-md\ge d^2/8\), a contradiction for
\(d\ge512\). This proves (2).

## Low orders and large repeated factors

**Proposition S3.** If \(4h\ge m\) in S1, then
\[
 am+1\le \max(2dh+13,279(2dh)/262).                            \tag{3}
\]
In particular this holds for every possible repeated factor at
\(m\le8\). In those orders all possible failures lie in
\(4\le m\le8,\ 1\le d\le46,\ 0\le a\le60\).

Apply [Laishram–Shorey, Theorem 1(a), p. 299](https://www.impan.pl/shop/en/publication/transaction/download/product/82021)
to \(k=2dh\ge2\) consecutive integers starting at \(am+1\).
Violating (3) gives a prime factor exceeding \(2k=4dh\ge dm\),
contrary to (1). For \(4\le m\le8\) use just the first \(4d\)
terms, which are already \(dm\)-smooth. The same theorem now gives
\(am+1\le\max(4d+13,279(4d)/262)\le5d+13\).
Thus \(a\le(5d+12)/4\). For \(d\ge2,\ a>0\) the sparse inequality
and \(\log64<5\) give \(d^2<45d+60\), impossible for \(d\ge47\).
At \(d\le46\) the preceding bound gives \(a\le60\). The \(d=1\)
and \(a=0\) cases were settled separately.

**Theorem S4.** For all integers \(a\ge0,\ d\ge1\) and \(2\le m\le8\),
\(A_{m;a,d}\) is squarefree over every characteristic-zero field.

Orders two and three follow from S1. In the remaining box the
[finite verifier](verify_repeated_root_box.py) checks all
\(5\cdot46\cdot61=14030\) triples, including the boundary supports.
It constructs the monic coefficients modulo \(1000000007\), verifies
primality by trial division and runs Euclidean division against the
derivative. A monic integral repeated factor would remain of positive
degree with its square dividing the reduction. For example
\(A_{2;1,2}=x^2+24x+360\), and the checker also rejects
\((x^2+1)^2\). The internal run with CPython 3.12.3 of
`python3 verify_repeated_root_box.py` in this directory returned
14030 squarefree reductions. Rational Bézout identities extend to
every characteristic-zero field. No independent review or formal
verification is asserted.

## What remains to make the global bound effective

An explicit integer \(M\ge9\) proving simplicity at every order
\(m\ge M\) would suffice for a numerical global box. Take
\(9\le m<M,\ d<D_M,\ a\le((MD_M)!)^M\) by (2). Conversely a box
gives a terminal cutoff one above its largest allowed order, raised
to nine if necessary. Neither direction alone tests the box. An
all-order positive proof would give the cutoff nine and an empty
residual range. A verified repeated-root triple would answer the
emptiness question without supplying a global cutoff.

The [support-uniform existence theorem](SUPPORT_UNIFORM_EVENTUAL_ORDINARY_BINOMIAL_SQUAREFREENESS.md)
supplies no numerical \(M\). What remains is to decide the region
\(m\ge9\) in (1)–(3), with (3) required only when \(4h\ge m\).
For a proposed counterexample the square divisibility in S1 must
hold over the rationals. A multiple root after reduction alone does
not certify one.

## Two progressions of Gamma shapes

**Corollary S5.** Write \(\mathcal L_\beta(X^j)=(\beta)_j\).
For \(2\le m\le8,\ d\ge1,\ u\ge0\) integers, both of the following
families have at least one nonzero moment at \(m-1,m\) for each
coefficient pair \((A,B)\ne(0,0)\) over any characteristic-zero field.

| Phase | Shape \(\beta\) |
|---|---|
| \(A+BX^d\) | \(1+um\) |
| \(X(A+BX^d)\) | \(2+um\) |

In fact at every \(m\ge2\) the first assertion for fixed \(u,d\)
over \(\mathbb C\) is equivalent to simplicity of \(A_{m;u,d}\).
The second is equivalent to simplicity of \(A_{m;u+1,d}\).
Consequently the two all-order questions are equivalent after
the known \(a=0\) case. Both use a shape fixed across each pair.

To see this, write \(T=T_{m,\gamma,d}(z)=
\sum_k\binom mk(\gamma)_{dk}z^k\), with \(\theta=z\,d/dz\).
The reciprocal of \(T\) is \(A_{m;a,d}\) for \(\gamma=am+1\).
The one-term cases are immediate. For \(AB\ne0\) put \(z=B/A\).
Divide out the nonzero factors \(A^j(\beta)_{bj}\) at moment order
\(j\) for lower exponent \(b=0,1\). With
\(\gamma=\beta+b(m-1)\) the two resulting polynomials are
\[
  T-\theta T/m,\qquad T+(b d/\gamma)\theta T.
\]
These identities follow term by term, as in the
[lower-one moment calculation](HIGHER_GAP_ADJOINT_RANK.tex).
Their determinant \(1/m+bd/\gamma\) is positive. Simultaneous
vanishing is exactly a multiple root of \(T\), since \(z\ne0\).
The two rows have \(\gamma=um+1\) and \((u+1)m+1\), respectively.
This proves the equivalences and the stated prefix by S4.

The [repeated-part criterion](BINOMIAL_SHAPE_RESULTANT.tex)
at lower exponent one would give all positive real shapes in the
second row if its no-positive-zero hypothesis were proved uniformly.
Even the all-positive-shape lower-one claim restricted to \(d\ge3\)
would exclude every remaining repeated factor in S1–S3, since
\(a\ge1\) and \(d\) has at least two distinct prime factors.
The two progressions alone give no assertion at other real shapes.
