# Two independently varying pairs in the ternary factorial window

Let the columns of the following exponent matrix give \(U,V,W\).
\[
 \begin{pmatrix}
 10&10&8\\
 h+g&h-g&h\\ h-g&h+g&h\\
 H+k&H-k&H\\ H-k&H+k&H
 \end{pmatrix},
 \qquad h\ge g\ge1,\quad H\ge k\ge1
\]
All four parameters are integers. Call a tuple exceptional if
some nonzero \((x,y,w)\in\mathbb C^3\) satisfies
\[
 \Lambda((xU+yV+wW)^m)=0\quad(m=2,3,4),\qquad
 \Lambda(X^\alpha)=\prod_i\alpha_i! .
\]
This is the actual three-term window in
[Edo and van den Essen, Definition 2.7 and Conjecture 2.8](https://arxiv.org/pdf/1304.3956).
Their Theorem 3.2 treats a binomial in two variables. Here
both pairs are free, in contrast to the fixed first rounding
in the [integer-height theorem](SFC_TERNARY_INTEGER_HEIGHTS.md).

**Theorem.** Write \(G=\max(g,k)\).

1. There are no exceptional tuples for \(G\le10\), with no height bound.
2. For each fixed \(D>0\) only finitely many exceptional tuples can
   satisfy \(\max(h,H)\le G^D\). For each fixed \(c>0\) the same
   holds under \(\min(g,k)\ge cG\), with unrestricted heights.
3. Along any sequence of distinct exceptions, order the pairs so
   that \(h\le H\). Then \(G\to\infty\), eventually \(g=G\),
   \(k/G\to0\), and
   \[
    \log H\ \ge\ (1/36-o(1))(G/k)\log G .
   \]
   For every fixed \(A>0\) we must have
   \[
      |h-h_G|=o(G^{-A}),
   \]
   where \(h_G\) is the single-pair real determinant crossing
   near \(8.56G^2\) defined in the
   [near-zero analysis](SFC_TERNARY_NEAR_ZEROS.md#one-pair-with-a-growing-gap).

The finiteness statements give no evaluated last gap. The open cases
include finite exceptions beyond 10 and the possibility of such an
escaping sequence. In particular these results supply no counterexample
to Strong Factorial. They concern only orders 2, 3 and 4.

## The exact search

For \(i+j+l=m,\ r=|i-j|\), put
\[
 A_{m,r}(h,g)=\prod_{a=1}^{gr}\frac{mh+a}{mh-a+1}.
\]
After a positive scalar division at each order the moment entry is
\[
 E[U^iV^jW^l]=
 \frac{(10m-2l)!}{(10m)!}A_{m,r}(h,g)A_{m,r}(H,k).
\]
Use the [binary elimination](SFC_TERNARY_NEAR_ZEROS.md#a-test-on-integer-heights)
with \(R=a(U+V)+tW,\ B=U-V,\ v=E[B^2]>0,\ S=E[R^2]\).
The coefficient of \(B\) has square \(-S/v\) since all odd
powers of \(B\) disappear. Thus exceptionality is equivalent to
a common projective root of
\[
 C=vE[R^3]-3SE[RB^2],\qquad
 D=v^2E[R^4]-6vSE[R^2B^2]+E[B^4]S^2 .
\]
The case \(a=t=0\) would give only the zero polynomial.
The resultant uses fixed degrees three and four, including \(a=0\).

Set \(X=h-g,\ Y=H-k\). Clear each order's denominators
by replacing its first factor \(A\) by
\[
 \prod_{a=1}^{gr}(m(X+g)+a)\prod_{a=gr}^{mg-1}(m(X+g)-a)
\]
and similarly for the second. These divisors are positive
even on the boundary. The checker also makes the base factorial
ratios primitive integers by order. The resultant \(P(X,Y)\)
has bidegree at most \((44g,44k)\) since its degrees in the
three tables are \(10,4,3\) and \(2\cdot10+3\cdot4+4\cdot3=44\).
We encode each monomial by the power \(i+(44g+1)j\) for
\(X^iY^j\). The degree bound ensures unique decoding.

For speed, take the first three rows of the coefficient matrix of
\[
 \frac{C(s)D(t)-C(t)D(s)}{t-s}
\]
in increasing powers of \(s,t\) in the affine chart \(a=1\).
Append the row of \(C(t)\). This determinant equals \(P\).
Indeed the original fourth row is \(d_4 C(t)\) where \(d_4\)
is the leading quartic coefficient. Evaluating the full matrix
on both sides at four distinct roots of \(D\) gives a diagonal
matrix with entries \(C(t_i)D'(t_i)\). Division by the squared
Vandermonde determinant gives \(d_4^4\prod_i C(t_i)\).
Removing \(d_4\) gives the desired resultant, and the polynomial
identity extends to arbitrary coefficients.

### A sign test that covers unbounded heights

For each of the 55 unordered gap pairs the checker forms
\(Q(u,v)=u^{44g}v^{44k}P(1/u,1/v)\).
Inside the full coefficient rectangle, with \(n\) the total degree,
it verifies the following signs.

| \(n\) | Coefficient |
|---|---|
| below 10 | zero |
| 10 through 14 | strictly negative |
| 15 | unrestricted |
| above 15 | strictly positive |

Consequently \(Q(su,sv)/s^{15}\) is strictly increasing in
\(s>0\) for each \(u,v>0\). There is exactly one crossing on
every such ray. To exclude \(X\ge E_g,\ Y\ge E_k\), with
\(E_g=18g^2-g\), it suffices to show negativity on the two
lower edges of this rectangle. In reciprocal coordinates every
interior point can be scaled out to an edge, increasing the quotient.

For each integer \(X=0,\ldots,E_g\) inspect \(P(X,Y)\) in
ascending \(Y\)-powers. All but the highest 16 coefficients
are positive by the table. The checker verifies that the leading
coefficient is nonzero and either all coefficients are nonnegative
or they have one sign change. In the latter case the unique positive
root is strictly bracketed by consecutive integers, by exact sign
evaluation. The search starts with a rough estimate, expands the
bracket and bisects. Any exact zero aborts the check. At \(X=E_g\)
the leading coefficient is negative and \(P(E_g,E_k)<0\), so this
whole edge beyond \(E_k\) is negative. Exchanging pairs covers
the other edge and the other strip, by symmetry when \(g=k\).
The positive constant in each slice deals with the axes.
This proves part 1.

## What an infinite family would require

All limits below concern exceptional tuples. Put
\(s=g^2/h+k^2/H\). It stays bounded above and bounded away
from zero. For the upper bound apply the large-parameter
normalization of the [integer-height proof](SFC_TERNARY_INTEGER_HEIGHTS.md#large-and-intermediate-parameters)
to both factors, multiplying the two column scalings. For all
\(h\ge g\ge1\) its lower bound for \(\log A_{m,m}\) holds
with \(4/5\) in place of \(34/35\), by \(mh\ge2\).
Thus \(s\ge13\) puts the product inside the same case A
box since \(13(4/5)>10(34/35)\). Its determinant excludes zero.

At the other end, uniformly as \(s\to0\), the log of the product is
\[
 \frac{r^2s}{m}-\frac{r^2}{2m^2}
       \left(\frac{g^2}{h^2}+\frac{k^2}{H^2}\right)+O(s^3)
\]
by the log series, since \(g,k\ge1\). The second term is
quadratic in \(r\), so its fourth difference is zero.
Consequently \(C/s,D/s^2\) have exactly the limits for the
table with the product replaced by \(\exp(r^2s/m)\).
Indeed the mixed moments containing \(B^2\) need just their linear
term, and \(E[B^4]\) needs its quadratic term. The limiting
determinant is nonzero by the order-ten test in the
[near-zero analysis](SFC_TERNARY_NEAR_ZEROS.md#one-pair-with-a-growing-gap).

For bounded gaps this leaves only finitely many exceptions.
Otherwise one height could go to infinity with the other fixed,
contradicting the one-pair integer-height theorem by continuity.
Both going to infinity would give \(s\to0\). Thus along a sequence
of distinct exceptions \(G\to\infty\). Order the heights \(h\le H\).
We have
\[
 h\ll G^2,\quad H\ge G^2/13,\quad h\ge g^2/13,\quad H\ge k^2/13.
\]

### Primes in the first half-gap

Write \(L=2(h-g)\), \(M=2(H-k)\). A prime \(p>\max(8G,40)\)
dividing \(L+j\), \(1\le j\le g/2\), gives equal pure poles
at orders two and four and, for even \(j\), three. For odd \(j\)
the third table is integral at \(p\). This is the
[one-pair prime obstruction](SFC_TERNARY_INTEGER_HEIGHTS.md#a-prime-obstruction-with-no-upper-bound-on-the-gap)
with \(r_0=2g-j\). It excludes the tuple unless \(p\) divides
one of the second pair's factors
\[
           m(H-k)+a,\qquad 1\le a\le 2mk,\qquad m=2,3,4.       \tag{1}
\]
We use the same test with the pairs exchanged.

Here are two refinements of the test. In the reductions below,
a common nonzero solution in characteristic zero is impossible
if the reduced ideal contains powers of all three variables.
As in the one-pair proof, work with a formal \(T^4=p\),
substitute \(T^d x,T^d y,w\), and remove the least \(T\)-power
in each form, counting \(p\) as \(T^4\). Coefficients are now
integral at \((p,T)\). The reduced ideal then spans all forms
in sufficiently high degree. A full rank minor lifts to a nonzero
element modulo \(T^4-p\), hence is nonzero at some complex fourth
root of \(p\). This suffices since the change is invertible there.

* Suppose \(p^2>4(H+k)+4(h+g)\) and \(p>100G\). Each hit
  in (1) has position \(t=2a/m\) in \((0,4k]\).
  All hits have the same \(t\), since their differences vanish
  modulo \(p\) after clearing denominators by 6. If \(t\le k/2\),
  every hit is a denominator affecting only the two pure terms.
  Indeed \(a\le k\), whereas all mixed denominators start at
  \(a\ge k+1\). Let \(e_m\) be the total pure pole order.
  We have \(1\le e_2,e_4\le2,\ 0\le e_3\le2\). Use \(d=e_4\).
  The quartic reduces up to scale to \(x^4+y^4+\lambda w^4\),
  \(\lambda\ne0\). The quadratic reduces to \(x^2+y^2\)
  except when \(e_2=1,e_4=2\), when it includes a \(w^2\)
  term. The cubic reduces to \(w^3\) if \(3e_4>4e_3\) and
  to \(x^3+y^3\) otherwise. Equality is impossible. In the
  exceptional quadratic case the cubic is \(w^3\), since hits
  in both orders three and four would make \(3t/2\) and \(2t\)
  integral, hence \(t\) integral and \(e_2=2\).
  With \(w^3=0\), the quadratic and quartic force \(x,y\)
  nilpotent modulo \(w\), hence nilpotent. With pure quadratic
  and cubic one gets both \(x^6=-y^6\) and \(x^6=y^6\),
  then \(w\) nilpotent.
  Thus even this overlap excludes exceptionality.
* For the higher pair, take \(p>\max(8G,40)\) dividing \(M+j\),
  \(1\le j\le k/2\), and put \(e=v_p(M+j)\).
  Each entry from the lower pair has valuation between \(-2\)
  and \(2\) for large \(G\), since its factors are \(O(G^2)<p^3\)
  and there is at most one multiple in the factor interval.
  Then \(e<20\). Otherwise the pure quartic pole order \(d\)
  lies in \([e-2,e+2]\). Use this \(d\) in the substitution.
  Mixed terms have positive valuation in units of \(T\)
  before removing common powers, since \(d-8>0\).
  Pure quadratic terms have valuation at most
  \(2d-4(e-2)<0\), and for even \(j\) pure cubics have
  valuation at most \(3d-4(e-2)<0\). For odd \(j\) the
  cubic reduces to \(w^3\). The same reductions give a
  contradiction.

### Counting the primes that would have to be shared

We use elementary estimates \(\pi(x)\ll x/\log x\) and
\(\sum_{P<p\le8P}\log p\gg P\). Indeed, writing
\(\theta(x)=\sum_{p\le x}\log p\), primes in \((n,2n]\)
divide \(\binom{2n}n\le4^n\). Summing at powers of two
gives \(\theta(x)\le4x\log2\), and separating \(p\le\sqrt x\)
gives the bound on \(\pi\). Conversely
\(\binom{2n}n\ge4^n/(2n+1)\), and each prime power contributes
at most once by differences of floors. Powers beyond the first
contribute at most \(\sqrt{2n}\log(2n)\), so
\(\theta(x)\ge(\log2-o(1))x\). These suffice.

If \(k\gg G\), set \(b=\lfloor k/2\rfloor\). Then
\[
 \log\binom{M+b}b\ge b\log((M+1)/b)\gg G\log H .
\]
Primes up to \(100G\) contribute \(O(G\log H/\log G)\)
by the floor bound. Each remaining prime must hit a lower-pair
factor by (1) with the pairs exchanged, hence is \(O(G^2)\).
There are \(O(g)\) such primes since there are \(18g\)
factors with at most two such prime divisors each. Each prime
occurs in at most one numerator term, with exponent below 20.
Thus \(\log H\ll\log G\).

Conversely if \(H\le G^D\), apply the same binomial lower
bound at the pair of gap \(G\), with its own height. It is
\(\gg G\log G\). Primes up to \(100G\) contribute \(O_D(G)\).
Every other prime must divide a factor from the opposite pair.
Each such factor has \(O_D(1)\) large prime divisors, and each
prime contributes \(O_D(\log G)\) to the binomial. Thus
\(\min(g,k)\gg_D G\). It remains to exclude an infinite
sequence with polynomially bounded heights and comparable gaps.

## Excluding comparable gaps at large scale

We now have \(g,k\asymp G,\ h\asymp G^2,\ h\le H\le G^D\).
Pass to a subsequence on which \(H/h\) is bounded or tends
to infinity.

### Comparable heights

Here \(L,M\asymp G^2\). Put \(B=\sqrt{\log G}\).
For any fixed sufficiently small \(\epsilon>0\), at least
\(\gg_\epsilon G\) distinct integers \(L+j\),
\(1\le j\le\epsilon G\), have a prime factor \(p>BG\).
Indeed the logarithm of the corresponding binomial coefficient
is \(\gg_\epsilon G\log G\), and smaller primes contribute
\(O(BG)=o(G\log G)\). Every numerator term contributes
\(O(\log G)\). The same holds for \(M\).

For exceptionality, each such prime on the first side must hit
(1). The resulting rational number
\[
  \lambda=\frac{M+t}{L+j},\qquad 0<t\le4k,
\]
is within \(O(1/G)\) of \(M/L\). Its reduced denominator \(q\)
divides \(m(L+j)/p\) for the corresponding order \(m\), so
\(q\ll G/B\) and \(q\mid12(L+j)\).
Only \(o(G)\) distinct \(j\) in the entire first half-gap
can have such a hit with \(q>B\). In fact in a dyadic range
\(R<q\le2R\) the fractions are separated by \(1/(4R^2)\),
giving \(O(1+R^2/G)\) fractions. Each accounts for
\(O(G/R)\) integers by divisibility. Summing \(O(G/R+R)\)
between \(B\) and \(O(G/B)\) gives \(O(G/B)\).

All remaining hits must therefore share one fraction
\(\lambda\), since distinct fractions of denominator at most
\(B\) differ by at least \(1/B^2\). The reverse argument
gives one fraction on the other side. They are reciprocal,
since their product is \(1+O(1/G)\) with denominator at most
\(B^2\). Both are bounded above and away from zero.

Choose the orientation in which \(\lambda L\le M\).
In this paragraph the names of the two pairs may be interchanged.
For a hit with this fraction,
\(t=\lambda(L+j)-M\le\lambda j\).
Fix \(\epsilon\) small enough that \(j\le\epsilon G\)
implies \(j\le g/2\) and \(\lambda j\le k/2\) in either
orientation. Among these integers the large primes cannot all
come from the \(o(G)\) exceptional positions with large denominator.
But a hit with \(0<t\le k/2\) was excluded by the first
refinement, since \(p>BG\) and both heights are \(O(G^2)\).
This is a contradiction.

### Widely separated heights

Now \(H/h\to\infty\). We need primes for which \(L\) is just
below a multiple of \(p\) and \(H-k\) is far from the fractions
that would permit (1). The following estimate supplies them.
We give details because the upper bound on the height is an
arbitrary fixed power.

Write \(e(u)=\exp(2\pi i u)\). For fixed \(A\ge2\), uniformly
in \(P^{3/2}\le |Z|\le P^A\),
\[
       \sum_{P<p\le8P}(\log p)e(Z/p)=o(P).                     \tag{2}
\]
First consider ordinary integer sums on any subinterval of
\([N,2N]\), with phase \(f(n)=Z'/n\) and size parameter
\(T=|Z'|/N\). There is a power saving over \(N\) when
\(N^{1/10}\le T\le N^F\) for any fixed \(F\).
The same reasoning applies after a bounded number \(r\)
of forward differences with shifts \(h_i\le\sqrt N\),
updating \(T\) to \((|Z'|/N)\prod_i(h_i/N)\).
Indeed the derivative has constant sign, monotone magnitude
and size \(\asymp_r T/N\) by integrating the \((r+1)\)-st
derivative over the shift box.

If \(T\le N^{3/4}\), successive phase differences are monotone
in magnitude, comparable to \(T/N\) and below \(1/2\) in
absolute value. The sum is \(O_r(N/T)\) by telescoping
\(e(f(n+1))-e(f(n))\) with multiplier
\(1/(e(f(n+1)-f(n))-1)\). The multiplier has magnitude
and total variation \(O_r(N/T)\) by the cotangent formula.
Otherwise put \(J=\lfloor\sqrt N\rfloor\). For the sum \(S\)
and its differenced sums \(S_j\) on the overlaps,
\[
 |S|^2\ll N^2/J+(N/J)\sum_{j=1}^{J-1}|S_j|.
\]
This follows by extending the summands by zero, averaging
\(J\) translates and expanding after Cauchy–Schwarz.
Shifts below \(N^{3/8}\) cost \(O(N^{2-1/8})\).
The others have updated parameter between \(N^{1/8}\)
and \(N^{F-1/2}\). Inducting down in the upper exponent
proves the saving, with a bounded number of differences
depending only on \(F\).

For the prime sum use Vaughan's identity in the form of
[Pratt, equation (2.1)](https://arxiv.org/pdf/1806.02699#page=5).
Let \(\Lambda_0\) be the von Mangoldt function, \(\mu\) the
Möbius function and use subscripts \(-,+\) for restriction to
arguments at most \(P^{1/4}\) and larger respectively.
With Dirichlet convolution,
\[
 \Lambda_0=(\Lambda_0)_-+\mu_-*\log
 -\mu_-*(\Lambda_0)_-*1+\mu_+*(\Lambda_0)_+*1 .
\]
This follows by expanding \(\mu*\log\) using
\(\log=1*\Lambda_0\) and \(\mu*1\) the convolution identity.
The first term vanishes on our interval. The next two terms
sum over \(mn\in(P,8P]\), \(m\le P^{1/2}\), with outer
coefficient bounded by \(1+\log m\) and inner weight \(1\)
or \(\log n\). Here \(\sum_{d\mid m}\Lambda_0(d)=\log m\).
The ordinary sum estimate in \(n\), on dyadic intervals with
\(N\asymp P/m\) and \(T\asymp|Z|/P\), gives a power saving
uniformly. Partial summation costs at most a logarithm and
summing \(P/m\) costs \(O(P\log P)\) before the saving.

For the last term split into dyadic boxes of lengths comparable
to \(M_1,N_1\) with \(M_1N_1\asymp P\),
\(M_1,N_1\gg P^{1/4}\). Group \(\mu_+(m)\) against
\(((\Lambda_0)_+*1)(n)\), of magnitude at most \(\log n\).
Apply Cauchy–Schwarz in \(m\), then expand the \(n\) sums.
Pairs \(|n-n'|<N_1 P^{-1/8}\) contribute
\(O(P^{2-1/8}\log^2 P)\) to the squared bound. For all
others the \(m\) sum on the common interval has parameter
\[
 |Z|\,|1/n-1/n'|/M_1\gg P^{3/8},
 \qquad |Z|\,|1/n-1/n'|/M_1\ll P^{A-1}.
\]
It therefore saves a fixed power of \(P\) over \(M_1\),
giving the same saving before taking square roots over
\(O(P^2\log^2 P)\). All dyadic and logarithmic losses are
absorbed. Removing powers of primes of exponent at least two
costs \(O(\sqrt P\log P)\). This proves (2).

Take \(P=100G\). For each fixed nonzero integer frequency
\((a,b)\), \(Z=aL+b(H-k)\) satisfies (2) for large \(G\)
with \(A\) fixed sufficiently large. Indeed \(L\asymp G^2\)
and \((H-k)/L\to\infty\). Thus the fractional parts
\[
                 (L/p,\ (H-k)/p),\qquad P<p\le8P
\]
meet every fixed open rectangle in the unit square eventually.
For a direct proof use the product of two factors
\(\cos^{2n}(\pi(x-x_0))\) centered in the rectangle, one
per coordinate. Its mean is \(\gg 1/n\) by integrating within
a constant times \(1/\sqrt n\) of each center, and outside
the rectangle it is exponentially small. Fix \(n\) large.
Its prime-weighted average tends to its mean by (2), finite
Fourier expansion and the lower bound for the prime weights.

Choose the first coordinate in \((1-\delta,1-\delta/2)\)
with fixed \(\delta>0\) so small that \(8P\delta<g/2\).
Then \(p\mid L+j\) with \(1\le j\le g/2\).
Take the second coordinate in \((0.19,0.20)\). Multiplication
by \(m=2,3,4\) and addition of \(a/p\le8G/P\) in (1)
never gives an integer. This contradicts the prime obstruction
and completes part 2.

## The remaining escape

By part 2, along any sequence of distinct exceptions,
\(H/G^D\to\infty\) for every fixed \(D>0\). The earlier
count for \(k\gg G\) now forces \(k/G\to0\), so \(g=G\)
eventually and \(h\asymp G^2\). The second factor in the
moment table is \(1+O(k^2/H)\) by the log expansion.
Thus at the actual first height the single-pair determinant
is \(O(k^2/H)\), using the original normalized entries.
The variable \(G^2/h\) stays in a compact subinterval of
\((0,\infty)\). By the
[single-pair limit and derivative test](SFC_TERNARY_NEAR_ZEROS.md#one-pair-with-a-growing-gap)
it must converge to the unique limiting crossing, where the
derivative is nonzero. Uniform derivative convergence there
gives \(|h-h_G|\ll G^2 k^2/H\) by the mean value theorem.
In particular \(h/G^2\to 1/(12\log q_*)\), where the earlier
bracket \(1.009785<q_*<1.009786\) places the limit between
8.557 and 8.559.

Finally use the first half-gap binomial at \(L\) with
\(b=\lfloor G/2\rfloor\). Its log is at least
\((1/2-o(1))G\log G\). Primes through \(100G\) contribute
only \(O(G)\), and larger primes have exponent at most one
since \(L+b<(100G)^2\). Their product divides the product
of the \(18k\) integers in (1), at most \((8H)^{18k}\).
This gives the stated logarithmic bound. It also follows that
the possible larger gaps have density zero by the
[integer incidence argument](SFC_TERNARY_NEAR_ZEROS.md#integer-incidence),
since the same irrational quadratic asymptotic holds up to \(o(1)\).

## Replay and scope

Run the [checker](verify_sfc_ternary_two_pairs.py) from the
repository root with Python 3.12.3, python-flint 0.9.0 and
FLINT 3.6.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_ternary_two_pairs.py
~~~

It uses five workers for independent gap pairs. It imports the
[exact moment routines](verify_sfc_ternary_near_zeros.py).
Controls include an ordinary common root, coprime forms, a common
root at infinity, comparison against the full Sylvester determinant
on rational tables, and direct versus packed polynomial evaluations.
The internal replay passed all 55 sign tables and 68,850 slices.
There were 36,360 strict adjacent brackets. The largest upper
height was 149,552,180. These counts refer to the search in part 1.
The asymptotic conclusions depend on the written arguments and the
two cited earlier factorial results. No independent review or formal
verification is claimed.
