# Counting arithmetic progressions of powerful numbers

Let \(A_k(X)\) count \(a,d\in\mathbb Z_{>0}\) with \(a+(k-1)d\le X\)
and every \(a+id\), \(0\le i<k\), powerful. This means no prime occurs
to exponent one. We include 1. For each fixed \(k\ge4\) and every
\(\varepsilon>0\),
\[
 A_k(X)=C_k X^{1/2}-B_k X^{1/3}
         +O_{k,\varepsilon}(X^{3/10+\varepsilon}),\qquad C_k,B_k>0. \tag{1}
\]
Both constants are absolutely convergent series given below. In particular
the error after the first term alone has exact order \(X^{1/3}\).
With the additional restriction \(\gcd(a,d)=1\) the count is
\(O_\varepsilon(X^\varepsilon)\), also an upper bound under pairwise
coprimality.

[Bajpai, Bennett and Chan, Theorem 1.2 and Proposition 5.2](https://arxiv.org/pdf/2302.03113#page=19)
give infinitude in the four-term coprime problem [Erdős 937](https://www.erdosproblems.com/937).
[Bennett and Walsh, §§2 and 5](https://math.colgate.edu/~integers/a3Proc23/a3Proc23.pdf#page=2)
use a genus-one curve for a prescribed signature in a search for small examples.
Their §5 calls a quadruple primitive if no common integer divisor
greater than one can be removed while keeping all entries powerful.
This is precisely the least multiple counted by \(F_4\) below.
Here the count in (1) includes all common factors. Its two terms arise
from counting the admissible multiples of each reduced progression.
To resolve the second term we need fewer than \(X^{1/3}\) reduced
progressions whose least powerful multiple has height at most \(X\).

## Least multiples and the two constants

Write a reduced progression as \(q_i=u+iv\) with \(u,v>0\) coprime.
Set
\[
 D_k(q)=\prod_{p:\ \exists i<k,\ v_p(q_i)=1}p,\qquad
 L_k(q)=D_k(q)^2 q_{k-1}.
\]
Test each entry separately. For instance \(q=(1,2,3,4)\) has
\(D_4=6\) even though \(v_2(\prod q_i)=3\), and its least powerful
multiple is \((36,72,108,144)\).

At each prime some entry is a unit. Thus \(gq\) is powerful entrywise
exactly when \(g\) is powerful and \(D_k^2\mid g\). Equivalently
\(g=D_k^2 m\), with \(m\) powerful outside the primes of \(D_k\).
For squarefree \(D\) let \(N_D(U)\) count these \(m\le U\) with the
exceptional primes of \(D\). Unique reduction by the gcd gives
\[
 A_k(X)=\sum_{q:L_k(q)\le X}N_{D_k(q)}(X/L_k(q)).
\]
Use the [uniform multiplier estimate](SQUAREFULL_RATIO_TAIL_AND_ENTROPY.md#from-ordinary-square-full-numbers-to-the-weighted-inverse)
for \(U\ge1\),
\[
 N_D(U)=K_D U^{1/2}+J_D U^{1/3}+O_\eta(D^\eta U^{1/6}),
 \quad R_D(s)=\prod_{p\mid D}\frac{1+p^{-s}}{1+p^{-3s}},
\]
\[
 K_D=\frac{\zeta(3/2)}{\zeta(3)}R_D(1/2),\qquad
 J_D=\frac{\zeta(2/3)}{\zeta(2)}R_D(1/3).
\]
Here \(K_D>0>J_D\) and both are \(O_\eta(D^\eta)\) for every \(\eta>0\).
The estimate uses the ordinary square-full count
([Suryanarayana and Rao, Theorem 3.1](sources/suryanarayana-rao-square-full-1973.pdf#page=3))
and the local series ratio \(R_D\). No triple-count asymptotic enters it.

Put \(F_k(X)=\#\{q:L_k(q)\le X\}\). The first four entries determine
\(q\), and \(D_4\mid D_k\), so \(F_k(X)\le F_4(X)\). We will show
\[
 F_4(X)\ll_\varepsilon X^{3/10+\varepsilon}. \tag{2}
\]
It follows that
\[
 C_k=\sum_q K_{D_k(q)}L_k(q)^{-1/2},\qquad
 B_k=-\sum_q J_{D_k(q)}L_k(q)^{-1/3}. \tag{3}
\]
Indeed on \(T\le L_k<2T\) the sum of \(D_k^\eta\) is
\(O_\eta(T^{3/10+3\eta/2})\) by (2). Take \(3\eta/2<\min(\varepsilon,1/30)\).
For either \(s=1/2,1/3\), summing this bound times \((X/T)^s\)
above \(X\) costs \(O_\varepsilon(X^{3/10+\varepsilon})\).
Below \(X\) the same holds with \(s=1/6\) for the remainder.
This proves convergence and (1), with strict signs already from \(u=v=1\).

## Four entries and one elliptic curve

Write \(H=q_3\) and use only \(0\le i\le3\). Suppose
\(\prod q_i=M r^2\) for a fixed positive integer \(M\le X^4\) and
some rational \(r\), with \(H\le X\). Then there are
\(O_\varepsilon(X^\varepsilon)\) such reduced progressions.
Indeed, for \(t=v/u\) we have
\((1+t)(1+2t)(1+3t)=M(r/u^2)^2\).
Consequently
\[
 x=6Mt,\qquad y=6M^2r/u^2,\qquad
 y^2=(x+6M)(x+3M)(x+2M).
\]
The three distinct roots give rational 2-torsion. The exponential
height of \(x\) is at most \(6MX\) and the projective coefficient
height of the monic model is at most \(36M^3\).
Apply [Marta Dujella, Corollary 1.3](sources/dujella-bounded-height-2312.03655v1.pdf#page=3)
over \(\mathbb Q\) with \(\ell=2\) and \(B=100X^{12}\), \(X\ge2\).
This exceeds both the point bound and \(\exp(\max(h(E),e))\).
The resulting \(B^{O(1)/\log\log B}\) is subpower in \(X\).
The ratio \(t\) recovers the coprime \(u,v\).

We also use the [pointwise bound for Erdős 943](ERDOS_943_TRUNCATED_VOJTA.md#proof-of-the-pointwise-bound)
for sums and bounded differences. In particular for fixed positive
integers \(b,c\le X^{O(1)}\) and fixed nonzero integer \(n\) of
polynomial size, there are \(O_\varepsilon(X^\varepsilon)\) pairs of
powerful numbers \(h,j\le X\) with \(bh\pm cj=n\). Multiply by
\((bc)^2\) to make both coefficients powerful, reverse a negative
difference and use a sufficiently large polynomial height bound.
The exponent in the pointwise estimate can be made arbitrarily small.

### A shorter route to the one-term estimate

For the first four terms of a powerful progression write
\(a_i=x_i^2 y_i^3\) uniquely with \(y_i\) squarefree.
If some \(y_i>T\), there are \(O(\sqrt{X/T})\) choices for this term by
summing \(\sqrt X y^{-3/2}\). In a consecutive triple containing it,
the other two terms satisfy a sum or difference equation as above.
The triple determines the progression. If all \(y_i\le T\), the product
of the reduced entries has squareclass represented by \(\prod y_i\),
since reduction removes a fourth power. Each of the at most \(T^4\)
tuples therefore gives \(O_\varepsilon(X^\varepsilon)\) reduced
progressions. Apply this dichotomy to the least multiples with
\(T=X^{1/9}\) to get \(F_4(X)\ll_\varepsilon X^{4/9+\varepsilon}\).
Using just \(N_D(U)=K_D\sqrt U+O_\eta(D^\eta U^{1/3})\) in the same
dyadic summation proves the one-term estimate with error
\(O_\varepsilon(X^{4/9+\varepsilon})\) for every length.
This implies the exponent \(k/(2k+1)\) since it increases from \(4/9\). The rest of the proof isolates the second term.

## A shared divisor for four terms

Let \(P=\operatorname{rad}(\prod_{i=0}^3 q_i)\).
For fixed \(\delta>0\), uniformly in squarefree \(E\ge1\), there are
\(O_\delta(1)\) reduced progressions over all heights with
\[
 E\mid P,\qquad P/E\le H^{2-\delta}. \tag{4}
\]
To deduce this from the three-marked line, put
\(a=q_0,b=q_1,c=q_2=2b-a,d=q_3=3b-2a\). The identity
\[
 16a^3c+d^2(4a^2+4ab+3b^2)=27b^4 \tag{5}
\]
gives a positive additive triple. Its common divisor divides \(16\cdot27\) since
\((ac,b)=1\). After reduction the largest entry \(w\asymp H^4\)
because \(b\ge H/3\). Write \(R\) for the radical of the reduced
triple and \(E'=E/\gcd(E,6)\). Then \(E'\mid R\), and
\[
 R/E'\ll (P/E)H^2\ll H^{4-\delta}.
\]
In fact the extra primes outside \(6P\) come only from the quadratic
in (5). For \(0<\delta<1\) and sufficiently large \(H\) this gives
\(R/E'\le w^{1-\delta/8}\). Larger \(\delta\) may be decreased.
Apply the [shared radical divisor estimate](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate)
with \(m>24/\delta\), using the all-dimensional joint radical input of
[the square-full proof](formal/square-full/README.md#pinned-inputs).
There are boundedly many reduced triples. Each fixes
\(16(a/b)^3(2-a/b)/27\), strictly increasing in \(a/b\in(0,1)\),
and hence fixes \(q\). Bounded heights cost only a constant.

Separate the primes 2 and 3 by writing uniquely
\[
 q_i=e_i s_i h_i,\qquad h_i=x_i^2 y_i^3.
\]
Here \(e_i\) collects primes \(p\le3\) with \(v_p(q_i)=1\),
\(s_i\) collects primes \(p>3\) with that valuation, and \(y_i\) is
squarefree. The \(s_i\) are pairwise coprime since a common prime
would divide the index difference. Set \(S=\prod s_i,\ Y=\prod y_i\).
Then \(S\mid D_4,\ S\mid P\), and
\[
 P\le\prod_i e_i s_i x_i y_i\ll H^2\sqrt{S/Y}. \tag{6}
\]
In particular, for fixed \(\lambda>0\) and \(H\le X\), each fixed
\(E\mid S\) with \(E\ge\sqrt S X^\lambda\) admits \(O_\lambda(1)\)
progressions by (4), absorbing the constant for large \(X\).

**Fixed \(S\).** Uniformly for \(H\le X\), each value of \(S\) gives
\(O_\varepsilon(X^\varepsilon)\) progressions. If \(SY\ge X^\lambda\)
then \(P/S\ll H^2 X^{-\lambda/2}\), so (4) applies with \(E=S\).
Otherwise \(M=\prod e_i s_i y_i\le6^4 X^\lambda\) represents the
squareclass of the product. Sum the elliptic bound over these integers
with \(\lambda\) and the exponent in that bound each smaller than
\(\varepsilon/2\). This proves the assertion. For powerful reduced
entries \(S=1\), giving the coprime bound directly.

## Counting least multiples

Assume \(L_4\le X\), so \(H\le X/S^2\). After one of finitely many
permutations write the four \(s_i\) in order as \(A\le B\le C\le W\),
keeping track of their original positions. Use dyadic intervals for
these four variables and for \(S\). In the next estimates write \(S\)
also for the size of its interval, up to absolute factors. All
case conditions use actual values. The logarithmic number of boxes
can be absorbed in \(X^\varepsilon\).

For every box the fixed-\(S\) result gives \(\ll_\varepsilon S X^\varepsilon\)
progressions. Two further bounds will suffice.

* The entries in positions with factors \(A,B\) determine the progression.
  For \(s_i\asymp A\) there are \(O(\sqrt{XA}/S)\) possible entries,
  by summing \(O(\sqrt{X/(S^2 s_i)})\) over \(s_i\) and the bounded
  choices of \(e_i\). This uses \(\sum y^{-3/2}<\infty\).
  Pairing gives
  \[
    \ll X S^{-2}\sqrt{AB}\le X S^{-7/4}, \tag{7}
  \]
  up to absolute constants, since \(AB\le\sqrt S\).
* Fix all \(e_i\) and the three smaller factors, then the entry
  in position \(C\). There are \(O(\sqrt X/(S\sqrt C))\) choices for
  that entry. The three indexed entries satisfy a linear relation
  with nonzero coefficients of absolute value at most 3, obtained by
  eliminating \(u,v\). Substituting \(e_i s_i h_i\) leaves a weighted
  sum or difference of the two remaining powerful \(h_i\) with nonzero
  fixed target. The pointwise estimate above and the \(O(ABC)\)
  choices of factors give
  \[
    \ll_\varepsilon X^{1/2+\varepsilon} S^{-1} AB\sqrt C . \tag{8}
  \]

Fix \(0<\lambda<1/100\). If a divisor \(E\mid S\) exists with
\[
 S^{1/2}X^\lambda\le E\le S^{3/4}X^{3\lambda}, \tag{9}
\]
sum (4) via (6) over the possible \(E\). This costs
\(O_\lambda(S^{3/4}X^{3\lambda})\) per box. Taking the smaller
of this and (7), splitting at \(S=X^{2/5}\), gives
\(O_\lambda(X^{3/10+3\lambda})\).

If (9) fails we show \(AB\sqrt C\le S^{1/4}X^{4\lambda}\).
For \(W>S^{3/4}X^{3\lambda}\) use \(AB\sqrt C\le ABC=S/W\).
Otherwise both \(W\) and \(ABC\) are at most the upper endpoint
of (9), since \(W\ge S^{1/4}\). Hence both are below its lower endpoint,
so \(S^{1/2}X^{-\lambda}<W<S^{1/2}X^\lambda\).
Now \(B^2\le ABC<S^{1/2}X^\lambda\), so \(WB\) is below the upper
endpoint as well. It must be below the lower endpoint, giving
\(B<X^{2\lambda}\). Consequently
\[
 AB\sqrt C=\sqrt{AB}\sqrt{ABC}<S^{1/4}X^{5\lambda/2}.
\]
Thus (8) costs \(\ll_\varepsilon X^{1/2+4\lambda+\varepsilon}S^{-3/4}\).
Taking the smaller of this and the fixed-\(S\) bound, splitting at
\(S=X^{2/7}\), gives \(\ll_\varepsilon X^{2/7+4\lambda+\varepsilon}\).
Taking arbitrarily small \(\lambda\) and internal error exponents proves (2).

The proof uses the shared divisor argument in arbitrarily large fixed
dimensions. The shorter one-term route uses the pointwise estimate,
Dujella's bound and the multiplier estimate. The progression estimates
are written deductions. The Lean verification of the inputs in the
square-full project does not cover these deductions.
