# Counting arithmetic progressions of powerful numbers

Let \(A_k(X)\) count \(a,d\in\mathbb Z_{>0}\) with \(a+(k-1)d\le X\)
and every \(a+id\), \(0\le i<k\), powerful. This means no prime occurs
to exponent one. We include 1. For each fixed \(k\ge4\) and every
\(\varepsilon>0\),
\[
 A_k(X)=C_k X^{1/2}-B_k X^{1/3}
         +O_{k,\varepsilon}(X^{3/11+\varepsilon}),\qquad C_k,B_k>0. \tag{1}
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
 F_4(X)\ll_\varepsilon X^{3/11+\varepsilon}. \tag{2}
\]
It follows that
\[
 C_k=\sum_q K_{D_k(q)}L_k(q)^{-1/2},\qquad
 B_k=-\sum_q J_{D_k(q)}L_k(q)^{-1/3}. \tag{3}
\]
Indeed on \(T\le L_k<2T\) the sum of \(D_k^\eta\) is
\(O_\eta(T^{3/11+3\eta/2})\) by (2). Take \(3\eta/2<\min(\varepsilon,2/33)\).
For either \(s=1/2,1/3\), summing this bound times \((X/T)^s\)
above \(X\) costs \(O_\varepsilon(X^{3/11+\varepsilon})\).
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

**Fixed \(S\).** Uniformly for \(H\le X\), each value of \(S\) gives
\(O_\varepsilon(X^\varepsilon)\) progressions. If \(SY\ge X^\lambda\)
then \(P/S\ll H^2 X^{-\lambda/2}\), so (4) applies with \(E=S\).
Otherwise \(M=\prod e_i s_i y_i\le6^4 X^\lambda\) represents the
squareclass of the product. Sum the elliptic bound over these integers
with \(\lambda\) and the exponent in that bound each smaller than
\(\varepsilon/2\). This proves the assertion. For powerful reduced
entries \(S=1\), giving the coprime bound directly.

## Counting least multiples

### Three direct counts

Assume \(L_4\le X\), so \(HS^2\le X\). Order the four \(s_i\) as
\(A\le B\le C\le W\), remembering their positions. Split \(H\) and
these four factors into dyadic intervals. There are \(O(\log^5(2X))\)
boxes, including the assignments to positions. We may use the values
at any one point of the box for its scales, up to absolute factors.

The fixed-\(S\) bound summed over the possible \(S\) gives
\(O_\varepsilon(SX^\varepsilon)\) progressions per box. A second bound comes from
the entries in the positions of \(A,B\), which determine the progression.
For each \(s_i\asymp A\) there are \(O(\sqrt{H/A})\) choices for the
powerful part, by convergence of \(\sum y^{-3/2}\). Summing over
\(s_i\) and the boundedly many \(e_i\) gives \(O(\sqrt{HA})\)
choices for that entry. Pairing gives a bound of
\[
 O(H\sqrt{AB}). \tag{7}
\]
Alternatively, fix \(A,B,C\), all the \(e_i\), and the entry in
the position of \(C\). Any three entries at positions \(i<j<l\) satisfy
\((l-j)q_i+(j-i)q_l=(l-i)q_j\).
This gives a weighted sum or difference for the other two powerful
parts with nonzero target and polynomially bounded coefficients.
The weighted pointwise bound gives \(O_\varepsilon(X^\varepsilon)\) completions, since
the fourth entry is determined. There are \(O(ABC)\) choices for
the three factors and \(O(\sqrt{H/C})\) for the specified entry, giving
\[
 O_\varepsilon(X^\varepsilon\sqrt H AB\sqrt C). \tag{8}
\]

### Choosing part of the radical

Put \(Z=X^{1/11}\). Write \(a,b,c,d,h\) for the logarithms to base
\(Z\) of \(A,B,C,W,H\), respectively. Thus
\[
 0\le a\le b\le c\le d\le h,\quad
 2\sigma=a+b+c+d,\quad h+4\sigma\le11. \tag{9}
\]
The three direct counts have exponents in base \(Z\), apart from
arbitrarily small losses, given by
\[
 2\sigma,\qquad h+(a+b)/2,\qquad h/2+a+b+c/2. \tag{10}
\]

For each position with \(s_i=Z^j\) assign the weights \(j\) and
\(t_j=(h-j)/2\) to \(s_i\) and \(\operatorname{rad}(h_i)\), respectively.
The second is an upper bound on the logarithm since
\(\operatorname{rad}(h_i)\le\sqrt{h_i}\le\sqrt{H/s_i}\). The eight weights total
\(2h+\sigma\). Select any subset of the eight positions in this list,
counting ties separately. Let \(T\) be its total weight and \(E\)
the radical of the product of the selected factors. Then
\[
 E\mid P,\qquad E\le Z^T,\qquad
 P/E\le 6 Z^{2h+\sigma-T}=6H^2 Z^{\sigma-T}. \tag{11}
\]
The last bound uses the omitted factors. Every prime of \(P/E\)
above 3 divides one of them, even if different factors share primes.
Thus an upper bound on a selected factor need never be reversed.

**Selection lemma.** Assume (9) and let \(g>0\). If the three exponents
in (10) all exceed \(3+4g\), some selection satisfies
\(\sigma+g<T\le3+4g\).

**Proof.** Put \(T_1=d+t_d\), \(T_2=T_1+t_c\), \(T_3=T_2+t_b\) and
\(T_4=T_3+t_a\). We use these four sums and \(a+b+c,d,d+b,t_a\).

First suppose \(\sigma<2\). Then \(2\sigma>3+4g\) gives \(h<5\)
and \(g<1/4\). If \(d<\sigma-g\), take
\(a+b+c=2\sigma-d\le3\sigma/2\), since \(d\ge\sigma/2\).
If \(d>\sigma+g\), take \(d\), since
\(3+4g<h/2+a+b+c/2\le11/2-d\).

It remains that \(|d-\sigma|\le g\). If \(b>2g\), take \(d+b\),
which is at most \(\sigma+d/2<3+g/2\) by \(2b\le2\sigma-d\).
Otherwise \(a\le b\le2g\), so the second exponent gives \(h>3+2g\).
Take \(t_a\) if it exceeds \(\sigma+g\), since \(t_a<5/2\).
If it does not, then \(h\le2\sigma+4g\), and
\[
 \sigma+g<(3+\sigma+g)/2<T_1=(h+d)/2
 \le(3\sigma+5g)/2<3+4g .
\]

Now suppose \(\sigma\ge2\). Then \(h\le3\). Since \(a+b\le\sigma\),
we have \(3+4g-\sigma/2<h\le11-4\sigma\), so \(\sigma<16/7\).
The nondecreasing list \(T_1,\ldots,T_4\) ends above the threshold, as
\[
 T_4-\sigma=d+2h-2\sigma>6+8g-5\sigma/2>g .
\]
Use the first term above \(\sigma+g\). We check its upper bound.

If it is \(T_1\), use \(T_1\le h\le3\).
If \(T_1\le\sigma+g\), then \(d\le2\sigma+2g-h\) and
\(c\ge(2\sigma-d)/3\ge(h-2g)/3\). Thus
\[
 T_2\le\sigma+h/3+4g/3\le(11-\sigma+4g)/3\le3+4g .
\]
If \(T_2\le\sigma+g\), then \(h\le T_2\le\sigma+g\), hence
\(5(\sigma+h)\le22+3g\). Since \(b\ge(a+b)/2>3+4g-h\),
\[
 T_3<\sigma+h-3/2-g\le29/10-2g/5 .
\]
Finally if \(T_3=(3h+2d+a-2\sigma)/2\le\sigma+g\),
use \(3d\ge2\sigma-a\) to get \(9h+a\le8\sigma+6g\).
Thus \(4h+3\sigma\le59/4+8g/3\), using \(h\le(8\sigma+6g)/9\)
for \(\sigma\le9/4\) and \(h\le11-4\sigma\) otherwise.
Also \(3b\le2\sigma-a\), so the second exponent gives
\(a>9+12g-3h-\sigma\). Consequently
\[
 T_4\le\sigma+g+(h-a)/2
 <(4h+3\sigma-9)/2-5g\le23/8-11g/3 .
\]

### Proof of (2)

Fix \(0<g<1/4\). If any progression in a box has a direct exponent
at most \(3+4g\), use that bound for the whole box. Otherwise apply
the selection lemma separately to each progression. By
(11), for sufficiently large \(X\),
\[
 E\le Z^{3+4g},\qquad P/E\le 6H^2 X^{-g/11}\le H^{2-g/22},
\]
since \(H\le X\). The shared divisor bound (4) gives \(O_g(1)\) progressions
per integer \(E\), across all remaining boxes. Summing over \(E\)
and taking \(g\) and the internal losses sufficiently small to absorb
the logarithms proves the theorem.

At \(a=b=c=d=1,\ h=3\) the direct exponents are all 4 and
\(\sigma=2\). Every weight is 1, so a selection above \(\sigma\)
costs at least 3. This limits the argument with these eight weights.
It gives no lower bound for the number of progressions.

The [Lean supplement](formal/powerful-progressions/README.md) checks
the selection lemma over the reals (\(u\) there denotes \(\sigma\)),
the common multiplier criterion, the two polynomial identities and
the weighted pair estimate. The four-term radical application, elliptic
estimate, passage from weights to counts and summation are written proofs.
