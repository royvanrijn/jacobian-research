# Counting arithmetic progressions of powerful numbers

Let \(A_k(X)\) count \(a,d\in\mathbb Z_{>0}\) with \(a+(k-1)d\le X\)
and every \(a+id\), \(0\le i<k\), powerful. This means no prime occurs
to exponent one. We include 1. For each fixed \(k\ge4\) and every
\(\varepsilon>0\),
\[
 A_k(X)=C_k X^{1/2}-B_k X^{1/3}
         +O_{k,\varepsilon}(X^{2999/11000+\varepsilon}),\qquad C_k,B_k>0. \tag{1}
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
 F_4(X)\ll_\varepsilon X^{2999/11000+\varepsilon}. \tag{2}
\]
It follows that
\[
 C_k=\sum_q K_{D_k(q)}L_k(q)^{-1/2},\qquad
 B_k=-\sum_q J_{D_k(q)}L_k(q)^{-1/3}. \tag{3}
\]
Indeed on \(T\le L_k<2T\) the sum of \(D_k^\eta\) is
\(O_\eta(T^{2999/11000+3\eta/2})\) by (2). Take \(3\eta/2<\min(\varepsilon,2003/33000)\).
For either \(s=1/2,1/3\), summing this bound times \((X/T)^s\)
above \(X\) costs \(O_\varepsilon(X^{2999/11000+\varepsilon})\).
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

**Selection lemma.** Assume (9) and suppose the three exponents in
(10) exceed \(2.999\). Either there is a selection with
\(\sigma+0.001<T\le2.999\), or
\[
 0.997\le a\le d\le1.002,\qquad 2.998\le h\le3.002.
\]

**Proof.** Suppose every sum tested is either low, meaning at most
\(\sigma+0.001\), or high, meaning greater than \(2.999\).
Put \(T_1=d+t_d\), \(T_2=T_1+t_c\), \(T_3=T_2+t_b\) and
\(T_4=T_3+t_a\). The other tests are \(d,a+b+c,d+b,t_a\).
The third direct exponent is at most \(11/2-d\), so \(d<2.501\)
and \(d\) is low. Since \(a+b\le\sigma\), the second exponent gives
\(2.999-\sigma/2<h\le11-4\sigma\), hence \(\sigma<2.287\).

If \(\sigma<1.997\), then \(a+b+c\le3\sigma/2\) and
\(d+b\le\sigma+d/2\) are low. Thus \(d\ge\sigma-0.001\) and
\(b\le0.002\). The second exponent gives \(h>2.997\).
As \(2\sigma>2.999\), we have \(h<5.002\), so \(t_a\) is low and
\(h\le2\sigma+0.004\). This gives
\[
 \sigma+0.001<(2.996+\sigma)/2<T_1
 \le(3\sigma+0.005)/2<2.999,
\]
a contradiction. Hence \(\sigma\ge1.997\), \(h\le3.012\), and
\(T_1=(h+d)/2\) is low. In contrast
\(T_4-\sigma=d+2h-2\sigma>5.998-5\sigma/2>0.001\),
so \(T_4\) is high.

If \(T_3=(3h+2d+a-2\sigma)/2\) were low, then \(3d\ge2\sigma-a\)
would give \(9h+a\le8\sigma+0.006\). Hence \(4h+3\sigma<14.753\),
using this bound up to \(\sigma=9/4\) and \(h\le11-4\sigma\) above it.
By \(3b\le2\sigma-a\) and the second exponent, \(a>8.997-3h-\sigma\).
Thus \(T_4\le\sigma+0.001+(h-a)/2<2.88\), impossible.
So \(T_3\) is high. If \(T_2=h+(d-c)/2\) were low, then
\(h\le\sigma+0.001\), giving \(5(\sigma+h)\le22.003\).
Since \(b>2.999-h\), this gives \(T_3<\sigma+h-1.498<2.903\).
Therefore \(T_2\) is high too.

Now \(d\le2\sigma+0.002-h\) and \(3c\ge2\sigma-d\) imply
\(2.999<T_2\le(11-\sigma+0.004)/3\), so \(\sigma<2.007\).
The high value of \(T_2\) also gives
\(h>3(2.999-\sigma)-0.004>2.972\). Thus \(d<1.044\).
Consequently \(a+b+c\) is high and \(d+b\) is low.
The latter gives \((d-c)+(b-a)\le0.002\), so \(h>2.998\).
Now \(\sigma<2.0005\), whence \(d=2\sigma-(a+b+c)<1.002\)
and \(2.999<a+b+c\le2a+0.002+d\) gives \(a>0.997\).
Finally \(T_1\) low and \(d\ge\sigma/2\) give
\(h\le\min(1.5\sigma+0.002,11-4\sigma)\le3.002\).

### The remaining range

If an exponent in (10) is at most \(2.999\) anywhere
in a box, use that count throughout the box. In the other boxes,
whenever the selection in the selection lemma exists,
(11) gives \(E\le Z^{2.999}\) and
\(P/E\le6H^2 Z^{-0.001}\). The shared divisor bound (4) bounds the number
per \(E\) by a constant, since \(H\le Z^{11}\) and \(Z\) is large.

At \(a=b=c=d=1,\ h=3\), all three direct exponents are 4 and
\(\sigma=2\). Every weight is 1. We now use the square divisors
of the entries to deal with the entire remaining neighborhood.
Write
\[
 q_i=f_i r_i^2,\qquad f_i=e_i s_i y_i,\qquad r_i=x_i y_i,
 \qquad B=Z^{1.005}.
\]
Thus \(f_i\) is squarefree. If \(Y>Z^{0.002}\), take \(E=CW\)
in (6). Since \(CW\ge\sqrt S\), we have
\(P/E\ll H^2 Z^{-0.001}\). The same holds if any \(r_i<Z^{0.99}\).
Indeed \(P\le6S\prod r_i\) and \(r_j\le\sqrt{H/s_j}\), with
\(\sqrt{H/s_i}\ge Z^{0.998}\) at the small factor.
In either case \(E\le Z^{2.004}\). This leaves only
\[
 Z^{2.998}\le H\le Z^{3.002},\qquad
 f_i\le B,\qquad Z^{0.99}\le r_i\le B\quad(0\le i\le3), \tag{12}
\]
since \(f_i\le6Z^{1.004}\) for the remaining progressions.

## Matching square divisors

The count in (12) is \(O_\varepsilon(Z^{2.99+\varepsilon})\), even
if the restrictions on the \(s_i\) and on the least multiple are now
dropped. Retain the reduced positive increasing progression and
\(q_i=f_i r_i^2\) with \(f_i\) squarefree. The
[full proof in Section 5](../../unpublished/powerful-progressions/paper.pdf#page=6)
includes the determinant and the separate curve cases. Here are the
bounds and the mechanism for passing from pairs back to progressions.

Group by \(n=q_0\). There are at most \(B^2\) rows. At fixed \(n\),
specifying either \(r_i\) or \(f_i\) for any \(1\le i\le3\) leaves
\(O(1)\) choices by (4). In fact fix any one entry and one factor
of a different entry. The omitted radical is at most \(B^5<H^{1.8}\).
Thus each row and each fibre of one entry have size \(O(B)\).

**Matches.** For fixed \(i,n,n'\) match a pair of rows at \(r_i=r'_i=r\).
The pairs \(U=q_i,V=q'_i\) lie on a nonzero polynomial of bounded degree
and coefficient height \(Z^{O(1)}\). Take eight matches with repetitions.
Apply the [joint radical estimate](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate)
to the sixteen reduced triples in (5), with tolerance \(1/100\).
The two fixed entries cost \(B^4\) once, the twelve other factors per
match cost \(B^{11}\) by the equality of the two roots, and the extra
quadratics cost \(O(Z^{4\cdot3.002})\) per match. Hence the radical
exponent is at most \(188.524+o(1)<0.99\cdot16\cdot4\cdot2.998\).
The exceptional polynomial vanishes on the eighth Cartesian power
after substitution. Each fraction is nonconstant in its own entry.
Specialize pairs one at a time until no specialization preserves a
nonzero polynomial, then take a nonzero coefficient in the other
variables. This gives the claimed plane curve.

**The cubic estimate.** On an absolutely irreducible cubic through
the origin smooth there, of the indicated coefficient height, the
number of points \(U,V\le Z^{3.002}\) with a common square divisor
\(r^2\), \(Z^{0.99}\le r\le B\), is \(O(Z^{0.85})\).
[The determinant proof](../../unpublished/powerful-progressions/paper.pdf#page=7)
uses the monomials of degrees 10 through 20 on the curve. Their
successive ranks are 11 and then \(3l-10\) for \(11\le l\le20\).
The basis has 50 elements with degree sum 674. Dividing evaluation
rows by \(r^{20}\) preserves integrality and reduces the size exponent
to \(3.002\cdot674-990=1033.348\), below \(0.85\binom{50}{2}\).
At a nonsingular residue modulo \(p\asymp Z^{0.85}\) prime to the
chosen roots, the determinant is divisible by \(p^{1225}\), hence
zero. Bézout bounds each class. Boundedly many primes suffice by
the height bound on the derivatives, with singular points handled
separately.

**Counting the matches.** Call a point \((r_i,f_i)\) rich if a line
through it contains at least \(Z^{0.9}\) such points in its row.
Let \(m_r\) count progressions with \(r_i=r\) whose point is not rich.
Then
\[
 \sum_r m_r^2\ll_\varepsilon B^5 Z^{-0.05}+Z^{0.1}B^4+
 B^4 Z^{0.95+\varepsilon}\ll_\varepsilon Z^{4.975+\varepsilon}.
 \tag{13}
\]
To see the separation, put \(f_i=wz,f'_i=wz'\) with \((z,z')=1\).
The first term includes \(w>Z^{0.05}\), by the divisor sum over \(w\)
and the two completion bounds. On a line through the origin the ratio
\(z:z'\) is fixed. For \(\max(z,z')>Z^{0.05}\) the \(O(BZ^{-0.05})\)
choices of \(w\) per row pair also fit in the first term. For smaller
ratios enumerate \(z,z',w,r\) and both completions globally, giving
the second term.

For the other components use
[Bombieri and Pila, Theorem 5](sources/bombieri-pila-arcs-ovals-1989.pdf#page=17)
in degree at least four, the constant term divisibility \(r^2\mid F(0,0)\)
if nonzero, and the cubic estimate above. The remaining forms are
\(G_D+G_{D-1}\), \(D=2,3\), with no common projective zero of the
homogeneous parts. Then \(wr^2G_D(z,z')=-G_{D-1}(z,z')\), so the
nonzero value of \(G_D\) divides a fixed resultant of polynomial
height. For each of its \(Z^{o(1)}\) values and each \(w\le Z^{0.05}\),
nonlinear components cost \(O_\varepsilon(B^{1/2+\varepsilon})\).
On a line, parameterize by one coordinate \(v\), leaving \(r^2=Q(v)\)
of degree at most two. The same bound handles nonlinear components
again. A line maps to a line or point in \((r,f_i)\), with at most
\(O(Z^{0.9})\) matches having first point not rich. This gives the
third term. See [Sections 5.3 and 5.4](../../unpublished/powerful-progressions/paper.pdf#page=8)
for the component and multiplicity details.

By Cauchy–Schwarz, (13) costs \(O_\varepsilon(Z^{2.99+\varepsilon})\)
at each index. For progressions rich at all three indices there are
\(O(B/Z^{0.9})\) lines per row per index by pairwise intersections.
Fixing the lines gives \(q_i=P_i(r_i)\) for cubics with a double
or triple zero at zero. The two equations
\(P_j(r_j)=jP_1(r_1)+(1-j)n\), \(j=2,3\), cannot both have linear
components. They would give three distinct critical values
\(0,n/2,2n/3\) of \(P_1\). Bombieri and Pila on the equation without
a line now costs \(O_\varepsilon(B^{1/2+\varepsilon})\) per choice.
This gives \(O_\varepsilon(Z^{2.828+\varepsilon})\) in total.

Combining (12) with the direct and shared-divisor counts gives (2),
since \(Z^{2.999}=X^{2999/11000}\). The factor \(1/11000\) saved in
the exponent uses a neighborhood of the balanced point. The numerical
cutoffs have not been optimized.

The [Lean supplement](formal/powerful-progressions/README.md) checks
the selection lemma with its balanced alternative (\(u\) denotes
\(\sigma\)), the common multiplier criterion, the two polynomial
identities and the weighted pair estimate. The four-term radical
application, elliptic estimate, matching and determinant arguments
and analytic summations are written proofs.
