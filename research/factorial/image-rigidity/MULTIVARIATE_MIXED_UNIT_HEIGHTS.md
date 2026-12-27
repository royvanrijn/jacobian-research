# An increasing unit and two decreasing units at arbitrary heights

**Theorem.** In any finite dimension take two distinct nonnegative
integer exponent columns. Delete equal rows and allow simultaneous
column reversal. Suppose the only private row is \((1,0)\), there
is one increasing shared row \((L,L+1)\), and the decreasing shared
rows have total gap two. Then for every positive integer \(n\)
the two ordinary factorial moments at orders \(n,n+1\) have no
common projective zero over any characteristic-zero field.

Thus the decreasing rows may be \((H,H-2)\) for any \(H\ge3\)
or \((a,a-1),(b,b-1)\) for any \(2\le a\le b\). In the first
case the polynomial after dropping equal rows has the form
\(x^L y^{H-2}(c u y^2+c' x)\). The heights can vary independently.
[Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956#page=10)
give a bivariate reduction and special profiles. Here there are
three or four variables, with shared changes in both directions.

The [previous comparison](MULTIVARIATE_UNEQUAL_DECREASES.md)
settles \(L=1\). For larger \(L\) the multiplier relating the
orders acquires several poles on the negative axis. We give two
ways to control them. When the positive poles dominate in power
sums, a logarithmic derivative bounds the index after which the
sign is fixed. Otherwise each step of the moment recurrence removes
one negative pole. We estimate the coefficients after all these
steps by divided differences. Both arguments leave finite comparisons
proved by the [interval checker](verify_multivariate_mixed_unit_heights.py).

## Set-up and bounds for a possible root

Write the decreasing rows as \((h,h-d)\), with products taken
over the list including repetitions. Write \(p\ge q\) for the
two numbers \(d/h\), each repeated \(d\) times. Put
\[
 m=n+1,\qquad e=1/m,\qquad z=1/L,\qquad
 g=\prod_{h,d}\prod_{l=0}^{d-1}(mh-l)^{-1}.
\]
Assume \(L\ge2,\ n\ge14,\ 1/(L+1)+p+q>1/2\) by the previous
comparison, the [short-order theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md)
and the [finite velocity theorem](MULTIVARIATE_PRIVATE_ONE_FINITE_VELOCITY.md).
Equal rows give nonzero factors, and the projective endpoints
have nonzero moments. It suffices to prove complex coprimality since
the normalized polynomials have rational coefficients. Cancellation
of the private factorial gives
\[
 P_j(s)=\sum_{k=0}^j
 \frac{(jL+1)_k s^k}{k!\prod_{h,d}(jh)^{\underline{dk}}}
\]
with rising factorial above and falling factorials below. A real
common root is impossible by integration of the even power against
the product of unit exponential densities.

Let \(r\) be the modulus of a hypothetical common root of the
reversals, and \(R=r/(gL)\). We use
\[
 R_-\le R\le R_+,\qquad R_+=\frac{4(1+z)}{(1-p)(1-q)},\quad
 R_-=\min_{1\le i\le32}
 \frac{z+32/i}{\prod_{v=p,q}(1-e(1-v)-(1-e)v(i-1)/32)} .       \tag{1}
\]
Indeed the successive coefficient ratio bound for \(P_n\) in
[the reciprocal test](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#normalization-and-radius)
at \(t=(k+1)/n\) gives the minimum of
\[
 (z+1/t)\prod_{h,d}\prod_{l<d}
       \frac{h-le}{h-le-e(h-d)-d(1-e)t}.
\]
Dropping \(le\) from both parts of each fraction can only decrease
the expression. Bound the numerator and denominator separately
on each of the 32 equal subintervals.

For the other direction use the binomial-basis product argument
of [the uniform root annulus, (1)](MULTIVARIATE_UNIFORM_ROOT_ANNULUS.md#product-radii-with-both-orientations)
at order \(m\). Use its shared row bounds \(m(L+1)\) and
\(\prod_{l=1}^d(m(h-d)+l)^{-1}\), but sharpen the private factor
to \(4/m\). Its polynomial is \(\sum_{k=0}^m s^k/k!\). For
\(|s|\le m/4\) the omitted exponential tail has modulus at most
\((4/3)(m/4)^{m+1}/(m+1)!<\exp(-m/4)\), by
\(k!\ge(k/\exp(1))^k\) and \(\exp(5/4)<7/2\).
This gives (1) on multiplying.

## Moving the starting point of the sign test

Set
\[
 \begin{split}
 D(x)&=\prod_{h,d}\prod_{l=0}^{h-1}(1-dx/(h-le))^{-1},
 &A(x)&=\prod_{h,d}\prod_{l=0}^{d-1}(1-dx/(h-le))^{-1},\\
 I_j(x)&=\prod_{l=0}^{L-j-1}(1+x/(L-le)),\quad 0\le j\le L,
 &Y(x)&=D(x)/I_0(x),\\
 E F(x)&=A(x)(1+z(x+e))\frac{F(x+e)-F(0)}{x+e},
 &J_j&=E^j Y .
 \end{split}                                                    \tag{2}
\]
All indices \(l\) start at zero unless otherwise indicated.
The ratio of lower to upper coefficients at \(k\le n\) is
\(Y(ek)\), by moving the factorials through one order.
For \(u_k=[s^k]P_m\) we have
\((k+1)u_{k+1}=G(k)u_k\), with
\(G(w)=g(mL+1+w)A(ew)\).

Here is a useful sufficient condition. Call a list separated
if no strictly positive entry precedes a strictly negative one.
Take \(0\le j\le n-1\). Suppose
* \(J_t(0)>0\) for \(0\le t\le j\), and the Taylor coefficients
  of \(J_j\) are strictly positive.
* The list of \(J_{t+1}(0)-R J_t(0)\) for \(0\le t<j\), followed
  by the Taylor coefficients of \(J_{j+1}-R J_j\), is separated.

The Taylor expansions are at zero, or, if \(j=0\), may be
in \(x+e\). They must converge absolutely at the required grid
points. Under these conditions there is no such common root.

Indeed let \(W=\operatorname{diag}(0,\ldots,n)+S^t\) for the unit
lower shift \(S\), \(M=SG(W)/(gL)\), and \(b_0\) the first coordinate
vector. As in the [reciprocal matrix argument](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#a-matrix-that-preserves-the-order-of-the-signs),
\[
 \frac{[s^{t+i}](P_n/P_m)}{(gL)^{t+i}}
    =b_0^{\mathsf T} J_t(eW) M^i b_0,\qquad t+i\le n .                  \tag{3}
\]
For \(t=0\) use the falling factorial eigenvectors at \(0,\ldots,n\).
In detail, if \(v(k)_i=k^{\underline i}\), then
\(Wv(k)=kv(k)\) and \(v(k+1)=b_0+(k+1)S v(k)\).
Thus \((I-sgLM)\sum_{k=0}^n u_k v(k)s^k=b_0P_m(s)\)
modulo \(s^{n+1}\). Apply \(b_0^{\mathsf T}Y(eW)\) after inversion.
Multiplying the first row of \(F(eW)\) by \(M\) gives the first
row of \((EF)(eW)\) through column \(n-1\). In fact \(S\)
drops the entry at node zero, adjoining zero and shifting
the other nodes by one, and \(G(w)/(gL(w+1))\) supplies the
factor in (2). Each further step shortens the valid prefix by
one. The support of \(M^i b_0\) ends at \(i\), with positive
entry there, proving (3).

Both the matrix of first rows of powers of \(eW\) (or \(e(W+I)\))
and the matrix of columns \(M^i b_0\) are totally nonnegative
by the same argument. The factors of \(G(W)\) are a positive
scalar, a nonnegative bidiagonal and inverses of upper bidiagonals
with positive diagonal and nonpositive off-diagonal. Thus (3)
gives positivity and separation for the corresponding coefficients
and differences, by the two-row minors and passage from finite sums. In detail the
later differences after removing the positive powers of \(gL\)
are the first row of \((J_{j+1}-R J_j)(eW)\) applied to
\(M^i b_0\) for \(0\le i<n-j\). Only columns through \(n-j-1\)
are used. For the coefficients themselves, strict positivity
follows from the term of Taylor
degree \(i\) in column \(i\) and the positive last entry of
\(M^i b_0\).
For the prefix, if there has already been a positive difference,
all the Taylor differences are nonnegative. It follows that
\(r^{-i}[s^i](P_n/P_m)\) through \(n\) is positive and decreases
then increases weakly, contrary to the
[conjugate pair test](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#a-test-at-the-modulus-of-a-root).

## First comparison by a logarithmic derivative

Use \(j=0\). For the first decreasing block write \(a=h\)
(including \(a=H\) if \(d=2\)). Put
\(\rho=d/(a-(a-1-d)e)\) for this block, and \(t=\rho(x+e)\).
Let \(\alpha\) consist of all \(d/(h+(d-l)e)\), \(0\le l<h\),
and \(\nu\) of \(1/(L-le)\), \(1\le l\le L\).
The largest \(\alpha\) is \(\rho\). Write
\[
 Y(x)=Y(-e) B(t),\qquad \log B(t)=\sum_{i\ge1} k_i t^i/i,\quad
 k_i=\sum_\alpha(\alpha/\rho)^i+\sum_\nu(-\nu/\rho)^i .
\]
This comparison is used when \(w=p/(1+p/15)\), \(v=15/(14L)\)
satisfy \(w\ge v\) and either
\[
 (a-1)w^3\ge Lv^3,\quad\text{or}\quad
 (a-1)w^5\ge Lv^5,\quad (a-1)w^3+b/(b+1/15)^3\ge Lv^3          \tag{4}
\]
where the second option requires a second decreasing block of
height \(b\). Then \(k_i\ge1\). For odd \(i\ge3\) set aside the
largest pole and apply (4) to the remaining first block, using
the second block at \(i=3\) if needed. Even powers are immediate,
and \(\rho k_1\ge 2/(1+p/15)-15/14>\rho\).
Consequently \(y_i=[t^i]B(t)\) start at one and are nondecreasing,
by the logarithm of \((1-t)B(t)\).

Let \(C\) be the product of \((1-\alpha t/\rho)^{-1}\) for
\(l<d\) only. Put
\[
 \begin{split}
 P(t)&=(1+zt/((1-e)\rho))
        \prod_{h,d}\prod_{l<d}\left(1-\frac{dt}{\rho(h-(h-d+l)e)}\right)^{-1},
 \qquad V(t)=B(t)P(t)-(1+zt/\rho)C(t),\\
 c&=\frac{Y(-e)}{A(-e)}
   =\frac1{1-e}\prod_{h,d}\prod_{l<d}\frac{h-(h-d+l)e}{h-le}.
 \end{split}
\]
Shifting the decreasing factors by \(d\) and the increasing factors
by one in (2) gives \(J_1(x)=A(-e)\rho V(t)/t\).
The series used here converge on the grid, since the unscaled
weights are at most \(5/7\) and \(x+e\le1\).
We compare \(f_i=\rho [t^{i+1}]V/y_i\) to \(cR\).

Write \(\pi_j=[t^j]P\), \(K_i=\sum_\alpha(\alpha/\rho)^i+
\sum_\nu(\nu/\rho)^i\). Then \(K_i\) is nonincreasing,
\(\pi_j\) is nondecreasing since a reciprocal weight is at least
one, and \(P\) dominates \((1+zt/\rho)C\) coefficientwise.
For any integer \(s\ge1\) and \(i\ge s\),
\[
 f_i\ge \rho \pi_{s+1}\left(\frac{i-\sum_{j<s,\ j\ge1}K_j}{K_s}-1\right).
                                                                    \tag{5}
\]
Indeed \(i y_i=\sum_{j=1}^i k_j y_{i-j}\).
Use \(y_{i-j}\le y_i\) for \(j<s\), then \(k_j\le K_s\) for
\(j\ge s\), discarding the last \(y_0\le y_i\) in the resulting
lower bound on the sum. The terms \(s\le j<i\) in the convolution
for \([t^{i+1}]V\) suffice. The checker uses (5) to put the entire
tail at or above \(cR_+\). Before this cutoff it checks positivity
and at each adjacent pair either strict increase or that both
terms already exceed \(cR_+\). This suffices in (3).

## Removing the negative poles

On the remaining blocks \(2\le L\le5\). Use (3) at \(j=L\)
and expand in \(x\). Write \(c_0=1,\ c_j/c_{j-1}=1-(L-j)e/L\)
for \(1\le j\le L\). Define \(T_0=D\) and for \(0\le j\le L\)
\[
 T_{j+1}(x)= A(x)
   \frac{T_j(x+e)-T_j(0)I_j(x+e)}{x+e}.
\]
Then
\[
 J_j=c_j T_j/I_j\quad(0\le j\le L),\qquad
 J_{L+1}=c_L(1+z(x+e))T_{L+1}.
\]
Indeed \(1+z(x+e)\) cancels the first factor of \(I_j(x+e)\)
at each step with \(j<L\), and the rest shift down one place.
Division by \(x+e\) is removable. Put
\[
 \begin{split}
 Z_j(x)&=\prod_{l=1}^j(x+le),\qquad
 A_j(x)=\prod_{l=0}^{j-1}A(x+le),\qquad D_j(x)=A_j(x)D(x+je),\\
 Q_{j,s}(x)&=T_{j-s}(0) I_{j-s}(x+se) Z_{j-s}(x+se),\\
 B_j(x)&=\sum_{s=1}^j Q_{j,s}(x) A_s(x).
 \end{split}
\]
Expansion of the recurrence gives
\[
                    Z_j T_j=D_j-B_j.                            \tag{6}
\]
Here \(Q_{j,s}\) has degree \(L\) and nonnegative coefficients
once \(T_{j-s}(0)>0\) is established. We check the constants
successively, so only previously checked signs are used.
In \(D_j\) the reciprocal weights for each block are
\(d/(h-le)\), \(0\le l<h+jd\), with total constant
\[
 D_j(0)=\prod_{h,d}\prod_{l=0}^{jd-1}
         \frac{h-(l\bmod d)e}{h-(h+l)e}.
\]
The largest weight \(\rho_j=d/(a-(a+jd-1)e)\) is from the first
block. Through \(j=L+1\le6\) it is at most \(30/31\).
Thus the Taylor series after removing the negative poles converge
at all required nodes.

### A bound for the quotient in (6)

Let \(d_{j,k}=[x^k]D_j\), \(b_{j,k}=[x^k]B_j\).
For \(i\ge L,\ k=i+j\), we have
\[
 \exp\left(-\frac{ej(j+1)}2\frac{d_{j,k+1}}{d_{j,k}}\right)d_{j,k}
       - b_{j,k}
 \ \le\ [x^i]T_j\ \le\ d_{j,k}.                                \tag{7}
\]
Indeed the coefficient in the middle is the divided difference of
\(D_j-B_j\) at \(i+1\) copies of zero and \(-e,\ldots,-je\).
To see this, divide out one factor \(x+le\) at a time, using
the zero at \(-le\) and the recursive definition of divided
differences. Repeated nodes use normalized derivatives. For a
monomial \(x^t\) multiplying \(A_s\), delete \(t\) zero nodes
from the divided difference by the same rule, since \(t\le L\).
What remains is nonnegative and at most its value with every
node zero, namely \([x^{k-t}]A_s\).

Here are details of this last bound and of the lower estimate.
For a positive constant times a product of positive reciprocal
factors \(F\), its divided difference on \(k+1\) nodes is the
average of \(F^{(k)}(\sum u_l x_l)/k!\) on the uniform simplex
\(\sum u_l=1,\ u_l\ge0\). This is the Genocchi–Hermite formula
[de Boor, (52)](https://arxiv.org/pdf/math/0502036#page=19).
In this application it follows directly on monomials. The divided
difference of degree \(k+t\) is the complete homogeneous polynomial
of degree \(t\) in the nodes, by the recursion applied to
\((1-sx)^{-1}\). The integral agrees by
\(\mathbb E\prod u_l^{m_l}=k!\prod m_l!/(k+\sum m_l)!\)
from repeated integration, and the Taylor series converge
absolutely with their derivatives on the node interval.
This proves the upper and positivity bounds since the derivatives
are positive and increasing there. Also \(F^{(k)}\) is log convex,
being the Laplace integral of a positive measure with argument
\(-x\). Indeed \(F/F(0)\) is the moment generating function of a
sum of independent exponentials with means the reciprocal weights.
The tangent bound for the logarithm of the derivative
\[
 F^{(k)}(x)\ge F^{(k)}(0)
    \exp\big(x F^{(k+1)}(0)/F^{(k)}(0)\big)
\]
and Jensen's inequality give the claimed lower bound for \(D_j\).
The average argument is \(-ej(j+1)/(2(k+1))\).
This proves (7). With just the first \(l\le j\) factors removed
from (6), the same reasoning puts the coefficient of index \(i\ge L\)
in \([-b_{j,i+l},d_{j,i+l}]\).

For \(j=L,L+1\) define
\[
 \epsilon_{j,k}
   =\left(\sum_{s=1}^j Q_{j,s}(1/p)\right)
                      \frac{[x^k]A_j}{d_{j,k}},\qquad
 \eta_{j,k}=\exp\left(-\frac{ej(j+1)}2\frac{d_{j,k+1}}{d_{j,k}}\right)
                           -\epsilon_{j,k}.
\]
We have \(b_{j,k}/d_{j,k}\le\epsilon_{j,k}\), since \(A_j\)
dominates \(A_s\) coefficientwise and includes a reciprocal of
weight \(p\). The sequence \(\eta_{j,k}\) is nondecreasing.
Indeed coefficients of any such reciprocal product are log concave,
and the ratio of the coefficients after adding factors to those
before is nondecreasing, by convolution with the earlier ratios
as in the [complete homogeneous comparison](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#comparing-complete-homogeneous-coefficients).
Apply this to \(A_j,D_j\) and also to \(D_L,D_{L+1}\) whose
weight lists are nested.

Consequently, for a cutoff \(i\ge L+1\), set \(k=i+L\).
The three conditions
\[
 \eta_{L,k}>0,\quad\eta_{L+1,k}>0,\quad
 ((1+ze)\rho_{L+1}+z)\eta_{L+1,k}
                         \frac{d_{L+1,k}}{d_{L,k}}>R_+           \tag{8}
\]
suffice for all indices from \(i\) on. In fact (7) gives positive
coefficients of \(T_L\), and for the numerator
\((1+z(x+e))T_{L+1}\) we use indices \(i,i-1\) with
\(d_{L+1,k+1}\ge\rho_{L+1}d_{L+1,k}\).
This gives a ratio to the coefficient of \(T_L\) exceeding \(R_+\).

Before the cutoff the checker takes the list
\[
 \left(\frac{c_j T_j(0)}{c_{j-1}T_{j-1}(0)}\right)_{1\le j\le L},
 \qquad
 \left(\frac{[x^i](1+z(x+e))T_{L+1}}{[x^i]T_L}\right)_{i\ge0}.   \tag{9}
\]
It verifies positivity of the numerator and denominator of each
ratio, and for each adjacent pair that the earlier is below
\(R_-\), the later exceeds \(R_+\), or the later is larger.
These alternatives give the required separation in (3).

## Verification of the finite inequalities

The checker uses CPython 3.12 and python-flint 0.9.0 with 100-bit
Arb enclosures and rational interval endpoints. Its indices and
cutoffs are generated by the following rules.

* Since \(1/(L+1)\le1/3\), the strict curvature inequality forces
  \(H<24\) or \(a<12\). Treat \(L,b<16\) individually and each
  larger height by its reciprocal in \([0,1/16]\). For \(2\le L\le5\)
  if the curvature inequality already bounds \(b\) from above,
  enumerate its allowed values individually. Test the
  curvature inequality at the smallest heights of the block.
  Condition (4) uses the smallest \(L\) in the block, since
  \(Lv^j\) decreases for \(j>1\). Its second option uses a known
  \(b\). The checker requires \(L\le5\) whenever (4) is unused.
* Start with \(0\le e\le1/15\). If a comparison is inconclusive,
  bisect the longest of the varying intervals for \(e,z,1/b\),
  counting the last two widths twice. Intersect each half with
  the closed hull of the reciprocals of positive integers in it,
  discarding empty halves. Integer ceiling and floor give these
  endpoints. This covers all allowed orders and heights. Every
  retained child must pass.
* For (5) use the logarithm with coefficients \((k_j-1)/j\)
  for \((1-t)B\). For any logarithm with coefficients \(s_j/j\)
  the exponential coefficients satisfy
  \(i y_i=\sum_{j=1}^i s_j y_{i-j}\). Accumulate the first
  differences to obtain \(B\). Plain geometric convolutions give
  \(P,BP,(1+zt/\rho)C\). At \(s\) take the ceiling of the upper
  bound on \(\sum_{j<s,\ j\ge1}K_j+K_s(1+cR_+/(\rho\pi_{s+1}))\)
  as a possible cutoff. Comparisons before it use cross products,
  evaluated with first differences to reduce interval widths.
* For (6) use \(t=\rho_j x\), evaluating both a series and its
  first differences by removing the leading geometric factor of
  \(D_j\). After division by \(x+le\), the coefficients \(v_i\)
  of the new series satisfy \(v_i=\rho_j(u_{i+1}-le v_{i+1})\)
  for the old coefficients \(u_i\). The same rule works after
  multiplication by \(1-t\). For input through degree \(M\)
  before any divisions, start the \(l\)-th division at index
  \(M-l\) with \(\rho_j^l[-b_{j,M},d_{j,M}]/\rho_j^M\)
  using the partial version of (7). For the first difference
  subtract the corresponding interval with \(M-1\). The checker
  uses \(M=N+j+17\) for a requested range through \(N\),
  so both starting indices are above \(L\).
  In (9) the numerator and denominator use different scales,
  with ratio \(\rho_{L+1}/\rho_L=1+e\rho_{L+1}\).
  The checker searches for (8) through index 115 and if necessary
  through 220. In both comparisons a successful tail test is
  required, independently of these search limits.

For clarity, in a block of unknown height \(h\) write \(u=1/h\).
The power sums of order \(j\) at scale \(\rho\) have a factor
\(u^{j-1}/\rho^j\) times the average of \((1-e t)^{-j}\)
over the block. In (4) the grid is \(t=(l-1)/h\) for the
decreasing block and \(t=(l+1)/h\) for the increasing block,
\(0\le l<h\). Use the linear Taylor terms with mean
\((1-3u)/2\) or \((1+u)/2\), respectively.
For (6) separate the extra \(j'\) weights in \(D_{j'}\) and
use \(t=l/h\) on the original block. Use degree six when the
power sum order is at most eight, otherwise degree one.
The means \(m_i\) of \(t^i\) satisfy \(m_0=1\) and
\[
 (i+1)m_i=1-\sum_{k<i}\binom{i+1}{k}u^{i-k}m_k
\]
by telescoping. For degree \(v\) the remainder of the average
lies between zero and
\(\binom{j+v}{v+1}e^{v+1}/(1-e)^{j+v+1}\) by Taylor's theorem,
including the linear estimate at the one negative grid point.

Run from the root with

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_mixed_unit_heights.py
~~~

There are 739 initial blocks, 476 using (5) and 263 using (8).
The checker also tests 84 explicit examples at \(m=15,30\) by
rational gcds, division of the original moments and comparison
with (2) and the shifted factors. These are supplementary checks.

The verification concerns exactly one shared increase of one
and a decreasing list of total gap two. Several increasing rows,
other total gaps and fully shared pairs are outside this theorem.
