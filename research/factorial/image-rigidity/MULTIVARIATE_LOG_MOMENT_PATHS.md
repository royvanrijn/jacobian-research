# Comparing logarithmic coefficients at successive factorial orders

**Theorem.** Suppose the two exponent columns have just one private
row, equal to \((1,0)\) after interchanging columns if necessary.
Ignore equal rows. On the unequal shared rows \((a,b)\) write
\[
 d=|b-a|,\qquad Y=\sum\frac{d^2}{b},\qquad D=\sum(b-a).
\]
If \(Y\le1\) and the monomials have **unequal total degrees**, then
at every pair of positive consecutive orders their ordinary factorial
moments have no common projective zero in characteristic zero.

The difference of total degrees, second minus first, is \(D-1\).
In particular the theorem includes mixed lists with \(D\ge2\).
For instance for any \(h\ge1\) take \(b=2h+2\) and use \(h+2\)
copies of \((b-1,b)\) and \(h\) copies of \((b+1,b)\).
They give \(D=2\) and \(Y=1\).

[Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956#page=10)
treat a bivariate coprimality reduction and special profiles.
We use the log concavity, conjugate division and first grid basis of
[log-concave division](MULTIVARIATE_LOG_CONCAVE_DIVISION.md).
The new comparison counts downward steps in a product of triangular
matrices. It also recovers the case \(D\le0\) without the second grid
basis. Together with the increasing case of that reference this leaves
only mixed equal-degree lists in the interval \(Y\le1\).

## The logarithmic comparison

Normalize the constant term at order \(j\) to one, with \(s\) the
coefficient of the second monomial divided by that of the first.
The binomial coefficient and the private factorial give
\[
 P_j(s)=\sum_{k=0}^j p_{j,k}s^k,\qquad
 p_{j,k}=\frac1{k!}\prod_{a,b}\frac{(ja+(b-a)k)!}{(ja)!}.
\]
Write \(K_l(j)=[s^{l-1}]P'_j/P_j=l[s^l]\log P_j\).
Let \(m=n+1,\ n\ge1,\ \rho=m/n\).
For \(1\le l\le n\) we will show
\[
 0\le K_l(m)\le \rho^{1+(D-1)l}K_l(n),                          \tag{1}
\]
even without the curvature hypothesis. When \(Y\le1\) and \(D>0\),
\[
 K_l(m)\ge \rho^{1+(D-2)l}K_l(n).                               \tag{2}
\]
At the extra index, for every profile,
\[
                     K_m(n)<0\le K_m(m).                        \tag{3}
\]

On indices \(0,\ldots,l-1\), let \(S\) be the lower unit shift,
\(W=\operatorname{diag}(0,\ldots,l-1)+S^{\mathsf T}\), and \(e_0\)
the first coordinate vector. Put
\[
 G_u(w)=\prod_{a<b}\prod_{t=1}^d(ua+dw+t)
                 \prod_{a>b}\prod_{t=0}^{d-1}(ua-dw-t)^{-1}.
\]
The coefficient recurrence is
\((k+1)p_{j,k+1}=G_j(k)p_{j,k}\) for \(0\le k<j\).
Consequently for \(j\ge l\), formula (3) of
[log-concave division](MULTIVARIATE_LOG_CONCAVE_DIVISION.md)
with multiplier \(G_j\) gives
\[
 K_l(j)=e_0^{\mathsf T}G_j(W)(S G_j(W))^{l-1}e_0.                \tag{4}
\]
Indeed the numerator of that coefficient quotient agrees with
\(P'_j\) through degree \(l-1\). Extend the right side to real
\(u\ge l\) in place of \(j\).

Expand (4) from right to left into paths from height zero to height
zero. Between the \(l\) blocks \(G_u(W)\) there are \(l-1\) unit
steps up. Within a block an increasing factor at height \(h\)
either stays with weight \(ua+dh+t\) or moves down one with weight
\(d\). A decreasing factor moves down \(k\) steps, \(0\le k\le h\),
with weight
\[
                  d^k\prod_{i=0}^k(ua-d(h-i)-t)^{-1}
\]
by inversion of an upper bidiagonal matrix. All denominators are
positive since \(h\le l-1\), \(t<d\), and \(u\ge l\).
This gives nonnegativity, including \(K_m(m)\) on its own grid.

For an individual path weight \(T(u)>0\) write
\[
 \frac{u T'(u)}{T(u)}=(D-1)l+1-E.                               \tag{5}
\]
Here \(E\) sums the following losses, using the height of each
linear factor or denominator:
\[
 \frac{dh+t}{ua+dh+t}\quad\text{for increasing stays},\qquad
 \frac{dh+t}{ua-dh-t}\quad\text{for decreasing denominators}.
\]
Indeed counting \(+1\) for each increasing factor and \(-1\) for
each decreasing factor starts at \(Dl\). Each step down either
removes a stay or adds a denominator, subtracting one. There are
exactly \(l-1\) such steps. Logarithmic differentiation gives the
remaining losses. Since \(E\ge0\), integration from \(n\) to \(m\)
and summation prove (1), including empty path sums.

## Bounding the losses

Assume \(Y\le1\) and \(D>0\). For each row \(c=d/b\le1/2\).
Indeed \(b\ge d^2\) handles \(d\ge2\), and \(b=1,d=1\)
would use all of \(Y\) on a sole decreasing row.

Number the blocks \(j=1,\ldots,l\) in traversal order. Throughout
block \(j\) the height is at most \(j-1\). Put \(y=j/u\le1\).
For each increasing stay the loss is at most
\[
       \frac{cy}{1-c(1-y)}\le \frac{2cy}{1+y}
                                  \le \frac{c(1+y)}2 .
\]
For each decreasing factor count its initial denominator first.
Its loss is at most \(cy\), since the denominator is at least \(ub\).
Thus the combined charge so far in this block is at most
\(Y(1+y)/2\), using \(d\) factors per row.

Each further decreasing denominator occurs immediately after a
downward step. Number all downward steps in traversal order.
After the \(k\)-th such step the height is at most \(l-1-k\),
so this extra loss is at most \(c(l-k)/u\le(l-k)/(2u)\).
It follows that
\[
 E\le Y\left(\frac l2+\frac{l(l+1)}{4u}\right)
                 +\frac{l(l-1)}{4u}\le l .
\]
Integrating the other side of (5) now proves (2).
Finally \([s^{m-1}]P'_n=0\) gives
\[
 K_m(n)=-\sum_{i=1}^{n}K_i(n)p_{n,m-i}<0
\]
since \(K_1(n)=p_{n,1}>0\). This proves (3).

## From logarithms to coprimality

Both endpoints are nonzero. A real common root is impossible by
the even power integral against independent exponential densities.
For \(n=1\) this suffices. For \(n\ge2\) both polynomials have
log-concave coefficients by \(Y\le1\). Apply the conjugate-pair
test (2) of [log-concave division](MULTIVARIATE_LOG_CONCAVE_DIVISION.md)
to their reversals.

* If \(D\le0\), the exponent in (1) is nonpositive. Through degree
  \(n\) the series \(\log(P_n/P_m)\) has nonnegative coefficients.
  Exponentiating gives the same signs for \(P_n/P_m\), with
  constant term one. Use the reversal of \(P_m\) as denominator.
* If \(D\ge2\), (2) and (3) give nonnegative coefficients of
  \(\log(P_m/P_n)\) through degree \(m\), strictly positive at
  \(m\). The exponential preserves these signs. Use the reversal
  of \(P_n\) as denominator.

Both cases exclude a common conjugate pair. The polynomials are
rational, so a rational Bézout identity extends the conclusion
to every characteristic-zero field.

## The equal-degree obstruction

For \(D=1\), (1) and (2) still bound logarithmic coefficients.
For example \(P_n(s)/P_m(s)^{n/m}\) has nonnegative coefficients
through \(n\) by (1). The fractional power prevents applying
the polynomial division test directly. The mixed control
\((4,5),(4,5),(4,3)\) of the preceding division test has \(D=1\).
At \(n=14\) the two ordinary quotients each have a negative
coefficient among the indices required by the test.

## A bound for division by a single root

Let \(P=\sum_{i=0}^n p_i s^i\) have positive log-concave
coefficients. At **any** zero \(\xi\), put \(C=P/(1-s/\xi)\).
Then
\[
             |[s^k]C|\le(n-k)p_k,\qquad 0\le k<n.                 \tag{6}
\]
The important feature is the small factor near the leading term.

Write \(\xi=r\omega\) with \(\omega=e^{i\theta}\),
\(0<\theta\le\pi\), using conjugation if needed. Put \(t=n-k\)
and \(b_j=p_{k+j}r^j/p_k\) for \(-k\le j\le t\).
Thus \(b_0=1\) and
\[
 \frac{[s^k]C}{p_k}=\sum_{j=-k}^0 b_j\omega^j
          =-T,\qquad T=\sum_{j=1}^t b_j\omega^j .
\]
If \(b_1\le1\), log concavity gives \(b_j\le1\) throughout
the tail, so \(|T|\le t\). Otherwise the coefficients from
\(-k\) to zero are increasing. Taking successive differences
in the first sum gives
\[
                  |1+(1-\omega^{-1})T|\le1.                     \tag{7}
\]
Indeed the expression inside the modulus is a sum of powers of
\(\omega\) with nonnegative weights adding to one.
If \(t\theta\ge\pi\), then
\(|T|\le1/\sin(\theta/2)\le t\) by (7).

Suppose \(t\theta<\pi\). Compare \(T\) with
\(T_0=\sum_{j=1}^t\omega^j\) and put \(\delta=T-T_0\).
Let \(J\) be the last \(j\ge1\) with \(b_j\ge1\).
The differences \(b_j-1\) are nonnegative up to \(J\) and
negative thereafter, so
\[
 \Im(e^{-iJ\theta}\delta)\le0,\qquad
 \Im(e^{-i\beta}\delta)\ge0,\quad \beta=(t+1/2)\theta .           \tag{8}
\]
The second inequality follows by projecting (7) onto
\(1+(1-\omega^{-1})T_0=\omega^t\).

Write \(\phi=\arg T\in[\theta,t\theta]\). If \(|T|>|T_0|\),
(7) gives
\[
 \sin(\phi-\theta/2)\ge |T|\sin(\theta/2)>\sin(t\theta/2),
\]
hence \(\phi>(t+1)\theta/2\). Also
\(\phi\le(J+t)\theta/2\), since the weights from \(J\) onward
are nonincreasing and all earlier arguments are smaller.
For this last bound pair terms equidistant from the midpoint
of \(J,\ldots,t\) after rotating the midpoint to angle zero.
Thus \(\cos(\phi-J\theta)\) and \(\cos(\beta-\phi)\) are
positive. But
\[
 \begin{split}
 \sin(\beta-J\theta)\Re(e^{-i\phi}\delta)
  ={}&\cos(\beta-\phi)\Im(e^{-iJ\theta}\delta)\\
     &-\cos(\phi-J\theta)\Im(e^{-i\beta}\delta)\le0
 \end{split}
\]
by (8). This contradicts
\(\Re(e^{-i\phi}\delta)\ge|T|-|T_0|>0\).
Therefore \(|T|\le|T_0|\le t\), proving (6).

## A sufficient inequality for mixed equal degrees

Return to \(Y\le1,\ D=1\). Set
\[
 d_i^*=\frac{K_i(n)}n-|K_i(m)-K_i(n)|,\qquad
 B_t=\sum_{i=1}^t d_i^* p_{n,m-i}\quad(1\le t\le n).
\]
A sufficient condition for coprimality is
\[
                B_t\ge0\ (1\le t\le n),\qquad B_n>0.             \tag{9}
\]
This test allows changes of sign of both the logarithmic
differences and the quotient coefficients.

To prove it set \(P=P_n,\ Q=P_m\). Extend \(P\) to
\(A=P+c s^m\) with \(c=(K_m(m)-K_m(n))/m>0\).
The logarithms of \(Q\) and \(A\) now agree at degree \(m\).
Let \(L_i=i[s^i]\log A\), let \(a_i=|K_i(m)-L_i|\), and take
\[
 Z=\exp\left(\sum_{i=1}^m a_i s^i/i\right),\qquad H=AZ .
\]
Through \(m\) the coefficients \(Z_i\) majorize the absolute
coefficients of \(Q/A\) by the exponential series.
Writing \(\mathcal D=s\,d/ds\) and using
\([s^m]\mathcal D H=m[s^m]H\) gives
\[
 [s^m]A(\mathcal D Z-Z)
   =-\frac n m\sum_{i=1}^m (L_i/n-a_i)H_{m-i}<0 .                \tag{10}
\]
Indeed the last summand is \(K_m(m)/n\ge0\). For the others,
\(H_j/p_{n,j}\) is nondecreasing for \(0\le j\le n\).
Each ratio \(p_{n,j-h}/p_{n,j}\), taken as zero for \(j<h\),
is nondecreasing in \(j\) by log concavity, and the weights
\(Z_h\) are nonnegative. Summation by parts with (9) makes the
sum through \(n\) strictly positive.

Suppose \(\xi\) is a common zero and use \(C\) from (6).
Then \([s^m]C Q/P=0\) since \(Q/(1-s/\xi)\) has degree \(n\).
The series \(Q/P\) agrees through \(m\) with \(Q/A+c s^m\).
Since \(C(0)=1\) and \(\deg C=n-1\), (6) implies
\[
 c\le Z_m+\sum_{i=2}^{n}(i-1)p_{n,m-i}Z_i
   \le \sum_{i=2}^{m}(i-1)p_{n,m-i}Z_i<c ,
\]
where the last inequality is (10). This proves the test.

## A positive series formulation of the remaining estimate

In the homogeneous case each path in (4) has the form
\(u\) times a power series in \(1/u\) with nonnegative coefficients.
Indeed factor \(u\) out of every increasing stay and \(1/u\)
out of each decreasing denominator, giving the exponent one
in (5). Expand the remaining inverse factors geometrically.
They converge for \(u\ge i\) on the grid for \(K_i\).
Write
\[
 K_i(u)=uT_i+R_i(u),\qquad
 R_i(u)=\sum_{h\ge1}c_{ih}u^{1-h},\qquad c_{ih}\ge0 .
\]
Then \(|K_i(m)-K_i(n)|\le T_i+R_i(n)-R_i(m)\), so (9)
would follow from
\[
 \sum_{i=1}^t p_{n,m-i}\big(R_i(m)-(1-1/n)R_i(n)\big)\ge0       \tag{11}
\]
for each \(t\le n\), strictly at \(n\).
The \(h=1,2\) terms have positive multipliers. Large \(h\) can
have negative multipliers. Uniform control of (9) or (11) for
all mixed equal-degree lists in this interval remains open.

## Evidence

The [supplementary checker](verify_multivariate_log_moment_paths.py)
compares the path sum with direct logarithmic division, tests the
bounds, quotient signs and rational gcds, and verifies (9) and (11) on 48 equal-degree
examples, including the control. The proof uses no finite cutoff or numerical input.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_log_moment_paths.py
~~~
