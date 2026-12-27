# Two decreases at independent heights

**Theorem.** Take nonnegative integer exponent columns of any
finite length. After reversing the columns if needed and dropping
equal rows, suppose the only private row is \((1,0)\), the only
increasing shared row is \((1,2)\), and the decreasing shared rows
have total gap two. Then at every positive integer \(n\) the
ordinary factorial moments at orders \(n,n+1\) have no common
projective zero over any characteristic-zero field.

The [reciprocal difference theorem](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md)
covers a single decrease of two and two equal decreases of one.
We prove the remaining case
\[
             (1,0),\quad (1,2),\quad (a,a-1),\quad (b,b-1),
                       \qquad 2\le a<b .
\]
In particular the two heights can vary independently without an
upper bound. The proof uses a lower bound involving only the
larger of two new weights. A finite set of remaining comparisons
uses intervals for \(1/b\) reaching zero. The
[checker](verify_multivariate_unequal_decreases.py) proves the
finite inequalities using exact arithmetic.

## Reduction to the coefficients of one function

Use \(m=n+1,\ e=1/m\). The [connected graph theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md)
settles \(n\le13\), so \(0<e\le1/15\).
The ordinary moments with constant coefficient normalized to
one are
\[
 P_j(z)=\sum_{k=0}^j
  \frac{(j+1)_k z^k}{k!\,(ja)^{\underline k}(jb)^{\underline k}},
\]
using rising and falling factorials respectively. This follows by
cancelling the private factorial. Equal rows only rescale each
moment. Reversal and the field assertion follow as in the
reciprocal difference theorem, since the endpoints are nonzero and
coprimality gives rational Bézout identities. Any common root of
the reversals would be nonreal by the even power integral.

Write
\[
 p=1/a,\quad q=1/b,\quad X=p+q,\quad
 g=1/(m^2ab),\qquad R=2+2X+X^2/2+4e(1-X).
\]
Its modulus \(r\) would satisfy \(r/g\ge R\).
Indeed the coefficient ratio bound used for
[(3) of the reciprocal test](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#normalization-and-radius)
at \(t=(k+1)/n\) requires a lower bound on
\[
 (1+1/t)\prod_{s=p,q}\big(1-ts-e(1-(t+1)s)\big)^{-1}
                    \qquad(0<t\le1).
\]
Compared with \(e=0\) the gain is at least \(4e(1-X)\),
since both denominators stay in \((0,1]\), their decreases
are nonnegative and sum to at least \(2e(1-X)\), and
\(1+1/t\ge2\). At zero the expression is at least
\((1+1/t)(1+tX+t^2 X^2/2)\).
Subtracting \(2+2X+X^2/2\) gives
\((1-t)(1/t-X)+(t+t^2-1)X^2/2\).
This is nonnegative since \(X\le1\) and
\(2(1-t)^2\ge t(1-t-t^2)\), the latter following from
\(2(1-t)^2-t(1-t-t^2)=(1-t)(2-3t)+t^3\)
for \(t\le2/3\), while \(t+t^2\ge1\) for \(t\ge2/3\).

For each \(h=a,b\) include in \(\alpha\) the \(h\) numbers
\(1/(h-le)\), \(0\le l<h\). Define the series
\[
 \begin{split}
 D(x)&=\prod_{\gamma\in\alpha}(1-\gamma x)^{-1},
 &A(x)&=((1-px)(1-qx))^{-1},\qquad B(x)=A(x/(1-e)),\\
 T(x)&=(D(x)-1)/x-1,&J(x)&=A(x)T(x+e).
 \end{split}
\]
They converge at all nonnegative arguments used for the matrices,
since every weight is at most \(15/28\) and the arguments are at
most \(1+e\) for \(A,B,D,T\). We have \(D(x+e)A(x)=D(e)D(x)B(x)\)
by shifting each block by one place, with \(D(e)=(1-e)^{-2}\). The upper coefficient
recurrence and the lower to upper multiplier are
\[
 G(w)=g(m+1+w)A(ew),\qquad
          \frac{[z^k]P_n}{[z^k]P_m}=\frac{mD(ek)}{m+k}
                    \quad(0\le k\le n).
\]
Thus [the matrix argument (4) through (7)](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#a-matrix-that-preserves-the-order-of-the-signs)
applies verbatim with these functions. It uses the two reciprocal
factors of \(A\), the displayed recurrence and multiplier, and
positivity of the Taylor coefficients of \(T\), which holds
since the sum of \(\alpha\) is at least two. In particular it
suffices to prove
\[
 T(e)<R,\qquad F(e)\le0,\qquad
 F(x)=(1+x)\frac{J(x)-J(0)}x-(r/g)T(x),                       \tag{1}
\]
and to show that among the Taylor coefficients of \(F\) from
degree one on no positive entry precedes a negative one.
Under these properties the coefficients of \(P_n/P_m\) through
degree \(n\), divided by the successive powers of \(r\), are
positive and decrease then increase weakly. This contradicts
[the conjugate pair test (1) and (2)](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#a-test-at-the-modulus-of-a-root).

For (1) use the exact formulas
\[
 T(e)=\frac{(1-e)^{-2}-1}{e}-1,\qquad
 J(e)=\frac{(1-e)^{-4}B(e)-A(e)}{2e}-A(e).
\]
The checker verifies \(2-T(e)>0\) and
\(RT(e)-(1+e)(J(e)-T(e))/e>0\). It cancels the rational
functions, then for each numerator and denominator separately
uses \(p=1/(2+x),\ q=1/(2+y),\ e=1/(15+z)\).
Clearing the respective powers according to the three degrees
gives polynomials with positive constant terms and no negative
coefficients. The whole quadrant suffices.

We can also use \(r/g\ge2D(e)\), since \(t\ge1/n\)
makes both denominators in the coefficient bound at most \(1-e\).

## The two estimates for general indices

Use \(a_i,w_i,c_i,u_i\) for the Taylor coefficients of
\(D,D(e)DB,A,J\), respectively. From
\((x+e)J=D(e)DB-(1+x+e)A\), for \(i\ge2\) we obtain
\[
 [x^{i-1}]F=a_i(f_i-r/g),\qquad
 f_i=\frac{u_{i-1}+u_i}{a_i}
     =L_i+(1-e)u_i/a_i-\delta_i,
 \quad L_i=w_i/a_i,\quad
 \delta_i=(c_{i-1}+(1+e)c_i)/a_i.                             \tag{2}
\]
It suffices for every \(i\ge2\) to prove either \(f_i<\max(R,2D(e))\) or
\(f_{i+1}\ge f_i\).

Set \(s_i=a_{i+1}/a_i,\ t_i=w_{i+1}/w_i\).
The [complete homogeneous coefficient argument](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#comparing-complete-homogeneous-coefficients)
gives
\[
 \frac2{i+1}\le s_i\le\frac{2+i/a}{(1-e)(i+1)},\qquad
 t_i\ge s_i+\frac1{a(i+1)},\qquad
 u_{i+1}/u_i\ge\frac{i+1}{i+2}s_i.                            \tag{3}
\]
Indeed use (9) there with the two blocks for \(s_i\).
For \(t_i\), first add only \(p/(1-e)\), larger than every
weight of both blocks. The conditional expectation argument
for (10) there gives a gain of at least \(p/(i+1)\).
Adding the remaining weight cannot decrease the ratio, by
log concavity before the convolution. The last part of (3)
uses (11) there with the new \(A,D,T\).

Again \(\delta_i\) is nonincreasing. The unshifted ratio
\(c_{i+1}/c_i\le s_i\) follows by convolution. For the other
one we have \(c_i/c_{i-1}\le(1+1/i)p\), and the first block
gives \(s_i\ge (1+(a-1)/(i+1))p\), sufficient for \(a\ge3\).
For \(a=2\), let \(y=q/p\le2/3\). Then
\[
   \frac{c_i}{p c_{i-1}}=1+\frac{y^i}{1+y+\cdots+y^{i-1}}
                 \le 1+\frac{1}{i+1}.
\]
Indeed dividing the denominator by \(y^i\) gives at least
\(3i/2\ge i+1\) when \(i\ge2\).

It follows that
\[
          14a(i+1)(i+2)\ge (2a+i)(15(2a+i)+14)                \tag{4}
\]
implies \(f_{i+1}\ge f_i\). In fact
\(1-L_i/L_{i+1}=1-s_i/t_i\ge 1/(a(i+1)s_i+1)\),
at least \((1-e)s_i/(i+2)\) by (3) and (4).
Since \(u_i\le w_{i+1}\), this pays for the maximum loss
\((1-e)u_i/(a_i(i+2))\) in (2), as in the
[previous index estimate](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md#two-ranges-of-the-index).

The second bound comes from convolution with \(B\) and the lower
estimate on \(s_i\). Define
\[
     Z_j=\sum_{l=0}^j(l+1)\left(\frac{15}{28a}\right)^l
                            j^{\underline l}.
\]
Then \(L_j\le D(e)Z_j\), so
\[
              f_i/D(e)\le Z_i+\frac{2a+i}{a(i+1)}Z_{i+1}.           \tag{5}
\]
For \(i\ge20\), (4) holds on \(2\le a\le i^2/5\) by concavity
in \(a\) and positive coefficients in \(i-20\) at both endpoints.
For \(a>i^2/5\), use \(j/a\le21/80\) for \(j=i,i+1\)
and \(i/a\le1/4\). Thus (5) is at most
\[
          \frac{1+(2+1/4)/21}{(1-(15/28)(21/80))^2}<2
\]
by summing the geometric derivative. For \(2\le i<20,\ a\ge256\)
use instead \((1+(2+19/256)/3)/(1-(15/28)(20/256))^2<2\).
The checker applies (4) and (5) to \(2\le i<20,\ 2\le a<256\).
It retains 105 pairs where (4) fails and (5) is at least two.
They all have \(a\le25,\ i\le11\).

## Certifying the remaining indices

The checker retains the actual \(a,i\) from this last step.
For each such \(a\) it covers \(a<b<64\) individually. For
all \(b\ge64\) it covers the whole interval \(0\le q\le1/64\)
by the 64 closed cells of width \(1/4096\), using enclosures
valid for any integer \(b\) in the cell. In each case it starts
with \(0\le e\le32/480\) and bisects if necessary, with no
subdivision past width \(1/480\).

For each block height \(h=a,b\), the \(k\)-th power sum is
\[
  \sum_{l=0}^{h-1}(h-le)^{-k}
    =h^{1-k}\frac1h\sum_{l=0}^{h-1}(1-el/h)^{-k}.
\]
It is nondecreasing in \(e\). At a known height the checker
evaluates the left side at the interval endpoints, rounding
outwards. For the unbounded block use the right side. The
average in that formula is between
\[
 I_k(e)-q((1-e)^{-k}-1)
                   \quad\text{and}\quad
 I_k(e)=\int_0^1(1-et)^{-k}\,dt ,
\]
by left and right rectangular sums. At \(k=1\) use the terms
through \(e^5\) of \(\sum_{j\ge0}e^j/(j+1)\), with upper error
\(e^6/(1-e)\). At \(k>1,\ e>0\) the integral is
\(((1-e)^{1-k}-1)/(e(k-1))\), and at zero it is one.
In the subtraction use the upper endpoint of \(q\) and for the
outside power \(q^{k-1}\) use the appropriate endpoint. The
lower estimate before multiplication is nonnegative, as checked
for every interval.

Let \(P_k\) be the sum over both blocks. Compute \(a_0=1\) and
\[
           a_j=\frac1j\sum_{k=1}^j P_k a_{j-k}
                     \quad(1\le j\le17)
\]
by logarithmic differentiation of \(D\). Ordinary convolution
gives \(c_j,w_j\) through the same degree using the two geometric
factors in each of \(A,B\), including the scalar \(D(e)\) for
\(w_j\). All products so far have nonnegative factors.
For \(u_{16}\) use \([0,w_{17}]\) with the upper endpoint
of \(w_{17}\). Now work down from \(j=15\) by the exact identity
\[
        u_j=w_{j+1}-c_j-c_{j+1}-e(c_{j+1}+u_{j+1}).
\]
Use opposite endpoints for subtracted terms and intersect
the lower end with zero, since \(J\) has nonnegative coefficients.

All these enclosures use outward rounding to integer multiples
of \(2^{-128}\), with exact integer operations between roundings.
Writing minus and plus for the resulting bounds, the checker
requires at each retained index one of
\[
 u_{i-1}^+ + u_i^+ < R^- a_i^-,\qquad
 (u_{i-1}^+ + u_i^+)\,a_{i+1}^+
               \le (u_i^-+u_{i+1}^-)\,a_i^- .
\]
Here \(R^-\) uses the lower endpoints of \(q,e\) since \(R\)
increases in both. These comparisons give exactly the needed
alternative in (2). The checker requires both children of
every bisection to pass. Thus the closed cells certify all
remaining heights and orders.

Run from the repository root with CPython 3.12 and SymPy 1.14.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_unequal_decreases.py
~~~

The run checks 268 nonzero polynomial coefficients for (1) and
16103 terminal intervals for the 105 remaining index pairs.
The estimates here depend on having just the two decreasing
units and the single shared row \((1,2)\). No comparison for
arbitrary mixed lists or fully shared supports is asserted.
