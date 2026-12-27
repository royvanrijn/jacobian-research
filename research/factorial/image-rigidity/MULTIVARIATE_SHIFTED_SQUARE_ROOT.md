# Moving the extra zero in the square root test

Take distinct nonnegative integer exponent columns \(a,b\) and
normalize the ordinary moment polynomials by
\[
 P_j(z)=\sum_{k=0}^j {j\choose k}
   \prod_i \frac{(ja_i+k(b_i-a_i))!}{(ja_i)!}\,z^k,\qquad
 F_j(x)=x^jP_j(1/x).
\]
Fix \(m=n+1,\ n\ge1\). Choose any scale \(q>0\) and set
\(R(z)=P_n(qz)/P_m(qz)\). For real \(s\) form the series
\[
 W_s(z)=(1-sz)^{-1/2}
                \sqrt{R\left(\frac{z}{1-sz}\right)}
       =\sum_{k\ge0} w_k(s) z^k                                 \tag{1}
\]
with constant term one. Write \(r\) for the modulus of the unique
real zero of \(q^j F_j(x/q)\) at the odd order \(j\in\{n,m\}\).
For \(1\le k\le n\) use the two Hankel matrices
\[
 \mathcal H_k(s)=(w_{i+l}(s))_{0\le i,l\le\lfloor k/2\rfloor},
 \qquad
 \mathcal K_k(s)=(w_{i+l+1}(s))_{0\le i,l\le\lfloor(k-1)/2\rfloor}.
\]
Say a test through \(k\) is strict if both are positive definite.

**Theorem.** A strict test through \(n\) at any \(s\le r\)
implies coprimality at orders \(n,m\) over every characteristic-zero
field. For any prefix through \(k\), if the coefficients are moments
of a probability measure of finite support on \([0,\infty)\) at
\(s\), the test is strict at every larger shift. Thus it suffices to
test at \(r\) when seeking a strict test in the allowed interval.

Suppose now that after equal rows the only private row is \((1,0)\).
On the shared rows write \(d_i=b_i-a_i\) and assume
\[
 n\ge14,\qquad \sum_i d_i=0,\qquad
 0<S=\sum_i\frac{d_i^2}{\max(a_i,b_i)}<4 .                       \tag{2}
\]
Take \(q=n/[z]P_n(z)\), where the denominator is the linear
coefficient. Then \(r>7/5\), and the test through **three** is
strict already at \(s=7/5\).

This covers the cubic inequality throughout the balanced part of the
one-private range left by the [connected graph theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md).
At shift zero even arbitrary two-measure comparisons in these column
coordinates fail at sufficiently large orders by the
[unshifted obstruction](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#uniform-failure-for-balanced-shared-rows).
The [exact examples](#two-orders-on-one-support) below separate
success at the cubic inequality from success at the full comparison.

## Why the largest shift is enough

Under independent unit exponential variables \(X_i\), weight the
distribution by \((X^a)^j\) and normalize to probability. Then
\[
 q^jF_j(x/q)=\mathbb E_j (x+q X^{b-a})^j .
\]
This is strictly positive on the real axis at even order, and
strictly increasing with a unique negative zero at odd order.
The moments in the expectation are finite through degree \(j\)
by the factorial formula. Put
\[
 U(x)=q^m F_m((x-s)/q),\qquad L(x)=x q^n F_n((x-s)/q).
\]
Both are monic of degree \(m\), and for \(s\le r\) both
are nonnegative on \([0,\infty)\). With the reversal \(B^*=z^m B(1/z)\)
we have \(L^*/U^*=W_s^2\). Use
[the square root test](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#a-finite-sufficient-test)
with \(A=L+h,\ B=U\). Increasing \(h>0\) raises only the last
coefficient through index \(m\) of the square root, with slope
\(1/2\). The strict test through \(n\) thus suffices by a positive
Schur complement. Cancellation of the two divided differences needs
only nonnegativity on the support. A common nonreal root of the
original pair would give one of \(U,L\), which is impossible.
The even order excludes real roots of the original pair. The
rational Bézout identity for the original polynomials gives the
field assertion, even if the shift or scale is irrational.

For a further shift \(\delta>0\),
\[
 W_{s+\delta}(z)=(1-\delta z)^{-1/2}W_s(z/(1-\delta z)).
\]
By linearity consider one atom of a representing measure at \(t\ge0\).
Its series becomes
\[
 \frac{\sqrt{1-\delta z}}{1-(t+\delta)z}
   =\frac1\pi\int_0^\pi
       \frac{1-\delta z}{(1-yz)(1-(t+\delta)z)}\,d\theta,\qquad
              y=\delta(1+\cos\theta)/2 .                         \tag{3}
\]
The elementary integral follows by the half-angle substitution.
For \(0<y<\delta\) partial fractions give masses
\((\delta-y)/(t+\delta-y)\) at \(y\) and \(t/(t+\delta-y)\)
at \(t+\delta\). They are nonnegative and sum to one.
Through order \(k\) replace the integral by the mean at
\((2i+1)\pi/(2k+2)\), \(0\le i\le k\), because the original
integrand's coefficients are polynomials in \(y\) of degrees
at most \(k\), as in [formula (5)](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#eliminating-the-intermediate-polynomial).
There are at least \(k+1\) distinct strictly positive atoms of
positive mass. This makes both Hankel forms positive definite by
integrating the square of a polynomial, with the additional factor
of the variable for the shifted form. Conversely a strict test gives
a representing measure through the tested order by the finite
matrix construction in the square root test (for \(k=1\) a
single atom suffices). This proves the monotonicity assertion.

## A uniform admissible shift

Assume (2). Write \(V=\sum d_i^2/a_i\), with sums and products
involving \(d_i\) now over shared rows only. Then \(V<20\).
Indeed \(d_i/a_i\le4\) on increasing rows, since a larger ratio
would give a curvature contribution greater than four when
\(a_i\ge2\), and for \(a_i=1\) the next gap is at least five.
Decreasing rows contribute the same to \(S,V\).

Write \(u_j=[z]P_j(z)\). Canceling the private factorial gives
\[
 u_j=\prod_{d_i>0}\prod_{l=1}^{d_i}(ja_i+l)
          \prod_{d_i<0}\prod_{l=0}^{|d_i|-1}(ja_i-l)^{-1}.
\]
Extend this product to real arguments \(x\ge n\). Factoring out
\(xa_i\) in each linear term cancels the total power of \(x\)
by balance. The remaining factors \(1+l/(xa_i)\) and
\((1-l/(xa_i))^{-1}\) are nonincreasing. Put
\[
  B=\sum_{i,l} l/a_i=\frac12\sum_i(d_i^2+d_i)/a_i<25/2 .
\]
In fact the ratio of a decreasing row's contribution to its
curvature is at most \(1/2\). On increasing rows the ratio is
\((1+1/d_i)(1+d_i/a_i)/2\). For \(1\le d_i\le4\) this is
at most \(25/8\) by using \(a_i\ge1\). For \(d_i\ge5\) it
is at most \(3\) by using \(d_i/a_i\le4\). This proves the
bound on \(B\). Each negative logarithmic derivative is at most
\((l/a_i)/(x(x-1))\), hence with \(\lambda=u_m/u_n\)
\[
      0\le A=n(1-\lambda)\le -n\log\lambda
                          \le B/(n-1)<1 .                      \tag{4}
\]

At the odd order \(j\), write \(qX^{b-a}=Z/T\) under the tilted
distribution. Here \(T\) is the private variable, with density
\(t^j e^{-t}/j!\), independent of the positive variable \(Z\)
containing all the shared factors and the scale \(q\). In
particular \(\mathbb E_j Z=q u_j\) since
\(\mathbb E_j(1/T)=1/j\). At the real zero the two parts of
\(\mathbb E_j(Z/T-r)^j\) cancel. With \(x_+=\max(x,0)\) this gives
\[
 r^j\ \ge\ \mathbb E_j (Z/T-r)_+^j
       =\frac{1}{j!}\mathbb E (Z-rT_0)_+^j
       \ \ge\ \frac{(q u_j-r)_+^j}{j!},
\]
where \(T_0\) is an independent unit exponential and the last
inequality is Jensen's. Thus by the arithmetic-geometric mean
inequality and (4)
\[
 r\ge\frac{q u_j}{1+(j!)^{1/j}}\ge\frac{2n\lambda}{n+4}
    >\frac{2(n-1)}{n+4}\ge\frac{13}{9}>\frac75 .               \tag{5}
\]

## Controlling the first three coefficients

For real \(x\ge n\) let
\[
 G_x(k)=\prod_{d_i>0}\prod_{l=1}^{d_i}(xa_i+d_i k+l)
        \prod_{d_i<0}\prod_{l=0}^{|d_i|-1}(xa_i+d_i k-l)^{-1}.
\]
It equals \(u_x\) at zero. At each integer order \(x=n,m\) it
gives the recurrence
\((k+1)[z^{k+1}]P_x=G_x(k)[z^k]P_x\) for \(0\le k<x\).
Write
\[
 h_x=G_x(1)/u_x-1,\qquad b_x=G_x(2)/u_x-1,\qquad
 T_x=b_x-2h_x+h_x b_x .
\]
The three nonconstant terms of \(\log P_x\) through degree three
have coefficients \(u_x,\ u_x^2h_x/2,\ u_x^3T_x/6\).
Hence if \(\log R=Az+B_2z^2+B_3z^3+\cdots\) then
\[
 B_2=\frac{n^2}2(h_n-\lambda^2 h_m),\qquad
 B_3=\frac{n^3}6(T_n-\lambda^3 T_m).                            \tag{6}
\]

Write \(1+h_x=\prod(1+y)\). For an increasing factor take
\(y=d_i/(xa_i+l)\), and for a decreasing one take
\(y=|d_i|/(xa_i-l-|d_i|)\). All \(y\) decrease with \(x\).
The corresponding factors of \(1+b_x\) are \(1+2y\) and
\((1+y)/(1-y)\), respectively. In the latter case \(y<1\).
Thus the expansion of \(b_x-2h_x\) in these variables has
nonnegative coefficients, by expanding the geometric factors
and comparing each nonconstant monomial. It follows that
\(T_x-2h_x^2=(1+h_x)(b_x-2h_x)\) is nonnegative and
nonincreasing.

Let \(D_x=\log(1+h_x)>0\). The displayed expressions for \(y\)
give \(D_x\le\sum y\le V/(x-2)\) and
\(-y'\le y/(x-2)\). Since \(y/(1+y)\le\log(1+y)\),
\[
 -\frac{h'_x}{h_x}\le\frac{1}{x-2}\frac{D_x}{1-e^{-D_x}},
 \qquad
 n(1-h_m/h_n)\le n\log(h_n/h_m)
      \le\frac76\,\frac{5/3}{1-e^{-5/3}}<\frac{12}{5}.
\]
Here \(D_x<20/12\), the displayed function of \(D_x\) increases,
and the last bound follows by summing the exponential series for
\(e^{5/3}\) through degree six.

Set \(t=1-\lambda^2 h_m/h_n\). We have
\[
       0<nt<12/5+2A<22/5,\qquad t<11/35 .
\]
By (6) and monotonicity of \(T_x-2h_x^2\),
\[
 B_3\ge\frac{n^3h_n^2}{3}\left(1-\lambda^3(h_m/h_n)^2\right)
     \ge\frac{n^3h_n^2}{3}\left(1-(1-t)^{3/2}\right).
\]
On \(0\le t\le11/35\) concavity gives
\(1-(1-t)^{3/2}\ge 11t/8\). The endpoint follows by squaring
\((24/35)^{3/2}\le159/280\).
With \(s=7/5\) this proves
\[
       \frac{B_3}{B_2^2}\ge\frac{11}{6nt}>\frac{1}{s+A},        \tag{7}
\]
because \(11(s+A)/6>12/5+2A\) for \(A<1\).

Finally \(W_s^2\) is \((1+sz)R(z)\) composed with
\(z/(1-sz)\). For the coefficients \(\ell_i\) of the logarithm,
this composition replaces the first three by
\(\ell_1,\ell_2+s\ell_1,\ell_3+2s\ell_2+s^2\ell_1\).
It preserves \(\ell_1\ell_3-\ell_2^2-\ell_1^4/48\).
Thus \(w_1=(s+A)/2>0\) and direct expansion gives
\[
 \begin{split}
 \det\mathcal H_3(s)&=B_2/2+(s^2+2sA-A^2)/8>0,\\
 4\det\mathcal K_3(s)&=(s+A)(B_3+s^3/3)
                  -(B_2-s^2/2)^2-(s+A)^4/48>0 .
 \end{split}
\]
Indeed (7) pays for \(B_2^2\), the term \(s^2 B_2\) is positive,
and the remaining expression divided by \(s^4\) is
\((1+A/s)/3-1/4-(1+A/s)^4/48\), positive by concavity on
\(0\le A/s\le1\) and the two endpoint values. This proves
strictness through three. No bound on larger determinants follows
from the cubic calculation alone.

## A necessary test for arbitrary masses

For the polynomials \(U,L\) above consider the comparisons
\[
  A=f+\int f[x,t]\,d\alpha(t),\qquad B=f-\int f[x,t]\,d\beta(t),
  \qquad (A,B)=(L+h,U)\ \text{or}\ (U,L+h)
\]
of the [square root theorem](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md),
with \(h>0\). There is no normalization condition on the two
nonnegative measures of finite support on \([0,\infty)\).
In the first ordering every \(\mathcal K_k(s)\) for \(k\le n\)
must still be positive semidefinite.

To see this, write \(M_\gamma=\int(1-tz)^{-1}d\gamma(t)\).
By [identity (6)](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#eliminating-the-intermediate-polynomial),
modulo \(z^{n+1}\) we have
\[
  W_s^2=P Q,\qquad P=1+z M_\alpha,\qquad Q=(1-z M_\beta)^{-1}.
\]
Allowing support anywhere on the **real line**, the form
\(1+zM_\mu\) is equivalent by inversion to \(1-zM_\nu\), with
positive measures of finite support. Indeed for a real symmetric
matrix \(T\) write \(M_\mu=v^T(I-zT)^{-1}v\), using the diagonal
matrix of support points and the square roots of the masses.
Then
\[
  (1+zM_\mu)^{-1}=1-z v^T(I-z(T-vv^T))^{-1}v
\]
by multiplication, and the reverse operation adds \(vv^T\).
The spectral theorem gives the measures. The harmonic averages
\((u/P+(1-u)/Q)^{-1}\), \(0\le u\le1\), are therefore of the
form \(1+z M_\mu\). The finite quadrature for the
[geometric mean (5)](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#eliminating-the-intermediate-polynomial)
shows the same through index \(n\) for \(W_s\). Integrating
squares on the real line proves the asserted semidefiniteness.

## Two orders on one support

Use the rows \((1,0),(1,2),(1,2),(50,48)\) and \(q=n/u_n\).
The following finite assertions use the
[exact checker](verify_multivariate_shifted_square_root.py).
Run from the repository root with CPython 3.12 and python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_shifted_square_root.py
~~~

* At \(n=15\), \(s=26/5\) gives a positive odd polynomial at
  \(-s\) in the scaled coordinates. All eight leading principal
  minors of each of the two matrices through 15 are positive.
  Thus the shift certifies coprimality.
* At \(n=24\), no comparison in either ordering is possible for
  **any** \(s\le r\), even without normalization. Both actual
  polynomials are still coprime by a separate rational gcd.

Here are details of the exclusion. At \(n=24\) the scaled odd
polynomial is negative at \(-6\), so \(r<6\). Write
\(R=1+p_1 z+p_2 z^2+\cdots\). We have \(p_1>0,\ p_1^2<p_2\).
In the second ordering the quadratic coefficient of \(A^*/B^*\)
is \(p_1^2-p_2\), independent of \(s\), whereas
\((1+zM_\alpha)/(1-zM_\beta)\) has nonnegative coefficients.
In the first ordering \(s\ge-p_1\) is necessary by the linear
coefficient. On the remaining interval the table gives a strictly
negative leading principal minor of \(\mathcal K_{24}(s)\).

| Closed interval | Size \(d\) | Number of negative coefficients |
| --- | ---: | ---: |
| \([-p_1,1/4]\) | 3 | 10 |
| \([1/4,5/2]\) | 5 | 26 |
| \([5/2,6]\) | 9 | 82 |

To reproduce the sign calculation, use \(\sqrt{(1+sz)R(z)}\)
before composing with \(z/(1-sz)\). This does not change the
determinant. Indeed the moments starting at index one transform
by translating their variable by \(s\), since the coefficient
at \(z^{i+1}\) after composition is the sum of the old coefficients
at \(z^{l+1}\) times \({i\choose l}s^{i-l}\), \(0\le l\le i\).
This gives a triangular congruence with diagonal one, independently
of moment positivity.

Before composition the coefficient at index \(i\) has degree
at most \(i\) in \(s\). Thus the determinant \(D(s)\) of size
\(d\) has degree at most \(d^2\) by summing the indices in a
permutation term. Interpolate on the integers from zero through
\(d^2\). On each interval \([a,b]\) the checker verifies that
every coefficient through degree \(d^2\) of
\[
           (1+x)^{d^2}D\left(\frac{a+bx}{1+x}\right)
\]
is strictly negative. This includes the signs at both endpoints
and proves exclusion on the whole interval. The example limits
this comparison of the two shifted polynomials. It leaves other
transformations of the moments open.
