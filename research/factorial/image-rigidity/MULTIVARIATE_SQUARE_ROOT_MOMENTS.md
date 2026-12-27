# A square root test and an obstruction for two positive measures

Take any distinct nonnegative integer exponent columns \(a,b\) and put
\[
 P_j(z)=\sum_{k=0}^j {j\choose k}
   \prod_i \frac{(ja_i+k(b_i-a_i))!}{(ja_i)!}\,z^k .
\]
This normalizes the ordinary factorial moment to constant term one.
Fix \(n\ge1\), put \(m=n+1\), and set
\[
 U(x)=x^mP_m(1/x),\qquad L(x)=x^mP_n(1/x).
\]
In this note the lower polynomial has its extra zero at the origin.

For \(h>0\) let \((A,B)\) be either ordering of \(U,L+h\).
Call the following a comparison, with \(f\) monic real of degree \(m\)
and \(\alpha,\beta\) nonnegative measures of finite support on
\([0,\infty)\), possibly zero.
\[
 A=f+q_\alpha,\quad B=f-q_\beta,\qquad
 q_\gamma(x)=\int\frac{f(x)-f(t)}{x-t}\,d\gamma(t).                 \tag{1}
\]
A normalized comparison additionally requires \(d\alpha=t\,d\sigma\)
for a probability measure \(\sigma\) on the same half-line, allowing
an atom at zero. This condition occurs in both directions of the
[intermediate polynomial proof](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md)
and in the [Newton division proof](MULTIVARIATE_PRIVATE_NEWTON_DESCENT.md).

Write \(A^*(z)=z^m A(1/z)\) and similarly for the other monic
polynomials of degree \(m\). Define
\[
 C=\frac{A^*}{B^*}=1+\sum_{j\ge1}c_jz^j,\qquad
 W=\sqrt C=1+\sum_{j\ge1} w_jz^j,\qquad w_0=1 .
\]

**Theorem.** For fixed \(h\) and ordering, a normalized comparison
exists exactly when \(w_0,\ldots,w_m\) are the first \(m+1\) moments
of a probability measure of finite support on \([0,\infty)\).
Every comparison proves coprimality at the given orders. Even without
normalization, if \(m\ge4\) every comparison requires
\[
 J=c_1c_3-c_2^2+c_1^4/16\ \ge 0 .                               \tag{2}
\]
This test is independent of \(h\) and the ordering.

Suppose the only private row is \((1,0)\), and on the shared rows
write \(d_i=b_i-a_i\) and \(V=\sum_i d_i^2/a_i\). If
\[
     \sum_i d_i=0,\qquad V>0,\qquad n\ge1000(1+V),                \tag{3}
\]
then \(J<0\). Thus (1) is impossible for these orders, with arbitrary
intermediate polynomial and arbitrary masses. For example, even
\((1,0),(1,2),(2,1)\) fails the test for \(n\ge2500\), although
[the theorem for two shared units](MULTIVARIATE_PRIVATE_TWO_SHARED_UNITS.md)
gives coprimality for this profile at every order.

## Why a comparison suffices

Both \(U,L\) are nonnegative on the positive half-line including zero.
By the [two-measure cancellation](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#two-positive-measures),
at a common nonreal zero \(x\) of \(U,L\), integrating \(U(t)/(x-t)\)
against the measure assigned to \(L+h\) and \(L(t)/(x-t)\) against
the one assigned to \(U\) gives a sum equal to \(h\) or \(-h\).
The two imaginary parts have the same weak sign, strictly so if the
respective numerator has positive integral. A nonzero real sum is
impossible. The even order has no real zero since its unnormalized
moment integrates an even power of a nonzero real polynomial against
the positive exponential density on the orthant. The rational
polynomials \(P_m,P_n\) have constant term one, so reversal gives
coprimality over the complex numbers and hence by a rational Bézout
identity over any characteristic-zero field.

## Eliminating the intermediate polynomial

Write \(M_\gamma(z)=\int(1-tz)^{-1}\,d\gamma(t)\).
We first prove the reciprocal equivalence
\[
 P=M_\sigma\quad\Longleftrightarrow\quad
 P^{-1}=1-z M_\beta,                                            \tag{4}
\]
where \(\sigma\) is a probability measure and \(\beta\) is
nonnegative, both of finite support on \([0,\infty)\).

Indeed \(M_\sigma\) is the first diagonal entry of \((I-zT)^{-1}\)
for a real positive semidefinite matrix \(T\). Take the diagonal
matrix of support points in an orthonormal basis starting with the
vector of square roots of the masses. Write
\[
 T=\begin{pmatrix}a&b^T\\ b&D\end{pmatrix}
\]
with \(D\) diagonal after a further orthogonal change of basis.
Block elimination gives
\(P^{-1}=1-z(a+z b^T(I-zD)^{-1}b)\).
If \(D_{ii}=t_i=0\) then \(b_i=0\). Completing squares gives
\(a\ge\sum_{t_i>0} b_i^2/t_i\). Assign mass \(b_i^2/t_i\) at
each \(t_i>0\) and the remainder of \(a\) at zero to obtain \(\beta\).
Conversely take the positive atoms \(t_i\) of \(\beta\) for the
diagonal of \(D\), put \(b_i=\sqrt{t_i\beta(\{t_i\})}\) and take
\(a\) equal to the total mass. Completing squares again gives
\(T\ge0\), whose spectral measure at the first vector gives \(\sigma\).

If \(P,Q\) both have the left form in (4), the coefficients of
\(\sqrt{PQ}\) up through any finite order \(m\) also have this
form for a single measure. Use
\[
 \sqrt{PQ}=\frac1\pi\int_0^\pi
   \left(\frac{s}{P}+\frac{1-s}{Q}\right)^{-1}d\theta,\qquad
                  s=(1+\cos\theta)/2 .                         \tag{5}
\]
For real \(z\) near zero this follows by substituting
\(\tan(\theta/2)\). The series expansions converge uniformly for
sufficiently small \(z\). By (4) each integrand is a probability
moment series, since its reciprocal takes a convex combination of
the two measures on the right of (4). The coefficient at degree
\(j\) is a polynomial in \(s\) of degree at most \(j\), by series
inversion with constant term one. Through degree \(m\) integration
can be replaced by taking the mean at the \(m+1\) points
\(\theta_i=(2i+1)\pi/(2m+2)\), \(0\le i\le m\). Indeed all
cosine harmonics of orders 1 through \(m\) have mean zero there
by the geometric sum. This proves the assertion with finite support.

Put \(F=f^*\). Reversing the divided differences of each monomial
shows that (1) is equivalent to the two identities
\[
        A^*/F\equiv 1+z M_\alpha,\qquad
        B^*/F\equiv 1-z M_\beta \pmod {z^{m+1}} .                \tag{6}
\]
Under normalization the first right side is \(M_\sigma\).
By (4) the reciprocal of the second is another probability moment
series. Equation (5) now gives the required moments of \(W\).

Conversely suppose \(P=M_\sigma\equiv W\bmod z^{m+1}\).
Take \(F\) to be the truncation of \(A^*/P\) through degree \(m\).
This is also the truncation of \(B^*P\). Then \(f(x)=x^m F(1/x)\)
is monic, and (4) supplies the second measure in (6). Taking
\(d\alpha=t\,d\sigma\) gives the first one, proving the equivalence.

### A finite sufficient test

For \(m=2d+1\) it suffices that both
\((w_{i+j})_{0\le i,j\le d}\) and \((w_{i+j+1})_{0\le i,j\le d}\)
be positive definite. The first defines an inner product on
polynomials through degree \(d\). The second gives a positive
self-adjoint operator \(T\) via
\(\langle Tt^i,t^j\rangle=w_{i+j+1}\). Thus \(Tt^i=t^{i+1}\)
for \(i<d\), so the spectral measure at \(1\) gives moments through
\(2d\) by pairing two powers. Pairing \(Tt^d\) with \(t^d\)
gives the last moment. For \(m=2d\) require positive definiteness
at sizes \(d+1,d\), respectively. Choose \(w_{2d+1}\) large enough
to complete the second matrix by a positive Schur complement and
apply the odd case. This sufficient test leaves singular cases open.

In particular, when \(A=L+h\), increasing \(h\) increases \(w_m\)
with slope \(1/2\) while fixing all earlier entries. In this ordering
the same argument allows one to check just the two positive definite
matrices available through index \(m-1\) and then choose \(h\) large.

## A necessary inequality without normalization

Write \(a_i,b_i\) temporarily for moments of \(\alpha,\beta\).
From (6), with \(c=c_1\),
\[
 c=a_0+b_0,\qquad c_2=a_1+b_1+b_0c,\qquad
 c_3=a_2+b_2+b_1c+b_0c_2 .
\]
Consequently
\[
 cc_3-c_2^2=c(a_2+b_2)-(a_1+b_1)^2+c(a_0b_1-b_0a_1).
\]
If both masses are positive, put \(v=a_1/a_0-b_1/b_0\).
By the two variance inequalities the right side is at least
\(a_0b_0(v^2-cv)\ge-a_0b_0c^2/4\ge-c^4/16\). If a measure
is zero the variance inequality for the other suffices.

For \(\log C=\sum_{i\ge1}\ell_i z^i\), direct expansion gives
\[
 J=4(w_1w_3-w_2^2)=\ell_1\ell_3-\ell_2^2-\ell_1^4/48 .           \tag{7}
\]
Thus inversion of \(C\) preserves the test. The term \(h z^m\) has
no effect for \(m\ge4\), and replacing \(z\) by \(\lambda z\)
multiplies \(J\) by \(\lambda^4\). The coefficient \(1/16\) in
(2) is sharp for (6) alone. For any \(c>0\) take masses \(c/2\)
at \(c/2\) and zero respectively. Both variances vanish and
\(v=c/2\).

## Uniform failure for balanced shared rows

Use the hypotheses (3). Write \(P_{j,k}=[z^k]P_j(z)\).
For \(k\le n\) the private row cancels the falling factorial in
the binomial coefficient, so
\[
 P_{n,k}=\frac1{k!}\prod_i\frac{(na_i+kd_i)!}{(na_i)!},
 \qquad
 T(k)=\frac{P_{n+1,k}}{P_{n,k}}=
    \prod_i\prod_{l=1}^{a_i}\left(1+\frac{kd_i}{na_i+l}\right).
                                                                    \tag{8}
\]
All indices in this section are shared. Rescale \(z\) by
\(1/P_{n,1}\), writing \(p_k=P_{n,k}/P_{n,1}^k\).

Extend \((k+1)P_{n,k+1}/P_{n,k}\) to \(G(t)\) by multiplying
the factors
\[
 \begin{array}{ll}
 na_i+d_it+l,\quad 1\le l\le d_i & (d_i>0),\\
 (na_i+d_it-l)^{-1},\quad 0\le l<|d_i| & (d_i<0).
 \end{array}
\]
On \(0\le t\le2\) each linear expression is at least
\((n-3)a_i\), since \(d_i\ge-a_i\). Hence
\(0\le G'/G\le V/(n-3)\le2V/n\), so
\[
 \tfrac12\le p_2\le e^{2V/n}/2<0.502,\qquad
 \tfrac16\le p_3\le e^{6V/n}/6<0.168 .                            \tag{9}
\]
Indeed \(k!p_k=\prod_{j=0}^{k-1}(G(j)/G(0))\).

Set \(E=V/(2n^2)>0\) and \(L_j=\sum_{i,l}(d_i/(na_i+l))^j\)
using the ranges in (8). The right endpoint sum
\(\sum_{l=1}^{a}(na+l)^{-1}\) differs from
\(\int_0^1(n+t)^{-1}dt\) by at most \(1/(2an^2)\), by integrating
the derivative bound \(1/n^2\) on each subinterval. The integral
cancels from \(L_1\) since the signed gaps sum to zero. Using
\(|d_i|\le d_i^2\) gives
\[
   |L_1|\le E,\qquad V/(n+1)^2\le L_2\le 2E,\qquad
   \max_{i,l}|d_i|/(na_i+l)\le V/n\le 1/1000 .
\]
Let \(r=-L_1/E\), so \(|r|\le1\). Taylor expansion of the
logarithms in (8) gives, for \(1\le k\le3\),
\[
 \left|\frac{\log T(k)}{E}+rk+k^2\right|
 \le\frac{2k^2}{n}+\frac{2k^3 V}{3n(1-3V/n)} < 0.019.              \tag{10}
\]
Here the quadratic error uses \(1-(n/(n+1))^2\le2/n\), and the
cubic tail uses \(L_2\) times the largest absolute factor argument
before multiplication by \(k\). For the final bound use
\((1+V)/n\le1/1000\) in the two terms together. Since
\(E\le 1/(2\cdot10^6)\) and \(|\log T(k)|\le13E\), the exponential
remainder is bounded by \((13E)^2e^{13E}/2<0.001E\).
Thus for \(\delta_k=T(k)-1\),
\[
             |\delta_k/E+rk+k^2|\le0.020 .                      \tag{11}
\]

Compute (2) for the scaled ratio \(P_{n+1}/P_n\). Its coefficients
through degree three satisfy
\[
 c_1=\delta_1,\qquad c_2=p_2\delta_2-c_1,\qquad
 c_3=p_3\delta_3-c_2-p_2c_1 .
\]
Replacing \(p_2,p_3\) by \(1/2,1/6\) and \(\delta_k/E\) by
\(-rk-k^2\) gives \((-r-1,-1,0)\) for the three scaled coefficients
\(c_j/E\). By (9) and (11)
\[
      |c_1/E|\le2.02,\qquad |c_2/E+1|\le0.044,\qquad
      |c_3/E|\le0.09 .
\]
Indeed the second error is at most
\(0.002\cdot6+0.502\cdot0.020+0.020\), and the third at most
\((0.168-1/6)\cdot12+0.168\cdot0.020+0.044+
0.002\cdot2+0.502\cdot0.020\).
Consequently
\[
      J/E^2\le 2.02\cdot0.09-0.956^2+2.02^4 E^2/16<0 .
\]
This proves the obstruction in (3) for both orderings. It concerns
the specified reversal and padding, leaving open changes of
variable and other ways of comparing the two orders.

## A test for fixed profiles, including fully shared columns

Here assume \(a_i>0\) for every row, allow \(b_i=0\), and use
**all** rows in the following sums. Fix the exponents and put
\[
 d_i=b_i-a_i,\quad D=1+\sum_i d_i,\quad
 X=\sum_i d_i^2/a_i-1,\qquad B_3=1+\sum_i d_i^3/a_i^2 .
\]
With \(J\) evaluated after scaling by \(1/P_{n,1}\),
\[
 \lim_{n\to\infty}48 n^4 J=
 8D(3D-2)(3X^2-B_3)-12(2D-1)^2X^2-D^4 .                         \tag{12}
\]
In particular a strictly negative right side precludes comparison
at all sufficiently large orders in these column coordinates.
For one fully shared row \((H,H+1)\) the expression is
\(4-168/H+20/H^2\), negative for every integer \(1\le H\le41\).

To verify (12), take \(G_n(t)\) to be the previous product over
all rows multiplied by \(n-t\) to account for the binomial
coefficient. For fixed \(k=1,2\), put \(r_k=G_n(k)/G_n(0)\).
Expanding each logarithm gives, for a constant \(K\) independent
of \(k,n\),
\[
 \log r_k=kX/n+(kK-k^2 B_3/2)/n^2+O(n^{-3}).
\]
Indeed the \(n-t\) factor contributes \(-k/n-k^2/(2n^2)\),
and row \(i\) contributes \(d_i^2 k/(na_i)\) and
\(-d_i^3 k^2/(2n^2a_i^2)\), with its remaining second order
term linear in \(k\). Thus \(r_1r_2-3r_1+2\) has leading
expansion \((3X^2-B_3)/n^2+O(n^{-3})\). The coefficients of
\(\log P_n\) through degree three, excluding the constant, are
\[
 u_n,\qquad u_n^2(r_1-1)/2,\qquad
 u_n^3(r_1r_2-3r_1+2)/6,\qquad u_n=G_n(0)=P_{n,1}.
\]
All are rational functions of \(n\), with \(u_n\sim c n^D\)
for a constant \(c>0\). Their Laurent expansions at infinity
can therefore be differenced termwise, with the difference of
an \(O(n^j)\) remainder being \(O(n^{j-1})\). Taking the forward
difference first, then dividing the coefficient at degree \(k\)
by \(u_n^k\), gives
\[
 \ell_1=D/n+O(n^{-2}),\quad
 \ell_2=(2D-1)X/(2n^2)+O(n^{-3}),\quad
 \ell_3=(3D-2)(3X^2-B_3)/(6n^3)+O(n^{-4}).
\]
Substitution into (7) proves (12). A zero limit, as in (3),
requires finer estimates.
