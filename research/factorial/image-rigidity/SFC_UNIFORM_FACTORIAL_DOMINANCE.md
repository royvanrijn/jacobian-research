# A dimension-free nonvanishing estimate at one factorial moment

Write \(\Lambda(X^a)=\prod_\nu a_\nu!\). For any integer
\(m\ge1\) set
\[
 N_a(m)=\left(\prod_\nu(ma_\nu)!\right)^{1/m},\qquad
 S(a,b)=\sum_{\nu:\max(a_\nu,b_\nu)>0}
             \frac{(b_\nu-a_\nu)^2}{\max(a_\nu,b_\nu)} .
\]
All exponents are ordinary nonnegative integers. For a distinguished
column \(a\), other columns \(b_j\), and complex \(z_j\) put
\[
 Z_m(z)=\Lambda\!\left[\left(\frac{X^a}{N_a(m)}
             +\sum_j z_j\frac{X^{b_j}}{N_{b_j}(m)}\right)^m\right],
 \qquad
 \eta(z)=\sum_j |z_j|\exp(-S(a,b_j)/64).
\]
Here and below the power inside a moment is taken **before**
applying \(\Lambda\). Let \(Z_m^{[h]}\) be the terms of \(Z_m\)
of total degree at most \(h=\lfloor m/16\rfloor\) in \(z\).

**Dominance theorem.** If \(\sum_j |z_j|\le10^{-30}\), then
\(Z_m(z)\ne0\). There is no restriction on dimension, number
of terms, order or exponent sizes.

In particular for \(a\ne b\), **every** root \(t\) of
\(\Lambda((X^a+tX^b)^m)\) satisfies
\[
       10^{-30}< |t|\,N_b(m)/N_a(m)< 10^{30}.                   \tag{1}
\]
Apply dominance at each endpoint. The
[profile-dependent annulus](MULTIVARIATE_UNIFORM_ROOT_ANNULUS.md)
and [bounded private degree estimate](MULTIVARIATE_BOUNDED_PRIVATE_ROOT_ANNULUS.md)
give much tighter results in parts of their ranges.
The point of (1) is a single absolute constant even for unbounded
curvature, private degrees and numbers of rows.

For [applications to windows](SFC_DISTINCT_DEGREE_WINDOWS.md)
we prove the following more precise assertion. Extend \(N_a(t)\)
to real \(t\ge1\) by Gamma functions.

**Vertex theorem.** There is a function \(\Phi(t,z)\), analytic
in the ratios and differentiable in \(t\), such that for
\(\eta(z)\le10^{-30}\)
\[
 \left|e^{-m\Phi(m,z)}Z_m^{[h]}(z)-1\right|<1/16.               \tag{2}
\]
The same estimate holds for the full \(Z_m\) under the stronger
hypothesis of the dominance theorem. On any differentiable path within this domain
of nonzero ratios, with dot denoting \(d/d\log t\),
\[
 \begin{split}
 |\Phi|&\le10^9\eta(z),\\
 |\dot\Phi|&\le10^9\sum_j |z_j|e^{-S(a,b_j)/64}
                                  (1+|\dot z_j/z_j|).          \tag{3}
 \end{split}
\]
Identically zero ratios can just be deleted. In particular (2)
allows many other coefficients as large as the distinguished one
when their columns are far away. The constants are chosen for ease
of verification.

[Barvinok, Theorem 1.2](https://arxiv.org/pdf/2002.07249v1)
gives a zero-free disk for Gaussian averages of products of
quadratic perturbations subject to a norm bound. Our measure is
product exponential and the perturbations can have arbitrary
degree. Here we change the Gamma shapes to cancel the linear
part of a random perturbation. Rotating the integration rays
keeps the absolute mass bounded independently of dimension.
It suffices to control the centered expansion through \(m/16\)
terms, because the remaining coefficients in a common scaling
variable admit a Cauchy estimate.

## 1. Normalization and convexity

On coordinates \(I=\{\nu:a_\nu>0\}\) put
\(d_j=(b_j-a)|_I\), and on the complementary coordinates put
\(P_j=\sum_{\nu\notin I}b_{\nu j}\). Write
\[
 \sigma_j=S(a,b_j)-P_j,\qquad
 \|v\|^2=\sum_{\nu\in I}|v_\nu|^2/a_\nu,\qquad l_j=\|d_j\|.
\]
Then \(l_j\le\sigma_j+2\). Indeed for an increasing row
\(b/a\le2+(b-a)^2/(ab)\le2+(b-a)^2/b\) since \(a\ge1\).
Thus \(l_j^2\le(2+\sigma_j)\sigma_j\).
All formulas allow empty coordinate sets.

On the active rows suppress the restriction symbol on \(a\).
For \(t\ge1\) write
\[
 G(x)=t^{-1}\sum_{\nu\in I}\log\Gamma(1+tx_\nu),\quad
 \mu_j=G(a+d_j)-G(a),\quad
 g_j(v)=d_j\cdot G'(a+v)-\mu_j.
\]
Use the log real on the positive axis and bilinear pairings.
The [reciprocal Gamma product](https://dlmf.nist.gov/5.8.E2)
gives for \(\Re w>0\)
\[
 \psi'(w)=\sum_{n\ge0}(w+n)^{-2},\qquad
 \frac1x\le\psi'(x)\le\frac1x+\frac1{x^2}\quad(x>0),\qquad
 |\psi'(1+w)|\le 1/\Re w,                                      \tag{4}
\]
where \(\psi=(\log\Gamma)'\). The inequalities follow by
integral comparison. Along the segment \(a+\theta d_j\),
\(0\le\theta\le1\), the second derivative of \(G\) in
\(\theta\) is at least \(\sigma_j/2\), by the first lower
bound in (4) and \(\max(a_\nu,b_{\nu j})\ge1\). Hence for
\(0<\theta\le1/2\)
\[
 \frac{G(a+\theta d_j)-G(a)}{\theta}-\mu_j
     \le -(1-\theta)\sigma_j/4\le-\sigma_j/8,\qquad
                       g_j(0)\le-\sigma_j/4 .                   \tag{5}
\]
On \(\|v\|\le10^{-4}\) the Hessian of \(G(a+v)\) as a
bilinear form has norm at most two by (4), so
\(|g_j(v)-g_j(0)|\le2l_j\|v\|\).

For \(t=m\) weight product exponential measure by
\(X^{ma}/N_a(m)^m\). On \(I\) this gives independent Gamma
variables of shapes \(A_\nu=1+ma_\nu\) and rate one. Outside
\(I\) retain independent mean-one exponentials. With
\[
 R_j(X)=X_I^{d_j}e^{-\mu_j},\qquad
 H_j(X)=\prod_{\nu\notin I}
            X_\nu^{b_{\nu j}}/((mb_{\nu j})!)^{1/m}
\]
we have \(Z_m=\mathbb E_A(1+\sum_j z_jR_j H_j)^m\). Each
\(R_j H_j\) has \(L^m\) norm one. By (5), for integers
\(1\le p\le m/2\) the \(L^p\) norm of \(R_j\) is at most
\(e^{-\sigma_j/8}\), using \(\theta=p/m\).
For the other rows
\[
               \|H_j\|_p\le (e p/m)^{P_j},                     \tag{6}
\]
by \((p b)!\le (p b)^{p b}\) and \((m b)!\ge(m b/e)^{m b}\).
When \(P_j=0\) the factor is one.

## 2. A small complex change of shape

For the auxiliary construction allow \(\eta(z)\le10^{-26}\).
Let \(J=\{j:P_j=0\}\) and set
\[
 B(v)=1+\sum_{j\in J} z_j e^{g_j(v)},\qquad
 p_j(v)=z_j e^{g_j(v)}/B(v)\quad(j\in J).
\]
There is a unique fixed point in \(\|v\|\le10^{-4}\) of
\[
                        v=\sum_{j\in J}p_j(v)d_j.               \tag{7}
\]
In fact \(\Re g_j(v)\le-\sigma_j/8+\log2\), so
\(|B-1|\le2\eta\), and
\[
           \sum_{j\in J}|p_j|(1+l_j)^2\le10^4\eta .
\]
For this and subsequent bounds one can use
\((u+3)^2e^{-u/16}\le 10^3\) for \(u\ge0\), by differentiation.
The derivative of the right side of (7) has norm at most
\(2\sum |p_j|l_j^2+2(\sum |p_j|l_j)^2<1/2\), by the
quotient rule. This proves contraction, \(\|v\|\le10^4\eta\)
and analytic dependence by locally uniform iteration.
The invertible linearization also gives differentiability in \(t\).

At this point define
\[
 \Phi=G(a+v)-G(a)-v\cdot G'(a+v)+\log B(v).                      \tag{8}
\]
The absolute value of the sum of the first three terms is
at most \(\|v\|^2\) by Taylor's formula with the Hessian bound.
Use the log near one for the last term. The differential in \(v\)
vanishes by (7). Thus along a path as in (3)
\[
 \dot\Phi=\dot G(a+v)-\dot G(a)-\sum_{j\in J}p_j\dot\mu_j
                                 +\sum_{j\in J}p_j\dot z_j/z_j,
\]
where \(\dot G\) differentiates at fixed argument. In one row
\((\dot G)'(x)=tx\psi'(1+tx)\), of modulus at most one for
real \(x\ge0\). On \(\Re x\ge a_\nu/2,\ |x|\le2\Re x\)
the second derivative is bounded by \(10/a_\nu\), by (4) and
\(|\psi''(1+w)|\le1/(\Re w)^2\) from the differentiated series.
Subtract the linear part at \(a\) from every increment, using
(7). The error for \(v\) is at most \(5\|v\|^2\). For \(d_j\)
it is at most \(5l_j^2\), since rows with \(|d|>a_\nu/2\)
cost at most \(2|d|\le4d^2/a_\nu\). This proves (3), also on
the enlarged domain.

## 3. Controlling the rotated measure

At \(t=m\) set \(T=A+mv\) and write \(T_\nu=S_\nu+iD_\nu\),
\(q_\nu=T_\nu/S_\nu\) on \(I\). Take independent real Gamma
variables of shapes \(S_\nu\) and rate one and denote them by
\(X_\nu\). Keep the other coordinates unchanged. In what
follows \(\mathbb E_T\) evaluates the active arguments at
\(q_\nu X_\nu\) and multiplies the product probability measure
by the complex density
\[
 \prod_{\nu\in I}
  \frac{\Gamma(S_\nu)q_\nu^{T_\nu}}{\Gamma(T_\nu)}
       X_\nu^{iD_\nu}\exp(-iD_\nu X_\nu/S_\nu).                  \tag{9}
\]
The log of a rotated argument means \(\log X_\nu+\log q_\nu\)
with principal log of \(q_\nu\). In one coordinate the
expectation of the power \(w\) equals
\(\Gamma(T_\nu+w)/\Gamma(T_\nu)\) whenever
\(\Re(T_\nu+w)>0\). Indeed integrate with rate \(q_\nu\) by
continuation of the Gamma integral in the right half-plane.
This identity also proves that the total mass is one.

The modulus of (9) is at most two. To see the cancellation
in one row, omit subscripts and use the reciprocal Gamma
product again. The log modulus of \(\Gamma(S)/\Gamma(T)\)
is \(\tfrac12\sum_{n\ge0}\log(1+D^2/(S+n)^2)\).
The integral from zero to infinity in place of this sum is
\(D\arctan(D/S)-(S/2)\log(1+D^2/S^2)\), exactly the negative
of \(\log|q^T|\). The sum exceeds its integral by at most
its first term. Since \(S_\nu\ge m a_\nu/2\), summing the
remainders costs at most \(2\|v\|^2\).

All \(L^p\) bounds below use the real probability measure of
shapes \(S_\nu\), without (9). For any complex vector \(w\)
on \(I\) write
\[
    \xi(w)=w\cdot(\log(qX)-G'(a+v)).
\]
For integers \(1\le p\le m\),
\[
                   \|\xi(w)\|_p\le200\|w\|\sqrt{p/m}.           \tag{10}
\]
First replace each centering by \(\psi(S_\nu)\) for
\(\log X_\nu\). For real \(w\) and a real scalar \(u\) with
\(|u|\|w\|\le m/4\), the centered linear combination \(Y\)
of the real logs satisfies
\(\log\mathbb E e^{uY}\le10u^2\|w\|^2/m\).
This is Taylor's formula for log Gamma, since on the segment
\(S_\nu+\theta u w_\nu\ge ma_\nu/2\) by \(\|v\|\le10^{-4}\),
and (4) bounds the second derivative.
Use \(u=\sqrt{pm}/(4\|w\|)\) for nonzero \(w\) and
\(|Y|^p\le p!u^{-p}(e^{uY}+e^{-uY})\).
Apply this separately to real and imaginary parts.
For the deterministic centering difference use
\[
           |\psi(S)+\log q-\psi(T)|\le |D|/S^2 .
\]
Indeed on the vertical segment the difference between
\(\psi'(z)\) and \(\int_0^\infty(z+x)^{-2}dx=1/z\)
is bounded by the integral of \(2(S+x)^{-3}\).
Summing with weights \(w\) costs at most
\(4\|w\|\|v\|/m\) by Cauchy–Schwarz. This proves (10).
The same real exponential bound gives
\[
                 \|e^{-\theta\xi(v)}\|_p\le2
                     \quad(0\le\theta\le1,\ p\le m).             \tag{11}
\]

Finally, for integral \(1\le p\le m/4\)
\[
                         \|R_j(qX)\|_p\le2e^{-\sigma_j/16}.      \tag{12}
\]
Compare the log norm with its value for the original shapes
\(A\) and unrotated arguments. The change in the Gamma increments
is bounded by
\[
 \sum_\nu |d_{\nu j}|\int_0^1
    |\psi(S_\nu+u p d_{\nu j})-\psi(A_\nu+u p d_{\nu j})|du
                       \le 6l_j\|v\|.
\]
Use (4) on real arguments at least \(ma_\nu/2\).
The rotation costs at most \(2l_j\|v\|\) using
\(\log|q_\nu|\le |D_\nu|/S_\nu\). Now use (5) and
\(l_j\le\sigma_j+2\).

## 4. Canceling the linear term

Use \(U=\xi(v)=\sum_{j\in J}p_j\xi(d_j)\) and define
\[
  1+W=e^{-U}\left(1+\sum_{j\in J}p_j(e^{\xi(d_j)}-1)
               +\frac1B\sum_{j\notin J}z_j R_j(qX) H_j\right).
\]
Here \(qX\) always means the rotated active coordinates.
For the moment identity, \(W\) is interpreted as a function
of those arguments inside \(\mathbb E_T\), rotated only once.
Equivalently \(1+W=e^{-U}(1+\sum_j z_jR_j(qX)H_j)/B\).
Then
\[
            e^{-m\Phi}Z_m=\mathbb E_T(1+W)^m.                    \tag{13}
\]
Indeed \(e^{-mU}\) subtracts \(mv\) from the shape and
contributes the constant \(e^{m v\cdot G'(a+v)}\).
The Gamma normalization ratio from \(T\) back to \(A\) is
\(\exp(m(G(a)-G(a+v)))\). This proves (13) termwise
by (9).

We claim that for \(1\le k\le h\),
\[
                         \|W\|_k\le10^{16}\eta\, k/m .            \tag{14}
\]
To see this, separate the following three expressions.

* The term \(e^{-U}(1+U)-1=-U^2\int_0^1 u e^{-uU}du\)
  has norm at most \(2\|U\|_{4k}^2\), by (11).
* The remaining terms from \(J\) are
  \(e^{-U}\sum p_j(e^{\xi(d_j)}-1-\xi(d_j))\).
  Use \(|e^x-1-x|\le |x|^2(1+|e^x|)\) by integration.
  By Hölder with exponents \(2k,4k,4k\) their norm is at most
  \[
       2\sum_{j\in J}\|\xi(d_j)\|_{8k}^2
               (|p_j|+2|z_j|\|R_j(qX)\|_{4k}).
  \]
  Here \(p_je^{\xi(d_j)}=z_jR_j(qX)/B\).
* For the terms outside \(J\) the bound is
  \(4\sum |z_j|\|R_j(qX)\|_{2k}\|H_j\|_{2k}\), by independence
  and (11). Since \(P_j\ge1\), (6) gives
  \(\|H_j\|_{2k}\le16(k/m)e^{-P_j/2}\) for \(k\le m/16\).

Use (10), (12), \(\|v\|\le10^4\eta\) and
\((u+3)^2e^{-3u/64}\le10^3\) for \(u\ge0\). For example
the middle bound is at most
\(2\cdot200^2\cdot8(k/m)(10^4+4\cdot10^3)\eta\).
These estimates give (14). Inactive coordinates only occur
in the last bound, where even one unit gives the necessary
factor \(k/m\).

## 5. From finitely many terms to a relative bound

Fix \(\eta(z)\le10^{-30}\), replace \(z\) by \(\lambda z\)
and use the disk \(|\lambda|\le1024\), within the enlarged
domain. Let
\[
               L(\lambda)=\sum_{k=0}^h\binom mk\mathbb E_T W^k .
\]
All dependence on \(\lambda\), including the change of shape,
is understood. By (9), (14) and \(\binom mk\le(em/k)^k\)
we have
\[
             |L(\lambda)-1|\le
           2\sum_{k=1}^h(10^{16}e\,\eta(\lambda z))^k<1/1000 .
\]
Every \(\mathbb E_T W^k\) through \(k=m\) is holomorphic
there and vanishes to order at least \(k\) at zero for \(k>0\).
Indeed expand the powers and use the exact Gamma evaluations.
With \(l\le k\) factors from \(1+W\), all final active shapes
have real parts at least
\(1+(m-l)(a_\nu+\Re v_\nu)\ge1\).
For the order at zero one may differentiate the unrotated
Gamma integral near \(\lambda=0\) instead. In that integral
use \(\log X\) and the shape \(T\) with rate one. It gives
the same evaluations by (9). Each factor \(W\) is holomorphic
and zero at \(\lambda=0\) for fixed positive arguments.
Differentiation under the integral is justified by the same
positive shape margins, with fixed log powers integrable
at zero and exponential decay at infinity. This also avoids
differentiating a rotation depending on real parts.

By (13), \(L\) agrees through degree \(h\) with
\(e^{-m\Phi}Z_m\), hence also with \(e^{-m\Phi}Z_m^{[h]}\).
We bound the latter on the disk. If \(h>0\), use (5) and
(6) at \(p=h\) for each monomial in the truncated expansion,
applying Hölder to its at most \(h\) factors. The resulting
sum is bounded by \((1+\eta(\lambda z))^m\) before the
exponential correction. For \(h=0\) the polynomial is one.
For the full \(Z_m\) under \(\sum |z_j|\le10^{-30}\)
the triangle inequality in \(L^m\) gives
\((1+1024\cdot10^{-30})^m\). By (3) the corrected expression
in either case has modulus at most \(e^{0.001m}\).

The difference from \(L\) thus has modulus at most
\(3e^{0.001m}\) on the disk and a zero of order at least
\(h+1\) at its center. At \(\lambda=1\) it is bounded by
\[
                 3e^{0.001m}1024^{-h-1}<1/100
\]
since \(m<16(h+1)\). Together with the bound on \(L-1\)
this proves (2) and the full dominance assertion.
