# Shifted functional moments for one private unit

Delete equal rows, orient the private row as \((1,0)\), and let
the remaining rows be positive integer pairs \((a_i,b_i)\).
Write \(d_i=b_i-a_i\) and
\[
 S=\sum_i d_i^2/\max(a_i,b_i),\qquad
 Q_m(z)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{z^k}{k!}.
\]

**Theorem.** For \(S\le3/10\), the arguments of the roots of
\(Q_n\) and \(Q_{n+1}\) are disjoint for every \(n\ge1\).
Every root at order \(m\ge14\) is simple. In particular SFC(2)
holds on these supports over any characteristic-zero field.

Indeed independent positive rescaling preserves arguments and
coprimality over the complex numbers gives a rational Bézout identity.
The support cases of [Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
do not give this comparison for arbitrary shared rows of both signs.
For \(n<14\) use the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md).

The [normalized motion proof](MULTIVARIATE_PRIVATE_ONE_NORMALIZED_MOTION.md)
reaches \(3/20\). Its final geometric comparison already fails at
\(1/4\). Here multiplying the test products by \(w-1\) removes an
endpoint term. We compare the resulting recurrence only up to a
fraction of the order for the larger roots, then bound all higher
moments directly. We also use the normalization of the coefficient
ratios as probability generating functions.

## Initial separation in logarithmic coordinates

**Lemma.** Put \(N=n+1,\ \epsilon=1/(nN)\). At roots
\(E_n(nu)=E_N(Nv)=0\), where \(E_m(w)=\sum_{k=0}^m w^k/k!\),
write \(\delta\) for the smaller angular distance in radians and
\(l=|\log(|u|/|v|)|\). Then
\[
 \delta>k\sqrt{l^2+\delta^2}+b\epsilon,\qquad
 (k,b)=
 \begin{cases}
 (1/2,31/10)&14\le n<256,\\
 (1/3,7/4)&n\ge256 .
 \end{cases}                                                     \tag{1}
\]
The [checker](verify_multivariate_private_one_shifted_moments.py)
uses the [section isolator](verify_multivariate_private_one_root_flow.py)
to verify the finite case on every pair with the chord
\(|u/|u|-v/|v||\) in place of \(\delta\). The left side minus
the right side increases with this variable.

### Sharper localization from the phase

For \(n\ge256\) use [the exponential remainder estimates](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-remainder-and-its-radial-derivative)
(2) through (6) and [the sign of the remainder](MULTIVARIATE_PRIVATE_ONE_NORMALIZED_MOTION.md#the-sign-of-the-remainder).
For order \(m=n,N\), put
\[
 J_m(z)=1-e^{-mz}E_m(mz),\quad T_m(z)=\int_0^m(1-t/m)^m e^{zt}\,dt,
 \quad A_m(z)=(1-z)T_m(z).
\]
At either root of its own order write \(r=|z|,\ x=\sqrt m(1-r)\),
\(Z=\sqrt m|1-z|,\ y=\sqrt m|\arg z|\). We have
\(r>.27,\ y\ge x>1.36,\ Z<2.3x,\ r e^{1-\Re z}>1\).
In fact
\[
 x>1.55,\qquad Z<2.06x,\qquad
 \big|\log |J_N(z)/J_n(z)|\big|<2.7x/n.                           \tag{2}
\]
To see this take \(\Im z\ge0\). Since \(\Im z<2.08(1-r)\),
the sign result gives \(\Im A_m\le0\), hence
\(0\le\arg T_m\le\arctan(2.08)\). If \(x\le1.55\), then \(y>3\)
by the phase test, since
\(3(1.55)+27/96+3/16+\arctan(2.08)<2\pi\).
But \(r>.90,\ |A_m|>.71\), and the earlier lower bound gives
\[
 \log|J_m|\ge (Z^2-x^2)/2-x^2/2-x^3/(3\sqrt m\,r)
                       -\log(2.6 Z/(.71r))>0.
\]
Indeed evaluate at \(y=3\) by monotonicity in \(Z>1\), using
\((Z^2-x^2)/2\ge .90(4.5-81/(24\cdot256))\) there and
\(Z\le\sqrt{9+1.55^2}\). This contradicts \(J_m=1\).

Now let \(q=2.06\) and \(L=\log(2.6 qx/(.71r))\). Check
\(q^2>2+2(1-r)/(3r)+2L/x^2\) and \(L+1.6<2.7x\).
Use the intervals with left endpoints \(1.55,1.6,1.8,2.2,3,5\),
the last unbounded, and lower bounds on \(r\) respectively
\(.9,.8875,.8625,.8125,.6875,.27\). Both log quotients decrease
with \(x\) after inserting these radius bounds. The first test
excludes \(Z\ge qx\) by the same lower bound for \(\log|J_m|\).
The second gives (2) by the comparison of the two orders in the
earlier proof, where the \(T\) and constant changes cost at most
\(1.09/n\) and \(.5/n\).

### The short integral

Suppose (1) fails. For \(l\ge100/n^2\) we get \(\delta<.375l\)
by substitution. On the path from the outer to the inner root
\(z=z_0 e^{(-1+i\mu)t},\ 0\le t\le l,\ |\mu|\le.375\),
we have \(|\Im z|\le1.81(1-|z|)\) by (2) and the path length.
For the inner order \(j\), along this path
\[
 -\partial_t\log |J_j(z)|
 =j\Re((1-i\mu)(1-z)/A_j(z))\ge .247j(1-|z|).
\]
Indeed \(\sqrt j(1-|z|)>1.35\). As in the sign proof, for
\(|\Im z|\ge.375(1-\Re z)\) use
\((1-.375\cdot1.81)/1.29>.247\). Otherwise use the disk for
\(1/A_j\), giving \((1-.375^2-.29(1+.375^2))/(1-.29^2)>.247\).
Thus \(.247jl\le2.7\sqrt N/n\).

Put \(D=N-nu/v=X+iY\), \(s=\sqrt{l^2+\delta^2}\).
We obtain \(s<.003,\ |D-1|\le ns e^s<11.75/\sqrt n\).
For \(l<100/n^2\) the same estimates follow directly since
\(\delta<37.5/n^2\) by substitution. As
\(ns\le e^s |D-1|\) (use
\(|e^w-1|\ge |w|-.51|w|^2\ge |w|e^{-|w|}\)
for \(|w|\le.003\)), failure of (1) gives
\[
 |Y|\le ne^s\delta\le .34|D-1|+1.8/n,\qquad |Y|<.26.
\]
For the last bound use \(e^s<1.004\) in
\(e^s(e^s|D-1|/3+1.75/n)\).

By the [exact short integral](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-short-integral-between-the-roots),
\(1=\int_0^D(1-t/N)^n e^{vt}\,dt\). Here \(X>0,\ |D|<1.75\).
If \(\Re v\le0\), the horizontal then vertical path bounds its
modulus by
\[
 (1-e^{-.996X})/.996+.26e^{.27-.996X}<1
\]
using \(n/N>.996\) and
\(.26+n(.26)^2/(2(N-X)^2)<.27\). Therefore \(\Re v>0\) and
\(r=|v|>1/e>.36\).
On the straight segment,
\[
 |n\log(1-t/N)+t|\le N^{-1}\left((1+.26^2)/2+
           1.75^2/(2N)+1.75^3/(3(N-1.75))\right)<.56/N,
\]
since \(|t(2-t)|\le1+.26^2\) by squaring. Replacing the integrand
by \(e^{-(1-v)t}\) costs at most \(1.29/n\). Hence
\[
 D_0=-\log(v)/(1-v)=\int_0^1\frac{ds}{1-s(1-v)},\qquad
 |D-D_0|\le1.36/(nr).
\]
Indeed \(|e^{-(1-v)D}/v-1|\le1.29|1-v|/(nr)\) and taking the log
costs a factor at most \(1/(1-2(1.29)/(.36n))\). The branch is
unambiguous since \(|\Im((1-v)D)|\le1.75+.26\) and
\(\theta=|\arg v|<\pi/2\).

Let \(b_0=|\Im v|>0\). Then \(|\Im D_0|\ge b_0/2\).
Also
\[
 \frac{|\Re(D_0-1)|}{|\Im D_0|}
 =\frac{|1-\Re v-p|1-v|^2|}{b_0},\quad
 p=\frac{\int_0^1 s^2|1-s(1-v)|^{-2}\,ds}
         {\int_0^1 s|1-s(1-v)|^{-2}\,ds}\in[1/2,1].
\]
Pair \(s\) and \(1-s\) to see the lower bound on \(p\), since
the squared denominator is smaller on the right of each pair.
At \(p=1/2\) the ratio is \((1-r^2)/(2r\sin\theta)\). At \(p=1\)
a positive numerator before taking absolute values is already
covered by \(p=1/2\), and a negative one costs at most
\((r-\cos\theta)/\sin\theta\le1\).
Since \((1-r)^2\le2r(1-\cos\theta)\), the ratio is at most
\((1+r)/(2\sqrt r\cos(\theta/2))\). Thus
\(|\Im D_0|\ge k_0 |D_0-1|\) with \(k_0=.52\), improved to
\(.67\) when \(\theta<.5\) (then \(r>.5\)).
Consequently
\[
 (1-.34/k_0)b_0/2\le (1.34\cdot1.36/r+1.8)/n.
\]
For \(\theta\ge.5\) use \(b_0>.36\cdot.479\).
For \(.25\le\theta<.5\) use \(b_0>.5\cdot.247\).
For \(\theta<.25\) use \(r>.75\) and
\(b_0>.75\cdot.98\cdot1.54/\sqrt n\) by (2).
Each case contradicts the display, proving (1).


## Multiplying the test product by \(w-1\)

Put \(h=1/m\). For each row write \(D=|d_i|,\ \sigma=\operatorname{sign}d_i\)
and take one factor for each \(\ell=1,\ldots,D\) if increasing,
or \(\ell=0,\ldots,D-1\) if decreasing. Use the same interpolation
as in [normalized motion](MULTIVARIATE_PRIVATE_ONE_NORMALIZED_MOTION.md#positive-interpolation-and-normalized-functionals),
\[
 \beta=\frac{D}{a_i+\sigma\ell h},\quad
 G(w)=\prod\left(\frac{1+\sigma t\beta w}{1+\sigma t\beta}\right)^\sigma,
 \quad(k+1)p_{k+1}=mG(kh)p_k,\quad p_m=1,\quad 0\le t\le1.
\]
At \(t=0,1\) the polynomial \(\sum p_k u^k\) has respectively
the roots of \(E_m(mu)\) and a positive rescaling of \(Q_m\),
by successive coefficient ratios.

Give each factor mass \(x=D/\max(a_i,b_i)\). These masses sum to
\(S\), each at most \(1/4\). Indeed for \(D=1\) use integrality
and for \(D\ge2\) use \(x\le .3/D\).
For any increasing convex function vanishing at zero the sum of
its values is at most the sum at
\[
 \mathcal X=(1/4,1/20),\quad B_x=x/(1-x),\qquad B=\sum_{x\in\mathcal X}B_x.
\]
This follows by transferring mass to the larger entry until full.
For \(0\le w\le1\) set \(b=\beta/(1+\sigma t\beta w)\).
Then \(b\le B_x\) except possibly for decreasing rows with
\(D\ge2\), where \(b\le x/(1-(1+H)x)\) for \(h\le H\le1/14\).
In all cases \(\sum b\le B\). Indeed if every mass is at most
.2, the exceptional masses are at most .15, so
\(\sum b\le .3/(1-.2)<B\). Otherwise the largest mass
\(x_0>.2\) comes from \(D=1\). With \(s=.3-x_0\) each
remaining exceptional mass is at most \(s/2\), so the remaining
sum is at most \(s/(1-s)\). Now use convexity as above.
Also \(\beta\le B_x\) and \(|\partial_h b|=(\ell/D)b^2\le B_x^2\).
For the exceptional case this follows from
\(Hx/(1-x)\le1/(3D)\) and \(\ell/D\le1-1/D\).
Thus \(0\le(\log G)'\le tB\), where the prime denotes \(w\)
differentiation. For \(h\le H\), every root has
\(|u|\le U=\exp(BH)\). Indeed the log of the ratio of coefficient
\(k\) to its successor is at most
\(kh+h-1+B(1-kh)\le Bh\), so use the positive coefficient bound.

At a root take
\[
 L(f)=\sum_{k=0}^m p_k u^{k-m} f(kh),\quad
 P_j(w)=\prod_{i=0}^{j-1}(w-ih),\quad
 Y_j=L(P_j)/L(w),\quad Z_j=L((w-1)P_j)/L(w).
\]
We justify division below. We have \(L(1)=0,\ Z_0=1,\ Z_j=0\)
for \(j\ge m\). Write \(e_i=\min(ih,1)\),
\(D_{ji}=\prod_{k=i+1}^j(1-e_k)\) and
\((W_h Z)_j=Z_{j+1}+e_j Z_j\). Then
\[
 \begin{split}
 Y_{j+1}&=\sum_{i=0}^j D_{ji} Z_i,\\
 Z_{j+1}&=u(G(W_h)Z)_j+hY_{j+1},\\
 \kappa&=-u/L(w)=1-u(\widehat G(W_h)Z)_0,\qquad
                   \widehat G(w)=(G(w)-1)/(w-1).
 \end{split}                                                     \tag{3}
\]
Indeed \(Z_j=Y_{j+1}-(1-e_j)Y_j\) and multiplication by \(w\)
on the test products acts by \(W_h\). In
\(L(wf(w))=uL(G(w)f(w+h))-u f(1+h)\), take
\(f(w)=(w-1-h)P_j(w-h)\) for the second identity and \(f=1\)
for the third. The same equations hold before normalization
with \(Z_0=L(w)\) in place of one and \(\kappa=-u\).

### Probability bounds on the operators

For a time box use its right endpoint \(\tau\), and put
\[
 p=1-\prod_{x\in\mathcal X}\left(1-\frac{\tau x}{1-(1-\tau+H)x}\right),
 \quad g=1-p,\qquad F=\tau\sum_{x\in\mathcal X} B_x^2.
\]
The coefficients of \(G\) are the probabilities of a sum \(X\)
of independent counts. Each count records successes in trials
until the first failure, stopping after one trial for increasing
rows. The success probabilities are \(t\beta/(1+t\beta)\) and
\(t\beta\) respectively, bounded by the fraction in the product.
Apply convexity to minus the log of one minus that fraction
(by its nonnegative power series). Thus \(\Pr(X\ge1)\le p\).
After any success the remaining counts are stochastically bounded
by a fresh sum, including when a decreasing factor continues.
Conditioning successively gives \(\Pr(X\ge i)\le p^i\).

Use \(W\) equal to the shift plus diagonal \(d_j\) specified below,
\(A=(I-pW)^{-1}\) via its positive series, and \(P\) diagonal
with entries \(j\). For nonnegative nondecreasing \(y\),
\(W^i y\) increases weakly in \(i\) as well as in the row index.
If \(|(W_h^i Z)_j|\le(W^i y)_j\) for every \(i\), then
\[
 |(G(W_h)Z)_j|\le g(Ay)_j,\qquad
 |(\widehat G(W_h)Z)_j|\le p(Ay)_j .                             \tag{4}
\]
The first uses stochastic domination by the geometric law,
the second uses the tail probabilities themselves.

### The boundary of the comparison

Use two modulus ranges, small \(|u|\le\rho\) and large
\(\rho\le |u|\le U\), with respective upper bounds \(u_*\).
For small roots take \(K=n+1,\ T=0\).
For large roots take \(K=\lceil\alpha n\rceil\) and
\[
 T=\max_{m=n,N}\frac{\prod_{i=0}^{K-1}(1-i/m)}{m\rho}
 \sum_{l=1}^{m-K}l\prod_{i=1}^{l}
 \frac{1-(K+i-1)/m}{\rho(1-\tau B i/m)}.                          \tag{5}
\]
For \(j\ge K\) and any \(a\ge0\),
\(|(W_h^a Z)_j|\le T|\kappa|\). Indeed on the mesh
\(0\le w^a P_j(w)\le P_K(w)\) there. In the term \(k=m-l\)
of the defining sum, \(1-w=l/m\), and the ratio
\(P_K(1-l/m)/P_K(1)\) cancels the factors \(1-(i-1)/m\)
in the backwards coefficient recurrence, replacing them by
\(1-(K+i-1)/m\). Finally \(G(1-i/m)\ge1-\tau Bi/m\)
by convexity.

Use the following parameters in the [checker](verify_multivariate_private_one_shifted_moments.py).

| Starting order | \(H\) | \(\rho\) | \(\alpha\) |
| --- | --- | --- | --- |
| \(14\le n\le20\) | \(1/n\) | .65 | .36 |
| \(21\le n<160\) | \(1/n\) | .57 | .36 |
| \(n\ge160\) | \(1/160\) | .525 | .27 |

For \(n<160\), set \(d_j=\min(jH,(K-1)H)\) and cap the
diagonal of \(P\) at \(K\). For \(n\ge160\) use
\(d_j=\min(jH,c)\), with \(c=1\) for small roots and
\(c=\alpha\) for large roots. In all cases \(d_j\ge e_j\)
for \(j<K\). If a nondecreasing \(y\) dominates \(|Z_j|\) for
\(j<K\) and \(y_K\ge T|\kappa|\), induction on \(a\) gives
the hypothesis of (4) throughout. At and past \(K\) use (5)
directly for every power. This permits the smaller diagonal
even though \(e_j\) can reach one later.

For clarity, the unbounded case uses the following uniform version
of (5). Put \(n_0=160,\ J=36,\ r=1.5,\ C=\alpha/(1+H),\
q=\tau B\) and
\[
 D=\frac1{1-C}-\frac q{1-qH},\quad
 l_0=\log\frac{1-C}{\rho(1-qH)}+DH/2,\qquad
 \eta=\frac12(C^2-\max(l_0,0)^2/D).
\]
The initial product in (5) is at most \(e^{C/2-mC^2/2}\)
since \(K\ge Cm\). The log of the ratio indexed by \(i\)
has derivative at most \(-D/m\), by differentiating at one
and using concavity (the negative numerator log derivative
dominates the positive contribution from the denominator).
Thus the product is at most
\(\exp(l l_0-Dl^2/(2m))\).
Maximize the quadratic and bound \(\sum l\le m^2\). This gives
\[
 T/r^{K-J}\le\frac{n+1}{\rho}
 \exp(C/2-\eta n-\min(\eta,0)-(\alpha n-J)\log r).
\]
Call the right side at \(n=n_0\) \(T_*\). It decreases even
after multiplication by \(n(n+1)\), since
\((\eta+\alpha\log r)n_0>3\). Use \(T_*=0\) for small roots.


## Positive bounds on moments and differences

Let \(C_*=u_*g\). For nonnegative sources \(f\) construct
nondecreasing sequences \(z\) satisfying
\[
 z_0=f_0,\qquad z_{j+1}\ge f_{j+1}+C_*(Az)_j
                                +H\sum_{i=0}^j z_i.               \tag{6}
\]
For \(n<160\) require this only for \(j<K-1\).
Continue with \(z_K=z_{K-1}+E\) and a constant tail, where
\(E\ge0\) is a boundary allowance. For \(n\ge160\) require (6)
everywhere and use a geometric tail from \(J=36\), of ratio
\(r=1.5\) for the initial majorant and \(R=1.6\) for differences.

First take \(z=y,\ f_0=1,\ f_i=(1-u_*)_++10^{-8}\) for \(i>0\).
Use \(E=0\) initially and put
\[
 B_0=1+u_*p(Ay)_0.
\]
Require \(y_K>TB_0\) in the finite calculation, retrying with
\(E=2TB_0\) and recomputing \(B_0\) if necessary.
In the uniform calculation require \(y_J>T_* B_0\), which
implies the boundary test at \(K\).

Then \(|Z_j|\le y_j,\ |\kappa|\le B_0\).
Indeed scale by the maximum of one, the ratios
\(|Z_j|/y_j\) for \(j<K\) and \(T|\kappa|/y_K\).
The scaled bound applies in (4), hence to the last line of (3).
If the maximum were greater than one, the strict boundary test
and the positive slack in (6) exclude every possible maximizing
index. Before division, if \(L(w)=0\), use the same maximum
without one and with \(Z_0=0\). A positive maximum is impossible,
so (3) gives \(\kappa=0\), contradicting \(\kappa=-u\).
This proves simplicity, since \(m u^m L(w)\) is \(u\) times
the derivative of the polynomial at the root.

For a pair of roots at \(n,N\), use the large comparison with
its own \(y\) if both are large. Otherwise order the pair with
a small root first and use the small comparison with \(y\)
replaced in the sources by the pointwise maximum of both bounds.
In the finite case extend the large bound constantly as above.
Write \(a=Ay\), using the chosen comparison. For sequences
\(z^u,z^h\) use (6) with initial values zero and
\[
 \begin{split}
 f^u_{j+1}&=g a_j,\\
 f^h_{j+1}&=\sum_{i=0}^j y_i+
       C_*\left(F a+\frac p3 A(Wa)+p A(Pa)\right)_j .             \tag{7}
 \end{split}
\]
Use \(E=0\) for \(z^u\) and \(E=2TB_0 nN\) for \(z^h\)
in the finite case. In the uniform calculation check
\(z^h_J>2T_*B_0 n_0(n_0+1)\), using \(R>r\).
Here \(B_0\) matters only for two large roots.
We claim
\[
              |\Delta Z_i|\le z^u_i |u-v|+z^h_i\epsilon .          \tag{8}
\]

To prove it, split the difference of \(uG(W_h)Z\) by using
the first root as multiplier of the operator and sequence
differences. The multiplier difference gives the first source.
In \(hY_{j+1}\) the change of \(hD_{ji}\) per unit \(h\) is
bounded by one. Indeed its derivative is the probability of
no successes minus the probability of one success with parameters
\(kh,\ i<k\le j\), up to a cutoff after which the product is zero.
For the operator, the log cost of the constant factor of \(G\)
is at most \(F\), since the cost per factor is
\(t(\ell/D)\beta^2/(1+\sigma t\beta)\le tB_x^2\)
by the bounds on \(\beta\) and \(b\) above.
A degree \(a'\) product of slopes has log cost at most \(a'/3\).
Apply (4) along the whole \(h\)-interval to these nonnegative
bounds, using also
\(\sum_{i\ge0} i p^i W^i=p A W A\).
Finally a change of \(W_h\) costs \(P\). More explicitly,
if \(z\) bounds the sequence difference on the initial rows and
dominates \(2TB_0\) at the boundary, induction bounds the
difference after \(i\) powers by
\[
 W^i z+\epsilon\sum_{a'=0}^{i-1}W^{a'} P W^{i-1-a'} y .
\]
Use the direct bound at and past \(K\) as in (4). The marked sum
is nondecreasing in \(i\), so geometric domination gives \(gp A P A y\)
for its expectation. These are precisely the costs in (7).
Coefficient differences can be taken with the powers fixed at
one endpoint and then the powers differenced with coefficients
fixed at the other.

Thus the only unknown terms of the bound are the positive linear
part of (6). To see (8) directly, add \(\lambda\) times the
original majorant of the chosen modulus range to its proposed
right side, with the smallest \(\lambda\ge0\) that dominates
the differences up to \(K-1\). This is a nondecreasing comparison
sequence. For \(\lambda>0\), (6) is strict at every possible
contact and the boundary inequality already holds without the
addition. This excludes positive \(\lambda\).

### Evaluating the comparisons

Here are details to reproduce (6). Let \(L=K-1\) in the finite
case and \(L=J\) otherwise. Write \(s=1\) or the chosen tail
ratio respectively. Represent an upper bound on \((Az)_j\) as
\(M_j z_j+P_j^*\sum_{i<j} z_i+Q_j^*\).
Start at \(L\) with
\[
 M_L=(1-p(d_L+s))^{-1},\quad P_L^*=0,\quad Q_L^*=pM_L^2 E
\]
where \(E=0\) for a geometric tail. This covers the finite jump
because its actual contribution is \(pM_L E/(1-pd_L)\).
For \(j=L-1,\ldots,0\) set
\[
 \begin{split}
 v_j&=(1-pd_j-pC_*M_{j+1})^{-1},\\
 P_j^*&=p v_j(P_{j+1}^*+H M_{j+1}),\qquad M_j=v_j+P_j^*,\\
 Q_j^*&=p v_j(Q_{j+1}^*+M_{j+1}f_{j+1}).
 \end{split}
\]
These follow by eliminating \(z_{j+1}\) using equality in (6)
with the upper bound in place of \(Az\).
Recover \(z\) forwards by that equality. The checker verifies
positive denominators and monotonicity.

For a geometric tail, bound \(f_{J+1+i}\) by \(f_{J+1}s^i\).
For (7) the partial sum at \(J\) is enlarged to the maximum
of that sum and \(y_J r/(r-1)\). The mark in \(Pa\) permits
ratio \(R\) since \(r(1+1/J)<R\), so resolve that input using
the larger tail. All these resolvents use the same formula
\(M_L\) at the final index with the respective ratio.
Before elimination increase \(f_J\) by
\(2000(f_{J+1}+1)/(s-C_*M_J-Hs/(s-1))\).
The actual tail test is
\[
 s z_J>f_{J+1}+C_*M_J z_J+
 H\max\left(\sum_{i=0}^J z_i,z_J s/(s-1)\right).
\]
It implies (6) at every subsequent index by geometric summation.


## Velocity and angular comparison

At a moving root write \(V=\dot u/u\). Then
\[
 V=c-\sum_{j=1}^{m-1}\sum_{\rm factors}
       C_j\frac{Y_{j+1}}{j+1},\quad
 c=\sum\frac{\beta}{1+\sigma t\beta},\qquad
 C_j=(-\sigma t)^{j-1}
       \prod_{i=1}^j\frac{D}{a_{\rm row}+\sigma(\ell+t i)h}.    \tag{9}
\]
Here \(a_{\rm row}\) denotes the same first exponent of the
factor's row throughout the product.
Indeed the logarithmic velocity of \(G(w)\) is
\(-c+\sum \beta w/(1+\sigma t\beta w)\).
Expansion of each nonconstant summand on the mesh in \(P_j\)
has coefficients \(C_j\), by multiplication by \(1+\sigma t\beta w\)
and \(wP_j=P_{j+1}+jh P_j\). Use
[discrete summation](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-logarithmic-velocity),
which sends \(P_j\) to \(P_{j+1}/(j+1)\). The last summand
at \(j=n\) may be included at both orders since \(Y_{n+1}=0\)
at the lower order.

For \(x\) the mass of one factor put
\[
 A_j=B_x(\tau B_x)^{j-1},\qquad
 B_j=\tau^{j-1}\prod_{i=1}^j
 \frac{x}{1-x\min(1,(1+\tau i)H)} .
\]
Then \(|C_j|\le A_j\), improved to \(B_j\) for decreasing rows,
since \((\ell+t i)h/D\le\min(1,(1+\tau i)H)\) for these rows
and \(i\le n\). The derivative costs per unit \(h\) are
\(B_x^2\) for the corresponding term of \(c\), and
\(A_j B_x(j+\tau j(j+1)/2)\) for \(C_j\).

Write
\[
 S_j(z)=\sum_{i=0}^j z_i,\qquad
 T_j(z)=\sum_{i=0}^j z_i\prod_{k=i+1}^j(1-k/N)
\]
for \(j\le n\). Replace \(T_j\) by \(S_j\) in the uniform
calculation. For one factor set
\[
 \begin{split}
 \Phi_x(z)&=\max\left(\sum_{j=1}^n\frac{A_j z_j}{j+1},
                       \sum_{j=1}^n\frac{B_j T_j(z)}{j+1}\right),\\
 \Psi_x(y)&=B_x^2+\sum_{j=1}^n\frac{A_j}{j+1}
 \left[B_x\left(j+\tau j(j+1)/2\right)T_j(y)
                         +\frac{j(2j+1)}6 S_j(y)\right].
 \end{split}
\]
In the difference of (9) first keep the coefficients of \(Z_i\)
fixed at one order. For an increasing row, after exchanging sums,
the coefficient of \(\Delta Z_i,\ i\ge1\), is alternating with
decreasing magnitudes as \(j\) increases from \(i\), hence bounded
by its first term. For a decreasing row use absolute values.
This proves the \(\Phi\) bound by (8), as \(\Delta Z_0=0\).
For the remaining change use the derivative bounds above and
\(|\partial_h D_{ji}|\le\sum_{k=i+1}^j k\).
This last quantity decreases with \(i\) while \(y_i\) increases,
so its weighted average is at most its unweighted average
\(j(2j+1)/6\), giving \(\Psi\).

All bounds are increasing convex functions of \(x\) vanishing
at zero, by nonnegative power series and maxima. Consequently
\[
 |\Delta V|\le v_u |u-v|+v_h\epsilon,\quad
 v_u=\sum_{\mathcal X}\Phi_x(z^u),\qquad
 v_h=\sum_{\mathcal X}(\Phi_x(z^h)+\Psi_x(y)).                   \tag{10}
\]
Take the larger bound for each of the two kinds of pairs.
In the uniform calculation sum through \(J\). Bound either
\(\Phi\) tail by the sum of \(A_j z_j\) for \(j>J\) and the
\(\Psi\) tail by the sum of \(A_j(B_x+1)j^2 y_j\).
These geometric bounds use ratios \(\tau B_x R\) and
\(\tau B_x r((J+2)/(J+1))^2\), respectively. The checker
allows the same enlargement of \(r\) also in the first omitted
term of the second bound.

### Integrating logarithmic differences

All roots continue by simplicity, the disk bound and the nonzero
constant and leading coefficients. Suppose two final arguments
coincide. Choose continuous logarithms with
\(\Delta=\log u-\log v\) real at the end. The straight segment
in log coordinates gives \(|u-v|\le U|\Delta|\).
Thus (10) allows
\[
 \dot\Delta=A(t)\Delta+q(t),\qquad
             |A(t)|\le U v_u,\quad |q(t)|\le v_h\epsilon .
\]
For example project \(\dot\Delta\) onto the disk of radius
\(U v_u|\Delta|\) and put the remainder in \(q\), taking
\(A=0\) when \(\Delta=0\). Put
\[
 L(t)=\int_0^t U v_u,\qquad M=\int_0^1 e^{L(t)}v_h(t)\,dt .
\]
The integrating factor shows that \(\Delta(0)\) is within
\(M\epsilon\) of a line through zero rotated from the real axis
by at most \(L(1)\). Projecting onto the imaginary axis after
orthogonal projection onto that line gives
\[
 |\Im\Delta(0)|\le \sin(L(1))|\Delta(0)|+M\epsilon .
\]
Here \(L(1)<1\). Since the left side minus the square-root term
is increasing in the absolute imaginary part, the inequality
also holds with the smaller initial angular distance.

Use 32 equal time boxes, bounding \(L(t)\) by its upper sum
through the current box. The checker proves
\[
 \begin{array}{c|cc}
 &\sin(L(1))&M\\ \hline
 14\le n<160 & <1/2 & <31/10\\
 n\ge160 & <1/3 & <7/4
 \end{array}
\]
by (3) through (10). This contradicts (1) in every case.

## Replay and remaining range

Run from the repository root with python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_shifted_moments.py
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_shifted_moments.py --extra-bits 128
~~~

The checker tests the recurrence and discrete summation with
exact fractions on mixed rows, verifies the scalar estimates
and 4,704 motion boxes with Arb starting at 160 bits, and
checks 5,591,410 pairs of isolated roots for (1) using the
precision schedule of the earlier section checker.
The proof for the unbounded orders uses (2) and the geometric
continuations of the bounds in (6), without truncating the
actual factorial arrays to a fixed order.

The [intermediate ranges](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
remain open above \(3/10\). The comparison still replaces every
conditional success probability by the initial upper bound \(p\).
For example at \(S=1/3\) the single decreasing row \((3,2)\)
already gives \(p\ge1/3\) at \(t=1\). With the uniform large-root
diagonal .27, a geometric continuation in (6) would require
\(s(1-p(.27+s))>U(1-p)\). At \(p=1/3\) the left side has
maximum \(3(.91)^2/4<2/3\). Thus increasing the ratio in this
particular comparison cannot prove the whole interval.
