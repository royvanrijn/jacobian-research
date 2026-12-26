# Fully shared binomials by splitting the Gamma integral

Delete the equal rows of two distinct ordinary exponent columns in
any finite dimension. Suppose each remaining pair \((a_i,b_i)\)
has two positive entries. Put
\[
 d_i=b_i-a_i,\qquad S_i=d_i^2/\max(a_i,b_i),\quad S=\sum S_i,\qquad
 Q_m(z)=\sum_{k=0}^m\binom mk\prod_i(ma_i+kd_i)!\,z^k .
\]

**Theorem.** For \(n\ge10^6,\ S\ge11/2\), the roots of \(Q_n,Q_{n+1}\)
have disjoint arguments. For \(11/2\le S\le13/2\) in this range
all roots are simple and the arguments alternate strictly in
\((0,2\pi)\), starting and ending with order \(n+1\). In this closed band the smaller
angular distance between any two roots at the respective orders
is greater than \(1/(2n(n+1))\) radians.
In particular SFC(2) holds on these windows over any characteristic-zero
field, by rational Bézout identities.

The [Poisson bound](MULTIVARIATE_SHARED_POISSON_BOUND.md) gives
\(S\ge13/2\). Its baseline bound at the middle coefficient has
exponential rate \(\log 2-S/8\), positive at \(11/2\).
Here the halves overlap in coefficient space. We split according to
the sign of a sum of independent log Gamma variables. At the dividing
point the full binomial power retains its angular cancellation.
Near the positive ray we compare to the **value at the saddle**,
which supplies an additional exponential gain. We give constants
to make this work at explicit orders, including for mixed signs
and unequal total degrees.

[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
handles two bivariate templates involving a private exponent.
[Kabluchko, Lemma 3.5 and Theorem 2.4](https://arxiv.org/pdf/2203.05533v3)
gives the Gaussian integral and a limiting log formula inside the
unit circle. The [Gaussian half integral](MULTIVARIATE_DIFFUSE_EXPLICIT_S16_OVER_3_INTERLACING.md)
also uses a shifted horizontal and a vertical connector.
The new step here is an estimate on the **inverse transform of
the log Gamma density on that horizontal**. Each row has its own
optimal Fourier frequency. Allowing the optima to differ costs no
exponential factor at the saddle. The resulting bound is a real
one-dimensional comparison for the exact nonquadratic phase.

## Exact decomposition

Assume \(11/2\le S\le13/2\) throughout. Write \(r_i=d_i/a_i\),
\(c_i=d_i^2/a_i\), and use the analytic function
\[
 L(q)=\sum_i\left[(a_i+d_iq)\log(1+r_iq)
                         -qb_i\log(1+r_i)\right],\qquad
 A(q)=L''(q)=\sum_i\frac{c_i}{1+r_i q}.
\]
Thus \(L(0)=L(1)=0,\ A(t)\ge S\) on the real unit interval.
Use principal logarithms with positive real parts of their arguments.
Each \(|d_i|/\min(a_i,b_i)\le7\), since a larger ratio would
give \(S_i>7\). In particular
\[
 -7/8\le r_i\le7,\qquad
 \sum_i1/a_i\le\sum_i|r_i|\le\sum_i c_i\le52.
\]

Take independent Gamma variables \(T_i\) of shape \(ma_i+1\)
and rate one. Subtract a real constant from \(\sum_i d_i\log T_i\)
to get \(Y\) with
\[
 \mathbb E e^{mqY}=e^{mL(q)}B_m(q),\qquad
 B_m(q)=B(q)e^{R_m(q)},\qquad B(q)=\prod_i(1+r_i q)^{1/2}.
                                                               \tag{1}
\]
Indeed in the Gamma quotient the linear term to subtract, divided
by \(m q\), is
\(\sum_i[d_i\log(ma_i)-d_i+b_i\log(1+r_i)]\).
Here \(R_m\) is the sum of the Stirling remainders at \(m(a_i+d_iq)\)
minus those at \(ma_i\), for \(\log\Gamma(1+z)\) with leading part
\((z+1/2)\log z-z+\log(2\pi)/2\).
On all lines below \(\Re(1+r_i q)\ge.34\) (also at \(q=0\)).
We use
\[
             |R_m|\le40/m,\qquad |\partial_m R_m|\le40/m^2.       \tag{2}
\]
For \(q=1\) use the same bounds since \(\sum1/b_i\le52\)
by reversal. More generally on \(0\le t\le1\) we have
\(\sum_i1/(a_i+d_i t)\le8S\le52\) by using the smaller entry.
On the negative part of the tilt range \(1+r_i t\ge.71\) as
shown below, so this sum is at most \(52/.71\).
Indeed Euler summation gives the remainder
\(1/(12z)-\int_0^\infty \widetilde B_2(u)/(2(z+u)^2)\,du\),
with periodic second Bernoulli polynomial of modulus at most \(1/6\).
The remainder and its derivative under \(z\partial_z\) have moduli
at most \(1/(6\Re z)\) and \(1/(4\Re z)\), respectively,
using \(|z|\le|z+u|\).

Use \(+\) for this orientation and \(-\) for the swapped columns.
Under the change of law with weight \(e^{mY}/B_m(1)\), the variable
\(-Y\) has exactly the reversed law, directly by the Gamma shapes
or (1). Consequently
\[
 H_m(z)=\mathbb E[(1+ze^Y)^m\mathbf1_{Y\le0}],\qquad
 \mathbb E(1+ze^Y)^m=H_m^+(z)+z^m B_m^+(1)H_m^-(1/z).             \tag{3}
\]
This polynomial is \(Q_m\) up to a positive constant and positive
variable scaling. The density on the horizontal and connecting
segments will be evaluated by
\[
 f_m(y)=\frac{m}{2\pi}\int_{\mathbb R}
             e^{m[L(t+iw)-(t+iw)y]}B_m(t+iw)\,dw .                \tag{4}
\]
For real \(y\) this is Fourier inversion after real exponential
tilting. The absolute bounds below also justify analytic continuation
and choice of the real tilt \(t\).

## Scalar bounds and the saddle

Use \(p=.14,\ l=.095,\ |z|\le e^l\) and define
\[
 Z=-L'(p)-(.5-p)S,\quad E=-L'(0)-S/2,\quad
 G=L(p)-L(.5)-[.25-p(1-p)]S/2 .
\]
Subscripts on these sums denote individual contributions.
We list the scalar checks so that the uniformity in the number
of rows is explicit. They use the [Arb checker](verify_multivariate_shared_gamma_split.py).
For every row,
\[
 0<Z_i<.6 S_i,\quad E_i\ge Z_i,\quad c_i-S_i\le7E_i,\quad
 A_i(p)\le S_i+8Z_i,\qquad
 -L_i'(.25),\ L_i'(.75)>.11 Z_i .                                \tag{5}
\]
Here \(E_i-Z_i=\int_0^p(A_i(t)-S_i)\,dt\).

There is one simple saddle branch \(q=q(z)\) in \(|q|<.12\)
solving
\[
              q=(1-q)ze^{L'(q)}.
\]
Indeed on \(|q|=u\le.12\) the real part of \(\log(1-q)+L'(q)\)
increases with \(x=\Re q\). Its derivative is
\(-1/|1-q|^2+\sum c_i/|1+r_i q|^2>0\),
since \(1+r\ge(1+.12r)^2\) for \(0\le r\le7\), and the decreasing
rows contribute at least \(S_i/1.12^2\). At \(u=.12\) the upper
bound on the modulus of the right side is
\(.88\exp(l-5.5\cdot.38)<.12\). Use Rouché's theorem and
\(L'(u)\le-S(.5-u)-Z\).
In fact with \(u=|q|,\ v=\Im q\),
\[
 |r_i|u\le.15,\qquad
 \epsilon=\Re L'(q)-L'(x),\qquad
 |\epsilon_i|\le\frac{c_i|r_i|u^2}{2(1-|r_i|u)^2}
       \le .11 Z_i,\qquad G_i\ge.36|\epsilon_i| .                 \tag{6}
\]
The first bound on \(\epsilon_i\) follows by taking real parts
of the logarithms. For the scalar checks on an increasing row
\(S_i\ge r_i^2/(1+r_i)\) by integrality. Thus an upper bound on
\(u\) is obtained from .12 by five iterations of the increasing map
\[
 U\longmapsto (1-U)\exp(l-5.5(.5-U)-Z_i),
\]
using even the lower bound on \(Z_i\) from this one row.
Use .12 directly for decreasing rows.

For details on the interval proof of (5)–(6), put \(b=|r_i|\).
Divide \(A_i(t)-S_i\) by \(b S_i\), giving
\(g(t)=(1-t)/(1+bt)\) or \(t/(1-bt)\), respectively. The three
normalized excesses \(Z_i,E_i,G_i\) are the integrals of \(g\)
against
\[
 1-t-\mathbf1_{t<p},\qquad 1-t,\qquad K_{.5}(t)-K_p(t),
 \quad K_y(t)=\min(t,y)-ty.
\]
These formulas follow by integrating the second derivative with
zero endpoint data. The last weight changes sign at \(p/(.5+p)\).
On intervals of width .001 in \(b\) the code takes the appropriate
endpoint separately on each sign interval by monotonicity of \(g\).
The integrals of \(g,tg\) use elementary logarithms, with exact
polynomial integrals at zero. This also treats the other two slope
evaluations in (5).

Set
\[
 y_*=L'(q),\qquad \eta=\Im y_*,\qquad
 F(z)=L(q)-q y_*-\log(1-q),\qquad zF'(z)=q .
\]
We use the following bounds with \(a=A(x)\),
\(t_l=-u-.02\), and \(r(t)=|z|e^{L'(t)+\epsilon}\).
\[
 \begin{split}
 t_l\le t\le p:\qquad
 r(t)&<.153,\quad A(t)r(t)<1.06,\quad
 A(t)r(t)/(1+r(t))^2<.78,\\
 t_l\le t\le0:\qquad & A(t)r(t)<.42 .                            \tag{7}
 \end{split}
\]
Indeed for \(t_l\le t\le.75\),
\[
  .34\le1+r_i t,\quad |r_i/(1+r_i t)|\le10,\quad
                  4\le A(t)\le74 .
\]
Use \(1+r_i t\ge.71\) for increasing rows and (6) on the negative
part. For decreasing rows \(1+r_i t\ge1-.75(7/8)\).
As \(|A'|\le A^{3/2}\) by the row formula, the three quantities
increase up to \(p\), using \((1-r)/(1+r)>.7\) there.
At \(p\) use \(A\le S+8Z,\ r\le\exp(l-.36S-.89Z)\).
At zero use \(S+7E,\ \exp(l-S/2-.89E)\).
These upper expressions in the products decrease with \(S\)
from \(5.5\), directly by differentiation. The checker uses
.001 cells through 4 for \(Z,E\), and the last product decreases
for \(E\ge4\). In particular
\[
          4<a<64,\quad a|q|<1.2,\quad
          |\eta|\le a|v|<1.2.
\]
Here \(a\le52/.85\), \(|q|=|1-q|r(x)\), and the arctangents in
\(\eta\) all have the sign of \(v\).

## The two contours and their losses

By conjugation use \(0\le\theta=\arg z\le\pi\).
The saddle \(q\) is upper for an upper \(z\), since it starts
there and cannot be real for nonreal \(z\). Thus
\(0\le\theta+\eta\le\pi\) by the saddle equation for \(q/(1-q)\).
Also \(\arg q\ge\theta\) since
\(\eta\ge av/(1+.18^2)>v/.88\) for \(v>0\), by the same
arctangents with \(|r_i v/(1+r_i x)|<.18\).
Real endpoints follow by continuity.

In \(H_m\), move the integral over \(y\le0\) to the horizontal
\(y=y_*+s\), \(s\) real, up to \(i\eta\), then descend to zero.
First omit the factor \(B_m\) and compare the modulus of the
integrand in (4), including the binomial power, to
\(\exp(m\Re F)\). All log bounds below are per unit \(m\).

### Horizontal comparison

For each real tilt \(t\), the real part from row \(i\) of
\(L(t+iw)-(t+iw)y\) is maximized at
\[
             w_i=v\,\frac{1+r_i t}{1+r_i x}.
\]
Here distribute \(y_*\) according to \(L_i'(q)\) and keep the
real shift \(-ts\) separate. Indeed differentiation in \(w\)
equates the arctangents, and the curvature is
\[
       -\frac{A_i(t)}{1+(r_i w/(1+r_i t))^2}.
\]
At these individual maxima the derivative in \(t\) is
\(L_i'(t)-L_i'(x)\), by cancellation of the common complex
argument in the log ratio. All maxima coincide at \(t=x,w=v\).
Thus the log bound relative to the saddle is exactly
\[
 P(s,t)=\log|1+q(e^s-1)|-xs+
   L(t)-L(x)-(t-x)L'(x)-(t-x)s .                                 \tag{8}
\]
Choose \(s=L'(t)-L'(x)\) when \(t\ge t_l\), and freeze \(t=t_l\)
farther left. The right endpoint has \(L'(t_e)=-\epsilon\),
so \(.25<t_e<.75\) by (5)–(6).

Along this choice with \(t_l\le t\le p\), \(P(0,x)=P_s(0,x)=0\)
and the second derivative in \(s\) is at most \(-.22/A(t)\).
Indeed the binomial contribution is \(\Re[w/(1+w)^2]\) for
\(w=r(t)e^{i(\theta+\eta)}\). Its maximum at fixed modulus is
at positive \(w\) for \(|w|\le.2\), by differentiation in the
cosine (the sign is given by
\(1-6|w|^2+|w|^4-2|w|(1+|w|^2)\cos(\arg w)>0\)).
Apply (7). In particular \(P\le-.44(t-x)^2\) by integrating
first in \(s\), then in \(t\). On the frozen extension the slope
is at least .02 since
\(|qe^s/(1+q(e^s-1))|\le u\) for \(s\le0\).

For \(p\le t\le t_e\) define the real comparison
\[
 D(t)=L(t)-t L'(t)+\log(1+r(t)).
\]
The increment of \(P\) from \(p\) is at most \(D(t)-D(p)\).
Indeed the angular factor \(|1+r e^{i(\theta+\eta)}|/(1+r)\)
decreases with \(r/(1+r)^2\), which is at least its value at
\(p\) since \(r(p)<.153\) and \(r(t_e)\le e^l\).
The maximum of \(D\) is at one of the endpoints.
Its derivative has the sign of
\(\log|z|+\epsilon+L'(t)-\log(t/(1-t))\).
This expression starts negative and its derivative has the sign
of \(t(1-t)A(t)-1\), concave as a sum of the concave row
functions minus one. This concave function is positive at \(t_e\),
since \(t_e(1-t_e)S>1\).
Thus there is no interior maximum.

The right endpoint is strictly lower. By convexity in the
tilt for the bound on the density, one may replace \(t_e\)
by \(1/2\) in \(L(t_e)+t_e\epsilon\) for an upper bound.
Using the entropy \(h(p)=-p\log p-(1-p)\log(1-p)\)
and \(\ell=\log|z|\), we get
\[
 D(p)-D(t_e)\ge
 L(p)-L(.5)+h(p)+p\ell-\log(1+e^\ell)-.36\epsilon .
\]
Here the lower bound at \(p\) uses
\(\log(1+r)\ge h(p)+p\log r\).
The derivative of the **actual difference** \(D(p)-D(t_e)\)
in \(\ell\) with \(\epsilon\) fixed is negative since
\(L'(p)<L'(t_e)\). Thus it suffices to use the displayed lower
bound at \(\ell=l\). By (6) this gives at least
\[
            M=.0648\cdot5.5+h(p)+pl-\log(1+e^l)
                    > .003+.12^2/(4\cdot.124).                   \tag{9}
\]
In particular the entire far horizontal has \(P\le-.000176\)
since \(p-x\ge.02\).

### Vertical comparison

At \(y=i\gamma,\ 0\le\gamma\le\eta\), use \(t=.5\).
Distribute the imaginary part among rows as
\(\gamma_i=\gamma A_i(.5)/A(.5)\).
Maximizing each row in \(w\) adds to \(L(.5)\) the quantity
\[
 \sum_i -(a_i+d_i/2)\log\cos(\gamma_i/d_i)\le .1\gamma^2 .
\]
Indeed \(|\gamma_i/d_i|\le2\gamma/A(.5)<.44\) and
\(-\log\cos u\le.54 u^2\) on this interval (use the increasing
quotient and the endpoint). The maximizing frequencies are
\((a_i+d_i/2)\tan(\gamma_i/d_i)/d_i\), of modulus less than .25.

For the vertical estimate it suffices to work on the annulus
\(|\ell|\le l\). There
\[
 \log|1+ze^{i\gamma}|\le\log(1+e^\ell)-.124(\theta+\gamma)^2 .
\]
To see this, put \(b=2e^\ell/(1+e^\ell)^2\) and \(w=\theta+\gamma\).
The squared angular ratio is \(1-b(1-\cos w)\).
It is at most \(e^{-w^2/4-w^4/96}+.003\sin^2(w/2)\),
using \(2b>.997\) and \(\tan t\ge t+t^3/3\).
For \(w\le2\) the second term is at most \(.00075w^2\),
absorbed by the difference of the exponential bounds. For \(w\le1\) use
\(.002e^{-1/4}>.00075\), and on \([1,2]\) use
\(e^{-1}(1-e^{-1/96})>.003\). For \(2\le w\le\pi\) use
\(e^{-\pi^2/4}(1-e^{-16/96})>.003\).
This gives the claimed log bound.

For real \(z=e^\ell\) the saddle maximizes
\(L(t)+h(t)+\ell t\) on \([0,p]\). The stationary condition is the
saddle equation and the derivative changes from positive to
negative at the unique crossing there. Indeed the derivative
sign test above ends negative at \(p\) and \(t(1-t)A(t)-1\)
starts negative and is positive at \(1/2\).
Consequently \(F(e^\ell)-L(.5)-\log(1+e^\ell)\ge M\)
on this annulus, using the value at \(p\), (6), and
\(p<e^\ell/(1+e^\ell)\).
By \(zF'=q\), \(\Re F(z)\ge F(e^\ell)-.12\theta\).
The vertical log bound relative to the saddle is therefore
\[
             -M+.12\theta+.1\gamma^2-.124(\theta+\gamma)^2
                         <-.003                                      \tag{10}
\]
by (9). This is where keeping the binomial power together is
essential. In what follows it suffices to prove the analytic
approximation on the outer circle and extend it through the disk.

## An explicit paired approximation

For \(m\ge10^6\) let
\[
 C=L''(q),\quad b=q(1-q),\qquad
 I_m=\frac{H_m(z)e^{-mF(z)}}{B(q)},\qquad I_*=(1-bC)^{-1/2}.
\]
We prove uniformly on \(|z|\le e^l\)
\[
       |I_m-I_*|<.35,\qquad |I_{m+1}-I_m|<200/m .                \tag{11}
\]
The square root is continued from one. In fact
\[
 \Re C\ge .96a,\quad |C|\le a,\quad
 \Re(1/C)\ge1/a,\qquad \Re b\le.78/a .
\]
Use the row denominators in (6) and Cauchy–Schwarz
\(|C|^2\le a\Re C\), then (7).
Thus \(.21<|1-bC|<2.35\), using \(a|q|<1.2\).
Its argument is bounded by \(\pi\) as a product of two right
half-plane factors. In particular \(|I_*|>.65\).
Both differences in (11) are analytic, so fix \(\ell=l\)
for the estimates.

### Tails and Fourier inversion

In (4) write \(P_{\rm real}\) for the actual real log exponent
relative to the saddle, including the binomial but omitting
\(B_m/B(q)\). The preceding estimates maximize separately in
each row. All maximizing frequencies have absolute value below
.9 by (6) and the displayed formulas for \(w_i\).
Up to \(|w|=2\) the additional loss is at least
\[
      \sum_i A_i(t)(w-w_i)^2/802,                                \tag{12}
\]
using \(|r_i/(1+r_i t)|\le10\).
From 2 outwards concavity gives loss at least
\(.005+.01(|w|-2)\), since \(A(t)\ge4\).
The multiplier contributes at most
\[
       \log|B_m(t+iw)/B(q)|\le 4.01+26|t+iw| ,                   \tag{13}
\]
by (2), (6) and \(|\log B(q)|\le26\cdot.12/.85<4\).
These estimates justify (4) and the contour motion. In particular
on the entire strip between the two horizontals one can use
the vertical tilt and its frequency loss, on compact sets in
\(\Re y\). For the closing segment far to the left take \(t=t_l<0\)
and distribute each intermediate imaginary part proportionally
to the row imaginary parts at \(q\). The individual maximizing
frequencies are then between zero and \(w_i(t_l)\), and the factor
\(e^{-mt_l\Re y}\) decays. For a fixed imaginary part the inversions
on different admissible lines agree by continuation from the
real axis, using the same proportional distribution for each
tilt on the horizontal. This uses only ordinary absolutely
convergent Fourier inversion of a tilted probability law.

Use the local rectangle
\[
 \lambda=s/\sqrt a,\quad h=\sqrt a(w-v),\quad
           |\lambda|\le.02,\qquad |h|\le.03 .                   \tag{14}
\]
On the local \(s\) interval use the straight tilt
\(t=x+\lambda/\sqrt a\) in (4). It lies between \(t_l\) and \(p\).
The interval is wholly present on the horizontal since
\(|L'(p)-L'(x)|\ge .02a/(1+.02\sqrt a)>.02\sqrt a\),
using \(|d_i/(a_i+d_i x)|\le\sqrt a\). On the left use the same
estimate with \(x-t_l\ge.02\).
Outside the interval retain the optimizing tilt from (8).

For \(|s|\ge.02\sqrt a\) the horizontal loss is at least
.000042. Indeed up to this distance the optimizing tilt has
\(\sqrt a|t-x|<.021\), by the same denominator comparison.
Hence \(A(t)<1.022a\) there. Integrate the second derivative
bound \(-.22/A(t)\) twice and use monotonicity out to the ends,
with the comparison at \(p\) on the far right.
The frozen left adds .02 per unit length.
In the region \(|t-x|\le.025,\ |w|\le.2\), (13) is less than
11. Elsewhere, up to \(|w|=2\), (13) is less than 60
and the loss is at least .00017. For \(|t-x|>.025\) this follows
from (8) and the far horizontal bound, with one exception if
the tilt was frozen earlier. On that extension use the same
bound \(.44(t_l-x)^2\ge.000176\).
For \(|t-x|\le.025,\ |w|>.2\) use
\(|w_i|\le.12+.18\cdot.025\) in the row curvature on the segment
up to \(|w|=.2\), which gives a loss of at least
\(4(.2-.125)^2/10\). The vertical has (10).

### Local quadratic and errors

Set \(R=(\lambda^2+h^2)^{1/2}\), \(d=\lambda+ih\).
The exponent on the straight tilt relative to the saddle is
\[
 P=\log(1+q(e^s-1))-qs+
      L(q+d/\sqrt a)-L(q)-d y_*/\sqrt a-d\lambda,\quad
 P_2=ab\lambda^2/2+(C/a)d^2/2-d\lambda .
\]
On (14) the following estimates hold with one common real
coefficient \(c\) of modulus at most .18.
\[
 \begin{split}
 \Re P,\ \Re P_2&\le-.08\lambda^2-.4(h-c\lambda)^2,\\
 |P-P_2|&\le3.2|\lambda|^3+.18R^3,\qquad |P|\le 3R^2.            \tag{15}
 \end{split}
\]
For the real part use the row maxima in (8) at the straight
tilt. The real \(L\) remainder after its quadratic is at most
\(|\lambda|^3/(6(1-.02)^2)\).
The real second derivative of the binomial log is at most
\(.78 e^{|s|}/a\) along the segment from zero by (7),
since \(r(x)e^{|s|}\le.153e^{.16}<.2\).
The total coefficient of \(\lambda^2\) is at most
\[
 -.5+.78/2+.78\cdot.16 e^{.16}/6+.02/(6\cdot.98^2)<-.08 .
\]
To restore the frequency loss, the row maximum in \(h\) is
\(c_i'\lambda\), \(c_i'=r_i v/(1+r_i x)\), with
\(|c_i'|<.18\). On (14), and even up to \(|h|=.1\),
the frequency curvature in (12) can be replaced by the actual
row curvature. We have
\[
 \left|\frac{r_i w}{1+r_i t}\right|\le(.18+.1)/.98,\qquad
 A_i(t)\ge A_i(x)/1.02 .
\]
This gives a loss at least \(.4(h-c\lambda)^2\) after taking
the weighted mean \(c=\sum A_i(x)c_i'/a\).
It also bounds the omitted local frequencies \(|h|>.03\)
by a loss greater than .00027, using monotonicity beyond .03.
The quadratic bound follows by scaling to zero.

For the absolute Taylor error use
\(|L'''(q+\tau d/\sqrt a)|\le a^{3/2}/(1-.037)^2\)
for \(0\le\tau\le1\).
Along the binomial segment the new fraction
\(q'=qe^s/(1+q(e^s-1))\) has modulus at most \(1.21|q|\).
Thus \(|q'(1-q')(1-2q')|<1.82|q|\).
Use \(a|q|<1.2,\sqrt a<8\) in the cubic remainder.
These estimates and the quadratic formula give (15).

Here are explicit integral budgets. The length in \(s\) from
\(t_l\) to \(t_e\) is at most \(74\cdot.89\), the frozen extension
costs \(50/m\) in length, and the vertical has length at most 1.2.
Thus the contribution to \(I_m\) outside (14) is less than \(1/m\),
by the upper bound
\[
 \frac{70m}{2\pi}\left(.4 e^{11-.000042m}
      +4e^{60-.00017m}
      +\frac{2e^{60-.005m}}{.01m-26}\right).
\]
The three comparisons after multiplying by \(m\) decrease from
\(10^6\). The straight tilt for small \(s\) obeys the same outer
frequency bound, using (8) and the straight-tilt real estimate
just proved. This calculation also proves the boundedness used
in the contour justification.

The integral of \(e^{mP_2}\) over the plane with measure
\(m\,d\lambda\,dh/(2\pi)\) equals \(I_*\), by first integrating
\(h\) and then \(\lambda\). Its omitted part is less than
\(1/m\), since off the rectangle
\(.08\lambda^2+.4(h-c\lambda)^2\ge.000032\).
For instance keep \(1/5\) of the Gaussian for integration and
use \(14e^{-.0000256m}<1/m\).

In the scaled variables \(X=\sqrt m\,\lambda,\ Y=\sqrt m(h-c\lambda)\)
the dominating measure has density
\(e^{-.08X^2-.4Y^2}/(2\pi)\).
It has mass below 2.8, integral of \(|X|^3\) below 70, and first
three absolute moments of \(1.18|X|+|Y|\) below \(10,47,302\)
respectively. These follow from
\(\int_{\mathbb R}|x|^j e^{-a_0x^2}\,dx=
a_0^{-(j+1)/2}\Gamma((j+1)/2)\) and the triangle inequality
in each \(L^j\).
The multiplier \(V_m=B_m(q+d/\sqrt a)/B(q)\) has
\[
 |V_m|\le1.2,\qquad |V_m-1|\le 5R+48/m,\qquad
                  |\partial_m V_m|\le48/m^2 .
\]
Indeed the log of the square-root product changes by at most
\(\sqrt a R/(2(1-.037))\), since
\(\sum|d_i|/(a_i+d_i x)\le a\). Apply (2) to the remainder.
Comparing the exponentials on the segment from \(P_2\) to \(P\)
and adding the multiplier error gives
\[
 |I_m-I_*|\le
  \frac{3.2\cdot70+.18\cdot302+5\cdot10}{\sqrt m}
                 +\frac{2+48\cdot2.8}{m}<.35.
\]
For the order difference the rectangle and the exponent \(P\)
are independent of \(m\). Interpolate the local integral at real
orders. Multiplication of its derivative by \(m\) costs at most
\(1.2(2.8+3\cdot47)+48\cdot2.8/m\) from the prefactor,
exponential and multiplier, by (15). Add the two actual tails.
This proves (11).

## Radius and phase

The disk really is wide enough to find all roots. We detail this
since bounding both saddle log moduli separately by the same
constant would give too large a radius.
On \(|z|\le e^l\) the positive comparison
\(U=(1-U)|z|\exp(-5.5(.5-U))\) has a unique solution in
\([0,.12]\) with \(|q|\le U\), by the same circle calculation.
Thus
\[
 |F(z)|\le \int_0^{|z|} U(t)\,dt/t
          =-\log(1-U)-2.75 U^2<.089.
\]
When \(x\le0\), (7) and the estimate at zero give
\[
 |q|\le\sqrt{1+.12^2}e^{-2.75}|z|,\qquad |\eta|<.43 .
\]
Indeed \(r(x)\sqrt{1-2x+.12^2}\) increases in \(x\), and so
does its product with \(A(x)\) by \(|A'|\le A^{3/2}\).
Along a radial segment with \(\theta\le\pi/2-.43\) the real
part of \(q\) cannot be negative since \(\arg q\le\theta+\eta\).
For \(\theta\ge\pi/2\) it cannot be positive since
\(\arg q\ge\theta\). Thus in either case both real parts
\(\Re F^+(z),\Re F^-(1/z)\) have the same weak sign.
In the intervening strip integrate the real parts of \(q\)
radially, using \(\arg q\ge\theta\) when positive and
\(\arg q\le\theta+.43\) when negative. Each value lies between
\(-.071\sin(.43)\) and \(.089\sin(.43)\).
Conjugation therefore gives on the full annulus
\[
 J=F^+(z)-F^-(1/z),\qquad |\Re J|<.089,\qquad
                           |\partial_{\log z}J|\le.24.             \tag{16}
\]

Write \(D_m(z)=\log B(q)+\log I_m(z)\) in each orientation.
The logs are real on the positive axis. By (11) and the bounds
on \(1-bC\), \(|D_m|\le8\). Indeed \(|\log B(q)|<4\),
\(|\log I_*|\le (1.57+\pi)/2\), and the remaining log costs
at most \(-\log(1-.35/.65)\).
Also \(|D_{m+1}-D_m|\le200/(.30m)\) by integrating on the
segment in the disk about \(I_*\).
Define
\[
 K_m=D_m^+(z)-D_m^-(1/z)-\log B_m^+(1),\qquad J_m=J+K_m/m.
\]
Since \(\sum_i|\log(1+r_i)|\le52\) by using the smaller
denominator in each row (and \(d_i^2/\min(a_i,b_i)\le8S_i\)),
we have \(|K_m|\le43,\ |K_{m+1}-K_m|\le1340/m\).
All logs and differences are analytic on the annulus in log
coordinates.

By (3) the root equation is \(e^{mJ_m}=-z^m\).
On \(|\log|z||\le.09\), Cauchy's bounds with radius .005 give
\(|\partial_{\log z}J_m|\le.25\). By (16),
\(\log|z|=\Re J_m\) is a contraction into this interval
at each angle. Along its unique solution the phase
\(b_m=m(\theta-\Im J_m)\) increases strictly, since its derivative
is \(m|1-\partial_{\log z}J_m|^2/\Re(1-\partial_{\log z}J_m)\).
It runs from 0 to \(2\pi m\), so the odd multiples of \(\pi\)
give \(m\) distinct roots. This exhausts the degree.

Finally put \(N=n+1\). The two log radii at fixed angle differ
by at most \(1850/(nN)\), by contraction and
\(1340+43<.75\cdot1850\).
On the smaller annulus the derivative of \(K_N-K_n\) is bounded
by \(1340/(.005n)\). The second derivative of \(J_N\) there is
bounded by \(110\) by applying Cauchy's estimate with radius
.0025 twice, using (16) for the first derivative of \(J\).
For \(0<\theta\le\pi\), compare first at the order-\(n\) radius
and then vary that radius in \(N J_N\).
Since all functions and their log derivatives are real on
the positive ray, this gives
\[
 |b_N-b_n-\theta|\le\theta\left(.24+\frac{1340}{.005n}
                            +\frac{110\cdot1850}{n}\right)<\theta .
\]
The difference is between zero and \(2\pi\), also on the
remaining open half by conjugation. This proves strict interlacing.

For the quantitative assertion write \(w=\partial_{\log z}J_m\).
The disk \(|w|\le1/4\) gives \(|1-w|^2\le(5/4)\Re(1-w)\),
so \(0<b_m'\le5m/4\). By reflection an order-\(N\) root can
be taken at \(0<\theta\le\pi\), necessarily
\(\theta\ge4\pi/(5N)\). The last comparison bounds
\(|b_N-b_n-\theta|\) by \(.72\theta\), so \(b_n(\theta)\)
has distance at least \(.28\theta\) from every odd multiple
of \(\pi\). Extend the phases periodically with their full
increments \(2\pi m\) to measure distances across the cut.
The nearest order-\(n\) root is at angular distance at least
\(.28\cdot16\pi/(25nN)>1/(2nN)\).

## Replay and scope

Run the checker with CPython 3.12.3 and python-flint 0.9.0,
first with no arguments (160 bits), then with argument 128
(288 bits). It checks the scalar enclosures in (5)–(7) and
the real margins, including (9). It also checks the numerical
budgets in (11) and the final angular comparison. The integral
bounds and phase argument connecting these numbers are given above.
The proof gives no exclusion in the rest of the
[intermediate range](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
and does not treat the one-private-unit profile.
