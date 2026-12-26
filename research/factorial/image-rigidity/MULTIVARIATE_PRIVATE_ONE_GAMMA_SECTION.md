# One private unit by splitting an averaged exponential section

Delete equal rows of two ordinary exponent columns in any finite
dimension. Assume the unique private row is \((1,0)\), reversing
the columns if necessary. Let the remaining rows be \((a_i,b_i)\)
with both entries positive. Put
\[
 d_i=b_i-a_i,\quad D_i=|d_i|,\quad S_i=D_i^2/\max(a_i,b_i),
 \qquad S=\sum S_i,\qquad
 Q_m(z)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{z^k}{k!}.
\]

**Theorem.** For \(n\ge10^9,\ S\ge15/8\) the roots of \(Q_n,Q_{n+1}\)
have disjoint arguments. In the closed band \(15/8\le S\le57/20\)
all these roots are simple, with strictly alternating arguments in
\((0,2\pi)\), starting and ending at order \(n+1\).
Every cross-order angular gap in this band is greater than
\(1/(2n(n+1))\) radians. In particular SFC(2) holds on these
windows over every characteristic-zero field by rational Bézout
identities.

The [connected graph theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md)
gives the assertion on disjoint arguments for \(S\ge57/20\).
Work in the closed band for the rest of the proof.
[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
covers two special bivariate templates.
[Kriecherbauer et al., Theorems 4.1 and 4.2](https://arxiv.org/pdf/0709.1213)
give large-order zero expansions for exponential sections, away
from and near their critical point. Here the section is averaged
over a product of Gamma variables, and we need the change at one
step in the order.

The private factorial cancels the binomial denominator at one end.
We use this cancellation before splitting the integral. The first
part is a full exponential integrated up to a **fixed real cutoff**
depending on the shared rows. In the second part we retain the
exact remainder. Under a change of probability law the latter is
close to a geometric sum, even at some arguments where the infinite
series diverges. The cutoff is chosen at the positive real balance
of the two exponential rates. This gives a common angle estimate
for the connector of the first integral and the remainder in the
second. In particular the proof works below \(S=2\), where a
geometric estimate at radius one can fail already for the limiting
Gaussian model.

## Identity and conventions

Use the [Gamma normalization and Fourier inversion](MULTIVARIATE_SHARED_GAMMA_SPLIT.md#exact-decomposition)
for just the shared rows. In detail let
\[
 r_i=d_i/a_i,\quad c_i=d_i^2/a_i,\quad
 L(q)=\sum_i[(a_i+d_iq)\log(1+r_iq)-qb_i\log(1+r_i)],\quad
 A(q)=L''(q)=\sum_i\frac{c_i}{1+r_iq}.
\]
Thus \(L(0)=L(1)=0,\ A(t)\ge S\) on the real unit interval.
All row logarithms use the branch real for \(0\le q\le1\).
With independent unit-rate Gamma variables \(T_i\) of shapes
\(ma_i+1\), put
\[
 U=\sum_i[d_i\log(T_i/(ma_i))+d_i-b_i\log(1+r_i)],\quad
 \mathbb E e^{mqU}=e^{mL(q)}B_m(q),\quad
 B_m(q)=B(q)e^{R_m(q)},\qquad B(q)=\prod_i(1+r_iq)^{1/2}.
\]
Since \(D_i/\min(a_i,b_i)>3\) would give \(S_i>3\), we have
\(-.75\le r_i\le3\), and \(\sum1/a_i\le\sum|r_i|\le\sum c_i\le11.4\).
On lines with \(\Re(1+r_iq)\ge.17\) for every row, the same
Euler summation as in the Gamma normalization gives
\[
                 |R_m|\le 20/m,\qquad
                 |\partial_m R_m|\le20/m^2.                       \tag{1}
\]
Indeed use the constants \(1/6,1/4\) there with
\(11.4(1+1/.17)\). For the real tilts \(t\) below, the variable \(U\) has density
\[
 f_m(y)=\frac{m}{2\pi}\int_{\mathbb R}
      e^{m[L(t+iw)-(t+iw)y]} B_m(t+iw)\,dw                          \tag{2}
\]
on the real line. The estimates below give convergence
also for the complex shifts that occur.

Write \(E_m(w)=\sum_{k=0}^m w^k/k!\), \(r=ze^{U-1}\), and use
the probability law \(\mathbb E_1\) with density \(e^{mU}/B_m(1)\)
relative to the original law. For any real \(c\) the exact split is
\[
 \begin{split}
 P_m(z)&=\mathbb E E_m(mr)
        =J_m(z)+z^m B_m(1)d_m H_m(z),\qquad d_m=m^m e^{-m}/m!,\\
 J_m(z)&=\mathbb E[e^{mr}\mathbf1_{U\le c}],\\
 H_m(z)&=\mathbb E_1\left[\frac{m!}{(mr)^m}
            (E_m(mr)-e^{mr}\mathbf1_{U\le c})\right].              \tag{3}
 \end{split}
\]
The Gamma integrals of the individual powers show that \(P_m\)
is \(Q_m\) up to a positive constant and positive rescaling of \(z\).
We use \(H_m\) away from zero. The first integral is entire
and (3) gives analyticity of the second on the punctured plane.

## A uniform saddle bound

Use the following constants. Here \(R\) bounds the increasing slopes.
When \(S<2\), \(r_i>2\) would require \(D_i\ge3\) and \(S_i>2\).

| Range | \(s\) | \(R\) | \(l\) | \(u_0\) | \(b\) |
| --- | --- | --- | --- | --- | --- |
| \(15/8\le S<2\) | \(15/8\) | 2 | .245 | .366 | .87 |
| \(2\le S\le57/20\) | 2 | 3 | .225 | .325 | .79 |

For \(|z|\le e^l\) let
\[
 q=ze^{-1+L'(q)},\quad x=\Re q,\quad v=\Im q,\quad u=|q|,\quad
 a=A(x),\qquad W(t)=\sum_i A_i(t)^2/S_i,\quad A_i(t)=c_i/(1+r_i t).
\]
There is exactly one solution in \(|q|<u_0\), simple and analytic
in \(z\). We will need both inequalities
\[
                  a u\le b,\qquad u^2 W(x)<.56 .                 \tag{4}
\]

### The real comparison

Set \(Z_i(t)=S_i(t-.5)-L_i'(t)\), with \(L_i\) the \(i\)-th summand
of \(L\). For \(0\le t\le u_0\) we claim
\[
 Z_i(t)>0,\qquad A_i(t)-S_i\le M(t)Z_i(t).
\]
One may take the maximum of
\[
 \frac{R(1-t)}{(1+Rt)Z_R(t)},\qquad
 \frac{t}{1/6-t^2/2},\qquad \frac1{.5-t},\qquad
 Z_R(t)=t-.5-\frac{1+R}{R}
  \left[\log(1+Rt)+1-(1+1/R)\log(1+R)\right].                     \tag{5}
\]
Indeed \(Z_i(t)\) is the integral of \(A_i(y)-S_i\) on \([0,1]\)
against \(1-y-\mathbf1_{y<t}\). Divide by \(A_i(t)-S_i\).
For an increasing row the integrand multiplier after division is
\((1-y)(1+r_i t)/((1-t)(1+r_i y))\).
Its derivative in the slope has the sign of \(t-y\). Thus the
integral is smallest at \(R\). For a decreasing row the multiplier
is \(y(1-|r_i|t)/(t(1-|r_i|y))\), giving the minimum at zero
slope by the reverse sign. At \(t=0\) for the latter use the
undivided integral directly. The checker verifies \(Z_R(u_0)>0\)
and \(1/6-u_0^2/2>0\). Both expressions decrease.

The maximum of \(\Re L'(q)\) at fixed \(u\) is \(L'(u)\), since
its derivative in \(x\) is \(\sum c_i/|1+r_iq|^2>0\).
The right side of the saddle equation has modulus at most
\(\exp(l-1-s(.5-u_0))<u_0\) on the circle. All poles are
outside. Rouché gives the claim on the solution. For positive
\(|z|\) write \(Q=q(|z|)\). Then \(u\le Q\), by the same
comparison at \(u\) and uniqueness of the crossing.
We also have \(Q A(Q)\le b\). Below .04 use
\(A(Q)\le 4 S\) on \([0,1]\). Above .04 use (5) to give
\[
 QA(Q)\le Q\{s+M(Q)[l-1-\log Q-s(.5-Q)]\}.                       \tag{6}
\]
The third entry in (5) permits decreasing \(S\) to \(s\).
The [Arb checker](verify_multivariate_private_one_gamma_section.py)
uses intervals of width .0001 from .04 through \(u_0\).
It upper bounds the first entry of (5) by taking
\((1-t)/(1+Rt)\) at the left endpoint and \(Z_R\) at the right.
The last two entries increase. It uses the left endpoint in
the negative log and the right endpoint in the linear term in (6).

### Complex arguments and the row frequencies

Both \(A(x)\exp(\Re L'(q))\) and
\(\sqrt{W(x)}\exp(\Re L'(q))\) increase in \(x\) at fixed \(u\).
Indeed the negative log derivatives of the first factors are
at most \(D=\max(0,\max_i r_i/(1+r_i x))\).
The log derivative of the exponential is at least
\(A(x)/(1+\max_i|r_i|u)\), since
\((1+r_i x)/|1+r_i q|^2\ge 1/(1+|r_i|u)\).
If a row attaining positive \(D\) has \(D_i\ge2\), it contributes
at least \(2D\) to \(A(x)\). Otherwise the largest positive
slope is at most one. For \(x\ge0\) use \(A(x)\ge15/8,\ D\le1\).
For \(x<0\) that unit-gap row contributes \(D\le1/.634\)
and has \(S_i\le1/2\). The others contribute at least
\((15/8-1/2)/(1+.75\cdot.366)\). These inequalities suffice
since then \(\max_i |r_i|\le1\).
On the positive real segment both products also increase by
\(A(t)\ge D\) there. Thus they are bounded by their values
at \(Q\), proving the first part of (4).
For \(g_i=A_i(Q)/S_i\in[1,1+R]\), use
\(g_i^2\le(2+R)g_i-(1+R)\). It follows by completing the square
that \(W(Q)\le (2+R)^2 A(Q)^2/(4(1+R)S)\).
The two rows of the table give (4).

Write \(\nu_i=r_i v/(1+r_i x)\).
We have \(|\nu_i|\le.435\) by (4) for \(D_i\ge2\),
and by \(u_0/\sqrt{1-u_0^2}<.4\) for unit gaps.
With \(y_*=L'(q)=L'(x)+\epsilon+i\eta\),
\[
 \epsilon=\tfrac12\sum d_i\log(1+\nu_i^2),\quad
 \eta=\sum d_i\arctan \nu_i,\qquad
 |\epsilon|\le .435 a|v|/2<.19,\quad |\eta|\le a|v|.              \tag{7}
\]
The real denominators at \(x\) are at least .634. For positive
slopes with \(D_i\ge2\) and \(x<0\) use
\(|r_i x|/(1+r_i x)\le.435\).
By conjugation use \(z\) with argument \(0\le\theta\le\pi\).
The saddle is upper in the open upper half-disk by continuation
from zero, since a real saddle would require real \(z\).
Thus \(\psi=\theta+\eta=\arg q\in[0,\pi]\).

## Choosing the cutoff

Put \(F(z)=L(q)-qL'(q)+q\), so \(zF'=q\).
The comparison \(u\le U_0\), where \(U_0\) is the small solution
of \(U_0=|z|\exp(-1-s(.5-U_0))\), gives by radial integration
\[
             |F(z)|\le U_0-sU_0^2/2<l-.004 .
\]
Use \(u_0\) in the final bound. Let \(\ell_0\) be the unique
solution to \(\ell_0=F(e^{\ell_0})\) in \([-l,l]\), and set
\[
                   c=1-\ell_0,\qquad \mu=L'(1).
\]
In fact \(\ell_0>0,\ \mu-c>.08\).
To see this put \(E=-L'(0)-S/2,\ E'=\mu-S/2\).
They integrate \(A(t)-S\) against \(1-t,t\) respectively.
We have \(E\le3E'\). Decreasing rows have increasing excess
and contribute at least as much to \(E'\). For increasing rows
the ratio is largest at slope 3 because the density proportional
to \((1-t)/(1+r_i t)\) has decreasing mean as the slope increases
(the density ratio is decreasing, so the normalized densities
cross once). The checker evaluates the ratio at 3.
Since \(q(z)\ge z e^{-1+L'(0)}\) for positive real \(z\),
\(\ell_0\ge e^{-1-S/2-3E'}\). Hence
\[
 \mu-c\ge S/2-1+E'+e^{-1-S/2-3E'}
       \ge-1/16+e^{-1-15/16}>.08
\]
by monotonicity.

Write \(\ell=\log|z|,\ \delta=\ell-\ell_0\).
The two domains used below are
\[
 \mathcal D:\quad |\ell|\le l,\quad
                    |\ell-\Re F(z)|\le.0001 ,
 \qquad
 \mathcal V:\quad -.5\le\delta\le.004,\quad
                    \delta\ge-.4|\arg z|-.004 .                 \tag{8}
\]
Here \(|\arg z|\) denotes circular distance from the positive ray.
In \(\mathcal D\) the bands at fixed angle are intervals, by
\(|q|\le.366\). The curve \(\ell=\Re F(z)\) has slope
\(-v/(1-x)\) in \(\theta\), between \(-.4\) and zero on the
upper half. Use \(u/\sqrt{1-u^2}<.4\).
Thus on \(\mathcal D\), \(-.4\theta-.00016\le\delta\le.00016\)
in the upper half, and \(|\delta|<.49\).
In particular all log-coordinate disks of radius .002 centered
there belong to \(\mathcal V\).

The common angular estimate is
\[
 e^\delta\cos w-1-\delta+.28\sin^2 w <.00002
                \quad (|\arg z|\le w\le\pi,\ z\in\mathcal V).   \tag{9}
\]
For \(w\ge.11\) the upper bound improves to \(-.0005\).
The checker uses \(p=\min(.5,.4w+.004)\) and bounds the
left side by
\(e^{.004}p^2/2-e^{-p}(1-\cos w)+.28\sin^2 w\)
on 31416 consecutive intervals of width .0001 from zero.

## The full exponential below the cutoff

For \(m\ge10^9,\ z\in\mathcal D\) write
\[
 I_m(z)=e^{-mF(z)}J_m(z)/B(q),\qquad C=L''(q),\qquad
 I_*=(1-qC)^{-1/2}.
\]
We prove
\[
                |I_m-I_*|<.02,\qquad
                |I_{m+1}-I_m|<550/m.                           \tag{10}
\]
The root is continued from one since \(|q C|\le u a\le.87\).
All integrals below include the prefactor \(m/(2\pi)\) of (2).
As in the [two shifted contours](MULTIVARIATE_SHARED_GAMMA_SPLIT.md#the-two-contours-and-their-losses)
we move the density integral from \(y\le c\) to \(y=y_*+s\)
through \(c+i\eta\), then vertically down to \(c\).
We supply the loss estimates here since the exponent, cutoff
and allowable slopes have changed.

### The horizontal and its endpoint

Fix the real tilt \(t\) in (2). For each row the real exponent
from \(L_i(t+iw)-(t+iw)L_i'(q)\) is maximized at
\[
 w_i=v\,\frac{1+r_i t}{1+r_i x},
 \qquad
 \partial_w^2\Re L_i(t+iw)=
       -\frac{A_i(t)}{1+(r_i w/(1+r_i t))^2}.
\]
Indeed the arctangents agree there. The maximum is
\(L_i(t)-t\Re L_i'(q)+(a_i+d_i t)\log(1+\nu_i^2)/2\)
by substitution. Its derivative in \(t\) is \(L_i'(t)-L_i'(x)\),
and at \(t=x\) all maxima occur at \(w=v\).
Including the exponential in (3), the resulting upper bound
per unit \(m\) relative to \(\Re F\), before the multiplier
\(B_m/B(q)\), is
\[
 P(s,t)=x(e^s-1)-ts+L(t)-L(x)-(t-x)L'(x).                        \tag{11}
\]

Use \(t_l=\min(x,0)-.02/\sqrt a\).
Choose \(s=L'(t)-L'(x)\), down to \(t=t_l\), then freeze
this tilt farther left. The right end satisfies
\(L'(t_e)=c-\epsilon\) and \(0<t_e<1.10\).
Indeed \(c>.75\) and \(L'(1.10)\ge\mu+.1S/1.10\), so use
(7) and \(\mu-c>.08\).
On \(t_l\le t\le1.10\),
\[
 1+r_i t\ge.17,\quad |r_i/(1+r_i t)|\le6,\quad
                       1.3\le A(t)\le20 .
\]
For \(t<0\) use \(1+r_i t\ge.634-.06\) on increasing
rows and \(1+r_i t\le1+.75(.366+.02)\) on decreasing ones.
For \(t\ge0\), use \(A_i/S_i\le4\) through one and
\(1-.75\cdot1.10=.175\) to the right of one.
Also \(a\le11.4/.634<18\).
The right end lies well beyond the saddle, since
\(\Re y_*=1+\log u-\ell\), so \(c-\Re y_*=\delta-\log u>.5\).

On the optimizing segment the derivative of (11) in \(s\)
is \(xe^s-t\). For \(x\le0\) it decreases through zero
at \(s=0\). For \(x>0\) and \(t>0\) its sign is that of
\(\log x+L'(t)-L'(x)-\log t\).
The derivative of the latter changes sign at most once,
from negative to positive, since \(tA(t)\) is increasing.
At \(t=x\) the function vanishes with negative derivative by (4).
For \(t\le0,\ x>0\) the original derivative is positive.
Thus the maximum between the saddle and either endpoint
of any truncated right segment is controlled by its boundary
values, with no second interior maximum. On the frozen left
the derivative is at least \(.02/\sqrt a\).

At the right endpoint (11) is minimized in \(t\) by \(t_e\)
and we may instead use \(T=1-.007\).
The log loss estimate at this point also holds on the vertical
\(c+i\gamma,\ 0\le\gamma\le\eta\).
Indeed apportion \(\gamma\) among rows by scaling each
\(d_i\arctan \nu_i\) by \(\gamma/\eta\).
The maximum of the real density exponent in each row at tilt
\(T\), beyond \(L_i(T)-Tc_i'\) with the real parts \(c_i'\)
summing to \(c\), is
\[
 -(a_i+d_iT)\log\cos\big((\gamma/\eta)\arctan\nu_i\big).
\]
At \(\eta=0\) the added terms are zero.
The quotient \(-\log\cos t/t^2\) is increasing on \((0,\pi/2)\)
by two integrations of \(\sec^2 t\). Hence the sum is at most
\[
 \frac12(\gamma/\eta)^2
 \sum_i (a_i+d_i T)\nu_i^2
 \ \le\ \frac12(\gamma/\eta)^2 v^2 W(x)
 \ \le\ .28\sin^2(\theta+\gamma)
\]
by (4), \(a_i+d_iT\le\max(a_i,b_i)\), and concavity of
sine on \([0,\pi]\) with \(v=u\sin(\theta+\eta)\).
Furthermore \(L(T)-Tc\le-c-.007(\mu-c)+5.7\cdot.007^2
<-c-.00028\).
The exponential adds \(e^\delta\cos(\theta+\gamma)\).
Use (8)–(9) to bound the total relative log rate by
\[
                     \ell-\Re F-.00028+.00002\le-.00016.        \tag{12}
\]
At \(\gamma=\eta\) the row optima are precisely those in (11)
at \(T\). Thus (12) applies to the endpoint of the horizontal
optimization as required.

### Local integral and tails

Take \(\lambda=s/\sqrt a,\ h=\sqrt a(w-v)\) and on
\(|\lambda|\le.008\) use the straight tilt \(t=x+\lambda/\sqrt a\).
This portion is present because the left optimizing interval
reaches distance at least \(.02\sqrt a/1.02\) in \(s\) from
zero. Integrate \(A\) using \(|d_i/(a_i+d_i x)|\le\sqrt a\)
on the first \(.02/\sqrt a\) in \(t\).
The right interval is longer by the preceding estimate on
\(c-\Re y_*\).
On the local rectangle \(|\lambda|\le.008,\ |h|\le.015\)
write \(d=\lambda+ih,\ R_0=|d|\). The exponent after removing
the saddle and its quadratic part are respectively
\[
 \begin{split}
 P&=q(e^s-1-s)+L(q+d/\sqrt a)-L(q)-d y_*/\sqrt a-d\lambda,\\
 P_2&=a q\lambda^2/2+(C/a)d^2/2-d\lambda .
 \end{split}
\]
For a real \(\kappa,\ |\kappa|\le.435\) common to the two,
\[
 \begin{split}
 \Re P,\ \Re P_2&\le-.05\lambda^2-.3(h-\kappa\lambda)^2,\\
 |P-P_2|&\le .9|\lambda|^3+.18 R_0^3,\qquad |P|\le3R_0^2.         \tag{13}
 \end{split}
\]
Indeed \(|s|\le.034,\ R_0\le.017\).
In (11) at this tilt the real quadratic coefficient is
at most \(-(1-.87)/2\).
The real Taylor error is at most
\((.87\sqrt{18}e^{.034}/6+.18)|\lambda|^3\)
by the cubic remainder of the exponential and
\(|L'''(q+\tau d/\sqrt a)|\le a^{3/2}/(1-.017)^2\),
\(0\le\tau\le1\), also valid from \(x\) along the real increment.
This gives the first loss term and proves the absolute Taylor bound.
The row maxima are at \(h=\nu_i\lambda\).
Up to \(|h|=.015\) one has
\(|r_i w/(1+r_i t)|\le(.435+.015)/.992\)
and \(A_i(t)\ge A_i(x)/1.008\). Integrate the row curvatures
and use the weighted mean \(\kappa=\sum A_i(x)\nu_i/a\).
This proves (13), including the quadratic by scaling to zero.
Outside this local frequency interval the extra loss is at least
\(.3(.015-.435\cdot.008)^2>.000039\) by monotonicity.
At the boundary in \(s\) the optimizing tilt does at least as
well as the straight tilt in (11).
Consequently outside the rectangle the loss is at least
.000003 by the shape argument and (12).

Here are details on the absolute integration. All the above
maximizing frequencies have modulus below 1.1 since
\(|w_i|\le u+.435|t-x|\), and the vertical scales the arctangents
toward zero. Through \(|w|=3\) the negative second derivative
in \(w\) has size at least \(A_i(t)/325\) for each row.
Beyond 3 the additional loss from the row maxima is at least
\(.005+.006(|w|-3)\) by concavity. We also have
\[
       \log |B_m(t+iw)/B(q)|\le 4+5.7|t+iw|
\]
by (1) and \(|\log B(q)|\le 5.7\cdot.366/.634<3.3\).
These estimates justify (2) and the contour motion by the
[Fourier inversion argument](MULTIVARIATE_SHARED_GAMMA_SPLIT.md#tails-and-fourier-inversion).
For each tilt the intervening imaginary shifts are obtained
by scaling the same row arctangents, so the Fourier integrals
converge locally uniformly there. The tilted inversions coincide
by continuation. The far left connector vanishes using \(t_l<0\).
The horizontal length before the frozen part is at most \(20\cdot1.5\),
the latter costs \(\sqrt a/(.02m)\) in length, and the vertical
has length at most .87. The omitted integral in \(I_m\) is
therefore less than \(1/m\), using
\[
 \frac{33m}{2\pi}\left(6 e^{23-.000003m}
                    +\frac{2e^{23-.005m}}{.006m-5.7}\right).
\]
The full plane integral of \(e^{mP_2}\) with measure
\(m\,d\lambda\,dh/(2\pi)\) is \(I_*\) by integrating first in \(h\).
Here \(\Re C>0\) and \(\Re(1/C)\ge1/a\) by Cauchy–Schwarz
as in the [Gaussian integration for the shared split](MULTIVARIATE_SHARED_GAMMA_SPLIT.md#local-quadratic-and-errors).
By (13) its omitted part is less than \(1/m\), keeping half
the loss for integration and using the other half off the rectangle.

In the scaled coordinates \(X=\sqrt m\,\lambda,\ Y=\sqrt m(h-\kappa\lambda)\)
the dominating density is \(e^{-.05X^2-.3Y^2}/(2\pi)\).
It has mass below 4.1, integral of \(|X|^3\) below 207,
and moments of \(1.44|X|+|Y|\) of orders one through three
below \(20,140,1302\) respectively. The checker uses the Gaussian
integrals and the triangle inequality in each \(L^j\).
The local multiplier \(V=B_m(q+d/\sqrt a)/B(q)\) has
\[
 |V|\le1.2,\quad |V-1|\le3 R_0+24/m,\quad
                          |\partial_m V|\le24/m^2 ,
\]
using \(\sqrt a R_0/(2(1-.017))\) for the change of \(\log B\)
since \(\sum |d_i|/(a_i+d_i x)\le a\).
Integrate (13) on the segment from \(P_2\) to \(P\), then
add the multiplier error. The first bound in (10) follows from
\[
 \frac{.9\cdot207+.18\cdot1302+3\cdot20}{\sqrt m}
                           +\frac{2+24\cdot4.1}{m}<.02 .
\]
The rectangle and \(P\) do not depend on \(m\).
For the adjacent comparison interpolate the local integral at
real orders. Its derivative times the order costs at most
\(1.2(4.1+3\cdot140)+24\cdot4.1/m\) using (13) on the derivative
of the prefactor, exponential and multiplier. Adding the two
tails proves (10).

## The endpoint average and the geometric factor

On \(\mathcal V\) we claim
\[
  H_m(z)=h(\mu)\,(1+\omega_m(z)),\qquad
  h(y)=(1-e^{1-y}/z)^{-1},\qquad |\omega_m|<25000/m .             \tag{14}
\]
The mean parameter in this formula is the limiting one.
The choice of \(\mathcal V\) permits the Cauchy estimates
needed at consecutive orders.

### Bounds for the averaged variable

Put \(Z=U-\mu\). From (1) at \(1+t\) for \(|t|\le.01\)
one has
\[
 |\mathbb E_1 Z|\le6/m,\qquad \mathbb E_1 Z^2\le12/m,\qquad
 \Pr_1(|Z|>.005)\le 3e^{-.000001m}.
\]
Indeed the first two cumulants of \(U\) are
\(\mu+(\log B_m)'(1)/m,\ A(1)/m+(\log B_m)''(1)/m^2\).
Use \(A(1)\le11.4,\ \sum|d_i|/b_i\le11.4\) and Cauchy
on \(R_m\) with radius .01.
For the probability use the two tilts \(t=\pm.00041\)
with \(A(1+t)\le12\) throughout the segment and
\(|\log B_m(1+t)-\log B_m(1)|\le6|t|+40/m\).
The negative tilt \(-.0025\) similarly gives
\[
             \Pr_1(U\le c+.05)\le2e^{-.000039m}                 \tag{15}
\]
since \(\mu-c>.08\) and \(A(t)\le11.4\) on the real unit interval.

### Pointwise section estimates

Put \(s=U-c\), so \(r=e^{\delta+s+i\theta}\).
For \(s\le0\) the integrand in \(H_m\) is exactly
\[
        -mr\int_0^1(1-t)^m e^{mrt}\,dt                         \tag{16}
\]
by Taylor's integral remainder. Its modulus is bounded by
\(2m e^{.00002 m}\), since \(|r|\le e^{.004}\),
\(\log(1-t)\le-t-t^2/2\).
For \(s>0\) write
\[
 G_m(r)=\frac{m!}{(mr)^m} E_m(mr).
\]
For \(|r|\ge1\) the reversed sum has modulus at most \(m+1\).
For \(|r|<1\) it equals (16) plus
\(m!(mr)^{-m} e^{mr}\).
The last term costs at most
\[
       3\sqrt m\, e^{m(\Re r-1-\log|r|)} .
\]
The exponent per unit order decreases with \(s\) until
\(|r|=1\), so (9) bounds it by .00002.
The integral (16) costs at most \(m\) here.
This proves by (15) that the entire part \(s\le.05\)
contributes at most \(1/m^2\) in absolute value.

Suppose henceforth \(s>.05\), and set \(D=|1-1/r|\).
Then \(D>.03\). For \(\theta\ge.035\) minimize over the
modulus to get the sine bound up to \(\pi/2\) and one thereafter.
For smaller angles use \(\delta+s>.032\).
If \(s>.075\) the bound improves to \(D>.048\) by using
angle .05 in the same argument. In the case \(|r|<1\)
one necessarily has \(\theta>.11\), so \(|1-r|>.10\),
and the extra exponential term above is bounded by
\(3\sqrt m e^{-.0005m}\) by (9).

We prove uniformly for \(s>.05\)
\[
 \left|\frac{G_m(r)}{h(U)}-1\right|
 \le
 \begin{cases}
  6/(mD^2),& |r|\ge1,\\
  17/(m|1-r|^2),& |r|<1 .
 \end{cases}                                                     \tag{17}
\]
For \(|r|\ge1\) let \(a_j=m^{\underline{j}}/m^j\) for
\(0\le j\le m\), extended by zero afterward, and \(w=1/r\).
Thus \(G_m=\sum a_j w^j\).
The coefficients after the constant in \((1-w)G_m\) are
\(d_j=a_j-a_{j-1}=-(j-1)a_{j-1}/m\), \(j\ge1\).
Their successive differences are
\[
 e_j=d_{j+1}-d_j=(j(j-1)/m-1)a_{j-1}/m .
\]
In turn \(e_{j+1}-e_j=a_{j-1}(3j-1-j(j-1)(j+1)/m)/m^2\).
The sequence \(e_j\) starts at \(-1/m\), first increases
and then decreases to zero, since the cubic in the difference
is positive at one and concave thereafter. Its maximum is at most \(2/m\)
since
\[
  \frac{j(j-1)}m a_{j-1}
  \le \frac{j^2}m e^{-(j-1)(j-2)/(2m)}
  \le \frac{j^2}m e^{-j^2/(4m)+3/(2m)}<2
\]
for the nonzero terms. Thus the variation including the initial
jump from zero is at most \(6/m\). Since \(d_1=0\),
multiplying \((1-w)G_m-1\) by \((1-w)^2\) gives an absolute
coefficient sum at most \(6/m\), proving the first case.

For \(|r|<1\), substitute \(t\mapsto t/m\) in (16).
It becomes \(-r\int_0^m e^{-(1-r)t}f(t)\,dt\), with
\(f(t)=(1-t/m)^m e^t\).
At zero \(f=1,f'=0,f''=-1/m\), and at \(m\) all three vanish.
Three integrations by parts give the leading value
\(-r/(1-r)=h(U)\) with relative error at most
\((1/m+\int|f'''|)/|1-r|^2\).
Indeed
\[
 f'''(t)=\frac{-t^3+3mt-2m}{m^3}(1-t/m)^{m-3}e^t .
\]
The last two factors are at most \(e^{10/m-t^2/(4m)}\)
by the log quadratic inequality. Integrating the three absolute
terms gives
\[
 \int|f'''|\le e^{10/m}(8m^2+6m^2+2m\sqrt{\pi m})/m^3<15/m.
\]
The extra exponential term is absorbed in (17) since
\(|r|\ge e^{-.5}\).

### Taking expectations

For \(|Z|\le.005\) the entire segment from \(\mu\) to \(U\)
has \(s>.075\). There \(|1-r|>.048\), and hence
\[
 |h'/h|\le21,\qquad |h''/h|\le 21+2\cdot21^2=903,\qquad
                      |h/h(\mu)|\le e^{.005\cdot21}<1.12 .
\]
Here the last quotient is evaluated along the segment.
By (17) the relative error at \(h(U)\) is at most \(8000/m\).
In averaging \(h(U)\), Taylor's formula with the mean and
second moment above costs at most
\[
                 \frac{21\cdot6+1.12\cdot903\cdot6}{m}
\]
relative to \(h(\mu)\), plus the omitted tails of the constant
and linear terms. Those tails cost less than \(1/m^2\)
by Cauchy–Schwarz and the exponential probability bound.
Also \(|h(\mu)|>1/3\), since \(\delta\ge-.5,\ \mu>c\).
On \(s>.05,\ |Z|>.005\) use \(|h(U)|\le1/.03\) and (17),
again costing less than \(1/m^2\) after integration.
Together with the part below the cutoff and \(1.12\cdot8000/m\)
these estimates prove (14).

## Consecutive phases

On \(\mathcal D\) write
\[
 K_m=\log B(q)+\log I_m-\log B_m(1)-\log d_m-\log H_m,
                   \qquad F_m=F+K_m/m .
\]
Take the logs real at positive \(z\).
For \(I_m\) use (10) around \(I_*\) with
\(.13\le |1-qC|\le1.87\).
For \(H_m\) use (14) with the principal log of
\(1-e^{1-\mu}/z\), which avoids the negative ray
since \(\delta\ge-.004\) at \(\theta=0\).
The logs respect conjugation and are single valued.
Equation (3) becomes
\[
                           e^{m F_m(z)}=-z^m .                    \tag{18}
\]
We give the constants for the phase comparison explicitly.
On \(\mathcal D\) one has
\[
 |K_m|\le 40+\tfrac12\log m,\qquad |K_{m+1}-K_m|\le 60000/m .
\]
Indeed \(|\log B(q)|<3.3,\ |\log B_m(1)|<6\),
\(|\log I_m|<3\) and \(|\log H_m|<7\) by the displayed bounds.
For \(d_m\) use Stirling's formula and
\(|\log(d_{m+1}/d_m)|=|m\log(1+1/m)-1|\le1/(2m)\).
The changes of the two analytic logs from (10) and (14)
are at most \(800/m\) on \(\mathcal D\) and \(51000/m\)
on \(\mathcal V\), respectively.
Use (1) for the other order dependence.

Use log-coordinate derivatives denoted by dots.
Work first on the inner band \(|\ell|\le l,\
|\ell-\Re F|\le.00001\). Its log disks of radius .00005
are in \(\mathcal D\) by (8) and the bound on \(F\).
Consequently
\[
 |\dot F_m|\le.38,\qquad |\ddot F_m|\le100,\qquad
 |\dot K_{m+1}-\dot K_m|
       \le\frac{800/.00005+51000/.002}{m}.                      \tag{19}
\]
Use Cauchy's bounds for \(K_m\), (8) for the larger disks
of the endpoint term, and
\(\ddot F=q/(1-q C)\) for the saddle.
In particular \(\ell=\Re F_m\) has exactly one solution
in this band at each angle, by opposite boundary signs
and strict monotonicity of the difference. Denote it by
\(\ell_m(\theta)\). Its slope has modulus below .62
and \(|\partial_\theta(\ell_m+i\theta)|\le1.62\).
Along this curve the phase \(b_m=m(\theta-\Im F_m)\)
has derivative
\[
            b_m'=m\frac{|1-\dot F_m|^2}{1-\Re\dot F_m}
                           \in (0,1.38m] .
\]
Use \(|1-w|^2\le(1+.38)\Re(1-w)\) for \(|w|\le.38\).
The phase increases from zero to \(2\pi m\).
Thus the odd multiples of \(\pi\) in (18) give \(m\)
distinct roots and exhaust the degree.

Put \(N=n+1,\ M_n=40+\tfrac12\log n\).
At fixed angle, by (19),
\[
             |\ell_N-\ell_n|\le \frac{60000+M_n}{.62 nN}.
\]
The intervening segment lies in the inner band.
For \(0\le\theta\le\pi\) compare the phases first at \(\ell_n\)
and then move the order-\(N\) radius.
The contribution from \(\Im F\) there is at most
\(.366\theta\) by integrating at constant radius.
For \(\Im(K_N-K_n)\) integrate (19) along the order-\(n\) curve.
For the radial change use \(|\Im\dot F_N|\le 162\theta\)
on the intervening segment. Indeed each fixed convex combination
of the two log-radius curves has speed at most 1.62
in the log plane, and the derivative is real on the positive ray.
It follows that
\[
 |b_N-b_n-\theta|\le\theta
 \left(.366+1.62\frac{800/.00005+51000/.002}{n}
           +\frac{162(60000+M_n)}{.62 n}\right)<.6\theta .        \tag{20}
\]
This gives \(0<b_N-b_n<2\pi\) on the open upper half and
at \(\pi\), and on the open lower half by reflection.
Hence the arguments strictly alternate.
At any order-\(N\) root reflected into \(0<\theta\le\pi\),
\(\theta\ge\pi/(1.38N)\), and \(b_n(\theta)\) has distance
at least \(.4\theta\) from every odd multiple of \(\pi\).
The derivative bound for \(b_n\) yields a circular gap
at least \(.4\pi/(1.38^2 nN)>1/(2nN)\), using the periodic
extension of the phases with their full increments.
This proves the theorem.

## Replay and remaining scope

Run the checker with CPython 3.12.3 and python-flint 0.9.0,
first with no arguments (160 bits), then with argument 128
(288 bits). It verifies the real saddle bounds, angular estimate,
integral and phase budgets. The change of law, contour deformation
and endpoint comparison are proved above. Both the smaller
curvatures and lower orders still have
[open ranges](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication).
