# A fixed angular neighborhood from ordered reversals

Let \(T\) be a labeled centered regular tripod, and put
\[
 .9335\le r<1,\quad h=\sqrt{1-r^2},\quad
 \eta_A=\mathbb E[1_A(hZ)]-\mathbf1/3,\quad Z\sim\gamma_2 .
\]
Consider any ordinary balanced measurable planar partition \(A\).
A change from \(T\) is in an angle \(\lambda\) if its direction
is within \(\lambda\) radians of the outgoing ray of the **two
labels of the change**.

**Uniform comparison.** Suppose
\[
 \begin{split}
 &\text{outside } |X|<10^{-5}h,\quad
          \text{every change is in angle }5\cdot10^{-5},\\
 &|\eta_A|\le 6\cdot10^{-9}.                                  \tag{1}
 \end{split}
\]
Then \(S_r(A)<S_r(T)\) unless \(A\) is a regular tripod, up to
symmetry and null sets. Conditions are almost everywhere. In
particular, **angle \(5\cdot10^{-9}\) alone outside the same disk**
suffices. Indeed the fraction that can change on each exterior
circle is at most \(3(5\cdot10^{-9})/\pi\), and each width
coordinate changes by at most \(5\cdot10^{-9}/(2\pi)\) at each
of its two rays. Together the exterior contributes at most
\(\sqrt3(5\cdot10^{-9})/\pi\) to the norm, and the disk at most
\(\sqrt2(10^{-5})^2/2\).

The angles are small but independent of noise. There is no bound
on the number of changes, the lengths of interfaces, or the number
of components in a circular slice. For instance one can swap
equal angular lengths on the two sides of each ray, with a different
measurable collection of swaps at every radius. One may also vary
the widths. On three exterior pieces of equal mass for **both**
radial laws, use cyclic permutations of the changes of three ray
positions by \((\lambda,0,-\lambda)\), with \(\lambda=5\cdot10^{-5}\)
and the disk unchanged. This gives both balance and \(\eta_A=0\).
The simultaneous splitting is explained in [OWC4](THREE_CELL_ORIGIN_WIDTH.md).

The new step is to charge the changing Gaussian density to violations
of the order along a circle. A short-angle kernel sees one interface
at a time. Its ordered comparison gives a signed Gaussian term
and a positive cost for reversals. The long-angle remainder can
be estimated on the noise scale, even when the changes reach
arbitrarily large physical radii. This replaces the estimate of
two separate changes of density in [PN5 (11)](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md).
The [binary sign calibration of Pagliari, Lemma 2.4](https://arxiv.org/pdf/1905.00623)
uses a fixed normal for a halfspace. Here the normal moves with the
angular observation, and its integrated sign is generally nonzero.
The [moving binary comparisons SW1–SW10](THREE_CELL_MOVING_BINARY_COMPARISON.md)
also use a shifted vertex, with a separate charge near the junction.

## OR1. One origin and three ordered changes

Use \(p=2\pi,\ \phi_0=1/\sqrt{2\pi},\ \Phi\) the standard normal
distribution function, \(b=h/(1+r)<.187\). Write \(R=hx,\ S=hy\)
for radii, \(a=rxy,\ d\nu=x e^{-x^2/2}dx,\ d\mu=R e^{-R^2/2}dR\),
and \(d\sigma=dt/p\) for angles. If \(X,Y\) denote physical vectors
with directions \(\theta,\varphi\), use the measure
\[
 d\Lambda=h^2d\nu(x)d\nu(y)d\sigma(\theta)d\sigma(\varphi),
 \quad K=e^{a\cos(\theta-\varphi)},\quad
 \rho=\exp[-(q\cdot(X+Y)+u^2)/(1+r)],\quad u=|q|.
\]
Thus \(\rho Kd\Lambda\) is the joint law of two correlated
standard Gaussian points after subtracting \(q\) from both,
with marginal \(d\gamma_q(X)=e^{-q\cdot X-u^2/2}d\gamma_2(X)\).
Write \(N=1-S_r\), and \(B^{-q}(X)=B(X-q)\).

First consider a possibly unbalanced \(C\) in angle
\(\delta=.004\) about \(T\) at **all** radii, with
\(u\le2\cdot10^{-8}h\). We construct this frame in OR6.
Orient each ray \(i\) counterclockwise from the old side to the
new side, with unit normal \(n_i\) in that direction and label
jump \(d_i\) (new minus old basis vector). Here the old and new
sides mean the negative and positive angular sides in \(T\).
In relative angle \(t\), the changes tagged by this ray are
\[
 d_i b_i(x,t),\qquad f_{i,x}(t)=1_{t>0}+b_i(x,t)\in\{0,1\}
\]
on the real line with \(b_i=0\) off \([-\delta,\delta]\).
Define in radians
\[
 \alpha_i=\int b_i\,dt,\quad M_i=\int |t b_i|dt,\quad
 P_i=M_i-\alpha_i^2/2,\quad M=\sum M_i,\quad P=\sum P_i .
\]
Filling next to zero on each side gives \(P_i\ge0\),
\((\int|b_i|)^2\le4M_i\), and \(M\le3\delta^2\).
The width deviation \(z_C(x)=p^{-1}\sum d_i\alpha_i(x)\)
satisfies \(\eta_C=\int z_Cd\nu\).
Use the rotation with \(\sum_i\int\alpha_i d\nu=0\), so
\(|\int\alpha d\nu|^2=p^2|\eta_C|^2/3\).
Put \(J=\int x|z_C|^2d\nu,\ W=\int x M d\nu\).

Split \(K=K_++k,\ K_+=(K-1)_+,\ k=\min(K,1)\).
Define \(I_q\) by integrating, for each ray, twice the following
quantity against \(\rho K_+d\Lambda\), then summing:
\[
 1_{t>s}(1-f_{i,x}(t))f_{i,y}(s)
       +1_{s>t}f_{i,x}(t)(1-f_{i,y}(s)).
\]
Here \(t,s\in[-\pi,\pi)\) are measured from that ray. A reversal
requires both angles in its change interval. Write \(I=I_0\)
for this integral at zero displacement, and use \(\mathrm I_0(a)\)
for the Bessel function.

Put \(\psi_i(\varphi)=d_i\cdot1_T(\varphi)\),
\(n_i(t)\) the normal rotated by \(t\), and \(g(v)=2\Phi(v)-1\).
Let \(e=1_C-1_T\). Then
\[
\begin{split}
 N(C^{-q})-N(T^{-q})={}&I_q+
 2\sum_i\int b_i g(b\,n_i(t)\cdot q)d\gamma_q\\
 &-2h^2\sum_i\int b_i R_q(x,t)d\sigma(t)d\nu(x)
                  -\iint e(X)\cdot e(Y)\rho k\,d\Lambda,        \tag{2}\\
 R_q(x,t)={}&\int[\psi_i(\varphi)+
       \operatorname{sgn}(-n_i(t)\cdot Y)]\rho k\,d\sigma(\varphi)d\nu(y).
\end{split}
\]
The ray index in \(R_q\) is implicit. Indeed on a pair with a change
and angle difference below \(\pi/2\), the two positions are in
the same binary chart, since \(\pi/2+2\delta<2\pi/3\).
For \(K_+\) write the binary cut as the signed difference with
sign \(\operatorname{sgn}(t-s)\) plus twice the reversal.
Subtract the reference and use symmetry. At a changed endpoint the
sign is \(\operatorname{sgn}(-n_i(t)\cdot Y)\). Its conditional
mean for the full kernel is \(g(b\,n_i(t)\cdot q)\), since
\(n_i(t)\cdot X=0\). Subtract its \(k\) term and expand the
remaining \(k\) comparison around \(T\). This proves (2).

## OR2. A centered reserve for the reversals

Put
\[
 E=N(C)-N(T)+h^2|\eta_C|^2,\qquad I_*=I+3h^2|\eta_C|^2 .
\]
We claim
\[
 I_*\ge .05h^2 W,\qquad
 E\ge .027 I+.016h^2J-.01h^2|\eta_C|^2 .                     \tag{3}
\]
The unweighted sum of the two orders of reversals in one chart,
integrated in \(dt\,ds\), is
\(M_i(x)+M_i(y)-\alpha_i(x)\alpha_i(y)\). This follows by
expanding the steps, or integrating the linear terms on the two
triangles. Since \(K_+\ge .99a\) there, \(I\) is at least
\[
 \frac{1.98r h^2}{p^2}
       \left(2m W-\left|\int x\alpha\,d\nu\right|^2\right),
 \qquad m=\int x d\nu=\int d\nu/x=\sqrt{\pi/2}.
\]
Subtract \(1/m\) from \(x\) in the last integral and bound the
square of the sum by \(1.5\) and \(3\) times the two squares.
Weighted Cauchy–Schwarz bounds the subtracted square by
\(2(m-1/m)W\). This gives the first assertion.

At \(q=0\) the sign in \(R_0\) integrates to zero by reflection.
The constant kernel 1 in \(k\) contributes exactly
\(-h^2|\eta_C|^2\) in (2). Put \(d=1-e^{-a/2}\).
Freeze \(k-1\) at \(-d\) between distinct rays and zero within
one ray. For the linear term take the derivative of the angular
convolution of \(k-1\) with \(\psi_i\). It is
\[
 -[(k-1)(t+2\pi/3)+(k-1)(t-2\pi/3)]/p
\]
on the change interval, with the convolution zero at zero.
Freezing the derivative therefore contributes \(4d M(x)/p^2\)
to the linear cost. The derivative error is at most \(2a|t|/p\),
so the integrated cost error per radial pair is bounded by
\(2a\delta M(x)/p^2\). The quadratic cost at the frozen values is
\[
 -\frac d{p^2}\sum_{i\ne j}\alpha_i(x)\alpha_j(y)
     =d\,z_C(x)\cdot z_C(y)-2d\,\alpha(x)\cdot\alpha(y)/p^2 .
\]
Its error is at most \(8a\delta(M(x)+M(y))/p^2\)
by the mass bounds in OR1 and \(|k'|\le a\).
After symmetrizing, the terms with \(M,\alpha\) together are
nonnegative. Since \(d\le a/2\), this proves
\[
 E\ge I-1.2\delta h^2 W-.63h^2 J.
\]
Also \(E\ge .037h^2 J\) by [OWC1 (2)](THREE_CELL_ORIGIN_WIDTH.md),
since every width is at least \(1/3-2\delta/p>1/5\).
Take .03 of the preceding inequality and .97 of this last
one and use the first assertion of (3).

## OR3. Radial changes and fragmentation

Let \(\omega=h^2\mathrm I_0(a)d\nu(x)d\nu(y)\),
\(\chi=\min(1,x)\), and \(c=\int\alpha\,d\mu\). Then
\[
 \int\chi|\alpha-c|^2d\mu\le 25000 I/h^2,\qquad
 \int_{x\ge1}P/(1+x)\,d\mu\le 10^4 I .                        \tag{4}
\]
For a chart write
\(H_{xy}(l)=\int (1-f_{i,x}(t+l))f_{i,y}(t)dt\) for \(l>0\).
Put \(s=\min(1,1/\sqrt a)\). On \(0<l<s\),
\[
 K_+(l)/\mathrm I_0(a)\ge .2\min(a,\sqrt a).
\]
For \(a\le1\) use \(\cos(1)>.54\) and
\(\mathrm I_0(a)\le\mathrm I_0(1)<1.3\). For \(a\ge1\)
use \(\cos l\ge1-l^2/2\) and
\(\mathrm I_0(a)\le e^a/\sqrt a\) as in PN4.
The sum \(H_{xy}(l)+H_{yx}(l)\) is at least
\((|\alpha_i(x)-\alpha_i(y)|-l)_+\) by integrating the
signed differences. Integration gives
\[
 I\ge .004\iint\min(1,a)|\alpha(x)-\alpha(y)|^2d\omega .
\]
Indeed for \(v\le2\delta\), \(\int_0^s(v-l)_+dl\ge s v^2/2\).

For the radial estimate, restrict to \(x\ge1/2\) and extend
\(\alpha\) below by its mean on \([1/2,1]\) under \(\nu\).
Write \(D\) for the double integral just displayed.
The unweighted pair difference integral of this extension
is at most \(9D\). The exterior square costs at most \(4D/r\).
For a crossing, replace the inner point by the indicated
mean and use Jensen. Monotonicity of \(\mathrm I_0\) bounds
the two orders together by another
\((8D/r)\nu(0,1/2)/\nu[1/2,1]\). Apply the even Hermite
gap \(2h^2\) for the pair difference to the extension, giving
variance at most \(5D/h^2\) about its mean \(c'\).
For \(x<1/2\), average against \(y\ge1/2\), an event of
conditional probability at least \(7/8\), on which
\(\min(1,a)\ge rx/2\). Thus
\(\int\chi|\alpha-c'|^2d\mu\le20D/h^2\) by the squared
triangle bound. Since \(\int 1/\chi\,d\mu\le1+h^2\),
replacement of \(c'\) by \(c\) costs a factor at most 5.

For the second assertion of (4), take the smallest positive
even \(n\ge2\delta/s\). An inversion from \(t\) to \(t+l\)
in one slice includes an inversion on at least one of the
\(n\) equal steps alternating between the slices. Thus
\[
 H_{xx}(l)+H_{yy}(l)\le n[H_{xy}(l/n)+H_{yx}(l/n)] .
\]
Integrating to \(2\delta\), the left side equals
\(P_i(x)+P_i(y)\) by the plain reversal identity.
The right side is at most \(n^2\) times the cross integral up
to \(s\). For \(x\ge1\) take \((1+x)/2\le y\le3(1+x)\),
an event of conditional probability at least .1 as in PN3.
Now \(a\ge.9335,\ \sqrt a\le 2(1+x)\) and
\(n\le2+.008\max(1,\sqrt a)\). Hence
\( .4\min(a,\sqrt a)/(p^2 n^2)\ge .001/(1+x)\).
This proves (4), including arbitrarily fragmented slices.

## OR4. The moving angular sign

Let \(\mathcal W\) take each label vector to its unit sector axis
divided by \(\sqrt3\), so \(\mathcal Wd_i=n_i\) and its norm is
\(1/\sqrt2\). Put \(m_q=\int e\,d\gamma_q\), and assume
\[
 |m_0|\le u+2h^2\Delta
\]
for a nonnegative error \(\Delta\). We will use
\[
 \left|2\sum_i\int b_i g(b\,n_i(t)\cdot q)d\gamma_q
            -4\phi_0 b\,q\cdot\mathcal Wm_q\right|
   \le .005 I_*+.02bu^2+.02bu h^2\Delta.                      \tag{5}
\]
Take \(u>0\), since for \(u=0\) the left side vanishes.
Below use \(u<8\cdot10^{-9},\ v=u^{3/4}<9\cdot10^{-7}\)
and \(H=u^{-1/4}\). A physical radius greater than \(H\)
has probability at most \(e^{-H^2/2}\) in the centered frame.

Linearizing \(g\) costs at most \(2b^3u^3\). For the normal
difference \(n_i(t)-n_i\) one may replace \(\gamma_q\) by
\(\gamma_2\) at cost at most
\(4\phi_0 bu\,\delta\,2u\sqrt{.004}\): the changed fraction
is at most \(6\delta/p<.004\), and the density change has
\(L^2\) norm at most \(2u\).
Set \(F_i(l)=\int_{-l}^0(n_i(t)-n_i)dt\). For each \(i,x\),
\[
 \left|\int b_i(t)(n_i(t)-n_i)dt-F_i(c_i)\right|
 \le P_i(x)+\tfrac12|\alpha_i(x)-c_i|^2
    +\left|(\alpha_i(x)-c_i)F_i'(c_i)\right|.
\]
More precisely the first two terms bound the error **after
subtracting** the signed vector \((\alpha_i-c_i)F_i'(c_i)\).
Indeed compare with the step at \(-\alpha_i\). The difference
has integral zero and its absolute first moment about that step
is \(P_i\) by expansion. Use the unit Lipschitz bound and
then Taylor for \(F_i\). The signed vector integrates to zero.
Also \(\sum F_i(l)=0\) for common \(l\), whence
\[
 \left|\sum F_i(c_i)\right|\le \delta p |m_0|,
\]
by subtracting the mean of the three \(c_i\) and using the
label jump Gram.

For the integrated error on \(x<1\) use the exact expression
\(P_i+|\alpha_i-c_i|^2/2=M_i-\alpha_i c_i+c_i^2/2\).
A convenient bound for the full integral is
\[
 \int(P+|\alpha-c|^2/2)d\mu
 \le 2\cdot10^5 I/h^2+40h^2 W+.016h^2\sqrt W
       +10^4(1+H/h)I+e^{-H^2/2}.                             \tag{6}
\]
Indeed on \(x<1\) the exact expression is at most
\(2M_i+c_i^2\), using \(\alpha_i^2\le2M_i\). Also
\(\int M d\nu\le .008\sqrt W\) by \(M\le3\delta^2\)
and Cauchy–Schwarz. On \([1,H/h]\) apply (4) to \(P\),
and on the tail use \(P\le1\). For the variance let
\(V=\int\chi|\alpha-c|^2d\mu\). The interval \([1/2,1]\)
has \(\mu\)-mass at least \(.27h^2\), so
\(h^2|c|^2\le 15V+30h^2W\) by the squared triangle inequality.
Using \(\mu(x<1)\le h^2/2\) and adding the half variance for
\(x\ge1\) costs at most \(8V+15h^2W\). This proves (6).

Multiply (6) by \(4\phi_0 bu/p\). The square root term costs
at most \(.001 I_*+.003bu^2\) by (3) and Young's inequality.
Use \(bu/h^2\le 2\cdot10^{-8}/(1+r)\) and
\(bu(1+H/h)=(hu+v)/(1+r)\) for the other terms.
Together these estimates give (5).

## OR5. The remaining density change

We bound the other three terms of (2) compared with their values
at \(q=0\). The following loss bound suffices:
\[
 N(C^{-q})-N(T^{-q})\ \ge\
 N(C)-N(T)+2\sum_i\int b_i g(b\,n_i(t)\cdot q)d\gamma_q
              -.005 I_*-.11bu^2-.014 h^2J .                 \tag{7}
\]
Here and below (7) for \(u=0\) is immediate.

**Tails.** In comparing \(I_q\) from below with \(I\) restrict
both physical radii to \(H\), costing at most \(12e^{-H^2/2}\).
Here \(\rho\ge1-3v\). In the \(k\) terms, including values
at \(t=0\), one can instead truncate the scaled radii at \(H\).
Since \(k\le1\) and \(\rho\le e^{.19u(x+y)}\), the absolute
cost of all such tail errors together with the preceding one is
below \(10^4 e^{-H^2/4}<u^5\). For instance apply
\(.19ux\le x^2/4+(.19u)^2\) to each Rayleigh integral.
This is less than \(.0001bu^2\) since \(b\ge u\).
When a bound below is integrated on the full domain one need
only use the stated integrand bound on the truncated square.

**Quadratic cost.** For \(x,y\le H\), \(|\rho-1|\le v\).
The absolute change of the final integral in (2) is at most
\(v h^2(24/p^2)(\int\sqrt M d\nu)^2\le v h^2 W\),
apart from the preceding tails.

**Variation within a chart.** In \(R_q-R_0\) first subtract its
value at \(t=0\). On the truncated square
\[
 |\rho-1|\le u(.001+.19(x+y)),\quad
 |\partial_t\rho|\le .19ux,\quad |\partial_t k|\le a .
\]
When differentiating the sign, the two moving endpoints cost
at most \(4/p\) times the supremum of \(|\rho-1|\).
The other terms cost at most
\(2(.19ux+a u(.001+.19(x+y)))\).
Thus after integration in \(y\) the absolute angular derivative
is at most \(u(.2+4x+2x^2)\). The resulting cost in (2) is at most
\[
 \frac{2h^2}{p}\left(.2u\cdot .008\sqrt W+6vW\right)
           \le .002 I_*+.003bu^2 ,
\]
using \(\int M d\nu\le .008\sqrt W\) and (3).

**Value on the ray.** At \(t=0\) the bracket in \(R_q\)
vanishes where \(K_+>0\). Thus we can replace \(k\) by \(K\)
there and compute the exact conditional expectation. With
\(\tau_i\) the outgoing tangent and \(G\) the normal contrast
from [PN5](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md), the result is
\[
 R_q(x,0)=e^{r^2x^2/2} e^{-hx\tau_i\cdot q-u^2/2}
 \left[G(-b n_i\cdot q,rx-b\tau_i\cdot q)+g(b n_i\cdot q)\right].
\]
In particular \(R_0(x,0)=0\). The bracket equals
\(2\phi_0 b(n_i\cdot q)(1-H_0(rx))\) up to \(2b^2u^2\),
where \(H_0\) is the function denoted by \(H\) in PN5.
Use its derivative computation and \(0\le1-H_0(t)\le
e^{-t^2/2}/4\) for \(t\ge0\). The Taylor error in (2)
costs at most \(4b^2u^2(.004)\cdot2\), since the mean of
\(e^{uR}\) under \(\mu\) is below 2. In the leading term
removing the density \(e^{-hx\tau_i\cdot q-u^2/2}\)
costs at most \(4\phi_0 bu(.004)(3u)/4\), using
\(\int |e^{-R\tau_i\cdot q-u^2/2}-1|d\mu\le3u\)
uniformly in the ray. These moment bounds follow by
\(uR\le R^2/8+2u^2\) and integration of the Rayleigh density.

The common radial coefficient now permits summation over the
three signed transfers. Using \(\|\mathcal W\|=1/\sqrt2\)
and \(\int d\nu/x=\sqrt{\pi/2}\), the cost is at most
\[
 \frac{\phi_0}{\sqrt2}bu h^2(\pi/2)^{1/4}\sqrt J
             \le .014h^2 J+.046bu^2 .
\]
This is the part of the linear correction localized at the
junction. Adding all four bounds gives (7).

## OR6. Finding the center and returning to balance

Suppose (1) holds. Temporarily call its tripod \(T_0\).
Use \(s=10^{-5}\), and define
\(F(v)=\mathbb E[1_A(h(v+Z))]-\mathbf1/3\).
There is \(q\) with \(F(q/h)=0\) and \(u=|q|\le2\cdot10^{-8}h\).
Indeed \(DF(0)\) differs from the tripod matrix of PN5 by at
most
\[
 \sqrt2\left(s^3/3+(6/p)\,5\cdot10^{-5}\sqrt{\pi/2}\right)
                 <.00009
\]
by integrating \(|Z|\) on the allowed changes. The tripod
matrix has both singular values above .42. The second derivative
bound \(\sqrt2\) from PN5 shows that subtracting \(F\) composed
on the output with the inverse tripod matrix from the identity
contracts the ball of radius \(2\cdot10^{-8}\) into itself.

Write \(B(X)=A(q+X)\). At \(x\ge2s\) all changes relative to
\(T_0\) lie in angle .002: the angular shift is at most
\(\arcsin(2\cdot10^{-8}/(2s))\). Replace by \(T_0\) all changes
of \(B\) outside that angle, obtaining \(C\). Rotate the reference
to impose the OR1 gauge. This costs at most .002 radians since
each signed displacement changes by the same rotation, and
\(|\alpha_i|\le.002\) in the old frame. Thus \(C\) is in angle
\(\delta\) in the new frame. All signed estimates now use this
new \(T\).

Let \(w(x)\) be the fraction replaced, \(\Delta=\int w d\nu\),
\(F_c=\int x w\,d\nu\). We have
\[
 \Delta^2\le 2s F_c,\qquad |\eta_C|\le\sqrt2\Delta,\qquad
 |m_0|\le u+2h^2\Delta .
\]
Indeed the replacement changes mass by at most \(2h^2\Delta\)
in the shifted density by \(d\gamma_q/d(\nu\sigma)
=h^2 e^{r^2x^2/2-q\cdot X-u^2/2}\) on \(x<2s\), counting the
Euclidean norm of each label difference. Use balance of \(A\)
and the unit derivative bound for translated mass vectors.

The improvement in stability when replacing \(A\) by \(C^{-q}\)
is at least
\[
              .0008h^2 F_c-5bu h^2\Delta .                   \tag{8}
\]
To see this, at \(q+X\) the actual unadjusted score is
\(F(rX/h-bq+q/h)+\mathbf1/3\).
At \(q/h\) the scores agree. Up to radius \(2s\) in scaled
coordinates, the derivative differs from that of the centered
tripod at the corresponding point by at most .00016, by the
bound at zero and the second derivative bounds for both
probability vectors. Returning to the reference label on a
replaced point improves the reference contrast by at least
\(.34rx\sin(.002)\) by [RDC1](THREE_CELL_RADIAL_DEFECT.md).
Indeed a transfer of an original sector to either other label
has angular separation from that pair ray at most \(2\pi/3\).
The actual improvement is at least
\((.34\sin(.002)-.00016\sqrt2)rx- bu\)
by the unit scalar derivative bound. Multiply by two, integrate
in the shifted density, and retain nonnegativity of the
quadratic Mehler term. This gives (8).

Finally the displacement calculation
[PN5 (12)–(14)](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md)
gives
\[
 N(T^{-q})-N(T)+4\phi_0 b q\cdot\mathcal Wm_q
                \ge .21bu^2-3bu h^2\Delta .                  \tag{9}
\]
Indeed use the actual balanced mass of \(B\) under \(\gamma_q\)
in (14), then pay for the change to \(C\) with
\(|m_q-\int(1_B-1_T)d\gamma_q|\le2h^2\Delta\).
This step only requires \(u\le.1\), not the local hypothesis
of PN5.

Combine (3), (5), (7), (8) and (9). With common positive terms
discarded, we obtain
\[
 N(A)-N(T)\ge .017 I+.08bu^2+.0008h^2 F_c
                 -1.05h^2|\eta_C|^2-9bu h^2\Delta .
\]
Here \(1.05|\eta_C|^2\le4.2sF_c\), and the last product costs
at most \(.0005h^2F_c+.04bu^2\) by Young's inequality.
This leaves strictly positive coefficients on \(I,bu^2,h^2F_c\).
If all three vanish, \(\eta_C=0\) and (3) gives \(W=0\).
Then \(C=T\) almost everywhere, and so is \(A\).

The [directed scalar checks](check_three_cell_angular_reversals.py)
use python-flint with assertions enabled. The opening cone
condition and origin test are sufficient conditions. The
argument gives no general proof that a maximizing partition
enters these cones.
