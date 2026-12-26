# Explicit separation at directed curvature one

Take two ordinary exponent columns in any finite dimension, delete
equal rows and suppose the only private row is \((1,0)\). For
shared rows \((a_i,b_i)\) put
\[
 d_i=b_i-a_i,\quad Y=\sum_i d_i^2/b_i,\quad \Delta=\sum_i d_i-1,\qquad
 Q_m(t)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{t^k}{k!}.
\]

**Theorem.** The roots of \(Q_n,Q_{n+1}\) have disjoint arguments if
\[
              n\ge10^{72},\qquad n^{1/3}|1-Y|\le10^{-5}.         \tag{1}
\]
In particular this proves SFC(2) on those windows over any field
of characteristic zero, by a rational Bézout identity. The
condition includes \(Y=1\) with no restriction on the total
degrees. Examples at equality in curvature include two copies of
\((1,2)\), or the two shared rows \((3,2),(1,2)\).

The [subcritical comparison](MULTIVARIATE_PRIVATE_ONE_SUBCRITICAL.md)
uses a Gaussian derivative when the quadratic coefficient is
positive. At zero coefficient the model becomes \(\pi\operatorname{Hi}\).
[Gil, Segura and Temme, Sections 5 and 6](https://ir.cwi.nl/pub/10698/10698D.pdf)
give complex zero asymptotics and numerical comparisons for this
Scorer function. We need consecutive-order errors for the actual
lattice moments. The previous
[bounded](MULTIVARIATE_EFFECTIVE_BOUNDED_PRIVATE_CUBIC.md) and
[escaping](MULTIVARIATE_EFFECTIVE_PRIVATE_CUBIC_FIELD.md) cubic
comparisons give computable thresholds for physical roots. Here
we give a numerical order bound for common rays. Two small
rectangles suffice for the bounded comparison. Outside them at
large imaginary height we compare a saddle and a rotated endpoint,
using two straight rays through the perturbed saddle. The
temperature bound in (1) is small. The transition to the fourth-power bounds
requires additional estimates. The
[uniform comparison](MULTIVARIATE_PRIVATE_ONE_NONNEGATIVE.md)
supplies them for \(Y\le1\).

## Localization and scaling

Write \(N=n+1,\ u=1/t,\ e_i=-d_i,\ r_i=e_i/b_i,\ \delta=|1-Y|\).
Take logs near the positive ray and put
\[
 \xi_m=\log\left(u m^{-\Delta}\prod_i b_i^{-d_i}\right),\quad
 c=\tfrac12\left(1+\sum_i e_i^3/b_i^2\right),\qquad \ell=c^{-1/3}.
\]
We have
\[
 \sum_i1/b_i\le\sum_i|r_i|\le Y\le1.001,\quad
 -.51\le r_i\le1.001,\qquad .24<c<1.01,\quad 1/2<\ell<2 .
\]
Indeed a negative unit gap has \(b_i\ge2\), and for larger
absolute gaps use \(|r_i|\le Y/|e_i|\).

For any common ray the [moving cutoff](MULTIVARIATE_PRIVATE_ONE_MOVING_CUTOFF.md)
implies
\[
        |\xi_m|\le65\cdot10^8\sqrt{(\log n)/n}+10^5\delta^2
                         \qquad(m=n,N).                            \tag{2}
\]
To check the last term, use its notation \(P,\Lambda,Z,\mu,Q\).
Outside the shared curvature band of that theorem there is
no common ray at these orders. The centering at \(\Lambda(1)=1-\mu\)
is exact for \(\xi_m\) as in the subcritical comparison. When
\(Y>1\), the actual balance is at \(\Lambda(Q)\) with
\(Z(Q)=Z(1)=0\). Since \(1/24\le P'\le17\),
\[
 0=\int_Q^1\frac{1-t}{t}(1-P(t))\,dt,\qquad
             1-P(t)\ge (1-t)/24-\delta .
\]
The mean of \(1-t\) under weight \((1-t)/t\) is at least
\(2(1-Q)/3\), since the extra factor \(1/t\) increases with
\(1-t\). Thus \(1-Q\le36\delta\). Integrate
\(\Lambda'=(1-P)/t\) to obtain the extra error in (2).

For real \(n\le m\le N\) set
\[
 \epsilon=m^{-1/3},\quad h=\epsilon^2/\ell,\quad
 T=\ell^2(1-Y)/\epsilon,\quad H=\xi/h=x+iy,\qquad R=|H|.
\]
Write \(E_0=10^{-24}\). We have \(\epsilon\le E_0,\ |T|\le5\cdot10^{-5}\)
since \(\delta/\epsilon\le10^{-5}(N/n)^{1/3}\).
At the two roots and throughout the segment between their scaled
fields, for every such \(m\),
\[
                         \epsilon\sqrt R\le10^{-9}.               \tag{3}
\]
Indeed at an endpoint its own \(\epsilon\sqrt R=\sqrt{\ell|\xi|}\)
is below \(10^{-10}\) by (2), and \(\epsilon_n/\epsilon_N<2\).
A dot means \(m\partial_m\) at fixed profile and \(H\), so
\(\dot T=T/3,\ \dot\epsilon=-\epsilon/3\).

## The interpolated moment

Reverse and normalize as in the subcritical comparison. At integer
orders the moment up to nonzero factors is \(h\sum_{k=0}^m f_m(kh)\)
with
\[
 f_m(kh)=\frac{m!}{(m-k)!}\,u^k
              \prod_i\frac{(mb_i+ke_i)!}{(mb_i)!}.
\]
Put \(q=k/m\) and \(g(q)=\log(1-q)+\sum_i e_i\log(1+r_iq)\).
For \(q<1\) the log modulus of the consecutive summand ratio is
at most \(xh+g(q)+3/m\). The error bound follows as in (3)
of the subcritical comparison with lower row bound \(.49 mb_i\).
Now
\[
 (1-q)g'(q)=-1+(1-q)\sum_i\frac{e_i^2}{b_i+e_i q}
              \le\delta-.4q .
\]
Indeed the derivative on the right of the equality is at most
\(-.49Y\), by bounding \((1+r_i)/(1+r_iq)^2\) at the endpoints.
Thus \(g'(q)\le 3\delta-.4q\) (use \(1/(1-q)\le2\) while the
upper numerator is positive). This gives
\(g(q)\le3\delta q-.2q^2\le12\delta^2\). As strictly decreasing
moduli exclude a zero by multiplication by \(1-e^{i\arg u}\),
every root satisfies
\[
                x\ge-(12\delta^2+3/m)/h\ge-10^{-6}.             \tag{4}
\]

Put \(s=kh,\ q=\ell\epsilon s,\ L=10^{-4}/\epsilon,\ \nu=L/10\).
The [exact Gamma interpolation](MULTIVARIATE_MOVING_PRIVATE_CUBIC_MODEL.md)
gives on \(|\epsilon s|\le.001\)
\[
 \begin{split}
 f_m(s)&=A(s)e^{P_m(s)},\qquad
 P_m(s)=Hs-s^3/3-Ts^2/2+D(s),\\
 D(s)&=\sum_{l\ge4}c_l\ell^l\epsilon^{l-3}s^l,\qquad
 |c_l|\le\frac{1+Y(1.001)^{l-2}}{l(l-1)} .
 \end{split}
\]
The coefficients come from integrating \(g\). Use \(A\) and the
Euler remainder \(J_m\) of (5) in the subcritical comparison,
with the new \(q\). In particular
\[
 \begin{array}{l}
 |A-1|,\ |\dot A|\le4\epsilon |s|,\quad |A_s|\le4\epsilon,\quad |A|\le1.01,\\
 |D|,\ |\dot D|\le4\epsilon|s|^4,\quad |D'|\le12\epsilon|s|^3,\quad
                                    |D''|\le35\epsilon |s|^2.     \tag{5}
 \end{array}
\]
For \(J_m\) the bounds on \(|q|\le.1\) remain \(10/m\) for the
sum of its modulus and that of the dot at fixed \(q\), since
\(\sum1/b_i\le1.001\). Both vanish at zero, with \(q\)-derivatives
bounded by \(200/m\) on \(|q|\le.002\). Thus the logarithmic
\(q\)-derivative of \(A\) is bounded by 1.1 there. For \(D\) sum
the geometric majorant with ratio \(.002(1.001)\), allowing
weight \((l-3)/3\) for the dot.

Use the left correction and the real integral
\[
 B=h/2+ih\int_0^{\nu/h}
          \frac{f_m(ihv)-f_m(-ihv)}{e^{2\pi v}-1}\,dv,\qquad
 J=\int_0^L f_m(s)\,ds+B .
\]
Then
\[
 |B|\le2h,\quad |B_H|\le2h^2,\quad |\dot B|\le10h,\qquad
 \left|h\sum_{k=0}^m f_m(kh)-J\right|\le\epsilon^{60}              \tag{6}
\]
with the last estimate at integer orders only.

Here are details for the errors. On the wall \(s=\pm ihv\),
\(hR\le2\cdot10^{-18},\ hL^2\le2\cdot10^{-8}\).
Thus \(|f_m|\le1.01 e^{.01v}\) and
\(h|\partial_s f_m|\le.01e^{.01v}\).
The numerator, its \(H\)-derivative and its dot at fixed \(v\)
are bounded by \(.02,\ 2.02h,\ .04\), respectively, times
\(v e^{.01v}\). For the dot use (5) and \(\dot s=-2s/3\).
Integrate using \(\int_0^\infty v e^{.01v}/(e^{2\pi v}-1)\,dv<1/2\)
by splitting at 1. The moving upper endpoint costs less than \(h\).

Use the cotangent rectangle of (7) of the subcritical comparison
with right wall at the half mesh step \(L'\) nearest \(L\).
The real phase on this wall and on the segment from \(L'\) to
\(L\) is at most \(-.2L^3\), since
\(\Re s\in[.999,1.001]L,\ |\Im s|\le L/10,\ R/L^2\le10^{-10}\).
On the horizontal sides the real phase is below \(.4 L^3\),
and the residual kernel is at most \(4e^{-2\pi\nu/h}\).
On the right the kernel is bounded by 2. For the omitted tail
sum the log ratio estimate through index \(k-1\), using
\(\sum_{j<k}j^2\ge k^3/5\) for \(k\ge10\). For \(s=kh\ge.999L\)
this gives
\[
 \log |f_m(kh)|\le xs+3k/m+3\delta k^2/m-.04k^3/m^2
                         \le -.03k^3/m^2\le-.002 L^3,
\]
because \(k/m\ge.499\cdot10^{-4}\), \(hR\le2\cdot10^{-18}\)
and \(k^3/m^2=\ell^3s^3\). These errors are absorbed by (6).
Here and below even \(10^{10}\epsilon^{-50}\) times any of
\(e^{-.001L^3}, e^{-.1L^2}, e^{-.1L}, e^{-.01 L/\epsilon^2}\)
is less than \(\epsilon^{60}\), by the endpoint value and
monotonicity.

## The first two zeros

For \(-.02\le x\le8.1,\ 0\le y\le8.1\), put
\[
 F(T,H)=\int_0^\infty e^{Hs-Ts^2/2-s^3/3}\,ds,\qquad
                   F_0(H)=F(0,H),\quad W=J-F(T,H).
\]
Then
\[
                  |W|,\quad |W_H|,\quad |\dot W|<10^{-8}.         \tag{7}
\]
Indeed the exponential interpolating between the two integrands
on \([0,L]\) has modulus at most \(e^{8.2s-.32s^3}\) using (5).
For each difference or derivative the additional factor is at most
\(200 E_0\max(1,s^6)\). For the dot the common phase derivative
\(-Ts^2/6\) multiplies the integrand difference, and the remaining
terms come from \(\dot A,\dot D\) in (5). Up to 8 the exponential
is below \(10^7\). Beyond 8 use \(e^{-.18s^3}\), whose integral
weighted by \(s^6\) there is less than one by a log derivative
bound. Apply (6) and the negligible tails and moving endpoint.

To avoid multiplying \(T\) by a large real integral, translate
the cubic exactly as in the
[Airy decomposition](MULTIVARIATE_HALF_LINE_CUBIC_ZERO_SEPARATION.md#an-exact-airy-decomposition).
Write \(a=T/2,\ Z=H+a^2\), and regard the following function as
depending on \(m,Z\),
\[
 K=e^{aH+2a^3/3}J
     =F_0(Z)-\int_0^a e^{-v^3/3+Zv}\,dv+e^{aH+2a^3/3}W .
\]
On the outer rectangle below in \(Z\), (7) applies since
\(H=Z-a^2\). Thus
\[
    |K-F_0(Z)|,\quad |K_Z-F_0'(Z)|,\quad
                       |m\partial_m K|_{Z\ {\rm fixed}}<4\cdot10^{-5}.
\]
Indeed \(|Z|<12,\ |a|\le2.5\cdot10^{-5}\), the two exponential
factors have modulus below 1.01, \(m\partial_m a=a/3\), and
at fixed \(Z\) the field derivative in log order is \(-2a^2/3\).

The following are certified complex argument counts for \(F_0\).
The modulus on each boundary is above \(10^{-4}\).

| Rectangle in \((\Re Z,\Im Z)\) | Winding | Segments for modulus |
| --- | ---: | ---: |
| \([-.01,8.1]\times[0,8.1]\) | 2 | 675 |
| \([1.31,1.33]\times[3.92,3.94]\) | 1 | 37 |
| \([2.71,2.73]\times[6.25,6.27]\) | 1 | 43 |

For these counts the [checker](verify_multivariate_private_one_critical.py)
uses the Taylor coefficients, tail and polygon winding of the
[zero-temperature certificate](MULTIVARIATE_HALF_LINE_CUBIC_ZERO_TEMPERATURE.md),
with a changed outer rectangle. For the boundary lower bound it
subdivides until the starting lower modulus exceeds \(10^{-4}\)
plus \(l(1+|F_0|+|F_0'|)e^{18l}\), with \(l\) the segment length
and starting upper bounds in parentheses. This controls the
change by the first-order system for \(F_0''=ZF_0+1\) on \(|Z|\le18\).
At each small rectangle center \(Z_c\) it also certifies
\(|F_0(Z_c)|<.002,\ .37<|F_0'(Z_c)|<.5\). The same system over
length at most .02 bounds \(|F_0'(Z)-F_0'(Z_c)|<.05\) throughout
that rectangle.

By minimum modulus off the two small rectangles (there are no
further zeros inside the outer one), each actual root with \(Z\)
in the outer rectangle has \(Z\) in a small rectangle. Indeed
\(|K|\le2\epsilon^{60}\) by (6). If both roots are here on a
common ray they must be in the same
small rectangle, since
\[
            y_N=y_n(N/n)^{2/3},\qquad
       y_n/(2n)\le y_N-y_n\le y_n/n .                              \tag{8}
\]
Along the segment of translated fields we therefore have
\(|K_Z-F_0'(Z_c)|<.06\). Change log order first at fixed \(Z_n\),
then integrate in \(Z\). This would imply
\[
         .31|Z_N-Z_n|\le 4\cdot10^{-5}/n+4\epsilon_n^{60},
\]
contradicting (8) since \(y_n>3\).

## The two exterior contours

Assume \(R\ge8,\ x\ge-10^{-6},\ y\ge0\), with (3). Write
\(\omega=e^{2\pi i/3}\) and split
\[
 S=\int_{\omega L}^L f_m(s)\,ds,\qquad
 E=-\int_0^{\omega L} f_m(s)\,ds-B,\qquad J=S-E .
\]
All contours below lie in the analytic disk of (5). We prove
\[
 \begin{split}
 &|E-1/H|\le .08/R,\qquad |E_H/E|\le5/R,\qquad
                                      |\dot E/E|\le10^{-5},\\
 &1.4 R^{-1/4}\le |S e^{-\Psi}|\le 2.2 R^{-1/4},\\
 &|S_H/S-z|\le 1.4 R^{-1/4},\qquad
                         |\dot S/S|\le .0001 R^{3/2},              \tag{9}
 \end{split}
\]
where \(P_m'(z)=0,\ \Psi=P_m(z)\) and
\[
      |z-\sqrt H|\le10^{-4}\sqrt R,\qquad
      |\Psi-\tfrac23 H^{3/2}|\le10^{-4}R^{3/2}                    \tag{10}
\]
using the principal square root.

For the endpoint \(s=\omega t\), \(\Re(H\omega)\le-.4999R\).
The interpolation from \(Hs\) to \(P_m(s)\) has real part at most
\(-.49 Rt\), since the cubic absorbs the quartic error and
\(|T|t^2/2\le .001(Rt+t^3)\).
Compare with the infinite linear integral. The cost in the
integrand apart from \(e^{-.49Rt}\) is at most
\[
               4\epsilon t+t^3/3+3\cdot10^{-5} t^2+4\epsilon t^4 .
\]
The cubic costs \(2/(.49^4 R^4)\). Use (6) and
\(\int_0^\infty t^j e^{-pt}\,dt=j!/p^{j+1}\) for the other
terms. For the \(H\)-derivative integrate \(1.01t\) against
the same exponential and add \(2h^2\), giving \(4.3/R^2\).
For the dot integrate \(E_0(4t+5t^4)+10^{-5}t^2\), add \(10h\),
and allow an exponentially small moving endpoint. This proves
the first line of (9), using \(hR\le2\cdot10^{-18}\).

For (10) compare \(H-s^2\) with \(-Ts+D'(s)\) on the circle
of radius \(10^{-4}\sqrt R\) about \(\sqrt H\). Equations
(3) and (5) give strict domination by the former. Use Rouché,
then Taylor expansion of the unperturbed cubic at \(\sqrt H\).
To integrate through this saddle take
\[
        s=z+t e^{i\beta},\qquad 0\le t\le L,\qquad
                 \beta=149^\circ\ \text{or}\ 0 ,
\]
inward on the first ray, outward on the second. Join the initial
endpoint by the arc on radius \(L\) from \(120^\circ\) to
\(149^\circ\) and a translation by \(z\), and the final one by a
translation back. On the arc \(\cos(3\arg s)\ge\cos(447^\circ)>.05\).
The translations cost less than \(.001 L^3\) in real phase by
\(|z|/L\le.0001\), (3) and (5). Thus the connectors have real
phase below \(-.01 L^3\), also negligible after division by
\(e^\Psi\) by (10). For \(S_H,\dot S\) differentiate on the
original paths and deform the differentiated integrands, including
the moving endpoint terms separately. This avoids differentiating
a chosen contour.

Let \(w=t e^{i\beta}\). The exponent after removing \(\Psi\)
is \(-zw^2+V\), where
\[
 V=-w^3/3-Tw^2/2+D(z+w)-D(z)-wD'(z).
\]
Here \(\Re(z e^{2i\beta})\ge .46\sqrt R\) on the first ray and
at least \(.70\sqrt R\) on the second, by (10) and
\(0\le\arg\sqrt H\le\pi/4+10^{-4}\).
The \(D\) remainder is bounded by
\(35\epsilon(|z|^2+t^2)t^2\). Consequently
\[
       |V|\le .34t^3+10^{-4}\sqrt R\,t^2,\qquad
                  \Re V\le10^{-4}\sqrt R\,t^2 ,
\]
since \(35\epsilon t\le.0035\) and \(\cos(3\beta)>.05\).

The two infinite Gaussian rays integrate to
\(\sqrt\pi z^{-1/2}\). Indeed after multiplication of \(w\)
by \(\sqrt z\), the incoming ray lies in the decay sector
about the negative real axis and the outgoing ray in the one
about the positive real axis. With \(v=tR^{1/4}\) put
\[
      M_j=\int_0^\infty v^j(e^{-.45v^2}+e^{-.69v^2})\,dv .
\]
As \(|A-1|\le.001\) on the rays, the absolute error multiplied
by \(R^{1/4}\) is at most
\[
       .001 M_0+10^{-4} M_2+.34 R^{-3/4} M_3+E_0 .
\]
Here \(E_0\) covers both Gaussian tails and the connector terms.
This proves the two-sided bound in (9). The same calculation
for \(S_H-zS\) uses the weight \(t\), costing at most
\((1.01 M_1+E_0)R^{-1/2}\) after division by \(e^\Psi\).
For the dot the additional factor in the integrand is bounded by
\[
  4\epsilon |s|+1.01\big(|T||s|^2/6+4\epsilon |s|^4\big)
                   \le R^{3/2}\left(10^{-8}(2+v)^4+4\cdot10^{-6}(2+v)^2\right)
\]
using \(|s|\le\sqrt R(2+v)\) and (3). Integrating gives the
last inequality of (9).

## Exterior phase comparison

At a root with \(R\ge8\) we must have \(x<y\).
Indeed if \(x\ge y\) then \(\arg H\le\pi/4\) and (10) gives
\(\Re\Psi>0\). The lower bound for \(|S|\) exceeds
\(1.08/R+\epsilon^{60}\), contradicting (6) and (9).

Suppose now that two roots are on a common ray. Conjugate together
so the reciprocal arguments are positive. If \(y_n<8\), then
\(y_N<8.01\), and both \(x\)-coordinates are below 8.01 by the
preceding exclusion. Hence both translated fields lie in the
outer rectangle, the case already settled by (7)–(8). Otherwise put \(y_*=y_n\ge8\). The field segment has
\[
               y_*\le R\le1.5 y_*,\qquad x\ge-10^{-6}.
\]
By (9) we can take a continuous \(\mathcal L=\log(S/E)\)
on the product of the segment with the order interval. From
(9)–(10),
\[
 \Re\mathcal L_H\ge .15\sqrt{y_*},\qquad
 |\mathcal L_H|\le3\sqrt{y_*},\qquad
             |\dot{\mathcal L}|\le .001y_*^{3/2}.                 \tag{11}
\]
For the lower bound use
\(.70\sqrt R-1.4R^{-1/4}-5/R\ge.15\sqrt R\) for \(R\ge8\).

At the two roots \(\mathcal L\) is within \(\epsilon_n^{40}\)
of \(2\pi i\mathbb Z\), since (6) is an absolute error,
\(|E|\ge.92/R\) and (3) bounds \(R\).
Integrating first at fixed field and then at order \(N\),
the change in \(\mathcal L\) is
\[
            D_0+C(H_N-H_n),\qquad |D_0|\le.001 y_*^{3/2}/n ,
\]
where the segment average \(C\) satisfies the first two bounds of
(11). Taking real parts and using (8) gives
\(|x_N-x_n|\le21 y_*/n\). Hence the modulus of the change is at
most \(70 y_*^{3/2}/n\le70\cdot10^{-27}\) by (3). This forces
the same multiple of \(2\pi i\) at both roots. But
\[
       |C(H_N-H_n)|\ge .075 y_*^{3/2}/n
                           > |D_0|+2\epsilon_n^{40}
\]
by (8). This proves the theorem.

## Replay

Run `python3 verify_multivariate_private_one_critical.py`
with python-flint from this directory. The default precision is 256
bits and an optional integer argument adds bits. The program imports
the [zero-temperature routines](verify_half_line_cubic_zero_temperature.py)
and rebuilds their coefficient bounds at the selected precision.
It certifies the three windings, modulus bounds and center estimates,
and checks scalar margins in the contour and consecutive comparisons.
The estimates reducing the full family to these checks are analytic.
