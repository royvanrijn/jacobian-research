# Separation throughout the nonnegative cubic temperatures

Take two nonnegative integer exponent columns in any finite dimension.
Delete equal rows, suppose the only private row is \((1,0)\), and let
\((a_i,b_i)\) be the remaining shared rows. Put
\[
 d_i=b_i-a_i,\qquad Y=\sum_i d_i^2/b_i,\qquad
 Q_m(t)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{t^k}{k!}.
\]

**Theorem.** For \(Y\le1\) and \(n\ge10^{72}\) the roots of
\(Q_n,Q_{n+1}\) have disjoint arguments. In particular SFC(2)
holds on this window over every characteristic-zero field by
rational Bézout. The bound is uniform in the profile and in the
total-degree difference.

For example, the single shared row \((k^2+k+1,k^2+1)\) gives
\(Y=1-1/(k^2+1)\). The same starting order works for every
positive integer \(k\). The [fourth-power bound](MULTIVARIATE_PRIVATE_ONE_SUBCRITICAL.md)
can give much smaller starting orders away from one.
The theorem closes the intervening range up to the
[critical window](MULTIVARIATE_PRIVATE_ONE_CRITICAL.md) on the
side \(Y\le1\). The [absolute one-private bound](MULTIVARIATE_PRIVATE_ONE_ABSOLUTE.md)
covers the transition on the side \(Y>1\) from \(10^{480}\).
Smaller orders remain open in general.

## Comparing saddles at their own scale

[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
proves coprimality for two special binary supports with columns
\((a,0),(0,1)\) or \((a,0),(a,1)\).
[Gil, Segura and Temme, Section 5](https://ir.cwi.nl/pub/10698/10698D.pdf)
give an Airy connection formula and complex zero asymptotics
for the Scorer function at zero temperature. The
[angular speed proof](MULTIVARIATE_HALF_LINE_CUBIC_ANGULAR_SPEED.md)
treats the full family of limiting half-line integrals. We need
estimates for two actual moments even when the temperature grows
with order.

We measure the field and the saddle displacement in units determined
by the real part of the square root in the saddle formula.
In these coordinates the Gaussian on the displaced contour has
real quadratic coefficient one, and the imaginary field is twice
the imaginary saddle coordinate. This gives a bounded calculation
for the first possible root that also covers the Gaussian limit.
For the remaining roots a centered integration by parts relates the
first two moments on the displaced contour. This relation keeps the
temperature derivative under control even near the Gaussian limit.

## Reduction to a perturbed cubic integral

Suppose there is a common ray. Write \(N=n+1,\ \rho=1-Y\).
By the fourth-power bound we may assume
\(n\rho^4<5\cdot10^{25}\log n\), so \(0\le\rho<10^{-11}\).
Use (1) and (3) of the
[moving cutoff](MULTIVARIATE_PRIVATE_ONE_MOVING_CUTOFF.md)
as in the subcritical comparison. With
\(\Delta=\sum_i d_i-1,\ u=1/t,\ e_i=-d_i\), the local fields obey
\[
 \xi_m=\log\left(u m^{-\Delta}\prod_i b_i^{-d_i}\right),\qquad
 |\xi_m|\le65\cdot10^8\sqrt{(\log n)/n}\quad(m=n,N).
\]
Choose the two reciprocal arguments positive by conjugating together.
Set
\[
 \ell=\left(\tfrac12(1+\sum_i e_i^3/b_i^2)\right)^{-1/3},
 \qquad \epsilon=m^{-1/3},\quad h=\epsilon^2/\ell,\quad
 a=\ell^2\rho/(2\epsilon),\qquad H=\xi/h+10\epsilon=x+iy.
\]
Thus \(2a\) is the cubic temperature and \(1/2<\ell<2\).
A dot denotes \(m\partial_m\) at fixed profile and **shifted** \(H\).
In particular \(\dot a=a/3\). All intermediate orders are real.
On the entire segment between the two fields and for \(n\le m\le N\),
\[
 \epsilon\le10^{-24},\qquad \epsilon a\le2\cdot10^{-11},\qquad
 \epsilon\sqrt{|H|}\le10^{-11},\qquad x\ge0.                       \tag{1}
\]
For the last inequality, the function \(g\) in the critical
comparison satisfies \(g(0)=0,\ (1-q)g'(q)\le Y-1\le0\).
The positive moduli of the consecutive summands would decrease
strictly if \(\Re(\xi/h)<-3/(mh)=-3\ell\epsilon\).
Multiplication by \(1-e^{i\arg u}\) then excludes a root.
The real shift puts both endpoints in the right quadrant without
changing the imaginary parts. For the third inequality use the
cutoff bound and \(\epsilon_n/\epsilon_N<2\).

Here are the precise interpolation estimates used below. Write
\(L=10^{-4}/\epsilon\) and on \(|s|\le1.1L\) put
\[
 f(s)=A(s)\exp\{Hs-a s^2-s^3/3+D(s)\},\qquad
 J=\int_0^L f(s)\,ds+B_0 .
\]
Then
\[
 \begin{split}
 |A-1|,\ |\dot A|&\le20\epsilon|s|,\quad
             |A_s|\le20\epsilon,\quad |A|\le1.01,\\
 |D|,\ |\dot D|&\le4\epsilon |s|^4,\quad
 |D'|\le12\epsilon |s|^3,\quad |D''|\le35\epsilon |s|^2,\\
 |B_0|&\le2h,\quad |(B_0)_H|\le2h^2,\quad |\dot B_0|\le10h,\qquad
                |J|\le\epsilon^{60}\ \text{at either root}.       \tag{2}
 \end{split}
\]

For clarity, these are the Gamma interpolation and cotangent
rectangle of (5)–(6) of the critical comparison, with the following
changes of bounds. At mesh point \(s=kh\) the exact summand is
\[
 \frac{m!}{(m-k)!}u^k\prod_i\frac{(mb_i+ke_i)!}{(mb_i)!}.
\]
Absorb \(e^{-10\epsilon s}\) into the amplitude there and throughout
the analytic disk. Its derivative and the cited bounds give the
first line. The series for \(D\) is unchanged. For the wall at
\(s=\pm ihv,\ 0\le hv\le L/10\), use
\(h|H|\le2\cdot10^{-22},\ hL^2\le2\cdot10^{-8},\
2a/L\le4\cdot10^{-7}\).
They give the same bounds \(.02,.04,2.02h\), times \(v e^{.01v}\),
for the paired numerator, its dot at fixed \(v\), and its field
derivative in the correction
\[
 B_0=h/2+ih\int_0^{L/(10h)}
                   \frac{f(ihv)-f(-ihv)}{e^{2\pi v}-1}\,dv .
\]
In particular the new quadratic term contributes at most
\(2ahL\) to \(h|\partial_s\log(f/A)|\) and at most
\(ahL\,v\) to the dot of the phase on the wall.
On the horizontal and right edges used there the modulus of that
term is at most \(10^{-6}L^3\), preserving the phase bounds
\(.4L^3,-.2L^3\). In the omitted tail \(g(q)\le-.2q^2\) by
the derivative estimate there with nonpositive initial numerator.
The same exponential errors apply. This proves (2) also for the
larger temperatures in (1).

## Coordinates and the region to exclude

Set \(B=\Re\sqrt{a^2+H}\), with the principal square root, and define
\[
 b=B^{-3/2},\quad p=a/B,\quad
 U=(B-a)\sqrt B,\quad V=\frac{y}{2\sqrt B},\quad
 Z=H/\sqrt B=X+2iV,\quad w_0=U+iV,\quad W=|w_0|.
\]
For \(x,y\ge0\), \(B\ge a\), and
\[
 X=2U-b(U^2+V^2),\quad p=1-bU,\quad
 0\le bU,bV\le1,\quad \epsilon B\le10^{-10}.                      \tag{3}
\]
Indeed \(B^2=a^2+x+y^2/(4B^2)\). At \(B=0\) use \(U=V=0\)
by continuity. The expressions involving division by \(B\)
will only be needed for \(B>0\).

With \(w=\sqrt B s\) the model phase and its saddle value are
\[
 \begin{split}
 P(w)&=Zw-pw^2-bw^3/3,\qquad P'(w_0)=0,\qquad p+bw_0=1+ibV,\\
 P(w_0)&=U^2(1-bU/3)-(1+bU)V^2+i(2UV-2bV^3/3).
 \end{split}                                                       \tag{4}
\]
The following bounds will hold at both proposed roots,
\[
   U>1.25,\quad V>1.43,\quad X>.85,\qquad V/2<U<2V.               \tag{5}
\]
We prove this first for the exterior \(V\ge1.43\) or
\(U\ge4,\ U\ge2V\). Then a contour count excludes the interior
\(V\le1.43,\ U\le4\).

## The two exterior integrals

Let \(\omega=e^{3\pi i/4}\). In the original \(s\) variable write
\[
        S=\int_{\omega L}^L f(s)\,ds,\qquad
        E=-\int_0^{\omega L} f(s)\,ds-B_0,\qquad J=S-E .
\]
In this section it suffices to have \(V\ge1.42\) or
\(U\ge4,\ U\ge2V\). Hence \(B\ge1\). Put \(d=(X+2V)/\sqrt2\);
then \(d\ge2\) since in the latter region
\(X\ge U-V^2/U\ge3U/4\). Write
\[
 \kappa=\epsilon/B^2,\qquad M=\sqrt B L,\qquad
 D_*(w)=D(w/\sqrt B),\qquad A_*(w)=A(w/\sqrt B).
\]
In (2) use \(\kappa\) in place of \(\epsilon\) for the phase errors,
and \(\epsilon/\sqrt B\) for the amplitude errors. In particular
\(\kappa M=10^{-4} b,\ \kappa W^2\le2\epsilon B\),
and \(W/M\le2\cdot10^{-6}\).

For the endpoint define \(E_j\) by inserting \(w^j\) in the signed
integral for \(E\), omitting the wall correction. The estimates are
\[
 \begin{split}
 |Z\sqrt B E-1|&\le \eta+10^{-6},\qquad
                       \eta=2(p+b/d)|Z|/d^3,\\
 |\sqrt B E_j|&\le1.01 j!/d^{j+1}\quad(j=1,2),\\
 |Z|\sqrt B\,|3\dot E+p E_2|&\le10^{-6}.                         \tag{6}
 \end{split}
\]
Indeed \(w=\omega t\) gives real linear part \(-dt\), purely
imaginary quadratic term and cubic loss \(bt^3/(3\sqrt2)\)
absorbing \(4\kappa t^4\). Compare with the infinite linear
integral by integrating the additional terms
\(20\epsilon t/\sqrt B+pt^2+bt^3/3+4\kappa t^4\) against
\(e^{-dt}\). For the dot remove the phase derivative
\(-pw^2/3\) first, leaving cost at most
\(60\epsilon t/\sqrt B+13\kappa t^4\) for three times the dot.
Use \(|Z|/d\le\sqrt2\) and \(h|H|\le2\cdot10^{-22}\) for the
remaining errors and (2) for the wall. The upper endpoint is
exponentially small.

For the saddle let \(z\) be the stationary point of \(P+D_*\)
near \(w_0\), and put \(\Psi=P(z)+D_*(z)\). Then
\[
 |z-w_0|\le10\kappa W^3,\qquad
 |\Psi-P(w_0)|\le6\kappa W^4,\qquad C=\sqrt B e^{-\Psi} S,
\]
\[
 \left|C-\sqrt{\pi/(1+ibV)}\right|
 \le k_0=.01+.171 b\left(1.021+(.46+.86 bV)^{-2}\right),
                 \qquad 1.2<|C|<2.1 .                            \tag{7}
\]
The stationary point follows by comparing
\(-2(1+ibV)(w-w_0)-b(w-w_0)^2\) with \(D_*'\) on the indicated
circle and using Rouché. Substitution gives the phase bound.

Deform onto \(w=z+\tau,\ \tau=t e^{i\beta},\ 0\le t\le M\),
inward at \(\beta=149^\circ\) and outward at 0. Join the starting
point by the arc from \(135^\circ\) to \(149^\circ\) and a translation
by \(z\), then translate back at the other end. As in the
[critical contour](MULTIVARIATE_PRIVATE_ONE_CRITICAL.md#the-two-exterior-contours),
the connectors have real phase below \(-.01 L^3\). Indeed
\(\cos(3\beta)>.05\) on the arc, \(|z|/M<.0001\), and the quadratic
term costs less than \(10^{-6} L^3\) there. Also
\(|\Psi|\le10W^2\le20B^3<.0001L^3\).
For derivatives deform the differentiated integrands and include
the original moving endpoints separately. In what follows absolute
errors from connectors, differentiated endpoints and omitted
exponential tails are below \(10^{-12}\) even after the indicated
normalizations. The bounds in (2) give at most polynomial factors
\(10^{10}\epsilon^{-50}\) multiplying \(e^{-.001L^3}\),
\(e^{-.1L^2}\) or \(e^{-.1L}\), as in the critical comparison.

On these rays the phase after removing \(\Psi\) is
\[
 -(1+ibV)\tau^2-b\tau^3/3+R(\tau),\qquad
 |R|\le10^{-6}t^2+.004bt^3,\quad
 |R'|\le10^{-6}t+.008bt^2.                                      \tag{8}
\]
Indeed \(R=-b(z-w_0)\tau^2+D_*(z+\tau)-D_*(z)-\tau D_*'(z)\).
Use \(|D_*''(z+\tau)|\le70\kappa(|z|^2+t^2)\).
The cubic absorbs the last term in the bound for \(|R|\) in
the real part. Since \(\cos(298^\circ)>.46,\ -\sin(298^\circ)>.86\),
we may use the two Gaussian majorants with coefficients
\(\alpha=.46+.86 bV\) and .99. Write
\[
 M_j=\tfrac12\Gamma((j+1)/2)
           \left(\alpha^{-(j+1)/2}+.99^{-(j+1)/2}\right).
\]
The two infinite Gaussian rays integrate to
\(\sqrt{\pi/(1+ibV)}\) by rotation into the negative and
positive real Gaussian directions. Since \(|A_*-1|\le.003\),
the error is at most
\(.003M_0+10^{-6}M_2+.34 b M_3+10^{-12}\), which gives (7).
For the modulus use \(b\le1/4\) if \(U\ge4\), and otherwise
\(b\le1/1.42,\ b/\alpha^2\le1/(4\cdot.46\cdot.86\cdot1.42)\).
In the latter temperature-independent range \(V\ge1.42\) this
gives the stronger bound \(|C|>1.27\).

The endpoint and saddle estimates apply also to the pure model
\[
                 F(a,H)=\int_0^\infty e^{Hs-a s^2-s^3/3}\,ds
\]
with all perturbations and the wall term removed. Take infinite
rays directly, justified by the cubic decay on the connecting
angles. Here \(a\ge0\) is arbitrary and the model estimates need
no order parameter.

## Exterior location and the bounded comparison

For \(V\ge1.42\), we have
\(U\ge bV^2/2\), so
\(p+b/d\le1+1/(2d^2V^2)\). Thus \(\eta<.76\).
For \(U\ge4,\ U\ge2V\) use \(p+b/d\le1\) to get the same
bound. At an actual root,
\[
                 |Z|\sqrt B\,|S-E|\le |H|\epsilon^{60}
                                                   <10^{-10}.    \tag{9}
\]
We give the exclusions with a margin of at least .0009 on this
normalized scale, for the pure model as well.

* For \(U\ge4,\ U\ge2V\), (4) gives
  \(\Re P(w_0)\ge U^2/6\). Thus (7) dominates (6).
* For \(V\ge3,\ U\le V/2\), we have
  \(\Re P(w_0)\le-3V^2/4\). For \(V\ge3,\ X\le.85\), use
  \[
  \Re P(w_0)=XU-U^2+2bU^3/3-V^2\le3X^2/4-V^2,\qquad
        U\le X+bV^2\le X+V .
  \]
  In both cases \(|Z|\le3V\), and the normalized saddle has
  modulus below \(6.3V e^{-.74V^2}<.04\), whereas the normalized
  endpoint has modulus above .23.

This leaves a bounded test on
\[
       0\le U\le6,\quad 1.43\le V\le3,\quad 0\le b\le.7,          \tag{10}
\]
restricted by (3) and \(X\ge0\). We exclude the entire face
\(V=1.43\), and throughout (10) the union of
\[
        U\le1.25,\quad X\le.85,\quad U\le V/2,\quad U\ge2V .
\]
These tests exhaust the exterior failure of (5), since \(bV\le1\).
Here \(|\Psi-P(w_0)|<10^{-12}\) and \(2.86\le |Z|<14\).
With \(P_0=P(w_0)\), \(m_0=|Z|e^{\Re P_0}\), the
[interval checker](verify_multivariate_private_one_nonnegative.py)
proves one of the following alternatives on each retained box,
\[
 \begin{split}
 &1.2m_0>1+\eta+.001,\qquad\text{or}\qquad
                         2.1m_0<1-\eta-.001,\\
 &\text{or}\quad
 \left|1-Ze^{P_0}\sqrt{\pi/(1+ibV)}\right|
                 >\eta+.001+(k_0+.002)m_0.                       \tag{11}
 \end{split}
\]
In the first two alternatives the bounds \(1.2,2.1\) still hold
after multiplying the modulus in (7) by \(e^{\Re(\Psi-P_0)}\),
by the strict margins in its proof. For \(\Re P_0>0\) or
\(\Re P_0<-5\) these tests follow already from the bounds on
\(|Z|\) and \(\eta\). The others are direct complex balls and real
intervals. Each alternative gives normalized modulus of \(S-E\)
above .0009 by (6)–(7), contradicting (9).

The initial boxes are the face and the solid in (10). A box is
skipped only if a constraint fails throughout or, for the solid,
all strict inequalities under test hold throughout. Each bisection
uses the largest width in \(U,V,4b\) and an exact rational midpoint.
At 128 bits there were 450 certified and 94 skipped leaves on the
face, 3774 certified and 1460 skipped leaves on the solid. Thus
the calculation covers real parameters, including every boundary.

## The interior by continuity in temperature

For fixed \(a\ge0\) consider the closed region
\[
             x,y\ge0,\quad 0\le U\le4,\qquad 0\le V\le1.43 .
\]
Its boundary varies continuously with \(a\). Indeed \(U=(B-a)\sqrt B\)
determines \(B\ge a\) increasingly, and
\[
  0\le V\le\min(1.43,\sqrt{B(B^2-a^2)}),\qquad
       x=B^2-a^2-V^2/B,\quad y=2V\sqrt B .
\]
At \(B=0\) take the vertex \(H=0\). This parametrizes a closed
disk with a simple boundary, by the inverse formulas (3).

We claim
\[
            \sqrt{\max(1,B)}\,|F(a,H)|>10^{-7}                    \tag{12}
\]
throughout this region. On \(U=4\) or \(V=1.43\) the exterior
bounds give the stronger \(10^{-5}\), since \(B>1,\ |Z|<14\).
For the other two sides put \(B_1=\max(1,B)\) and use
\(w=\sqrt{B_1}s,\ p_1=a/B_1,\ b_1=B_1^{-3/2}\).
Here \(p_1,b_1\le1,\ p_1+b_1\ge1/4\) by (3) and \(U\le4\)
or by \(b_1=1\). On the real axis the integral from zero to one
alone gives \(e^{-4/3}\) as a lower bound. On \(x=0\) write
\(D_1(w)=e^{-p_1 w^2-b_1 w^3/3}\) and \(r=y/\sqrt{B_1}\le2.86\).
For \(0\le r\le.01\) the cost of the oscillation is bounded by
\[
      r\int_0^\infty w D_1(w)\,dw\le r(1/2+6)
\]
using \(D_1(w)\le e^{-w^2/12}\) for \(w\ge1\). Otherwise the
imaginary part of the scaled integral is
\[
     \frac1r\int_0^\infty(1-\cos(rw))(-D_1'(w))\,dw>10^{-6}.
\]
Restrict to \([1/2,1]\), use \(1-\cos(rw)\ge (rw)^2/5\)
and \(-D_1'\ge e^{-4/3}/16\).

At \(a=0\), \(x\le4^{4/3}<6.4\) and \(y\le2.86\cdot4^{1/3}<4.6\).
The [Scorer winding certificate](MULTIVARIATE_HALF_LINE_CUBIC_ZERO_TEMPERATURE.md#bounded-winding-certificate)
leaves just the possible zero in \([1.31,1.33]\times[3.92,3.94]\).
But there \(V=y/(2\sqrt{\Re\sqrt H})>1.43\).
Thus the interior winding is zero and stays zero by continuity
on each finite temperature interval, since the boundary is
zero-free. Minimum modulus now proves (12), using
\(a\le B\le a+4\) and hence variation of \(B_1\) by at most
a factor of five for fixed \(a\).

Finally the actual normalized integral differs from this model by
\[
             \sqrt{B_1}\,|J-F(a,H)|<10^{-9}
\]
on the interior under (1). For \(B\ge1\) the real model phase
is bounded above by
\(U^2(1-bU/3)-(w-U)^2-b(w-U)^3/3\), replacing \(X\) by
\(2U-bU^2\). For \(B<1\) use \(w-w^3/3\) with center 1.
In either case, denoting the center by \(u_0\), even with
\(tD,\ 0\le t\le1\), the real part is at most
\(16.1-(w-u_0)^2/2\). For \(w\le8\) use \(4\epsilon w^4\)
for the error and for \(w\ge8\) absorb \(.0004 b_1 w^3\) in
the negative centered cubic. Thus the difference in integrands
costs at most \(\epsilon(20w+4w^4)\) times this Gaussian majorant.
Integrate with \(w\le4+|w-u_0|\) and add the negligible model tail
and the wall in (2). This proves the asserted comparison.
Equation (12) then contradicts (2) at a root. We have proved (5).

## Derivatives on a common segment

We next work in the slightly enlarged region
\[
  U\ge1.24,\qquad V\ge1.42,\quad X\ge.84,\qquad
                      .49 V\le U\le2.01 V .                       \tag{13}
\]
For a local logarithm \(\Xi=\log(S/E)\), the bounds we need are
\[
 \left|\sqrt B\,\Xi_H-w_0\right|\le.90+.0001 W,\qquad
          |-3\dot\Xi-p w_0^2|\le2.1+.0001 W^2 .                   \tag{14}
\]
All derivatives are in the original \(H,m\) variables before
scaling the integration variable.

First, \(|Z|/d^2\le.438,\ d>2.60\) by evaluation at
\((X,2V)=(.84,2.84)\). Indeed
\(\sqrt{x^2+y^2}/(x+y)^2\) decreases in each positive argument.
Since \(p+b/d\le1\), (6) gives
\[
 |\sqrt B E_H/E|<.67,\qquad |E_2/E|<.52,\qquad
                       |3\dot E/E+p E_2/E|<.00001.
\]
Use the wall bound in (2) for the first estimate.

For the saddle use brackets for integration in \(w\) divided
by \(\sqrt B S\) with weight \(A_* e^{P+D_*}\).
Write \(\tau=w-z,\ \nu_j=\langle\tau^j\rangle\).
The integrals of the absolute weights on the two rays, divided by
\(|\sqrt B S|\), with additional factor \(t^j\), are at most
\(1.01 M_j/1.27\). In particular \(|\nu_2|<1.49\).
By integrating the derivative of the integrand in (8) we obtain
\[
       2(1+ibV)\nu_1=-b\nu_2+r,\qquad
                       |r|\le.012 b+ .00001 .                     \tag{15}
\]
Indeed the error costs at most
\[
 \frac{1.01(10^{-6}M_1+.008bM_2)+20\epsilon M_0/\sqrt B}{1.27}
                      +10^{-12}
\]
including boundary terms. Also
\[
 bM_2\le.444\left(\frac{1.016}{1.42}
                   +\frac{2}{\sqrt{27\cdot.46}\cdot.86\cdot1.42}\right)
              <.525,
\]
by maximizing \(b/(.46+.86 bV)^{3/2}\). Consequently
\(|\nu_1|<.22\), giving the first estimate in (14) since
\(\sqrt B S_H/S=z+\nu_1\).

The order derivative brings in the second moment. Use (15)
**before** estimating its two centered terms,
\[
  2 w_0\nu_1+\nu_2
           =\frac{p\nu_2+w_0 r}{1+ibV},
\]
whose modulus is at most \(1.51+.00001W\) since \(bW\le\sqrt2\).
Replacing \(w_0\) by \(z\) in the expansion of the second moment
costs less than \(10^{-7}W^2\). Thus
\[
 \left|\langle w^2\rangle-w_0^2\right|
                              \le 1.52+.00002W^2 .
\]
In \(-3\dot S/S\) the quadratic phase gives
\(p\langle w^2\rangle\). The remaining cost is below
\(.00001 W^2\), by integrating
\[
   60\epsilon |w|/\sqrt B+13\kappa |w|^4
\]
on the two rays against the Gaussian majorants divided by 1.27.
Use \(|w|\le W(2+t),\ \kappa W^2\le2\cdot10^{-10},\ W>1\).
Combining with the endpoint gives the second part of (14).
A useful consequence is
\[
       \Re\Xi_H\ge .1 V/\sqrt B,\quad |\Xi_H|\le4V/\sqrt B,
                  \qquad |\dot\Xi|\le4V^2 .                     \tag{16}
\]
Here \(W\le2.25 V\) and \(U\ge\max(1.24,.49V)\).

## The phase and the change in angle

Use subscripts \(n,N\) at the two roots and set
\(\delta H=H_N-H_n\). Since the reciprocal arguments coincide,
\[
       y_N=y_n(N/n)^{2/3},\qquad 0<\Im\delta H\le y_n/n,\qquad
    \left|3n\,\Im\delta H-2y_n\right|\le y_n/n.                    \tag{17}
\]
Compare first at fixed \(H_n\) as \(m\) increases, then along
the straight field segment at \(N\). We verify (13) on this path.

At fixed \(H\), increasing \(a\) gives
\(0\le\dot B/B\le1/3\), by \(B^2=a^2+x+y^2/(4B^2)\).
Using
\[
             U=\frac{\sqrt B(x+y^2/(4B^2))}{B+a}
\]
bounds \(|\dot U/U|\le2\), and \(|\dot V/V|,|\dot X/X|\le1\).
Thus the order leg ends with the strict bounds (5) relaxed by
factors at most \(e^{3/n}\). At fixed \(a\), \(U\) increases with
both \(x,y\), \(X\) increases with \(x\) and decreases with \(y\),
and \(V\) decreases with \(x\) and increases with \(y\). These
follow by differentiating \(B^2=(|a^2+H|+a^2+x)/2\).
At fixed \(x\) the logarithmic derivatives of \(U,V,X\) with
respect to \(y\) have moduli at most 4 by the same formulas.
Hence first varying the endpoint heights over \([y_n,y_N]\)
and then comparing at fixed height proves (13), including the
ratio bounds since \(U/V\) increases with \(x\).

Along the path \(x/y=X/(2V)\le2.01\), so
\((a^2+y)/2\le B^2\le a^2+2.51y\).
In particular \(1/3\le B/B_n\le3\), and
\(V/\sqrt B=y/(2B)\). By (6)–(7) a continuous logarithm exists
on the path, and at its ends (9) gives distance at most
\(\epsilon_n^{40}\) to \(2\pi i\mathbb Z\).
The total change is
\[
 D_0+C_1\delta H,\qquad
 |D_0|\le5V_n^2/n,\qquad
 \Re C_1\ge.03 V_n/\sqrt{B_n},\quad
                    |C_1|\le13V_n/\sqrt{B_n},
\]
by (16), with \(C_1\) the average of \(\Xi_H\) along the field
segment. Taking real parts and using (17) gives
\[
       |\delta H|\le1500\sqrt{B_n} V_n/n .
\]
Thus the change has modulus at most \(20000V_n^2/n\), with
\(V_n^2/n=(b_n V_n)^2(\epsilon_n B_n)^3\le10^{-30}\).
It follows that the two multiples of \(2\pi i\) coincide.

We now use the complex derivative estimates to exclude this
same label. The coordinates barely change on the path. Explicitly
\[
 |\log(B/B_n)|\le 2000/n,\qquad
 |\log(V/V_n)|,\ |\log(U/U_n)|\le10^5/n,\qquad
                              |p-p_n|\le10^4/n.
\]
For the first bound differentiate \(B^2\) along the field
segment, where \(B^2\ge y_n/2\) and its field gradient has
norm at most one. For \(U\) differentiate the displayed positive
quotient. The numerator factor \(x+y^2/(4B^2)\ge U\sqrt B\)
is at least \(.49 y_n/2\), so its relative variation due to \(x\)
costs at most \(4000/n\), and the other terms are bounded using
\(y,B,a\). The bound on \(p\) also holds when \(a=0\).

Put \(w=w_{0,n}\) and \(W_n=|w|\). Set
\(P_1=\sqrt{B_n} C_1,\ Q_1=-3nD_0\).
The preceding estimates, \(1-1/n\le n\log(N/n)\le1\)
and (14) imply
\[
 |P_1-w|\le .92+.001W_n,\qquad
 |Q_1-p_n w^2|\le2.2+.001W_n^2 .
\]
Since \(W_n\ge1.88,\ W_n\le2.25 V_n\), this gives
\[
 \left|\frac{Q_1}{P_1}-p_n w\right|
 \le\frac{2.2+.92W_n+.002W_n^2}{.999W_n-.92}<2.95 V_n.             \tag{18}
\]
For the last inequality the constant and linear terms divided by
the denominator decrease with \(W_n\), and the quadratic part is
at most \(.004 W_n\). Use \(V_n\ge1.42\).
Thus the imaginary part of \(Q_1/P_1\) is at most \(3.95 V_n\).
But the common phase label gives
\[
   \left|3n\delta H/\sqrt{B_n}-Q_1/P_1\right|
                 \le 6n\epsilon_n^{40}/|P_1|,
\]
and (17) gives imaginary part at least
\((4-2/n)V_n\) for the first term. This is impossible,
proving the theorem.

## Replay

Run `python3 verify_multivariate_private_one_nonnegative.py`
with python-flint. An optional integer adds bits to the default
128. It checks the closed parameter cover (10)–(11) and scalar
margins in the analytic estimates. The initial winding is the
separate [zero-temperature replay](verify_half_line_cubic_zero_temperature.py).
Neither checker enumerates exponent profiles or orders.
