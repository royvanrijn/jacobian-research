# Explicit separation below directed curvature one

Delete equal rows from two nonnegative integer exponent columns in
any finite dimension. Suppose their only private row is \((1,0)\).
Write \((a_i,b_i)\) for the remaining shared rows and set
\[
 d_i=b_i-a_i,\quad Y=\sum_i d_i^2/b_i,\quad
 \rho=1-Y,\quad \Delta=\sum_i d_i-1 .
\]
Use the moment in the coefficient ratio \(t\),
\[
 Q_m(t)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{t^k}{k!}.
\]

**Theorem.** For \(Y<1,\ n\ge14,\ N=n+1\), suppose
\[
                n\rho^4\ge5\cdot10^{25}\log n.                    \tag{1}
\]
Then the complex roots of \(Q_n,Q_N\) have disjoint arguments.
In particular SFC(2) holds on this window over every field of
characteristic zero, by a rational Bézout identity. No total-degree
condition is needed.

For example, shared rows \((1,2),(4,5)\) give \(Y=7/10\) and
(1) holds from \(n=10^{30}\). The constant is large. Together with
the [upper side](MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md), this
leaves an explicit shrinking band around one at large orders.
The proof gives no exclusion at \(Y=1\).

## The local comparison

[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
covers the special binary supports with columns \((a,0),(0,1)\)
or \((a,0),(a,1)\).
[Kriecherbauer et al., Theorem 4.2](https://arxiv.org/pdf/0709.1213)
estimates indexed zeros near the critical point of an exponential
section. We have shared factorial weights that can vary with the
order. The [quadratic corridor](MULTIVARIATE_EFFECTIVE_PRIVATE_QUADRATIC_CORRIDOR.md)
gives computable local thresholds for physical roots. Here we give
numerical thresholds and allow independent positive rescaling at
the two orders. We use a single logarithmic derivative to compare
both bounded and large scaled fields. The derivative of the Gaussian
model is a reciprocal with positive real part, even where comparing
two absolute errors in the moments would lose the order difference.

Write \(u=1/t\) and take a local logarithm near the positive ray,
\[
       \xi_m=\log\left(u m^{-\Delta}\prod_i b_i^{-d_i}\right).
\]
We prove the following local assertion for \(0<\rho\le1\).
There cannot be two roots on the same ray with
\[
  (n\rho^3)^{-1/2}\le10^{-10},\qquad n\rho^4\ge1,\qquad
          |\xi_m|\le .001\rho^2\quad(m=n,N).                       \tag{2}
\]
Indeed, (1) implies the two order conditions and forces \(n>10^9\).
By (1) and (3) of the
[moving cutoff](MULTIVARIATE_PRIVATE_ONE_MOVING_CUTOFF.md)
a common ray then forces
\[
             |\xi_m|<65\cdot10^8\sqrt{(\log n)/n}\le .001\rho^2.
\]
To see the centering, its real balance has \(Q=1\) and
\(\ell_0=1-\mu\) with \(\mu=\sum_i(d_i-a_i\log(b_i/a_i))\).
Its constant satisfies \(\log C_0+\sum_i d_i\log b_i=-1+\mu\),
so \(\xi_m=\ell_0-\log z_m\). This proves the theorem from (2).

## Exact weights and analytic interpolation

For real \(n\le m\le N\) put
\[
 \epsilon=(m\rho^3)^{-1/2},\qquad h=\sqrt{\rho/m}=\epsilon\rho^2,
 \quad \lambda=1/(mh)=\epsilon\rho,\qquad H=\xi/h=x+iy .
\]
We have \(10^{20}\le m\le\epsilon^{-8}\), since
\(\rho\ge\epsilon^2\). We work throughout on
\(\epsilon |H|\le.0011\), which allows interpolation between the
two scaled fields in (2). A dot denotes \(m\partial_m\) with the
profile and \(H\) fixed, and with the integration variable fixed
unless specified otherwise.

Put \(e_i=-d_i,\ r_i=e_i/b_i\). Then
\[
 |r_i|\le1/2,\qquad \sum_i1/b_i\le\sum_i|r_i|\le Y<1,
\]
because \(b_i\ge e_i^2+1\). Reversing the polynomial at integer
\(m\), divide by its leading term and multiply by \(h\) to obtain
\(h\sum_{k=0}^m f_m(kh)\), where
\[
 f_m(kh)=\frac{m!}{(m-k)!}\,u^k
              \prod_i\frac{(mb_i+ke_i)!}{(mb_i)!}.
\]
For \(q=k/m<1\) the log modulus of the consecutive summand ratio
is bounded above by
\[
 xh+\log(1-q)+\sum_i e_i\log(1+r_iq)+2/m
                    \le xh-\rho q+2/m .                           \tag{3}
\]
Indeed each shared row contributes at most \(2 e_i^2/(mb_i)\)
in log error by bounding the change of each unit factor from
\(m(b_i+e_iq)\) and using the lower bound \(mb_i/2\).
Also \((1-q)\sum_i e_i^2/(b_i+e_i q)\) decreases from \(Y\).
Thus the derivative of the log terms is at most \(-\rho/(1-q)\).

At a root we must have \(x\ge-2\epsilon\). Otherwise the positive
moduli decrease strictly, and multiplying the sum by
\(1-e^{i\arg u}\) gives a strict triangle inequality against its
constant term off the positive ray. On that ray all terms are
positive. At \(s=kh\), summing (3) gives
\[
       |f_m(s)|\le \exp\big((x+2\lambda+h/2)s-s^2/2\big).          \tag{4}
\]

Use (1)–(3) of the
[moving cubic model](MULTIVARIATE_MOVING_PRIVATE_CUBIC_MODEL.md)
with reversed columns, now with \(q=\lambda s\). Locally
\[
 \begin{split}
 f_m(s)&=A(s)e^{P(s)},\qquad P(s)=Hs-s^2/2+D(s),\\
 D(s)&=\sum_{l\ge3} c_l\epsilon^{l-2}\rho^{l-3}s^l,\qquad
                     |c_l|\le 2/(l(l-1)),\\
 A(s)&=(1-q)^{-1/2}
        \exp\left(\tfrac12\sum_i\log(1+r_iq)+J_m(q)\right).
 \end{split}                                                       \tag{5}
\]
Indeed the phase after removing \(Hs\) is \(m\) times the integral
from 0 to \(q\) of the logarithms in (3). The coefficient bound
uses \(\sum_i|e_i r_i^{l-1}|\le Y\). With \(\mathcal E(z)\) the
Stirling remainder of \(\log\Gamma(1+z)\),
\[
 J_m(q)=\mathcal E(m)-\mathcal E(m(1-q))
       +\sum_i[\mathcal E(mb_i(1+r_iq))-\mathcal E(mb_i)] .
\]
The [Euler summation bounds](MULTIVARIATE_SHARED_GAMMA_SPLIT.md)
preceding its two orientations give \(1/(6\Re z)\) for the
remainder and \(1/(4\Re z)\) for its logarithmic derivative
\(z\mathcal E'(z)\). Thus \(|J_m|+|m\partial_m J_m|\le10/m\)
at fixed \(|q|\le.1\), and both vanish at zero. Cauchy's estimate
on \(|q|\le.03\) bounds each \(q\)-derivative by \(150/m\).

On \(|\epsilon s|\le.03\) we use
\[
 \begin{array}{ll}
 |A|\le1.1,\quad |A-1|\le2\epsilon|s|,\quad
 |A_s|\le2\epsilon,\quad |\dot A|\le3\epsilon |s|,\\
 |D|\le.35\epsilon |s|^3,\quad |D'|\le1.1\epsilon|s|^2,\quad
 |D''|\le2.1\epsilon|s|,\quad |D'''|\le2.2\epsilon,\\
 |\dot D|\le.20\epsilon|s|^3,\quad
 |\dot D'|\le2\epsilon|s|^2,\quad |\dot D''|\le1.1\epsilon|s|.
 \end{array}                                                       \tag{6}
\]
For the amplitude differentiate its logarithm, using
\(\dot q=-q/2\). For the phase sum the geometric majorants in
(5), weighting the dotted series by \((l-2)/2\).
In particular \(\dot D=D-sD'/2\).

## A full saddle and a real endpoint

Set \(L=.01/\epsilon,\ \nu=L/4\). Define
\[
 \begin{split}
 B&=h/2+ih\int_0^{\nu/h}
          \frac{f_m(ihv)-f_m(-ihv)}{e^{2\pi v}-1}\,dv,\\
 E&=\int_0^L f_m(-s)\,ds-B .
 \end{split}
\]
The saddle \(z=H+D'(z)\) exists by contraction on
\(|z|\le1.01|H|\), including \(z=0\) at \(H=0\). Put
\[
 \Psi=P(z),\qquad S=\int_{-L}^L f_m(z+s)\,ds
                         =\sqrt{2\pi}\, e^\Psi R .
\]
Then at integer \(m\),
\[
             \left|h\sum_{k=0}^m f_m(kh)-(S-E)\right|
                         \le\epsilon^{30}.                        \tag{7}
\]
Here are details controlling this absolute error. In the cotangent
rectangle of (5) of the moving cubic model, use mesh \(h\) and
right side \(L'=(\lfloor L/h\rfloor+1/2)h\). This is inside the
mesh range since \(L/(mh)=.01\rho\). The left side takes a half
residue at zero. The constant parts of the cotangent give the
real integral from zero to \(L'\), and the left correction including
the other half residue gives \(B\). On the horizontal sides at
height \(\pm\nu\) the residual kernel has modulus at most
\(4e^{-2\pi\nu/h}\), with \(\nu/h\ge.0025/\epsilon^2\).
There \(|f_m|\le 2\exp(.0002/\epsilon^2)\) by (6).
On the right the residual kernel is bounded by 2 because the
abscissa is a half mesh step from a pole. The phase there and on
the connector from \(L'\) to \(L\) has real part at most
\(-.2L^2\). The same holds on the connectors from \(\pm L\) to
\(z\pm L\) used to shift the full integral. Indeed all these
segments satisfy
\[
 .88 L\le|\Re s|,\quad |\Im s|\le L/4,\quad |s|\le1.2L,\quad
                       |H|\le.11 L .
\]
Use \(\Re P\le|Hs|+((\Im s)^2-(\Re s)^2)/2+.35\epsilon|s|^3\).
The omitted positive mesh tail satisfies the same exponential
bound by (4). These errors together are bounded by
\(10^3\epsilon^{-8}e^{-.00002/\epsilon^2}<\epsilon^{30}\),
as is seen at \(\epsilon=10^{-10}\) and by monotonicity.

For the left correction we have
\[
              |B|\le2h,\qquad |B_H|\le2h,\qquad |\dot B|\le10h .  \tag{8}
\]
Indeed on the vertical segment at \(s=\pm ihv\),
\(h|H|\le.0011,\ h|s|\le.0025\). Thus (6) gives
\(|f_m|\le1.1 e^{.01v}\) and \(h|\partial_s f_m|\le.01 e^{.01v}\).
The numerator is at most \(.02v e^{.01v}\) by integrating across
zero. Its \(H\)-derivative is at most \(2.2hv e^{.01v}\).
For the order derivative at fixed \(v\), the phase derivative is
\(\dot D-s(H-s+D')/2\) of modulus at most \(.01 v\), and the
amplitude derivative is bounded by \(4\epsilon hv\). Thus the
differentiated numerator is at most \(.04v e^{.01v}\).
Use \(\int_0^\infty v e^{.01v}/(e^{2\pi v}-1)\,dv<1\)
by splitting at 1. The moving upper limit contributes less than
\(h\) since its dot derivative is \(\nu/h\).

Implicit differentiation and (6) give, with \(a=|H|\),
\[
 \begin{split}
 &|z-H|\le1.2\epsilon a^2,\quad |z_H|\le1.01,\quad
                           |\dot z|\le3\epsilon a^2,\\
 &|\Psi-H^2/2|\le.4\epsilon a^3,\quad \Psi_H=z,\quad
             |\dot\Psi|=|\dot D(z)|\le.22\epsilon a^3 .            \tag{9}
 \end{split}
\]
The first phase estimate follows by completing the square.
For \(G(H)=\int_0^\infty e^{-Hs-s^2/2}\,ds\) we claim
\[
 \begin{split}
 &|R-1|,\ |\dot R|\le 50\epsilon(1+a),\qquad |R_H|\le10\epsilon,\\
 &|E-G|,\ |E_H-G'|,\ |\dot E|\le50\epsilon\qquad (x\ge-.01).
 \end{split}                                                       \tag{10}
\]
To see this, write the normalized saddle integrand before division
by \(\sqrt{2\pi}\) as \(A(z+s)e^{-s^2/2+V}\), where
\(V=D(z+s)-D(z)-sD'(z)\). Taylor's integral formula gives
\[
 \begin{split}
 |V|&\le1.1\epsilon(|z|+|s|)s^2,\qquad |V_H|\le2\epsilon s^2,\\
 |\dot V|&\le2\epsilon(a+|s|)s^2 .
 \end{split}
\]
For the last bound use \(\dot D''+D'''\dot z\) under the integral.
The real exponential is bounded by \(e^{-.48s^2}\), also with
\(V\) replaced by \(tV,\ 0\le t\le1\).
The corresponding amplitude derivatives with respect to \(H\)
and log order are bounded by \(3\epsilon\) and
\(4\epsilon(a+|s|)\). For \(E\) the majorant on \([0,L]\) is
\(e^{.01s-.48s^2}\) apart from the amplitude, also after replacing
\(D(-s)\) by \(tD(-s)\). The difference from the Gaussian integrand
costs at most \(\epsilon(2s+.35s^3)\) times this majorant, the
\(H\)-derivative costs one additional factor \(s\), and the dot
derivative costs \(\epsilon(3s+.22s^3)\). In both calculations the
Gaussian tails and the differentiated endpoints at \(L\) or
\(-L\) together cost less than \(\epsilon^{30}\) by the same
exponential estimate as in (7). For explicit integral bounds use
\[
       \int_0^\infty s^j e^{.01s-.48s^2}\,ds
         \le 1.01\int_0^\infty s^j e^{-.47s^2}\,ds
         < (1.4,\ 1.2,\ 1.6,\ 2.4,\ 4.6)_j\quad(0\le j\le4).
\]
This gives (10) with (8).

## The Gaussian derivative and the root sector

For \(x\ge0\),
\[
 G'=HG-1,\qquad \Re(1/G)\ge x,\qquad
 |G|\ge .16/(1+a),\qquad |G'|\le3/(1+a).                           \tag{11}
\]
For \(x>0\), the normal characteristic function gives
\(G=\mathbb E[(H+iT)^{-1}]\) with \(T\) standard normal. Hence
\(\Re G=x\mathbb E[|H+iT|^{-2}]\ge x|G|^2\), with no zeros.
On the imaginary axis \(\Re G=\sqrt{\pi/2}e^{-y^2/2}\).
Integration by parts gives the identity for \(G'\), and
\(|G'|\le1\) by the integral. A further integration by parts in
the integral for \(G'\) gives
\[
 |HG-1|=|G'|\le\frac{1}{a}\int_0^\infty
                  |1-s^2| e^{-s^2/2}\,ds=2e^{-1/2}/a
\]
for \(a>0\). This proves the bounds outside radius 2. Inside
the right half disk, the diameter and semicircle both give
\(|G|\ge.16\), so use minimum modulus.

At a root in (2) conjugate if needed so \(y>0\). We show
\[
                    y\ge1,\qquad .02y\le x\le1.01y.              \tag{12}
\]
We already have \(x\ge-2\epsilon\). Thus \(|E|\le1.3\) by
(10) and the Gaussian integral (for negative \(x\) use
\(|G(H)-G(iy)|\le 3\epsilon\) by the derivative integral).
Since \(.94\le|R|\le1.06\), (7) gives \(\Re\Psi\le-.55\).
But (9) gives
\(\Re\Psi\ge .4995 x^2-.5005 y^2\), proving the bounds on
\(y\) and on \(x\) from above.

For \(1\le y\le4\) and \(x\le.1\), compare \(S-E\) with
\[
 F(H)=\sqrt{2\pi} e^{H^2/2}-G(H)=\int_0^\infty e^{Hs-s^2/2}\,ds .
\]
Here \(a\le4.1\), and (9)–(10) give error below \(10^{-5}\).
Since \(F'=HF+1\),
\[
  \Im F(iy)=e^{-y^2/2}\int_0^y e^{t^2/2}\,dt
                  \ge (1-e^{-y^2})/y >.158 .
\]
The bound uses \(y^2-t^2\le2y(y-t)\). Also
\(|F'(H)|\le1+.1\sqrt{2\pi}e^{.005}<1.3\) on this strip by the
integral. This contradicts (7).

For \(y\ge4,\ x\le y/2\), we have \(a\le1.2y\). From (9),
\(|S|\le3e^{-.37y^2}\). On the other hand (10)–(11) give
\[
           |E|\ge .16/(1+a)-53\epsilon\ge .09/(1+1.2y)
\]
including \(x<0\) by comparison with \(G(iy)\).
Even adding \(\epsilon^{30}\) to the upper bound for \(|S|\)
cannot reach this lower bound, by evaluating
\(3(1+1.2y)e^{-.37y^2}\) at 4 and using \(\epsilon y\le.0011\).
This proves (12).

## Comparing the two orders

Suppose (2) holds at roots on the same ray. Conjugate together so
both scaled imaginary parts are positive. Denote the fields by
\(H_n,H_N\), put \(y=\Im H_n\) and \(\delta H=H_N-H_n\).
The equal arguments imply
\[
      \Im H_N=y\sqrt{N/n},\qquad
      y/(3n)\le\Im\delta H\le y/(2n).                              \tag{13}
\]
On the straight segment of fields and for every \(m\in[n,N]\)
we have
\[
 y\ge1,\qquad .02y\le x\le1.02y,\qquad
 |H|\le1.5y,\qquad \epsilon |H|\le.0011 .
\]
Indeed \(\epsilon_n |H_N|\le.001\sqrt{N/n}\).
By (10)–(11), \(|R|\ge.94,\ |E|\ge .1/(1+a)\).
Use a continuous logarithm \(\mathcal L=\log(S/E)\) on this
rectangle of parameters. The derivative estimates are
\[
 \begin{split}
 \left|\mathcal L_H-1/G\right|
 &\le1.2\epsilon a^2+10^5\epsilon(1+a)\le .004y,\\
 \Re\mathcal L_H&\ge .015 y,\qquad |\mathcal L_H|\le20y,\\
 |\dot{\mathcal L}|&\le.22\epsilon a^3+10^4\epsilon(1+a)
                                                    \le.001 y^2 .
 \end{split}                                                       \tag{14}
\]
In fact \(\Psi_H=z\), and \(H-G'/G=1/G\).
To subtract \(E_H/E-G'/G\), use the two differences in
(10), \(|G'/G|\le3/.16\), and the lower bound on \(|E|\).
Now apply (9)–(11) with \(\epsilon\le10^{-10}\).

At each end of the comparison (7) gives distance at most
\(\epsilon_n^{25}\) from \(\mathcal L\) to \(2\pi i\mathbb Z\).
Integrate first in log order at fixed \(H_n\), then in the field
at order \(N\). The resulting difference of logarithms is
\[
       D_0+C\delta H,\qquad
       |D_0|\le .001y^2/n,\qquad \Re C\ge .015y,\quad |C|\le20y,
\]
where \(C\) is the segment average of \(\mathcal L_H\).
The real part and (13) give \(|\Re\delta H|\le1000y/n\), since
\(2\epsilon_n^{25}<.0001/n\). Hence the modulus of the difference
is at most \(21000y^2/n\le.021\), using
\(y^2/n\le10^{-6}\rho^3\). The two multiples of \(2\pi i\)
must coincide. But
\[
     |C\delta H|\ge .015y|\delta H|\ge .005 y^2/n
                     > |D_0|+2\epsilon_n^{25}.
\]
This contradiction proves (2) and the theorem.

## Scalar replay

Run `python3 verify_multivariate_private_one_subcritical.py`
with python-flint. An optional integer argument adds precision
in bits to the default 160. The [checker](verify_multivariate_private_one_subcritical.py)
bounds the constants in the interpolation, contour estimates,
Gaussian comparison and phase argument. The analytic identities,
uniform reductions and proof of disjoint arguments are above.
