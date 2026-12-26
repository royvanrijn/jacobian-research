# An explicit absolute order bound for one private unit

Take two nonnegative integer exponent columns in any finite dimension.
Delete equal rows and orient the only private row as \((1,0)\).
For the remaining shared rows \((a_i,b_i)\) put
\[
 d_i=b_i-a_i,\qquad Y=\sum_i d_i^2/b_i,\qquad
 Q_m(t)=m!\sum_{k=0}^m \prod_i(ma_i+kd_i)!\,\frac{t^k}{k!}.
\]

**Theorem.** The complex roots of \(Q_n,Q_{n+1}\) have disjoint
arguments for every \(n\ge10^{72}\). This starting order is
independent of dimension, exponents and total degrees. Thus the
two consecutive moment equations have no common nonzero ratio
on these windows, even after independent positive rescalings.
Rational Bézout gives SFC(2) on the indicated windows over every
characteristic-zero field. The constants are deliberately large.

For example, shared rows \((1,2),(1,2),(k-1,k)\) with \(k\ge2\)
give \(Y=1+1/k\). The bound applies even when \(k\) varies
arbitrarily with \(n\). The problem at smaller orders is still
open in general. See the [residual implication](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
for the separate fully shared problem and the other private degrees.

## What must be compared

[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
proves coprimality in two special bivariate cases with columns
\((a,0),(0,1)\) or \((a,0),(a,1)\).
The [absolute angular theorem](MULTIVARIATE_EFFECTIVE_ABSOLUTE_EVENTUAL_ANGLES.md)
gives an algorithm for a cutoff even with arbitrary support of two
monomials. Here we give a numerical order bound in the one-private-unit
case. The [nonnegative-temperature theorem](MULTIVARIATE_PRIVATE_ONE_NONNEGATIVE.md)
already handles \(Y\le1\) from \(10^{72}\). Above one the
[directed curvature theorem](MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md)
loses uniformity at one. We treat the intervening negative temperatures.

The small-field proof uses the Wronskian of a half-line cubic
transform and an Airy solution. A positive-real-part inequality
away from the zeros gives a quantitative sign even for approximate
zeros. We combine this sign with an interval boundary problem to
compare two fields at nearly the same height. A Taylor reduction
using the model moment recurrence keeps the error small relative to
the transform and its derivative. The key is to retain the orders
of vanishing of the amplitude and phase errors. An energy identity
also controls the Fourier integral uniformly down to the real axis.

For large fields or temperatures two contributions compete. We
compare them at constant unscaled complex field first, then correct
the radius. The full saddle phase, including all higher terms, is
exactly proportional to order on the first part of this path. This
is important for the roots nearest the real axis.

## Localization and interpolation

Assume \(n\ge10^{72}\) and put \(N=n+1,\ \delta=Y-1>0\).
The directed curvature theorem allows us to assume
\[
                       \delta<n^{-.19}.                          \tag{1}
\]
Indeed \(n^{.24}>10^{13}(1+\log(5/2)+.19\log n)\) throughout the
stated range, so any profile violating (1) is covered.

Suppose two roots are on a common ray. Use
\(\Delta=\sum_i d_i-1,\ e_i=-d_i\) and
\[
 \ell=\left(\tfrac12(1+\sum_i e_i^3/b_i^2)\right)^{-1/3},
 \qquad
 \xi_m=\log\left(t^{-1} m^{-\Delta}\prod_i b_i^{-d_i}\right).
\]
By the [moving cutoff](MULTIVARIATE_PRIVATE_ONE_MOVING_CUTOFF.md)
in the form (2) of the [critical comparison](MULTIVARIATE_PRIVATE_ONE_CRITICAL.md),
\[
 \tfrac12<\ell<2,\qquad
   |\xi_m|\le65\cdot10^8\sqrt{(\log n)/n}+10^5\delta^2
                         \qquad(m=n,N).                        \tag{2}
\]
Here the centering estimate of that proof only uses the cutoff
and the smallness of \(\delta\). Conjugate together to give the
reciprocal arguments positive sign. For real \(n\le m\le N\) write
\[
 \epsilon=m^{-1/3},\quad h=\epsilon^2/\ell,\quad
 c=\ell^2\delta/(2\epsilon),\quad H=\xi/h=x+iy .
\]
Thus the cubic temperature is \(-2c\). At the roots
\[
 \epsilon c\le2n^{-.19},\qquad \epsilon\sqrt{|H|}\le500 n^{-.19},
 \qquad y_N=(N/n)^{2/3}y_n>0 .                                   \tag{3}
\]
The second bound uses
\(65\cdot10^8\sqrt{(\log n)/n}\le25000 n^{-.38}\),
by evaluation at \(10^{72}\) and monotonicity.

A dot denotes \(m\partial_m\) at fixed \(H\) and profile. Put
\(L=10^{-4}/\epsilon\) and use the exact Gamma interpolation of
the critical comparison, without shifting \(H\),
\[
 \Phi(s)=Hs+cs^2-s^3/3+D(s),\qquad
 J=\int_0^L A(s)e^{\Phi(s)}\,ds+B_0 .
\]
Here \(A,D\) are the amplitude and series of (5) there, so
at \(s=kh\) in the interpolation range the integrand is exactly
\[
  \frac{m!}{(m-k)!}t^{-k}\prod_i\frac{(mb_i+ke_i)!}{(mb_i)!}
\]
at integer orders. With \(f=Ae^\Phi\) the left wall correction is
\[
 B_0=\tfrac h2+ih\int_0^{L/(10h)}
            \frac{f(ihv)-f(-ihv)}{e^{2\pi v}-1}\,dv .
\]
The estimates needed on \(|s|\le1.1L\) are
\[
 \begin{split}
 |A-1|,\ |\dot A|&\le20\epsilon|s|,\quad |A'|\le20\epsilon,\quad |A|\le1.01,\\
 |D|,\ |\dot D|&\le4\epsilon|s|^4,\quad
 |D'|\le12\epsilon|s|^3,\quad |D''|\le35\epsilon|s|^2,\\
 |B_0|&\le2h,\quad |(B_0)_H|\le2h^2,\quad |\dot B_0|\le10h,\qquad
             |J|\le\epsilon^{60}\quad\text{at either root}.       \tag{4}
 \end{split}
\]
In fact (5)–(6) of the critical comparison apply, with the
temperature allowance enlarged as in (2) of the nonnegative-temperature
proof. For clarity, the Gamma series for \(A,D\) depends on the
row bounds \(Y\le1.001,\ -.51\le e_i/b_i\le1.001\), unchanged
here. The wall estimates only need \(h|H|\le2\cdot10^{-18}\),
\(hL^2\le2\cdot10^{-8},\ 2c/L\le4\cdot10^{-7}\), all valid also
with 600 in place of 500 in (3). These make the contribution of
the quadratic term to the real phase on the right and horizontal
sides of the cotangent rectangle less than \(10^{-6}L^3\)
in modulus. For the omitted real tail the same log ratio estimate
\(g(q)\le3\delta q-.2q^2\) applies, and \(q\ge.499\cdot10^{-4}\)
there, so the loss \(.002L^3\) still holds. This proves (4)
by the cited rectangle formula. The series for \(D\) has terms
proportional to \(\epsilon^{j-3}s^j,\ j\ge4\), with coefficients
fixed in the adjacent pair. Consequently
\[
 \mathcal D=\partial_{\log m}\big|_{H}+\tfrac23 H\partial_H,
 \qquad \mathcal D\Phi=\Phi-\tfrac13s\Phi_s .                      \tag{5}
\]
Here \(\mathcal D\) follows constant \(\xi\), with \(s\) held
fixed in (5).

Put \(Z=H+c^2\). At either root
\[
  \Re Z>-10^{-17}\quad(c\le26),\qquad
  \Re Z>.16c^2\quad(c\ge25).                                    \tag{6}
\]
For the first bound, if \(x+c^2\le-10^{-17}\) then on
\([0,L]\) we have
\[
 \partial_s\log |f(s)|\le x+c^2-(s-c)^2+12\epsilon s^3+21\epsilon<0 .
\]
Use \(s\le3c\le78\) or
\((s-c)^2\ge4s^2/9\) for the other case. Beyond the last
mesh point in this interval the log ratio bound from the
critical comparison is \(xh+3\delta q-.2q^2+3/m<0\), since
\(q\ge.499\cdot10^{-4}\). Strictly decreasing coefficient
moduli exclude a zero by multiplication by \(1-e^{i\arg(t^{-1})}\)
and strictness of the triangle inequality. The positive ray is
excluded directly.

For the other bound, if \(x\le-.84c^2\), then
\(\Re\Phi(s)\le-.08c^2s\) on the real interval by maximizing
\(cs-(1/3-.0004)s^2\). Integration by parts against
\(e^{Hs}\) gives \(|HJ+1|<.1\), using \(A(0)=1\) and integrating
\(20\epsilon+1.01(2cs+1.01s^2)\) against this decaying exponential.
The wall and upper endpoint are negligible by (3)–(4).
This contradicts (4).

## Exterior contours

Use
\[
 B=\Re\sqrt Z,\quad M=B^3,\quad b=M^{-1/2},\quad
 r=c/B,\quad v=y/(2B^2),\quad z=H/B^2=X+2iv.
\]
We have \(X=1-r^2-v^2\). Treat any root with \(B\ge10\).
Then
\[
 0\le r\le2.5,\quad 0\le v\le1.01,\quad |z|\le20,
 \quad \lambda=\epsilon B\le 600 n^{-.19}\le n^{-.15},
 \quad M\ge1000,\quad b<.032 .                                  \tag{7}
\]
Indeed \(B^2=(|Z|+\Re Z)/2\ge\Re Z\) and
\(v^2=1-\Re Z/B^2\), so use (6), separating at \(c=25\).
The bound on \(\lambda\) follows from (3) and
\(B\le c+\sqrt{|H|}\). In particular
\(\lambda\le2\cdot10^{-11},\ \lambda\log n\le10^{-8},\
M/n\le2\lambda^3\). The contour estimates below use only (7)
and the interpolation bounds. Both the amplitude and the
higher phase terms are independent of the field.

With \(s=B q\), put \(P(q)=zq+rq^2-q^3/3,\ d(q)=D(Bq)/M\).
Then \(\Phi=M(P+d)\), and
\[
 \begin{split}
 q_0&=1+r+iv,\qquad P'(q_0)=0,\qquad
 \Re P(q_0)=(1+r)^2(2-r)/3-(2+r)v^2,\\
 \Im P(q_0)&=v(2(1+r)-2v^2/3),\\
 |d|&\le4\lambda|q|^4,\quad |d'|\le12\lambda |q|^3,\quad
                               |d''|\le35\lambda |q|^2 .
 \end{split}                                                       \tag{8}
\]
The perturbed saddle \(q_*\) and phase \(\Psi=\Phi(Bq_*)\) satisfy
\[
     |q_*-q_0|\le 2000\lambda,\qquad
                  |\Psi/M-P(q_0)|\le 6000\lambda .                \tag{9}
\]
Compare \(-2(1+iv)(q-q_0)-(q-q_0)^2\) with \(d'\) on this circle
and use Rouché, then substitute using \(|q_*|<6\).
The saddle is simple. It varies analytically locally with the
field, \(\Psi_H=Bq_*\), and on the path (5) it scales exactly as
\[
                         \mathcal D\Psi=\Psi.                    \tag{10}
\]

Set \(\omega=e^{2\pi i/3}\) and decompose
\[
 S=\int_{\omega L}^L A e^\Phi\,ds,\qquad
 E=-\int_0^{\omega L} A e^\Phi\,ds-B_0,\qquad J=S-E .
\]
All paths may be deformed within the disk of (4). In the
derivative estimates we differentiate on the original paths,
including the moving endpoints, then deform. Thus we do not
take derivatives of the choices of paths.

### Saddle integral

For \(u=(q-q_*)/b\) integrate inward on the ray of angle
\(149^\circ\), then outward at angle zero, both of length
\(L\sqrt B=10^{-4}/(\lambda b)\) in \(u\). Connect by translation
and by the arc on radius \(L\) in \(s\) from \(120^\circ\)
to \(149^\circ\). The real phase on the connectors is below
\(-.01L^3\). Indeed the minimum of the cosine of the triple
angle on the arc is greater than .05, the translation divided
by \(L\) is at most \(6\cdot10^4\lambda\), and (4), (7) bound
the other terms. Also \(|\Psi|\le400 M<.001L^3\).
The connector errors below, including derivatives, are less than
\(10^{-12}\), even allowing \(10^{10}\epsilon^{-50}\)
times \(e^{-.001L^3}\) for lengths, normalizations and powers.

On the two rays, with \(t=|u|\),
\[
 \Phi-\Psi=-(1+iv)u^2-bu^3/3+D_*,
 \qquad |D_*|\le10^{-6}t^2+.004bt^3 .
\]
This follows by (8)–(9) and the second order Taylor remainder for
\(d\), using \((6+bt)^2\le72+2b^2t^2\) and
\(\lambda b t\le10^{-4}\). In particular the real part is
bounded above by \(-.46 t^2\) and \(-.99 t^2\), respectively.
The same is true after deleting the cubic and error terms.

Write \(C_j=\sqrt B e^{-\Psi}\int_{\omega L}^L u^j A e^\Phi ds\)
for \(0\le j\le2\). The Gaussian integrals obtained by deleting
the perturbations and extending the rays to infinity rotate to
the real line. They give
\[
 G_0=\sqrt{\pi/(1+iv)},\quad G_1=0,\quad G_2=G_0/(2(1+iv)),
 \qquad 1.4<|C_0|<2 .
\]
Indeed with
\(I_j=\Gamma((j+1)/2)(.46^{-(j+1)/2}+.99^{-(j+1)/2})/2\),
linear interpolation in the exponent bounds the errors by
\[
 20\lambda(6I_j+I_{j+1})+10^{-6}I_{j+2}+.34 b I_{j+3}
       +10^{-11},
\]
including the Gaussian tails. These bounds are below
\(.032,.059,.125\) for \(j=0,1,2\), respectively.

Thus
\[
 \left|\frac{S_H}{BS}-q_0\right|\le 2000\lambda+.043 b,\qquad
             |\mathcal D\log S-\Psi+1/6|<.18 .                  \tag{11}
\]
For the second inequality use (5) and integrate the term
\(-s\Phi_s/3\) by parts. The boundary cancels the endpoint
velocities \(\dot L=L/3\) and \(\omega\dot L\).
Besides \(\Psi+1/3\) we get the normalized integral of
\(\Phi-\Psi\) against \(A e^\Phi\), and of
\(\dot A+s A'/3\) against \(e^\Phi\). The former differs from
\(-(1+iv)C_2/C_0\) by at most
\(1.01(10^{-6} I_2+.34 b I_3)/1.4+10^{-11}\),
and the latter is bounded by
\(27\lambda(6I_0+I_1)/1.4+10^{-11}\). This gives (11).

### Endpoint integral

If \(X\ge-v\) take the straight ray of angle \(120^\circ\).
Otherwise put \(\gamma=-X>v\), so \(r\ge.99\) and
\(\gamma\le1.03r^2\) by (7) and \(r^2=1+\gamma-v^2\).
Use the ray of angle \(60^\circ\) up to \(|q|=r\), the circular
arc to \(120^\circ\), then that ray out to the endpoint.
On the initial ray
\[
 \Re(zq)\le-.48|zq|,\qquad \Re(rq^2-q^3/3+d)\le0 .
\]
The quadratic contributes \(-r|q|^2/2\), absorbing the positive
cubic up to radius \(r\) on the shorter ray. On the arc
\(\Re(P+d)\le-.15r^3\). To see this put \(w=\cos\theta\).
After dropping the nonpositive sine term and dividing by \(r^3\)
the polynomial part is bounded by
\[
      2w^2-1+w-4w^3/3+1.03\max(0,-w).
\]
Its maximum on \([-.5,.5]\) is at most \(-1/6\) by convexity
on each half. On the last ray beyond the arc
\(\Re(P+d)\le-.3|q|^3\) by \(\gamma\le1.03r^2\).

If \(|z|\le1\), then \(v\le.5,\ r\le\sqrt2\), so
\(\Re P(q_0)\ge1/6+.75r-r^3/3\ge1/6\).
The straight ray retains damping \(-.33 M|q|^3\) and the shorter
initial ray retains \(-.15Mr|q|^2\). Thus \(|E|\le10\)
including the arc, last ray and wall, whereas
\(|S|>e^{.16M}/\sqrt B\). This excludes a root.

For \(|z|\ge1\) the estimates are
\[
 |HE-1|<.05,\qquad |\mathcal D\log E+2/3|<.06,\qquad
          |E_H/(BE)|\le5/(M|z|).                                \tag{12}
\]
Put \(t=M|zq|\). Compare with the infinite ray integral of
\(-e^{Hs}\), equal to \(1/H\). The error after multiplication
by \(H\) on the initial ray is bounded by the integral against
\(e^{-.48t}\) of
\[
 20\lambda\frac{t}{M|z|}
       +\frac{2.5t^2}{M|z|^2}+\frac{.34t^3}{M^2|z|^3}.
\]
Indeed \(|e^u-1|\le |u|\) for \(\Re u\le0\) and
\(4\lambda|q|\le.0004\). For the field derivative, the extra
factor after dividing by \(B\) is \(q\), so integrate
\(1.01 t/(M|z|)\).

For the order derivative, subtract the derivative in \(s\) of
\(2s A e^\Phi/3\) inside the integral for
\((\mathcal D+2/3)E\), allowing for the sign of \(E\).
Apart from boundary and wall terms the resulting amplitude,
up to sign, is
\[
 \dot A-\tfrac23s A'+A\big(-Mrq^2+Mq^3/3+\dot D-\tfrac23sD'\big).
\]
Thus for \(H(\mathcal D+2/3)E\) use the majorant
\[
   34\lambda\frac{t}{M|z|}
       +1.01\left(\frac{2.5t^2}{M|z|^2}+
                      \frac{.34t^3}{M^2|z|^3}\right)
\]
against the same exponential. This dilation removes the linear
term before estimation.

In each bound the arc and last ray when present, and the discarded
linear tail starting at \(t\ge.99M\) or at \(t=|H|L\), cost less
than \(10^{-12}\), even with one additional \(M|z|\). For the arc
and last ray one may use \(10^8 M^4 e^{-.1M}\) by (7) and the
displayed damping. Indeed the arc has length at most 3 in \(q\),
the integrands after removing the exponential cost at most
\(1000M(1+|q|^4)\) there and on the ray, and on the ray
\(.3|q|^3\ge.1+.1|q|\). At the moving endpoint use the stronger
cubic decay in \(L\). The wall errors follow from
\(|H|h\le40\lambda^2\) and (4), using \(2h^2\) directly for
the field derivative. Integrating the three majorants with
\(M\ge1000\) and using \(|HE|\ge.95\) now gives (12).

### Consecutive phases

For any continuous determination \(\Xi=\log(S/E)\), (11)–(12) give
\[
 |\Xi_H/B-q_0|\le2000\lambda+.043 b+5/M,\qquad
                 |\mathcal D\Xi-\Psi-1/2|\le.25 .                \tag{13}
\]
At either root in this region
\[
 \operatorname{dist}(\Xi,2\pi i\mathbb Z)\le\epsilon^{40},
 \qquad -\log(100 M)\le\Re\Psi<0,\qquad |\Re P(q_0)|<.02 .       \tag{14}
\]
Indeed \(J=S-E\) obeys (4), \(|H|\le20B^2\), and the ratio
of the moduli is \(e^{\Re\Psi}|C_0|\sqrt M |z|/|HE|\).
Apply (9) for the last bound. Moreover
\[
                        B^2\le c^2+y\le9B^2 .                    \tag{15}
\]
For the lower inequality, \(r^2+2v<1\) would give \(r<1\)
and \(v<.5\), contradicting (14) by the same lower bound
\(1/6\) for the real part of \(P(q_0)\) used above. The upper one is (7).

Suppose now both roots satisfy \(B\ge10\). First follow (5)
from \(H_n\) to \(H'=(N/n)^{2/3}H_n\), then move horizontally
at order \(N\) to \(H_N\). On the first part \(r,v,z,\lambda\)
are constant. On the horizontal part (7) continues to hold
since \(B\) increases with \(x\), so \(r,v\) decrease, and
\(|H|\) is bounded by its endpoint maximum. To apply (13)
throughout, first use \(\partial_x\Re\Psi=B\Re q_*>.99B\).
Then \(\Re\Psi<0\) on the segment by (10), (14), so (9)
excludes \(|z|\le1\) throughout. Also
\(B_{\max}/B_{\min}\le3\) on the segment by (15) at the ends.

Let \(d_x=x_N-\Re H'\) and \(C\) be the segment average of
\(\Xi_H\). By (10), (13) the total change of the logarithm is
\[
 \Xi_N-\Xi_n=\Psi_n/n+(1/2+\eta)\log(N/n)+C d_x,
                 \qquad |\eta|\le.25 .                          \tag{16}
\]
Here \(\Re C\ge.99 B_{\min}\), \(|C|\le7 B_{\max}\).
By (14) the real part gives
\[
       |d_x|\le3\log(100 M_n)/(n B_{\min}).
\]
Hence the modulus of (16) is below \(1000 M_n/n<1\).
The two multiples in (14) must therefore coincide.

Since \(0\le\partial_x B^2\le1\), the bound on \(d_x\) gives
\(.99<B/B_n<1.01\), so \(v\le1.1v_n,\ b\le1.1 b_n\).
In particular
\[
 \left|\frac{\Im C}{\Re C}\right|\le2v_n+3000\lambda_n+.06 b_n+6/M_n .
\]
Eliminate \(d_x\) from the imaginary part of (16) by the real
part, using (14) with the same multiple. Then
\[
 |\Im\Psi_n|\le.26+
           (2v_n+3000\lambda_n+.06 b_n+6/M_n)\,2\log(100 M_n).          \tag{17}
\]

In fact \(\Im\Psi_n\ge\max(1,v_n M_n)\). For \(v_n\ge.1\)
this follows from (8)–(9). For \(v_n<.1\), (14) forces
\(1.9<r_n<2.1\), hence \(X_n<-2.6\). Integrate
\(\partial_y\Im\Psi=B\Re q_*\) from zero at fixed \(x_n,c_n\).
The saddle at height zero is real by uniqueness in (9).
Here \(B\ge\sqrt{x_n+c_n^2}\ge.99 B_n\), \(r<2.2\)
and \(v\le.11\), so (9) applies throughout and gives the
bound \(v_n M_n\). If \(\Im\Psi_n\le1\), then
\(\Re S>0\) by the estimate on \(C_0\), while \(E\) has real
part below \(-.5/|H_n|\) by (12), contradicting (4).
This proves the claim. It contradicts (17), whose right hand
side is below \(.46+.047v_n M_n\) since
\(\lambda_n\log n\le10^{-8},\ 1000\le M_n\le n\).

## A bounded comparison without a catalogue of cubic zeros

At least one root has \(B<10\), so \(c<25\) by (6) and
\(y\le201\) since \(y^2=4B^2(B^2-\Re Z)\).
Consequently both roots have \(c\le25.1,\ y\le202\).
By (15) any exterior member has \(B^2\le25.1^2+202\).
Since \(-10^{-17}<\Re Z\le B^2\), we have room at both ends
inside the box
\[
              0\le c\le26,\qquad |H|,\ |Z|\le1200 .
\]
The interpolation estimates in (4) hold throughout it by the
same wall bounds. Define
\[
 F=F(c,H)=\int_0^\infty e^{Hs+cs^2-s^3/3}\,ds,\qquad
             F_c=F''=HF+2c F'+1 ,
\]
where the prime is the field derivative. This is the cubic
model in the linked proofs at temperature \(-2c\).

### Relative error at bounded fields

Write \(\mathcal E=|F|+|F'|/100+10^{-4}\). At constant
complex \(Z\), \(3(\partial_{\log m}J)_Z=3\dot J-2c^2 J_H\).
Uniformly in the box we have
\[
 \begin{split}
 |J-F|&\le5\cdot10^{-16}\mathcal E,\qquad
 |J_H-F'|\le5\cdot10^{-14}\mathcal E,\\
 |3(\partial_{\log m}J)_Z-c(HF+1)|&\le2.1\cdot10^{-10}\mathcal E .
 \end{split}                                                     \tag{18}
\]
To see this put \(U=A e^D-1\).
The three multipliers against the cubic exponential are
\[
 U,\qquad sU,\qquad
 (cs^2-2c^2s)U+3(\dot A+A\dot D)e^D.
\]
Use \(3(\partial_{\log m}F)_Z=c(F_c-2cF')=c(HF+1)\)
for the third one. On \(|s|\le10^5\) we have \(|D|\le.0004\).
Each of \(U\) and \((\dot A+A\dot D)e^D\) has the form
\(s V_1+s^4 V_4\), with analytic coefficients bounded there
by \(21\epsilon,4.1\epsilon\) respectively. Use (4) with
\(U=(A-1)e^D+(e^D-1)\). Keeping the first and fourth powers
separate avoids an exponential loss in the estimate of the
integrated errors.

For \(m_j=\partial_H^j F\) integration by parts gives
\[
 m_{j+2}=H m_j+2c m_{j+1}+j m_{j-1}+\mathbf1_{j=0}
\]
with the third term absent for \(j=0\). Induction gives
\(|m_j|\le100^j\mathcal E\) for \(0\le j\le300000\).
For \(j=0\) in the recurrence use the separate \(10^{-4}\)
term in \(\mathcal E\). At subsequent steps the sum of the
normalized coefficients is at most \(.12+.52+.30\).

Truncate the multipliers at total degree 300000. By the
Cauchy coefficient estimate the integrated polynomial for
\(U\) costs at most
\[
   \epsilon(21\cdot100+4.1\cdot100^4)\mathcal E/(1-.001).
\]
For the second multiplier allow a factor 100 and for the
third \(26\cdot100^2+2\cdot26^2\cdot100+3\).
These estimates give (18) since \(\epsilon\le10^{-24}\).

Here are details on the negligible terms in this reduction.
Each multiplier has modulus at most \(10^{12}\) on the same
disk. On \([0,150]\) the Taylor error is at most
\(2\cdot10^{12}(.0015)^{300000}\), while the real exponent
is below \(8\cdot10^5\). Beyond 150 both real exponents
are below \(-.09s^3\) on their respective intervals.
The Taylor polynomials cost at most
\(10^{12}(1+s/10^5)^{300000}\le10^{12}e^{3s}\).
For the original derivatives the amplitude factors cost at
most \(10^4(1+s)^5\) by (4). These tails and the moving
right endpoint cost less than \(10^{-100}\), and the wall
terms cost less than \(10^{-42}\).

At either root
\[
                             y\ge.01 .                           \tag{19}
\]
Indeed otherwise the real integrand of \(J\) is positive up
to 120 and contributes at least \(10^{-4}\) already up to
\(1/1200\). Here \(A>0\) and \(D\) is real on the real path.
Beyond 120 the real exponent is below \(-.02s^3\) by (4),
so (4) contradicts this lower bound.

### A quantitative Wronskian

Use \(Z=H+c^2\), \(y=\Im Z>0\). Let \(v_Z\) solve
\(v_Z''+(Z+i t)v_Z=0\) on the positive half-line, bounded
at infinity with \(v_Z(0)=1\). The Fourier construction in
[the Riccati positivity proof, (4)](MULTIVARIATE_HALF_LINE_CUBIC_RICCATI_POSITIVITY.md)
gives \(|v_Z|\le1\) and strict positivity of the real part below.
For context [Comtet and Tourigny, Section 6.2](https://arxiv.org/abs/1601.01822)
use a decaying Airy solution for the white-noise Riccati law.
We need the upper-half-plane version including the Cauchy
translation in the linked proof.

Keep the boundary term involving \(F\) in the Wronskian of
\(v_Z(t)\) with \(e^{-c(H+i t)}F(c,H+i t)\). This yields
\[
 W=F'-(c+v_Z'(0)/i)F,\qquad
            i W=\int_0^\infty e^{-i c t}v_Z(t)\,dt,\quad
            \Re(i W)>0 .                                         \tag{20}
\]
Indeed the derivative of the Wronskian is
\(-e^{-c(H+i t)}v_Z(t)\) and its limit at infinity is zero.
By the Airy formula there, \(iW\) is holomorphic throughout the
upper half-plane for fixed \(c\).

With \(K=36\), for \(|Z|\le K^2,\ 0\le c\le26\) we claim
\[
 |v_Z'(0)|\le3K,\qquad
            -\Im W\ge y/(10K^3),\qquad |W|\le40 .            \tag{21}
\]
The first bound follows by integrating the equation twice to
\(1/K\). To normalize the positive-real-part map, take
\(Z_0=(-1+i)K^2,\ \rho=\sqrt{-Z_0}\) with \(\Re\rho>K\).
For \(v=v_{Z_0}\), \((|v|^2)''\ge2 K^2|v|^2\) gives
\(|v(t)|\le e^{-Kt/\sqrt2}\) by comparison. The difference
\(v-e^{-\rho t}\) solves the Dirichlet problem for
\(-\partial_t^2+\rho^2\) with forcing \(i t v\).
The Green kernel
\((e^{-\rho|t-s|}-e^{-\rho(t+s)})/(2\rho)\)
has integral in absolute value at most
\(1/(|\rho|\Re\rho)\) in \(t\), by adding the two absolute
values. Hence the difference has \(L^1\) norm at most
\(2/K^4\). Comparing with \(1/(\rho+i c)\) gives
\(\Re(i W_0)>.6/K\). Indeed
\(1<\Re(\rho/K)<1.1,\ -.46<\Im(\rho/K)<-.45\)
and \(|\Im((\rho+i c)/K)|<.46\).

Now \(d=|(Z-Z_0)/(Z-\overline Z_0)|\) satisfies
\(1-d\ge y/(3K^2)\), since \((1+\sqrt2)^2<6\).
The disk Schwarz lemma after half-plane transformations gives
\[
 \left|\frac{iW-iW_0}{iW+\overline{iW_0}}\right|\le d .
\]
Thus \(\Re(iW)\ge(1-d)\Re(iW_0)/(1+d)\), giving the sign
margin in (21).

For the upper bound we use the exact flux identity
\[
  \int_a^\infty(y+t)|v_Z(t)|^2\,dt
            =\Im(\overline{v_Z(a)}v_Z'(a)).
\]
Differentiate the right hand side and use decay at infinity.
In particular \(\int_0^\infty t|v_Z|^2\,dt\le3K\).
Hence on \([0,K^2]\) the \(L^1\) norm is at most
\(1+\sqrt{3K\log(K^2)}\) by splitting at one.
For any \(A_0\ge K^2\), choose \(a\in[A_0/2,A_0]\)
with \(|v_Z(a)|\le2\sqrt{3K}/A_0\) by the same weighted
square integral. The equation and \(|v_Z|\le1\) on the
interval of length \(1/\sqrt{A_0}\) from \(a\) give
\(|v_Z'(a)|\le4\sqrt{A_0}\) by twice integrating.
Thus the flux identity and Cauchy–Schwarz give
\[
 \int_{A_0}^{2A_0}|v_Z(t)|\,dt
          \le (8\sqrt{3K}\log(2)/\sqrt{A_0})^{1/2}.
\]
Summing for \(A_0=2^j K^2,\ j\ge0\), gives total \(L^1\)
norm including the first interval below 40. By (20) this
proves (21).

### Two approximate zeros

At both roots and on the comparison paths below
\[
 |F'|\le134|F|+40,\qquad -\Im W\ge .01/(10K^3)>2.1\cdot10^{-8}.
\]
Thus (4) and (18) imply at the roots
\[
                          |F|\le3\cdot10^{-16}.                  \tag{22}
\]

First move the second point to \(c_n,y_n\) keeping its
\(\Re Z\) fixed. At constant complex \(Z\) use
\[
             3(\partial_{\log m}F)_Z=c(HF+1).                    \tag{23}
\]
Move first in order, then vertically by at most \(y_n/n\).
By (23), (20)–(21) the total change in \(F\) is below
\(10^{-60}\). For example while \(|F|\le1\) the order
derivative is below \(10^5\) and the vertical derivative
below 200, over distances at most \(1/n\) and \(202/n\).

Next shift both real parts to the right by \(10^{-17}\).
By (6) the shifted points have \(\Re Z>0\). Their \(F\)
values have modulus below \(10^{-15}\) since \(|F'|\le41\)
while \(|F|\le.001\). These paths remain in the stated box
by the strict margins in the root estimates above. We claim
\[
                    |\Re Z_N-\Re Z_n|\le10^{-6}.                 \tag{24}
\]
If the two resulting \(x\)'s differ, order them as \(x_1<x_2\),
put \(a=x_2-x_1\) and take \(c=c_n,\ y=y_n\). On this interval
\(x+c^2>0\). Let \(U\) solve the zero-Dirichlet problem
\[
 (-\partial_x^2+x+c^2+i y)U=-e^{-c(x-x_1)} .
\]
Then \(\Im U'(x_1)>0\) by the
[horizontal pair proof, (3) and left heat flux comparison](MULTIVARIATE_HALF_LINE_CUBIC_HORIZONTAL_PAIR_SIGNS.md).
That part of the proof only uses the positive potential, the
given source up to a positive constant, and zero boundary data.
In particular the rescaling there works also for \(x_1<0\).

But \(V=e^{-c(x-x_1)}F(c,x+i y)\) has the same forcing and
\(\Im V'(x_1)<-2\cdot10^{-8}\) by (20)–(21) and the endpoint
bounds. For \(D_1=V-U\), \((|D_1|^2)''\ge0\), so
\(|D_1|\le10^{-15}\). Twice integrating the homogeneous
equation over length \(l=\min(a,1/K)\) gives
\[
              |D_1'(x_1)|\le 2\cdot10^{-15}/l+K\cdot10^{-15}.
\]
This proves (24), since the common shift preserves the distance.

### Last order step

Return to the actual endpoints. Move from \(n\) to \(N\) at
constant complex \(Z_n\), then at order \(N\) along the straight
segment of displacement \(\Delta Z=Z_N-Z_n\).
On the first leg (22)–(23) give \(|F|\le4\cdot10^{-16}\).
Thus \(\mathcal E<.41\) and (18) gives
\[
             \left|3(\partial_{\log m}J)_Z-c\right|<10^{-10}
\]
using \(c|HF|\le26\cdot1200\cdot4\cdot10^{-16}\).

On the second leg we need \(F\) small throughout. Put
\(H_0=Z_n-c_N^2,\ D_2(H)=e^{-c_N(H-H_0)}F(c_N,H)\).
Then \(D_2''=Z D_2+e^{-c_N(H-H_0)}\).
Here \(|\Delta Z|\le1.01\cdot10^{-6}\) by (24), and the
exponential has modulus between .99 and 1.01.
If \(D_{\max}\) is the maximum of \(|D_2|\) on this segment,
linear interpolation at the ends gives
\[
  D_{\max}\le 5\cdot10^{-16}
      +|\Delta Z|^2(1200D_{\max}+1.01)/8 .
\]
Indeed the zero-boundary Green kernel of the negative second
derivative on \([0,1]\) has integral at most \(1/8\).
Hence \(|F|\le2\cdot10^{-13}\). By (18)–(21) the segment
average \(P_1\) of \(J_H\) has \(\Im P_1\le-2\cdot10^{-8}\).

Integration between the two roots gives
\[
 \left|3 n\Delta Z+
             \frac{3n\int_n^N c\,d\log m}{P_1}\right|<.006
\]
by (4) and \(n\log(N/n)\le1\). But
\(3n\Im\Delta Z=3ny_n((N/n)^{2/3}-1)>1.5y_n\)
and the imaginary part of the second term is positive.
This contradicts (19), proving the theorem.

## Verification scope

The [scalar checker](verify_multivariate_private_one_absolute.py)
uses Arb for numerical margins in the localization, contour,
Wronskian, flux and relative error estimates. Run it with Python and
python-flint, optionally supplying the precision in bits. The
contour deformations, differential identities, inequalities on
paths and limiting or monotonicity arguments are analytic parts
of the proof. The checker does not verify them or test the
remaining orders.
