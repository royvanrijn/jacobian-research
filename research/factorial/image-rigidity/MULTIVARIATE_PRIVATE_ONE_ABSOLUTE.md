# An explicit absolute order bound for one private unit

Take two nonnegative integer exponent columns in any finite dimension.
Delete equal rows and orient the only private row as \((1,0)\).
For the remaining shared rows \((a_i,b_i)\) put
\[
 d_i=b_i-a_i,\qquad Y=\sum_i d_i^2/b_i,\qquad
 Q_m(t)=m!\sum_{k=0}^m \prod_i(ma_i+kd_i)!\,\frac{t^k}{k!}.
\]

**Theorem.** The complex roots of \(Q_n,Q_{n+1}\) have disjoint
arguments for every \(n\ge10^{480}\). For \(n\ge10^{72}\) the same
conclusion holds unless
\[
                    10^{-5}<n^{1/3}(Y-1)<80000 .                 \tag{1}
\]
The bounds are independent of dimension, exponents and total degrees.
They give SFC(2) on the indicated windows over every characteristic-zero
field by rational Bézout. The constants are deliberately large.

For example, shared rows \((1,2),(1,2),(k-1,k)\) with \(k\ge2\)
give \(Y=1+1/k\). The first bound applies even when \(k\) varies
arbitrarily with \(n\). The smaller-order problem is still open in
general. See the [residual implication](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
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
the transform and its derivative, even where absolute bounds on the
integrand would be very large.

For large fields or temperatures two contributions compete. We
compare them at constant unscaled complex field first, then correct
the radius. The full saddle phase, including all higher terms, is
exactly proportional to order on the first part of this path. This
is important for the roots nearest the real axis.

## Localization and interpolation

Assume \(n\ge10^{72}\) and put \(N=n+1,\ \delta=Y-1>0\).
The directed curvature theorem allows us to assume
\[
                       \delta<n^{-.19}.                          \tag{2}
\]
Indeed \(n^{.24}>10^{13}(1+\log(5/2)+.19\log n)\) throughout the
stated range, so any profile violating (2) is covered.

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
                         \qquad(m=n,N).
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

One useful restriction at either root is
\[
                       x>-.9c^2-1000 .                           \tag{6}
\]
Otherwise \(\Re\Phi(s)\le-(1000+.14c^2)s\) for \(0\le s\le L\),
by maximizing \(cs-(1/3-.0004)s^2\). Integration by parts against
\(e^{Hs}\) gives \(|HJ+1|<.1\), using \(A(0)=1\) and integrating
\(20\epsilon+1.01(2cs+1.01s^2)\) against this decaying exponential.
For example \(c/(1000+.14c^2)\le1/(2\sqrt{140})\).
The wall and upper endpoint are negligible by (3)–(4).
This contradicts (4).

## Exterior contours

Let \(R=c+\sqrt y\). We first treat \(R_n\ge10^4\), which also
gives \(R_N\ge10^4\). We will use the same estimates for a root
with \(R\le1.01\cdot10^4\) but \(x\ge10^{10}\), to exclude that
possibility before the bounded calculation.

Use
\[
 B=\Re\sqrt{H+c^2},\quad M=B^3,\quad b=M^{-1/2},\quad
 r=c/B,\quad v=y/(2B^2),\quad z=H/B^2=X+2iv.
\]
We have \(X=1-r^2-v^2\), and in either of the indicated regions
\[
 B\ge2000,\quad 0\le r\le4,\quad 0\le v\le1.01,\quad
 |z|\le20,\quad \lambda=\epsilon B\le 600 n^{-.19}\le n^{-.15},
 \quad b<.000012 .                                                \tag{7}
\]
Indeed \(B^2=(|H+c^2|+x+c^2)/2\ge .05c^2+y/2-500\)
gives \(B\ge R/5\) for \(R\ge10^4\).
Also \(B^2\ge x+c^2>.1c^2-1000\) and
\(v^2=1-(x+c^2)/B^2\). The bound on \(\lambda\) follows from
(3) and \(B\le c+\sqrt{|H|}\). In particular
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
 \qquad |C_j-G_j|<.001,\quad 1.4<|C_0|<2 .
\]
Indeed with
\(I_j=\Gamma((j+1)/2)(.46^{-(j+1)/2}+.99^{-(j+1)/2})/2\),
linear interpolation in the exponent bounds the errors by
\[
 20\lambda(6I_j+I_{j+1})+10^{-6}I_{j+2}+.34 b I_{j+3}
       +10^{-11},
\]
including the Gaussian tails.

Thus
\[
 \left|\frac{S_H}{BS}-q_0\right|\le 2000\lambda+.001 b,\qquad
             |\mathcal D\log S-\Psi+1/6|<.008 .                  \tag{11}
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

If \(|z|<.1\), then \(v<.05,\ .94<r<1.05\), so
\(\Re P(q_0)>1\). On the initial ray we can retain
\(-.15r|q|^2\) as quadratic damping in the second inequality.
Thus \(|E|\le10/\sqrt B\), including the other pieces and wall,
whereas \(|S|>e^{.9M}/\sqrt B\). This excludes a root.

For \(|z|\ge.1\) the estimates are
\[
 |HE-1|<.0001,\qquad |H\mathcal D E+2/3|<.001,\qquad
          |E_H/(BE)|\le10/(M|z|)\le.002 b .                      \tag{12}
\]
For details put \(t=M|zq|\). Compare with the infinite ray
integral of \(-e^{Hs}\), equal to \(1/H\).
The error after multiplication by \(H\) on the initial ray
is bounded in modulus by the integral against \(e^{-.48t}\) of
\[
 p(t)=20\lambda\frac{t}{M|z|}
       +\frac{4t^2}{M|z|^2}+\frac{.34t^3}{M^2|z|^3}.
\]
Indeed \(|e^u-1|\le |u|\) for \(\Re u\le0\) and
\(4\lambda|q|\le.0004\). For the order derivative the
corresponding polynomial can be taken as \((3+t)p(t)\).
Use
\(\mathcal D\Phi=2Mzq/3+Mrq^2/3+\dot D\)
and (4). For the field derivative, the extra factor after
dividing by \(B\) is \(q\), so one may simply integrate
\(1.01 t/(M|z|)\). These estimates give (12) using \(M\ge8\cdot10^9\).
The arc and final ray when present, and the discarded linear
tail starting at \(t>.09M\), cost less than \(10^{-12}\)
even with the polynomial factors for the derivatives and one
additional \(M|z|\). For example they are bounded by
\(10^{10}M^{10}e^{-.02M}\) by (7) and the displayed damping,
integrating the last ray to infinity in the majorant. At the
moving endpoint use the stronger cubic decay in \(L\).
The wall errors are bounded using \(|H|h\le40\lambda^2\)
and (4), using \(2h^2\) directly for the field derivative.

### Consecutive phases

For any continuous determination \(\Xi=\log(S/E)\), (11)–(12) give
\[
 |\Xi_H/B-q_0|\le2000\lambda+.005 b,\qquad
                 |\mathcal D\Xi-\Psi-1/2|\le.01.                 \tag{13}
\]
At either root in this region
\[
 \operatorname{dist}(\Xi,2\pi i\mathbb Z)\le\epsilon^{40},
 \qquad |\Re\Psi|\le\log(100 M),\qquad |\Re P(q_0)|<.001 .        \tag{14}
\]
Indeed \(J=S-E\) obeys (4), \(|H|\le20B^2\), and the ratio
of the moduli is \(e^{\Re\Psi}|C_0|\sqrt M |z|/|HE|\).
Apply (9) for the last bound. This excludes the case
\(R\le1.01\cdot10^4,\ x\ge10^{10}\), since there
\(r\le.101,\ v\le.006\). Also (8) and the last bound in (14)
imply
\[
                       |z|>.5,\qquad B\le4R .                    \tag{15}
\]
In fact \(|z|\le.5\) would give \(v\le.25,\ .66<r<1.23\),
and \(R/B<1/4\) would give \(r<1/4,\ v<1/32\).
Both contradict (14).

Suppose now \(R_n\ge10^4\). First follow (5) from \(H_n\) to
\(H'=(N/n)^{2/3}H_n\), then move horizontally at order \(N\) to
\(H_N\). On the first part \(r,v,z,\lambda\) are constant.
On the horizontal part \(x\ge-.9c_N^2-1001\) and (7) continues
to hold, since \(B\) is increasing in \(x\) and \(|H|\) is
bounded by its endpoint maximum. To apply (13) throughout,
first use \(\partial_x\Re\Psi=B\Re q_*>.99B\).
Thus \(|\Re\Psi|\le2\log(100 M_{\max})\) by (10), (14), and
\(B_{\max}/B_{\min}\le20\) on the horizontal segment by (15)
at its ends. Consequently \(|\Re P(q_0)|<.001\) by (9) all
along it, giving (15) there too.

Let \(d_x=x_N-\Re H'\) and \(C\) be the segment average of
\(\Xi_H\). By (10), (13) the total change of the logarithm is
\[
 \Xi_N-\Xi_n=\Psi_n/n+(1/2+\eta)\log(N/n)+C d_x,
                 \qquad |\eta|\le.01 .                          \tag{16}
\]
Here \(\Re C\ge.99 B_{\min}\), \(|C|\le7 B_{\max}\).
By (14) the real part gives
\[
       |d_x|\le3\log(100 M_n)/(n B_{\min}).
\]
Hence the modulus of (16) is below \(1000 M_n/n<1\).
The two multiples in (14) must therefore coincide.

Since \(0\le\partial_x B^2\le1\), the bound on \(d_x\) gives
\(.99<B/B_n<1.01\), so \(v\le2v_n,\ b\le2b_n\).
In particular
\[
 \left|\frac{\Im C}{\Re C}\right|\le3v_n+5000\lambda_n+.02 b_n .
\]
Eliminate \(d_x\) from the imaginary part of (16) by the real
part, using (14) with the same multiple. Then
\[
 |\Im\Psi_n|\le.02+
           (3v_n+5000\lambda_n+.02 b_n)\,2\log(100 M_n).          \tag{17}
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
This proves the claim. It contradicts (17), since
\(\lambda_n\log n\le10^{-8},\ M_n\le n\), and
\(M_n\ge8\cdot10^9\).

We have therefore reduced a common ray to
\(R_n<10^4\), which implies \(n^{1/3}\delta<80000\).
Together with (1) of the critical comparison this proves
the smaller-order assertion of the theorem.

## A bounded comparison without a catalogue of cubic zeros

Assume \(n\ge10^{480}\). By the preceding reduction and (6),
at both roots \(c,\sqrt y\le10100,\ |H|\le2\cdot10^{10}\).
Write \(K=10^6\). We work with room to spare in
\(0\le c\le K/10,\ |H|\le K^2/10\). The estimates in (4)
for the interpolation and its derivatives apply throughout
this box by the same wall bounds. Define
\[
 F=F(c,H)=\int_0^\infty e^{Hs+cs^2-s^3/3}\,ds,\qquad
             F_c=F''=HF+2c F'+1 ,
\]
where the prime is the field derivative. This is the cubic
model in the linked proofs at temperature \(-2c\).

### Relative error at bounded fields

Uniformly in the box,
\[
 |J-F|,\quad |J_H-F'|,\quad |3\dot J-cF_c|
                \le10^{-100}(1+|F|+|F'|).                       \tag{18}
\]
To avoid an exponential loss in \(K^3\), consider the multipliers
\[
 U=A e^D-1,\qquad sU,\qquad
            cs^2 U+3(\dot A+A\dot D)e^D.
\]
On the complex disk \(|s|\le100 K\) they are bounded by
\(10^{-104}\) by (4) and \(\epsilon\le10^{-160}\).
Take their Taylor polynomials of degree \(K^3\).
For \(m_j=\partial_H^j F\) integration by parts gives
\[
 m_{j+2}=H m_j+2c m_{j+1}+j m_{j-1}+\mathbf1_{j=0}
\]
with the third term absent for \(j=0\). Induction gives
\(|m_j|\le(5K)^j(1+|F|+|F'|)\) up to degree \(K^3\).
The Cauchy coefficient bound therefore gives a geometric
majorant of ratio \(1/20\) for the integrated polynomials.

On \([0,20K]\) the Taylor remainder is at most \(5^{-K^3}\)
while the real exponent is below \(.5K^3\) (split at \(K\)).
Beyond \(20 K\) both real exponents are below \(-s^3/4\)
on their respective integration intervals. The Taylor polynomials
are bounded by \((1+s/(100K))^{K^3}\) there, and
\(K^3\log(1+s/(100K))\le s^3/100\).
For the original derivatives the amplitude factors cost at most
\(100(1+s)^5\) by (4). These tails and the moving right
endpoint cost less than \(10^{-110}\), as do the wall terms,
giving (18).

We have
\[
                          y\ge1/(10K)                            \tag{19}
\]
at either root. Otherwise the real integrand of \(J\) is
positive on \([0,K]\), contributing at least \(.5/K^2\)
already up to \(1/K^2\). Here \(A>0\) and \(D\) is real on
the real path. The rest has real exponent below \(-.1s^3\),
and (4) gives the contradiction.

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

For \(|Z|\le K^2,\ 0\le c\le K/10\) we claim
\[
 |v_Z'(0)|\le3K,\qquad
            -\Im W\ge y/(100K^3),\qquad |W|\le30K/y .            \tag{21}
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
\(\Re(i W_0)>.3/K,\ |W_0|<2/K\).

Now \(d=|(Z-Z_0)/(Z-\overline Z_0)|\) satisfies
\(1-d\ge y/(3K^2)\), since \((1+\sqrt2)^2<6\).
The disk Schwarz lemma after half-plane transformations gives
\[
 \left|\frac{iW-iW_0}{iW+\overline{iW_0}}\right|\le d .
\]
Thus \(\Re(iW)\ge(1-d)\Re(iW_0)/(1+d)\) and
\(|W|\le(1+d)|W_0|/(1-d)\), proving (21).

### Two approximate zeros

At both roots (19)–(21) give
\(|F'|\le4K|F|+3\cdot10^{14}\), hence
\[
                       |F|\le10^{-84}                            \tag{22}
\]
by (4) and (18). We also have \(\Re Z>0\).
Indeed if \(x+c^2\le0\), the real density
\(p(s)=e^{xs+cs^2-s^3/3}\) is decreasing, with
\(-p'\ge(s-c)^2 p\). Integration by parts gives
\[
 \Im F=\int_0^\infty(-p'(s))(1-\cos(ys))\,ds/y
                           \ge y/(4000K^{10}) .
\]
Restrict to \([1/(2K^2),1/K^2]\), where \(p\ge.8\),
\(1-\cos(ys)\ge(ys)^2/4\), and the integral of
\((s-c)^2\) is at least the cube of the interval length
divided by 12. This contradicts (19), (22).

To compare the two real parts first move the second point to
\(c_n,y_n\) keeping its \(\Re Z\) fixed. At constant complex
\(Z\) the field equation gives the cancellation
\[
             3\partial_{\log m}F\big|_Z=c(HF+1).                 \tag{23}
\]
Move first in order, then vertically by at most \(y_n/n\).
By (23), (20)–(21) the moved value still satisfies
\(|F|\le10^{-82}\). For example while \(|F|\le1\) the order
derivative is below \(10^{17}\) and the vertical derivative
below \(4\cdot10^{14}\), over distances at most \(1/n\)
and \(K^2/n\).

We claim
\[
                    |\Re Z_N-\Re Z_n|\le10^{-52}.                \tag{24}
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
\(\Im V'(x_1)<-10^{-28}\) by (20)–(21) and the endpoint bounds.
For \(D_1=V-U\), \((|D_1|^2)''\ge0\), so \(|D_1|\le10^{-82}\).
Twice integrating the homogeneous equation over length
\(l=\min(a,1/K)\) gives
\[
              |D_1'(x_1)|\le 2\cdot10^{-82}/l+K\cdot10^{-82}.
\]
This proves (24).

### Last order step

Return to the actual endpoints. Move from \(n\) to \(N\) at
constant complex \(Z_n\), then at order \(N\) along the straight
segment of displacement \(\Delta Z=Z_N-Z_n\).
The length of the latter is below \(2\cdot10^{-52}\).
As above (23) and (20)–(21) give \(|F|\le10^{-35}\) along the
whole path. Combining (18) with
\(3\partial_{\log m}J|_Z=3\dot J-2c^2 J_H\) yields on the first leg
\[
             \left|3(\partial_{\log m}J)_{Z}-c\right|
                 \ \le\ c |HF|+(1+2c^2)10^{-100}
                         (1+|F|+|F'|).
\]
On this leg the sharper bound \(|F|\le10^{-82}\) holds
by (22)–(23), so the error is below \(10^{-60}\).
On the segment the average \(P_1\) of \(J_H\) satisfies
\(\Im P_1\le-10^{-28}\) by (18)–(21).
Integration between the two roots gives
\[
 \left|3 n\Delta Z+
             \frac{3n\int_n^N c\,d\log m}{P_1}\right|<10^{-28}
\]
by (4). But \(3n\Im\Delta Z=3ny_n((N/n)^{2/3}-1)>1.5y_n\)
and the imaginary part of the second term is positive.
This contradicts (19), proving the theorem.

## Verification scope

The [scalar checker](verify_multivariate_private_one_absolute.py)
uses Arb for numerical margins in the localization, contour,
Wronskian and relative error estimates. Run it with Python and
python-flint, optionally supplying the precision in bits. The
contour deformations, differential identities, inequalities on
paths and limiting or monotonicity arguments are analytic parts
of the proof. The checker does not verify them or test the
remaining orders.
