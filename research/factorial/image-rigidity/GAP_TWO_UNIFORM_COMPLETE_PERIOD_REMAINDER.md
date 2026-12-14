# A uniform complete-period Airy remainder for ordinary gap two

Use the actual period, orientation and notation (E3)–(E15) of the
[effective theorem](GAP_TWO_EFFECTIVE_LARGE_LOWER_EXPONENT_THEOREM.md).
A second integration on its **finite** contour saves a factor \(1/m\)
on the part that needs the large absolute contour estimate.
For the classical recursion see Olde Daalhuis and Temme,
[§3, equations (3.2)–(3.4)](sources/olde-daalhuis-temme-1994-uniform-airy.pdf).
Their infinite-contour expansion supplies no numerical estimate here.
We retain the boundary terms and use the analytic inverse only on its proved disk.

**Theorem U1.** For the actual integer orders \(m\ge10^{16}\) and
\(\delta=2/\sqrt a\) in (E4), namely \(0<\delta\le10^{-8}\),
\(|\Re z|\le10^{-5}\), \(1.8999\le\Im z\le2.1001\), put
\(\xi=m^{2/3}\zeta\), \(M=|\operatorname{Ai}(\xi)|+|\operatorname{Ai}'(\xi)|\).
In **all** regimes of \(|\xi|\), the same first-order expansion satisfies
\[
 P_m=A\operatorname{Ai}(\xi)-m^{-1/3}B\operatorname{Ai}'(\xi)+R_m,
 \qquad |R_m|<10^4 M/m.
\]
Conjugation gives the corresponding lower window. We make no extension
to the larger complex polydisc used just for matched stationary data.

## Two analytic divisions

Write \(\phi=t^3/3-\zeta t\), \(h=v_t\), and use
\[
 h=A+Bt+(t^2-\zeta)G,\qquad G'=C+Dt+(t^2-\zeta)H .
\]
Each linear polynomial interpolates at both critical points, with value
and first derivative at zero in the confluent case. By (E5)–(E7),
\(|\zeta|<1/8\), \(|v+z/2|<.94\) on \(|t|<.455\), and
\(|h|<38\) on \(|t|\le.425\). For any analytic input \(p\),
the quotient after this interpolation is
\[
 \frac{1}{2\pi i}\int_{|u|=\rho}
 \frac{p(u)}{(u^2-\zeta)(u-t)}\,du
 \quad (|t|<\rho,\ |\zeta|<\rho^2)
\]
when \(p\) is analytic through the closed disk. This follows by subtracting
\(t^2-\zeta\) times the integral from Cauchy's formula, leaving a linear
polynomial. Differentiate under the integral first for \(p=h\), then
use \(p=G'\) to get
\[
 \sup_{.42}|G'|\le\frac{.425\cdot38}{(.425^2-.125)\,.005^2}<1.2\cdot10^7,
 \qquad
 \sup_{.41}|H^{(j)}|\le
 \frac{.42\cdot1.2\cdot10^7}{(.42^2-.125)\,.01^{j+1}}
 <10^{10+2j}\quad(j=0,1).
\]
Here each supremum is over the indicated closed disk.

For the two coefficients use the larger radius directly. If \(h_n=[t^n]h\),
Cauchy gives \(|h_n|\le.94(n+1)/.45^{n+1}\) by differentiating the
series of \(v+z/2\). The first division gives
\([t^\ell]G'=(\ell+1)\sum_{j\ge0} h_{\ell+3+2j}\zeta^j\).
Reduce the even and odd powers modulo \(t^2-\zeta\) and collect equal
powers of \(\zeta\). The sums of the weights \(2k+1\) and \(2k+2\)
for \(0\le k\le s\) give
\[
 C=\sum_{s\ge0}(s+1)^2 h_{2s+3}\zeta^s,\qquad
 D=\sum_{s\ge0}(s+1)(s+2)h_{2s+4}\zeta^s .
\]
These sums converge absolutely, including at the merger. With
\(q=.125/.45^2=50/81\), differentiating the geometric series gives
\[
 |C|\le\frac{.94}{.45^4}\frac{4+8q}{(1-q)^4}<9600,\qquad
 |D|\le\frac{.94}{.45^5}\frac{10+2q}{(1-q)^4}<27000 .
\]

## Finite endpoints, connectors and tails

Let \(\Gamma\) be the entire finite chain of §3 of the effective theorem,
including all connectors, and put \(L=\sigma 2\pi i m^{-1/3}\),
\(J(p)=L^{-1}\int_\Gamma p e^{m\phi}\,dt\). By (E14)–(E16),
\[
 R_m=-J(G')/m+E,\qquad |E|<M/m .
\]
Indeed \(E\) contains the original nonlocal part, the linear tails and
connectors, and the two physical \(G\) endpoints. Omit the \(G'\)
connector allowance from the **sum of absolute bounds** in (E16)
since those connectors are already in \(J(G')\). The same majorant
works because \(10^{16}m^2 e^{-m/10^5}\le720\cdot10^{46}/m^4<1\).

Integrate the second division by parts along this same chain. All internal
endpoints cancel. Completing only the two monomial integrals by (E9) gives
\[
 J(G')=C\operatorname{Ai}(\xi)-m^{-1/3}D\operatorname{Ai}'(\xi)
 +\Delta+\frac{[He^{m\phi}]_{\rm ends}}{mL}-\frac{J(H')}{m}.
\]
Here \(\Delta\) consists of the \(C+Dt\) connectors minus the omitted
monomial tails with their orientations. The core of \(J(H')/m\) costs at
most \(10^{12}\cdot 2\cdot10^7 M/(6m)<334M\), using the absolute core
bound of §5 in both regimes and \(2\pi>6\).

For clarity, divide all remaining errors by \(M e^{-m/40000}\).
Equations (E10), (E12), (E13), the connector length below 10 and
\(|C|+|D|<40000\) give the following upper bounds.

| Term | Upper bound after division |
| --- | ---: |
| Monomial tails in \(\Delta\) | \(40000\cdot10^{15}/6\) |
| Linear connectors in \(\Delta\) | \(40000\cdot10\cdot2\cdot10^7\sqrt m/6\) |
| Both \(H\) endpoints | \(2\cdot10^{10}\cdot2\cdot10^7/(6\sqrt m)\) |
| \(H'\) connectors including \(1/m\) | \(10^{12}\cdot10\cdot2\cdot10^7/(6\sqrt m)\) |

Their combined cost is below \(10^{22}m e^{-m/10^5}M<M\), since
\(720\cdot10^{52}/m^5<1\). Hence \(m^{1/3}>200000\) gives
\[
 m|R_m|/M < 1+9600+27000/200000+334+1<10000.
\]
This meets the uniform \(10^{10}\) budget in the
[contour question](EXPLICIT_AIRY_CONTOUR_ENVELOPE.md) by controlling
the integral. The separate sufficient pointwise estimate \(|G'|\le2300\)
is unused and remains unproved here.

**Corollary U2.** At any such period zero,
\(m^{1/3}|\operatorname{Ai}(\xi)/\operatorname{Ai}'(\xi)|<.531\).
Indeed the denominator cannot vanish by U1 and uniqueness for the Airy
equation, see [DLMF §9.2](https://dlmf.nist.gov/9.2) and
[§9.9](https://dlmf.nist.gov/9.9). Indeed U1 and (E6) give directly
\[
 (.98-10^4/m)|\operatorname{Ai}(\xi)|
 \le (.52m^{-1/3}+10^4/m)|\operatorname{Ai}'(\xi)|.
\]
Divide and rescale as in [inequality (Q7)](QUANTITATIVE_GAP_TWO_ENDPOINT_DATA.md)
to obtain
\[
 K(m)\le\frac{.52+10^4/(4\cdot10^{10})}{.98-10^4/10^{16}}<.531 .
\]
Thus \(K^2|\zeta|<.531^2/8<1/4\) and \(K^3/m<1/16\) uniformly.
This sharpens the analytic bound within the existing window. The lower
limit on \(a\) from the inverse and contour inputs is unchanged.

**Corollary U3.** Every actual period zero in (E4) has
\(m|\Im\zeta|<1.062\). Indeed set
\(\lambda=-\operatorname{Ai}(\xi)/\operatorname{Ai}'(\xi)\).
By U2 we have \(|\lambda^2\xi|<1/4\) and \(|\lambda|^3<1/16\).
The Robin continuation used in (E19) reaches a real Airy zero
within \(2|\lambda|\), giving the asserted band after division by
\(m^{2/3}\). For adjacent hard orders \(N,N-1\) a common zero
would therefore force
\[
  |\Im(\zeta(z_{N-1})-\zeta(z_N))|
   <1.062(1/N+1/(N-1))<3.186/N .
\]
This contradicts (E21), whose lower bound is at least \(10^8/N\)
on the stated range.
