# A moving cutoff through directed curvature one

Delete equal rows, orient the unique private row as \((1,0)\), and
write \((a_i,b_i)\) for the other rows, with \(a_i,b_i\) positive
integers. In any finite dimension put
\[
 d_i=b_i-a_i,\quad S=\sum_i\frac{d_i^2}{\max(a_i,b_i)},\quad
 Y=\sum_i\frac{d_i^2}{b_i},\quad \Delta=\sum_i d_i-1 .
\]
Thus \(\Delta\) is the signed total-degree difference. The ordinary
factorial moment in the coefficient ratio \(t\) is
\[
 Q_m(t)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{t^k}{k!}.
\]
Use the normalized variable \(z_m=t m^\Delta/C_0\) with
\[
 C_0=\exp\left(-1+\sum_i[d_i-b_i\log(b_i/a_i)]\right)
                         \prod_i a_i^{-d_i}.
\]

**Theorem.** Suppose \(17/40\le S\le15/8\) and \(n\ge14\).
Define \(w_n=10^8\sqrt{(\log n)/n}\). If roots at orders
\(n,n+1\) lie on a common ray, then their common absolute principal
argument \(\theta\) and normalized log radii \(\ell_m=\log|z_m|\)
satisfy
\[
       \theta<w_n,\qquad -64 w_n<\ell_m-\ell_0<w_n
                         \quad(m=n,n+1),                         \tag{1}
\]
where \(\ell_0\) is the real balance value in (3).
In particular, at a common physical root
\[
                  |\Delta|<65(n+1)w_n .                          \tag{2}
\]
Outside this degree range SFC(2) follows on the given window
over any characteristic-zero field by rational Bézout identities.
The angular restriction allows independent positive rescalings.
For \(n\ge10^9\), the same conclusions hold for every \(S\)
since the [finite velocity comparison](MULTIVARIATE_PRIVATE_ONE_FINITE_VELOCITY.md)
and [averaged section](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md)
exclude common rays outside the stated band.

In particular the bounds apply at **exactly** \(Y=1\), and do
not require a relation between \(Y-1\) and the order. The constants
are conservative. For example, with two shared rows \((1,2)\)
we have \(S=Y=1\), and from \(n=10^{22}\) any common ray would have
\(\theta<.008\) radians. This argument leaves the shrinking region
(1) open, as well as orders at which the bounds are vacuous.

## Why move the cutoff?

Use [the Gamma section proof](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md)
and [the supercritical proof](MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md),
abbreviated G and U. For context,
[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
handles two special bivariate cases, and
[Kriecherbauer et al., Theorem 4.2](https://arxiv.org/pdf/0709.1213)
describes zeros near the critical point of a single exponential
section. Here the section is averaged. We need an estimate on
changing order by one, including when the cutoff meets the mean
of the tilted distribution.

Instead of holding the real cutoff fixed, take it at the point
where the modulus of the exponential argument divided by order
is one. The real end of the displaced contour then loses exactly
\(1-\cos\theta\) against the endpoint term. Below this split use
the integral remainder and above it the reversed polynomial.
Their order-change formulas agree, up to an exponential term
which is small even when the main mass crosses the split.
We localize **every possible root** before comparing phases,
since counting all the zeros on the outer part of a curve
would miss the positive-ray region.

## Geometry in the real balance disk

Keep the notation of U for \(r_i=d_i/a_i,\ w_i=d_i/b_i,\ Y_i=d_i^2/b_i\),
\[
 \begin{split}
 L(q)&=\sum_i[(a_i+d_iq)\log(1+r_iq)-q b_i\log(1+r_i)],\\
 A(q)&=L''(q),\qquad P(t)=t A(t),\qquad \mu=L'(1),\\
 \Lambda(t)&=1+\log t-L'(t),\\
 Z(q)&=\log q+1-q-L(q)-(1-q)L'(q).
 \end{split}
\]
Take \(Q=1\) for \(Y\le1\), and otherwise the unique interior
real zero of \(Z\) from U. Then
\[
 \ell_0=\Lambda(Q)=Q-\int_0^Q P(t)\,dt,\quad
 .02<Q\le1,\quad .00002<\ell_0<1,\quad \ell_0+\mu\ge1 .           \tag{3}
\]
Indeed \(L(0)=L(1)=0,\ P(Q)\le1\), and
\(S/3\le P'(t)\le9S<17\) on the real unit interval.
Integrate \(1-P(t)\) on \([0,Q]\) for the lower bound.
Use (2)–(3) of U for \(Y>1\).
We also need
\[
              1-P(x)\ge(1-x)/24\qquad(0\le x\le Q).             \tag{4}
\]
It suffices to check \(Q\). For \(Q\le.16\), use \(A(Q)\le45/8\).
For \(.16<Q<1\), U gives \(1-P(Q)\ge(Y-P(Q))/10\).
Here \(Y-P(Q)=(1-Q)\sum Y_i/(1-w_i(1-Q))\).
If all \(|d_i|\le\min(a_i,b_i)\), use \(w_i\ge-1\).
Otherwise \(Y\ge4/3,\ w_i\ge-2\), by the four exceptional rows
listed in U.

Write \(\ell=\log|z|\). On \(\ell<\ell_0\) and at zero take
\[
 q=ze^{-1+L'(q)},\quad F(z)=L(q)-q L'(q)+q,\quad
 \dot F=q,\qquad \phi=\ell-\Re F=\Re Z(q),                       \tag{5}
\]
where a dot denotes log-coordinate differentiation.
Then \(u=|q|\le q(|z|)<Q\) by (5) of U, now using Rouché at
any real radius between \(q(|z|)\) and \(Q\). Indeed \(\Lambda\)
increases up to \(Q\), and \(\Re L'(q)\le L'(u)\) termwise.
No singularities are crossed. With an exceptional row \(Q<.35\),
and otherwise \(-1/2\le r_i\le1\). Also
\[
                     u\le Q e^{\ell-\ell_0}.
\]
Write \(x=\Re q,\ v=\Im q,\ R=1-x,\ b=\min(1,1-P(x))\).
On upper rays \(0\le\theta\le\pi\), the argument
\(\psi=\arg q=\theta+\eta\) lies in \([0,\pi]\) with
\(\eta=\Im L'(q)\ge0\), by continuation as in U.

Here are the real and Fourier bounds needed from U.
\[
 \begin{gathered}
 t_l=\min(x,0)-.01,\quad
 1+r_i t\ge.27,\quad .25\le A(t)\le22,\quad
 |r_i/(1+r_i t)|\le8 \qquad(t_l\le t\le1),\\
 |\nu_i|=\left|\frac{r_i v}{1+r_i x}\right|\le1,\quad
 b/2\le |1-qA(q)|\le23,\quad |\dot q|\le2/b .                    \tag{6}
 \end{gathered}
\]
For \(Y>1\) these follow as in the
[horizontal comparison of U](MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md#horizontal-comparison-up-to-the-unit-exponential-argument),
using \(1-P(x)\ge b\). For \(Y\le1,\ x\le0\), the same
negative-side comparison at \(Q=1\) gives
\(u\le e^{-5Y/8}<.77\), as \(Y\ge S\).
An increasing slope \(r_i>2/3\) must then be one, by integrality
and \(Y\le1\). In that case \(u\le |1+q|/2\) from this row alone,
so \(u\le1/\sqrt3\). All other absolute slopes are at most \(2/3\),
with decreasing slopes at most \(1/2\) in modulus.
This gives the same row bounds for negative \(x\), using
\(A_i(t)\ge S_i/(1+.78/2)\) for decreasing rows at negative \(t\),
where \(S_i=d_i^2/\max(a_i,b_i)\). At positive \(x\)
the earlier comparisons apply unchanged. Finally
\(\Re(1/A(q))\ge1/A(x)\) and \(\Re A(q)\ge A(x)/2\)
by the row calculation in U, giving the last two estimates.
In particular \(x>-.77\) in all cases.

## Two straight-line bounds

For \(0<\theta\le\pi\) we claim
\[
 \phi\le10^{-6}\theta^2\quad\Longrightarrow\quad
 v<2R,\quad \theta\le7R,\quad \theta\le320 bR,\quad
                       h:=\min(1/4,b)\ge\sqrt\theta/90 .          \tag{7}
\]
It suffices for the first bound to rule out a first crossing along
the ray, since \(\phi\) increases with radial derivative \(R\).
At \(v=kR\) write
\[
 g_k(t)=\tfrac12\log(1-2t+(1+k^2)t^2)+t .
\]
Integrating \(Z'\) from 1, or substituting the logarithms, gives
\[
          \phi=g_k(R)-\sum_i Y_i\,g_k(w_i R)/w_i^2 .              \tag{8}
\]

First take \(Y\le1,\ k=2\). At the proposed crossing \(R\le.4\)
by \(u\le1\). With \(f(t)=(3+5t)/(1-2t+5t^2)\),
\(g_2'(t)=t f(t)\). For \(0\le t\le.4,\ -1\le w\le1/2\),
\(f(t)\ge3\), and
\[
 f(t)-f(wt)=
 \frac{(1-w)t(11-15(1+w)t-25wt^2)}
      {(1-2t+5t^2)(1-2wt+5w^2t^2)}\ge0 .
\]
For \(t\le.2\) the difference is at least \(1.8t\)
since the bracket is at least 6 and the denominator at most 1.6.
Integrating on the first half gives
\(\phi\ge1.5(1-Y)R^2+.075 Y R^3\).
On the other hand
\[
 \theta\le v/x-\eta\le2R(1-Y+5R)
\]
since \(1/x\le1+2R\) and \(\eta\ge Yv/(1+3R)\) by
\(\arctan t\ge t/(1+t)\) for \(t\ge0\). As \(Y\ge17/40\)
we obtain \(\phi>10^{-6}\theta^2\).

Now take \(Y>1,\ k=1\). Here \(u\ge1/\sqrt2\), so there are no
exceptional rows. Also \(R\le1\). At fixed modulus the derivative
of \(\Re L'(q)\) in \(x\) is
\(\sum_i Y_i(1+r_i)/|1+r_i q|^2\ge 2Y/9\).
Since \(\ell=\Lambda(u)+L'(u)-\Re L'(q)\) we have
\(-\log u\ge(2/9)(u-x)\), ruling out \(R\ge.9\)
by \(u^2=1-2R+2R^2\).
Use \(g_1'(t)=2t^2/(1-2t+2t^2)\). Terms with \(w_i<0\)
can only increase (8). For \(0<w\le1/2\),
\[
 \frac{g_1(wR)}{w^2g_1(R)}
 \le\frac12\max\left(1,\frac{u^2}{1-R+R^2/2}\right).
\]
Indeed compare the derivative integrands on \([0,R]\).
The ratio \((1-2t+2t^2)/(1-t+t^2/2)\) is at most one up to
\(2/3\), then increasing. Since \(\sum_{w_i>0}Y_i\le1/Q\le1/u\)
by \(P(Q)\le1\), the total subtracted fraction is below .91.
For the second entry of the maximum use
\(u/(2(1-R+R^2/2))\le\sqrt{.82}/1.01\) on \([2/3,.9]\).
Thus \(\phi\ge.09g_1(R)\ge.06R^3\).
For \(R\le1/2\) the arctangent estimate just used gives
\(\theta\le R(1+2R-Y/(1+2R))\le4R^2\).
For larger \(R\) use \(\theta\le\pi\).
Again the crossing is impossible.

For the other conclusions of (7), \(b\ge R/24\) by (4) and
(6). At \(x\le1/2\) use \(\theta\le\pi\).
At \(x>1/2\), \(A(x)\le2,\ |w_i|\le1\) and \(|\nu_i|\le4v/3\).
Using \(\arctan t\ge t-t^3/3\) for \(t\ge0\) gives
\[
 \theta\le b v/x + A(x)v(4v/3)^2/3
      \le 4 b R+10 R^3,\qquad \theta\le v/x\le4R.
\]
Also \(\theta\le60 b v\) there, since \(v^2/b\le96R\).
This proves (7), including the last assertion by \(R\le24b\).

We record two more consequences. First, for \(x>0\) under (7),
\[
                            -Z(x)\ge10^{-8}\theta^2 .              \tag{9}
\]
Indeed integrate \(Z'(t)=(1-t)(1-P(t))/t\) from \(x\) over
length \(a_0=\min(Q-x,b/40)\). This gives at least \(bR a_0/4\)
using \(P'<17\). If \(a_0=b/40\), use \(\theta\le320 bR\)
and \(R\le1\). Otherwise for \(x\le1/2\),
\(\theta^2\le50000(Q-x)\). This follows from
\(\theta\le\psi\le\pi v/(2u)\) and \(v^2\le2(Q-x)\)
when \(u\ge.01\), and \(Q>.02\) otherwise. Now use \(b\ge1/48\).
For \(x>1/2,\ Q<1\), use \(b\le17R\) from \(Y>1\) and
\(\theta\le60 b v\). For \(x>1/2,\ Q=1\) use \(a_0=R\)
and \(\theta\le320 bR\).

Second, at the edge of the disk
\[
                  \phi(\ell_0,\theta)\ge3\cdot10^{-6}\theta^2 .   \tag{10}
\]
Use continuous radial limits. For fixed nonzero angle the saddle
cannot approach 1 by the inverse equation. Other boundary limits
are simple by (6) and extend locally, since equality \(u=Q\)
would require \(x=u\) by the strict row comparison.
The real saddle tends to \(Q\).
At the edge \(u>.01\), since for \(u\le.01\),
\(\ell=1+\log u-\Re L'(q)\le1+\log(.01)+45/16+.06<0\)
using the row denominators near zero. For \(0<\theta\le.1\)
this gives \(v\ge.006\theta\) by \(\psi\ge\theta\)
if \(\psi\le\pi/2\), and by \(\psi\le\theta+22v\) otherwise.
Integrate \(\partial_\theta\phi=v\) from angle zero up to
\(\min(.1,\theta)\), using \(\phi(\ell_0,0)=0\).
The integral formula passes to the edge by bounded convergence.

## Splitting at unit modulus

Write \({\cal P}_m(z)=Q_m(C_0 m^{-\Delta}z)/Q_m(0)\).
Use the exact [Gamma law (1)–(3) of G](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md#identity-and-conventions).
Thus \(U_m\) is the shared log variable, \(\mathbb E_1\) denotes
tilting by \(e^{m U_m}/B_m(1)\), and
\[
 \mathbb E e^{m q U_m}=e^{mL(q)}B_m(q),\qquad
 B_m(q)=B(q)e^{R_m(q)},\qquad B(q)=\prod_i(1+r_iq)^{1/2}.
\]
The Gamma integrals give precisely the positive scale above.
We can restrict to \(|\ell|<9\) at roots. Indeed the
[bounded private annulus](MULTIVARIATE_BOUNDED_PRIVATE_ROOT_ANNULUS.md)
at private total one gives absolute log radius at most
\(\log 100+45/16\) after endpoint normalization,
since \(\sum d_i^2/\min(a_i,b_i)\le3S\).
The leading coefficient of \({\cal P}_m\) is \(B_m(1)d_m\),
\(d_m=m^m e^{-m}/m!\), so the change in log radius is less than
one for \(m\ge14\), by
\(|\log B_m(1)|\le45/16+20/m,\ |\log d_m|\le2+\tfrac12\log m\).

The split for any real \(c\), with \(r=z e^{U_m-1}\), is
\[
 \begin{split}
 {\cal P}_m(z)&=J_m(z;c)+z^m B_m(1)d_m H_m(z;c),\\
 J_m(z;c)&=\mathbb E[e^{mr}\mathbf1_{U_m\le c}],\\
 H_m(z;c)&=\mathbb E_1[G_m(r)-D_m(r)\mathbf1_{U_m\le c}],\\
 G_m(r)&=\frac{m!}{(mr)^m}\sum_{j=0}^m\frac{(mr)^j}{j!},\qquad
 D_m(r)=\frac{m!}{(mr)^m}e^{mr}.
 \end{split}                                                     \tag{11}
\]
Unless specified otherwise take \(c=1-\ell\). Then \(U_m\le c\)
is exactly \(|r|\le1\). Pointwise the integrand of \(H_m\)
has modulus at most \(m+1\), by the integral remainder
\(-mr\int_0^1(1-t)^m e^{mrt}\,dt\) below and the reversed sum
above. We use \(\log m>32\) in all estimates below that
require \(m p^2\ge9\cdot10^{15}\log m\) with \(0<p\le5\).
This follows from \(m\ge14\) and monotonicity of \(m/\log m\).

### Endpoint comparisons

Whenever \(\ell\ge-1\) and \(m\theta^2\ge9\cdot10^{15}\log m\),
\[
 g(y)=\frac1{1-e^{1-y}/z},\quad
 \left|\frac{H_m}{g(\mu)}-1\right|\le.05,\qquad
              \frac1{10}<|g(\mu)|\le\frac{\pi}{\theta}.          \tag{12}
\]
For \(N=n+1\) and \(n\theta^2\ge10^{16}\log n\), at the same \(z\),
\[
                  |H_N-H_n|\le |g(\mu)|/n .                     \tag{13}
\]
Here (12) also holds when \(\theta\) is smaller but
\(p=\min(1,\ell-\ell_0)>0,\ m p^2\ge9\cdot10^{15}\log m\),
with upper bound \(2/p\) in place of \(\pi/\theta\).
For the special radial value \(p=1\) it suffices to have
\(m\ge10^{14}\log m\), which still gives \(\log m>32\).

To see this, the tilted cumulant argument of U gives for
\(0<p\le\pi\)
\[
 \Pr_1(|U_m-\mu|>.01 p)\le3e^{-.000007 m p^2}.
\]
Use the two tilts \(\pm.0015 p\) with \(A(1+t)\le6\) for
\(|t|\le.01\), \(\sum_i|d_i|/b_i\le45/8\), and (1) of G.
In the angular case set \(p=\theta\). Both \(|1-r|\)
and \(|1-1/r|\) are at least \(\theta/\pi\) by minimizing
over the modulus. In the radial case on the good event
\(\log|r|\ge.99 p\) by (3), so both distances exceed \(p/2\).
The [pointwise estimates of G](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md#pointwise-section-estimates)
give relative error at most \(17\pi^2/(m p^2)\) against
\(g(U_m)\). Use its summation by parts for \(G_m\) on
\(|r|\ge1\) and its three integrations by parts for
\(G_m-D_m\) on \(|r|\le1\), including equality by continuity
of the integral. The latter calculation needs no lower bound
on \(|r|\) since there is no extra exponential to add.
On the good event
\[
 \left|g(U_m)/g(\mu)-1\right|
   =\left|\frac{1-e^{U_m-\mu}}{r-1}\right|\le.034 .
\]
The pointwise \(m+1\) bound on the omitted event suffices
for (12), using \(\mu>0\).

For (13) use the
[Beta coupling of U](MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md#coupling-consecutive-orders)
under the tilted laws. With \(l=\log(N/n)\),
\(T=U_n-U_N-l\) is independent of \(U_N\) and
\[
 |\mathbb E(T+1/N)|\le7/n^2,\quad
      \mathbb E T^2\le8/n^2,\quad \mathbb E|T|\le3/n .
\]
The proof there needs only \(Y\le45/8\).
For \(K_j\) equal to either \(G_j\) or \(G_j-D_j\),
write \(J(y)=K_N(ze^{y-1})\). Then
\[
            K_n(ze^{U_n-1})=J(U_N+T)+J'(U_N+T)/N .
\]
The identity for \(G_j\) in U holds also for \(D_j\)
by differentiating the exponential.

On both good events take the same choice of \(K\), the one
appropriate at \(U=\mu\). This changes either integrand by
less than \(m^{-4}\). In fact whenever \(|\log|r||\le.02\theta\)
and the absolute principal angle of \(r\) is at least \(.98\theta\),
\[
 |D_m(r)|\le3\sqrt m\, e^{m(\Re r-1-\log|r|)}
                 \le3\sqrt m\, e^{-.1m\theta^2}.                \tag{14}
\]
Use \(1-\cos t\ge 2t^2/\pi^2\) for \(0\le t\le\pi\) and
\(e^s-1-s\le s^2\) for \(|s|\le.1\).
The segment from \(U_N\) to \(U_N+T=U_n-l\) stays within
\(.011\theta\) of \(\mu\). On disks of radius \(.005\theta\)
along it, \(|J|\le2 |g(\mu)|\) by the same pointwise estimates,
using \(|1-r|\ge.98\theta/\pi\) there and (14) if the choice
of branch changes. Consequently
\[
          |J'|\le400|g(\mu)|/\theta,\qquad
               |J''|\le160000|g(\mu)|/\theta^2 .
\]
Expand at \(U_N\). Keep just the order-\(N\) good event in
the linear term \((T+1/N)J'(U_N)\) to use independence.
The discarded tails and this extension together cost less than
\(|g(\mu)|/n^2\), by Cauchy–Schwarz with the displayed second
moment, the exponential probabilities and the \(m+1\) bound.
Thus the relative change is at most
\[
 \frac{2+7\cdot400/\theta+7\cdot160000/\theta^2}{n^2}\le1/n ,
\]
using \(\mathbb E(T^2/2+|T|/N)\le7/n^2\) for the quadratic
error. This proves (13).

## Contour bounds and radial localization

On \(-9\le\ell\le\ell_0\) the split (11) gives the crude estimate
\[
 |J_m|\le m^4\exp\left(m\max\{\Re F,\ell+\cos\theta-1\}\right)
                 \qquad(\log m>32).                             \tag{15}
\]
Here and below the edge uses the limits in (10). On the
horizontal \(y=L'(q)+s\) of the displaced contour in U, take
the minimizing tilt \(t\in[t_l,1]\) as in (11) there. The real
rate beyond \(\Re F\), before the multiplier, is bounded by the
minimum of
\[
                x(e^s-1)-ts+L(t)-L(x)-(t-x)L'(x) .              \tag{16}
\]
At the right end \(s_e=c-\Re L'(q)=-\log u\). For \(x>0\)
we have \(0\le s_e\le s_0=-\log x\), and at \(s_0\)
testing \(t=1\) gives \(Z(x)\le0\) by \(x\le Q\).
The shape argument of U therefore bounds the entire optimized
rate in (16) by zero. Indeed it increases up to the saddle
on the left and has no interior maximum on \(0<s<s_0\).
For \(x\le0\) it just decreases on the right. At \(Q=1\)
and \(q=1\) only the left part occurs.

On the vertical connector the optimized upper bound is convex
in \(1-\cos\gamma\) for the height \(\gamma\), as proved at
[(13) of U](MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md#convexity-at-the-vertical-connector).
The imaginary allocations are unchanged, and the exponential
term there is now \(\cos(\theta+\gamma)\). At the real end
\(t=1\) gives the bound \(-c+\cos\theta=\ell+\cos\theta-1\).
This proves the rates in (15). The Fourier inversion, contour
shift and integrations are justified by the same frequency
bounds as in U using (6). In detail the row maxima have
frequencies of modulus below 3, the loss beyond \(|w|=5\)
is at least \(.0002(1+|w|-5)\), and
\(\log|B_m(t+iw)/B(q)|\le11+3|t+iw|\).
Before the left tilt freezes the finite horizontal length is
at most \(10+45/16+22\cdot.78+11<60\), using
\(c\le10\) and \(|\Re L'(q)-L'(x)|\le11\).
The left tail costs \(100/m\), the vertical at most \(\pi\).
The frequency integral times \(m/(2\pi)\), these lengths and
\(|B(q)|\le e^{11}\) are covered by \(m^4\).

For \(\ell\ge\ell_0\), compare with the positive real argument
\(e^{\ell_0}\). Put \(\delta=\ell-\ell_0,\ p=\min(1,\delta)\).
At \(U_m\le1-\ell\), \(|r|\le1\), and
\[
 \Re r-\ell-|r|e^{-\delta}+\ell_0
    \le 1-e^{-\delta}-\delta-|r|(1-\cos\theta)
    \le -.3p^2-|r|(1-\cos\theta).
\]
Use (15) at the positive argument, where the maximum is
\(\ell_0\), and enlarge the integration interval to
\(U_m\le1-\ell_0\). This gives
\[
 |J_m|e^{-m\ell}\le m^4 e^{-.3mp^2}.
\]
It also gives \(m^4e^{-2\cdot10^{-6}m\theta^2}+e^{-.00001m}\)
as an alternative bound, splitting off \(|r|<10^{-5}\)
by (3). By (12) and (11), there are no roots here if
\(m\theta^2\ge9\cdot10^{15}\log m\) or
\(m p^2\ge9\cdot10^{15}\log m\).
This again includes \(p=1,\ m\ge10^{14}\log m\).
Indeed \(|B_m(1)d_m H_m|>m^{-1}\) in these cases.

### Quantitative saddle comparison

For \(-9\le\ell<\ell_0\), take \(h=\min(1/4,b)\) and
\(j=\min(h,R)\). The estimates below cover two regimes.
\[
\begin{array}{lll}
 {\rm angular} &p=\theta>0,& \phi\le10^{-6}\theta^2,\\
 {\rm radial} &p=(\ell_0-\ell)/2>0,&\theta\le p/32 .
\end{array}
\]
In each regime, if \(mp^2\ge9\cdot10^{15}\log m\), then
\[
 I_m=e^{-mF}J_m/B(q),\qquad I_*=(1-qA(q))^{-1/2},\qquad
 |I_m-I_*|<.02,\qquad |I_{m+1}-I_m|\le.02/m .                   \tag{17}
\]
Use the square root of U. The comparison of orders in (17)
is at the same \(z\), with the same cutoff.

We check the required margins. In both regimes
\[
 \begin{split}
 h&\ge\sqrt p/90,\qquad h j^2\ge5\cdot10^{-7} p^2,\qquad
                      s_e\ge.05R,\\
 -Z(x)&\ge10^{-8}p^2\quad(x>0),\qquad
              \Re F-\ell+1-\cos\theta\ge.01p^2 .               \tag{18}
 \end{split}
\]
For \(s_e\), use \(u\le.9\) and \(R<1.77\) if applicable.
Otherwise all rows are nonexceptional and the modulus comparison
used at (8) gives \(s_e\ge(2Y/9)(u-x)\). Combine it with
\(s_e\ge1-u\). In the angular case use (7), (9) and
\(p\le320bR\le1280 h R\). Thus \(hR^2\ge p^2/(1280^2 h)\),
and \(h^3\ge p^2/(90^3\sqrt5)\) since \(p\le5\).

In the radial case put \(t=q(|z|),\ b_t=1-P(t),\ D=\ell_0-\ell=2p\).
Then \(x\le u\le t\), and
\[
 D=\int_t^Q \frac{1-P(s)}s\,ds\le-b_t\log t,\qquad
 -Z(t)=\int_t^Q(1-s)\frac{1-P(s)}s\,ds\ge(1-t)D/2.
\]
Use that the weight decreases. Also
\(1-t\ge.6\min(1,D/b_t)\).
By (6) on the circle, \(\phi\le Z(t)+\theta^2/b_t\)
by two angular integrations from the positive ray.
If \(D\le b_t\), then
\(-Z(t)\ge.3D^2/b_t\) and \(b_t^2\ge.6D/24\) by (4).
If \(D>b_t\), then \(1-t> .63,\ b_t>.63/24\),
\(-Z(t)\ge.3 D\), and \(D<10\).
In both cases \(\phi\le-.01D^2\), using \(\theta\le D/64\).
Thus the last line of (18) follows, since \(Z(x)\le Z(t)\)
for \(x>0\). Also \(h\ge\min(.25,b_t)\ge\sqrt p/90\).
For \(D\le b_t\) use \(hR^2\ge(b_t/4)(.6D/b_t)^2\),
and otherwise use \(hR^2\ge(.63/24)\cdot.63^2\).
This proves (18).

We explain the changes to the
[local integral in U](MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md#uniform-errors-through-the-saddle).
With \(a=A(x)\), use its scaled coordinates
\(\lambda=s/\sqrt a,\ k=\sqrt a(w-v)\) and the rectangle
\[
                |\lambda|\le.001j,\qquad |k|\le.01h .
\]
This shortens the horizontal side when the saddle is close
to the upper tilt limit. The straight tilt \(x+\lambda/\sqrt a\)
is available by \(j\le R\) and (18). The exponent bounds (14)
of U hold unchanged, since they use (6), \(1-P(x)\ge h\)
and \(|\lambda|\le.001 h\). At the horizontal boundary the loss
is at least \(.4\cdot10^{-6} h j^2\) by the straight-tilt bound.
For the optimized tilt there, the same loss follows directly from
(16) at the straight tilt, whose quadratic is at most
\(-h\lambda^2/2\) with cubic error at most \(18.35|\lambda|^3\).
Thus (16), its shape and (18) give at least \(10^{-13}p^2\)
loss beyond this boundary, including the vertical by convexity.
Outside the frequency interval with \(\lambda\) still local the
loss is at least \(.2(.009h)^2\) as in U.

The omitted part of the actual integral is consequently below
\(1/m^2\). Use the explicit tail bound of U replacing
\(3\cdot10^{-7}mh^4\) by \(10^{-13}mp^2\ge900\log m\).
Half the quadratic loss suffices for the Gaussian tails.
On the rectangle, with \(mh^4\ge9\cdot10^{15}\log m/90^4\),
the two integrated error bounds of U are
\[
 \frac{125}{\sqrt m\,h^2}+\frac{50}{m\sqrt h}<.02,\qquad
 \frac{1.2(50\cdot4+.9\cdot79)+15}{\sqrt m\,h^2}
                      +\frac{48}{m\sqrt h}<.011 .
\]
The second is for the log-order derivative after scaling
both coordinates by \(1/\sqrt m\). The shortened rectangle is
still independent of order before dilation, and its moving
edge costs less than \(1/m\) by the same losses. The Gaussian
integration and multiplier estimates require no lower bound on
the horizontal width once these tails are discarded.
This proves (17).

It follows from (17) that no root in either regime with
\(mp^2\ge9\cdot10^{15}\log m\) has \(\phi\le-6\log m/m\).
Indeed \(|B(q)|\ge e^{-11}\) by (6) and
\(\sum |r_i|\le45/8\), \(|I_m|\ge1/\sqrt{23}-.02>.18\),
and \(|H_m|\le m+1\).
In particular the radial regime is root-free under this size
condition. In the angular case, whenever
\(m\theta^2\ge10^{16}\log m\), **every** root satisfies
\[
           -1<\ell<\ell_0,\qquad |\phi|<6\log m/m .              \tag{19}
\]
Indeed the upper exterior has already been excluded.
If \(\phi\ge6\log m/m\), then necessarily \(\ell>-1\)
since \(\phi\le\ell+e^\ell\) by radial integration in (5).
Now (15) contradicts (12), (11). The remaining radii satisfy
the angular hypothesis of (17), which rules out the negative
tail, and \(\phi\le\ell+e^\ell\) again gives the lower radius.

## Comparing the two roots

Suppose \(n\theta^2\ge10^{16}\log n\) and that both orders
\(n,N=n+1\) have a root on this ray. Use the upper half-plane
by conjugation. Along the log-radius segment joining the roots,
(19) gives \(|\phi|\le6\log n/n\) by monotonicity.
Thus (7) holds there and
\[
 |\ell_N-\ell_n|\le \frac{84\log n}{n\theta}<10^{-12}\theta ,
                                                                    \tag{20}
\]
since \(\partial_\ell\phi=R\ge\theta/7\).

### Freezing the split for differentiation

Fix the cutoff \(c=1-\ell_n\) throughout the segment.
At each point consider the log-coordinate disk of radius
\[
                           d=10^{-10}\theta^2/R .
\]
This stays in \(\ell<\ell_0\) and the angular regime.
In detail, along any radius of this disk stop if \(b\) drops
to half its initial value or the real edge \(\ell_0\) is reached.
Until then the change in \(q\) is at most \(4d/b\) by (6),
less than \(.00005R\) by (7). The function \(b\) is
17-Lipschitz in \(x\), using \(b=1\) for \(x\le0\), so its
stopping condition is impossible by \(R\le24b\).
Also \(|1-q|\le3R\) throughout this displacement using (7)
at the center. Hence the change of \(\phi\) is at most \(3Rd\).
The absolute principal angle \(\theta'\) changes by at most
\(d\le7\cdot10^{-10}\theta\). Thus (10) precludes the other
stopping condition and throughout the disk
\[
          |\phi|<10^{-8}(\theta')^2,\qquad
                   m(\theta')^2\ge9\cdot10^{15}\log m
                            \quad(m=n,N).
\]
Here \(\ell>-1\) again follows from the bound on \(\phi\).

On these disks the cutoff shift from the natural value is
at most \(10^{-8}\theta'\) by (20). The change in \(H_m\)
is an average of \(D_m\) only where
\(|\log|r||\le10^{-8}\theta'\), so (14) bounds it by
\(3\sqrt m\exp(-.1m(\theta')^2)\).
By (11) the change in \(I_m\) is bounded by the same quantity
times \(e^{m\phi}|B_m(1)d_m/B(q)|\).
Both changes are below \(m^{-3}\). This permits the use of
(12) and (17) with the fixed cutoff, allowing these extra
errors. In particular both terms are analytic and nonzero
on each disk.

Define, now with the fixed cutoff,
\[
 K_m=\log B(q)+\log I_m-\log B_m(1)-\log d_m-\log H_m,\qquad
 F_m=F+K_m/m.
\]
Use the logs of U for \(B,I_*\) and take \(\log I_m\) by
comparison with \(I_*\). For the endpoint use the principal
log of \(1-e^{1-\mu}/z\), with a minus sign, and (12).
The disks avoid the positive ray, so these branches are
consistent through the negative ray. By (6), (12) and (17),
\[
             |K_m|\le5\log m,\qquad |\Im K_m|\le20 .
\]
Indeed \(|\log B(q)|\le11,\ |\log B_m(1)|\le4\),
\(|\log d_m|\le 2+\tfrac12\log m\). The argument of \(I_*\)
has modulus at most \(\pi/2\) by the two right half-plane
factors \(A(q)\) and \(1/A(q)-q\). Its modulus is between
\(1/\sqrt{23}\) and \(\sqrt{2/b}\).
Use (7) at the evaluation point and \(\pi/\theta'\le\sqrt m\).
At the order-\(n\) root, where the natural cutoff is unchanged,
\[
               |K_N-K_n|\le4/n .                                \tag{21}
\]
Use (13), (17), the bound \(20/m^2\) on the order derivative
of \(R_m(1)\), and \(|\log(d_N/d_n)|\le1/(2n)\).
On the segment Cauchy's estimate gives
\[
                  |\dot F_m-q|\le\frac{5\log m}{md}<.001 R .
\]

### The phase margin

At the respective roots (11) gives
\(e^{m F_m(z)}=-z^m\), so the real equations are
\(\ell_m=\Re F_m\), and \(m(\theta-\Im F_m)\) is an odd
multiple of \(\pi\). Compare first at \(z_n\).
By (21),
\[
 \left|\ell_n-\Re F_N(z_n)\right|
              \le \frac{4+5\log n}{nN}.
\]
On the intervening segment the real equation for order \(N\)
has derivative at least \(.999R\), while
\(|\Im\dot F_N|\le 3R\) by (7). Thus the change in
\(N\Im F_N\) there is at most \(4(4+5\log n)/n\).

It remains to check the phase of \(F(z_n)\) alone.
Integrate \(x=\partial_\theta\Im F\) on the circle at
\(\ell_n\) from angle zero. On the last half
\(\theta/2\le t\le\theta\), \(\phi(\ell_n,t)\le\phi(\ell_n,\theta)\)
since \(v\ge0\), so (7) gives \(R\ge t/7\).
Since \(x>-.77\), \(1-|x|\ge R/8\) on the entire circle.
Consequently
\[
 \theta-|\Im F(z_n)|\ge\int_{\theta/2}^{\theta}\frac{t}{56}\,dt
                         >.006\theta^2 .
\]
The two odd multiples of \(\pi\) therefore differ by
\(\theta-\Im F(z_n)\) up to an error at most
\[
            \frac4n+\frac{4(4+5\log n)}n<.001\theta^2 .
\]
This difference lies strictly between zero and \(2\pi\),
a contradiction.

Thus \(\theta<w_n\). For the radii, if
\(\ell_0-\ell_m\ge64w_n\), then the radial regime of (17)
applies with \(p\ge32 w_n\), which is impossible.
If \(\ell_m-\ell_0\ge w_n\) and \(w_n\le1\), use the upper
exterior estimate. For \(1<w_n<9\) we still have
\(m>10^{14}\log m\) at both orders and the same contradiction
with \(p=1\). For \(w_n\ge9\) the annulus already gives the
upper bound. This proves (1). At a common physical root
\[
           \ell_N-\ell_n=\Delta\log(1+1/n).
\]
Since \(\log(1+1/n)\ge1/N\), (1) gives (2).

## Checks and residual

Run the [scalar checker](verify_multivariate_private_one_moving_cutoff.py)
using CPython 3.12.3 with python-flint 0.9.0, once without
arguments (160 bits), then with argument 128 (288 bits).
It checks the constants in the two crossing tests, the real
and angular margins, the shortened saddle rectangle, the
coupling and phase bounds. The contour and simultaneous
root arguments are analytic. The [residual implication](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
retains the restrictions of (1) and (2) together with the
supercritical exclusion of U. In particular these estimates
alone do not compare the innermost roots in the transition
where the saddle meets the endpoint.
