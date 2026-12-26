# Mixed limiting velocities for one private unit

Delete equal rows, orient the single private row as \((1,0)\)
and write \((a_i,b_i)\) for the remaining positive integer pairs.
Set \(d_i=b_i-a_i\) and
\[
 S=\sum_i d_i^2/\max(a_i,b_i),\quad X=\max_i |d_i|/\max(a_i,b_i),
 \qquad Q_m(z)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{z^k}{k!}.
\]
An empty maximum is zero.

**Theorem.** In any finite dimension, if \(S\le3/8\), then
\(Q_n,Q_{n+1}\) have disjoint root arguments for every positive
integer \(n\). All roots at orders \(m\ge14\) are simple. Thus
SFC(2) holds on these supports over any characteristic-zero field,
by rational Bézout identities.

The [factor law theorem](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md),
called the previous proof below, covers \(S\le17/50\) and
additional ranges under bounds on \(X\). Its single increasing
factor comparison used a Möbius map. Here we retain **all** the
factors in a single inverse function. An alternating contribution
from any increasing row becomes coefficientwise positive after
inversion, even with arbitrarily many decreasing rows present.
The shared rows \((3,2),(24,25)\), for instance, give
\(S=28/75,\ X=1/3\), within the new range.
[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
handles special two-variable binomials and does not give the
mixed comparison.

## The inverse and the limiting velocity

For each shared row let \(D=|d_i|,\ \sigma=\operatorname{sign}d_i\)
and take \(D\) copies of the factor with mass \(x=D/\max(a_i,b_i)\)
and parameter \(\beta=D/a_i\). Thus \(\sum x=S\), and \(\beta\)
is \(B_x=x/(1-x)\) for increasing rows and \(x\) for decreasing
rows. Throughout this section the mesh is zero and all factors
move at the same time \(0\le t\le1\). Put
\[
 G(z)=\prod\left(\frac{1+\sigma t\beta z}{1+\sigma t\beta}\right)^\sigma,
 \quad f(z)=\sum\frac{\beta z}{1+\sigma t\beta z},
 \quad \mu=G'(1)=t f(1).
\]
Here primes on functions of \(z\) denote spatial derivatives.
Define \(\phi(u)=uG(\phi(u))\) by the branch at zero and set
\[
 F_t(u)=\int_0^1 f(1-s+s\phi(u))\,ds .
\]
The mesh-zero model for the logarithmic velocity is \(f(1)-F_t(u)\).
Indeed in (3) of the previous proof \(Z_j=\phi^j\) solves the
zero-mesh recurrence and \(Y_{j+1}=\sum_{i=0}^j\phi^i\).
The integral of \((1-s+s\phi)^j\) is \(Y_{j+1}/(j+1)\).
Expanding \(f\) now gives (8) there at zero mesh whenever
\(t\beta<1\) for every factor and \(|\phi|\le1\). These conditions
hold in our finite-order application. At larger parameters we
use the integral itself.

**Lemma.** For any finite list of factors as above, the Taylor
coefficients of \(F_t\) are nonnegative. For \(\mu<1\),
\[
 \max_{|u|\le1}|F_t'(u)|=\max_{|u|\le1}|uF_t'(u)|
     =\frac{\dot\mu(t)}{2(1-\mu(t))},\qquad
 \int_0^t\max_{|u|\le1}|F_s'(u)|\,ds=-\tfrac12\log(1-\mu(t)).       \tag{1}
\]

Here are also the analytic domains used later. The function
\(zG'(z)/G(z)=t f(z)\) increases on the positive interval up
to one, strictly unless \(G=1\). Take \(q=1\) if \(\mu\le1\),
and otherwise the unique \(q\in(0,1)\) with \(t f(q)=1\).
Write \(\mathcal R=q/G(q)\). The function \(z/G(z)\) increases
on \([0,q]\) and takes its maximum on \([0,1]\) at \(q\).
For \(|u|<\mathcal R\), Rouché on \(|z|=q\) gives one simple
solution in the disk, since \(G\) is analytic past it with
nonnegative coefficients. For \(\mu<1\) we may enlarge this
circle slightly and get analyticity past \(|u|=1\), with
\(\phi(1)=1\). In general \(\phi\) has nonnegative coefficients
by iteration at zero. Its radial limit at \(\mathcal R\) is \(q\)
by the increasing real inverse. Thus its series converges
absolutely and uniformly on the closed disk. Inside, \(\phi\)
is injective since \(G(\phi)\ne0\) and \(u=\phi/G(\phi)\).
It sends the upper half to the upper half by conjugation,
injectivity and \(\phi'(0)>0\). The segment from 1 to \(\phi\)
avoids the poles of \(f\). For real negative arguments this
uses that \(\phi\) cannot cross a negative zero of \(G\).
This also proves analyticity of the integral on the open disk.

Use [Gessel, Lagrange Inversion, Theorem 2.1.1, (2.1.1)](https://arxiv.org/html/1609.05988v1)
over the real formal series with \(G(0)>0\). Explicitly, for
\(k\ge1\),
\[
 [u^k]h(\phi(u))=\frac1k[z^{k-1}]h'(z)G(z)^k .
\]
Indeed take the residue of \(u^{-k}d h(\phi(u))\) and change
variable to \(z=\phi(u)\). Apply this to each summand of
\(h(z)=f(1-s+sz)\). For a decreasing factor the derivative
already has nonnegative coefficients. For an increasing one
put \(a=t\beta,\ c=as/(1+a(1-s))\le a\). Apart from a
nonnegative scalar, its derivative times its own factor of
\(G^k\) is
\[
 \frac{(1+az)^k}{(1+cz)^2}
  =\sum_{l=0}^k {k\choose l}(a-c)^l z^l(1+cz)^{k-l-2}.
\]
Through degree \(k-1\) all coefficients are nonnegative, since
for \(l=k-1\) only the constant of the last power enters.
The other factors preserve these signs. Integrating gives the
claim, including the nonnegative constant by inspection.
When \(\mu<1\), \(\phi'(1)=1/(1-\mu)\) and
\(f'(1)=\sum\beta/(1+\sigma t\beta)^2=\dot\mu\). Evaluation
at 1 gives (1), including its time integral since \(\mu(0)=0\).

## A phase comparison without a curvature restriction

This section concerns the limiting model. The estimates for
actual factorial moments begin in the next section.

**Proposition.** For every factor list, including \(\mu\ge1\),
the following phase has a unique zero-real-part radius on
each ray of the closed disk \(0<|u|\le\mathcal R\).
Writing \(w=\phi(u)\), use
\[
 \mathcal P_t(u)=\int_1^w (1-z)
                  \left(\frac1z-\frac{G'(z)}{G(z)}\right)dz,
 \qquad \partial_{\log u}\mathcal P_t=1-w.                       \tag{2}
\]
Start along the positive real axis and continue with the
argument of \(u\). Equivalently use
\(\log u+C_t-\sum_{j\ge1}[u^j]\phi(u)\,u^j/j\), where the
coefficient is taken before multiplication by \(u^j\) and
\(C_t\) is fixed on the positive ray by the integral. The
series part extends continuously to the boundary. Along the
zero-real-part curve the argument \(\theta\) increases by at
least half the increase in phase \(\psi=\Im\mathcal P_t\).
At fixed phase in \(0<\psi<2\pi\), the logarithmic velocity
is exactly \(f(1)-F_t\).

Indeed the real part increases strictly from minus infinity
with radius in the open disk, by (2). Its minimum on the
boundary is at the positive point by coefficient positivity,
strictly so since \([u]\phi>0\). At that point the value is
zero for \(q=1\). For \(q<1\), integration by parts gives
\[
 (1-q)\log\mathcal R-\int_q^1\log(z/G(z))\,dz>0
\]
by strict maximality at \(q\). Thus the radius exists, varies
continuously, and lies in the open disk away from the positive
ray. The lifted phase starts at zero and ends at \(2\pi\).
On the curve,
\[
 \frac{d\theta}{d\psi}=\Re\frac1{1-w}\ge\frac12
\]
since \(|w|<1\) in the interior. Finally,
\(\partial_t\log G(z)=f(z)-f(1)\). Differentiating (2) at
fixed \(u\), the endpoint term cancels the boundary term from
integration by parts, giving
\[
 \partial_t\mathcal P_t(u)=-\int_1^w(f(z)-f(1))\,dz
                         =(1-w)(F_t(u)-f(1)).
\]
These identities hold first on the positive interval, then
by analytic continuation. The implicit differentiation is
valid even at a time with \(\mu=1\) for nonzero phase, since
the root of the inverse equation is simple there and the
curve is inside the disk. This proves the proposition.
For example at \(t=0\) one recovers
\(\mathcal P_0(u)=\log u+1-u\).

There is a useful necessary test for **actual** equal angles.
Independently rescale the two root sets by positive constants to
lie inside this disk. On a common upper ray \(0<\theta<\pi\)
write \(\Delta\mathcal P=\Delta A+i\Delta\psi\) for their
difference in (2), using the same argument lift. Then
\[
 \Delta A\,\Delta\psi\le0,\qquad
 |\Delta\psi|\le\cot(\theta/2)|\Delta A| .                       \tag{3}
\]
In fact \(\theta\le\arg w<\pi\). Each increasing factor adds a
nonnegative argument to \(\theta\) in \(w=uG(w)\), and each
reciprocal decreasing factor does too. The continuous sum has
no wrap by continuation along the ray from zero. Thus
\(\Im w/(1-\Re w)\le\cot(\theta/2)\). Integrate (2) in
log radius to obtain (3). The negative ray is covered by
continuity.

### A bound independent of angle on the inner side

For this integer factor list, (3) improves to
\[
           |\Delta\psi|\le|\Delta A|
           \quad\text{if both real parts are nonpositive}.         \tag{3a}
\]
To see this we show \(|\Im w|<1-\Re w\) whenever
\(\Re\mathcal P_t(u)\le0\) in the open disk. Work in the upper
half. The first possible crossing in the \(w\)-plane lies on
\(w=1-b+ib,\ 0<b<1\), since \(|w|<q\le1\). On each open
interval of this line in the image of \(\phi\), let
\(\rho=|w|\) and write \(a=t\beta\) factor by factor. We have
\(\sum a\rho/(1+\sigma a\rho)=t f(\rho)\le1\).
Every increasing factor satisfies \(a\rho\le1\). For gap one
this uses \(\beta=1/a_i\le1\). For larger gaps there are at
least two identical copies, so each contributes at most \(1/2\).
Consequently
\[
 \sum_{\rm inc}\frac{(a\rho)^2}{|1+aw|^2}<1
\]
since \(1+(a\rho)^2\ge a\rho(1+a\rho)\) and \(\Re w>0\).
The phase on the line has derivative
\[
 \frac{d}{db}\Re\mathcal P_t(w/G(w))
 =-2b\Im(1/w-G'(w)/G(w))
 =2b^2\left(\rho^{-2}-\sum_{\rm inc}\frac{a^2}{|1+aw|^2}
                   +\sum_{\rm dec}\frac{a^2}{|1-aw|^2}\right)>0 .
\]
At the left endpoint of each such interval the inverse argument
is on \(|u|=\mathcal R\). Indeed \(w/G(w)\) is continuous there
and a limit in the open disk would give an interior image point
by continuity and openness, also impossible at \(w=1\).
The boundary real part is nonnegative as proved above. Thus
the line has strictly positive real phase throughout its
interior image intervals. Following any ray from zero up to
nonpositive real phase cannot cross it, by radial monotonicity.
Conjugation proves the lower half. Integrating (2) now gives
(3a) even arbitrarily close to the positive ray.

For instance, take any two roots at orders \(n,N=n+1\)
scaled into the open disk with nonpositive real phases.
Write \(A_m+i\psi_m\) for their phases on upper arguments
including \(\pi\), \(e_m=m\psi_m-(2k_m+1)\pi\) with arbitrary
integer labels, and \(E=N e_n-n e_N\). A sufficient test for
distinct arguments is
\[
 \max\big(|E|,\ |E+nN(A_n-A_N)|\big)<\pi .                       \tag{3b}
\]
Indeed for a common angle, \(nN(\psi_n-\psi_N)\) lies between
zero and \(-nN(A_n-A_N)\) by (3) and (3a), and differs from
\(E\) by an odd multiple of \(\pi\). This contradicts (3b).
The test allows correlated errors at adjacent orders. No
quantization assumption on the actual roots is made.

Phase spacing on the model curve alone does not
prove separation of the finite roots. Applying (3) beyond the
bounds below would require control of both the real displacement
and phase errors at consecutive orders.

## Starting gaps for the finite-order argument

For \(X\le1/6\) use the previous proof. For \(n<14\) use its
[short-order inputs](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#starting-gaps)
as in its introduction. Now take \(X>1/6,\ S\le3/8,\ n\ge14\),
\(N=n+1,\ m=n,N,\ h=1/m,\ \epsilon=1/(nN)\).
Choose a shared row attaining \(X\). Write \(d\) for its
larger exponent and \(D\) for its absolute gap. Since
\(DX\le3/8\), the possibilities are exactly
\[
 (d,D)=(3,1),(4,1),(5,1),(11,2).
\]
In the last case \(4/d\le3/8\) and \(2/d>1/6\) force \(d=11\).

Use [the exact finite factors](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#the-exact-factors)
of the previous proof. In \(G\) replace each \(\beta\) by
\(D/(a_i+\sigma\ell h)\) with \(\ell=1,\ldots,D\) for increasing
rows and \(0,\ldots,D-1\) for decreasing rows, using that row's
own \(D\). Write \(G_h\) for this product. If \(n<256\), hold
the chosen row at time 1, starting from that row alone.
Otherwise move all factors, starting from \(E_m(mu)\).
In both cases
\[
 (j+1)p_{j+1}=mp_jG_h(jh),\quad p_m=1 ,
\]
and the final polynomial has the arguments of \(Q_m\) by the
coefficient ratios.

**Lemma.** For starting roots \(u,v\) of orders \(n,N\), and
\(l=|\log(|u|/|v|)|\), smaller angular distance \(\delta\),
we have
\[
 \delta>k\sqrt{l^2+\delta^2}+b\epsilon.                          \tag{4}
\]

| Starting family and orders | \(k\) | \(b\) |
| --- | --- | --- |
| Any of the eight single-row families, \(14\le n<256\) | .32 | 4.2 |
| Sections, \(n\ge256\), for \(d=3\) decreasing | .41 | 1.6 |
| Sections, \(n\ge256\), for \(d=3\) increasing | .30 | 4 |
| Sections, \(n\ge256\), otherwise | .37 | 3.5 |

The [anchored gap checker](verify_multivariate_private_one_anchored_gaps.py)
uses the normalized recurrence with \(p_0=1\), isolates all
\(m\) roots at each order and applies the chord test of the
previous proof. For instance, for a decreasing anchor the
successive factor ratios in \(G_h(jh)\) are
\(((d-D)m-\ell)/(dm-\ell-Dj)\). The last line of the table
is the previous section gap. We give details of both new
unbounded comparisons.

Use the [stronger radial estimate](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#a-stronger-radial-estimate-at-unbounded-orders)
with slope \(w=.465\) in place of .43. Indeed for both choices
\(k\sqrt{1+w^2}+b/150<w\). If (4) fails then
\(\delta<wl\) for \(l\ge150/n^2\), and
\(\delta<150w/n^2\) otherwise. In the first range the same
path argument applies. With \(a=1-\Re z,\ B=|\Im z|\), for
\(B\ge wa\) retain \(a\ge1-|z|+B^2/2\) and minimize
\(1-ws+.77s^2/\sqrt n\) at \(s=1.81\) on \([0,1.81]\).
For \(B<wa\) use
\((1-w^2-.29(1+w^2))/(1-.29^2)>.4\), sufficient since
\(1-1.81w+.77(1.81)^2/16<.4\).
Thus for \(s_0=\sqrt{l^2+\delta^2},\ D_*=N-nu/v\),
\[
 ns_0\le\sqrt{1+w^2}\max\left(\frac{150}n,
 \frac{1.29\cdot2.7\sqrt{N/n}}{(1-1.81w)\sqrt n+.77(1.81)^2}
 \right)<.77,\qquad |D_*-1|<.78 .
\]
Here \(s_0<.004\), so \(ns_0\le e^{s_0}|D_*-1|\) by the same
exponential series estimate. Consequently
\[
 |\Im D_*|\le1.005(1.005k|D_*-1|+b/n)<.34 .
\]

For clarity the changes to the
[short integral](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#the-short-integral)
are as follows. In \(1=\int_0^{D_*}(1-t/N)^n e^{vt}\,dt\)
put \(X_*=\Re D_*\in(0,1.8)\). If \(\Re v\le0\) the horizontal
then vertical path gives at most
\((1-e^{-.996X_*})/.996+.34 e^{.35-.996X_*}<1\),
using \(.34+n(.34)^2/(2(N-1.8)^2)<.35\). Hence \(r=|v|>.36\)
and \(\theta=|\arg v|<\pi/2\).
On the straight segment,
\[
 |n\log(1-t/N)+t|\le N^{-1}
 ((1+.34^2)/2+1.8^2/(2N)+1.8^3/(3(N-1.8)))<.58/N .
\]
Indeed \(|t(2-t)|\le1+.34^2\) for \(0\le\Re t\le2\)
by squaring. Replacing the integrand by \(e^{-(1-v)t}\)
costs at most \(1.8 e^{.34+.58/N}.58/N<1.49/n\).
Taking the log as in the short integral gives
\[
 D_0=-\log(v)/(1-v),\qquad |D_*-D_0|\le1.58/(nr).
\]
The cost multiplier is at most \(1/(1-2(1.49)/(.36n))\)
and \(|\Im((1-v)D_*)|\le1.8+.34\), avoiding any branch change.

Use \(|\Im D_0|\ge\max(r\sin\theta/2,k_0|D_0-1|)\) from
the same argument. In the first interval use the ratio bound
\(\max(1,(1-r^2)/(2r\sin\theta))\) for
\(|\Re(D_0-1)|/|\Im D_0|\), in the others
\((1+r)/(2\sqrt r\cos(\theta/2))\).
The radius bounds use \((1-r)^2\le r\theta^2\).

| \(\theta\) | lower \(r\) | \(k_0\) |
| --- | --- | --- |
| \([1.2,\pi/2)\) | .36 | .60 |
| \([.8,1.2)\) | .36 | .58 |
| \([.5,.8)\) | .45 | .64 |
| \([.25,.5)\) | .60 | .67 |
| \([.2,.25)\) | .75 | .68 |
| \((0,.2)\) | .81 | .69 |

Put \(p=k+.01,\ q=b+.05\). The bound on \(\Im D_*\)
implies
\[
 (1-p/k_0)nr\sin\theta/2\le (1+p)1.58/r+q .
\]
Each line contradicts this already at \(n=256\), using
\(\sin\theta>.99\cdot2.15/\sqrt n\) in the last line by the
previous proof. This proves (4).

## Finite mesh bounds

Here and below numbered equations in the previous proof are
prefixed by F. We use its [probability operators](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#keeping-the-first-tail-probability)
and [positive comparisons](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#positive-comparisons)
F(2) through F(7). The following specifies the complete choice
of bounds. The index \(d\) labels the selected row even when all
rows move. Use \(H=1/\min(n,256)\),
\[
 x_0=1/\min(d,5),\quad s=3/8-x_0,\quad\mathcal X=(x_0,s),
 \quad U=e^{BH},\qquad
 B=\begin{cases}
 \sum_{\mathcal X} B_x & d=3,4,\\
 \sum_{\mathcal X} x/(1-(1+H)x) & d=5,11 .
 \end{cases}
\]
For \(d=3,4,5\) the residual mass is at most \(s\). For \(d=11\)
both masses \(2/11\) and the residual of at most \(1/88\)
are covered together by weak majorization by \((1/5,7/40)\).
The same list suffices for \(d=5,11\) when all factors move.
In the first two cases any residual decreasing row with
\(D\ge2\) has individual mass at most \(s/2\), hence its
exceptional denominator \(1-(1+H)x\) is at least \(1-s\).
This gives the stated \(B\) for the root radius and boundary.
For the derivative bound on \(b=\beta/(1+\sigma t_i\beta w)\)
of the previous proof one still has \(HB_x\le1/(3D)\) since
\(Dx\le3/8,\ x\le1/3,\ H\le1/14\).

For a time box ending at \(\tau\) use \(\tau_*=1\) at
\(n<256\), \(\tau_*=\tau\) otherwise. Write
\(v_t(x)=tx/(1-(1-t+H)x)\). Use the two parameters below,
geometric except for the indicated Bernoulli.

| Case | First | Second |
| --- | --- | --- |
| \(d=3,4\) increasing | Bernoulli \(\tau_* /(d-1+\tau_*)\) | \(v_\tau(s)\) |
| \(d=3,4\) decreasing | \(\tau_*/d\) | \(v_\tau(s)\) |
| \(d=5\) | \(v_{\tau_*}(1/5)\) | \(v_\tau(s)\) |
| \(d=11\) | \(v_{\tau_*}(1/5)\) | \(v_{\tau_*}(s)\) |

Take \(a,p,\lambda,g,A,\mathcal G\) as in F(2), using
\(p=a/2\) in the Bernoulli case. The checker verifies \(p\)
dominates the second parameter then. In the other cases use
the second-tail to first-tail ratio. The same stochastic
transfer applies since the two parameters sum to less than
one and the untransferred geometric parameters on any pair
have sum at most \((3/8)/(1-(1+H)/3)<1\).
In F(5) use \(F=\tau_*\sum B_x^2,\ B'=\max B_x\) on
\(\mathcal X\), omitting the first mass from these two bounds
only for \(d=3,4\) decreasing.

Use [the modulus and boundary construction](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#the-recurrence-with-several-modulus-ranges)
with \(q=\tau_*B\). The entries below are upper radius and
cutoff fraction, with \(K=n+1\) on the first interval and
\(K=\lceil cn\rceil\) on the others.

| Case | \(n\) | \((u_*,c)\) |
| --- | --- | --- |
| \(d=3\) decreasing | 14–30 | \((.48,1),(.68,.60),(.89,.35),(U,.22)\) |
| same | 31–65 | \((.46,1),(.67,.60),(.84,.40),(U,.19)\) |
| same | 66–120 | \((.43,1),(.63,.60),(.80,.38),(.91,.25),(U,.14)\) |
| same | 121 and above | \((.37,1),(.55,.60),(.7,.40),(.8,.29),(.9,.18),(.95,.14),(U,.10)\) |
| all others | 14–65 | \((.45,1),(.68,.60),(.84,.40),(U,.25)\) |
| all others | 66 and above | \((.40,1),(.60,.60),(.80,.36),(.90,.23),(U,.14)\) |

For \(n\ge256\) take \(J=24,\ r=1.35,\ R=1.42\).
Thus \(J<K\) and the uniform boundary estimate computed with
index 33 is multiplied by \(r^{24-33}\). In the
[elimination](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#reproducing-the-elimination)
replace \(10(f_{J+1}+1)\) by \(1.1(f_{J+1}+.25)\) in the
added slack. The tail inequality is checked after this change.
All other choices in F(3) through F(7) are unchanged, including
the maximum over larger intervals for the second member of a
pair. This proves simplicity throughout the motion and gives
\[
 |Z_j|\le y_j,\quad Z_j(u)-Z_j(v)=(u-v)U_j+\epsilon H_j,
 \qquad |U_j|\le z^u_j,\quad |H_j|\le z^h_j .                    \tag{5}
\]
Here \(u\) is the smaller-modulus member, and \(U_j\) is
specifically the solution of F(7), zero from \(K\) on.

Apply [the cancellations in F(8) and F(9)](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#velocity-cancellations)
for the mesh cost \(v_h\) in
\[
 |V(u)-V(v)|\le v_u|u-v|+v_h\epsilon,\qquad V(u)=\dot u/u .
\]
For \(n<256\) use F(9) for both costs on the single residual
mass \(s\), or \(1/88\) when \(d=11\). Only the residual moves.
For \(n\ge256\) use F(9) for \(v_h\) on both masses, with
the distinguished sign refinements for the first mass when
\(d=3,4\). The geometric tail estimate after index 96 is
unchanged. We replace the entire \(v_u\) bound in these
unbounded cases.

## Error in the limiting divided difference

Suppose \(n\ge256\). Write \(S_+\) for forward shift, \(W_h\)
for that shift plus diagonal \(\min(jh,1)\), and \(W\) for the
comparison shift plus capped diagonal in F(4). Use the actual
mesh-zero \(G\) in (1). Its mean at any time \(t\) is bounded by
\[
 \bar\mu(t)=
 \begin{cases}
 t/(d-1+t)+tB_s & d=3,4\text{ increasing},\\
 t(B_{x_0}+B_s) & \text{otherwise}.
 \end{cases}
\]
Indeed each factor contributes at most \(t B_x\), and the
first term in the first case is exact. In particular
\(\bar\mu(1)<2/3\), so \(|\phi'|<3\) on the unit disk by
coefficient positivity.

Write \(\zeta=z^u,\ P=\operatorname{diag}(j),\
A=(I-pW)^{-1}\), and use
\[
 \mathcal T=(1-\lambda)I+\lambda g(I-pS_+)^{-1},
 \qquad
 \mathcal E(z)=(U-1)\mathcal T z+
 UH\lambda g\left[F A z+p B' A W A z+p A P A z\right].           \tag{6}
\]
Here \(F\) without a time subscript is the coefficient bound
from F(5). With \((b,z)=(Z(v),y)\) at the second mesh or
\(((U_i)_i,\zeta)\) at the first,
\[
 |U G_h(W_h)b-G(S_+)b|\le\mathcal E(z)
\]
entrywise. Indeed charge \(U-1\) at mesh zero. The change of
coefficients of the series costs at most \(H\) times the
constant and slope bounds of F(5), with the powers fixed at
the actual mesh. For the powers themselves use
\[
 W_h^i-S_+^i=\sum_{l=0}^{i-1} S_+^l(W_h-S_+) W_h^{i-1-l}.
\]
The middle diagonal is at most \(HP\) everywhere. The actual
powers on the right are bounded by \(W^{i-1-l}z\), also past
the cutoff by the direct boundary estimate for \(Z(v)\) and
the zero continuation for \(U_i\). The left shifts cost at
most \(W^l\) on these nonnegative bounds. Summing with the
probability law as in F(5) gives the last term of (6).
When calculating \(P A z\) past \(J\), increase the geometric
ratio from \(r\) to \(R\) for \(y\) and from \(R\) to 1.49
for \(\zeta\). Each new ratio exceeds the old one times
\(1+1/J\).

Let \(S_j(z)=\sum_{i=0}^j z_i\). Construct nondecreasing
bounds \(d_j^*,e_j^*\) with initial values zero by
\[
 \begin{split}
 d^*_{j+1}&=(\mathcal T d^*)_j+\mathcal E(y)_j+H S_j(y),\\
 e^*_{j+1}&=(\mathcal T e^*)_j+
       (\mathcal E(y)+\mathcal T d^*)_j/U+
       \mathcal E(\zeta)_j+H S_j(\zeta) .
 \end{split}                                                     \tag{7}
\]
Use \(0\le j<J\), adding \(y_J+1\) and \(\zeta_J+3J\)
respectively on the right at \(j=J-1\). Continue at ratios
\(r,R\) respectively. The checker solves these equations by
the same backward substitution as F(4) with zero mesh and
unit radius, testing monotonicity and the terminal lower bounds.

Put \(w_z=\phi(z/U)\). Then
\[
 |Z_j(v)-w_v^j|\le d_j^*,\qquad
 \left|U_j-\frac{w_u^j-w_v^j}{u-v}\right|\le e_j^* .              \tag{8}
\]
On the diagonal use derivatives. For \(j\ge J\) the crude
bounds \(y_j+1,\ \zeta_j+3j\) suffice. At earlier indices
subtract \(w_v^{j+1}=(v/U)(G(S_+)w_v^\bullet)_j\) from
F(3). The error satisfies the first comparison in (7), with
\(G(S_+)\) on the unknown absolute errors, by (6) and
\(|v|\le U\). For the second, the divided difference satisfies
a recurrence with source \(G(S_+)w_v^\bullet/U\) and operator
\((u/U)G(S_+)\). Subtract this from F(7). The source difference
is bounded by \((\mathcal E(y)+\mathcal T d^*)/U\), proving
the second comparison. In either step \(G(S_+)\) is positive
and dominated by \(\mathcal T\) on nondecreasing bounds.
To justify comparison despite the forward shifts, add the
least multiple of \(R^j\) to the proposed bound that covers
the errors. A positive multiple has a contact before \(J\),
impossible since \(G(R)\le1-\lambda+\lambda g/(1-pR)<R\)
by the checker. This proves (8).

For each mass set
\[
 A_j=B_x(\tau B_x)^{j-1},\qquad
 C_j^*=A_j,\qquad L_j=B_x(j+\tau j(j+1)/2).
\]
For the first mass with \(d=3,4\) decreasing replace the
last two quantities by
\[
 C_j^*=\tau^{j-1}\prod_{i=1}^j\frac{x}{1-x\tau iH},
 \qquad L_j=B_x\tau j(j+1)/2 .
\]
Use the following error per mass, summed on \(\mathcal X\)
and then maximized over the modulus intervals to give \(E\):
\[
 \sum_{j=1}^{J-1}\frac{C_j^*}{j+1}
 \left[S_j(e^*)+H\left(\frac{j(2j+1)}6+L_j\right)S_j(\zeta)\right]
 + A_J(\zeta_J+3J)\frac R{1-\tau B_x R}.                         \tag{9}
\]
Indeed in F(8) retain the terms multiplying \(U_i\) in (5).
Replace the actual mesh weights and coefficients by their
zero-mesh values on this sequence, then use (8). The mesh
weights cost at most \(Hj(2j+1)S_j(\zeta)/6\) by opposite
monotonicity as in F(9), and the coefficient derivative is
bounded by \(C_j^*L_j\) by differentiating the product.
The first decreasing factor has \(\ell=0\) in the indicated
cases. From \(J\) onwards the actual and limiting sums together
cost at most \(\sum_{j\ge J}A_j(\zeta_j+3j)\), covered by
the last term. All undistinguished costs admit the same mass
transfer by their nonnegative power series.

The limiting sum obtained this way is exactly the divided
difference of \(F_t(u/U)\) and \(F_t(v/U)\) in \(u,v\).
The sign in the velocity is immaterial for its modulus.
In particular we may take
\[
 Uv_u=\frac{\dot\mu(t)}{2(1-\mu(t))}+UE .                        \tag{10}
\]
Keeping the actual \(\mu\) here matters. We upper bound the
integral by (1) before replacing \(\mu\) by \(\bar\mu\).

## Integration and replay

Use the [logarithmic integration argument](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#integrating-logarithmic-differences).
Put \(L(t)=\int_0^t Uv_u,\ M=\int_0^1 e^{L(t)}v_h(t)\,dt\).
Take 128 equal time boxes when \(n\ge256\). At each right
endpoint \(\tau\) use the upper bound
\[
 L(\tau)\le-\tfrac12\log(1-\bar\mu(\tau))+
             \sum_{\text{boxes through }\tau}UE/128 .
\]
For \(n<256\) use 32 equal boxes if \(d=5\), eight otherwise,
and the direct upper sum of \(Uv_u\). In both calculations use
the current right endpoint bound in the upper sum for \(M\).
The [motion checker](verify_multivariate_private_one_mixed_velocity.py)
verifies \(L(1)<1,\ \sin L(1)<k,\ M<b\) in each case of (4).
If the final arguments agreed, continuing logs with real final
difference would give
\(\delta\le\sin L(1)\sqrt{l^2+\delta^2}+M\epsilon\) by the
integrating factor. This contradicts (4) and proves the theorem.

Run from the root with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_anchored_gaps.py --workers 6
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_mixed_velocity.py --workers 6
~~~

Both commands also accept `--extra-bits 128`. The first checks
44,731,280 pairs at \(3m+128\) bits before the extra precision.
The second starts at 640 bits, checks both additional section
gaps and 18,064 motion boxes, including five uniform cases.
For the inherited ranges and inputs see the
[previous replay](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#integration-and-replay).
The [remaining one-private-unit ranges](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
are open in general. The disk derivative in (1) diverges as
\(\mu\) increases to one along a nonempty finite factor path.
Using (3b) instead would require finite-order estimates on
\(E\) and the radial displacement with a normalization putting
both real phases on the inner side. On the outer side the
factor \(\cot(\theta/2)\) in (3) is unbounded near the positive ray.
