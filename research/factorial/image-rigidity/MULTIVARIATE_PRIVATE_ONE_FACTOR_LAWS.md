# Exact factor laws and logarithmic velocities for one private unit

Delete equal rows, orient the private row as \((1,0)\), and let
the remaining rows be positive integer pairs \((a_i,b_i)\) with
\(d_i=b_i-a_i\ne0\). Write
\[
 S=\sum_i\frac{d_i^2}{\max(a_i,b_i)},\qquad
 X=\max_i\frac{|d_i|}{\max(a_i,b_i)},\qquad
 Q_m(z)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{z^k}{k!}.
\]
Take \(X=0\) for the empty list.

**Theorem.** Under any one of the following hypotheses the roots
of \(Q_n,Q_{n+1}\) have disjoint arguments for every \(n\ge1\).
All roots at orders \(m\ge14\) are simple.

| Bound on \(X\) | Bound on \(S\) |
| --- | --- |
| unrestricted | \(17/50\) |
| \(1/6\) | \(2/5\) |
| \(1/12\) | \(9/20\) |
| \(1/40\) | \(1/2\) |

All endpoints are included. In particular SFC(2) holds on these
supports over every characteristic-zero field, by rational Bézout
identities. The comparison allows either sign of each gap, with
no bound on the number of rows. The special cases of
[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
do not give this comparison.

We use the [shifted moment proof](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md),
referred to below as the earlier proof. Its last obstruction at
\(1/3\) came from imposing the same tail estimate on every root
of large modulus. Here we divide that range further. Also, we
retain the first probability of a nonzero count separately from
the decay of subsequent probabilities. For an increasing row
\((2,3)\), the limiting recurrence has an explicit Möbius solution.
Using it inside the velocity sum gives cancellation even when
the other rows have mixed signs.

For \(n<14\) use the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md).
Henceforth \(N=n+1,\ m=n,N,\ h=1/m,\ \epsilon=1/(nN)\).

## Starting gaps

At initial roots \(u,v\) of orders \(n,N\), let
\(l=|\log(|u|/|v|)|\) and let \(\delta\) be the smaller angular
distance in radians. We need
\[
             \delta>k\sqrt{l^2+\delta^2}+b\epsilon.              \tag{1}
\]

**Lemma.** For the exponential sections
\(E_m(mz)=\sum_{j=0}^m (mz)^j/j!\) use
\((k,b)=(.56,2.75)\) for \(14\le n<24\), \((.5,3.1)\)
for \(24\le n<256\), and \((.37,3.5)\) for \(n\ge256\).
For \(14\le n<256\) one may instead start at either of the
following two polynomial families, using the same choice at
both orders and \((k,b)=(.1,5)\).
\[
 p_0=1,\quad (j+1)p_{j+1}=m p_j G(jh),\qquad
 G(jh)=\frac{2m+j+1}{3m+1}\quad\text{or}\quad\frac{2m}{3m-j}.
\]
These are the two orientations of the shared row with entries
2 and 3, in the coordinates used below.

The [finite gap checker](verify_multivariate_private_one_core_gaps.py)
isolates all roots for the two additional families and tests
every pair using the unit-circle chord in place of \(\delta\).
It also checks the exponential sections through \(n=23\).
The left side of (1) minus the right side increases in that
variable. For the other finite exponential cases use (1) of
the earlier proof.

### A stronger radial estimate at unbounded orders

Use [the localization and sign estimates](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#sharper-localization-from-the-phase)
and the notation of the earlier proof. At a root \(z\) of order
\(m\), let \(r=|z|,\ x=\sqrt m(1-r),\ y=\sqrt m|\arg z|\).
We have
\[
 x>1.55,\quad y\ge x,\quad |\Im z|\le1.81(1-r),\qquad
 |\log|J_N(z)/J_n(z)||<2.7x/n,\qquad J_j(z)=1-e^{-jz}E_j(jz).
\]
In fact \(y>2.16\). Otherwise the phase is at most
\(2.16^2+2.16^3/96+2.16/16+\arctan(1.81)<2\pi\).
Here the argument of \(T_m=A_m/(1-z)\) for the upper root is
bounded by \(\arctan(1.81)\) by the same sign estimate.

Suppose (1) fails. For \(l\ge150/n^2\) we get \(\delta<.43l\)
by substitution. On the path from the outer to the inner root
\(z=z_0 e^{(-1+i\mu)t}\) with \(|\mu|\le.43,\ 0\le t\le l\),
we still have \(|\Im z|\le1.81(1-|z|)\) by path length.
For the inner order \(j\), put \(d=1-|z|,\ a=1-\Re z,\ B=|\Im z|\).
The radial derivative satisfies
\[
 -j^{-1}\partial_t\log |J_j(z)|
 =\Re\frac{(1-i\mu)(1-z)}{A_j(z)}
 \ \ge\ \frac{d}{1.29}
    \left(1-.43\cdot1.81+\frac{.77(1.81)^2}{\sqrt n}\right).
\]
Indeed for \(B\ge.43a\) the sign estimate gives at least
\((a-.43B)/1.29\). Keep the quadratic gain
\(a\ge d+B^2/2\). With \(s=B/d\le1.81\) and
\(d>1.54/\sqrt n\), the lower bound
\(1-.43s+.77s^2/\sqrt n\) decreases on this interval.
For \(B<.43a\) the disk bound on \(1/A_j\) gives at least
\(a(1-.43^2-.29(1+.43^2))/(1-.29^2)>.4a\).

Set \(D=N-nu/v,\ s_0=\sqrt{l^2+\delta^2}\).
Integrating and using \(d\ge1-|z_0|\) gives
\[
 ns_0\le
 \frac{1.29\cdot 2.7\sqrt{1+.43^2}\sqrt{N/n}}
 {(1-.43\cdot1.81)\sqrt n+.77(1.81)^2}.
\]
For \(l<150/n^2\) use \(ns_0\le150\sqrt{1+.43^2}/n\)
directly by substitution. Thus \(s_0<.004,\ |D-1|\le ns_0e^{s_0}<.65\).
Since \(ns_0\le e^{s_0}|D-1|\) by the exponential series,
\[
 |\Im D|\le ne^{s_0}\delta
 \le 1.005(.37\cdot1.005|D-1|+3.5/n)<.26.
\]

Now \(|D|<1.75\), so the [short integral comparison](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#the-short-integral)
applies with unchanged error. For \(r=|v|,\theta=|\arg v|\),
it gives \(r>.36,\ \theta<\pi/2\),
\(D_0=-\log(v)/(1-v),\ |D-D_0|\le1.36/(nr)\) and
\[
 |\Im D_0|\ge\max(r\sin\theta/2,k_0 |D_0-1|),\qquad
 \frac{|\Re(D_0-1)|}{|\Im D_0|}
 \le\frac{1+r}{2\sqrt r\cos(\theta/2)} .
\]
Use the following lower bounds, with the radius bounds following
from \((1-r)^2\le r\theta^2\) and \(r>.36\).

| Range of \(\theta\) | \(r\) | \(k_0\) |
| --- | --- | --- |
| \([.8,\pi/2)\) | .36 | .52 |
| \([.5,.8)\) | .45 | .64 |
| \([.25,.5)\) | .60 | .67 |
| \([.2,.25)\) | .75 | .68 |
| \((0,.2)\) | .81 | .69 |

In each case this contradicts
\[
 (1-.38/k_0)nr\sin\theta/2\le1.38\cdot1.36/r+3.55 ,
\]
which follows from the estimate on \(\Im D\).
In the last range use \(\sin\theta>.99\cdot2.15/\sqrt n\)
by the improved phase bound. This proves the lemma.


## The exact factors

Use the variables, polynomials and functionals of
[(3) of the earlier proof](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#multiplying-the-test-product-by-w-1).
For a row \((a_i,b_i)\) put \(D=|d_i|,\ \sigma=\operatorname{sign}d_i\),
and give each of its \(D\) factors mass \(x=D/\max(a_i,b_i)\).
For \(\sigma=1\) take \(\ell=1,\ldots,D\), and for \(\sigma=-1\)
take \(\ell=0,\ldots,D-1\). With \(0\le t\le1\) use
\[
 \beta=\frac{D}{a_i+\sigma\ell h},\qquad
 G(w)=\prod\left(\frac{1+\sigma t_i\beta w}
                         {1+\sigma t_i\beta}\right)^\sigma,\quad
 (j+1)p_{j+1}=m p_j G(jh),\quad p_m=1 .
\]
Usually \(t_i=t\). The exception below holds one row fixed at
\(t_i=1\). At time one the roots are those of \(Q_m\) up to
positive rescaling, by consecutive coefficient ratios.

The table gives the comparison masses \(\mathcal X\).
For \(S\le17/50\) either every mass is at most \(1/4\)
or there is exactly one mass \(1/3\), from a single row
\((2,3)\) or \((3,2)\). Indeed \(D\ge2\) gives \(x\le .34/2\),
and \(D=1\) gives the reciprocal of an integer.
Call this exceptional row the distinguished row. When present
and \(n<256\), hold it fixed throughout, starting at its family
in (1). In all other cases start at the exponential sections.

| Case | Condition | \(\mathcal X\) |
| --- | --- | --- |
| A | \(S\le17/50\), no distinguished row | \(1/4,9/100\) |
| I | \(S\le17/50\), distinguished increasing row | \(1/3,1/150\) |
| D | \(S\le17/50\), distinguished decreasing row | \(1/3,1/150\) |
| 6 | \(S\le2/5,\ X\le1/6\) | \(1/6,1/6,1/15\) |
| 12 | \(S\le9/20,\ X\le1/12\) | five copies of \(1/12\), then \(1/30\) |
| 40 | \(S\le1/2,\ X\le1/40\) | twenty copies of \(1/40\) |

Discrete full factors matter here. In each case the actual masses
are weakly majorized by the displayed list, with the distinguished
factor separate. In particular any sum of an increasing convex
function vanishing at zero is bounded by the sum on this list.
One can add missing mass then transfer between two entries, filling
the larger to the cap or emptying the smaller at each step.

Put \(H=1/\min(n,256),\ B_x=x/(1-x)\). In A, I, D set
\(B=\sum_{\mathcal X} B_x\), and in 6, 12, 40 set
\(B=\sum_{\mathcal X} x/(1-(1+H)x)\). Use \(U=e^{BH}\).
For \(0\le w\le1\), writing \(b=\beta/(1+\sigma t_i\beta w)\),
we have \(\beta\le B_x,\ \sum b\le B,\ |\partial_h b|\le B_x^2\).
Indeed \(b\le B_x\) except possibly for decreasing \(D\ge2\),
where \(b\le x/(1-(1+H)x)\). There
\(|\partial_h b|=(\ell/D)b^2\le B_x^2\) by
\(Hx/(1-x)\le1/(3D)\). For A, if every mass is at most .2
then the exceptional masses are at most .17, giving
\(\sum b\le.34/.8<B\). Otherwise, including I and D, the largest
\(x_0>.2\) has \(D=1\), and each exceptional mass is at most
\((.34-x_0)/2\) because its whole row is present.
Thus the remaining sum is at most \(B_{.34-x_0}\).
This proves the claims. In particular \(|u|\le U\) at all roots
by the earlier coefficient ratio argument.

### Keeping the first tail probability

For a time box with right endpoint \(\tau\), use
\(\tau_*=\tau\) when \(n\ge256\) and \(\tau_*=1\) otherwise.
The logarithmic derivative of \(G\) in \(w\) is at most \(\tau_*B\).
Its coefficients are probabilities of a sum of independent counts.
An increasing factor gives a Bernoulli count with probability
\(t_i\beta/(1+t_i\beta)\). A decreasing factor gives a geometric
count with probabilities \((1-p)p^j\) for \(p=t_i\beta\).
For undistinguished factors both parameters are at most
\[
                    v(x)=\frac{\tau x}{1-(1-\tau+H)x}.
\]
Replace Bernoulli counts by geometric counts with that upper
parameter, except for the distinguished increasing factor.
For I keep a Bernoulli with parameter \(\tau_* /(2+\tau_*)\).
For D use a geometric with parameter \(\tau_*/3\).

For the other factors we may now replace the actual masses by
the comparison list in **stochastic order**. To verify the
two-entry transfer let \(u,v\) be the two geometric parameters,
\(s=u+v,\ P=uv\). The tail generating function is
\[
 \frac{(1-s+P)/(1-sz+Pz^2)-1}{z-1}.
\]
Its partial derivatives in \(s,P\) have common denominator
\((1-sz+Pz^2)^2\) and numerators \(1-Pz,-1-(1-s)z\)
respectively. The first series is nonnegative coefficientwise
since \(P\le u\), the second nonpositive since \(s\le1\).
Along a transfer towards the larger mass, \(s\) increases
weakly by convexity and \(P\) decreases weakly. Indeed for
fixed mass sum the product is proportional to the mass product
divided by a positive constant plus a nonnegative multiple of
that product. Convolution preserves the comparison.

Let \(v_i\) be the resulting parameters, \(g_0=\prod(1-v_i)\),
\(a=1-g_0\). Outside I set \(p=1-g_0\sum v_i/a\), the ratio
of the second tail to the first. Then for the actual count \(X_*\)
\[
 \Pr(X_*\ge j)\le a p^{j-1}\quad(j\ge1).
\]
Indeed the successive tail ratios of the comparison sum decrease
weakly. For a direct proof, a nonnegative log-concave sequence
without internal zeros has all order-two minors of its Toeplitz
matrix nonnegative, by comparing successive ratios. The property
is preserved by convolution by expanding minors of a product
(or first truncating to finite supports and passing to the limit).
Apply this first to the geometric laws, then convolve with the
indicator of the nonpositive integers to take tails. In I the
sum of the Bernoulli and the residual geometric has tail exactly
\(a v_2^{j-1}\), so take \(p=a/2\ge v_2\).

Write \(\lambda=a/p,\ g=1-p,\ A=(I-pW)^{-1}\), with \(W\)
as below. The comparison probability operator and the tail
operator are
\[
             \mathcal G=(1-\lambda)I+\lambda g A,\qquad
             \widehat{\mathcal G}=a A.                           \tag{2}
\]
Although \(1-\lambda<0\), the constant coefficient in the first
series is \(1-a\) and the remaining coefficients are positive.
Thus these replace the two bounds in (4) of the earlier proof
on nonnegative nondecreasing sequences, since \(W^j y\)
is then nondecreasing in \(j\).

## The recurrence with several modulus ranges

At a root let
\[
 L(f)=\sum p_k u^{k-m}f(kh),\quad P_j(w)=\prod_{i<j}(w-ih)
 \quad(i\text{ starting at }0),\quad
 Y_j=L(P_j)/L(w),\quad Z_j=L((w-1)P_j)/L(w).
\]
Use \(e_j=\min(jh,1),\ D_{ji}=\prod_{k=i+1}^j(1-e_k)\),
and \(W_h\) the forward shift plus diagonal \(e_j\).
The unchanged shifted recurrence is
\[
 \begin{split}
 Z_0&=1,\quad Z_j=0\ (j\ge m),\qquad
 Y_{j+1}=\sum_{i=0}^j D_{ji}Z_i,\\
 Z_{j+1}&=u(G(W_h)Z)_j+hY_{j+1},\\
 \kappa&=-u/L(w)=1-u(\widehat G(W_h)Z)_0,\qquad
                   \widehat G(w)=(G(w)-1)/(w-1).
 \end{split}                                                     \tag{3}
\]
As before, one can work before division with \(Z_0=L(w)\)
in place of one and \(\kappa=-u\).

The table lists successive intervals of \(|u|\) starting at zero.
Each entry \((u_*,c)\) gives the upper radius and a cutoff fraction.
Use \(K=n+1,\ T=0\) in the first interval. In the others use
\(K=\lceil cn\rceil\) and lower radius \(\rho\) equal to the
preceding upper radius.

| Case | \(14\le n<256\) | \(n\ge256\) |
| --- | --- | --- |
| A | \((.66,1),(U,.36)\) through 23, then replace .66 by .62 | \((.5,1),(.8,.5),(U,.24)\) |
| I | \((.60,1),(U,.38)\) | \((.58,1),(U,.32)\) |
| D | \((.46,1),(.67,.60),(.84,.40),(U,.19)\) | \((.40,1),(.62,.60),(.80,.38),(.91,.25),(U,.14)\) |
| 6, 12, 40 | \((.45,1),(.68,.60),(.84,.40),(U,.27)\) | \((.42,1),(.65,.60),(.85,.38),(U,.17)\) |

With \(q=\tau_* B\), use
\[
 T=\max_{m=n,N}\frac{\prod_{i=0}^{K-1}(1-i/m)}{m\rho}
 \sum_{l=1}^{m-K}l\prod_{i=1}^{l}
 \frac{1-(K+i-1)/m}{\rho(1-q i/m)}.
\]
Then \(|(W_h^i Z)_j|\le T|\kappa|\) for \(j\ge K\) and every \(i\),
by [the direct boundary estimate](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#the-boundary-of-the-comparison).
Take \(W\) to be the forward shift plus diagonal
\(d_j=\min(jH,(K-1)H)\) for \(n<256\). For \(n\ge256\) use
\(d_j=\min(jH,c)\) before index \(J=33\) and \(d_j=c\)
from there on. In either case this dominates \(e_j\) before
\(K\). At and past \(K\) compare each power directly using \(T\).

For the unbounded orders put \(n_0=256,\ r=1.35,\ R=1.42\).
Use the earlier uniform estimate \(T_*\) for \(T/r^{K-J}\) and
\(nNT/r^{K-J}\le n_0(n_0+1)T_*\), with the new \(n_0,J,r,c,q\)
in place of the old parameters. Explicitly put
\[
 C=\frac c{1+H},\quad D=\frac1{1-C}-\frac q{1-qH},
 \quad v=\frac{1-C}{\rho(1-qH)},\quad
 \eta=\frac12\left(C^2-\frac{(\log v+DH/2)_+^2}{D}\right).
\]
The bound at \(n=n_0\) is
\[
 \frac{n+1}{\rho}
 \exp(C/2-\eta n-\min(\eta,0)-(cn-J)\log r).
\]
If \(v<1\) take the minimum with
\[
 \frac{v}{n\rho(1-v)^2}\exp(C/2-C^2 n/2-(cn-J)\log r)
\]
at the same order. Indeed each successive ratio in the product
is at most \(v\), and \(\sum l v^l=v/(1-v)^2\).
Both bounds decrease even after multiplication by \(nN\),
by the tests \(n_0(\eta+c\log r)>3\) and
\(n_0(C^2/2+c\log r)>1\) respectively.


### Positive comparisons

For each interval form nonnegative nondecreasing upper solutions
\[
 z_0=f_0,\qquad z_{j+1}\ge f_{j+1}+u_*(\mathcal G z)_j+H b_j(z),
 \qquad b_{-1}=0,\quad b_j=z_j+\gamma_j b_{j-1}.                \tag{4}
\]
Use \(\gamma_j=1\) except in the final modulus interval at
\(n<256\), where \(\gamma_j=\max(.6,1-j/N)\).
Thus \(b_j\) bounds the sum with weights \(D_{ji}\).
For \(n<256\) impose (4) up to \(j=K-2\), with
\(z_K=z_{K-1}+E\) and a constant continuation. For \(n\ge256\)
impose it everywhere using a geometric tail from \(J\).
The parameter \(E\ge0\) then increases the source at \(J\).

First form \(z=y\) with \(f_0=1,\ f_j=(1-u_*)_++10^{-8}\)
for \(j\ge1\), \(E=0\), using ratio \(r\) for geometric tails.
Set \(B_0=1+u_*a(Ay)_0\). Check \(y_K>TB_0\) in the finite
case, retrying with \(E=2TB_0\) and recomputing \(B_0\) if needed.
In the uniform case check \(y_J>T_* B_0\).
The maximum-ratio argument of
[the earlier positive bounds](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#positive-bounds-on-moments-and-differences)
applies verbatim with (2) and (4). In detail, take the maximum
of one, \(|Z_j|/y_j\) for \(j<K\) and \(T|\kappa|/y_K\).
It controls every power by induction, including directly at the
boundary. A maximum above one is impossible by strict slack in
(4) and the boundary test. Before division, \(L(w)=0\) would
give the same argument with the initial one omitted, forcing
\(Z=0,\ \kappa=0\), contrary to \(\kappa=-u\). Hence the roots
are simple and \(|Z|\le y,\ |\kappa|\le B_0\).

For a pair put the smaller modulus first, with coordinates
\(u,h_1\) and \(v,h_2\) respectively. Use the comparison for
the interval of the first modulus. For the sources and velocity
estimates replace \(y,B_0\) by their pointwise maxima over this
interval and all larger ones. The same boundary estimate holds
for both roots at the chosen \(K\), since both radii are at
least \(\rho\) except in the first interval where \(T=0\).

Let \(P\) be diagonal with entries \(j\), capped at \(K\) in
the finite case. Define \(F=\tau_*\sum B_x^2,\ B'=\max B_x\)
on the comparison list, omitting the distinguished decreasing
factor from these two quantities since its \(\beta\) is
independent of \(h\). Put \(a'=Ay\). For \(z^u,z^h\) use (4)
with initial values zero, geometric ratio \(R\) when applicable,
and
\[
 \begin{split}
 f^u_{j+1}&=(\mathcal G y)_j,\\
 f^h_{j+1}&=\sum_{i=0}^j y_i+
  u_*\lambda g\left[F a'+p B' A(Wa')+p A(Pa')\right]_j .       \tag{5}
 \end{split}
\]
For \(z^u\) take \(E=0\). For \(z^h\) use \(E=2TB_0 nN\)
in the finite case, \(E=2T_*B_0 n_0(n_0+1)\) otherwise.
Check that \(z^h_K>E\) or \(z^h_J>E\), respectively.
We will use
\[
 Z_i(u)-Z_i(v)=(u-v)U_i+\epsilon H_i,\qquad
 |U_i|\le z^u_i,\quad |H_i|\le z^h_i .                          \tag{6}
\]

Here is a precise split, needed for the cancellation below.
Write \(G_1,G_2\) for the two operators \(G(W_h)\).
Take \(U_0=0,\ U_i=0\) for \(i\ge K\), and solve
\[
 U_{j+1}=(G_2 Z(v))_j+u(G_1 U)_j+
                       h_1\sum_{i=0}^j D_{ji}(h_1)U_i
                       \quad (0\le j<K-1).                      \tag{7}
\]
The homogeneous system has zero kernel by the strict comparison
with the original \(y\) of the chosen modulus interval. Indeed
it has zero boundary, and (4) has strictly positive slack relative
to the linear part. The same argument gives \(|U|\le z^u\)
by adding the least nonnegative multiple of that \(y\) needed
to dominate the solution.

Define \(H_i\) by (6). In the difference of (3) after removing
\((u-v)U\), changing \(hD_{ji}\) costs at most one per unit \(h\)
by the none-minus-one probability identity of the earlier proof.
For \(G\), the log cost of its constant is at most \(F\), since
each factor costs at most \(t_i(\ell/D)\beta^2/(1+\sigma t_i\beta)\).
A degree \(i\) product of slopes has log cost at most \(i B'\).
Use (2) at every intermediate mesh for these coefficient
differences with the powers fixed at the second endpoint.
The first cost may discard the negative identity term in (2).
For the powers themselves subtract \((u-v)W_{h_1}^i U\) from
the difference of the two \(i\)-th powers applied to their
respective sequences and divide by \(\epsilon\). If the initial
difference quotient \(H\) is bounded by a nondecreasing sequence
\(z\) covering the boundary, induction bounds the result by
\[
 W^i z+\sum_{b=0}^{i-1}W^b P W^{i-1-b}y .
\]
At and past \(K\) use the two direct boundary estimates and
\(U_j=0\). The marked sum is nondecreasing in \(i\), as is
\(i W^i y\). Summing under the comparison law yields the two
resolvents in (5). This proves the \(H_i\) bound by the same
least-multiple argument. In particular with
\(\xi=(h_1-h_2)/\epsilon=\pm1\), the explicit change of \(hY_1\)
gives the stronger \(|H_1-\xi|\le z^h_1-1\).
Here and below \(H_i\) is a sequence and \(H\) without subscript
is the reciprocal-order bound.

### Reproducing the elimination

For clarity these are all changes to the earlier scalar solver.
Let \(C_*=u_*\lambda g,\ D_*=u_*(1-\lambda)\).
Represent \((Az)_j=M_j z_j+P_j^* b_{j-1}(z)+Q_j^*\).
At \(L=K-1\) or \(J\), with \(s=1\) or the geometric ratio
respectively, take
\[
 M_L=\frac1{1-p(d_L+s)},\quad P_L^*=0,\qquad
 Q_L^*=\frac{pM_L E}{1-p d_L}
\]
in the finite case and \(Q_L^*=0\) for geometric continuation.
For the latter first increase \(f_L\) by
\[
            E+\frac{10(f_{L+1}+1)}{s-C_*M_L-D_*-Hs/(s-1)} .
\]
Going backwards, put
\[
 \begin{split}
 v_j&=(1-pd_j-pC_*M_{j+1})^{-1},\quad
 w_j=pv_j(P^*_{j+1}+HM_{j+1}),\\
 M_j&=v_j(1+pD_*M_{j+1})+w_j,\quad P^*_j=\gamma_j w_j,\\
 Q^*_j&=p v_j(Q^*_{j+1}+M_{j+1}f_{j+1}).
 \end{split}
\]
These identities follow by substituting equality in (4) into
\((1-pd_j)(Az)_j=z_j+p(Az)_{j+1}\).
Recover \(z\) forwards by that equality. For geometric tails
the checker verifies
\[
 s z_L> f_{L+1}+(C_*M_L+D_*)z_L+
               H\max\left(\sum_{i=0}^L z_i,z_Ls/(s-1)\right).
\]
This covers all later inequalities. In (5) use the analogous
maximum for the partial sum of \(y\) at \(J\) and enlarge
the tail of \(Pa'\) to ratio \(R\) since \(r(1+1/J)<R\).
Thus the sources beyond \(L\) grow at most by ratio \(s\).
All required positive denominators and monotonicity tests are
checked with intervals.


## Velocity cancellations

We bound \(|V(u)-V(v)|\le v_u|u-v|+v_h\epsilon\) for
\(V=\dot u/u\). Use
[(9) of the earlier proof](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#velocity-and-angular-comparison)
with only the moving factors in the outer sum. For one such
factor its contribution to \(V\) is
\[
 c_0-\sum_{j=1}^n C_j\frac{Y_{j+1}}{j+1},\quad
 c_0=\frac{\beta}{1+\sigma t\beta},\qquad
 C_j=(-\sigma t)^{j-1}\prod_{i=1}^j
 \frac{D}{a_{\rm row}+\sigma(\ell+t i)h}.                       \tag{8}
\]
Here \(a_{\rm row}\) is the first exponent. At the lower order
the last term vanishes. The formula follows by expanding the
derivative of \(\log G\) in the falling products and summing
their forward differences.

For \(j\le n\) write
\[
 \begin{split}
 A_j&=B_x(\tau B_x)^{j-1},\qquad
 B_j=\tau^{j-1}\prod_{i=1}^j
           \frac{x}{1-x\min(1,(1+\tau i)H)},\\
 S_j(z)&=\sum_{i=0}^j z_i,\qquad
 T_j(z)=\sum_{i=0}^j z_i\prod_{k=i+1}^j(1-k/N),\\
 L_j(y)&=\sum_{i=0}^j\left(\sum_{k=i+1}^j k\right)y_i .
 \end{split}
\]
In the uniform calculation replace \(T_j\) by \(S_j\) and
\(L_j\) by \(j(2j+1)S_j/6\) using the opposite monotonicities
of the weights and \(y_i\).
For a factor of unknown sign set
\[
 \begin{split}
 \Phi_x(z)&=\max\left(\sum_{j=1}^n\frac{A_jz_j}{j+1},
                       \sum_{j=1}^n\frac{B_j T_j(z)}{j+1}\right),\\
 \Psi_x(y)&=B_x^2+\sum_{j=1}^n\frac{A_j}{j+1}
 \left[B_x\left(j+\tau j(j+1)/2\right)T_j(y)+L_j(y)\right].
 \end{split}
\]
Its costs for \(v_u,v_h\) are respectively
\[
       \Phi_x(z^u),\qquad \Phi_x(z^h)+\Psi_x(y)-(B_x+x)/2.         \tag{9}
\]
To see this hold the coefficients of \(Z_i\) in (8) at the
first endpoint and use (6). For increasing rows the coefficient
for \(i\ge1\) is an alternating sum of decreasing magnitudes
bounded by its first term. For decreasing rows use absolute
values. These give the first and second alternatives of \(\Phi\).
For coefficient changes use \(|C_j|\le A_j\), improved to \(B_j\)
when decreasing. The derivative costs of \(c_0,C_j\) are
\(B_x^2,\ A_j B_x(j+\tau j(j+1)/2)\), and \(L_j\) bounds
the changes of the products \(D_{ji}\).

The subtraction in (9) is important. In (6) use \(H_1-\xi\)
instead of \(H_1\). This saves at least \(x/2\) in either
alternative of \(\Phi_x(z^h)\), by the first summand.
Indeed the missing \(\xi\) cancels the derivative of the first
mesh factor in \(D_{j0}=(1-h)D_{j1}\). Exactly,
\[
 D_{j0}(h_1)-D_{j0}(h_2)+(h_1-h_2)D_{j1}(h_1)
       =(1-h_2)(D_{j1}(h_1)-D_{j1}(h_2)).
\]
We may therefore drop the entire \(j=1\) mesh cost, saving at
least \(B_x/2\). The combined expression still admits the mass
transfer used above. Remove \(x/2\) from both alternatives and
\(B_x/2\) from the mesh sum. Each has a nonnegative power series
before taking maxima since \(z^h_1\ge1,\ y_0=1\).

For the moving distinguished decreasing row take only the second
alternative in \(\Phi\), use \(0\) instead of \(1\) inside
\((1+\tau i)H\) in \(B_j\), and use \(B_j\) instead of \(A_j\)
in \(\Psi\). Drop \(B_x^2\) and the linear \(j\) in
\(j+\tau j(j+1)/2\), since \(\ell=0\). The saving is then \(x\).
For the moving distinguished increasing row use only the first
alternative for \(v_h\) and the following improvement for \(v_u\).

### The Möbius comparison for the increasing row

Here \(n\ge256\) and the remaining mass is at most \(1/150\).
At mesh zero and with that remaining mass omitted, the operator
is \(G_0=(1-p_0)I+p_0 S_+\), where \(S_+\) is forward shift,
\(p_0=t/(2+t)\). Thus the comparison sequence is \(\phi(u)^j\),
\[
 \phi(u)=\frac{u(1-p_0)}{1-p_0u}=\frac{u}{1+c(1-u)},\qquad c=t/2.
\]
At mesh zero \(Y_{j+1}\) becomes \(\sum_{i=0}^j\phi(u)^i\).
The nonconstant sum in (8), extended to infinity, becomes
\[
 F(u)=\int_0^1\frac{w}{2(1+cw)}\,ds,\qquad w=1-s+s\phi(u).
\]
Indeed the integral of \(w^j\) gives the finite sum divided
by \(j+1\), and \(c|\phi|\) and \(c\) are below one.
The useful identity is
\[
 1+cw=\frac{(1+c)(1+c(1-s)(1-u))}{1+c(1-u)} .
\]
It cancels the denominator of \(\phi'(u)\) exactly. With
\(U_0=e^{.51H}\ge U\), this gives throughout the disk
\[
 |F'(u)|\le
 \frac1{4(1+(\tau-1/64)_+/2)(1-(U_0-1)/2)^2}.                  \tag{10}
\]
We used \(t\ge(\tau-1/64)_+\) in these time boxes.

We detail the error in using (10). Put
\[
 p_*=\frac{\tau}{2+\tau},\quad r_*=\frac{\tau}{149-H},\quad
 M=(1-p_*U_0)^{-1},\quad Q=U_0(1-p_*)M,\quad Q'=(1-p_*)M^2.
\]
Then \(|\phi|\le Q,\ |\phi'|\le Q'\). For \(z=y,z^u\) define
\[
 E_j(z)=p_* H\left(jz_j+(z_j+z_{j+1})/2\right)
       + r_* \left((I+W)^2(I-r_*W)^{-1}z\right)_j .
\]
For \(0\le j<14\) this bounds the error of either actual
operator against \(G_0\) on its own \(Z\), or of \(G_1\) on
the sequence \(U_i\) of (7), with the corresponding majorant.
Indeed the distinguished probability is \(t/(2+t+h)\), changing
by at most \(p_* H/2\), and the mesh costs \(p_* jH\).
For the other factors their product minus one equals
\((w-1)\) times their tail series, bounded by
\(r_*(I-r_*W)^{-1}\) since \(v(1/150)\le r_*\).
The distinguished factor and \(w-1\) cost at most \(I+W\)
each. The power bounds established before (5) apply also to
these products.

Starting with \(d_0=e'_0=0\), use
\[
 \begin{split}
 d_{j+1}&=Qd_j+M(U_0 E_j(y)+H S_j(y)),\\
 e'_{j+1}&=Qe'_j+M((1-p_*)d_j+p_*d_{j+1}
                 +E_j(y)+U_0 E_j(z^u)+H S_j(z^u)).
 \end{split}
\]
By (3) the first bounds \(|Z_j(v)-\phi(v)^j|\) after moving
the forward term to the left. By (7) the second bounds
\[
 \left|U_j-\frac{\phi(u)^j-\phi(v)^j}{u-v}\right|
\]
with the derivative interpretation on the diagonal. Indeed
the equation for the divided difference uses \(G_0\phi(v)^\bullet\)
as source, with the same forward term on the left. Use
\(d_{j+1}\ge d_j\) to replace \(p_0\) by \(p_*\).

For \(L=14\) add to (10) the error
\[
 \sum_{j=1}^{L}\frac{A_j}{j+1}
 \left[\sum_{i=1}^j e'_i+
 H\left(\frac{j(2j+1)}6+\frac{j+\tau j(j+1)/2}2\right)S_j(z^u)\right].
\]
The two terms multiplying \(H\) compare mesh weights and \(C_j\)
with their mesh-zero values. For \(j>L\) bound the reference
tail by
\[
 A_{L+1}(L+1)Q' Q^L\left(1-\frac{\tau Q(L+2)}{2(L+1)}\right)^{-1}
\]
using \(|(\phi^i)'|\le i Q' Q^{i-1}\).
Bound the actual tail by \(\sum_{j>L} A_j S_j(z^u)/(j+1)\).
This completes the distinguished increasing contribution to
\(v_u\). Only the \(U_i\) terms of (6) have been compared
with the reference. The mesh costs in (9) remain valid throughout.

## Integration and replay

Sum the moving-factor bounds over the comparison list, excluding
a fixed distinguished factor. For uniform calculations continue
the geometric sequences through index 96 for the velocity sums.
Beyond 96 use the [earlier geometric estimates](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#velocity-and-angular-comparison)
on \(A_j z_j\) for \(z=z^u,z^h\) and
\(A_j(B_x+1)j^2 y_j\) for the mesh cost. Their respective ratios
are bounded by \(\tau B_x R\) and
\(\tau B_x r(98/97)^2\). These estimates also cover the actual
tail in the Möbius comparison. Take the maximum of each cost
over the modulus intervals.

Use equal time boxes, 128 for \(n\ge256\) and \(14\le n<24\),
32 for \(24\le n<256\), except for the fixed distinguished
cases where one box suffices. As in the
[logarithmic integration argument](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#integrating-logarithmic-differences)
let
\[
 L(t)=\int_0^t Uv_u,\qquad M=\int_0^1 e^{L(t)}v_h(t)\,dt .
\]
The [motion checker](verify_multivariate_private_one_factor_laws.py)
uses upper sums through the current box and verifies
\(L(1)<1,\ \sin L(1)<k,\ M<b\) with the constants in (1)
for the respective starting families. If the final arguments
coincided, take a continuous log difference real at the end.
The integrating factor would give
\(\delta\le\sin L(1)\sqrt{l^2+\delta^2}+M\epsilon\), contrary
to (1). Simplicity and nonzero extreme coefficients permit the
continuation. This proves the theorem.

Run from the repository root with python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_core_gaps.py
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_factor_laws.py
~~~

Both commands accept `--extra-bits 128` and `--workers 6`.
The first checks 11,182,820 pairs for the two distinguished
orientations and the supplementary exponential gaps. The second
starts at 512 bits, checks the large-order scalar estimates and
verifies 36,068 motion boxes. For the imported exponential-section
comparisons use the [earlier replay](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#replay-and-remaining-range).
The new bounds still require positive margins in (4), and the
velocity comparison away from the Möbius case still discards
phases. The [remaining ranges](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
are open in general.
