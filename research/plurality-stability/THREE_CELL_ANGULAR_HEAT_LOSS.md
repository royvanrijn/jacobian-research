# Angular loss along the Gaussian heat flow

Use the planar notation \(F,p,\mu,C(p),X_r,L_r,N_r\) of
[weighted angular prices](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md).
Here \(H_t=P_{\exp(-t)}\) and \(T_r=-\tfrac12\log r\), so
\(H_{T_r}^2=P_r\). Angles \(\theta\) are in radians, with uniform
probability \(d\sigma\). Use \(u=|\theta|/\pi\) on the centred circle.

There is one positive measure per colour, independent of \(r\),
which gives the **exact** cost \(L_r\) by continuous weighting.
Its density on regular levels pays for both radial movement and
angular distortion. The three densities jointly pay for a discrepancy
in the gradients of the three sorted scores. At a worst ratio,
an aligned advantage at a larger correlation spends part of this
same measure **before** the later smoothing times can be used.
The comparison (9) below works throughout the open range. It excludes
a neighbourhood of the .9613 obstruction. It leaves the general
lower bound on the integral open.

For background, [Langford, Theorems 2.21–2.22, p. 1038](https://journals.sns.it/index.php/annaliscienze/article/download/400/390/619)
gives the planar cap integration and weak star-function comparison
for \(C^2\) functions solving a Poisson equation on an annulus.
We need the actual time derivative on each selected upper set and
the cost of fitting three such functions together. We give the
argument directly, using the circle rearrangement of
[WAP1](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md#wap1-testing-the-whole-curve-of-independently-centred-gains).

## AHL1. A common positive measure

Put \(f_i(t)=H_t F_i\). Let \(v_i(t,R,u)\) be the decreasing
quantile of \(f_i(t,R,\cdot)\) with respect to angular probability.
Identify each quantile with its centred even function on the circle.
In particular \(v(0)=C(p)\). Define
\[
 A_i(t,R,u)=\int_0^u v_i(t,R,z)\,dz,\quad
 {\cal L}=\partial_{RR}+(1/R-R)\partial_R+(\pi R)^{-2}\partial_{uu},
 \qquad B_i=({\cal L}-\partial_t) A_i.                         \tag{1}
\]
Use distributions relative to \(dt\,d\mu\,du\) on the open set
\(t,R>0,\ 0<u<1\). Then \(B_i\) is a positive Radon measure.

Indeed for \(h>0\) the upper integral of \(f_i(t+h)\) on each
circle is bounded by the centred integral of \(H_h v_i(t)\) at
the same rank. Maximize over sets of measure \(u\) on that circle
and apply the circle convolution inequality to each source radius
and each layer of the score and kernel. The centred convolution
is decreasing in \(u\) by the overlap formula for two arcs.
Test the upper integral inequality against a smooth compactly
supported nonnegative \(\phi(t,R,u)\). With
\(\Psi(t,R,z)=\int_z^1\phi(t,R,u)\,du\), self-adjointness gives
\[
 \int v_i(t)\,[H_h\Psi(t)-\Psi(t-h)]/h\,dt\,d\mu\,dz\ge0
\]
for small \(h\). The planar even extension of \(\Psi\) is smooth,
constant in angle near the centre line and zero near the antipode.
Taking the generator limit and integrating in rank gives
\(\int A_i({\cal L}+\partial_t)\phi\ge0\), as claimed.

### The exact weights

For \(T>0\) and any bounded nonnegative centred circularly
decreasing \(G\) (depending also on radius), one has
\[
 \langle H_T C_i(p)-v_i(T),G\rangle
  =\int_{0<t<T} -\partial_u H_{T-t}G\,dB_i.                  \tag{2}
\]
To see this, subtract \(u\bar v_i(t,R)\) from \(A_i\), with
\(\bar v_i=\int_0^1v_i\,du\). This leaves \(B_i\) unchanged because
the mean evolves by radial heat flow. Write \(A^0\) for the
difference. With \(g=-\partial_u H_{T-t}G\), we have \(g\ge0\),
\((\partial_t+{\cal L})g=0\) and \(g=0\) at both rank endpoints.
Testing (1) with \(\eta(t)g\) for a smooth nonnegative time cutoff
supported inside \((0,T)\) gives
\[
 \int\eta g\,dB_i=\int\eta'(t)J(t)\,dt,\qquad
 J=\int A^0g\,d\mu\,du=\langle v_i-\bar v_i,H_{T-t}G\rangle.
\]

Here are details justifying the unrestricted spatial integral.
With \(d=\min(u,1-u)\), \(|A^0|\le d\). On the time support,
bounded spatial derivatives of the Gaussian convolution give
\(|g|\le C d(R+R^2)\), \(|g_u|\le C(R+R^2)\), and
\(|g_R|\le C(1+R)\). Use smooth nested cutoffs removing radii
below \(\epsilon\), above \(2/\epsilon\) and ranks within
\(\delta\) of an endpoint, with transitions to full value at
\(2\epsilon,1/\epsilon,2\delta\), respectively. Derivatives of
orders one and two cost inverse transition length to the
corresponding power. The terms differentiating the radial cutoff
are \(O(\epsilon)\) at zero and bounded by a polynomial times a
Gaussian tail at infinity. Rank cutoff errors are bounded by
\(C\delta\int(1+1/R)d\mu\). Monotone convergence on the measure
side proves the identity. The function \(J\) extends continuously
to both time endpoints by strong continuity and the \(L^2\)
contraction of sorting (pairing sorted functions maximizes their
product integral by layer cake). Thus the weighted measure has
mass \(J(0)-J(T)\), proving (2) since \(H_T p_i=\bar v_i(T)\).

For \(0<t<T_r\) put
\[
 W_{r,i}=-\partial_u H_{2T_r-t} C_i(p),\qquad
 Z_{r,i}=-\partial_u H_{T_r-t} v_i(T_r).
\]
Both are nonnegative. Write \(Q_r=\sum_i\int W_{r,i}\,dB_i\)
over this time interval. Applying (2) to each terminal score gives
\[
 \boxed{\quad L_r=\sum_i\int(W_{r,i}+Z_{r,i})\,dB_i
             =2Q_r-\|H_{T_r} C(p)-v(T_r)\|_2^2,\qquad
             Q_r\le L_r\le2Q_r .\quad}                       \tag{3}
\]
Indeed sorting preserves the terminal squared norm. Formula (2)
also determines the terminal quantiles from \(p,B\), by testing
radially restricted centred intervals. The first weight in (3)
only needs the original width profile. There is no charge for a
cut at any positive radius or intermediate time.

## AHL2. What the three gradients jointly cost

At a regular rank of a nonconstant circle let \(v=v_i(t,R,u)\).
Take conditional averages over \(f=f_i(t,R,\theta)=v\) with weights
proportional to \(1/|f_\theta|\). The density of \(B_i\) there is
\[
 \frac{\operatorname{Var}(f_R\mid v)
       +R^{-2}(\mathbb E[f_\theta^2\mid v]-v_u^2/\pi^2)}
      {|v_u|}.                                               \tag{4}
\]
In fact \(m=\sum_{f=v}(2\pi|f_\theta|)^{-1}=-1/v_u\).
Differentiating the mass of the upper set \(D=\{f>v\}\)
at fixed rank gives \(v_R=\mathbb E[f_R\mid v]\).
Differentiate \(A_i=\int(f-v)_+\,d\sigma+uv\). The time and
first radial derivatives integrate those of \(f\) over \(D\).
The second radial derivative has the additional boundary term
\(m\operatorname{Var}(f_R\mid v)\). Finally
\(\int_D f_{\theta\theta}\,d\sigma=-m\mathbb E[f_\theta^2\mid v]\).
The heat equation gives (4). Since there are at least two boundary
points, \(\mathbb E[|f_\theta|\mid v]\ge1/(\pi m)\).

Take continuous nonnegative weights \(w_i(t,R,u)\) on the open
domain of integration. At each \(t,R\) minimize over probability
laws of three uniform ranks \(u_i\) with
\(\sum_i v_i(t,R,u_i)=1\) almost surely. Set
\[
 d_i=\partial_R v_i(t,R,u_i),\quad b_i=|\partial_u v_i(t,R,u_i)|/\pi,
 \qquad
 M_w(t,R)=\min\mathbb E\!
 \frac{(\sum_i d_i)^2+R^{-2}\min_{\epsilon_i=\pm1}
                       (\sum_i\epsilon_i b_i)^2}
      {\sum_i|\partial_u v_i(t,R,u_i)|/w_i(t,R,u_i)} .         \tag{5}
\]
Then, also on any open time subinterval,
\[
                 \sum_i\int w_i\,dB_i\ \ge\
                      \int M_w(t,R)\,dt\,d\mu(R).             \tag{6}
\]

Use the ranks at a common uniform angle. Their values sum to one.
In (4) the angular excess dominates the conditional expectation of
\((|f_\theta|-b_i)^2\) by the last bound on the absolute derivative.
The radial variance is the conditional mean of \((f_R-d_i)^2\).
Weight these squares by \(w_i/|\partial_u v_i|\) and sum at that
angle. Both actual derivatives sum to zero across labels. Weighted
Cauchy–Schwarz, first with the actual signs of the angular
derivatives and then minimizing over signs, gives (5) after
integration. Any singular part omitted in (4) is nonnegative.

For precision, a globally radial label has \(B_i=0\). Give it
an auxiliary independent uniform rank, retain its radial derivative
in the numerator and omit it in the denominator. Set the quotient
to zero if all labels are radial, an active weight vanishes, or an
active rank is an endpoint or is not regular. These conventions
suffice because for \(t>0\) the scores are real analytic. A nonradial
label stays nonradial by injectivity of \(H_t\) and rotation
invariance. For fixed time, a nonzero analytic angular Fourier
coefficient as a function of radius has isolated zeros, so constant
circles of such a label are negligible. Each nonconstant circle has
only finitely many critical values. Quantiles are continuous in
\((t,R,u)\) for positive \(t,R\), since on each circle the score
has interval range and uniform perturbations move quantiles by at
most their size. Regular ranks form an open set with smooth local
inverses. Thus the quotient extended by zero as specified is lower
semicontinuous. The constraint on values is closed. Compactness of
the uniform-marginal laws on the closed rank cube gives attainment
and lower semicontinuity of the minimum, by taking a weakly
convergent subsequence along any converging sequence of parameters.

## AHL3. A nested constraint at all higher correlations

Split the contribution \(W_{r,i}\,dB_i\) by **source** radius
\(S\) of the centred arc in \(C_i(p)\), sum over labels and
integrate out \(R,u\). Denote the resulting measure on \((t,S)\)
by \(\lambda_r\). In detail the weight per \(d\mu(S)\) at
\((t,R,u)\), with \(q=r e^t\) and \(b=\pi p_i(S)\), is
\[
 \tfrac12\big[K_q(R,S,\cos(\pi u-b))
              -K_q(R,S,\cos(\pi u+b))\big].
\]
This follows by differentiating the arc convolution at its two
endpoints, with \(K\) as in WAP1. Equivalently this is half the
integral of \(D_q=\partial_z K_q\) between the two cosines in
increasing order. It is nonnegative. The total is \(Q_r\), and
the \(S\)-marginal satisfies
\[
                         (\lambda_r)_S\le\mu .                \tag{7}
\]
Indeed restrict to any Borel set \(E\) of source radii. Apply (2)
with \(T=T_r\) and \(G=H_T(1_E C_i(p))\). The left side is at
most \(\int H_T(1_E C_i(p))\) since all scores lie in \([0,1]\).
Summing gives \(\mu(E)\).

For \(r<s<1\) set
\[
 a_s=\frac{s-r}{s+r},\qquad
 c_s^*=\frac sr\left(\frac{1-r^2/s}{1-s}\right)^2 .
\]
Then **simultaneously** for all such \(s\)
\[
 \tfrac12 L_s\le Q_s\le c_s^*
    \int_{0<t<T_s} e^{a_s S^2/2}\,d\lambda_r(t,S).             \tag{8}
\]
For \(t<T_s\) compare \(D_{s e^t}\) with \(D_{r e^t}\).
Writing \(q'=s e^t,\ q=r e^t\), the ratio of prefactors is
\((s/r)((1-q^2)/(1-q'^2))^2\le c_s^*\).
For fixed source vector \(y\) of length \(S\), complete the
square in the receiving vector \(x\) to get
\[
 \frac{|x-qy|^2}{2(1-q^2)}-\frac{|x-q'y|^2}{2(1-q'^2)}
 \le \frac{(q'-q)^2|y|^2}{2(q'^2-q^2)}=a_s S^2/2 .
\]
Integrate over the same cosine interval, then against the same
\(B_i\), and use (3). One can integrate (8) against any finite
positive law compactly supported in \((r,1)\). A unit of the
measure at \((t,S)\) then receives the integral of
\(c_s^* e^{a_s S^2/2}\) over just \(s<e^{-2t}\) in that law.

Write \(m_s(x)=((1-a_s)x_+/(2c_s^*))^{1/(1-a_s)}\).
At a worst ratio at \(r\), for every \(s>r\) below one,
\[
 \boxed{\quad X_r\ \ge\ m_s(X_s)
   +\int_{0<t<T_s} M_{Z_r}\,dt\,d\mu
   +\int_{T_s<t<T_r} M_{W_r+Z_r}\,dt\,d\mu .\quad}              \tag{9}
\]
In fact if \(h=\lambda_r\{t<T_s\}\), (7) bounds the weighted
integral in (8) by \(h^{1-a_s}/(1-a_s)\). Fill the top tail in
\(S\), or equivalently the bottom interval of length \(h\) in
the uniform coordinate \(\exp(-S^2/2)\). Thus \(h\ge m_s(L_s)\).
Subtract this early mass from (3) and apply (6) to what remains.
Use \(L_s\ge X_s-\delta N_s,\ L_r=X_r-\delta N_r\) from WAP1.
On \((-\infty,1]\) the function \(m_s\) has slope between zero
and \(1/(2c_s^*)\le1\), and \(N_s\le N_r\). Hence
\(m_s(L_s)+\delta N_r\ge m_s(X_s)\). This proves (9).
The two open time intervals in (9) avoid needing any convention
for mass at the cut. For several higher correlations (8) retains
one allocation in time and source radius for all of them.

### Benchmark and scope

Take \(r=.9613,\ s=.97\). Then \(a_s<.005,\ c_s^*<2.52\).
For **every** balanced width profile with \(X_s>1.58\cdot10^{-6}\),
(9) requires \(X_r>2.8\cdot10^{-7}\), even if we drop both
gradient terms. Indeed
\( (5.04/.995)(2.8\cdot10^{-7})^{.995}<1.54\cdot10^{-6}\).
Let \(q\) be the refined adverse profile of
[WAP5](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md#wap5-exclusion-inside-the-gap).
For any balanced \(p\) with
\(\int |p-q|_{\rm TV}\,d\mu\le5\cdot10^{-8}\), at every rate
the aligned gain differs from that of \(q\) by at most
\(2\cdot10^{-7}\). Expand the difference of the two quadratic
forms, bound each smoothed indicator by one, and use nesting of
each pair of centred arcs. Thus the two WAP5 enclosures give
\(X_s>1.58\cdot10^{-6}\) and \(X_r<2.16\cdot10^{-7}\).
This excludes a worst ratio at \(r\) for the entire neighbourhood
without any per-circle restriction on the colouring.
The early-time test alone uses neither a moment estimate nor a
new numerical input. WAP5 separately proves a strict stability
deficit on the amplitude families.

For a general worst ratio with slowly increasing or decreasing
positive gain the first term of (9) can fall short. What remains
is to lower bound the rest of (3) enough to cover the difference.
The minimization in (5) keeps the common angles within a circle
but allows different optimizing laws at different radii and times.
It can discard costs present in the exact measures. No assertion
that these minima alone suffice is made here.
