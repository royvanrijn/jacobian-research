# Complementary Gaussian exchanges require a finite change

Fix \(0<r<1\). Let \(A\) be an ordinary balanced planar partition
satisfying the exact priced winner equations at \(r\), and let \(T\)
be the centered regular simplex. Neither a Hessian hypothesis nor
global optimality of \(A\) is assumed. The complementary independent
copy exchange of (SX5) strictly decreases the sum of the two
stabilities whenever the exchange changes a positive sufficiently
small Gaussian mass. This holds for arbitrary measurable swap
regions, including unbounded regions.

Moreover the threshold for swap mass is uniform over all actual
maximizers \(A\) on a compact interior positive-correlation band.
Thus a profitable exchange of these two sources requires a
finite-amplitude change. In particular, increasing the degree of the
price-optimized approximate-score exchange until its scores converge
to the original full winner scores cannot ultimately give a gain.

## Normal margin of the simplex

Orient a pair \(i,j\) so the point \(z\in T_j\) has inward normal
coordinate \(t\ge0\), and let \(s\) be its tangential coordinate along
the simplex ray. Then \(s\ge-t/\sqrt3\). Write
\(q=r/\sqrt{1-r^2}\), \(v=qt\), and \(w=qs\).
By the conditional score formula (CT2), its active \(j,i\) margin is
\[
 G_{ji}(z)=\int_0^\infty
           [\phi(u-v)-\phi(u+v)]\Phi(w+u/\sqrt3)\,du .
\]
When \(0\le v\le1\), use \(w\ge-1/\sqrt3\) and
\(2\Phi(v)-1\ge 2v\phi(1)\). When \(v\ge1\), retain \(u\ge v\),
where the last normal CDF is at least \(1/2\), and use
\(\int_v^\infty[\phi(u-v)-\phi(u+v)]du
=1/2-\Phi(-2v)\). Both estimates give
\[
 G_{ji}(z)\ge c_r\min(t,1),\qquad
 c_r=\min(q,1)\min\{2\phi(1)\Phi(-1/\sqrt3),\
                            (1/2-\Phi(-2))/2\}>0 .           \tag{FX1}
\]
In particular the simplex sublevel measure of a pair margin
is at most \(C_r u\) for \(u>0\), directly by the one-dimensional
normal-coordinate density for \(u<c_r\) and by total mass for
\(u\ge c_r\).

## The global small-exchange estimate

Take independent Gaussian inputs \(x,z\), with label difference
\(D=1_A(x)-1_T(z)\). Let \(B\) be the measurable swap region.
Remove its part where \(D=0\), which has no effect. Set
\(B_{ij}=B\cap(A_i\times T_j)\) for \(i\ne j\). Exact balance
is equivalent to \(\int_B D\,d\gamma_4=0\).
For \(x\in A_i\), write its nonnegative active \(i,j\) margin as
\[
 M_{ij}(x)=(T_r1_{A_i}-T_r1_{A_j})(x)-(\beta_i-\beta_j).
\]
Its zero set within \(A_i\) is Gaussian null. Indeed the pair
score is real analytic. If it were constant everywhere, balance
and Mehler injectivity would contradict the positive disjoint
cell volumes. Define
\[
 R=\sum_{i\ne j}\int_{B_{ij}}
                          (M_{ij}(x)+G_{ji}(z))\,d\gamma_4 .
\]
Then \(R>0\) for any swap of positive mass. After subtracting the
price term by exact balance, expansion of (SX5) with
\(h=1-2\,1_B\) gives the exact combined stability gain
\[
           2\bigl[Q_r(1_BD)-R\bigr].                         \tag{FX2}
\]

Write \(\theta=(1-r)/(1+r)\) and
\[
 \sigma_A(\eta)
       =\max_{i\ne j}\gamma_2(A_i\cap\{M_{ij}\le\eta\}).
\]
Then \(\sigma_A(\eta)\to0\) as \(\eta\downarrow0\).
On \(B_{ij}\cap\{t>1\}\), (FX1) bounds its mass by \(R/c_r\).
Gaussian hypercontractivity therefore bounds the squared
smoothed norm of that indicator by \((R/c_r)^{1+\theta}\).

For \(B_{ij}\cap\{0\le t\le1\}\), let
\(g(x,s)=\int_{0}^{1}1_{B_{ij}}(x,s,t)d\gamma_1(t)\).
By packing a density bounded by \(\phi(0)\) at the origin,
the first moment in \(t\) of each section is at least
\(g(x,s)^2/(2\phi(0))\). Thus (FX1) and the candidate margin
give
\[
 \|g\|_2^2\le C R,\qquad
 \int M_{ij}(x)g(x,s)\,d\gamma_3(x,s)\le R,\qquad
 C=\frac{2\phi(0)}{c_r}.
\]
The product Mehler kernel has bounded normal factor on \([0,1]^2\),
for example by \(K=(1-r^2)^{-1/2}\exp(r/(1-r^2))\).
By positivity and Fubini, the squared smoothed norm of
\(1_{B_{ij}\cap\{0\le t\le1\}}\) is bounded by
\(K\|T_{\sqrt r}g\|_2^2\), using the remaining three
Gaussian coordinates \(x,s\).

Split \(g=g_0+g_1\) at \(M_{ij}\le\eta\).
Gaussian hypercontractivity with \(p=1+r\) gives
\[
 \begin{split}
 \|T_{\sqrt r}g_0\|_2^2
  &\le \|g_0\|_p^2
   \le C R\,\sigma_A(\eta)^\theta,\\
 \|T_{\sqrt r}g_1\|_2^2
  &\le \|g_1\|_p^2
   \le \|g_1\|_1^{2\theta}\|g_1\|_2^{2(1-\theta)}
   \le C^{1-\theta}R(R/\eta^2)^\theta .
 \end{split}
\]
The second line uses \(\|g_1\|_1\le R/\eta\).
Combining the two terms, then summing the six oriented label
pairs and two normal ranges using Cauchy–Schwarz and
\(|D|^2=2\), gives the explicit bound
\[
 \frac{Q_r(1_BD)}{R}
 \le144\left[
  2K\{C\,\sigma_A(\eta)^\theta+
                 C^{1-\theta}(R/\eta^2)^\theta\}
                       +c_r^{-1-\theta}R^\theta\right].     \tag{FX3}
\]
Choosing \(\eta=R^{1/4}\) makes the right side tend to zero.
Also \(R\le 3\gamma_4(B)\), since the score gaps and price
differences are bounded by one. This proves strict local
loss by (FX2), with no support restriction.

For actual maximizers with rates in a compact interior band,
the decay \(\sup_{A,r}\sigma_A(\eta)\to0\) is uniform.
Otherwise take a strongly convergent subsequence of maximizing
partitions in their active planes and a convergent subsequence
of the centered prices, which have bounded differences.
Scores converge uniformly on compact sets by Mehler smoothing.
The limiting prices make the limit partition a winner, and the
limit is an actual maximizer. A positive limiting measure at
vanishing pair margin would then give a positive-measure
zero set of that limiting pair score. This is ruled out by the
analytic nonconstant argument above. Explicit constants in
(FX3) vary uniformly on that compact correlation band.

## Consequence for increasing score truncations

Let \(S_N(x,z)=D\cdot T_r\Pi_{\le N}D\), the score used in (SX6),
and let \(p_N\) be any price minimizing
\(\mathbb E[-S_N+p_N\cdot D]_+\). Ties may be purified as in
(SX6). The same argument applies when only the candidate score
is truncated and the full simplex score is retained. More
generally suppose \(S_N\to S=D\cdot T_rD\) in \(L^1\).

At the true candidate prices and with zero simplex prices, the
full priced \(S\) is nonnegative. It follows that the minimized
objective tends to zero. The price sequence in the centered
label plane is bounded, because
\(\mathbb E|p\cdot D|=\tfrac19\sum_{i,j}|p_i-p_j|\) and
\(\mathbb E D=0\). Thus on any convergent subsequence of prices,
the limiting full priced score is nonnegative almost everywhere.
It has zero level set of measure zero on the unequal-label
region. For this, condition on \(x\in A_i\) and on the assigned
auxiliary label \(j\ne i\), and use the analytic nonconstant
simplex pair score as a function of \(z\). Hence the negative
or tie region of the approximating priced score tends to zero
in measure there. Any changes chosen on ties obey the same
bound. Every resulting swap either is trivial or strictly
loses for all sufficiently large \(N\), by (FX3).
This conclusion concerns the movements selected by convergence
to the original winner scores. It does not rule out a finite
exchange selected by genuinely different probes.

## Finite radial masks and close active planes

Take two ordinary balanced partitions \(a,b\) on the same Gaussian
plane. Put \(D=a-b\), and let \(B\) be any measurable set with
\(\int_B D\,d\gamma_2=0\). The complementary replacements
\(a-1_BD\) and \(b+1_BD\) are ordinary and balanced. Quadratic
expansion gives their combined gain over \(a,b\),
\[
 -2\langle 1_BD,T_r(1_{B^c}D)\rangle .
 \tag{FX4}
\]
A strictly improving planar mask also gives a strictly improving
mask on two distinct active planes. To see this, take independent
planar \(x,w\), put \(z_\kappa=\kappa x+\sqrt{1-\kappa^2}w\), and
write \(D_\kappa=a(x)-b(z_\kappa)\), \(D_0=a(x)-b(x)\). Both projections
have correlation \(r\) with their own noisy counterparts in the
four-dimensional Gaussian space. As \(\kappa\uparrow1\),
\(D_\kappa\to D_0\) in probability by \(L^1\) continuity of
Gaussian smoothing of the indicators. For each nonzero transfer
vector \(v\) with \(m_v=\Pr(x\in B,D_0=v)>0\), keep only points
of \(\{x\in B,D_0=D_\kappa=v\}\). Trim the finitely many sets
to masses \(\tau_\kappa m_v\), where \(\tau_\kappa\) is the smallest
untrimmed mass ratio among these sets. Atomlessness supplies the
trims and \(\tau_\kappa\to1\). The resulting union \(B_\kappa\)
has exact zero net transfer and
\(1_{B_\kappa}D_\kappa\to1_BD_0\) in Gaussian \(L^2\).
The complementary gain in the product space is again (FX4) with
\(B_\kappa,D_\kappa\), and it converges to the planar gain by
\(L^2\) boundedness of \(T_r\).

### A phase test

Suppose \(b\) is the simplex and \(a\) is the simplex at each
radius turned through an angle \(\alpha(t)\) with
\(|\alpha(t)|\le\pi/6\). If positive and negative shifts each
have positive radial measure, (FX4) strictly improves the
combined energy with \(B=\{\alpha(t)>0\}\). The mask is balanced
because both slices have all three widths equal to \(1/3\).
For a fixed radial pair let \(F(u)\) be the total agreement
of two simplex sectors at relative turn \(u\) under the
von Mises kernel \(k(\theta)=e^{a\cos\theta}\), \(a>0\).
With angular probability measure \(d\theta/(2\pi)\), two
derivatives of the arc integrals give
\[
  F''(u)=\frac{3}{(2\pi)^2}
       \bigl[k(u+2\pi/3)+k(u-2\pi/3)-2k(u)\bigr]<0
       \quad (|u|\le\pi/3).
\]
Here the cosines at both shifted arguments are at most
\(\cos u\) and at least one is strictly less. For shifts \(s>0\)
and \(-t<0\), the integrand in the mixed quadratic
term of (FX4) is \(F(s+t)-F(s)-F(t)+F(0)\). This is
strictly negative by integrating \(F''\) over
\([0,s]\times[0,t]\), and pairs with a zero shift contribute
zero.

For a finite-amplitude numerical control with variable widths,
use the original \(0.963\) exact equal-pair width profile, realizing
it as consecutive arcs with centers \(0,\pm\pi(1+x)/2\) before
the turns. Use the radial mask with survival coordinate between
\(502187566139559/966431000000000\) and \(7/8\). The signed
width integral on this mask is exactly zero in rational arithmetic.
On the untwisted realization this mask gives combined loss
\(0.00002288\), and the bounded radial and angular searches
found no mask with positive combined gain. With turns \(+0.03\)
inside and \(-0.03\) outside, the same mask gives combined gain
\(0.00020946\). The better output improves on the twisted input
by \(0.00036359\) and stays \(0.00012879\) below the simplex.
These figures use floating-point polar Mehler sums and concern
the specified test sources. The positive test isolates phase
misalignment as a source of gain. The untwisted tests leave open
whether a different mask can address width imbalance.
[Exact widths and polar expansion](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)

### An untwisted width test

An opposite-sign pattern in the widths can also give a strict
gain with no angular turns. Fix two distinct positive radii.
Choose two consecutive annuli of Gaussian mass \(\delta\) near
each radius. In order of increasing radius, give label 1 widths
\(1/3+a,1/3-a,1/3+a,1/3-a\) in these four annuli. Keep the
other two widths equal everywhere, and use centered consecutive
arcs with no common turn. Use width \(1/3\) outside the four
annuli. Let \(B\) consist of the first and fourth annuli.
Both complementary replacements with the simplex are exactly
balanced because each retained group contains an equal-mass
increase and decrease.

At each fixed \(r\in(0,1)\) this mask gains for all sufficiently
small \(a>0\) and then all sufficiently small \(\delta>0\).
To prove the sign, divide each signed defect measure by
\(a\delta\), let \(\delta\downarrow0\) at fixed \(a\), and then
let \(a\downarrow0\). The radial limit puts each annulus
measure on its specified circle. The angular derivative of
the consecutive partition at width \(1/3\) is
\[
  \frac12(e_1-e_2)\delta_{\pi/3}
     +\frac12(e_1-e_3)\delta_{-\pi/3}.
\]
Thus the two normalized defect measures tend to \(\mu\) and
\(-\mu\) in this iterated limit, with \(\mu\ne0\) supported on
the two circles. These weak limits pass through the double
Mehler pairing because the kernel is continuous on a common
compact support and the total variations are uniformly
bounded. The Mehler quadratic energy of any nonzero
compactly supported finite signed vector measure is strictly
positive. Indeed, after absorbing the positive Gaussian
factors into the measure, expand the kernel
\(e^{r x\cdot y/(1-r^2)}\) into homogeneous degrees. The energy
is a positive-coefficient sum of squared tensor moments.
Its vanishing would force all polynomial moments of the
weighted measure to vanish and hence the measure to be zero.
The limiting mixed pairing is therefore strictly negative,
as required by (FX4).

For a numerical test at \(r=0.9\), take the four survival
intervals with endpoints \(0.751,0.750,0.749\) and
\(0.251,0.250,0.249\), and \(a=1/10\). The gain in combined
energy is approximately \(2.6693\cdot10^{-7}\). The better
output is still below the simplex by \(1.1553\cdot10^{-4}\).
The experiment used the same polar sums as the phase test.
The analytic sign argument concerns the specified limit of
narrow paired annuli. It does not show that the untwisted
adverse width profile admits an improving mask.
