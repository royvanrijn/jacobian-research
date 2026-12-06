# A tail-asymmetric width family around the .995 fixture

Let \(x(t)\) be the leading width of the exact 158-annulus
[balanced fixture](three_cell_signed_two_mode_no_go_995.json), with radial
coordinate \(t=|z|^2/2\) and ordinary radial measure \(d\nu(t)=e^{-t}dt\).
Put \(b=(1-x)/2\) and set
\[
 u_*=\frac{301891389213}{2199023255552},\qquad
 L=-\log u_*,\qquad \eta=\frac{11}{40}.
\]
Suppose \(h\) is any real measurable function supported on \(t\ge L\), with
\(\int h\,d\nu=0\) and \(|h|\le\eta\). The profile
\[
 p_h=(x,b+h,b-h)
\]
is an ordinary balanced width profile. Every planar Gaussian partition
with this profile satisfies
\[
 S_\rho(T)-S_\rho(A)>19\cdot10^{-9}
 \quad\text{for all }\rho\in[.994988,.9950011].
 \tag{TA1}
\]
On the smaller band \([.994990,.9950006]\) the deficit exceeds \(8\cdot10^{-8}\).
Here \(T\) is the regular three-sector simplex. The angular arrangement is
arbitrary at every radius, including the perturbed radii. The shorter
core below allows arbitrary spectator asymmetry on three quarters of
the radial mass.

For example, write \(u=e^{-t}\) and take
\(h=\eta(2u/u_*-1)1_{\{u\le u_*\}}\). The two spectator widths differ
almost everywhere on the tail. Within each tail annulus the width vector
varies strictly with \(u\). The integrated \(\ell^1\) width deviation
from the fixture is \(\eta u_*>.0377\). The family in (TA1) also includes
arbitrary bounded, measurable, balanced oscillations in that tail.

## The quadratic cost of breaking the spectator symmetry

Use normalized Haar measure in turns. For \(a>0\), let
\(k_a(v)=\exp(a\cos(2\pi v))\) and write
\[
 J_a(p,q)=
 \int_{-p/2}^{p/2}\int_{-q/2}^{q/2}k_a(v-w)\,dv\,dw
\]
for the centered-arc pairing. Differentiating the endpoints gives the
second derivative along any straight width direction \((j,l)\):
\[
 j^2\partial_p^2J_a+2jl\partial_p\partial_qJ_a+l^2\partial_q^2J_a
 =
 \frac12 k_a((p+q)/2)(j+l)^2-
 \frac12 k_a((p-q)/2)(j-l)^2.
 \tag{TA2}
\]
The two pure second derivatives are
\((k_a((p+q)/2)-k_a((p-q)/2))/2\), and the mixed derivative is
\((k_a((p+q)/2)+k_a((p-q)/2))/2\). The formula holds
up to the boundary by continuity.

For fixed radii \(t,s\), follow the two spectator pairings along the
path \(p_{\lambda h}\) for \(0\le\lambda\le1\). Their first derivatives
at zero cancel, since the base widths agree at each radius and the
two perturbations have opposite signs. The fixture has \(x\le89/250\),
hence every perturbed spectator width is at least \(161/500-\eta>0\)
and at most \(1/2+\eta<1\). Put
\(c=\cos(2\pi(161/500-\eta))\). Each sum of two spectator widths lies
in \([2(161/500-\eta),2-2(161/500-\eta)]\). The positive term in (TA2)
therefore has kernel value at most \(e^{ac}\) throughout the path.
Dropping the nonpositive terms, the increase of the sum of the two
pairings is at most
\[
 \frac12 e^{ac}(h(t)+h(s))^2
 \le \eta^2e^{ac}(1_{\{t\ge L\}}+1_{\{s\ge L\}}).
 \tag{TA3}
\]
The leading-label pairing is unchanged. This sign-sensitive bound
uses only the positive curvature from the sums of widths.

## Integrated comparison and correlation interval

At \(\rho_0=199/200\), put \(d=1-\rho_0^2\) and
\(a=2\rho_0\sqrt{ts}/d\). In ordinary Lebesgue radial coordinates the
pairing is weighted by \(d^{-1}e^{-(t+s)/d}dt\,ds\).
For the portion \(t\ge L\) in (TA3), choose \(\alpha=911/1000\) and use
\(2\rho_0c\sqrt{ts}\le\alpha t+\rho_0^2c^2s/\alpha\). With
\[
 A_0=\frac{1-\alpha}{d},\qquad B_0=\frac{1-\rho_0^2c^2/\alpha}{d},
\]
both \(A_0\) and \(B_0\) are positive. Integrating the two symmetric
terms in (TA3) bounds the increase in the full independently aligned
stability by
\[
 \frac{2\eta^2e^{-A_0L}}{d A_0B_0}<\frac7{10^8}.
 \tag{TA4}
\]
Every pair used for the directed angular lower bound in
[ST15](THREE_CELL_BOX_SHAPE_ANGULAR_EXTRACTION.md#exact-exclusion-of-the-995-equal-pair-fixture)
has both radii \(t,s<L\). Indeed the angular sum stops at the last
whole survival annulus above \(17/125\), whose lower survival endpoint
is exactly \(u_*\). The widths at those radii agree with the fixture
and every loss from omitted pairs is nonnegative by circular
rearrangement. Thus the original angular lower bound
\(76523/10^9\) remains valid. The fixture's original aligned excess
is below \(7604/10^8\). Taking the difference and charging (TA4)
gives the common deficit \(m=413/10^9\) at \(\rho_0\).

## Joining the angular comparison at variable correlation

Let \(r_0=199/200\), \(d_r=1-r^2\), and define
\(V=t+s-2\sqrt{ts}\cos(2\pi z)\ge0\), where \(z\) is the relative
angle in turns. The nonnegative angular box loss has layer density
\[
 \frac{4r}{d_r^2}\sqrt{ts}\,w_1(z)
 \sum_i G_i(t,s;z)
 \exp\left(-\frac{t+s}{1+r}-\frac{r}{d_r}V\right),
 \qquad
 w_1(z)=2\pi\sin(2\pi z).
 \tag{TA5}
\]
Here \(G_i\ge0\) is the cumulative signed angular overlap difference
between the centered arcs and the actual sets for label \(i\). Formula
(TA5) is the cross-layer identity in ST6 with the full radial weight.
For \(l\le r\le r_0\), on \(t,s<L\) its ratio to the \(r_0\) layer
density, wherever nonzero, is bounded below by
\[
 \frac l{r_0}\left(\frac{d_{r_0}}{d_l}\right)^2
 \exp\left[-2L\left(\frac1{1+l}-\frac1{1+r_0}\right)\right].
 \tag{TA6}
\]
In fact the factor depending on \(V\) improves throughout this
direction. This bound applies to the actual angular arrangements
whose loss was bounded at \(r_0\).

For \(r_0\le r\le u\), let
\(E=(t+s)/(1+r_0)+(r_0/d_{r_0})V\) and denote by \(\mu_0\) the
angular loss measure (TA5) at \(r_0\) on the core square. Write
\(J=\int d\mu_0\). Since \(G_i(t,s;z)\le z\min(p_i(t),p_i(s))\),
\(\sum_i\min(p_i(t),p_i(s))\le1\), and
\(\int_0^{1/2}z w_1(z)\,dz=1/2\), the exponent tail satisfies
\[
 \mu_0(E>k)\le C e^{-k},\qquad C=\frac{8r_0 L^3}{9d_{r_0}^2}.
\]
Thus for every \(K\ge0\), \(\int E\,d\mu_0\le KJ+Ce^{-K}\) by
integrating this tail starting at \(K\). The radial prefactor and
the term depending on \(t+s\) in (TA5) improve to the right, and
\((r_0/d_{r_0})V\le E\). Jensen's inequality for \(\mu_0/J\)
therefore gives the right-hand reserve
\[
 J\exp\left[-\frac{d_{r_0}}{r_0}
       \left(\frac{u}{d_u}-\frac{r_0}{d_{r_0}}\right)
       \left(K+\frac{Ce^{-K}}{J}\right)\right].
 \tag{TA7}
\]
The right side increases in \(J\). Use \(J=76523/10^9\) as its
directed lower bound and \(K=21\) for the original core. This
retains a contribution from every exponent level.

The adjusted aligned excess retains the same complete profile at all
rates. For the unperturbed profile the directed polar computation
bounds the excess by \(7606/10^8\) at \(l=.994988\), and by
\(7604/10^8\) at \(r_0,u=.9950011\). The unperturbed aligned
stability is a sum of three OU quadratic forms of fixed indicators.
Even though the centered arcs can overlap, it is convex in
correlation by Hermite positivity. The exact simplex formula (D0)
in the [deficit comparison](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)
bounds its second derivative throughout the band by \(500\).
The aligned excess on either side is thus at most the maximum of
its endpoint bounds plus \(500/8\) times the squared rate length.
Finally, the asymmetric increase in (TA4) throughout \([l,u]\) is
bounded by
\[
 \frac{2\eta^2 d_l}
 {(1-\alpha)(1-u^2c^2/\alpha)}
 \exp\left(-\frac{(1-\alpha)L}{d_l}\right).
 \tag{TA8}
\]
This substitutes \(d_l\) in the numerator and exponential and \(u\)
in the decreasing denominator, in the bounded expression from (TA4).
The two endpoint comparisons subtract the full aligned excess and
(TA8) from (TA6) and (TA7). The resulting margins prove (TA1).
Using the two inner endpoints for (TA6) through (TA8) gives the
stated stronger inner reserve.

## Asymmetry on three quarters of the radial mass

Use \(L_1=\log(4/3)\) and \(L_2=-\log u_*\). Allow any measurable
\(h\) with \(\int h\,d\nu=0\) and with absolute value bounded by
\(0,.212,.278\) on
\([0,L_1),[L_1,L_2),[L_2,\infty)\), respectively. Then every
ordinary angular realization of \(p_h=(x,b+h,b-h)\) has
\[
 S_\rho(T)-S_\rho(A)>30\cdot10^{-9}\quad
       (\rho\in[.994988,.9950016]).
 \tag{TA9}
\]
Use the first 105 fixture annuli, ending at survival \(3/4\).
Restrict both radii to those annuli and replay (ST15), using the
same price fractions and tangents restricted to those rows.
This leaves 630 subpanels. The directed angular loss in the core
is still greater than \(76523/10^9\), with a lower endpoint above
\(7.65231064\cdot10^{-5}\). Circular rearrangement allows all
exterior pair losses to be omitted in this lower bound.

To upper-bound the aligned cost, let \(I_0,I_1,I_2\) be the three
radial intervals indexed outward, \(\eta_i\) their amplitude
bounds, and \(b_i=.335,.3225,.322\) the respective certified
lower widths from the fixture. Taylor's inequality (TA2)
gives an upper cost on each \(I_i\times I_j\) of
\((\eta_i+\eta_j)^2 e^{a c_{ij}}/2\), where
\(c_{ij}=\cos(\pi(b_i+b_j-\eta_i-\eta_j))\). Both the sum of widths and two minus that sum are at least
\(b_i+b_j-\eta_i-\eta_j\).
Use the exponential split \(2r c_{ij}\sqrt{ts}\le
\alpha_{ij}t+r^2c_{ij}^2s/\alpha_{ij}\). For the five ordered
representatives \((1,0),(1,1),(2,0),(2,1),(2,2)\), choose
\(\alpha_{ij}=.049,.765,.137,.775,.957\), respectively.
The enclosure of the full cost on \([l,u]=[.994988,.9950016]\)
is the sum of the five terms
\[
 \frac{(2-1_{i=j})(\eta_i+\eta_j)^2}{2d_u}
  \int_{I_i}e^{-A_{ij}t}\,dt\int_{I_j}e^{-B_{ij}s}\,ds,
 \quad
 A_{ij}=\frac{1-\alpha_{ij}}{d_l},\quad
 B_{ij}=\frac{1-u^2c_{ij}^2/\alpha_{ij}}{d_l}.
\]
It is less than \(5.7\cdot10^{-8}\). The factor \(2-1_{i=j}\)
counts the other order when the two intervals differ. Complete
the join with (TA6) and (TA7) at \(L=L_1\) and \(K=15\). Recompute
the polar upper at \(.9950016\), which stays below \(7604/10^8\).
The full-rate margins prove (TA9).

The explicit example \(h=.212(2u/(3/4)-1)1_{\{u\le3/4\}}\),
with \(u=e^{-t}\), has integrated \(\ell^1\) width deviation
\(.159\). Its spectator widths differ almost everywhere on these
three quarters of the radial mass. The result allows arbitrary
measurable radial widths in the stated bounds and arbitrary angular
assignments.

The replay verifies the fixture cutoffs, width caps, angular transfer,
complete aligned excess at the outer endpoints, and the continuous-rate
margins. The angular comparison at \(r_0\) uses the separate core replay.

[Directed constants and exact fixture checks](check_three_cell_asymmetric_995_tail.py)
· [Directed core comparison](check_three_cell_equal_width_reserve_995.py).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_asymmetric_995_tail.py
.venv/bin/python -Bu research/plurality-stability/check_three_cell_equal_width_reserve_995.py --annuli 105 --jobs 10
~~~


## Three independent leading-width directions

Write \(u_j\) for the fixture's decreasing survival endpoints and
\(x_j\) for the leading width on \((u_{j+1},u_j]\), with zero-based
indices. Let
\[
 J_1=[105,111),\qquad J_2=[111,120),\qquad J_3=[120,147).
\]
For \(j\in J_k\), split \((u_{j+1},u_j]\) into four equal
intervals. Starting from the larger survival value, put \(h_k\)
equal to
\[
 (-3,-1,1,3)\,\frac{x_{j+1}-x_{j-1}}{16}
\]
on the four successive intervals. Set \(h_k=0\) on other annuli.
The three functions have disjoint support and zero mean on
each original annulus. Each has absolute value below \(.000586\).

For independent \(\lambda_k\in[0,30]\), write \(H=-\sum_k\lambda_k h_k\).
Let \(g\) have zero Gaussian radial mean and satisfy
\[
 |g|+|H|/2\le \eta(t),\qquad
 \eta=0,\ .212,\ .278\quad
 \text{on }[0,L_1),[L_1,L_2),[L_2,\infty)\text{ respectively}.
\]
For every ordinary angular realization \(A\) of
\[
 (x+H,\ b-H/2+g,\ b-H/2-g),
\]
one has
\[
 S_\rho(T)-S_\rho(A)>30\cdot10^{-9}
 \qquad(\rho\in[.994988,.9950016]).
 \tag{TA10}
\]
The width law is balanced and remains in the simplex. Thus the
leading width can move in three independent directions on the
same tail that admits arbitrary spectator asymmetry.

For the proof let \(U_\rho(p)\) be the aligned stability at the
fixture widths and \(d_k=(h_k,-h_k/2,-h_k/2)\). We first prove
\[
 D U_\rho(p)[d_k]>3.5\cdot10^{-8}\qquad(k=1,2,3)                 \tag{TA11}
\]
throughout the band. Let \(B_i,C_i\) be the fixed centered arc
indicators for \(p,p+d_k\). Their summed \(L^1(\gamma)\) distance
is \(m_k=2\int |h_k|\,d\nu\), and they differ only at physical
radius below two because \(L_2<2\). The rate derivative of the
difference of the aligned stabilities is the sum of
\(\langle C_i-B_i,\partial_\rho T_\rho(C_i+B_i)\rangle\).
At physical point \(z\) with \(|z|<2\), the centered derivative
of the log of the conditional Gaussian density is
\[
 \frac{z\cdot Z}{\sqrt{1-\rho^2}}+
 \frac{\rho(2-|Z|^2)}{1-\rho^2},
 \qquad Z\sim N(0,I_2).
\]
Subtract one from \(C_i+B_i\) in the score derivative and use its
resulting bound one. The expected absolute log derivative is
at most \(2\sqrt{2/\pi}/\sqrt{1-\rho^2}
+4\rho/(\mathrm e(1-\rho^2))<170\) on the band. Thus the
aligned gain along \(d_k\) changes by at most
\(170m_k |\rho-.995|\).

Let \(l=.994988,u=.9950016\), \(d_r=1-r^2\), and abbreviate
\[
 \mathcal B(c,\alpha)=
 \frac{d_l}{(1-\alpha)(1-u^2c^2/\alpha)}
       \exp[-(1-\alpha)L_1/d_l].
\]
For \(c>0\) and \(u^2c^2<\alpha<1\) this bounds the integral
of \(d_\rho^{-1}e^{-(t+s)/d_\rho}e^{2\rho c\sqrt{ts}/d_\rho}\)
over \(t\ge L_1\), \(s\ge0\), by the split used in (TA4).
Set \(M=.000586\). Along \(p+\theta d_k\) for
\(0\le\theta\le1\), the cosine in the positive
term of (TA2) is at most \(.52\) when either endpoint
actually moves. For the leading label the sum of the two widths
is at least \(.330-M\) and at most \(2(.356+M)<1\).
For the spectators it is at least \(1-.356-M\) and at most one
after taking the shorter of the sum and its complement from two.
Therefore (TA2) gives an upper second derivative
\(C=3M^2\mathcal B(.52,.36)<10^{-14}\). Here
\((h_k(t)+h_k(s))^2\le 2M^2(1_{t\ge L_1}+1_{s\ge L_1})\)
and the three squared velocities sum to \(3/2\) times this
square. Taylor's inequality proves
\[
 D U_\rho(p)[d_k]\ge U_{.995}(p+d_k)-U_{.995}(p)
                  -170m_k |\rho-.995|-C/2.
\]
The polar replay gives lower bounds \(6.9872\cdot10^{-8}\),
\(4.3705\cdot10^{-8}\), and \(3.7058\cdot10^{-8}\) for these
three differences after the charges. This proves (TA11).

For the full width change in (TA10), the linear term for \(g\)
vanishes by symmetry of the two spectator scores at the
reference. The remaining linear term is at most
\(-3.5\cdot10^{-8}\sum_k\lambda_k\) by (TA11).
Along this change the spectator positive quadratic term is
bounded by exactly the same tiered charge used for (TA9),
because each spectator displacement is bounded by \(\eta(t)\).
For the leading label, let \(\Lambda=\max_k\lambda_k\).
Then \(|H|\le\Lambda M<.018\), the relevant width sums
are at least \(.330-.018\) and at most \(2(.356+.018)<1\),
and their kernel exponent coefficient is below \(.57\).
The leading contribution after Taylor integration is at most
\(\Lambda^2 M^2\mathcal B(.57,.45)<2.937\cdot10^{-15}\Lambda^2\).
This is absorbed by the negative linear term, since
\(\Lambda\le30\) and \(\Lambda\le\sum_k\lambda_k\).
The core of the width profile is unchanged. Apply the same
nonnegative angular loss comparison and rate join as in (TA9)
to prove (TA10).

For the forward choice \(p+d_1+d_2+d_3\), all original annulus
means are preserved, and all width changes have size below
\(.000586\). At \(\rho=.995\), its independently aligned excess
lies between \(7.6575\cdot10^{-5}\) and \(7.6579\cdot10^{-5}\).
In particular it exceeds the lower bound certified in the
core-only replay. That lower certificate alone gives no
comparison for this forward profile. The actual angular
deficit of its ordinary realizations can exceed that bound.

[Directed replay of the leading directions and the forward witness](check_three_cell_asymmetric_995_leading.py).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_asymmetric_995_leading.py
~~~


### A wider band when the leading coefficient is at least ten

For the width laws of (TA10) with all three \(\lambda_k\in[10,30]\),
\[
 S_\rho(T)-S_\rho(A)>5\cdot10^{-7}
       \qquad(\rho\in[.99488,.995016]).
 \tag{TA12}
\]
At \(\lambda_1=\lambda_2=\lambda_3=10\) and \(g=0\), the aligned
excess is nevertheless greater than \(7.35\cdot10^{-6}\) on
this entire band.

Use the same reference profiles and write \(F_k(\rho)=
U_\rho(p+d_k)-U_\rho(p)\). With \(d=1-\rho^2\), let \(L_1'\)
and \(L_2'\) denote the first and second rate derivatives of the
log conditional Gaussian density at fixed physical input \(z\) and
fixed observation. For the standard conditional variable \(Z\),
\[
 L_1'=\frac{z\cdot Z}{\sqrt d}+\frac{\rho(2-|Z|^2)}d,\qquad
 L_2'=-\frac{|z|^2}{d}+\frac{4\rho z\cdot Z}{d^{3/2}}
     +\frac{(1+\rho^2)(2-|Z|^2)-2\rho^2|Z|^2}{d^2}.
\]
In this computation \(Z'=-z/\sqrt d+\rho Z/d\). Differentiate
the conditional density twice, use \(C_i+B_i-1\) and the
identity \(\mathbb E[(L_1')^2+L_2']=0\). For \(|z|\le2\) the
absolute expectation is bounded by
\[
 \mathbb E|(L_1')^2+L_2'|
 \le \frac8d+\frac{8\rho\sqrt{2/\pi}}{d^{3/2}}
       +\frac{8\rho^2+4(1+\rho^2)/\mathrm e}{d^2}
 <125000
\]
on the wider band. The two summands in \(L_1'\) have zero
covariance by oddness, and \(\mathbb E|2-|Z|^2|=4/\mathrm e\).
It follows that \(|F_k''|\le125000m_k\). Use the two directed
polar heads at the new endpoints and subtract
\(125000m_k(.995016-.99488)^2/8\) to bound \(F_k\) from below
on the entire band. As before, (TA2) pays an upper second
derivative along the width change. This gives
\[
 D U_\rho(p)[d_k]>
 (1.4998,\ 1.2883,\ 2.0112)_k\,10^{-7}.
\]
The remaining leading quadratic coefficient is below
\(4.186\cdot10^{-15}\). Subtract thirty times that coefficient
from each directional bound, and multiply their sum by ten.
This leaves a uniform improvement above \(4.799\cdot10^{-6}\).
As in (TA9), the spectator cost is bounded over the entire
band by the five radial rectangles, now below \(8.30\cdot10^{-8}\).
Apply the angular comparisons (TA6) and (TA7) at the new
endpoints, with \(K=15\), and the aligned excess chord with
the wider endpoint heads and the simplex curvature bound 500.
The two directed margins exceed \(5.5948\cdot10^{-7}\) and
\(1.3863\cdot10^{-6}\), respectively.

For the positive aligned excess at coefficient ten, use the
four rate nodes \(.99488,.99494,.995,.995016\). At each node
compute the lower polar head for the fixed witness.
On each interval, the upper second derivative of the aligned
excess is below 25000. Indeed the simplex second derivative
is nonnegative, the total Hermite mass of the aligned
indicators is one, and
\(n(n-1)\rho^{n-2}\le (2/(\mathrm e\rho(1-\rho)))^2<25000\).
Subtract \(25000(\Delta\rho)^2/8\) from the smaller endpoint
head. This gives the stated positive excess on the entire band.

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_asymmetric_995_leading.py --wide
~~~


## Independently changed leading widths with fine radial balance

Keep (TA12)'s \(h_k\), \(\eta(t)\), and correlation band
\([.99488,.995016]\). Choose the three coefficients independently
in \([21/2,200]\). Subdivide annuli 105 through 146 into intervals
of physical radius \(R=\sqrt{2t}\) of lengths at most \(10^{-6}\).
Let \(h\) be any measurable function supported on those annuli,
with \(|h|\le .01\) and mean zero on every such interval for the
ordinary radial measure. Write \(H=-\sum_k\lambda_k h_k+h\).
For any mean-zero \(g\) with \(|g|+|H|/2\le\eta(t)\), every
ordinary angular realization of
\[
 (x+H,\ b-H/2+g,\ b-H/2-g)
\]
has simplex deficit greater than \(5\cdot10^{-7}\) throughout the
band.                                                         \(\tag{TA13}\)

The widths stay in the simplex and preserve all three masses.
The original core angular certificate is unchanged. The two
spectator directions are charged exactly the tiered cost used
in (TA12). Their first variation in \(g\) cancels. Put
\(D_k=DU_\rho(p)[d_k]\) with the same \(U_\rho,p,d_k\) as in (TA12).
The three stored lower bounds for \(D_k\) hold throughout the band.

For the added leading perturbation, its first variation is
\(2\int (U_1(R,\pi x)-U_2(R,\pi b)) h\,d\nu\), using each
label's own centered frame for \(U_i=T_\rho1_{\mathrm{arc}_i}\).
The angles in this expression are fixed within each original
annulus. The global Lipschitz bound on these scores in any unit
direction is \(\rho/\sqrt{2\pi(1-\rho^2)}<5\). On each fine interval
subtract the coefficient at its midpoint. The bound on its
oscillation from the midpoint is at most \(10\cdot10^{-6}\).
The mean-zero property therefore bounds the absolute first
variation by \(10^{-7}\).

Let \(M=.000586\), \(\Lambda=\max_k\lambda_k\). Disjoint support
gives \(|H|\le \Lambda M+.01\). The leading width sum of any
affected pair stays between \(.330-200M-.01\) and
\(2(.356+200M+.01)<1\) on the width segment. Thus the positive
cosine coefficient in (TA2) is at most \(.805\).
As in (TA10), the leading Taylor cost is at most
\((\Lambda M+.01)^2\mathcal B(.805,.758)\), with \(\mathcal B\)
now using the endpoints of (TA12). In particular the total
improvement in the leading term exceeds \(10\sum_k D_k\) by at
least
\[
 \left(\frac{21}2-10\right)\sum_k D_k
 +\left(\Lambda-\frac{21}2\right)\min_k D_k
 -10^{-7}-(\Lambda M+.01)^2\mathcal B(.805,.758).
\]
Use the directed lower bounds on the \(D_k\) and check the two
endpoints \(\Lambda=21/2,200\) by concavity. Both values exceed
\(5\cdot10^{-8}\). This dominates the original leading credit
in (TA12), so its full angular and radial rate join applies.
The larger coefficient range and the arbitrary fine \(h\) are
available simultaneously. A nonzero mean-zero sawtooth in the
survival variable on each fine interval gives nonconstant
widths inside those intervals, with \(g\) available to break
spectator equality independently. The angular assignment need
not vary smoothly.

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_asymmetric_995_fine_leading.py
~~~

[Directed incremental guards](check_three_cell_asymmetric_995_fine_leading.py)
· [Directed TA12 premises](check_three_cell_asymmetric_995_leading.py).


## Combine the leading changes with arbitrary core variation

For the same band as (TA13), retain its tail law on
\(R\ge\sqrt{2\log(4/3)}\). On the complementary core split each
original fixture annulus into panels of physical radial length
at most \(10^{-4}\). Suppose the width law \(p\) of an ordinary
balanced planar partition \(A\), after averaging in radius
within these panels, satisfies
\[
 e_p=\frac12\int_{\mathrm{core}}\sum_i|\bar p_i-p_i^0|\,d\nu
       \le10^{-8},
\]
where \(p^0=(x,b,b)\) is the original core. The widths before
averaging may break spectator symmetry and vary arbitrarily
within the core panels. If \(\mathcal P(A)\le11/5\), then
\[
 S_\rho(T)-S_\rho(A)>1.2\cdot10^{-7}
       \qquad(.99488\le\rho\le .995016).                         \tag{TA14}
\]
The perimeter condition holds in particular at any actual right contact
on this band.

Indeed, average the indicator vector on these panels at fixed
angle, leaving the tail unchanged. The quadratic radial
averaging inequality (FW4) bounds the stability change by
\(4L_\rho(11/5)\,10^{-8}<3.52\cdot10^{-7}\).
Recolor the averaged widths to the fixture widths on the
core, as in (ST30). The ordinary mass constraints hold before
and after this operation because the (TA13) tail, together
with the fixture core, is balanced. Fractional assignments
with the target widths can be approximated weakly by ordinary
partitions with those exact widths, by partitioning each circle
into short intervals and purifying its label masses. The
stability converges by compactness of \(T_\rho\). The summed
Gaussian \(L^1\) change in the recoloring is \(2e_p\) and the
stability change at most \(2e_p\), since the combined scores
are in \([0,2]\) and the individual differences have zero mean.
Subtract both costs from the (TA13) reserve. Directed endpoint
checks give \(L_\rho<4\) and \(S'_\rho(T)<(11/5)^2\)
throughout this band. Apply (IB2) for the asserted right-contact
perimeter bound.

[Quadratic radial averaging (FW4)](THREE_CELL_D900_CYCLIC_FIXTURE_WIDTH_FAMILY.md#quadratic-radial-averaging-for-the-asymmetric-995-family)
· [Core width transfer (ST30)](THREE_CELL_BOX_SHAPE_ANGULAR_EXTRACTION.md#combining-the-core-and-tail-perturbations)
· [Perimeter bound (IB2)](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux).


## Independent mean perturbations on the entire tail

Keep the original core widths up to annulus 105 and the tail spectator
envelope \(\eta=.212\) on annuli 105 through 146 and \(\eta=.278\)
thereafter. Let \(I_j\), \(105\le j\le157\), be the 53 original tail
annuli, \(m_j=\nu(I_j)\), and let \(v_j\) be the following rational
balanced sign profile. Its positive set is
\[
 \{105,106,107,108,112,113,114,122,123,124,126,127,128,
   130,131,134,135,137,139,141,142,143,146,147,150,151,152,156\}.
\]
It equals \(1\) on this set and \(-1\) on the other tail annuli
except for annulus 154. Define \(v_{154}\) by
\(\sum_j m_jv_j=0\). The replay verifies \(|v_{154}|\le1\).

Write \(H^0(t)=.0012\,v_j\) on \(I_j\). Choose independent real
means \(h_j\in[-.0002,.0002]\) with \(\sum_jm_jh_j=0\).
The leading perturbation can be \(H=H^0+h_j\) on \(I_j\).
It can also be any measurable \(H\) with the same bound
\(|H-H^0|\le.0002\) and mean \(H^0+h_j\) on each panel of a
subdivision of \(I_j\) of physical radial lengths at most
\(10^{-5}\). Take any measurable radial \(g\) with
\(\int g\,d\nu=0\) and \(|g|+|H|/2\le\eta\) in the tail.
Set both perturbations zero on the core. The widths are
\[
 (x+H,\ b-H/2+g,\ b-H/2-g).
\]
Throughout the band \([.99488,.995016]\) every ordinary angular
realization \(A\) of these widths has
\[
 S_\rho(T)-S_\rho(A)>1.4\cdot10^{-6}.
\]
For the subfamily \(|g|\le.0001\), the independently centered
arc objective nevertheless satisfies
\[
 U_\rho(p)-S_\rho(T)>1.2\cdot10^{-5}.
 \tag{TA15}
\]
There are 52 independent balanced leading means, including means
on the outermost annuli. The three leading directions of (TA10)
are no longer imposed. The adverse aligned subfamily includes
independent measurable spectator asymmetry.

### Directed linear price and angular comparison

At the equal-spectator fixture the first variation in \(g\)
vanishes. Denote the pointwise leading price at rate \(r\) by
\(P_r(t)=2(U_1(R,\pi x(t))-U_2(R,\pi b(t)))\) with
\(R=\sqrt{2t}\), where the \(U_i\) are the conditional scores
of the individually centered reference arcs. Write
\(P_{r,j}=\int_{I_j}P_r\,d\nu\). Formula (JR8) gives the finite
derivative computation described in (ST34). It remains valid for
all tail radii, including the unbounded final annulus.

Use 4100 degrees and 240 harmonics. In the retained degrees,
if \(m_0\) is the first omitted admissible positive harmonic,
the coefficient ratio
\(b_{n,m+2}/b_{n,m}=(n-m)/(n+m+2)\) decreases in \(m\).
The omitted angular part of a single-label price without its
outer factor \(2(1-r^2)r^n\mu_n(I_j)\) is at most
\[
 \frac{2b_{n,m_0}}
 {\pi m_0(1-(n-m_0)/(n+m_0+2))}.
\]
Here the factor two counts signed harmonics and
\(|c_m(w)|\le1/(\pi m)\). For the omitted degrees, the angular
sum is at most \(2+\log(n+1)\), using \(b_{n,m}\le1\) and
the harmonic series bound. A linear upper bound on this logarithm
at the first omitted degree gives an explicit geometric tail.
The combined error is below \(2\cdot10^{-7}\) in each
integrated annular price. This uses only \(\mu_n(I_j)\le1\)
in the error bounds.

For the annular means the first variation at either endpoint
is bounded above by
\[
 .0012\sum_j P_{r,j}v_j+
 .0002\sum_j\big|P_{r,j}+.0044m_j\big|.
\]
The common price in the second term multiplies the exact
balance equation on the \(h_j\). Between endpoints use the
absolute second derivative of the conditional Gaussian score.
From the logarithmic derivatives in (TA12), the pointwise
bound on \(P_r''\) is
\[
 2\left[
 \frac{2R^2}{d_u}
 +\frac{4u\sqrt{2/\pi}\,R}{d_u^{3/2}}
 +\frac{8u^2+4(1+u^2)/\mathrm e}{d_u^2}
 \right],
\]
where \(u=.995016\) and \(d_u=1-u^2\). The indicators are
centered by \(1/2\) inside each second derivative. With
\(L=\log(4/3)\), integrate \(R^2=2t\) exactly on the tail
and use \(R\le t+1\) for the term linear in \(R\). Multiplying
by \(.0014(u-l)^2/8\) bounds the rate chord error for every
annular mean vector in the box. On each refined panel subtract
\(P_r\) at the physical midpoint. The radial Lipschitz bound
is \(4u/\sqrt{2\pi d_u}<16\), so the panel debit is at most
\(8\cdot10^{-5}\cdot .0014\cdot(3/4)\).

The positive leading Taylor term in (TA2) uses the global
cosine cap \(.52\) when the perturbed endpoint is in the tail.
With the tilt \(.36\), the resulting Gaussian bound on this
term is the same one as in (TA12) with \(|H|\le.0014\).
The uniform leading credit after this term and the chord and
panel debits exceeds \(5.6544\cdot10^{-6}\).
The five original spectator rectangles contribute less than
\(8.30\cdot10^{-8}\) by (TA12). The angular reserve on the
unchanged core is \(76523/10^9\) at \(.995\). Apply (TA6) on
the left and (TA7) at cutoff 15 on the right, and use the exact
aligned upper heads and the relative simplex curvature bound
500 for the base profile on the two slabs. The directed join
gives ordinary deficit above \(1.4145\cdot10^{-6}\).

### Positive aligned excess on the subfamily

At the nominal law \(x+H^0\) with equal spectators, the four
directed aligned lower heads and the curvature bound 25000
from (TA12) give a continuous lower bound for the aligned
excess. Compare any prescribed \(h,g\) to this nominal law.
The nominal leading score prices at \(.995\) are computed by
the same polar derivative. Their total absolute contribution
is bounded by the amplitude \(.0002\) times the sum of their
absolute integrated prices. Add the absolute first rate
derivative bound
\(2(\sqrt{2/\pi}\,R/\sqrt{d_u}+4u/(\mathrm e d_u))\)
and the analogous fine-panel debit. The nominal spectator
first variation again cancels. In (TA2) discard the positive
term and bound the negative term by the row at cosine one.
The sum of squared width deviations from the nominal law
is \(\tfrac32(H-H^0)^2+2g^2\). The row bound integrates
against \(2+2u\sqrt{\pi t/d_u}\), using
\(2\sqrt t\le t+1\) on the tail. These debits leave a directed
aligned excess greater than \(1.6349\cdot10^{-5}\) for the
whole subfamily.

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_independent_tail_995.py
~~~

[Exact fixture](three_cell_signed_two_mode_no_go_995.json)
· [Directed tail replay](check_three_cell_independent_tail_995.py)
· [Polar expansion (JR8)](THREE_CELL_JOINT_RADIAL_DUAL.md#exact-finite-joint-feasibility)
· [Core price formula (ST34)](THREE_CELL_BOX_SHAPE_ANGULAR_EXTRACTION.md#independent-core-mean-directions-without-a-sign-condition).
