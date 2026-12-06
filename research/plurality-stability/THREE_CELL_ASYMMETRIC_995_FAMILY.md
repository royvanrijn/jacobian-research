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
