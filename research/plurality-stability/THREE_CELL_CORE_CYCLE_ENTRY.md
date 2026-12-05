# Core cycles and a centered truncated-arm entry test

We consider actual balanced planar Gaussian noise-stability maximizers
\(A\) at a right contact, so
\(S_r(A)=S_r(T)\) and \(S'_r(A)\le S'_r(T)\) for the centered regular
tripod \(T\). The bounded cut in
[(BCN2)](THREE_CELL_BINARY_COLLAR_NETWORK.md#one-central-network-component-meets-all-three-cuts)
selects one connected finite interface component meeting the three
exits. We give its cycle count with and without ordinary trivalence,
after suppressing degree two. The quantitative entry test that
follows has no junction hypothesis.

## Both two-sided and four-sided faces must be considered

Let the component have three leaves on the cut, one per interface tag,
and have \(v\) interior trivalent vertices. Write \(b\) for the number
of bounded faces of this connected graph in the plane, temporarily
ignoring the other interface components. The halfedge count and Euler
identity give
\[
  \#\text{edges}=\frac{3v+3}{2},\qquad v=1+2b.
\]
If \(b=0\) the graph is a three-arm tree with one interior junction.
Each arm has a constant tag, since passing through a regular
degree-two point preserves its pair of labels. More generally, if
the component is a tree and each interior vertex has degree at least
two, the degree identity is
\(\sum_{\mathrm{interior}}(\deg-2)=1\). This forces the same
conclusion about the unique vertex of degree three even without an
a priori valence bound.

In the trivalent case with \(b>0\), write \(d(F)\) for the boundary
length in edges, counting repetitions, of a face of the finite graph.
Along every bounded face the two neighboring labels alternate:
its own label occurs in one sector at each trivalent vertex and
the two incident outside labels are distinct. Its boundary walk
therefore has even length. It cannot visit a vertex twice, because
the face would then occupy two sectors with different labels.
Ignoring compact additional components inside such a face does
not change the labels in its boundary sectors. The three leaf
edges contribute six incidences to the unbounded face. When
there is a cycle, at least one other edge occurs in that boundary
walk. Otherwise the three leaf edges would all share an interior
endpoint and exhaust its degree. Thus \(d(F_\infty)>6\). Since the
sum of all face lengths is twice the number of edges, we obtain
\[
                  \sum_{F\ne F_\infty}(6-d(F))
                                      =d(F_\infty)-6>0.        \tag{CT1}
\]
There is a bounded face with two or four sides. The four-sided
alternative is essential. Color the faces of the cube with three
labels, assigning each pair of opposite faces one label. Regard
its graph as embedded on the sphere and remove a small open disk
around one vertex. The retained graph in the complementary disk
has three different tagged exits, seven trivalent vertices, and
three bounded faces, all quadrilaterals. This is a combinatorial
example about the exit tags and interior degrees.

If higher-valence vertices are present, let
\(\Delta=\sum_{\rm interior}(\deg-3)\) after suppressing degree two.
The label-incidence parity in (BCN2) precludes an interior leaf.
The degree and Euler counts now give \(2\#\mathrm{edges}
=6b+6-2\Delta\). The right side in (CT1) becomes
\(d(F_\infty)-6+2\Delta>0\). There is still a face of boundary
length at most five, counted with multiplicity. The even length
and simple-cycle claims rely on ordinary trivalence.

The local finite-window lens experiment permits even the two-sided
face. Exactly balanced window-local maximizers with arbitrarily
short two-junction lenses can be sustained by the same label
outside the edit windows. The
[short-lens comparison](THREE_CELL_SHORT_LENS_EXTERIOR_CURVATURE.md)
identifies its negative exterior score curvature as the term to pay.
The
[source-corridor test](THREE_CELL_SHORT_LENS_SOURCE_CORRIDORS.md)
bounds the additional same-label mass a lens needs and gives a
balanced recoloring test on a larger region, applicable to either
face shape if its source bounds hold.
[Window-local counterexample](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md)

## Quantitative entry with an arbitrary core

Let \(B\) be an auxiliary radial graph partition centered at the
origin with three ray angles \(\theta_e(t)\) relative to a regular
tripod, where \(t\) is physical radius. Assume local absolute
continuity on \(t>0\) and
\[
 |\theta_e|\le3/50,\qquad |t\theta_e'|\le8/25 .
\]
Let \(\ell\) be the total Euclidean length along these arms where
the oriented tags fail to match those of \(A\). Put
\(m=\gamma_2(A\ne B)\) and
\(E=\sum_e\int_0^\infty \phi(t)|t\theta'_e(t)|^2\,dt\).
Throughout \(0<r<1\), if \(A\) is an actual right contact, then
\[
 \begin{split}
 E&\le 510\ell+17500h m^2,\\
 d(A,\operatorname{Orb}T)&\le
           \frac52m+\frac{31}{100}\sqrt{510\ell+17500h m^2}.
 \end{split}                                                    \tag{CT2}
\]
Here \(h=\sqrt{1-r^2}\) and \(d\) is Gaussian label distance. The
mismatch may have unbounded support.

For instance, suppose outside the centered disk of radius \(a\),
the full partition is given by the three ordered tagged graphs
with the displayed angle and slope bounds. Extend the angles
constantly inside \(a\). This adds \(3a\) to the missing length
and permits arbitrary contents of the core, with
\(m\le1-e^{-a^2/2}\le a^2/2\). For \(a\le1/100\) this gives
\[
      d(A,\operatorname{Orb}T)\le 13\sqrt a.                    \tag{CT3}
\]
Thus any available strict local simplex basin of Gaussian label
radius \(d_0\) accepts this chart when
\(a<\min\{1/100,(d_0/13)^2\}\). For compact extra defects outside
the core, use their Gaussian mass and any missing tagged length
as additional errors in (CT2). This centered test applies up to
any fixed interior correlation and allows any junction configuration
inside the core.

Retaining \(r/(1+r)\) in the self-arm angular loss improves the
coefficient \(.01\) in the slope-budget proof to \(.04\)
throughout \([.90,.91]\). Indeed the net coefficient is bounded
below by
\[
 \frac{2}{1+\sqrt{1+(8/25)^2}}
 -(1+(8/25)^2)\frac{r}{1+r}
 - .413712\,r(2-r),
\]
which decreases in \(r\) on this band and is greater than \(.04\)
at \(.91\). For the arbitrary-core chart this gives
\(d(A,\operatorname{Orb}T)\le(61/10)\sqrt a\) for \(a\le1/100\).
The existing basin on that band accepts \(a\le 1/250000000\)
in physical Gaussian coordinates. This threshold pertains to
entry once the truncated chart is supplied.
[Local basin throughout \([.90,.91]\)](THREE_CELL_LARGER_WINNER_BASIN.md)

### Slope budget

Let \(\mathcal L_r\) be the positive tagged surface interaction of
[(LO5)](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#the-label-plane-surface-interaction).
It gives
\(\mathcal L_r(A)\le S'_r(A)\le S'_r(T)=\mathcal L_r(T)\).
Write \(c_h=(2\pi h)^{-1}\), and \(\zeta_e=R_{\theta_e}u_e\) for
the three polar directions. The self-arm calculation (SL1) and the
cross-arm Hardy estimate (SL3) apply without a translation error.
Their kernel computations hold for all \(0<r<1\). In detail the
self-arm gain divided by \(c_h\) is at least
\[
 \left(\frac{2}{1+\sqrt{1+(8/25)^2}}
              -\frac{1+(8/25)^2}{2}\right)E>.424E.
\]
The cross loss divided by \(c_h\) is at most
\(\frac12\int W_h|\sum_e\zeta_e|^2\,dt\), where
\(W_h\le rt(2\pi h)^{-1}e^{-t^2/(2h^2)}\).
For \(d\nu(t)=t e^{-t^2/2}\,dt\), the Hardy estimate gives
\(\int W_h(\theta_e-\nu\theta_e)^2\le r(2-r)E_e/2\).
[Exact radial crossing and Hardy kernels](THREE_CELL_RIGHT_CONTACT_RADIAL_SLOPE_BUDGET.md#exact-cross-arm-hardy-bound-with-ordinary-balance)

The regular-frame bound in
[(RI1)](THREE_CELL_RIGHT_CONTACT_EXTRA_INTERFACES.md#extra-interface-reserve-and-the-mass-error)
gives \(|\sum_e\zeta_e|^2\le(1014/625)\sum_e
|\theta_e-\overline\theta|^2\), where \(\overline\theta\) is
the mean across the three labels at that radius. Write
\(k_e=\nu\theta_e\), \(\overline k=\sum_e k_e/3\), and split
the angles into fluctuations and these three constants. The
orthogonal projection onto the centered label plane contracts
the fluctuation norm. Young's inequality with factors \(51/50\)
and \(51\), and \(r(2-r)\le1\), charge at most \(.414 E\)
from the fluctuations. The vector of cyclic differences of
the \(k_e\) has components \(2\pi(\gamma_2(B_i)-1/3)\).
For a balanced \(A\) the mass differences of \(B\) sum to zero
and have positive sum at most \(m\). Hence their squared norm
is at most \(2m^2\) and
\(\sum_e|k_e-\overline k|^2\le8\pi^2m^2/3\). Using
\(\int W_h\le rh/(2\pi)\), the constant-phase charge is less
than \(175 h m^2\). Consequently
\[
 c_h^{-1}[\mathcal L_r(B)-\mathcal L_r(T)]
                                      \ge .01E-175hm^2.
\]

The kept tagged portions of \(B\) have interaction no greater
than \(\mathcal L_r(A)\). To bound what was discarded let
\(\mu_L\) be the missing arclength and \(\mu_B\) the full
arclength of \(B\). The missing interaction is bounded by
\(4\iint \pi_r(x,y)\,d\mu_L(x)d\mu_B(y)\), where
\(\pi_r\) is the joint Gaussian Lebesgue density. Each radial
arclength factor of \(B\) is at most \(21/20\).
Since \(|y-rx|\ge\big||y|-r|x|\big|\), integrating the conditional
density over the three radial coordinates gives the bound
\((63/20)(\sqrt{2\pi}h)^{-1}\) on its arclength integral for
every \(x\). Multiplying by the marginal density of \(x\),
bounded by \(1/(2\pi)\), and dividing the missing interaction
by \(c_h\) gives at most \(5.1\ell\). Combine these bounds
to prove the first inequality in (CT2).

### Distance from the rotated tripod

The distance between the centered radial partitions for the
angles \(\theta_e(t)\) and a common reference angle \(c\) is
bounded by \((2\pi)^{-1}\sum_e\int|\theta_e-c|\,d\nu\).
Use \(c=\overline k\). The constants \(k_e-\overline k\) cost
at most \(\sqrt2 m\). For a single angular fluctuation, with
\(F_\nu=1-e^{-t^2/2}\), Fubini gives
\[
 \int|\theta-\nu\theta|\,d\nu
    \le 2\int_0^\infty |\theta'|F_\nu(1-F_\nu)\,dt
    \le \{4\pi(2\sqrt2-1-\sqrt3)\}^{1/2}\sqrt{E_\theta}.
\]
The last squared constant is
\(4\int F_\nu^2(1-F_\nu)^2/(t^2\phi(t))\,dt\).
It follows by expanding the three exponentials and integrating
their differences by parts. The three fluctuation costs
together are at most \(.31\sqrt E\). Adding the \(A\)-to-\(B\)
distance proves the second inequality in (CT2). Substituting
\(m\le a^2/2,\ \ell\le3a,\ h\le1\) gives (CT3).

The remaining input is radial control outside a sufficiently small
core, including the intervening bounded corridors. Once that
control is present through the finite overlap, the
[exterior continuation](THREE_CELL_EXTERIOR_FINITE_ANNULUS.md#explicit-radial-overlap)
supplies the tails. The estimate makes the core topology immaterial
only at the stated quantitative scale.

## Pay the core interaction using the three exit traces

When the full partition outside the centered core is the
ordered tagged chart, its actual total Euclidean interface
length \(P_A\) inside the closed core pays the leading
missing interaction. Put
\[
 \delta_e=\theta_e(a)-\frac13\sum_f\theta_f(a),\qquad
 D_{\rm exit}=\sum_e\delta_e^2,\qquad 0<a\le h/100 .
\]
Then every right contact as in (CT3) satisfies the sharper budget
\[
 \left(\frac{2}{1+\sqrt{1+(8/25)^2}}
 -(1+(8/25)^2)\frac{r}{1+r}
 -.413712\,r(2-r)-1.2\,a/h\right)E
 \le 175hm^2+15a^2/h+.6aD_{\rm exit}.                           \tag{CT4}
\]
As before \(B\) extends the three angles constantly inside \(a\)
and \(m\le a^2/2\). This budget applies to arbitrary interfaces
inside the core.

To see the length payment, use three constant calibration
vectors whose pair differences are the unit reference inward
normals, with the regular tripod rotated by the mean exit
angle. The sum of the boundary fluxes depends only on the
three exit traces. On \(B\) the flux is
\(a\sum_e\cos\delta_e\), by the constant-angle radial fill.
For \(A\) it is at most \(P_A\), since each jump coefficient
has norm one. The divergence theorem for sets of finite
perimeter gives
\[
                     P_A\ge 3a-\tfrac a2D_{\rm exit}.
\]
One can apply it on circles of radius tending to \(a\) from
above to include any actual interface lying on the circle
of radius \(a\). The extra chart length between those circles
and \(a\) tends to zero.

Write \(H_e(x)=\int_{\Sigma_e(B)\setminus\overline B_a}
\pi_r(x,y)\,d\mathcal H^1(y)\) for the exterior surface row and
\(H_0=(2\pi)^{-2}h^{-2}\int_a^\infty e^{-s^2/(2h^2)}ds\).
The \(e\)-tag row at zero has \(H_e(0)\ge H_0\). Also
\[
 \frac{H_e(0)-H_0}{c_h}\le \frac{E_e}{2\sqrt{2\pi}h}
                       < .2 E_e/h,\qquad
                    .19<H_0/c_h<.2.
\]
Use \(J_e-1\le |s\theta'_e(s)|^2/2\) and \(h\le1\) for the
first inequality. For the lower bound on \(H_0/c_h\), subtract
at most \(a/(2\pi h)\) from \(1/(2\sqrt{2\pi})\).

For \(|x|\le a\), the Gaussian derivative gives
\[
 \frac{|H_e(x)-H_e(0)|}{c_h}
 \le \frac{(21/20)e^{a^2/(2h^2)}}{2\pi}
            \left(2+\sqrt{\pi}\,a/h\right)\frac{a}{h}
 < .35\,a/h .
\]
Indeed \(|\nabla_x\pi_r(x,y)|\le (a+s)\pi_r(x,y)/h^2\) for
\(|y|=s\), and replacing the exponent by
\(a^2/(2h^2)-s^2/(4h^2)\) makes the integral explicit.

In \(\mathcal L_r\) the cross interaction of an \(e\)-tag
core point with the exterior has row
\(4H_e+\sum_{f\ne e}H_f\), by the same-tag coefficient two
and symmetry of the kernel. Thus the cross interaction of
\(A\), divided by \(c_h\), is at least
\((6H_0/c_h-2.1a/h)P_A\), whose prefactor is positive.
For \(B\) the corresponding upper bound is
\(18aH_0/c_h+1.2a E/h+6.3a^2/h\). Combining with the lower
bound on \(P_A\) puts the possible advantage of \(B\) in
the cross interaction at most
\(1.2aE/h+12.6a^2/h+.6aD_{\rm exit}\).
The \(B\) core-core interaction divided by \(c_h\) is at
most \(9a^2/(2\pi h)\), since each of its arms there has length
\(a\) and \(\pi_r\le(2\pi h)^{-2}\). The \(A\) core-core
interaction is nonnegative. Off the closed core the
interfaces agree. Combining these estimates with the centered
slope-budget lower bound for \(\mathcal L_r(B)-\mathcal L_r(T)\)
proves (CT4).

In particular, on \([.90,.91]\) the left coefficient in (CT4)
is greater than \(.025\). Thus
\[
                 E\le 7000hm^2+600a^2/h+24aD_{\rm exit}.
\]
Use \(D_{\rm exit}\le(8/3)(3/50)^2=.0096\), \(h>2/5\),
and the distance estimate in (CT2). This puts every such
chart with \(a\le 1/150000\) in the \(4\cdot10^{-4}\)
local basin. Indeed the distance is at most
\[
 \tfrac54 a^2+.31\sqrt{1750a^4+1500a^2+.2304a}
 < 4\cdot10^{-4}.
\]
If the three exit angles are a common rotation, \(D_{\rm exit}=0\)
and \(a\le1/32000\) suffices by the same bound without its
linear term in \(a\). This version pays the main interaction
without assuming a common interior junction. The difference
between actual interior and radial-fill locations, including
the exit-angle imbalance, accounts for the remaining charge.

### Missing outer tags and compact extra defects

More generally retain the same centered chart \(B\), with a
constant-angle fill on the core, and let
\(\ell_{\rm out}\le h\) be the length of its outer unmatched
tags. Let \(q_\partial\) be the arclength on the core circle
where the exterior trace of \(A\) differs from \(B\). The
right side of (CT4) then increases by at most
\[
                            5.12\,\ell_{\rm out}+1.2q_\partial .
                                                                  \tag{CT5}
\]
Use the actual total mismatch \(m=\gamma_2(A\ne B)\)
throughout, including any compact defects outside the disk.

Indeed the length calibration loses at most \(q_\partial\),
since swapping two labels changes the calibration vector by a
unit vector. Apply the flux identity with the exterior trace,
counting the actual interfaces on the circle as part of the core.
The length budget becomes
\(P_A\ge 3a-a D_{\rm exit}/2-q_\partial\).
For a core point of tag \(e\), its interaction with the
kept exterior chart can be bounded below using the same full
rows \(H_f\), minus at most
\(4(2\pi h)^{-2}\ell_{\rm out}\). The new lower row divided by
\(c_h\) is at least
\[
 6H_0/c_h-2.1 a/h-\frac{4}{2\pi h}\ell_{\rm out}>0
\]
for \(a/h\le1/100\) and \(\ell_{\rm out}\le h\).
Use the preceding lower length bound. Compared to (CT4),
the row and flux losses cost at most
\((12/(2\pi))(a/h)\ell_{\rm out}+1.2q_\partial\).
The missing exterior-exterior interaction costs at most
\(5.1\ell_{\rm out}\) by the same Gaussian row bound as (CT2).
All other interactions of actual interfaces are nonnegative.

If a prospective cut has an entire annulus of possible radii,
one can choose a cut with small \(q_\partial\) by coarea.
For example, on \([a,2a]\) there is a cut where the mismatch
arclength is at most the mismatch area in the annulus divided
by \(a\), or arbitrarily close to this bound from above.
The statement uses the chart before its constant-angle fill,
with the fill starting at the selected cut.

The [linear surface-row calibration](THREE_CELL_LINEAR_CORE_ROW_CALIBRATION.md)
uses the same exterior chart and allows an arbitrary core.
Its cubic core remainder admits radius \(1/1500\) on
\([.90,.91]\) at a common exit angle, or \(1/2000\) with
exit squared error at most \(1/25000\).
