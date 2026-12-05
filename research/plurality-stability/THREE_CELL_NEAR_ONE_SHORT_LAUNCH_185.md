# Sharper clock gradients and a shorter near-one launch

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every dimension \(d\ge2\) for
\[
                        1-\tfrac12\,10^{-370}\le r<1 .
\]
The sharp asymptotic balanced low-influence voting bound applies
on that interval. Write \(e=\sqrt{2(1-r)}\). Use
[the preceding composition](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_187.md)
with the changes below. The new scalar replay covers
\(10^{-368}<e\le10^{-185}\), and the previously proved interval
covers smaller noise lengths.

## A sharper one-endpoint cut bound

In the packed clock estimate use \(S_0=2.4\cdot10^{45}\).
Use normalized noise coordinates at a packed center \(x_0\),
where \(|x_0|\le M=10(368+1)\), and let \(a^2=1-e^2/4\).
The midpoint density divided by its value at the center is
\[
 W(u)=\exp\!\left[-\frac{e x_0\cdot u+e^2|u|^2/2}{a^2}\right].
\]
Write \(\mathcal R_S\) for ordered pairs with at least one
endpoint in \(B_S(0)\), and let \(G\) be the planar unit Gaussian
density. If \(|y-x|\le S\) and \((x,y)\in\mathcal R_S\), then
\(|(x+y)/2|\le3S/2\). The checked conditions
\(eS_0(M+2)<10^{-14}\), \(a^2>.99\) give
\(.99<W<1.01\) on this near part for \(S=S_0\).
For a far pair with \(x\in B_S\) and \(z=y-x\) we have
\(W(x+z/2)\le1.01e^{\delta|z|}\),
where \(\delta=eM/(2a^2)<1\).
Thus the weighted ordered far tail on \(\mathcal R_S\)
is bounded by \(4.04\pi \exp(1) S^2\exp(-S^2/4)\).
For example \(e^{-S^2/4}\le32/S^4\) and \(S\ge100\)
give a bound less than \(S/100\).
The unweighted far tail with the first endpoint in \(B_S\)
is at most \(\pi S^2\exp(-S^2/2)<S/100\).

Fill the whole ball by one label. Its disagreement on
\(\mathcal R_S\) can occur only across the ball boundary.
For every displacement \(z\), ordinary line slicing in its
direction gives
\[
                 |B_S\setminus(B_S-z)|\le 2S|z|.
\]
Each segment slice can lose at most the translation length,
and the projection of the disk has length \(2S\).
With \(\mathbb E|Z|=\sqrt{\pi/2}\) in dimension two, the
normalized weighted ordered cut of the fill on \(\mathcal R_S\)
is at most \(1.01\cdot4\sqrt{\pi/2}\,S+S/100\).

The exact mass repair bounds this fill's unbalanced gain in
weighted noise coordinates by \(S/100\).
In the unpriced clock, use (UR1) with
\(m_\gamma\le 2e^2\phi_a^{(2)}(x_0)\pi S^2\).
The normalized bound divided by \(S\) is at most
\(2\pi 10^{19} eS<1/100\).
In the priced clock use (SL4), with checked
\[
 6(2.56\cdot10^9)\pi(eS)
          +1.5\cdot10^{23}\pi^2(eS)^3<1/100,
\]
as in the [original clock disagreement estimate](THREE_CELL_NEAR_ONE_GRADIENT_CLOCK_264.md#disagreement-bound-for-the-rounded-gradients).
The rest of the admissibility and mass repair conditions are
as in those estimates. Passing back to the unweighted cut with
first endpoint in \(B_S\), using \(W>.99\) and the tail bound,
now gives
\[
                       \Xi_{S_0}<6S_0 .                   \tag{QCG1}
\]
This argument counts both ordered boundary contributions of the
fill and needs no assumption on the actual interface topology.

## Both clock stages

In the original gradient-clock calculation put \(s=\sqrt r\)
and \(h_{\rm clk}=e/\sqrt2\).
Use \(2s/h_{\rm clk}<3/e\), while keeping \(2/Z\le8\) for
normalization, \(\sup F'\le6/5\), and the widening factor
\(2|z|e^{-|z|^2/4}\le2\).
This gives the pointwise constant \(8(6/5)\,3\cdot2/e\)
for the disagreement representation.
Under the coordinate change \(c=sx\) on a packed disk,
the Jacobian factor \(s^{-2}\) times
\(\phi_2(c/s)/\phi_2(c_j)\) is at most \(1.02\):
indeed \(r^{-1}<1.001\),
\(\phi_2(c/s)\le\phi_2(c)\), and
\(\phi_2(c)/\phi_2(c_j)\le\exp[|c_j|eS_0]<1.001\).
By (QCG1), the local gradient-clock expectation coefficient
is therefore below
\[
                 8(6/5)\,3\cdot2\cdot1.02\cdot6<360
\]
times \(eS_0\phi_2(c_j)\), in both clock stages.
All other clock terms are unchanged.

Keep the unpriced packing radius, seam, and fit parameters
of the preceding result:
\(\alpha=.1245,\ \xi=9.4\cdot10^{-7}\), and
physical packing length \(1.35\cdot10^{-58}\).
The Gaussian density on each disjoint disk of radius half the
packing length is at least \(.99\) times its central density
by \(\ell(M+1)<1/100\). Integrating the density over the
disjoint disks gives a packed weight at most
\(4/(.99\pi\ell^2)<7.1\cdot10^{115}\).
The expected perimeter excess is below \(6.14\cdot10^{163}e\).
After conditioning and square repair it is below
\(1.23\cdot10^{164}e+108\sqrt e\).
The same sharp center-score comparison gives a coarse
mismatch below \(10^{-8}\) at \(e=10^{-185}\) and throughout
the added range.

To start the priced packing, align the simplex so that the
coarse mismatch is below \(10^{-8}\). Let \(B_A\) be the
matrix whose rows are the label centroids. Then
\(\|B_A-B_T\|_{\mathrm{op}}\le2\sqrt d\), by directional
Cauchy–Schwarz and \(\sum_i\gamma(A_i\triangle T_i)=2d\).
The two singular values of \(B_T\) are \(3/(4\sqrt\pi)>.42\).
The smallest singular value on the centered label plane is
therefore greater than \(.4\) for \(B_A^{\mathsf T}\).

For a common translation by \(q\), change variables in the
Gaussian pair integral for \(S_r(A+q)\). The pair difference
density is unchanged, and the midpoint density becomes
\(\phi_a^{(2)}(M+q)\), where \(M=(X+Y)/2\) has covariance
\(a^2I\). Differentiating this density under the integral,
and using \(\mathbb E M=0\), gives
\[
  D_v S_r(A+q)\big|_{q=0}
     = a^{-2}\mathbb E[(v\cdot M)1_{\{A(X)\ne A(Y)\}}].
\]
Here \(A(X)\) and \(A(Y)\) denote the labels. The actual
maximizer has \(N_r(A)\le N_r(T)\le e\).
On \(|M|\le100\) the expectation has absolute value at most
\(100e\) for \(|v|=1\). On the complement, radial integration
and \(a\le1\) give
\(\mathbb E[|M|1_{\{|M|>100\}}]\le101\exp(-5000)<10^{-368}<e\).
Since \(a^{-2}<2\), the translation derivative has norm
less than \(202e\). Stationarity gives
\(\nabla_q S_r(A+q)|_{q=0}=-2 B_A^{\mathsf T}\beta\) for the
centered price vector \(\beta\).
It follows that
\[
                         \|\beta\|_2<300e.                \tag{QCG2}
\]

In (MF8) only the price term and cubic correction precede
the midpoint flattening. For mesoscopic scale
\(L=16\cdot10^{-48}\) and changed area \(m\le\pi K^2\),
their sum is bounded by
\[
   4\sqrt2\,300 Lm+1.5\cdot10^{23}L^3m^2
       < 6000K^2 L .
\]
Here \(K=2053\) and the cubic term divided by \(K^2L\)
is below \(.01\). The midpoint contribution in (MF8) still
has coefficient \(67(1+M)\). With this improved transfer,
use the priced packing length \(10^{-48}\) and count \(W_{\rm pack}\le1+900d/\ell^2\).
The expectation coefficient is below \(9\cdot10^{47}\)
before the factor \(e\max(1,W_{\rm pack})\).
The same \(11/10\) allocation and balance correction give
\(E_B\le10^{48}e\max(1,W_{\rm pack})\) and
\(\Delta\le5\cdot10^{13}e\). The rough threshold
\(d<6\cdot10^{-33}\) still holds.
Retain the two-center coarea radius \(9s/8\) and the
central split radius \(1.3\cdot10^{-29}\).
The two-center fit still passes at \(s=\ell\), and
the intrinsic packing inequality has coefficient
\(\lambda<1/10\) and additive term below \(10^{-72}\).
Consequently \(W_{\rm pack}<1\), and the refined rounding
gives \(E_B\le10^{48}e\) and retains the old bounds
\(d<10^{-66}\), \(\sqrt d<1.1\cdot10^{-33}\).
The linear score and tilt estimates use the same common
balanced rounded partition.

## Pivot, launch, and weighted pinning

Use the preceding signed centroid anchor with
\(T_{\rm rate}=8401\cdot10^{48}\),
\(R_0=1/800\), and \(R_{\min}=10^{17}\sqrt e\).
The numerical fit bound on \(R_{\min}\) stays below
\(4\cdot10^{-20}\).
The two leading terms in the pivot estimate, after division
by \(\sqrt e\), are bounded by \(4\cdot10^{28}\) and
\(4.2\cdot10^{28}\), respectively, by the same dyadic
geometric sums and initial linear-regret anchor.
The remaining transfer and apex terms are unchanged, so
\(|p_{\rm phys}|\le8.3\cdot10^{28}\sqrt e\).
Use \(2.62529\cdot10^{-64}\) for its enclosure and retain
\(2\cdot10^{56}e^2\) for the pressure norm.

The shorter launch uses radius \(R=3\cdot10^{128}\),
arm scale \(5\cdot10^{126}\), and observation scale
\(5\cdot10^{127}\). All launch model tolerances are unchanged.
In particular the exact fixed-orientation tilt fit at radius
\(16eR\) retains its tolerance because \(T_{\rm rate}\) fell,
and \(8\) times the arm scale plus \(10^8\) is below the
observation scale. The three-cut shape constructions and
their overlap and density buffers use these updated scales
in the same stated comparisons. The (AF5) forcing cap becomes
\(2\cdot10^{-183}\). The original squared slope, short-cut
area and final chart tolerances still hold. The far inversion
disk and the far physical binary patch size are unchanged.
The far loose-depth parameter is \(8\cdot10^{-10}\), and the
near physical binary patch size is \(9\cdot10^{-26}\).
In the binary model fit using (MQ3) set
\(\lambda=\varepsilon^2/(2.5\cdot10^8)\) and keep
\(w=\lambda/1000\).
The last wrong-area comparison still passes because
\(4\cdot100\cdot30800\cdot20<2.5\cdot10^8\).
The same trace, seal and smoothing inequalities in the binary
fit hold with this slightly larger \(\lambda\).

Use (RC1), with the relative fitted-apex estimate and pinned
support \(Q=21R/80\). The mass prefactor is at most
\(2\cdot10^{195}\), as
\(8\cdot10^6Q^3 < (2\cdot10^{195})^2\).
The replay bounds the pinning linear coefficient divided by
the target by \(0.416\), the shell height by
\(10^{-93}\), and the relative annular error by
\(10^{-75}\) times the squared cut target.
The weighted cut and all chart fit and phase constraints
therefore pass. The final two comparison coefficients exceed
\(0.0019\), as before. The exterior comparison and Gaussian-to-
discrete transfer retain their previous hypotheses and scope.

~~~sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/plurality-stability/check_three_cell_near_one_short_launch_185.py
~~~

[Unpriced clock coefficient and input replay](check_three_cell_unpriced_gradient_clock_185.py) ·
[Complete composed replay](check_three_cell_near_one_short_launch_185.py) ·
[Relative midpoint comparison](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)

This widens the unrestricted interval adjacent to one.
It leaves the middle correlation gap open.
