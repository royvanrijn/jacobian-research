# A two-probe price in the far corner through .920

At \(r=23/25\), use the fixed physical D900 probe
\[
 \phi_1(t)=2^{-24}\sum_{j=1}^{48}d_{900,j}(.9)^jL_j(t)
\]
and the second physical Laguerre probe of the directed two-probe
row on \([.892,.920]\),
\[
 \phi_2(t)=2^{-24}\sum_{j=1}^{64}d_{2,j}(.92)^jL_j(t).
\]
Here \(d_2\) is the second direction in the first case of the
canonical wide radial rank receipt. For a balanced profile
\(p:[0,\infty)\to\Delta_3\) put \(z=p-(1,1,1)/3\) and
\(\beta_a=\int\phi_a z\,d\nu\). Express both centered label moments
as \((x_a,y_a-x_a,-y_a)\), using the same label order.

The exact independently aligned-arc gain relative to the simplex
is less than \(-.00022\) whenever
\[
\begin{split}
 (x_1,y_1)&\in\operatorname{conv}\big\{
 (.27280625,.205665625),(.28241875,.2123),(.2761234375,.2123)\big\},\\
 |x_2-.136922|&\le .006,\qquad |y_2-.303606|\le .006.
\end{split}
\]
The first triangle is the entire worst triangle in the .920
one-probe transport test. The second rectangle is an explicit
subregion of the second-moment space. The statement covers all
measurable width profiles in that product, without requiring the
profile to be piecewise constant or to realize an ordinary angular
assignment. The same joint region is strictly suboptimal throughout \([.892,.920]\), with a uniform deficit greater than \(.00020\) by the chord below. The full first triangle is now covered by the [joint two-probe comparison](THREE_CELL_D900_CORNER_COMPLETE_0920.md) and independently by the [signed binary contrast](THREE_CELL_D900_BINARY_ANNULUS.md).

## Joint inverse Gram and exact residual completion

The checker retains the off-diagonal entries of the positive
definite \(2\times2\) probe penalty \(\Theta\). Let \(G\) be the
balanced Gram of the first \(64\) radial Laguerre modes weighted
by the reciprocal fine sharp row at .920, let \(B\) express the
two exact physical probes in that basis, and let \(e\) be the
verified positive radial tail. The directed tests are
\[
 \Theta\succ0,\qquad
 (.8-e)G^{-1}-I+B\Theta B^{\mathsf T}\succ0.
\]
The second test is valid even if the finite signed quadratic
form \(I-B\Theta B^{\mathsf T}\) is indefinite. Indeed, the
squared \(G^{-1}\)-norm of the finite moment vector of any
balanced scalar displacement is at most its squared sharp-row
norm. The stored rational upper tail is \(1559657/5000000000\)
and the second matrix has a positive pivot greater than .0015902.

Write \(Q_{\rm head}\) for the corresponding finite radial
pairing, and define the positive semidefinite balanced residual by
\[
 H=(.8-e)d_*-Q_{\rm head}+\Phi\Theta\Phi^{\mathsf T}.
\]
The test \(g\) is an exactly balanced rational step displacement.
Testing the residual on \(z-g\) yields the correction
\(-2\langle Hg,z\rangle+\langle g,Hg\rangle\) to the simple
radial bound. The fixed cost and the polynomial part of the linear
price are evaluated by directed Laguerre primitives. Rounding
the latter to dyadics pays a single upward error using
\(\sum_i\|z_i\|_{L^2(\nu)}^2\le2/3\).
The remaining width cost is the joint signed secant price with
the complete three-label simplex and the retained angular
variances. In particular this directed proof uses the DV2
comparison without an AP8 mixing term.

The probe-index quadratic moment expression is convex since
\(\Theta\succeq0\). Its upper bound on the region is its maximum
over the twelve vertices of the product of the triangle and
rectangle. With radial/angular resolution
\((390,640,198,186,18)\), the directed absolute gain upper is
\(-.0002211564112383\) (value shown rounded). At a smaller
rectangle halfwidth .0035 the same bank gives a reserve
greater than .00585.

## The same-profile interval join

On the entire first triangle the canonical \(.892\) exterior receipt has a raw price with intercept and vertex evaluations giving a reserve greater than \(.00278\). The join checker selects raw packet 13, verifies its exact source hash and compares its convex quadratic at the three vertices. The optional full-left replay recomputes that packet's directed intercept.

For a fixed width profile, use its centered arc indicators to obtain convexity of \(S_r^{\mathrm{arc}}(p)\) in \(r>0\). For \(r\in[.892,.920]\) the simplex curvature is at most \(7.5\), by the formula for the binary-cap chord with \(u=.92\). More explicitly, \(\sqrt{1-u^2}>.39\), \(\arccos(-u)<22/7-.4\) and \(\pi>3.14\). The cosine bound follows from \(1-\cos t\le t^2/2\). The rational curvature bound is \(2832500000/379076971<7.5\). For fraction \(v\in[0,1]\) along the interval, the deficit is therefore bounded below by
\[
  .00278(1-v)+.00022v-.00294v(1-v).
\]
Its minimum is \(6107/29400000>.00020\). The radial profile and the physical probes stay fixed along the chord. The left price uses only the first probe.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_joint_moment_0920.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_joint_moment_band.py --full-left

[Directed right price](check_three_cell_d900_joint_moment_0920.py)
· [Exact price input](three_cell_d900_joint_moment_0920.json)
· [Interval join checker](check_three_cell_d900_joint_moment_band.py)
· [Left price source](THREE_CELL_D900_EXTERIOR_0892.md)
· [Simplex interpolation bound](THREE_CELL_D900_BINARY_CAP.md#directed-spectral-and-price-checks)

## Fixed-moment diagnostics

In a matched floating-point test on 77 annuli the sampled pressure at the same feasible moments was \(+.00170025\) with one probe and \(-.01396027\) with two. The radial templates were fixed and the two fits used the same grid and iteration limit. A 20 percent AP8 mixture retaining its cross-label pressure gave \(+.01255926\) and \(-.00815300\). For the full conditional second-moment body over the triangle, a bounding rectangle gave \(+.12438\) and a coupled hull from 200 numerical support LPs gave \(+.02542\) after 230 fitting iterations. These sampled pressures help identify the remaining width-price and joint-moment constraints.
