# Central physical moments compatible with the .920 perimeter ceiling

There is a balanced ordinary planar partition with both physical radial heads strictly inside the central D900 rectangle, Gaussian cluster perimeter less than \(.998441\), and first normalized finite-polar sine coordinate greater than \(-.318\). Hence neither the all-maximizer projected-perimeter estimate nor the sharper right-contact perimeter ceiling excludes the whole central physical rectangle without further restrictions. This is a geometric feasibility example. It does not assert stationarity, maximality, or a competitive stability value.

## An exact balanced ordinary partition

Write \(y=e^{-R^2/2}\), where \(R\) is physical radius. The Gaussian radial probability measure is simply \(dy\) on \([0,1]\). The [rational input](three_cell_d900_central_perimeter_compatibility_profile_0920.json) gives positive width vectors on the 13 knots \(j/12\), \(0\le j\le12\). Interpolate the widths linearly in \(y\). Each vector is in the open simplex, and the trapezoidal integral gives \(\int_0^1p_i(y)\,dy=1/3\) for each label exactly.

At each radius take consecutive ordinary arcs in the cyclic order \(1,2,3\) with angular endpoints
\[
 \theta_0=-\frac{2\pi}{3}(p_1-p_3),\quad
 \theta_1=\theta_0+2\pi p_1,\quad
 \theta_2=\theta_0+2\pi(p_1+p_2).
\]
The three functions are continuous modulo \(2\pi\), and their sum is the constant \(2\pi\) in these lifts. Thus the same cyclic order is used at every positive radius, and the three velocities \(v_j=R\theta'_j(R)\) sum to zero. The head and sine tests depend only on the assigned widths, so this legitimate shared orientation does not alter them.

With \(b_i=2\pi R\,dp_i/dR\), the velocities satisfy the three cyclic difference equations with right-hand side \(b\), up to a common orientation of the edges. Thus \(\sum_jv_j^2=\sum_i b_i^2/3\). Jensen applied to \(\sqrt{1+v^2}\) as a concave function of \(v^2\) gives the upper bound \(\sum_j\sqrt{1+v_j^2}\le\sqrt{9+\sum_i b_i^2}\). These are the same radial endpoint lengths as in the [polar perimeter formula](THREE_CELL_POLAR_PERIMETER_FLOW.md#when-consecutive-arcs-attain-the-bound). All three ordinary widths are positive on every radius. Cutting out a disk of radius \(\epsilon\) and letting \(\epsilon\downarrow0\) adds no limiting perimeter. The Gaussian-weighted lengths on the tails are integrable.

Writing \(a(y)=\sum_i |dp_i/dy|^2\) and \(R(y)=\sqrt{-2\log y}\), the resulting Gaussian perimeter is bounded above by
\[
 \frac3{2\sqrt{2\pi}}
   +\int_0^1
         \frac{2\pi R(y)^3 y^2 a(y)}
              {3+\sqrt{9+(2\pi R(y)^2 y)^2a(y)}}\,dy .
\]
This follows by changing the radial variable in the length density and rationalizing the additional square root. On each knot interval \(a(y)\) is constant. Evaluate this positive integrand from above by taking \(R\) at the left endpoint and \(y\) at the right endpoint in the numerator, and the opposite choices in the denominator. The first interval adjacent to \(y=0\) uses the explicit upper \((\pi/3)R(y)^3y^2a(y)\), whose integral is an incomplete Gamma moment. The directed upper is \(0.998440015464\).

## The exact head and phase diagnostic

Use the [canonical .920 physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md) with no rescaling. For each probe define its two physical coordinates as the first label moment and the negative of the third label moment. Integrating the piecewise affine profile in \(y\) against these Laguerre polynomials reduces to incomplete Gamma moments at the rational knots. The verified coordinates lie within \(10^{-8}\) of
\[
 (x_1,y_1,x_2,y_2)
       =(.18908529,.18393740,.13577905,.17830760).
\]
Thus \(x_1\in[.172,.201]\), \(y_1\in[.166,.196]\), \(x_2\in[0,.19559]\), and \(y_2\in[.08,.255]\).

For the first label and first angular harmonic, the coordinate compared with the four-harmonic .920 prices is
\[
 \zeta_{1,1}
   =\frac{\int w_1(t)\,[\sin(\pi p_1(t))-\sin(\pi/3)]\,d\nu(t)}
                {\int w_1(t)\,d\nu(t)},
 \qquad t=-\log y.
\]
It is the normalized row-weighted sine mean of those prices, not an actual angular Fourier phase or the unnormalized sine moment. The [full angular row formula](THREE_CELL_ANGULAR_RADIAL_RANK_ONE.md#the-full-angular-row) gives \(w_1(t)=\Gamma(3/2)\sqrt{\kappa t}\,{}_1F_1(1/2;2;-\kappa t)\), \(\kappa=r^2/(1-r^2)\), and \(w_1\) is increasing in \(t\). Bound its integral from above for the denominator and bound the numerator with the positive sine before subtracting \(\sin(\pi/3)\). Directed endpoint and sine-interval sums give \(\zeta_{1,1}>-.317817\) for the full row. The price uses its positive finite polar row through order 186. Its omitted row mass is at most \((1+r)r^{187}\), by the polar coefficients \(b_{n,1}\le1\) and summing the geometric tail. This is the bound in the \(w_1\) normalization, with the factor \(2/\pi^2\) removed from the sine-energy convention. For the nonnegative sine the finite row loses at most that unnormalized mass in its numerator, and the denominator can only decrease. Using the directed lower bound for \(\int w_1\,d\nu\) therefore gives the finite-polar version strictly greater than \(-.318\). The corresponding first coordinate of the nominal central box is centered at \(-.4330788\); even its 486-fold angular stretch has upper endpoint \(-.3844788\). The example therefore lies outside the cited .920 central product sets using those sine centers, despite obeying their broad physical head rectangle.

For an actual right-contact maximizer, [IB2](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux) and the one-sided slope give \(P_\gamma(A)<\sqrt{S'_{.920}(T)}\). The exact simplex derivative is directed above \(1.07^2\), so the explicit profile is compatible with this necessary perimeter ceiling. Since it has an actual ordinary realization, its profile is also compatible with the weaker radial projected and panel-variation constraints obtained by coarea. It is not shown to meet the score-winner or contact-value requirements.

## Replay

From the repository root:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_perimeter_compatibility_0920.py

The checker reads the adjacent rational profile and asserts the exact balance. All inequalities cited for this ordinary realization are replayed with directed arithmetic. This result rules out an argument using only the two measured radial heads and the existing perimeter ceiling to forbid all profiles in the central physical rectangle.
