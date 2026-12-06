# Transported two-harmonic comparisons and the signed annulus cap

Let \(p(t)\) be an arbitrary ordinary-balanced three-cell width
profile. The fixed physical probes from the
[two-probe comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md)
give the centered label moment vectors
\(\beta_a=(x_a,y_a-x_a,-y_a)\). All probes and moment restrictions
stay fixed as the correlation varies.

In the first physical rectangle
\((x_1,y_1)\in[.172,.201]\times[.166,.196]\), the following
complete branches have strict aligned-arc comparison throughout
\([.892,.920]\).

| Region | Directed gain upper at .920 |
| --- | ---: |
| \(x_2\le .0075\) | \(<-.0002676\) |
| \(x_2\ge 0,\ y_2\ge .254\) | \(<-.0002505\) |

All feasible sine means are included. The full first rectangle
has left reserve .0006994055 by
[the clipped .892 comparison](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles).
The verified .920 reserve .00023 is enough for the
[piecewise squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md).

## Moving a physical halfspace in a complete price tree

Use the common two-harmonic normalized head \(b\) and rational
diagonal coordinates \(z=Tb\) of the
[directed west and top comparisons](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md).
Move one base constraint \(a_k\cdot b\le c_k\) to
\(a_k\cdot b\le c_k+\delta\). The other old base constraints
remain valid on the enlarged physical region. The verifier
checks this on the directed second-moment polygon before selecting
any tree bounds.

For each old root-coordinate upper bound \(u_i\), keep the same
nonnegative support multipliers \(\mu_i^+\). Only one right-hand
side in its replay changes, so \(u_i+\delta\mu_{ik}^+\) is
an upper bound for the enlarged region. The lower bound becomes
\(l_i-\delta\mu_{ik}^-\) by applying the same argument to the
negative coordinate. Retain the old interior split planes. These
bisect the enlarged rational root and give a full transported leaf
cover, with wider intervals only where a face touches the old root.

For an old leaf box \([l,u]\), the fixed price uses the secant
\[
  \ell\cdot b+C+\sum_i d_i((l_i+u_i)z_i-l_iu_i),
  \qquad d_i>0 .
\]
Let \([L,U]\) be its transported intervals. Apply the old directed
affine support witness on the new leaf. The old witness direction
stays fixed, so the change in its bound is exactly the sum of the
nonnegative constraint multipliers times the widened right-hand
sides. Then add the secant change, bounded above by
\[
  \sum_i d_i\!\left[
     \max_{z_i\in\{L_i,U_i\}}
       (L_i+U_i-l_i-u_i)z_i+l_iu_i-L_iU_i
  \right].
\]
The original remainder and intercept bounds are unchanged.
One directed integral for every old leaf therefore proves the new
upper, with rational arithmetic for the entire change.

The west replay moves \(x_2\le0\) by .0075 and uses all 181
original leaves. The top replay moves \(y_2\ge.255\) by .001
and uses all 161 original leaves. Larger tests with the same
witnesses reached upper \(+.00042050\) at west .010 and
\(+.00021859\) at top .2525. Updating the affine direction and
reintegrating the failed leaves gave \(+.00029106\) and
\(+.00017392\) respectively. These are limitations of the tested
bounds.

## Full signed annulus cap

In the ordered first moment domain \(x_1\le.3076\), the entire
affine halfspace
\[
  2\xi x_1+(\lambda-\xi)y_1\ge
    \frac{4520716151839}{4000000000000},
  \qquad \lambda=5.109593869,\quad \xi=.235334481,
\]
has strict aligned-arc comparison throughout \([.892,.920]\).
No restriction on the second moment or any angular head is used.

The original [signed binary annulus price](THREE_CELL_D900_BINARY_ANNULUS.md)
has \(.920\) upper below \(-.00283\) with guard thresholds
\(y_0=.205665625\) and \(V_0=.339946875\).
Use the same signed price before evaluating the two moments at
their thresholds. Its upper is then
\[
  -.00283+\lambda(y_0-y_1)+\xi\big(V_0-(2x_1-y_1)\big).
\]
The complete affine halfspace is the condition that the last
two terms sum to at most .00069. The directed .920 deficit
therefore exceeds .00214. Since \(x_1\le.3076\), the halfspace
forces \(y_1>.20216\). Hence
\(\|\beta_1\|\ge y_1>.0259\), where the
[complete .892 exterior proof](THREE_CELL_D900_EXTERIOR_0892.md)
gives the left deficit. The verified curvature \(9/5\) in the
scaled squared-rate coordinate pays the .00214 right reserve
even assigning zero left reserve.

This extra cap is attained by balanced deterministic widths.
In the survival coordinate \(s=e^{-t}\), use the edges
\(1,2/3,1/3+.06,.06,0\). On the four intervals set the widths
to \((24,1,0)/25\), \((1,24,0)/25\), \((0,0,1)\), and
\((1,24,0)/25\), respectively. The three ordinary masses are
exactly \(1/3\). Laguerre antiderivatives give
\((x_1,y_1)\approx(.2909830,.2045098)\), strictly inside the
new affine cap. This head is outside the earlier binary cap
\(y_1\ge.21035\), the earlier annulus condition
\(y_1\ge.205665625\), and the far-corner first triangle.
The radial mixing statistic is .0512.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_transport_0920.py

The checker uses the two canonical west and top tree and price
packets and the canonical signed annulus packet. The option
\(\texttt{--full-annulus}\) recomputes the original annulus
integral. The central prices use their existing directed intercepts.
