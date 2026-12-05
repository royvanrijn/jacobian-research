# A directed deficit near the binary end of the common-wedge width laws

For \(r\in[118/125,19/20]\) consider the balanced width laws
supported on \(e_3,(s,0,1-s),(0,s,1-s)\), with
\(2/3\le s\le681/1000\) and weights
\(1-2/(3s),1/(3s),1/(3s)\), respectively.
The locations of these three types on the radius line are arbitrary.
The exact independently aligned stability of every such profile is
at least \(1/125\) below the regular simplex value.
Every ordinary balanced profile within \(1/250\) in
\(\int |p(t)-q(t)|_1\,d\nu(t)\) of one of these width profiles is
strictly suboptimal at all those rates.

The three types occur in the
[separate-envelope equality classification](THREE_CELL_TWO_STATISTIC_ARC_ENVELOPE.md#width-laws-attaining-both-separate-scalar-bounds).
That classification already excludes an exact nonconstant
equality law at an actual maximizer. The directed deficit here
excludes a specified neighborhood and applies without stationarity.

## Exact radial reduction

On the two types with an active label use the same fixed wedge
\(W_s\) of angular width \(s\) for label 1 or 2. Give the
complement to label 3, and use label 3 throughout the third
radial type. This realizes the independent arc values for all
three labels at once. Let \(v_1(R),v_2(R)\) be the two type
indicators, and \(v=v_1+v_2\), for the physical radius \(R\).
With \(d\mu(R)=R e^{-R^2/2}dR\),
\(\int v\,d\mu=m=2/(3s)\) and \(\int v_i\,d\mu=m/2\).
Use the two pair functions
\[
  F(R,S)=\sum_{i=1}^2 v_i(R)v_i(S), \qquad G(R,S)=v(R)v(S),
\]
and the exact wedge kernel
\[
 K_{r,s}(R,S)=\int_{W_s\times W_s}M_r(R\theta,S\omega)
                                      \,d\sigma(\theta)d\sigma(\omega).
\]
Since the union of the first two cells has Gaussian mass \(2/3\),
expanding the third cell's contribution gives
\[
 S_r^{\rm arc}(p)=-1/3+\iint K_{r,s}(F+G)\,d\mu(R)d\mu(S).
\]
For \(s\in[a,b]\) with coincident wedge centers, the positive
kernel \(K_{r,b}\) bounds \(K_{r,s}\) from above. The exact masses in
the pair constraints still use \(s\). Also \(S_r^{\rm arc}(p)\) is
nondecreasing in \(r\), because the common-wedge realization is an
ordinary partition with fixed cells. It suffices to upper-bound
its stability at \(r=19/20\) and compare with \(S_{118/125}(T)\).

## A finite bound valid for arbitrary locations of the radial types

On the rational mesh in the input over \([R_0,R_1]=[1/20,15/4]\),
interpolate the exact upper wedge kernel quadratically in each
variable. Use the nonnegative Bernstein weights \(\psi_i\)
and signed middle stencil
\(2K_{\mathrm{mid}}-(K_{\mathrm{left}}+K_{\mathrm{right}})/2\).
Merge the consecutive endpoint weights and add the exterior
as one weight with zero kernel row. The total weights sum to
one. Write \(p_i=\int\psi_i\,d\mu\) and \(g_i\) for the conditional
mass of \(v\) using \(\psi_i\,d\mu/p_i\). Products of the analogous
conditional masses for the two active types give \(F_{ij}\)
and \(G_{ij}\). Their exact constraints used by the verifier are
\[
 \begin{gathered}
  0\le g_i,F_{ij},G_{ij}\le 1,\qquad
  F_{ij}\le G_{ij}\le\min(g_i,g_j),\qquad
  G_{ij}\ge g_i+g_j-1,\qquad F_{ii}\ge G_{ii}/2,\\
  \sum_i p_i g_i=m,\qquad
  \sum_j p_j F_{ij}= (m/2)g_i,\qquad
  \sum_j p_j G_{ij}=m g_i,\\
  F_{ij}+F_{jk}-F_{ik}\le g_j,\qquad
  G_{ij}+G_{jk}-G_{ik}\le g_j .
 \end{gathered}
\]
For the last inequalities sample the three node laws independently.
An active match at both pairs forces a match across the two
outer draws. The same argument applies when the middle draw
must be one of the two active labels but the match concerns
only activity. Both left sides are nonpositive if the middle draw
is inactive. The diagonal bound is \(u_1^2+u_2^2\ge(u_1+u_2)^2/2\).

Let \(h\) denote a cell length and \(a_0,b_0\) its endpoints.
The absolute weighted cubic interpolation factor is at most
\(h^3(b_0/a_0)e^{b_0h}/96\). This is the [absolute Peano
bound](THREE_CELL_QUADRATIC_RADIAL_INTERPOLATION.md#third-order-radial-error)
with the Rayleigh density ratio. Write \(g_*\) for the maximum
of these factors on the mesh. The marginal pure third derivative
norm of the full Mehler kernel in either radius is bounded by
\[
 C_3=(r^2/d)^{3/2}[8\phi(\sqrt3)+2\phi(0)] .
\]
Indeed, conditioning on \(X\) under the correlated law shows
that the radial derivative of \(\log M_r(X,Y)\) has conditional
law \(N(0,r^2/d)\) along the unit vector \(X/|X|\).
The same holds for the other radius. The mixed log derivative
is \((r/d)\cos(\theta-\omega)\), so the Cauchy–Schwarz
calculation from the [one-dimensional comparison](THREE_CELL_ONE_DIMENSIONAL_BAND.md#absolute-cubic-transport-error)
bounds the mixed sixth derivative norm by
\(6(r^2/d+r/d)^3\). Integrating only over the angular wedge and
the mesh cannot enlarge these absolute norms. Since \(F+G\le2\),
the error to add to the signed interpolant is at most
\[
 4\left(1-e^{-R_0^2/2}+e^{-R_1^2/2}\right)
              +4g_* C_3+12g_*^2(r^2/d+r/d)^3.
\]
The first term charges the omitted radial pairs by the union bound.

## Directed replay

At every mesh node the exact wedge kernel is evaluated from its
positive polar series through degree 460, enclosing the remaining
Poisson tail. The angular coefficient in degree \(k\) is
\(\int_{W_b\times W_b}\cos^k(\theta-\omega)\,d\sigma\,d\sigma\),
computed by the binomial cosine expansion and the exact arc sine
moments. The Gaussian factors separate in the two radii.

On each of the two width slabs in the input, use fixed rational
dual prices. The primal objective is the weighted sum of signed
kernel controls against \(F_{ij}+G_{ij}\). Subtract the priced
linear rows. The remaining linear maximization over the independent
unit boxes sums the positive coefficients. The row constants and
this sum are convex in \(m\) because the prices are fixed and the
coefficient dependence on \(m\) is affine. Checking the two
endpoints for \(m\) therefore covers the entire width slab.
Both slacks, after interpolation error and the lower-correlation
simplex comparison, are strictly greater than \(1/125\).

Finally a change in widths from \(q\) to \(p\) changes each
independently centered arc indicator by Gaussian \(L^1\) mass
\(\int |p_i-q_i|\,d\nu\). The OU scores lie in \([0,1]\), so
the change in the sum of their quadratic energies is at most
\(2\int |p-q|_1\,d\nu\). Circular rearrangement gives the stated
deficit for the surrounding actual width profiles.

[Directed checker](check_three_cell_common_wedge.py)
· [Rational dual prices](three_cell_common_wedge.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_common_wedge.py
