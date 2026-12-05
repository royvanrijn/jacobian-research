# Conditioned pair balance for annular width comparisons

Balance of a partition holds after conditioning a lifted
pair model on any local width. Keeping these conditional
equations gives a directed exclusion at \([.94999,.95001]\)
for a family with both signs of the AP7 probe.

Use \(t=|x|^2/2\) and divide the radial law
\(d\nu(t)=e^{-t}dt\) into 24 annuli of equal mass. Let \(q\)
be any step profile on these annuli of the form
\[
 q(t)=\bigl(x(t),(1-x(t))/2,(1-x(t))/2\bigr),\qquad
 x(t)\in\{0,1/12,\ldots,1\}.
\]
Use the AP7 probe \(\varphi\) of the \(.95\) point receipt
in [the sharp pair comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md)
and assume
\[
             \left|\int\varphi(t)(x(t)-1/3)\,d\nu(t)\right|
                  \ge 3/50.
\]
If the three widths \(p_i\) of a balanced planar partition
satisfy \(\int |p_i-q_i|\,d\nu\le 1/1250\) for each label,
its stability is below the simplex value by more than
\(6\cdot10^{-4}\) throughout \([.94999,.95001]\).
The three actual width functions can vary arbitrarily inside
each annulus subject to these distance bounds. They need no
angular shape assumption.

## Balance as a marginal constraint

Use the letter \(x_a\) for the spectator width on annulus
\(a\) of the step profile. A coupled finite model has variables
\(\mu_a(s)\) for each allowed width and
\(\pi_{ab}(s,u)\) for \(a<b\). These are probability marginals
on one and two annuli. Require \(\pi_{ab}\) to have marginals
\(\mu_a,\mu_b\). For convenience set
\(\pi_{ba}(u,s)=\pi_{ab}(s,u)\) for reversed pairs.
The additional constraints are
\[
 \left(\frac{s}{24}-\frac13\right)\mu_a(s)
       +\sum_{b\ne a}\frac{1}{24}\sum_u
                          u\pi_{ab}(s,u)=0.                  \tag{CB1}
\]
They follow by multiplying
\(\sum_b x_b/24=1/3\) by the event of state \(s\) at \(a\).
In particular they hold for every deterministic width
vector, using its point masses. They also hold under
any mixture of individually balanced vectors.

For each label the paired centered-arc energy at
\(r=19/20\) is affine in these variables, with a unary
term on \(\mu_a\) for \(a=b\) and a pair term on
\(\pi_{ab}\) for \(a<b\). Each coefficient uses the
exact integrated radial kernel of its annulus pair.
The AP7 probe is also affine, with coefficient
\(\int_{\text{annulus }a}\varphi\,d\nu\) times \(s-1/3\).
For each sign, retain the corresponding halfspace
condition on the probe. Retain the two distinct
label floors for the energies of \(q\). These are
legitimate necessary constraints for a partition at least
as stable as the simplex, with the transport allowance below.

## Directed dual and transport

The retained heads use polar degrees through 320 and
angular harmonics through 48. Each harmonic's kernel
matrix is a positive sum of outer products of gamma panel
mass vectors. For each polar degree the factorial ratio
decreases with harmonic order. Multiplying the first omitted
harmonic's factorial ratio by the Parseval bound on the
discarded feature mass bounds the omitted energy. The
tail beyond the last polar degree adds at most
\((1+r)r^{321}\). These bounds apply to both the sum of the
three label energies and any individual energy.
See [the compatible polar expansion](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md).

The head LP has one equality for each marginal
normalization, each marginal consistency row and each
equation (CB1). The retained inequality prices are
nonnegative, one for each of the two label floors and
one for the probe. The checker uses dyadic prices
for both signs. For each group \(\mu_a\) or \(\pi_{ab}\),
its entries sum to one, so the positive maximum of the
directed reduced costs in that group bounds the total
residual for the group. Summation gives a dual bound
without assuming exact feasibility of the rounded prices.

The required floors for the exact \(.95\) energies of \(q\)
are \(1/9+.16563-.001\). Subtract the positive spectral tail
to obtain a safe necessary floor for each head. The
maximum total exact aligned value in the resulting
comparison is bounded as follows.

| Probe sign | Total stability upper bound at \(19/20\) |
| --- | ---: |
| \(\int\varphi(x-1/3)\ge .06\) | \(0.848179\) |
| \(\int\varphi(x-1/3)\le -.06\) | \(0.847589\) |

To justify the floors, first note that the mass of \(x\)
is an integer multiple of \(1/288\) within \(1/1250\)
of \(1/3\), so \(q\) is balanced exactly.
Let \(S_r(H)\) denote the Gaussian halfspace energy at
mass \(1/3\). A balanced partition with
\(S_r(A)\ge S_r(T)\) must give each label energy at
least \(S_r(T)-2S_r(H)\). Circular rearrangement gives
the same floor for each aligned width energy at \(r\).
The aligned energies of balanced widths at a common
rate have Lipschitz constant one in radial \(L^1\)
distance, by nesting the centered arcs and using
\(0\le T_r(1_A+1_B)\le2\).

Let \(R=.95001\), \(\Delta=10^{-5}\).
The derivative of the stability of a set of fixed mass
\(m\) lies in \([0,m(1-m)/(1-R)]\) on the band.
This follows from its positive Hermite expansion and
\(nr^{n-1}\le1/(1-R)\). The simplex derivative is
bounded by \((2/3)/(1-R)\), and \(S_r(T)-2S_r(H)\)
has derivative of absolute value at most this bound.
Thus moving the floor and the width comparison to
\(.95\) together costs at most
\((8/9)\Delta/(1-R)+1/1250<.001\).
The directed halfspace comparison provides the
lower floor \(1/9+.16563\) at \(.95\).
Moving back to the full rate band costs at most
\(3/1250+(2/3)\Delta/(1-R)\) in the deficit:
the rate cost uses monotonicity of both stability
functions, so their difference is bounded by the
larger derivative bound. This proves the claimed
strict deficits.

## A continuous-width version of the constraints

The conditional balance equations also allow barycentric
width variables, with an explicit Jensen correction to the
energy. At each radial node place the width vector inside
a triangle of a simplex mesh and represent it by its
barycentric law \(\mu_a\). Take
\(\pi_{ab}=\mu_a\otimes\mu_b\), including for two copies of
the same node. Then for each label
\[
 \sum_b \omega_b\sum_u u_i\,\pi_{ab}(s,u)
                        =\mu_a(s)/3
\]
when \(\omega_b\) denotes the radial node mass.
The two copies at a node are supported on pairs of
vertices of its own simplex. The radial width variance
\(\sigma_{a,i}^2\) equals
\(\tfrac12\sum_{s,u}(s_i-u_i)^2\pi_{aa}(s,u)\), so it can
be retained as a linear term in the model.

For an angular node-pair kernel \(k_{ab}\) decreasing
with angular distance, its arc pairing is separately
concave, and the magnitude of either pure second width
derivative is at most \([k_{ab}(0)-k_{ab}(\pi)]/2\).
Consequently the sum of interpolated full-kernel energies can
be augmented by
\[
 \frac12\sum_a\omega_a\sigma_{a,i}^2
                         \sum_b\omega_b[k_{ab}(0)-k_{ab}(\pi)]
\]
as an upper bound for the energy of the original nodal widths. This follows by the
second-order Jensen inequality in both widths. The node
laws retain exact means, ordinary balance and radial
probe values. A complete cover without the step-profile
restriction requires controlling this correction together
with the radial kernel error and the LP upper bound.


## Exact local law constraints for the interpolated model

The local self-pair relaxation can be made exact before
any coupling across distinct radial nodes is imposed.
For a width mesh, index the self-pair matrix by all mesh
vertices. The convex hull of barycentric self-pairs
\(\mu\mu^{\mathsf T}\), each supported on a single mesh
simplex, consists exactly of matrices with total entry
sum one that decompose into a sum of entrywise nonnegative
positive semidefinite blocks supported on those simplices.
Here the mesh simplices may be intervals or triangles.
The accompanying marginal is the row sum of the matrix.

Indeed each self-pair is such a block. Conversely a
nonnegative positive semidefinite block on at most
three vertices is a sum of nonnegative rank-one
matrices. To verify the three-vertex case, first discard
zero diagonals and scale the other diagonals to one.
Choose a pivot so the off-diagonal entry between the
remaining two vertices is a largest correlation.
All three correlations are in \([0,1]\), so subtracting
the pivot product leaves the other off-diagonal entry
nonnegative. The Schur complement is positive semidefinite
and nonnegative on two vertices, hence has a nonnegative
Cholesky factor. Undoing the diagonal scaling gives
the stated rank-one representation. For an individual
factor \(vv^{\mathsf T}\), \(v\ge0\), normalize
\(v\) by its coordinate sum and use the square of that
sum as its mixture weight. The weights sum to one.

For a scalar grid, an entrywise nonnegative tridiagonal
positive semidefinite self-pair matrix already has the
required decomposition: approximate by positive definite
matrices if necessary and use the nonnegative bidiagonal
Cholesky factor. Its columns are supported on neighboring
states. Thus positivity gives a direct constraint on the
variance used in the Jensen correction. In a triangle
mesh one can instead allow a separate \(3\)-by-\(3\)
block per triangle. The directed linear certificates
above use the looser adjacent-support model. Local block
positivity can be imposed jointly with their conditional
balance and probe constraints.

## A single-label comparison without a width lattice

A second receipt applies on the same correlation band
with no restriction on the other two labels. Let \(x_a\)
be the average of one label's width on annulus \(a\),
and let \(x\) be the resulting step function. If
\[
  \int\varphi(t)(x(t)-1/3)\,d\nu(t)\ge 1/10,\qquad
  \int |p_i(t)-x(t)|\,d\nu(t)\le 1/6000,
\]
then this label's stability is below the necessary
competitive-partition floor \(S_r(T)-2S_r(H)\) by more
than \(8\cdot10^{-5}\). The \(x_a\) can be arbitrary real
widths in \([0,1]\).

In the scalar barycentric model, let \(\pi_{aa}\) be the
symmetric law of two independent copies from the two
endpoints that bracket \(x_a\). It has a diagonal and
at most one nonzero adjacent off-diagonal entry in its
upper triangle. Its marginal is \(\mu_a\) and its total
upper off-diagonal mass is at most \(1/4\). The conditional
ordinary balance equations and the conditional lower
bound on the AP7 moment both hold after multiplying by
any local width event, including the contribution from
\(\pi_{aa}\). These constraints remain linear when the
support is relaxed to all adjacent pairs in the supplied
scalar mesh. The upper off-diagonal mass coefficient of
each adjacent pair also gives its contribution to the
Jensen variance, namely the squared width difference
times that mass.

For this fixed annular kernel, write \(d=1-r^2\). The
zero-angle kernel row integrated over annulus \(D_a\)
is bounded by
\[
 R_a=\int_{D_a}\left(e^{-r^2t/d}
               +\frac{2r\sqrt{\pi t}}{\sqrt d}\right)d\nu(t).
\]
This follows by completing the square in the polar Mehler
density. The directed dual charges \(R_a/2\) times the
variance from the adjacent pairs. In the residual repair
for \(\pi_{aa}\) an upper off-diagonal entry counts twice
towards the unit group mass. The full upper comparison at
\(.95\), including the polar tail and the interpolation
correction, is below \(.2763080\).
The near-band spectral transport for the label floor
costs at most \((8/9)\Delta/(1-R)\), as above.
The width approximation costs at most \(1/6000\), since \(x\)
and \(p_i\) have exactly the same ordinary mean. Comparing
to \(1/9+.16563\) gives the asserted margin.

[Directed checker](check_three_cell_conditioned_pair_widths.py)
· [Grid-profile dual](three_cell_conditioned_pair_widths.json)
· [Continuous-width dual](three_cell_continuous_pair_widths.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_conditioned_pair_widths.py
