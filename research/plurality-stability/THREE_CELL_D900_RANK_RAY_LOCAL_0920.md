# Local continuum prices on the negative D900 ray

Fix the physical first-moment rectangle
\([.208,.229]\times[.106,.125]\) and the negative second-probe
condition \(x_2\le 0\). Retain the sixteen normalized physical and
weighted-sine coordinates at rate \(.920\), with polar order 186.
The local comparison holds on 31 terminal leaves of the rational head tree. They
are covered by the six nodes \(62,95,113,126,438,562\).
Node 62 contains twelve terminal leaves, including 397, 398 and 402.

## Comparison

For a fixed signed price \(\pi\), the rank-one angular comparison
bounds the rate-\(.920\) aligned gain by
\[
  I_\pi+\ell_\pi\cdot b+\sum_jd_j (Zb)_j^2.
\]
Here \(I_\pi\) is the integrated pointwise price on the full width
triangle. The finite rational box of a node bounds \(Zb\).
For node 62, refine the last six coordinate intervals by support
inequalities over the balanced profiles satisfying all node
constraints. For nodes 95, 113 and 126, apply the
[inverse-Gram rank bound](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md).
It keeps the probes fixed, reduces the two rank-square coefficients
to \(.804,.799\), and changes the affine term and constant by
expanding \(-(1-\lambda)|X_m(b)-X_m(\psi)|^2\). Condition the
eight intervals with the largest weighted squared widths on the
existing joint constraints, including the radial \(LDL^{\mathsf T}\)
coordinates. If \(Ab\le k\), any \(\lambda\ge0\), any ordinary balance
price \(\xi\), and any head direction \(v\) give
\[
 v\cdot b\le
 \lambda\cdot k+\int\max_{p\in\Delta_3}
 \{(v-\lambda^{\mathsf T}A)\cdot h(t,p)
      -\xi\cdot(p-(1/3,1/3,1/3))\}\,d\nu(t).
\]
The support replay uses the same Gaussian measure and rank-one probe
normalization as the price. It checks every conditional endpoint and
then applies the square secant on each verified interval. A second
joint support inequality bounds the resulting affine function of \(b\).

The local fit minimizes the sum of the signed price integral and
the outer joint support integral, sharing the linear head prices
and keeping the radial and angular templates fixed. A numerical
quadrature only supplies prices and nonnegative support
multipliers. The two support replays bound complete width triangles
and do not require a fixed width law.

Node 62 has directed rate-\(.920\) gain upper \(-.0021292056\).
The corresponding bounds are \(-.0062413527\), \(-.0023057673\),
\(-.0034898686\), \(-.0020085661\) and \(-.0011033559\) on nodes
95, 113, 126, 438 and 562, respectively. The packet also independently
retains individual prices for nodes 397, 398 and 402.

The clipped .892 comparison supplies left reserve .000126126 on the
physical first rectangle. The piecewise scaled chord with right
reserve .000900 therefore gives a strict comparison on every listed
node throughout \([.892,.920]\). The shape profile and the head
condition at .920 are fixed across the chord.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_rank_ray_local_0920.py --full-price

The replay checks the physical planes and root bounds, reconstructs the
rational tree and checks the conditional supports, price integrals and
piecewise chord on the selected nodes. Other head boxes remain outside
the scope of this comparison.

[Rank-one angular comparison](THREE_CELL_ANGULAR_RADIAL_RANK_ONE.md)
· [Scoped D900 ray comparison](THREE_CELL_D900_RECENTER_0920.md)
· [Scaled correlation chords](THREE_CELL_SCALED_HERMITE_CHORD.md)
