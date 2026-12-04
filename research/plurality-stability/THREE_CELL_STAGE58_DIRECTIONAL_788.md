# The complete stage-58 gain at \(197/250\)

At \(r=197/250\) with reserve \(1/200000\), the actual stage-58
radial state admits gain \(329/100\). The shared projected tilt
ellipses and 512 closed bins verify the low-amplitude branch through
\(107/1000\) with raw moment less than \(0.023465707\).

## The joint conditional sine floor

The high-amplitude support uses the same anisotropic residual
inequality as the previous proof. On a given cell let \(A_*\) be
the amplitude upper bound, \(m=|\mu|\) the common tilted mean norm,
and \(R\) the raw tilted moment. Every verified projected ellipse
gives
\[
 R\le M_j A_*^2-(m-|c_j|A_*)_+^2/v_j.
\]
Intersect these upper bounds with the existing raw cap, including
the summed sine cap. To upper bound the scalar
\(Q=3R+2\sqrt{2/3}\,m-2m^2\), split the mean interval into 64
closed bins. The bound on \(R\) decreases with \(m\), and the
remaining quadratic increases over the checked mean range.
Use the left endpoint for the raw cap and the right endpoint for
the mean quadratic. The secant argument is at most \((2/3+Q)/2\);
intersect its upper bound with the previous separate control.
This improves the floor and the existing pointwise shape factor
using the same profile at all projected prices.

## Rebase the strict high cover

The high cells are proved at the stronger gain \(33/10\) with
cutoff \(507/5000\), on this exact same state. The signed comparison
gives the stronger gain on each listed cell. It implies \(329/100\)
there because the tilted variance is nonnegative. At the actual
cutoff \(107/1000\), intersect each retained physical amplitude
cell with the high interval and renormalize by its exact length.
The checker verifies the union of the rebased leaves as a complete
rational partition. Thus the low branch and retained high leaves
cover the entire state.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage58_directional_788.py --workers 4

The default checker rebuilds and matches the actual state before
applying the new gain. The fixed-state mode checks the last
gain on the supplied fixture. This is a bootstrap gain. It gives
no unrestricted comparison at \(197/250\).

[The stage-43 local raw cap](THREE_CELL_STAGE43_DIRECTIONAL_788.md).
[The stage-50 gain](THREE_CELL_STAGE50_DIRECTIONAL_788.md).
