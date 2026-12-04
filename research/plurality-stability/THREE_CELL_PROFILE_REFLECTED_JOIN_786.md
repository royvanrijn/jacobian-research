# The reserved direct terminal comparison at 0.786

At \(r=393/500\), let \(X_r(p)\) be the independent arc-envelope
gain over the simplex for a balanced width profile \(p\). Use
the relative flat-row denominator \(B_r(p)=d\|z\|_{H_0}^2\)
of the reflected join, where \(d=1-r^2\) and
\(z=p-(1/3,1/3,1/3)\). The direct terminal comparison proves
\[
 X_{393/500}(p)<-B_{393/500}(p)/4000
 \qquad\text{for every nonconstant balanced width profile.}
\]

Use the relative reserve \(1/4000\) throughout the live row
updates, including the complete stage-150 gain \(7/2\).
Continue the same directed row updates to stage 180. The
terminal checker matches the actual row, centered trial,
finite spectrum, modal amplitude and moment caps to the
terminal fixture at that stage. The live script applies all 17
priced gains at the exact recorded inputs. The separate
previous-stage CLI also checks the requested final gain
when invoked through stage 125 or 150. The first-tilt raw and mean
caps at this checkpoint are below \(0.046261069\) and
\(0.066653167\), respectively. The stage still has a centered
norm above the reserved threshold. The proof uses the actual
signed angular slack on every profile.

A nonconstant profile violating the claimed reserve belongs
to the live adverse modal cone. Its modal amplitude \(A\)
is positive, since the residual norm bound forces \(z=0\)
when \(A=0\). For \(A\le1/10\), use the raw-conditional shaped
comparison used at stage 150. The new first coefficient cap
is \(286531/100000\) and the complementary constant is
\(113/125\). The first normalized tilted modulus is below
\(29/20\) at price \(7/2\), and the second is below \(3/4\)
at price \(3\). The Taylor constant \(1143/50\) and the
pointwise floor \(61/10\) are verified for this first
coefficient. The joint second-tilt charge is
\(r^2(3/4)/(32\pi^2)\). The 15 contiguous exact raw-ratio
bins cover \(0\le R/A^2\le29/20\). In each bin the directed
radial bound exceeds the complete modal growth and shared
second-tilt charge by more than \(23/5000\).

For \(1/10\le A\le A_{\max}\), use the signed comparison
(SM1) with directional residual prices (DRS1). Condition
the negative first angular remainder and its pointwise
correction on the same sine and amplitude cell. A fixed
nonnegative whole-ellipse price couples the tilted mean
and the raw moment with the same modal vector. The
adverse comparison has zero sine blend on every leaf.
It directly bounds the normalized upper side of (SM1).

The 238 rational cells cover the original normalized sine,
amplitude and direction domain. The witness prices are
dyadic, and the checker recomputes the radial quadrature,
triangle mesh corrections, whole-ellipse and complementary
metric charges with directed arithmetic. It checks all five
vertices of the convex polar enclosure of each cell.
The largest directed upper is below \(-0.00003317\).
Subdivisions of any original cell cover that cell completely.

The resulting right reserve has the same flat-row
normalization as the existing left reserve \(1/100000\)
at \(98/125\). The reflected chord, whose directed surplus
exceeds \(0.000044467499\), therefore establishes strict
arc-envelope comparison throughout \([98/125,393/500]\)
for nonconstant profiles. Equal-width angular rigidity
and the dimension-reduction argument give unrestricted
balanced three-cell Gaussian simplex optimality and
uniqueness through \(393/500\). The Gaussian-to-discrete
transfer gives the corresponding asymptotic balanced
low-influence voting bound.

[Signed modal comparison](THREE_CELL_SIGNED_MODAL_TERMINAL.md)
[Directional prices](THREE_CELL_DIRECTIONAL_RESIDUAL_SINE.md)
[Preceding live stages and raw-conditional comparison](THREE_CELL_786_STAGE112.md)
[Reflected chord](THREE_CELL_REFLECTED_CHORD_TO_786.md)
[Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage180_terminal_786.py --workers 6

The full command authenticates every predecessor gain by
replaying its directed prices. After those gains have been
checked separately, the two commands below can verify the
exact state recurrence using the pinned gain receipts as
premises, then replay both terminal branches on that state.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage180_live_provenance.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage180_terminal_786.py --workers 6 --fixed-only

[Terminal checker](check_three_cell_stage180_terminal_786.py)
[Stage provenance checker](check_three_cell_stage180_live_provenance.py)
[Exact terminal receipt](three_cell_stage180_terminal_786_verification.json.xz)
