# Continuous price-free two-forward-probe cuts

Let \(T\) be the centered regular three-cell simplex, with rays
\(\tau_j\) at angle \(2\pi j/3\), and \(T_j\) counterclockwise
from ray \(j\). Work with the B12 polar panel convention of the
matched 24-panel experiment: radial cut \(\sqrt{2\log 2}\),
outer cutoff 12 and 12 equal angular sectors starting at angle
zero. Let \(q_{Ci}\) denote the Gaussian conditional mass of
label \(i\) in panel \(C\), with true panel mass \(p_C\).

The two directed cases below hold for every \(r\in[.90,.91]\).
Each row box allows independent normalized coordinates
\(q_{Ci}\) within \(1/200\) of the stated exact rational center.
Inside a panel the assignment may be arbitrary. The bounds also
apply to a conditional mean assignment for a nonnegative weight
\(w\) if its normalized panel masses lie in the same box. No
score equality on a full line is assumed.

| Mass row box | Ray \(j\) | Ordered radii \((s,t)\) | Upper bound on \(H_j(s)-H_j(t)\) | Radius \(\eta\) |
|---|---:|---|---:|---:|
| Archived lift conditioned row 37 | 1 | \((.25,1.75)\) | \(<-.0751\) | .021 |
| Opposite balanced radial rotations | 0 | \((1.94,.44)\) | \(<-.0825\) | .023 |

Here \(H_j(u)=[T_r(1_{A_{j-1}}-1_{A_j})](u\tau_j)\), the actual
unadjusted pair contrast for a deterministic assignment, or the
same score of the conditional mean. On either row box, an
adjusted-score winner must lack positive support of at least one
incident label in at least one of the two radius-\(\eta\)
observation disks. For a conditional family this means there
cannot be positive support for both labels in both disks for
almost every candidate under the weighted law.

Indeed the Lipschitz constant of each pair score is at most
\(k_r=r\sqrt{2/\pi}/\sqrt{1-r^2}\), by differentiating the
conditional Gaussian mean. If both incident labels occur
within \(\eta\) of one observation, their actual winning scores
bound \(H_j\) within \(k_r\eta\) of their common price difference.
Having both occupancies at both observations thus gives
\(H_j(s)-H_j(t)\ge-2k_r\eta\), also after conditioning.
Both table bounds are strictly smaller than this lower bound.
This creates an explicit disjunction for finite models with
local assigned masses and the same continuous score field as
their stability and flow features.

## Continuous support using two thresholds

Fix the source angular/radial panel \(C\), and let
\(K(y)=M_r(s\tau_j,y)-M_r(t\tau_j,y)\). Use \(i=j-1\) and
\(\ell=j\). For any proposed rational thresholds \(u_1,u_2\),
\[
 \int_C K(y)(1_{A_i}(y)-1_{A_\ell}(y))\,d\gamma_2(y)
 \le p_C\big[u_1 q_{Ci}+u_2(1-q_{C\ell})\big]
  +\int_C [(K-u_1)_++(K-u_2)_+-K]\,d\gamma_2 .
\]
This follows by writing the contrast as
\(1_{A_i}+(1-1_{A_\ell})-1\) and applying each threshold to its
corresponding positive subassignment. The same row holds for
all fractional assignments and after conditioning. The
integrand on the right, as a scalar function of \(K\), is
convex and 1-Lipschitz. Its maximum over an enclosing interval
is attained at an endpoint.

The Arb checker evaluates at \(r=181/200\). It divides each
included panel's polar angular interval into 48 pieces and uses
200 inner and 440 outer radial steps on \(B_4\), respecting the
radial threshold. For one observed endpoint the logarithm of
the positive kernel factor is
\[
 -\log(1-r^2)+
 \frac{rsR\cos(\theta-\arg\tau_j)-r^2(R^2+s^2)/2}{1-r^2}.
\]
It is increasing in the cosine and concave in the source
radius \(R\). Thus the minimum on a polar rectangle
uses the lower cosine endpoint and a radial endpoint. The
maximum uses the upper cosine endpoint and the clamped
quadratic vertex. This bounds \(K\) by subtracting the two
enclosures. Each rectangle uses its exact Gaussian mass.

On \(B_{12}\setminus B_4\), use the dual integrand at \(K=0\)
and charge its 1-Lipschitz deviation. The actual score
contribution outside \(B_{12}\) is charged at the same time.
Their combined cost is at most
\(\int_{B_4^c}(M_r(s\tau_j,\cdot)+M_r(t\tau_j,\cdot))d\gamma_2\),
bounded by the two exact planar Gaussian radial tails. These
are uniform over continuous assignments and need not be paid
twice. The row-coordinate perturbation incurs at most
\(\sum_C p_C (|u_1|+|u_2|)/200\).

For rate transport differentiate the conditional Gaussian
kernel in \(r\), writing \(Z=(Y-rx)/\sqrt{1-r^2}\). Its
logarithmic derivative is
\[
    \frac{x\cdot Z}{\sqrt{1-r^2}}+
             \frac{r}{1-r^2}(2-|Z|^2).
\]
Since \(\mathbb E|2-|Z|^2|=4/e\) in two dimensions, the
\(L^1\) derivative bound for the difference of the two kernels
is
\[
  (s+t)\frac{\sqrt{2/\pi}}{\sqrt{1-r^2}}
             +\frac{8r}{e(1-r^2)} .
\]
Use its value at .91 times the maximum displacement
\(1/200\) from \(181/200\). This is a whole-band error on the
physical Gaussian law.

## Two inputs and matched controls

The first center is the normalized conditioned row 37 of the
archived positive 24-panel fixture, rounded to the explicit
rational probabilities in the input. Its conditional
statistics come from numerical data. The proof of the box
inequality depends only on the exact rational center and
thresholds, not on feasibility of the archived lift.

The second center comes from a genuine balanced partition:
rotate \(T\) by \(+\pi/3\) inside
\([.48,\sqrt{2\log2}]\) and by \(-\pi/3\) inside
\([1.98,B]\), leaving it unchanged elsewhere. Choose the unique
\(B\) for which the two annuli have equal integrals of
\(R^2e^{-R^2/2}\,dR\). The checker verifies
\(3.50820<B<3.50822\), hence the exact ordinary panel mass vector
is within \(10^{-5}\) of the rational box center. Rotation
preserves the equal angular label masses at every radius.
The two sine contributions to the labelled centroids cancel,
and the cosine factor is positive. Thus the centroid matrix is
a positive scalar multiple of the reference one, and this
actual source passes all valid centroid constraints. It retains
both incident reference labels in the two observation disks,
because the pure radial clearance is .04 at each.
Its violation of measured pair-score compatibility is therefore
a separate obstruction from a conditional centroid cut. The
mass-box statement covers other sources with the same coarse
probabilities and occupancies, including sources without the
radial shape of this fixture.

In the floating matched probe test, the unconditioned rows of
both archived D3-symmetrized fixtures satisfied all five
combined mean/halfspace rows and all line observations. On
the conditioned rows 4, 37 and 40, the minimum max-norm
residual of the five rows was respectively
\(.11575,.07903,.17045\) for the old positive lift, and
\(.04424,.11338,.06352\) for the later near-simplex numerical
control. Those figures allow independent within-subatom
assignments on a fixed polar submesh. Already the centered
unconditioned averages hide these conditional deviations.
No continuous exclusion is inferred from this floating
discretization. The two-probe box statements above instead
use complete continuous support.

The directed checker accepts either exact witness JSON.
[Conditioned row 37](three_cell_two_forward_probes_conditioned_row_37.json) ·
[Opposite rotations](three_cell_two_forward_probes_aligned_rotations.json) ·
[Directed checker](check_three_cell_continuous_two_forward_probes.py)
Its optional bank output rounds the affine support coefficients
upwards and uses the existing 24-panel pair-moment bank schema.
For the conditional fixture it emits six dihedral copies.
Such a row is necessary for laws with the corresponding
two-point clean-occupancy condition. Imposing it
unconditionally on unknown stationary laws would be invalid.

A matched floating step-kernel control composed the six old
continuous centroid rows with the six conditional probe rows.
It returned adverse value −5.90634e−6, compared with
−6.28119e−6 in the saved centroid-only control.
Adding a valid row cannot enlarge the feasible region, so the
difference at this solver precision does not establish an
aggregate improvement. The directed row-box bounds stand
independently of either optimization.

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_continuous_two_forward_probes.py research/plurality-stability/three_cell_two_forward_probes_conditioned_row_37.json
.venv/bin/python -Bu research/plurality-stability/check_three_cell_continuous_two_forward_probes.py research/plurality-stability/three_cell_two_forward_probes_aligned_rotations.json
~~~
