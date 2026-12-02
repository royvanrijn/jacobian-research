# The signed-contact moment solver at three quarters

The verifier covers a nine-dimensional moment box for ordinary balanced
planar right contacts at \(r=3/4\). It uses pointwise priced assignment to
exclude boxes and retains the complete unresolved frontier. The retained
run visits 1,023 boxes, excludes 68 and leaves 888 frontier boxes.
Four exclusions use a joint priced infeasibility witness.
[Retained replay input](three_cell_signed_contact_global_verification.json)

## The moment domain

Use the Hermites \(x,y,(x^2-1)/\sqrt2,xy,(y^2-1)/\sqrt2\).
Let \(u_0=(1,0)\), \(u_1=(-1/2,\sqrt3/2)\),
and \(u_2=(-1/2,-\sqrt3/2)\). By orthogonal alignment with
the labeled simplex, the candidate centroid rows are \(u_i B\)
for a symmetric positive semidefinite \(2\times2\) matrix \(B\).
An ambient reflection is allowed in selecting the coordinates.
The quadratic Hermite coefficients of the third label are determined
by those of the first two labels. This gives three coordinates for
\(B\) and six quadratic coefficients.

The balanced centroid bound
\(\|\int_{A_i}x\,d\gamma\|\le\phi(\Phi^{-1}(1/3))<3/8\)
gives \(0\le B_{00}\le3/8\) and \(0\le B_{11}\le9/20\).
The strict scalar bound follows by testing the upper-tail
rearrangement with threshold \(2/5\):
\(\phi(2/5)+(2/5)(1/3-\Phi(-2/5))<3/8\).
Also \(W_1(A)=(3/2)\|B\|_F^2\le9/(8\pi)\).
Positive semidefiniteness gives \(4B_{01}^2\le\|B\|_F^2\)
and hence \(|B_{01}|\le1/4\). The individual label Parseval
mass is \(2/9\) above the constant, so each quadratic
coefficient is in \([-1/2,1/2]\).
These bounds give the root box in the receipt.
[Sharp first-moment maximum](QUANTITATIVE_SIMPLEX_FIRST_MOMENT_STABILITY.md)

For a right-contact maximizer the centered winner prices have the
uniform enclosure \([-3/50,1/12]\), by (PE2) with the exact simplex
value at \(3/4\). These prices enter the winner test. The dual
assignment prices are independent trial multipliers.
[Quota endpoint price bounds, PE2](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#price-bounds-from-the-quota-endpoints)

## Directed exclusions

The first tier uses the first-moment contact floor, actual-label
and pairwise Parseval, radial second-degree bounds, correlation anchors
at \(1/2\) and \(1731/2500\), and the measure-preserving first and second
variation. For the latter the omitted chaos tail is retained in the
enclosure. The degree-two transport constraints can be loose.

The inner problem uses the signed affine score \(2L_K\) and the
shifted Hermite coefficients. On each box the chord of each square
gives an affine lower bound on
\(2L_K-\tfrac12W_1(e)-\tfrac3{16}W_2(e)\).
The exact disagreement Parseval mass is \(2\,\gamma(A\ne T)\).
The projected anchor rows use a shared residual slope and keep the
linear mismatch, score losses and slope in the priced problem.
For an inequality written \(a_j\cdot m\le b_j\) on the feature
vector \(m\), any nonnegative \(\lambda_j\) gives the lower bound
\[
 c_0-\sum_j\lambda_j b_j-\frac{1}{3}\sum_i p_i
 +\int \min_{i\text{ allowed at }x}
        \left[p_i+
        \left(c+\sum_j\lambda_j a_j\right)\cdot\varphi_i(x)\right]\,d\gamma(x)
\]
for the affine objective \(c_0+c\cdot m\) on that box. Here
\(\varphi_i(x)\) is the feature vector for assigning label \(i\)
at \(x\). A nonnegative lower bound on the signed objective excludes
a nonsimplex right contact. The omitted higher degrees are then
strictly favorable by (SC1). A strictly positive lower bound for
the zero objective instead proves infeasibility of the box.

The first use of priced assignment bounds each individual Hermite
coordinate before branching. The joint problem then couples those
coefficients to the loss and mismatch features. It integrates
pointwise minima over polar panels. Labels can vary arbitrarily
within a panel. Hermite averages on each panel are exact, score
averages have directed Taylor enclosures, and the missing radial
tail is charged explicitly. A label is removed on a panel only
when the OU head and the omitted pair-contrast Hermite tail bound
exclude it throughout the panel. Forced labels on a radial fan
give upper bounds on mixing and impurity for the circular cuts.

HiGHS proposes dyadic multipliers from numerical cell models.
Replay evaluates the proposed prices, multipliers, polar integrals
and tail bounds in Arb, without calling HiGHS. It also checks
that the pruned leaves and frontier form one complete subdivision
of the root. The local interface comparison is consumed through
the quantified aligned regret cutoff \(R_1\le 2^{-362}\).
[Signed right-contact comparison, SC1–SC6](THREE_CELL_SIGNED_CONTACT_TEST.md) ·
[Correlation-anchor cuts](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) ·
[Transport variations, MP1–MP4](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md) ·
[Explicit local radius, SLR1–SLR4](THREE_CELL_SIGNED_CONTACT_LOCAL_RADIUS.md)

## Reproduction and remaining coverage

Run from the canonical repository root. Generation used Python 3.12,
python-flint 0.9.0, NumPy 1.26.4 and SciPy 1.14.1. Replay can use the
same environment without SciPy.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_global.py \
      --radial 64 --angular 32 --budget 1023 --dual-depth 62 --dual 4 --depth 74 \
      --feasibility --focus 0.17 0 0.38 0.27 0 0.27 -0.135 0 -0.135 \
      --output /tmp/signed-contact.json

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_global.py \
      --verify research/plurality-stability/three_cell_signed_contact_global_verification.json

Use the driver's `--resume` option with an existing receipt to
recheck its leaves and spend a further budget on its frontier.
The focused point only orders the subdivisions. The other boxes
remain in the global frontier. The four joint priced witnesses
have directed lower bounds above \(1.33\) for the penalized zero
objective with their respective multiplier normalizations. They
are infeasibility margins, rather than stability gains.

The retained run uses zero minimum mismatch. Its 68 exclusions
are 46 coordinate support exclusions, four joint priced
infeasibilities and 18 other moment tests. Summing the exact dyadic
fractions of the leaf volumes excludes about 25.14 percent of the
ambient root box. The first-moment and gauge tests account for
essentially all of that volume. The joint witnesses are on fine
subdivisions and validate the coupled test on those slices.
The unresolved frontier contains all boxes outside the exclusions.
Its necessary conditions leave the existence of a maximizing
partition open. No new correlation interval
or all-candidate exclusion follows from this partial run.

[Search and replay driver](check_three_cell_signed_contact_global.py) ·
[Directed priced assignment](three_cell_signed_contact_assignment.py) ·
[Exact spectral cuts](three_cell_signed_contact_cuts.py) ·
[Transport enclosures](three_cell_signed_contact_stationarity.py)
