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

## Shallow pricing and the regret chart

The adaptive search schedules the shallowest open depths, including
children added after a resumed search starts. It attempts infeasibility
pricing before signed-objective pricing. A finite proposal budget applies
to the search, with a separate pass over old leaves using inherited
witnesses. The original run above used the driver at commit
1d647e463. Its receipt remains replayable with the current driver.

For a zero-objective witness at fixed correlation, the weighted feature
direction \(c=\sum_j\lambda_j a_j\) is independent of the moment box.
An Arb enclosure for the unrestricted balanced support of \(c\), with
its trial label prices, can therefore be used on any box in the same
coordinate system. Every application recomputes the right-hand-side
charge. It combines the multipliers before enclosing the shared
\(W_1(e),W_2(e)\), so a cancellation between two rows can reduce that
charge. The verifier uses the same fixed-direction support for repeated
witnesses and recomputes each leaf's charge.

The branch heuristic compares inherited lower bounds on both children
of several candidate axes and checks the cheap first-moment and
positive-semidefinite exclusions. It prefers a split with more excluded
children, then the better lower child bound. Sampled LP and heuristic
values only select trial multipliers and subdivisions. The guarded
polar support and exact split tree determine what is excluded.
For a large grid, the proposer can generate aggregate constraints
from trial label assignments in place of solving the full panel LP at
every call. Each proposed witness still goes through Arb. The resumed
frontier can be divided into disjoint root subtrees handled by separate
processes. Replay checks their merged root cover.

With the optional regret coordinates write
\[
 a=\kappa-u+h,\qquad d=\kappa-u-h,\qquad
 \kappa=\sqrt{3/(8\pi)},\qquad R_1=3\kappa u ,
\]
where \(a=B_{00}\), \(d=B_{11}\), and \(b=B_{01}\). Thus the first
subdivision variable is a multiple of \(R_1\). The first-moment maximum
gives \(b^2+h^2\le2\kappa u-u^2\) and \(W_1(e)\le2R_1\).
The normalized transport bound gives a quadratic transfer norm at
most \((8/\sqrt3)\sqrt{R_1}\) for each label and hence
\(W_2(e)\le64R_1\). These inequalities keep the moment enclosures
shrinking towards the reference head in small-regret boxes. The
local cutoff is now \(R_1\le 1/6400000000\) at \(r=3/4\).
The wider-strip lower bound for the signed pair gap is also used
on every polar panel.
[Normalized sector and local proof](THREE_CELL_SIGNED_CONTACT_NORMALIZED_LOCAL.md) ·
[Dual proposer](three_cell_signed_contact_search.py)

## Retained adaptive run

The continuation makes 96 new priced attempts, at depths six through
eight. It excludes four depth-six boxes, which account for exactly
\(1/16\) of the original ambient box. Two use fresh priced
witnesses and two use their cached support bounds. The inherited
witness pass excludes another 593 fine boxes without a fresh LP.
The merged receipt excludes 665 boxes in total and leaves 799
unresolved boxes. Its exact excluded ambient volume fraction is
\(2635239/8388608\), about 31.41 percent, compared with about
25.14 percent in the original run.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_global.py \
      --resume research/plurality-stability/three_cell_signed_contact_global_verification.json \
      --budget 512 --dual 96 --dual-depth 6 --axis-probes 4 --cut-limit 48 --workers 2 \
      --output /tmp/signed-contact-adaptive.json

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_global.py \
      --verify research/plurality-stability/three_cell_signed_contact_adaptive_verification.json

Use the regret flag on a fresh search to exercise the regret chart.
The retained adaptive run uses the original linear-coordinate
root so that its volume fraction is directly comparable. The
remaining boxes survive their necessary tests within this budget.
In particular, shallow attempts on most boxes provide no positive
directed margin. Close to the simplex the scaled moment enclosures
reduce the range to search, while the polar support error still has
to resolve a signed objective on the scale of \(R_1\).
The receipt supplies a partial right-contact exclusion at the single
correlation \(3/4\).
[Adaptive replay input](three_cell_signed_contact_adaptive_verification.json)

The subsequent geometric replay shares centroid refinements across
the surviving quadratic boxes and tightens the directed support near
the simplex. [Geometric frontier](THREE_CELL_SIGNED_CONTACT_GEOMETRIC_FRONTIER.md)
