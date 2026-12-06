# Shared-price regions in the central D900 rectangle

Let \(p(t)\) be an arbitrary balanced width profile. Use the fixed
[two physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
with centered label vectors \(\beta_a=(x_a,y_a-x_a,-y_a)\).
The regions below lie in the first physical rectangle
\((x_1,y_1)\in[.172,.201]\times[.166,.196]\).
Their aligned-arc gain is strictly negative throughout
\([.892,.920]\).

| Region | Complete physical conditions on the second head |
| --- | --- |
| Lower cap | \(x_2\ge0,\ y_2\le.08,\ x_2+.64y_2\le.078\) |
| Upper shoulder | \(x_2\ge0,\ .23\le y_2\le.255,\ x_2-1.2(y_2-.23)\le.065\) |
| Vertical strip | \(0\le x_2\le.019,\ y_2\le.255\) |

All feasible sine means are included. Together with the earlier west
and top comparisons, the vertical strip covers \(x_2\le.019\)
for every feasible \(y_2\) in the central first rectangle.
Each \(.920\) deficit exceeds
\(.00023\). The [clipped .892 comparison](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
supplies deficit \(.0006994055\) for the same width profile. The
[piecewise squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
then joins the endpoints with surplus greater than \(4.84\cdot10^{-7}\).

## A common head body from the previous complete trees

Use the ten coordinates \(b\) of the physical head and the two
normalized three-label sine means from the
[west and top proofs](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md).
The radial diagonalizing map \(T\) gives \(z=Tb\). Each previous
directed leaf price used a linear functional \(v\cdot b\) and
nonnegative multipliers \(\mu\) for its constraints \(Ab\le k\).
The associated Gaussian support inequality for
\((v-A^{\mathsf T}\mu)\cdot b\) holds on the entire attainable
head set, since the width integral uses only ordinary balance and
the common pointwise width triangle. Dropping the leaf constraints
leaves this unconditional plane. The replay can regenerate all
378 planes from the 342 previous leaves and the two sets of
coordinate-support queries. The three proofs use the same bank.

## Blend prices with their residuals

The west, top and upper-cap prices share a diagonal quadratic
\(Q(z)=\sum_j d_jz_j^2\) and positive residual form \(R\).
For a template \(G_i\), the checked price \(U_i\) bounds the gain
after retaining the extra negative square
\(-\langle F-G_i,R(F-G_i)\rangle\), where \(F\) contains the
radial and angular width fields. For \(0\le w\le1\), positivity
of the squared residual around \(wG_i+(1-w)G_j\) gives
\[
  S^{\rm arc}_{.920}(p)-S_{.920}(T)
  \le wU_i(z)+(1-w)U_j(z)
       -w(1-w)\langle G_i-G_j,R(G_i-G_j)\rangle .
\]
This is the positive-residual interpolation of the
[price corridors](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md)
with the unranked two-harmonic variance form. The directed
lower Gram bounds are \(.008928002572\), \(.014977502971\)
and \(.005432415140\) for west–top, west–upper-cap and
top–upper-cap. The radial part uses exactly the lower row of
the original prices. The angular part keeps all 18 stored
template fields at polar orders through 186. The only omitted
terms are positive angular variances. The finite angular
subtraction uses \(\alpha=1-.920^2\) on the first two
harmonics. The verifier retains the original label symmetry
by allowing a common permutation of both physical vectors
and both angle vectors.

## Exact support and the complete covers

On every current box in diagonal coordinates, replace \(Q(z)\)
by its square secants. For a profile whose gain is at least
\(-.00023\), each of the resulting affine price upper bounds
must be at least that large. Contract only under those
necessary affine conditions, using nonnegative rational
multipliers and bounding the multiplier-rounding residual
on the current box. If the necessary conditions contradict
a directed bound, the whole initial box is certified. Bisect
the contracted box otherwise. Both children cover every
potentially adverse point of the parent.

The replay also uses directed continuum support of affine
price blends subject to the same physical and box conditions.
The price mixture has nonnegative weights summing exactly
to one. The support functional and condition multipliers
use the same balanced three-label width profile. A new
Gaussian support plane is unconditional and can be reused
on subsequent leaves. The numerical optimizer only chose the
multipliers. The stored proof replays the upper bounds with
rational and directed arithmetic and checks that every
terminal box is closed. The lower cap uses 107 nodes and
78 additional Gaussian supports. The upper shoulder uses
135 nodes and 80 additional supports. The vertical strip uses
165 nodes and 99 additional supports.

## Attained new regions

Three exact balanced finite width laws are in the input.
Their physical heads are approximately
\((.17201,.16601,.02001,.07809375)\),
\((.17201,.16613169,.06306889,.23101)\), and
\((.17201,.16601,.01799,.11501)\). All lie beyond
the [earlier west and top extensions](THREE_CELL_D900_CENTRAL_TRANSPORT_0920.md)
and outside the full-central specified-phase boxes. The
lower-cap law violates the earlier
[Low affine classifier](THREE_CELL_D900_RANK_LOW_CLASSIFIER_0920.md)
by more than .0772 and lies outside its displaced phase box.
The vertical-strip law lies outside both other rows of the table.
For each finite law, subdivision in the survival coordinate
gives ordinary width profiles with exact ordinary balance
and arbitrarily close heads. All asserted inequalities are
strict, so their scope is attained by ordinary profiles.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_shared_caps_0920.py --full-bank --full-gram

The [exact replay](check_three_cell_d900_central_shared_caps_0920.py)
uses the [branches, support bounds and width laws](three_cell_d900_central_shared_caps_0920.json.xz).
The source replays the new supports by default. The two
options also regenerate the shared support bank and the
three residual Gram bounds from their original price inputs.


## Attained limitation of the oriented template hull

The three west, top and upper-cap templates supply eighteen oriented
prices when all label permutations are used. Allow arbitrary convex
weights \(w_i\) on this family. The full common-residual discount gives
the upper price
\[
  \sum_i w_i U_i(b)-\frac12\sum_{i,j}w_iw_j
     \langle G_i-G_j,R(G_i-G_j)\rangle .
\]
An [exact balanced width law](three_cell_d900_central_template_hull_0920.json)
in the central middle has physical head approximately
\((.17200001,.16600013,.17413032,.11222376)\). At this attained head
the entire convex family of displayed prices exceeds \(.01938\).
Thus improving the head support or subdividing its domain cannot make
this frozen family exclude the law.

For fixed head \(b\), the negative squared-distance matrix is positive
on weight differences with sum zero. The price is consequently convex
in the weights. The replay evaluates its tangent at the rational weights
\(.4579,.1863,.3558\) on the west identity, west transposition of the first
two labels, and top identity prices. The minimum of the tangent on the
simplex is obtained by taking the smallest of its eighteen gradient
entries. The radial part of every required matrix entry is exact
in the checked radial form. The angular part uses the finite polar sum
and bounds the remaining positive variance by the omitted row mass
times the squared template widths. Only the distances to the three
positive-weight templates are required.

The same law has radial residual exceeding \(.0214\) relative to each
of these three templates. A direct polar sum bounds the aligned gain
of its ordinary interlacing limit below \(-.07\). The truncation
uses circular Parseval and Jensen with the positive polar kernels.
In particular the positive price here measures a loss from the
frozen comparison. The strict inequalities persist under sufficiently
fine radial interlacing with exact balance.

## Panel-averaged residuals and the interlacing variance

A second exact balanced law has physical head approximately
\((.17869601,.16600013,.14814087,.12183282)\) inside the central
middle. Let \(\overline F\) be its panelwise averages of the radial
field and the angular sine fields. Every oriented stored price
\(U_i(b)\) exceeds \(.00884\) after subtracting
\(\langle\overline F-G_i,R(\overline F-G_i)\rangle\).
In this comparison on averaged fields, blending the prices cannot
improve the bound. The exact identity is
\[
  \sum_i w_i U_i(b)
    -\frac12\sum_{i,j}w_iw_j\|G_i-G_j\|_R^2
    -\left\|\overline F-\sum_i w_iG_i\right\|_R^2
  =\sum_i w_i\big(U_i(b)-\|\overline F-G_i\|_R^2\big).
\]
The radial residual uses the checked finite radial form with the
original tail allowance. All angular fields without a stored template
have template zero. The checker uses the first 32 angular modes and
rigorous upper bounds for the remaining angular and polar residuals.
The variance subtraction for the first two modes is only on their
finite rows. The other variance terms are bounded above by the row
since the corresponding kernel form is positive semidefinite.

This second calculation has a different scope from the attained
template-hull obstruction. Ordinary interlacing preserves the head
and the compact kernel terms in the limit. The multiplication terms
instead average the squared fields. On each panel, the additional
debit is the integrated multiplication coefficient times the local
variance of the same width law. The replay bounds the extra radial
debit between \(.091900\) and \(.091901\) and the extra angular debit
between \(.08273\) and \(.08275\). These debits are independent of
the template and do not vanish under radial interlacing. The positive
price on the panel-averaged fields therefore does not establish an
ordinary-width obstruction after restoring the full residual.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_template_hull_0920.py

[Directed template-hull replay](check_three_cell_d900_central_template_hull_0920.py)
