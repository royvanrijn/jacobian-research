# A recentered ellipsoid in the .920 central head region

Let \(p(t)\) be an arbitrary balanced width profile. Write
\(\beta_a=(x_a,y_a-x_a,-y_a)\) for its two
[fixed physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
and use the two ordinary three-label sine means of the
[two-harmonic comparison](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md).
Let \(h\) be this ten-coordinate head, with the angular means divided
by their finite harmonic row masses. Use polar order 186.

The [exact input](three_cell_d900_central_recentered_price_0920.json.xz)
gives a rational center \(h_0\). Its physical part is approximately
\((.17870270,.16600000,.14822603,.12172353)\).
Let \(T\) and \(d_i>0\) be the verified diagonalizing map and
quadratic weights of the existing west head comparison.
Every balanced width profile satisfying
\[
  (x_1,y_1)\in[.172,.201]\times[.166,.196],
  \qquad
  \sum_{i=1}^{10}d_i\big((T(h-h_0))_i\big)^2 \le (.058)^2
\]
is strictly suboptimal for the aligned-arc comparison throughout
\([.892,.920]\). The condition uses only the ten head coordinates.
All remaining angular and radial degrees are allowed. The same
conclusion holds throughout the larger ellipsoid
\[
  (x_1,y_1)\in[.172,.201]\times[.166,.196],
  \qquad
  \sum_{i=1}^{10}d_i\big((Th)_i-(z_\star)_i\big)^2\le(.1409)^2
\]
with the center \(z_\star\) defined below. This ellipsoid contains
the entire radius \(.058\) ellipsoid.

## A fresh exact pointwise price

The price retains the positive radial form and first two angular
variance forms of the west proof. Its radial test is a new rational
balanced step displacement. The eighteen angular templates and all
linear mass and head prices are also fitted anew.
The directed intercept replay maximizes the score over the complete
width triangle on every radius. In particular it prices the local
squared width and sine fields before taking the envelope.
The score and tail enclosures are those of the existing signed
two-harmonic comparison. They do not use the reported optimum of
the finite fitting problem.

For the refined price, the intercept is at most \(.058722714134\)
and the complete price at \(h_0\) is below \(-.01327325\).
Write the upper price in diagonal coordinates as
\(C+\ell\cdot z+\sum_i d_i z_i^2\), using the certified upper
coefficients of the angular squares. A displacement \(w=z-Th_0\)
in the claimed ellipsoid pays a quadratic increment at most \((.058)^2\).
The first rectangle supplies the linear inequality
\[
 - (T^{-1}w)_2 \le (h_0)_2-.166 .
\]
Subtract its normal from the price gradient with the
nonnegative rational multiplier in the input. This reduces the
gradient's dual \(d\)-norm below \(.165652\).
The directed Cauchy–Schwarz bound on the residual gradient gives
gain upper below \(-.00030\) on the entire intersection of the
ellipsoid and the first rectangle. The input also retains the original
price and its independent radius \(.0108\) proof with the same exact
center, diagonalizing map and quadratic weights.

## The complete shifted ellipsoid

Write \(D=\operatorname{diag}(d_i)\), \(c=Th_0\),
\(V=C+\ell\cdot c+c^{\mathsf T}Dc\), and \(n=(T^{-1})_{2,:}\).
The nonnegative multiplier \(\lambda\) used above gives a price upper
of \(V+\lambda((h_0)_2-.166)+g\cdot w+w^{\mathsf T}Dw\) with
\(g=\ell+2Dc+\lambda n^{\mathsf T}\). Complete the square at
\[
 z_\star=c-\tfrac12D^{-1}g,\qquad
 V_\star=V+\lambda((h_0)_2-.166)-\tfrac14g^{\mathsf T}D^{-1}g.
\]
The bound at any head in the first rectangle is
\(V_\star+(Th-z_\star)^{\mathsf T}D(Th-z_\star)\).
The physical part of \(T^{-1}z_\star\) is approximately
\((.14386999,.16595047,.17936348,.07160375)\).
The directed upper for \(V_\star+(.1409)^2\) is below \(-.00028\).
The distance from \(c\) to \(z_\star\) is below \(.082826\) in
the \(D\)-norm, and the sum of this bound and .058 is below .1409.
The triangle inequality gives the claimed containment.

The [clipped .892 comparison](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
has deficit \(.0006994055\) throughout the first rectangle.
The \(.920\) deficit \(.00023\) gives the strict
[same-profile chord](THREE_CELL_SCALED_HERMITE_CHORD.md), with
surplus greater than \(4.84\cdot10^{-7}\). The head and the price
always refer to the same width profile.

## Attained heads

The second finite width law in the
[central price-hull record](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md#panel-averaged-residuals-and-the-interlacing-variance)
has squared distance from \(h_0\) below \(1.29\cdot10^{-8}\) in
the verified head quadratic. Its physical coordinates are
approximately \((.17869601,.16600013,.14814087,.12183282)\).
It lies inside the first rectangle and outside the previous
lower cap, upper shoulder, and vertical strip.

The equal mixture of that law and the
[upper-shoulder law](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md#attained-new-regions)
has physical head approximately
\((.17535301,.16606591,.10560488,.17642141)\).
Its distance from \(h_0\) is strictly between \(.0567\) and \(.0569\)
for the same quadratic norm. This mixture lies inside the larger
ellipsoid, outside the original radius \(.0108\), and outside the
same three physical branches. Both laws satisfy exact ordinary
balance. On a common radial refinement, mix their width atoms with
equal weights at each radius. The head is linear in this width law,
including the sine means evaluated on its separate atoms. Ordinary
interlacing in survival coordinates preserves balance exactly and
approximates those ten moments. All the membership inequalities remain
strict for sufficiently fine ordinary profiles.

Assigning three quarters of the weight to the upper-shoulder law
gives physical head approximately
\((.17368150,.16609880,.08433689,.20371570)\).
Its distance from \(h_0\) is greater than \(.085\), and its
distance from \(T^{-1}z_\star\) is less than \(.1368\).
The head lies in the shifted ellipsoid, inside the first rectangle
and outside the radius \(.058\) ellipsoid and the three physical
branches. Interlacing realizes this strict enlargement with
ordinary balanced profiles as above.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_recentered_price_0920.py

The [checker](check_three_cell_d900_central_recentered_price_0920.py)
replays the pointwise intercept, ellipsoid and membership checks.
The optional \(\texttt{--cached-price}\) uses the already enclosed
intercept and replays the remaining checks.

## Radial refinement during price fitting

A first whole-ball fit at radius .035 gave a sampled upper of
\(-.00150224\) and directed upper of \(.00156239\). With its rounded
price fixed, refining the width mesh from 10 to 40 on the original
77 radial panels increased the sampled intercept by .000715.
Subdividing each radial panel into four at the finer width mesh
increased it by .002233. The remaining distance to the directed
intercept was .000103. Coefficient rounding and the directed ellipsoid
calculation together contributed about \(10^{-8}\).

The refined fit uses four equal-survival subpanels per original panel
from the start and width mesh 20. It jointly fits the radial
displacement, the eighteen angular templates, and the balance and
head prices. The displacement and templates remain constant on the
original panels. The fit minimizes a smoothed pointwise maximum
plus the quadratic template cost and the ellipsoid support term.
The unsmoothed finite upper for this trial at radius .035 is
\(-.00658674\). The directed intercept exceeds the sampled intercept
by less than .000337, and the same exact price gives the radius
\(.058\) comparison above. The proof uses the complete directed
pointwise envelope on the width triangle.


## A second complete ellipsoid

The [second exact price](three_cell_d900_central_middle_west_0920.json.xz)
gives strict aligned-arc comparison for all balanced width profiles
throughout \([.892,.920]\) in the same first rectangle with
\[
  \sum_{i=1}^{10}d_i\big((Th)_i-(\widetilde z_\star)_i\big)^2
    \le (.068)^2.
\]
Use the same \(T\), \(D\) and angular normalization. For the new price
\(C+\ell\cdot z+\|z\|_D^2\), let \(Ah\le b\) be the four
first-rectangle conditions and let \(\lambda\) be the nonnegative
rational multipliers in the input. Adding
\(\lambda^{\mathsf T}(b-AT^{-1}z)\) and completing the square gives
\[
  \widetilde z_\star=-\tfrac12D^{-1}
             (\ell-T^{-\mathsf T}A^\mathsf T\lambda),\qquad
  \widetilde V_\star=C+\lambda^\mathsf T b-\|\widetilde z_\star\|_D^2.
\]
The physical part of \(T^{-1}\widetilde z_\star\) is approximately
\((.20099998,.16600000,.08971675,.14710373)\).
The directed intercept is at most \(.075824277854\), and
\(\widetilde V_\star+(.068)^2<-.00034549\).
The same .892 and .920 reserves \(.0006994055,.00023\) give the
preceding positive same-profile chord.

The input includes an exactly balanced finite width law. Its mixture
with the upper-shoulder law, with weight \(1/1024\) on the latter, has
physical head approximately
\((.20097169,.16600013,.08980493,.14717305)\).
Its distances from the old and new shifted centers exceed \(.1670492\)
and fall below \(.00016575\), respectively. The head lies strictly
outside the three earlier physical branches and the previous stretched
sine boxes and rank-one product box. Its equal mixture with the
original attained law lies inside both shifted ellipsoids, with
distances below \(.12266\) and \(.04853\). All these laws realize
ordinary balanced profiles by sufficiently fine interlacing.

The fitting scout used one common width law and the minimum of the
old prices on each attained head. The largest sampled old-price
upper was \(+.007785\) near the new attained head. The new price
was fitted using four radial subpanels per panel from the start on
width mesh 20. The directed proof uses the complete width triangle
and a continuous radial enclosure.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_middle_west_0920.py

The [checker](check_three_cell_d900_central_middle_west_0920.py)
replays the exact price, the ellipsoid bound, the correlation chord
and both attained-head tests. The \(\texttt{--cached-price}\) option
uses the stored intercept.


## Combining central prices with their common residual

Three additional complete ellipsoids in the same first rectangle
have verified radii \(.099,.064,.062\) in the \(D\) metric of \(z=Th\).
They apply throughout \([.892,.920]\) and leave all remaining degrees
free. The rational input gives the center of each price after
accounting for the four first-rectangle facets. The replay verifies the complete ellipsoids and their respective
exactly balanced attained witnesses. The witnesses have physical
heads within \(10^{-6}\) of
\[
 (.200972,.166000,.099568,.182663),\qquad
 (.200972,.166000,.139925,.216874),\qquad
 (.200972,.166000,.104677,.080147).
\]
Each lies outside both earlier fixed ellipsoids. The .920 gain upper is less than \(-.00023\) in each.

### A continuum of blended ellipsoids

Let \(F\) comprise the balanced radial displacement and the
centered sine fields through harmonic 18. The signed decomposition
used in each verified price has a common squared residual
\(\|F\|_{\mathcal R}^2\). Its radial form is the checked finite
Laguerre operator residual with diagonal
\((c-\mathrm{tail})d_*\) and the two-probe correction. Its angular
forms are the finite polar variances through order 198, with the
weighted row variances through order 186 subtracted at the same
coefficient for modes one and two. These forms are nonnegative on
the respective fields. If \(G_i\) is the stored test for price \(i\),
the completion and width pressure give
\[
       X_{.920}(p)+\|F-G_i\|_{\mathcal R}^2
       \le P_i(z)=m_i+\|z-c_i\|_D^2 .
\tag{CB1}
\]
Here \(P_i\) includes the nonnegative slack prices for the first
rectangle. Retaining the residual in (CB1) follows from the same
completion that gives the single-price estimates.

For any \(s\in[0,1]\), multiply (CB1) by \(1-s,s\) for two prices
\(i,j\) and expand the quadratic norm. Dropping the residual about
\((1-s)G_i+sG_j\) gives
\[
 X_{.920}(p)\le
 (1-s)P_i(z)+sP_j(z)-
                 s(1-s)\|G_i-G_j\|_{\mathcal R}^2 .
\tag{CB2}
\]
The subtraction uses the two templates on one width profile. It
requires no repeat of the pointwise support fit for intermediate
values of \(s\).

With \(L_{ij}\) a directed lower bound for the squared template
separation, (CB2) certifies the whole ellipsoid with center
\(c_s=(1-s)c_i+s c_j\) and squared radius
\[
 - .00023 -(1-s)m_i-s m_j
     -s(1-s)\bigl(\|c_i-c_j\|_D^2-L_{ij}\bigr)
\]
whenever this expression is positive. The first-rectangle
conditions still apply. In particular these families are complete
even where the two single-price ellipsoids leave a gap between
their boundaries. The checker evaluates the radial part of
\(L_{ij}\) through exact Laguerre primitives, and the angular part
through the finite Gamma laws of the same polar comparison.

For the first old price paired with the middle-west price or the
new radius-\(.099\) price, respectively, use \(L_{ij}=.00259575\)
or \(.00286809\). The radius at \(s=1/2\) is at least \(.077\)
or \(.097\), respectively. Two balanced attained laws witness
strict extensions beyond all five single-price regions. On these
laws every individual price is positive, while (CB2) at \(s=1/2\)
gives gain below \(-.00055\) and \(-.00058\), respectively.
The .892 reserve \(.0006994055\) for the common first rectangle
and the .920 reserve \(.00023\) give the same-profile chord for
every new ellipsoid.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_price_bridges_0920.py

[Directed prices and blended regions](check_three_cell_d900_central_price_bridges_0920.py)
· [Exact prices and attained width laws](three_cell_d900_central_price_bridges_0920.json.xz)

### A remaining sampled phase face

In a finite common-width-law test the new prices lower the worst
observed positive upper on the middle-centre branch from about
\(.00334\) to \(.00066\). At the latter sampled head the third
label has width zero or one in all selected width atoms. This
is a condition on the sampled price obstruction.

For such a nearly pure spectator, a direct comparison is available
if one can bound its scalar radial energy. If \(p_3\) is its width,
the nonradial part of its aligned indicator has squared norm
\(\int p_3(1-p_3)\,d\nu\). The largest nonconstant Hermite
eigenvalue bounds the angular energy by \(r\) times this norm.
Borell's inequality for the other two aligned indicators then gives
\[
 S_r^{\mathrm{arc}}(p)
 \le 2 S_r(H)+S_r^{\mathrm{rad}}(p_3)
                    +r\int p_3(1-p_3)\,d\nu .
\]
Here \(H\) is a Gaussian halfspace of mass \(1/3\).
At .920 the target \(S_r(T)-2S_r(H)\) is about \(.26264\).
A sampled degree-14 radial support search attained an upper-price
expression near \(.25685\) using a spectral tail allowance. This
did not bound the support over all directions. The subsequent
[radial concentration comparison](THREE_CELL_RADIAL_SPECTATOR_CONCENTRATION.md)
bounds every balanced radial spectator and excludes a whole
small-impurity region, including the sampled pure-spectator face,
through .975.

Re-running the sampled width lattice with each spectator impurity
at least \(.0035\) leaves positive price expressions in the
middle-centre and middle-east boxes, about \(.000613\) and
\(.000384\) respectively. Both samples attain the new constraint
at equality. For the middle-centre sample, two orderings of the
width atoms inside the same radial panels and the panel-averaged
width law give aligned gains near \(-.29\) at .920 and \(-.28\)
at .950. This numerical test identifies a large loss in the fitted
price bound on those particular completions. It does not bound
the supremum over the surviving moment fibers.

The [signed phase comparison](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md)
now excludes the complete part \(a_{1,3}\le-.53\) of both central
and east physical boxes, with no ordinary impurity condition.
This covers both samples. A numerical width-law search with
\(a_{1,3}\ge-.55\) and all three impurities at least \(.0035\)
found maximal sampled old-price expressions about \(-.000495\)
and \(-.000603\) in these two boxes. These samples do not certify every head.
A whole-region price using same-label two-mode roofs gave the
positive sampled upper \(.002864\). One subdivided trial looked
favorable on the fitting lattice, but its directed replay
enclosed the upper at \(+.00022635\). This distinguishes a
slack continuum enclosure from a positive aligned objective.

In a separate numerical search of the actual aligned objective
in the two physical boxes, 77 radial step panels were constrained
by ordinary balance, the width triangle, and the same two radial
probes. The best feasible gains found on the full boxes were
approximately \(-.02450,-.01977,-.01554\) at \(.920,.950,.970\).
The positive gamma kernel terms were integrated over the step
panels. The solver reached its iteration limit on these trials,
so the negative gains are values of feasible profiles and give
no upper bound over the boxes. The
[complete higher-sine tree](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md#the-complete-higher-sine-face)
subsequently closed both boxes by retaining their same-profile
support and price constraints on every head subbox.
