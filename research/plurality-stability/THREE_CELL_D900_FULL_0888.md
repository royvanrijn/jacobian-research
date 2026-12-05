# Complete D900 comparison through \(111/125\)

Every nonconstant balanced radial width profile has strictly smaller
aligned-arc objective than the regular three-sector simplex throughout
\([221/250,111/125]=[.884,.888]\). The same comparison holds for the
Gaussian stability of every balanced partition having such a width
profile, since the aligned-arc objective is an upper bound. For widths
identically \(1/3\), equality in the circular rearrangement step
forces consecutive arcs with a common labeled orientation. The
planar reduction and equality argument then give unrestricted
balanced three-cell simplex optimality and uniqueness through
\(111/125=.888\).
[Ordered-width reduction and equality](THREE_CELL_RADIAL_ANGULAR_PRICES.md)
· [Dimension reduction and balanced voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

The comparison uses the original, fixed physical D900 probe with
moment \(\beta=(x,y-x,-y)\) in descending label order. Its bounds
\(x\le769/2500\) and \(y\le2123/10000\) hold over the full admissible
profile class. The original common-root triangle proof has 659
priced leaves, 40 inner leaves and 704 unresolved leaves. The
continuous inner proof applies when \(|\beta|\le259/10000\). The
checker here replaces the 704 leaves by 672 priced leaves and 38
inner leaves, with no uncovered descendants. Refinement uses the
exact four-way midpoint subdivisions of the original tree and clips prices to
the part of a triangle outside the inner radius when needed.
[Original exterior checker and caps](THREE_CELL_D900_PARTIAL_0888_BRIDGE.md)
· [Continuous inner proof](THREE_CELL_D900_INNER_0888.md)

## Adjacent-label symmetrization

At \(.888\), let \(C+\tau|\beta|^2+\eta\cdot\beta\) be an
existing directed RP5 and radial-completion upper. At fixed shell
and \(\tau\), write \(H\) for the positive radial Gram residual and
\(g\) for the balanced step test. The local support integrand apart
from its fixed quadratic constant is affine in the price packet.
Averaging two packets with coefficients \(1-\lambda,\lambda\)
therefore bounds the integral of the new pointwise support by the
weighted average of the original upper bounds. The quadratic fixed
costs give the exact discount
\[
  \lambda(1-\lambda)
  \left[\sum_m\mathcal E_m(\psi_m-\widetilde\psi_m)
                   +\langle g-\widetilde g,H(g-\widetilde g)\rangle\right].
\]
The two terms are independent completions in angular and radial
energies. In particular use the original price packet and its
permutation under a transposition \(P\) of adjacent labels, keeping
the same physical radial schedule and \(\tau\). Both original
intercepts are \(C\), since the width-simplex support and underlying
labelwise scalar forms are permutation invariant. For a directed lower
bound \(D\) on the bracket, the new convex quadratic upper is
\[
 C-\lambda(1-\lambda)D+\tau|\beta|^2+
             \big[(1-\lambda)\eta+\lambda P\eta\big]\cdot\beta .
\]
This test requires no angular quadrature for the averaged packet.
For a pair of adjacent ordered prices its added linear charge on a
trace of equal label moments is zero. Close to that trace one pays
only \(\lambda|\eta_i-\eta_j|\,|\beta_i-\beta_j|\).

## Interpolation between two radial schedules

Use two certified packets at the same rate and \(\tau\), with
\(K=Q_{0,\mathrm{head}}-\tau\phi\otimes\phi\). Write their positive
multiplication rows as \(d_*/v_1,d_*/v_2\), using reciprocal costs
\(v_1,v_2>0\). Their verified tail constants are \(e_1,e_2\).
A new packet uses
\[
 g_\lambda=(1-\lambda)g_1+\lambda g_2,\qquad
 v_\lambda=(1-\lambda)v_1+\lambda v_2,\qquad
 e_\lambda=(1-\lambda)e_1+\lambda e_2.
\]
The radial Gram test must be replayed for the new row \(d_*/v_\lambda\).
Angular step tests may be blended separately for every polar degree
and harmonic. Use the zero test for an omitted pair of indices. The
full variance sum in (RS1) is nonnegative degree by degree. Thus a
zero test spends none of the variance budget in that slot. For prices
with different diagonal truncations, take the same weighted average of
their lower diagonal losses in the new support. Each finite diagonal
loss is bounded by the full loss by (DV7).

A fixed-width local response contains the radial perspective
\(d_*|z-g_j|^2/v_j\), linear interaction \(2\langle Kg_j,z\rangle\),
and constant \(-\langle Kg_j,g_j\rangle\). The perspective Jensen gap
is exactly
\[
 \lambda(1-\lambda)d_*
 \frac{|v_2(z-g_1)-v_1(z-g_2)|^2}{v_\lambda v_1v_2}.
\]
Minimize the squared norm over the common centered width triangle.
This amounts to squared Euclidean distance to a scaled triangle
and is exact by checking its plane projection and three segments.
Subtract this integrated lower bound from the convex combination of
old intercepts. Also subtract the angular variance discount, and add
\(\lambda(1-\lambda)\langle g_1-g_2,K(g_1-g_2)\rangle\)
from blending the negative finite-head constant. The remaining
linear prices are ordinary convex combinations. All three corrections
use the same balanced templates and width variable.


## Circle clipping and endpoint joins

An upper bound here is convex quadratic in the ordered moment.
For the part of a triangle outside a circle centered at zero in the
balanced label plane, it is enough to check its vertices outside the
circle and its edge intersections with the circle. An interior
point outside the circle lies on a line perpendicular to its label
moment vector, which stays outside and meets two triangle edges.
On each edge the outside part is a union of intervals. This proves
the finite test by convexity. The coordinates \((x,y)\) carry the
quadratic norm \(x^2+(y-x)^2+y^2\). The checked intersections use
outward rational rectangles from the discriminant of the edge
quadratic, and use the exact circular radius in the norm term.

The left endpoint always admits zero reserve. A profile adverse at
an interior rate must satisfy the AP4 D875-to-D900 norm ratio,
in the interval \((.787,1.16165)\). When the converted norm is
greater than \(.022\), the D875 proof at \(.884\) supplies reserve
\(1.8\cdot10^{-6}\). On the certified detached branch with converted
norm in \([.035,.08]\), the stronger reserve is \(8.4\cdot10^{-6}\).
The two independently verified D900 left annulus guards provide
relative reserves \(.02695|\beta|^2\) on \([.025,.0285]\) and
\(.00974|\beta|^2\) on \([.0283,.0312]\). Use only guards whose
entire norm interval is contained in the stated scope. The assumed
adverse comparison is needed for the D875 norm transfer and the
logarithmic curvature bound, and the same profile is evaluated at
both endpoint rates. Strict positivity of the resulting lower
deficit excludes that adverse profile.

The squared-rate deficit chord uses curvature cap \(1.11\). Its
sufficient right reserves with the three stated absolute left
reserves are respectively \(25\cdot10^{-6},16\cdot10^{-6}\) and
\(4.47\cdot10^{-6}\). The checker can alternatively use the
exponent-five and joint exponent-four logarithmic deficit chords.
Their required right reserves are computed in directed arithmetic
using the norm bound of the triangle and the certified left reserve.
Endpoint strictness at \(.888\) follows directly from the priced
and inner comparisons. Endpoint strictness at \(.884\) is already
established.
[Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
· [Left endpoint and stronger detached reserve](THREE_CELL_D875_RESERVE_0884.md)
· [Logarithmic chords and D900 left reserves](THREE_CELL_D900_INNER_0888.md)

## Directed replay

The input contains 21 exact dyadic price packets and their 42
chosen direct, swapped and mixed recipes. The verifier regenerates
the endpoint intercepts, recomputes all discounts and replays the
mixed radial Gram tests. It checks each of the 672 strict price
comparisons and chord guards and verifies that the attached tree
fully refines the 704 unresolved baseline nodes. The same
baseline and inner receipts and the detached D875 reserve are
separate verified dependencies. Each price or chord uses its own certified Hermite-tail bound.

[Directed checker](check_three_cell_d900_full_0888.py)
· [Exact inputs](three_cell_d900_full_0888.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_full_0888.py --workers 7
