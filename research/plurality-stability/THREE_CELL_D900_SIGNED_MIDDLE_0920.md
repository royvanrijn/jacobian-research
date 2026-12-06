
# Full signed angular comparison on the .920 middle cap

Use the inherited positive-low D900 ray, the physical first rectangle
\([.208,.229]\times[.114,.125]\), and the axial coordinate
\(s=n\cdot(h-h_1)\) of the
[far cap](THREE_CELL_D900_FAR_SOUTHERN_CAP_0920.md).
Every balanced width profile in this rectangle with \(s\ge .086\)
is strictly suboptimal throughout \([.892,.920]\).
All observer projections and transverse coordinates are included.
The new comparison covers \(.086\le s\le.096\).
The far-cap comparison supplies the interval \(s\ge.096\).

## The full negative angular term in one affine price

Use the original first signed price from the complete high-ray bank.
Write \(F=(z,A_1,A_2)\) for its centered width and sine fields and
\(G\) for its radial and two angular templates. The price gives an
affine term, a positive radial quadratic and two positive angular
squares in each label, followed by the residual debit
\(-\|F-G\|_R^2\). These are the sharper residual and rank coefficients
of the [positive residual comparison](THREE_CELL_D900_POSITIVE_RADIAL_RESIDUAL_0920.md).

For the first two angular harmonics let \(Z,X,Y\) be the normalized
mean, original rank observation and centered Gamma observation,
respectively. On the finite row the angular residual is
\(\sigma D-K+\alpha Z^*Z+\lambda X^*X\) with \(\sigma=1-\alpha\).
The full residual adds the positive row-minus-kernel form of the
omitted polar terms. With the rational \(Y\) direction for each
harmonic taken from the proof input, the
[exact complementary comparison](THREE_CELL_SIGNED_ANGULAR_GAMMA_SPLIT.md#exact-completion-on-the-negative-complement)
verifies that the full forms
\[
    N_m=R_m+\kappa_m Y_m^*Y_m-\lambda_m X_m^*X_m,\qquad
    (\kappa_1,\kappa_2)=(.161,.165)
\]
are positive. Positivity on the finite row follows from the
verified upper coefficient in the centered Gamma projection.
The omitted positive row-minus-kernel form then gives positivity
on the full row. Set \(N_0=R_0\) for the radial component.

Take the rational step \(V\) in the proof input and put \(U=G-V\).
Expanding the residual and bounding
\(-\langle F,NF\rangle\le\langle U,NU\rangle-2\langle U,NF\rangle\)
gives the original affine price and positive radial quadratic,
the angular squares \(\alpha_m Z_m(F)^2+\kappa_m Y_m(F)^2\),
and the following replacement residual terms:
\[
\begin{aligned}
  &2\langle V,RF\rangle+\langle V,RV\rangle-2\langle V,RG\rangle\\
  &\quad +\sum_{m=1}^2\sum_i\big[
   2\lambda_m X_m(U_i)X_m(F_i)-2\kappa_m Y_m(U_i)Y_m(F_i)
   +\kappa_m Y_m(U_i)^2-\lambda_m X_m(U_i)^2\big].
\end{aligned}
\]
Thus one ordinary-balanced residual probe suffices. The exact
step norms and the finite Gamma projections of \(U\) are
directed independently. The final support evaluates all
moments on the same balanced three-label width profile.

## Complete angular roofs over enlarged support polytopes

For each label use four positive coordinates, the mean and
centered Gamma observation of each harmonic. The input supplies
affine changes of coordinates and 71 directions per label.
Replay each support at axial height .086, using nonnegative
multipliers on the stated geometry. These 213 directed bounds
enclose the three projected bodies in rational four-dimensional
polytopes.

The verifier checks the affine roofs by exact vertex walks.
The coordinate directions bound each polytope. At a visited
vertex exactly four independent constraints are active.
If their matrix is \(A\), the four feasible edge directions
are the columns of \(-A^{-1}\). The next vertex is obtained by
minimizing the positive distance to another face, using exact
rational arithmetic. The walk is complete. For any proposed
unvisited vertex one may choose a linear functional uniquely
maximized there, by summing independent active face normals.
At any visited vertex below that maximum, the direction to the
maximizing vertex is a nonnegative combination of the four
edge directions. One edge then strictly improves the functional.
The walk checks all four choices, so a finite improving path
reaches the maximizing vertex. This contradicts non-visitation.
Checking the convex quadratic minus its affine roof at the
vertices proves the bound throughout each polytope. The three
walks cover 352, 346 and 364 vertices.

## Terminal support and correlation join

The four positive radial quadratics are handled by affine square
secants and eight conditional coordinate supports. In the first
pass these use only the physical and axial constraints. Together
with the three angular roofs and the merged residual terms they
give an affine gain upper \(L_0+C_0\). Its directed supremum is
positive, but a profile with gain at least \(-.000300\) must
satisfy \(L_0+C_0\ge-.000300\). This is one new affine halfspace
on the same head and residual probe. All potentially adverse
profiles satisfy it.

The second pass uses that halfspace to narrow the four radial
intervals. It keeps the same angular roofs and the same residual
step. Its affine comparison adds one more necessary halfspace.
The third pass conditions on both affine halfspaces and gives a
directed gain upper below \(-.000590\) at .920.
The scope includes the complete physical region at axial height
.086 and larger, up to the older far-cap comparison.

The same-profile left reserve is \(.000607\) from the
[complete rectangular chord](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles).
With the verified right reserve \(.000300\), the
[scaled correlation chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
gives strict comparison throughout \([.892,.920]\).

An exact balanced width law in the input has first head
approximately \((.209,.115)\) and axial height in
\((.09283,.09284)\). It lies strictly below both observer gates
and inside the new cap. Refining each conditional width law in
survival coordinates gives ordinary widths with exact balance
and arbitrarily close moments, as in the
[attained corridor proof](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md#a-balanced-reference-in-the-added-region).

In the initial numerical test at axial height .083, transporting
all 213 supports and refitting separate label roofs gave a
positive terminal bound.
For the coarse matched-width test, the exact finite-kernel
pressure at the relaxation optimizer was approximately
\(-.004848\). The three angular roofs added about \(.003838\),
while the radial secants added \(.001232\).
The refined test still gave a positive bound through its
third pass. These measurements point to the angular roofs
as the largest remaining loss in this extension. Positive
aligned-arc gain at .920 remains unverified.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_signed_middle_0920.py --full-price

[Checker](check_three_cell_d900_signed_middle_0920.py)
· [Rational replay input](three_cell_d900_signed_middle_0920.json.xz)
· [Initial angular support proposals](three_cell_d900_middle_signed_roof_proposal_0920.json.xz)

## Complete adjacent caps with conditioned angular roofs

The inherited positive-low ray is also strictly suboptimal throughout
\([.892,.920]\) in both regions below. The upper axial portions use the
preceding comparison and the far cap.

| First physical rectangle | New axial slab | Condition on the angular coordinates | Directed gain upper at .920 |
| --- | --- | --- | --- |
| \([.208,.229]\times[.114,.125]\) | \([.083,.086]\) | \(Z_{2,2}\le-.09\) | \(-.001339\) |
| \([.208,.229]\times[.114,.125]\) | \([.083,.086]\) | \(Z_{2,2}\ge-.09\) | \(-.000416\) |
| \([.208,.229]\times[.106,.114]\) | \([.087,.096]\) | Every sine and Gamma coordinate | \(-.000142\) |

Here \(Z_{2,2}\) is the existing normalized second-harmonic mean
of the second label, the ninth head coordinate in the checker.
The two closed halfspaces cover the whole northern slab. These caps
give coverage for \(s\ge.083\) in the northern rectangle and
\(s\ge.087\) in the southern rectangle, with every transverse head
coordinate included.

Each new polytope uses the same directed Gaussian support bank. If a
price uses multiplier \(\mu_j\ge0\) on a head cap \(u_j\), changing only
that cap to \(u_j'\) changes the upper bound by
\(\mu_j(u_j'-u_j)\). The rules follow by evaluating the unchanged
residual linear functional over the balanced width triangle. In the
northern split, impose the additional angular plane on the exact
four-dimensional polytope of label two and on the same head in the
terminal support. This reduces the use of vertices with widely
separated second-harmonic means in that label's affine bound.

The southern comparison refits the three affine bounds together.
Constrain each proposed affine bound to dominate its quadratic at every
vertex of its projected polytope. Optimize their slopes alongside
the common support price of the full negative tangent and the radial
secants. The numerical fit proposes slopes only. The replay computes
each intercept by exact rational maximization of the quadratic minus
its linear part over all vertices and rounds upward. It then verifies
the terminal support with directed Gaussian arithmetic and uses its
affine gain bound to derive the next necessary constraint. The northern
children finish in two and three passes. In the south, the first three
passes compute affine gain bounds using the original enclosure. The
subsequent prices are fitted to those directed bounds. The southern
left reserve needs a right reserve of only .000103. Replace the first
three guard offsets by their affine-bound constants plus .000103.
Every profile with gain at least \(-.000103\) satisfies the earlier
conditions and hence these tighter guards. With the width and radial enclosure orders raised to 192, the
fifth pass finishes the proof.
The same-profile chord surplus exceeds \(1.0777\cdot10^{-5}\) in
the north and \(2.9734\cdot10^{-7}\) in the south, using the
respective left reserves \(.000607\) and \(.0010090\).

The exact input includes two balanced finite laws with first physical
heads \((.209,.115)\) and \((.209,.108)\) to the precision displayed.
Their axial coordinates are approximately .085344 and .091836. The
checker verifies that both lie strictly inside the added regions and
below both previous observer gates. Subdivision in survival coordinates
preserves the exact quotas and approximates the reported heads by
ordinary profiles. The initial .087 southern fit used nearly
infeasible sampled guards. A single terminal multiplier of magnitude
100 amplified a discrepancy of order .001 between the sampled and
directed guards. Refitting on the exact affine guards removed that
loss and enabled the composed replay.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_signed_middle_0920.py --extensions --full-price

[Exact input for the adjacent caps](three_cell_d900_signed_middle_extensions_0920.json.xz)

## Conditional angular supports at axial height .082

The northern positive-low rectangle now has strict comparison
throughout \([.892,.920]\) for every \(s\ge .082\). The added slab
\([.082,.083]\) uses the same split at \(Z_{2,2}=-.09\). For the
lower halfspace, the original angular support bank and a refit on the
directed affine bounds give a .920 gain upper below \(-.0003449\).
For the upper halfspace, conditional angular supports give a gain
upper below \(-.0003528\).

On the upper halfspace, first compute three affine upper bounds
\(c_j+\ell_j(F)\) using the existing angular polytopes. A profile
whose gain could exceed \(-.000300\) satisfies
\[
  -\ell_j(F)\le c_j+.000300
\]
for each of these bounds, in the order they are verified. Preserve
these three inequalities and restrict the axial upper bound from
.086 to .083. Use this same set of conditions in every new angular
support query and in the terminal comparison.

For each of the three label polytopes, add twelve directed support
planes. Their normals were chosen from the gradients of the
quadratic minus the previous affine upper near its adverse vertices.
A query subtracts nonnegative multiples of the shared geometry and
the three affine conditions from the angular functional. It then
bounds the remainder over the same balanced, pointwise width
triangle. Thus conditioning constrains the actual joint profile
before each angular support is evaluated. The vertex replay uses
the resulting caps simultaneously and recomputes all three affine
intercepts. The final radial secants, angular roofs and negative
tangent use these same conditions.

The [conditioned input](three_cell_d900_conditioned_north_0920.json.xz)
includes both sides of the split and their exact guard rows.
The directed replay recomputes the original angular support bank,
the prefix guards, the 36 additional supports, the vertices and
the two terminal bounds. The .892 reserve .000607 and the common
.920 reserve .000300 give the same interpolation surplus
\(1.0777\cdot 10^{-5}\) as the preceding northern caps.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_signed_middle_0920.py --conditioned-north --full-price

## Retaining the joint width cost at axial height .072

The northern positive-low rectangle has strict comparison throughout
\([.892,.920]\) for every \(s\ge .072\). The new comparison covers the
entire slab \(.072\le s\le.082\), with both angular halfspaces and all
observer projections. It uses the same width law for the local cost, the
positive moment squares and the retained negative forms.

Write \(z=p-(1/3,1/3,1/3)\) and
\(a_m=\sin(m\pi p)-\sin(m\pi/3)\mathbf 1\). Retain the pointwise cost
\[
 C(t,p)=c\,d_*(t)|z|^2
 +\sum_{m\ge1}D_m(t)
       \left(\sum_i\sin^2(m\pi p_i)-3\sin^2(m\pi/3)\right)
 -\sum_{m=1}^2\alpha_mD_{m,186}(t)|a_m|^2.
\]
Here \(d_*\) is the verified radial row from the
[positive radial residual comparison](THREE_CELL_D900_POSITIVE_RADIAL_RESIDUAL_0920.md),
and \(D_m\) is the full angular row. The radial compression charges
\(c\,d_*|z|^2\) and supplies the same positive radial quadratic and
negative \(R_0\) form. For each of the first two angular harmonics,
\(N_m=A_m-\alpha_mD_{m,186}+\alpha_mZ_m^*Z_m+\kappa_mY_m^*Y_m\),
where \(A_m=D_m-K_m\) in form notation. Expanding this identity leaves
the displayed negative diagonal term and the positive squares
\(\alpha_m|Z_m|^2+\kappa_m|Y_m|^2\). The centered simplex sine fields
are zero. The remaining Dirichlet forms are positive.

For harmonics \(3,\ldots,8\), let \(A_{m,198}\) be the finite positive
Dirichlet form and \(\psi_m\) the rational probe in the input. For any
\(\beta\), the joint higher-harmonic debit is at least
\[
 2\beta\sum_{m=3}^8\langle \psi_m,A_{m,198}a_m\rangle
 -\beta^2\sum_{m=3}^8\langle\psi_m,A_{m,198}\psi_m\rangle.
\]
This follows by expanding the nonnegative sum of the forms on
\(a_m-\beta\psi_m\). The discarded polar terms are positive Dirichlet
forms, so the finite linear debit needs no tail charge.

The first pass bounds the positive squares with exact radial secants
and angular roofs from the directed polytopes. The same negative-form
tangent as above gives the upper \(C_0+\int C+\ell_0(F)\).
A profile with gain at least \(-.000300\) satisfies the necessary
condition
\[
 -\int C-\ell_0(F)\le C_0+.000300.
\]
The second pass prices this single condition inside each radial and
angular support query. A nonnegative multiplier \(\mu\) adds
\(\mu\int C+\mu\ell_0(F)\) to the same pointwise width search. The
terminal query also retains the original local cost. It recomputes
each roof intercept by an exact vertex walk on the directed caps.

A common absolute curvature bound \(B\) for the local shape in each
label width costs at most \(B/(3n^2)\) on the width mesh of order \(n\).
The three vertices of a mesh triangle have squared mutual distance
\(2/n^2\). Their barycentric coordinate variances sum to at most
\(2/(3n^2)\), and Taylor's remainder contributes the factor \(1/2\).
The unshifted sine square has second derivative at most
\(2(m\pi)^2\) in absolute value. The centered square has bound
\(4(m\pi)^2\) by expanding it as a sine square and a linear sine.
The radial secants are in \(\sqrt t\), in which the piecewise
radial row is affine. The verifier sums the angular second
derivative bounds over the retained rows and charges the positive
omitted angular diagonal and Gaussian exterior explicitly.

The directed terminal upper at .920 on the shared condition is below
\(-.00125\). Together with the first-pass comparison this gives a
strict .920 deficit of \(.000300\) on the whole slab. The verified
.892 reserve \(.000607\) and this right reserve give the same-profile
chord surplus \(1.0777\cdot10^{-5}\) throughout \([.892,.920]\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_direct_shape_north_0920.py

[Exact input for the width-cost comparison](three_cell_d900_direct_shape_north_0920.json.xz)

## Completing the lower axial strip \([.065,.072]\)

The same comparison also covers the entire northern positive-low slab
\(.065\le s\le.072\), with both angular halfspaces and all observer
projections. Both passes of the shape guard and all of the projected
moment bounds use the original radial step grid. The terminal negative
form uses a new common trial direction on a refinement of that grid.
The higher-harmonic trial field is lifted by copying its value into
every subinterval of its original support. Its continuum linear
functional and quadratic form are thereby preserved.

The final support evaluates the full pointwise width cost and all
linear observations on the same law. It uses width order 228 and radial
order 208, with the same signed curvature estimates and positive polar
tail control as the preceding slab. On the shared guard the directed
gain upper is below \(-.000620\) at .920. Together with the first-pass
comparison this gives a strict deficit of \(.000300\) for the full
slab. The same-profile chord with the left reserve \(.000607\) gives
strict comparison throughout \([.892,.920]\). Joining the two slabs
extends the northern rectangle comparison to every \(s\ge.065\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_direct_shape_north_0920.py --lower-strip

[Exact input for the lower axial strip](three_cell_d900_direct_shape_north_lower_0920.json.xz)

## Bounded check of the actual aligned objective at .950

The [polar objective evaluator](scan_three_cell_aligned_arc_objective.py)
was run at .950 on 319 annuli formed by joining forty equal-mass panels
with the two survival-coordinate grids of the directed .9613 and .995
obstructions. The five starts were those two profiles, the two label
directions of the leading radial Hessian mode, and a seeded random
width law. Each optimization was limited to 120 iterations. The
analytic omitted-tail bound was below \(2.9\cdot10^{-12}\); the
width optimization and the retained expansion were evaluated in
floating point.

Reevaluating the two known obstruction profiles at .950 gave gains
approximately \(-1.91\cdot10^{-6}\) and \(-5.68\cdot10^{-5}\).
Both improved under optimization while staying below zero in the
retained sum. The two eigenmode starts were already within the tail
bound of zero, and the random start finished below \(-4.4\cdot10^{-8}\).
The largest feasible value tested was the simplex value. The search
leaves .950 unverified and supplies no positive trial for the
aligned relaxation at that correlation.

[Refined .9613 profile](three_cell_equal_pair_aligned_refined_inputs.json)
· [Directed .995 profile](three_cell_signed_two_mode_no_go_995.json)
