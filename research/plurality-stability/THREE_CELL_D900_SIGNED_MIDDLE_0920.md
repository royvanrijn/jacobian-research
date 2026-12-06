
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

The trial extension to axial height .083 remains numerical.
Transporting all 213 supports to that height and refitting
the three separate label roofs gave a positive terminal bound.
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
