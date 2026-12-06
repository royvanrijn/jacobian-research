# Joint angular projection envelopes at \(\rho=.920\)

The existing two-harmonic comparison, for a fixed admissible price, bounds the
difference from the simplex by \(I+F(h)\). Here \(I\) is the corresponding
intercept and \(h\) is the exact sixteen-coordinate head of a balanced width
law. In the rational \(LDL^{\mathsf T}\) axes \(A\), the outside term has the form
\[
 F(h)=\ell\cdot h+\sum_jd_j(A_j\cdot h)^2,\qquad d_j>0.
\]
Let \(K\) comprise the balanced width heads in a particular closed leaf and
subject to its inherited radial constraints. The argument also allows laws
taking values in probability measures on the triangle of three label widths,
with the features and the mass constraints integrated against the same law.

Put \(m_j=(l_j+u_j)/2,\ r_j=(u_j-l_j)/2,\ x_j=(A_j\cdot h-m_j)/r_j\),
and \(w_j=d_jr_j^2\). The coordinate secant differs from the quadratic by
\(w_j(1-x_j^2)\). Write \(S(h)=\ell\cdot h+
\sum_jd_j[(l_j+u_j)A_j\cdot h-l_ju_j]\) for the combined coordinate
secant.

Choose disjoint pairs of angular indices. For \(J=(i,j)\), obtain a rational
outer polygon \(P_J\) for the projection of \(K\) onto \((x_i,x_j)\).
For example, intersect the square with the four halfspaces
\(\sigma_i x_i+\sigma_j x_j\le b_{J,\sigma}\), using the existing
priced support bound throughout the same leaf to enclose the upper bounds
\(b_{J,\sigma}\). These guards use the joint three-label angular width vector
and preserve ordinary balance. Because the guards are derived on the
continuum, the finite width mesh used to propose the multipliers does not
restrict the attained head set.

For any rational slopes \(a_{J,1},a_{J,2}\), define
\[
 c_J=\max_{v\in\operatorname{Vert}P_J}
 (w_i v_1^2+w_jv_2^2-a_{J,1}v_1-a_{J,2}v_2).
\]
The expression being maximized is convex, hence the vertex maximum bounds
it on the entire polygon. This proves the joint affine majorant
\[
 F(h)\le S(h)+\sum_{J=(i,j)}
 [a_{J,1}x_i+a_{J,2}x_j+c_J-w_i-w_j]\qquad(h\in K).
\]
Make **one** constrained support call for the combined affine functional.
The optimal supporting width profile for one angular pair need not maximize
the adjusted price or achieve the extremes of any other pair. Disjointness
ensures each quadratic is accounted for once. Any inherited affine guard
may be used in the constrained support calculation. A candidate conditional
linear bound may also be used in a proof by contradiction if it follows
from the desired lower threshold and a valid earlier affine majorant.

The proof uses no attainment or precision assumption for the numerical
optimization proposing the slopes. Each of the four query directions,
clipped vertices, affine coefficients and final support direction is
reconstructed from rational data. The slopes can be optimized in a small
linear program using exact vertex epigraph constraints and proposed
feasible-head cuts. Their numerical optimization is optional. This
construction also applies to three- or higher-dimensional finite
projections, where vertex enumeration replaces polygon clipping.

## Conditioning on the possibly adverse part of a leaf

To prove \(F(h)<g\), impose \(S(h)\ge g\) during all projection and final
support calculations. This is safe because \(F\le S\). At the end,
a combined bound below \(g\) excludes a point satisfying this added guard.
The complementary part of the leaf is already strictly below \(g\).
The added guard is affine and uses the exact rational \(S\) corresponding to
the same quadratic being certified. In the numerical scout this shrinks
many pair polygons before choosing the two best disjoint pairs. Only the
chosen eight cap queries and one final query need directed replay.

In the sharper-rank run, replace the coefficient \(1\) on each normalized
rank moment by \(\lambda=.804\) or \(.799\) according to its harmonic degree.
Subtracting the established term \((1-\lambda)(X-X^\psi)^2\) changes the
linear coefficient by \(2(1-\lambda)X^\psi\) and the intercept by
\(-(1-\lambda)(X^\psi)^2\). The checked exact angular rank comparison
supplies these two factors. The program encloses the price-specific
centers \(X^\psi\) and uses rational centers \(c\) with
\(|X^\psi-c|<10^{-10}\). Enlarge the intercept by
\[
 (1-\lambda)10^{-10}
 \left(2\max_{X\in[l,u]}|X-c|+10^{-10}\right)
\]
for each affected coordinate. This proves an upper quadratic with rational
coefficients throughout the closed leaf before forming its secant or
conditioning on its possibly adverse part. Source guards, price, angular
normalization and residual must all match the rank comparison.

## Transport across leaves

A matched query with multiplier vector \(\alpha\ge0\), unchanged objective
vector \(v\), and constraint caps \(b\) has enclosure of the form
\(U_0+\alpha\cdot b\). Here \(U_0\) is the same Gaussian
quadrature at \(v-\sum\alpha_i A_i\). Changing only the cap vector from
\(b\) to \(b'\) therefore changes the valid upper by the exact rational
quantity \(\alpha\cdot(b'-b)\). One can transport the source polygon
halfspaces to a neighboring leaf without recalculating a Gaussian
integral, using the source normal in physical moment coordinates. Keep the
same final support direction and re-majorize the quadratic minus that
fixed affine functional on the target polygons and the unmatched scalar
intervals. A two-source scan over the initial 442 leaves recovered just the
source leaves at the \(-.0694943\) outside threshold. This identifies a
limitation of the transported multiplier bank. The locally proposed
multipliers with the added high-face constraint are materially stronger.


## Directed replay

| Closed leaf | Pairs | Outside upper on the tested domain |
| --- | ---: | ---: |
| 418 | 6 | \(-.07110406965\) |
| 562 | 6 | \(-.06963930063\) |
| 438 | 3 | \(-.07159962191\) |
| 513 | 2 | \(-.06966127921\) |
| 514 | 2 | \(-.07012183249\) |
| 627 | 2 | \(-.06977522606\) |
| 456 | 2 | \(-.07137956110\) |
| 466 | 2 | \(-.07102400099\) |

Leaves 418 and 562 use the original rank coefficients and no added high-face
guard. Leaf 438 uses the original coefficients with an added high-face
guard. Leaves 513, 514, 627, 456, and 466 use the sharper rank cap and the same
added high-face guard. In each conditioned row the upper is for the part
where the rational secant is at least \(-.0694943\). Those rows certify the
strict outside gate \(-.0694943\) on the **whole** leaf. The matching
verified price intercept is \(0.068494229485\). Its exact center and
linear coefficients coincide with those used in this replay. Thus each
conditioned row proves a strict absolute reserve \(0.001000070515\) at
\(.920\), on its complete inherited leaf. Open branches of the original
domain still require a cover.

The Gaussian continuum supports use width order 72 and radial order 128
with polar order 186. The proposal mesh is 16. The exact support directions
and enclosures are independent of these proposal calculations.


    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_joint_pair_envelopes_0920.py --full

The [projection packet](three_cell_d900_joint_pair_envelopes_0920.json.xz)
stores the exact support multipliers for the eight leaves. This
replay shares the head tree and matching price of the
[negative-ray comparison](THREE_CELL_D900_RANK_RAY_0920.md).
The [piecewise chord](THREE_CELL_SCALED_HERMITE_CHORD.md#piecewise-curvature-on-892920)
joins all eight leaves back to \(.892\) with the same profile.
