# Joint correlation and amplitude cells for the polar comparison

Write \(F_r,C_r\) for the \(J=14,\ N=12\) features and cost of
(DV6), and let \(m_r=\int F_r\,d\nu\) and \(a=\|m_r\|\).
An adverse balanced profile would satisfy \(\int C_r\,d\nu\le a^2\).
The following closed rectangles contain no such profiles.

| Correlations \(r\) | Moment amplitude \(a\) |
| --- | --- |
| \([197/250,801/1000]\) | \([51/200,69/200]\) |
| \([31999/40000,32001/40000]\) | \([3/20,27/100]\) |
| \(\{41/50\}\) | \([27/100,33/100]\) |
| \([16399/20000,16401/20000]\) | \([7/25,8/25]\) |

In particular the exact independently aligned-arc gain is strictly
negative for the indicated profiles, by (DV6). Each exclusion uses
the directions jointly in a three-dimensional polytope and reuses
the same matrix factors at several test amplitudes.

[Diagonal–variance comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Centered matrix certificate](THREE_CELL_DV6_MATCHED_PSD.md)
· [Exact rate anchors and derivative budget](THREE_CELL_DV6_RATE_CHORD.md)

## Retaining the direction-dependent support bounds

For an adverse profile let \(\theta=m_r/a\), \(x=P^{\mathsf T}\theta\),
using the exact map \(P\) of (PN1).
The column norms are the norms of the two retained scalar rows,
with the standard row occurring twice. The three label contrasts
in (PN1) are orthonormal, so the larger norm is \(\|P\|<6/5\), checked from the
exact dyadic input. The angular net gives a bound \(n_j\cdot x\le u_j\)
for each retained unit direction. By label equivariance we may put
\(x\) in the azimuth wedge from \(\pi/6\) to \(\pi/2\) of (PN1).

Round each \(n_j\) to \(d_j/S\), \(d_j\in\mathbb Z^3\), \(S=2^{24}\).
Arb checks entrywise error less than \(1/S\). The error in the pairing
with \(x\) is then less than \((6/5)\sqrt3/S<3/S\).
The rational halfspaces
\[
 d_j\cdot x\le\lceil Su_j\rceil+3
\]
therefore contain the true projection. Intersect them with the cube
\(|x_i|\le6/5\) and the rational containing wedge
\(x_1\ge0,\ Sx_2\ge\lfloor S/\sqrt3\rfloor x_1\), where \(x_0\) is the
label-common coordinate. The squared norm is convex, so its maximum
on this bounded polytope is a vertex value. All vertices are found by
intersecting each triple of independent planes and checking every
halfspace. The determinants, comparisons and maximum squared norms
are exact integers or rationals. A vertex must have three independent
active constraints, since a line orthogonal to all active normals
would otherwise contain a segment of the polytope through it.
The resulting bound on \(\|x\|^2\) is denoted by \(q^2\).

Let \(A\) denote the test amplitude of a projected price,
let \(\lambda\ge0\), and let \(I\) be an upper bound on the integral
of the pointwise priced supremum at that amplitude, as in (PN1).
Equal widths give \(I\ge0\).
At an actual adverse amplitude \(a\), the same price gives
\(u_j=\lambda a/A+I A/a\). This is convex in \(a>0\), so its two
endpoint values bound the entire amplitude cell.
This derivation uses the true \(C_r\) in the adverse test.
Replacing the cost by its truncated version for the support
upper preserves the direction of the comparison.

[Projected prices and angular symmetry](THREE_CELL_DV6_PROJECTED_NET.md)

## Reusing an anchor matrix at lower test amplitudes

Put \(A_0=3/10\). For any rate anchor, write its verified matrix bound
at \(A_0\) as \(\Lambda_j Q\), where
\[
 Q=\tfrac7{10} I+\tfrac3{10}(251/250)^2PP^{\mathsf T}.
\]
The bound splits into a sum of the nodal matrices, two nonnegative
scalar charges for width and radial interpolation, and the exterior
charge. At a smaller positive test amplitude \(A\le A_0\), the clip
in (MP1) can only decrease, since \(c/(A\|w\|)\) increases and
\(f(x)=1-\min(1,(x-1)_+^2)\) is nonincreasing.
The nodal matrices are therefore still valid without a fit.
Each interpolation charge is a nonnegative linear combination of
\(1/A\) and \(1/A^2\), from the separate score and cost terms.
Both charges can be scaled by \((A_0/A)^2\).
The exterior bound is unchanged, since it was obtained by completing
the square at each radius. If \(E\) bounds the sum of the two
interpolation charges at \(A_0\), the new matrix upper bound is
\[
       \Lambda_j Q+ E\big[(A_0/A)^2-1\big]I .                      \tag{JC1}
\]
The lower bound from an actual adverse moment is
\(1-(a/A-1)^2\) by testing its direction in the matrix support.

## Correlation interpolation and the first rectangle

Use rate anchors \(0.788,\ 0.797,\ 0.800,\ 0.801\).
Their verified matrix levels are \(0.965,\ 0.99,\ 0.975,\ 0.99\),
respectively. The width and radial interpolation charges have
sum less than \(E=2/125\) at each anchor.
For a fixed balanced profile the directed derivative budget gives
\(\|m_r''\|<207.10\) and an upper bound \(57.72\) for the second
derivative of its integrated mixed cost \(\widehat C_r\) from
(MP1). The same upper cost bound holds with the degree-48
truncation used for projected prices.
Thus, if \(t\in[0,1]\) is the fractional location in a rate segment
of length \(h\), a scalar support with second derivative at least
\(-B\) is at most its endpoint chord plus
\(Bh^2t(1-t)/2\). This applies with fixed widths and fixed direction.
Taking the projected support supremum preserves the bound by the
chord of the separately verified endpoint suprema.
For a fixed physical projected price use
\(B=(6/5)(207.10)/A_0+\lambda(57.72)/A_0^2\).
For (JC1) use \(B=2(207.10)/A+(57.72)/A^2\).
Only a lower bound on the second derivative of the score is needed.

Divide each rate segment into four equal fractional cells and the
amplitude interval into nine cells of length \(1/100\).
For a rate cell the checker maximizes the scalar projected
parabolic chord exactly over that cell and then uses the two
amplitude endpoints to obtain the rational polytope.
For the matrix bound it takes the largest endpoint value of
\((1-t)\Lambda_j+t\Lambda_{j+1}\) and bounds
\(k=h^2t(1-t)/2\) at its maximum on the cell.
It chooses one positive rational test amplitude \(A\le A_0\)
per cell, using its amplitude midpoint to minimize the quadratic
upper estimate in \(1/A\).
The exact check then uses both amplitude endpoints for its
maximum charge \((a/A-1)^2\).
In each cell the sum of that charge, the bound in (JC1) and the
rate interpolation error is strictly less than \(999/1000\).
These 108 cells tile the entire first rectangle.

## Smaller amplitudes near \(0.80\)

The second rectangle uses new physical price rows at test amplitudes
\(0.17,\ 0.20,\ 0.22,\ 0.25\). Their verified projected support
ranges tile \([0.15,0.27]\), with internal boundaries
\(0.184,\ 0.21,\ 0.235\).
The exact radial and width checker encloses each priced supremum
throughout the full rate interval of the second rectangle.
It uses width denominator 288, 2400 radial panels and diagonal
degree 48. The upper enclosures are rounded outward to a dyadic
lattice before the exact direction-polytope computation.

Use the \(r=4/5\) matrix with \(E=11213/10^6\) in (JC1).
At each actual amplitude \(a\) take the test amplitude
\(A=a+11/1000\). The amplitude charge is then decreasing in \(a\).
The first-order rate budgets from (MP2) give a moment derivative
norm below \(13.22\) and both one-sided integrated cost derivative
bounds below \(4.4\).
The matrix support difference over the indicated rates therefore
costs at most \((2(13.22)/A+4.4/A^2)/40000\).
This charge and the interpolation inflation both decrease in \(A\).
With the exact polytope bound in each of the four amplitude cells,
the sum of the centered matrix bound and all three charges is
less than \(998/1000\).
These rectangles give only a restricted comparison. The other
amplitudes require further bounds.

## Separate label sectors at \(0.82\)

At \(r_1=41/50\) use the fitted matrix rows with 224 diagonal degrees
on \(t\le64\), and the same mixed exterior cost on \(t>64\).
The directed matrix bound has different coefficients in the two
label sectors. The common sector is bounded by \((94/125)I\).
The standard sector is bounded by \((94/125)I+(249/1000)pp^{\mathsf T}\),
where \(p\) is the standard row of \(P\).
The two standard copies have the same bound, so the resulting
directional upper at \(A_0\) is
\[
  \frac{94}{125}+\frac{249}{1000}(x_1^2+x_2^2).
\]
The 912 retained matrix rows give minimum LDL pivots above
\(0.0485279\) and \(0.0793143\) in the two sectors.
Maximize \(x_1^2+x_2^2\) by the same exact vertex calculation.
This convex quadratic keeps the different sector coefficients.
The existing projected price rows replay at \(r_1\) without refitting.
For \(a\in[0.27,0.33]\) the matrix support upper is below \(0.988326\),
and the lower support is at least \(0.99\).

On \(|r-r_1|\le1/20000\) the directed moment derivative norm is
below \(15.21\) and both one-sided integrated cost derivative
bounds are below \(4.85\), using 224 diagonal degrees.
The same budgets apply to the degree-48 truncated cost for the
projected support because the positive and negative derivative
caps are summed separately over the retained degrees.
For a projected price add
\(|r-r_1|[(6/5)(15.21)/A_0+\lambda(4.85)/A_0^2]\) to its
integral upper before amplitude rescaling.
The mixed matrix support shifts by at most
\(|r-r_1|[2(15.21)/A_0+(4.85)/A_0^2]\).
With \(a\in[0.28,0.32]\) the resulting lower-bound excess is
greater than \(7/100000\) on the full rate interval.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_joint_cells.py --workers 6
~~~

[Exact projected polytope](three_cell_dv6_projection_polytope.py)
· [Joint cell checker](check_three_cell_dv6_joint_cells.py)
· [Smaller amplitude prices](three_cell_dv6_low_amplitude_prices.json)
· [Exact \(0.82\) shape factors](three_cell_dv6_matched_psd_82_rows.json.xz)
