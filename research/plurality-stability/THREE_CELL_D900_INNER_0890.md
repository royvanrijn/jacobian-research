# Directed inner D900 comparison at \(89/100\)

The fixed physical D900 Laguerre moment is the same at every rate.
For every nonconstant balanced radial width profile with moment norm
at most \(259/10000\), the aligned-arc stability is strictly below
the simplex stability throughout \([111/125,89/100]\).
At the right endpoint itself the verified norm radius is \(519/20000\).
The exterior comparison covers the remaining moment region and
completes unrestricted optimality on the slab.
[Exterior comparison and global conclusion](THREE_CELL_D900_EXTERIOR_0890.md)
[Earlier D900 inner certificate](THREE_CELL_D900_INNER_0888.md)

## Correlated directed coefficients

The finite angular diagonal loss of degree \(n\), after subtracting the
constant angular mode, is
\[
  \sum_i [J_n(1/3)-J_n(p_i)+J_n'(1/3)(p_i-1/3)].
\]
It is nonnegative by (DV7), since the width displacements sum to zero.
Use a single lower enclosure for its positive radial coefficient
before multiplying the Fourier coefficients of that degree.
The same directed interval is used without this replacement in the
signed angular phase and residual variance terms.
This prevents independent Fourier coefficient enclosures from losing
the cancellation internal to each degree. The existing relative
small-width analytic bound and the curvature estimate for the true
cost on the width grid still apply.
[Degree-wise angular diagonal loss (DV7)](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#every-angular-diagonal-degree-favors-equal-widths)

Five leading linear-price coefficients are also shared when bounding
the width-response norm in the small ball. Write
\(c_j=\bar c_j+\varepsilon_j\) with \(|\varepsilon_j|\le d_j\).
For a width triple, if \(F_j(p_i)\) is a price feature,
\[
 |L_i-L_k|\le
  |\bar L_i-\bar L_k|+
  \sum_j d_j\,|F_j(p_i)-F_j(p_k)|.
\]
The remaining coefficients are enclosed as before in \(\bar L\).
The directed width norm follows by the exact three-pair identity
\(\|\operatorname{Proj}_{\mathbf1^\perp}L\|^2
  =\frac13\sum_{i<k}(L_i-L_k)^2\).
A coefficient's uncertainty is common to the two entries of each
contrast. All width mesh errors and integrals are still charged.

## Rate panels and endpoint joins

Two scalar Gram bounds and rational phase tests cover the ball
\(\|\beta\|\le .006\) on 16 exact rate panels across \([.888,.890]\).
The single weak panel under the first grid was recomputed at width
540 with radial density 980. For \(\beta=0\), strictness follows directly
from the strict radial coefficient as soon as the widths are
nonconstant.

The right endpoint uses seven adaptive radial schedules, each
independently checked with its directed finite-mode tail. Its strict
relative reserves, in units of \(\|\beta\|^2\), are

| Norm interval | Right relative reserve |
| --- | ---: |
| \([.006,.012]\) | .0378 |
| \([.0119,.018]\) | .0206 |
| \([.0179,.0205]\) | .0143 |
| \([.02045,.0225]\) | .0084 |
| \([.02245,.02425]\) | .0063 |
| \([.0242,.0251]\) | .00458 |
| \([.02505,.02595]\) | .008 |

The last interval uses one common direction \(e=\beta/\|\beta\|\)
in all radial panels. Label permutations place it in the unit arc
from \(e_1=(2,-1,-1)/\sqrt6\) to \(e_1/2+\sqrt3\,e_2/2\),
where \(e_2=(0,1,-1)/\sqrt2\).
Divide this arc into six closed subarcs. For subarc endpoints
\(e_a,e_b\) at separation \(\delta\), the local linear response is at
most
\[
  \frac{\max(0,e_a\cdot L^\downarrow,e_b\cdot L^\downarrow)}
       {\cos(\delta/2)} .
\]
Indeed \(e\) is a normalized convex combination of the endpoints,
whose norm before normalization is at least \(\cos(\delta/2)\).
The rearrangement inequality orders the local response \(L\) in
the same order as the fixed moment direction. Sorting lower and
upper enclosures separately encloses each ordered coordinate.
Each angular subarc then retains its own weighted integral over all
radial panels. The radial Gram matrix, small-width branch, and tail
are shared, and the same centered width triangle is used throughout.
The largest of the six directed upper bounds is below \(-.00801828\).

If the same profile were adverse somewhere on the band, the uniform
\(D_{.888}\) radial bound with \(c=1797077/2000000\) and \(\tau=.64\)
would imply the weighted width budget of the earlier logarithmic
chord. Apply its three-Hermite-degree version, with the new \(c\)
and rate endpoints, to each norm interval. The available left
endpoint reserves are the exact old live D900 prices. At a cut
of norm \(a\), a relative reserve on the whole cell gives the
absolute reserve times \(a^2\). The minimum scaled surplus for
the displayed joined radius exceeds \(4.94\cdot10^{-7}\).
[Joint three-degree logarithmic chord](THREE_CELL_D900_INNER_0888.md#a-joint-three-degree-curvature-estimate-for-exterior-joins)

The verifier rebuilds all small-ball and adaptive Gram bounds, the
angular tests and their tails, and the complete connected norm and
rate coverage of the stated region.
[Exact checker](check_three_cell_d900_inner_0890.py)
· [Selected rational data](three_cell_d900_inner_0890.json)
