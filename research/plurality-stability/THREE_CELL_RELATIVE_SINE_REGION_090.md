# Relative price comparison on a two-probe direction near correlation .90

This comparison excludes the stated region of balanced three-width
profiles throughout several correlation intervals containing \(9/10\).
The physical radial probes and the two normalized angular row means
are fixed at the anchor \(r_0=9/10\). Write \(b=(1/3,1/3,1/3)\),
\(z=p-b\),
\[
 \beta_j=\int\varphi_j z\,d\nu,\qquad
 s=(|\beta_1|^2+|\beta_2|^2)^{1/2},\qquad B_j=\beta_j/s .
\]
The two physical probe polynomials are in the usual degree-80
Laguerre basis at reference rate \(19/20\).
For both \(j=1,2\), the label coordinates \((B_{j1},-B_{j3})\)
are in boxes centered at
\((4843165/8388608,4843165/16777216)\).

Let \(\kappa_g\), \(g=1,2\), be the finite spectral reserve measures
(HV5), using the anchor \(9/10\), the blocks \(0\) through \(3\) and
\(4\) through \(11\), and their proved coefficients \(.64,.60\).
Put \(M_g=\int d\kappa_g\) and
\[
 q_g=\frac1{M_g}\int\frac{\sin(\pi p)-\sin(\pi/3)}s\,d\kappa_g .
\]
The angular coordinates \(q_g\) lie in boxes around the two exact
centers in the input. All angular quantities in this definition are
componentwise where a label index is suppressed.

| \(s\) | Halfwidth of each radial coordinate | Halfwidth of each angular coordinate | Lower bound on \(-X_{r_0}(p)/s^2\) | Correlation interval |
| --- | ---: | ---: | ---: | ---: |
| \([.2,.3]\) | \(1/25\) | \(1/2\) | \(1/4\) | \([.88,.91]\) |
| \([.15,.35]\) | \(1/25\) | \(1/2\) | \(1/10\) | \([.88,.9025]\) |
| \([.2,.3]\) | \(1/20\) | \(1\) | \(3/100\) | \([.88,.901]\) |

Each row covers every balanced width profile satisfying its joint
moment hypotheses. The comparison uses the entire pointwise label
simplex.

[Finite gamma spectral grouping](THREE_CELL_HIGH_ANGULAR_VARIANCE.md#stronger-variance-with-two-shared-means)
· [Absolute price regions and spectral transport](THREE_CELL_PHASE_MOMENT_REGIONS.md)

## A relative support price

Let \(J\) be the lower sharp diagonal row at \(9/10\).
The radial verifier proves
\[
 Q_{r_0}(z)\le c\int J|z|^2\,d\nu+
             \sum_{j,k}\Theta_{jk}\beta_j\cdot\beta_k
\]
with \(c=.8600005833\). To see the finite comparison, center the
radial Laguerre coordinates using ordinary balance. If \(G\) is
their reciprocal-weight Gram matrix, the minimum \(J\,d\nu\)
norm squared of a function with coordinate vector \(v\) is
\(v^{\mathsf T}G^{-1}v\). The moment expression at degree 80 is
\(v^{\mathsf T}(I-V\Theta V^{\mathsf T})v\), where \(V\) inserts
the two physical probes. The checker verifies the positive
definiteness of \(c_{\rm fin}G^{-1}-I+V\Theta V^{\mathsf T}\)
with \(c_{\rm fin}=.86\), and adds the weighted radial tail as
in (SD5).

Divide the aligned gain by \(s^2\) and set \(y=1/s\).
In angular mode \(m\), let
\(h_m=\sin(m\pi p)-\sin(m\pi b)\).
Retain only the stated finite angular variances, then
subtract the sum of the two reserved variances of \(h_1\) from
the first angular form. The remainder is positive semidefinite
by (HV5). For every fixed phase test, apply the quadratic
polarization lower bound to the corresponding \(yh_m\) in
the residual form. For a fixed offset center \(c_g\), expand
the retained reserve exactly as
\[
 -\operatorname{Var}_{\kappa_g}(yh_1)
 =-\int |yh_1-c_g|^2\,d\kappa_g+M_g|q_g-c_g|^2 .
\]
Adding a linear price for the exact offset adds
\(-\int\lambda_g\cdot yh_1\,d\kappa_g\) inside the support
integral, \(M_g\lambda_g\cdot c_g\) to its constant, and
\(M_g\lambda_g\cdot(q_g-c_g)\) to the moment correction.
Use the ordinary balance and radial moments in the same way.

The local expression that remains to maximize is
\(yL(t,p)+y^2D(t,p)\), with \(L\) collecting the linear
width and phase responses. The coefficient \(D\) retains
the pointwise angular diagonal and the negative square of
the reserved response. On \(t\le11/2\), the diagonal keeps
all harmonics in every polar degree through 84. Each omitted
whole degree gives a nonnegative loss. Above this switch
use the sharp row. For \(t>16\) discard the nonpositive
quadratic part and bound the linear tails by the stated
Laguerre-square and gamma integrals.

For each \(t\) the directed support bound permits every
\(y\) in the reciprocal amplitude interval. Sum-preserving
rounding to the triangular width lattice bounds both
coefficients of this quadratic using the same rounding
distribution. A directed width curvature correction applies
before maximizing over \(y\). Thus it is safe to maximize the
rounded quadratic at both endpoints and, for a concave
quadratic, at its vertex when the vertex is inside the
interval. The code rounds its coefficients upward before
this scalar maximization. Radial panels use upper secants in
\(\sqrt t\), with the second derivatives of the linear and
quadratic responses charged with \(y_{\max}\) and
\(y_{\max}^2\), respectively. These steps bound the support
integral uniformly even though the same \(y\) applies across
all radii in the original problem.

The integrated constant plus its radial correction is a
convex quadratic in the four normalized radial coordinates.
Each angular correction is a convex quadratic plus its
known linear term in the six normalized sine coordinates.
The verifier bounds these at the listed box widths. Its
point upper bounds are less than \(-.2776,-.1114,-.0323\)
in the table order.

## Interval join with frozen profiles

Write \(E_A(r)=X_r(p)+E_T(r)\), where \(E_T(r)\) is the
simplex stability minus \(1/3\). The three independently
aligned arc indicators are fixed as the rate changes.
The Hermite series for \(E_A\) has nonnegative coefficients
of sum \(2/3\). Hence it is log-convex as a function of
\(\log r\), as is \(E_T\). For each row, the relative
certificate gives an absolute deficit using the square of
its lower endpoint for \(s\). The tangent to \(\log E_T\)
at the proved lower anchor \(.88\) is above the interpolating
chord for \(\log E_A\) from \(.88\) to \(.90\). This follows
by the directed comparison at \(.90\) and equality of the
tangent with \(\log E_T\) at \(.88\). For rates above
\(.90\), interpolate instead to the total Hermite mass at
\(r=1\). The checker verifies a derivative lower bound
on this upper function and a positive endpoint margin as
in (HM2). The absolute deficits therefore join to the
entire intervals in the last column.

[Directed checker](check_three_cell_relative_sine_region_090.py)
· [Exact input](three_cell_relative_sine_region_090.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_relative_sine_region_090.py
