# Radial residual prices for the D875 comparison

The radial Gram comparison leaves a positive quadratic residual.
Keeping a linear price from this residual strengthens the joint width
comparison at \(\rho=.8825\). The three directed prices below cover
subsets of the ordered first-moment polygon. They do not constitute
a complete exterior cover.

## Retaining the radial Gram residual

Write \(z(t)=p(t)-(1,1,1)/3\) for the balanced width displacement.
Let \(C(t)=(c(t)-t_*)d_*(t)\), where \(d_*\) is the sharp radial
row, \(c(t)\) is a piecewise-constant shell coefficient and \(t_*\)
is the verified radial tail. Let \(\phi\) be the fixed D875 probe,
\(\beta=\int\phi z\,d\nu\), and \(\Psi_j=r^jL_j\) for the first 48
nonconstant Laguerre modes. The finite radial operator on a scalar
width component is
\[
 K=\sum_{j=1}^{48}\Psi_j\otimes\Psi_j-\tau\phi\otimes\phi,
 \qquad H=C-K .
\]
The usual directed annular Gram test is exactly the sufficient
condition \(H\succeq0\) on \(L^2(\nu)\) functions with ordinary
mean zero. It checks the centered Gram of the \(\Psi_j\)
with weight \(C^{-1}\), bounded above by the inverse of the
rank-one precision. The tail beyond degree 48 contributes at most
\(t_*\int d_*|z|^2\,d\nu\).
[Radial compression, balance, and angular prices](THREE_CELL_RADIAL_ANGULAR_PRICES.md)

Let \(g=(g_1,g_2,g_3)\) be a fixed step test with
\(\int g_i\,d\nu=0\) for each label. Applying positivity to
\(z_i-g_i\) gives the refined radial estimate
\[
 \begin{aligned}
 Q_r(p)
 &\le \int c(t)d_*(t)|z|^2\,d\nu+\tau|\beta|^2
       -2\langle Hg,z\rangle+\langle g,Hg\rangle .
 \end{aligned}
\]
The new terms enter the existing support upper. The price
subtracted from the local width response acquires \(2Hg\),
and the fixed intercept acquires \(\langle g,Hg\rangle\).
The label-width constraints, exact ordinary balance and all
previous angular residual tests remain in the same pointwise
triangle optimization.

The step test is zero on the last radial panel. Its exact
rational ordinary masses verify \(\int g_i\,d\nu=0\).
The checker evaluates the finite \(Kg\) polynomial using the
Laguerre primitive
\[
 \frac{d}{dt}\left[e^{-t}(L_{j-1}(t)-L_j(t))\right]=e^{-t}L_j(t)
 \qquad (j\ge1)
\]
and its zero limit at infinity. It computes
\(\langle g,Hg\rangle=\int C|g|^2\,d\nu-\langle g,Kg\rangle\)
directly. The positive integral is over common intersections
of the sharp-row, shell and test panels. In the origin row
the needed integral is the incomplete Gamma mass of
\(\sqrt t\,e^{-t}\,dt\). All endpoints and integrals are
enclosed in Arb.

The effective polynomial price is \(\eta_i\phi-2Kg_i\).
Approximating its Laguerre coefficients by dyadics adds a fixed
upper error
\[
 \sqrt{\frac23}
 \left(\sum_{i,j}
      |\text{exact coefficient}_{ij}
        -\text{stored coefficient}_{ij}|^2\right)^{1/2}.
\]
This follows from Laguerre orthonormality and
\(\sum_i\|z_i\|_2^2\le2/3\).
The checker encloses the discrepancy when it builds the
polynomial. The remaining \(2Cg_i\) price is affine in
\(\sqrt t\) on each common panel. The usual radial secant
error therefore needs only the new finite polynomial's
curvature, together with the original angular curvature.
[Directed radial secants](check_three_cell_radial_angular_price_secants.py)

## Joint fitting

The exact certificate may use arbitrary rational proposed prices.
For generating them, put \(v_j=(c_j-t_*)^{-1}\). At a fixed
\(\tau\) and fixed balance center \(m_0\), the sufficient
Gram constraint becomes the affine semidefinite inequality
\[
  P^{-1}\succeq
   \sum_j v_j\int_{D_j}
      \frac{(\Psi-m_0)(\Psi-m_0)^{\mathsf T}}{d_*}\,d\nu,
 \qquad P=I-\tau\varphi\varphi^{\mathsf T},
\]
where \(\varphi\) is the coefficient vector of \(\phi\) in
the \(\Psi\) basis. Any fixed center gives an upper bound
on the exactly centered Gram.

On each shell the combined radial price contains the convex
perspective \(d_*|z-g|^2/v_j\), together with
\(2\langle Kg,z\rangle-\langle g,Kg\rangle\) and the tail
row. Since \(K\succeq0\), using the affine tangent of
\(-\langle g,Kg\rangle\) at the preceding template gives a
convex upper subproblem in the shell reciprocals, radial
template, and angular prices. Its maximization over the width
triangle and over a finite vertex set preserves convexity.
The replay keeps the exact quadratic cost and exactly centered
Gram, regardless of how the trial prices were generated.

The entire dependence on the modal penalty also simplifies.
Writing \(\mathcal Q_{\rm head}\) for the radial operator
before subtracting \(\tau\phi\otimes\phi\) and
\(\beta_g=\int\phi g\,d\nu\), the refined upper is exactly
\[
  t_*\int d_*|z|^2\,d\nu+\int C|z-g|^2\,d\nu
    +2\langle\mathcal Q_{\rm head}g,z\rangle
    -\langle g,\mathcal Q_{\rm head}g\rangle
    +\tau|\beta-\beta_g|^2 .
\]
Thus a template with the moment of the target region pays
for deviation from that region's moment. At fixed \(g\),
one can adjust the Gram variable
\(\lambda=\tau/(1-\tau|\varphi|^2)\) using an affine tangent
upper for \(\tau=\lambda/(1+\lambda|\varphi|^2)\), since the
coefficient \(|\beta-\beta_g|^2\) is nonnegative.

## Directed regions at \(.8825\)

The coordinates below are the ordered label moment
\((x,y-x,-y)\), restricted to \(x\le2y\) and \(y\le2x\).
Each stored price gives a convex quadratic upper in the two
moment coordinates. It suffices to check the vertices of each
rectangle intersected with these two ordering halfplanes.

| \(x\) interval | \(y\) interval | Strict upper bound |
|---|---|---:|
| \([.202,.220]\) | \([.121,.145]\) | \(-.00117\) |
| \([.277,.305]\) | \([.137,.161]\) | \(-.00503\) |
| \([.047,.083]\) | \([.074,.102]\) | \(-.00053\) |

[Directed replay](check_three_cell_radial_residual_pilots.py)
· [Exact inputs](three_cell_radial_residual_pilots.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_residual_pilots.py --workers 3
