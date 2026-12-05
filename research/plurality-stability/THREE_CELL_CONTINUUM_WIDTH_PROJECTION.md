# Conditioned pair bounds for measurable radial widths

Let \(q=19/20\), let \(\varphi\) be the probe of the \(q\) point
witness in [AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md), and put
\[
 \beta_i=\int \varphi(t)\bigl(p_i(t)-1/3\bigr)\,d\nu(t).
\]
Here \(p_i(t)\) is a cell's angular width in its active plane,
\(t=|x|^2/2\), and \(d\nu=e^{-t}dt\). The following bounds hold with this fixed probe for every balanced
planar three-cell partition at least as stable as the simplex.
They apply in particular to global maximizers after planar
dimension reduction.

| Correlation band | Upper bound on each \(\beta_i\) | Lower bound on each \(\beta_i\) | Upper bound on \(\|\beta\|_2\) |
| --- | ---: | ---: | ---: |
| \([.9488,.95032]\) | \(.1414\) | \(-.12015\) | \(.187\) |

All inequalities are strict. The widths may be arbitrary measurable
functions. The exclusions use the individual label stability floor,
so they apply to global maximizers even where the simplex is not
yet known to be optimal. The comparison leaves open projection values within the displayed bounds.

## Positive radial interpolation

Use physical radius \(x=\sqrt{2t}\), write
\(d\eta(x)=w(x)dx=xe^{-x^2/2}dx\), and abbreviate a single width to
\(p(x)\). Write \(d=1-q^2\), \(a=q^2/d\), and let
\[
  M(x,y,\theta)=d^{-1}
   \exp\left(\frac{qxy\cos\theta-q^2(x^2+y^2)/2}{d}\right).
\]
This is the planar Mehler kernel against the product Gaussian
measure. For a fixed pair of radii, circular rearrangement bounds
the label's stability by the pairing of centered arcs with the same
widths. Let \(L_{xy}(s,t)\) denote this arc pairing. It is concave in
each width separately. In fact, writing \(M_{xy}(h)=M(x,y,h)\), the
first pure second derivative is
\[
 \frac{\partial^2}{\partial s^2} L_{xy}(s,t)=
 \frac{M_{xy}(\pi(s+t))-M_{xy}(\pi(s-t))}{2}\le0.
\]
Use \(\cos(\pi(s-t))-\cos(\pi(s+t))=2\sin(\pi s)\sin(\pi t)\ge0\).
The second pure derivative obeys the same bound, and their absolute
values are at most \(M_{xy}(0)/2\).
[Baernstein–Taylor spherical rearrangement](https://doi.org/10.1215/S0012-7094-76-04322-2).

Fix knots \(0=x_0<\cdots<x_n=B\). The nonnegative piecewise affine
interpolation functions \(\psi_i\) sum to one on \([0,B]\). Extend
\(\psi_n=1\) and the other \(\psi_i=0\) beyond \(B\).
Define
\[
 \omega_i=\int\psi_i\,d\eta,\qquad
 X_i=\frac{\int\psi_i p\,d\eta}{\omega_i},\qquad
 b_i=\omega_i\varphi(x_i^2/2).
\]
These definitions preserve ordinary balance exactly,
\(\sum_i\omega_i X_i=1/3\).
For \(Q\) denoting interpolation in physical radius, the projection
error is bounded by
\[
 \left|\int\varphi(x^2/2)(p-1/3)\,d\eta
          -\sum_i b_i(X_i-1/3)\right|
 \le\frac23\int|\varphi(x^2/2)-Q[\varphi(\cdot^2/2)](x)|\,d\eta(x).
 \tag{CW1}
\]
The right side is below \(.001395271\) for the supplied knots.
The checker integrates the usual interpolation error for the
probe polynomial in \(x/\sqrt2\) and uses Cauchy–Schwarz with exact
polynomial Gaussian moments beyond \(B\).

For the kernel, on \([0,B]^2\) use
\[
 M-Q_xQ_yM=(I-Q_x)M+Q_x(I-Q_y)M .
\]
The one-sided errors can be integrated against the arc indicators.
The first term needs only the membership of the first endpoint in
its assigned arc. Indeed, for fixed \(x\) and fixed source angle, at
an interpolated source radius \(z\) the conditional law of the
other endpoint is \(qz\) in the source direction plus isotropic
Gaussian noise of variance \(d\). Consequently
\[
 \int \bigl(\partial_z^2 M\bigr)_-\,d\gamma(y)
   =a\,\mathbb E(1-Z^2)_+=2a\phi(1),
 \qquad Z\sim N(0,1).
\]
This formula is independent of \(z\) and the source angle. The
positive Green kernel \(G_{lu}(x,z)\) for minus the second derivative
with zero endpoints on \([l,u]\) gives
\[
 (I-Q_x)M=-\int_l^u G_{lu}(x,z)\partial_z^2M\,dz,\qquad
 \int_l^u G_{lu}(x,z)\,dz=\frac{(x-l)(u-x)}2.
\]
Thus the cost at an original radius \(x\in[l,u]\) is at most
\(a\phi(1)(x-l)(u-x)p(x)\). Assign
\(a\phi(1)(u-l)^2/4\) to both endpoints of this interval and take
the maximum value of the incident intervals at each node, denoted
\(E_{1,i}\). The integrated first cost is at most
\(\sum_i\omega_i X_i E_{1,i}\).

For the second term, the first endpoint is at node \(x_i\) inside
the kernel, leaving its original angle and assigned width in the
integrand. The negative second radial derivative in the second
endpoint is at most \(aM\). Transfer the Peano integral to that
endpoint using
\[
 \frac{\int_l^u w(y)G_{lu}(y,z)\,dy}{w(z)}
 \le e^{(u^2-l^2)/2}
       \frac{(z-l)(u-z)(l+u+z)}{6z},\qquad l<z<u.
 \tag{CW2}
\]
In fact \(\int_l^u yG_{lu}(y,z)\,dy=(z-l)(u-z)(l+u+z)/6\), found
by solving \(-U''(z)=z\) with zero endpoints. The ratio of the two
exponential factors of \(w\) is at most \(e^{(u^2-l^2)/2}\).
At \(l=0\) the final factor simplifies to \((u^2-z^2)/6\).
Let \(E_{2,i}\) be the integral of the right side of (CW2) times
\(a\), summed over the consecutive intervals, against the
conditional radial law at \(x_i\). This law for \(t=y^2/2\) is a
\(\operatorname{Gamma}(j+1,d)\) mixture with
\(j\sim\operatorname{Poisson}(a x_i^2/2)\).
The checker upper-bounds the profile (CW2) on twelve subintervals
per knot interval and integrates the probabilities by a directed
positive mixture with geometric tail.

The second error is at most \(\sum_i\omega_i X_i E_{2,i}\).
Both estimates used the same first-endpoint membership, without
replacing the width by a bound of one. Pairs with at least one
radius greater than \(B\) have original probability at most
\(2e^{-B^2/2}\). The interpolated kernel and its arc integrals are
positive, so extend its upper bound to all radii. Its separated
nonnegative interpolation weights and separate concavity in the
widths give
\[
 S_q(A_i) \le
 \sum_{j,k}\omega_j\omega_k L_{x_jx_k}(X_j,X_k)
 +\sum_j\omega_j X_j(E_{1,j}+E_{2,j})+2e^{-B^2/2}.
 \tag{CW3}
\]
Ordinary balance, the projection in (CW1), and both kernel errors
are now in the same vector \(X\).

## Conditioned pair costs and shared pressure

Use the mesh \(s_j=j/14\), \(0\le j\le14\). Express each \(X_i\)
as the mean of a probability \(\mu_i\) on the two adjacent mesh nodes
bracketing it. For every pair, take the product coupling of the
corresponding laws, including two independent copies when the
radial nodes agree. Keep the two marginal identities for every
coupling \(\pi_{ij}\), and keep the implications of the **same**
balance and projection constraints conditional on every state.
With \(b_0=.14\) the projection in the finite program requires
\[
 \begin{split}
 \sum_k\omega_k\sum_v s_v\pi_{ik}(j,v)&=\mu_i(j)/3,\\
 \sum_k b_k\sum_v s_v\pi_{ik}(j,v)&\ge
             (b_0+\textstyle\sum_k b_k/3)\mu_i(j).
 \end{split}
 \tag{CW4}
\]
These statements hold for the product couplings when
\(\sum_i b_i(X_i-1/3)\ge b_0\). The finite linear comparison retains
all these constraints and allows more couplings. Self-pairs have
only diagonal and adjacent entries, and the total adjacent mass
above the diagonal is at most \(1/4\).
This is the continuous-width version of the
[conditioned annular argument](THREE_CELL_CONDITIONED_PAIR_WIDTHS.md).

For independent rounding \(S_i,S_k\) at two radial nodes, separate
concavity and the bound on the two pure curvatures give
\[
 L_{x_ix_k}(X_i,X_k)\le
 \mathbb E L_{x_ix_k}(S_i,S_k)
 +\frac{M(x_i,x_k,0)}4
    \bigl(\operatorname{Var}S_i+\operatorname{Var}S_k\bigr).
\]
Use the independent copies also for a self-pair. After summing, the
coefficient of \(\operatorname{Var}S_i\) is
\(\omega_i\sum_k\omega_k M(x_i,x_k,0)/2\).
Carry this entire row in the self-pair objective along with the
adjacent-node squared difference, since
\[
 \operatorname{Var}S_i
   =\sum_{j=0}^{13}\pi_{ii}(j,j+1)(s_{j+1}-s_j)^2 .
\]
This pays the interpolation cost of **all** pairs, including
distinct radial nodes. The linear kernel charge in (CW3) is
\(\sum_i\omega_i(E_{1,i}+E_{2,i})\sum_j s_j\mu_i(j)\);
it shares the same width law and constraints.

The pair costs have a cosine expansion with \(I_m(qx_ix_k/d)\)
as the Bessel coefficients. The checker uses orders through
44 and bounds the rest absolutely by \(|\sin(m\pi s)\sin(m\pi t)|\le1\),
the factor \((45\pi)^{-2}\), and
\[
 2\sum_{m>44} I_m(v)=e^v-I_0(v)-2\sum_{m=1}^{44}I_m(v).
\]
This absolute error also covers the nodal and width averages.
The finite program needs no optimization during replay. The
rounded equality prices, nonnegative inequality prices, and one
upper residual per unit-mass group certify the upper bound.
For self-pair groups the mass counts adjacent off-diagonal entries
twice. The certificate uses 34 radial knots and 15 width nodes.
Including both radial transport errors, the Bessel tail, and the
probability of larger original radii, the single-label stability
is less than \(0.276260244\) whenever its physical projection is
at least \(.1414\).

## Correlation transport and the projection norm

The [individual stability comparison](THREE_CELL_RADIAL_FLUX_IMPURITY.md)
gives \(S_r(A_i)\ge1/9+d(r)\) for every label of a partition at least as stable as the simplex at \(r\).
It verifies \(d(q)>.16563\). The
[individual phase bounds](THREE_CELL_INDIVIDUAL_PHASE_BOUNDS.md)
prove that \(d\) is convex for \(r\ge1/2\) and give the endpoint
derivative formulas. The checker evaluates \(.354<d'(q)<.355\).
For \(r\le q\), monotonicity of the one-label stability and the
lower supporting line of \(d\) imply
\[
 S_q(A_i)\ge1/9+d(q)-.355(q-r).
\]
For \(r\ge q\), its nonconstant Hermite mass is \(2/9\). On
\(q\le r\le u\) the absolute value of a monomial derivative
\(m r^{m-1}\) is at most \(1/[eu(1-u)]\).
Indeed the real-variable maximum is \(1/[er(-\log r)]\), which
is bounded by \(1/[er(1-r)]\), increasing for \(r>1/2\).
Consequently
\[
 S_q(A_i)\ge1/9+d(q)-
     \left(\frac{2}{9e u(1-u)}-.354\right)(r-q).
\]
For \(l=.9488\) and \(u=.95032\) both losses are smaller than the
directed comparison margin at \(q\). The remaining band margin
exceeds \(4\cdot10^{-5}\).

The \(\theta=1\) row of the previous phase-aware support theorem
gives \(-\min_i\beta_i<.12014\) at \(q\). Its proof uses the same
single-label floors at \(q\), with nonnegative multipliers summing
to \(151876/16777216\). Weakening those floors by the band loss
increases the support bound by at most that loss times this sum.
The result is \(-\min_i\beta_i<.12015\) throughout \([l,u]\).
Since \(\sum_i\beta_i=0\), the maximum of the squared norm on
the closed section of the box \([-.12015,.1414]^3\) occurs
at a permutation of \((.1414,-.12015,-.02125)\). Its squared
norm is less than \(.187^2\).

Replay the [directed checker](check_three_cell_continuum_width_projection.py)
with the [dyadic witness](three_cell_continuum_width_projection.json).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_continuum_width_projection.py
```
