# A width test with unrestricted radial dependence through .92

We can charge every pair of radial positions with a common list of
136 Bernstein coefficients. The angular kernels attached to those
coefficients can have either sign. We keep the conditional distribution
of each label width at each index, using the same distribution in
every harmonic. The cost of this freedom is a test on the widths.
There is no bound on the number, order, spacing or lengths of shells.

## BWP1. A sufficient condition on measurable widths

Use the notation for centered arcs in
[PRC1](THREE_CELL_POSITIVE_RADIAL_COMPRESSION.md#prc1-the-finite-comparison).
Thus \(y=\sqrt t,\ d\nu=2y e^{-y^2}dy,\ h=\min(1,y)\),
\(b=1/3,\ z_\ell=p_\ell-b,\ E=\int h|z|^2d\nu\).
Take any measurable simplex widths balanced under \(\nu\).
Write \(X_r\) for the gain over the tripod after independent
alignment of the arcs. This bounds the partition gain from above.

Set \(a=10^{-6},\ T=3.5,\ C=[a,T]\). For adjacent grid points
\(l\le p\le u\) in \(\{0,1/12,\ldots,1\}\) put
\(V(p)=(p-l)(u-p)\), zero at a knot. Define the single budget
\[
                     W=\int_C y\sum_\ell V(p_\ell)\,d\nu .
\]
Then
\[
\begin{array}{ll}
 X_r\le -.030E+4.17W &
 r=.9025+.0035j,\quad j=0,\ldots,5,\\
 X_r\le -.019E+4.17W &
 .9025\le r\le .92,\quad E\ge10^{-7}.
\end{array}                                                     \tag{1}
\]
In particular **\(W\le.004E\)** excludes every nonconstant
competitor throughout the band. At lower energy use
[IB92](THREE_CELL_D900_INNER_0920.md), since the mean circular
mass discrepancy is at most \(\sqrt{3E\int h^{-1}d\nu}/2\le
1.5\sqrt E\). The tails have no width restriction. One example
with \(W=0\) takes any sets of equal Gaussian radial mass and
opposite width increments \(\pm(1,-1,0)/12\) on them, with equal
widths elsewhere.

At .92 alone **\(W\le.0069E\)** gives \(X_{.92}<-.001E\) for
\(E>0\). This excludes [SH2 row 16](THREE_CELL_SPECTRAL_HEADS.md#the-remaining-degrees)
on that class under \(D>1.68\cdot10^{-7}\), by the
[PMT2 endpoint argument](THREE_CELL_PANEL_MOMENT_TRANSFER.md#removing-the-unknown-energy-from-the-hypothesis)
using \(D<9E\). Mixed radial and angular coefficients enter a
single price. No sign of a degree contribution is assumed.

### The two tails

Write \(g=1-r^2,\ k=r/g,\ \gamma=r^2/g\),
\(M=g^{-1}\exp[-\gamma(y^2+v^2)+2kcyv]\) with cosine \(c\).
Use \(A_M\) as in PRC1 and let \(R\) be the angular mean of \(M\).
The measure \(R(y,v)d\nu(v)\) is the radius law of
\(N(ry e_1,(g/2)I_2)\). On all pairs outside \(C^2\) use
\[
 \sum_\ell[A_M(p_\ell(y),p_\ell(v))-A_M(b,b)]
 \le R z(y)\cdot z(v)-\tfrac12 d(y,v)(|z(y)|^2+|z(v)|^2),
\quad d=R-6\overline{M G_\dagger}.                               \tag{2}
\]
Indeed the nonconstant cosine coefficients of \(M\) are
nonnegative, so each product of sine coefficients is bounded by
the mean of their squares. Apply [SD1](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
to the two diagonal gains and keep the radial term exact.
Here \(G_\dagger(u)=\min(u,1-2u)\) for \(u=|\theta|/(2\pi)\).
We have \(d\ge0\). The function \(G_\dagger-1/6\) has zero mean,
negative first cosine moment \(-1/(4\pi^2)\), and a single
positive interval. Subtract the chord of \(M\) in \(c\) at the
two crossings, as in SD1. Its nonnegative slope gives the claim.

Write \(E_-,E_C,E_+\) for the three energy contributions.
For \(y<a\), \(\int d(y,v)d\nu(v)\ge .5h(y)\) by SD2 and
[PMT2 (4)](THREE_CELL_PANEL_MOMENT_TRANSFER.md#removing-the-unknown-energy-from-the-hypothesis).
Also \(R\le e^{a^2}/g<6.52\) by completing the square.
The radial products with at least one such argument cost at most
\[
 2(6.52)\sqrt{6a E_- E}\le .3E_-+.00086E
\]
by Cauchy–Schwarz and \(\int_{y<a}d\nu/h\le2a,\ \int d\nu/h<3\).

For \(y\ge T,\ v\ge2\) the concentration \(\kappa=2kyv>68\)
gives \(d\ge.75R\). In fact \(6G_\dagger\le3|\theta|/\pi\).
For the angular weight \(e^{-\kappa(1-\cos\theta)}\) on
\([0,\pi]\) the first moment integral is at most
\(\pi^2/(4\kappa)\) using \(1-\cos\theta\ge2\theta^2/\pi^2\).
The mass is at least \(1.18/\sqrt\kappa\) by integrating
\(e^{-s^2/2}\) on \([0,2]\) with its lower Taylor sum through
power five in \(s^2/2\). The radial row has mass at least .99
above 2 by projection onto \(e_1\).

For the remaining radial products with at least one argument
above \(T\), use the two-square inequality with multiplier
\(e^{(v^2-y^2)/2}\) on \(|z(y)|^2\). Completing the square gives
a tilted row of mass
\[
 B(y)=\beta e^{-\sigma^2 y^2/2},\qquad
 \beta=2/(1+r^2),\quad \sigma^2=g/(1+r^2)
\]
with normalized radius law from \(N(\beta ry e_1,\sigma^2 I_2)\).
Above \(T\) the mass is at most \(B(T)<.652\), leaving at least
\(.08 E_+\) of loss. For a compact panel \([l,u]\) use the
nonnegative debit
\[
 \max\{0,B(l)\Pr(|N(\beta ru e_1,\sigma^2 I_2)|>T)
       -.7\,{\bf1}_{l\ge2}\Pr(N(rl,g/2)>T)\}.                    \tag{3}
\]
The subtraction uses (2) for the compact endpoint. The radius
tail increases with displacement of the mean, directly by
conditioning on the transverse coordinate. The checker uses
the series \(e^{-\lambda}\sum_{n\ge0}\lambda^n/n!\,
 e^{-x}\sum_{j=0}^n x^j/j!\) with
\(\lambda=(\beta ru)^2/(2\sigma^2),\ x=T^2/(2\sigma^2)\).
This follows by expanding the angular mean of the shifted
Gaussian and integrating each gamma density. It bounds terms
from 300 on by the geometric majorant of the Poisson tail.

### Independent rounding and radial interpolation

On compact pairs round each scalar width to its two neighbors
with unchanged mean, independently at the two arguments. This
is a product of marginal laws, including at a repeated index.
Subtract the constant and first Taylor terms at \((b,b)\) in
each pairing throughout. First terms cancel in expectation by
the simplex condition. The pure second derivative is
\([M(\cos\pi(p+q))-M(\cos\pi(p-q))]/2\), as in
[JWP1](THREE_CELL_JOINT_WIDTH_PRICES.md).
Thus the cost of the two roundings together is bounded by
half the row integral of \(M(1)-M(-1)\) times the variances.
Extending the row to all radii gives \(\sqrt\pi\,yr/\sqrt g\)
after the factor of one half, by [DV1](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md).
This costs at most \(4.17W\). The quadratic debit (3) can only
increase after rounding. Write \(\widehat E_C=E_C+\int_C h\sum V\,d\nu\).

Use panels with edges
\[
 a,\ .0001,\ .004,\ .06,\ .22,\ .5,\ .8,\ 1.1,\ 1.4,\ 1.7,\
 2,\ 2.3,\ 2.6,\ 2.9,\ 3.2,\ T .
\]
Interpolate \(M\) separately in each radius at the ten mapped
points \((1-\cos(i\pi/9))/2,\ 0\le i\le9\), truncating the
cosine series at order 144 at the nodes. Express this polynomial
in the Bernstein basis of degree nine on each panel. Merge shared
endpoints, obtaining 136 nonnegative basis functions \(P_i\)
summing to one. Write \(K_{ij,m}\) for the control coefficients
of \(\cos(m\theta)\) in this tensor basis. They may be signed.

The cost of replacing \(M\) by this interpolant in the subtracted
pairings is at most \(.008\widehat E_C\). Here are details for
the uniformity at small widths and small radii. Factor
\(e^{(y^2+v^2)/2}\) out of every error estimate. Put
\[
 \rho=.74,\quad
 A(H)=4(H/(4\rho))^{10}
 e^{T(H+\rho)+(H+\rho)^2/2+\gamma\rho^2},\quad A=A(.3).
\]
The univariate error on a panel of length \(H\) is at most
\(A(H)/g\). The monic nodal product on that panel has norm at
most \(4(H/4)^{10}\), by the sine formula for the Chebyshev
polynomial of the second kind. Use the real interpolation
remainder and Cauchy's derivative estimate at radius \(\rho\).
For real arguments the exponent of \(M\) is at most half the
sum of squares, since \(k-\gamma=r/(1+r)<1/2\). The shifted
real part moves by at most \(H+\rho\), and the imaginary part
costs at most \(\gamma\rho^2\). Applying both remainder operators
costs at most \(A(H)A(H')e^{2k\rho^2}/g\) by the same estimate
for the mixed derivative. Add the two single errors and this
mixed bound by expanding the tensor interpolant.

The extra Fourier error is bounded by
\[
 f=\frac{800\exp(T^2+2kT^2(\cosh(.7)-1)-145\cdot.7)}
               {g(1-e^{-.7})}<10^{-17}.
\]
Shift the angular contour by .7 and sum the geometric tail.
The two interpolation norms cost at most \(20^2\) by the
discrete cosine expansion (each coefficient is at most twice
the maximum nodal magnitude). For this estimate use
\(M(1)\le e^{T^2}/g\) at the nodes, **including** the change
of exponential weight from the nodes to the evaluation point.

The resulting error is below \(8\cdot10^{-6}\) in these units.
Its mixed width derivative has the same bound, since this is an
average of two endpoint values. The mixed increment costs at
most \(8\cdot10^{-6}(1+T^2)\widehat E_C\) by Cauchy–Schwarz,
using \(\int_C e^{y^2}d\nu/h\le1+T^2\).
For the two pure increments sum the two Taylor factors of
one half. At \(y\ge1\) the row cost per unit energy is at most
\(2e^{T^2/2}\cdot8\cdot10^{-6}<.0074\).
At \(y<1\) the error from interpolating only \(v\) can be
estimated after differentiating in \(c\), since a constant
kernel contributes zero to the pure derivative. This introduces
the factor \(2ky(T+\rho)\) on the Cauchy circle. Thus on a
panel starting at \(l<1\) the pure derivative row costs at most
\[
 2e^{1/2}\left[
 \frac{A(H)(1+A e^{2k\rho^2})/l+2k(T+\rho)A}{g}+f/a\right]<.0074
\]
per unit energy. These bounds prove the claimed interpolation loss.

### The common price

At control index \(i\) let \(y_i\) be the equispaced Bernstein
tag, \(h_i=h(y_i),\ m_i=\int_C P_i\,d\nu\), and \(d_i\) the
maximum of (3) on incident panels. Put
\[
 s_i=\sqrt{2y_i e^{-y_i^2}/h_i},\quad A_i=h_i s_i,\quad
 q_i=m_i/(A_i s_i).
\]
Average the law of each rounded deviation \(x\) under \(P_i d\nu/m_i\).
For a pair of indices draw the two laws independently. The
bilinearity of integration makes this representation exact for
the interpolant, including self-pairs.

For \(x\ne0\) set \(F_0(x)=1,\ c_m=\cos(m\pi b)\),
\(a_m=\sin(m\pi b)/(m\pi)\) and
\[
 F_m(x)=\frac{\sin(m\pi(b+x))/(m\pi)-a_m}{x},\qquad
 Q_{ij}(x,w)=\sum_{m=0}^{144}K_{ij,m}F_m(x)F_m(w),
\]
\[
 U_i(x)=\frac1{h_i}
 \left(\sum_j m_j\sum_{m=1}^{144} K_{ij,m}
             2a_m\frac{c_m-F_m(x)}x-d_i\right).
\]
The mixed increment is \(Q_{ij}xw\). The two pure increments
together with (3), summed over the pairs, contribute at most
\(-\sum_i m_i h_i\,\mathbb E[x^2 U_i(x)]\) per label.
Expressions multiplied by zero deviations are taken as zero.

For every pair \(i\le j\) and nonzero grid deviations \(x,w\),
use \(u=A_i x,\ v=A_j w\). The stored prices satisfy
\[
 (2Q_{ij}(x,w)-\lambda_i(x)-\lambda_j(w))s_i s_j uv
 \le H^L_{ij}(x)u^2+H^R_{ij}(w)v^2,                              \tag{4}
\]
with \(|\lambda|<3,\ H^L,H^R\ge0\), so zero cases follow as well.
Write \(H_{ij}=H^L_{ij}\) for \(i<j\), \(H_{ij}=H^R_{ji}\)
for \(j<i\), and use the mean of the two prices on the diagonal.
At each index define
\[
 S_i(x)=x^2\left[U_i(x)-\sum_j q_j H_{ij}(x)-.049\right],
 \qquad S_i(0)=0.
\]
At every triple of grid deviations summing to zero the check gives
\[
                         \sum_\ell S_i(x_\ell)\ge0.               \tag{5}
\]
This holds in expectation at every real width triple. Within
each grid box the expected left side is affine. On its simplex
slice, each vertex has two coordinates on grid planes, so the
third is on the uniform grid as well.

Divide (4) by \(2h_i h_j s_i^2 s_j^2\), multiply by \(m_i m_j\)
and sum over ordered pairs, transposing the prices for reverse
pairs. The \(H\) terms are precisely the charges in (5).
Consequently the net cost apart from the balance prices is at
most \(-.049\widehat E_C/1.1\), since
\(\sum_iP_i(y)h_i\ge h(y)/1.1\) by linear reproduction and the
single panel straddling 1. The remaining balance term is
\[
 \sum_\ell\left(\sum_i m_i \mathbb E[\lambda_i(x_\ell)x_\ell]\right)
                  \int_C z_\ell\,d\nu .
\]
By balance, unbiased rounding preserving the sign of each
deviation, and Cauchy–Schwarz this is at most
\[
 3\sqrt{3 E_C}\big(\sqrt{2aE_-}+\sqrt{e^{-T^2}E_+}\big)
 \le .1E_-+.04E_++ .001 E_C .
\]
Together the estimates give, at each knot,
\[
 X_r\le4.17W-(.049/1.1-.008)E_C-.1E_--.04E_+
                      +.001 E_C+.00086E.                  \tag{6}
\]
Here we used \(\widehat E_C\ge E_C\) after combining the two
terms with this factor.

### Between knots

By the curvature calculation of [PMT1](THREE_CELL_PANEL_MOMENT_TRANSFER.md#one-curvature-bound-for-all-triples),
keeping the factor \(y\) inside the integral, the maximum cost
of passing from (6) to the band is
\[
 \frac{.0035^2}{8}\frac{13.5(.92)+10/.9025}{(1-.92^2)^{5/2}}
             \int y|z|^2d\nu
 <.0039\int y|z|^2d\nu
\]
for \(E>0\). The integral is at most \(E_-+T E_C+5E_++10^{-10}\)
by \(|z|^2\le2/3\) and a Gaussian tail integral above 5.
For \(E\ge10^{-7}\) the last term is at most \(.001E\).
This gives (1).

## BWP2. A finite sufficient test for the unrestricted band

Keep the same radial data and the six rates. Replace the width
mesh by zero deviation and, on each side, magnitudes starting
at \(4\cdot10^{-6}\) and multiplying by \(1.055\) until the
corresponding endpoint \(1/3\) or \(2/3\), clipping the last
value. There are at most 452 nonzero scalar states. Seek any
prices obeying (4) with the same bounds and (5) with the following
change. Test all choices of two knots, using the **linear interpolant
of \(S_i\)** at the forced third deviation whenever it belongs
to the domain. The simplex slice argument now applies with no
arithmetic restriction on the knots.

Indeed, between consecutive magnitudes \(l,u>0\) the largest
ratio of rounding variance to squared deviation is
\((u-l)^2/(4ul)\). On intervals touching zero use the absolute
bound \((4\cdot10^{-6})^2/4\). Since \(\int_C y\,d\nu<1\),
for \(E\ge10^{-7}\) the new rounding budget divided by \(E\)
is at most
\[
 5.001\frac{.055^2}{4(1.055)}
     +\frac{3(4\cdot10^{-6})^2}{4\cdot10^{-7}}<.004.
\]
Thus feasibility of these six finite systems suffices to exclude
every nonconstant balanced profile through .92 on the band,
using IB92 below the threshold. Only the .92 system is needed
for the corresponding high-energy row 16 test. The finer systems
are **open**. Uniform grid feasibility does not imply their
feasibility.

## Directed replay

Run from this directory with assertions enabled and python-flint
0.9.0. Supply 9200 as an optional argument for the endpoint alone.

~~~sh
python3 check_three_cell_bernstein_width_prices.py
~~~

The [checker](check_three_cell_bernstein_width_prices.py) reads
[integer prices](three_cell_bernstein_width_prices.json.xz)
indexed by \(10000r\). Columns use the 12 nonzero deviations
in increasing order. Divide entries by 100000. The first 136
rows give \(\lambda\), followed by alternating left and right
prices for the lexicographically ordered upper triangle including
the diagonal. Add .00015 to both nonnegative prices before use.
The search minimized squared positive violations of the normalized
pair and triple inequalities with L-BFGS. Only the rounded
prices and directed inequalities enter the result.

The replay integrates polynomial weights by the Gaussian moment
recursion and inverts the Bernstein evaluation matrix in ball
arithmetic. It obtains the cosine coefficients from
\(I_m(2kyv)e^{-\gamma(y^2+v^2)}/g\), doubled for \(m>0\),
using the backward Bessel recurrence from orders 145 and 144.
It checks (4) and prints the minimum triple reserve before
subtracting .049, normalized by the sum of squared deviations.
All six minima exceed .04946. It also checks the analytic
allowances and the proposed finer mesh's rounding cost. It does
not verify prices for that mesh.

