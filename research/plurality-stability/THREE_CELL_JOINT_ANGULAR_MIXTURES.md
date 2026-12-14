# Mixing single and joint prices through correlation .9035

**JAM2.** For \(d\ge2\) and \(0<r\le1807/2000=.9035\), the regular
simplex cylinder uniquely maximizes Gaussian noise stability among
balanced measurable three-cell partitions, up to orthogonal maps,
label permutations and null sets. The low-influence voting bound
follows at every fixed rate.

The comparison uses a common angular variance for prices on different
radial grids. Several prices can contribute to one bound on a whole
moment box. The improvement over pairs is strict at an explicit
point of the relaxation. We combine this estimate with three prices
at a later correlation and a secant estimate for ordinary stability.

Use the [MS1 reduction](THREE_CELL_D900_STOPPING.md#the-same-profile-at-every-rate).
Write \(G(r)\) for the gain over the tripod of a fixed balanced
planar partition and \(X_r\) for its upper bound from separately
centered arcs of the same widths. Keep the two physical moments
\(\beta_1=(x,y-x,-y)\), \(\beta_2=(u,v-u,-v)\) in one labeling
with \(\beta_1\) decreasing. Set \(B=|\beta_1|\),
\(a=.9025,\ b=.9035,\ c=.906,\ s(r)=\sqrt{1-r^2}/r\).

## A common quadratic optimization

**JAM1.** On the remaining MS1 region with \(B>.012\), the
checker establishes at least one of the three bounds below.
\[
 X_a<-.0436B^2,\qquad X_a<-.000061,\qquad
 B<.05\ \text{ and }\ X_a+.390 X_c<-.01446B^2.                                      \tag{1}
\]

Start with the 26 single prices of [AVM1](THREE_CELL_ANGULAR_VARIANCE_MIXTURES.md)
before pair interpolation and the 29 right joint prices of
[CT1](THREE_CELL_D900_CONTACT_9025.md). Take all six label orders
of each, permuting the two linear prices, angular probes and all
other label data together. The 330 resulting bounds \(P_j\) are
convex in the four moment coordinates. The joint quadratic is
\(\Theta_{11}B^2+2\Theta_{12}\beta_1\cdot\beta_2+
\Theta_{22}|\beta_2|^2\) with the positive definite matrix checked
by [GP1](THREE_CELL_D900_GLOBAL_PRICES.md).

In both cases the ordinary [RP4 completion](THREE_CELL_RADIAL_ANGULAR_PRICES.md#angular-variance-prices-with-shared-widths)
retains \(X_a\le P_j-\|h-\psi_j\|^2\) with the AVM1 seminorm.
Indeed the joint price uses the two-probe radial completion and the
same angular tangent, with neither a weighted variance debit nor a
rank correction. Its error allowance stays in the intercept. As in
AVM1 extend the tests by zero in omitted degrees and frequencies.
For any lower bounds \(d_{ij}\le\|\psi_i-\psi_j\|^2\) and weights
\(t_j\ge0,\ \sum t_j=1\), averaging yields
\[
 X_a\le \sum_j t_jP_j-\sum_{i<j}t_it_j d_{ij}.                 \tag{2}
\]
In particular we need no interpolation of the radial operators.

For a box let \(M_j\) be the largest vertex value of \(P_j\).
Minimizing the right side of (2) with \(M_j\) in place of \(P_j\)
is a convex quadratic program on the simplex for squared distances
from a common Gram matrix. Indeed the negative distance term is
the squared norm of the mean minus the mean squared norm. We use
an active set search, rounding the proposed weights to multiples
of \(10^{-7}\) before renormalizing them exactly. Entrywise rounding
of the distances may lose convexity in the weights. The certificate
needs only feasibility of the proposed weights and the resulting
bound. It evaluates the combined price at the vertices directly.

### Computing the distances together

Merge the rational grids in \(e^{-q}\), where the physical radius is
\(\sqrt{2q}\). For a degree \(n\), let \(p_i\) be the masses of the
refined intervals for the gamma law of shape \(1+n/2\) and scale
\(1-a^2\). Use Arb lower bounds \(l_i\le p_i\) rounded down to
nonnegative multiples of \(2^{-48}\). For a step function with
values \(g_i\), we obtain a lower bound on its variance by dropping mass.
\[
 \left(\sum_i l_i\right)\sum_i l_i g_i^2-
              \left(\sum_i l_i g_i\right)^2
    =\sum_{i<j}l_i l_j(g_i-g_j)^2
    \le\sum_{i<j}p_i p_j(g_i-g_j)^2 .                          \tag{3}
\]
The factor \(\sum l_i\) matters because mass has been discarded.
Round the positive RP4 coefficient \(a_{nm}\) down on the same
scale. Within a block of degrees with the same participating tests,
let \(X\) contain the step rows of one frequency, \(L\) the mass
rows and \(w\) the rounded coefficients. The common Gram is
\[
 X\operatorname{diag}\!\left(L^\top(w\odot L\mathbf1)\right)X^\top
      -(XL^\top)\operatorname{diag}(w)(XL^\top)^\top ,
\]
where \(\odot\) is entrywise multiplication. With the step denominator
\(2^{24}\) the cleared denominator is \(2^{192}\). Sum the exact
integer blocks, apply the label permutations and add the three label
contributions. Round each squared distance down to a multiple of
\(10^{-13}\). Formula (3) justifies these bounds for all pairs at once.

### Why use more than two prices?

At \((x,y,u,v)=(.0247,.0345,0,.02)\), every pair from the 330 prices,
even allowing continuous weights, gives an upper in (2) greater than
\(-.000058\) with the certified distances. For \(p_i=P_i+.000058\)
the checker verifies \(p_i>0\). For each pair it tests
\(4d_{ij}p_i>(p_j-p_i-d_{ij})^2\) when the quadratic minimum is
interior. None of the three tests of (1) with the right prices below
can then succeed. The original WC1 prices with zero-based
indices \(14,12,15\), in their stored orders with weights
\(.294,.381,.325\), give an upper below \(-.0000618\).
This separates two certificate families on the relaxed domain.
No claim of realizability by a partition is required.

### Three prices at the later endpoint

At \(c\) start with the indicated [WC1](THREE_CELL_D900_WEIGHTED.md)
right price. Apply the AVM1 rescaling with nearest integer rounding,
ties to even, and replace the moment coefficients by the displayed
integers divided by \(2^{24}\). Raise each schedule coefficient by
.01 capped at .999, raise \(\tau\) by .09 and set the tail to .0011.
Use the original resolution. The directed radial Gram and
[continuum support calculation](THREE_CELL_D900_EXTERIOR_0890.md)
are repeated at \(c\).

| Index | Factor | Moment integers | Intercept in trillionths |
|---:|---:|---|---:|
| 10 | 1 | \((-314743,-61005,375748)\) | 298606883 |
| 9 | 3/4 | \((-272882,10252,262631)\) | 161895448 |
| 10 | 3/4 | \((-236058,-45754,281811)\) | 158162809 |

Subdivide the MS1 root by quartering either the first or the second
moment square. Use its exterior discards and discard boxes with
maximum corner \(B^2\le.012^2\). For each accepted box use one
mixture at \(a\), and in the last alternative one price at \(c\)
on the same first head. The cleared integer vertex bounds use
separate maxima for each price after mixing and for \(B^2\).
They interpolate by convexity. A replay gave 288 exterior and 76
inner leaves, with 2,769 relative, 722 absolute and 160 two-rate
leaves. Of the 3,651 priced leaves, 620 used both single and joint
prices in the same mixture. This proves JAM1.

## Propagating the bounds

For the relative test use the [AVM2 four-slab bound](THREE_CELL_ANGULAR_VARIANCE_MIXTURES.md#propagating-the-two-alternatives).
With \(z=(s(a)-s(r))/(s(a)-s(.9165))\) it gives
\[
 s(r)X_r/B^2\le-(1-z)s(a)(.0436)+.2753z<0
\]
for \(a\le r\le b\), checking the increasing bound at \(b\).

For the two-rate test suppose a fixed profile has \(X_r\ge0\)
in this interval. Write \(t=(s(a)-s(r))/(s(a)-s(c))\), \(t_b=t(b)\).
The conditional [SC92 curvature bound](THREE_CELL_D900_SIGNED_BAND_0920.md#a-weighted-endpoint-test-with-only-the-first-norm)
applies throughout this first slab. Thus
\[
 \frac{s(r)X_r}{(1-t)s(a)}
 \le X_a+\frac{ts(c)}{(1-t)s(a)}X_c+\frac{.02422t}{s(a)}B^2.
\]
At \(t_b\) the two coefficients are below .390 and .01446.
If \(X_c\ge0\) the last alternative of (1) suffices. For \(X_c<0\)
use AVM1. Here \(B<.05\) by the checker restriction on two-rate
leaves, so both alternatives of AVM1 give at least \(.0168B^2\)
of reserve. This excludes the hypothesized profile in either case.

For the absolute test return to ordinary centered stability \(F\)
of the partition and \(T\) of the tripod, subtracting \(1/3\).
Price the secant itself. Put \(\Delta=b-a,\ v_0=.9476,\ w=2v_0^2-1\),
\(u_0=.42\), \((h,k,\ell)=(6.21461,.44981,5.83984)\). For \(n\ge1\)
\[
 \frac{b^n-a^n}{\Delta}+h a^n
       < k u_0^n+\ell(2v_0^n-w^n).
\]
Check through 49 by rationals. For \(n\ge50\) bound the left by
\((n/b+h)b^n\). Its ratio to \(v_0^n\) decreases from below \(\ell\).
Sum against nonnegative Hermite weights, using WC2 at \(u_0\) and
the [rotation inequality](THREE_CELL_ROTATION_SLOPE.md) at \(v_0\).
Since \(1-h\Delta>0\),
\[
 F(b)\le(1-h\Delta)(T(a)-.000061)
       +\Delta(kT(u_0)+2\ell/3)<T(b)-5\cdot10^{-7}.
\]
Also \(F(a)\le T(a)-.000061<T(b)-\Delta T'(b)\).
The whole chord of \(F\) lies strictly below the tangent of \(T\)
at \(b\), giving the claim by convexity of both functions.

## The inner region and equality

For \(0<B\le.003\) repeat the CT1 ball calculation at \(a\)
with upper radius .003. For \(.003\le B\le.006\) repeat the
first CT1 annular witness at \(a\) on this new interval, grouping
common price contrasts as in the [inner checker](check_three_cell_radial_angular_price_inner.py).
Both give \(X_a<-.0436B^2\), so use the relative test.

For \(.006\le B\le.012\), CT1 gives \(X_a\le-.0327B^2\).
At \(b\) use the same annular witness with its original contrast
setting. Modify the radial schedule, indexed by the left endpoint
\(j/100\) in \(\sqrt q\). Subtract .004 at \(j=165\), subtract
.002 at \(j=45,55,65\), and elsewhere add .015 capped at .995.
Set \(\tau=.65104558\), tail .0007291183, width denominator 480
and radial density 1100. The directed test gives \(X_b<-.010 B^2\).
For a hypothetical competitive profile interpolate by SC92 on
\([a,b]\), where the debit is multiplied by \(t_b^2\) because
the length is measured in \(s\). Since \(.02422t_b^2<.0327s(a)\)
the left reserve pays this debit, and the right reserve gives strictness.

At zero first moment apply [IB92](THREE_CELL_D900_INNER_0920.md)
and equal-width rigidity. The MS1 outer exclusions apply throughout.
The [maximizer reduction, equality argument and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
and AVM2 on the earlier interval finish JAM2.
By [CR6](THREE_CELL_CROSS_ROTATION.md) and IS92 a finite level
succeeds on \([a,b]\) with first-weight cutoff
\(9/(8\pi)-1.68\cdot10^{-7}\). Its size remains unspecified.

## A limit of the three separate tests

**JAM3.** At the relaxed point used above, optimizing all 330 weights
and refining the boxes cannot extend these three tests to \(b'=.9036\).
This concerns the certified distances, the relative bound with the
energy dropped, the short chord with the three stated later prices
and the spectral information specified below. It imposes no upper
limit on the true stability range.

Let \(D\) be the matrix of squared distances from (3) before the
final rounding. On the simplex the tangent to
\(P\cdot t-t^\top D t/2\) at \(q\) gives the lower bound
\[
 \tfrac12 q^\top D q+\min_j(P_j-(Dq)_j).
\]
Use the same three indices as before with weights
\((.293654,.381142,.325204)\). Bound \(D\) below by its rounded
entries and above by adding \(10^{-13}\). The result exceeds
\(-.000062\), even before final rounding. At \(b'\) the relative
test requires more than \(.000062\) of absolute reserve, as does
the short chord with any of the three later prices. The checker
substitutes \(b'\) for \(r\) in the two displayed chord bounds.

For the absolute test consider the centered series
\[
 p(x)=10^{-6}(344184x+114741x^2+11730x^8+122031x^9+6413x^{10}),
 \quad H(x)=p(x)+m[1-(1-x^{50000})^{1/4}],\qquad m=2/3-p(1).
\]
It has nonnegative coefficients summing to \(2/3\), with first
weight below the IS92 cutoff. On \([-1,1]\) it satisfies
\[
 H(x)\ge-1/3,\qquad 2H(x)-H(2x^2-1)\le2/3 .
\]
Yet
\[
 H(x)\le T(x)\ (0\le x\le b),\qquad H(a)<T(a)-.000062,\qquad
 H(b')>T(b')+.000002.
\]
Thus even using every equal-step rotation and all the earlier
ordinary value bounds in this scalar test cannot suffice.

To check these assertions, the binomial series gives positivity.
For \(0\le t\le1\), the derivative \(10^6 p'(-t)\) is positive
because \(344184-229482-93840>0\) and
\(9(122031)t^8\ge64130t^9\). Also \(p(-1)>-1/3\).
For rotations it suffices to take \(x\ge0\), since \(H(-x)\le H(x)\).
Put \(d=.9995\). On \([0,d]\) the tail is at most \(10^{-10}x\)
by \(d^{49999}<10^{-10}\). Its value at \(2x^2-1\) is nonnegative.
The checker bounds \(2p(x)-p(2x^2-1)\) by its linear interpolant
plus \(300(\Delta x)^2/8\) on each subinterval. Indeed
\(|p'|<2,\ |p''|<11\) on \([-1,1]\).
For \(d\le x\le1\), put \(y=2x^2-1\). Since \(y\ge x^4\),
the tail contributes at most
\[
 m[1-(2-\sqrt2)(1-x^{50000})^{1/4}]
 \le m-\tfrac m2(1-x)^{1/4}.
\]
The polynomial contributes at most \(p(1)+8(1-x)\), and
\(8(1-d)^{3/4}<m/2\). For the previous value bounds the checker
compares each chord of \(p(x)+10^{-10}x\) to a tangent of \(T\),
taking the tangent at zero on the initial subinterval.

The two relaxations here are separate. No common partition is
asserted to realize the moments and the series. The next estimate
tests the spectrum against actual partition geometry.


## A necessary relation that excludes the spectral example

**JAM4.** For any balanced Gaussian three-partition in dimension at
least two, let \(W_j\) be the total squared Hermite projection of
degree \(j\) across the cells. Write \(F_* = 9/(8\pi)\). Then
\[
 W_3\ \ge\ \tfrac12 W_1-\tfrac38 F_*
        +\frac{3\mathbb E R}{16\pi^2}\int R^3 |z|^2\,d\nu.        \tag{4}
\]
Here the plane contains the three Gaussian first moments, whose
sum is zero. Average the indicators over its orthogonal complement.
On each circle let \(p_i\) be the average of the resulting function
and \(z_i=p_i-1/3\), with \(R=\sqrt{2q}\), \(d\nu=e^{-q}dq\).
For a planar competitor these are exactly the widths used in JAM1.
The tripod attains equality. For \(H\) in JAM3 the right side is
greater than .037 even without the integral, while \(W_3=0\).

To see this, let \(X\) be the planar Gaussian coordinate and \(f\)
the vector of conditional cell probabilities. Use the Frobenius
norm on matrices and put \(M_h=\mathbb E[X f^\top h(q)]\).
For any nonnegative polynomial \(h\) write \(A_h=\int Rh\,d\nu\).
The circle argument of [CR2](THREE_CELL_CROSS_ROTATION.md#a-radial-bound-for-the-first-weight)
applies to conditional probabilities in \([0,1]\) by filling the
largest projections first. Cauchy–Schwarz with measure \(Rh\,d\nu\)
gives
\[
 \|M_h\|^2\le C_h:=
 \frac{9A_h^2}{4\pi^2}-\frac{3A_h}{2\pi^2}\int Rh|z|^2\,d\nu .     \tag{5}
\]
Take \(h=R^2\), so \(A_h=3\mathbb E R\). The two polynomials
\(X_i(R^2-4)/\sqrt8\) are orthonormal in degree three, as in the
[inner curvature calculation](THREE_CELL_D900_INNER_0888.md#a-joint-three-degree-curvature-estimate-for-exterior-joins).
Hence \(\|4M_1-M_h\|^2\le8W_3\). Since \(\|M_1\|^2=W_1\),
\[
 16W_1\le\tfrac43 C_h+32W_3.
\]
Substitution yields (4). For the tripod the width penalty vanishes,
\(M_h=3M_1\) and its third angular frequency is zero, giving equality.

This gives a family of linear constraints on all odd degrees.
Expand \(h=\sum c_j L_j^{(1)}(q)\) in associated Laguerre polynomials
with \(L_0^{(1)}=1,\ L_1^{(1)}=2-q\). For any positive weights
\(\lambda_j\) summing to one on the finite index set including zero,
\[
 c_0^2 W_1 \le C_h/\lambda_0+
      \sum_{j\ge1} (j+1)c_j^2 W_{2j+1}/\lambda_j .                \tag{6}
\]
Indeed \(X_i L_j^{(1)}(q)\) has squared norm \(j+1\) by Laguerre
orthogonality with weight \(qe^{-q}\). It is orthogonal to lower
degrees since their first angular harmonics are \(X_i\) times
polynomials of degree below \(j\) in \(q\), summed over the two
coordinates. Apply Bessel's inequality in each degree and weighted
Cauchy–Schwarz to \(c_0 M_1=M_h-\sum_{j\ge1}c_j M_{L_j^{(1)}}\).

Both [physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md) enter
(4) together. With \(\Phi=(\phi_1,\phi_2)^\top\), set
\[
 K=\int\frac{(\Phi(q)-\Phi(0))(\Phi(q)-\Phi(0))^\top}{R^3}\,d\nu,
 \qquad D_\beta=\begin{pmatrix}\beta_1^\top\\ \beta_2^\top\end{pmatrix}
\]
where each \(\beta_i\) is a column vector and the two rows of \(D_\beta\) are the label moments.
The integrand is \(O(\sqrt q)\) at zero. Balance allows the
subtraction of \(\Phi(0)\), so projecting \(R^{3/2}z\) onto
the span of the two centered probes divided by \(R^{3/2}\) gives
\[
 \int R^3|z|^2\,d\nu\ \ge\
 \operatorname{tr}(D_\beta^\top K^\dagger D_\beta).
\]
Here \(K^\dagger\) is the pseudoinverse. This supplies a common
penalty for a moment box and a spectral test. Excluding one spectrum
leaves the optimization over the other possible spectra open.


## Replay

Run the [checker](check_three_cell_joint_angular_mixtures.py)
with Python, NumPy, python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_joint_angular_mixtures.py

The default checks the three new later prices, three inner tests,
common Gram, pair obstruction, cover, secant, scalar bounds and JAM3.
The option `--cover-only` assumes the six new continuum tests.
Both runs use the inherited starting intercepts, slab estimates
and reductions. This internal computer-assisted argument leaves
the unrestricted comparison above .9035 open up to the separate
[near-one interval](THREE_CELL_PERIMETER_BEFORE_TILT.md).
