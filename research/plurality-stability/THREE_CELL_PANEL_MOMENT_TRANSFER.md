# Finite radial tests for balanced widths through correlation .95

Use independently centered arcs as in
[JWP1](THREE_CELL_JOINT_WIDTH_PRICES.md). Let \(p(t)\) be any
measurable simplex-valued triple with mean \(b=(1,1,1)/3\) for
\(d\nu=e^{-t}dt\), and set
\[
 y=\sqrt t,\quad h=\min(1,y),\quad z=p-b,\quad E=\int h|z|^2d\nu.
\]
Write \(f_p\) for the three centered arc indicators and \(X_r(p)\)
for their summed Gaussian stability minus that of \(f_b\).
The aligned gain bounds the gain of the actual partition from above.

The first result prices whole intervals for step profiles. The second
extends these bounds to measurable profiles passing finite tests,
including profiles with large oscillations. The third gives a
reduction with **no tests on the input profile** at the cost of a new
finite-dimensional inequality on a finer partition. That inequality
is still open.

## PMT1. Pricing the correlation variable

Take \(L\) consecutive panels of equal \(\nu\)-mass. For any balanced
step profile \(q\) on them set \(V=\int|q-b|^2d\nu\). For \(V>0\),
\[
                         X_r(q)<-\eta V.                         \tag{1}
\]

| \(L\) | Rates | \(\eta\) | Grid margin | Rounding budget |
| ---: | --- | ---: | ---: | ---: |
| 8 | \([.9025,.926]\) | .006 | .0339 | 10 |
| 8 | \([.926,.93]\) | .0025 | .0259 | 10 |
| 4 | \([.926,.95]\) | .006 | .0339 | 10.3 |

The last row also covers four panels on the first interval by splitting
each in two. All widths are real. No spacing or ordering of the three
labels is imposed.

### The knot certificates

Use the [signed conditional balance dual](THREE_CELL_JOINT_WIDTH_PRICES.md#joint-dual-certificate)
with the same normalization, grid, pair allowance .00002 and polar
cutoffs 480 and 96. For eight panels use
\[
 .9025,\ .9054167,\ .9083333,\ .91125,\ .9141667,\ .9170833,\
 .92,\ .922,\ .924,\ .926,\ .928,\ .93 .
\]
For four use .926 through .95 in increments of .002. The
[integer prices](three_cell_panel_moment_transfer.json) are indexed
by panel count then rate. They use the knots, scale and encoding of
[the original file](three_cell_joint_width_prices.json), which
also supplies the eight-panel prices at .92. The search used the
same normalized linear feasibility method with violated pair rows
as JWP1. The proof uses only the directed checks.

At each knot the [replay](check_three_cell_panel_moment_transfer.py)
checks (2) of JWP1 with the displayed grid margin and slope 1.41.
Use the larger margin at the shared eight-panel knot. It checks the
same negative quadratic bound .2 and third derivative sum with
constant 500. The relative polar tail is below .00001 by the JWP1
binomial sum at the top rate \(d\) of each interval. For rounding,
put \(w=\sqrt{1+\log L}\). The budget \(B\) in the table exceeds
\[
        1.41+1/2+\sqrt\pi\,w d/\sqrt{1-d^2}.
\]
Thus for grid margin \(m\), JWP1's independent rounding and Taylor
arguments give a reserve per unit \(V\) of at least the smaller of
\[
 m-(L-1)\cdot.00002-.00001-
 B\left(.002+\frac{3L\cdot10^{-14}}{4(.0002)^2}\right),
 \qquad .2-\tfrac43\cdot500\cdot.0002-.00001 .
\]
The second expression handles inputs with every component of
\(q-b\) below .0002 in magnitude. The respective knot reserves
exceed .01373, .00573 and .01322.

### One curvature bound for all triples

Write \(P_r\) for the Gaussian noise operator. In
\[
 X_r(q)=\langle f_q-f_b,P_r(f_q-f_b)\rangle+
             2\langle f_q-f_b,P_rf_b\rangle
\]
the first term is convex in \(r>0\) by the Hermite squares. For
the second use [DV1](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md) with
\(s=yr/\sqrt{1-r^2},\ c=\cos\theta,\ u=(1-c^2)s^2\). The angular
row is \(K=e^{-s^2}+2\sqrt\pi\,cs e^{-u}\Phi(\sqrt2 cs)\), where
\(\Phi\) is the standard normal distribution function. With
\(A=2\sqrt\pi\,c e^{-u}\Phi(\sqrt2 cs)\),
\[
 \begin{split}
 K_s&=A(1-2u)-2(1-c^2)s e^{-s^2},\\
 sK_{ss}&=A(4u^2-6u)+s e^{-s^2}
 [2(2c^2-1)+4(1-c^2)^2s^2].
 \end{split}
\]
Hence \(|K_s|<4.5,\ |sK_{ss}|<10\), using
\(e^{-u}|1-2u|\le1,\ e^{-u}|4u^2-6u|\le2\) by differentiation.
In particular
\[
 |\partial_r^2 K|\le y(13.5r+10/r)/(1-r^2)^{5/2}.
\]

The second width derivative of the arc pairing with the fixed
tripod arc is half a difference of two row values, as in JWP1.
After two rate derivatives its magnitude is bounded by the last
display. The linear width terms at \(b\) sum to zero. Taylor's
factor \(1/2\) cancels the 2 in the cross term. Averaging \(y\)
on each panel costs at most \(w\), by the conditional mean of
\(t\) on the last panel. Thus
\[
 X_r''(q)\ge -Vw(13.5d+10/.9025)/(1-d^2)^{5/2}.
\]
The integrable row bound justifies differentiation on the compact
band. Multiply this curvature allowance by the squared knot spacing
divided by eight for the maximum loss below the knot reserve.
The replay checks (1) on every intervening interval.

## PMT2. A finite test on arbitrary measurable profiles

Let \(q\) now be the conditional mean of \(p\) on these panels
\(I_k\), \(\Delta=p-q\), with \(V\) as above. Write \(H_n\) for
the probabilists' Hermite polynomial divided by \(\sqrt{n!}\).
Use just the signed vector moments
\[
 R_N(d)=\frac1{\sqrt{1-d^2}}\sum_{k=1}^L\sum_{n=0}^N d^n
     \left|\int_{I_k}H_n(\sqrt2 y)\Delta(t)\,d\nu(t)\right|^2.
\]
The following implication holds separately in each row, for every
\(E>0\), simultaneously at all rates shown.
\[
           R_N(d)\le \epsilon V
           \quad\Longrightarrow\quad X_r(p)<-.001 E .             \tag{2}
\]

| \(L\) | Rates | \(d\) | \(N\) | \(\epsilon\) |
| ---: | --- | ---: | ---: | ---: |
| 8 | \([.9025,.926]\) | .926 | 480 | \(3\cdot10^{-10}\) |
| 8 | \([.9025,.93]\) | .93 | 560 | \(10^{-12}\) |
| 4 | \([.9025,.95]\) | .95 | 700 | \(3\cdot10^{-10}\) |

No measurement of \(E\) is needed to apply the test. For instance
take \(N+2\) disjoint intervals of positive mass inside one panel.
A nonzero linear combination of their indicators annihilates all
\(N+1\) probes by dimension. Normalize its supremum to one, multiply
by \((1,-1,0)/3\) and add \(b\). Then \(V=R_N=0\) and \(E>0\).
The integrated absolute discrepancy of JWP2 is positive. Its bound
alone cannot give this exclusion. The same construction allows
perturbations of any interior step profile.

### Ray norms and the missing angular cost

Use the positive semidefinite planar Mehler kernel relative to
Gaussian measure and denote its energy norm by \(\|\cdot\|_r\).
Functions represent measures against Gaussian measure. This norm
also applies to finite signed measures on rays with finite diagonal
trace, by the Hermite feature expansion or Gaussian factorization.
For vectors sum the squared norms. The kernel between two points
of radii \(\sqrt2 y,\sqrt2 v\) is largest on the same ray, where it is
\[
 M_r(y,v)=\frac{\exp((2ryv-r^2(y^2+v^2))/(1-r^2))}{1-r^2}
 =\frac{\sum_{n\ge0}r^nH_n(\sqrt2 y)H_n(\sqrt2 v)}{\sqrt{1-r^2}} .
\]
The second identity is the one-dimensional Mehler formula. In
particular ray energies are increasing in \(r\). With
\(\alpha=(1-d)/(1+d)\) put
\[
 C=\frac{\sqrt{\pi/\alpha}+1/\alpha}{1-d^2}.
\]
Then \(\int M_d(y,y)d\nu/h\le C<520\), by integrating
\(2\max(1,y)e^{-\alpha y^2}/(1-d^2)\).
The angular integral of \(|f_{p,i}-f_{b,i}|\) is \(|z_i|\).
Cauchy–Schwarz against the diagonal gives
\[
   \|f_p-f_b\|_r\le\sqrt{CE},\qquad \|f_q-f_b\|_r\le\sqrt{CV}.
\]

On panel \(k\) put the signed mass \(\Delta_i\,d\nu\) on the
endpoint ray of angle \(\pi q_{ki}\) for each label \(i\). Write
\(R=R_\infty(d)\). The sum of the squared ray norms is at most
\(R\). By [the endpoint comparison in RHT5](THREE_CELL_RADIAL_HEAD_TRANSFER.md),
\[
 X_r(p)-X_r(q)\le\sum_{ki}\int_{I_k}\Delta_i(t)
       [P_r(f_{p,i}+f_{q,i})](\sqrt{2t},\pi q_{ki})\,d\nu .
\]
Indeed both smoothed indicators decrease in absolute angle, so
replacing their values on the changed arc by the reference endpoint
value gives an upper bound for both signs of the change.

Subtract \(2f_b\) in the pairing. The resulting terms cost at most
\(\sqrt{L R C}(\sqrt E+\sqrt V)\) by Cauchy–Schwarz. For the two
copies of \(f_b\), first subtract their evaluations at angle
\(\pi/3\), allowed by \(\sum_i\Delta_i=0\). Rotate the reference
arc instead of moving the ray. Its symmetric difference with the
rotated arc has angular mass at most \(|q_{ki}-1/3|\) at every
radius. Its squared norm is at most \(C|q_{ki}-1/3|^2\).
Consequently
\[
 X_r(p)\le-\eta V+\sqrt{L C R}(\sqrt E+3\sqrt V).                \tag{3}
\]
This holds with any balanced step reference obeying (1), including
\(q=b\). Use the smaller applicable margin on overlapping intervals
when needed.

### Removing the unknown energy from the hypothesis

Let \(Q_r(p)\) denote the squared norm of the radial function
\(p-b\) in the planar Mehler kernel. Angular averaging is a
contraction in that norm, since rotations act isometrically.
The radial projection of the sum of the signed rays represents
\(p-q\). Also \(Q_r(q)\le V\) by ordinary Gaussian contraction.
By [SD2](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md), the radial
variance term of [DV2](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
and [DP3](THREE_CELL_DISK_POLYNOMIAL.md),
\[
 X_r(p)\le Q_r(p)-.5E,\qquad
 \sqrt{Q_r(p)}\le\sqrt V+\sqrt{LR}.                               \tag{4}
\]
Only the pointwise lower bound for \(D_*\) at .9025 is used
from DP3. Monotonicity in SD2 extends it past .92 through .95.
In detail, subtracting the radial variance from the diagonal
replaces \(\int |z|^2d\nu\) by \(Q_r(p)\), and discarding the
other variances gives the first inequality.

For the tail, the change to \(y\) and Hermite orthogonality give
\[
 \int H_n(\sqrt2 y)^2d\nu/h\le
      2\sqrt\pi(1+\sqrt{n+1/2}).
\]
Indeed extend the integral against \((1+|y|)e^{-y^2}\) to the
line and use Cauchy–Schwarz and the Hermite three-term recurrence
for the second moment. Apply this bound separately on each panel
and use \(\int h|\Delta|^2d\nu\le2(E+V)\). Jensen's inequality
for the geometric tail gives
\[
 R\le R_N(d)+\tau(E+V),\qquad
 \tau=4\sqrt{\pi/(1-d^2)}\frac{d^{N+1}}{1-d}
       (1+\sqrt{N+3/2+d/(1-d)})<4\cdot10^{-12}.
\]
Suppose \(X_r(p)\ge-.001E\) under the test. Then
\(.499 E\le(\sqrt V+\sqrt{L R})^2\). If \(E\ge2.1V\), division
by \(E+V\) contradicts
\[
 .499\cdot2.1/3.1>
       (1/\sqrt{3.1}+\sqrt{L(\epsilon+\tau)})^2.
\]
Thus \(V>0,\ E<2.1V\). In (3) the cost per unit \(V\) is at most
\(\sqrt{LC(\epsilon+3.1\tau)}(\sqrt{2.1}+3)<\eta-.0021\)
using the actual tail in each row. This proves (2).

In particular, at .92 the test rules out
[SH2 row 16](THREE_CELL_SPECTRAL_HEADS.md#the-remaining-degrees)
under the SH2 lower bound \(D>1.68\cdot10^{-7}\).
Indeed the DP3 upper bound \(D\le8E+10^{-9}\) gives \(D<9E\).
Thus the row objective with allowance satisfies
\[
 J+.00014D\le X_{.92}/(.92\cdot.08)+.00028D<0.
\]
The moment test is a sufficient condition. No claim is made that
a general profile passes it.

## PMT3. Uniform reduction to a finite-dimensional price

Here is a way to dispense with any small residual hypothesis.
Fix a closed rate band inside \([.9025,.95]\) with top \(d\).
The following two existence statements are equivalent.

1. For some \(c>0\), every balanced measurable profile satisfies
   \(X_r(p)\le-cE\) throughout the band.
2. On some finite partition as specified below, for some \(\lambda>0\)
   satisfying (7), every balanced step profile satisfies
   \[
                         X_r(q)\le-\lambda Q_r(q) .               \tag{5}
   \]

The radial price in (5) uses the **same pair law** as the gain.
In a polar dual it just multiplies the centered frequency-zero
kernel by \(1+\lambda\). This avoids demanding a fixed margin
per unit of unweighted width variance on very small radii.
The reduction concerns a uniform quantitative aligned bound,
which is sufficient for the width exclusion. Strict optimality
of actual partitions alone need not imply that stronger bound.

### Constants for any chosen mesh

Use two end panels \(T=\{y<a\}\cup\{y>A\}\), with \(0<a<1<A\).
Partition the intervening compact interval into finitely many
panels of lengths at most \(\delta\) in \(y\). Use \(C\) from
PMT2 and set
\[
 \begin{split}
 b_T^2&=\int_T d\nu/h,\qquad C_T=\int_T M_d(y,y)d\nu/h,\\
 B(y)^2&=M_d(y,y)\left(\frac{2d}{1-d^2}+
              \frac{4d^2 y^2}{(1+d)^2}\right),\\
 M&=\sqrt{1+\delta/a}+6 b_T,\\
 \sigma&=\sqrt{C_T}+\delta\sqrt{\int_{T^c} B(y+\delta)^2d\nu/h}+6 b_T\sqrt C,\\
 \omega&=\frac{9d}{\sqrt{1-d^2}}
   \left(\frac{\delta}{a}M
         +b_T\sqrt{\int y^2d\nu/h}
         +6 b_T M\sqrt{\int y^2d\nu/h^2}\right),\\
 \xi&=\sigma\sqrt C(1+M)+\omega .
 \end{split}                                                     \tag{6}
\]
All square roots are nonnegative. The finite test requires
\[
         \sigma<1/\sqrt2,\qquad
         \xi<\lambda(1/\sqrt2-\sigma)^2.                         \tag{7}
\]
All these quantities can be bounded before choosing any widths.
As \(a\downarrow0,\ A\uparrow\infty\), both end integrals tend
to zero. After choosing the ends, take \(\delta\) small enough.
Thus \(\sigma,\xi\) can be made arbitrarily small with \(M\)
arbitrarily close to one. The local
derivative integral remains bounded even as the compact interval
grows for \(0<\delta\le1\), since after including the Gaussian
density its exponent is \(-\alpha y^2+O(y+1)\).

### Preserving balance without charging the end panels

Given \(p\), define \(q_0\) by its conditional means in the middle
and by \(b\) on the two ends. Define \(m=\int_T z\,d\nu\),
\(\rho=\min(1,3|m|)\), and
\[
             q=b+(1-\rho)(q_0-b+m).
\]
Its mean is \(b\). Each component is nonnegative since
\(\rho/3\ge(1-\rho)|m|\), and the sum is one.
We have \(|m|\le b_T\sqrt E\) and
\(|q-q_0|\le4|m|\le6b_T\sqrt E\) pointwise.
On middle panels the ratio of maximum to minimum \(h\) is at
most \(1+\delta/a\). Jensen's inequality therefore gives
\(\|q_0-b\|_{L^2(h\,d\nu)}\le\sqrt{1+\delta/a}\sqrt E\)
and \(\|q-b\|_{L^2(h\,d\nu)}\le M\sqrt E\).

Let \(\mu_i\) place \((p_i-q_i)d\nu\) on the corresponding panel
rays of \(q\), summed over the panels. Then
\[
       \|\mu\|_r\le\sigma\sqrt E,\qquad
       \sqrt{Q_r(p)}\le\sqrt{Q_r(q)}+\sigma\sqrt E.               \tag{8}
\]
To see this, split the masses into \(p-q_0\) and \(q_0-q\).
The end part of the former costs \(\sqrt{C_T E}\) by the diagonal
trace, and the latter costs at most \(6 b_T\sqrt{CE}\).
In the middle, each ray is fixed on its panel. The feature vector
\(\phi_r(y)\) of the kernel on a ray has a derivative with squared
norm \(\|\phi_r'(y)\|^2=\partial_y\partial_v M_r(y,v)|_{v=y}\),
bounded by \(B(y)^2\) by differentiation. Equivalently use the
mixed derivative to bound the norm of feature differences. The
integral of \(p_i-q_{0,i}\) times this feature is the integral of
\(z_i\) times the feature minus its panel mean. This centered
feature at \(y\) has norm at most \(\delta B(y+\delta)\). Sum using the triangle
inequality for the vector of three measures and
Cauchy–Schwarz against \(h\,d\nu\). Angular averaging gives
the second bound in (8).

For the endpoint comparison, the two differences from \(f_b\)
now cost at most \(\sigma\sqrt C(1+M)E\). To handle the two
copies of \(f_b\), put
\[
 G(y,u)=2\big([P_rf_{b,1}](\sqrt2 y,\pi u)
                    -[P_rf_{b,1}](\sqrt2 y,\pi/3)\big).
\]
By the bound for \(K_s\) in PMT1 and the angular endpoint
derivative (a difference of row values for \(G\)),
\[
 |\partial_yG(y,u)|\le 9d|u-1/3|/\sqrt{1-d^2}.
\]
Also \(G(0,u)=0\). For the \(p-q_0\) term in the middle, pair \(z_i\) with the panel
centering of \(G(y,q_i)\), as for the feature above. Its total
cost divided by \(9d/\sqrt{1-d^2}\) is at most
\[
 \delta\int_{T^c}|z||q-b|d\nu
 \le (\delta/a)M E .
\]
On the ends \(q-b=(1-\rho)m\). Bound the end pairing by
\(|m|\int_T y|z|d\nu\) in the same units. The correction \(q_0-q\)
costs at most \(6 b_T\sqrt E\int y|q-b|d\nu\), which is at most
\(6b_T M E\sqrt{\int y^2d\nu/h^2}\) since \(h\le1\).
Together these bounds give
\[
                        X_r(p)\le X_r(q)+\xi E .                 \tag{9}
\]

### The remaining finite obligation

Assume (5) and (7). By strictness in (7) take a small \(c>0\)
such that \(\sqrt{.5-c}>\sigma\) and
\(\xi+c<\lambda(\sqrt{.5-c}-\sigma)^2\).
A profile with \(E>0,\ X_r(p)\ge-cE\) would satisfy
\(Q_r(q)\ge(\sqrt{.5-c}-\sigma)^2 E\) by (4) and (8).
Then (5) and (9) give a contradiction. Conversely, if the
uniform quantitative bound holds, \(Q_r(q)\le C\int h|q-b|^2d\nu\)
by the diagonal trace. Thus \(\lambda=c/C\) works on every mesh.
Choose one fine enough for (7).

This separates two issues. The error in replacing an arbitrary
measurable profile by a balanced step profile can be made uniformly
small **relative to its energy**, even when the profile varies
on arbitrarily short scales. The unresolved part is the sign of
the finite-dimensional objective on the resulting mesh. PMT1
supplies (5) on its own meshes since \(Q_r(q)\le V\), but those
meshes do not establish (7). No unrestricted rate extension follows.

### An explicit sufficient target for the entire band

The present constants give a large finite problem. Take
\(a=10^{-18}, A=48,\ \delta=2\cdot10^{-7}\). Between \(a\)
and 1 multiply successive endpoints by \(1+\delta\), clipping
at 1. From 1 to 48 use step \(\delta\). Include both end panels.
There are fewer than 443 million panels. On this mesh it would
suffice to prove, for every balanced step triple,
\[
 X_r(q)+.006Q_r(q)\le0,\qquad
 r=.9025+j/8000,\quad j=0,\ldots,380.                            \tag{10}
\]
This is an open target, far beyond direct enumeration with the
current pair checker.

Indeed each middle panel has length at most \(\delta\) times
its minimum \(h\), so use \(\delta\) in place of \(\delta/a\)
in (6), both in \(M\) and in the centered endpoint estimate.
The replay bounds \(\sigma<.00004,\ \xi<.0018\), giving (7)
for \(\lambda=.004\). For clarity the integral bounds used are
\[
 b_T^2\le2a+e^{-A^2},\qquad C_T\le
 \frac{2a+e^{-\alpha A^2}/\alpha}{1-d^2},\qquad
 \int y^2 M_d(y,y)d\nu/h\le
 \frac{\sqrt\pi/(2\alpha^{3/2})+1/\alpha^2}{1-d^2}.
\]
Use \(C<520\), \(M_d(y+\delta,y+\delta)\le
e^{2A\delta+\delta^2} M_d(y,y)\) on the middle,
\(4d^2/(1+d)^2\le1\) and
\((y+\delta)^2\le1.01y^2+101\delta^2\).
Both square roots of integrals in \(\omega\) are at most two
since \(y^2/h^2\le1+y^2\).

At the knots combine (10) with (4), giving (4) weight
\(.002/1.006\). This gives \(X_r(q)+.004Q_r(q)\) an upper
bound of \(-(.5\cdot.002/1.006)\int h|q-b|^2d\nu\).
The added radial term is convex in the rate. In the proof of
PMT1 replace \(wV\) by \(\int y|q-b|^2d\nu\), at most
\(49\int h|q-b|^2d\nu\) by the conditional last-panel mean
of \(t\), which is \(48^2+1\). The replay verifies that the
curvature loss is strictly smaller than the knot reserve.
This gives (5) throughout the band if (10) holds. The same
calculation through \(j=140\) targets .92 alone.

## Replay

From this directory with Python 3.12 and python-flint 0.9.0,
assertions enabled, run

~~~sh
python3 check_three_cell_panel_moment_transfer.py --workers 5
~~~

The directed replay checks PMT1 and the numerical implications of
PMT2, plus the mesh and curvature allowances for (10). The replay does not solve (5) on a mesh
satisfying (7).
