# One reflection forces the regular three-cell partition

Let \(A\) be a balanced ordinary planar global maximizer of Gaussian
noise stability at \(0<r<1\). Suppose reflection in some line through
the origin exchanges two of its cells and preserves the third, up to
null sets. Then **\(A\) is the centered regular tripod** up to
orthogonal maps, permutations and null sets. In particular there is
no hypothesis on the slope, price, ends or junctions.

The [unrestricted lower interval](THREE_CELL_REFINED_WIDTHS.md)
suffices through .9335. We prove the assertion for \(.93\le r<1\)
using the graph equation. The new point is that the slope missing
from a proposed upper barrier on the interval from the junction to
the observation has a definite cost. If this cost is small, the
height at the observation makes the opposite arm contribute enough
by itself. The same argument with signs reversed gives a lower
barrier. It works even when the supremum of the slope occurs only
at infinity.

## RE1. A comparison that retains the intervening slopes

Use [RF1–RF3 and the global slope bounds](THREE_CELL_REFLECTION_REDUCTION.md).
Orient coordinates so label 3 lies above \(h(|u|)\), and labels 1
and 2 occupy the remaining right and left half-planes, respectively.
The function \(h\) is analytic on \([0,\infty)\) and has positive
bounded derivative. Write \(\phi,\Phi\) for the standard normal density
and distribution, and set
\[
 \sigma=\sqrt{1-r^2},\quad H(x)=h(\sigma x)/\sigma,\quad
 Y(x)=H(x)-H(0),\quad m=Y',\quad t=(1-r)H(0).
\]
For \(x,s\ge0\), use \(z=rx,\ A_x=rY(x)-t\), and define
\[
 A_\pm(x,s)=\phi(s\mp z)\phi(Y(s)-A_x),\quad
 K=2A_+-A_-,\quad I=\int_0^\infty A_-\,ds,\quad
 D=\int_0^\infty K\,ds+2I .
\]
Then \(K>0\). In [SB3 (2)](THREE_CELL_REFLECTED_SLOPE_BARRIER.md)
the exact equation is
\[
 Dm(x)=\int K m(s)\,ds+J,\qquad
 J=\phi(z)\Phi(-A_x)=P R(A_x),\quad P=\phi(z)\phi(A_x),
\]
where
\[
 R(a)=\frac{\Phi(-a)}{\phi(a)}
     =\int_0^\infty e^{-a v-v^2/2}\,dv .
\]
Thus \(R\) is decreasing, convex and log-convex, the last by Hölder.

For any constant \(b\), each of the following pointwise tests
on the entire half-line suffices for the corresponding bound.
\[
\begin{array}{ll}
 2b I+\int K(b-m(s))_+ds\ge J &\Longrightarrow m\le b,\\
 J+\int K(m(s)-b)_+ds\ge 2b I &\Longrightarrow m\ge b .
\end{array}                                                     \tag{1}
\]
Indeed the respective violations \(v=(m-b)_+\) and \(v=(b-m)_+\)
satisfy \(Dv\le\int K v(s)\,ds\) by subtraction. Multiply by
\(\exp[-\sigma^2(x^2+H(x)^2)/2]\) and integrate. This weight makes
\(K\) symmetric by Gaussian detailed balance. The integrals are finite
since \(m\) and the row integrals are bounded. Cancellation gives
zero integral of the weighted \(2Iv\), so positivity of \(I\) and
continuity give \(v=0\).

Balance and monotonicity imply \(\Phi(h(0))\le2/3\), hence
\(h(0)\le.431\) and \(t\le.085\). On \(0\le s\le x\),
\[
 \frac{K(x,s)}{P}
 \ge \exp\left(zs-s^2/2 + A_xY(s)-Y(s)^2/2\right)
 \ge \exp\left(.43Y(s)^2-.085Y(s)\right)>.99 .                 \tag{2}
\]
Here \(K\ge A_+\) and \(0\le Y(s)\le Y(x)\). In particular the
integrals on the two lines of (1) dominate \(.99P\) times
\((bx-Y(x))_+\) and \((Y(x)-bx)_+\), respectively. Using a
pointwise test of \(2bI\) against \(J\) alone would lose both terms.

## RE2. The upper slope bound

Suppose \(M=\sup m\ge.735\). Choose \(b=.999M>.734=k_0\),
\(y=bz\) and \(d=(bx-Y(x))_+\). Then
\(A_x\ge(y-d)_+-.085\), since \(r\le1\) and \(Y\ge0\).
For \(p=Ms\), the inequality \(0\le Y(s)\le p\) gives
\[
\begin{split}
 \frac{2bI}{P}
 &=\frac{2b}{M}\int_0^\infty
 e^{-zp/M-p^2/(2M^2)+A_xY(p/M)-Y(p/M)^2/2}\,dp\\
 &\ge1.998\int_0^\infty
 e^{-(yp+p^2/2)/k_0^2-.085p-p^2/2}\,dp
 =F(y).
\end{split}
\]
With \(B=1/k_0^2,\ C=\sqrt{1+B},\ T=.085\), we have for all \(y\ge0\)
\[
 F(y)=\frac{1.998}{C}R((By+T)/C)
      >\max\{R(y-T),\,R(-T)-.99y\}.                             \tag{3}
\]
For \(0\le y\le6\) evaluate the left side at the right endpoint
and both right sides at the left endpoint of each interval of
length .01. All three functions decrease. For \(y\ge6\) the
second comparison is immediate. The bounds
\(u/(1+u^2)<R(u)<1/u\) for \(u>0\) follow by integrating
the Gaussian tail by parts. The first comparison then follows from
\[
 1.998(By+T)(y-T)-(By+T)^2-C^2>0,
\]
a quadratic positive and increasing from 6. The scalar checks below
use directed arithmetic.

On \(0\le d\le y\) the convex function
\(R(y-d-T)-.99d\) has maximum at an endpoint. Beyond \(y\)
the expression \(R((y-d)_+-T)-.99d\) decreases. Hence (3) gives
\(F(y)+.99d>R(A_x)\). Equations (1) and (2) give \(m\le.999M\),
a contradiction. We have proved \(\sup m<.735\).

## RE3. The lower slope bound and rigidity

Now \(t\ge-.04\). To see this, compare with the balanced affine
graph of slope .735. Its intercept exceeds \(-.2\). Indeed the
[balance derivative](THREE_CELL_REFLECTED_AFFINE_WEDGE_COMPARISON.md#balance-and-the-stability-derivative)
has magnitude at most \(\sqrt{2/\pi}/\sqrt{1+c^2}+.1<1\)
at slope \(c\ge1/\sqrt3\) until the intercept first reaches
\(-.2\). It starts at zero at \(1/\sqrt3\), and
\(.735-1/\sqrt3<.16\). Since the actual graph has slope at
most .735, its intercept cannot be lower than this balanced one.
Use \((1-r)/\sigma\le\sqrt{.07/1.93}\).

Let \(b=.42,\ d=(Y(x)-bx)_+\), and \(a=bz+.04\). Then
\(A_x\le a+d\) and \(A_x\le.735z+.04\). Thus
\[
 \frac{I}{P}
 =\int_0^\infty e^{-zs-s^2/2+A_xY(s)-Y(s)^2/2}\,ds
 \le R((1-.735^2)z-.735(.04))\le R(bz-.03).
\]
Log-convexity implies \(R(v-.03)/R(v+.04)\) is nonincreasing
for \(v\ge0\), and \(2bR(-.03)<R(.04)\). Also
\(R'(.04)=.04 R(.04)-1>-.99\). By convexity,
\[
  2bI/P < R(a)\le R(a+d)+.99d\le R(A_x)+.99d .
\]
This proves the second test of (1) using (2). Therefore
\[
          .42\le h'(u)<.735\qquad (u\ge0).
\]
The entire range lies within .16 of \(1/\sqrt3\). The
[finite slope criterion SB1](THREE_CELL_REFLECTED_SLOPE_BARRIER.md)
applies, proving exact rigidity.

## RE4. Consequences for a possible counterexample

Every nonsimplex maximizer has **trivial orthogonal symmetry up to
relabeling on its active plane**. Indeed the three Gaussian first
moments span that plane by [full rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md).
An orthogonal map preserving the labels is therefore the identity.
One exchanging two labels has square the identity and fixes the
nonzero moment of the remaining label, so it is a reflection.
RE1–RE3 exclude this case. A three-cycle forces the three masses on
almost every centered circle to agree. The
[circular-balance comparison](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments)
then forces the simplex. By dimension reduction this restriction
applies on the active plane in every dimension \(d\ge2\). A symmetry
acting only on unused coordinates is unrestricted.

If an affine line separates two labels, the
[analytic junction criterion AE3](THREE_CELL_SEPARATED_ANALYTIC_ENDS.md)
now leaves only an even-order departure of one arm at the junction
and a positive derivative of the other for a nonsimplex maximizer.
In particular the latter arm must have an interior extremum at
the junction height of the type specified in AE3. Neither existence
of a separating line nor exclusion of that exceptional geometry
is assumed in the reflection result. The [common-level comparison CL1–CL3](THREE_CELL_SEPARATED_COMMON_LEVEL.md)
excludes that geometry and completes the separated case.

## Replay

Run the [scalar checker](check_three_cell_reflected_slope_enclosure.py)
with Python and python-flint, keeping assertions enabled.

    python3 research/plurality-stability/check_three_cell_reflected_slope_enclosure.py

This checks (2), (3), the intercept estimates and the numerical
comparisons for RE3. The sign tests, graph reduction and inherited
SB1 contraction are analytic inputs. The SB1 scalar and integral
checks have their own [replay instructions](THREE_CELL_REFLECTED_SLOPE_BARRIER.md).
These are internal arguments and computations.
