# A signed-strip slope bound at \(393/500\)

The relative endpoint reserve at \(393/500\) gives strict Gaussian
simplex optimality and uniqueness for balanced three-cell partitions
through
\[
                     \frac{393}{500}+\frac1{364000}.
\]
The comparison leaves relative reserve \(1/364000\) against the original
flat row throughout the added interval. It uses the two equal angular
strips in each label's aligned width defect to improve the relative
slope bound to \(90\).
[Endpoint reserve](THREE_CELL_PROFILE_REFLECTED_JOIN_786.md)
· [Original slope comparison and score-regret monotonicity](THREE_CELL_FIXED_ANCHOR_CONTINUATION_786.md)

Let \(r_0=393/500\), \(r_1=197/250\), \(d=1-r^2\), and
\(d_0=1-r_0^2\). Use \(t=|X|^2/2\), \(s=|Y|^2/2\),
\(x=\sqrt t\), \(y=\sqrt s\), and let \(B(p)\) be the original
left-row norm of the width defect. In the exact decomposition
\(X_r(p)=-2L_r+Q_r\), the derivative of the score regret \(L_r\)
is nonnegative at fixed physical widths. It suffices to bound \(Q'_r\).

## The two equal strips

The Mehler kernel and its derivative at fixed physical radii satisfy
\[
 \begin{aligned}
 M_r(c)&=d^{-1}\exp\left(\frac{2rxyc-r^2(x^2+y^2)}d\right),\\
 \partial_r M_r(c)&=M_r(1)e^{-w}(F-Gw),\\
 w&=\frac{2rxy}d(1-c),\\
 F&=\frac{2r}d+\frac{2xy}{(1+r)^2}-\frac{2r(x-y)^2}{d^2},
 \qquad G=\frac{1+r^2}{rd}.
 \end{aligned}
\]
Here \(c\) is the cosine of the angular separation. Write
\[
 N(F,G)=\max\!\left\{F,\,
 \begin{cases}
 -F,& F\le-G,\\
 G e^{-1-F/G},&F>-G .
 \end{cases}\right\}.
\]
This is the maximum of \(e^{-w}|F-Gw|\) over all \(w\ge0\), by
differentiating its negative branch. It bounds every same-side
pairing of the two width-defect strips after removing \(M_r(1)\).

For a fixed label and radius the aligned defect is a signed indicator
on two equal strips, with mirror alignment about the label's sector
center. Each positive-angle strip joins the reference half-angle
\(\pi/3\) to the current half-angle \(\pi p_i\). Parametrize the two
radii's strips by the independent uniform fractional distances
\(u,v\in[0,1]\) from their reference endpoints. The positive angles obey
\(\theta\in[\pi(1-u)/3,\ \pi-2\pi(1-u)/3]\) and the analogous
bound for \(\varphi\). The circular distance of \(\theta+\varphi\)
from zero is therefore at least \(\pi(2-u-v)/3\).
For this opposite-side pairing, put \(A=2rxy/d\). Then
\(w\ge (2A/9)(2-u-v)^2\) by
\(1-\cos z\ge2z^2/\pi^2\) on \([0,\pi]\).

The density of \(2-u-v\) on \([0,2]\) is bounded by the coordinate
itself. Integrating the exponential bound from this inequality
and using \(w e^{-w/2}\le2/e\) gives the opposite-side bound
\[
 C(F,G,A)=|F|\min\{1,9/(4A)\}
              +\frac{2G}{e}\min\{1,9/(2A)\}.
\]
The minima equal one at \(A=0\). There are equal numbers of
same-side and opposite-side terms, each with the same strip mass.
Thus their total absolute derivative is bounded by the original
angular defect masses times \(M_r(1)H\), where
\[
                    H=\frac{N+\min(N,C)}2.
\]
Using absolute derivative bounds also permits opposite signs of
the radial width defects.

## Schur bound and continuation

For the fixed physical row \(\omega(t)\) from \(B(p)\), put
\(a=(1-r)/(1+r)\), \(b=r/d\) and
\(h(y)^2=2y e^{-ay^2}/\omega(y^2)\).
The same symmetric Schur test as in the original comparison,
now with the derivative kernel, gives
\[
          \frac{Q'_r}{B(p)}
          \le \frac1d \sup_{x\ge0}
                 \int_0^\infty h(y)^2 H\,e^{-b(x-y)^2}\,dy .
\]
This applies in each label and hence to their sum.
Differentiation under the integral holds locally on compact
correlation intervals inside \((0,1)\): the differentiated
joint Gaussian density is bounded by a fixed polynomial times
an integrable Gaussian density, and the defect indicators are
bounded.

The checker partitions \(x/\sqrt{d_0}\) and \(y/\sqrt{d_0}\)
on \([0,14]\) into intervals of length \(1/80\). For the
source intervals below \(10\sqrt{d_0}\) it integrates an upper
bound on \(h^2\) using the positive core row polynomial. Above
that radius the row floor is \(11/25\). All pair bounds use
outward intervals, including the lower angular coefficient
in \(C\), and keep the Gaussian distance between both intervals.

For the unbounded source or observation ranges, write
\(c_1,b_1,d_1\) for the band upper bounds of
\(2r/d,2/(1+r)^2,2r/d^2\). The same-side bound satisfies
\[
 N\le c_1+b_1 y^2+b_1 y|x-y|+d_1(x-y)^2
\]
since \(2r/d\ge G/e\) throughout the band and
\(xy\le y^2+y|x-y|\). For the source exterior, bound
\(y^j h(y)^2\) by its upper value at the source cutoff
for \(j=0,1,2\), and integrate the remaining Gaussian
polynomial on the full real line. Beyond the last observation
interval, core sources are separated by \(4\sqrt{d_0}\);
use the decreasing separated Gaussian-polynomial bound for
the core and the same exterior estimate above \(10\sqrt{d_0}\).
This verifies \(Q'_r/B(p)<89.681522<90\) throughout
\([r_0,r_1]\).

Integrating the derivative and spending the certified
\(1/4000\) reserve gives
\(X_r(p)\le-(1/4000-90/364000)B(p)=-B(p)/364000\)
for \(r_0\le r\le r_0+1/364000\).
The equal-width angular equality case, planar dimension reduction,
and the balanced Gaussian-to-discrete transfer are as in the
original comparison.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_anchor_signed_strip_slope.py

[Directed slope checker](check_three_cell_anchor_signed_strip_slope.py)
