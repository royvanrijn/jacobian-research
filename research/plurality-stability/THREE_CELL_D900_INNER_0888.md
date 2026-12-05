# Inner D900 comparison at \(111/125\)

For every nonconstant balanced width profile with fixed D900 moment
\(\lVert\beta_{900}\rVert\le.0259\), the independently centered arc
stability is strictly below the simplex value at \(r=.888\).
The strict comparison holds throughout \([.884,.888]\) when
\(\lVert\beta_{900}\rVert\le.0259\). D900 is the same physical degree-48
Laguerre probe at every tested rate.
[Physical D900 probe and radial comparison](THREE_CELL_D875_D900_ADVERSE_OVERLAP.md)

The late small-moment proof uses the sharp diagonal row at \(.884\), with
\(c=.89891\), \(\tau=.64\) and a directed tail below .000132571 at
\(.888\). The radial comparison therefore bounds the entire
small-ball band. The angular comparison uses three closed rate
subintervals and one rational price. A zero moment with nonconstant
widths is strictly covered by \(c<1\) in the exact relative comparison.

The earlier small-moment proof uses 13 closed panels of length \(1/4000\)
and three rational mode-resolved prices. Their verified relative reserves
are at least .032 on \([.884,.885]\), .0289 on \([.885,.886]\), and
.0131 on \([.886,.88725]\).

For \([.884,.88725]\), adaptive radial costs and angular prices
cover the adjoining moment annulus \(.006\le\lVert\beta_{900}\rVert\le.008\).
The first rate group \([.884,.885]\) reaches .0085. The certified
relative reserves on the three rate groups are at least
.00619, .00313, and .00245 respectively. Together with the earlier
small-moment proof and the late ball, this covers the whole band
at moment norm at most .008.

At \(.888\), the adaptive radial row costs and angular prices give
the following certified deficits in units of \(\lVert\beta_{900}\rVert^2\).

| Moment annulus | Relative reserve |
| --- | ---: |
| \([.008,.012]\) | .044 |
| \([.0115,.019]\) | .0126 |
| \([.0174,.0195]\) | .022 |
| \([.0192,.0215]\) | .0119 |
| \([.0212,.023]\) | .0078 |
| \([.0226,.0244]\) | .0068 |
| \([.0236,.02485]\) | .0082 |
| \([.024,.0253]\) | .0014 |
| \([.024,.02548]\) | .0042 |
| \([.0253,.0259]\) | .00019 |

All radial and angular calculations are directed. The annuli and
small moment ball cover \([0,.0259]\) at the point \(.888\).
## Joining the inner region using the same profile at three rates

For a fixed balanced width profile \(p\), use one centered arc
of width \(p_i(t)\) for each label and keep its direction fixed
as the rate varies. These are three indicators with Gaussian
means \(1/3\), even if the arcs of different labels overlap.
Their summed stability is the aligned-arc envelope
\(B_r(p)=1/3+\sum_{j\ge1}W_jr^j\), with \(W_j\ge0\).
Ordinary circular rearrangement bounds the stability of an
actual partition with these widths by \(B_r(p)\).

Suppose some rate in \([.884,.888]\) is adverse, meaning
\(B_r(p)\ge S_r(T)\). Set \(z=p-p_*\), \(R=\sqrt{2t}\),
\(b=|\beta_{900}|\), and use the sharp lower row \(D_{.884}\).
The directed radial bound, for the same profile and the
whole interval, implies
\[
  \int D_{.884}|z|^2\,d\nu
       \le \frac{.64}{1-.89891}b^2 .
\]
On \(0\le t\le12.5\) the directed upper row ratio
\(R/D_{.884}\) gives \(\int R|z|^2\,d\nu\le35b^2\) on this core.
The complementary contribution is at most \(.000013\) by
\(|z|^2\le2/3\) and the upper incomplete gamma integral.
On the same core \(t\le(5/2)R\), and the elementary exponential
tail contributes at most \(.000034\) to \(\int t|z|^2\,d\nu\).
These estimates require only adverse gain at one rate and
remain valid for the fixed profile across every join.

The first Hermite coefficient for label \(i\) in its center
direction is \(\int R\sin(\pi p_i)d\nu/\pi\). Its reference
value is \(m_1=\sqrt3\,\mathbb E R/(2\pi)\).
The coefficient in the unit quadratic angular direction
\(t\cos(2\theta)\) about the label center is
\(\int t\sin(2\pi p_i)d\nu/(2\pi)\), with reference
\(m_2=\sqrt3/(4\pi)\). In each case use
\(m^2\ge m_j^2+2m_j(m-m_j)\) and Taylor's formula for the
sine with its bounded second derivative. The linear part
cancels after summing labels, since \(\sum_i z_i(t)=0\).
This gives
\[
 W_1\ge\frac9{8\pi}-\sqrt{3\pi/8}\int R|z|^2\,d\nu,\qquad
 W_2\ge\frac9{16\pi^2}-\frac{\sqrt3}{2}\int t|z|^2\,d\nu .
\]
The second lower bound uses only the angular component of
degree two, so no sign assumption on the radial component
is needed. The checker uses rational lower bounds \(L_1,L_2\)
for these weights at the upper moment radius of each cell.

In \(x=\log r\), the function
\[
 G(x)=r^{-5}\big(B_r(p)-1/3-L_1r-L_2r^2\big)
\]
is convex. It is a nonnegative sum of the exponentials
\(e^{(j-5)x}\) after subtracting the two coefficient floors.
The second derivative of the transformed simplex equals
\[
 r^{-5}\left[
    r^2 S_r''(T)-9r S_r'(T)+25(S_r(T)-1/3)
                         -16 L_1r-9 L_2r^2
       \right].
\]
Given upper bound \(K\) for this derivative on \([a,c]\)
and absolute endpoint reserves \(A_a,A_c\) for the same
profile, the strictly sufficient chord comparison is
\[
    \left(\sqrt{A_a/a^5}+\sqrt{A_c/c^5}\right)^2
                  > \frac K2\,[\log(c/a)]^2 .
\]
To see this, compare the convex arc function to its chord
and the transformed simplex to its chord minus
\(K\theta(1-\theta)[\log(c/a)]^2/2\),
where \(\theta=\log(r/a)/\log(c/a)\).
Divide the endpoint reserve interpolation by
\(\theta(1-\theta)\) and minimize over \(0<\theta<1\).
The resulting minimum is the displayed squared sum.

The additional directed point prices at \(.884\) and
\(.886\) are stored with the \(.888\) witnesses. Partition
\([.008,.0259]\) by all successive annulus cuts, take
the largest available relative reserve at each endpoint
times the squared lower radius, and apply the logarithmic
chord on \([.884,.886]\) and \([.886,.888]\).
The positive scaled chord surpluses exceed \(1.82\cdot10^{-5}\)
and \(1.85\cdot10^{-6}\), respectively. This contradicts
adverse gain anywhere in the inner region. The larger
moment region still requires the separate exterior
comparison.

At the left endpoint \(.884\), additional directed prices give
relative reserves \(.02695\) on \([.025,.0285]\) and
\(.00974\) on \([.0283,.0312]\) in the D900 norm. These can be
used in exterior joins on the matching moment cells.

## A joint three-degree curvature estimate for exterior joins

A stronger comparison bounds the curvature of the transformed
deficit itself. In addition to the first two Hermite bounds,
keep the unit degree-three direction
\(R(R^2-4)\cos\theta/\sqrt8\) about each arc center. Its
reference projection is \(-\sqrt3\,\mathbb E R/(2\pi\sqrt8)\).
The sum of the signed changes in the sines
\(\sin(\pi p_i)-\sin(\pi/3)\) is nonpositive by concavity
and the pointwise cancellation of their linear parts.
Hence the region \(R^2\ge4\) contributes nonpositively to
the sum of changes in the projections. On \(R^2<4\) use the
same Taylor error as for \(W_1\) above. Supporting the
squared coefficient at the negative reference value gives an error
coefficient \(\sqrt{3\pi/2}/16\). The checker uses the larger
coefficient \(\sqrt{3\pi}/8\), yielding
\[
  W_3\ge \frac9{64\pi}-
   \frac{\sqrt{3\pi}}8\int R(4-R^2)_+|z|^2\,d\nu .
\]

Use \(r^{-4}(S_r(T)-B_r(p))\) as a function of \(\log r\).
The second derivative of its arc term has nonnegative
contributions from every degree. Retain the three lowest
with factors \(9r,4r^2,r^3\) before division by \(r^4\).
The combined error is a single integral weighted by
\[
  L_r(R)=9r\sqrt{3\pi/8}\,R
       +4r^2(\sqrt3/2)t
       +r^3(\sqrt{3\pi}/8)R(4-R^2)_+ .
\]
Thus one can bound the error by
\(\sup_{t\le29/4}(L_r/D_{.884})\cdot .64b^2/(1-.89891)\)
plus the elementary two-term tail from \(t>29/4\) with
\(|z|^2\le2/3\).
The directed function \(\texttt{joint\_logarithmic\_curvature}\)
does this on 64 rate panels, then subtracts the three
reference coefficients from the transformed simplex curvature.
This preserves the common width budget instead of giving each
of the three errors its own radial extremizer.

With the resulting upper curvature \(K_4\), the same
quadratic interpolation of the transformed deficit proves
the exterior comparison whenever
\[
 \left(\sqrt{A_a/a^4}+\sqrt{A_c/c^4}\right)^2
                  > \frac{K_4}2 [\log(c/a)]^2 .
\]
For example, on \([.884,.888]\), with a left reserve
\(7.9\cdot10^{-6}\), the right reserves sufficient for
\(b\le.027,.032,.038\) are respectively
\(1.974\cdot10^{-6},2.358\cdot10^{-6},2.942\cdot10^{-6}\).
With zero left reserve the corresponding sufficient amounts
are \(17.986\cdot10^{-6},19.112\cdot10^{-6},20.715\cdot10^{-6}\).
The comparison is conditional on the verified endpoint
reserves. It can be imposed on any cell in the same moment
domain.

[Directed checker](check_three_cell_d900_inner_0888.py) ·
[Exact prices and scope](three_cell_d900_inner_0888.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_inner_0888.py --workers 4
