# Excluding symmetric minority islands in an ordinary exterior chart

Fix \(3/4\le r\le19/20\). An actual balanced planar
three-cell noise-stability maximizer cannot have a
stationary scalar exterior chart whose two distinct
minority labels occupy \([a,b]\) and \([-b,-a]\),
with \(0<a<b\), and whose background is the common
third label. This is the repeated ordinary order
\(0,1,0,2,0\) with reflection symmetry in the two islands.

Write \(\sigma=\sqrt{1-r^2}\), let
\(I=[a,b]\), \(-I=[-b,-a]\), and set
\[
  H(x)=2(T_r1_I)(x)+(T_r1_{-I})(x).
\]
At either finite endpoint of \(I\) its label and the
background tie, so \(H(a)=H(b)=1+\beta_I-\beta_0\).
The reflected ties likewise give
\(\beta_{-I}-\beta_0=\beta_I-\beta_0\).
Hence centered prices take the form
\((\beta_I,\beta_{-I},\beta_0)=(u,u,-2u)\).
Let \(K=1+3u\). In terms of \(S=S_r(T)\), where \(T\)
is the regular simplex, the actual-maximizer volume
support inequality (VV8), tested at the pure background
quota and at the two equal minority quota, gives
\[
 K_{\min}=\frac14+\frac34S+\frac{1-r}{2}\ \le K\le\
 1+\frac32\left(\frac12+\frac{\arcsin r}{\pi}
                             -S-\frac{1-r}{6}\right)=K_{\max}.
\]
For the lower bound write
\(1\ge S_r(A)-4u+2(1-r)/3\).
For the upper bound write
\(\frac12+\arcsin(r)/\pi\ge S_r(A)+2u+(1-r)/6\).
The two-label value follows from Borell. In both cases
\(S_r(A)\ge S_r(T)\).
[Price support (VV8)](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#strong-convexity-across-positive-masses)

Directed bounds give \(17/20<K_{\min}\) and
\(K_{\max}<23/20\) throughout the stated band.
To prove \(a<2\), suppose \(a\ge2\). Then
\[
 H(a)\le 2\Phi(-2/\sqrt{39})+\Phi(-2\sqrt7)<17/20.
\]
Indeed \((1-r)/\sigma\ge1/\sqrt{39}\),
\((1+r)/\sigma\ge\sqrt7\), and at \(x=a\)
the two intervals are subsets of the indicated
right and left half-lines. To prove \(b<6\), suppose
\(b\ge6\) and use \(a<2\). Then
\[
 H(b)\ge 2\left[\Phi(6/\sqrt{39})-\Phi(-10/\sqrt7)\right]
       >23/20
\]
using \(\sigma\le\sqrt7/4\) and \(a-rb\le-5/2\).
Both strict numerical comparisons are checked directly.

Put \(p=\Phi(b)-\Phi(a)\). Expanding the quadratic energy
in the two disjoint minority indicators gives
\[
 \mathscr F_r(B)
    =-\frac13+K\left(\frac43-4p\right)
                    +2\int_a^b H(x)\,d\gamma_1(x).
\]
For example, the unpriced part is
\(1-4p+4\langle1_I,T_r1_I\rangle+
2\langle1_I,T_r1_{-I}\rangle\).
The price term adds \(4u-12up\).
The upper bound
\[
 H(x)\le H_{\max}:=
   2\left[2\Phi\!\left(\frac{b-a}{2\sigma}\right)-1\right]
                      +(T_r1_{-I})(a),\qquad a\le x\le b
\]
holds because a Gaussian of fixed variance puts the most
mass in an interval when its mean is at the midpoint,
while the mean \(rx\) moves away from the midpoint of
\(-I\) as \(x\) increases on this positive range.
Thus it suffices to bound the explicit expression
\[
       -\frac13+K\left(\frac43-4p\right)+2pH_{\max} .
\]

The [directed checker](check_three_cell_symmetric_island_exterior.py)
subdivides the full box \([3/4,19/20]\times[0,2]\times[0,6]\)
in \((r,a,b)\). It discards impossible ordering, disjoint
enclosures of \(H(a),H(b)\), or disjoint enclosures of
their common value and the allowed price interval. The
remaining leaves have the displayed energy bound below
\(S_r(T)-1/1000\). All formulas are evaluated in Arb
at 80 bits. The replay visits 18,883 nodes, terminating
in 9,442 leaves with 7 order cuts, 3,104 stationarity cuts,
2,148 price cuts, and 4,183 energy cuts.
Each split covers the original interval including its
shared endpoint. The strict exterior floor (TD8) requires
\(\mathscr F_r(B)\ge S_r(A)+c_A\), contradicting the
energy bound.
[Exterior floor (TD8)](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

    .venv/bin/python -B research/plurality-stability/check_three_cell_symmetric_island_exterior.py
