# Radial energy and location-sensitive width entry at correlation \(0.97\)

Let \(p(t)\) be the circular widths of a balanced planar Gaussian
three-cell partition, where \(t=|x|^2/2\), \(d\nu=e^{-t}dt\), and
\(b=(1/3,1/3,1/3)\). At \(r=97/100\), the simplex is strictly more
stable unless the partition is a simplex whenever the bad set
\[
  B=\{t\le4:\max_i|p_i(t)-b_i|>1/100\}
\]
has \(\nu(B)\le1/50\,000\,000\). The conclusion permits arbitrary
angular fragmentation and leaves all widths above \(t=4\) unrestricted.
In particular \(\int |p-b|^2\,d\nu\le3\cdot10^{-12}\) suffices,
since each centered three-vector has squared norm at least \(3/2\)
times the square of its largest absolute coordinate.

Much larger exceptional sets are permitted away from the origin.
Let \(I_0,\dots,I_4\) be the consecutive intervals with endpoints
\(0,1/100,1/4,1,2,4\), and \(m_j=\nu(B\cap I_j)\).
Define
\[
 \eta=10m_0+16m_1+4m_2+8m_3+61m_4,\qquad
 b_\mathrm{exc}=32\sqrt{m_0}+128m_1+15m_2+19m_3+73m_4.
\]
It suffices that
\[
 \eta<1,\qquad
 \frac{.9945}{1-\eta}+b_\mathrm{exc}+10^{-6}<1 .          \tag{TC1}
\]
For example, (TC1) holds if the only bad radii are in \([1/4,2]\)
and have mass at most \(1/5000\), or if they are in \([1/4,4]\)
and have mass at most \(1/25000\). In the first example it
suffices to check \(\int_{1/4}^2 |p-b|^2\,d\nu\le3\cdot10^{-8}\)
and the coordinate width cap on \([0,4]\setminus[1/4,2]\).
These are restricted comparisons. They do not prove that an arbitrary
maximizer satisfies a width-entry condition.

[Angular-compatible sparse-core comparison](THREE_CELL_HIGH_RATE_COMPATIBLE_CORE_BASIN.md)
· [Directed checker](check_three_cell_tangential_core_basin.py)

## Tangential estimate for the first angular harmonic

Suppose \(p,q\) both belong to the width cube of half-width \(\delta=1/100\).
Write \(\alpha_i=\sin(\pi p_i)/\pi\), \(\alpha'_i=\sin(\pi q_i)/\pi\),
and let \(a_-\le a_+\) and \(c_-\le c_+\) be the respective bounds
on all six arc norms and cosines. Set \(R=a_+/a_-\), \(D=2R(R-1)\), and
\(a_*=\sqrt3/(2\pi)\). With the same directed Gram enclosure as in
the [combined cap and two-mode comparison](THREE_CELL_HIGH_RATE_COMPATIBLE_CORE_BASIN.md#combined-cap-and-two-mode-extraction-at-097),
the (DG34) matrices have spectra on the label plane between
\(3a_*^2/2-4d_A\) and \(3a_*^2/2+4d_A\), where
\(d_A=\max(a_*^2-a_-^2,a_+^2-a_*^2)\).
The ratio of these bounds has square root less than \(4/3\).
Thus the length multipliers of the matching matrices \(X,X^{-1}\)
are positive and the saturated closing triples give the exact
first-harmonic norm-and-closure deficit \(\Gamma\).
This bounds the loss of the actual first harmonic from below.

Let \(u_i,v_i\) be the unit directions of optimal saturated triples,
with lengths \(\alpha_i,\alpha'_i\). A consecutive arrangement of
the arcs in each slice with the same cyclic order is a feasible trial.
Choose its common rotation so the three differences of center
offsets have mean zero. In turns, the difference between adjacent
offsets is \(-(p_k-q_k)/2\) for the complementary label \(k\).
The three squared offsets sum to \(|p-q|^2/12\) by the zero-sum
identity \(\sum_{i<j}(s_i-s_j)^2=3\sum_i s_i^2\).
Consequently \(1-\cos x\le x^2/2\) gives
\[
 \Gamma=\tfrac12\sum_i\alpha_i\alpha'_i|u_i-v_i|^2
       \le \frac{\pi^2 a_+^2}{6}|p-q|^2,
 \quad
 |u_i-v_i|\le \pi R|p-q|/\sqrt3 .
\]
In the cube, the difference vector has norm at most
\(2\sqrt2\,\delta\), by the vertices of the centered width hexagon.
Write \(d_\mathrm{dir}=\pi R\sqrt{8/3}\,\delta<1\).
Each \(u_i-v_i\) is perpendicular to \(u_i+v_i\). Put \(P_i\)
for the orthogonal projection onto that perpendicular line,
using the same definition for \(u_i=v_i\), and let \(Q_i\)
project onto \(u_i^\perp\). The angle between the lines is
half the angle between \(u_i,v_i\), so
\(\|P_i-Q_i\|\le |u_i-v_i|/2\).

The unit Gram of the \(u_i\) is within \(D\) in operator norm
of the equilateral unit Gram by the cosine rule, as in the
combined comparison. In particular \(\|\sum_i Q_i\|\le3/2+D\).
For a unit direction \(e\), project the closing difference onto
\(e\) and apply Cauchy–Schwarz in the three tangent lines:
\[
 \begin{split}
 \big|\big\langle e,\sum_i(\alpha_i-\alpha'_i)u_i\big\rangle\big|^2
 &=\big|\sum_i \alpha'_i\langle P_i e,v_i-u_i\rangle\big|^2\\
 &\le 2\Gamma\sum_i(\alpha'_i/\alpha_i)|P_i e|^2
 \le 2\Gamma R(3/2+D+3d_\mathrm{dir}/2).
 \end{split}
\]
The lower bound on the same closing difference is
\[
 \left(\tfrac12\sqrt{3/2-D}
        -\max(c_+-1/2,1/2-c_-)\sqrt{3/2+D}\right)|p-q|.
\]
It follows from the mean-value theorem on the arc norms
and the centered-vector lower bound for the unit Gram.
Directed comparison proves \(\Gamma\ge .091\,|p-q|^2\).
The earlier scalar Cauchy bound replaces the tangential frame
by its trace and loses the nearly equilateral frame gain.

The [two-mode tradeoff (GAC20)–(GAC21)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder)
has \(K(p,q)\le(c_+/c_-)(1-c_-^2)<.868\). Extract its
supporting polynomial with \(\beta=.217\), so \(4\beta=.868\).
The first mode after paying the possible second-mode excess
therefore supplies the genuine angular penalty
\[
 .091\,a e^{-.217a}|p-q|^2 .
\]
There is no cap extraction at width \(1/100\). On both good
radii in \(C\setminus B\), \(C=[0,4]\), add \(Q(a)=.182a e^{-.217a}\)
to both Taylor factors \(k_T,d_T\) as in (CB2).
On all remaining pairs use the sharp AP comparison.

## Directed spectral and mask bounds

In the width-Taylor part use \(c,m_j,b_j\) for the width \(1/100\),
as in (CB2). The odd diagonal polar coefficients are positive.
For even \(n\), the negative additional coefficient is
\(.182n\beta^{n-1}\), whose ratio to \(c^n\) decreases after
\(n=2\), since \(3\beta<c\). At \(n=2\) the directed check
puts it below \((c^2-(\max_j b_j)^2)/2\).
All retained pairing correction coefficients are positive.
The omitted pairing differences have magnitude at most three:
the absolute Taylor factor is at most \(1+.182\), since
\(\sup_n n\beta^{n-1}=1\), and the AP overlap factor is at most \(4/3\).

The directed comparison on the unmasked core uses \(516\) features
with Gaussian degree \(306\), angular frequency \(111\) and local
polar degree \(210\). The Gram and spectral pivots exceed \(2.5587\cdot10^{-227}\) and
\(2.5428\cdot10^{-227}\), respectively. The same reciprocal lower-row moments and
positive tails as in (CB2) give an upper coefficient below
\(.9945\). In the AP tail bound, integrate the positive reciprocal
excess \((1/d_C-2)_+\) exactly on each near-origin panel with
\(d_C(t)=c\sqrt t\). On a panel \([l,u]\) in \(x=\sqrt t\), its
integral against \(dt=2x\,dx\) is
\[
 2c^{-1}(v-l)-2(v^2-l^2),\qquad v=\min(u,1/(2c)),
\]
if \(v>l\), and zero otherwise. The directed AP tail is below
\(0.000713245\). For the uncentered feature mean the positive
reference measure and radial AP majorant give a squared norm
below \(4.403\).
The original uniform sparse calculation with \(\nu(B)\le2\cdot10^{-8}\)
then gives total coefficient below \(.999470\).

For (TC1) use the location of the bad set. The unnormalized
core diagonal obeys
\[
 d_T(a)\le \min(3/5,6a/5)e^a.
\]
Indeed \(d_T(a)\le e^a/2+.182a e^{-\beta a}\),
and \(\sup_{a\ge0}a e^{-(1+\beta)a}=1/(e(1+\beta))\).
The derivative of the base diagonal has magnitude at most \(e^a\),
while that of the additional penalty is bounded by
\(.182(1+\beta/(e(1+\beta)))e^a\). Also \(d_T(0)=0\).
Since \(d_\mathrm{AP}\ge0\), the lost diagonal is bounded
from above by this bound on \(d_T\).
For \(x=\sqrt t,y=\sqrt s\), use
\[
 W e^a=d^{-1}\exp\left(-\kappa(x-y)^2+
                                   \frac{2r}{1+r}xy\right).
\]
On each pair of radial grid intervals take the smallest
separation in the negative term and largest coordinates in the
positive term. Divide by the certified lower row on the first
interval. If the row has an \(x\) factor, use the smaller of
\((3/5)/x_\mathrm{lo}\) and \((6/5)(2r/d)y_\mathrm{hi}\);
the latter works even at the origin. This gives per-unit-mass
loss bounds \((10,16,4,8,61)\) on the five bands.

For the exceptional covariance trace use
\[
 \frac{\tfrac43d^{-1}e^{2rt/(1+r)}
           \min(1,\sqrt{\pi/(8(2r/d)t)})+4.403}{D_{\rm AP}(t)} .
\]
This follows from the positive reference measure and the AP
diagonal overlap bound, as in (SCB2). Using the known AP lower
step row gives interval trace bounds \(16/\sqrt t\) on the
origin band and \((128,15,19,73)\) on the others.
The reciprocal-root bound on a set of mass \(m_0\) gives
\(32\sqrt{m_0}\). If (TC1) holds then \(\eta<1-.9945\).
The replay uses this maximal loss to bound the omitted masked
Taylor tail by \(10^{-6}\). This proves (TC1).

At constant widths, equal-width equality forces a common regular
three-sector partition up to relabelling and null sets. The
positive margin in each strict criterion persists on some open
rate neighborhood by the uniform kernel continuity argument of
the sparse-core comparison.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_tangential_core_basin.py
