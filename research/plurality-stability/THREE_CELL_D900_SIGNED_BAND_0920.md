# Signed moment bounds and simultaneous prices up to .920

For a fixed balanced measurable planar width profile put \(z=p-\mathbf1/3\).
Let \(X_r\) denote its independently aligned arc gain over the tripod,
which bounds the gain of any ordinary angular arrangement by circular
rearrangement. Write \(\beta_j=\int\phi_j z\,d\nu\), \(b_j=|\beta_j|\)
for the [two physical D900 moments](THREE_CELL_D900_JOINT_MOMENT_0920.md).
The same two functions are used at every rate. Choose one labeling with
\(\beta_1=(x,y-x,-y)\) decreasing and write \(\beta_2=(u,v-u,-v)\)
in that labeling.

## A necessary condition throughout the band

Use slabs \(I_k=[r_k,r_{k+1}]\) with \(r_k=.892+.0035k\), for
\(3\le k\le7\). Write \(J_k=\int D_k|z|^2\,d\nu\) for the
[TP1 weight](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md) and
\(E_k=\int w_{r_k}|z|^2\,d\nu\) for the
[AP7 weight](THREE_CELL_SHARP_ALIGNED_PAIR.md#directed-reduction-to-one-radial-probe)
with refinement one.

**SB92.** For every \(r\in I_k\),
\[
 X_r\le\min\{.64 b_1^2-.06 b_2^2,\quad .68 b_1^2-.0498 E_k\},
 \qquad E_k\ge 1.015 J_k .
\]
Thus any nonconstant profile competitive even at one point of the slab
must satisfy
\[
 b_1>0,\qquad b_2^2<\tfrac{32}{3}b_1^2,\qquad J_k<13.46b_1^2.
\]
At constant widths use [equal-width rigidity](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
for ordinary partitions.

*Proof.* Use the [shared basis and signed comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md#shared-finite-basis-and-a-signed-gram-bound)
of AP7 with \(N=68\), angular cutoff \(64\), reciprocal tail, centered
Gram \(G\) and finite energy \(H\). In its first 68 coordinates the
basis is \(r_{k+1}^j L_j\), \(1\le j\le68\). Place the two TP1
probe columns in the first 64 rows of a \(136\times 2\) matrix \(B\)
and fill all remaining entries with zeros. Thus for each label's
moment vector \(m=\int\Phi z_i\,d\nu\) we have
\(B^\top m=(\beta_{1i},\beta_{2i})^\top\). Test
\[
 cG-GHG+(GB)T(GB)^\top\succ0
\]
with \((c,T)=(.9998,\operatorname{diag}(.64,-.06))\) and
\((.95,\operatorname{diag}(.68,0))\). The directed pivots are
positive on every slab. Congruence by \(G^{-1}\), followed by
\(m^\top G^{-1}m\le\int w_{r_k}z_i^2\,d\nu\), bounds the finite
energy even with the negative second coefficient. Sum over labels,
add the AP7 tail strictly below \(.0002E_k\) for nonconstant widths,
and subtract \(E_k\). The two weights have identical cuts and the
same square-root factor on the first piece. Directed comparison of
each pair of coefficients gives the stated factor 1.015. This proves
both claims since \(.68/(.0498\cdot1.015)<13.46\).

A check using only the radial Gram also works on the last slab.
The TP1 test with \(\tau_2=0\) gives \(Q_r\le cJ_k+\tau_1 b_1^2\)
with the following pairs in increasing slab order.
\[
 (\tau_1,c)=(.722,.9364),\ (.8,.948),\ (.91,.9591),\
 (1.077,.9699),\ (1.154,.9852).
\]
In particular a radial coefficient below one is possible at .920.
Its last-slab budget is \(1.154/.0148>77\) in units of \(b_1^2\).

## A weighted endpoint test with only the first norm

**SC92.** Put \(s(r)=\sqrt{1-r^2}/r\). For any nonconstant profile
with \(b_1>0\), it suffices to show, for every \(0\le t\le1\),
\[
 (1-t)s(r_k)X_{r_k}+t s(r_{k+1})X_{r_{k+1}}
       +14\kappa_k t(1-t)b_1^2<0
\]
to exclude it on the closed slab. Here \(\kappa_k\) are the TP2
constants \(.00173,.00187,.00203,.00222,.00242\).
In particular equal endpoint deficits of \(.020 b_1^2\) suffice
on every slab. One can use the smaller of this debit and the TP2
debit for the same profile.

*Proof.* Suppose the profile is competitive somewhere. SB92 and TP1
give \(J_k<13.46b_1^2\) and
\(Q_r\le(c_k\,13.46+\tau_{k1}+\tau_{k2}\,32/3)b_1^2<17.1b_1^2\)
everywhere on the slab. In the proof of
[TP2](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md#relative-chord-on-each-slab)
the total charge times \((\Delta s)^2/2\) is at most \(\kappa_k\).
Only the radial part multiplies \(Q_r\). Its coefficient is bounded by
4.4 by evaluating \(ns(3-(n-1)s^2)/(1+s^2)^2\) on the slab for
the contributing even degrees, and \(4.4(\Delta s)^2/2<.13\kappa_k\).
Hence the upper curvature of \(-sX\) times \((\Delta s)^2/2\) is at most
\((13.46+.13(17.1-13.46))\kappa_k b_1^2<14\kappa_k b_1^2\).
Interpolate in \(s\). The equal-reserve claim uses
\(.020(\sqrt{s(r_k)}+\sqrt{s(r_{k+1})})^2>14\kappa_k\).
[IB92](THREE_CELL_D900_INNER_0920.md) proves these endpoint
inequalities when \(0<b_1\le.001\). They remain sufficient
conditions elsewhere.

## A simultaneous comparison over the full upper strip

**SP92.** Every balanced planar partition with ordered \(y\ge.115\)
or with \(y\ge.105\) and \(x\le.115\) loses strictly throughout
\([.892,.920]\). All compatible second moments are included.
In particular the [18 flagged products](THREE_CELL_D900_FAR_WEST_120_JOINT_BENCHMARK_0920.md)
are covered, including their boundaries.

Here is a quantitative comparison on the new part. Put
\(a=.9025,\ c=.920,\ D=7.34(c-a)^2/2\).
On the following two closed regions, for every \(0\le t\le1\),
\[
 (1-t)X_a+tX_c+D t(1-t)\le-10^{-5}.
\]

| Range of \(y\) | Range of \(x\) |
| --- | --- |
| \([.115,.125]\) | \([y/2,.124]\) |
| \([.105,.115]\) | \([y/2,.115]\) |

*Proof.* The centered arc indicators are fixed as the rate varies.
Their sum of individual stabilities is convex in positive correlation
by the Hermite expansion, even if those arcs overlap. The tripod's
second derivative is nondecreasing by the same expansion and below
7.34 at \(c\) by the [tripod formula](THREE_CELL_SCALED_HERMITE_CHORD.md).
The displayed comparison therefore gives the same upper bound at
\(r=(1-t)a+tc\).

Use the 29 joint prices from [CT1](THREE_CELL_D900_CONTACT_9025.md)
at \(a\) and 45 new prices at \(c\). Each is a continuum upper on
\(X\) for any balanced profile by the
[joint residual completion](THREE_CELL_D900_JOINT_MOMENT_0920.md#joint-inverse-gram-and-exact-residual-completion).
At \(c\) the row coefficient is .8, the radial tail allowance is
.000313 and the two-probe penalty matrix has diagonal .95, .195 and
off-diagonal \(-.052\). The replay checks the balanced radial step
test, angular prices and support integral including the polar
allowance \(10^{-6}\). The stored rational caps include that allowance.
Each simultaneous relabeling gives an affine function of \((x,y,u,v)\)
plus a positive definite quadratic in the two label vectors.

For each label, Cauchy–Schwarz and \(\int z_i^2\,d\nu\le2/9\)
give \(|\beta_{2i}|<.405\) and
\(|\beta_{2i}-.439\beta_{1i}|<.374\) by exact sums of squared
Laguerre coefficients. Thus start with \(|u|,|v|\le.405\), rejecting
boxes disjoint from \(y\le2x,\ |u-v|\le.405,\ u\ge.439x-.374\).
Bisect the longest side after scaling the first two axes by two.
On each accepted box choose one price per endpoint, shared across
its 16 corners. At a corner write \(A,C\) for their values increased
by \(10^{-5}\), and \(h=C-A+D\). Check \(A,C\le0\) and, when
\(0<h<2D\), check \(4DA+h^2\le0\). This is the exact
[WC1 test](THREE_CELL_D900_WEIGHTED.md) for all weights at the same
corner. Convexity at each fixed weight extends it to the box.
Floating point only selects prices to try.

The [GP1 exclusions](THREE_CELL_D900_GLOBAL_PRICES.md#a-uniform-reserve-at-9005)
supply \(y\ge.125\) and \(x\ge.124,\ y\ge.0862\).
[WC2](THREE_CELL_D900_WEIGHTED.md) covers ordinary partitions at
the lower rates. The positive first moment rules out the tripod.
This last join makes no assertion about independently aligned arcs
below .9025.

For the .920 checkpoint the unclassified first heads with \(x<.124\)
have \(b_1>.001\) by IB92 and \(y<.105\) if \(x\le.115\), and \(y<.115\) otherwise.
The separate window \(.124\le x<.138,\ y<.0862\) remains.
SB92 and SC92 apply to both windows. No unrestricted extension
past .9025 follows from the strip alone.

[Directed checker](check_three_cell_d900_signed_band_0920.py) ·
[Right endpoint prices](three_cell_d900_signed_band_0920.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_signed_band_0920.py --workers 8
~~~

The optional flag --skip-prices rechecks the signed estimates and
the geometric cover assuming the supplied price caps.
