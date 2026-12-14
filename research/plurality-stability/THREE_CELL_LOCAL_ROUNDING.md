# Local rounding and signed angular estimates for three cells

Use the setting and common estimates of [RW1–RW3](THREE_CELL_RECIPROCAL_WIDTHS.md).
Write \(z=p-(1,1,1)/3\) for the deviations of the three circular
fractions of a balanced profile, \(d\nu=2y e^{-y^2}dy\),
\(h=\min(1,y)\), and \(E=\int h|z|^2d\nu\). The aligned gain
\(X_r\) compares the sum of stabilities of the independently centered
arcs with the tripod. The positive equal-mass assertion of
[Heilman's Theorem 1.2](sources/heilman-2608.00333v1.pdf#page=3)
applies through \(2/5\). Here we extend the direct width comparison
at the other end of the known lower interval.

## LR1. A local charge for every rounding interval

For \(E>0\) and \(.928\le r\le.93\) we have
\[
                         X_r<-.001E .
\]
[RW1](THREE_CELL_RECIPROCAL_WIDTHS.md#rw1-a-reciprocal-estimate-for-the-mean)
covers \(\sqrt E\le.00019\). Assume \(\sqrt E\ge.00019\).
Use the RW2 compact interval \(C=[10^{-6},3.5]\), its 172 controls,
and its separate geometric grids of 128 nonzero knots of each sign.
Keep the actual deviation triple until the simplex test.

For \(x\) between knots \(l,u\) of the same strict sign, let \(Z\)
be its unbiased rounding to those knots. A charge \(f\) at the knots
pays for the variance for every such \(x\) precisely when
\[
                  \sqrt{f(l)}+\sqrt{f(u)}\ \ge u-l,\qquad f\ge0.       \tag{1}
\]
Indeed for \(p=\Pr(Z=u)\) in \((0,1)\) divide
\(\mathbb E f(Z)\ge p(1-p)(u-l)^2\) by \(p(1-p)\) and minimize
\(f(l)/p+f(u)/(1-p)\). The infimum is the square of the left side,
also by a limit if either charge vanishes. In particular for
\(f(Z)=\alpha Z^2\) the sharp factor is
\((u-l)^2/(u+l)^2\). We can choose different factors on the two
sides of zero and debit them in the **same** triple test.

On the intervals incident to zero put \(d=4\cdot10^{-6}\).
The total variance coming from those intervals is at most \(2d^2/3\).
If at most two labels contribute, the bound is \(d^2/2\). Otherwise,
up to signs and permutation the deviations are \(s,t,-s-t\)
with \(s,t\ge0,\ s+t\le d\). The sum is
\(2d(s+t)-s^2-t^2-(s+t)^2\le2d^2/3\).
The full rounding cost of [BWP1](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md)
is at most \(c_r=\sqrt\pi r/\sqrt{1-r^2}\) times integrated variance
weighted by \(y\). Thus the zero intervals cost at most
\(4.485(2d^2/3)\sqrt\pi/2<.00118E\).

### Pair and triple certificates

Use the pair inequality (3) and triple test of
[GPW1](THREE_CELL_GRAM_PRICES.md) with \(p_0=.003\).
In the triple test replace \(q_0\) at each nonzero knot by the
entry \(q\) below before taking the linear interpolant. The column
\(v\) bounds \(c_r\alpha\) from (1) on intervals of that sign.

| Rate | Sign | \(q\) | \(v\) | Curvature reserve \(b_r\) |
| ---: | --- | ---: | ---: | ---: |
| .928 | Both | .01130 | .00990 | .00112 |
| .930 | Negative | .00965 | .00892 | .00043 |
| .930 | Positive | .01075 | .01004 | .00043 |

The two replays give lower bounds exceeding .00382 and .00306
respectively on the normalized residual after subtracting \(q y_i/h_i\).
In the triple sum the resulting radius charge integrates exactly
to \(\int_C y\sum_\ell\mathbb E[q(Z_\ell)Z_\ell^2]d\nu\), since the
Bernstein tags reproduce \(y\). The sign of a nonzero rounded value
agrees with that of the original deviation. Thus after rounding
the reserve is at least \((.00028+b_r)\widehat Y_C\), with the
zero-interval cost accounted for separately. Here the hats include
rounding variance as in GPW1.

Retain the radius dependence also in the kernel interpolation.
The cost through .93 is bounded by
\[
                 .00012\widehat E_C+.00028\widehat Y_C.
\]
Use the RW common estimates with the same Cauchy circle.
For \(y<1\) the mixed and pure allowances together are below .00012
per unit energy. For \(1\le y\le T=3.5\), let \(\epsilon\) be the
weighted kernel error there. The mixed allowance is
\((1+T^2)\epsilon<.00012\). The pure allowance is
\(2e^{y^2/2}\epsilon\), a convex function of \(y\).
At 1 the combined bound is below .00012 by the same scalar estimates,
and at \(T\) it is below \(.00012+.00028T\). Interpolate these bounds.

For balance use \(\int_C d\nu/h<1.87\). Since rounding preserves
both signed and absolute first moments, the balance term is at most
\[
 3\sqrt{1.87E_C}\left(\sqrt{2\cdot10^{-6}E_-}
             +e^{-3.5^2/2}\sqrt{E_+}\right)
 \le .17E_-+.11E_++ .00024E_C .
\]
As in RW2 use the original balance even though the chord is taken
for the profile clipped to \(10^{-6}\le y\le18\).

### The whole interval

The common RW chord coefficient is below .00069 on this slab.
The endpoint reserves pay the compact part since
\[
               (\sqrt{.00112}+\sqrt{.00043})^2>4(.00069).
\]
Use \(18(.00069)E_J\) for the rest. Combining the preceding
estimates with the RW truncation inequality (1) gives
\[
\begin{split}
 X_r \le{}&
 -(.97(.003)-.00012-.00024-.00003)E_C-(.2-.17)E_-\\
 &-(.15-.11-.005-18(.00069))E_J-(.86-.11)E_F\\
 &+(.00118+.00031)E .
\end{split}
\]
Every coefficient of loss exceeds \(.00118+.00031+.001\),
as required.

## LR2. Signed projections for small energy

For \(E>0\) the same strict bound \(X_r<-.001E\) holds on
\[
\begin{array}{ll}
 [.93,.9325] & \sqrt E\le .00035,\\
 [.9325,.935] & \sqrt E\le .00028 .
\end{array}
\]
The following modification of RW1 is useful when the angular
coefficients of the first variation have opposing signs.
Use the RW1 grid ending at 2.9 and its notation for a single
label, with \(s_0\) the given upper bound for \(\sqrt E\).
Expand both factors \(F_k(x)=c_k-xD_k(x)\) in \(Q_{ij}\).
The constant product gives exactly the matrix in RW1.
Set \(t_j=\sqrt{m_j/h_j}\), and for fixed \(i\) define the vectors
\[
     u_k=(t_j K_{ij,k} c_k)_j,\qquad
     e=u_0/\|u_0\|,\quad a_k=e\cdot u_k,\quad b_k=\|u_k-a_ke\|.
\]
These definitions of \(a_k,b_k\) are local to the projection.
The checker verifies the denominator is positive.
For the two terms containing one \(D\), symmetry and Cauchy–Schwarz
give the cost
\[
  2s_0\sum_i m_i\mathbb E_i
       \left[x^2\left\|\sum_{k\ge1}D_k(x)u_k\right\|\right].
\]
Indeed the other mean vector \((\sqrt{m_j h_j}\,\mu_j)_j\)
has norm at most \(s_0\). Retain the component along \(e\) with
its sign. For the term containing two \(D\)'s use
\(|D_k(w)|\le k\pi/2\) by the RW1 integral formula and
\(\sum_j m_j h_j\mathbb E_j w^2\le s_0^2\).
Consequently a valid replacement for \(L_i(x)\) in RW1 is
\[
 \left(\left|\sum_k a_kD_k(x)\right|^2+
             \left(\sum_k b_k|D_k(x)|\right)^2\right)^{1/2}
 +s_0\sum_k\frac{k\pi}4\max_j\frac{|K_{ij,k}|}{h_j}|D_k(x)| .
\]
All sums here run from 1 through 144. The factor \(1/4\) accounts
for the common multiplier \(2s_0\) outside the bound.
This argument uses Euclidean projection on the radial indices,
without any positivity assumption on the individual interpolated
harmonics.

For the continuous test add the amplitude error
\(\sum_k|a_k|\epsilon_k\) to the absolute signed sum at each node,
where \(\epsilon_k=(k\pi)^3/(96\cdot1200^2)\).
Use \(|D_k|+\epsilon_k\) in the two unsigned sums.
These nodal upper bounds interpolate safely by convexity of the
norm and monotonicity on the nonnegative quadrant.
The reciprocal and matrix checks of RW1 pass with \(q=.005\)
at .93 and .9325 for the larger threshold, and at .935 for the
smaller one. The .9325 estimate applies on both sides.
The RW1 leakage, .002 kernel allowance, .0013 chord coefficient
and tail bounds are unchanged, proving the result.

## LR3. Consequence for ordinary partitions

For every \(d\ge2\) and \(0<r\le93/100\), the regular simplex
cylinder uniquely maximizes Gaussian noise stability over ordinary
measurable balanced three-cell partitions, up to orthogonal maps,
permutations and null sets. The lower interval is RW3. On the new
interval use [Heilman–Tarter, Lemma 2.3 and Theorem 1.9](https://doi.org/10.1017/fms.2021.56)
to reduce maximizers to the plane. Labelwise circular rearrangement
and LR1 force \(E=0\). The first-harmonic equality argument of
[GPW2](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions)
then forces fixed centers and a tiling by the three sectors.
[Isaksson–Mossel, Theorem 1.10](https://arxiv.org/abs/0903.3362)
gives the balanced low-influence voting bound at every fixed rate
in this interval with arbitrary additive error. The [adaptive rounding proof](THREE_CELL_ADAPTIVE_ROUNDING.md)
handles the larger energies through .9325.

## Directed replay

Run `python3 check_three_cell_local_rounding.py` here with assertions
enabled, NumPy, python-flint and g++ with OpenMP. The
[checker](check_three_cell_local_rounding.py) calls the
[RW controls and reciprocal test](check_three_cell_reciprocal_widths.py),
[GPW pair and triple test](check_three_cell_gram_prices.py),
[integer pair loop](check_three_cell_gram_prices.cpp) and
[BWP kernel tables](check_three_cell_bernstein_width_prices.py).
It uses the original [.928 prices](three_cell_reciprocal_widths_9280.xz)
and [new .93 prices](three_cell_local_rounding_9300.xz) in the same
RW2 format. The latter were found by continuing the pair and
triple projections at the higher rate. The search is unnecessary
for verification.

The integer bounds in GPW1 apply unchanged. After repairing positive
integer deficits the .928 replay keeps five error units per side.
For .93 two suffice, since with \(e=2^{-24}+2^{-36}\)
\[
 .00005+(250+2\cdot64)(2e+e^2)<2\cdot2^{-14}(1-e)^2 .
\]
The largest deficit corrections before these units were 12 and
24 units respectively. All inequalities are internally checked.
Independent review and formal verification remain separate.
