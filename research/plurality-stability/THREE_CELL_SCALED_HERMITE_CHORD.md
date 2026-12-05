# Correlation interpolation with the second Hermite weight

For each balanced width profile \(p\), let \(B(r)\) be the sum of the
three Gaussian stability terms of its independently centered arc
indicators. Write \(T(r)=S_r(T)\) for the corresponding simplex value.
An endpoint comparison for any fixed class of profiles can be joined
in the squared-rate coordinate. On \([.88,.881]\), this decreases
the right endpoint reserve needed by the D875 exterior comparison.

## A uniform second-degree bound

The arc indicators have ordinary mass \(1/3\), hence
\[
 B(r)=\tfrac13+\sum_{n\ge1}W_n r^n,\qquad W_n\ge0.
\]
Use \(t=|x|^2/2\) and \(d\nu(t)=e^{-t}dt\). The radial contribution
to \(W_2\) satisfies (JR10) with \(g(t)=1-t\). In the remaining
degree-two directions an orthonormal basis is
\(t\cos(2\theta),t\sin(2\theta)\). Up to the fixed phase of each
centered arc, its second angular coefficient is
\(\sin(2\pi p_i(t))/(2\pi)\). Thus the nonradial contribution is
\[
 \sum_i\left|\int t\,\frac{\sin(2\pi p_i(t))}{2\pi}\,d\nu(t)\right|^2
 \le \frac{9}{16\pi^2}.
\]
Indeed \(t\,d\nu(t)\) is a probability measure and
\(\sum_i\sin^2(2\pi p_i)\le9/4\). To see the latter, take unit
vectors of angles \(0,4\pi p_1,4\pi(p_1+p_2)\). The squared
length of their sum is \(3+2\sum_i\cos(4\pi p_i)\ge0\), since
\(\sum_i p_i=1\). Jensen then gives the bound.
The radial cap and this angular cap sum to less than
\(C_2=137/500\) by the directed computation.
[Radial moment cap (JR10)](THREE_CELL_JOINT_RADIAL_DUAL.md#a-strict-comparison-near-pure-radial-profiles)

## Remove the low-degree curvature

As a function of \(s=r^2\),
\[
 \frac{B(\sqrt s)-1/3}{\sqrt s}-C_2\sqrt s
    =W_1+(W_2-C_2)\sqrt s+\sum_{n\ge3}W_n s^{(n-1)/2}
\]
is convex. The second term is convex because \(W_2\le C_2\), and
all the exponents in the sum are at least one.
The sum and its derivatives converge on compact subintervals of
\((0,1)\). A simpler comparison without the second-degree cap
uses the convex function \((B(r)-1/3)/r\) in the \(r\) coordinate.

For the simplex function transformed in the same way, the second
derivative in \(s\) is
\[
 \frac{T''(r)-3T'(r)/r+3(T(r)-1/3)/r^2+C_2}{4r^3}.
\]
On \([.88,.881]\) it is strictly below \(K=1009/1000\), by the
explicit simplex value and its derivatives enclosed on 64
rate panels. For \(a<b\) in this band, endpoint deficits
\(T(a)-B(a)\ge A\) and \(T(b)-B(b)\ge C\) give the scaled
upper chord
\[
 \frac{B(r)-T(r)}{r}
 \le -(1-\vartheta)A/a-\vartheta C/b
         +\tfrac K2(b^2-a^2)^2\vartheta(1-\vartheta),
 \qquad
 \vartheta=\frac{r^2-a^2}{b^2-a^2}.
\]
In particular the interior comparison is strict if
\[
 \left(\sqrt{A/a}+\sqrt{C/b}\right)^2
                  >\tfrac K2(b^2-a^2)^2 .
\]
This follows from Cauchy–Schwarz after division by
\(\vartheta(1-\vartheta)\). At an endpoint the strictness still
uses its own comparison. No information about winners or
contact slopes is needed.

For the exterior of the D875 moment ball,
\(A=6\cdot10^{-7}\) is available at \(a=.88\). The following
right margins would suffice for the exterior joins. These are
requirements on a right endpoint comparison.

| Right rate | Sufficient right reserve |
| ---: | ---: |
| \(.88066\) | \(0\) |
| \(.88075\) | \(1.11\cdot10^{-8}\) |
| \(.88085\) | \(5\cdot10^{-8}\) |
| \(.881\) | \(1.6\cdot10^{-7}\) |

At \(.88066\) a weak right bound suffices for strict interior
comparison. The fixed moment inner comparison through
\(.881\) is already available.
[Left exterior reserve](THREE_CELL_D875_ENDPOINT_JOIN.md#joining-the-two-endpoint-comparisons)
· [Inner comparison](THREE_CELL_D875_RELATIVE_INNER_JOIN.md)
· [Directed chord and reserve checks](check_three_cell_scaled_hermite_chord.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_scaled_hermite_chord.py
