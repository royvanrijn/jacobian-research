# Intermediate polar amplitude band through correlation 0.82

Use (DV6) with \(J=14\) and \(N=12\). For a balanced circular width
profile \(p(t)\), put \(z=p-(1,1,1)/3\) and
\(m_r=\int F_r(t,p(t))\,d\nu(t)\). Its independently aligned-arc gain
over the simplex is strictly negative whenever
\[
  \frac{801}{1000}\le r\le\frac{41}{50},
  \qquad
  \frac{259}{1000}\le \|m_r\|\le\frac{339}{1000}.
\]
Together with the previous amplitude cells, the same amplitude
restriction gives a continuous exclusion from \(197/250\) to \(41/50\).
The remaining amplitudes lie outside this comparison.
[Exact diagonal and variance, DV6](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Previous joint amplitude cells](THREE_CELL_DV6_JOINT_CELLS.md)

## A shared lower cost and five matrix anchors

Write \(s=\sqrt t\). Use \(C_r^{336}\) on \(s\le8\), retaining diagonal
polar degrees through 336, and use
\((641/1000-\epsilon_{14}(r))|z|^2\) on \(s>8\). Both are lower
bounds on the DV6 cost, by (DV7) and (HD3). This mixed cost
\(\widehat C_r\) dominates the lower cost used at each anchor.
The anchors below use diagonal degree 224 and cutoff \(s=8\),
so this follows directly from (DV7).

The same shared cost also dominates the earlier degree-144,
cutoff-7 comparison. Only \(49<t\le64\) needs a check. On this
annulus \(x=r^2t/(1-r^2)\in[80,132]\). The explicit decreasing
bound in the proof of (HD3) bounds \(g_x/|z|^2\) by \(61/1000\)
at \(x=80\). For a fixed degree \(n\), the nonnegative diagonal
loss \(B_n\) is at most \(|z|^2\). The scalar width second
derivative has absolute value at most two because the harmonic
weights sum to at most one. The linear Taylor terms sum to zero.
The diagonal weights are
\(a_n(x)=e^{-x}(2\sqrt{x})^n\Gamma(1+n/2)/n!\).
For \(n\ge337\), these increase in \(x\) on \([80,132]\) and
\(a_{n+2}/a_n=2x/(n+1)\). The two geometric bounds at \(x=132\)
give \(\sum_{n>336}a_n<59/1000\).
Thus the truncated cost exceeds
\((880/1000-\epsilon_{14}(r))|z|^2\) there.

Let \(P_s\) denote the two standard-label columns of the exact
projection \(P\) of (PN1).
Use the nodal PSD verification of (MP1), with \(A_0=3/10\).
The directed anchor statements, for unit \(\theta\), are
\[
\frac{2\theta\cdot m_r}{A_0}
-\frac{\int\widehat C_r\,d\nu}{A_0^2}
\ \le\ k_r+g_r\|P_s^{\mathsf T}\theta\|^2 .
\]
The label-common block needs only \(k_r I\).

| Rate | \(k_r\) | \(g_r\) | Row bank | Minimum common and standard LDL pivots exceed |
|---:|---:|---:|---|---:|
| \(0.801\) | \(0.736\) | \(0.233\) | 874 rows | \(0.06235,\ 0.09466\) |
| \(0.807\) | \(0.725\) | \(0.255\) | same 874 rows | \(0.05728,\ 0.07872\) |
| \(0.813\) | \(0.783\) | \(0.214\) | 912 rows | \(0.01994,\ 0.10544\) |
| \(0.817\) | \(0.763\) | \(0.236\) | same 912 rows | \(0.06102,\ 0.09078\) |
| \(0.820\) | \(0.752\) | \(0.249\) | same 912 rows | \(0.04852,\ 0.07931\) |

All five width-plus-radial interpolation charges are below
\(E=93/10000\). For a test amplitude \(0<c\le A_0\), the same
anchor upper holds with the extra scalar charge
\(E[(A_0/c)^2-1]\). The nodal clipping coefficient from (HD6)
can only decrease when the test amplitude decreases. The
width and radial interpolation estimates each scale by at
most \((A_0/c)^2\). The exterior estimate uses the completed
square and has no test amplitude factor.
[Exact PSD anchor proof](THREE_CELL_DV6_MATCHED_PSD.md)
· [Lower diagonal and exterior estimates, HD3](THREE_CELL_HOMOGENEOUS_DILATION.md#explicit-radial-endpoint-bounds-for-amplitude-sensitive-tests)

## Rate and amplitude cells

On each adjacent rate slab \([\ell,u]\), the Gamma derivative
calculation in the previous rate chord verifies the bounds
\(\|m_r''\|<M\) and \((\int\widehat C_r\,d\nu)''<C\) in the table.
The same positive second derivative bound holds for the
48-degree priced cost used below. In the mixed cost the
exterior contribution \(-\epsilon_{14}(r)|z|^2\) has favorable
second derivative.

| Rate slab | \(M\) | \(C\) |
|---|---:|---:|
| \([.801,.807]\) | \(221\) | \(62\) |
| \([.807,.813]\) | \(238\) | \(67\) |
| \([.813,.817]\) | \(250\) | \(70\) |
| \([.817,.820]\) | \(260\) | \(73\) |

Fix the profile and a unit direction while differentiating.
For \(x=(r-\ell)/(u-\ell)\), the affine chord of the two anchor
upper bounds for the normalized support at test amplitude \(c\)
has additional charge at most
\[
   \frac{(u-\ell)^2x(1-x)}2
                  \left(\frac{2M}{c}+\frac{C}{c^2}\right).
\]
At a profile with nonnegative gain, put \(a=\|m_r\|\),
\(\theta=m_r/a\). Its normalized support is at least
\(1-(a/c-1)^2\), since \(\int\widehat C_r\,d\nu\le a^2\).
[Second derivative formulas and priced support transport](THREE_CELL_DV6_RATE_CHORD.md)

Only the two standard coordinates of \(P^{\mathsf T}\theta\)
enter the upper bound. Permuting labels puts them in the
azimuth wedge from \(30^\circ\) to \(90^\circ\).
For each of \(30^\circ,45^\circ,60^\circ,75^\circ,90^\circ\),
reuse the corresponding equatorial price of (PN1). Replay
its integral \(I_{r,j}\), excluding the scalar price
\(\lambda_j\), at the five anchors. The original integrand
of a fixed profile, before maximizing over widths, has
negative second derivative bounded by
\(\|P_s\|M/A_0+\lambda_j C/A_0^2\). Chord interpolation
with the same rate factor bounds its score integral by
the chord of the two verified \(I_{r,j}\) values plus the
curvature charge. The right-hand side of the projected
halfspace is then
\(\lambda_j a/A_0+I_{r,j}A_0/a\), using the chord upper
for \(I_{r,j}\).
The largest value over an amplitude cell occurs at an
endpoint by convexity.

Round each halfspace normal to a \(2^{-24}\) grid and round
its right side outward. Add two grid units for the normal
rounding, since \(\|P_s\theta\|<6/5\). Round the inequality
\(y\ge x/\sqrt3\) outwards in the wedge. The resulting bounded
planar polygon contains every possible standard projection.
The largest squared norm occurs at a vertex. The checker
enumerates the intersections of pairs of its exact rational
boundary lines and keeps the feasible intersections.
This gives a common upper bound for
\(\|P_s^{\mathsf T}\theta\|^2\) throughout the cell.
[Projection and priced halfspaces, PN1](THREE_CELL_DV6_PROJECTED_NET.md)

The checker divides each of the four adjacent rate slabs
and the amplitude interval into 24 equal parts.
In each cell it chooses \(0<c\le A_0\), maximizes the
resulting scalar quadratic rate chord, and adds the
interpolation and amplitude charges just described.
Over all 2,304 cells the largest upper is below \(0.99931\),
contradicting nonnegative gain. Both end rates and all
subdivision boundaries are included.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_bridge_082.py
~~~

[Directed checker](check_three_cell_dv6_bridge_082.py)
· [Exact 874-row bank](three_cell_dv6_matched_psd_806_rows.json.xz)
· [Exact 912-row bank](three_cell_dv6_matched_psd_82_rows.json.xz)
